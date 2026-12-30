! File    : band_exec.f90
! Author  : Sandeep Koranne (C) 2026
! Purpose : Banded execution of local (region) operations over compact layers.
!
! For C = op(A [, B]) where op is a region operation whose value at a point depends only
! on A and B within a distance `halo` of it (AND, OR, NOT, XOR, FRAMENOT; GROW/SIZE with
! halo = grow/size amount), the y-extent is cut into bands holding about
! MAGPARSER_BAND_BOXES input boxes each (default 48M). For each band [y0, y1]:
!   * only the compact blocks whose MBR meets [y0-halo, y1+halo] are decoded (whole input
!     boxes, never clipped), into temporary layers;
!   * the existing operation runs on them unchanged (GPU kernels, Boost, heal, ...);
!   * the result is clipped to [y0, y1] (exact for region semantics) and encoded into a
!     per-band compact part;
! and the parts are merged into the output's compact form (CompactMergeParts) without
! ever materialising the whole input or output as Boxes. The output polygons are split at
! band seams, so the layer is not marked healed; downstream operations heal as usual.
!
! Used only when MAGPARSER_COMPACT_LAYERS=1 and the inputs exceed 2 bands' worth of boxes;
! MAGPARSER_BAND_BOXES=0 disables it.
!
! Tile manager API. BandedRun is the local composition of five steps, which are public so
! that the cluster (rpc_server.f90 TILESPLIT / TILEOP / TILEMERGE, driven by
! cluster/mp/mpcoord.jl) can run the same tiles on other machines:
!   TilePlan     band edges at equal-count y quantiles of the inputs
!   TileExtract  whole input boxes meeting [lo-halo, hi+halo]
!   TileApply    the operation on one tile (GPU kernels, Boost, heal, ... unchanged)
!   TileClip     the tile result clipped to [lo, hi] (exact for region operations)
!   TileCommit   per-tile compact parts merged into the output layer
module BandExecModule
  use, intrinsic :: iso_fortran_env, only: int32, int64, real64
  use, intrinsic :: iso_c_binding, only: c_int
  use omp_lib
  use CommonModule
  use GeometryModule, only: Box
  use DesignModule
  use CompactLayerModule
  use ProfilerModule, only: PhaseBegin, PhaseEnd
  use SlabPairsModule, only: sort_by_key
  implicit none
  private
  public :: BandedEligible, BandedRun, LayerBoxCount, BandSetTarget, BandResetState, BandedSelect, OrbitSelect, OrbitEnabled
  public :: TilePlan, TileExtract, TileApply, TileClip, TileCommit, TileOpCode
  public :: K_BAND_OR, K_BAND_AND, K_BAND_NOT, K_BAND_FRAMENOT, K_BAND_BOOSTNOT, K_BAND_XOR, &
       K_BAND_GROW, K_BAND_SIZE, K_BAND_INTERACT, K_BAND_SHRINK, LayerIsHealed

  integer, parameter :: K_BAND_OR = 1, K_BAND_AND = 2, K_BAND_NOT = 3, K_BAND_FRAMENOT = 4, &
       K_BAND_BOOSTNOT = 5, K_BAND_XOR = 6, K_BAND_GROW = 7, K_BAND_SIZE = 8, K_BAND_INTERACT = 9, &
       K_BAND_SHRINK = 10, K_BAND_HEAL = 11
  integer, save :: heal_once_flag = -1           !> MAGPARSER_BAND_HEAL_ONCE (default 1)
  integer(int64), parameter :: K_HUGE_COORD = int(huge(0_K_COORDINATE_KIND), int64)
  integer(int64), parameter :: K_MIN_COORD  = -K_HUGE_COORD - 1_int64
  integer(int64), parameter :: K_COORD_BIAS = K_HUGE_COORD + 1_int64
  integer(int64), save :: band_override = -1    !> CTR `var band_boxes N` (wins over the env)

contains

  integer(int64) function band_target()
    character(len=32) :: ev
    integer :: evlen, evstat, ios
    band_target = 48000000_int64
    if (band_override >= 0) then
       band_target = band_override
       return
    end if
    call get_environment_variable('MAGPARSER_BAND_BOXES', ev, evlen, evstat)
    if (evstat == 0 .and. evlen > 0) then
       read(ev, *, iostat=ios) band_target
       if (ios /= 0) band_target = 48000000_int64
    end if
  end function band_target

  !> Banded outputs above this many boxes stay multi-part (MAGPARSER_BAND_MERGE_MAX, default 400M).
  integer(int64) function merge_max()
    character(len=32) :: ev
    integer :: evlen, evstat, ios
    merge_max = 400000000_int64
    call get_environment_variable('MAGPARSER_BAND_MERGE_MAX', ev, evlen, evstat)
    if (evstat == 0 .and. evlen > 0) then
       read(ev, *, iostat=ios) merge_max
       if (ios /= 0) merge_max = 400000000_int64
    end if
  end function merge_max

  !> Forget per-run settings (CTR `var band_boxes`, cached MAGPARSER_BAND_HEAL_ONCE), so one
  !> job's settings do not leak into the next in a long-lived process (RPC server; call it
  !> also at the start of every CTR run).
  subroutine BandResetState()
    band_override = -1
    heal_once_flag = -1
  end subroutine BandResetState

  !> Band size in boxes for the rest of the run (0 disables banding).
  subroutine BandSetTarget(n)
    integer(int64), intent(in) :: n
    band_override = max(0_int64, n)
  end subroutine BandSetTarget

  !> Boxes held by a layer in either form.
  integer(int64) function LayerBoxCount(L)
    type(Layer), intent(in) :: L
    integer :: ip
    LayerBoxCount = L%n_used
    if (L%is_compact) then
       LayerBoxCount = L%compact%n
       if (allocated(L%cextra)) then
          do ip = 1, size(L%cextra)
             LayerBoxCount = LayerBoxCount + L%cextra(ip)%n
          end do
       end if
    end if
  end function LayerBoxCount

  !> Disjoint (healed) in either form.
  logical function LayerIsHealed(L)
    type(Layer), intent(in) :: L
    if (L%is_compact) then
       LayerIsHealed = iand(L%compact_state, LAYER_STATE_HEAL) /= 0
    else
       LayerIsHealed = LayerHas(L, LAYER_STATE_HEAL)
    end if
  end function LayerIsHealed

  logical function has_data(L)
    type(Layer), intent(in) :: L
    has_data = L%is_compact .or. L%n_used > 0
  end function has_data

  !> Banding pays off (and is needed for memory) only for large inputs in compact mode.
  logical function BandedEligible(A, B)
    type(Layer), intent(in) :: A
    type(Layer), intent(in), optional :: B
    integer(int64) :: n, t
    BandedEligible = .false.
    if (.not. CompactLayersEnabled()) return
    t = band_target()
    if (t <= 0) return
    if (.not. has_data(A)) return
    n = LayerBoxCount(A)
    if (present(B)) then
       if (.not. has_data(B)) return
       n = n + LayerBoxCount(B)
    end if
    if (n <= 2_int64 * t) return
    BandedEligible = .true.
  end function BandedEligible

  integer function n_parts(L)
    type(Layer), intent(in) :: L
    n_parts = 1
    if (allocated(L%cextra)) n_parts = 1 + size(L%cextra)
  end function n_parts

  function part_of(L, ip) result(cp)
    type(Layer), intent(in), target :: L
    integer, intent(in) :: ip
    type(CompactLayer), pointer :: cp
    if (ip == 1) then
       cp => L%compact
    else
       cp => L%cextra(ip - 1)
    end if
  end function part_of

  !> y-sample of a layer for band boundaries: block-MBR centres (compact) or every 128th box.
  subroutine add_samples(L, ys, ns)
    type(Layer), intent(in), target :: L
    integer(int64), intent(inout) :: ys(:)
    integer(int64), intent(inout) :: ns
    integer(int64) :: k
    integer :: ip
    type(CompactLayer), pointer :: cp
    if (L%is_compact) then
       do ip = 1, n_parts(L)
          cp => part_of(L, ip)
          do k = 1, cp%nblk
             ns = ns + 1
             ys(ns) = (int(cp%blk_mbr(k)%y1, int64) + int(cp%blk_mbr(k)%y2, int64)) / 2 + K_COORD_BIAS
          end do
       end do
    else
       do k = 1, L%n_used, K_CL_BLOCK
          ns = ns + 1
          ys(ns) = (int(L%layer_boxes(k)%y1, int64) + int(L%layer_boxes(k)%y2, int64)) / 2 + K_COORD_BIAS
       end do
    end if
  end subroutine add_samples

  integer(int64) function n_samples(L)
    type(Layer), intent(in), target :: L
    integer :: ip
    type(CompactLayer), pointer :: cp
    if (L%is_compact) then
       n_samples = 0
       do ip = 1, n_parts(L)
          cp => part_of(L, ip)                 !> gfortran: no component ref on a function result
          n_samples = n_samples + cp%nblk
       end do
    else
       n_samples = (L%n_used + K_CL_BLOCK - 1) / K_CL_BLOCK
    end if
  end function n_samples

  !> Boxes of L meeting y in [wlo, whi] (closed), whole, into T (a fresh temporary layer).
  !> A subset of a healed (disjoint) layer is disjoint, so HEAL carries over.
  subroutine extract_window(L, wlo, whi, T)
    type(Layer), intent(in), target :: L
    integer(int64), intent(in) :: wlo, whi
    type(Layer), intent(inout) :: T
    integer(int64) :: k, nsel, i, j, nout, nkeep
    integer(int64), allocatable :: sel(:), cnt(:), base(:)
    integer, allocatable :: selp(:)
    integer :: ip
    type(CompactLayer), pointer :: cp
    type(Box), allocatable :: tmp(:)
    type(Box) :: b
    logical :: healed
    call ClearLayer(T)
    if (L%is_compact) then
       ! pass 1: selected blocks of every part
       nsel = 0
       do ip = 1, n_parts(L)
          cp => part_of(L, ip)
          do k = 1, cp%nblk
             if (int(cp%blk_mbr(k)%y2, int64) < wlo .or. int(cp%blk_mbr(k)%y1, int64) > whi) cycle
             nsel = nsel + 1
          end do
       end do
       allocate(sel(max(1_int64, nsel)), selp(max(1_int64, nsel)))
       nsel = 0
       do ip = 1, n_parts(L)
          cp => part_of(L, ip)
          do k = 1, cp%nblk
             if (int(cp%blk_mbr(k)%y2, int64) < wlo .or. int(cp%blk_mbr(k)%y1, int64) > whi) cycle
             nsel = nsel + 1
             sel(nsel) = k
             selp(nsel) = ip
          end do
       end do
       allocate(tmp(max(1_int64, nsel * K_CL_BLOCK)), cnt(max(1_int64, nsel)), base(max(1_int64, nsel)))
       !$omp parallel do private(k, i, nout, nkeep, b) schedule(dynamic, 64)
       do k = 1, nsel
          if (selp(k) == 1) then
             call CompactDecodeBlocks(L%compact, sel(k), sel(k), tmp((k - 1) * K_CL_BLOCK + 1:k * K_CL_BLOCK), nout)
          else
             call CompactDecodeBlocks(L%cextra(selp(k) - 1), sel(k), sel(k), tmp((k - 1) * K_CL_BLOCK + 1:k * K_CL_BLOCK), nout)
          end if
          nkeep = 0
          do i = 1, nout
             b = tmp((k - 1) * K_CL_BLOCK + i)
             if (int(b%y2, int64) < wlo .or. int(b%y1, int64) > whi) cycle
             nkeep = nkeep + 1
             tmp((k - 1) * K_CL_BLOCK + nkeep) = b
          end do
          cnt(k) = nkeep
       end do
       j = 0
       do k = 1, nsel
          base(k) = j
          j = j + cnt(k)
       end do
       allocate(T%layer_boxes(max(1_int64, j)))
       !$omp parallel do private(k) schedule(static)
       do k = 1, nsel
          if (cnt(k) > 0) T%layer_boxes(base(k) + 1:base(k) + cnt(k)) = &
               tmp((k - 1) * K_CL_BLOCK + 1:(k - 1) * K_CL_BLOCK + cnt(k))
       end do
       T%n_used = j
       healed = iand(L%compact_state, LAYER_STATE_HEAL) /= 0
    else
       block
         integer :: nt, tid
         integer(int64) :: n_in, chunk, lo_i, hi_i, c_loc, pos_i
         integer(int64), allocatable :: tcnt(:), toff(:)
         n_in = L%n_used
         if (n_in <= 0) then
            allocate(T%layer_boxes(1))
            T%n_used = 0
         else
            nt = max(1, omp_get_max_threads())
            if (n_in < 65536_int64) nt = 1
            allocate(tcnt(nt), toff(nt))
            tcnt = 0_int64
            chunk = (n_in + int(nt, int64) - 1_int64) / int(nt, int64)
            !$omp parallel do if(nt > 1) num_threads(nt) private(tid, lo_i, hi_i, i, c_loc) schedule(static, 1)
            do tid = 1, nt
               lo_i = int(tid - 1, int64) * chunk + 1_int64
               hi_i = min(n_in, lo_i + chunk - 1_int64)
               c_loc = 0_int64
               do i = lo_i, hi_i
                  if (int(L%layer_boxes(i)%y2, int64) < wlo .or. int(L%layer_boxes(i)%y1, int64) > whi) cycle
                  c_loc = c_loc + 1_int64
               end do
               tcnt(tid) = c_loc
            end do
            !$omp end parallel do
            j = 0_int64
            do tid = 1, nt
               toff(tid) = j
               j = j + tcnt(tid)
            end do
            allocate(T%layer_boxes(max(1_int64, j)))
            if (j > 0_int64) then
               !$omp parallel do if(nt > 1) num_threads(nt) private(tid, lo_i, hi_i, i, pos_i) schedule(static, 1)
               do tid = 1, nt
                  if (tcnt(tid) == 0_int64) cycle
                  lo_i = int(tid - 1, int64) * chunk + 1_int64
                  hi_i = min(n_in, lo_i + chunk - 1_int64)
                  pos_i = toff(tid)
                  do i = lo_i, hi_i
                     if (int(L%layer_boxes(i)%y2, int64) < wlo .or. int(L%layer_boxes(i)%y1, int64) > whi) cycle
                     pos_i = pos_i + 1_int64
                     T%layer_boxes(pos_i) = L%layer_boxes(i)
                  end do
               end do
               !$omp end parallel do
            end if
            T%n_used = j
            deallocate(tcnt, toff)
         end if
       end block
       healed = LayerHas(L, LAYER_STATE_HEAL)
    end if
    T%n_alloc = size(T%layer_boxes, kind=int64)
    T%layerState = LAYER_STATE_NONE
    if (healed .and. T%n_used > 0) T%layerState = ior(T%layerState, LAYER_STATE_HEAL)
    !> Single-part CompactLayer is already in ascending Morton order; block-order extraction
    !> preserves Morton order, avoiding an unnecessary full re-sort in EnsureLayerRTree.
    if (T%n_used > 0) then
       if (L%is_compact) then
          if (n_parts(L) == 1) T%layerState = ior(T%layerState, LAYER_STATE_SORT)
       else if (LayerHas(L, LAYER_STATE_SORT)) then
          T%layerState = ior(T%layerState, LAYER_STATE_SORT)
       end if
    end if
  end subroutine extract_window

  !> Band operation code for an RPC/CTR operation name (0 when the op cannot be tiled).
  integer function TileOpCode(name) result(op)
    character(len=*), intent(in) :: name
    select case (trim(name))
    case ('OR');       op = K_BAND_OR
    case ('AND');      op = K_BAND_AND
    case ('NOT');      op = K_BAND_NOT
    case ('FRAMENOT'); op = K_BAND_FRAMENOT
    case ('BOOSTNOT'); op = K_BAND_BOOSTNOT
    case ('XOR');      op = K_BAND_XOR
    case ('GROW');     op = K_BAND_GROW
    case ('SHRINK');   op = K_BAND_SHRINK
    case ('SIZE');     op = K_BAND_SIZE
    case ('INTERACT'); op = K_BAND_INTERACT
    case default;      op = 0
    end select
  end function TileOpCode

  !> Tile boundaries for C = op(A [, B]): nb bands at equal-count quantiles of the inputs'
  !> y samples. edges(0) = -huge, edges(nb) = +huge; a band k is [edges(k-1), edges(k)].
  subroutine TilePlan(A, B, nb, edges)
    type(Layer), intent(in), target :: A
    type(Layer), intent(in), target, optional :: B
    integer(int64), intent(in) :: nb
    integer(int64), allocatable, intent(out) :: edges(:)
    integer(int64), allocatable :: ys(:)
    integer(int64) :: ns, k
    logical :: use_b
    use_b = present(B)
    if (use_b) use_b = .not. associated(layer_ptr(A), layer_ptr(B))
    ns = n_samples(A)
    if (use_b) ns = ns + n_samples(B)
    allocate(ys(max(1_int64, ns)))
    ns = 0
    call add_samples(A, ys, ns)
    if (use_b) call add_samples(B, ys, ns)
    call CompactSortU64(ys, ns)
    allocate(edges(0:max(1_int64, nb)))
    edges(0) = K_MIN_COORD
    do k = 1, nb - 1
       if (ns > 0) then
          edges(k) = ys(max(1_int64, min(ns, (k * ns) / nb))) - K_COORD_BIAS
       else
          edges(k) = edges(k - 1)
       end if
    end do
    edges(max(1_int64, nb)) = K_HUGE_COORD
  end subroutine TilePlan

  !> Input of one tile: the boxes of L meeting y in [lo - halo, hi + halo], whole.
  subroutine TileExtract(L, lo, hi, halo, T)
    type(Layer), intent(in), target :: L
    integer(int64), intent(in) :: lo, hi, halo
    type(Layer), intent(inout) :: T
    call extract_window(L, sat_coord(lo - halo), sat_coord(hi + halo), T)
  end subroutine TileExtract

  !> tC = op(tA [, tB]) on one tile. use_b: tB is a real second operand (SIZE then sizes
  !> tA against tB; without it SIZE sizes tA alone). Returns .false. with tC cleared when the
  !> tile is trivially empty for this op (e.g. AND with an empty operand).
  logical function TileApply(op, tA, tB, tC, use_b, ivar, cval) result(ran)
    integer, intent(in) :: op
    type(Layer), intent(inout) :: tA, tB, tC
    logical, intent(in) :: use_b
    integer(K_COORDINATE_KIND), intent(in), optional :: ivar(4)
    integer(int64), intent(in), optional :: cval
    call ClearLayer(tC)
    ran = .not. tile_is_empty(op, tA%n_used, tB%n_used)
    if (.not. ran) return
    select case (op)
    case (K_BAND_OR)
       call CalculateBoostOperation(tA, tB, tC, K_BOOST_CONTROL_OR, 0_int64)
    case (K_BAND_AND)
       call CalculateAND(tA, tB, tC, preprocess_out=.false.)
    case (K_BAND_NOT)
       call CalculateNOT(tA, tB, tC, preprocess_out=.false.)
    case (K_BAND_FRAMENOT)
       ! Same algorithm as the unbanded `~` (CalculateFrameNOT): on every platform except
       ! macOS/ifort CalculateFrameNOT *is* CalculateNOT (direct R-tree subtraction), called
       ! here without the output preprocessing the band clip/encode makes redundant. On
       ! macOS/ifort it is the Boost frame tiling, so call it there as well.
#if defined(__APPLE__) && defined(__INTEL_COMPILER)
       call CalculateFrameNOT(tA, tB, tC)
#else
       call CalculateNOT(tA, tB, tC, preprocess_out=.false.)
#endif
    case (K_BAND_BOOSTNOT)
       call CalculateBoostOperation(tA, tB, tC, K_BOOST_CONTROL_NOT, 0_int64)
    case (K_BAND_XOR)
       call CalculateBoostOperation(tA, tB, tC, K_BOOST_CONTROL_XOR, 0_int64)
    case (K_BAND_GROW)
       call CalculateGROWLayer(tA, tC, ivar)
    case (K_BAND_SHRINK)
       if (ivar(1) == ivar(2) .and. ivar(2) == ivar(3) .and. ivar(3) == ivar(4)) then
          call CalculateSHRINKLayer(tA, ivar(1), tC)
       else
          call CalculateSHRINKDirectional(tA, tC, ivar)
       end if
    case (K_BAND_INTERACT)
       call CalculateTopologicalSelect(tA, tB, tC, K_TOPO_INTERACT)
    case (K_BAND_HEAL)
       ! in-place heal of one band of a reused input layer (see heal_input_once)
       call move_alloc(tA%layer_boxes, tC%layer_boxes)
       tC%n_used = tA%n_used; tC%n_alloc = tA%n_alloc; tC%layerState = tA%layerState
       tA%n_used = 0; tA%n_alloc = 0
       call EnsureLayerHealed(tC)
    case (K_BAND_SIZE)
       ! SIZE reads only its first operand. Never pass tA as both operands (two intent(inout)
       ! dummies associated with one actual is not allowed): without a real B use an empty layer.
       if (use_b) then
          call CalculateBoostOperation(tA, tB, tC, K_BOOST_CONTROL_SIZE, cval)
       else
          block
            type(Layer) :: tEmpty
            call CalculateBoostOperation(tA, tEmpty, tC, K_BOOST_CONTROL_SIZE, cval)
          end block
       end if
    case default
       error stop 'TileApply: unsupported operation'
    end select
  end function TileApply

  !> Clip a tile result to its band [lo, hi] in place (disjoint band results stay disjoint)
  !> and keep positive-area pieces; tC%n_used becomes the kept count. Box-level selections
  !> (INTERACT) keep whole boxes: clip = .false.
  subroutine TileClip(tC, lo, hi, clip)
    type(Layer), intent(inout) :: tC
    integer(int64), intent(in) :: lo, hi
    logical, intent(in) :: clip
    integer(int64) :: i, j, k, nk, i0, i1, m
    integer(int64), parameter :: K_PIECE = 65536
    integer(int64), allocatable :: kept(:)
    type(Box) :: b
    ! each piece is clipped and closed up on its own, in parallel; then the pieces move together,
    ! in order. Mostly nothing is dropped, and nothing moves.
    nk = (tC%n_used + K_PIECE - 1) / K_PIECE
    allocate(kept(nk))
    !$omp parallel do private(i, j, i0, i1, b) schedule(static)
    do k = 1, nk
       i0 = (k - 1) * K_PIECE + 1; i1 = min(tC%n_used, k * K_PIECE)
       j = i0 - 1
       do i = i0, i1
          b = tC%layer_boxes(i)
          if (clip) then
             if (int(b%y1, int64) < lo) b%y1 = int(lo, K_COORDINATE_KIND)
             if (int(b%y2, int64) > hi) b%y2 = int(hi, K_COORDINATE_KIND)
          end if
          if (b%y2 <= b%y1 .or. b%x2 <= b%x1) cycle
          j = j + 1
          tC%layer_boxes(j) = b
       end do
       kept(k) = j - i0 + 1
    end do
    m = 0
    do k = 1, nk
       i0 = (k - 1) * K_PIECE
       if (m /= i0) then
          do i = 1, kept(k)
             tC%layer_boxes(m + i) = tC%layer_boxes(i0 + i)
          end do
       end if
       m = m + kept(k)
    end do
    tC%n_used = m
  end subroutine TileClip

  !> Merge the per-tile compact parts into C (C is overwritten only here, so it may be the
  !> same object as an input). Large outputs stay multi-part (see merge_max). Returns the
  !> number of output parts.
  integer function TileCommit(parts, np, C, op, all_healed) result(nparts_out)
    type(CompactLayer), intent(inout) :: parts(:)
    integer, intent(in) :: np, op
    type(Layer), intent(inout) :: C
    logical, intent(in) :: all_healed
    integer(int64) :: nout_tot
    integer :: i, st
    logical :: healed
    healed = all_healed
    call ClearLayer(C)
    C%layerState = LAYER_STATE_NONE
    nparts_out = 0
    if (np <= 0) return
    nout_tot = 0
    do i = 1, np
       nout_tot = nout_tot + parts(i)%n
    end do
    if (np == 1 .or. nout_tot <= merge_max()) then
       call CompactMergeParts(parts, np, C%compact, st)
       if (st == 2) error stop 'TileCommit: merged output exceeds 31-bit coordinates'
       call CompactPack(C%compact)
       nparts_out = 1
    else
       ! keep the band parts: merging would need a 12 B/box key transient
       call CompactMove(parts(1), C%compact)
       allocate(C%cextra(np - 1))
       do i = 2, np
          call CompactMove(parts(i), C%cextra(i - 1))
       end do
       nparts_out = np
       if (op == K_BAND_INTERACT) healed = .false.   ! whole boxes may repeat across parts
    end if
    C%is_compact = .true.
    C%compact_state = LAYER_STATE_NONE
    if (healed) C%compact_state = LAYER_STATE_HEAL
  end function TileCommit

  !> C = op(A [, B]) band by band (see module header): TilePlan, then per band TileExtract,
  !> TileApply, TileClip and compact encoding, then TileCommit. ivar: GROW amounts (E N W S);
  !> cval: SIZE amount. A, B and C may be the same layer object: C is written only at the end.
  recursive subroutine BandedRun(A, B, C, op, halo, ivar, cval)
    type(Layer), intent(inout), target :: A
    type(Layer), intent(inout), target, optional :: B
    type(Layer), intent(inout), target :: C
    integer, intent(in) :: op
    integer(int64), intent(in) :: halo
    integer(K_COORDINATE_KIND), intent(in), optional :: ivar(4)
    integer(int64), intent(in), optional :: cval
    integer(int64), allocatable :: edges(:)
    integer(int64) :: ntot, nb, k, lo, hi, nin_max
    type(Layer) :: tA, tB, tC
    type(CompactLayer), allocatable :: parts(:)
    integer :: st, np, nparts_out
    real(real64) :: tp, tband
    logical :: same_ab, all_healed

    same_ab = .false.
    if (present(B)) same_ab = associated(layer_ptr(A), layer_ptr(B))
    ! Heal-once: an unhealed compact input (e.g. a layer straight from the OASIS loader) used to
    ! be re-healed inside every band of every op that reads it (sort + R-tree + certify + tiled
    ! merge, ~30 s per op on MW4x4 diff/poly). Heal it once, band by band, in place; its
    ! compact_state then carries HEAL and every later band inherits it (extract_window).
    if (op /= K_BAND_HEAL .and. op /= K_BAND_GROW .and. heal_once_enabled()) then
       call heal_input_once(A)
       if (present(B) .and. .not. same_ab) call heal_input_once(B)
    end if
    tp = PhaseBegin('band.total')
    ntot = LayerBoxCount(A)
    if (present(B) .and. .not. same_ab) ntot = ntot + LayerBoxCount(B)
    nb = max(1_int64, (ntot + band_target() - 1) / band_target())
    call TilePlan(A, B, nb, edges)
    allocate(parts(nb))
    np = 0
    nin_max = 0
    all_healed = .true.
    ! Box-level selections keep whole A boxes (A must be healed: its decomposition is then
    ! the same in every band); an A box selected in several bands is de-duplicated by the merge.

    do k = 1, nb
       lo = edges(k - 1); hi = edges(k)
       if (hi <= lo) cycle                            ! empty band (repeated quantile)
       tband = PhaseBegin('band.extract')
       if (op == K_BAND_INTERACT) then
          block
            integer(int64) :: lo_own, hi_own, ymin, ymax
            lo_own = lo; hi_own = hi
            if (k == 1) lo_own = -huge(0_int64)
            if (k == nb) hi_own = huge(0_int64)
            call extract_owned(A, lo_own, hi_own, tA, ymin, ymax)
            if (tA%n_used == 0) then
               call ClearLayer(tA)
               call PhaseEnd('band.extract', tband, 0_int64)
               cycle
            end if
            if (present(B)) call TileExtract(B, ymin, ymax, max(halo, 2_int64), tB)
          end block
       else
          call TileExtract(A, lo, hi, halo, tA)
          ! A op A: the second operand is the same window (an empty B would make A ^ A = A)
          if (present(B)) call TileExtract(B, lo, hi, halo, tB)
       end if
       call PhaseEnd('band.extract', tband, tA%n_used + tB%n_used)
       nin_max = max(nin_max, tA%n_used + tB%n_used)
       if (.not. TileApply(op, tA, tB, tC, present(B), ivar, cval)) then
          call ClearLayer(tA)
          call ClearLayer(tB)
          cycle
       end if
       call ClearLayer(tA)
       call ClearLayer(tB)
       if (tC%n_used > 0 .and. .not. LayerHas(tC, LAYER_STATE_HEAL)) all_healed = .false.
       call TileClip(tC, lo, hi, op /= K_BAND_INTERACT)
       if (tC%n_used > 0) then
          np = np + 1
          call CompactEncode(tC%layer_boxes(1:tC%n_used), tC%n_used, parts(np), st, pack=.true.)
          if (st /= 0) then
             write(*,'(A,I0,A)') 'ERROR: banded output cannot be encoded compactly (status ', st, &
                  '); rerun with MAGPARSER_BAND_BOXES=0'
             error stop 'BandedRun: compact encode failed'
          end if
          call CompactPack(parts(np))
       end if
       call ClearLayer(tC)
    end do

    ! commit: only now is C (possibly the same object as A or B) overwritten
    nparts_out = TileCommit(parts, np, C, op, all_healed .and. np > 0)
    write(*,'(A,I0,A,I0,A,I0,A,I0,A,L1)') 'INFO: banded op bands=', nb, ' max_band_inputs=', nin_max, &
         ' parts=', nparts_out, ' output_boxes=', LayerBoxCount(C), ' healed=', all_healed .and. np > 0
    call PhaseEnd('band.total', tp, LayerBoxCount(C))
  end subroutine BandedRun

  !> Boxes of L whose lower edge y1 lies in [lo, hi), whole, into T (a fresh temporary layer).
  !> Every box has exactly one owner band, so per-box results computed band by band are each
  !> produced exactly once. ymin/ymax: the y-extent of the extracted boxes (empty: ymin > ymax).
  subroutine extract_owned(L, lo, hi, T, ymin, ymax)
    type(Layer), intent(in), target :: L
    integer(int64), intent(in) :: lo, hi
    type(Layer), intent(inout) :: T
    integer(int64), intent(out) :: ymin, ymax
    integer(int64) :: k, i, nsel, j, nout, nkeep, y1
    integer(int64), allocatable :: sel(:), cnt(:), base(:)
    integer, allocatable :: selp(:)
    integer :: ip
    type(CompactLayer), pointer :: cp
    type(Box), allocatable :: tmp(:)
    type(Box) :: b
    logical :: healed
    call ClearLayer(T)
    ymin = huge(0_int64); ymax = -huge(0_int64)
    if (L%is_compact) then
       nsel = 0
       do ip = 1, n_parts(L)
          cp => part_of(L, ip)
          do k = 1, cp%nblk
             if (int(cp%blk_mbr(k)%y1, int64) >= hi .or. int(cp%blk_mbr(k)%y2, int64) < lo) cycle
             nsel = nsel + 1
          end do
       end do
       allocate(sel(max(1_int64, nsel)), selp(max(1_int64, nsel)))
       nsel = 0
       do ip = 1, n_parts(L)
          cp => part_of(L, ip)
          do k = 1, cp%nblk
             if (int(cp%blk_mbr(k)%y1, int64) >= hi .or. int(cp%blk_mbr(k)%y2, int64) < lo) cycle
             nsel = nsel + 1
             sel(nsel) = k
             selp(nsel) = ip
          end do
       end do
       allocate(tmp(max(1_int64, nsel * K_CL_BLOCK)), cnt(max(1_int64, nsel)), base(max(1_int64, nsel)))
       !$omp parallel do private(k, i, nout, nkeep, y1, b) reduction(min:ymin) reduction(max:ymax) &
       !$omp   schedule(dynamic, 64)
       do k = 1, nsel
          if (selp(k) == 1) then
             call CompactDecodeBlocks(L%compact, sel(k), sel(k), tmp((k - 1) * K_CL_BLOCK + 1:k * K_CL_BLOCK), nout)
          else
             call CompactDecodeBlocks(L%cextra(selp(k) - 1), sel(k), sel(k), tmp((k - 1) * K_CL_BLOCK + 1:k * K_CL_BLOCK), nout)
          end if
          nkeep = 0
          do i = 1, nout
             b = tmp((k - 1) * K_CL_BLOCK + i)
             y1 = int(b%y1, int64)
             if (y1 < lo .or. y1 >= hi) cycle
             ymin = min(ymin, y1); ymax = max(ymax, int(b%y2, int64))
             nkeep = nkeep + 1
             tmp((k - 1) * K_CL_BLOCK + nkeep) = b
          end do
          cnt(k) = nkeep
       end do
       j = 0
       do k = 1, nsel
          base(k) = j
          j = j + cnt(k)
       end do
       allocate(T%layer_boxes(max(1_int64, j)))
       !$omp parallel do private(k) schedule(static)
       do k = 1, nsel
          if (cnt(k) > 0) T%layer_boxes(base(k) + 1:base(k) + cnt(k)) = &
               tmp((k - 1) * K_CL_BLOCK + 1:(k - 1) * K_CL_BLOCK + cnt(k))
       end do
       T%n_used = j
       healed = iand(L%compact_state, LAYER_STATE_HEAL) /= 0
    else
       j = 0
       !$omp parallel do private(y1) reduction(+:j) reduction(min:ymin) reduction(max:ymax) schedule(static)
       do i = 1, L%n_used
          y1 = int(L%layer_boxes(i)%y1, int64)
          if (y1 < lo .or. y1 >= hi) cycle
          j = j + 1
          ymin = min(ymin, y1); ymax = max(ymax, int(L%layer_boxes(i)%y2, int64))
       end do
       allocate(T%layer_boxes(max(1_int64, j)))
       j = 0
       do i = 1, L%n_used
          y1 = int(L%layer_boxes(i)%y1, int64)
          if (y1 < lo .or. y1 >= hi) cycle
          j = j + 1
          T%layer_boxes(j) = L%layer_boxes(i)
       end do
       T%n_used = j
       healed = LayerHas(L, LAYER_STATE_HEAL)
    end if
    T%n_alloc = size(T%layer_boxes, kind=int64)
    T%layerState = LAYER_STATE_NONE
    if (healed .and. T%n_used > 0) T%layerState = ior(T%layerState, LAYER_STATE_HEAL)
  end subroutine extract_owned

  !> Banded box-level topological selection C = A <topo_op> B (all CalculateTopologicalSelect
  !> relations, including the *_EDGE ops and their NOT_ complements), never expanding A, B or C.
  !>
  !> Each selector decides every A box (or each of its four edges) from the B boxes within one
  !> unit of it (edge ops probe one unit across an edge), and keeps or emits it whole. So the
  !> A boxes are partitioned by *owner band* (the band holding their y1): band k runs the
  !> unchanged CalculateTopologicalSelect on the A boxes it owns against the B boxes meeting
  !> [ymin - halo, ymax + halo] of those A boxes, and encodes the selected boxes as one compact
  !> part. Every A box is decided exactly once against every B box that can affect it, so the
  !> output multiset is exactly the unbanded one (no clipping, no seams). Requires A healed:
  !> the unbanded op would otherwise heal A first and select from the healed boxes.
  !>
  !> Compact encoding drops exact duplicate boxes. If an output has duplicates (inside a band
  !> or across merged bands) the banded result would differ from the unbanded multiset, so
  !> ok = .false. is returned with C untouched and the caller runs the unbanded op.
  subroutine BandedSelect(A, B, C, topo_op, ok)
    type(Layer), intent(inout), target :: A, B, C
    integer(int64), intent(in) :: topo_op
    logical, intent(out) :: ok
    integer(int64), parameter :: K_SEL_HALO = 2
    integer(int64), allocatable :: edges(:)
    integer(int64) :: ntot, nb, k, lo, hi, ymin, ymax, nin_max, nsum, ninp, cap, nbox, i, nmb
    type(Layer) :: tA, tB, tC, tOut
    type(CompactLayer), allocatable :: parts(:), mp(:)
    type(Box), allocatable :: outB(:)
    integer :: st, np, ip, nparts_out, nmp
    real(real64) :: tp
    logical :: is_edge, boxmode, mmode
    ok = .false.
    is_edge = topo_op >= K_TOPO_INSIDE_EDGE .and. topo_op <= K_TOPO_NOT_COINCIDENT_OUTSIDE_EDGE
    tp = PhaseBegin('band.select')
    ntot = LayerBoxCount(A) + LayerBoxCount(B)
    if (is_edge) ntot = ntot + 3 * LayerBoxCount(A)      ! up to 4 edge boxes per A box
    nb = max(1_int64, (ntot + band_target() - 1) / band_target())
    call TilePlan(A, B, nb, edges)
    allocate(parts(nb))
    np = 0; nin_max = 0; nsum = 0; ninp = 0; nbox = 0; nmp = 0
    ! Output form.
    !  set mode     : one compact part per band, merged at the end (the output is a set).
    !  multiset mode: edge selectors emit the shared edge of two abutting boxes once per box, so
    !                 their output (like the unbanded op's) is a multiset, which one de-duplicating
    !                 compact code cannot hold. Each band's output is split into sets by
    !                 multiplicity (level 1 = distinct boxes, level 2 = second copies, ...) and
    !                 every level is kept as its own compact part; the parts are never merged, so
    !                 the layer (concatenation of parts) is the output multiset, at compact size.
    !                 A set-mode op whose band output turns out to hold duplicates switches here.
    !  box mode     : fallback when a part cannot be encoded (coordinates beyond the key range):
    !                 one Box array, capacity |A| (selectors keep a subset of A) or 4|A| (edges).
    mmode = is_edge .and. multiset_parts_enabled()
    boxmode = is_edge .and. .not. mmode
    cap = LayerBoxCount(A)
    if (is_edge) cap = 4 * cap
    if (boxmode) allocate(outB(max(1_int64, cap)))
    do k = 1, nb
       lo = edges(k - 1); hi = edges(k)
       if (k == 1) lo = -huge(0_int64)
       if (k == nb) hi = huge(0_int64)
       if (hi <= lo) cycle
       call extract_owned(A, lo, hi, tA, ymin, ymax)
       if (tA%n_used == 0) then
          call ClearLayer(tA)
          cycle
       end if
       call TileExtract(B, ymin, ymax, K_SEL_HALO, tB)
       nin_max = max(nin_max, tA%n_used + tB%n_used)
       call CalculateTopologicalSelect(tA, tB, tC, topo_op)
       call ClearLayer(tA)
       call ClearLayer(tB)
       if (tC%n_used > 0 .and. .not. (boxmode .or. mmode)) then
          np = np + 1
          call CompactEncode(tC%layer_boxes(1:tC%n_used), tC%n_used, parts(np), st, pack=.true.)
          if (st /= 0) then                                    ! not encodable: box mode
             call CompactRelease(parts(np))
             np = np - 1
             boxmode = .true.
             allocate(outB(max(1_int64, cap)))
             do ip = 1, np
                call CompactDecodeColdInto(parts(ip), outB(nbox + 1:))
                nbox = nbox + parts(ip)%n
                call CompactRelease(parts(ip))
             end do
             np = 0; nsum = 0
          else if (parts(np)%n /= tC%n_used) then              ! duplicates: multiset mode
             call CompactRelease(parts(np))
             np = np - 1
             mmode = .true.
             do ip = 1, np
                call mp_push(mp, nmp, parts(ip))
             end do
             np = 0; nsum = 0
          else
             call CompactPack(parts(np))
             nsum = nsum + parts(np)%n
          end if
       end if
       if (tC%n_used > 0 .and. mmode) then
          call push_multiset(tC%layer_boxes, tC%n_used, mp, nmp, st)
          if (st /= 0) then                                    ! not encodable: box mode
             mmode = .false.; boxmode = .true.
             allocate(outB(max(1_int64, cap)))
             do ip = 1, nmp
                call CompactDecodeColdInto(mp(ip), outB(nbox + 1:))
                nbox = nbox + mp(ip)%n
                call CompactRelease(mp(ip))
             end do
             nmp = 0
          end if
       end if
       if (tC%n_used > 0 .and. boxmode) then
          if (nbox + tC%n_used > cap) error stop 'BandedSelect: output exceeds its bound'
          !$omp parallel do schedule(static)
          do i = 1, tC%n_used
             outB(nbox + i) = tC%layer_boxes(i)
          end do
          nbox = nbox + tC%n_used
       end if
       call ClearLayer(tC)
    end do
    if (mmode) then
       ! multiset as compact parts, marked HEAL like the unbanded op's output
       call ClearLayer(C)
       nmb = 0
       if (nmp > 0) then
          call CompactMove(mp(1), C%compact)
          if (nmp > 1) then
             allocate(C%cextra(nmp - 1))
             do ip = 2, nmp
                call CompactMove(mp(ip), C%cextra(ip - 1))
             end do
          end if
          C%is_compact = .true.
          C%compact_state = LAYER_STATE_HEAL
          C%layerState = LAYER_STATE_NONE
          nmb = LayerBoxCount(C)
       else
          call LayerMark(C, LAYER_STATE_HEAL)
       end if
       ok = .true.
       write(*,'(A,I0,A,I0,A,I0,A,I0)') 'INFO: banded select (multiset parts) bands=', nb, ' max_band_inputs=', &
            nin_max, ' parts=', nmp, ' output_boxes=', nmb
       call PhaseEnd('band.select', tp, nmb)
       return
    end if
    if (boxmode) then
       ! the unbanded op leaves a plain (expanded) layer marked HEAL, duplicates included
       call ClearLayer(C)
       if (nbox > 0) then
          call move_alloc(outB, C%layer_boxes)
          C%n_used = nbox
          C%n_alloc = size(C%layer_boxes, kind=int64)
          C%layerState = LAYER_STATE_HEAL
       else
          if (allocated(outB)) deallocate(outB)
          call LayerMark(C, LAYER_STATE_HEAL)
       end if
       ok = .true.
       write(*,'(A,I0,A,I0,A,I0)') 'INFO: banded select (box output) bands=', nb, ' max_band_inputs=', &
            nin_max, ' output_boxes=', nbox
       call PhaseEnd('band.select', tp, nbox)
       return
    end if
    ! commit into a scratch layer first: C may be A or B, and a merge that drops cross-band
    ! duplicates must leave C untouched for the unbanded fallback
    nparts_out = TileCommit(parts, np, tOut, K_BAND_INTERACT, .true.)
    if (np > 0 .and. LayerBoxCount(tOut) /= nsum) then
       call ClearLayer(tOut)
       call PhaseEnd('band.select', tp, 0_int64)
       write(*,'(A)') 'INFO: banded select fell back to the unbanded op (duplicate boxes across bands)'
       return
    end if
    call ClearLayer(C)
    if (np > 0) then
       call CompactMove(tOut%compact, C%compact)
       if (allocated(tOut%cextra)) call move_parts(tOut, C)
       C%is_compact = .true.
       C%compact_state = LAYER_STATE_HEAL       ! as CalculateTopologicalSelect marks its output
       C%layerState = LAYER_STATE_NONE
       tOut%is_compact = .false.
    else
       call LayerMark(C, LAYER_STATE_HEAL)      ! empty result, as the unbanded op leaves it
    end if
    ok = .true.
    write(*,'(A,I0,A,I0,A,I0,A,I0)') 'INFO: banded select bands=', nb, ' max_band_inputs=', nin_max, &
         ' parts=', nparts_out, ' output_boxes=', LayerBoxCount(C)
    call PhaseEnd('band.select', tp, LayerBoxCount(C))
  end subroutine BandedSelect

  !> MAGPARSER_SELECT_MULTISET=0 restores the Box-array output of multiset (edge) selectors.
  logical function multiset_parts_enabled()
    character(len=8) :: v
    integer :: l, st
    multiset_parts_enabled = .true.
    call get_environment_variable('MAGPARSER_SELECT_MULTISET', v, length=l, status=st)
    if (st == 0 .and. l > 0) multiset_parts_enabled = v(1:1) /= '0'
  end function multiset_parts_enabled

  subroutine mp_push(mp, nmp, part)
    type(CompactLayer), allocatable, intent(inout) :: mp(:)
    integer, intent(inout) :: nmp
    type(CompactLayer), intent(inout) :: part
    type(CompactLayer), allocatable :: grown(:)
    integer :: ip
    if (.not. allocated(mp)) allocate(mp(16))
    if (nmp == size(mp)) then
       allocate(grown(2 * size(mp)))
       do ip = 1, nmp
          call CompactMove(mp(ip), grown(ip))
       end do
       call move_alloc(grown, mp)
    end if
    nmp = nmp + 1
    call CompactMove(part, mp(nmp))
  end subroutine mp_push

  !> Append the multiset bx(1:n) to the part list as sets by multiplicity: encode (the code keeps
  !> each distinct box once), then sort the keys and carry every repeated occurrence to the next
  !> level, until a level has no duplicates. st /= 0: some level could not be encoded (the parts
  !> already pushed for bx stay in the list; the caller folds everything back into Boxes, and
  !> then needs all of bx, so on failure the levels of bx are removed again).
  subroutine push_multiset(bx, n, mp, nmp, st)
    type(Box), intent(in) :: bx(:)
    integer(int64), intent(in) :: n
    type(CompactLayer), allocatable, intent(inout) :: mp(:)
    integer, intent(inout) :: nmp
    integer, intent(out) :: st
    type(Box), allocatable :: work(:), rest(:)
    integer(int64), allocatable :: keys(:)
    integer(int32), allocatable :: idx(:), sids(:)
    type(CompactLayer) :: P
    integer(int64) :: m, j, r, p0, p1, q
    integer(int32) :: iv
    integer :: nmp0, ip
    nmp0 = nmp
    st = 0
    ! one encode and sort for all levels (fails over to the loop below only for wide layouts)
    block
      type(CompactLayer), allocatable :: lv(:)
      integer :: nlev, L
      call CompactEncodeLevels(bx(1:n), n, lv, nlev, st)
      if (st == 0) then
         do L = 1, nlev
            call CompactPack(lv(L))
            call mp_push(mp, nmp, lv(L))
         end do
         return
      end if
      if (allocated(lv)) deallocate(lv)
      if (st /= 4) return
      st = 0
    end block
    allocate(work(n))
    !$omp parallel do schedule(static)
    do j = 1, n
       work(j) = bx(j)
    end do
    m = n
    do while (m > 0)
       call CompactEncode(work(1:m), m, P, st)
       if (st /= 0) then
          call CompactRelease(P)
          do ip = nmp0 + 1, nmp
             call CompactRelease(mp(ip))
          end do
          nmp = nmp0
          return
       end if
       if (P%n == m) then
          call CompactPack(P)
          call mp_push(mp, nmp, P)
          exit
       end if
       allocate(keys(m), idx(m), sids(m))
       !$omp parallel do schedule(static)
       do j = 1, m
          call CompactKeySidOf(P, work(j), keys(j), sids(j))
          idx(j) = int(j, int32)
       end do
       call CompactSortPairs(keys, idx, m)
       if (P%wide) then
          ! Secondary sort of equal-Morton runs by shape id so exact duplicates are adjacent
          p0 = 1
          do while (p0 <= m)
             p1 = p0
             do while (p1 < m)
                if (keys(p1 + 1) /= keys(p0)) exit
                p1 = p1 + 1
             end do
             do q = p0 + 1, p1
                iv = idx(q); j = q - 1
                do while (j >= p0)
                   if (sids(idx(j)) <= sids(iv)) exit
                   idx(j + 1) = idx(j); j = j - 1
                end do
                idx(j + 1) = iv
             end do
             p0 = p1 + 1
          end do
       end if
       call CompactPack(P)
       call mp_push(mp, nmp, P)
       r = 0
       do j = 2, m
          if (keys(j) == keys(j - 1) .and. sids(idx(j)) == sids(idx(j - 1))) r = r + 1
       end do
       allocate(rest(r))
       r = 0
       do j = 2, m
          if (keys(j) /= keys(j - 1) .or. sids(idx(j)) /= sids(idx(j - 1))) cycle
          r = r + 1
          rest(r) = work(idx(j))
       end do
       deallocate(keys, idx, sids)
       call move_alloc(rest, work)
       m = r
    end do
  end subroutine push_multiset


  !=========================================================================== orbit execution
  !> Translation-orbit execution of a box-level selector, C = A <topo_op> B.
  !>
  !> Arrayed designs (a die stepped nx x ny times, a repeated macro) are unions of translates:
  !> A = U_c (A_0 + t_c), B = U_c (B_0 + t_c). Every selector is translation-equivariant and
  !> decides each A box from the B boxes within 2 units of it, so if the copies are more than
  !> 4 units apart, C = U_c (C_0 + t_c) with C_0 = A_0 <topo_op> B_0: the kernel runs on one
  !> copy (1/ncell of the data) and the result is replicated, with exactly the unbanded multiset.
  !>
  !> 1. cells: x and y coverage histograms of A u B with every box padded by 2 units; empty bins
  !>    are gaps no box comes within 2 units of. Gaps at least half as long as the longest one
  !>    are cut lines, so cells are separated by > 4 units.
  !> 2. t_c = (min x1, min y1) of cell c minus that of cell 1 (over A u B).
  !> 3. proof of the orbit structure, exact: the compact code of (A_c - t_c) must equal the code
  !>    of A_1 for every c (same for B). The code is a deterministic, lossless function of the box
  !>    set, so equal codes mean equal sets; duplicates are rejected (no multiset ambiguity).
  !> 4. C_1 is computed by the unchanged CalculateTopologicalSelect; each translate C_1 + t_c is
  !>    encoded as one compact part. Copies cannot share an output box (cells are apart).
  !> Anything else (one cell, unequal cells, duplicates) returns ok = .false. with C untouched.
  !>
  !> band_op present (K_BAND_OR / AND / NOT / FRAMENOT / BOOSTNOT / XOR): the Boolean C = A op B by
  !> the same steps. A Boolean is decided point by point, so the cells of A u B need only be apart;
  !> the kernel is TileApply on cell 1, as a band would run it, and C is left unhealed like a
  !> banded result (the kernels are called without their output pass). Both operands must be healed
  !> by the caller: the proof compares box sets without duplicates.
  subroutine OrbitSelect(A, B, C, topo_op, ok, band_op)
    type(Layer), intent(inout), target :: A, B, C
    integer(int64), intent(in) :: topo_op
    logical, intent(out) :: ok
    integer, intent(in), optional :: band_op
    integer :: kop, verdict
    logical :: ran, direct
    character(len=7) :: what
    type(Box), allocatable :: out(:)
    integer(int64), parameter :: NBIN = 4194304_int64, PAD = 2
    integer(int64) :: xlo, xhi, ylo, yhi, x2lo, x2hi, y2lo, y2hi, wx, wy, nsum, i
    integer(int64), allocatable :: covx(:), covy(:), cutx(:), cuty(:)
    integer(int64), allocatable :: mnx(:), mny(:), cntA(:), cntB(:), tx(:), ty(:)
    integer :: ncx, ncy, ncell, ic, st, np, nparts_out
    type(Layer) :: tA, tB, tC, tT, tOut
    type(CompactLayer) :: refA, refB, enc
    type(CompactLayer), allocatable :: parts(:)
    real(real64) :: tp
    character(len=48) :: why
    ok = .false.
    if (.not. orbit_enabled()) return
    if (LayerBoxCount(A) + LayerBoxCount(B) < orbit_min_boxes()) return
    if (LayerBoxCount(A) == 0 .or. LayerBoxCount(B) == 0) return
    tp = PhaseBegin('orbit.select')
    why = ''
    kop = K_BAND_INTERACT; what = 'select'
    if (present(band_op)) then
       kop = band_op; what = 'boolean'
    end if
    call layer_bounds(A, xlo, xhi, ylo, yhi)
    call layer_bounds(B, x2lo, x2hi, y2lo, y2hi)
    xlo = min(xlo, x2lo) - PAD; xhi = max(xhi, x2hi) + PAD
    ylo = min(ylo, y2lo) - PAD; yhi = max(yhi, y2hi) + PAD
    wx = (xhi - xlo) / NBIN + 1; wy = (yhi - ylo) / NBIN + 1
    allocate(covx(0:NBIN + 1), covy(0:NBIN + 1))
    covx = 0; covy = 0
    call orbit_scan(A, 1, xlo, wx, ylo, wy, covx, covy)
    call orbit_scan(B, 1, xlo, wx, ylo, wy, covx, covy)
    call gap_cuts(covx, NBIN, xlo, wx, cutx)
    call gap_cuts(covy, NBIN, ylo, wy, cuty)
    deallocate(covx, covy)
    ncx = size(cutx) + 1; ncy = size(cuty) + 1; ncell = ncx * ncy
    if (ncell < 2 .or. ncell > 4096) then
       why = 'one cell'
       goto 900
    end if
    allocate(mnx(ncell), mny(ncell), cntA(ncell), cntB(ncell), tx(ncell), ty(ncell))
    mnx = huge(0_int64); mny = huge(0_int64); cntA = 0; cntB = 0
    call orbit_stats(A, cutx, cuty, mnx, mny, cntA)
    call orbit_stats(B, cutx, cuty, mnx, mny, cntB)
    if (cntA(1) == 0 .or. any(cntA /= cntA(1)) .or. any(cntB /= cntB(1))) then
       why = 'cells differ in box count'
       goto 900
    end if
    tx = mnx - mnx(1); ty = mny - mny(1)
    ! expanded operands: one pass over each layer, the cells compared as sorted box lists
    direct = .not. (A%is_compact .or. B%is_compact)
    if (direct) then
       call orbit_prove(A, cutx, cuty, cntA(1), tx, ty, tA, verdict)
       if (verdict == 1) why = 'A cells are not translates'
       if (verdict == 0) then
          call orbit_prove(B, cutx, cuty, cntB(1), tx, ty, tB, verdict)
          if (verdict == 1) why = 'B cells are not translates'
       end if
       if (verdict == 1) goto 800
       if (verdict == 0) goto 700
       direct = .false.                                 ! two boxes with one lower left corner: by codes
       call ClearLayer(tA); call ClearLayer(tB)
    end if
    ! cell 1 operands and their codes
    call extract_cell(A, cutx, cuty, 1, 0_int64, 0_int64, tA)
    call extract_cell(B, cutx, cuty, 1, 0_int64, 0_int64, tB)
    call CompactEncode(tA%layer_boxes(1:tA%n_used), tA%n_used, refA, st)
    if (st /= 0 .or. refA%n /= tA%n_used) then
       why = 'A cell not encodable or has duplicates'
       goto 800
    end if
    call CompactEncode(tB%layer_boxes(1:tB%n_used), tB%n_used, refB, st)
    if (st /= 0 .or. refB%n /= tB%n_used) then
       why = 'B cell not encodable or has duplicates'
       goto 800
    end if
    do ic = 2, ncell
       call extract_cell(A, cutx, cuty, ic, tx(ic), ty(ic), tT)
       call CompactEncode(tT%layer_boxes(1:tT%n_used), tT%n_used, enc, st)
       call ClearLayer(tT)
       if (st /= 0 .or. .not. same_code(enc, refA)) then
          why = 'A cells are not translates'
          goto 800
       end if
       call extract_cell(B, cutx, cuty, ic, tx(ic), ty(ic), tT)
       call CompactEncode(tT%layer_boxes(1:tT%n_used), tT%n_used, enc, st)
       call ClearLayer(tT)
       if (st /= 0 .or. .not. same_code(enc, refB)) then
          why = 'B cells are not translates'
          goto 800
       end if
    end do
    call CompactRelease(enc); call CompactRelease(refA); call CompactRelease(refB)
700 continue
    ! one copy of the work
    if (present(band_op)) then
       ran = TileApply(kop, tA, tB, tC, .true.)
       if (.not. ran) call ClearLayer(tC)
    else
       call CalculateTopologicalSelect(tA, tB, tC, topo_op)
    end if
    call ClearLayer(tA); call ClearLayer(tB)
    if (direct) then                                    ! expanded operands: an expanded result
       nsum = tC%n_used
       allocate(out(max(1_int64, nsum * ncell)))
       !$omp parallel do collapse(2) schedule(static) private(i)
       do ic = 1, ncell
          do i = 1, nsum
             out((ic - 1) * nsum + i) = shifted(tC%layer_boxes(i), -tx(ic), -ty(ic))
          end do
       end do
       call ClearLayer(tC); call ClearLayer(C)
       call move_alloc(out, C%layer_boxes)
       C%n_used = nsum * ncell; C%n_alloc = size(C%layer_boxes, kind=int64)
       C%layerState = LAYER_STATE_NONE
       if (.not. present(band_op) .or. nsum == 0) call LayerMark(C, LAYER_STATE_HEAL)
       nparts_out = 1
       goto 750
    end if
    allocate(parts(ncell))
    np = 0; nsum = 0
    if (tC%n_used > 0) then
       allocate(tT%layer_boxes(tC%n_used))
       do ic = 1, ncell
          !$omp parallel do schedule(static)
          do i = 1, tC%n_used
             tT%layer_boxes(i)%x1 = int(tC%layer_boxes(i)%x1 + tx(ic), K_COORDINATE_KIND)
             tT%layer_boxes(i)%x2 = int(tC%layer_boxes(i)%x2 + tx(ic), K_COORDINATE_KIND)
             tT%layer_boxes(i)%y1 = int(tC%layer_boxes(i)%y1 + ty(ic), K_COORDINATE_KIND)
             tT%layer_boxes(i)%y2 = int(tC%layer_boxes(i)%y2 + ty(ic), K_COORDINATE_KIND)
          end do
          np = np + 1
          call CompactEncode(tT%layer_boxes(1:tC%n_used), tC%n_used, parts(np), st, pack=.true.)
          if (st /= 0 .or. parts(np)%n /= tC%n_used) then
             call ClearLayer(tT); call ClearLayer(tC)
             do st = 1, np
                call CompactRelease(parts(st))
             end do
             why = 'output has duplicates'
             goto 900
          end if
          call CompactPack(parts(np))
          nsum = nsum + parts(np)%n
       end do
       call ClearLayer(tT)
    end if
    call ClearLayer(tC)
    nparts_out = TileCommit(parts, np, tOut, kop, .true.)
    if (np > 0 .and. LayerBoxCount(tOut) /= nsum) then
       call ClearLayer(tOut)
       why = 'output has duplicates'
       goto 900
    end if
    call ClearLayer(C)
    if (np > 0) then
       call CompactMove(tOut%compact, C%compact)
       if (allocated(tOut%cextra)) call move_parts(tOut, C)
       C%is_compact = .true.
       C%compact_state = LAYER_STATE_HEAL       ! as CalculateTopologicalSelect marks its output
       if (present(band_op)) C%compact_state = LAYER_STATE_NONE   ! as a banded Boolean: healed downstream
       C%layerState = LAYER_STATE_NONE
       tOut%is_compact = .false.
    else
       call LayerMark(C, LAYER_STATE_HEAL)
    end if
750 continue
    ok = .true.
    write(*,'(A,I0,A,I0,A,I0,A,I0,A,I0,A,I0)') 'INFO: orbit '//trim(what)//' cells=', ncx, 'x', ncy, &
         ' boxes_per_cell A=', cntA(1), ' B=', cntB(1), ' parts=', nparts_out, ' output_boxes=', LayerBoxCount(C)
    call PhaseEnd('orbit.select', tp, LayerBoxCount(C))
    return
800 continue
    call CompactRelease(enc); call CompactRelease(refA); call CompactRelease(refB)
    call ClearLayer(tA); call ClearLayer(tB)
900 continue
    write(*,'(A,A)') 'INFO: orbit '//trim(what)//' not applicable: ', trim(why)
    call PhaseEnd('orbit.select', tp, 0_int64)
  end subroutine OrbitSelect

  !> MAGPARSER_ORBIT=1: orbit execution is tried (callers skip their own set-up otherwise)
  logical function OrbitEnabled()
    OrbitEnabled = orbit_enabled()
  end function OrbitEnabled

  logical function orbit_enabled()
    character(len=8) :: v
    integer :: l, st
    !> off by default (MAGPARSER_ORBIT=1 enables): the premise only holds when every upstream op
    !> decomposed the copies identically, which the bbox-relative frame grids (load-time heal,
    !> CalculateFrameFunction*) and banded ops do not guarantee; a failed proof costs two scans
    orbit_enabled = .false.
    call get_environment_variable('MAGPARSER_ORBIT', v, length=l, status=st)
    if (st == 0 .and. l > 0) orbit_enabled = v(1:1) == '1'
  end function orbit_enabled

  !> MAGPARSER_ORBIT_MIN_BOXES (default 4M): |A| + |B| below this run the usual paths.
  integer(int64) function orbit_min_boxes()
    character(len=32) :: v
    integer :: l, st, ios
    orbit_min_boxes = 4000000_int64
    call get_environment_variable('MAGPARSER_ORBIT_MIN_BOXES', v, length=l, status=st)
    if (st == 0 .and. l > 0) then
       read(v, *, iostat=ios) orbit_min_boxes
       if (ios /= 0) orbit_min_boxes = 4000000_int64
    end if
  end function orbit_min_boxes

  subroutine layer_bounds(L, xlo, xhi, ylo, yhi)
    type(Layer), intent(in), target :: L
    integer(int64), intent(out) :: xlo, xhi, ylo, yhi
    type(CompactLayer), pointer :: cp
    integer(int64) :: k
    integer :: ip
    xlo = huge(0_int64); ylo = huge(0_int64); xhi = -huge(0_int64); yhi = -huge(0_int64)
    if (L%is_compact) then
       do ip = 1, n_parts(L)
          cp => part_of(L, ip)
          do k = 1, cp%nblk
             xlo = min(xlo, int(cp%blk_mbr(k)%x1, int64)); xhi = max(xhi, int(cp%blk_mbr(k)%x2, int64))
             ylo = min(ylo, int(cp%blk_mbr(k)%y1, int64)); yhi = max(yhi, int(cp%blk_mbr(k)%y2, int64))
          end do
       end do
    else
       !$omp parallel do reduction(min:xlo,ylo) reduction(max:xhi,yhi) schedule(static)
       do k = 1, L%n_used
          xlo = min(xlo, int(L%layer_boxes(k)%x1, int64)); xhi = max(xhi, int(L%layer_boxes(k)%x2, int64))
          ylo = min(ylo, int(L%layer_boxes(k)%y1, int64)); yhi = max(yhi, int(L%layer_boxes(k)%y2, int64))
       end do
    end if
  end subroutine layer_bounds

  !> Visit every box of L (compact blocks decoded one at a time, in parallel).
  !> mode 1: add the padded x / y extent of each box to the difference arrays covx / covy.
  subroutine orbit_scan(L, mode, xlo, wx, ylo, wy, covx, covy)
    type(Layer), intent(in), target :: L
    integer, intent(in) :: mode
    integer(int64), intent(in) :: xlo, wx, ylo, wy
    integer(int64), intent(inout) :: covx(0:), covy(0:)
    type(CompactLayer), pointer :: cp
    type(Box) :: buf(K_CL_BLOCK)
    integer(int64) :: k, i, nout
    integer :: ip
    if (L%is_compact) then
       do ip = 1, n_parts(L)
          cp => part_of(L, ip)
          !$omp parallel do private(buf, nout, i) schedule(dynamic, 256)
          do k = 1, cp%nblk
             call CompactDecodeBlocks(cp, k, k, buf, nout)
             do i = 1, nout
                call cov_add(buf(i), xlo, wx, ylo, wy, covx, covy)
             end do
          end do
       end do
    else
       !$omp parallel do schedule(static)
       do i = 1, L%n_used
          call cov_add(L%layer_boxes(i), xlo, wx, ylo, wy, covx, covy)
       end do
    end if
    if (mode < 0) return
  end subroutine orbit_scan

  subroutine cov_add(b, xlo, wx, ylo, wy, covx, covy)
    type(Box), intent(in) :: b
    integer(int64), intent(in) :: xlo, wx, ylo, wy
    integer(int64), intent(inout) :: covx(0:), covy(0:)
    integer(int64), parameter :: PAD = 2
    integer(int64) :: b0, b1
    b0 = (int(b%x1, int64) - PAD - xlo) / wx; b1 = (int(b%x2, int64) + PAD - xlo) / wx + 1
    !$omp atomic update
    covx(b0) = covx(b0) + 1
    !$omp atomic update
    covx(b1) = covx(b1) - 1
    b0 = (int(b%y1, int64) - PAD - ylo) / wy; b1 = (int(b%y2, int64) + PAD - ylo) / wy + 1
    !$omp atomic update
    covy(b0) = covy(b0) + 1
    !$omp atomic update
    covy(b1) = covy(b1) - 1
  end subroutine cov_add

  !> Cut lines from a coverage difference array: the middle of every run of empty bins whose
  !> length is at least half of the longest interior run (runs touching either end ignored).
  subroutine gap_cuts(cov, nbin, lo, w, cuts)
    integer(int64), intent(inout) :: cov(0:)
    integer(int64), intent(in) :: nbin, lo, w
    integer(int64), allocatable, intent(out) :: cuts(:)
    integer(int64) :: k, run0, rmax, first, last, n, pass
    do k = 1, nbin + 1
       cov(k) = cov(k) + cov(k - 1)
    end do
    first = -1; last = -1
    do k = 0, nbin
       if (cov(k) > 0) then
          if (first < 0) first = k
          last = k
       end if
    end do
    rmax = 0; n = 0
    allocate(cuts(0))
    if (first < 0) return
    ! pass 1: longest interior run of empty bins; pass 2: count; pass 3: record the cuts
    do pass = 1, 3
       if (pass == 3) then
          deallocate(cuts)
          allocate(cuts(n))
       end if
       n = 0; run0 = -1
       do k = first, last
          if (cov(k) == 0) then
             if (run0 < 0) run0 = k
          else if (run0 >= 0) then
             if (pass == 1) then
                rmax = max(rmax, k - run0)
             else if (2 * (k - run0) >= rmax .and. k - run0 >= 3) then
                n = n + 1
                if (pass == 3) cuts(n) = lo + (run0 + (k - run0) / 2) * w   ! start of an empty bin
             end if
             run0 = -1
          end if
       end do
    end do
  end subroutine gap_cuts

  pure integer function cell_of(b, cutx, cuty)
    type(Box), intent(in) :: b
    integer(int64), intent(in) :: cutx(:), cuty(:)
    integer :: ix, iy, lo, hi, mid, nx, ny
    integer(int64) :: x1, y1
    ! Half-open cells [cut(i-1), cut(i)), matching blk_off_cell exactly.
    x1 = int(b%x1, int64); y1 = int(b%y1, int64)
    nx = size(cutx)
    lo = 1; hi = nx + 1
    do while (lo < hi)
       mid = (lo + hi) / 2
       if (cutx(mid) <= x1) then
          lo = mid + 1
       else
          hi = mid
       end if
    end do
    ix = lo
    ny = size(cuty)
    lo = 1; hi = ny + 1
    do while (lo < hi)
       mid = (lo + hi) / 2
       if (cuty(mid) <= y1) then
          lo = mid + 1
       else
          hi = mid
       end if
    end do
    iy = lo
    cell_of = (iy - 1) * (nx + 1) + ix
  end function cell_of

  !> Per cell: min x1, min y1 (folded into mnx / mny) and box count of L.
  subroutine orbit_stats(L, cutx, cuty, mnx, mny, cnt)
    type(Layer), intent(in), target :: L
    integer(int64), intent(in) :: cutx(:), cuty(:)
    integer(int64), intent(inout) :: mnx(:), mny(:), cnt(:)
    type(Box) :: buf(K_CL_BLOCK)
    integer(int64), allocatable :: lx(:), ly(:), lc(:)
    integer(int64) :: k, i, nout, nblk_p
    integer :: ip, c, nc, np
    nc = size(mnx)
    np = n_parts(L)
    !$omp parallel private(lx, ly, lc, buf, nout, i, c, ip, k, nblk_p)
    allocate(lx(nc), ly(nc), lc(nc))
    lx = huge(0_int64); ly = huge(0_int64); lc = 0
    if (L%is_compact) then
       do ip = 1, np
          if (ip == 1) then
             nblk_p = L%compact%nblk
          else
             nblk_p = L%cextra(ip - 1)%nblk
          end if
          !$omp do schedule(dynamic, 256)
          do k = 1, nblk_p
             if (ip == 1) then
                call CompactDecodeBlocks(L%compact, k, k, buf, nout)
             else
                call CompactDecodeBlocks(L%cextra(ip - 1), k, k, buf, nout)
             end if
             do i = 1, nout
                c = cell_of(buf(i), cutx, cuty)
                lx(c) = min(lx(c), int(buf(i)%x1, int64)); ly(c) = min(ly(c), int(buf(i)%y1, int64))
                lc(c) = lc(c) + 1
             end do
          end do
          !$omp end do
       end do
    else
       !$omp do schedule(static)
       do i = 1, L%n_used
          c = cell_of(L%layer_boxes(i), cutx, cuty)
          lx(c) = min(lx(c), int(L%layer_boxes(i)%x1, int64)); ly(c) = min(ly(c), int(L%layer_boxes(i)%y1, int64))
          lc(c) = lc(c) + 1
       end do
       !$omp end do
    end if
    !$omp critical (orbit_stats_merge)
    mnx = min(mnx, lx); mny = min(mny, ly); cnt = cnt + lc
    !$omp end critical (orbit_stats_merge)
    deallocate(lx, ly, lc)
    !$omp end parallel
  end subroutine orbit_stats

  !> Orbit proof of an expanded layer in one pass: its boxes go to their cells, every cell is moved
  !> by -(tx, ty) and sorted by lower left corner, and is compared box by box with cell 1. Every
  !> cell holds nc boxes (checked by the caller). verdict 0: all cells are translates of cell 1,
  !> which is in T; 1: not; 2: a cell has two boxes with one lower left corner (overlapping or
  !> duplicate boxes, never in a healed layer), the order is not unique and nothing is decided.
  subroutine orbit_prove(L, cutx, cuty, nc, tx, ty, T, verdict)
    type(Layer), intent(in) :: L
    integer(int64), intent(in) :: cutx(:), cuty(:), nc, tx(:), ty(:)
    type(Layer), intent(inout) :: T
    integer, intent(out) :: verdict
    type(Box), allocatable :: cb(:), ref(:)
    integer(int64), allocatable :: key(:), idx(:), pos(:, :)
    integer(int64) :: i, m, lo, hi, s
    integer :: c, ncell, th, nth, k
    type(Box) :: b, r
    logical :: tie, diff
    call ClearLayer(T)
    verdict = 0
    ncell = size(tx)
    allocate(T%layer_boxes(max(1_int64, nc)))
    T%n_used = 0; T%n_alloc = size(T%layer_boxes, kind=int64); T%layerState = LAYER_STATE_NONE
    if (nc == 0) return
    nth = omp_get_max_threads()
    allocate(cb(nc * ncell), pos(ncell, 0:nth))
    pos = 0
    !$omp parallel num_threads(nth) private(th, lo, hi, i, c, m)
    th = omp_get_thread_num()
    lo = L%n_used * th / omp_get_num_threads() + 1; hi = L%n_used * (th + 1) / omp_get_num_threads()
    do i = lo, hi
       c = cell_of(L%layer_boxes(i), cutx, cuty)
       pos(c, th + 1) = pos(c, th + 1) + 1
    end do
    !$omp barrier
    !$omp single
    do c = 1, ncell
       pos(c, 0) = (c - 1) * nc
       do k = 1, nth
          pos(c, k) = pos(c, k) + pos(c, k - 1)
       end do
    end do
    !$omp end single
    do i = lo, hi
       c = cell_of(L%layer_boxes(i), cutx, cuty)
       m = pos(c, th) + 1; pos(c, th) = m
       cb(m) = shifted(L%layer_boxes(i), tx(c), ty(c))
    end do
    !$omp end parallel
    deallocate(pos)
    allocate(ref(nc))
    tie = .false.; diff = .false.
    call sorted_cell(1, ref, tie)
    if (.not. tie) then
       !$omp parallel private(key, idx, i, m, s, b, r) reduction(.or.:tie, diff)
       allocate(key(nc), idx(nc))
       !$omp do schedule(dynamic, 1)
       do c = 2, ncell
          s = (c - 1) * nc
          do i = 1, nc
             key(i) = orbit_key(cb(s + i))
             idx(i) = i
          end do
          call sort_by_key(key, idx, nc)
          do i = 1, nc
             if (i > 1) then
                if (key(i) == key(i - 1)) tie = .true.
             end if
             b = cb(s + idx(i)); r = ref(i)
             if (b%x1 /= r%x1 .or. b%y1 /= r%y1 .or. b%x2 /= r%x2 .or. b%y2 /= r%y2) diff = .true.
          end do
       end do
       !$omp end do
       deallocate(key, idx)
       !$omp end parallel
    end if
    if (tie) then
       verdict = 2
    else if (diff) then
       verdict = 1
    end if
    if (verdict /= 0) return
    T%layer_boxes(1:nc) = ref
    T%n_used = nc
    if (LayerHas(L, LAYER_STATE_HEAL)) T%layerState = ior(T%layerState, LAYER_STATE_HEAL)
  contains
    subroutine sorted_cell(cell, v, has_tie)
      integer, intent(in) :: cell
      type(Box), intent(out) :: v(:)
      logical, intent(inout) :: has_tie
      integer(int64), allocatable :: ky(:), ix(:)
      integer(int64) :: q, o
      allocate(ky(nc), ix(nc))
      o = (cell - 1) * nc
      do q = 1, nc
         ky(q) = orbit_key(cb(o + q)); ix(q) = q
      end do
      call sort_by_key(ky, ix, nc)
      do q = 1, nc
         if (q > 1) then
            if (ky(q) == ky(q - 1)) has_tie = .true.
         end if
         v(q) = cb(o + ix(q))
      end do
    end subroutine sorted_cell
  end subroutine orbit_prove

  !> (y1, x1) of a box as one ordered 64-bit key: y1 in the high half (signed), x1 + 2**31 in the low
  pure integer(int64) function orbit_key(b)
    type(Box), intent(in) :: b
    orbit_key = ior(shiftl(int(b%y1, int64), 32), int(b%x1, int64) + 2147483648_int64)
  end function orbit_key

  !> Boxes of L in cell c, translated by (-dx, -dy), into T (HEAL carried from L).
  subroutine extract_cell(L, cutx, cuty, c, dx, dy, T)
    type(Layer), intent(in), target :: L
    integer(int64), intent(in) :: cutx(:), cuty(:), dx, dy
    integer, intent(in) :: c
    type(Layer), intent(inout) :: T
    type(CompactLayer), pointer :: cp
    integer(int64) :: k, i, j, nout, cxlo, cxhi, cylo, cyhi, nsel, nkeep
    integer(int64), allocatable :: sel(:), cnt(:), base(:)
    integer, allocatable :: selp(:)
    type(Box), allocatable :: tmp(:)
    integer :: ip, ix, iy
    logical :: healed
    call ClearLayer(T)
    ix = mod(c - 1, size(cutx) + 1) + 1; iy = (c - 1) / (size(cutx) + 1) + 1
    cxlo = -huge(0_int64); cxhi = huge(0_int64); cylo = -huge(0_int64); cyhi = huge(0_int64)
    if (ix > 1) cxlo = cutx(ix - 1)
    if (ix <= size(cutx)) cxhi = cutx(ix)
    if (iy > 1) cylo = cuty(iy - 1)
    if (iy <= size(cuty)) cyhi = cuty(iy)
    if (L%is_compact) then
       nsel = 0
       do ip = 1, n_parts(L)
          cp => part_of(L, ip)
          do k = 1, cp%nblk
             if (blk_off_cell(cp%blk_mbr(k), cxlo, cxhi, cylo, cyhi)) cycle
             nsel = nsel + 1
          end do
       end do
       allocate(sel(max(1_int64, nsel)), selp(max(1_int64, nsel)))
       nsel = 0
       do ip = 1, n_parts(L)
          cp => part_of(L, ip)
          do k = 1, cp%nblk
             if (blk_off_cell(cp%blk_mbr(k), cxlo, cxhi, cylo, cyhi)) cycle
             nsel = nsel + 1
             sel(nsel) = k; selp(nsel) = ip
          end do
       end do
       allocate(tmp(max(1_int64, nsel * K_CL_BLOCK)), cnt(max(1_int64, nsel)), base(max(1_int64, nsel)))
       !$omp parallel do private(i, nout, nkeep) schedule(dynamic, 64)
       do k = 1, nsel
          if (selp(k) == 1) then
             call CompactDecodeBlocks(L%compact, sel(k), sel(k), tmp((k - 1) * K_CL_BLOCK + 1:k * K_CL_BLOCK), nout)
          else
             call CompactDecodeBlocks(L%cextra(selp(k) - 1), sel(k), sel(k), tmp((k - 1) * K_CL_BLOCK + 1:k * K_CL_BLOCK), nout)
          end if
          nkeep = 0
          do i = 1, nout
             if (cell_of(tmp((k - 1) * K_CL_BLOCK + i), cutx, cuty) /= c) cycle
             nkeep = nkeep + 1
             tmp((k - 1) * K_CL_BLOCK + nkeep) = tmp((k - 1) * K_CL_BLOCK + i)
          end do
          cnt(k) = nkeep
       end do
       j = 0
       do k = 1, nsel
          base(k) = j
          j = j + cnt(k)
       end do
       allocate(T%layer_boxes(max(1_int64, j)))
       !$omp parallel do private(i) schedule(dynamic, 64)
       do k = 1, nsel
          do i = 1, cnt(k)
             T%layer_boxes(base(k) + i) = shifted(tmp((k - 1) * K_CL_BLOCK + i), dx, dy)
          end do
       end do
       T%n_used = j
       healed = iand(L%compact_state, LAYER_STATE_HEAL) /= 0
    else
       j = 0
       !$omp parallel do reduction(+:j) schedule(static)
       do i = 1, L%n_used
          if (cell_of(L%layer_boxes(i), cutx, cuty) == c) j = j + 1
       end do
       allocate(T%layer_boxes(max(1_int64, j)))
       j = 0
       do i = 1, L%n_used
          if (cell_of(L%layer_boxes(i), cutx, cuty) /= c) cycle
          j = j + 1
          T%layer_boxes(j) = shifted(L%layer_boxes(i), dx, dy)
       end do
       T%n_used = j
       healed = LayerHas(L, LAYER_STATE_HEAL)
    end if
    T%n_alloc = size(T%layer_boxes, kind=int64)
    T%layerState = LAYER_STATE_NONE
    if (healed .and. T%n_used > 0) T%layerState = ior(T%layerState, LAYER_STATE_HEAL)
  end subroutine extract_cell

  pure logical function blk_off_cell(m, cxlo, cxhi, cylo, cyhi)
    type(Box), intent(in) :: m
    integer(int64), intent(in) :: cxlo, cxhi, cylo, cyhi
    ! a box belongs to the cell holding its (x1, y1); the block can hold one iff its MBR's
    ! x1 range [m%x1, m%x2] meets [cxlo, cxhi) and likewise in y
    blk_off_cell = int(m%x2, int64) < cxlo .or. int(m%x1, int64) >= cxhi .or. &
                   int(m%y2, int64) < cylo .or. int(m%y1, int64) >= cyhi
  end function blk_off_cell

  pure type(Box) function shifted(b, dx, dy)
    type(Box), intent(in) :: b
    integer(int64), intent(in) :: dx, dy
    shifted = b
    shifted%x1 = int(int(b%x1, int64) - dx, K_COORDINATE_KIND)
    shifted%x2 = int(int(b%x2, int64) - dx, K_COORDINATE_KIND)
    shifted%y1 = int(int(b%y1, int64) - dy, K_COORDINATE_KIND)
    shifted%y2 = int(int(b%y2, int64) - dy, K_COORDINATE_KIND)
  end function shifted

  !> Equal compact codes <=> equal box sets (the code is a deterministic lossless function of
  !> the set; a false "different" only costs the fallback).
  logical function same_code(p, q)
    type(CompactLayer), intent(in) :: p, q
    same_code = .false.
    if (p%n /= q%n .or. p%n_input /= q%n_input .or. p%ox /= q%ox .or. p%oy /= q%oy) return
    if (p%grid /= q%grid .or. p%cbits /= q%cbits .or. p%sbits /= q%sbits) return
    if (p%wide .neqv. q%wide) return
    if (.not. (allocated(p%keys) .and. allocated(q%keys))) return
    if (size(p%shape_w) /= size(q%shape_w)) return
    if (any(p%shape_w /= q%shape_w) .or. any(p%shape_h /= q%shape_h)) return
    if (any(p%keys(1:p%n) /= q%keys(1:q%n))) return
    if (p%wide) then
       if (any(p%sid(1:p%n) /= q%sid(1:q%n))) return
    end if
    same_code = .true.
  end function same_code

  subroutine move_parts(S, D)
    type(Layer), intent(inout) :: S, D
    integer :: ip
    allocate(D%cextra(size(S%cextra)))
    do ip = 1, size(S%cextra)
       call CompactMove(S%cextra(ip), D%cextra(ip))
    end do
    deallocate(S%cextra)
  end subroutine move_parts

  logical function heal_once_enabled()
    character(len=8) :: v
    integer :: l, st, fl
    !$omp atomic read
    fl = heal_once_flag
    if (fl < 0) then
       !$omp critical (band_heal_once_init)
       if (heal_once_flag < 0) then
          fl = 1
          call get_environment_variable('MAGPARSER_BAND_HEAL_ONCE', v, length=l, status=st)
          if (st == 0 .and. l > 0) then
             if (v(1:1) == '0') fl = 0
          end if
          !$omp atomic write
          heal_once_flag = fl
       else
          fl = heal_once_flag
       end if
       !$omp end critical (band_heal_once_init)
    end if
    heal_once_enabled = (fl == 1)
  end function heal_once_enabled

  !> Heal-once rewrites the caller's input layer X in place: its boxes are replaced by a
  !> healed (disjoint) decomposition of the same region, stored as compact parts, and X is
  !> marked healed. This is deliberate (the point is to heal a large loaded layer once rather
  !> than in every band of every op that reads it), and it is safe because every operation
  !> that can take the banded path is a region operation whose result depends only on the
  !> region of its inputs, not on their box decomposition. What does change is the box list
  !> of X itself (e.g. a later `COPY` of X, or an `oasout` of X, emits the healed boxes).
  !> regress/review/w2/band_vs_unbanded.ctr checks region equality of banded results
  !> (including a second op on the healed input) against the unbanded ones and against the
  !> original input. MAGPARSER_BAND_HEAL_ONCE=0 disables it.
  recursive subroutine heal_input_once(X)
    type(Layer), intent(inout), target :: X
    real(real64) :: tp
    if (.not. X%is_compact) return
    if (LayerIsHealed(X)) return
    if (.not. BandedEligible(X)) return
    tp = PhaseBegin('band.heal_once')
    call BandedRun(X, C=X, op=K_BAND_HEAL, halo=0_int64)
    call PhaseEnd('band.heal_once', tp, LayerBoxCount(X))
  end subroutine heal_input_once

  pure logical function tile_is_empty(opc, na, nbb)
    integer, intent(in) :: opc
    integer(int64), intent(in) :: na, nbb
    select case (opc)
    case (K_BAND_OR, K_BAND_XOR)
       tile_is_empty = (na == 0 .and. nbb == 0)
    case (K_BAND_AND)
       tile_is_empty = (na == 0 .or. nbb == 0)
    case default
       tile_is_empty = (na == 0)
    end select
  end function tile_is_empty

  pure integer(int64) function sat_coord(v)
    integer(int64), intent(in) :: v
    sat_coord = max(K_MIN_COORD, min(K_HUGE_COORD, v))
  end function sat_coord

  function layer_ptr(L) result(pl)
    type(Layer), intent(in), target :: L
    type(Layer), pointer :: pl
    pl => L
  end function layer_ptr

end module BandExecModule
