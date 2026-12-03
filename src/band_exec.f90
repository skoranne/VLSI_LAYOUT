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
  use iso_fortran_env, only: int32, int64, real64
  use iso_c_binding, only: c_int
  use omp_lib
  use CommonModule
  use GeometryModule, only: Box
  use DesignModule
  use CompactLayerModule
  use ProfilerModule, only: PhaseBegin, PhaseEnd
  implicit none
  private
  public :: BandedEligible, BandedRun, LayerBoxCount, BandSetTarget, BandedSelect
  public :: TilePlan, TileExtract, TileApply, TileClip, TileCommit, TileOpCode
  public :: K_BAND_OR, K_BAND_AND, K_BAND_NOT, K_BAND_FRAMENOT, K_BAND_BOOSTNOT, K_BAND_XOR, &
       K_BAND_GROW, K_BAND_SIZE, K_BAND_INTERACT, K_BAND_SHRINK, LayerIsHealed

  integer, parameter :: K_BAND_OR = 1, K_BAND_AND = 2, K_BAND_NOT = 3, K_BAND_FRAMENOT = 4, &
       K_BAND_BOOSTNOT = 5, K_BAND_XOR = 6, K_BAND_GROW = 7, K_BAND_SIZE = 8, K_BAND_INTERACT = 9, &
       K_BAND_SHRINK = 10, K_BAND_HEAL = 11
  integer, save :: heal_once_flag = -1           !> MAGPARSER_BAND_HEAL_ONCE (default 1)
  integer(int64), parameter :: K_HUGE_COORD = int(huge(0_K_COORDINATE_KIND), int64)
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
             ys(ns) = (int(cp%blk_mbr(k)%y1, int64) + int(cp%blk_mbr(k)%y2, int64)) / 2 + K_HUGE_COORD
          end do
       end do
    else
       do k = 1, L%n_used, K_CL_BLOCK
          ns = ns + 1
          ys(ns) = (int(L%layer_boxes(k)%y1, int64) + int(L%layer_boxes(k)%y2, int64)) / 2 + K_HUGE_COORD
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
       !$omp parallel do private(k, i, nout, nkeep, cp) schedule(dynamic, 64)
       do k = 1, nsel
          cp => part_of(L, selp(k))
          call CompactDecodeBlocks(cp, sel(k), sel(k), tmp((k - 1) * K_CL_BLOCK + 1:k * K_CL_BLOCK), nout)
          nkeep = 0
          do i = 1, nout
             associate (b => tmp((k - 1) * K_CL_BLOCK + i))
               if (int(b%y2, int64) < wlo .or. int(b%y1, int64) > whi) cycle
               nkeep = nkeep + 1
               tmp((k - 1) * K_CL_BLOCK + nkeep) = b
             end associate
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
    edges(0) = -K_HUGE_COORD
    do k = 1, nb - 1
       if (ns > 0) then
          edges(k) = ys(max(1_int64, min(ns, (k * ns) / nb))) - K_HUGE_COORD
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
       call CalculateNOT(tA, tB, tC, preprocess_out=.false.)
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
       if (use_b) then
          call CalculateBoostOperation(tA, tB, tC, K_BOOST_CONTROL_SIZE, cval)
       else
          call CalculateBoostOperation(tA, tA, tC, K_BOOST_CONTROL_SIZE, cval)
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
    integer(int64) :: i, j
    j = 0
    do i = 1, tC%n_used
       associate (b => tC%layer_boxes(i))
         if (clip) then
            if (int(b%y1, int64) < lo) b%y1 = int(lo, K_COORDINATE_KIND)
            if (int(b%y2, int64) > hi) b%y2 = int(hi, K_COORDINATE_KIND)
         end if
         if (b%y2 <= b%y1 .or. b%x2 <= b%x1) cycle
         j = j + 1
         tC%layer_boxes(j) = b
       end associate
    end do
    tC%n_used = j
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
       call TileExtract(A, lo, hi, halo, tA)
       ! A op A: the second operand is the same window (an empty B would make A ^ A = A)
       if (present(B)) call TileExtract(B, lo, hi, halo, tB)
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
          call CompactEncode(tC%layer_boxes(1:tC%n_used), tC%n_used, parts(np), st)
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
       !$omp parallel do private(k, i, nout, nkeep, cp, y1) reduction(min:ymin) reduction(max:ymax) &
       !$omp   schedule(dynamic, 64)
       do k = 1, nsel
          cp => part_of(L, selp(k))
          call CompactDecodeBlocks(cp, sel(k), sel(k), tmp((k - 1) * K_CL_BLOCK + 1:k * K_CL_BLOCK), nout)
          nkeep = 0
          do i = 1, nout
             associate (b => tmp((k - 1) * K_CL_BLOCK + i))
               y1 = int(b%y1, int64)
               if (y1 < lo .or. y1 >= hi) cycle
               ymin = min(ymin, y1); ymax = max(ymax, int(b%y2, int64))
               nkeep = nkeep + 1
               tmp((k - 1) * K_CL_BLOCK + nkeep) = b
             end associate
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
  recursive subroutine BandedSelect(A, B, C, topo_op, ok)
    type(Layer), intent(inout), target :: A, B, C
    integer(int64), intent(in) :: topo_op
    logical, intent(out) :: ok
    integer(int64), parameter :: K_SEL_HALO = 2
    integer(int64), allocatable :: edges(:)
    integer(int64) :: ntot, nb, k, lo, hi, ymin, ymax, nin_max, nsum, ninp
    type(Layer) :: tA, tB, tC, tOut
    type(CompactLayer), allocatable :: parts(:)
    integer :: st, np, ip, nparts_out
    real(real64) :: tp
    logical :: is_edge
    ok = .false.
    is_edge = topo_op >= K_TOPO_INSIDE_EDGE .and. topo_op <= K_TOPO_NOT_COINCIDENT_OUTSIDE_EDGE
    tp = PhaseBegin('band.select')
    ntot = LayerBoxCount(A) + LayerBoxCount(B)
    if (is_edge) ntot = ntot + 3 * LayerBoxCount(A)      ! up to 4 edge boxes per A box
    nb = max(1_int64, (ntot + band_target() - 1) / band_target())
    call TilePlan(A, B, nb, edges)
    allocate(parts(nb))
    np = 0; nin_max = 0; nsum = 0; ninp = 0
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
       if (tC%n_used > 0) then
          np = np + 1
          call CompactEncode(tC%layer_boxes(1:tC%n_used), tC%n_used, parts(np), st)
          if (st /= 0 .or. parts(np)%n /= tC%n_used) then     ! not encodable / duplicates
             call ClearLayer(tC)
             do ip = 1, np
                call CompactRelease(parts(ip))
             end do
             call PhaseEnd('band.select', tp, 0_int64)
             write(*,'(A)') 'INFO: banded select fell back to the unbanded op (duplicate or unencodable output)'
             return
          end if
          call CompactPack(parts(np))
          nsum = nsum + parts(np)%n
       end if
       call ClearLayer(tC)
    end do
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
    integer :: l, st
    if (heal_once_flag < 0) then
       heal_once_flag = 1
       call get_environment_variable('MAGPARSER_BAND_HEAL_ONCE', v, length=l, status=st)
       if (st == 0 .and. l > 0) then
          if (v(1:1) == '0') heal_once_flag = 0
       end if
    end if
    heal_once_enabled = heal_once_flag == 1
  end function heal_once_enabled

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
    sat_coord = max(-K_HUGE_COORD, min(K_HUGE_COORD, v))
  end function sat_coord

  function layer_ptr(L) result(pl)
    type(Layer), intent(in), target :: L
    type(Layer), pointer :: pl
    pl => L
  end function layer_ptr

end module BandExecModule
