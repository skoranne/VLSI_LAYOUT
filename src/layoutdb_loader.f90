! Load GDSII/OASIS into MAGPARSER Design or CompressedSpatialIndex structures via src/db C library
module LayoutDBLoaderModule
  use, intrinsic :: iso_fortran_env, only: int8, int32, int64, real64
  use, intrinsic :: iso_c_binding
  use CommonModule
  use hash_mod
  use DesignModule
  use GeometryModule, only: Box, reset_to_infinity, operator(+)
  use layoutdb_f_api
  use CompressedSpatialIndexModule, only: CompressedSpatialIndex
  use CompactLayerModule, only: CompactLayer, CompactMove
  use ProfilerModule, only: PhaseBegin, PhaseEnd
  implicit none
  private
  public :: LoadLayoutDBFile, LoadLayoutDBFileHier, CountLoadedLayers, LoadLayoutDBToCompressedIndex
  public :: PrintLayoutViewInfo, PlacementsBuildGrid, PlacementAt, OrientName, PlacementInstName, ResetPlacements, fh_hook_iface
  public :: PlacementsMemoryBytes

  abstract interface
     subroutine fh_hook_iface(fh)
       import :: c_ptr
       type(c_ptr), intent(in) :: fh
     end subroutine fh_hook_iface
  end interface

  !> How a GDSII/OASIS file was turned into layers (filled when the caller asks for it).
  !>   flat file                 : hierarchical = .false.
  !>   hierarchical, cell view   : the cell's own shapes + one outline box per placement on the
  !>                               INSTANCES layer (nothing flattened)
  !>   hierarchical, flattened   : flattened = .true.
  !> The per-layer summary covers every layer below the viewed cell, including layers that
  !> occur only inside placed cells (own = 0), so a viewer can list them.
  type, public :: LayoutViewInfo
     logical            :: hierarchical = .false.
     logical            :: flattened    = .false.
     character(len=256) :: cell         = ''
     integer(int64)     :: placements   = 0_int64
     integer            :: n_tops       = 0
     integer            :: n            = 0
     integer,        allocatable :: layer(:), dtype(:)
     integer(int64), allocatable :: own(:), flat(:), cells(:)
  end type LayoutViewInfo

  !> Placements of the viewed cell (cell view of a hierarchical file), arrays expanded.
  !> orient: 0..7 = R0 R90 R180 R270 MX MX+R90 MX+R180 MX+R270 (DEF N W S E FS FW FN FE),
  !> -1 for a non-orthogonal or magnified placement. tri: leg length of the orientation
  !> marker in the placed cell's coordinates. bbox: placed extent in the viewed cell.
  integer, parameter :: K_PL_CPTR_SIZE = 4096
  integer, parameter :: K_PL_CPTR_MASK = 4095

  type, public :: LayoutPlacements
     integer(int64) :: n = 0_int64
     integer(int64), allocatable :: ox(:), oy(:), bx1(:), by1(:), bx2(:), by2(:)
     integer(int32), allocatable :: tri(:), cell(:)
     integer(int8),  allocatable :: orient(:)
     ! Compact packed byte pool for instance names: inst_off(i) == 0 for unnamed placements (e.g. vias),
     ! else inst_pool(off) = achar(len), inst_pool(off+1 : off+len) = characters (zero 64-byte padding).
     integer(int64), allocatable :: inst_off(:)
     character(len=1), allocatable :: inst_pool(:)
     integer(int64) :: inst_pool_used = 0_int64
     character(len=128), allocatable :: cell_names(:)
     integer :: n_cells = 0
     integer(int64) :: n_named = 0_int64
     ! Fast O(1) interned CellName pointer cache/table during placement_callback
     integer(c_intptr_t) :: last_cptr = 0_c_intptr_t
     integer(int32)      :: last_cidx = 0_int32
     integer(c_intptr_t) :: cptr_tab(0:K_PL_CPTR_MASK) = 0_c_intptr_t
     integer(int32)      :: cidx_tab(0:K_PL_CPTR_MASK) = 0_int32
     ! uniform grid over the bboxes (CSR): bucket b holds gitems(gstart(b):gstart(b+1)-1)
     integer(int64) :: gx0 = 0, gy0 = 0, gs = 1
     integer :: gnx = 0, gny = 0
     integer(int64), allocatable :: gstart(:)
     integer(int32), allocatable :: gitems(:)
  end type LayoutPlacements
  !> Phase times of the last LoadLayoutDBToCompressedIndex (seconds), for the viewer's report.
  real(real64), public :: viewer_last_read_s = 0.0_real64, viewer_last_index_s = 0.0_real64

  !> Fine-grained phase timings and C++ LdbFile / RadixTrie stats captured on file open.
  type, public :: ViewerLoadBreakdown
     real(real64)   :: open_s       = 0.0_real64   ! ldb_open_opts / ldb_stream_batches
     real(real64)   :: summary_s    = 0.0_real64   ! cell tree + ldb_layer_summary_hier
     real(real64)   :: geom_s       = 0.0_real64   ! geometry extract / flatten + compact
     real(real64)   :: place_iter_s = 0.0_real64   ! ldb_iterate_placements
     real(real64)   :: place_grid_s = 0.0_real64   ! PlacementsBuildGrid
     real(real64)   :: index_s      = 0.0_real64   ! CompressedSpatialIndex (qRTree + chunks)
     integer(int64) :: ldb_bytes    = 0_int64      ! transient C++ LdbFile model RAM
     integer(int64) :: trie_bytes   = 0_int64      ! LdbFile::str_pool RadixTrie RAM
     integer(int64) :: trie_strings = 0_int64
     integer(int64) :: trie_nodes   = 0_int64
     integer        :: file_cells   = 0
     integer        :: file_tops    = 0
     logical        :: streamed     = .false.
  end type ViewerLoadBreakdown
  type(ViewerLoadBreakdown), public :: viewer_load_breakdown

  integer(int32), parameter :: K_LD_CACHE_SIZE = 1024_int32
  integer(int32), parameter :: K_LD_CACHE_MASK = 1023_int32

  type :: ldb_load_ctx
     type(Design), pointer :: design => null()
     type(c_ptr) :: fh = c_null_ptr      !> file handle: filtered layers are pushed back into the
                                         !> C++ iterator (ldb_hier_reject_layer) so it stops emitting them
     integer :: max_layers = 0
     integer :: num_unique_layers = 0
     ! Fast single-entry last-hit cache (covers >95% of callbacks in O(1))
     integer(c_int) :: last_layer_num = -2147483647_c_int
     integer(c_int) :: last_datatype  = -2147483647_c_int
     integer        :: last_layer_idx = 0
     logical        :: compact = .false.   !> compact each layer when the stream moves on
     logical        :: interleaved = .false. !> a layer came back: compact all at the end instead
     !> > 0: streaming compaction; each layer is compacted in parts of this many boxes while it
     !> streams, so it is never held whole as Boxes (viewer default 32M boxes = 512 MB buffer).
     integer(int64) :: part_boxes = 0_int64
     ! Open-addressed integer hash table: (layer_num, datatype) -> layer_idx
     integer(c_int) :: tab_layer(0:K_LD_CACHE_SIZE-1) = 0_c_int
     integer(c_int) :: tab_dtype(0:K_LD_CACHE_SIZE-1) = 0_c_int
     integer        :: tab_idx(0:K_LD_CACHE_SIZE-1)   = 0     !> -1: layer skipped (max_layers)
     ! Layers dropped because the design already holds max_layers layers
     integer        :: n_skipped = 0
     integer(int64) :: skipped_boxes = 0_int64
     ! Optional DAG demand-load filter (skip layers not referenced by CTR)
     logical                  :: use_filter = .false.
     type(hash_type), pointer :: filter_ht => null()
     character(len=256)       :: filter_prefix = ''
     integer                  :: n_filtered_layers = 0
     integer(int64)           :: filtered_boxes = 0_int64
     integer(c_int) :: skip_layer(32) = 0_c_int
     integer(c_int) :: skip_dtype(32) = 0_c_int
  end type ldb_load_ctx

contains

  pure integer(int32) function ld_hash_slot(layer_num, datatype)
    integer(c_int), intent(in) :: layer_num, datatype
    integer(int64) :: h
    h = int(layer_num, int64) * 2654435761_int64 + int(datatype, int64) * 2246822519_int64
    ld_hash_slot = int(iand(ieor(h, shiftr(h, 16)), int(K_LD_CACHE_MASK, int64)), int32)
  end function ld_hash_slot

  pure integer function CountLoadedLayers(d) result(cnt)
    type(Design), intent(in) :: d
    integer :: i
    cnt = 0
    if (.not. allocated(d%layerNames)) return
    do i = 1, size(d%layerNames)
       if (len_trim(d%layerNames(i)) > 0) cnt = i
    end do
  end function CountLoadedLayers

  !> The design layer of (layer_num, datatype), entered when it is new; <= 0: its boxes are not
  !> wanted (-2 not used by the CTR, -1 too many layers).  n boxes follow.  With compact layers the
  !> layer the stream leaves is packed here.
  integer function stream_layer(ctx, layer_num, datatype, n) result(layer_idx)
    type(ldb_load_ctx), intent(inout) :: ctx
    integer(c_int), intent(in) :: layer_num, datatype
    integer(int64), intent(in) :: n
    integer(int32) :: slot, probes

    ! 1. Ultra-fast O(1) last-hit check (no string formatting, no hash lookup)
    if (layer_num == ctx%last_layer_num .and. datatype == ctx%last_datatype) then
       layer_idx = ctx%last_layer_idx
    else
       ! 2. Fast O(1) open-addressed integer table lookup
       layer_idx = 0
       slot = ld_hash_slot(layer_num, datatype)
       do probes = 0_int32, K_LD_CACHE_MASK
          if (ctx%tab_idx(slot) == 0) exit
          if (ctx%tab_layer(slot) == layer_num .and. ctx%tab_dtype(slot) == datatype) then
             layer_idx = ctx%tab_idx(slot)
             exit
          end if
          slot = iand(slot + 1_int32, K_LD_CACHE_MASK)
       end do

       ! 3. Cold path: first time seeing this (layer_num, datatype)
       if (layer_idx == 0) then
          if (layer_filtered(ctx, layer_num, datatype, slot)) then
             ctx%n_filtered_layers = ctx%n_filtered_layers + 1
             ctx%filtered_boxes    = ctx%filtered_boxes + n
             if (c_associated(ctx%fh)) call ldb_hier_reject_layer_c(ctx%fh, layer_num, datatype)
             ctx%last_layer_num    = layer_num
             ctx%last_datatype     = datatype
             ctx%last_layer_idx    = -2
             layer_idx = -2
             return
          end if
          layer_idx = register_layer(ctx, layer_num, datatype, slot)
          if (layer_idx < 0) then
             ctx%skipped_boxes = ctx%skipped_boxes + n
             return
          end if
       end if

       if (layer_idx == -2) then
          ctx%filtered_boxes = ctx%filtered_boxes + n
          ctx%last_layer_num = layer_num
          ctx%last_datatype  = datatype
          ctx%last_layer_idx = -2
          return
       end if
       if (layer_idx < 0) then
          ctx%skipped_boxes = ctx%skipped_boxes + n
          return
       end if
       if (ctx%compact .and. ctx%part_boxes > 0_int64) then
          !> Finish a layer when the stream leaves it, until one comes back (interleaved file): then
          !> keep the open parts and finish them at the end, not one tiny part per switch.
          if (.not. ctx%interleaved .and. ctx%last_layer_idx > 0 .and. ctx%last_layer_idx /= layer_idx) &
               call LayerFinishParts(ctx%design%layers(ctx%last_layer_idx))
          if (ctx%design%layers(layer_idx)%is_compact) ctx%interleaved = .true.
       else if (ctx%compact) then
          !> Compact a layer when the stream leaves it; once a compacted layer comes back
          !> (layers interleaved, e.g. shapes written per net) stop doing that: expanding and
          !> re-compacting on every switch is quadratic. The rest is compacted at the end.
          if (.not. ctx%interleaved .and. ctx%last_layer_idx > 0 .and. ctx%last_layer_idx /= layer_idx) &
               call LayerCompact(ctx%design%layers(ctx%last_layer_idx))
          if (ctx%design%layers(layer_idx)%is_compact) then      !> interleaved file: append
               call LayerExpand(ctx%design%layers(layer_idx), build_tree=.false.)
               ctx%interleaved = .true.
          end if
       end if
       ctx%last_layer_num = layer_num
       ctx%last_datatype  = datatype
       ctx%last_layer_idx = layer_idx
    end if

  end function stream_layer

  subroutine box_callback(ud, cell, layer_num, datatype, element_kind, x1, y1, x2, y2) bind(C)
    type(c_ptr), value        :: ud
    type(c_ptr), value        :: cell
    integer(c_int), value     :: layer_num, datatype, element_kind
    integer(c_int64_t), value :: x1, y1, x2, y2
    type(ldb_load_ctx), pointer :: ctx
    integer :: layer_idx
    integer(K_COORDINATE_KIND) :: cx1, cy1, cx2, cy2, bx1, by1, bx2, by2

    ! C callback signature fixed by layoutdb (silences ifx remark #7712)
    associate(unused_ => cell); end associate
    associate(unused_ => element_kind); end associate
    call c_f_pointer(ud, ctx)
    if (.not. associated(ctx)) return
    if (.not. associated(ctx%design)) return
    ! Zero-area shapes contribute nothing and are rejected downstream as INVALID BOX.
    if (x1 == x2 .or. y1 == y2) return

    layer_idx = stream_layer(ctx, layer_num, datatype, 1_int64)
    if (layer_idx <= 0 .or. layer_idx > ctx%max_layers) return

    !> The reader delivers int64 coordinates; boxes are stored in K_COORDINATE_KIND (int32).
    !> A plain int() would wrap out-of-range values silently into wrong geometry.
    if (max(abs(x1), abs(y1), abs(x2), abs(y2)) > int(huge(cx1), c_int64_t)) then
       write(*,'(A,I0,A,I0,A,4(1X,I0))') 'ERROR: layer ', layer_num, '/', datatype, &
            ': box coordinate exceeds the 32-bit coordinate range:', x1, y1, x2, y2
       error stop "coordinate out of range"
    end if
    cx1 = int(x1, kind=K_COORDINATE_KIND)
    cy1 = int(y1, kind=K_COORDINATE_KIND)
    cx2 = int(x2, kind=K_COORDINATE_KIND)
    cy2 = int(y2, kind=K_COORDINATE_KIND)
    bx1 = min(cx1, cx2)
    by1 = min(cy1, cy2)
    bx2 = max(cx1, cx2)
    by2 = max(cy1, cy2)

    call push_box_local(ctx%design, layer_idx, bx1, by1, bx2, by2)
    if (ctx%part_boxes > 0_int64) then
       if (ctx%design%layers(layer_idx)%n_used >= ctx%part_boxes) &
            call LayerAppendPart(ctx%design%layers(layer_idx))
    end if

    if (bx1 < ctx%design%DESIGN_EXTENT%x1) ctx%design%DESIGN_EXTENT%x1 = bx1
    if (by1 < ctx%design%DESIGN_EXTENT%y1) ctx%design%DESIGN_EXTENT%y1 = by1
    if (bx2 > ctx%design%DESIGN_EXTENT%x2) ctx%design%DESIGN_EXTENT%x2 = bx2
    if (by2 > ctx%design%DESIGN_EXTENT%y2) ctx%design%DESIGN_EXTENT%y2 = by2
  end subroutine box_callback

  !> n boxes of one layer from ldb_stream_batches.  1: no more of this layer, please.
  integer(c_int) function batch_callback(ud, layer_num, datatype, xyxy, n) result(drop) bind(C)
    type(c_ptr), value        :: ud, xyxy
    integer(c_int), value     :: layer_num, datatype
    integer(c_int64_t), value :: n
    type(ldb_load_ctx), pointer :: ctx
    integer(c_int32_t), pointer :: b(:,:)
    type(Layer), pointer :: L
    integer :: layer_idx
    integer(int64) :: i, i0, m, n0
    logical :: roomy
    integer(int64), parameter :: K_ROOMY_BOXES = 4194304_int64
    integer(K_COORDINATE_KIND) :: ex1, ey1, ex2, ey2

    drop = 0_c_int
    if (n <= 0_c_int64_t) return
    call c_f_pointer(ud, ctx)
    call c_f_pointer(xyxy, b, [4_int64, int(n, int64)])
    layer_idx = stream_layer(ctx, layer_num, datatype, int(n, int64))
    if (layer_idx <= 0 .or. layer_idx > ctx%max_layers) then
       if (layer_idx == -2) drop = 1_c_int
       return
    end if
    L => ctx%design%layers(layer_idx)
    ex1 = ctx%design%DESIGN_EXTENT%x1; ey1 = ctx%design%DESIGN_EXTENT%y1
    ex2 = ctx%design%DESIGN_EXTENT%x2; ey2 = ctx%design%DESIGN_EXTENT%y2
    i0 = 0_int64
    do while (i0 < n)
       m = n - i0
       !> up to the end of a part; a layer that could not be packed has more than one part open
       if (ctx%part_boxes > L%n_used) m = min(m, ctx%part_boxes - L%n_used)
       n0 = L%n_used
       if (.not. allocated(L%layer_boxes)) L%n_alloc = 0_int64
       if (n0 + m > L%n_alloc) then
          !> A layer that is packed when it is complete: room for 8 times as much.  What is not
          !> written takes no memory, and the boxes are copied once or twice, not a dozen times.
          roomy = .false.
          if (ctx%compact .and. ctx%part_boxes <= 0_int64 .and. n0 + m >= K_ROOMY_BOXES) &
               call LayerReserve(L, 8_int64 * (n0 + m), roomy)
          !> 1.5x growth reduces peak memory vs 2x while keeping amortized copies low
          if (.not. roomy) call LayerReserve(L, max(n0 + m, L%n_alloc + L%n_alloc / 2_int64, 1024_int64))
       end if
       !$omp parallel do simd schedule(static) if(m >= 65536_int64) &
       !$omp& reduction(min:ex1,ey1) reduction(max:ex2,ey2)
       do i = 1_int64, m
          L%layer_boxes(n0 + i)%x1 = b(1, i0 + i)
          L%layer_boxes(n0 + i)%y1 = b(2, i0 + i)
          L%layer_boxes(n0 + i)%x2 = b(3, i0 + i)
          L%layer_boxes(n0 + i)%y2 = b(4, i0 + i)
          ex1 = min(ex1, b(1, i0 + i)); ey1 = min(ey1, b(2, i0 + i))
          ex2 = max(ex2, b(3, i0 + i)); ey2 = max(ey2, b(4, i0 + i))
       end do
       L%n_used = n0 + m
       i0 = i0 + m
       if (ctx%part_boxes > 0_int64) then
          if (L%n_used >= ctx%part_boxes) call LayerAppendPart(L)
       end if
    end do
    ctx%design%DESIGN_EXTENT%x1 = ex1; ctx%design%DESIGN_EXTENT%y1 = ey1
    ctx%design%DESIGN_EXTENT%x2 = ex2; ctx%design%DESIGN_EXTENT%y2 = ey2
  end function batch_callback

  !> DAG demand-load filter: true when no name form of (layer, datatype) is referenced by the
  !> CTR; the layer is then entered in the table as filtered (-2) at `slot`.
  logical function layer_filtered(ctx, layer_num, datatype, slot) result(rej)
    type(ldb_load_ctx), intent(inout) :: ctx
    integer(c_int), intent(in) :: layer_num, datatype
    integer(int32), intent(in) :: slot
    character(len=64) :: f1, f2, f3, f4
    integer :: fval
    logical :: f1ok, f2ok, f3ok, f4ok
    rej = .false.
    if (.not. (ctx%use_filter .and. associated(ctx%filter_ht))) return
    write(f1, '("L",I0,"_D",I0)') layer_num, datatype
    if (layer_num < 0_c_int) f1 = 'INSTANCES'
    write(f2, '("L",I0,"_",I0)')  layer_num, datatype
    write(f3, '(I0,":",I0)')      layer_num, datatype
    write(f4, '(I0,"_",I0)')      layer_num, datatype
    call hash_get(ctx%filter_ht, trim(ctx%filter_prefix)//trim(f1), fval, f1ok)
    call hash_get(ctx%filter_ht, trim(ctx%filter_prefix)//trim(f2), fval, f2ok)
    call hash_get(ctx%filter_ht, trim(ctx%filter_prefix)//trim(f3), fval, f3ok)
    call hash_get(ctx%filter_ht, trim(ctx%filter_prefix)//trim(f4), fval, f4ok)
    if (f1ok .or. f2ok .or. f3ok .or. f4ok) return
    rej = .true.
    if (ctx%tab_idx(slot) == 0) then
       ctx%tab_layer(slot) = layer_num
       ctx%tab_dtype(slot) = datatype
       ctx%tab_idx(slot)   = -2
    end if
  end function layer_filtered

  !> A (layer, datatype) seen for the first time: the next design layer (names L<l>_D<d>,
  !> L<l>_<d>, <l>:<d>, <l>_<d>), or -1 when the design already holds max_layers layers (the
  !> layer is then remembered as skipped). Entered in the lookup table at `slot`.
  integer function register_layer(ctx, layer_num, datatype, slot) result(layer_idx)
    type(ldb_load_ctx), intent(inout) :: ctx
    integer(c_int), intent(in) :: layer_num, datatype
    integer(int32), intent(in) :: slot
    character(len=64) :: a1, a2, a3, a4
    logical :: ins2
    if (ctx%num_unique_layers >= ctx%max_layers) then
       ! Remember the skipped layer so it is reported and later boxes hit the table.
       ctx%n_skipped = ctx%n_skipped + 1
       if (ctx%n_skipped <= size(ctx%skip_layer)) then
          ctx%skip_layer(ctx%n_skipped) = layer_num
          ctx%skip_dtype(ctx%n_skipped) = datatype
       end if
       if (ctx%tab_idx(slot) == 0) then
          ctx%tab_layer(slot) = layer_num
          ctx%tab_dtype(slot) = datatype
          ctx%tab_idx(slot)   = -1
       end if
       layer_idx = -1
       return
    end if
    ctx%num_unique_layers = ctx%num_unique_layers + 1
    layer_idx = ctx%num_unique_layers

    if (ctx%tab_idx(slot) == 0) then
       ctx%tab_layer(slot) = layer_num
       ctx%tab_dtype(slot) = datatype
       ctx%tab_idx(slot)   = layer_idx
    end if

    write(a1, '("L",I0,"_D",I0)') layer_num, datatype
    if (layer_num < 0_c_int) a1 = 'INSTANCES'   ! cell view: placement outlines
    write(a2, '("L",I0,"_",I0)')  layer_num, datatype
    write(a3, '(I0,":",I0)')      layer_num, datatype
    write(a4, '(I0,"_",I0)')      layer_num, datatype
    if (layer_idx <= size(ctx%design%layerNames)) then
       ctx%design%layerNames(layer_idx) = trim(a1)
    end if
    ctx%design%layers(layer_idx)%n_used  = 0_int64
    ctx%design%layers(layer_idx)%n_alloc = 0_int64
    ctx%design%layers(layer_idx)%layerState = LAYER_STATE_NONE
    call hash_put(ctx%design%ht, trim(a1), layer_idx, ins2)
    call hash_put(ctx%design%ht, trim(a2), layer_idx, ins2)
    call hash_put(ctx%design%ht, trim(a3), layer_idx, ins2)
    call hash_put(ctx%design%ht, trim(a4), layer_idx, ins2)
  end function register_layer

  !> Load the flattened design layer by layer through the flatten plan (ldb_flat_plan_*): each
  !> layer is allocated once at its exact size, filled in parallel by the C++ side directly in
  !> the Box array (same boxes, same order as the box callback would push), and compacted at
  !> once when compact layers are on, so only one layer is ever expanded. The file is closed
  !> (fh = null) as soon as the plan exists. False (nothing loaded, fh still open) when the
  !> plan does not apply; the caller then iterates the boxes through box_callback.
  logical function load_via_plan(fh, topc, ctx) result(done)
    type(c_ptr), intent(inout)        :: fh
    character(kind=c_char), intent(in) :: topc(:)
    type(ldb_load_ctx), intent(inout), target :: ctx
    type(c_ptr) :: plan
    integer(c_int) :: nl, i, ln, dt, rc, consumed, keep
    integer(c_int64_t) :: n, ext(4), bad(5)
    integer :: layer_idx
    integer(int32) :: slot, probes
    real(real64) :: tp

    done = .false.
    tp = PhaseBegin('load.plan')
    !> consume: the model is freed cell by cell as the plan takes it over (the file is closed
    !> right after anyway), so the model and the plan are not both held in full
    !> unless the hierarchical operations will want the model: then they get it as it is
    keep = ldb_hier_adopt_ok_c(fh)
    plan = ldb_flat_plan_create_c(fh, topc, 1_c_int - keep, consumed)
    call PhaseEnd('load.plan', tp)
    if (.not. c_associated(plan)) then
       if (consumed /= 0_c_int) then
          write(*,'(A,A)') 'ERROR: layer-major flatten failed: ', c_string(ldb_last_error_c())
          error stop "layout load failed"
       end if
       write(*,'(A,A)') 'INFO: layer-major flatten not used: ', c_string(ldb_last_error_c())
       return
    end if
    done = .true.
    if (keep /= 0_c_int) then     ! the plan holds everything the flatten needs
       call ldb_hier_adopt_c(fh)
    else
       call ldb_close_c(fh)
    end if
    fh = c_null_ptr
    ctx%fh = c_null_ptr
    tp = PhaseBegin('load.flatten')
    nl = ldb_flat_plan_nlayers_c(plan)
    do i = 0_c_int, nl - 1_c_int
       rc = ldb_flat_plan_layer_c(plan, i, ln, dt, n)
       if (rc /= 0_c_int .or. n <= 0_c_int64_t) cycle
       slot = ld_hash_slot(ln, dt)
       do probes = 0_int32, K_LD_CACHE_MASK
          if (ctx%tab_idx(slot) == 0) exit
          slot = iand(slot + 1_int32, K_LD_CACHE_MASK)
       end do
       if (layer_filtered(ctx, ln, dt, slot)) then
          ctx%n_filtered_layers = ctx%n_filtered_layers + 1
          ctx%filtered_boxes    = ctx%filtered_boxes + n
          cycle
       end if
       layer_idx = register_layer(ctx, ln, dt, slot)
       if (layer_idx < 0) then
          ctx%skipped_boxes = ctx%skipped_boxes + n
          cycle
       end if
       if (layer_idx > ctx%max_layers) cycle
       associate(L => ctx%design%layers(layer_idx))
         allocate(L%layer_boxes(n))
         L%n_alloc = n
         L%n_used  = n
         rc = ldb_flat_plan_fill_i32_c(plan, i, c_loc(L%layer_boxes(1)), n, ext, bad)
         if (rc == 3_c_int) then
            write(*,'(A,I0,A,I0,A,4(1X,I0))') 'ERROR: layer ', ln, '/', dt, &
                 ': box coordinate exceeds the 32-bit coordinate range:', bad(2), bad(3), bad(4), bad(5)
            error stop "coordinate out of range"
         else if (rc /= 0_c_int) then
            write(*,'(A,A)') 'ERROR: ldb_flat_plan_fill_i32: ', c_string(ldb_last_error_c())
            error stop "layer-major flatten failed"
         end if
         if (ext(1) < ctx%design%DESIGN_EXTENT%x1) ctx%design%DESIGN_EXTENT%x1 = int(ext(1), K_COORDINATE_KIND)
         if (ext(2) < ctx%design%DESIGN_EXTENT%y1) ctx%design%DESIGN_EXTENT%y1 = int(ext(2), K_COORDINATE_KIND)
         if (ext(3) > ctx%design%DESIGN_EXTENT%x2) ctx%design%DESIGN_EXTENT%x2 = int(ext(3), K_COORDINATE_KIND)
         if (ext(4) > ctx%design%DESIGN_EXTENT%y2) ctx%design%DESIGN_EXTENT%y2 = int(ext(4), K_COORDINATE_KIND)
         if (ctx%compact) call LayerCompact(L)
       end associate
    end do
    call PhaseEnd('load.flatten', tp, sum(ctx%design%layers(1:ctx%num_unique_layers)%n_used + &
         ctx%design%layers(1:ctx%num_unique_layers)%compact%n))
    call ldb_flat_plan_free_c(plan)
    ctx%last_layer_idx = 0         ! every layer is final (nothing left to compact at the end)
  end function load_via_plan

  !> Copy of a NUL-terminated C string.
  function c_string(p) result(str)
    type(c_ptr), intent(in) :: p
    character(len=:), allocatable :: str
    character(kind=c_char), pointer :: a(:)
    integer :: k, i
    if (.not. c_associated(p)) then
       str = ''
       return
    end if
    call c_f_pointer(p, a, [4096])
    k = 0
    do while (k < 4096)
       if (a(k + 1) == c_null_char) exit
       k = k + 1
    end do
    allocate(character(len=k) :: str)
    do i = 1, k
       str(i:i) = a(i)
    end do
  end function c_string

  subroutine push_box_local(d, layer_idx, x1, y1, x2, y2)
    type(Design), intent(inout)            :: d
    integer, intent(in)                    :: layer_idx
    integer(K_COORDINATE_KIND), intent(in) :: x1, y1, x2, y2
    type(Box), allocatable :: tmp(:)
    integer(int64) :: n, na, new_na

    associate(L => d%layers(layer_idx))
      n  = L%n_used
      na = L%n_alloc
      if (.not. allocated(L%layer_boxes)) then
         allocate(L%layer_boxes(1024))
         L%n_alloc = 1024_int64
         na        = 1024_int64
         L%n_used  = 0_int64
         n         = 0_int64
      end if
      if (n >= na) then
         ! 1.5x growth reduces peak memory vs 2x while keeping amortized copies low
         new_na = max(na + na / 2_int64, na + 1024_int64)
         allocate(tmp(new_na))
         tmp(1:n) = L%layer_boxes(1:n)
         call move_alloc(from=tmp, to=L%layer_boxes)
         L%n_alloc = new_na
      end if
      n = n + 1_int64
      L%n_used = n
      L%layer_boxes(n)%x1 = x1
      L%layer_boxes(n)%y1 = y1
      L%layer_boxes(n)%x2 = x2
      L%layer_boxes(n)%y2 = y2
    end associate
  end subroutine push_box_local

  !> geometry_only: the caller only flattens boxes (no cell view, placement names or
  !> properties): open with LDB_OPEN_GEOMETRY_ONLY, and keep the cells' boxes compact in memory
  !> as each cell is read (no disk spill: the flatten reads them right away).
  subroutine load_ldb_common(load_design, MAX_LAYERS, fh_out, ctx, geometry_only)
    type(Design), intent(inout), target     :: load_design
    integer, intent(in)                     :: MAX_LAYERS
    type(c_ptr), intent(out)                :: fh_out
    type(ldb_load_ctx), intent(out), target :: ctx
    logical, intent(in), optional           :: geometry_only
    character(kind=c_char), allocatable :: cpath(:)
    character(kind=c_char)              :: errbuf(512)
    integer(c_size_t)                   :: esz
    integer                             :: i, n
    character(len=:), allocatable       :: fname

    fh_out = c_null_ptr
    if (.not. allocated(load_design%fileName)) then
       write(*,*) 'ERROR: ldb_open failed: load_design%fileName not allocated'
       return
    end if

    n = len_trim(load_design%fileName)
    allocate(character(len=n) :: fname)
    fname = load_design%fileName(1:n)
    allocate(cpath(n + 1))
    do i = 1, n
       cpath(i) = fname(i:i)
    end do
    cpath(n + 1) = c_null_char
    errbuf = c_null_char
    esz = 512_c_size_t

    block
      type(ldb_open_opts_c_t) :: opts
      real(real64) :: tp
      ! Default (cell view with placement names): lean low-memory mode without full LDB_OPEN_PROPERTY_F
      ! (instance names are interned in LdbFile::str_pool without materializing DEF_NET/DEF_COMP maps).
      opts%flags = LDB_OPEN_LOW_MEMORY_F
      opts%large_cell_box_threshold = 100000_c_int64_t
      if (present(geometry_only)) then
         if (geometry_only) then
            opts%flags = LDB_OPEN_GEOMETRY_ONLY_F + LDB_OPEN_LOW_MEMORY_F
            opts%large_cell_box_threshold = huge(1_c_int64_t)
         end if
      end if
      tp = PhaseBegin('load.open')
      block
        integer(int64) :: ck0, ck1, ckr
        call system_clock(ck0, ckr)
        fh_out = ldb_open_opts_c(cpath, opts, errbuf, esz)
        call system_clock(ck1)
        viewer_load_breakdown%open_s = viewer_load_breakdown%open_s + &
             real(ck1 - ck0, real64) / real(max(1_int64, ckr), real64)
      end block
      call PhaseEnd('load.open', tp)
    end block

    if (.not. c_associated(fh_out)) then
       block
         integer :: elen
         character(len=512) :: emsg
         emsg = ''
         elen = 0
         do i = 1, 512
            if (errbuf(i) == c_null_char) exit
            elen = i
            emsg(i:i) = errbuf(i)
         end do
         if (elen > 0) then
            write(*,*) 'ERROR: ldb_open failed for ', trim(fname), ': ', emsg(1:elen)
         else
            write(*,*) 'ERROR: ldb_open failed for ', trim(fname)
         end if
       end block
       return
    end if

    block
      integer(c_size_t) :: nstr_c, nnod_c
      viewer_load_breakdown%ldb_bytes    = int(ldb_memory_bytes_c(fh_out), int64)
      viewer_load_breakdown%trie_bytes   = int(ldb_str_pool_stats_c(fh_out, nstr_c, nnod_c), int64)
      viewer_load_breakdown%trie_strings = int(nstr_c, int64)
      viewer_load_breakdown%trie_nodes   = int(nnod_c, int64)
      viewer_load_breakdown%file_cells   = int(ldb_cell_count_c(fh_out))
      viewer_load_breakdown%file_tops    = int(ldb_top_cell_count_c(fh_out))
    end block

    if (ldb_is_strict_c(fh_out) /= 0) write(*,*) 'INFO: OASIS STRICT mode detected/enforced'
    write(*,'(A,A,A,I0)') 'INFO: Loading layout DB file (GDSII/OASIS): ', trim(fname), &
         ' format=', ldb_format_c(fh_out)

    call init_design_ctx(load_design, MAX_LAYERS, ctx)
  end subroutine load_ldb_common

  subroutine init_design_ctx(load_design, MAX_LAYERS, ctx)
    type(Design), intent(inout), target     :: load_design
    integer, intent(in)                     :: MAX_LAYERS
    type(ldb_load_ctx), intent(inout), target :: ctx
    integer :: i
    if (allocated(load_design%layers))     deallocate(load_design%layers)
    if (allocated(load_design%layerNames)) deallocate(load_design%layerNames)
    allocate(load_design%layers(MAX_LAYERS))
    allocate(load_design%layerNames(MAX_LAYERS))
    load_design%layerNames = ''
    call hash_create(load_design%ht, MAX_LAYERS * 4)
    call reset_to_infinity(load_design%DESIGN_EXTENT)
    do i = 1, MAX_LAYERS
       load_design%layers(i)%n_used  = 0_int64
       load_design%layers(i)%n_alloc = 0_int64
       load_design%layers(i)%layerState = LAYER_STATE_NONE
    end do

    ctx%design            => load_design
    ctx%max_layers        = MAX_LAYERS
    ctx%num_unique_layers = 0
    ctx%last_layer_num    = -2147483647_c_int
    ctx%last_datatype     = -2147483647_c_int
    ctx%last_layer_idx    = 0
    ctx%tab_idx           = 0
    ctx%compact           = CompactLayersEnabled()
    ctx%part_boxes        = env_int64('MAGPARSER_STREAM_PART_BOXES', 0_int64)
  end subroutine init_design_ctx

  logical function stream_enabled()
    character(len=8) :: ev
    integer :: evlen, evstat
    call get_environment_variable('MAGPARSER_OASIS_STREAM', ev, evlen, evstat)
    stream_enabled = .not. (evstat == 0 .and. evlen > 0 .and. ev(1:1) == '0')
  end function stream_enabled

  !> Warn about layers dropped because the design already held max_layers layers.
  subroutine report_skipped_layers(ctx)
    type(ldb_load_ctx), intent(in) :: ctx
    integer :: k
    character(len=:), allocatable :: lst
    character(len=32) :: one
    if (ctx%n_skipped == 0) return
    lst = ''
    do k = 1, min(ctx%n_skipped, size(ctx%skip_layer))
       write(one, '(I0,":",I0)') ctx%skip_layer(k), ctx%skip_dtype(k)
       lst = lst // ' ' // trim(one)
    end do
    if (ctx%n_skipped > size(ctx%skip_layer)) lst = lst // ' ...'
    write(*,'(A,I0,A,I0,A,I0,A)') 'WARNING: ', ctx%n_skipped, ' layer(s) not loaded (max_layers=', &
         ctx%max_layers, ', ', ctx%skipped_boxes, ' boxes dropped; raise the max_layers argument):'
    write(*,'(A,A)') 'WARNING:  ', lst
  end subroutine report_skipped_layers

  subroutine trim_design_layers(d, n_layers)
    type(Design), intent(inout) :: d
    integer, intent(in)         :: n_layers
    integer :: i
    integer(int64) :: n, k
    type(Box), allocatable :: tmp(:)

    if (.not. allocated(d%layers)) return
    do i = 1, min(n_layers, size(d%layers))
       associate(L => d%layers(i))
         n = L%n_used
         if (allocated(L%layer_boxes)) then
            if (n <= 0_int64) then
               deallocate(L%layer_boxes)
               L%n_alloc = 0_int64
            else if (L%n_alloc /= n) then
               allocate(tmp(n))
               !$omp parallel do simd schedule(static) if(n >= 1048576_int64)
               do k = 1_int64, n
                  tmp(k) = L%layer_boxes(k)
               end do
               call move_alloc(from=tmp, to=L%layer_boxes)
               L%n_alloc = n
            end if
         end if
       end associate
    end do
  end subroutine trim_design_layers

  !> DEF / OASIS name of an orientation code.
  function OrientName(o) result(nm)
    integer, intent(in) :: o
    character(len=16) :: nm
    character(len=16), parameter :: names(0:7) = [character(len=16) :: 'R0 (N)', 'R90 (W)', 'R180 (S)', &
         'R270 (E)', 'MX (FS)', 'MX R90 (FW)', 'MX R180 (FN)', 'MX R270 (FE)']
    if (o >= 0 .and. o <= 7) then
       nm = names(o)
    else
       nm = 'general'
    end if
  end function OrientName

  subroutine ResetPlacements(pl)
    type(LayoutPlacements), intent(inout) :: pl
    if (allocated(pl%ox)) deallocate(pl%ox)
    if (allocated(pl%oy)) deallocate(pl%oy)
    if (allocated(pl%bx1)) deallocate(pl%bx1)
    if (allocated(pl%by1)) deallocate(pl%by1)
    if (allocated(pl%bx2)) deallocate(pl%bx2)
    if (allocated(pl%by2)) deallocate(pl%by2)
    if (allocated(pl%tri)) deallocate(pl%tri)
    if (allocated(pl%cell)) deallocate(pl%cell)
    if (allocated(pl%orient)) deallocate(pl%orient)
    if (allocated(pl%inst_off)) deallocate(pl%inst_off)
    if (allocated(pl%inst_pool)) deallocate(pl%inst_pool)
    if (allocated(pl%cell_names)) deallocate(pl%cell_names)
    if (allocated(pl%gstart)) deallocate(pl%gstart)
    if (allocated(pl%gitems)) deallocate(pl%gitems)
    pl%n = 0_int64
    pl%inst_pool_used = 0_int64
    pl%n_cells = 0
    pl%n_named = 0_int64
    pl%last_cptr = 0_c_intptr_t
    pl%last_cidx = 0_int32
    pl%cptr_tab = 0_c_intptr_t
    pl%cidx_tab = 0_int32
  end subroutine ResetPlacements

  subroutine reserve_placements(pl, cap)
    type(LayoutPlacements), intent(inout) :: pl
    integer(int64), intent(in) :: cap
    integer(int64) :: c
    call ResetPlacements(pl)
    c = max(1024_int64, cap)
    allocate(pl%ox(c), pl%oy(c), pl%bx1(c), pl%by1(c), pl%bx2(c), pl%by2(c), &
             pl%tri(c), pl%cell(c), pl%orient(c), pl%inst_off(c), pl%cell_names(128))
    allocate(pl%inst_pool(65536))
  end subroutine reserve_placements

  pure subroutine PlacementsMemoryBytes(pl, array_bytes, pool_bytes, grid_bytes)
    type(LayoutPlacements), intent(in) :: pl
    integer(int64), intent(out) :: array_bytes, pool_bytes, grid_bytes
    array_bytes = 0_int64; pool_bytes = 0_int64; grid_bytes = 0_int64
    if (allocated(pl%ox))         array_bytes = array_bytes + int(size(pl%ox, kind=int64), int64) * 8_int64
    if (allocated(pl%oy))         array_bytes = array_bytes + int(size(pl%oy, kind=int64), int64) * 8_int64
    if (allocated(pl%bx1))        array_bytes = array_bytes + int(size(pl%bx1, kind=int64), int64) * 8_int64
    if (allocated(pl%by1))        array_bytes = array_bytes + int(size(pl%by1, kind=int64), int64) * 8_int64
    if (allocated(pl%bx2))        array_bytes = array_bytes + int(size(pl%bx2, kind=int64), int64) * 8_int64
    if (allocated(pl%by2))        array_bytes = array_bytes + int(size(pl%by2, kind=int64), int64) * 8_int64
    if (allocated(pl%tri))        array_bytes = array_bytes + int(size(pl%tri, kind=int64), int64) * 4_int64
    if (allocated(pl%cell))       array_bytes = array_bytes + int(size(pl%cell, kind=int64), int64) * 4_int64
    if (allocated(pl%orient))     array_bytes = array_bytes + int(size(pl%orient, kind=int64), int64) * 1_int64
    if (allocated(pl%inst_off))   array_bytes = array_bytes + int(size(pl%inst_off, kind=int64), int64) * 8_int64
    if (allocated(pl%cell_names)) array_bytes = array_bytes + int(size(pl%cell_names, kind=int64), int64) * 128_int64
    if (allocated(pl%inst_pool))  pool_bytes  = int(size(pl%inst_pool, kind=int64), int64)
    if (allocated(pl%gstart))     grid_bytes  = grid_bytes + int(size(pl%gstart, kind=int64), int64) * 8_int64
    if (allocated(pl%gitems))     grid_bytes  = grid_bytes + int(size(pl%gitems, kind=int64), int64) * 4_int64
  end subroutine PlacementsMemoryBytes

  function PlacementInstName(pl, idx) result(nm)
    type(LayoutPlacements), intent(in) :: pl
    integer(int64), intent(in) :: idx
    character(len=256) :: nm
    integer(int64) :: off
    integer :: l, j
    nm = ''
    if (idx < 1_int64 .or. idx > pl%n .or. .not. allocated(pl%inst_off) .or. .not. allocated(pl%inst_pool)) return
    off = pl%inst_off(idx)
    if (off <= 0_int64 .or. off > pl%inst_pool_used) return
    l = iachar(pl%inst_pool(off))
    l = min(l, int(min(255_int64, pl%inst_pool_used - off)))
    do j = 1, l
       nm(j:j) = pl%inst_pool(off + int(j, int64))
    end do
  end function PlacementInstName

  subroutine placement_callback(ud, ref_cell, inst_name, ox, oy, angle, mirror, mag, lx1, ly1, lx2, ly2, &
                                wx1, wy1, wx2, wy2) bind(C)
    type(c_ptr), value        :: ud, ref_cell, inst_name
    integer(c_int64_t), value :: ox, oy, lx1, ly1, lx2, ly2, wx1, wy1, wx2, wy2
    real(c_double), value     :: angle, mag
    integer(c_int), value     :: mirror
    type(LayoutPlacements), pointer :: pl
    character(len=128) :: cn
    integer(int64) :: n, cap, p0, need, new_cap
    integer(c_intptr_t) :: raddr
    integer :: q, k, slot, probes, ilen
    real(c_double) :: qa
    character(kind=c_char), pointer :: ics(:)
    character(len=1), allocatable :: tp(:)

    call c_f_pointer(ud, pl)
    n = pl%n + 1_int64
    if (.not. allocated(pl%ox)) then
       cap = 1024_int64
       call reserve_placements(pl, cap)
    end if
    if (n > size(pl%ox, kind=int64)) call grow_placements(pl, max(n, size(pl%ox, kind=int64) + size(pl%ox, kind=int64) / 2_int64))
    pl%ox(n) = ox; pl%oy(n) = oy
    pl%bx1(n) = wx1; pl%by1(n) = wy1; pl%bx2(n) = wx2; pl%by2(n) = wy2
    qa = angle / 90.0_c_double
    if (abs(qa - anint(qa)) < 1.0e-9_c_double .and. abs(mag - 1.0_c_double) < 1.0e-12_c_double) then
       q = modulo(nint(qa), 4)
       pl%orient(n) = int(q + merge(4, 0, mirror /= 0_c_int), int8)
    else
       pl%orient(n) = -1_int8
    end if
    pl%tri(n) = int(max(1_int64, (min(lx2 - lx1, ly2 - ly1) * 2_int64) / 5_int64), int32)

    ! Fast O(1) lookup by interned CellName C pointer address
    k = 0
    raddr = transfer(ref_cell, 0_c_intptr_t)
    if (raddr /= 0_c_intptr_t .and. raddr == pl%last_cptr) then
       k = int(pl%last_cidx)
    else if (raddr /= 0_c_intptr_t) then
       slot = int(iand(ieor(shiftr(raddr, 3), shiftr(raddr, 15)), int(K_PL_CPTR_MASK, c_intptr_t)))
       do probes = 0, K_PL_CPTR_MASK
          if (pl%cptr_tab(slot) == raddr) then
             k = int(pl%cidx_tab(slot))
             exit
          else if (pl%cptr_tab(slot) == 0_c_intptr_t) then
             exit
          end if
          slot = iand(slot + 1, K_PL_CPTR_MASK)
       end do
       if (k == 0) then
          call cstr(ref_cell, cn)
          do q = pl%n_cells, 1, -1
             if (pl%cell_names(q) == cn) then
                k = q; exit
             end if
          end do
          if (k == 0) then
             if (pl%n_cells >= size(pl%cell_names)) pl%cell_names = [pl%cell_names, pl%cell_names]
             pl%n_cells = pl%n_cells + 1
             pl%cell_names(pl%n_cells) = cn
             k = pl%n_cells
          end if
          if (pl%cptr_tab(slot) == 0_c_intptr_t) then
             pl%cptr_tab(slot) = raddr
             pl%cidx_tab(slot) = int(k, int32)
          end if
       end if
       pl%last_cptr = raddr
       pl%last_cidx = int(k, int32)
    end if
    pl%cell(n) = int(k, int32)

    ! Pack non-empty instance name into byte pool (0 bytes per unnamed via placement)
    pl%inst_off(n) = 0_int64
    if (c_associated(inst_name)) then
       call c_f_pointer(inst_name, ics, [256])
       ilen = 0
       do while (ilen < 255)
          if (ics(ilen + 1) == c_null_char) exit
          ilen = ilen + 1
       end do
       if (ilen > 0) then
          need = pl%inst_pool_used + int(ilen + 1, int64)
          if (need > size(pl%inst_pool, kind=int64)) then
             new_cap = max(need, 2_int64 * size(pl%inst_pool, kind=int64))
             allocate(tp(new_cap))
             if (pl%inst_pool_used > 0_int64) tp(1:pl%inst_pool_used) = pl%inst_pool(1:pl%inst_pool_used)
             call move_alloc(tp, pl%inst_pool)
          end if
          p0 = pl%inst_pool_used + 1_int64
          pl%inst_pool(p0) = achar(ilen)
          do q = 1, ilen
             pl%inst_pool(p0 + int(q, int64)) = ics(q)
          end do
          pl%inst_pool_used = need
          pl%inst_off(n) = p0
          pl%n_named = pl%n_named + 1_int64
       end if
    end if
    pl%n = n
  contains
    subroutine cstr(p, out)
      type(c_ptr), intent(in) :: p
      character(len=*), intent(out) :: out
      character(kind=c_char), pointer :: cs(:)
      integer :: i
      out = ''
      if (.not. c_associated(p)) return
      call c_f_pointer(p, cs, [len(out) + 1])
      do i = 1, len(out)
         if (cs(i) == c_null_char) exit
         out(i:i) = cs(i)
      end do
    end subroutine cstr
  end subroutine placement_callback

  subroutine grow_placements(pl, cap)
    type(LayoutPlacements), intent(inout) :: pl
    integer(int64), intent(in) :: cap
    integer(int64), allocatable :: t8(:)
    integer(int32), allocatable :: t4(:)
    integer(int8),  allocatable :: t1(:)
    integer(int64) :: m
    m = pl%n
    allocate(t8(cap)); t8(1:m) = pl%ox(1:m);       call move_alloc(t8, pl%ox)
    allocate(t8(cap)); t8(1:m) = pl%oy(1:m);       call move_alloc(t8, pl%oy)
    allocate(t8(cap)); t8(1:m) = pl%bx1(1:m);      call move_alloc(t8, pl%bx1)
    allocate(t8(cap)); t8(1:m) = pl%by1(1:m);      call move_alloc(t8, pl%by1)
    allocate(t8(cap)); t8(1:m) = pl%bx2(1:m);      call move_alloc(t8, pl%bx2)
    allocate(t8(cap)); t8(1:m) = pl%by2(1:m);      call move_alloc(t8, pl%by2)
    allocate(t4(cap)); t4(1:m) = pl%tri(1:m);      call move_alloc(t4, pl%tri)
    allocate(t4(cap)); t4(1:m) = pl%cell(1:m);     call move_alloc(t4, pl%cell)
    allocate(t1(cap)); t1(1:m) = pl%orient(1:m);   call move_alloc(t1, pl%orient)
    allocate(t8(cap)); t8(1:m) = pl%inst_off(1:m); call move_alloc(t8, pl%inst_off)
  end subroutine grow_placements

  !> Grid over the placement bboxes, about 4 placements per bucket.
  subroutine PlacementsBuildGrid(pl)
    type(LayoutPlacements), intent(inout) :: pl
    integer(int64) :: i, xa, ya, xb, yb, gx, gy, b, nb
    integer(int64), allocatable :: fill(:)
    real(real64) :: area
    if (pl%n <= 0_int64) return
    xa = minval(pl%bx1(1:pl%n)); ya = minval(pl%by1(1:pl%n))
    xb = maxval(pl%bx2(1:pl%n)); yb = maxval(pl%by2(1:pl%n))
    area = real(xb - xa + 1, real64) * real(yb - ya + 1, real64)
    pl%gs = max(256_int64, int(sqrt(area / max(1.0_real64, real(pl%n, real64) / 4.0_real64)), int64))
    do
       pl%gnx = int((xb - xa) / pl%gs) + 1; pl%gny = int((yb - ya) / pl%gs) + 1
       if (int(pl%gnx, int64) * int(pl%gny, int64) <= 4000000_int64) exit
       pl%gs = pl%gs * 2_int64
    end do
    pl%gx0 = xa; pl%gy0 = ya
    nb = int(pl%gnx, int64) * int(pl%gny, int64)
    if (allocated(pl%gstart)) deallocate(pl%gstart)
    if (allocated(pl%gitems)) deallocate(pl%gitems)
    allocate(pl%gstart(nb + 1)); pl%gstart = 0_int64
    do i = 1, pl%n
       do gy = (pl%by1(i) - ya) / pl%gs, (pl%by2(i) - ya) / pl%gs
          do gx = (pl%bx1(i) - xa) / pl%gs, (pl%bx2(i) - xa) / pl%gs
             b = gy * pl%gnx + gx + 1
             pl%gstart(b + 1) = pl%gstart(b + 1) + 1_int64
          end do
       end do
    end do
    pl%gstart(1) = 1_int64
    do b = 2, nb + 1
       pl%gstart(b) = pl%gstart(b) + pl%gstart(b - 1)
    end do
    allocate(pl%gitems(max(1_int64, pl%gstart(nb + 1) - 1_int64)), fill(nb))
    fill = pl%gstart(1:nb)
    do i = 1, pl%n
       do gy = (pl%by1(i) - ya) / pl%gs, (pl%by2(i) - ya) / pl%gs
          do gx = (pl%bx1(i) - xa) / pl%gs, (pl%bx2(i) - xa) / pl%gs
             b = gy * pl%gnx + gx + 1
             pl%gitems(fill(b)) = int(i, int32)
             fill(b) = fill(b) + 1_int64
          end do
       end do
    end do
  end subroutine PlacementsBuildGrid

  !> Smallest placement whose bbox holds (x, y); 0 when none.
  integer(int64) function PlacementAt(pl, x, y) result(best)
    type(LayoutPlacements), intent(in) :: pl
    integer(int64), intent(in) :: x, y
    integer(int64) :: gx, gy, b, k, i
    real(real64) :: a, abest
    best = 0_int64
    if (pl%n <= 0_int64 .or. .not. allocated(pl%gstart)) return
    if (x < pl%gx0 .or. y < pl%gy0) return
    gx = (x - pl%gx0) / pl%gs; gy = (y - pl%gy0) / pl%gs
    if (gx >= pl%gnx .or. gy >= pl%gny) return
    b = gy * pl%gnx + gx + 1
    abest = huge(1.0_real64)
    do k = pl%gstart(b), pl%gstart(b + 1) - 1
       i = pl%gitems(k)
       if (x < pl%bx1(i) .or. x > pl%bx2(i) .or. y < pl%by1(i) .or. y > pl%by2(i)) cycle
       a = real(pl%bx2(i) - pl%bx1(i), real64) * real(pl%by2(i) - pl%by1(i), real64)
       if (a < abest) then
          abest = a; best = i
       end if
    end do
  end function PlacementAt

  subroutine summary_callback(ud, layer, datatype, own, flat, cells) bind(C)
    type(c_ptr), value        :: ud
    integer(c_int), value     :: layer, datatype
    integer(c_int64_t), value :: own, flat, cells
    type(LayoutViewInfo), pointer :: info
    integer :: n
    call c_f_pointer(ud, info)
    if (.not. allocated(info%layer)) then
       allocate(info%layer(16), info%dtype(16), info%own(16), info%flat(16), info%cells(16))
    end if
    n = info%n + 1
    if (n > size(info%layer)) then
       info%layer = [info%layer, info%layer]; info%dtype = [info%dtype, info%dtype]
       info%own = [info%own, info%own]; info%flat = [info%flat, info%flat]; info%cells = [info%cells, info%cells]
    end if
    info%layer(n) = int(layer); info%dtype(n) = int(datatype)
    info%own(n) = int(own, int64); info%flat(n) = int(flat, int64); info%cells(n) = int(cells, int64)
    info%n = n
  end subroutine summary_callback

  !> Cell name, layer summary and placement count of a hierarchical file (fh open).
  subroutine fill_view_info(fh, cell, info)
    type(c_ptr), intent(in)                    :: fh
    character(len=*), intent(in)               :: cell
    type(LayoutViewInfo), intent(inout), target :: info
    character(kind=c_char), allocatable :: cc(:)
    type(c_ptr) :: p
    character(kind=c_char), pointer :: cs(:)
    integer :: k, n
    integer(c_int) :: rc
    info%hierarchical = .true.
    info%n_tops = int(ldb_top_cell_count_c(fh))
    if (len_trim(cell) > 0) then
       info%cell = trim(cell)
    else
       info%cell = ''
       p = ldb_top_cell_name_c(fh, 0_c_int)
       if (c_associated(p)) then
          call c_f_pointer(p, cs, [256])
          do k = 1, 256
             if (cs(k) == c_null_char) exit
             info%cell(k:k) = cs(k)
          end do
       end if
    end if
    n = len_trim(info%cell)
    allocate(cc(n + 1))
    do k = 1, n
       cc(k) = info%cell(k:k)
    end do
    cc(n + 1) = c_null_char
    info%n = 0
    rc = ldb_layer_summary_hier_c(fh, cc, c_funloc(summary_callback), c_loc(info))
    info%placements = int(ldb_cell_placements_c(fh, cc), int64)
  end subroutine fill_view_info

  !> Prints how the file was opened and, for hierarchical files, the per-layer summary.
  subroutine PrintLayoutViewInfo(info)
    type(LayoutViewInfo), intent(in) :: info
    integer :: i
    if (.not. info%hierarchical) return
    if (info%flattened) then
       write(*,'(A,A,A)') 'INFO: hierarchical layout FLATTENED from cell ', trim(info%cell), &
            ' (every placement expanded)'
    else
       write(*,'(A,A,A,I0,A)') 'INFO: hierarchical layout, CELL VIEW of ', trim(info%cell), ': its own shapes and ', &
            info%placements, ' placements drawn as outlines (layer INSTANCES); nothing flattened.'
       write(*,'(A)') 'INFO:   --flatten expands the hierarchy, --cell NAME views another cell.'
    end if
    write(*,'(A)') 'INFO: layer summary below the cell, in boxes (own = in the cell itself, flat = after flattening):'
    write(*,'(A)') '    layer/dt          own            flat   cells'
    do i = 1, info%n
       if (info%own(i) == 0_int64 .and. .not. info%flattened) then
          write(*,'(2X,I5,A,I0,T16,I12,2X,I14,2X,I6,A)') info%layer(i), '/', info%dtype(i), info%own(i), &
               info%flat(i), info%cells(i), '  (only in placed cells)'
       else
          write(*,'(2X,I5,A,I0,T16,I12,2X,I14,2X,I6)') info%layer(i), '/', info%dtype(i), info%own(i), &
               info%flat(i), info%cells(i)
       end if
    end do
  end subroutine PrintLayoutViewInfo

  subroutine LoadLayoutDBFile(load_design, MAX_LAYERS, compact, part_boxes, view_cell, info, placements, &
                              filter_ht, filter_prefix, known_hier, on_fh)
    type(Design), intent(inout), target :: load_design
    integer, intent(in)                 :: MAX_LAYERS
    logical, intent(in), optional       :: compact   !> override MAGPARSER_COMPACT_LAYERS
    integer(int64), intent(in), optional :: part_boxes !> streaming compaction part size (0 = off)
    !> With `info` present a hierarchical file is opened as a cell view (`view_cell`, default the
    !> top cell) instead of every cell's own shapes piled up at the origin.
    character(len=*), intent(in), optional :: view_cell
    type(LayoutViewInfo), intent(inout), optional, target :: info
    type(LayoutPlacements), intent(inout), optional, target :: placements   !> cell view only
    !> layers the CTR does not use are left out while a flat OASIS file streams
    type(hash_type), intent(in), optional, target :: filter_ht
    character(len=*), intent(in), optional :: filter_prefix
    logical, intent(in), optional       :: known_hier
    procedure(fh_hook_iface), optional  :: on_fh
    type(c_ptr)               :: fh
    type(ldb_load_ctx), target :: ctx
    type(c_funptr)            :: cb
    integer(c_int)            :: rc
    integer                   :: i
    logical                   :: view_hier, skip_stream

    cb = c_funloc(box_callback)
    skip_stream = .false.
    if (present(known_hier)) skip_stream = skip_stream .or. known_hier
    if (present(view_cell))  skip_stream = skip_stream .or. (len_trim(view_cell) > 0)

    ! Flat OASIS: stream boxes straight from the parser (no 48 B/box C++ copy of the geometry).
    if (.not. skip_stream .and. stream_enabled() .and. allocated(load_design%fileName)) then
       block
         character(kind=c_char), allocatable :: cpath(:)
         character(kind=c_char), target :: errbuf(512)
         integer :: k, n
         integer(int64) :: ck0, ck1, ckr
         n = len_trim(load_design%fileName)
         allocate(cpath(n + 1))
         do k = 1, n
            cpath(k) = load_design%fileName(k:k)
         end do
         cpath(n + 1) = c_null_char
         errbuf = c_null_char
         call init_design_ctx(load_design, MAX_LAYERS, ctx)
         if (present(compact)) ctx%compact = compact
         if (present(part_boxes)) ctx%part_boxes = part_boxes
         if (present(filter_ht) .and. present(filter_prefix)) then
            ctx%use_filter    = .true.
            ctx%filter_ht     => filter_ht
            ctx%filter_prefix = trim(filter_prefix)
         end if
         call system_clock(ck0, ckr)
         rc = ldb_stream_batches_c(cpath, c_funloc(batch_callback), c_loc(ctx), errbuf, 512_c_size_t)
         call system_clock(ck1)
         if (rc == 4_c_int) then
            write(*,'(A,A)') 'ERROR: ', c_string(c_loc(errbuf))
            error stop "coordinate out of range"
         end if
         if (rc == 0_c_int) then
            viewer_load_breakdown%streamed = .true.
            viewer_load_breakdown%geom_s = viewer_load_breakdown%geom_s + &
                 real(ck1 - ck0, real64) / real(max(1_int64, ckr), real64)
            write(*,'(A,A)') 'INFO: Streamed OASIS: ', trim(load_design%fileName)
            fh = c_null_ptr
         else
            viewer_load_breakdown%open_s = viewer_load_breakdown%open_s + &
                 real(ck1 - ck0, real64) / real(max(1_int64, ckr), real64)
            write(*,'(A,I0,A)') 'INFO: OASIS stream not possible (rc=', rc, '), using full reader'
            do k = 1, size(load_design%layers)
               call ClearLayer(load_design%layers(k))
            end do
         end if
       end block
    else
       rc = -1_c_int
    end if
    if (rc /= 0_c_int) then
       ! Only cell view with `placements` needs placement instance names; `info` alone works with geometry_only.
       call load_ldb_common(load_design, MAX_LAYERS, fh, ctx, &
            geometry_only=.not. present(placements))
       if (.not. c_associated(fh)) return
       block
         integer(int64) :: ck0, ck1, ckr
         call system_clock(ck0, ckr)
         if (present(on_fh)) call on_fh(fh)
         if (present(compact)) ctx%compact = compact
         if (present(part_boxes)) ctx%part_boxes = part_boxes
         if (present(filter_ht) .and. present(filter_prefix)) then
            ctx%use_filter    = .true.
            ctx%filter_ht     => filter_ht
            ctx%filter_prefix = trim(filter_prefix)
            ctx%fh            = fh
         end if
         if (present(info)) info%hierarchical = .false.
         if (present(info)) then
            if (ldb_is_hierarchical_c(fh) /= 0_c_int) then
               if (present(view_cell)) then
                  call fill_view_info(fh, view_cell, info)
               else
                  call fill_view_info(fh, '', info)
               end if
            end if
         end if
         call system_clock(ck1)
         viewer_load_breakdown%summary_s = viewer_load_breakdown%summary_s + &
              real(ck1 - ck0, real64) / real(max(1_int64, ckr), real64)
       end block
       if (present(info)) then
          view_hier = info%hierarchical
       else
          view_hier = .false.
       end if
       if (view_hier) then
          block
            character(kind=c_char), allocatable :: cc(:)
            integer :: k, n
            integer(int64) :: n_exp, ck0, ck1, ckr
            n = len_trim(info%cell)
            allocate(cc(n + 1))
            do k = 1, n
               cc(k) = info%cell(k:k)
            end do
            cc(n + 1) = c_null_char
            call system_clock(ck0, ckr)
            rc = ldb_iterate_cell_view_c(fh, cc, cb, c_loc(ctx))
            call system_clock(ck1)
            viewer_load_breakdown%geom_s = viewer_load_breakdown%geom_s + &
                 real(ck1 - ck0, real64) / real(max(1_int64, ckr), real64)
            if (rc == -2_c_int) write(*,'(A,A)') 'ERROR: no cell named ', trim(info%cell)
            if (present(placements)) then
               call system_clock(ck0, ckr)
               n_exp = 1024_int64
               if (present(info)) n_exp = max(1024_int64, info%placements)
               call reserve_placements(placements, n_exp)
               rc = ldb_iterate_placements_c(fh, cc, c_funloc(placement_callback), c_loc(placements))
               call system_clock(ck1)
               viewer_load_breakdown%place_iter_s = viewer_load_breakdown%place_iter_s + &
                    real(ck1 - ck0, real64) / real(max(1_int64, ckr), real64)
            end if
            ! Release the C++ LdbFile model before allocating the placement CSR grid and R-trees
            if (c_associated(fh)) then
               call ldb_close_c(fh)
               fh = c_null_ptr
            end if
            if (present(placements)) then
               call system_clock(ck0, ckr)
               call PlacementsBuildGrid(placements)
               call system_clock(ck1)
               viewer_load_breakdown%place_grid_s = viewer_load_breakdown%place_grid_s + &
                    real(ck1 - ck0, real64) / real(max(1_int64, ckr), real64)
               write(*,'(A,I0,A,I0,A,I0,A)') 'INFO: placements ', placements%n, ' (', placements%n_named, &
                    ' named) of ', placements%n_cells, ' cells'
            end if
          end block
       else
          ! Flatten from the top cell(s): every placement (SREF/AREF, OASIS PLACEMENT with
          ! repetitions, rotation, mirroring) is expanded. ldb_iterate_boxes would drop all
          ! instantiated geometry; for a flat file both give the same boxes.
          block
            character(kind=c_char) :: topc(1)
            real(real64) :: tp
            logical :: planned
            integer(int64) :: ck0, ck1, ckr
            topc(1) = c_null_char
            planned = .false.
            call system_clock(ck0, ckr)
            ! Layer-major (exact-size, parallel) unless the layers are compacted in parts.
            if (ctx%part_boxes <= 0_int64) planned = load_via_plan(fh, topc, ctx)
            if (.not. planned) then
               tp = PhaseBegin('load.iterate')
               rc = ldb_iterate_boxes_hier_c(fh, topc, -1_c_int, cb, c_loc(ctx))
               call PhaseEnd('load.iterate', tp)
            end if
            call system_clock(ck1)
            viewer_load_breakdown%geom_s = viewer_load_breakdown%geom_s + &
                 real(ck1 - ck0, real64) / real(max(1_int64, ckr), real64)
          end block
       end if
       if (c_associated(fh)) call ldb_close_c(fh)
    end if
    block
      integer(int64) :: ck0, ck1, ckr
      call system_clock(ck0, ckr)
      if (ctx%compact .and. ctx%part_boxes > 0_int64) then
         do i = 1, ctx%num_unique_layers
            call LayerFinishParts(load_design%layers(i))
         end do
      end if
      if (ctx%compact .and. ctx%part_boxes > 0_int64) then
         continue                                              ! finished above
      else if (ctx%compact .and. ctx%interleaved) then
         do i = 1, ctx%num_unique_layers
            call LayerCompact(load_design%layers(i))
         end do
      else if (ctx%compact .and. ctx%last_layer_idx > 0) then
         call LayerCompact(load_design%layers(ctx%last_layer_idx))
      end if
      call trim_design_layers(load_design, ctx%num_unique_layers)     ! what was not packed
      call system_clock(ck1)
      viewer_load_breakdown%geom_s = viewer_load_breakdown%geom_s + &
           real(ck1 - ck0, real64) / real(max(1_int64, ckr), real64)
    end block
    write(*,'(A,I0,A,A)') 'INFO: Loaded ', ctx%num_unique_layers, ' unique layers from ', trim(load_design%fileName)
    if (ctx%n_filtered_layers > 0) write(*,'(A,I0,A)') 'INFO: DAG demand-load skipped ', ctx%n_filtered_layers, &
         ' unused OASIS/GDS layer(s)'
    call report_skipped_layers(ctx)
    do i = 1, ctx%num_unique_layers
       write(*,'(A,I0,A,A,A,I0,A)') '  Layer ', i, ': ', trim(load_design%layerNames(i)), &
            ' (', load_design%layers(i)%n_used + load_design%layers(i)%compact%n, ' boxes)'
    end do
  end subroutine LoadLayoutDBFile

  subroutine LoadLayoutDBFileHier(load_design, MAX_LAYERS, compact, view_cell, info, filter_ht, filter_prefix, &
                                  lib_files, n_libs, hier_depth, on_fh)
    type(Design), intent(inout), target :: load_design
    integer, intent(in)                 :: MAX_LAYERS
    logical, intent(in), optional       :: compact
    character(len=*), intent(in), optional :: view_cell   !> flatten from this cell (default: all tops)
    type(LayoutViewInfo), intent(inout), optional, target :: info
    type(hash_type), intent(in), optional, target :: filter_ht
    character(len=*), intent(in), optional :: filter_prefix
    character(len=*), intent(in), optional :: lib_files(:)
    integer, intent(in), optional :: n_libs
    integer, intent(in), optional       :: hier_depth
    procedure(fh_hook_iface), optional  :: on_fh
    type(c_ptr)               :: fh
    type(ldb_load_ctx), target :: ctx
    type(c_funptr)            :: cb
    integer(c_int)            :: rc, depth_c
    character(kind=c_char)    :: topc(1)
    integer                   :: i, ilib, nlibs
    type(c_ptr), allocatable  :: lib_fhs(:)

    call load_ldb_common(load_design, MAX_LAYERS, fh, ctx, geometry_only=.true.)
    if (.not. c_associated(fh)) return
    block
      integer(int64) :: ck0, ck1, ckr
      call system_clock(ck0, ckr)
      if (present(on_fh)) call on_fh(fh)
      call system_clock(ck1)
      viewer_load_breakdown%summary_s = viewer_load_breakdown%summary_s + &
           real(ck1 - ck0, real64) / real(max(1_int64, ckr), real64)
    end block
    if (present(compact)) ctx%compact = compact
    if (present(filter_ht) .and. present(filter_prefix)) then
       ctx%use_filter    = .true.
       ctx%filter_ht     => filter_ht
       ctx%filter_prefix = trim(filter_prefix)
       ctx%fh            = fh
    end if
    nlibs = 0
    if (present(n_libs)) nlibs = n_libs
    if (nlibs > 0 .and. present(lib_files)) then
       allocate(lib_fhs(nlibs))
       lib_fhs = c_null_ptr
       do ilib = 1, nlibs
          block
            character(kind=c_char), allocatable :: cpath(:)
            character(kind=c_char) :: errbuf(512)
            integer(c_size_t) :: esz
            integer :: k, n
            type(ldb_open_opts_c_t) :: opts
            n = len_trim(lib_files(ilib))
            allocate(cpath(n + 1))
            do k = 1, n
               cpath(k) = lib_files(ilib)(k:k)
            end do
            cpath(n + 1) = c_null_char
            errbuf = c_null_char; esz = 512_c_size_t
            opts%flags = LDB_OPEN_GEOMETRY_ONLY_F + LDB_OPEN_LOW_MEMORY_F
            opts%large_cell_box_threshold = 100000_c_int64_t
            lib_fhs(ilib) = ldb_open_opts_c(cpath, opts, errbuf, esz)
            if (.not. c_associated(lib_fhs(ilib))) then
               write(*,'(A,A)') 'ERROR: failed to open library file: ', trim(lib_files(ilib))
               error stop "library file not loaded"
            else
               rc = ldb_attach_library_c(fh, lib_fhs(ilib))
               write(*,'(A,A,A,I0)') 'INFO: Attached library ', trim(lib_files(ilib)), ' rc=', rc
            end if
          end block
       end do
    end if

    cb = c_funloc(box_callback)
    topc(1) = c_null_char
    depth_c = -1_c_int
    if (present(hier_depth)) depth_c = int(hier_depth, c_int)
    if (present(info)) then
       block
         integer(int64) :: ck0, ck1, ckr
         call system_clock(ck0, ckr)
         info%hierarchical = ldb_is_hierarchical_c(fh) /= 0_c_int
         if (info%hierarchical) then
            if (present(view_cell)) then
               call fill_view_info(fh, view_cell, info)
            else
               call fill_view_info(fh, '', info)
            end if
            info%flattened = .true.
         end if
         call system_clock(ck1)
         viewer_load_breakdown%summary_s = viewer_load_breakdown%summary_s + &
              real(ck1 - ck0, real64) / real(max(1_int64, ckr), real64)
       end block
    end if
    block
      character(kind=c_char), allocatable :: cc(:)
      integer :: k, n
      real(real64) :: tp
      logical :: planned
      integer(int64) :: ck0, ck1, ckr
      call system_clock(ck0, ckr)
      n = 0
      if (present(view_cell)) n = len_trim(view_cell)
      allocate(cc(n + 1))
      do k = 1, n
         cc(k) = view_cell(k:k)
      end do
      cc(n + 1) = c_null_char
      planned = .false.
      if (depth_c < 0) planned = load_via_plan(fh, cc, ctx)     ! the plan covers the full depth only
      if (.not. planned) then
         tp = PhaseBegin('load.iterate')
         rc = ldb_iterate_boxes_hier_c(fh, cc, depth_c, cb, c_loc(ctx))
         call PhaseEnd('load.iterate', tp)
      end if
      call system_clock(ck1)
      viewer_load_breakdown%geom_s = viewer_load_breakdown%geom_s + &
           real(ck1 - ck0, real64) / real(max(1_int64, ckr), real64)
    end block
    if (c_associated(fh)) call ldb_close_c(fh)
    if (allocated(lib_fhs)) then
       do ilib = 1, size(lib_fhs)
          if (c_associated(lib_fhs(ilib))) call ldb_close_c(lib_fhs(ilib))
       end do
       deallocate(lib_fhs)
    end if
    block
      integer(int64) :: ck0, ck1, ckr
      call system_clock(ck0, ckr)
      call trim_design_layers(load_design, ctx%num_unique_layers)
      if (ctx%compact .and. ctx%interleaved) then
         do i = 1, ctx%num_unique_layers
            call LayerCompact(load_design%layers(i))
         end do
      else if (ctx%compact .and. ctx%last_layer_idx > 0) then
         call LayerCompact(load_design%layers(ctx%last_layer_idx))
      end if
      call system_clock(ck1)
      viewer_load_breakdown%geom_s = viewer_load_breakdown%geom_s + &
           real(ck1 - ck0, real64) / real(max(1_int64, ckr), real64)
    end block
    write(*,'(A,I0,A,A)') 'INFO: Hierarchically loaded ', ctx%num_unique_layers, &
         ' unique layers from ', trim(load_design%fileName)
    if (ctx%use_filter .and. ctx%n_filtered_layers > 0) then
       write(*,'(A,I0,A,I0,A)') 'INFO: DAG demand-load skipped ', ctx%n_filtered_layers, &
            ' unused OASIS/GDS layer(s) (', ctx%filtered_boxes, ' boxes)'
    end if
    call report_skipped_layers(ctx)
    do i = 1, ctx%num_unique_layers
       write(*,'(A,I0,A,A,A,I0,A)') '  Layer ', i, ': ', trim(load_design%layerNames(i)), &
            ' (', load_design%layers(i)%n_used + load_design%layers(i)%compact%n, ' boxes)'
    end do
  end subroutine LoadLayoutDBFileHier

  ! ------------------------------------------------------------------
  ! Low-memory ingestion for MAGVIEWER: loads GDSII/OASIS, immediately
  ! builds each layer's CompressedSpatialIndex, and frees raw boxes
  ! per layer to minimize peak RSS.
  ! ------------------------------------------------------------------
  subroutine LoadLayoutDBToCompressedIndex(filename, max_layers, use_hier, &
                                           indices, layer_names, num_layers, global_mbr, view_cell, info, &
                                           placements, hier_depth, known_hier, on_fh, &
                                           coord_scale, dx_dbu, dy_dbu)
    character(len=*), intent(in)                            :: filename
    integer, intent(in)                                     :: max_layers
    logical, intent(in)                                     :: use_hier
    type(CompressedSpatialIndex), allocatable, intent(out)  :: indices(:)
    character(len=64), allocatable, intent(out)             :: layer_names(:)
    integer, intent(out)                                    :: num_layers
    type(Box), intent(out)                                  :: global_mbr
    character(len=*), intent(in), optional                  :: view_cell
    type(LayoutViewInfo), intent(inout), optional           :: info
    type(LayoutPlacements), intent(inout), optional         :: placements
    integer, intent(in), optional                           :: hier_depth
    logical, intent(in), optional                           :: known_hier
    procedure(fh_hook_iface), optional                      :: on_fh
    real(real64), intent(in), optional                      :: coord_scale
    integer(int64), intent(in), optional                    :: dx_dbu, dy_dbu

    type(Design), target :: tmp_design
    integer              :: i
    logical              :: use_compact, need_xform
    integer(int64)       :: t0, t1, t2, rate, ox, oy, kb
    real(real64)         :: sc

    num_layers = 0
    viewer_load_breakdown = ViewerLoadBreakdown()
    call reset_to_infinity(global_mbr)
    sc = 1.0_real64; ox = 0_int64; oy = 0_int64
    if (present(coord_scale)) sc = coord_scale
    if (present(dx_dbu))      ox = dx_dbu
    if (present(dy_dbu))      oy = dy_dbu
    need_xform = (abs(sc - 1.0_real64) > 1.0e-12_real64) .or. (ox /= 0_int64) .or. (oy /= 0_int64)

    allocate(character(len=len_trim(filename)) :: tmp_design%fileName)
    tmp_design%fileName = trim(filename)
    tmp_design%design_direction = DESIGN_DIRECTION_INPUT

    ! Flat OASIS streams box by box; with the compact store each layer is encoded as the
    ! stream moves past it, so the peak is one layer as Boxes plus the compact layers.
    use_compact = viewer_compact_enabled()
    call system_clock(t0, rate)
    if (use_hier) then
       if (present(hier_depth)) then
          call LoadLayoutDBFileHier(tmp_design, max_layers, compact=use_compact, view_cell=view_cell, info=info, &
               hier_depth=hier_depth, on_fh=on_fh)
       else
          call LoadLayoutDBFileHier(tmp_design, max_layers, compact=use_compact, view_cell=view_cell, info=info, &
               on_fh=on_fh)
       end if
    else
       call LoadLayoutDBFile(tmp_design, max_layers, compact=use_compact, &
            part_boxes=merge(env_int64('MAGVIEWER_PART_BOXES', 33554432_int64), 0_int64, use_compact), &
            view_cell=view_cell, info=info, placements=placements, known_hier=known_hier, on_fh=on_fh)
    end if
    num_layers = CountLoadedLayers(tmp_design)
    if (num_layers <= 0) then
       call DeleteDesign(tmp_design)
       return
    end if

    call system_clock(t1)
    allocate(indices(num_layers))
    allocate(layer_names(num_layers))
    do i = 1, num_layers
       layer_names(i) = trim(tmp_design%layerNames(i))
       if (need_xform) then
          call LayerExpand(tmp_design%layers(i), build_tree=.false.)
          if (tmp_design%layers(i)%n_used > 0_int64 .and. &
              allocated(tmp_design%layers(i)%layer_boxes)) then
             !$omp parallel do schedule(static) if(tmp_design%layers(i)%n_used >= 65536_int64)
             do kb = 1_int64, tmp_design%layers(i)%n_used
                tmp_design%layers(i)%layer_boxes(kb)%x1 = int(nint(real(tmp_design%layers(i)%layer_boxes(kb)%x1, real64) * sc, int64) + ox, K_COORDINATE_KIND)
                tmp_design%layers(i)%layer_boxes(kb)%y1 = int(nint(real(tmp_design%layers(i)%layer_boxes(kb)%y1, real64) * sc, int64) + oy, K_COORDINATE_KIND)
                tmp_design%layers(i)%layer_boxes(kb)%x2 = int(nint(real(tmp_design%layers(i)%layer_boxes(kb)%x2, real64) * sc, int64) + ox, K_COORDINATE_KIND)
                tmp_design%layers(i)%layer_boxes(kb)%y2 = int(nint(real(tmp_design%layers(i)%layer_boxes(kb)%y2, real64) * sc, int64) + oy, K_COORDINATE_KIND)
             end do
             !$omp end parallel do
             call indices(i)%build_auto(tmp_design%layers(i)%layer_boxes, tmp_design%layers(i)%n_used)
          end if
       else if (tmp_design%layers(i)%is_compact .and. allocated(tmp_design%layers(i)%cextra)) then
          ! Streamed in parts: the index takes ownership of all parts.
          block
            type(CompactLayer), allocatable :: parts(:)
            integer :: ip, np
            np = 1 + size(tmp_design%layers(i)%cextra)
            allocate(parts(np))
            call CompactMove(tmp_design%layers(i)%compact, parts(1))
            do ip = 2, np
               call CompactMove(tmp_design%layers(i)%cextra(ip - 1), parts(ip))
            end do
            deallocate(tmp_design%layers(i)%cextra)
            call indices(i)%build_from_compact_parts(parts)
            tmp_design%layers(i)%is_compact = .false.
          end block
       else if (tmp_design%layers(i)%is_compact) then
          ! The index takes ownership of the packed keys: geometry never re-expands.
          call indices(i)%build_from_compact(tmp_design%layers(i)%compact)
          tmp_design%layers(i)%is_compact = .false.
       else if (tmp_design%layers(i)%n_used > 0_int64 .and. &
                allocated(tmp_design%layers(i)%layer_boxes)) then
          call indices(i)%build_auto(tmp_design%layers(i)%layer_boxes, tmp_design%layers(i)%n_used)
       end if
       if (.not. indices(i)%is_empty()) global_mbr = global_mbr + indices(i)%layer_mbr
       call ClearLayer(tmp_design%layers(i))
    end do
    call system_clock(t2)
    viewer_last_read_s  = real(t1 - t0, real64) / real(rate, real64)
    viewer_last_index_s = real(t2 - t1, real64) / real(rate, real64)
    viewer_load_breakdown%index_s = viewer_last_index_s
    write(*,'(A,F8.2,A,F8.2,A,L1,A)') 'INFO: MAGVIEWER read ', viewer_last_read_s, &
         ' s, index build ', viewer_last_index_s, ' s (compact=', use_compact, ')'

    call DeleteDesign(tmp_design)
  end subroutine LoadLayoutDBToCompressedIndex

  integer(int64) function env_int64(name, dflt)
    character(len=*), intent(in) :: name
    integer(int64), intent(in) :: dflt
    character(len=32) :: ev
    integer :: evlen, evstat, ios
    env_int64 = dflt
    call get_environment_variable(name, ev, evlen, evstat)
    if (evstat == 0 .and. evlen > 0) then
       read(ev, *, iostat=ios) env_int64
       if (ios /= 0) env_int64 = dflt
    end if
  end function env_int64

  logical function viewer_compact_enabled()
    character(len=8) :: ev
    integer :: evlen, evstat
    call get_environment_variable('MAGVIEWER_COMPACT', ev, evlen, evstat)
    viewer_compact_enabled = .not. (evstat == 0 .and. evlen > 0 .and. ev(1:1) == '0')
  end function viewer_compact_enabled

end module LayoutDBLoaderModule
