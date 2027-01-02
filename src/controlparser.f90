! File   : controlparser.f90
! Author : Sandeep Koranne (C) 2026. All rights reserved.
! Purpose: VLSI Layout Magic file parsing and operation
!        : we want to compare RTree with other methods
! program my_control
! decl design d1 = FPU.mag
! decl design d2 = STD.mag
! decl output o1 = FOO.mag
! decl output o2 = FOO.gds
! info
! decl int ctr = 2
! decl real dmin = 3.0
! decl layer diff = d1:65:20
! decl layer poly = d1:66:20
! var layer gate = ( diff * poly )
! var layer source_drain = ( diff - poly )
! decl group g1 = [ gate, source_drain ]
! exec run g1
! exec push g1 o1:gate
! exec push g1 o2:10:0
! sync
! flush !< writes data to disk
! end my_control

module ControlModule
  use CommonModule
  use hash_mod
  use DesignModule
  use RTreeBuilder, only: RTreeNode
  use layoutdb_f_api, only: fdef_layout_dbu, ldb_rescale_to_oasis_c, ldb_hier_adopt_want_c
  use BandExecModule
  use SystemInformationModule
  use MagicVLSILayoutParser
  use LayoutDBLoaderModule
  use TRSOptimizerModule
  use LayerMeasureModule, only: LayerMeasures, MeasureDisjointBoxes, MeasuresToString
  use WaferWarpModule
  use EbeamPecModule
  use AntennaPIDModule
  use DRCSky130Module
  use PropertyTableModule
  use FASCLModule
  use FASCLConnectModule
  use TechStackModule
  use TSVSimModule, only: tsv_sim_available, tsv_sim_run, tsv_sim_report
  use PropOasisModule
  use AnyAngleOpsModule
  use PicCtrModule
  use TrapMorphModule, only: TrapMorphSetCorner, TrapMorphGetCorner
  use ArrayStmtModule, only: ArrayDeclToHier, IsoDeclToDesign, IsoExpand
  use HierTopoDE9IMModule
  use DataStructuresModule, only: UnionFind
  use TrapCompactModule, only: TrapColdBytes
  use CompactLayerModule, only: CompactLayer, CompactDecodeBlocks, CompactDecodeColdInto, CompactBytes, K_CL_BLOCK
  use CompactEntropyModule, only: CompactFreeze, CompactThaw, CompactPayloadBytes
  use GeometryModule, only: Box
  use iso_fortran_env, only: int32, int64, real64
  use BoxTransformModule, only: LatticeTransform, lattice_transform_of, transform_box, scale_box
  implicit none
  private
  !> Every operand use in the CTR (db:layer key, line), from dag_liveness_scan: the budget
  !> enforcer evicts the expanded layer whose next use is farthest (Belady), never one the
  !> current line reads.
  integer, save :: n_dag_uses = 0
  !> Hierarchical execution (HPLAN H2/H7/H8) is the DEFAULT: Booleans, POLY_* selectors and
  !> predicates, DIM_* checks run on the OASIS hierarchy when eligible and fall back to the flat
  !> path otherwise.  FLAT is opt-in: MAGPARSER.exe ... --flat, MAGPARSER_EXECUTION=flat,
  !> or in the CTR `var execution flat` / `var hier_bool_run 0`.
  integer, save :: hier_bool_run = 1
  !> CONNECT over layers of one hierarchical file, as loaded: -1 = hierarchical when the execution
  !> is (default), 0 = flat, 1 = hierarchical, 2 = check (both, every net number compared).
  !> `var connect flat|hier|check`, MAGPARSER_CONNECT.
  integer, save :: connect_mode = -1
  character(len=128), allocatable, save :: dag_use_key(:)
  integer, allocatable, save :: dag_use_line(:)
  !> per design: last use of each layer index over all of its names (see dag_build_eff)
  type :: DagEffLast
     integer, allocatable :: last(:)
  end type DagEffLast
  type(DagEffLast), allocatable, save :: dag_eff(:)
  !> 'db:layer' indices no longer equal to the source file ('db:*': the whole db), which the
  !> hierarchical hook must therefore not re-read from disk
  type(hash_type), save :: hier_dirty
  !> files converted to the unit of the run (adopt_units): the copy and what it was made from
  integer, save :: n_converted = 0, n_rescaled = 0
  character(len=1024), allocatable, save :: converted(:,:)
  integer, save :: ctr_run_serial = 0     !> ParseControlFile calls in this process (spill names)
  type(Layer), pointer, save :: hook_collect_layer => null()
  integer, save :: hook_collect_layer_id = -1
  integer, save :: hook_collect_datatype = -1
  integer, save, public, protected :: ctr_errors = 0     !> ERROR lines so far: the exit status is 1 when not 0
  public :: ParseControlFile, GetLayerFromDBName, SetExecutionMode
  integer, parameter :: PARSE_OK = 0
  integer, parameter :: PARSE_ERR_SYNTAX = 1
  integer, parameter :: PARSE_ERR_UNKNOWN = 2
  !> default at-rest entropy budget (GB of FOR payload kept computable); < 0 = tier off
  real(kind=8), parameter :: K_ENTROPY_BUDGET_GB_DEFAULT = 2.0d0

contains

  subroutine hier_hook_box_cb(ud, cell, layer_num, datatype, element_kind, x1, y1, x2, y2) bind(C)
    use iso_c_binding, only: c_ptr, c_int, c_int64_t
    type(c_ptr), value        :: ud
    type(c_ptr), value        :: cell
    integer(c_int), value     :: layer_num, datatype, element_kind
    integer(c_int64_t), value :: x1, y1, x2, y2
    associate(unused_ud => ud); end associate
    associate(unused_cell => cell); end associate
    associate(unused_ek => element_kind); end associate
    if (.not. associated(hook_collect_layer)) return
    if (hook_collect_layer_id >= 0 .and. int(layer_num) /= hook_collect_layer_id) return
    if (hook_collect_datatype >= 0 .and. int(datatype) /= hook_collect_datatype) return
    if (x1 == x2 .or. y1 == y2) return
    call push_box(Box(int(x1,kind=K_COORDINATE_KIND), int(y1,kind=K_COORDINATE_KIND), &
                      int(x2,kind=K_COORDINATE_KIND), int(y2,kind=K_COORDINATE_KIND)), hook_collect_layer)
  end subroutine hier_hook_box_cb

  !> HPLAN hierarchical Boolean hook (var hier_bool_run 1), shared by the single-character and
  !> the text-operator paths.  Runs `op` through ldb_hierop_mem on the operands' source OASIS and
  !> takes the flattened result into lhs (in memory: writing it as OASIS and reading that back took
  !> nine tenths of a Boolean on a large design).  Eligible only when both operands are layers of the same
  !> OASIS design, are still exactly as loaded (not written by an earlier exec run, no any-angle
  !> trapezoid geometry), and are named L<layer>_D<datatype>.  On any failure lhs is untouched and
  !> applied = .false., so the caller runs the flat operation.
  subroutine HierHookTry( design_dbs, d1, l1, d2, l2, op_str, lhs_layer, dirty, applied, &
                          lo, hi, line, lhs_db, lhs_l, do_compact, keep_lhs, skip_digest )
    use iso_c_binding, only: c_char, c_int, c_int32_t, c_int64_t, c_size_t, c_null_char, c_ptr, c_null_ptr, c_loc
    type(Design), intent(inout), target :: design_dbs(:)
    integer, intent(in) :: d1, l1, d2, l2
    character(len=*), intent(in) :: op_str
    type(Layer), pointer :: lhs_layer
    type(hash_type), intent(inout) :: dirty
    logical, intent(out) :: applied
    !> value range: DIM_* threshold (lo, dbu); POLY_ predicates select [lo, hi) (dbu / dbu^2)
    integer(kind=int64), intent(in), optional :: lo, hi
    !> next CTR line: operands no line from here on reads need not be kept
    integer, intent(in), optional :: line
    !> destination (db, layer) for keeping compact hierarchical OASIS form, and compaction control
    integer, intent(in), optional :: lhs_db, lhs_l
    logical, intent(in), optional :: do_compact, keep_lhs
    logical, intent(out), optional :: skip_digest
    interface
       function ldb_hierop_mem_ex_c(in_path, op, a_layer, a_dt, b_layer, b_dt, lo, hi, &
            keep_out, want_dig, dig4, res, errbuf, errbuf_sz) bind(C, name="ldb_hierop_mem_ex")
         import :: c_int, c_int64_t, c_char, c_size_t, c_ptr
         integer(c_int) :: ldb_hierop_mem_ex_c
         character(kind=c_char), intent(in) :: in_path(*), op(*)
         integer(c_int), value :: a_layer, a_dt, b_layer, b_dt, keep_out, want_dig
         integer(c_int64_t), value :: lo, hi
         integer(c_int64_t), intent(out) :: dig4(4)
         type(c_ptr), intent(out) :: res
         character(kind=c_char), intent(out) :: errbuf(*)
         integer(c_size_t), value :: errbuf_sz
       end function ldb_hierop_mem_ex_c
       function ldb_hier_result_count_c(res) bind(C, name="ldb_hier_result_count")
         import :: c_int64_t, c_ptr
         integer(c_int64_t) :: ldb_hier_result_count_c
         type(c_ptr), value :: res
       end function ldb_hier_result_count_c
       function ldb_hier_result_is_flat_c(res) bind(C, name="ldb_hier_result_is_flat")
         import :: c_int, c_ptr
         integer(c_int) :: ldb_hier_result_is_flat_c
         type(c_ptr), value :: res
       end function ldb_hier_result_is_flat_c
       function ldb_hier_result_next_chunk_c(res, xyxy, max_boxes) bind(C, name="ldb_hier_result_next_chunk")
         import :: c_int64_t, c_ptr
         integer(c_int64_t) :: ldb_hier_result_next_chunk_c
         type(c_ptr), value :: res, xyxy
         integer(c_int64_t), value :: max_boxes
       end function ldb_hier_result_next_chunk_c
       function ldb_hier_result_fill_c(res, xyxy, cap) bind(C, name="ldb_hier_result_fill")
         import :: c_int, c_int64_t, c_ptr
         integer(c_int) :: ldb_hier_result_fill_c
         type(c_ptr), value :: res, xyxy
         integer(c_int64_t), value :: cap
       end function ldb_hier_result_fill_c
       function ldb_flat_op_mem_ex_c(in_path, op, a_layer, a_dt, a, na, keep_a, b_layer, b_dt, b, nb, keep_b, &
            lo, hi, keep_out, want_dig, dig4, res) bind(C, name="ldb_flat_op_mem_ex")
         import :: c_int, c_int64_t, c_char, c_ptr
         integer(c_int) :: ldb_flat_op_mem_ex_c
         character(kind=c_char), intent(in) :: in_path(*), op(*)
         integer(c_int), value :: a_layer, a_dt, keep_a, b_layer, b_dt, keep_b, keep_out, want_dig
         integer(c_int64_t), value :: na, nb, lo, hi
         type(c_ptr), value :: a, b
         integer(c_int64_t), intent(out) :: dig4(4)
         type(c_ptr), intent(out) :: res
       end function ldb_flat_op_mem_ex_c
       function ldb_flat_op_wanted_c(op, n) bind(C, name="ldb_flat_op_wanted")
         import :: c_int, c_int64_t, c_char
         integer(c_int) :: ldb_flat_op_wanted_c
         character(kind=c_char), intent(in) :: op(*)
         integer(c_int64_t), value :: n
       end function ldb_flat_op_wanted_c
       function ldb_hier_file_kept_c(in_path) bind(C, name="ldb_hier_file_kept")
         import :: c_int, c_char
         integer(c_int) :: ldb_hier_file_kept_c
         character(kind=c_char), intent(in) :: in_path(*)
       end function ldb_hier_file_kept_c
       subroutine ldb_flat_forget_c(l, d) bind(C, name="ldb_flat_forget")
         import :: c_int
         integer(c_int), value :: l, d
       end subroutine ldb_flat_forget_c
       function ldb_hier_result_disjoint_c(res) bind(C, name="ldb_hier_result_disjoint")
         import :: c_int, c_ptr
         integer(c_int) :: ldb_hier_result_disjoint_c
         type(c_ptr), value :: res
       end function ldb_hier_result_disjoint_c
       subroutine ldb_hier_result_free_c(res) bind(C, name="ldb_hier_result_free")
         import :: c_ptr
         type(c_ptr), value :: res
       end subroutine ldb_hier_result_free_c
       function ldb_hier_keep_result_c(db_id, layer_id, res) bind(C, name="ldb_hier_keep_result")
         import :: c_int, c_ptr
         integer(c_int) :: ldb_hier_keep_result_c
         integer(c_int), value :: db_id, layer_id
         type(c_ptr), value :: res
       end function ldb_hier_keep_result_c
       subroutine ldb_hier_drop_result_c(db_id, layer_id) bind(C, name="ldb_hier_drop_result")
         import :: c_int
         integer(c_int), value :: db_id, layer_id
       end subroutine ldb_hier_drop_result_c
    end interface
    integer(int64), parameter :: K_STREAM_CHUNK = 16777216_int64
    character(len=:), allocatable :: fn1, fn2
    character(kind=c_char, len=1024) :: c_err
    integer :: aL, aD, bL, bD, rc
    integer(c_int) :: c_keep_out, c_want_dig
    integer(c_int64_t) :: vlo, vhi, dig4(4), got
    logical :: f1, f2, keep1, keep2, same, want_keep, want_compact, is_disj
    integer(int64) :: n, chunk_sz
    type(c_ptr) :: res, dst
    applied = .false.
    if( present(skip_digest) ) skip_digest = .false.
    vlo = 0_c_int64_t; vhi = huge(vhi)
    if( present(lo) ) vlo = int(lo, c_int64_t)
    if( present(hi) ) vhi = int(hi, c_int64_t)
    if( .not. associated(lhs_layer) ) return
    if( d1 <= 0 .or. d2 <= 0 .or. l1 <= 0 .or. l2 <= 0 ) return
    if( design_dbs(d1)%layers(l1)%n_traps > 0 .or. design_dbs(d2)%layers(l2)%n_traps > 0 ) return
    same = d1 == d2 .and. l1 == l2
    keep1 = .true.; keep2 = .true.
    if( present(line) ) then
       keep1 = dag_next_use( design_dbs(d1), l1, line ) < huge(1)
       keep2 = dag_next_use( design_dbs(d2), l2, line ) < huge(1)
    end if
    want_keep = .true.
    if( present(keep_lhs) ) want_keep = keep_lhs
    if( abort_on_xor > 0 .and. ( trim(op_str) == '^' .or. trim(op_str) == 'XOR' ) ) want_keep = .true.
    want_compact = .false.
    if( present(do_compact) ) want_compact = do_compact
    c_keep_out = merge( 1_c_int, 0_c_int, want_keep )
    c_want_dig = merge( 1_c_int, 0_c_int, LayerDigestEnabled() )
    dig4 = 0_c_int64_t
    !> operands that are still the geometry of the file go by their name
    f1 = as_loaded( d1, l1, fn1, aL, aD )
    f2 = as_loaded( d2, l2, fn2, bL, bD )
    c_err = c_null_char
    res = c_null_ptr
    rc = 1
    if( f1 .and. f2 .and. fn1 == fn2 ) then
       rc = ldb_hierop_mem_ex_c( fn1//c_null_char, trim(op_str)//c_null_char, int(aL,c_int), int(aD,c_int), &
            int(bL,c_int), int(bD,c_int), vlo, vhi, c_keep_out, c_want_dig, dig4, res, c_err, int(len(c_err),c_size_t) )
       if( rc /= 0 ) write(*,*) 'INFO: hier_bool_run=1 hierarchical boolean fallback (rc=', rc, '): ', &
            trim(c_err(1:max(1,index(c_err, c_null_char)-1)))
    end if
    if( rc /= 0 ) call on_boxes( design_dbs(d1)%layers(l1), design_dbs(d2)%layers(l2) )
    if( rc /= 0 ) then
       if( .not. ( f1 .and. f2 ) ) write(*,*) 'INFO: hier_bool_run=1 operand not a layer as loaded, flat path: ', trim(op_str)
       return
    end if
    call ClearLayer( lhs_layer )
    if( .not. want_keep ) then
       !> Dead LHS: zero flat box allocation in Fortran!
       n = int( dig4(1), int64 )
       lhs_layer%layerState = LAYER_STATE_HEAL
       if( LayerDigestEnabled() .and. present(lhs_db) .and. present(lhs_l) .and. present(line) ) then
          if( lhs_db > 0 .and. lhs_l > 0 ) then
             call PrintLayerDigestValues( trim(design_dbs(lhs_db)%designName)//':'// &
                  trim(design_dbs(lhs_db)%layerNames(lhs_l)), line - 1, &
                  int(dig4(1),int64), int(dig4(2),int64), int(dig4(3),int64), int(dig4(4),int64) )
             if( present(skip_digest) ) skip_digest = .true.
          end if
       end if
       applied = .true.
       if( f1 .and. .not. keep1 ) call ldb_flat_forget_c( int(aL,c_int), int(aD,c_int) )
       if( f2 .and. .not. keep2 ) call ldb_flat_forget_c( int(bL,c_int), int(bD,c_int) )
       write(*,'(A,A,A,I0,A,A)') ' INFO: hier_bool_run=1 hierarchical boolean applied: op=', trim(op_str), &
            ' boxes=', n, ' src=', trim(fn1)
       return
    end if
    n = ldb_hier_result_count_c( res )
    is_disj = ( ldb_hier_result_disjoint_c( res ) == 1 )
    dst = c_null_ptr
    if( n > 0 .and. want_compact .and. n >= 2000000_int64 .and. ldb_hier_result_is_flat_c( res ) == 1 ) then
       !> Stream directly from C++ slabs into CompactLayer parts (256 MB chunk buffer vs multi-GB array)
       chunk_sz = min( n, K_STREAM_CHUNK )
       call LayerReserve( lhs_layer, chunk_sz )
       dst = c_loc( lhs_layer%layer_boxes(1) )
       rc = 0
       do
          got = ldb_hier_result_next_chunk_c( res, dst, int(chunk_sz, c_int64_t) )
          if( got < 0_c_int64_t ) then
             rc = -1; exit
          end if
          if( got == 0_c_int64_t ) exit
          lhs_layer%n_used = int( got, int64 )
          call LayerAppendPart( lhs_layer )
       end do
       if( rc == 0 ) then
          call LayerFinishParts( lhs_layer )
          if( lhs_layer%is_compact .and. n >= K_FRAME_THRESHOLD .and. is_disj ) &
               lhs_layer%compact_state = LAYER_STATE_HEAL
       end if
    else
       if( n > 0 ) then
          call LayerReserve( lhs_layer, n )
          dst = c_loc( lhs_layer%layer_boxes(1) )      !> type Box is four consecutive int32
          rc = ldb_hier_result_fill_c( res, dst, int(n,c_int64_t) )
       end if
       lhs_layer%layerState = LAYER_STATE_NONE
       if( n >= K_FRAME_THRESHOLD .and. is_disj ) lhs_layer%layerState = LAYER_STATE_HEAL
       if( rc == 0 .and. present(lhs_db) .and. present(lhs_l) ) then
          if( lhs_db > 0 .and. lhs_l > 0 ) then
             rc = ldb_hier_keep_result_c( int(lhs_db, c_int), int(lhs_l, c_int), res )
             rc = 0
          end if
       end if
       if( rc == 0 ) then
          lhs_layer%n_used = n
          lhs_layer%is_compact = .false.
          if( want_compact .and. want_keep .and. n >= 2000000_int64 ) call LayerCompact( lhs_layer )
       end if
    end if
    call ldb_hier_result_free_c( res )
    if( rc /= 0 ) then
       write(*,*) 'INFO: hier_bool_run=1 hierarchical result could not be read, flat path: ', trim(op_str)
       call ClearLayer( lhs_layer )
       return
    end if
    applied = .true.
    if( f1 .and. .not. keep1 ) call ldb_flat_forget_c( int(aL,c_int), int(aD,c_int) )
    if( f2 .and. .not. keep2 ) call ldb_flat_forget_c( int(bL,c_int), int(bD,c_int) )
    write(*,'(A,A,A,I0,A,A)') ' INFO: hier_bool_run=1 hierarchical boolean applied: op=', trim(op_str), &
         ' boxes=', LayerBoxCount(lhs_layer), ' src=', trim(fn1)

  contains

    !> Layer l of design d is what its OASIS file holds: not written by an exec run, and named L<layer>_D<datatype>.
    logical function as_loaded( d, l, fn, la, da )
      integer, intent(in) :: d, l
      character(len=:), allocatable, intent(out) :: fn
      integer, intent(out) :: la, da
      character(len=:), allocatable :: ext
      character(len=32) :: key
      integer :: dv, dpos
      logical :: hit
      as_loaded = .false.; la = 0; da = 0; fn = ''
      if( .not. allocated( design_dbs(d)%fileName ) ) return
      fn = trim(design_dbs(d)%fileName)
      dpos = index(fn, '.', back=.true.)
      if( dpos == 0 ) return
      ext = lower_f(fn(dpos+1:))
      if( ext /= 'oas' .and. ext /= 'oasis' ) return
      write(key,'(I0,A,I0)') d, ':', l
      call hash_get( dirty, trim(key), dv, hit )
      if( hit ) return
      write(key,'(I0,A)') d, ':*'
      call hash_get( dirty, trim(key), dv, hit )
      if( hit ) return
      as_loaded = parse_ld_name( design_dbs(d)%layerNames(l), la, da )
    end function as_loaded

    !> The operation on the merged form of the operands' boxes (db/flat_kernel.cpp): results of
    !> earlier operations, and layers of other files.  Sets rc and res.
    subroutine on_boxes( A, B )
      type(Layer), intent(inout), target :: A, B
      type(Box), allocatable, target :: ta(:), tb(:)
      type(c_ptr) :: pa, pb
      integer(int64) :: na, nb, nsum
      character(len=:), allocatable :: src
      na = LayerBoxCount( A ); nb = LayerBoxCount( B )
      nsum = na; if( .not. same ) nsum = nsum + nb
      if( ldb_flat_op_wanted_c( trim(op_str)//c_null_char, int(nsum,c_int64_t) ) == 0 ) return
      pa = c_null_ptr; pb = c_null_ptr; src = ''
      !> a layer of the file that is open anyway needs no copy; two layers of it had their chance above
      if( f1 .neqv. f2 ) then
         if( f1 ) src = fn1
         if( f2 ) src = fn2
         if( ldb_hier_file_kept_c( src//c_null_char ) == 0 ) src = ''
      end if
      if( .not. ( f1 .and. len(src) > 0 ) ) pa = boxes_of( A, ta, na )
      if( same ) then
         pb = pa
      else if( .not. ( f2 .and. len(src) > 0 ) ) then
         pb = boxes_of( B, tb, nb )
      end if
      rc = ldb_flat_op_mem_ex_c( src//c_null_char, trim(op_str)//c_null_char, int(aL,c_int), int(aD,c_int), pa, &
           int(na,c_int64_t), merge(1_c_int,0_c_int,keep1), int(bL,c_int), int(bD,c_int), pb, int(nb,c_int64_t), &
           merge(1_c_int,0_c_int,keep2), vlo, vhi, c_keep_out, c_want_dig, dig4, res )
    end subroutine on_boxes
  end subroutine HierHookTry

  !> The boxes of a layer in memory: its own array, or a compact one decoded into tmp.  Never null:
  !> null means a layer of the file in the calls above.
  function boxes_of( L, tmp, n ) result(p)
    use iso_c_binding, only: c_ptr, c_loc
    type(Layer), intent(in), target :: L
    type(Box), allocatable, intent(inout), target :: tmp(:)
    integer(int64), intent(in) :: n
    type(c_ptr) :: p
    integer(int64) :: off
    integer :: ip
    if( n > 0 .and. .not. L%is_compact ) then
       p = c_loc( L%layer_boxes(1) )
       return
    end if
    allocate( tmp( max( 1_int64, n ) ) )
    if( L%is_compact ) then
       call CompactDecodeColdInto( L%compact, tmp )
       off = L%compact%n
       if( allocated( L%cextra ) ) then
          do ip = 1, size( L%cextra )
             call CompactDecodeColdInto( L%cextra(ip), tmp( off+1: ) )
             off = off + L%cextra(ip)%n
          end do
       end if
    end if
    p = c_loc( tmp(1) )
  end function boxes_of

  !> Exact POLYGON / EDGE topological selector (POLY_INTERACT, POLY_INSIDE, ..., POLY_INSIDE_EDGE,
  !> POLY_NOT_*): polygons are the 4-connected components of the layer (PNUM), independent of how
  !> the layer is cut into boxes; edge ops return 1-unit strips on the interior side of the selected
  !> boundary edges of A.  Runs db/hier_topo.cpp topo_flat through ldb_poly_topo_flat.
  subroutine PolyTopoFlat( A, B, C, op, line_no, lo, hi )
    use iso_c_binding, only: c_char, c_int, c_int64_t, c_funptr, c_ptr, c_null_char, c_null_ptr, c_funloc
    type(Layer), pointer :: A, B, C
    character(len=*), intent(in) :: op
    integer, intent(in) :: line_no
    !> polygon / edge predicates (POLY_AREA ... POLY_EDGE_LENGTH): select [lo, hi)
    integer(kind=int64), intent(in), optional :: lo, hi
    interface
       function ldb_poly_pred_flat_c(op, a, na, lo, hi, cb, ud, npoly) bind(C, name="ldb_poly_pred_flat")
         import :: c_char, c_int64_t, c_int, c_funptr, c_ptr
         integer(c_int) :: ldb_poly_pred_flat_c
         character(kind=c_char), dimension(*), intent(in) :: op
         integer(c_int64_t), dimension(*), intent(in) :: a
         integer(c_int64_t), value :: na, lo, hi
         type(c_funptr), value :: cb
         type(c_ptr), value :: ud
         integer(c_int64_t), intent(out) :: npoly
       end function ldb_poly_pred_flat_c
       function ldb_poly_topo_flat_c(op, a, na, b, nb, cb, ud, npoly) bind(C, name="ldb_poly_topo_flat")
         import :: c_char, c_int64_t, c_int, c_funptr, c_ptr
         integer(c_int) :: ldb_poly_topo_flat_c
         character(kind=c_char), dimension(*), intent(in) :: op
         integer(c_int64_t), dimension(*), intent(in) :: a, b
         integer(c_int64_t), value :: na, nb
         type(c_funptr), value :: cb
         type(c_ptr), value :: ud
         integer(c_int64_t), intent(out) :: npoly
       end function ldb_poly_topo_flat_c
    end interface
    integer(c_int64_t), allocatable :: ba(:), bb(:)
    integer(c_int64_t) :: na, nb, npoly, i
    logical :: any_angle
    integer(c_int) :: rc
    if( .not. associated(A) .or. .not. associated(C) ) error stop "POLY_ selector: missing layer"
    na = A%n_used; nb = 0
    any_angle = A%n_traps > 0
    if( associated(B) ) then
       nb = B%n_used
       any_angle = any_angle .or. B%n_traps > 0     ! also when B has no boxes at all
    end if
    if( any_angle ) then
       ctr_errors = ctr_errors + 1
       write(*,'(A,I0,A)') 'ERROR: line ', line_no, ': '//trim(op)//' needs rectilinear (box) layers'
       error stop "POLY_ selector on any-angle layer"
    end if
    allocate( ba(4*max(na,1_c_int64_t)), bb(4*max(nb,1_c_int64_t)) )
    !$omp parallel do schedule(static) if(na >= 65536)
    do i = 1, na
       ba(4*i-3) = A%layer_boxes(i)%x1; ba(4*i-2) = A%layer_boxes(i)%y1
       ba(4*i-1) = A%layer_boxes(i)%x2; ba(4*i)   = A%layer_boxes(i)%y2
    end do
    !$omp parallel do schedule(static) if(nb >= 65536)
    do i = 1, nb
       bb(4*i-3) = B%layer_boxes(i)%x1; bb(4*i-2) = B%layer_boxes(i)%y1
       bb(4*i-1) = B%layer_boxes(i)%x2; bb(4*i)   = B%layer_boxes(i)%y2
    end do
    !> inputs are copied above, so C may alias A or B
    call ClearLayer( C )
    hook_collect_layer => C
    hook_collect_layer_id = -1
    hook_collect_datatype = -1
    if( present(lo) ) then
       rc = ldb_poly_pred_flat_c( trim(op)//c_null_char, ba, na, int(lo,c_int64_t), int(hi,c_int64_t), &
            c_funloc(hier_hook_box_cb), c_null_ptr, npoly )
    else
       rc = ldb_poly_topo_flat_c( trim(op)//c_null_char, ba, na, bb, nb, c_funloc(hier_hook_box_cb), c_null_ptr, npoly )
    end if
    nullify( hook_collect_layer )
    if( rc /= 0 ) then
       ctr_errors = ctr_errors + 1
       write(*,'(A,I0,A,I0)') 'ERROR: line ', line_no, ': '//trim(op)//' failed, rc=', rc
       error stop "POLY_ selector failed"
    end if
    C%n_alloc = 0
    if( allocated(C%layer_boxes) ) C%n_alloc = size(C%layer_boxes, kind=int64)
    C%layerState = LAYER_STATE_NONE
    C%is_compact = .false.
    write(*,'(A,A,A,I0,A,I0,A,I0)') ' INFO: ', trim(op), ': A boxes=', na, ' A polygons=', npoly, ' result boxes=', C%n_used
  end subroutine PolyTopoFlat

  !> DIMENSIONAL check, flat (DIM_WIDTH / DIM_SPACE: A, B = nothing; DIM_ENCLOSURE: A = outer,
  !> B = inner), projection metric, threshold d (dbu): the violating runs (hier_topo.hpp dim_flat).
  subroutine DimFlat( A, B, C, op, d, line_no )
    use iso_c_binding, only: c_char, c_int, c_int64_t, c_funptr, c_ptr, c_null_char, c_null_ptr, c_funloc
    type(Layer), pointer :: A, B, C
    character(len=*), intent(in) :: op
    integer(kind=int64), intent(in) :: d
    integer, intent(in) :: line_no
    interface
       function ldb_dim_flat_c(op, a, na, b, nb, ds, nds, cb, ud) bind(C, name="ldb_dim_flat")
         import :: c_char, c_int64_t, c_int, c_funptr, c_ptr
         integer(c_int) :: ldb_dim_flat_c
         character(kind=c_char), dimension(*), intent(in) :: op
         integer(c_int64_t), dimension(*), intent(in) :: a, b, ds
         integer(c_int64_t), value :: na, nb
         integer(c_int), value :: nds
         type(c_funptr), value :: cb
         type(c_ptr), value :: ud
       end function ldb_dim_flat_c
    end interface
    integer(c_int64_t), allocatable :: ba(:), bb(:)
    integer(c_int64_t) :: na, nb, i, ds(1)
    integer(c_int) :: rc
    logical :: any_angle
    if( .not. associated(A) .or. .not. associated(C) ) error stop "DIM_ check: missing layer"
    if( d < 1 ) then
       ctr_errors = ctr_errors + 1
       write(*,'(A,I0,A)') 'ERROR: line ', line_no, ': '//trim(op)//' needs a threshold >= 1 dbu'
       error stop "DIM_ check threshold"
    end if
    na = A%n_used; nb = 0
    if( associated(B) .and. trim(op) == 'DIM_ENCLOSURE' ) nb = B%n_used
    !> B is not associated for DIM_WIDTH / DIM_SPACE and .and. does not short-circuit: test it apart
    any_angle = A%n_traps > 0
    if( nb > 0 ) any_angle = any_angle .or. B%n_traps > 0
    if( any_angle ) then
       ctr_errors = ctr_errors + 1
       write(*,'(A,I0,A)') 'ERROR: line ', line_no, ': '//trim(op)//' needs rectilinear (box) layers'
       error stop "DIM_ check on any-angle layer"
    end if
    allocate( ba(4*max(na,1_c_int64_t)), bb(4*max(nb,1_c_int64_t)) )
    !$omp parallel do schedule(static) if(na >= 65536)
    do i = 1, na
       ba(4*i-3) = A%layer_boxes(i)%x1; ba(4*i-2) = A%layer_boxes(i)%y1
       ba(4*i-1) = A%layer_boxes(i)%x2; ba(4*i)   = A%layer_boxes(i)%y2
    end do
    !$omp parallel do schedule(static) if(nb >= 65536)
    do i = 1, nb
       bb(4*i-3) = B%layer_boxes(i)%x1; bb(4*i-2) = B%layer_boxes(i)%y1
       bb(4*i-1) = B%layer_boxes(i)%x2; bb(4*i)   = B%layer_boxes(i)%y2
    end do
    ds(1) = int(d, c_int64_t)
    call ClearLayer( C )
    hook_collect_layer => C
    hook_collect_layer_id = 0          !> threshold 0 only (layer 100: zero-length ENCLOSURE edges)
    hook_collect_datatype = -1
    rc = ldb_dim_flat_c( trim(op)//c_null_char, ba, na, bb, nb, ds, 1_c_int, c_funloc(hier_hook_box_cb), c_null_ptr )
    nullify( hook_collect_layer )
    hook_collect_layer_id = -1
    if( rc /= 0 ) then
       ctr_errors = ctr_errors + 1
       write(*,'(A,I0,A,I0)') 'ERROR: line ', line_no, ': '//trim(op)//' failed, rc=', rc
       error stop "DIM_ check failed"
    end if
    C%n_alloc = 0
    if( allocated(C%layer_boxes) ) C%n_alloc = size(C%layer_boxes, kind=int64)
    C%layerState = LAYER_STATE_NONE
    C%is_compact = .false.
    write(*,'(A,A,A,I0,A,I0,A,I0)') ' INFO: ', trim(op), ': d=', d, ' A boxes=', na, ' violation boxes=', C%n_used
  end subroutine DimFlat

  !> "L<layer>_D<datatype>" -> layer, datatype
  logical function parse_ld_name( nm, l, d ) result(ok)
    character(len=*), intent(in) :: nm
    integer, intent(out) :: l, d
    integer :: pD, ios
    ok = .false.; l = -1; d = 0
    if( len_trim(nm) < 4 ) return
    if( nm(1:1) /= 'L' ) return
    pD = index(nm, '_D')
    if( pD < 3 ) return
    read(nm(2:pD-1), *, iostat=ios) l
    if( ios /= 0 .or. l < 0 ) return
    read(nm(pD+2:len_trim(nm)), *, iostat=ios) d
    ok = ( ios == 0 .and. d >= 0 )
  end function parse_ld_name

  subroutine LoadDesignFileByExt(load_design, MAX_LAYERS, filter_ht, filter_prefix)
    type(Design), intent(inout) :: load_design
    integer, intent(in) :: MAX_LAYERS
    type(hash_type), intent(in), optional, target :: filter_ht
    character(len=*), intent(in), optional :: filter_prefix
    character(len=:), allocatable :: fn, ext, lower_ext
    integer :: dot, i
    fn = trim(load_design%fileName)
    dot = index(fn, '.', back=.true.)
    ext = ''
    if(dot > 0) ext = fn(dot+1:)
    lower_ext = ext
    do i=1,len_trim(lower_ext)
       if(lower_ext(i:i)>='A' .and. lower_ext(i:i)<='Z') lower_ext(i:i)=achar(iachar(lower_ext(i:i))+32)
    end do
    if(lower_ext == 'gds' .or. lower_ext == 'gdsii' .or. lower_ext == 'oas' .or. lower_ext == 'oasis') then
       write(*,*) 'INFO: CTR loading GDSII/OASIS design: ', trim(fn)
       !> let hierarchical operations adopt the loader's parsed OASIS model instead of re-reading from disk
       if( lower_ext == 'oas' .or. lower_ext == 'oasis' ) &
            call ldb_hier_adopt_want_c( merge( 1, 0, hier_bool_run == 1 ) )
       if( present(filter_ht) .and. present(filter_prefix) ) then
          call LoadLayoutDBFile(load_design, MAX_LAYERS, filter_ht=filter_ht, filter_prefix=filter_prefix)
       else
          call LoadLayoutDBFile(load_design, MAX_LAYERS)
       end if
       if( AnyAngleEnabled() ) call LoadAnyAngleLayers(load_design, fn)
       call PostProcessDesign(load_design, MAX_LAYERS, min(hash_nitems(load_design%ht), MAX_LAYERS), .false.)
    else if(lower_ext == 'dxf') then
       write(*,*) 'INFO: CTR loading DXF design (any-angle): ', trim(fn)
       call LoadDxfDesign(load_design, MAX_LAYERS, fn)
       call PostProcessDesign(load_design, MAX_LAYERS, min(hash_nitems(load_design%ht), MAX_LAYERS), .false.)
    else
       if( present(filter_ht) .and. present(filter_prefix) ) then
          call parseMagicLayoutFile(load_design, MAX_LAYERS, filter_ht, filter_prefix)
       else
          call parseMagicLayoutFile(load_design, MAX_LAYERS)
       end if
    end if
  end subroutine LoadDesignFileByExt

  subroutine LoadDesignFileByExtHier(load_design, MAX_LAYERS, filter_ht, filter_prefix, lib_files, n_libs, view_cell)
    type(Design), intent(inout) :: load_design
    integer, intent(in) :: MAX_LAYERS
    type(hash_type), intent(in), optional, target :: filter_ht
    character(len=*), intent(in), optional :: filter_prefix
    character(len=*), intent(in), optional :: lib_files(:)
    integer, intent(in), optional :: n_libs
    character(len=*), intent(in), optional :: view_cell   !> cell-scoped extraction (decl celldesign)
    character(len=:), allocatable :: fn, ext, lower_ext
    integer :: dot, i, nlibs
    logical :: filtered
    fn = trim(load_design%fileName)
    nlibs = 0
    if( present(n_libs) ) nlibs = n_libs
    dot = index(fn, '.', back=.true.)
    ext = ''
    if(dot > 0) ext = fn(dot+1:)
    lower_ext = ext
    do i=1,len_trim(lower_ext)
       if(lower_ext(i:i)>='A' .and. lower_ext(i:i)<='Z') lower_ext(i:i)=achar(iachar(lower_ext(i:i))+32)
    end do
    filtered = present(filter_ht) .and. present(filter_prefix)
    if(lower_ext == 'gds' .or. lower_ext == 'gdsii' .or. lower_ext == 'oas' .or. lower_ext == 'oasis') then
       write(*,*) 'INFO: CTR loading GDSII/OASIS design (hierarchical flatten): ', trim(fn)
       !> the hierarchical operations then take the loader's model instead of parsing the file again
       call ldb_hier_adopt_want_c( merge( 1, 0, hier_bool_run == 1 ) )
       if( present(view_cell) ) then
          write(*,*) 'INFO: CTR cell-scoped extraction below cell ', trim(view_cell)
          call LoadLayoutDBFileHier(load_design, MAX_LAYERS, view_cell=trim(view_cell))
          if( AnyAngleEnabled() ) call LoadAnyAngleLayers(load_design, fn, cell=trim(view_cell))
          call PostProcessDesign(load_design, MAX_LAYERS, min(hash_nitems(load_design%ht), MAX_LAYERS), .false.)
          return
       end if
       if( filtered ) then
          if( nlibs > 0 .and. present(lib_files) ) then
             call LoadLayoutDBFileHier(load_design, MAX_LAYERS, filter_ht=filter_ht, filter_prefix=filter_prefix, &
                  lib_files=lib_files, n_libs=nlibs)
          else
             call LoadLayoutDBFileHier(load_design, MAX_LAYERS, filter_ht=filter_ht, filter_prefix=filter_prefix)
          end if
       else
          if( nlibs > 0 .and. present(lib_files) ) then
             call LoadLayoutDBFileHier(load_design, MAX_LAYERS, lib_files=lib_files, n_libs=nlibs)
          else
             call LoadLayoutDBFileHier(load_design, MAX_LAYERS)
          end if
       end if
       if( AnyAngleEnabled() ) then
          if( nlibs > 0 .and. present(lib_files) ) then
             call LoadAnyAngleLayers(load_design, fn, lib_files, nlibs)
          else
             call LoadAnyAngleLayers(load_design, fn)
          end if
       end if
       call PostProcessDesign(load_design, MAX_LAYERS, min(hash_nitems(load_design%ht), MAX_LAYERS), filtered)
    else
       if( filtered ) then
          call parseMagicLayoutFile(load_design, MAX_LAYERS, filter_ht, filter_prefix)
       else
          call parseMagicLayoutFile(load_design, MAX_LAYERS)
       end if
    end if
  end subroutine LoadDesignFileByExtHier

  !> Expand ${VAR}, ${VAR:-default} and $VAR in s (in place).
  !> The output is built with an explicit length cursor: appending through
  !> trim(out)//c would drop every blank (a blank appended in one step is
  !> trimmed away by the next), which merged all exec arguments into one token.
  subroutine ExpandEnvVars(s)
    ! Expand $NAME, ${NAME} and ${NAME:-default} in s. The output length is tracked
    ! explicitly: appending with trim(out)//c dropped every blank (c == ' '), which merged
    ! all arguments of oasout/propdump/defcheck/tech into a single token.
    character(len=*), intent(inout) :: s
    character(len=8192) :: out
    character(len=4096) :: vname, defval
    character(len=:), allocatable :: vval
    integer :: i, n, j, k, o, vlen, st
    logical :: has_default, overflow
    out = ''; o = 0; i = 1; n = len_trim(s); overflow = .false.
    do while (i <= n)
      if (s(i:i) == '$') then
        if (i < n .and. s(i+1:i+1) == '{') then
          j = index(s(i+2:n), '}')
          if (j == 0) then
            call put(s(i:i)); i = i+1; cycle
          end if
          j = i+1+j  ! position of '}'
          vname = s(i+2:j-1)
          has_default = .false.; defval = ''
          k = index(vname, ':-')
          if (k > 0) then
            has_default = .true.
            defval = vname(k+2:)
            vname = vname(1:k-1)
          end if
          call getenv_alloc(trim(vname), vval, st)
          if (st == 0) then
            call put(vval)
          else if (has_default) then
            call put(trim(defval))
          else
            call put(s(i:j))
          end if
          i = j+1
        else
          j = i+1
          do while (j <= n)
            if ((s(j:j) >= 'A' .and. s(j:j) <= 'Z') .or. (s(j:j) >= 'a' .and. s(j:j) <= 'z') .or. &
                (s(j:j) >= '0' .and. s(j:j) <= '9') .or. s(j:j) == '_') then
              j = j+1
            else
              exit
            end if
          end do
          if (j == i+1) then
            call put('$'); i = i+1; cycle
          end if
          vname = s(i+1:j-1)
          call getenv_alloc(trim(vname), vval, st)
          if (st == 0) then
            call put(vval)
          else
            call put(s(i:j-1))
          end if
          i = j
        end if
      else
        call put(s(i:i))
        i = i+1
      end if
    end do
    if (o > len(s)) then
      overflow = .true.
      o = len(s)
    end if
    if (overflow) write(*,'(A,I0,A)') 'WARNING: environment expansion truncated to ', len(s), &
         ' characters: '//trim(out(1:min(o,120)))
    s = out(1:o)
  contains
    subroutine put(str)
      character(len=*), intent(in) :: str
      integer :: m
      m = len(str)
      if (o + m > len(out)) then
        overflow = .true.
        m = len(out) - o
      end if
      if (m > 0) out(o+1:o+m) = str(1:m)
      o = o + max(m, 0)
    end subroutine put
    subroutine getenv_alloc(name, val, stat)
      character(len=*), intent(in) :: name
      character(len=:), allocatable, intent(out) :: val
      integer, intent(out) :: stat
      call get_environment_variable(name, length=vlen, status=stat)
      if (stat /= 0) then
        val = ''
        return
      end if
      allocate(character(len=vlen) :: val)
      if (vlen > 0) call get_environment_variable(name, val, status=stat)
    end subroutine getenv_alloc
  end subroutine ExpandEnvVars

  subroutine ensure_layer_capacity(d, idx)
    type(Design), intent(inout) :: d
    integer, intent(in) :: idx
    type(Layer), allocatable :: tmp_layers(:)
    character(len=1024), allocatable :: tmp_names(:)
    type(Box), allocatable :: boxes(:)
    type(RTreeNode), allocatable :: nodes(:)
    integer :: oldn, oldn_names, newn, k

    if (allocated(d%layers)) then
       oldn = size(d%layers)
    else
       oldn = 0
    end if
    if (allocated(d%layerNames)) then
       oldn_names = size(d%layerNames)
    else
       oldn_names = 0
    end if
    if (idx <= oldn .and. idx <= oldn_names) return

    newn = max(1, max(oldn, oldn_names))
    if (newn < idx) newn = idx
    newn = max(newn, max(oldn, oldn_names) + max(oldn, oldn_names)/2 + 8)

    if (.not. allocated(d%layers) .or. oldn < newn) then
       allocate(tmp_layers(newn))
       do k = 1, oldn                               ! move the big arrays, copy the rest. The array
          ! section selects intrinsic assignment: `=` of two scalar layers is CopyLayer
          call move_alloc( d%layers(k)%layer_boxes, boxes )
          call move_alloc( d%layers(k)%tree%tree_nodes, nodes )
          tmp_layers(k:k) = d%layers(k:k)
          call move_alloc( boxes, tmp_layers(k)%layer_boxes )
          call move_alloc( nodes, tmp_layers(k)%tree%tree_nodes )
       end do
       call move_alloc(tmp_layers, d%layers)
    end if

    if (.not. allocated(d%layerNames) .or. oldn_names < newn) then
       allocate(tmp_names(newn))
       tmp_names = ''
       if (allocated(d%layerNames) .and. oldn_names > 0) tmp_names(1:oldn_names) = d%layerNames(1:oldn_names)
       call move_alloc(tmp_names, d%layerNames)
    end if
  end subroutine ensure_layer_capacity

  !=================================================================
  ! 1) GetLayerFromDBName – the routine you asked for.
  !=================================================================
  subroutine GetLayerFromDBName( full_name, design_hash_table, design_dbs,db_index, input_layer )
    character(len=*),          intent(in)    :: full_name
    type(hash_type),           intent(in)    :: design_hash_table
    type(Design), allocatable, intent(in)    :: design_dbs(:)
    integer,                   intent(out)   :: db_index
    type(Layer),               intent(out)   :: input_layer

    character(len=:), allocatable :: design_name, layer_name
    integer                        :: pos, layer_index
    logical                        :: present

    ! ----------------------------------------------------------------
    ! Split the string on the first ':' – everything left of it is the
    ! design name, everything right of it is the layer name.
    ! ----------------------------------------------------------------
    pos = index(full_name, ':')
    if ( pos == 0 ) then
       error stop "GetLayerFromDBName: missing ':' in '"//trim(full_name)//"'"
    end if

    design_name = trim(full_name(:pos-1))
    layer_name  = trim(full_name(pos+1:))

    ! ----------------------------------------------------------------
    ! Look up the design index.
    ! ----------------------------------------------------------------
    call hash_get( design_hash_table, design_name, db_index, present )
    if ( .not. present ) then
       error stop "GetLayerFromDBName: unknown design '"//design_name//"'"
    end if

    ! ----------------------------------------------------------------
    ! Look up the layer index inside the chosen design.
    ! ----------------------------------------------------------------
    call hash_get( design_dbs(db_index)%ht, layer_name, &
         layer_index, present )   ! we temporarily reuse dummy
    if ( .not. present ) then
       error stop "GetLayerFromDBName: unknown layer '"//layer_name//"'"//" in design '"//design_name//"'"
    end if

    ! ----------------------------------------------------------------
    ! Finally fetch the Layer object.
    ! ----------------------------------------------------------------
    input_layer = design_dbs(db_index)%layers(layer_index)

  end subroutine GetLayerFromDBName

  !> Regression aid: when MAGPARSER_LAYER_DIGEST is set (to anything but 0), print an
  !> order-independent digest of an operation's output layer so that runs (CPU vs GPU,
  logical function LayerDigestEnabled()
    logical, save :: initialized = .false., enabled = .false.
    character(len=16) :: ev
    integer :: evlen, evstat
    if( .not. initialized ) then
       call get_environment_variable( 'MAGPARSER_LAYER_DIGEST', ev, evlen, evstat )
       enabled = ( evstat == 0 .and. evlen > 0 .and. ev(1:1) /= '0' )
       initialized = .true.
    end if
    LayerDigestEnabled = enabled
  end function LayerDigestEnabled

  subroutine PrintLayerDigestValues( lname, line_no, n, area, hsum, hxor )
    character(len=*), intent(in) :: lname
    integer, intent(in) :: line_no
    integer(kind=int64), intent(in) :: n, area, hsum, hxor
    if( .not. LayerDigestEnabled() ) return
    write(*,'(A,I0,A,A,A,I0,A,I0,A,I0,A,I0)') 'LAYER_DIGEST line=', line_no, ' layer=', lname, &
         ' n=', n, ' area=', area, ' hsum=', hsum, ' hxor=', hxor
  end subroutine PrintLayerDigestValues

  !> baseline vs modified build) can be compared exactly. No effect when unset.
  subroutine PrintLayerDigest( lyr, lname, line_no )
    type(Layer), intent(in) :: lyr
    character(len=*), intent(in) :: lname
    integer, intent(in) :: line_no
    integer(kind=int64) :: i, h, hsum, hxor, area, n
    integer(kind=int64), parameter :: M32 = int(z'FFFFFFFF', int64)
    type(Box) :: b
    if( .not. LayerDigestEnabled() ) return
    if( LayerIsAnyAngle( lyr ) ) then
       write(*,'(A,I0,A,A,A,I0,A,I0)') 'LAYER_DIGEST line=', line_no, ' layer=', lname, &
            ' traps=', lyr%n_traps, ' hsum=', AnyAngleDigest( lyr )
       return
    end if
    n = lyr%n_used
    hsum = 0; hxor = 0; area = 0
    if( lyr%is_compact ) then
       !> compact (possibly multi-part) layer: digest the decoded boxes block by block, so the
       !> digest describes the geometry whatever its representation (it used to print n=0)
       call compact_digest( lyr, n, area, hsum, hxor )
    else if( n > 0 .and. allocated( lyr%layer_boxes ) ) then
       !$omp parallel do private(h, b) reduction(+:area,hsum) reduction(ieor:hxor) schedule(static) if( n > 65536_int64 )
       do i = 1, n
          b = lyr%layer_boxes(i)
          area = area + (int(b%x2,int64) - int(b%x1,int64)) * (int(b%y2,int64) - int(b%y1,int64))
          h = iand( int(b%x1, int64) * 73856093_int64, M32 )
          h = iand( ieor( h, int(b%y1, int64) * 19349663_int64 ) * 83492791_int64, M32 )
          h = iand( ieor( h, int(b%x2, int64) * 2654435761_int64 ) * 40503_int64, M32 )
          h = iand( ieor( h, int(b%y2, int64) * 2246822519_int64 ), M32 )
          h = iand( ieor( h, ishft( h, -15 ) ) * 668265263_int64, M32 )
          h = ieor( h, ishft( h, -13 ) )
          hsum = iand( hsum + h, int(z'FFFFFFFFFFFF', int64) )
          hxor = ieor( hxor, h )
       end do
       hsum = iand( hsum, int(z'FFFFFFFFFFFF', int64) )     !> the threads' parts were added up
    end if
    write(*,'(A,I0,A,A,A,I0,A,I0,A,I0,A,I0)') 'LAYER_DIGEST line=', line_no, ' layer=', lname, &
         ' n=', n, ' area=', area, ' hsum=', hsum, ' hxor=', hxor
  end subroutine PrintLayerDigest

  !> PrintLayerDigest of a compact layer (all parts), without expanding it: blocks are decoded
  !> one at a time per thread. Same per-box hash and the same (n, area, hsum mod 2**48, hxor).
  subroutine compact_digest( lyr, n, area, hsum, hxor )
    type(Layer), intent(in), target :: lyr
    integer(kind=int64), intent(out) :: n, area, hsum, hxor
    integer(kind=int64), parameter :: M32 = int(z'FFFFFFFF', int64), M48 = int(z'FFFFFFFFFFFF', int64)
    integer :: ip, np
    integer(kind=int64) :: k, i, nout, h, bs, ba, bx
    type(CompactLayer), pointer :: cp
    type(Box) :: buf(K_CL_BLOCK), b
    n = 0; area = 0; hsum = 0; hxor = 0
    np = 1
    if( allocated( lyr%cextra ) ) np = 1 + size( lyr%cextra )
    do ip = 1, np
       if( ip == 1 ) then
          cp => lyr%compact
       else
          cp => lyr%cextra(ip-1)
       end if
       n = n + cp%n
       bs = 0; ba = 0; bx = 0
       !$omp parallel do private(k, i, nout, h, buf, b) reduction(+:ba) reduction(+:bs) reduction(ieor:bx) &
       !$omp   schedule(dynamic, 256)
       do k = 1, cp%nblk
          call CompactDecodeBlocks( cp, k, k, buf, nout )
          do i = 1, nout
             b = buf(i)
             ba = ba + (int(b%x2,int64) - int(b%x1,int64)) * (int(b%y2,int64) - int(b%y1,int64))
             h = iand( int(b%x1, int64) * 73856093_int64, M32 )
             h = iand( ieor( h, int(b%y1, int64) * 19349663_int64 ) * 83492791_int64, M32 )
             h = iand( ieor( h, int(b%x2, int64) * 2654435761_int64 ) * 40503_int64, M32 )
             h = iand( ieor( h, int(b%y2, int64) * 2246822519_int64 ), M32 )
             h = iand( ieor( h, ishft( h, -15 ) ) * 668265263_int64, M32 )
             h = ieor( h, ishft( h, -13 ) )
             bs = bs + h            !> < 2**32 per box: no int64 overflow below 2**31 boxes
             bx = ieor( bx, h )
          end do
          bs = iand( bs, M48 )      !> keep the private partial sum small (sum is mod 2**48)
       end do
       !$omp end parallel do
       area = area + ba
       hsum = iand( hsum + iand( bs, M48 ), M48 )
       hxor = ieor( hxor, bx )
    end do
  end subroutine compact_digest

  !> `exec measure` of one db:layer reference: heal (PreprocessLayer) when needed, then print
  !> MEASURE line=<n> layer=<ref> boxes= polygons= holes= vertices= area= perimeter= time=
  subroutine MeasureLayerRef( ref, line_no, design_dbs, ht )
    character(len=*), intent(in) :: ref
    integer, intent(in) :: line_no
    type(Design), intent(inout), target :: design_dbs(:)
    type(hash_type), intent(inout) :: ht
    integer :: c, dbi, li
    logical :: found
    type(LayerMeasures) :: m
    real(kind=real64) :: t0, t1
    c = index(ref, ':')
    if( c == 0 ) then
       ctr_errors = ctr_errors + 1
       write(*,'(A,A)') 'ERROR: exec measure: expected db:layer, got ', ref
       return
    end if
    call hash_get( ht, ref(1:c-1), dbi, found )
    if( .not. found ) then
       ctr_errors = ctr_errors + 1
       write(*,'(A,A)') 'ERROR: exec measure: unknown design ', ref(1:c-1)
       return
    end if
    call hash_get( design_dbs(dbi)%ht, ref(c+1:), li, found )
    if( .not. found ) then
       write(*,'(A,I0,A,A,A)') 'MEASURE line=', line_no, ' layer=', ref, ' missing'
       return
    end if
    call cpu_time(t0)
    associate( L => design_dbs(dbi)%layers(li) )
      call RestoreIfSpilled( L )
      if( LayerIsAnyAngle( L ) ) then
         call AnyAngleMeasure( L, m )
      else
      if( L%is_compact ) call LayerExpand( L )
      if( L%n_used > 0 .and. NeedsHealing( L ) ) call PreprocessLayer( L )
      call MeasureDisjointBoxes( L%layer_boxes, L%n_used, m )
      end if
    end associate
    call cpu_time(t1)
    write(*,'(A,I0,A,A,A,A,A,F0.2)') 'MEASURE line=', line_no, ' layer=', ref, ' ', MeasuresToString(m), &
         ' time=', t1 - t0
  end subroutine MeasureLayerRef

  !> `exec waferwarp <db:layer> [key=value ...]`: TSV density map of one die from the healed layer,
  !> NASTRAN wafer model, WAFERWARP report lines. ERROR (and error stop under
  !> abort_on_assert_zero-style use: assert_rtol) when the run or the check fails.
  subroutine WaferWarpRef( args, line_no, design_dbs, ht )
    use iso_c_binding, only: c_char, c_double, c_int32_t, c_null_char
    character(len=*), intent(in) :: args
    integer, intent(in) :: line_no
    type(Design), intent(inout), target :: design_dbs(:)
    type(hash_type), intent(inout) :: ht
    character(len=:), allocatable :: ref, msg
    integer :: c, dbi, li, sp, status, i
    logical :: found
    type(WaferParams) :: p
    type(DieMap) :: dm
    type(WaferResult) :: r
    type(LayerMeasures) :: m
    real(c_double) :: ldbu
    real(real64) :: u, ox, oy, wdie, hdie
    sp = index( args, ' ' )
    if( sp == 0 ) sp = len(args) + 1
    ref = args(1:sp-1)
    c = index( ref, ':' )
    if( c == 0 ) then
       call WaferWarpUsage()
       ctr_errors = ctr_errors + 1
       write(*,'(A,A)') 'ERROR: exec waferwarp: expected db:layer, got ', ref
       return
    end if
    call WaferWarpParseArgs( args(min(sp, len(args)+1):), p, status, msg )
    if( status /= 0 ) then
       call WaferWarpUsage()
       ctr_errors = ctr_errors + 1
       write(*,'(A,A)') 'ERROR: ', msg
       error stop 'exec waferwarp: bad arguments'
    end if
    call hash_get( ht, ref(1:c-1), dbi, found )
    if( .not. found ) then
       ctr_errors = ctr_errors + 1
       write(*,'(A,A)') 'ERROR: exec waferwarp: unknown design ', ref(1:c-1)
       return
    end if
    call hash_get( design_dbs(dbi)%ht, ref(c+1:), li, found )
    if( .not. found ) then
       write(*,'(A,I0,A,A,A)') 'WAFERWARP line=', line_no, ' layer=', ref, ' missing'
       return
    end if
    !> layout unit: unit= or the file's database unit (GDSII/OASIS), else 1 nm
    u = p%unit_um
    if( u <= 0 ) then
       u = 1.0_real64 / GetPrecision()
       if( allocated( design_dbs(dbi)%fileName ) ) then
          if( fdef_layout_dbu( trim(design_dbs(dbi)%fileName)//c_null_char, ldbu ) == 0 ) then
             if( ldbu > 0 ) u = 1.0_real64 / ldbu
          end if
       end if
    end if
    associate( E => design_dbs(dbi)%DESIGN_EXTENT, L => design_dbs(dbi)%layers(li) )
      ox = real( E%x1, real64 ) * u; oy = real( E%y1, real64 ) * u
      wdie = real( E%x2 - E%x1, real64 ) * u; hdie = real( E%y2 - E%y1, real64 ) * u
      if( p%die_w_mm > 0 ) wdie = 1000.0_real64 * p%die_w_mm
      if( p%die_h_mm > 0 ) hdie = 1000.0_real64 * p%die_h_mm
      if( wdie <= 0 .or. hdie <= 0 ) then
         ctr_errors = ctr_errors + 1
         write(*,'(A)') 'ERROR: exec waferwarp: empty design extent; give die=WxH'
         return
      end if
      if( LayerIsAnyAngle( L ) ) then
         ctr_errors = ctr_errors + 1
         write(*,'(A)') 'ERROR: exec waferwarp: any-angle TSV layers are not supported'
         return
      end if
      if( L%is_compact ) call LayerExpand( L )
      if( L%n_used > 0 .and. NeedsHealing( L ) ) call PreprocessLayer( L )
      call MeasureDisjointBoxes( L%layer_boxes, L%n_used, m )
      call DieMapInit( dm, p%tiles, wdie, hdie )
      do i = 1, L%n_used
         call DieMapAddBox( dm, real( L%layer_boxes(i)%x1, real64 )*u - ox, real( L%layer_boxes(i)%y1, real64 )*u - oy, &
              real( L%layer_boxes(i)%x2, real64 )*u - ox, real( L%layer_boxes(i)%y2, real64 )*u - oy )
      end do
    end associate
    call DieMapFinish( dm, real( m%perimeter, real64 )*u, p%liner_um )
    write(*,'(A,I0,A,A,A,ES12.5,A,F0.3,A,F0.3,A,I0,A,ES12.5,A,F0.4)') 'WAFERWARP line=', line_no, ' layer=', ref, &
         ' unit_um=', u, ' die_mm=', wdie/1000, 'x', hdie/1000, ' boxes=', dm%nbox, ' tsv_area_um2=', dm%area_um2, &
         ' liner_share=', dm%liner_share
    write(*,'(A,F0.6,A,F0.6,A,F0.6)') 'WAFERWARP density die_avg=', dm%f_avg, ' tile_min=', minval(dm%dens), &
         ' tile_max=', maxval(dm%dens)
    call WaferWarpRun( p, dm, r, status, msg )
    if( status == 1 ) then
       ctr_errors = ctr_errors + 1
       write(*,'(A,A)') 'ERROR: ', msg
       error stop 'exec waferwarp failed'
    end if
    write(*,'(A,A,A,I0,A,I0,A,I0,A,F0.6,A,F0.6)') 'WAFERWARP model deck=', trim(p%out)//'.inp', ' grids=', r%ngrid, &
         ' elements=', r%nelem, ' compositions=', r%nprop, ' f_die=', r%f_die, ' f_wafer=', r%f_wafer
    write(*,'(A,ES17.9,A,ES17.9,A,ES17.9,A,ES17.9)') 'WAFERWARP closed_form kappa_laminate=', r%kappa_lam, &
         ' bow_laminate_um=', r%bow_lam, ' kappa_stoney=', r%kappa_stoney, ' bow_stoney_um=', r%bow_stoney
    write(*,'(A,2ES12.4,A,2ES12.4)') 'WAFERWARP closed_form stress_tsv_layer_MPa(bot,top)=', r%s_lam_tsv, &
         ' stress_si_MPa(bot,top)=', r%s_lam_si
    if( .not. p%run ) return
    write(*,'(A,ES14.6,A,ES14.6,A,ES14.6,A,ES14.6,A,ES14.6,A,F0.2)') 'WAFERWARP nastran bow_um=', r%bow, &
         ' warp_um=', r%warp, ' kappa_fit=', r%kappa_fit, ' w_center=', r%w_center, ' w_edge=', r%w_edge, &
         ' time=', r%seconds
    write(*,'(A,ES14.6,A,ES14.6)') 'WAFERWARP ratio bow/laminate=', r%bow / merge( r%bow_lam, 1.0_real64, r%bow_lam /= 0 ), &
         ' bow/stoney=', r%bow / merge( r%bow_stoney, 1.0_real64, r%bow_stoney /= 0 )
    write(*,'(A,2ES12.4,A,2ES12.4,A,2ES12.4,A,ES12.4)') 'WAFERWARP stress_MPa tsv_layer(min,max)=', r%s_tsv, &
         ' si(min,max)=', r%s_si, ' centre_tsv(bot,top)=', r%s_tsv_c, ' cu_centre=', r%s_cu_c
    if( abs( r%bow ) > 0.2_real64 * p%thick_um ) write(*,'(A,F0.2,A)') &
         'WARNING: waferwarp: |bow| = ', abs( r%bow ) / p%thick_um, &
         ' x thickness: the linear (small-deflection) answer overestimates a large-deflection wafer'
    if( status == 2 ) then
       ctr_errors = ctr_errors + 1
       write(*,'(A,A)') 'ERROR: ', msg
       error stop 'exec waferwarp: assert_rtol failed'
    end if
  end subroutine WaferWarpRef

  !> `exec ebeampec <db:layer> [key=value ...]`: e-beam proximity-effect correction of the healed
  !> layer (ebeam_pec.f90 + src/ebeampec/ebeampec.py): one dose per box, EBEAMPEC report lines.
  subroutine EbeamPecRef( args, line_no, design_dbs, ht )
    use iso_c_binding, only: c_double, c_null_char
    character(len=*), intent(in) :: args
    integer, intent(in) :: line_no
    type(Design), intent(inout), target :: design_dbs(:)
    type(hash_type), intent(inout) :: ht
    character(len=:), allocatable :: ref, msg
    integer :: c, dbi, li, sp, status, lnum, ios
    integer(int64) :: i
    logical :: found
    type(EbeamParams) :: p
    type(EbeamResult) :: r
    real(c_double) :: ldbu
    real(real64) :: u
    real(real64), allocatable :: bx(:, :)
    sp = index( args, ' ' )
    if( sp == 0 ) sp = len(args) + 1
    ref = args(1:sp-1)
    c = index( ref, ':' )
    if( c == 0 ) then
       call EbeamPecUsage()
       ctr_errors = ctr_errors + 1
       write(*,'(A,A)') 'ERROR: exec ebeampec: expected db:layer, got ', ref
       return
    end if
    call EbeamPecParseArgs( args(min(sp, len(args)+1):), p, status, msg )
    if( status /= 0 ) then
       call EbeamPecUsage()
       ctr_errors = ctr_errors + 1
       write(*,'(A,A)') 'ERROR: ', msg
       error stop 'exec ebeampec: bad arguments'
    end if
    call hash_get( ht, ref(1:c-1), dbi, found )
    if( .not. found ) then
       ctr_errors = ctr_errors + 1
       write(*,'(A,A)') 'ERROR: exec ebeampec: unknown design ', ref(1:c-1)
       return
    end if
    call hash_get( design_dbs(dbi)%ht, ref(c+1:), li, found )
    if( .not. found ) then
       write(*,'(A,I0,A,A,A)') 'EBEAMPEC line=', line_no, ' layer=', ref, ' missing'
       return
    end if
    u = p%unit_um
    if( u <= 0 ) then
       u = 1.0_real64 / GetPrecision()
       if( allocated( design_dbs(dbi)%fileName ) ) then
          if( fdef_layout_dbu( trim(design_dbs(dbi)%fileName)//c_null_char, ldbu ) == 0 ) then
             if( ldbu > 0 ) u = 1.0_real64 / ldbu
          end if
       end if
    end if
    p%unit_um = u
    lnum = 0
    sp = index( ref(c+1:), ':' )
    if( sp > 0 ) then
       read(ref(c+1:c+sp-1),*,iostat=ios) lnum
    else
       read(ref(c+1:),*,iostat=ios) lnum
    end if
    associate( L => design_dbs(dbi)%layers(li) )
      if( LayerIsAnyAngle( L ) ) then
         ctr_errors = ctr_errors + 1
         write(*,'(A)') 'ERROR: exec ebeampec: any-angle layers are not supported (Manhattan boxes only)'
         return
      end if
      if( L%is_compact ) call LayerExpand( L )
      if( L%n_used > 0 .and. NeedsHealing( L ) ) call PreprocessLayer( L )
      if( L%n_used == 0 ) then
         write(*,'(A,I0,A,A,A)') 'EBEAMPEC line=', line_no, ' layer=', ref, ' empty'
         return
      end if
      allocate( bx(4, L%n_used) )
      do i = 1, L%n_used
         bx(1, i) = real( L%layer_boxes(i)%x1, real64 ) * u
         bx(2, i) = real( L%layer_boxes(i)%y1, real64 ) * u
         bx(3, i) = real( L%layer_boxes(i)%x2, real64 ) * u
         bx(4, i) = real( L%layer_boxes(i)%y2, real64 ) * u
      end do
      write(*,'(A,I0,A,A,A,ES12.5,A,I0,A,4(F0.3,:,","))') 'EBEAMPEC line=', line_no, ' layer=', ref, ' unit_um=', u, &
           ' boxes=', L%n_used, ' bbox_um=', minval(bx(1,:)), minval(bx(2,:)), maxval(bx(3,:)), maxval(bx(4,:))
      call EbeamPecRun( p, int( L%n_used, int64 ), bx, lnum, r, status, msg )
    end associate
    if( status == 1 ) then
       ctr_errors = ctr_errors + 1
       write(*,'(A,A)') 'ERROR: ', msg
       error stop 'exec ebeampec failed'
    end if
    if( .not. p%run ) return
    write(*,'(A,G0.6,A,G0.6,A,G0.6,A,G0.6,A,G0.6,A,G0.4)') 'EBEAMPEC psf alpha_um=', p%alpha, ' beta_um=', p%beta, &
         ' eta=', p%eta, ' gamma_um=', p%gamma, ' nu=', p%nu, ' thresh=', p%thresh
    write(*,'(A,A,A,A,A,A,A,I0,A,I0,A,I0,A,I0,A,ES10.3)') 'EBEAMPEC solve backend=', trim(r%backend), &
         ' device=', trim(r%device), ' grid=', trim(r%grid), ' edge_ctrl=', r%edge_ctrl, ' interior_ctrl=', &
         r%interior_ctrl, ' matvecs=', r%matvecs, ' gmres_info=', r%info, ' resid=', r%resid
    write(*,'(A,F0.6,A,F0.6,A,F0.6)') 'EBEAMPEC dose min=', r%dose_min, ' max=', r%dose_max, ' mean=', r%dose_mean
    write(*,'(A,F0.6,A,F0.6,A,ES10.3,A,F0.3)') 'EBEAMPEC before edge_energy_min=', r%before_edge(1), &
         ' max=', r%before_edge(2), ' rms_rel=', r%before_rms, ' cd_err_nm=', r%before_cd_nm
    write(*,'(A,F0.6,A,F0.6,A,ES10.3,A,F0.4)') 'EBEAMPEC after  edge_energy_min=', r%after_edge(1), &
         ' max=', r%after_edge(2), ' rms_rel=', r%after_rms, ' cd_err_nm=', r%after_cd_nm
    if( p%classes > 0 ) write(*,'(A,I0,A,ES10.3,A,F0.4)') 'EBEAMPEC classes=', p%classes, ' rms_rel=', r%quant_rms, &
         ' cd_err_nm=', r%quant_cd_nm
    write(*,'(A,F0.3,A,F0.3,A,F0.3,A,F0.3,A,A)') 'EBEAMPEC time setup_s=', r%setup_s, ' solve_s=', r%solve_s, &
         ' total_s=', r%total_s, ' remote_wall_s=', r%wall_s, ' dose_file=', trim(p%out)//'.dose'
    if( len_trim(r%layout) > 0 ) write(*,'(A,A)') 'EBEAMPEC layout=', trim(r%layout)
    if( status == 2 ) then
       ctr_errors = ctr_errors + 1
       write(*,'(A,A)') 'ERROR: ', msg
       error stop 'exec ebeampec: assertion failed'
    end if
  end subroutine EbeamPecRef

  !> `exec antenna <db> [layer=gds ...] [key=value ...]`: sky130 antenna ratios, plasma charging
  !> damage (PID) solver and repair (antenna_pid.f90). Layers default to the sky130 GDS numbers.
  subroutine AntennaRef( args, line_no, design_dbs, ht )
    use iso_c_binding, only: c_char, c_double, c_int32_t, c_null_char
    character(len=*), intent(in) :: args
    integer, intent(in) :: line_no
    type(Design), intent(inout), target :: design_dbs(:)
    type(hash_type), intent(inout) :: ht
    character(len=:), allocatable :: db, msg
    character(len=32) :: gds(NLAYER)
    integer :: sp, status, dbi, li, l, i
    logical :: found
    type(AntParams) :: p
    type(AntLayout) :: lay
    real(c_double) :: ldbu
    real(real64) :: u
    sp = index( args, ' ' )
    if( sp == 0 ) sp = len(args) + 1
    db = args(1:sp-1)
    gds = LAYER_GDS
    call AntennaParseArgs( args(min(sp, len(args)+1):), p, gds, status, msg )
    if( status /= 0 ) then
       call AntennaUsage()
       ctr_errors = ctr_errors + 1
       write(*,'(A,A)') 'ERROR: ', msg
       error stop 'exec antenna: bad arguments'
    end if
    call hash_get( ht, db, dbi, found )
    if( .not. found ) then
       ctr_errors = ctr_errors + 1
       write(*,'(A,A)') 'ERROR: exec antenna: unknown design ', db
       return
    end if
    u = p%unit_um
    if( u <= 0 ) then
       u = 1.0_real64 / GetPrecision()
       if( allocated( design_dbs(dbi)%fileName ) ) then
          if( fdef_layout_dbu( trim(design_dbs(dbi)%fileName)//c_null_char, ldbu ) == 0 ) then
             if( ldbu > 0 ) u = 1.0_real64 / ldbu
          end if
       end if
    end if
    do l = 1, NLAYER
       call hash_get( design_dbs(dbi)%ht, trim(gds(l)), li, found )
       if( .not. found ) cycle
       associate( LY => design_dbs(dbi)%layers(li) )
         if( LayerIsAnyAngle( LY ) ) then
            ctr_errors = ctr_errors + 1
            write(*,'(A,A)') 'ERROR: exec antenna: any-angle layers are not supported: ', trim(gds(l))
            return
         end if
         if( LY%is_compact ) call LayerExpand( LY )
         if( LY%n_used > 0 .and. NeedsHealing( LY ) ) call PreprocessLayer( LY )
         do i = 1, LY%n_used
            call AntLayoutAdd( lay, l, real( LY%layer_boxes(i)%x1, real64 )*u, real( LY%layer_boxes(i)%y1, real64 )*u, &
                 real( LY%layer_boxes(i)%x2, real64 )*u, real( LY%layer_boxes(i)%y2, real64 )*u )
         end do
       end associate
    end do
    write(*,'(A,I0,A,A,A,ES12.5)') 'ANTENNA line=', line_no, ' design=', db, ' unit_um=', u
    call AntennaRun( lay, p, status, msg )
    if( status /= 0 ) then
       ctr_errors = ctr_errors + 1
       write(*,'(A,A)') 'ERROR: ', msg
       error stop 'exec antenna: assert_violations failed'
    end if
  end subroutine AntennaRef

  !> db:layer operands of an exec antenna line (for the liveness / demand-load scan)
  function AntennaRefsString( args ) result( s )
    character(len=*), intent(in) :: args
    character(len=:), allocatable :: s
    character(len=:), allocatable :: db, msg
    character(len=32) :: gds(NLAYER)
    type(AntParams) :: p
    integer :: sp, status, l
    sp = index( trim(adjustl(args)), ' ' )
    if( sp == 0 ) sp = len_trim(adjustl(args)) + 1
    db = adjustl(args)
    db = db(1:sp-1)
    gds = LAYER_GDS
    call AntennaParseArgs( adjustl(args(min(sp+1, len(args)+1):)), p, gds, status, msg )
    s = ''
    do l = 1, NLAYER
       s = s//' '//db//':'//trim(gds(l))
    end do
  end function AntennaRefsString

  !> `exec drc <db> [key=value ...]`: sky130 periphery BEOL DRC with KLayout sky130A_mr.drc
  !> semantics (drc_sky130.f90 -> db/drc_engine.cpp). source=file (default for a design read from
  !> GDSII/OASIS) lets the engine read the raw polygons; source=layers checks the MAGPARSER boxes.
  subroutine DrcRef( args0, line_no, design_dbs, ht )
    use iso_c_binding, only: c_int32_t, c_int64_t, c_double, c_null_char
    character(len=*), intent(in) :: args0
    character(len=:), allocatable :: args
    character(len=4096) :: ebuf
    integer, intent(in) :: line_no
    type(Design), intent(inout), target :: design_dbs(:)
    type(hash_type), intent(inout) :: ht
    character(len=:), allocatable :: db, msg, src
    character(len=32) :: gds(DRC_NLAYER)
    integer :: sp, status, dbi, li, l
    integer(int64) :: i, n, k, chunk
    logical :: found
    type(DrcParams) :: p
    integer(c_int64_t) :: h, total
    integer(c_int32_t), allocatable :: buf(:)
    real(c_double) :: ldbu
    real(real64) :: u
    ebuf = args0
    call ExpandEnvVars( ebuf )   !> $VAR in csv= / markers= paths
    args = trim(ebuf)
    sp = index( args, ' ' )
    if( sp == 0 ) sp = len(args) + 1
    db = args(1:sp-1)
    do l = 1, DRC_NLAYER
       gds(l) = DRC_LAYER_GDS(l)
    end do
    call DrcParseArgs( args(min(sp, len(args)+1):), p, gds, status, msg )
    if( status /= 0 ) then
       call DrcUsage()
       ctr_errors = ctr_errors + 1
       write(*,'(A,A)') 'ERROR: ', msg
       error stop 'exec drc: bad arguments'
    end if
    call hash_get( ht, db, dbi, found )
    if( .not. found ) then
       ctr_errors = ctr_errors + 1
       write(*,'(A,A)') 'ERROR: exec drc: unknown design ', db
       return
    end if
    src = p%source
    if( len(src) == 0 ) then
       src = 'layers'
       if( allocated( design_dbs(dbi)%fileName ) ) then
          n = len_trim( design_dbs(dbi)%fileName )
          if( n > 4 ) then
             if( design_dbs(dbi)%fileName(n-3:n) == '.oas' .or. design_dbs(dbi)%fileName(n-3:n) == '.gds' .or. &
                  design_dbs(dbi)%fileName(n-3:n) == '.OAS' .or. design_dbs(dbi)%fileName(n-3:n) == '.GDS' ) src = 'file'
          end if
       end if
    end if
    write(*,'(A,I0,A,A,A,A)') 'DRC line=', line_no, ' design=', db, ' rules=sky130 source=', src
    u = 1.0_real64 / GetPrecision()
    if( allocated( design_dbs(dbi)%fileName ) ) then
       if( fdef_layout_dbu( trim(design_dbs(dbi)%fileName)//c_null_char, ldbu ) == 0 ) then
          if( ldbu > 0 ) u = 1.0_real64 / ldbu
       end if
    end if
    h = fdrc_create( real( u, c_double ) )
    if( src == 'file' ) then
       if( .not. allocated( design_dbs(dbi)%fileName ) ) then
          ctr_errors = ctr_errors + 1
          write(*,'(A)') 'ERROR: exec drc: source=file needs a design read from GDSII/OASIS'
          call fdrc_destroy( h )
          return
       end if
       if( fdrc_load_file( h, trim(design_dbs(dbi)%fileName)//c_null_char ) < 0 ) then
          call fdrc_destroy( h )
          error stop 'exec drc: cannot read the layout file'
       end if
    else
       chunk = 1048576_int64
       allocate( buf(4*chunk) )
       do l = 1, DRC_NLAYER
          call hash_get( design_dbs(dbi)%ht, trim(gds(l)), li, found )
          if( .not. found ) cycle
          associate( LY => design_dbs(dbi)%layers(li) )
            if( LayerIsAnyAngle( LY ) ) then
               ctr_errors = ctr_errors + 1
               write(*,'(A,A)') 'ERROR: exec drc: any-angle layers are not supported: ', trim(gds(l))
               call fdrc_destroy( h )
               return
            end if
            if( LY%is_compact ) call LayerExpand( LY )
            if( LY%n_used > 0 .and. NeedsHealing( LY ) ) call PreprocessLayer( LY )
            k = 0
            do i = 1, LY%n_used
               buf(4*k+1) = int( LY%layer_boxes(i)%x1, c_int32_t )
               buf(4*k+2) = int( LY%layer_boxes(i)%y1, c_int32_t )
               buf(4*k+3) = int( LY%layer_boxes(i)%x2, c_int32_t )
               buf(4*k+4) = int( LY%layer_boxes(i)%y2, c_int32_t )
               k = k + 1
               if( k == chunk ) then
                  call fdrc_add_boxes( h, trim(DRC_LAYER_NAME(l))//c_null_char, buf, k )
                  k = 0
               end if
            end do
            if( k > 0 ) call fdrc_add_boxes( h, trim(DRC_LAYER_NAME(l))//c_null_char, buf, k )
            write(*,'(A,A,A,A,A,I0)') 'DRC layer ', trim(DRC_LAYER_NAME(l)), ' <- ', db//':'//trim(gds(l)), &
                 ' boxes=', LY%n_used
          end associate
       end do
       deallocate( buf )
    end if
    total = fdrc_run( h, trim(p%opts)//c_null_char )
    call fdrc_destroy( h )
    if( p%assert_violations >= 0 ) then
       if( total /= p%assert_violations ) then
          ctr_errors = ctr_errors + 1
          write(*,'(A,I0,A,I0)') 'ERROR: exec drc: assert_violations=', p%assert_violations, ' but found ', total
          error stop 'exec drc: assert_violations failed'
       end if
       write(*,'(A,I0)') 'DRC assert_violations ok: ', total
    end if
  end subroutine DrcRef

  !> `exec metalfill <db> [key=value ...]`: density-driven, DRC/LVS/timing-aware SKY130 dummy metal fill
  !> of the GDSII/OASIS file behind <db> (db/metal_fill.cpp).  Writes out= (fill only, L/28) and/or
  !> merged= (flat copy + fill); `fail=1` stops the run when a self-check (DRC clearance, fill
  !> width/area/space/grid, LVS isolation, timing budget) fails.  Options: docs/metalfill/README.md.
  subroutine MetalFillRef( args, line_no, design_dbs, ht )
    use iso_c_binding, only: c_char, c_int, c_null_char
    character(len=*), intent(in) :: args
    integer, intent(in) :: line_no
    type(Design), intent(inout), target :: design_dbs(:)
    type(hash_type), intent(inout) :: ht
    interface
       integer(c_int) function fmfill_run( path, opts ) bind(C, name='fmfill_run')
         import :: c_char, c_int
         character(kind=c_char), intent(in) :: path(*), opts(*)
       end function fmfill_run
    end interface
    character(len=:), allocatable :: db, opts
    character(len=4096) :: buf
    integer :: sp, dbi, rc
    logical :: found, abort_fail
    buf = args
    call ExpandEnvVars( buf )
    sp = index( trim(buf), ' ' )
    if( sp == 0 ) sp = len_trim(buf) + 1
    db = buf(1:sp-1)
    opts = ' '
    if( sp <= len_trim(buf) ) opts = trim(adjustl(buf(sp:)))
    abort_fail = index( ' '//opts//' ', ' fail=1 ' ) > 0
    call hash_get( ht, db, dbi, found )
    if( .not. found ) then
       ctr_errors = ctr_errors + 1
       write(*,'(A,A)') 'ERROR: exec metalfill: unknown design ', db
       return
    end if
    if( .not. allocated( design_dbs(dbi)%fileName ) ) then
       ctr_errors = ctr_errors + 1
       write(*,'(A)') 'ERROR: exec metalfill: the design must be read from a GDSII/OASIS file'
       return
    end if
    write(*,'(A,I0,A,A,A,A)') 'METALFILL line=', line_no, ' design=', db, ' file=', trim(design_dbs(dbi)%fileName)
    rc = fmfill_run( trim(design_dbs(dbi)%fileName)//c_null_char, trim(opts)//c_null_char )
    if( rc /= 0 ) then
       write(*,'(A,I0)') 'METALFILL: FAIL rc=', rc
       if( abort_fail ) error stop 'exec metalfill: self-check failed (fail=1)'
    else
       write(*,'(A)') 'METALFILL: PASS'
    end if
  end subroutine MetalFillRef

  !> db:layer operands of an exec drc line (for the liveness / demand-load scan)
  function DrcRefsString( args ) result( s )
    character(len=*), intent(in) :: args
    character(len=:), allocatable :: s
    character(len=:), allocatable :: db, msg
    character(len=32) :: gds(DRC_NLAYER)
    type(DrcParams) :: p
    integer :: sp, status, l
    sp = index( trim(adjustl(args)), ' ' )
    if( sp == 0 ) sp = len_trim(adjustl(args)) + 1
    db = adjustl(args)
    db = db(1:sp-1)
    do l = 1, DRC_NLAYER
       gds(l) = DRC_LAYER_GDS(l)
    end do
    call DrcParseArgs( adjustl(args(min(sp+1, len(args)+1):)), p, gds, status, msg )
    s = ''
    do l = 1, DRC_NLAYER
       s = s//' '//db//':'//trim(gds(l))
    end do
  end function DrcRefsString

  !> exec density <db:layer> [window_um [min [max]]] [step=um] [dbu=um] [extent=x0,y0,x1,y1] [csv=file] [fail=1]
  !> CMP pattern-density check.  The layer is healed (interior-disjoint boxes), its exact area is
  !> accumulated on a grid of step x step cells (int64 dbu^2), and every window of window x window
  !> stepped by `step` inside the extent is summed from 2-D prefix sums: O(boxes + cells), exact.
  !> window must be a multiple of step (SKY130 met pd rules: 700 um window, 70 um step).
  !> extent defaults to the layer bbox (pass the die / prBoundary extent for sign-off).  Windows
  !> that overhang the extent are clipped and divided by their clipped area.  dbu defaults to
  !> the database unit of the run.  Prints CMP_DENSITY ... PASS|FAIL; fail=1 aborts the run on FAIL.
  subroutine DensityLayerRef( args, line_no, design_dbs, ht, ok, ref )
    character(len=*), intent(in) :: args
    integer, intent(in) :: line_no
    type(Design), intent(inout), target :: design_dbs(:)
    type(hash_type), intent(inout) :: ht
    logical, intent(out) :: ok
    character(len=*), intent(out) :: ref
    character(len=1024) :: tok(16), rest, csvpath
    integer :: ntok, k, c, dbi, li, ios, npos, u
    real(kind=real64) :: win_um, step_um, dmin, dmax, dbu_um, ext(4), d, dlo, dhi, garea_ext
    integer(int64) :: s, w, m, ex0, ey0, ex1, ey1, nx, ny, ix, iy, i, j, cx0, cx1, cy0, cy1
    integer(int64) :: bx0, by0, bx1, by1, ox0, oy0, ox1, oy1, nbad, nwin, mx, my, wx1, wy1, wa, tot
    integer(int64), allocatable :: cellA(:,:), pre(:,:)
    integer(int64) :: lox, loy, hix, hiy
    logical :: found, have_ext, abort_fail, have_csv
    ok = .false.; ref = ''
    tok = ''; ntok = 0; rest = adjustl(args)
    call ExpandEnvVars(rest)
    do while( len_trim(rest) > 0 .and. ntok < size(tok) )
       k = index( trim(rest), ' ' ); ntok = ntok + 1
       if( k == 0 ) then
          tok(ntok) = trim(rest); rest = ''
       else
          tok(ntok) = rest(1:k-1); rest = adjustl(rest(k+1:))
       end if
    end do
    if( ntok < 1 ) then
       ctr_errors = ctr_errors + 1
       write(*,'(A)') 'ERROR: exec density: expected db:layer'; return
    end if
    ref = trim(tok(1))
    win_um = 700.0_real64; step_um = -1.0_real64; dmin = 0.0_real64; dmax = 1.0_real64
    dbu_um = 1.0_real64 / GetPrecision(); have_ext = .false.; csvpath = ''; abort_fail = .false.
    npos = 0
    do k = 2, ntok
       c = index(tok(k), '=')
       if( c == 0 ) then
          npos = npos + 1
          select case( npos )
          case(1); read(tok(k), *, iostat=ios) win_um
          case(2); read(tok(k), *, iostat=ios) dmin
          case(3); read(tok(k), *, iostat=ios) dmax
          case default; ios = 1
          end select
       else
          select case( tok(k)(1:c-1) )
          case('step');   read(tok(k)(c+1:), *, iostat=ios) step_um
          case('dbu');    read(tok(k)(c+1:), *, iostat=ios) dbu_um
          case('extent'); read(tok(k)(c+1:), *, iostat=ios) ext; have_ext = (ios == 0)
          case('csv');    csvpath = tok(k)(c+1:); ios = 0
          case('fail');   abort_fail = ( trim(tok(k)(c+1:)) == '1' ); ios = 0
          case default;   ios = 1
          end select
       end if
       if( ios /= 0 ) then
          ctr_errors = ctr_errors + 1
          write(*,'(A,A)') 'ERROR: exec density: bad argument ', trim(tok(k)); return
       end if
    end do
    if( step_um <= 0.0_real64 ) step_um = win_um
    if( .not. ( win_um > 0.0_real64 .and. step_um > 0.0_real64 .and. dbu_um > 0.0_real64 .and. &
         dmin >= 0.0_real64 .and. dmax <= 1.0_real64 .and. dmin <= dmax ) ) then
       ctr_errors = ctr_errors + 1
       write(*,'(A)') 'ERROR: exec density: need window>0, step>0, dbu>0, 0<=min<=max<=1'; return
    end if
    s = nint( step_um / dbu_um, int64 ); w = nint( win_um / dbu_um, int64 )
    if( s <= 0 .or. mod( w, s ) /= 0 ) then
       ctr_errors = ctr_errors + 1
       write(*,'(A)') 'ERROR: exec density: window must be a positive multiple of step'; return
    end if
    m = w / s
    c = index(ref, ':')
    if( c == 0 ) then
       ctr_errors = ctr_errors + 1
       write(*,'(A,A)') 'ERROR: exec density: expected db:layer, got ', trim(ref); return
    end if
    call hash_get( ht, ref(1:c-1), dbi, found )
    if( found ) call hash_get( design_dbs(dbi)%ht, trim(ref(c+1:)), li, found )
    if( .not. found ) then
       ctr_errors = ctr_errors + 1
       write(*,'(A,A)') 'ERROR: exec density: unknown layer ', trim(ref); return
    end if
    associate( L => design_dbs(dbi)%layers(li) )
      call RestoreIfSpilled( L )
      if( LayerIsAnyAngle( L ) ) then
         ctr_errors = ctr_errors + 1
         write(*,'(A)') 'ERROR: exec density: any-angle layer not supported (fracture first)'; return
      end if
      !> Multi-threaded C++ CMP density path (reuses cached FlatMerged / FileParts when as_loaded,
      !> or heals & clips in parallel without building a 2.5 GB Fortran R-tree).
      block
        use iso_c_binding, only: c_char, c_int, c_int64_t, c_double, c_ptr, c_null_ptr, c_null_char, c_loc
        interface
           function ldb_density_mem_c(in_path, la, da, boxes, nboxes, is_healed, keep_merged, &
                has_e, ext4, step_d, win_d, dmin_d, dmax_d, dbu_d, csv_p, out_i, out_d) &
                bind(C, name="ldb_density_mem")
             import :: c_char, c_int, c_int64_t, c_double, c_ptr
             integer(c_int) :: ldb_density_mem_c
             character(kind=c_char), intent(in) :: in_path(*), csv_p(*)
             integer(c_int), value :: la, da, is_healed, keep_merged, has_e
             type(c_ptr), value :: boxes
             integer(c_int64_t), value :: nboxes, step_d, win_d
             integer(c_int64_t), intent(in) :: ext4(4)
             real(c_double), value :: dmin_d, dmax_d, dbu_d
             integer(c_int64_t), intent(out) :: out_i(11)
             real(c_double), intent(out) :: out_d(2)
           end function ldb_density_mem_c
        end interface
        integer(c_int64_t) :: c_ext(4), out_i(11)
        real(c_double) :: out_d(2)
        character(len=:), allocatable :: fn_d, ext_s
        character(len=32) :: dkey
        integer :: aL, aD, dpos, dv, rc_d
        logical :: as_oas, dhit
        type(c_ptr) :: pbox
        c_ext = 0_c_int64_t
        if( have_ext ) then
           c_ext(1) = nint(ext(1)/dbu_um, int64); c_ext(2) = nint(ext(2)/dbu_um, int64)
           c_ext(3) = nint(ext(3)/dbu_um, int64); c_ext(4) = nint(ext(4)/dbu_um, int64)
           if( c_ext(3) <= c_ext(1) .or. c_ext(4) <= c_ext(2) ) then
              ctr_errors = ctr_errors + 1
              write(*,'(A)') 'ERROR: exec density: empty extent'; return
           end if
        end if
        as_oas = .false.; aL = 0; aD = 0; fn_d = ''
        if( hier_bool_run == 1 .and. allocated( design_dbs(dbi)%fileName ) ) then
           fn_d = trim(design_dbs(dbi)%fileName)
           dpos = index(fn_d, '.', back=.true.)
           if( dpos > 0 ) then
              ext_s = lower_f(fn_d(dpos+1:))
              if( ext_s == 'oas' .or. ext_s == 'oasis' ) then
                 write(dkey,'(I0,A,I0)') dbi, ':', li
                 call hash_get( hier_dirty, trim(dkey), dv, dhit )
                 if( .not. dhit ) then
                    write(dkey,'(I0,A)') dbi, ':*'
                    call hash_get( hier_dirty, trim(dkey), dv, dhit )
                 end if
                 if( .not. dhit ) as_oas = parse_ld_name( design_dbs(dbi)%layerNames(li), aL, aD )
              end if
           end if
        end if
        rc_d = -1
        if( as_oas ) then
           rc_d = int( ldb_density_mem_c( fn_d//c_null_char, int(aL,c_int), int(aD,c_int), &
                c_null_ptr, 0_c_int64_t, 0_c_int, 1_c_int, merge(1_c_int,0_c_int,have_ext), c_ext, &
                int(s,c_int64_t), int(w,c_int64_t), real(dmin,c_double), real(dmax,c_double), &
                real(dbu_um,c_double), trim(csvpath)//c_null_char, out_i, out_d ) )
        end if
        if( rc_d /= 0 .and. rc_d /= 4 .and. rc_d /= 5 .and. rc_d /= 6 .and. rc_d /= 7 ) then
           if( L%is_compact ) call LayerExpand( L, build_tree=.false. )
           pbox = c_null_ptr
           if( L%n_used > 0 ) pbox = c_loc( L%layer_boxes(1) )
           rc_d = int( ldb_density_mem_c( ''//c_null_char, 0_c_int, 0_c_int, &
                pbox, int(L%n_used,c_int64_t), merge(1_c_int,0_c_int,.not. NeedsHealing(L)), 0_c_int, &
                merge(1_c_int,0_c_int,have_ext), c_ext, int(s,c_int64_t), int(w,c_int64_t), &
                real(dmin,c_double), real(dmax,c_double), real(dbu_um,c_double), &
                trim(csvpath)//c_null_char, out_i, out_d ) )
        end if
        if( rc_d == 4 ) then
           ctr_errors = ctr_errors + 1
           write(*,'(A,A)') 'ERROR: exec density: empty layer and no extent= ', trim(ref); return
        else if( rc_d == 5 ) then
           ctr_errors = ctr_errors + 1
           write(*,'(A)') 'ERROR: exec density: empty extent'; return
        else if( rc_d == 6 ) then
           ctr_errors = ctr_errors + 1
           write(*,'(A)') 'ERROR: exec density: step too small for the extent (> 1e8 cells)'; return
        else if( rc_d == 7 ) then
           ctr_errors = ctr_errors + 1
           write(*,'(A,A)') 'ERROR: exec density: cannot write ', trim(csvpath); return
        else if( rc_d == 0 ) then
           if( .not. have_ext ) &
                write(*,'(A)') 'WARNING: exec density: extent defaults to the layer bbox; pass extent= (die) for sign-off'
           tot  = int(out_i(1), int64); nwin = int(out_i(2), int64); nbad = int(out_i(3), int64)
           lox  = int(out_i(4), int64); loy  = int(out_i(5), int64)
           hix  = int(out_i(6), int64); hiy  = int(out_i(7), int64)
           ex0  = int(out_i(8), int64); ey0  = int(out_i(9), int64)
           ex1  = int(out_i(10), int64); ey1 = int(out_i(11), int64)
           dlo  = real(out_d(1), real64); dhi = real(out_d(2), real64)
           garea_ext = real(ex1-ex0, real64) * real(ey1-ey0, real64)
           write(*,'(A,I0,A,A,A,F0.3,A,F0.3,A,I0,A,I0)') 'CMP_DENSITY line=', line_no, ' layer=', trim(ref), &
                ' window_um=', win_um, ' step_um=', step_um, ' windows=', nwin, ' bad=', nbad
           write(*,'(A,F0.6,A,F0.6,A,F0.3,A,F0.3,A,F0.6,A,F0.3,A,F0.3,A,F0.4,A,F0.4)') '  global=', real(tot,real64)/garea_ext, &
                ' min=', dlo, ' at (', real(lox,real64)*dbu_um, ',', real(loy,real64)*dbu_um, ') max=', dhi, &
                ' at (', real(hix,real64)*dbu_um, ',', real(hiy,real64)*dbu_um, ') limits=', dmin, '..', dmax
           ok = ( nbad == 0 )
           if( ok ) then
              write(*,'(A)') '  CMP_DENSITY: PASS'
           else
              write(*,'(A)') '  CMP_DENSITY: FAIL'
              if( abort_fail ) error stop 'exec density: window density out of range (fail=1)'
           end if
           return
        end if
      end block
      if( L%is_compact ) call LayerExpand( L, build_tree=.false. )
      if( L%n_used > 0 .and. NeedsHealing( L ) ) call PreprocessLayer( L )
      if( have_ext ) then
         ex0 = nint(ext(1)/dbu_um, int64); ey0 = nint(ext(2)/dbu_um, int64)
         ex1 = nint(ext(3)/dbu_um, int64); ey1 = nint(ext(4)/dbu_um, int64)
      else
         if( L%n_used <= 0 ) then
            ctr_errors = ctr_errors + 1
            write(*,'(A,A)') 'ERROR: exec density: empty layer and no extent= ', trim(ref); return
         end if
         ex0 = huge(ex0); ey0 = huge(ey0); ex1 = -huge(ex1); ey1 = -huge(ey1)
         do i = 1, L%n_used
            ex0 = min(ex0, int(L%layer_boxes(i)%x1, int64)); ey0 = min(ey0, int(L%layer_boxes(i)%y1, int64))
            ex1 = max(ex1, int(L%layer_boxes(i)%x2, int64)); ey1 = max(ey1, int(L%layer_boxes(i)%y2, int64))
         end do
         write(*,'(A)') 'WARNING: exec density: extent defaults to the layer bbox; pass extent= (die) for sign-off'
      end if
      if( ex1 <= ex0 .or. ey1 <= ey0 ) then
         ctr_errors = ctr_errors + 1
         write(*,'(A)') 'ERROR: exec density: empty extent'; return
      end if
      nx = (ex1 - ex0 + s - 1) / s; ny = (ey1 - ey0 + s - 1) / s
      if( nx * ny > 100000000_int64 ) then
         ctr_errors = ctr_errors + 1
         write(*,'(A)') 'ERROR: exec density: step too small for the extent (> 1e8 cells)'; return
      end if
      allocate( cellA(0:nx-1, 0:ny-1) ); cellA = 0
      tot = 0
      do i = 1, L%n_used
         bx0 = max( int(L%layer_boxes(i)%x1, int64), ex0 ); by0 = max( int(L%layer_boxes(i)%y1, int64), ey0 )
         bx1 = min( int(L%layer_boxes(i)%x2, int64), ex1 ); by1 = min( int(L%layer_boxes(i)%y2, int64), ey1 )
         if( bx1 <= bx0 .or. by1 <= by0 ) cycle
         tot = tot + (bx1 - bx0) * (by1 - by0)
         cx0 = (bx0 - ex0) / s; cx1 = (bx1 - 1 - ex0) / s
         cy0 = (by0 - ey0) / s; cy1 = (by1 - 1 - ey0) / s
         do iy = cy0, cy1
            oy0 = max( by0, ey0 + iy*s ); oy1 = min( by1, ey0 + (iy+1)*s )
            do ix = cx0, cx1
               ox0 = max( bx0, ex0 + ix*s ); ox1 = min( bx1, ex0 + (ix+1)*s )
               cellA(ix, iy) = cellA(ix, iy) + (ox1 - ox0) * (oy1 - oy0)
            end do
         end do
      end do
    end associate
    allocate( pre(0:nx, 0:ny) ); pre = 0
    do iy = 0, ny-1
       do ix = 0, nx-1
          pre(ix+1, iy+1) = cellA(ix, iy) + pre(ix, iy+1) + pre(ix+1, iy) - pre(ix, iy)
       end do
    end do
    deallocate( cellA )
    mx = min( m, nx ); my = min( m, ny )          !> extent smaller than a window: one clipped window
    have_csv = .false.   !> newunit= returns a negative unit number
    if( len_trim(csvpath) > 0 ) then
       open( newunit=u, file=trim(csvpath), status='replace', action='write', iostat=ios )
       if( ios /= 0 ) then
          ctr_errors = ctr_errors + 1
          write(*,'(A,A)') 'ERROR: exec density: cannot write ', trim(csvpath)
       else
          have_csv = .true.
          write(u,'(A)') 'x0_um,y0_um,x1_um,y1_um,density'
       end if
    end if
    nbad = 0; nwin = 0; dlo = huge(dlo); dhi = -1.0_real64
    lox = 0; loy = 0; hix = 0; hiy = 0
    do j = 0, ny - my
       do i = 0, nx - mx
          wx1 = min( ex0 + (i+mx)*s, ex1 ); wy1 = min( ey0 + (j+my)*s, ey1 )
          wa = ( wx1 - (ex0 + i*s) ) * ( wy1 - (ey0 + j*s) )
          if( wa <= 0 ) cycle
          d = real( pre(i+mx, j+my) - pre(i, j+my) - pre(i+mx, j) + pre(i, j), real64 ) / real( wa, real64 )
          nwin = nwin + 1
          if( d < dmin .or. d > dmax ) nbad = nbad + 1
          if( d < dlo ) then
             dlo = d; lox = ex0 + i*s; loy = ey0 + j*s
          end if
          if( d > dhi ) then
             dhi = d; hix = ex0 + i*s; hiy = ey0 + j*s
          end if
          if( have_csv ) write(u,'(4(F0.4,A),F0.6)') real(ex0+i*s,real64)*dbu_um, ',', real(ey0+j*s,real64)*dbu_um, ',', &
               real(wx1,real64)*dbu_um, ',', real(wy1,real64)*dbu_um, ',', d
       end do
    end do
    if( have_csv ) close(u)
    garea_ext = real(ex1-ex0, real64) * real(ey1-ey0, real64)
    write(*,'(A,I0,A,A,A,F0.3,A,F0.3,A,I0,A,I0)') 'CMP_DENSITY line=', line_no, ' layer=', trim(ref), &
         ' window_um=', win_um, ' step_um=', step_um, ' windows=', nwin, ' bad=', nbad
    write(*,'(A,F0.6,A,F0.6,A,F0.3,A,F0.3,A,F0.6,A,F0.3,A,F0.3,A,F0.4,A,F0.4)') '  global=', real(tot,real64)/garea_ext, &
         ' min=', dlo, ' at (', real(lox,real64)*dbu_um, ',', real(loy,real64)*dbu_um, ') max=', dhi, &
         ' at (', real(hix,real64)*dbu_um, ',', real(hiy,real64)*dbu_um, ') limits=', dmin, '..', dmax
    ok = ( nbad == 0 )
    if( ok ) then
       write(*,'(A)') '  CMP_DENSITY: PASS'
    else
       write(*,'(A)') '  CMP_DENSITY: FAIL'
       if( abort_fail ) error stop 'exec density: window density out of range (fail=1)'
    end if
  end subroutine DensityLayerRef

  subroutine MetricCountRef( ref, line_no, design_dbs, ht )
    character(len=*), intent(in) :: ref
    integer, intent(in) :: line_no
    type(Design), intent(inout), target :: design_dbs(:)
    type(hash_type), intent(inout) :: ht
    integer :: c, dbi, li
    logical :: found
    integer(kind=int64) :: cnt
    c = index(ref, ':')
    if( c == 0 ) then
       ctr_errors = ctr_errors + 1
       write(*,'(A,A)') 'ERROR: exec count: expected db:layer, got ', ref
       return
    end if
    call hash_get( ht, ref(1:c-1), dbi, found )
    if( .not. found ) then
       ctr_errors = ctr_errors + 1
       write(*,'(A,A)') 'ERROR: exec count: unknown design ', ref(1:c-1)
       return
    end if
    call hash_get( design_dbs(dbi)%ht, ref(c+1:), li, found )
    if( .not. found ) then
       write(*,'(A,I0,A,A,A)') 'COUNT line=', line_no, ' layer=', ref, ' missing'
       return
    end if
    associate( L => design_dbs(dbi)%layers(li) )
      call RestoreIfSpilled( L )
      if( L%is_compact ) call LayerExpand( L )
      if( LayerIsAnyAngle( L ) ) then
         ! count trapezoids/boxes in any-angle store
         if( L%n_traps > 0 ) then
            cnt = L%n_traps
         else
            cnt = L%n_used
         end if
      else
         cnt = L%n_used
      end if
    end associate
    write(*,'(A,I0,A,A,A,I0)') 'COUNT line=', line_no, ' layer=', ref, ' count=', cnt
  end subroutine MetricCountRef

  subroutine MetricAreaRef( ref, line_no, design_dbs, ht )
    character(len=*), intent(in) :: ref
    integer, intent(in) :: line_no
    type(Design), intent(inout), target :: design_dbs(:)
    type(hash_type), intent(inout) :: ht
    integer :: c, dbi, li
    logical :: found
    type(LayerMeasures) :: m
    real(kind=real64) :: t0, t1
    c = index(ref, ':')
    if( c == 0 ) then
       ctr_errors = ctr_errors + 1
       write(*,'(A,A)') 'ERROR: exec area: expected db:layer, got ', ref
       return
    end if
    call hash_get( ht, ref(1:c-1), dbi, found )
    if( .not. found ) then
       ctr_errors = ctr_errors + 1
       write(*,'(A,A)') 'ERROR: exec area: unknown design ', ref(1:c-1)
       return
    end if
    call hash_get( design_dbs(dbi)%ht, ref(c+1:), li, found )
    if( .not. found ) then
       write(*,'(A,I0,A,A,A)') 'AREA line=', line_no, ' layer=', ref, ' missing'
       return
    end if
    call cpu_time(t0)
    associate( L => design_dbs(dbi)%layers(li) )
      call RestoreIfSpilled( L )
      if( LayerIsAnyAngle( L ) ) then
         call AnyAngleMeasure( L, m )
      else
         if( L%is_compact ) call LayerExpand( L )
         if( L%n_used > 0 .and. NeedsHealing( L ) ) call PreprocessLayer( L )
         call MeasureDisjointBoxes( L%layer_boxes, L%n_used, m )
      end if
    end associate
    call cpu_time(t1)
    write(*,'(A,I0,A,A,A,I0,A,F0.2)') 'AREA line=', line_no, ' layer=', ref, ' area=', m%area, ' time=', t1-t0
  end subroutine MetricAreaRef

  subroutine MetricBBoxRef( ref, line_no, design_dbs, ht )
    character(len=*), intent(in) :: ref
    integer, intent(in) :: line_no
    type(Design), intent(inout), target :: design_dbs(:)
    type(hash_type), intent(inout) :: ht
    integer :: c, dbi, li
    logical :: found
    integer(kind=int64) :: i
    integer(kind=K_COORDINATE_KIND) :: minx, miny, maxx, maxy
    logical :: have
    c = index(ref, ':')
    if( c == 0 ) then
       ctr_errors = ctr_errors + 1
       write(*,'(A,A)') 'ERROR: exec bbox: expected db:layer, got ', ref
       return
    end if
    call hash_get( ht, ref(1:c-1), dbi, found )
    if( .not. found ) then
       ctr_errors = ctr_errors + 1
       write(*,'(A,A)') 'ERROR: exec bbox: unknown design ', ref(1:c-1)
       return
    end if
    call hash_get( design_dbs(dbi)%ht, ref(c+1:), li, found )
    if( .not. found ) then
       write(*,'(A,I0,A,A,A)') 'BBOX line=', line_no, ' layer=', ref, ' missing'
       return
    end if
    have = .false.
    minx = 0; miny = 0; maxx = 0; maxy = 0
    associate( L => design_dbs(dbi)%layers(li) )
      call RestoreIfSpilled( L )
      if( L%is_compact ) call LayerExpand( L )
      call TrapLayerWarm( L )
      if( LayerIsAnyAngle( L ) ) then
         ! compute from traps if present, else boxes
         if( L%n_traps > 0 ) then
            do i = 1, L%n_traps
               if( .not. have ) then
                  minx = int(L%traps(i)%l%ax, K_COORDINATE_KIND); maxx = int(L%traps(i)%r%ax, K_COORDINATE_KIND)
                  miny = int(L%traps(i)%y1, K_COORDINATE_KIND); maxy = int(L%traps(i)%y2, K_COORDINATE_KIND)
                  have = .true.
               else
                  minx = min(minx, int(L%traps(i)%l%ax, K_COORDINATE_KIND))
                  maxx = max(maxx, int(L%traps(i)%r%ax, K_COORDINATE_KIND))
                  miny = min(miny, int(L%traps(i)%y1, K_COORDINATE_KIND))
                  maxy = max(maxy, int(L%traps(i)%y2, K_COORDINATE_KIND))
               end if
            end do
         else if( L%n_used > 0 ) then
            do i = 1, L%n_used
               if( .not. have ) then
                  minx = L%layer_boxes(i)%x1; miny = L%layer_boxes(i)%y1
                  maxx = L%layer_boxes(i)%x2; maxy = L%layer_boxes(i)%y2
                  have = .true.
               else
                  minx = min(minx, L%layer_boxes(i)%x1); maxx = max(maxx, L%layer_boxes(i)%x2)
                  miny = min(miny, L%layer_boxes(i)%y1); maxy = max(maxy, L%layer_boxes(i)%y2)
               end if
            end do
         end if
      else
         if( L%n_used > 0 ) then
            do i = 1, L%n_used
               if( .not. have ) then
                  minx = L%layer_boxes(i)%x1; miny = L%layer_boxes(i)%y1
                  maxx = L%layer_boxes(i)%x2; maxy = L%layer_boxes(i)%y2
                  have = .true.
               else
                  minx = min(minx, L%layer_boxes(i)%x1); maxx = max(maxx, L%layer_boxes(i)%x2)
                  miny = min(miny, L%layer_boxes(i)%y1); maxy = max(maxy, L%layer_boxes(i)%y2)
               end if
            end do
         end if
      end if
    end associate
    if( .not. have ) then
       write(*,'(A,I0,A,A,A)') 'BBOX line=', line_no, ' layer=', ref, ' empty'
    else
       write(*,'(A,I0,A,A,A,I0,A,I0,A,I0,A,I0,A)') 'BBOX line=', line_no, ' layer=', ref, ' (', minx, ',', miny, ')-(', maxx, ',', maxy, ')'
    end if
  end subroutine MetricBBoxRef

  subroutine ParseControlFile( fileName, MAX_LAYERS )
    character(len=*), intent(in) :: fileName
    integer, intent(in) :: MAX_LAYERS
    !> design-db table size; a decl beyond it is a clear error (was 32, silently out of bounds)
    integer, parameter  :: K_MAX_DBS = 1024
    character(len=4096) :: line, rest   !> FASCL lambdas make long lines
    !> exec run front end (NormalizeRunLine) and aliasing guard (`X = X op Y`)
    character(len=4096) :: run_norm
    character(len=64)   :: run_op
    character(len=256)  :: run_rhs2
    integer             :: run_nargs
    integer(kind=int64) :: vr_lo, vr_hi   !> DIM_ threshold / POLY_ predicate range (dbu, dbu^2)
    real(kind=real64)   :: run_args(16)
    type(Layer), target :: alias_scratch
    type(Layer), pointer :: alias_real
    logical :: lhs_aliased, too_long
    character(len=32) :: spill_suffix
    character(len=4096) :: keyword
    character(len=:), allocatable :: primary_operator, rhs2_source_name
    logical :: units_fixed                       !> by a design, `var precision` or distances already used
    integer :: unit, ios, pos, line_number, db_count, i
    logical :: compact_on, dag_gc_on, dag_has_flush, dag_has_tech
    integer(kind=int64) :: compact_budget, entropy_budget
    integer :: lhs_db_index, rhs1_db_index, rhs2_db_index
    integer :: lhs_layer_index, rhs1_layer_index, rhs2_layer_index    
    character(len=256) :: lhs_ctr_key, rhs1_ctr_key, rhs2_ctr_key
    type(Design), allocatable, target :: design_dbs(:)
    type(Layer), pointer :: lhs_layer, rhs1_layer, rhs2_layer !> either dont use
    type(hash_type) :: ht, dag_last_use, dag_db_refs, dag_whole_db
    logical :: hier_applied, skip_finish_digest
    logical :: ins
    character :: operator_char !> single letter only
    character(len=256) :: TEMPORARY_FOLDER
    character(len=256) :: TEMPORARY_LAYER_PREFIX
    character(len=4096) :: filename_work
    real(kind=real64)  :: rvar(16)
    integer(kind=K_COORDINATE_KIND):: ivar(16)
    integer(kind=K_COORDINATE_KIND) :: used_precision
    logical :: banded_done, aa_any
    integer :: orbit_op
    integer(int32) :: aa_op, aa_cmp
    real(real64) :: aa_v1, aa_v2
    integer :: aa_status
    character(len=1024), allocatable :: oas_blk(:)
    character(len=1024) :: oas_blk_line
    integer :: noas_blk, oas_blk_ios
    character(len=1024) :: m4_cmd, expanded_file, echo_line, helper_name
    integer :: m4_stat, echo_unit, echo_ios, pid_self, helper_unit, helper_ios
    character(len=1024) :: trs_rules_file, trs_file
    integer :: trs_status
    interface
       function c_getpid() bind(C, name="getpid") result(pid)
         use, intrinsic :: iso_c_binding, only: c_int
         integer(c_int) :: pid
       end function c_getpid
    end interface
    call ResetInterpreterState()
    nullify( alias_real )
    lhs_aliased = .false.
    compact_on = CompactLayersEnabled()
    compact_budget = compact_budget_bytes()
    entropy_budget = entropy_budget_bytes()
    dag_gc_on = dag_gc_enabled()
    dag_has_flush = .false.
    dag_has_tech = .false.
    if( compact_on ) write(*,'(A,F8.2,A)') 'INFO: compact layers ON, expanded budget ', &
         real(compact_budget,8)/1073741824.0d0, ' GB'
    db_count = 1
    TEMPORARY_FOLDER = ''
    TEMPORARY_LAYER_PREFIX = "MTL_"
    call hash_create(ht,K_MAX_DBS)
    allocate( design_dbs( K_MAX_DBS ) )

    call expand_control_file()

    !> Always build the liveness tables: `var dag_gc 1` can switch GC on later in the file
    !> even when MAGPARSER_DAG_GC=0, and GC with empty tables would clear every layer.
    call dag_liveness_scan( trim(expanded_file), dag_last_use, dag_db_refs, dag_whole_db, dag_has_flush, dag_has_tech )
    call hash_create( hier_dirty, 257 )

    ! Open the expanded file for parsing
    open(newunit=unit, file=trim(expanded_file), status='old', action='read', iostat=ios)
    if (ios /= 0) then
       print *, "Error: Could not open expanded control file."
       error stop "could not open the expanded control file"
    end if
    !> database units per micron: `var precision N`, else the unit of the first GDSII/OASIS/DXF design
    call InitPrecision(1000)
    used_precision = GetPrecision()
    units_fixed = .false.; n_converted = 0
    line_number = 1
    ! Read line by line
    read_loop: do
       call read_ctr_line( unit, line, ios, too_long )
       if (ios < 0) exit read_loop ! End of file
       line_number = line_number+1
       if (ios > 0) then
          ctr_errors = ctr_errors + 1
          write(*,'(A,I0)') 'ERROR: cannot read control file line ', line_number-1
          error stop "control file read error"
       end if
       if (too_long) then
          ctr_errors = ctr_errors + 1
          write(*,'(A,I0,A,I0,A)') 'ERROR: line ', line_number-1, ': longer than ', len(line), &
               ' characters (it would be truncated); split it'
          error stop "CTR line too long"
       end if
       call detab_line( line )
       ! Check if line is empty or contains only spaces
       if (len_trim(line) == 0) cycle
       call ResetPeakMemory()   !> the HWM printed by this line's StopMarkTime is its true peak
       if( compact_on ) call enforce_compact_budget( design_dbs, db_count, compact_budget, line_number-1 )
       if( compact_on ) call enforce_entropy_budget( design_dbs, db_count, entropy_budget, line_number-1, &
            line_reads_untracked( line ) )
       line = adjustl(line)       ! Remove leading whitespace
       if (len(line) == 0) cycle  ! Skip empty lines

       ! Extract the first keyword (everything before the first space)
       pos = index(line, ' ')
       if (pos == 0) then
          keyword = line
          rest = ""
       else
          keyword = line(1:pos-1)
          rest = adjustl(line(pos+1:))
       end if
       if( keyword(1:1) == "#" ) cycle read_loop
       !> FASCL: PROPERTY:NAME = db:layer FASCL [ (id) ... ] db:layer
       if( len_trim(keyword) > 9 ) then
          if( keyword(1:9) == 'PROPERTY:' ) then
             call RunFASCLStatement( trim(line), ht, design_dbs, line_number-1 )
             cycle read_loop
          end if
       end if
       !> CONNECT db:routing db:cut db:routing [db:cut db:routing ...]  (nets for FASCL NET_ID)
       if( to_upper_f(trim(keyword)) == 'CONNECT' ) then
          call RunConnectStatement( trim(rest), ht, design_dbs, line_number-1 )
          cycle read_loop
       end if
       !> keywords are case-insensitive (exec, EXEC, Exec), as in the TRS front end
       keyword = lower_f( keyword )
       !> START/END CONNECT ZONE n: TRS markers (no rewrites inside the zone), no-ops here
       if( keyword == 'start' .or. keyword == 'end' ) then
          if( index( to_upper_f(trim(rest)), 'CONNECT ZONE' ) == 1 ) cycle read_loop
       end if
       ! Process based on keyword
       select case (keyword)
       case ('program')
          print *, "--- Starting Program:", trim(rest)
          call InitSystem()
          call StartMarkTime("program")
          !call StopMarkTime("program")
       case ('var')
          call run_var_statement()
       case ('decl')
          call run_decl_statement()
       case ('systeminfo') !> print information about the state of the system
          call PrintFullInformation()
       case ('info') !> print information about RSS of current pid
          call StopMarkTime("info")
       case ('exec')
          call run_exec_statement()
       case ('flush')
          call run_flush_statement()
       case ('delete')
          call run_delete_statement()
       case ('end')
          print *, "--- End of file"
          call drop_hier_out( 0, 0 )
          call StopMarkTime("END ")
          exit read_loop

       case default
          !> an unknown or misspelled keyword used to be printed and skipped (exit 0), which
          !> silently disabled e.g. an `Exec ... ASSERT_ZERO` self-check
          call ctr_syntax_error( line_number-1, 'unknown keyword "'//trim(keyword)// &
               '" (program, var, decl, exec, CONNECT, PROPERTY:, flush, delete, info, systeminfo, end, #)' )
       end select
    end do read_loop
    close(unit, status='delete')
    !> m4/TRS expansions and this run's layer spill files
    call TempFilesCleanup()
    call hash_destroy( dag_last_use )
    call hash_destroy( dag_db_refs )
    call hash_destroy( dag_whole_db )

  contains

    !> fileName -> expanded_file: m4, TRS rewriting, REGION lowering; every stage is echoed.
    subroutine expand_control_file()
      ! Preprocess control file through m4, echo expanded content to stdout, then parse it.
      ! Use mktemp under /tmp/MAGPARSER/ to avoid conflicts between concurrent users/runs.
      pid_self = int( c_getpid() )   ! POSIX; /proc/self/stat exists only on Linux
      !> spill files of this run are named <temp_folder>/<db>_MTL_<layer>.p<pid>_<serial>: a
      !> concurrent run or a rerun in the same temp_folder can never read another run's file
      ctr_run_serial = ctr_run_serial + 1
      write(spill_suffix, '(A,I0,A,I0)') '.p', pid_self, '_', ctr_run_serial

      call execute_command_line('mkdir -p /tmp/MAGPARSER')
      write(helper_name, '(A,I0,A,I0,A)') '/tmp/MAGPARSER/.m4name_', pid_self, '_', ctr_run_serial, '.tmp'
      call TempFileRegister( trim(helper_name) )
      expanded_file = ''
      !> The CTR path and the helper path are passed as single-quoted positional arguments, so
      !> neither can inject shell code (a quote or $(...) in the path is just a character).
      m4_cmd = 'sh -c ''f=$(mktemp /tmp/MAGPARSER/magparser_m4_ctr_XXXXXX) && printf "%s\n" "$f" > "$2" && m4 "$1" > "$f"'' sh ' &
           // shell_quote(trim(fileName)) // ' ' // shell_quote(trim(helper_name))
      call execute_command_line(trim(m4_cmd), exitstat=m4_stat)
      !> the helper names the expanded file even when m4 failed, so it can be removed too
      open(newunit=helper_unit, file=trim(helper_name), status='old', action='read', iostat=helper_ios)
      if (helper_ios == 0) then
         read(helper_unit, '(A)', iostat=helper_ios) expanded_file
         close(helper_unit)
         if (helper_ios /= 0) expanded_file = ''
         if (len_trim(expanded_file) > 0) call TempFileRegister( trim(expanded_file) )
      end if
      call TempFileUnlink( trim(helper_name) )
      if (m4_stat /= 0) then
         ctr_errors = ctr_errors + 1
         write(*,*) 'ERROR: m4 preprocessing failed for control file: ', trim(fileName)
         write(*,*) '       m4 exit status: ', m4_stat
         error stop "m4 preprocessing failed"
      end if
      if (len_trim(expanded_file) == 0) then
         ctr_errors = ctr_errors + 1
         write(*,*) 'ERROR: Could not determine expanded control file name for: ', trim(fileName)
         error stop "m4 preprocessing failed"
      end if

      write(*,'(A)') '--- BEGIN M4-EXPANDED CONTROL FILE: ' // trim(fileName) // ' ---'
      open(newunit=echo_unit, file=trim(expanded_file), status='old', action='read', iostat=echo_ios)
      if (echo_ios /= 0) then
         ctr_errors = ctr_errors + 1
         write(*,*) 'ERROR: Could not open m4-expanded control file: ', trim(expanded_file)
         error stop "m4 preprocessing failed"
      end if
      do
         read(echo_unit, '(A)', iostat=echo_ios) echo_line
         if (echo_ios /= 0) exit
         write(*,'(A)') trim(echo_line)
      end do
      close(echo_unit)
      write(*,'(A)') '--- END M4-EXPANDED CONTROL FILE ---'

      ! Compile-time DAG analysis + term rewriting (trs_optimizer.f90), enabled by
      ! `var trs_rules <file>` in the CTR or MAGPARSER_TRS_RULES in the environment.
      call TRSFindRulesFile(trim(expanded_file), trs_rules_file)
      if (len_trim(trs_rules_file) > 0) then
         trs_file = trim(expanded_file) // '.trs.ctr'
         call TempFileRegister( trim(trs_file) )
         write(*,'(A)') '--- BEGIN TRS OPTIMIZATION, rules: ' // trim(trs_rules_file) // ' ---'
         call TRSOptimizeFile(trim(trs_rules_file), trim(expanded_file), trim(trs_file), .true., trs_status)
         if (trs_status == 0) then
            write(*,'(A)') 'INFO: TRS optimized control file: ' // trim(trs_file)
            open(newunit=echo_unit, file=trim(trs_file), status='old', action='read', iostat=echo_ios)
            if (echo_ios == 0) then
               do
                  read(echo_unit, '(A)', iostat=echo_ios) echo_line
                  if (echo_ios /= 0) exit
                  write(*,'(A)') trim(echo_line)
               end do
               close(echo_unit)
            end if
            expanded_file = trs_file
         else
            write(*,'(A)') 'WARNING: TRS optimization failed; running the control file unoptimized.'
         end if
         write(*,'(A)') '--- END TRS OPTIMIZATION ---'
      end if

      !> REGION statements (pic_ctr.f90) lower to plain decl/var/exec lines before the DAG scan,
      !> so liveness and DAG GC see the region layers like any other layer.
      block
        integer :: nreg, rst
        character(len=1100) :: reg_file
        reg_file = trim(expanded_file) // '.region.ctr'
        call PicLowerFile( trim(expanded_file), trim(reg_file), nreg, rst )
        if( rst /= 0 ) error stop 'REGION lowering failed (syntax)'
        if( nreg > 0 ) then
           write(*,'(A,I0,A)') '--- BEGIN REGION LOWERING (', nreg, ' statements) ---'
           open(newunit=echo_unit, file=trim(reg_file), status='old', action='read', iostat=echo_ios)
           if (echo_ios == 0) then
              do
                 read(echo_unit, '(A)', iostat=echo_ios) echo_line
                 if (echo_ios /= 0) exit
                 write(*,'(A)') trim(echo_line)
              end do
              close(echo_unit)
           end if
           write(*,'(A)') '--- END REGION LOWERING ---'
           expanded_file = reg_file
        end if
      end block
    end subroutine expand_control_file

    !> var <name> <value>
    subroutine run_var_statement()
      character(len=len(rest)) :: name, value
      integer(int64) :: n
      integer :: m, nseg, old_mode
      rest = adjustl( rest )
      write(*,*) 'Variable found: ', trim(rest)
      pos = index( rest, ' ' )
      name = rest(1:pos-1)
      value = adjustl( rest(pos+1:) )
      write(*,*) 'VAR x = ', trim(name)
      if( index( name, 'oasis_' ) == 1 ) then
         call set_oasis_option( trim(name), trim(value) )
         return
      end if
      select case( trim(name) )
      case( 'tech' )             !> layer-name aliases for designs loaded from now on
         current_tech = TechCanon( trim(value) )
         if( len_trim(current_tech) == 0 ) then
            ctr_errors = ctr_errors + 1
            write(*,'(A,I0,A,A,A)') 'ERROR: line ', line_number-1, ': unknown technology "', &
                 trim(value), '" (SKY130, ASAP7, GT2N, GT2N_BS, GT2N_FULL)'
            error stop "var tech failed"
         end if
         write(*,'(A,A)') 'INFO: technology ', trim(current_tech)
      case( 'precision' )        !> database units per micron; overrides the unit of the designs
         if( .not. var_integer( name, value, n ) ) return
         if( n < 1 .or. n > 1000000 ) call ctr_syntax_error( line_number-1, 'var precision needs 1 .. 1000000 (units per micron)' )
         if( units_fixed .and. n /= used_precision ) call ctr_syntax_error( line_number-1, &
              'var precision must come before the first design and operation' )
         call InitPrecision( int( n, K_COORDINATE_KIND ) )
         used_precision = GetPrecision()
         units_fixed = .true.
      case( 'temp_folder' )
         write(*,*) 'USING TEMP_FOLDER = ', trim(value)
         TEMPORARY_FOLDER = trim(value)
      case( 'band_boxes' )
         if( var_integer( name, value, n ) ) call BandSetTarget( n )
      case( 'anyangle' )         !> 1: load non-Manhattan shapes exactly, as canonical trapezoids
         if( var_integer( name, value, n ) ) call AnyAngleSetEnabled( n /= 0 )
      case( 'anyangle_compact' ) !> cold form of idle trapezoid layers: 0 zstd, 1 CompactTrap, 2 the smaller
         if( var_integer( name, value, n ) ) call TrapColdFormSet( int(n) )
      case( 'anyangle_band' )    !> about n edges per band; 0 = one pass (same result)
         if( var_integer( name, value, n ) ) call AnyAngleSetBand( n )
      case( 'grow_mode' )        !> m [nseg]: KLayout Region.sized corner modes 0..5; 6 = round joins
         call TrapMorphGetCorner( old_mode, nseg )
         read(value, *, iostat=ios) m, nseg
         if( ios /= 0 ) then
            call TrapMorphGetCorner( old_mode, nseg )
            if( .not. var_integer( name, value, n ) ) return
            m = int(n)
         end if
         call TrapMorphSetCorner( m, nseg )
         write(*,'(A,I0,A,I0)') ' INFO: VAR grow_mode = ', m, ' nseg = ', nseg
      case( 'netxcheck' )        !> cross-check CONNECT on a DEF2OASIS file: 0 | 1 | strict
         if( value == 'strict' ) then
            netxcheck_mode = 2
         else if( var_integer( name, value, n ) ) then
            netxcheck_mode = merge( 1, 0, n /= 0 )
         end if
         write(*,*) 'INFO: VAR changing netxcheck = ', netxcheck_mode
      case( 'connect' )
         select case( lower_f( trim(value) ) )
         case( 'flat' );                 connect_mode = 0
         case( 'hier', 'hierarchical' ); connect_mode = 1
         case( 'check' );                connect_mode = 2
         case( 'auto' );                 connect_mode = -1
         case default
            write(*,*) 'WARNING: var connect takes flat|hier|check|auto, line: ', line_number-1
         end select
         write(*,*) 'INFO: VAR connect = ', connect_mode
      case( 'execution' )
         select case( lower_f( trim(value) ) )
         case( 'flat' );                 hier_bool_run = 0
         case( 'hier', 'hierarchical' ); hier_bool_run = 1
         case default
            write(*,*) 'WARNING: var execution takes flat|hierarchical, line: ', line_number-1
         end select
         write(*,*) 'INFO: VAR execution = ', merge('hierarchical', 'flat        ', hier_bool_run == 1)
      case( 'hier_bool_run' )
         if( var_integer( name, value, n ) ) hier_bool_run = int(n)
      case( 'abort_on_xor' )
         if( var_integer( name, value, n ) ) abort_on_xor = int(n)
      case( 'abort_on_assert_zero' )
         if( var_integer( name, value, n ) ) abort_on_assert_zero = int(n)
      case( 'dag_gc' )
         if( var_integer( name, value, n ) ) dag_gc_on = n /= 0
      case( 'debug_verbosity' )
         if( var_integer( name, value, n ) ) debug_verbosity = int(n)
      case( 'temporary_layers' )
         if( var_integer( name, value, n ) ) temporary_layers = int(n)
      case( 'cluster_tile_boxes', 'cluster_tiles' )
         !> read by the CLUSTER-mode front-end (cluster/mp/mpcoord.jl --ctr)
         write(*,*) 'INFO: CLUSTER directive (used by mpcoord --ctr; no effect here): ', trim(value)
      case( 'trs_rules', 'trs_enable' )
         write(*,*) 'INFO: TRS directive (handled before execution): ', trim(value)
      case default
         write(*,'(A,I0,A,A,A)') 'WARNING: line ', line_number-1, ': unknown var "', trim(name), '" ignored'
      end select
    end subroutine run_var_statement

    logical function var_integer( name, value, n )
      character(len=*), intent(in) :: name, value
      integer(int64), intent(out) :: n
      n = 0
      read(value, *, iostat=ios) n
      var_integer = ios == 0
      if( var_integer ) then
         write(*,*) 'INFO: VAR changing ', trim(name), ' = ', n
      else
         write(*,*) 'WARNING: VAR not parsed correctly on line: ', line_number-1
      end if
    end function var_integer

    subroutine set_oasis_option( name, value )
      character(len=*), intent(in) :: name, value
      integer(int64) :: n
      if( name == 'oasis_cblock_backend' ) then
         select case( value )
         case( 'cpu', 'zlib', '0' );   n = 0
         case( 'nvcomp', 'gpu', '1' ); n = 1
         case( 'auto', '2' );          n = 2
         case default
            write(*,*) 'WARNING: unknown oasis_cblock_backend ', value, ' on line: ', line_number-1
            return
         end select
      else if( .not. var_integer( name, value, n ) ) then
         return
      end if
      if( n < 0 ) return
      if( .not. OasisPropSetOption( name, int(n) ) ) &
           write(*,*) 'WARNING: unknown OASIS option ', name, ' on line: ', line_number-1
    end subroutine set_oasis_option


    !> decl <kind> <name> = <file ...>
    subroutine run_decl_statement()
      character(len=len(rest)) :: kind_, name, value, spec
      character(len=:), allocatable :: file
      integer :: p, eq, dup, q
      logical :: found
      rest = adjustl( rest )
      p = index( rest, ' ' ); eq = index( rest, '=' )
      if( p == 0 .or. eq == 0 .or. eq < p ) call ctr_syntax_error( line_number-1, &
           'decl: expected  decl <design|hierdesign|arraydesign|celldesign|output|memory> <name> = <file>' )
      kind_ = lower_f( rest(1:p-1) )
      name  = adjustl( rest(p+1:eq-1) )
      value = adjustl( rest(eq+1:) )
      if( len_trim(name) == 0 .or. index( trim(name), ' ' ) > 0 ) call ctr_syntax_error( line_number-1, &
           'decl: expected one db name before "="' )
      if( index( trim(name), ':' ) > 0 ) call ctr_syntax_error( line_number-1, &
           'decl: db name "'//trim(name)//'" must not contain ":"' )
      if( len_trim(value) == 0 ) call ctr_syntax_error( line_number-1, 'decl: missing file name after "="' )
      call hash_get( ht, trim(name), dup, found )
      if( found ) call ctr_syntax_error( line_number-1, 'decl: db "'//trim(name)// &
           '" is already declared (use another name, or delete it first)' )
      if( db_count > K_MAX_DBS ) then
         ctr_errors = ctr_errors + 1
         write(*,'(A,I0,A,I0,A)') 'ERROR: line ', line_number-1, ': more than ', K_MAX_DBS, ' design dbs declared'
         error stop "too many design dbs"
      end if
      select case( trim(kind_) )
      case( 'design', 'output', 'memory' )
         if( index( trim(value), ' ' ) > 0 ) call ctr_syntax_error( line_number-1, 'decl '//trim(kind_)// &
              ': unexpected text after the file name "'//value(1:index(trim(value),' ')-1)//'"' )
      case( 'arraydesign' )
         !> LIB.oas COLS c ROWS r [ROT deg] ...: write the (rotated) array wrapper, then load it
         !> exactly like `decl hierdesign d = LIB.oas wrapper.oas`
         spec = trim(name)//' = '//trim(value)
         call ExpandEnvVars( spec )
         call ArrayDeclToHier( trim(spec), trim(TEMPORARY_FOLDER), AnyAngleEnabled(), value )
         value = adjustl( value( index(value, '=')+1: ) )
         kind_ = 'hierdesign'
      case( 'isodesign' )
         !> CHIP.oas REACH um: one copy of what is repeated in isolation, loaded like `decl design`
         call ExpandEnvVars( value )
         q = index( value, ' ' )              !> the chip itself on the unit of the run: exec isoout goes back to it
         file = value(1:q-1)
         call adopt_units( file )
         spec = trim(name)//' = '//file//trim(value(q:))
         call IsoDeclToDesign( trim(spec), trim(TEMPORARY_FOLDER), value )
         kind_ = 'design'
      case( 'hierdesign', 'celldesign' )
      case default
         call ctr_syntax_error( line_number-1, 'decl: unknown kind "'//trim(kind_)// &
              '" (design, hierdesign, arraydesign, isodesign, celldesign, output, memory)' )
      end select
      call ExpandEnvVars( value )

      call hash_put( ht, trim(name), db_count, ins )
      if( .not. ins ) error stop "DB HASH TABLE CORRUPTED"
      associate( db => design_dbs(db_count) )
        db%designName = trim(name)
        select case( trim(kind_) )
        case( 'memory' )
           if( value /= 'nothing' ) error stop "MEMORY DB must have backing store nothing"
           write(*,*) 'Creating MEMORY db: ', trim(name)
           db%design_direction = DESIGN_DIRECTION_MEMORY
           call start_empty_design( db )
        case( 'output' )
           write(*,*) 'Generating output in MAGIC file: ', trim(value)
           db%design_direction = DESIGN_DIRECTION_OUTPUT
           db%fileName = trim(value)
           !> a .mag output that exists is extended; an OASIS/GDSII output is only ever written
           inquire( file=trim(value), exist=found )
           if( found .and. .not. is_stream_layout_name( value ) ) then
              call LoadDesignFileByExt( db, MAX_LAYERS )
           else
              write(*,*) 'INFO: output starts empty: ', trim(value)
              call start_empty_design( db )
           end if
        case( 'design' )
           db%fileName = trim(value)
           call adopt_units( db%fileName )
           if( load_only_used( trim(name) ) ) then
              call LoadDesignFileByExt( db, MAX_LAYERS, dag_last_use, trim(name)//':' )
           else
              call LoadDesignFileByExt( db, MAX_LAYERS )
           end if
        case( 'hierdesign' )
           call load_hierarchical( db, value )
        case( 'celldesign' )     !> CELL file.oas: the hierarchy below CELL, in CELL's coordinates
           q = index( trim(value), ' ' )
           if( q == 0 ) error stop "decl celldesign d = CELL file"
           db%fileName = trim( adjustl( value(q+1:) ) )
           call adopt_units( db%fileName )
           call LoadDesignFileByExtHier( db, MAX_LAYERS, view_cell=value(1:q-1) )
           call MarkHierDirty( db_count, 0 )     !> a cell view: the hook would run on the whole file
        end select
        if( kind_ == 'design' .or. kind_ == 'hierdesign' .or. kind_ == 'celldesign' ) then
           if( .not. allocated( db%layers ) ) call ctr_syntax_error( line_number-1, 'decl: cannot load "'//trim(db%fileName)//'"' )
           if( len_trim(current_tech) > 0 ) call ApplyTechAliases( db, current_tech )
           call dag_build_eff( db, db_count, K_MAX_DBS )   !> one layer may have several names
        end if
      end associate
      db_count = db_count + 1
    end subroutine run_decl_statement

    subroutine start_empty_design( db )
      type(Design), intent(inout) :: db
      allocate( db%layerNames( MAX_LAYERS ), db%layers( MAX_LAYERS ) )
      db%layerNames = ''
      call hash_create( db%ht, MAX_LAYERS )
    end subroutine start_empty_design

    !> The liveness scan knows every layer of this design that the control file uses.
    logical function load_only_used( name )
      character(len=*), intent(in) :: name
      integer :: refs, flag
      logical :: has_refs, whole
      load_only_used = .false.
      if( .not. dag_gc_on .or. dag_has_tech ) return
      call hash_get( dag_whole_db, name, flag, whole )
      call hash_get( dag_db_refs, name, refs, has_refs )
      if( has_refs .and. .not. whole ) load_only_used = refs > 0
    end function load_only_used

    !> files = [library ...] top file
    subroutine load_hierarchical( db, files )
      type(Design), intent(inout) :: db
      character(len=*), intent(in) :: files
      character(len=1024) :: names(256)
      character(len=:), allocatable :: file
      integer :: n, a, b
      n = 0; a = 1
      do while( a <= len_trim(files) )
         b = index( files(a:), ' ' )
         if( b == 0 ) b = len(files) - a + 2
         if( b > 1 ) then
            if( n == size(names) ) call ctr_syntax_error( line_number-1, 'hierdesign: more than 256 files' )
            n = n + 1; names(n) = files(a:a+b-2)
         end if
         a = a + b
      end do
      do a = 1, n
         file = trim( names(a) )
         call adopt_units( file )
         names(a) = file
      end do
      db%fileName = trim( names(n) )
      if( load_only_used( db%designName ) ) then
         call LoadDesignFileByExtHier( db, MAX_LAYERS, dag_last_use, db%designName//':', lib_files=names(1:n-1), n_libs=n-1 )
      else
         call LoadDesignFileByExtHier( db, MAX_LAYERS, lib_files=names(1:n-1), n_libs=n-1 )
      end if
      if( n > 1 ) call MarkHierDirty( db_count, 0 )   !> the hook opens one file, not its libraries
    end subroutine load_hierarchical

    !> The first GDSII/OASIS/DXF design (or `var precision`) sets the database unit of the run. A file with
    !> another unit is replaced by a copy on the unit of the run (path, in the temporary folder), so that a
    !> micron is the same everywhere; a file that has points off that grid is an error.
    subroutine adopt_units( path )
      use, intrinsic :: iso_c_binding, only: c_double, c_null_char, c_int64_t, c_char, c_size_t, c_int
      character(len=:), allocatable, intent(inout) :: path
      real(c_double) :: units
      logical :: whole, dxf
      integer(c_int64_t) :: fit
      integer(c_int) :: rc
      integer :: k
      character(kind=c_char) :: err(512)
      character(len=:), allocatable :: copy, why
      character(len=32) :: tag
      dxf = lower_f( path(index(path, '.', back=.true.)+1:) ) == 'dxf'
      if( is_stream_layout_name( path ) ) then
         if( fdef_layout_dbu( path//c_null_char, units ) /= 0 ) return     !> the loader reports a bad file
      else if( dxf ) then
         units = DxfUnitsPerMicron()
      else
         return                                             !> .mag / .bin carry no unit
      end if
      if( units <= 0 ) return
      whole = units > 0.5 .and. units < 1.0e6_c_double + 1
      if( whole ) whole = abs( units - nint(units) ) <= 1.0e-6_c_double*units
      if( .not. whole ) then
         ctr_errors = ctr_errors + 1
         write(*,'(A,I0,A,F0.6,A)') 'ERROR: line ', line_number-1, ': "'//path//'" has ', units, &
              ' database units per micron; a whole number 1..1000000 is needed'
         error stop "unsupported database unit"
      end if
      if( abs( units - used_precision ) < 0.5_c_double ) then
         units_fixed = .true.
         return
      end if
      if( .not. units_fixed ) then
         call InitPrecision( int( nint(units), K_COORDINATE_KIND ) )
         used_precision = GetPrecision()
         units_fixed = .true.
         write(*,'(A,I0,A)') 'INFO: database units per micron: ', used_precision, ' (from '//path//')'
         return
      end if
      if( dxf ) then
         ctr_errors = ctr_errors + 1
         write(*,'(A,I0,A,I0,A,I0)') 'ERROR: line ', line_number-1, ': MAGPARSER_DXF_DBU gives ', nint(units), &
              ' database units per micron, this run uses ', used_precision
         error stop "designs with different database units"
      end if
      n_rescaled = n_rescaled + 1
      write(tag,'(A,I0,A,I0)') 'units_', c_getpid(), '_', n_rescaled
      copy = trim(TEMPORARY_FOLDER)
      if( len(copy) > 0 ) then
         if( copy(len(copy):) /= '/' ) copy = copy//'/'
      end if
      copy = copy//trim(tag)//'.oas'
      call TempFileRegister( copy )
      err = c_null_char
      rc = ldb_rescale_to_oasis_c( path//c_null_char, copy//c_null_char, int( used_precision, c_int64_t ), fit, &
           err, int( size(err), c_size_t ) )
      if( rc /= 0 ) then
         ctr_errors = ctr_errors + 1
         why = ''
         do k = 1, size(err)
            if( err(k) == c_null_char ) exit
            why = why//err(k)
         end do
         write(*,'(A,I0,3A,I0,A,I0,2A)') 'ERROR: line ', line_number-1, ': "', path, '" has ', nint(units), &
              ' database units per micron, this run uses ', used_precision, ': ', why
         if( rc == 2 ) write(*,'(A,I0,A)') 'ERROR: put "var precision ', fit, '" before the first design'
         error stop "designs with different database units"
      end if
      write(*,'(3A,I0,A,I0,2A)') 'INFO: "', path, '" converted from ', nint(units), ' to ', used_precision, &
           ' database units per micron: ', copy
      call note_converted( copy, path )
      path = copy
    end subroutine adopt_units


    !> exec oasout|propdump|propinfo|netinfo|defcheck|tech|netxcheck|tsvsim; `oasout [` reads its
    !> mapping lines up to `]`.
    subroutine exec_property_command()
      if( trim(rest(1:pos-1)) == 'oasout' .and. index(rest, '[') > 0 .and. index(rest, ']') == 0 ) then
         noas_blk = 0
         allocate( oas_blk(0) )
         do
            call read_ctr_line( unit, oas_blk_line, oas_blk_ios, too_long )
            if( oas_blk_ios /= 0 ) exit
            line_number = line_number + 1
            if( too_long ) then
               ctr_errors = ctr_errors + 1
               write(*,'(A,I0,A,I0,A)') 'ERROR: line ', line_number-1, ': oasout mapping line longer than ', &
                    len(oas_blk_line), ' characters'
               error stop "CTR line too long"
            end if
            call detab_line( oas_blk_line )
            if( index(oas_blk_line, ']') > 0 ) exit
            block
              character(len=1024), allocatable :: tmpblk(:)
              allocate( tmpblk(noas_blk+1) )
              if( noas_blk > 0 ) tmpblk(1:noas_blk) = oas_blk
              tmpblk(noas_blk+1) = oas_blk_line
              call move_alloc( tmpblk, oas_blk )
              noas_blk = noas_blk + 1
            end block
         end do
         call RunPropertyCommand( 'oasout', trim(adjustl(rest(pos+1:))), ht, design_dbs, line_number-1, oas_blk, noas_blk )
         if( allocated(oas_blk) ) deallocate(oas_blk)
      else
         call RunPropertyCommand( trim(rest(1:pos-1)), trim(adjustl(rest(pos+1:))), ht, design_dbs, line_number-1 )
      end if
    end subroutine exec_property_command

    !> exec hierbool <op> <in.oas> <A.layer:dt> <B.layer:dt> <out.oas> <out.layer:dt>
    subroutine exec_hierbool()
      block
        use iso_c_binding, only: c_char, c_int, c_size_t, c_null_char
        interface
          function ldb_hierbool_file_c(in_path, out_path, op, a_layer, a_dt, b_layer, b_dt, out_layer, out_dt, errbuf, errbuf_sz) &
               bind(C, name="ldb_hierbool_file")
            import :: c_int, c_char, c_size_t
            integer(c_int) :: ldb_hierbool_file_c
            character(kind=c_char), dimension(*), intent(in) :: in_path, out_path, op
            integer(c_int), value :: a_layer, a_dt, b_layer, b_dt, out_layer, out_dt
            character(kind=c_char), dimension(*), intent(inout) :: errbuf
            integer(c_size_t), value :: errbuf_sz
          end function ldb_hierbool_file_c
        end interface
        character(len=1024) :: hb_rest, hb_op, hb_in, hb_a, hb_b, hb_out, hb_ol
        character(kind=c_char,len=1024) :: c_in, c_out, c_op, c_err
        integer :: la1,da1,lb1,db1,lo1,do1, rc_hb, i1,i2
        hb_rest = adjustl(rest(pos+1:))
        read(hb_rest,*,iostat=ios) hb_op, hb_in, hb_a, hb_b, hb_out, hb_ol
        if(ios /= 0) then
           ctr_errors = ctr_errors + 1
           write(*,*) 'ERROR: exec hierbool syntax: exec hierbool <op> <in.oas> <A.layer:dt> <B.layer:dt> <out.oas> <out.layer:dt>'
           error stop 'hierbool syntax'
        end if
        i1=index(hb_a,':'); i2=index(hb_b,':'); rc_hb=index(hb_ol,':')
        if(i1<=0 .or. i2<=0 .or. rc_hb<=0) then
           ctr_errors = ctr_errors + 1
           write(*,*) 'ERROR: exec hierbool layer specs must be layer:datatype'
           error stop 'hierbool layer spec'
        end if
        read(hb_a(1:i1-1),*) la1; read(hb_a(i1+1:),*) da1
        read(hb_b(1:i2-1),*) lb1; read(hb_b(i2+1:),*) db1
        read(hb_ol(1:rc_hb-1),*) lo1; read(hb_ol(rc_hb+1:),*) do1
        c_in = trim(hb_in)//c_null_char
        c_out = trim(hb_out)//c_null_char
        c_op = trim(hb_op)//c_null_char
        c_err = ''//c_null_char
        rc_hb = ldb_hierbool_file_c(c_in, c_out, c_op, int(la1,c_int), int(da1,c_int), int(lb1,c_int), int(db1,c_int), int(lo1,c_int), int(do1,c_int), c_err, int(len(c_err),c_size_t))
        if(rc_hb /= 0) then
           ctr_errors = ctr_errors + 1
           write(*,*) 'ERROR: exec hierbool failed rc=', rc_hb, ' op=', trim(hb_op), ' in=', trim(hb_in)
           error stop 'hierbool failed'
        end if
        write(*,*) 'INFO: HIERBOOL ok op=', trim(hb_op), ' in=', trim(hb_in), ' out=', trim(hb_out)
      end block
    end subroutine exec_hierbool

    !> exec hierextent
    subroutine exec_hierextent()
      rest = adjustl(rest(pos+1:))
      if (len_trim(rest) > 0) then
         pos = index(rest, ' ')
         if (pos == 0) pos = len_trim(rest)+1
         call hash_get(ht, trim(rest(1:pos-1)), lhs_db_index, ins)
         if (ins) then
            write(*,'(A,A,A,4I12)') 'INFO: HIER_EXTENT ', trim(design_dbs(lhs_db_index)%designName), ' = ', &
                 design_dbs(lhs_db_index)%DESIGN_EXTENT%x1, design_dbs(lhs_db_index)%DESIGN_EXTENT%y1, &
                 design_dbs(lhs_db_index)%DESIGN_EXTENT%x2, design_dbs(lhs_db_index)%DESIGN_EXTENT%y2
         else
            ctr_errors = ctr_errors + 1
            write(*,*) 'ERROR: hierextent unknown db: ', trim(rest)
         end if
      end if
    end subroutine exec_hierextent

    !> exec hierinfo
    subroutine exec_hierinfo()
      rest = adjustl(rest(pos+1:))
      if (len_trim(rest) > 0) then
         pos = index(rest, ' ')
         if (pos == 0) pos = len_trim(rest)+1
         call hash_get(ht, trim(rest(1:pos-1)), lhs_db_index, ins)
         if (ins) then
            write(*,*) 'INFO: HIER_INFO design=', trim(design_dbs(lhs_db_index)%designName), &
                 ' layers=', hash_nitems(design_dbs(lhs_db_index)%ht), &
                 ' extent=', design_dbs(lhs_db_index)%DESIGN_EXTENT%x1, design_dbs(lhs_db_index)%DESIGN_EXTENT%y1, &
                 design_dbs(lhs_db_index)%DESIGN_EXTENT%x2, design_dbs(lhs_db_index)%DESIGN_EXTENT%y2
         else
            ctr_errors = ctr_errors + 1
            write(*,*) 'ERROR: hierinfo unknown db: ', trim(rest)
         end if
      end if
    end subroutine exec_hierinfo

    !> exec hiertopo dA:layer OP dB:layer
    !> Hierarchical DE-9IM / PNUM report (CELL x LAYER, base case = leaf/local).
    !> Uses group-theory placement model (D4 ⋉ Z^2) and minimal-promotion decision.
    subroutine exec_hiertopo()
      block
        character(len=256) :: a_ref, b_ref, op_name_s
        integer :: p1, p2, dba, dbb
        type(Layer) :: la, lb
        type(UnionFind) :: ufa, ufb
        type(DE9IMMatrix) :: dm
        integer(int64) :: ia, ib, na, nb, n_interact, n_disjoint
        integer(int64) :: topo_code
        type(HierTopoDecision) :: dec, decs(1), outdec
        type(Box) :: bbA, bbB
        type(Box) :: parent_boxes(1), sib_boxes(1)
        rest = adjustl(rest(pos+1:))
        p1 = index(rest, ' ')
        if (p1 <= 0) then
           ctr_errors = ctr_errors + 1
           write(*,*) 'ERROR: hiertopo usage: exec hiertopo dbA:layer OP dbB:layer'
        else
           a_ref = trim(rest(1:p1-1))
           rest = adjustl(rest(p1+1:))
           p2 = index(rest, ' ')
           if (p2 <= 0) then
              ctr_errors = ctr_errors + 1
              write(*,*) 'ERROR: hiertopo usage: exec hiertopo dbA:layer OP dbB:layer'
           else
              op_name_s = to_upper_f(trim(rest(1:p2-1)))
              b_ref = trim(adjustl(rest(p2+1:)))
              call GetLayerFromDBName(trim(a_ref), ht, design_dbs, dba, la)
              call GetLayerFromDBName(trim(b_ref), ht, design_dbs, dbb, lb)
              na = la%n_used; nb = lb%n_used
              if (na > 0) call pnum_build_components(la%layer_boxes, na, ufa)
              if (nb > 0) call pnum_build_components(lb%layer_boxes, nb, ufb)
              ! topo code (minimal mapping; default INTERACT)
              select case (trim(op_name_s))
              case ('INTERACT');           topo_code = K_TOPO_INTERACT
              case ('NOT_INTERACT');       topo_code = K_TOPO_NOT_INTERACT
              case ('INSIDE');             topo_code = K_TOPO_INSIDE
              case ('NOT_INSIDE');         topo_code = K_TOPO_NOT_INSIDE
              case ('OUTSIDE');            topo_code = K_TOPO_OUTSIDE
              case ('NOT_OUTSIDE');        topo_code = K_TOPO_NOT_OUTSIDE
              case ('DISJOINT');           topo_code = K_TOPO_DISJOINT
              case ('NOT_DISJOINT');       topo_code = K_TOPO_NOT_DISJOINT
              case ('TOUCH');              topo_code = K_TOPO_TOUCH
              case ('NOT_TOUCH');          topo_code = K_TOPO_NOT_TOUCH
              case ('MEET');               topo_code = K_TOPO_MEET
              case ('NOT_MEET');           topo_code = K_TOPO_NOT_MEET
              case ('CUT');                topo_code = K_TOPO_CUT
              case ('NOT_CUT');            topo_code = K_TOPO_NOT_CUT
              case ('COVERS');             topo_code = K_TOPO_COVERS
              case ('NOT_COVERS');         topo_code = K_TOPO_NOT_COVERS
              case ('COVEREDBY');          topo_code = K_TOPO_COVEREDBY
              case ('NOT_COVEREDBY');      topo_code = K_TOPO_NOT_COVEREDBY
              case ('CONTAINS');           topo_code = K_TOPO_CONTAINS
              case ('NOT_CONTAINS');       topo_code = K_TOPO_NOT_CONTAINS
              case ('EQUAL');              topo_code = K_TOPO_EQUAL
              case ('NOT_EQUAL');          topo_code = K_TOPO_NOT_EQUAL
              case ('OVERLAPS');           topo_code = K_TOPO_OVERLAPS
              case ('NOT_OVERLAPS');       topo_code = K_TOPO_NOT_OVERLAPS
              case default;                topo_code = K_TOPO_INTERACT
              end select
              n_interact = 0; n_disjoint = 0
              do ia = 1, min(na, 2000_int64)
                 do ib = 1, min(nb, 2000_int64)
                    dm = de9im_from_boxes(pnum_of_box(ufa,ia), pnum_of_box(ufb,ib), la%layer_boxes(ia), lb%layer_boxes(ib))
                    if (dm%m(1,1) >= 0 .or. dm%m(2,2) >= 0) then
                       n_interact = n_interact + 1
                    else
                       n_disjoint = n_disjoint + 1
                    end if
                 end do
              end do
              bbA%x1=0; bbA%y1=0; bbA%x2=0; bbA%y2=0
              bbB%x1=0; bbB%y1=0; bbB%x2=0; bbB%y2=0
              if (na > 0) then
                 bbA = la%layer_boxes(1)
                 do ia=2,na
                    bbA%x1=min(bbA%x1,la%layer_boxes(ia)%x1); bbA%y1=min(bbA%y1,la%layer_boxes(ia)%y1)
                    bbA%x2=max(bbA%x2,la%layer_boxes(ia)%x2); bbA%y2=max(bbA%y2,la%layer_boxes(ia)%y2)
                 end do
              end if
              if (nb > 0) then
                 bbB = lb%layer_boxes(1)
                 do ib=2,nb
                    bbB%x1=min(bbB%x1,lb%layer_boxes(ib)%x1); bbB%y1=min(bbB%y1,lb%layer_boxes(ib)%y1)
                    bbB%x2=max(bbB%x2,lb%layer_boxes(ib)%x2); bbB%y2=max(bbB%y2,lb%layer_boxes(ib)%y2)
                 end do
              end if
              parent_boxes(1)=bbB; sib_boxes(1)=bbB
              call classify_placement_interaction(bbA, parent_boxes, 1_int64, sib_boxes, 0_int64, dec)
              decs(1)=dec
              call minimal_promotion_decision(na>0, decs, 1_int64, outdec)
              write(*,'(A,A,A,A,A,A)') 'INFO: HIERTOPO_DE9IM op=', trim(op_name_s), ' A=', trim(a_ref), ' B=', trim(b_ref)
              write(*,'(A,I0,A,I0,A,I0,A,I0)') 'INFO: HIERTOPO_DE9IM nA=', na, ' nB=', nb, ' interact_pairs(sample)=', n_interact, ' disjoint_pairs(sample)=', n_disjoint
              write(*,'(A,I0,A,I0,A,L1)') 'INFO: HIERTOPO_DE9IM interaction_class=', dec%interaction, ' emission=', outdec%emission, ' preserve_hierarchy=', outdec%preserve_hierarchy
              write(*,'(A)') 'INFO: HIERTOPO_DE9IM model=CELLxLAYER PNUM=UnionFind D4xZ2 induction=leaf/base (flat layer)'
           end if
        end if
      end block
    end subroutine exec_hiertopo

    !> exec hierplan dA:layer dB:layer  (Fortran PNUM/DE-9IM placement-induction plan)
    subroutine exec_hierplan()
      block
        character(len=256) :: a_ref, b_ref
        integer :: p1, dba, dbb
        type(Layer) :: la, lb
        type(UnionFind) :: ufa
        integer(int64) :: ia, ib, na, nb, nr, r
        integer(int64), allocatable :: rootIdx(:)
        type(Box), allocatable :: compBb(:), plc(:)
        logical, allocatable :: compHas(:)
        integer :: nI0,nI1,nI2,nKeep,nProm
        rest = adjustl(rest(pos+1:))
        p1 = index(rest, ' ')
        if (p1 <= 0) then
           ctr_errors = ctr_errors + 1
           write(*,*) 'ERROR: hierplan usage: exec hierplan dbA:layer dbB:layer'
        else
           a_ref = trim(rest(1:p1-1))
           b_ref = trim(adjustl(rest(p1+1:)))
           call GetLayerFromDBName(trim(a_ref), ht, design_dbs, dba, la)
           call GetLayerFromDBName(trim(b_ref), ht, design_dbs, dbb, lb)
           na = la%n_used; nb = lb%n_used
           nr = 0
           if (na > 0) then
              call pnum_build_components(la%layer_boxes, na, ufa)
              allocate(rootIdx(na)); rootIdx=0_int64
              do ia=1,na
                 r = pnum_of_box(ufa, ia)
                 if (rootIdx(r)==0_int64) then; nr=nr+1_int64; rootIdx(r)=nr; end if
              end do
              allocate(compBb(nr), compHas(nr), plc(nr)); compHas=.false.
              do ia=1,na
                 r = rootIdx(pnum_of_box(ufa, ia))
                 if (.not. compHas(r)) then
                    compBb(r)=la%layer_boxes(ia); compHas(r)=.true.
                 else
                    compBb(r)%x1=min(compBb(r)%x1,la%layer_boxes(ia)%x1)
                    compBb(r)%y1=min(compBb(r)%y1,la%layer_boxes(ia)%y1)
                    compBb(r)%x2=max(compBb(r)%x2,la%layer_boxes(ia)%x2)
                    compBb(r)%y2=max(compBb(r)%y2,la%layer_boxes(ia)%y2)
                 end if
              end do
              do ia=1,nr; plc(ia)=compBb(ia); end do
           else
              allocate(plc(0))
           end if
           block
             type(HierTopoDecision) :: dec, decs(1), outdec
             type(Box) :: lbb, bbB2
             type(Box), allocatable :: pboxes(:), sboxes(:)
             integer(int64) :: pi2, pj2, nP2, nS2
             logical :: hasA2, hasB2
             nI0=0; nI1=0; nI2=0; nKeep=0; nProm=0
             nP2 = nr
             hasA2 = na > 0; hasB2 = nb > 0
             if (hasA2 .and. hasB2) then
                lbb = la%layer_boxes(1)
                do pi2=2,na
                   lbb%x1=min(lbb%x1,la%layer_boxes(pi2)%x1); lbb%y1=min(lbb%y1,la%layer_boxes(pi2)%y1)
                   lbb%x2=max(lbb%x2,la%layer_boxes(pi2)%x2); lbb%y2=max(lbb%y2,la%layer_boxes(pi2)%y2)
                end do
                bbB2 = lb%layer_boxes(1)
                do pi2=2,nb
                   bbB2%x1=min(bbB2%x1,lb%layer_boxes(pi2)%x1); bbB2%y1=min(bbB2%y1,lb%layer_boxes(pi2)%y1)
                   bbB2%x2=max(bbB2%x2,lb%layer_boxes(pi2)%x2); bbB2%y2=max(bbB2%y2,lb%layer_boxes(pi2)%y2)
                end do
                pboxes = [Box(min(lbb%x1,bbB2%x1),min(lbb%y1,bbB2%y1),max(lbb%x2,bbB2%x2),max(lbb%y2,bbB2%y2))]
             else if (hasA2) then
                lbb = la%layer_boxes(1)
                do pi2=2,na
                   lbb%x1=min(lbb%x1,la%layer_boxes(pi2)%x1); lbb%y1=min(lbb%y1,la%layer_boxes(pi2)%y1)
                   lbb%x2=max(lbb%x2,la%layer_boxes(pi2)%x2); lbb%y2=max(lbb%y2,la%layer_boxes(pi2)%y2)
                end do
                pboxes = [lbb]
             else if (hasB2) then
                bbB2 = lb%layer_boxes(1)
                do pi2=2,nb
                   bbB2%x1=min(bbB2%x1,lb%layer_boxes(pi2)%x1); bbB2%y1=min(bbB2%y1,lb%layer_boxes(pi2)%y1)
                   bbB2%x2=max(bbB2%x2,lb%layer_boxes(pi2)%x2); bbB2%y2=max(bbB2%y2,lb%layer_boxes(pi2)%y2)
                end do
                pboxes = [bbB2]
             else
                allocate(pboxes(0))
             end if
             allocate(sboxes(max(0,nP2-1)))
             do pi2=1,nP2
                nS2=0
                do pj2=1,nP2
                   if (pj2==pi2) cycle
                   nS2=nS2+1; sboxes(nS2)=plc(pj2)
                end do
                call classify_placement_interaction(plc(pi2), pboxes, int(size(pboxes),int64), sboxes, nS2, dec)
                select case(dec%interaction)
                case(K_INTERACT_I0); nI0=nI0+1
                case(K_INTERACT_I1); nI1=nI1+1
                case(K_INTERACT_I2); nI2=nI2+1
                case default; nI0=nI0+1
                end select
                decs(1)=dec
                call minimal_promotion_decision(nP2>0, decs, 1_int64, outdec)
                if (outdec%preserve_hierarchy) then; nKeep=nKeep+1; else; nProm=nProm+1; end if
             end do
           end block
           write(*,'(A,I0,A,I0,A,I0,A,I0,A,I0)') 'INFO: hierplan PNUM_components=', nr, ' I0=', nI0, ' I1=', nI1, ' I2=', nI2, ' keep=', nKeep
           write(*,'(A,I0)') 'INFO: hierplan promote=', nProm
        end if
      end block
    end subroutine exec_hierplan

    !> exec density <db:layer> [window_um [min [max]]] [step=um] [dbu=um] [extent=x0,y0,x1,y1] [csv=f] [fail=1]
    subroutine exec_density()
      block
        logical :: dens_ok
        character(len=1024) :: dref
        call DensityLayerRef( trim(adjustl(rest(pos+1:))), line_number-1, design_dbs, ht, dens_ok, dref )
        if( dag_gc_on .and. len_trim(dref) > 0 ) call dag_gc_by_ref( design_dbs, ht, trim(dref), &
             line_number-1, dag_last_use, dag_whole_db, dag_has_flush, compact_on )
      end block
    end subroutine exec_density

    !> exec measure d1:LAYER [d1:LAYER ...]: rotation-invariant measurements of the
    !> merged layer (measure.f90). The layer is healed in place if it is not already.
    subroutine exec_measure()
      rest = adjustl(rest(pos+1:))
      do while( len_trim(rest) > 0 )
         pos = index(rest, ' ')
         if (pos == 0) pos = len_trim(rest)+1
         call MeasureLayerRef( trim(rest(1:pos-1)), line_number-1, design_dbs, ht )
         if( dag_gc_on ) call dag_gc_by_ref( design_dbs, ht, trim(rest(1:pos-1)), &
              line_number-1, dag_last_use, dag_whole_db, dag_has_flush, compact_on )
         rest = adjustl(rest(pos:))
      end do
    end subroutine exec_measure

    !> exec count
    !> exec isoout L d [file.oas layer datatype]: a result on the reduced layout of `decl isodesign d`
    !> counted for, and written with the hierarchy of, the whole chip
    subroutine exec_isoout()
      type(Layer), pointer :: L
      character(len=1024) :: t(5)
      character(len=:), allocatable :: m
      integer(int64), allocatable :: poff(:), px(:), py(:), cbox(:, :), carea2(:)
      integer(int64) :: np, nc, n(2)
      real(real64) :: area2(2), um2
      integer :: st, lno, dt
      character(len=len(rest)) :: a
      integer :: i, k
      t = ''; lno = 1; dt = 0; a = adjustl(rest(pos+1:))
      do i = 1, size(t)                              !> not a list-directed read: it ends at the / of a path
         k = index(a, ' ')
         if( k <= 1 ) exit
         t(i) = a(1:k-1); a = adjustl(a(k:))
      end do
      if( len_trim(t(3)) > 0 ) then
         read( t(4), *, iostat=st ) lno
         if( st == 0 ) read( t(5), *, iostat=st ) dt
         if( len_trim(t(5)) == 0 .or. st /= 0 ) call ctr_syntax_error( line_number-1, 'exec isoout LAYER DESIGN [file.oas layer datatype]' )
      end if
      call ResolveLayerSpec( trim(t(1)), ht, design_dbs, L, st, m )
      if( st == 0 .and. associated(L) ) then
         call AnyAngleLayerPolys( L, np, poff, px, py )
         call AnyAngleLayerConnected( L, nc, cbox, carea2, st )
         if( st == 0 ) call IsoExpand( trim(t(2)), np, poff, px, py, nc, cbox, carea2, trim(t(3)), lno, dt, n, area2, st, m )
         if( .not. allocated(m) ) m = 'cannot merge the layer'
      else
         st = 1
         if( .not. allocated(m) ) m = 'no such layer'
      end if
      if( st /= 0 ) then
         ctr_errors = ctr_errors + 1
         write(*,'(A,A,A,A,A,I0)') 'ERROR: exec isoout ', trim(t(1)), ': ', m, ' line ', line_number-1
         return
      end if
      um2 = 2.0_real64 * real(used_precision, real64)**2
      write(*,'(A,A,A,I0,A,I0,2(A,ES16.9))') 'ISOOUT ', trim(t(1)), ' polygons=', n(1), ' chip=', n(2), &
           ' area_um2=', area2(1) / um2, ' chip_um2=', area2(2) / um2
    end subroutine exec_isoout

    subroutine exec_count()
      rest = adjustl(rest(pos+1:))
      do while( len_trim(rest) > 0 )
         pos = index(rest, ' ')
         if (pos == 0) pos = len_trim(rest)+1
         call MetricCountRef( trim(rest(1:pos-1)), line_number-1, design_dbs, ht )
         if( dag_gc_on ) call dag_gc_by_ref( design_dbs, ht, trim(rest(1:pos-1)), &
              line_number-1, dag_last_use, dag_whole_db, dag_has_flush, compact_on )
         rest = adjustl(rest(pos:))
      end do
    end subroutine exec_count

    !> exec area
    subroutine exec_area()
      rest = adjustl(rest(pos+1:))
      do while( len_trim(rest) > 0 )
         pos = index(rest, ' ')
         if (pos == 0) pos = len_trim(rest)+1
         call MetricAreaRef( trim(rest(1:pos-1)), line_number-1, design_dbs, ht )
         if( dag_gc_on ) call dag_gc_by_ref( design_dbs, ht, trim(rest(1:pos-1)), &
              line_number-1, dag_last_use, dag_whole_db, dag_has_flush, compact_on )
         rest = adjustl(rest(pos:))
      end do
    end subroutine exec_area

    !> exec bbox
    subroutine exec_bbox()
      rest = adjustl(rest(pos+1:))
      do while( len_trim(rest) > 0 )
         pos = index(rest, ' ')
         if (pos == 0) pos = len_trim(rest)+1
         call MetricBBoxRef( trim(rest(1:pos-1)), line_number-1, design_dbs, ht )
         if( dag_gc_on ) call dag_gc_by_ref( design_dbs, ht, trim(rest(1:pos-1)), &
              line_number-1, dag_last_use, dag_whole_db, dag_has_flush, compact_on )
         rest = adjustl(rest(pos:))
      end do
    end subroutine exec_bbox

    !> exec init
    subroutine exec_init()
      rest = adjustl(rest(pos+1:))
      pos = index( rest, ' ' )
      !write(*,*) 'LHS = ', trim(rest(1:pos-1)) !> f1:gate
      pos = index( trim(rest(1:pos-1)),':')
      call hash_get( ht, trim(rest(1:pos-1)), lhs_db_index, ins )
      if( .not. ins ) then
         write(*,*) 'DB: ', trim(rest(1:pos-1)), ' not found.'
         write(*,*) 'Syntax ERROR: line: ', line_number
         error stop "Syntax ERROR"
      else
         !write(*,*) 'Using LHS DB Index: ', lhs_db_index
      end if
      rest = adjustl(rest(pos+1:))
      pos  = index( rest, ' ')
      lhs_layer_index = hash_nitems( design_dbs( lhs_db_index )%ht ) + 1
      call hash_put( design_dbs( lhs_db_index )%ht, trim(rest(1:pos-1)), lhs_layer_index, ins )
      call ensure_layer_capacity( design_dbs(lhs_db_index), lhs_layer_index )
      if( .not. ins ) then
         ctr_errors = ctr_errors + 1
         write(*,*) 'ERROR: Unable to INIT layer: ', trim(rest(1:pos-1)), ' at index: ', lhs_layer_index
      else
         design_dbs( lhs_db_index )%layerNames( lhs_layer_index ) = trim(TEMPORARY_LAYER_PREFIX)//trim(rest(1:pos-1))
      end if
      if( trim(rest(1:pos-1)) == 'nothing') then
         allocate( design_dbs( lhs_db_index )%layers( lhs_layer_index )%fileName, source = 'MTL_NOTHING')
      else
         filename_work = path_join( TEMPORARY_FOLDER, trim(design_dbs( lhs_db_index )%designName)//'_'// &
              trim(design_dbs( lhs_db_index )%layerNames(lhs_layer_index)) )
         if( design_dbs( lhs_db_index )%design_direction == DESIGN_DIRECTION_MEMORY ) &
              filename_work = trim(filename_work)//trim(spill_suffix)
         design_dbs( lhs_db_index )%layers( lhs_layer_index )%fileName = filename_work(1:len_trim(filename_work))
         write(*,*) 'INFO: backing FILE: ', design_dbs( lhs_db_index )%layers( lhs_layer_index )%fileName
      end if
      call ClearLayer( design_dbs( lhs_db_index )%layers( lhs_layer_index ) )
    end subroutine exec_init

    !> Tokenise an `exec run` line and resolve its LHS (created on first use) and first operand.
    subroutine resolve_run_operands()
      lhs_db_index = 0; lhs_layer_index = 0
      rhs1_db_index = 0; rhs1_layer_index = 0
      rhs2_db_index = 0; rhs2_layer_index = 0
      lhs_ctr_key = ''; rhs1_ctr_key = ''; rhs2_ctr_key = ''
      nullify( lhs_layer, rhs1_layer, rhs2_layer )
      !> tokenize and check the whole line first (operator = the token after RHS1, no
      !> extra tokens, checked numeric arguments); the code below reads the canonical form
      call NormalizeRunLine( rest(pos+1:), line_number-1, run_norm, run_op, run_rhs2, run_nargs, run_args )
      rest = trim(run_norm)
      pos = index( rest, ' ' )
      !write(*,*) 'LHS = ', trim(rest(1:pos-1)) !> f1:gate
      pos = index( trim(rest(1:pos-1)),':')
      call hash_get( ht, trim(rest(1:pos-1)), lhs_db_index, ins )
      if( .not. ins ) then
         write(*,*) 'DB: ', trim(rest(1:pos-1)), ' not found.'
         write(*,*) 'Syntax ERROR: line: ', line_number
         error stop "Syntax ERROR"
      else
         !write(*,*) 'Using LHS DB Index: ', lhs_db_index
      end if
      rest = adjustl(rest(pos+1:))
      pos  = index( rest, ' ')
      lhs_ctr_key = trim(design_dbs(lhs_db_index)%designName)//':'//trim(rest(1:pos-1))
      lhs_layer_index = -1
      call hash_get( design_dbs( lhs_db_index )%ht, trim(rest(1:pos-1)), lhs_layer_index, ins )
      if( ins .and. design_dbs( lhs_db_index )%design_direction == DESIGN_DIRECTION_MEMORY ) then
         if( trim(rest(1:pos-1)) /= 'nothing' ) then
            write(*,*) 'MEMORY LEAK: Reusing LHS Layer name: ', trim(rest(1:pos-1)), ' index: ', lhs_layer_index
         end if
      end if
      if( ins .and. design_dbs( lhs_db_index )%design_direction == DESIGN_DIRECTION_OUTPUT ) then
         !> normal situation, we have a layer handle and output file
      elseif(lhs_layer_index < 0 ) then
         lhs_layer_index = hash_nitems(design_dbs( lhs_db_index )%ht)+1
         call hash_put( design_dbs( lhs_db_index )%ht, trim(rest(1:pos-1)), lhs_layer_index, ins )
         if( .not. ins ) error stop "DB HASH TABLE CORRUPTED"
         call ensure_layer_capacity( design_dbs(lhs_db_index), lhs_layer_index )
         !> we have to decide temporary layer format
         associate( resolved_layer => design_dbs( lhs_db_index )%layers(lhs_layer_index) )
           lhs_layer => design_dbs( lhs_db_index )%layers(lhs_layer_index)
           if( .not. allocated( design_dbs( lhs_db_index )%layerNames ) ) error stop "DB Layernames not populated"
           design_dbs( lhs_db_index )%layerNames(lhs_layer_index) = &
                trim(adjustl(TEMPORARY_LAYER_PREFIX))//trim(adjustl(rest(1:pos-1)))
           filename_work = path_join( TEMPORARY_FOLDER, trim(design_dbs( lhs_db_index )%designName)//'_'// &
                trim(design_dbs( lhs_db_index )%layerNames(lhs_layer_index)) )
           if( design_dbs( lhs_db_index )%design_direction == DESIGN_DIRECTION_MEMORY ) &
                filename_work = trim(filename_work)//trim(spill_suffix)
           lhs_layer%fileName = filename_work(1:len_trim(filename_work))
           !write(*,*) 'NEW LHS layer index = ', lhs_layer_index, ' for ', trim(adjustl(rest(1:pos-1))), ' ', &
           !     trim(adjustl(design_dbs( lhs_db_index )%layerNames(lhs_layer_index))), ' FILENAME: ',&
           !     resolved_layer%fileName
         end associate
      end if
      if( lhs_layer_index < 0 ) error stop "DB INDEX layer corruption"
      !write(*,*) 'LHS index = ', lhs_layer_index
      lhs_layer => design_dbs( lhs_db_index )%layers(lhs_layer_index)
      if(.not. allocated( lhs_layer%fileName ) ) then
         error stop "ERROR: Each layer must have a backing-store/name by now"
      end if
      rest = adjustl(rest(pos+1:))
      pos  = index( rest, '= ')
      rest = adjustl(rest(pos+1:))
      pos = index( rest, ':' )
      call hash_get( ht, trim(rest(1:pos-1)), rhs1_db_index, ins )
      if( .not. ins ) then
         ctr_errors = ctr_errors + 1
         write(*,*) 'ERROR: RHS1 DB Index not found: ', trim(rest(1:pos-1)), ' line: ', line_number-1
         error stop
      else
         if(.not. allocated( design_dbs(rhs1_db_index)%designName ) ) error stop
         !write(*,*) 'RHS1 DB index: ', rhs1_db_index, ' for ', trim(rest(1:pos-1)), ' ~ ', trim(design_dbs(rhs1_db_index)%designName)
      end if
      rest = adjustl(rest(pos+1:))
      pos  = index( rest, ' ')
      rhs1_ctr_key = trim(design_dbs(rhs1_db_index)%designName)//':'//trim(rest(1:pos-1))

      call hash_get( design_dbs( rhs1_db_index )%ht, trim(rest(1:pos-1)), rhs1_layer_index, ins )
      if( .not. ins ) then
         ctr_errors = ctr_errors + 1
         write(*,*) 'ERROR: RHS1 layer not found: ', trim(rest(1:pos-1)), &
              ' check spelling or existence of layer in db. Line: ', line_number-1
         error stop "ERROR: layer not found"
      end if
      if( rhs1_layer_index > size( design_dbs( rhs1_db_index )%layers ) ) then
         ctr_errors = ctr_errors + 1
         write(*,*) 'ERROR: RHS1 layer index ', rhs1_layer_index, ' was skipped at load (raise max_layers). Line: ', line_number-1
         error stop "ERROR: layer beyond max_layers"
      end if
      rhs1_layer => design_dbs( rhs1_db_index )%layers( rhs1_layer_index )
      !> the DAG may not name this operand as written (e.g. db:66:20): thaw it regardless
      if( compact_on ) call layer_thaw( rhs1_layer )
      rest = adjustl(rest(pos+1:))      !> "OP RHS2 [args]" (canonical, single-spaced)
      !> the operator is the token after RHS1 (NormalizeRunLine): scanning the tail for
      !> + @ * ... misread `1e+2` or `!=` in arguments as a Boolean operator
    end subroutine resolve_run_operands

    !> A op B with op one of + * @ ~ ! ^ (see user guide): any-angle, hierarchical, banded or flat.
    subroutine run_symbol_operator()
      operator_char = run_op(1:1)
      rest = adjustl(rest(2:))
      pos = index( rest, ':' )
      call hash_get( ht, trim(rest(1:pos-1)), rhs2_db_index, ins )
      if( .not. ins ) then
         ctr_errors = ctr_errors + 1
         write(*,*) 'ERROR RHS2 DB Indes for db: ', trim(rest(1:pos-1)), ' not located on line ', line_number-1
         error stop "RHS2 DB INDEX not located"
      end if
      rest = adjustl(rest(pos+1:))
      pos  = index( rest, ' ')
      rhs2_ctr_key = trim(design_dbs(rhs2_db_index)%designName)//':'//trim(rest(1:pos-1))
      call hash_get( design_dbs( rhs2_db_index )%ht, trim(rest(1:pos-1)), rhs2_layer_index, ins )
      if( .not. ins ) then
         ctr_errors = ctr_errors + 1
         write(*,*) 'ERROR: RHS2 layer not found: ', trim(rest(1:pos-1)), &
              ' check spelling or existence of layer in db: line: ', line_number-1
         error stop "ERROR: layer not found"
      end if
      if( rhs2_layer_index > size( design_dbs( rhs2_db_index )%layers ) ) then
         ctr_errors = ctr_errors + 1
         write(*,*) 'ERROR: RHS2 layer index ', rhs2_layer_index, ' was skipped at load (raise max_layers). Line: ', line_number-1
         error stop "ERROR: layer beyond max_layers"
      end if
      rhs2_layer => design_dbs( rhs2_db_index )%layers( rhs2_layer_index )
      if( compact_on ) call layer_thaw( rhs2_layer )
      pos  = index( rest, ' ')
      if( debug_verbosity > 1 ) then
         write(*,'(A,I3,A,I3,A,I3,A,I3,A4,I3,A,I3)') 'Getting ready to execute: ', &
              lhs_db_index,':',lhs_layer_index, ' = ', &
              rhs1_db_index,':',rhs1_layer_index, operator_char, rhs2_db_index,':',rhs2_layer_index
      end if
      write(*,'(A,A3,A,A10,A,A4,A,A20,A4,A3,A,A20)') 'Getting ready to execute: ', &
           design_dbs(lhs_db_index)%designName,':',&
           trim(design_dbs(lhs_db_index)%layerNames(lhs_layer_index)), ' = ', &
           design_dbs(rhs1_db_index)%designName,':',trim(design_dbs(rhs1_db_index)%layerNames(rhs1_layer_index)),&
           operator_char, &
           design_dbs(rhs2_db_index)%designName,':',trim(design_dbs(rhs2_db_index)%layerNames(rhs2_layer_index))
      call RestoreIfSpilled( rhs1_layer )
      call RestoreIfSpilled( rhs2_layer )
      call ForgetSpill( design_dbs(lhs_db_index), lhs_layer )
      if( associated( lhs_layer, rhs1_layer ) .or. associated( lhs_layer, rhs2_layer ) ) then
         !> X = X op Y: compute into a scratch layer, move it into X afterwards
         alias_real => lhs_layer
         call ClearLayer( alias_scratch )
         alias_scratch%fileName = alias_real%fileName
         lhs_layer => alias_scratch
         lhs_aliased = .true.
      end if
      call ResetResultLayer( lhs_layer )
      call drop_hier_out( lhs_db_index, lhs_layer_index )
      banded_done = .false.
      aa_any = LayerIsAnyAngle( rhs1_layer ) .or. LayerIsAnyAngle( rhs2_layer )
      if( aa_any .or. AnyAngleForce() ) then
         aa_op = AnyAngleOpFromChar( operator_char )
         if( aa_op >= 0 ) then
            call StartMarkTime("ANYANGLE")
            call LayerDropCompact( lhs_layer )
            call touch_layers( lhs_layer, rhs1_layer, rhs2_layer )
            call AnyAngleBoolean( rhs1_layer, rhs2_layer, lhs_layer, aa_op, aa_status )
            call StopMarkTime("ANYANGLE")
            banded_done = .true.
         else if( aa_any ) then
            ctr_errors = ctr_errors + 1
            write(*,'(A,A,A,I0)') 'ERROR: operator ', operator_char, &
                 ' is not supported on any-angle layers; result cleared. Line: ', line_number-1
            ! A cleared result would make a later ASSERT_ZERO pass vacuously: in a
            ! self-checking run (abort_on_assert_zero > 0) this must stop the run.
            if( abort_on_assert_zero > 0 ) error stop "ERROR: unsupported any-angle operator in self-checking run"
            call ClearLayer( lhs_layer )
            banded_done = .true.
         end if
      end if
      if( .not. banded_done .and. hier_bool_run == 1 .and. index('+*@~!^', operator_char) > 0 ) then
         !> HPLAN hierarchical boolean hook (safe fallback to the flat path)
         call drop_hier_out( lhs_db_index, lhs_layer_index )
         call HierHookTry( design_dbs, rhs1_db_index, rhs1_layer_index, rhs2_db_index, rhs2_layer_index, &
              operator_char, lhs_layer, hier_dirty, hier_applied, line=line_number, &
              lhs_db=lhs_db_index, lhs_l=lhs_layer_index, do_compact=compact_on, &
              keep_lhs=(.not. dag_gc_on .or. dag_next_use( design_dbs(lhs_db_index), lhs_layer_index, line_number ) < huge(1)), &
              skip_digest=skip_finish_digest )
         if( hier_applied ) then
            call touch_layers( lhs_layer, rhs1_layer, rhs2_layer )
            banded_done = .true.
         end if
      end if
      !> Booleans on arrayed data (copies apart from each other): one copy, replicated (OrbitSelect)
      if( .not. banded_done .and. .not. aa_any .and. index('+*@~!^', operator_char) > 0 ) then
         if( OrbitEnabled() ) then
            if( LayerIsHealed( rhs1_layer ) .and. LayerIsHealed( rhs2_layer ) ) then
               call touch_layers( lhs_layer, rhs1_layer, rhs2_layer )
               select case (operator_char)
               case('+'); orbit_op = K_BAND_OR
               case('*'); orbit_op = K_BAND_AND
               case('@'); orbit_op = K_BAND_NOT
               case('~'); orbit_op = K_BAND_FRAMENOT
               case('!'); orbit_op = K_BAND_BOOSTNOT
               case default; orbit_op = K_BAND_XOR
               end select
               call OrbitSelect( rhs1_layer, rhs2_layer, lhs_layer, 0_int64, banded_done, band_op=orbit_op )
            end if
         end if
      end if
      if( .not. banded_done .and. index('+*@~!^', operator_char) > 0 ) then
         if( BandedEligible( rhs1_layer, rhs2_layer ) ) then
            !> large compact inputs: run band by band, never expanding whole layers
            call touch_layers( lhs_layer, rhs1_layer, rhs2_layer )
            select case (operator_char)
            case('+')
               call StartMarkTime("OR")
               call BandedRun( rhs1_layer, rhs2_layer, lhs_layer, K_BAND_OR, 0_int64 )
               call StopMarkTime("OR")
            case('*')
               call StartMarkTime("AND")
               call BandedRun( rhs1_layer, rhs2_layer, lhs_layer, K_BAND_AND, 0_int64 )
               call StopMarkTime("AND")
            case('@')
               call StartMarkTime("NOT")
               call BandedRun( rhs1_layer, rhs2_layer, lhs_layer, K_BAND_NOT, 0_int64 )
               call StopMarkTime("NOT")
            case('~')
               call StartMarkTime("FRAMENOT")
               call BandedRun( rhs1_layer, rhs2_layer, lhs_layer, K_BAND_FRAMENOT, 0_int64 )
               call StopMarkTime("FRAMENOT")
            case('!')
               call StartMarkTime("BOOSTNOT")
               call BandedRun( rhs1_layer, rhs2_layer, lhs_layer, K_BAND_BOOSTNOT, 0_int64 )
               call StopMarkTime("BOOSTNOT")
            case('^')
               call StartMarkTime("BOOSTXOR")
               call BandedRun( rhs1_layer, rhs2_layer, lhs_layer, K_BAND_XOR, 0_int64 )
               call StopMarkTime("BOOSTXOR")
            end select
            banded_done = .true.
         end if
      end if
      !> A * B with an empty operand: CalculateAND heals both operands (no-op when they
      !> are healed) and returns an empty, healed result. Do exactly that without first
      !> expanding the other, possibly huge, compact operand (e.g. 486M edge boxes).
      if( .not. banded_done .and. operator_char == '*' ) then
         if( ( LayerBoxCount( rhs1_layer ) == 0 .or. LayerBoxCount( rhs2_layer ) == 0 ) .and. &
             LayerIsHealed( rhs1_layer ) .and. LayerIsHealed( rhs2_layer ) ) then
            call StartMarkTime("AND")
            call LayerDropCompact( lhs_layer )
            call touch_layers( lhs_layer, rhs1_layer, rhs2_layer )
            call ClearLayer( lhs_layer )
            lhs_layer%layerState = ior( lhs_layer%layerState, LAYER_STATE_HEAL )
            call StopMarkTime("AND")
            banded_done = .true.
         end if
      end if
      if( .not. banded_done ) then
      call LayerExpand( rhs1_layer, build_tree=(operator_char == '*') )
      call LayerExpand( rhs2_layer, build_tree=(operator_char == '*' .or. operator_char == '@') )
      call LayerDropCompact( lhs_layer )   !> about to be overwritten
      call touch_layers( lhs_layer, rhs1_layer, rhs2_layer )
      select case (operator_char)
      case('+')
         call StartMarkTime("OR")
         call CalculateBoostOperation( rhs1_layer, rhs2_layer, lhs_layer, K_BOOST_CONTROL_OR, 0_int64 )
         call StopMarkTime("OR")
         !write(*,'(A,I12,A,I12,A,I12)') '|R1| = ', rhs1_layer%n_used, ' |R2| = ', rhs2_layer%n_used, ' |O1| = ', lhs_layer%n_used
      case('*')
         call StartMarkTime("AND")
         call CalculateAND( rhs1_layer, rhs2_layer, lhs_layer )
         !> since we really cannot predict the output size
         !call CalculateBoostOperation( rhs1_layer, rhs2_layer, lhs_layer, K_BOOST_CONTROL_AND, int( ivar(1), kind=int64) )
         call StopMarkTime("AND")
         !write(*,'(A,I12,A,I12,A,I12)') '|R1| = ', rhs1_layer%n_used, ' |R2| = ', rhs2_layer%n_used, ' |O1| = ', lhs_layer%n_used
      case('@')
         call StartMarkTime("NOT")
         call CalculateNOT( rhs1_layer, rhs2_layer, lhs_layer )
         call StopMarkTime("NOT")
      case('~')
         call StartMarkTime("FRAMENOT")
         call CalculateFrameNOT( rhs1_layer, rhs2_layer, lhs_layer )
         call StopMarkTime("FRAMENOT")
      case('!')
         call StartMarkTime("BOOSTNOT")
         call CalculateBoostOperation( rhs1_layer, rhs2_layer, lhs_layer, K_BOOST_CONTROL_NOT, 0_int64 )
         call StopMarkTime("BOOSTNOT")
      case('^')
         call StartMarkTime("BOOSTXOR")
         call CalculateBoostOperation( rhs1_layer, rhs2_layer, lhs_layer, K_BOOST_CONTROL_XOR, 0_int64 )
         call StopMarkTime("BOOSTXOR")
         !write(*,'(A,I12,A,I12,A,I12)') '|R1| = ', rhs1_layer%n_used, ' |R2| = ', rhs2_layer%n_used, ' |O1| = ', lhs_layer%n_used
      case('%')
         !> reserved, never implemented: it used to leave the LHS unchanged silently
         ctr_errors = ctr_errors + 1
         write(*,'(A,I0,A)') 'ERROR: line ', line_number-1, ': operator % is not implemented'
         error stop "unimplemented operator %"
      end select
      end if   !> .not. banded_done
    end subroutine run_symbol_operator

    !> Any-angle (trapezoid) forms of the text operators; sets banded_done when it ran.
    subroutine text_operator_anyangle()
      integer(int64) :: ivar1
      if( associated( rhs1_layer ) .and. associated( lhs_layer ) .and. &
          AnyAnglePredCode( primary_operator ) > 0 ) then
         aa_op = AnyAnglePredCode( primary_operator )
         call AnyAngleParsePredArgs( rest, aa_op, aa_cmp, aa_v1, aa_v2, aa_status )
         if( aa_status /= 0 ) then
            ctr_errors = ctr_errors + 1
            write(*,'(A,A,A,I0)') 'ERROR: invalid predicate arguments for ', trim(primary_operator), &
                 ' at line ', line_number - 1
            error stop "CTR syntax error"
         else
            call AnyAnglePredicate( rhs1_layer, lhs_layer, aa_op, aa_cmp, aa_v1, aa_v2, &
                 real( used_precision, real64 ), aa_status )
            if( aa_status /= 0 ) then
               ctr_errors = ctr_errors + 1
               write(*,'(A,A,A,I0,A,I0)') 'ERROR: predicate ', trim(primary_operator), &
                    ' failed status=', aa_status, ' at line ', line_number - 1
            end if
         end if
         banded_done = .true.
      end if
      if( ( .not. banded_done ) .and. ( aa_any .or. AnyAngleForce() .or. &
          primary_operator == 'OVERUNDER' .or. primary_operator == 'UNDEROVER' .or. &
          primary_operator == 'ASSERT_THIN' ) .and. associated( lhs_layer ) ) then
         aa_op = AnyAngleOpFromName( primary_operator, .not. associated( rhs2_layer ) )
         if( aa_op >= 0 .and. ( aa_op == TOP_SELF2 .or. associated( rhs2_layer ) ) ) then
            if( aa_op /= TOP_SELF2 ) then
               call AnyAngleBoolean( rhs1_layer, rhs2_layer, lhs_layer, aa_op, aa_status )
            else
               call AnyAngleBoolean( rhs1_layer, rhs1_layer, lhs_layer, aa_op, aa_status )
            end if
            banded_done = .true.
         else if( AnyAngleTopoCode( primary_operator ) > 0 .and. associated( rhs2_layer ) ) then
            call AnyAngleTopo( rhs1_layer, rhs2_layer, lhs_layer, AnyAngleTopoCode( primary_operator ), aa_status )
            banded_done = .true.
         else if( primary_operator == 'OVERUNDER' .or. primary_operator == 'UNDEROVER' ) then
            !> d:L OVERUNDER nothing d  = SHRINK(GROW(X, d), d)  (closing)
            !> d:L UNDEROVER nothing d  = GROW(SHRINK(X, d), d)  (opening)
            !> fused, with a finer-grid intermediate (MAGPARSER_MORPH_FUSE_K, default 1024)
            if( rvar(1) < 0.0_real64 ) &
                 error stop "OVERUNDER/UNDEROVER need: X OVERUNDER nothing d (d >= 0)"
            call AnyAngleMorphPair( rhs1_layer, lhs_layer, nint(used_precision*rvar(1), int64), &
                 primary_operator == 'UNDEROVER', aa_status )
            banded_done = .true.
         else if( primary_operator == 'GROW' .or. primary_operator == 'SHRINK' .or. &
                  primary_operator == 'SIZE' ) then
            if( primary_operator == 'GROW' ) then
               call AnyAngleMorph( rhs1_layer, lhs_layer, &
                    nint(used_precision*rvar(1), int64), nint(used_precision*rvar(2), int64), &
                    nint(used_precision*rvar(3), int64), nint(used_precision*rvar(4), int64), &
                    .false., aa_status )
            else if( primary_operator == 'SHRINK' ) then
               call AnyAngleMorph( rhs1_layer, lhs_layer, &
                    nint(used_precision*rvar(1), int64), nint(used_precision*rvar(2), int64), &
                    nint(used_precision*rvar(3), int64), nint(used_precision*rvar(4), int64), &
                    .true., aa_status )
            else
               if( rvar(1) >= 0.0_real64 ) then
                  call AnyAngleMorph( rhs1_layer, lhs_layer, &
                       nint(used_precision*rvar(1), int64), nint(used_precision*rvar(1), int64), &
                       nint(used_precision*rvar(1), int64), nint(used_precision*rvar(1), int64), &
                       .false., aa_status )
               else
                  call AnyAngleMorph( rhs1_layer, lhs_layer, &
                       nint(-used_precision*rvar(1), int64), nint(-used_precision*rvar(1), int64), &
                       nint(-used_precision*rvar(1), int64), nint(-used_precision*rvar(1), int64), &
                       .true., aa_status )
               end if
            end if
            banded_done = .true.
         else if( aa_any .and. primary_operator == 'EXTENT' ) then
            !> d:L EXTENT nothing on an any-angle layer: its bounding box as one box
            if( .not. is_nothing_ref( rhs2_source_name ) ) &
                 error stop "EXTENT must use nothing as second layer"
            call AnyAngleExtentLayer( rhs1_layer, lhs_layer )
            banded_done = .true.
         else if( aa_any .and. primary_operator == 'COPY' ) then
            call CopyLayer( lhs_layer, rhs1_layer )
            banded_done = .true.
         else if( aa_any .and. primary_operator == 'MERGE' ) then
            call CopyLayer( lhs_layer, rhs1_layer )
            call MergeHealLayer( lhs_layer )
            banded_done = .true.
         else if( primary_operator == 'ASSERT_THIN' ) then   !> also on box layers (thin, not zero)
            !> m:az = X ASSERT_THIN nothing k : X may only consist of slivers thinner
            !> than 2k dbu (X SHRINK k is empty). Chained Booleans on rotated data are
            !> snap-rounded once per level, so an identity of depth k can leave such
            !> slivers; exact identities must keep using ASSERT_ZERO.
            ivar1 = nint( rvar(1), int64 )
            if( ivar1 < 1 ) error stop "ASSERT_THIN needs: X ASSERT_THIN nothing k (k >= 1 dbu)"
            if( rhs1_layer%n_traps > 0 .or. rhs1_layer%n_used > 0 ) then
               call AnyAngleMorph( rhs1_layer, lhs_layer, ivar1, ivar1, ivar1, ivar1, .true., aa_status )
               if( aa_status /= 0 .or. lhs_layer%n_traps > 0 .or. lhs_layer%n_used > 0 ) then
                  write(*,'(A,I5,A,I0,A,I0,A,I0,A)') '************ ASSERT_THIN fail on layer. Line: ', &
                       line_number-1, ' k=', ivar1, ' input traps=', rhs1_layer%n_traps, &
                       ' residual traps=', lhs_layer%n_traps, ' **********************'
                  if( abort_on_assert_zero > 1 ) error stop "ERROR: ASSERT_ZERO variable > 1"
               else
                  write(*,'(A,I0,A,I0,A)') 'INFO: ASSERT_THIN pass: ', rhs1_layer%n_traps, &
                       ' sliver traps thinner than 2*', ivar1, ' dbu'
               end if
               call ClearLayer( lhs_layer )
            end if
            banded_done = .true.
         else if( aa_any .and. primary_operator == 'ASSERT_ZERO' ) then
            if( rhs1_layer%n_traps > 0 ) then
               write(*,'(A,I5,A)') '************ ASSERT_ZERO fail on layer. Line: ', line_number-1, &
                    ' **********************'
               if( abort_on_assert_zero > 1 ) error stop "ERROR: ASSERT_ZERO variable > 1"
            end if
            banded_done = .true.
         else if( aa_any ) then
            ctr_errors = ctr_errors + 1
            write(*,'(A,A,A,I0)') 'ERROR: operator ', primary_operator, &
                 ' is not supported on any-angle layers; result cleared. Line: ', line_number-1
            if( abort_on_assert_zero > 0 ) error stop "ERROR: unsupported any-angle operator in self-checking run"
            call ClearLayer( lhs_layer )
            banded_done = .true.
         end if
      end if
    end subroutine text_operator_anyangle

    !> Large compact operands: band by band, never expanding whole layers; sets banded_done.
    subroutine text_operator_banded()
      if( associated( rhs1_layer ) .and. associated( rhs2_layer ) .and. &
          associated( lhs_layer ) .and. &
          ( primary_operator == 'OR2' .or. primary_operator == 'AND2' ) ) then
         if( BandedEligible( rhs1_layer, rhs2_layer ) ) then
            call touch_layers( lhs_layer, rhs1_layer, rhs2_layer )
            if( primary_operator == 'OR2' ) then
               call BandedRun( rhs1_layer, rhs2_layer, lhs_layer, K_BAND_OR, 0_int64 )
            else
               call BandedRun( rhs1_layer, rhs2_layer, lhs_layer, K_BAND_AND, 0_int64 )
            end if
            banded_done = .true.
         end if
      end if
      !> box-level selectors on arrayed data: run on one copy of the translation
      !> orbit and replicate (exact, see OrbitSelect); falls through otherwise
      if( .not. banded_done .and. .not. aa_any .and. associated( rhs1_layer ) .and. &
          associated( rhs2_layer ) .and. associated( lhs_layer ) ) then
         if( topo_select_code( primary_operator ) > 0 ) then
            if( LayerIsHealed( rhs1_layer ) ) then
               call touch_layers( lhs_layer, rhs1_layer, rhs2_layer )
               call OrbitSelect( rhs1_layer, rhs2_layer, lhs_layer, &
                    topo_select_code( primary_operator ), banded_done )
            end if
         end if
      end if
      if( associated( rhs1_layer ) .and. associated( rhs2_layer ) .and. &
          associated( lhs_layer ) .and. primary_operator == 'INTERACT' ) then
         if( BandedEligible( rhs1_layer, rhs2_layer ) ) then
            if( LayerIsHealed( rhs1_layer ) ) then
               call touch_layers( lhs_layer, rhs1_layer, rhs2_layer )
               call BandedRun( rhs1_layer, rhs2_layer, lhs_layer, K_BAND_INTERACT, 0_int64 )
               banded_done = .true.
            end if
         end if
      end if
      !> every other box-level selector (NOT_INTERACT, CUT, ..., the *_EDGE ops):
      !> owner-band execution on the compact layers, exact (see BandedSelect)
      if( .not. banded_done .and. .not. aa_any .and. associated( rhs1_layer ) .and. &
          associated( rhs2_layer ) .and. associated( lhs_layer ) ) then
         if( topo_select_code( primary_operator ) > 0 ) then
            if( BandedEligible( rhs1_layer, rhs2_layer ) .and. LayerIsHealed( rhs1_layer ) ) then
               call touch_layers( lhs_layer, rhs1_layer, rhs2_layer )
               call BandedSelect( rhs1_layer, rhs2_layer, lhs_layer, &
                    topo_select_code( primary_operator ), banded_done )
            end if
         end if
      end if
      !> ASSERT_ZERO only needs the box count: never expand a compact operand for it
      if( .not. banded_done .and. primary_operator == 'ASSERT_ZERO' .and. &
          associated( rhs1_layer ) ) then
         if( rhs1_layer%is_compact ) then
            if( .not. is_nothing_ref( rhs2_source_name ) ) &
                 error stop "ASSERT_ZERO must use nothing as second layer"
            if( associated( lhs_layer ) ) then
               call LayerDropCompact( lhs_layer )
               call touch_layers( lhs_layer, rhs1_layer, rhs2_layer )
            end if
            if( LayerBoxCount( rhs1_layer ) > 0 ) then
               write(*,'(A,I5,A)') &
                    '************ ASSERT_ZERO fail on layer. Line: ', line_number-1, &
                    ' **********************'
               if( abort_on_assert_zero > 1 ) error stop "ERROR: ASSERT_ZERO variable > 1"
            end if
            banded_done = .true.
         end if
      end if
      if( .not. banded_done .and. hier_bool_run == 1 .and. associated( rhs1_layer ) .and. &
          associated( lhs_layer ) .and. is_nothing_ref( rhs2_source_name ) ) then
         !> SIZE, and GROW / SHRINK by the same amount on all sides: from the kept merged layer
         !> (db/flat_kernel.cpp).  vr_lo > 0: smaller.
         vr_lo = 0_int64
         if( primary_operator == 'SIZE' ) then
            vr_lo = nint( -rvar(1)*used_precision, kind=int64 )
         else if( ( primary_operator == 'GROW' .or. primary_operator == 'SHRINK' ) .and. rvar(1) > 0.0_real64 ) then
            if( all( nint( used_precision*rvar(2:4), kind=int64 ) == nint( used_precision*rvar(1), kind=int64 ) ) ) &
                 vr_lo = nint( used_precision*rvar(1), kind=int64 ) * merge( -1_int64, 1_int64, primary_operator == 'GROW' )
         end if
         if( vr_lo /= 0_int64 ) then
            call drop_hier_out( lhs_db_index, lhs_layer_index )
            call HierHookTry( design_dbs, rhs1_db_index, rhs1_layer_index, rhs1_db_index, rhs1_layer_index, &
                 'SIZE', lhs_layer, hier_dirty, hier_applied, vr_lo, vr_lo, line=line_number, &
                 lhs_db=lhs_db_index, lhs_l=lhs_layer_index, do_compact=compact_on, &
                 keep_lhs=(.not. dag_gc_on .or. dag_next_use( design_dbs(lhs_db_index), lhs_layer_index, line_number ) < huge(1)), &
                 skip_digest=skip_finish_digest )
            if( hier_applied ) then
               call touch_layers( lhs_layer, rhs1_layer, rhs2_layer )
               banded_done = .true.
            end if
         end if
      end if
      if( .not. banded_done .and. associated( rhs1_layer ) .and. associated( lhs_layer ) .and. &
          ( primary_operator == 'GROW' .or. primary_operator == 'SHRINK' .or. &
            primary_operator == 'SIZE' ) ) then
         if( BandedEligible( rhs1_layer ) ) then
            call touch_layers( lhs_layer, rhs1_layer, rhs1_layer )
            if( primary_operator == 'GROW' ) then
               do i=1,4
                  ivar(i) = nint( used_precision*rvar(i), kind = K_COORDINATE_KIND )
               end do
               call BandedRun( rhs1_layer, C=lhs_layer, op=K_BAND_GROW, &
                    halo=int( maxval( abs( ivar(1:4) ) ), int64 ), ivar=ivar(1:4) )
               banded_done = .true.
            else if( primary_operator == 'SHRINK' ) then
               do i=1,4
                  ivar(i) = nint( used_precision*rvar(i), kind = K_COORDINATE_KIND )
               end do
               call BandedRun( rhs1_layer, C=lhs_layer, op=K_BAND_SHRINK, &
                    halo=int( maxval( abs( ivar(1:4) ) ), int64 ) + 1_int64, ivar=ivar(1:4) )
               banded_done = .true.
            else if( .not. associated( rhs2_layer ) ) then
               ivar(1) = nint( rvar(1)*used_precision, kind=K_COORDINATE_KIND )
               call BandedRun( rhs1_layer, C=lhs_layer, op=K_BAND_SIZE, &
                    halo=abs( int( ivar(1), int64 ) ), cval=int( ivar(1), int64 ) )
               banded_done = .true.
            end if
         end if
      end if
    end subroutine text_operator_banded

    !> Region Booleans, POLY_* and DIM_* on the cell hierarchy when the hook accepts them.
    subroutine text_operator_hierarchical()
      logical :: keep_out
      !> HPLAN hierarchical hook (text ops): region Booleans, POLY_* and DIM_*
      if( .not. banded_done .and. hier_bool_run == 1 .and. associated(rhs1_layer) .and. &
          ( associated(rhs2_layer) .or. is_value_op( primary_operator ) ) ) then
         keep_out = .not. dag_gc_on .or. dag_next_use( design_dbs(lhs_db_index), lhs_layer_index, line_number ) < huge(1)
         select case (trim(primary_operator))
         case('OR2','OR','JOIN','PLUS','|','AND2','NOT','MINUS','SUBTRACT','ANDNOT','FRAMENOT','XOR')
            call drop_hier_out( lhs_db_index, lhs_layer_index )
            call HierHookTry( design_dbs, rhs1_db_index, rhs1_layer_index, rhs2_db_index, rhs2_layer_index, &
                 trim(primary_operator), lhs_layer, hier_dirty, hier_applied, line=line_number, &
                 lhs_db=lhs_db_index, lhs_l=lhs_layer_index, do_compact=compact_on, keep_lhs=keep_out, &
                 skip_digest=skip_finish_digest )
            if( hier_applied ) then
               call touch_layers( lhs_layer, rhs1_layer, rhs2_layer )
               banded_done = .true.
            end if
         case default
            !> exact POLY_* selectors: the hierarchical engine (hier_topo) is proven equal
            !> to the flat selection (lean/HierBoolean/PolyEngine.lean)
            if( is_value_op( primary_operator ) ) then
               !> DIM_* checks / POLY_ predicates (DimCheck.lean, PolyPred.lean); a unary
               !> check (second operand nothing) passes A as B
               call drop_hier_out( lhs_db_index, lhs_layer_index )
               call value_range( primary_operator, rvar, run_nargs, real(used_precision,real64), vr_lo, vr_hi )
               if( is_nothing_ref( rhs2_source_name ) .or. trim(primary_operator) /= 'DIM_ENCLOSURE' ) then
                  call HierHookTry( design_dbs, rhs1_db_index, rhs1_layer_index, rhs1_db_index, rhs1_layer_index, &
                       trim(primary_operator), lhs_layer, hier_dirty, &
                       hier_applied, vr_lo, vr_hi, line=line_number, &
                       lhs_db=lhs_db_index, lhs_l=lhs_layer_index, do_compact=compact_on, keep_lhs=keep_out, &
                       skip_digest=skip_finish_digest )
               else
                  call HierHookTry( design_dbs, rhs1_db_index, rhs1_layer_index, rhs2_db_index, rhs2_layer_index, &
                       trim(primary_operator), lhs_layer, hier_dirty, &
                       hier_applied, vr_lo, vr_hi, line=line_number, &
                       lhs_db=lhs_db_index, lhs_l=lhs_layer_index, do_compact=compact_on, keep_lhs=keep_out, &
                       skip_digest=skip_finish_digest )
               end if
               if( hier_applied ) then
                  call touch_layers( lhs_layer, rhs1_layer, rhs2_layer )
                  banded_done = .true.
               end if
            else if( index( primary_operator, 'POLY_' ) == 1 ) then
               call drop_hier_out( lhs_db_index, lhs_layer_index )
               call HierHookTry( design_dbs, rhs1_db_index, rhs1_layer_index, rhs2_db_index, rhs2_layer_index, &
                    trim(primary_operator), lhs_layer, hier_dirty, hier_applied, line=line_number, &
                    lhs_db=lhs_db_index, lhs_l=lhs_layer_index, do_compact=compact_on, keep_lhs=keep_out, &
                    skip_digest=skip_finish_digest )
               if( hier_applied ) then
                  call touch_layers( lhs_layer, rhs1_layer, rhs2_layer )
                  banded_done = .true.
               end if
            end if
         end select
      end if
    end subroutine text_operator_hierarchical

    !> Expanded box layers.
    subroutine text_operator_flat()
      select case (primary_operator)
      case('OR2','OR','JOIN','PLUS','|')
         call CalculateOR( rhs1_layer, rhs2_layer, lhs_layer )
         !write(*,'(A,I12,A,I12,A,I12)') '|R1| = ', rhs1_layer%n_used, ' |R2| = ', rhs2_layer%n_used, ' |O1| = ', lhs_layer%n_used
      case('ASSERT_ZERO')
         !> for now we have to do t1:nothing = ASSERT_ZERO t1:check_and nothing
         if( .not. is_nothing_ref( rhs2_source_name ) ) &
              error stop "ASSERT_ZERO must use nothing as second layer"
         if( rhs1_layer%n_used > 0 ) then
            write(*,'(A,I5,A)') &
                 '************ ASSERT_ZERO fail on layer. Line: ', line_number-1, &
                 ' **********************'
            if( abort_on_assert_zero > 1 ) error stop "ERROR: ASSERT_ZERO variable > 1"
         end if
      case('AND2')
         call CalculateFrameAND( rhs1_layer, rhs2_layer, lhs_layer )
         !write(*,'(A,I12,A,I12,A,I12)') '|R1| = ', rhs1_layer%n_used, ' |R2| = ', rhs2_layer%n_used, ' |O1| = ', lhs_layer%n_used
      case('NOT','MINUS','SUBTRACT')
         call CalculateNOT( rhs1_layer, rhs2_layer, lhs_layer )
         !write(*,'(A,I12,A,I12,A,I12)') '|R1| = ', rhs1_layer%n_used, ' |R2| = ', rhs2_layer%n_used, ' |O1| = ', lhs_layer%n_used
      case('FRAMENOT')
         call CalculateFrameNOT( rhs1_layer, rhs2_layer, lhs_layer )
         !write(*,'(A,I12,A,I12,A,I12)') '|R1| = ', rhs1_layer%n_used, ' |R2| = ', rhs2_layer%n_used, ' |O1| = ', lhs_layer%n_used
      case('ANDNOT')
         !> A ANDNOT B == A \ B (BOOSTNOT semantics, same as A ! B)
         call CalculateBoostOperation( rhs1_layer, rhs2_layer, lhs_layer, K_BOOST_CONTROL_NOT, 0_int64 )
      case ('EXTENT','BBOX')
         !> d1:poly EXTENT nothing
         if( .not. is_nothing_ref( rhs2_source_name ) ) &
              error stop "EXTENT must use nothing as second layer"
         !write(*,*) 'Found PRIMARY_OPERATOR = EXTENT'
         call CreateEXTENT( rhs1_layer, lhs_layer )
      case ('AND')
         !> d1:poly AND nothing
         !if( rhs2_source_name /= 'nothing' ) error stop "AND must use nothing as second layer"
         !write(*,*) 'Found PRIMARY_OPERATOR = AND'
         call CalculateSingleLayerAND( rhs1_layer, lhs_layer )
      case ('XOR')
         !> d1:poly XOR d2:poly
         !> Use direct Boost polygon XOR (same as ^) for robustness/performance.
         !> The grid/frame path (CalculateXOR/CalculateFrameFunction2) can be
         !> expensive or unstable on large/unhealed inputs.
         call CalculateBoostOperation( rhs1_layer, rhs2_layer, lhs_layer, K_BOOST_CONTROL_XOR, 0_int64 )
      case ('COPY')
         !> d1:poly COPY nothing
         !if( rhs2_source_name /= 'nothing' ) error stop "COPY must use nothing as second layer"
         !write(*,*) 'Found PRIMARY_OPERATOR = COPY'
         call CopyLayer( lhs_layer, rhs1_layer )
      case ('MERGE')
         !> d1:poly MERGE nothing
         if( .not. is_nothing_ref( rhs2_source_name ) ) &
              error stop "MERGE must use nothing as second layer"
         call CopyLayer( lhs_layer, rhs1_layer )
         call MergeHealLayer( lhs_layer )
      case ('GRID')
         !> d1:poly GRID nothing [rows [cols]] (default 10 10): the extent cut into abutting tiles
         if( .not. is_nothing_ref( rhs2_source_name ) ) &
              error stop "GRID must use nothing as second layer"
         if( run_nargs < 1 ) rvar(1) = 10.0_real64
         if( run_nargs < 2 ) rvar(2) = rvar(1)
         if( any( rvar(1:2) < 1.0_real64 .or. rvar(1:2) > 32768.0_real64 .or. rvar(1:2) /= aint(rvar(1:2)) ) ) &
              call ctr_syntax_error( line_number-1, 'exec run: GRID needs whole numbers 1..32768' )
         call CreateGrid( rhs1_layer, lhs_layer, int(rvar(1)), int(rvar(2)), 0 )
      case ('GROW') !> lhs = rhs GROW nothing EAST NORTH WEST SOUTH (all positive)
         if( .not. is_nothing_ref( rhs2_source_name ) ) &
              error stop "GROW must use nothing as second layer"
         !write(*,*) 'RESTJUST before: ', rest
         !> GROW accepts E N W S or one value (rvar set from the checked arguments)
         do i=1,4
            ivar(i) = nint( used_precision*rvar(i), kind = K_COORDINATE_KIND )
         end do
         call CalculateGROWLayer( rhs1_layer, lhs_layer, ivar(1:4) )
      case ('SHRINK') !> SHRINK: morphological erosion/inset. Supports 4-directional args (E N W S) or single value.
         if( .not. is_nothing_ref( rhs2_source_name ) ) &
              error stop "SHRINK must use nothing as second layer"
         do i=1,4
            ivar(i) = nint( used_precision*rvar(i), kind = K_COORDINATE_KIND )
         end do
         if( ivar(1)==ivar(2) .and. ivar(2)==ivar(3) .and. ivar(3)==ivar(4) ) then
            call CalculateSHRINKLayer( rhs1_layer, ivar(1), lhs_layer )
         else
            call CalculateSHRINKDirectional( rhs1_layer, lhs_layer, ivar(1:4) )
         end if
      case ('SIZE')
         if( .not. is_nothing_ref( rhs2_source_name ) ) &
              error stop "SIZE must use nothing as second layer"
         !write(*,*) 'Found PRIMARY_OPERATOR = SIZE ', rvar(1)
         ivar(1) = nint( rvar(1)*used_precision, kind=K_COORDINATE_KIND )
         if( associated(rhs2_layer) ) then
            call CalculateBoostOperation( rhs1_layer, rhs2_layer, lhs_layer, &
                 K_BOOST_CONTROL_SIZE, int( ivar(1), kind=int64 ) )
         else
            call CalculateBoostOperation( rhs1_layer, rhs1_layer, lhs_layer, &
                 K_BOOST_CONTROL_SIZE, int( ivar(1), kind=int64 ) )
         end if
         !write(*,'(A,I12,A,I12,A,I12)') '|R1| = ', rhs1_layer%n_used, ' |O1| = ', lhs_layer%n_used
      case ('MOVE', 'TRANSLATE', 'MOVED')
         !> d1:poly MOVE nothing dx dy  (translate all boxes; KLAYOUT move/moved)
         if( .not. is_nothing_ref( rhs2_source_name ) ) &
              error stop "MOVE must use nothing as second layer"
         block
           call TransformBoxLayer( rhs1_layer, lhs_layer, line_number-1, map=lattice_transform_of( &
                dx=nint(rvar(1)*used_precision, int64), dy=nint(rvar(2)*used_precision, int64) ) )
           !> boxes stay disjoint and self-overlaps stay visible; order and tree are not kept
           lhs_layer%layerState = iand( rhs1_layer%layerState, LAYER_STATE_HEAL )
           lhs_layer%overlap_merged = rhs1_layer%overlap_merged
         end block
      case ('SCALE', 'SCALED')
         !> d1:poly SCALE nothing fx [fy] (origin scale; default fy=fx)
         if( .not. is_nothing_ref( rhs2_source_name ) ) &
              error stop "SCALE must use nothing as second layer"
         block
           real(kind=real64) :: sx, sy
           sx = rvar(1); sy = sx
           if( run_nargs >= 2 ) sy = rvar(2)
           if( sx == 0.0_real64 .or. sy == 0.0_real64 ) &
                call ctr_syntax_error( line_number-1, 'exec run: SCALE factor must not be 0' )
           call TransformBoxLayer( rhs1_layer, lhs_layer, line_number-1, scale=[sx, sy] )
         end block
      case ('ROTATE', 'ROTATED')
         !> d1:poly ROTATE nothing angle_deg (0/90/180/270 around origin)
         if( .not. is_nothing_ref( rhs2_source_name ) ) &
              error stop "ROTATE must use nothing as second layer"
         block
           call TransformBoxLayer( rhs1_layer, lhs_layer, line_number-1, &
                map=lattice_transform_of( quarter_turns=quarter_turns_of( rvar(1), line_number-1 ) ) )
         end block
      case ('MIRROR', 'MIRRORED')
         !> d1:poly MIRROR nothing axis(0=X,1=Y)
         if( .not. is_nothing_ref( rhs2_source_name ) ) &
              error stop "MIRROR must use nothing as second layer"
         block
           call TransformBoxLayer( rhs1_layer, lhs_layer, line_number-1, map=lattice_transform_of( &
                mirror_x=nint(rvar(1)) /= 0, mirror_y=nint(rvar(1)) == 0 ) )
         end block
      case ('TRANSFORM', 'TRANSFORMED')
         !> d1:poly TRANSFORM nothing dx dy rot90 mirrorX  (D4 ⋉ Z^2 group element)
         if( .not. is_nothing_ref( rhs2_source_name ) ) &
              error stop "TRANSFORM must use nothing as second layer"
         block
           call TransformBoxLayer( rhs1_layer, lhs_layer, line_number-1, map=lattice_transform_of( &
                quarter_turns=quarter_turns_of( rvar(3), line_number-1 ), mirror_x=nint(rvar(4)) /= 0, &
                dx=nint(rvar(1)*used_precision, int64), dy=nint(rvar(2)*used_precision, int64) ) )
         end block
      case ('EXTENTS','EXTENT_PER_OBJECT')
         !> d1:poly EXTENTS nothing: the bounding box of every polygon (KLayout extents). A polygon
         !> is a set of boxes joined by shared segments or area, as in the property table (a common point does not join).
         if( .not. is_nothing_ref( rhs2_source_name ) ) &
              error stop "EXTENTS must use nothing as second layer"
         call PolygonExtentsLayer( rhs1_layer, lhs_layer, trim(rhs1_ctr_key) )
      case ('SNAP','SNAPPED')
         !> d1:poly SNAP nothing gx [gy]: every coordinate to the nearest multiple of the grid
         !> (ties upwards, as KLayout snapped); boxes that become empty are dropped
         if( .not. is_nothing_ref( rhs2_source_name ) ) &
              error stop "SNAP must use nothing as second layer"
         block
           integer(int64) :: gx, gy
           gx = nint( rvar(1)*used_precision, int64 ); gy = gx
           if( run_nargs >= 2 ) gy = nint( rvar(2)*used_precision, int64 )
           if( gx < 1 .or. gy < 1 ) call ctr_syntax_error( line_number-1, 'exec run: SNAP grid must be at least 1 dbu' )
           call SnapBoxLayer( rhs1_layer, lhs_layer, gx, gy, line_number-1 )
         end block
      case ('WORMHOLE')
         write(*,*) 'Found PRIMARY_OPERATOR = WORMHOLE'
         !> d1:met1 WORMHOLE f1:met1_marker 5 100
      case default
         if( topo_select_code( primary_operator ) > 0 ) then
            call CalculateTopologicalSelect( rhs1_layer, rhs2_layer, lhs_layer, topo_select_code( primary_operator ) )
         else if( index( primary_operator, 'DIM_' ) == 1 ) then
            call value_range( primary_operator, rvar, run_nargs, real(used_precision,real64), vr_lo, vr_hi )
            call DimFlat( rhs1_layer, rhs2_layer, lhs_layer, trim(primary_operator), vr_lo, line_number-1 )
         else if( is_value_op( primary_operator ) ) then
            call value_range( primary_operator, rvar, run_nargs, real(used_precision,real64), vr_lo, vr_hi )
            call PolyTopoFlat( rhs1_layer, rhs2_layer, lhs_layer, trim(primary_operator), line_number-1, vr_lo, vr_hi )
         else if( index( primary_operator, 'POLY_' ) == 1 ) then
            call PolyTopoFlat( rhs1_layer, rhs2_layer, lhs_layer, trim(primary_operator), line_number-1 )
         else
         write(*,*) 'UNKNOWN primary_operator: ', primary_operator, ' on line: ', line_number-1
         error stop "SYNTAX ERROR on TEXT based operator"
         end if
      end select
    end subroutine text_operator_flat

    !> A NAME B|nothing [args], e.g. `d1:poly GROW nothing 0.1`.
    subroutine run_text_operator()
      character(len=256) :: buf2
      primary_operator = trim(run_op)
      rhs2_source_name = trim(run_rhs2)
      rvar = 0.0_real64
      rvar(1:run_nargs) = run_args(1:run_nargs)
      if( ( primary_operator == 'GROW' .or. primary_operator == 'SHRINK' ) .and. run_nargs == 1 ) &
           rvar(2:4) = rvar(1)
      if( .not. associated( rhs1_layer ) ) error stop "RHS1 layer not associated"
      if( .not. associated( lhs_layer ) )  error stop "LHS  layer not associated"
      if( rhs2_source_name /= 'nothing' ) then
         pos = index( rhs2_source_name, ':' )
         !write(*,*) 'RESTG = ', trim(rhs2_source_name(1:pos-1))
         call hash_get( ht, trim(rhs2_source_name(1:pos-1)), rhs2_db_index, ins )
         if( .not. ins ) error stop "TEXT OPERATOR RHS2 DB INDEX not located"
         buf2 = adjustl(trim(rhs2_source_name(1+pos:)))
         pos  = index( buf2, ' ')
         rhs2_ctr_key = trim(design_dbs(rhs2_db_index)%designName)//':'//trim(buf2(1:pos-1))
         call hash_get( design_dbs( rhs2_db_index )%ht, trim(buf2(1:pos-1)), rhs2_layer_index, ins )
         if( .not. ins ) then
            ctr_errors = ctr_errors + 1
            write(*,*) 'ERROR: TEXT RHS2 ', rhs2_source_name, ' layer not found.', ' ', trim(buf2(1:pos-1))
            error stop "ERROR"
         end if
         if( rhs2_layer_index > size( design_dbs( rhs2_db_index )%layers ) ) then
            ctr_errors = ctr_errors + 1
            write(*,*) 'ERROR: RHS2 layer index ', rhs2_layer_index, ' was skipped at load (raise max_layers). Line: ', line_number-1
            error stop "ERROR: layer beyond max_layers"
         end if
         rhs2_layer => design_dbs( rhs2_db_index )%layers( rhs2_layer_index )
         if( compact_on ) call layer_thaw( rhs2_layer )
      else
         rhs2_db_index = 0; rhs2_layer_index = 0; rhs2_ctr_key = ''
         nullify( rhs2_layer )
      end if
      call RestoreIfSpilled( rhs1_layer )
      if( associated( rhs2_layer ) ) call RestoreIfSpilled( rhs2_layer )
      call ForgetSpill( design_dbs(lhs_db_index), lhs_layer )
      lhs_aliased = associated( lhs_layer, rhs1_layer )
      if( associated( rhs2_layer ) .and. .not. is_nothing_ref( rhs2_source_name ) ) &
           lhs_aliased = lhs_aliased .or. associated( lhs_layer, rhs2_layer )
      if( lhs_aliased ) then
         !> X = X OP ...: compute into a scratch layer, move it into X afterwards
         alias_real => lhs_layer
         call ClearLayer( alias_scratch )
         alias_scratch%fileName = alias_real%fileName
         lhs_layer => alias_scratch
      end if
      if( .not. op_keeps_lhs( primary_operator ) ) then
         call ResetResultLayer( lhs_layer )
         call drop_hier_out( lhs_db_index, lhs_layer_index )
      end if
      call StartMarkTime(primary_operator)
      banded_done = .false.
      aa_any = .false.
      if( associated( rhs1_layer ) ) aa_any = LayerIsAnyAngle( rhs1_layer )
      if( associated( rhs2_layer ) ) aa_any = aa_any .or. LayerIsAnyAngle( rhs2_layer )
      call text_operator_anyangle()
      call text_operator_hierarchical()
      call text_operator_banded()
      if( .not. banded_done ) then
         call drop_hier_out( lhs_db_index, lhs_layer_index )
         if( associated( rhs1_layer ) ) then
            call LayerExpand( rhs1_layer, build_tree = (primary_operator == 'SHRINK' .or. &
                 primary_operator == 'AND' .or. primary_operator == 'EXTENTS' .or. &
                 primary_operator == 'EXTENT_PER_OBJECT') )
         end if
         if( associated( rhs2_layer ) ) then
            call LayerExpand( rhs2_layer, build_tree = (primary_operator == 'NOT' .or. &
                 primary_operator == 'MINUS' .or. primary_operator == 'SUBTRACT') )
         end if
         if( associated( lhs_layer ) ) then
            call LayerDropCompact( lhs_layer )
            call touch_layers( lhs_layer, rhs1_layer, rhs2_layer )
         end if

         !> a box (rectilinear) layer has no snap-rounding slivers: ASSERT_THIN is exact there
         if( primary_operator == 'ASSERT_THIN' ) primary_operator = 'ASSERT_ZERO'
         call text_operator_flat()
      end if
      call StopMarkTime( primary_operator )
    end subroutine run_text_operator

    !> After every operator: abort_on_xor, aliased LHS, dirty marks, digest, garbage collection.
    subroutine finish_run()
      !> the same contract for ^ and XOR on every path (flat, banded, any-angle, hierarchical)
      if( abort_on_xor > 0 .and. ( trim(run_op) == '^' .or. trim(run_op) == 'XOR' ) ) then
         if( LayerBoxCount( lhs_layer ) > 0 .or. lhs_layer%n_traps > 0 ) then
            ctr_errors = ctr_errors + 1
            write(*,*) 'ERROR: Aborting RUN since abort_on_xor set > 0, and ', trim(run_op), &
                 ' layer has non-zero shapes.'
            error stop
         end if
      end if
      if( lhs_aliased ) then
         if( op_keeps_lhs( run_op ) ) then
            call ClearLayer( alias_scratch )      !> checks do not write their LHS
         else
            call LayerMoveInto( alias_real, alias_scratch )
         end if
         lhs_layer => alias_real
         lhs_aliased = .false.
      end if
      if( lhs_db_index > 0 .and. lhs_layer_index > 0 ) then
         !> this layer no longer equals its source file (hierarchical hook guard)
         block
           call MarkHierDirty( lhs_db_index, lhs_layer_index )
         end block
      end if
      if( associated( lhs_layer ) .and. .not. skip_finish_digest ) call PrintLayerDigest( lhs_layer, &
           trim(design_dbs(lhs_db_index)%designName)//':'// &
           trim(design_dbs(lhs_db_index)%layerNames(lhs_layer_index)), line_number-1 )
      if( dag_gc_on ) then
         call dag_gc_layer( design_dbs, rhs1_db_index, rhs1_layer_index, trim(rhs1_ctr_key), &
              line_number-1, dag_last_use, dag_whole_db, dag_has_flush, compact_on )
         call dag_gc_layer( design_dbs, rhs2_db_index, rhs2_layer_index, trim(rhs2_ctr_key), &
              line_number-1, dag_last_use, dag_whole_db, dag_has_flush, compact_on )
         call dag_gc_layer( design_dbs, lhs_db_index, lhs_layer_index, trim(lhs_ctr_key), &
              line_number-1, dag_last_use, dag_whole_db, dag_has_flush, compact_on )
      end if
    end subroutine finish_run

    !> exec modedesign <name> = <file.mag>
    subroutine exec_modedesign()
      rest = adjustl(rest(pos+1:))
      pos = index( rest, ' ' )
      write(*,*) 'KW = ', trim(rest(1:pos-1)) !> d1
      if( db_count > K_MAX_DBS ) call ctr_syntax_error( line_number-1, 'too many design dbs' )
      call hash_put( ht, trim(rest(1:pos-1)) , db_count, ins )
      if( .not. ins ) call ctr_syntax_error( line_number-1, 'db "'//trim(rest(1:pos-1))//'" is already declared' )
      pos = index( rest, ' ' )
      keyword = adjustl(rest(pos+2:))
      pos = index( keyword, ' ' )
      write(*,*) 'DB handle = ', trim(keyword(1:pos)) !> file
      design_dbs(db_count)%fileName = trim(keyword(1:pos))
      call parseMagicLayoutFile(design_dbs(db_count), MAX_LAYERS)
      design_dbs(db_count)%design_direction = DESIGN_DIRECTION_INPUT
      db_count = db_count + 1
    end subroutine exec_modedesign

    !> exec <command> ...
    subroutine run_exec_statement()
      !print *, "Execution command:", rest
      !lhs_layer = EvaluateExpression( rest, ht, design_dbs, parse_status )
      rest = adjustl( rest ) !> remove leading whitespace
      pos = index( rest, ' ' )
      if( pos == 0 ) pos = len_trim(rest) + 1
      rest = lower_f( rest(1:pos-1) ) // rest(pos:)    !> exec RUN == exec run
      !> RUN section immediate mode for now, but we can create a graph
      !> the assumption is that this microcode is generated by a compiler
      if( trim(rest(1:pos-1)) == 'run' ) then
         if( index( adjustl(rest(pos+1:)), 'PROPERTY:' ) == 1 ) then
            call RunFASCLStatement( trim(adjustl(rest(pos+1:))), ht, design_dbs, line_number-1 )
            return
         end if
      end if
      select case( trim(rest(1:pos-1)) )
      case( 'oasout', 'propdump', 'propinfo', 'netinfo', 'defcheck', 'tech', 'netxcheck', 'tsvsim' )
         call exec_property_command()
      case( 'hierbool' )
         call exec_hierbool()
      case( 'hierextent' )
         call exec_hierextent()
      case( 'hierinfo' )
         call exec_hierinfo()
      case( 'hiertopo' )
         call exec_hiertopo()
      case( 'hierplan' )
         call exec_hierplan()
      case( 'shapes', 'widthcheck', 'spacecheck', 'sepcheck', 'xsect' )
         units_fixed = .true.
         call RunPicCommand( trim(rest(1:pos-1)), trim(adjustl(rest(pos+1:))), ht, design_dbs, &
              line_number-1, real(used_precision, real64) )
      case( 'isoout' )
         call exec_isoout()
      case( 'density' )
         call exec_density()
      case( 'measure' )
         call exec_measure()
      case( 'antenna' )
         !> exec antenna <db> [layer=gds ...] [key=value ...]: sky130 antenna check, plasma
         !> charging damage solver and repair (antenna_pid.f90)
         call AntennaRef( trim(adjustl(rest(pos+1:))), line_number, design_dbs, ht )
      case( 'drc' )
         !> exec drc <db> [key=value ...]: sky130 periphery BEOL DRC, KLayout sky130A_mr.drc
         !> semantics (drc_sky130.f90, db/drc_engine.cpp)
         call DrcRef( trim(adjustl(rest(pos+1:))), line_number, design_dbs, ht )
      case( 'metalfill' )
         !> exec metalfill <db> [key=value ...]: SKY130 dummy metal fill (db/metal_fill.cpp)
         call MetalFillRef( trim(adjustl(rest(pos+1:))), line_number, design_dbs, ht )
      case( 'ebeampec' )
         !> exec ebeampec <db:layer> [key=value ...]: e-beam proximity-effect correction,
         !> one dose per box (ebeam_pec.f90 -> src/ebeampec/ebeampec.py, CPU or ssh GPU host)
         call EbeamPecRef( trim(adjustl(rest(pos+1:))), line_number, design_dbs, ht )
      case( 'waferwarp' )
         !> exec waferwarp <db:tsv_layer> [key=value ...]: wafer bow from the TSV density of
         !> the layer through a NASTRAN MODERN subprocess (wafer_warp.f90)
         call WaferWarpRef( trim(adjustl(rest(pos+1:))), line_number, design_dbs, ht )
      case( 'count' )
         call exec_count()
      case( 'area' )
         call exec_area()
      case( 'bbox' )
         call exec_bbox()
      case( 'init' )
         call exec_init()
      case( 'run' )
         units_fixed = .true.                    !> its distances are in the unit of the run
         skip_finish_digest = .false.
         call resolve_run_operands()
         if( len_trim(run_op) == 1 .and. index( '+@*%^~!', run_op(1:1) ) > 0 ) then
            call run_symbol_operator()
            call finish_run()
         else
            block
              logical :: batch_handled
              call try_fused_topo_select_batch( batch_handled )
              if( .not. batch_handled ) then
                 call run_text_operator()
                 call finish_run()
              end if
            end block
         end if
      case( 'modedesign' )
         call exec_modedesign()
      case default
         call ctr_syntax_error( line_number-1, 'unknown exec command "'//trim(rest(1:pos-1))//'"' )
      end select
    end subroutine run_exec_statement

    !> Lookahead multi-selector batching: fuse consecutive box-level DE-9IM / *_EDGE selectors
    !> sharing the same Manhattan (RHS1, RHS2) pair into one parallel C++ grid pass (ldb_box_select_batch),
    !> and avoid materializing dead LHS output boxes in RAM.
    subroutine try_fused_topo_select_batch( handled )
      use iso_c_binding, only: c_int, c_int64_t, c_ptr, c_null_ptr, c_loc, c_associated
      use RTreeBuilderGPU, only: gpu_offload_enabled
      logical, intent(out) :: handled
      interface
         function ldb_box_select_batch_c(a, na, b, nb, n_ops, ops, keep_f, want_dig, &
              res_out, cnt_out, area_out, hsum_out, hxor_out) bind(C, name="ldb_box_select_batch")
           import :: c_int, c_int64_t, c_ptr
           integer(c_int) :: ldb_box_select_batch_c
           type(c_ptr), value :: a, b
           integer(c_int64_t), value :: na, nb
           integer(c_int), value :: n_ops, want_dig
           integer(c_int), intent(in) :: ops(*), keep_f(*)
           type(c_ptr), intent(out) :: res_out(*)
           integer(c_int64_t), intent(out) :: cnt_out(*), area_out(*), hsum_out(*), hxor_out(*)
         end function ldb_box_select_batch_c
         function ldb_hier_result_next_chunk_c(res, xyxy, max_boxes) bind(C, name="ldb_hier_result_next_chunk")
           import :: c_int64_t, c_ptr
           integer(c_int64_t) :: ldb_hier_result_next_chunk_c
           type(c_ptr), value :: res, xyxy
           integer(c_int64_t), value :: max_boxes
         end function ldb_hier_result_next_chunk_c
         function ldb_hier_result_fill_c(res, xyxy, cap) bind(C, name="ldb_hier_result_fill")
           import :: c_int, c_int64_t, c_ptr
           integer(c_int) :: ldb_hier_result_fill_c
           type(c_ptr), value :: res, xyxy
           integer(c_int64_t), value :: cap
         end function ldb_hier_result_fill_c
         subroutine ldb_hier_result_free_c(res) bind(C, name="ldb_hier_result_free")
           import :: c_ptr
           type(c_ptr), value :: res
         end subroutine ldb_hier_result_free_c
      end interface
      integer, parameter :: K_MAX_BATCH = 64
      integer(int64), parameter :: K_STREAM_CHUNK = 16777216_int64
      integer(int64) :: op0, opk, na_est, nb_est, chunk_sz, n_k
      integer(c_int) :: c_ops(K_MAX_BATCH), c_keep(K_MAX_BATCH), c_want_dig, rc_b
      integer :: b_lhs_db(K_MAX_BATCH), b_lhs_l(K_MAX_BATCH), b_line(K_MAX_BATCH)
      character(len=256) :: b_lhs_key(K_MAX_BATCH), b_opname(K_MAX_BATCH)
      type(c_ptr) :: b_res(K_MAX_BATCH), pa, pb, dst
      integer(c_int64_t) :: b_cnt(K_MAX_BATCH), b_area(K_MAX_BATCH), b_hsum(K_MAX_BATCH), b_hxor(K_MAX_BATCH), got
      integer :: nb_ops, k, p, p2, db2, l2, pk_db_l, pk_l_l, pk_db_r1, pk_l_r1, pk_db_r2, pk_l_r2
      integer :: pk_ios, pk_nargs, j
      logical :: pk_too_long, pk_found, keep0, keepk, any_alias
      character(len=4096) :: pk_raw, pk_line, pk_rest, pk_norm
      character(len=64) :: pk_kw, pk_sub, pk_op
      character(len=256) :: pk_rhs2, buf2, pk_lhs_tok, pk_rhs1_tok, pk_lhs_nm
      character(len=32) :: ev_b
      integer :: ev_l, ev_st
      type(Layer), pointer :: Ldst

      handled = .false.
      call get_environment_variable( 'MAGPARSER_FUSED_BATCH', ev_b, ev_l, ev_st )
      if( ev_st == 0 .and. ev_l > 0 .and. ev_b(1:1) == '0' ) return
      op0 = topo_select_code( trim(run_op) )
      if( op0 <= 0_int64 ) return
      if( AnyAngleForce() ) return
      if( .not. associated(rhs1_layer) .or. .not. associated(lhs_layer) ) return
      if( LayerIsAnyAngle( rhs1_layer ) ) return
      if( trim(run_rhs2) == 'nothing' ) return

      ! Resolve RHS2 of the current line without mutating parser state if we bail out
      p = index( trim(run_rhs2), ':' )
      if( p <= 1 ) return
      call hash_get( ht, trim(run_rhs2(1:p-1)), db2, pk_found )
      if( .not. pk_found ) return
      buf2 = adjustl(trim(run_rhs2(p+1:)))
      p2 = index( buf2, ' ' )
      if( p2 == 0 ) p2 = len_trim(buf2) + 1
      call hash_get( design_dbs(db2)%ht, trim(buf2(1:p2-1)), l2, pk_found )
      if( .not. pk_found ) return
      if( l2 > size( design_dbs(db2)%layers ) ) return
      if( LayerIsAnyAngle( design_dbs(db2)%layers(l2) ) ) return

      ! Do not batch aliased `X = X OP Y` or `Y = X OP Y`
      if( (lhs_db_index == rhs1_db_index .and. lhs_layer_index == rhs1_layer_index) .or. &
          (lhs_db_index == db2 .and. lhs_layer_index == l2) ) return

      na_est = LayerBoxCount( rhs1_layer )
      nb_est = LayerBoxCount( design_dbs(db2)%layers(l2) )
      if( na_est + nb_est < 50000_int64 ) return
      if( gpu_offload_enabled( na_est ) ) return

      rhs2_db_index = db2
      rhs2_layer_index = l2
      rhs2_ctr_key = trim(design_dbs(db2)%designName)//':'//trim(buf2(1:p2-1))
      rhs2_layer => design_dbs(db2)%layers(l2)
      if( compact_on ) call layer_thaw( rhs2_layer )

      keep0 = ( .not. dag_gc_on ) .or. ( dag_next_use( design_dbs(lhs_db_index), lhs_layer_index, line_number ) < huge(1) )

      nb_ops = 1
      c_ops(1)    = int( op0, c_int )
      c_keep(1)   = merge( 1_c_int, 0_c_int, keep0 )
      b_lhs_db(1) = lhs_db_index
      b_lhs_l(1)  = lhs_layer_index
      b_line(1)   = line_number - 1
      b_lhs_key(1)= lhs_ctr_key
      b_opname(1) = trim(run_op)

      ! Peek ahead for consecutive box-level selectors on the exact same (rhs1, rhs2)
      peek_loop: do while( nb_ops < K_MAX_BATCH )
         call read_ctr_line( unit, pk_raw, pk_ios, pk_too_long )
         if( pk_ios < 0 ) exit peek_loop
         if( pk_ios > 0 .or. pk_too_long ) then
            backspace( unit )
            exit peek_loop
         end if
         call detab_line( pk_raw )
         pk_line = adjustl( pk_raw )
         if( len_trim(pk_line) == 0 .or. pk_line(1:1) == '#' ) then
            backspace( unit )
            exit peek_loop
         end if
         p = index( pk_line, ' ' )
         if( p == 0 ) then
            backspace( unit ); exit peek_loop
         end if
         pk_kw = lower_f( pk_line(1:p-1) )
         if( trim(pk_kw) /= 'exec' ) then
            backspace( unit ); exit peek_loop
         end if
         pk_rest = adjustl( pk_line(p+1:) )
         p = index( pk_rest, ' ' )
         if( p == 0 ) then
            backspace( unit ); exit peek_loop
         end if
         pk_sub = lower_f( pk_rest(1:p-1) )
         if( trim(pk_sub) /= 'run' ) then
            backspace( unit ); exit peek_loop
         end if
         pk_rest = adjustl( pk_rest(p+1:) )
         if( index( pk_rest, 'PROPERTY:' ) == 1 ) then
            backspace( unit ); exit peek_loop
         end if
         ! Quick check: line must have '=' and 4 tokens `LHS = RHS1 OP RHS2` (no extra numeric args)
         if( index( pk_rest, '=' ) <= 1 ) then
            backspace( unit ); exit peek_loop
         end if
         call NormalizeRunLine( pk_rest, line_number, pk_norm, pk_op, pk_rhs2, pk_nargs, run_args )
         opk = topo_select_code( trim(pk_op) )
         if( opk <= 0_int64 .or. pk_nargs /= 0 .or. trim(pk_rhs2) == 'nothing' ) then
            backspace( unit ); exit peek_loop
         end if
         ! Parse LHS and RHS1 from pk_norm ("<lhs> = <rhs1> <op> <rhs2>")
         p = index( pk_norm, ' ' )
         pk_lhs_tok = pk_norm(1:p-1)
         pk_rest = adjustl( pk_norm(p+1:) )   ! "= <rhs1> ..."
         p = index( pk_rest, ' ' )
         pk_rest = adjustl( pk_rest(p+1:) )   ! "<rhs1> <op> <rhs2>"
         p = index( pk_rest, ' ' )
         pk_rhs1_tok = pk_rest(1:p-1)

         ! Check RHS1 == (rhs1_db_index, rhs1_layer_index)
         p = index( trim(pk_rhs1_tok), ':' )
         if( p <= 1 ) then; backspace( unit ); exit peek_loop; end if
         call hash_get( ht, trim(pk_rhs1_tok(1:p-1)), pk_db_r1, pk_found )
         if( .not. pk_found .or. pk_db_r1 /= rhs1_db_index ) then; backspace( unit ); exit peek_loop; end if
         call hash_get( design_dbs(pk_db_r1)%ht, trim(pk_rhs1_tok(p+1:)), pk_l_r1, pk_found )
         if( .not. pk_found .or. pk_l_r1 /= rhs1_layer_index ) then; backspace( unit ); exit peek_loop; end if

         ! Check RHS2 == (rhs2_db_index, rhs2_layer_index)
         p = index( trim(pk_rhs2), ':' )
         if( p <= 1 ) then; backspace( unit ); exit peek_loop; end if
         call hash_get( ht, trim(pk_rhs2(1:p-1)), pk_db_r2, pk_found )
         if( .not. pk_found .or. pk_db_r2 /= rhs2_db_index ) then; backspace( unit ); exit peek_loop; end if
         call hash_get( design_dbs(pk_db_r2)%ht, trim(pk_rhs2(p+1:)), pk_l_r2, pk_found )
         if( .not. pk_found .or. pk_l_r2 /= rhs2_layer_index ) then; backspace( unit ); exit peek_loop; end if

         ! Resolve or create LHS layer slot
         p = index( trim(pk_lhs_tok), ':' )
         if( p <= 1 ) then; backspace( unit ); exit peek_loop; end if
         call hash_get( ht, trim(pk_lhs_tok(1:p-1)), pk_db_l, pk_found )
         if( .not. pk_found ) then; backspace( unit ); exit peek_loop; end if
         pk_lhs_nm = trim(pk_lhs_tok(p+1:))
         pk_l_l = -1
         call hash_get( design_dbs(pk_db_l)%ht, trim(pk_lhs_nm), pk_l_l, pk_found )
         if( pk_found ) then
            ! Reject if LHS aliases RHS1, RHS2, or any earlier LHS in this batch
            any_alias = (pk_db_l == rhs1_db_index .and. pk_l_l == rhs1_layer_index) .or. &
                        (pk_db_l == rhs2_db_index .and. pk_l_l == rhs2_layer_index)
            do j = 1, nb_ops
               if( b_lhs_db(j) == pk_db_l .and. b_lhs_l(j) == pk_l_l ) any_alias = .true.
            end do
            if( any_alias ) then; backspace( unit ); exit peek_loop; end if
         else
            pk_l_l = hash_nitems( design_dbs(pk_db_l)%ht ) + 1
            call hash_put( design_dbs(pk_db_l)%ht, trim(pk_lhs_nm), pk_l_l, pk_found )
            call ensure_layer_capacity( design_dbs(pk_db_l), pk_l_l )
            design_dbs(pk_db_l)%layerNames(pk_l_l) = trim(adjustl(TEMPORARY_LAYER_PREFIX))//trim(adjustl(pk_lhs_nm))
            filename_work = path_join( TEMPORARY_FOLDER, trim(design_dbs(pk_db_l)%designName)//'_'// &
                 trim(design_dbs(pk_db_l)%layerNames(pk_l_l)) )
            if( design_dbs(pk_db_l)%design_direction == DESIGN_DIRECTION_MEMORY ) &
                 filename_work = trim(filename_work)//trim(spill_suffix)
            design_dbs(pk_db_l)%layers(pk_l_l)%fileName = filename_work(1:len_trim(filename_work))
         end if

         ! Consume this line into the batch!
         line_number = line_number + 1
         nb_ops = nb_ops + 1
         keepk = ( .not. dag_gc_on ) .or. ( dag_next_use( design_dbs(pk_db_l), pk_l_l, line_number ) < huge(1) )
         c_ops(nb_ops)     = int( opk, c_int )
         c_keep(nb_ops)    = merge( 1_c_int, 0_c_int, keepk )
         b_lhs_db(nb_ops)  = pk_db_l
         b_lhs_l(nb_ops)   = pk_l_l
         b_line(nb_ops)    = line_number - 1
         b_lhs_key(nb_ops) = trim(design_dbs(pk_db_l)%designName)//':'//trim(pk_lhs_nm)
         b_opname(nb_ops)  = trim(pk_op)
      end do peek_loop

      ! Prepare RHS1 and RHS2 once (expand without building R-trees, heal once, release any R-tree)
      rhs1_layer => design_dbs(rhs1_db_index)%layers(rhs1_layer_index)
      rhs2_layer => design_dbs(rhs2_db_index)%layers(rhs2_layer_index)
      call RestoreIfSpilled( rhs1_layer )
      call RestoreIfSpilled( rhs2_layer )
      if( rhs1_layer%is_compact ) call LayerExpand( rhs1_layer, build_tree=.false. )
      if( rhs2_layer%is_compact ) call LayerExpand( rhs2_layer, build_tree=.false. )
      call EnsureLayerHealed( rhs1_layer )
      call EnsureLayerHealed( rhs2_layer )
      call release_tree_only( rhs1_layer )
      call release_tree_only( rhs2_layer )

      pa = c_null_ptr; pb = c_null_ptr
      if( rhs1_layer%n_used > 0 ) pa = c_loc( rhs1_layer%layer_boxes(1) )
      if( rhs2_layer%n_used > 0 ) pb = c_loc( rhs2_layer%layer_boxes(1) )
      c_want_dig = merge( 1_c_int, 0_c_int, LayerDigestEnabled() )
      b_res = c_null_ptr
      b_cnt = 0_c_int64_t; b_area = 0_c_int64_t; b_hsum = 0_c_int64_t; b_hxor = 0_c_int64_t

      call StartMarkTime( trim(b_opname(1)) )
      rc_b = ldb_box_select_batch_c( pa, int(rhs1_layer%n_used, c_int64_t), &
           pb, int(rhs2_layer%n_used, c_int64_t), int(nb_ops, c_int), &
           c_ops, c_keep, c_want_dig, b_res, b_cnt, b_area, b_hsum, b_hxor )
      call StopMarkTime( trim(b_opname(1)) )

      if( rc_b /= 0_c_int ) then
         if( nb_ops > 1 ) error stop "ldb_box_select_batch failed"
         return
      end if

      if( nb_ops > 1 ) then
         write(*,'(A,I0,A,A,A,A,A,I0,A,I0)') 'INFO: fused box_select_batch ops=', nb_ops, &
              ' A=', trim(rhs1_ctr_key), ' B=', trim(rhs2_ctr_key), &
              ' |A|=', rhs1_layer%n_used, ' |B|=', rhs2_layer%n_used
      end if

      do k = 1, nb_ops
         Ldst => design_dbs(b_lhs_db(k))%layers(b_lhs_l(k))
         call ForgetSpill( design_dbs(b_lhs_db(k)), Ldst )
         call drop_hier_out( b_lhs_db(k), b_lhs_l(k) )
         call ClearLayer( Ldst )
         n_k = int( b_cnt(k), int64 )
         if( c_keep(k) /= 0_c_int .and. c_associated( b_res(k) ) ) then
            if( n_k > 0 .and. compact_on .and. n_k >= 2000000_int64 ) then
               chunk_sz = min( n_k, K_STREAM_CHUNK )
               call LayerReserve( Ldst, chunk_sz )
               dst = c_loc( Ldst%layer_boxes(1) )
               do
                  got = ldb_hier_result_next_chunk_c( b_res(k), dst, int(chunk_sz, c_int64_t) )
                  if( got <= 0_c_int64_t ) exit
                  Ldst%n_used = int( got, int64 )
                  call LayerAppendPart( Ldst )
               end do
               call LayerFinishParts( Ldst )
               if( Ldst%is_compact ) Ldst%compact_state = LAYER_STATE_HEAL
            else if( n_k > 0 ) then
               call LayerReserve( Ldst, n_k )
               rc_b = ldb_hier_result_fill_c( b_res(k), c_loc( Ldst%layer_boxes(1) ), int(n_k, c_int64_t) )
               Ldst%n_used = n_k
               Ldst%is_compact = .false.
               Ldst%layerState = LAYER_STATE_HEAL
            else
               call LayerMark( Ldst, LAYER_STATE_HEAL )
            end if
            call ldb_hier_result_free_c( b_res(k) )
            call touch_layers( Ldst, rhs1_layer, rhs2_layer )
         else
            if( c_associated( b_res(k) ) ) call ldb_hier_result_free_c( b_res(k) )
            call LayerMark( Ldst, LAYER_STATE_HEAL )
         end if
         call MarkHierDirty( b_lhs_db(k), b_lhs_l(k) )
         if( LayerDigestEnabled() ) then
            if( c_keep(k) /= 0_c_int .and. c_want_dig == 0_c_int ) then
               call PrintLayerDigest( Ldst, trim(design_dbs(b_lhs_db(k))%designName)//':'// &
                    trim(design_dbs(b_lhs_db(k))%layerNames(b_lhs_l(k))), b_line(k) )
            else
               call PrintLayerDigestValues( trim(design_dbs(b_lhs_db(k))%designName)//':'// &
                    trim(design_dbs(b_lhs_db(k))%layerNames(b_lhs_l(k))), b_line(k), &
                    int(b_cnt(k),int64), int(b_area(k),int64), int(b_hsum(k),int64), int(b_hxor(k),int64) )
            end if
         end if
         if( dag_gc_on ) then
            call dag_gc_layer( design_dbs, rhs1_db_index, rhs1_layer_index, trim(rhs1_ctr_key), &
                 b_line(k), dag_last_use, dag_whole_db, dag_has_flush, compact_on )
            call dag_gc_layer( design_dbs, rhs2_db_index, rhs2_layer_index, trim(rhs2_ctr_key), &
                 b_line(k), dag_last_use, dag_whole_db, dag_has_flush, compact_on )
            call dag_gc_layer( design_dbs, b_lhs_db(k), b_lhs_l(k), trim(b_lhs_key(k)), &
                 b_line(k), dag_last_use, dag_whole_db, dag_has_flush, compact_on )
         end if
      end do
      handled = .true.
    end subroutine try_fused_topo_select_batch

    !> Write the output designs (and spilled memory designs) to disk, one layer at a time.
    subroutine run_flush_statement()
      call StartMarkTime("dbFlush")
      do i=1,size(design_dbs)
         !> No up-front expansion of every layer of the db: the writers (writeSingleLayer,
         !> writeOASISDesign) expand one layer at a time and free it once written, so the
         !> flush peak is one layer, not all output layers at once (1e9 boxes on MW4x4).
         if( design_dbs(i)%design_direction == DESIGN_DIRECTION_OUTPUT ) then
            call writeMagicLayoutFile( design_dbs(i) )
         end if
         if( temporary_layers == K_TEMPORARY_LAYER_DISK .and. design_dbs(i)%design_direction == DESIGN_DIRECTION_MEMORY ) then
            !> we have to flush memory layers to disk as well
            call writeMagicLayoutFile( design_dbs(i) )
         end if
      end do
      call StopMarkTime("dbFlush")
    end subroutine run_flush_statement

    !> delete <db> | <db:layer>
    subroutine run_delete_statement()
      call StartMarkTime("delete")
      rest = adjustl( rest ) !> remove leading whitespace
      pos = index( rest, ' ' )
      if( pos == 0 ) pos = len_trim(rest) + 1
      block
        character(len=:), allocatable :: del_tok
        integer :: colon_pos
        del_tok = trim(rest(1:pos-1))
        colon_pos = index( del_tok, ':' )
        if( colon_pos > 1 .and. colon_pos < len_trim(del_tok) ) then
           !> per-layer delete: delete db:layer
           call hash_get( ht, del_tok(1:colon_pos-1), lhs_db_index, ins )
           if( .not. ins ) then
              ctr_errors = ctr_errors + 1
              write(*,*) 'ERROR: DELETE db-index not found: ', line_number-1
              error stop "ERROR: DELETE db-index not found."
           end if
           call hash_get( design_dbs(lhs_db_index)%ht, del_tok(colon_pos+1:), lhs_layer_index, ins )
           if( ins .and. lhs_layer_index >= 1 .and. lhs_layer_index <= size(design_dbs(lhs_db_index)%layers) ) then
              call ClearLayer( design_dbs(lhs_db_index)%layers(lhs_layer_index) )
              call MarkHierDirty( lhs_db_index, lhs_layer_index )
              call drop_hier_out( lhs_db_index, lhs_layer_index )
           else
              write(*,*) 'INFO: DELETE layer not found: ', del_tok, ' line: ', line_number-1
           end if
        else
           call hash_get( ht, del_tok, lhs_db_index, ins )
           if( .not. ins ) then
              ctr_errors = ctr_errors + 1
              write(*,*) 'ERROR: DELETE db-index not found: ', line_number-1
              error stop "ERROR: DELETE db-index not found."
           end if
           call DeleteDesign( design_dbs( lhs_db_index ) )
           call drop_hier_out( lhs_db_index, 0 )
           !> any use of this db after this point in the file is an ERROR
           call hash_remove( ht, del_tok, ins )
           if( .not. ins ) then
              write(*,*) 'INFO: DELETE db-index not removed: ', line_number-1
           end if
        end if
      end block
      call StopMarkTime("delete")
    end subroutine run_delete_statement

  end subroutine ParseControlFile

  !> Mark the layers used by the current op as most recently used (LRU clock).
  !> "db:layer" -> layer pointer; null when the layer is `nothing`.
  subroutine ResolveLayerSpec( spec, ht, dbs, L, status, msg )
    character(len=*), intent(in) :: spec
    type(hash_type), intent(in) :: ht
    type(Design), intent(inout), target :: dbs(:)
    type(Layer), pointer, intent(out) :: L
    integer, intent(out) :: status
    character(len=:), allocatable, intent(out) :: msg
    integer :: p, idb, il
    logical :: found
    L => null()
    status = 0
    msg = ''
    if( trim(spec) == 'nothing' ) return
    p = index( spec, ':' )
    if( p == 0 ) then
       status = 1; msg = 'expected db:layer, got "'//trim(spec)//'"'; return
    end if
    if( trim(spec(p+1:)) == 'nothing' ) return
    call hash_get( ht, spec(1:p-1), idb, found )
    if( .not. found ) then
       status = 1; msg = 'unknown db "'//spec(1:p-1)//'"'; return
    end if
    call hash_get( dbs(idb)%ht, trim(spec(p+1:)), il, found )
    if( .not. found ) then
       status = 1; msg = 'layer "'//trim(spec(p+1:))//'" not found in db '//spec(1:p-1); return
    end if
    if( il > size( dbs(idb)%layers ) ) then
       status = 1; msg = 'layer '//trim(spec)//' was skipped at load (raise max_layers)'; return
    end if
    L => dbs(idb)%layers(il)
    call RestoreIfSpilled( L )      !> flushed to disk: read it back, it is not empty
  end subroutine ResolveLayerSpec

  !> db:layer of an existing db; the layer is created (empty) when the db has no such layer
  subroutine ResolveOrCreateLayer( spec, ht, dbs, L, status, msg )
    character(len=*), intent(in) :: spec
    type(hash_type), intent(in) :: ht
    type(Design), intent(inout), target :: dbs(:)
    type(Layer), pointer, intent(out) :: L
    integer, intent(out) :: status
    character(len=:), allocatable, intent(out) :: msg
    integer :: p, idb, il
    logical :: found, ins
    L => null(); status = 0; msg = ''
    p = index( spec, ':' )
    if( p == 0 ) then
       status = 1; msg = 'expected db:layer, got "'//trim(spec)//'"'; return
    end if
    call hash_get( ht, spec(1:p-1), idb, found )
    if( .not. found ) then
       status = 1; msg = 'unknown db "'//spec(1:p-1)//'"'; return
    end if
    call hash_get( dbs(idb)%ht, trim(spec(p+1:)), il, found )
    if( .not. found ) then
       il = hash_nitems( dbs(idb)%ht ) + 1
       call hash_put( dbs(idb)%ht, trim(spec(p+1:)), il, ins )
       call ensure_layer_capacity( dbs(idb), il )
       dbs(idb)%layerNames(il) = 'MTL_'//trim(spec(p+1:))
       if( .not. allocated( dbs(idb)%layers(il)%fileName ) ) &
            allocate( dbs(idb)%layers(il)%fileName, source = trim(dbs(idb)%designName)//'_MTL_'//trim(spec(p+1:)) )
    end if
    L => dbs(idb)%layers(il)
    call MarkHierDirty( idb, il )   !> resolved to be written
    call drop_hier_out( idb, il )   !> `exec oasout` must not write the cells of the earlier result
  end subroutine ResolveOrCreateLayer

  !> exec shapes L <geometry> | widthcheck A limit [M] | spacecheck A limit [M] |
  !> sepcheck A B limit [M] | xsect A x0 y0 x1 y1 [csv=FILE]   (lengths in um)
  subroutine RunPicCommand( cmd, args, ht, dbs, lineno, prec )
    character(len=*), intent(in) :: cmd, args
    type(hash_type), intent(in) :: ht
    type(Design), intent(inout), target :: dbs(:)
    integer, intent(in) :: lineno
    real(real64), intent(in) :: prec
    type(Layer), pointer :: A, B, M
    character(len=:), allocatable :: msg
    character(len=1024) :: t(8), csv
    integer :: status, nt, ios, k, kind
    integer(int64) :: nviol, nint_out
    real(real64) :: lim, dmin, c(4)
    A => null(); B => null(); M => null()
    t = ''
    nt = 0
    block
      character(len=:), allocatable :: r
      integer :: q
      r = trim(adjustl(args))
      do while( len_trim(r) > 0 .and. nt < 8 .and. cmd /= 'shapes' )
         q = index(r, ' ')
         if( q == 0 ) q = len_trim(r) + 1
         nt = nt + 1
         t(nt) = r(1:q-1)
         r = trim(adjustl(r(q:)))
      end do
      if( cmd == 'shapes' ) then
         q = index(r, ' ')
         if( q == 0 ) then
            ctr_errors = ctr_errors + 1
            write(*,'(A,I0)') 'ERROR: exec shapes needs: L geometry, line ', lineno
            error stop 'exec shapes syntax'
         end if
         call ResolveOrCreateLayer( r(1:q-1), ht, dbs, A, status, msg )
         if( status /= 0 ) then
            ctr_errors = ctr_errors + 1
            write(*,'(A,A,A,I0)') 'ERROR: exec shapes: ', msg, ' line ', lineno
            error stop 'exec shapes'
         end if
         call PicShapesToLayer( A, r(q+1:), prec, status )
         if( status /= 0 ) then
            ctr_errors = ctr_errors + 1
            write(*,'(A,I0)') 'ERROR: exec shapes: bad geometry, line ', lineno
            error stop 'exec shapes geometry'
         end if
         return
      end if
    end block
    select case (cmd)
    case ('widthcheck', 'spacecheck', 'sepcheck')
       kind = 0
       if( cmd == 'spacecheck' ) kind = 1
       if( cmd == 'sepcheck' ) kind = 2
       k = merge( 3, 2, kind == 2 )
       !> create the marker layer first: it may reallocate the layer array under A and B
       if( len_trim(t(k+1)) > 0 ) then
          call ResolveOrCreateLayer( t(k+1), ht, dbs, M, status, msg )
          if( status /= 0 ) error stop 'exec check: marker layer'
       end if
       call ResolveLayerSpec( t(1), ht, dbs, A, status, msg )
       if( status == 0 .and. kind == 2 ) then
          call ResolveLayerSpec( t(2), ht, dbs, B, status, msg )
       end if
       if( status /= 0 .or. .not. associated(A) ) then
          ctr_errors = ctr_errors + 1
          write(*,'(A,A,A,A,A,I0)') 'ERROR: exec ', cmd, ': ', msg, ' line ', lineno
          error stop 'exec check'
       end if
       read(t(k), *, iostat=ios) lim
       if( ios /= 0 ) error stop 'exec check: limit (um) expected'
       if( associated(M) ) then
          if( associated(B) ) then
             call PicCheckLayers( kind, A, B, lim * prec, M, cmd//' '//trim(t(1))//' '//trim(t(2)), nviol, dmin, status )
          else
             call PicCheckLayers( kind, A, limit=lim * prec, M=M, label=cmd//' '//trim(t(1)), nviol=nviol, &
                  dmin=dmin, status=status )
          end if
       else
          if( associated(B) ) then
             call PicCheckLayers( kind, A, B, lim * prec, label=cmd//' '//trim(t(1))//' '//trim(t(2)), &
                  nviol=nviol, dmin=dmin, status=status )
          else
             call PicCheckLayers( kind, A, limit=lim * prec, label=cmd//' '//trim(t(1)), nviol=nviol, &
                  dmin=dmin, status=status )
          end if
       end if
       if( status /= 0 ) write(*,'(A,A,A,I0)') 'ERROR: exec ', cmd, ' failed, line ', lineno
    case ('xsect')
       call ResolveLayerSpec( t(1), ht, dbs, A, status, msg )
       if( status /= 0 .or. .not. associated(A) ) then
          ctr_errors = ctr_errors + 1
          write(*,'(A,A,A,I0)') 'ERROR: exec xsect: ', msg, ' line ', lineno
          error stop 'exec xsect'
       end if
       do k = 1, 4
          read(t(k+1), *, iostat=ios) c(k)
          if( ios /= 0 ) error stop 'exec xsect L x0 y0 x1 y1 [csv=FILE] (um)'
       end do
       csv = ''
       if( len_trim(t(6)) > 4 ) then
          if( t(6)(1:4) == 'csv=' ) csv = t(6)(5:)
       end if
       call PicXsectLayer( A, c(1) * prec, c(2) * prec, c(3) * prec, c(4) * prec, prec, trim(t(1)), &
            trim(csv), nint_out, status )
       if( status /= 0 ) write(*,'(A,I0)') 'ERROR: exec xsect failed, line ', lineno
    end select
  end subroutine RunPicCommand

  subroutine RunFASCLStatement( text, ht, dbs, line_no )
    character(len=*), intent(in) :: text
    type(hash_type), intent(in) :: ht
    type(Design), intent(inout), target :: dbs(:)
    integer, intent(in) :: line_no
    type(PropString), allocatable :: names(:)
    character(len=:), allocatable :: opA, lam, opB, msg
    type(Layer), pointer :: A, B
    integer :: status
    call StartMarkTime("FASCL")
    write(*,'(A,A)') 'FASCL statement: ', trim(text)
    call FASCLParseStatement( text, names, opA, lam, opB, status, msg )
    if( status == 0 ) call ResolveLayerSpec( opA, ht, dbs, A, status, msg )
    if( status == 0 ) then
       if( .not. associated(A) ) then
          status = 1; msg = 'FASCL: the first operand must be a layer, not nothing'
       end if
    end if
    if( status == 0 ) call ResolveLayerSpec( opB, ht, dbs, B, status, msg )
    if( status == 0 .and. ( index( lam, 'NET_ID' ) > 0 .or. index( lam, 'NET_NAME' ) > 0 ) ) &
         call EnsureNetsFresh( A, ht, dbs, status, msg )
    if( status == 0 ) call FASCLExecute( names, A, opA, B, lam, status, msg )
    if( status /= 0 ) then
       ctr_errors = ctr_errors + 1
       write(*,'(A,I0,A,A)') 'ERROR: line ', line_no, ': ', msg
       error stop "FASCL statement failed"
    end if
    call StopMarkTime("FASCL")
  end subroutine RunFASCLStatement

  !> CONNECT db:routing db:cut db:routing [db:cut db:routing ...]
  subroutine RunConnectStatement( text, ht, dbs, line_no )
    character(len=*), intent(in) :: text
    type(hash_type), intent(in) :: ht
    type(Design), intent(inout), target :: dbs(:)
    integer, intent(in) :: line_no
    type(PropString), allocatable :: specs(:)
    type(LayerPtr), allocatable :: Ls(:)
    character(len=:), allocatable :: rest, msg
    integer :: k, n, status, rec, idb
    logical :: found
    character(len=16) :: stack_tech
    character(len=64) :: lo, hi
    character(len=64), allocatable :: sspec(:), sdefn(:)
    call StartMarkTime("CONNECT")
    write(*,'(A,A)') 'CONNECT statement: ', trim(text)
    allocate( specs(8) )
    n = 0
    rest = trim(adjustl(text))
    do while( len_trim(rest) > 0 )
       k = index( rest, ' ' )
       if( n == size(specs) ) then
          call PropStringsGrow( specs, 2*n, n )
       end if
       n = n + 1
       if( k == 0 ) then
          specs(n)%s = rest; rest = ''
       else
          specs(n)%s = rest(1:k-1); rest = trim(adjustl(rest(k+1:)))
       end if
    end do
    call PropStringsGrow( specs, n, n )
    status = 0
    msg = ''
    stack_tech = ''
    if( n >= 1 ) then
       if( specs(1)%s == 'STACK' ) then
          !> CONNECT STACK <tech> <db> [lo hi]
          if( n /= 3 .and. n /= 5 ) then
             status = 1; msg = 'CONNECT STACK <SKY130|ASAP7|GT2N|GT2N_BS|GT2N_FULL> <db> [lo hi]'
          else
             call hash_get( ht, specs(3)%s, idb, found )
             if( .not. found ) then
                status = 1; msg = 'CONNECT STACK: unknown db "'//specs(3)%s//'"'
             else
                lo = ''; hi = ''
                if( n == 5 ) then
                   lo = specs(4)%s; hi = specs(5)%s
                end if
                call ApplyTechAliases( dbs(idb), specs(2)%s )
                call TechStackSpecs( specs(2)%s, specs(3)%s, dbs(idb)%ht, trim(lo), trim(hi), sspec, sdefn, status, msg )
                if( status == 0 ) then
                   stack_tech = TechCanon( specs(2)%s )
                   n = size(sspec)
                   deallocate( specs )
                   allocate( specs(n) )
                   do k = 1, n
                      specs(k)%s = trim(sspec(k))
                   end do
                   write(*,'(A)', advance='no') 'CONNECT STACK '//trim(stack_tech)//':'
                   do k = 1, n
                      write(*,'(A)', advance='no') ' '//trim(sdefn(k))//'='//specs(k)%s
                   end do
                   write(*,*)
                end if
             end if
          end if
       end if
    end if
    allocate( Ls(n) )
    if( status == 0 ) then
       do k = 1, n
          call ResolveLayerSpec( specs(k)%s, ht, dbs, Ls(k)%p, status, msg )
          if( status /= 0 ) exit
       end do
    end if
    if( status == 0 ) then
       block
         integer, allocatable :: mdb(:), mly(:), hl(:), hd(:)
         character(len=:), allocatable :: hfn
         integer :: md
         call ConnectMembers( specs, ht, dbs, mdb, mly )
         md = ConnectHierMode( dbs, mdb, mly, hfn, hl, hd )
         call ConnectNew( specs, Ls, rec, status, msg, mdb, mly, md, hfn, hl, hd )
         !> a data lake is cross-checked right away: that reads the net tables
         if( status == 0 ) then
            if( connect_records(rec)%pending .and. netxcheck_mode /= 0 ) then
               if( allocated( dbs(mdb(1))%fileName ) ) then
                  block
                    character(len=512) :: dn, wr
                    integer :: sc
                    if( Def2OasisInfo( DeclaredFile(dbs(mdb(1))%fileName), dn, sc, wr ) ) &
                         call ConnectMaterialize( rec, Ls, status, msg )
                  end block
               end if
            end if
         end if
       end block
    end if
    if( status == 0 .and. len_trim(stack_tech) > 0 ) then
       connect_records(rec)%tech = stack_tech
       allocate( connect_records(rec)%defn(n) )
       do k = 1, n
          connect_records(rec)%defn(k)%s = trim(sdefn(k))
       end do
    end if
    if( status /= 0 ) then
       ctr_errors = ctr_errors + 1
       write(*,'(A,I0,A,A)') 'ERROR: line ', line_no, ': ', msg
       error stop "CONNECT statement failed"
    end if
    !> layers of a DEF2OASIS file: cross-check the nets against the file's net properties
    k = index( specs(1)%s, ':' )
    if( k > 1 ) then
       call hash_get( ht, specs(1)%s(1:k-1), idb, found )
       if( found ) then
          if( allocated( dbs(idb)%fileName ) ) then
             call NetXCheckAfterConnect( rec, Ls, specs(1)%s(1:k-1), DeclaredFile(dbs(idb)%fileName), status, msg )
             if( status /= 0 ) then
                ctr_errors = ctr_errors + 1
                write(*,'(A,I0,A,A)') 'ERROR: line ', line_no, ': ', msg
                error stop "CONNECT netxcheck strict failed"
             end if
          end if
       end if
    end if
    call StopMarkTime("CONNECT")
  end subroutine RunConnectStatement

  !> Before NET_ID is read on L: its CONNECT record must be live and L one of its members
  !> (a COPY of a member carries the nets but is not connected: they are dropped). If any
  !> member layer changed since the nets were computed, recompute them.
  subroutine EnsureNetsFresh( L, ht, dbs, status, msg )
    type(Layer), pointer, intent(in) :: L
    type(hash_type), intent(in) :: ht
    type(Design), intent(inout), target :: dbs(:)
    integer, intent(out) :: status
    character(len=:), allocatable, intent(out) :: msg
    type(LayerPtr), allocatable :: Ls(:)
    integer :: rec, k, n
    logical :: member, stale
    status = 0
    msg = ''
    call PendingNetsFor( L, ht, dbs, status, msg )
    if( status /= 0 ) return
    if( .not. allocated( L%props ) ) return
    rec = L%props%net_rec
    if( rec <= 0 .or. rec > n_connect_records ) return
    if( .not. connect_records(rec)%live ) then
       status = 1
       msg = 'NET_ID: the CONNECT #'//itoa_cp(rec)//' of this layer was superseded by a later CONNECT'
       return
    end if
    n = size( connect_records(rec)%specs )
    allocate( Ls(n) )
    member = .false.
    do k = 1, n
       call ResolveLayerSpec( connect_records(rec)%specs(k)%s, ht, dbs, Ls(k)%p, status, msg )
       if( status /= 0 ) return
       if( associated( Ls(k)%p, L ) ) member = .true.
    end do
    if( .not. member ) then
       call PropDropNets( L%props )
       return
    end if
    stale = .false.
    do k = 1, n
       call LayerEnsureProperties( Ls(k)%p, connect_records(rec)%specs(k)%s )
       if( Ls(k)%p%props%net_rec /= rec .or. .not. allocated( Ls(k)%p%props%net ) ) stale = .true.
    end do
    if( stale ) then
       write(*,'(A,I0,A)') 'INFO: CONNECT #', rec, ': member geometry changed, recomputing nets'
       call ConnectCompute( rec, Ls, status, msg )
    end if
  end subroutine EnsureNetsFresh

  !> (db, layer index) of every member of a CONNECT (0, 0: not resolved)
  subroutine ConnectMembers( specs, ht, dbs, mdb, mly )
    type(PropString), intent(in) :: specs(:)
    type(hash_type), intent(in) :: ht
    type(Design), intent(inout), target :: dbs(:)
    integer, allocatable, intent(out) :: mdb(:), mly(:)
    integer :: k, p, idb, il
    logical :: found
    allocate( mdb(size(specs)), mly(size(specs)) )
    mdb = 0; mly = 0
    do k = 1, size(specs)
       p = index( specs(k)%s, ':' )
       if( p <= 1 ) cycle
       call hash_get( ht, specs(k)%s(1:p-1), idb, found )
       if( .not. found ) cycle
       call hash_get( dbs(idb)%ht, trim(specs(k)%s(p+1:)), il, found )
       if( .not. found ) cycle
       mdb(k) = idb; mly(k) = il
    end do
  end subroutine ConnectMembers

  !> How a CONNECT over these members runs: 1 hierarchical or 2 check when every member is a
  !> layer L<l>_D<d> of one OASIS file, still as loaded and without any-angle geometry (then fn,
  !> hl, hd name them); else 0 (flat).
  integer function ConnectHierMode( dbs, mdb, mly, fn, hl, hd ) result(md)
    type(Design), intent(inout), target :: dbs(:)
    integer, intent(in) :: mdb(:), mly(:)
    character(len=:), allocatable, intent(out) :: fn
    integer, allocatable, intent(out) :: hl(:), hd(:)
    character(len=:), allocatable :: ext
    character(len=32) :: key, ev
    integer :: k, d, dv, dpos, ln, st, want
    logical :: hit
    md = 0; fn = ''
    allocate( hl(size(mdb)), hd(size(mdb)) )
    hl = 0; hd = 0
    want = connect_mode
    call get_environment_variable( 'MAGPARSER_CONNECT', ev, ln, st )
    if( st == 0 .and. ln > 0 ) then
       select case( lower_f( ev(1:ln) ) )
       case( 'flat' );  want = 0
       case( 'hier' );  want = 1
       case( 'check' ); want = 2
       end select
    end if
    if( want < 0 ) want = merge( 1, 0, hier_bool_run == 1 )
    if( want == 0 .or. size(mdb) < 3 ) return
    d = mdb(1)
    if( d <= 0 .or. any( mdb /= d ) .or. any( mly <= 0 ) ) return
    if( .not. allocated( dbs(d)%fileName ) ) return
    fn = trim( dbs(d)%fileName )
    dpos = index( fn, '.', back=.true. )
    if( dpos == 0 ) return
    ext = lower_f( fn(dpos+1:) )
    if( ext /= 'oas' .and. ext /= 'oasis' ) return
    write(key,'(I0,A)') d, ':*'
    call hash_get( hier_dirty, trim(key), dv, hit )
    if( hit ) return
    do k = 1, size(mly)
       if( mly(k) > size( dbs(d)%layers ) ) return
       write(key,'(I0,A,I0)') d, ':', mly(k)
       call hash_get( hier_dirty, trim(key), dv, hit )
       if( hit ) return
       if( dbs(d)%layers(mly(k))%n_traps > 0 ) return
       if( .not. parse_ld_name( dbs(d)%layerNames(mly(k)), hl(k), hd(k) ) ) return
       if( any( hl(1:k-1) == hl(k) .and. hd(1:k-1) == hd(k) ) ) return
    end do
    md = want
  end function ConnectHierMode

  !> A CONNECT that has only its hierarchical plan and L as a member: its net tables are
  !> filled in now (from the plan; flat when a member is no longer the geometry of the file).
  subroutine PendingNetsFor( L, ht, dbs, status, msg )
    type(Layer), pointer, intent(in) :: L
    type(hash_type), intent(in) :: ht
    type(Design), intent(inout), target :: dbs(:)
    integer, intent(out) :: status
    character(len=:), allocatable, intent(out) :: msg
    type(LayerPtr), allocatable :: Ls(:)
    integer, allocatable :: hl(:), hd(:)
    character(len=:), allocatable :: fn
    integer :: rec, k, n
    logical :: member
    status = 0; msg = ''
    do rec = 1, n_connect_records
       if( .not. connect_records(rec)%live .or. .not. connect_records(rec)%pending ) cycle
       n = size( connect_records(rec)%specs )
       if( allocated( Ls ) ) deallocate( Ls )
       allocate( Ls(n) )
       member = .false.
       do k = 1, n
          call ResolveLayerSpec( connect_records(rec)%specs(k)%s, ht, dbs, Ls(k)%p, status, msg )
          if( status /= 0 ) return
          if( associated( Ls(k)%p, L ) ) member = .true.
       end do
       if( .not. member ) cycle
       if( ConnectHierMode( dbs, connect_records(rec)%mdb, connect_records(rec)%mly, fn, hl, hd ) == 0 ) then
          write(*,'(A,I0,A)') 'INFO: CONNECT #', rec, ': members no longer as loaded, computing nets flat'
          call ConnectCompute( rec, Ls, status, msg )
       else
          call ConnectMaterialize( rec, Ls, status, msg )
       end if
       if( status /= 0 ) return
    end do
  end subroutine PendingNetsFor

  !> Add the layer names of technology `tech` (met1, M3, BV0 ...) as aliases of the
  !> L<layer>_<datatype> layers present in design D.
  subroutine ApplyTechAliases( D, tech )
    type(Design), intent(inout) :: D
    character(len=*), intent(in) :: tech
    integer :: nadd, npres
    if( .not. allocated( D%designName ) ) return
    call TechAliasLayers( D%ht, tech, nadd, npres )
    write(*,'(A,A,A,A,A,I0,A,I0,A)') 'INFO: tech ', trim(TechCanon(tech)), ' on ', D%designName, ': ', npres, &
         ' stack layers present, ', nadd, ' layer-name aliases added'
  end subroutine ApplyTechAliases

  pure function itoa_cp( i ) result(s)
    integer, intent(in) :: i
    character(len=:), allocatable :: s
    character(len=16) :: b
    write(b,'(I0)') i
    s = trim(b)
  end function itoa_cp

  !> exec oasout   <db>|<db:layer> <file.oas> [layer datatype]
  !> exec oasout   <db> <file.oas> [ name=L:D ... | [ block ] ]
  !> exec propdump <db:layer> <file.csv>
  !> exec propinfo <db:layer>
  subroutine RunPropertyCommand( cmd, args, ht, dbs, line_no, map_lines, nmap )
    use iso_c_binding, only: c_char, c_double, c_int32_t, c_null_char
    character(len=*), intent(in) :: cmd, args
    type(hash_type), intent(in) :: ht
    type(Design), intent(inout), target :: dbs(:)
    integer, intent(in) :: line_no
    character(len=*), intent(in), optional :: map_lines(:)
    integer, intent(in), optional :: nmap
    character(len=1024) :: tok(10)   !> tsvsim takes 9 arguments
    integer :: ntok, status, ios, idb, i, k, st2, nmap_entries, nmapped
    character(len=:), allocatable :: msg, lname, m2
    type(Layer), pointer :: L
    type(OasisWriter) :: w
    integer(int64) :: lno, dt
    logical :: ok, found
    character(len=1024) :: rest
    character(len=256), allocatable :: map_names(:)
    integer(int64), allocatable :: map_lno(:), map_dt(:)
    tok = ''
    ntok = 0
    rest = adjustl(args)
    call ExpandEnvVars(rest)
    do while( len_trim(rest) > 0 .and. ntok < size(tok) )
       k = index( trim(rest), ' ' )
       ntok = ntok + 1
       if( k == 0 ) then
          tok(ntok) = trim(rest); rest = ''
       else
          tok(ntok) = rest(1:k-1); rest = adjustl(rest(k+1:))
       end if
    end do
    status = 0
    msg = ''
    select case( cmd )
    case( 'tech' )
       !> exec tech list | exec tech <db> <TECH>
       if( trim(tok(1)) == 'list' ) then
          write(*,'(A)') 'Built-in interconnect stacks (layer=GDS layer/datatype):'
          call TechList()
       else
          call hash_get( ht, trim(tok(1)), idb, found )
          if( .not. found ) then
             status = 1; msg = 'exec tech: unknown db "'//trim(tok(1))//'"'
          else if( len_trim( TechCanon( trim(tok(2)) ) ) == 0 ) then
             status = 1; msg = 'exec tech: unknown technology "'//trim(tok(2))//'" (SKY130, ASAP7, GT2N, GT2N_BS, GT2N_FULL)'
          else
             call ApplyTechAliases( dbs(idb), trim(tok(2)) )
          end if
       end if
    case( 'tsvsim' )
       !> exec tsvsim <phonon|photon|optical|charge> <energy_eV> <n_events> <radius_um> <pitch_um> <depth_um> <temp_K> <nx> <ny>
       !> GEANT4/G4CMP TSV transport (Brandt et al., arXiv:1403.4984v1; https://github.com/G4CMP/G4CMP.git)
       block
         character(len=32) :: primary
         real(8) :: energy, radius_um, pitch_um, depth_um, tempK
         integer :: nev, nxv, nyv
         logical :: ok
         character(len=512) :: tmsg
         call tsv_sim_report()
         primary = 'photon'; if (ntok >= 1 .and. len_trim(tok(1))>0) primary = trim(tok(1))
         energy = 1000.0d0; if (ntok >= 2) read(tok(2),*,err=91) energy
         nev = 100; if (ntok >= 3) read(tok(3),*,err=91) nev
         radius_um = 2.5d0; if (ntok >= 4) read(tok(4),*,err=91) radius_um
         pitch_um = 20.0d0; if (ntok >= 5) read(tok(5),*,err=91) pitch_um
         depth_um = 100.0d0; if (ntok >= 6) read(tok(6),*,err=91) depth_um
         tempK = 0.06d0; if (ntok >= 7) read(tok(7),*,err=91) tempK
         nxv = 1; if (ntok >= 8) read(tok(8),*,err=91) nxv
         nyv = 1; if (ntok >= 9) read(tok(9),*,err=91) nyv
         call tsv_sim_run(primary, energy, nev, radius_um, pitch_um, depth_um, tempK, nxv, nyv, ok, tmsg)
         if (ok) then
            write(*,'(A)') 'TSVSIM '//trim(tmsg)
         else
            status = 1; msg = trim(tmsg)
         end if
         goto 92
91       status = 1; msg = 'exec tsvsim: bad numeric argument'
92       continue
       end block
    case( 'netxcheck' )
       !> exec netxcheck <db> [errors.oas|-] [csv=report.csv] [strict]
       !> shape-level cross-check of the db's DEF2OASIS file against its net properties
       !> (db/net_xcheck.cpp); errors.oas (default <db>_netxcheck.oas; '-' none) for MAGVIEWER --errors
       call hash_get( ht, trim(tok(1)), idb, found )
       if( .not. found ) then
          status = 1; msg = 'exec netxcheck: unknown db "'//trim(tok(1))//'"'
       else if( .not. allocated( dbs(idb)%fileName ) ) then
          status = 1; msg = 'exec netxcheck: db "'//trim(tok(1))//'" was not read from a file'
       end if
       if( status == 0 ) then
          block
            character(len=512) :: design, writer, outp, csvp
            integer :: schema, kc
            integer(int64) :: xs(16)
            logical :: strict
            if( .not. Def2OasisInfo( DeclaredFile(dbs(idb)%fileName), design, schema, writer ) ) then
               status = 1
               msg = 'exec netxcheck: '//DeclaredFile(dbs(idb)%fileName)//' is not a DEF2OASIS file (written by db_def2oasis)'
            else
               outp = trim(tok(1))//'_netxcheck.oas'; csvp = ''; strict = .false.
               do kc = 2, ntok
                  if( trim(tok(kc)) == 'strict' ) then
                     strict = .true.
                  else if( index( tok(kc), 'csv=' ) == 1 ) then
                     csvp = tok(kc)(5:)
                  else if( trim(tok(kc)) == '-' ) then
                     outp = ''
                  else
                     outp = tok(kc)
                  end if
               end do
               write(*,'(A,A,A,I0,A,A,A,A)') 'NETXCHECK ', DeclaredFile(dbs(idb)%fileName), ' (schema ', schema, ', ', &
                    trim(writer), ', design ', trim(design)//')'
               call NetXCheckFile( DeclaredFile(dbs(idb)%fileName), trim(outp), trim(csvp), xs, status, msg )
               if( status == 0 .and. strict .and. xs(9) + xs(11) + xs(13) > 0 ) then
                  status = 1
                  msg = 'netxcheck strict: shorts / opens / pin conflicts (see '//trim(outp)//')'
               end if
            end if
          end block
       end if
    case( 'defcheck' )
       !> exec defcheck <db:layer> <file.def[.gz]|file.oas|self> [report_prefix|-] [strict] [lef=a.lef[,b.lef]]
       !> file.oas / self (the db's own file): a DEF2OASIS data lake, whose net properties take the
       !> place of the DEF; the shape-level check (exec netxcheck) then runs too
       if( trim(tok(2)) == 'self' ) then
          k = index( tok(1), ':' )
          found = .false.
          if( k > 1 ) call hash_get( ht, tok(1)(1:k-1), idb, found )
          if( found ) found = allocated( dbs(idb)%fileName )
          if( found ) then
             tok(2) = DeclaredFile(dbs(idb)%fileName)
          else
             status = 1; msg = 'defcheck self: the db of '//trim(tok(1))//' was not read from a file'
          end if
       end if
       if( status == 0 ) call ResolveLayerSpec( trim(tok(1)), ht, dbs, L, status, msg )
       if( status == 0 ) then
          if( .not. associated(L) ) then
             status = 1; msg = 'defcheck needs a layer of a CONNECT'
          else if( len_trim(tok(2)) == 0 ) then
             status = 1; msg = 'defcheck: exec defcheck <db:layer> <file.def> [report_prefix|-] [strict]'
          end if
       end if
       if( status == 0 ) call EnsureNetsFresh( L, ht, dbs, status, msg )
       if( status == 0 ) then
          call LayerEnsureProperties( L, trim(tok(1)) )
          if( L%props%net_rec == 0 .or. .not. allocated( L%props%net ) ) then
             status = 1; msg = 'defcheck: layer '//trim(tok(1))//' is not part of a CONNECT'
          end if
       end if
       if( status == 0 ) then
          block
            type(LayerPtr), allocatable :: Ls(:)
            integer(int64) :: dstats(16)
            character(len=1024) :: prefix, lefs
            logical :: strict
            integer :: rec, nm, kc
            real(c_double) :: ldbu
            rec = L%props%net_rec
            nm = size( connect_records(rec)%specs )
            allocate( Ls(nm) )
            do k = 1, nm
               call ResolveLayerSpec( connect_records(rec)%specs(k)%s, ht, dbs, Ls(k)%p, status, msg )
               if( status /= 0 ) exit
            end do
            !> optional tokens after the DEF: [report_prefix|-] [strict] [lef=a.lef,b.lef]
            prefix = ''; lefs = ''; strict = .false.
            do kc = 3, ntok
               if( trim(tok(kc)) == 'strict' ) then
                  strict = .true.
               else if( index( tok(kc), 'lef=' ) == 1 ) then
                  lefs = tok(kc)(5:)
               else if( trim(tok(kc)) /= '-' ) then
                  prefix = tok(kc)
               end if
            end do
            ldbu = 0                                       !> the layers are on the unit of the run
            if( status == 0 ) call DefCheck( rec, Ls, trim(tok(2)), trim(lefs), trim(prefix), ldbu, dstats, status, msg )
            if( status == 0 .and. strict ) then
               if( dstats(7) + dstats(10) + dstats(3) > 0 ) then
                  status = 1
                  msg = 'defcheck strict: the layout does not match the DEF (opens/shorts/misses above)'
               end if
            end if
            !> a DEF2OASIS file as the DEF: the shape-level check as well
            block
              character(len=512) :: design, writer, outp
              integer :: schema, st2
              integer(int64) :: xs(16)
              character(len=:), allocatable :: m2
              if( Def2OasisInfo( trim(tok(2)), design, schema, writer ) ) then
                 outp = trim(prefix)//'_netxcheck.oas'
                 if( len_trim(prefix) == 0 ) outp = 'defcheck_netxcheck.oas'
                 call NetXCheckFile( trim(tok(2)), trim(outp), '', xs, st2, m2 )
                 if( st2 /= 0 ) write(*,'(A,A)') 'WARNING: ', m2
                 if( st2 == 0 .and. strict .and. status == 0 .and. xs(9) + xs(11) + xs(13) > 0 ) then
                    status = 1
                    msg = 'defcheck strict: the layout does not match its net properties (see '//trim(outp)//')'
                 end if
              end if
            end block
          end block
       end if
    case( 'netinfo' )
       call ResolveLayerSpec( trim(tok(1)), ht, dbs, L, status, msg )
       if( status == 0 ) then
          if( .not. associated(L) ) then
             status = 1; msg = 'netinfo needs a layer'
          end if
       end if
       if( status == 0 ) call EnsureNetsFresh( L, ht, dbs, status, msg )
       if( status == 0 ) then
          call LayerEnsureProperties( L, trim(tok(1)) )
          if( L%props%net_rec == 0 .or. .not. allocated( L%props%net ) ) then
             status = 1; msg = 'netinfo: layer '//trim(tok(1))//' is not part of a CONNECT'
          else
             call NetInfoPrint( L, trim(tok(1)) )
          end if
       end if
    case( 'propinfo', 'propdump' )
       call ResolveLayerSpec( trim(tok(1)), ht, dbs, L, status, msg )
       if( status == 0 ) then
          if( .not. associated(L) ) then
             status = 1; msg = cmd//' needs a layer'
          end if
       end if
       if( status == 0 ) then
          call LayerEnsureProperties( L, trim(tok(1)) )
          if( cmd == 'propinfo' ) then
             call PropTablePrint( L%props, trim(tok(1)) )
          else if( ntok < 2 ) then
             status = 1; msg = 'propdump needs an output file'
          else
             call PropTableDumpCSV( L%props, trim(tok(2)), ios )
             if( ios /= 0 ) then
                status = 1; msg = 'cannot write '//trim(tok(2))
             else
                write(*,'(A,A,A,A)') 'INFO: property table of ', trim(tok(1)), ' written to ', trim(tok(2))
             end if
          end if
       end if
    case( 'oasout' )
       if( ntok < 2 ) then
          status = 1; msg = 'oasout needs <db>|<db:layer> <file.oas> [layer datatype | name=L:D ... | [ block ]]'
       else if( index( tok(1), ':' ) > 0 ) then
          call ResolveLayerSpec( trim(tok(1)), ht, dbs, L, status, msg )
          if( status == 0 ) then
             if( .not. associated(L) ) then
                status = 1; msg = 'oasout needs a layer'
             end if
          end if
          if( status == 0 ) then
             lname = trim( tok(1)( index(tok(1),':')+1: ) )
             if( ntok >= 4 ) then
                read( tok(3), *, iostat=ios ) lno
                if( ios == 0 ) read( tok(4), *, iostat=ios ) dt
                ok = ( ios == 0 )
             else
                call ParseLayerDatatype( lname, lno, dt, ok )
                if( .not. ok .and. allocated( L%fileName ) ) call ParseLayerDatatype( L%fileName, lno, dt, ok )
             end if
             if( .not. ok ) then
                lno = 1; dt = 0
                write(*,'(A,A,A)') 'WARNING: no layer/datatype for ', lname, ', using 1/0'
             end if
             block
               integer :: idb_h, il_h
               logical :: fdb, fl, wrote_hier, has_p
               wrote_hier = .false.
               has_p = .false.
               if( allocated( L%props ) ) has_p = ( L%props%n_cols > 0 )
               if( .not. has_p .and. .not. LayerIsAnyAngle( L ) ) then
                  call hash_get( ht, trim(tok(1)(1:index(tok(1),':')-1)), idb_h, fdb )
                  if( fdb ) then
                     call hash_get( dbs(idb_h)%ht, lname, il_h, fl )
                     if( .not. fl ) call hash_get( dbs(idb_h)%ht, 'MTL_'//lname, il_h, fl )
                     if( fl ) call try_write_hier_oasout( idb_h, il_h, trim(tok(2)), lno, dt, lname, wrote_hier, status, msg )
                  end if
               end if
               if( .not. wrote_hier ) then
                  call OasisPropOpen( w, trim(tok(2)), cell_name( tok(1)(1:index(tok(1),':')-1) ) )
                  call OasisPropAddLayer( w, L, lname, lno, dt, status, msg )
                  if( status == 0 ) then
                     call OasisPropClose( w, status, msg )
                  else
                     call OasisPropClose( w, st2, m2 )
                  end if
               end if
             end block
          end if
       else
          call hash_get( ht, trim(tok(1)), idb, found )
          if( .not. found ) then
             status = 1; msg = 'unknown db '//trim(tok(1))
          else
             call collect_oasout_mappings( args, map_lines, nmap, map_names, map_lno, map_dt, nmap_entries, status, msg )
             if( status == 0 ) then
                call OasisPropOpen( w, trim(tok(2)), cell_name( trim(tok(1)) ) )
                nmapped = 0
                do i = 1, min( hash_nitems( dbs(idb)%ht ), size( dbs(idb)%layers ) )
                   L => dbs(idb)%layers(i)
                   call LayerExpand( L, build_tree=.false. )     !> the writer streams boxes only
                   if( L%n_used == 0 .and. L%n_traps == 0 ) cycle   !> any-angle layers hold traps
                   lname = trim( dbs(idb)%layerNames(i) )
                   if( len(lname) > 4 ) then
                      if( lname(1:4) == 'MTL_' ) lname = lname(5:)
                   end if
                   call lookup_oasout_mapping( map_names, map_lno, map_dt, nmap_entries, lname, lno, dt, ok )
                   if( ok ) nmapped = nmapped + 1
                   if( .not. ok ) call ParseLayerDatatype( lname, lno, dt, ok )
                   if( .not. ok .and. allocated( L%fileName ) ) call ParseLayerDatatype( L%fileName, lno, dt, ok )
                   if( .not. ok ) then
                      lno = i; dt = 0
                      write(*,'(A,A,A,I0,A)') 'WARNING: no layer/datatype for ', lname, ', using ', lno, '/0'
                   end if
                   call OasisPropAddLayer( w, L, lname, lno, dt, status, msg )
                   if( dbs(idb)%design_direction == DESIGN_DIRECTION_OUTPUT ) call ClearLayer( L )  !> free memory as soon as written
                   if( status /= 0 ) exit
                end do
                if( status == 0 .and. nmap_entries > 0 .and. nmapped /= nmap_entries ) then
                   status = 1
                   msg = 'oasout: some mapped layer names were not found in output db '//trim(tok(1))
                end if
                if( status == 0 ) then
                   call OasisPropClose( w, status, msg )
                else
                   call OasisPropClose( w, st2, m2 )
                end if
             end if
          end if
       end if
    end select
    if( status /= 0 ) then
       ctr_errors = ctr_errors + 1
       write(*,'(A,I0,A,A)') 'ERROR: line ', line_no, ': ', msg
       error stop "property command failed"
    end if
  contains
    function cell_name( dbh ) result(c)
      character(len=*), intent(in) :: dbh
      character(len=:), allocatable :: c
      integer :: j
      logical :: f
      c = 'TOP'
      call hash_get( ht, trim(dbh), j, f )
      if( f ) then
         if( allocated( dbs(j)%designName ) ) then
            if( len_trim( dbs(j)%designName ) > 0 ) c = trim( dbs(j)%designName )
         end if
      end if
    end function cell_name

    subroutine collect_oasout_mappings( argstr, mlines, nm, names, lnos, dts, nent, st, emsg )
      character(len=*), intent(in) :: argstr
      character(len=*), intent(in), optional :: mlines(:)
      integer, intent(in), optional :: nm
      character(len=256), allocatable, intent(out) :: names(:)
      integer(int64), allocatable, intent(out) :: lnos(:), dts(:)
      integer, intent(out) :: nent, st
      character(len=:), allocatable, intent(out) :: emsg
      character(len=1024) :: t
      character(len=256) :: mtok(8)
      integer :: nmt, j, p, eqp, ios2, nl
      integer(int64) :: ml, md
      logical :: mok
      character(len=:), allocatable :: tail
      st = 0; emsg = ''; nent = 0
      allocate( names(0), lnos(0), dts(0) )
      ! skip first two tokens (db, file) from argstr
      tail = trim(adjustl(argstr))
      do j = 1, 2
         p = index( trim(tail), ' ' )
         if( p == 0 ) then
            tail = ''
         else
            tail = trim(adjustl(tail(p+1:)))
         end if
      end do
      call parse_oasout_map_string( tail, names, lnos, dts, nent, st, emsg )
      if( st /= 0 ) return
      if( present(mlines) .and. present(nm) ) then
         do j = 1, nm
            t = trim(adjustl(mlines(j)))
            if( len_trim(t) == 0 ) cycle
            if( t(1:1) == '#' ) cycle
            if( t(1:1) == ']' ) cycle
            call parse_oasout_map_string( t, names, lnos, dts, nent, st, emsg )
            if( st /= 0 ) return
         end do
      end if
      ! reject duplicate layer names or duplicate (layer, datatype) assignments
      do j = 1, nent
         do p = j+1, nent
            if( trim(names(j)) == trim(names(p)) ) then
               st = 1; emsg = 'oasout: duplicate layer mapping for '//trim(names(j))
               return
            end if
            if( lnos(j) == lnos(p) .and. dts(j) == dts(p) ) then
               block
                 character(len=64) :: ldbuf
                 write(ldbuf, '(I0,A,I0)') lnos(j), '/', dts(j)
                 st = 1
                 emsg = 'oasout: duplicate layer/datatype '//trim(ldbuf)//' for '//trim(names(j))//' and '//trim(names(p))
               end block
               return
            end if
         end do
      end do
    end subroutine collect_oasout_mappings

    subroutine parse_oasout_map_string( s, names, lnos, dts, nent, st, emsg )
      character(len=*), intent(in) :: s
      character(len=256), allocatable, intent(inout) :: names(:)
      integer(int64), allocatable, intent(inout) :: lnos(:), dts(:)
      integer, intent(inout) :: nent, st
      character(len=:), allocatable, intent(inout) :: emsg
      character(len=1024) :: r
      character(len=256) :: tk
      character(len=256) :: nm
      integer :: p, eqp, ios2
      integer(int64) :: ml, md
      logical :: got
      r = trim(adjustl(s))
      do while( len_trim(r) > 0 )
         p = index( trim(r), ' ' )
         if( p == 0 ) then
            tk = trim(r); r = ''
         else
            tk = r(1:p-1); r = trim(adjustl(r(p+1:)))
         end if
         if( len_trim(tk) == 0 ) cycle
         if( tk(1:1) == '#' ) exit
         if( trim(tk) == '[' .or. trim(tk) == ']' ) cycle
         eqp = index( tk, '=' )
         if( eqp > 0 ) then
            nm = tk(1:eqp-1)
            call parse_ld_pair( tk(eqp+1:), ml, md, got )
            if( .not. got ) then
               st = 1; emsg = 'oasout: bad layer mapping '//trim(tk); return
            end if
            call append_oasout_map( names, lnos, dts, nent, trim(nm), ml, md )
         else
            ! triplet form: name L D
            nm = tk
            p = index( trim(r), ' ' )
            if( p == 0 ) then
               tk = trim(r); r = ''
            else
               tk = r(1:p-1); r = trim(adjustl(r(p+1:)))
            end if
            read( tk, *, iostat=ios2 ) ml
            if( ios2 /= 0 ) then
               st = 1; emsg = 'oasout: bad layer number in mapping for '//trim(nm); return
            end if
            p = index( trim(r), ' ' )
            if( p == 0 ) then
               tk = trim(r); r = ''
            else
               tk = r(1:p-1); r = trim(adjustl(r(p+1:)))
            end if
            read( tk, *, iostat=ios2 ) md
            if( ios2 /= 0 ) then
               st = 1; emsg = 'oasout: bad datatype in mapping for '//trim(nm); return
            end if
            call append_oasout_map( names, lnos, dts, nent, trim(nm), ml, md )
         end if
      end do
    end subroutine parse_oasout_map_string

    subroutine parse_ld_pair( s, ml, md, got )
      character(len=*), intent(in) :: s
      integer(int64), intent(out) :: ml, md
      logical, intent(out) :: got
      integer :: p, ios2
      character(len=256) :: t
      got = .false.; ml = 0; md = 0
      t = trim(adjustl(s))
      p = index( t, ':' )
      if( p == 0 ) p = index( t, '/' )
      if( p <= 1 ) return
      read( t(1:p-1), *, iostat=ios2 ) ml
      if( ios2 /= 0 ) return
      read( t(p+1:), *, iostat=ios2 ) md
      if( ios2 /= 0 ) return
      got = .true.
    end subroutine parse_ld_pair

    subroutine append_oasout_map( names, lnos, dts, nent, nm, ml, md )
      character(len=256), allocatable, intent(inout) :: names(:)
      integer(int64), allocatable, intent(inout) :: lnos(:), dts(:)
      integer, intent(inout) :: nent
      character(len=*), intent(in) :: nm
      integer(int64), intent(in) :: ml, md
      character(len=256), allocatable :: nn(:)
      integer(int64), allocatable :: nl(:), nd(:)
      allocate( nn(nent+1), nl(nent+1), nd(nent+1) )
      if( nent > 0 ) then
         nn(1:nent) = names; nl(1:nent) = lnos; nd(1:nent) = dts
      end if
      nn(nent+1) = trim(nm); nl(nent+1) = ml; nd(nent+1) = md
      call move_alloc( nn, names )
      call move_alloc( nl, lnos )
      call move_alloc( nd, dts )
      nent = nent + 1
    end subroutine append_oasout_map

    subroutine lookup_oasout_mapping( names, lnos, dts, nent, lname, ml, md, got )
      character(len=256), allocatable, intent(in) :: names(:)
      integer(int64), allocatable, intent(in) :: lnos(:), dts(:)
      integer, intent(in) :: nent
      character(len=*), intent(in) :: lname
      integer(int64), intent(out) :: ml, md
      logical, intent(out) :: got
      integer :: j
      got = .false.; ml = 0; md = 0
      do j = 1, nent
         if( trim(names(j)) == trim(lname) .or. trim(names(j)) == 'MTL_'//trim(lname) ) then
            ml = lnos(j); md = dts(j); got = .true.; return
         end if
      end do
    end subroutine lookup_oasout_mapping
  end subroutine RunPropertyCommand

  subroutine touch_layers( a, b, c )
    type(Layer), pointer, intent(in) :: a, b, c
    integer(kind=int64), save :: clock = 0
    clock = clock + 1
    if( associated(a) ) a%last_use = clock
    if( associated(b) ) b%last_use = clock
    if( associated(c) ) c%last_use = clock
  end subroutine touch_layers

  integer(kind=int64) function compact_budget_bytes() result(nb)
    character(len=32) :: ev
    integer :: evlen, evstat, ios
    real(kind=8) :: gb
    !> Default 16 GB. A smaller budget (e.g. 2) cuts the expanded working set further, but it is
    !> not decomposition-neutral: a banded op plans its bands from the operands' current form
    !> (every 128th box of an expanded layer, block MBRs of a compact one), so compacting an
    !> operand that would otherwise have stayed expanded moves the band seams. The region is
    !> the same (equal area, XOR = 0) but the box count and digest of that op's output change
    !> (sdt16oas study, lines 22-23). The default therefore keeps the historical budget.
    gb = 16.0d0
    call get_environment_variable( 'MAGPARSER_COMPACT_BUDGET_GB', ev, evlen, evstat )
    if( evstat == 0 .and. evlen > 0 ) then
       read(ev, *, iostat=ios) gb
       if( ios /= 0 ) gb = 16.0d0
    end if
    nb = int( gb * 1073741824.0d0, int64 )
  end function compact_budget_bytes

  !> Compact expanded layers until the expanded working set (boxes + R-tree + PNum table of
  !> every Box layer, warm trapezoids) fits the budget. Victim: the layer whose next use in the
  !> CTR is farthest away (Belady's rule; ties: least recently used); layers read by the
  !> current line are never evicted (they would be re-expanded at once). A layer whose compact
  !> encoding would drop duplicate boxes is never compacted here: compaction must be lossless.
  subroutine enforce_compact_budget( dbs, ndb, budget, cur_line )
    type(Design), intent(inout), target :: dbs(:)
    integer, intent(in) :: ndb, cur_line
    integer(kind=int64), intent(in) :: budget
    integer(kind=int64) :: total, oldest
    integer :: d, l, bd, bl, nu, far
    do
       total = 0; oldest = huge(oldest); bd = 0; bl = 0; far = -1
       do d = 1, min( ndb, size(dbs) )
          if( .not. allocated( dbs(d)%layers ) ) cycle
          do l = 1, size( dbs(d)%layers )
             associate( L_ => dbs(d)%layers(l) )
               if( L_%n_traps >= 65536_int64 .and. .not. L_%is_tcold ) then   !> warm trapezoid layer
                  total = total + TrapLayerExpandedBytes( L_ )
               else if( L_%is_compact .or. L_%n_used < 65536_int64 ) then
                  cycle
               else
                  total = total + LayerExpandedBytes( L_ )
               end if
               if( L_%last_use == huge(oldest) ) cycle                     !> not encodable
               nu = dag_next_use( dbs(d), l, cur_line )
               if( nu == cur_line ) cycle                                  !> read by this line
               if( nu > far .or. ( nu == far .and. L_%last_use < oldest ) ) then
                  far = nu; oldest = L_%last_use; bd = d; bl = l
               end if
             end associate
          end do
       end do
       if( mem_report_on() ) call mem_report( dbs, ndb, total )
       if( total <= budget .or. bd == 0 ) exit
       if( dbs(bd)%layers(bl)%n_traps >= 65536_int64 .and. .not. dbs(bd)%layers(bl)%is_tcold ) then
          call TrapLayerCold( dbs(bd)%layers(bl) )
          if( .not. dbs(bd)%layers(bl)%is_tcold ) dbs(bd)%layers(bl)%last_use = huge(oldest)
          cycle
       end if
       call LayerCompact( dbs(bd)%layers(bl), lossless=.true. )
       if( .not. dbs(bd)%layers(bl)%is_compact ) then
          dbs(bd)%layers(bl)%last_use = huge(oldest)   !> not encodable (or has duplicates): skip
          write(*,'(A,A,A,A)') 'INFO: budget: layer ', trim(dbs(bd)%designName), ':', &
               trim(dbs(bd)%layerNames(bl))//' kept expanded (no lossless compact form)'
       end if
    end do
  end subroutine enforce_compact_budget

  !> At-rest entropy budget (MAGPARSER_ENTROPY_BUDGET_GB): FOR payload bytes of compact layers
  !> allowed to stay in the computable form; < 0 disables the entropy tier.
  integer(kind=int64) function entropy_budget_bytes() result(nb)
    character(len=32) :: ev
    integer :: evlen, evstat, ios
    real(kind=8) :: gb
    gb = K_ENTROPY_BUDGET_GB_DEFAULT
    call get_environment_variable( 'MAGPARSER_ENTROPY_BUDGET_GB', ev, evlen, evstat )
    if( evstat == 0 .and. evlen > 0 ) then
       read(ev, *, iostat=ios) gb
       if( ios /= 0 ) gb = K_ENTROPY_BUDGET_GB_DEFAULT
    end if
    if( gb < 0.0d0 ) then
       nb = -1
    else
       nb = int( gb * 1073741824.0d0, int64 )
    end if
  end function entropy_budget_bytes

  !> True when a CTR line may read layers the DAG does not list for it (anything but var,
  !> decl, comments and 'exec run', whose operands the DAG records): thaw everything first.
  logical function line_reads_untracked( line ) result(t)
    character(len=*), intent(in) :: line
    character(len=64) :: kw, sub
    integer :: ios
    kw = ''; sub = ''
    read(line, *, iostat=ios) kw, sub
    if( ios /= 0 ) then
       sub = ''
       read(line, *, iostat=ios) kw
    end if
    t = .true.
    if( len_trim(kw) == 0 ) then
       t = .false.
    else if( kw(1:1) == '#' .or. trim(kw) == 'var' .or. trim(kw) == 'decl' ) then
       t = .false.
    else if( trim(kw) == 'exec' .and. trim(sub) == 'run' ) then
       t = .false.
    end if
  end function line_reads_untracked

  logical function layer_frozen( L ) result(f)
    type(Layer), intent(in) :: L
    integer :: j
    f = L%compact%frozen
    if( allocated( L%cextra ) ) then
       do j = 1, size( L%cextra )
          f = f .or. L%cextra(j)%frozen
       end do
    end if
  end function layer_frozen

  subroutine layer_thaw( L )
    type(Layer), intent(inout) :: L
    integer :: j
    if( .not. layer_frozen( L ) ) return
    call CompactThaw( L%compact )
    if( allocated( L%cextra ) ) then
       do j = 1, size( L%cextra )
          call CompactThaw( L%cextra(j) )
       end do
    end if
  end subroutine layer_thaw

  !> FOR payload bytes of a compact layer still in the computable form (all parts).
  integer(kind=int64) function layer_plain_payload( L ) result(nb)
    type(Layer), intent(in) :: L
    integer :: j
    nb = 0
    if( .not. L%is_compact ) return
    if( .not. L%compact%frozen ) nb = CompactPayloadBytes( L%compact )
    if( allocated( L%cextra ) ) then
       do j = 1, size( L%cextra )
          if( .not. L%cextra(j)%frozen ) nb = nb + CompactPayloadBytes( L%cextra(j) )
       end do
    end if
  end function layer_plain_payload

  !> Entropy tier above the compact budget. (1) Thaw every frozen layer this line reads (all of
  !> them when the line is not DAG-tracked). (2) While the computable payload of compact layers
  !> exceeds the budget, freeze the layer whose next use is farthest (Belady; ties: least
  !> recently used), never one read by this line. Freezing is lossless and the thaw restores
  !> the payload bit for bit, so results do not depend on the budget.
  subroutine enforce_entropy_budget( dbs, ndb, budget, cur_line, thaw_all )
    type(Design), intent(inout), target :: dbs(:)
    integer, intent(in) :: ndb, cur_line
    integer(kind=int64), intent(in) :: budget
    logical, intent(in) :: thaw_all
    integer(kind=int64) :: total, oldest, pb
    integer :: d, l, bd, bl, nu, far
    do d = 1, min( ndb, size(dbs) )
       if( .not. allocated( dbs(d)%layers ) ) cycle
       do l = 1, size( dbs(d)%layers )
          if( .not. layer_frozen( dbs(d)%layers(l) ) ) cycle
          if( thaw_all ) then
             call layer_thaw( dbs(d)%layers(l) )
          else if( dag_next_use( dbs(d), l, cur_line ) == cur_line ) then
             call layer_thaw( dbs(d)%layers(l) )
          end if
       end do
    end do
    !> A line the DAG does not track (flush, oasout, propdump, ...) may read any layer: leave
    !> everything thawed for it. Freezing again here would refreeze what was just thawed.
    if( budget < 0 .or. thaw_all ) return
    do
       total = 0; oldest = huge(oldest); bd = 0; bl = 0; far = -1
       do d = 1, min( ndb, size(dbs) )
          if( .not. allocated( dbs(d)%layers ) ) cycle
          do l = 1, size( dbs(d)%layers )
             pb = layer_plain_payload( dbs(d)%layers(l) )
             if( pb <= 0 ) cycle
             total = total + pb
             if( pb < 1048576_int64 ) cycle                          !> not worth a page codec
             if( dbs(d)%layers(l)%frozen_skip ) cycle                 !> froze nothing last time
             nu = dag_next_use( dbs(d), l, cur_line )
             if( nu == cur_line ) cycle
             if( nu > far .or. ( nu == far .and. dbs(d)%layers(l)%last_use < oldest ) ) then
                far = nu; oldest = dbs(d)%layers(l)%last_use; bd = d; bl = l
             end if
          end do
       end do
       if( total <= budget .or. bd == 0 ) exit
       associate( L_ => dbs(bd)%layers(bl) )
         pb = layer_plain_payload( L_ )
         call CompactFreeze( L_%compact )
         if( allocated( L_%cextra ) ) then
            do l = 1, size( L_%cextra )
               call CompactFreeze( L_%cextra(l) )
            end do
         end if
         if( layer_plain_payload( L_ ) >= pb ) L_%frozen_skip = .true.   !> incompressible / hot
       end associate
    end do
  end subroutine enforce_entropy_budget

  !> K_TOPO_* code of a box-level topological selector keyword, 0 for anything else.
  integer(kind=int64) function topo_select_code( op ) result(c)
    character(len=*), intent(in) :: op
    select case( trim(op) )
    case('INTERACT');                    c = K_TOPO_INTERACT
    case('NOT_INTERACT');                c = K_TOPO_NOT_INTERACT
    case('CUT');                         c = K_TOPO_CUT
    case('NOT_CUT');                     c = K_TOPO_NOT_CUT
    case('TOUCH');                       c = K_TOPO_TOUCH
    case('NOT_TOUCH');                   c = K_TOPO_NOT_TOUCH
    case('INSIDE');                      c = K_TOPO_INSIDE
    case('NOT_INSIDE');                  c = K_TOPO_NOT_INSIDE
    case('OUTSIDE');                     c = K_TOPO_OUTSIDE
    case('NOT_OUTSIDE');                 c = K_TOPO_NOT_OUTSIDE
    case('INSIDE_EDGE');                 c = K_TOPO_INSIDE_EDGE
    case('NOT_INSIDE_EDGE');             c = K_TOPO_NOT_INSIDE_EDGE
    case('OUTSIDE_EDGE');                c = K_TOPO_OUTSIDE_EDGE
    case('NOT_OUTSIDE_EDGE');            c = K_TOPO_NOT_OUTSIDE_EDGE
    case('COINCIDENT_INSIDE_EDGE');      c = K_TOPO_COINCIDENT_INSIDE_EDGE
    case('NOT_COINCIDENT_INSIDE_EDGE');  c = K_TOPO_NOT_COINCIDENT_INSIDE_EDGE
    case('COINCIDENT_OUTSIDE_EDGE');     c = K_TOPO_COINCIDENT_OUTSIDE_EDGE
    case('NOT_COINCIDENT_OUTSIDE_EDGE'); c = K_TOPO_NOT_COINCIDENT_OUTSIDE_EDGE
    case('EQUAL');                       c = K_TOPO_EQUAL
    case('NOT_EQUAL');                   c = K_TOPO_NOT_EQUAL
    case('DISJOINT');                    c = K_TOPO_DISJOINT
    case('NOT_DISJOINT');                c = K_TOPO_NOT_DISJOINT
    case('MEET');                        c = K_TOPO_MEET
    case('NOT_MEET');                    c = K_TOPO_NOT_MEET
    case('OVERLAPS');                    c = K_TOPO_OVERLAPS
    case('NOT_OVERLAPS');                c = K_TOPO_NOT_OVERLAPS
    case('COVERS');                      c = K_TOPO_COVERS
    case('NOT_COVERS');                  c = K_TOPO_NOT_COVERS
    case('COVEREDBY');                   c = K_TOPO_COVEREDBY
    case('NOT_COVEREDBY');               c = K_TOPO_NOT_COVEREDBY
    case('CONTAINS');                    c = K_TOPO_CONTAINS
    case('NOT_CONTAINS');                c = K_TOPO_NOT_CONTAINS
    case default;                        c = 0
    end select
  end function topo_select_code

  logical function mem_report_on()
    character(len=8) :: ev
    integer :: evlen, evstat
    logical, save :: init = .false., on = .false.
    if( .not. init ) then
       call get_environment_variable( 'MAGPARSER_MEM_REPORT', ev, evlen, evstat )
       on = ( evstat == 0 .and. evlen > 0 .and. ev(1:1) /= '0' )
       init = .true.
    end if
    mem_report_on = on
  end function mem_report_on

  !> MAGPARSER_MEM_REPORT=1: per-line layer memory census (warm/cold trapezoids, outline caches,
  !> boxes, compact boxes) to find what holds the resident set.
  subroutine mem_report( dbs, ndb, budget_total )
    type(Design), intent(in), target :: dbs(:)
    integer, intent(in) :: ndb
    integer(kind=int64), intent(in) :: budget_total
    integer(kind=int64) :: tw, tc, rw, bx, nl, cb, vm, rss
    integer :: d, l, ip
    tw = 0; tc = 0; rw = 0; bx = 0; nl = 0; cb = 0
    do d = 1, min( ndb, size(dbs) )
       if( .not. allocated( dbs(d)%layers ) ) cycle
       do l = 1, size( dbs(d)%layers )
          associate( L_ => dbs(d)%layers(l) )
            if( allocated( L_%traps ) ) tw = tw + 40_int64 * size( L_%traps, kind=int64 )
            if( L_%is_tcold ) tc = tc + TrapLayerColdBytes( L_ )
            if( allocated( L_%raw_x ) ) rw = rw + 8_int64 * size( L_%raw_x, kind=int64 )
            bx = bx + LayerExpandedBytes( L_ )
            if( L_%is_compact .or. L_%compact_shadow ) cb = cb + CompactBytes( L_%compact )
            if( allocated( L_%cextra ) ) then
               do ip = 1, size( L_%cextra )
                  cb = cb + CompactBytes( L_%cextra(ip) )
               end do
            end if
            if( allocated( L_%traps ) .or. L_%is_tcold .or. L_%n_used > 0 .or. L_%is_compact ) nl = nl + 1
          end associate
       end do
    end do
    call ReadProcessMemoryUsage( vm, rss )
    write(*,'(A,I0,A,7(F0.2,A))') 'MEMREPORT layers=', nl, ' traps_warm=', tw/1.0d9, ' GB cold=', tc/1.0d9, &
         ' GB raw=', rw/1.0d9, ' GB boxes=', bx/1.0d9, ' GB compact=', cb/1.0d9, ' GB counted=', budget_total/1.0d9, &
         ' GB rss=', rss*1024.0d0/1.0d9, ' GB'
  end subroutine mem_report

  !> True for the dummy operand of unary ops: `nothing` or `<db>:nothing` (any db name,
  !> not only t1).
  !> Execution mode from the command line / environment (main program): .true. = hierarchical
  !> (default), .false. = flat.  A CTR `var execution` / `var hier_bool_run` overrides it.
  subroutine SetExecutionMode( hierarchical )
    logical, intent(in) :: hierarchical
    hier_bool_run = merge( 1, 0, hierarchical )
  end subroutine SetExecutionMode

  !> DIM_* checks and POLY_ polygon / edge predicates (operators that take a value range)
  logical function is_value_op( op )
    character(len=*), intent(in) :: op
    select case( trim(op) )
    case( 'DIM_WIDTH', 'DIM_SPACE', 'DIM_ENCLOSURE', 'POLY_AREA', 'POLY_NOT_AREA', 'POLY_PERIMETER', &
          'POLY_NOT_PERIMETER', 'POLY_BBOX_MIN', 'POLY_NOT_BBOX_MIN', 'POLY_BBOX_MAX', 'POLY_NOT_BBOX_MAX', &
          'POLY_RECT', 'POLY_NOT_RECT', 'POLY_EDGE_LENGTH', 'POLY_NOT_EDGE_LENGTH' )
       is_value_op = .true.
    case default
       is_value_op = .false.
    end select
  end function is_value_op

  !> user-unit arguments -> dbu range: lengths * precision, AREA * precision^2; hi absent = no bound
  subroutine value_range( op, rv, nargs, prec, lo, hi )
    character(len=*), intent(in) :: op
    real(kind=real64), intent(in) :: rv(:), prec
    integer, intent(in) :: nargs
    integer(kind=int64), intent(out) :: lo, hi
    real(kind=real64) :: sc
    sc = prec
    if( index( op, '_AREA' ) > 0 ) sc = prec*prec
    lo = 0_int64; hi = huge(hi)
    if( nargs >= 1 ) lo = nint( rv(1)*sc, int64 )
    if( nargs >= 2 ) hi = nint( rv(2)*sc, int64 )
  end subroutine value_range

  logical function is_nothing_ref( name )
    character(len=*), intent(in) :: name
    integer :: n
    n = len_trim(name)
    is_nothing_ref = ( trim(name) == 'nothing' )
    if( .not. is_nothing_ref .and. n > 8 ) is_nothing_ref = ( name(n-7:n) == ':nothing' )
  end function is_nothing_ref

  logical function dag_gc_enabled()
    character(len=8) :: ev
    integer :: evlen, evstat
    call get_environment_variable( 'MAGPARSER_DAG_GC', ev, evlen, evstat )
    if( evstat == 0 .and. evlen > 0 ) then
       dag_gc_enabled = ( ev(1:1) /= '0' )
    else
       dag_gc_enabled = .true.
    end if
  end function dag_gc_enabled

  logical function layer_has_output_ext( fn )
    character(len=*), intent(in) :: fn
    integer :: n
    n = len_trim(fn)
    layer_has_output_ext = .false.
    if( n >= 4 ) then
       if( fn(n-3:n) == '.bin' .or. fn(n-3:n) == '.oas' ) layer_has_output_ext = .true.
    end if
    if( n >= 5 ) then
       if( fn(n-4:n) == '.snap' ) layer_has_output_ext = .true.
    end if
  end function layer_has_output_ext

  subroutine dag_note_use( key, line_no )
    character(len=*), intent(in) :: key
    integer, intent(in) :: line_no
    character(len=128), allocatable :: k2(:)
    integer, allocatable :: l2(:)
    if( .not. allocated( dag_use_key ) ) then
       allocate( dag_use_key(256), dag_use_line(256) )
       n_dag_uses = 0
    end if
    if( n_dag_uses == size( dag_use_key ) ) then
       allocate( k2( 2*n_dag_uses ), l2( 2*n_dag_uses ) )
       k2(1:n_dag_uses) = dag_use_key(1:n_dag_uses)
       l2(1:n_dag_uses) = dag_use_line(1:n_dag_uses)
       call move_alloc( k2, dag_use_key )
       call move_alloc( l2, dag_use_line )
    end if
    n_dag_uses = n_dag_uses + 1
    dag_use_key(n_dag_uses) = key
    dag_use_line(n_dag_uses) = line_no
  end subroutine dag_note_use

  !> First CTR line >= cur_line reading layer l of design d (huge if none). Memory/output
  !> layers are named MTL_<ctr name> internally, so both spellings are tried.
  integer function dag_next_use( dsg, l, cur_line ) result(nu)
    type(Design), intent(in) :: dsg
    integer, intent(in) :: l, cur_line
    character(len=128) :: k(5), nm
    integer :: i, nk, pd, ln, dt, ios1, ios2
    nu = huge(nu)
    if( .not. allocated( dag_use_key ) .or. .not. allocated( dsg%designName ) ) return
    nm = dsg%layerNames(l)
    nk = 1
    k(1) = trim(dsg%designName)//':'//trim(nm)
    if( len_trim( nm ) > 4 ) then
       if( nm(1:4) == 'MTL_' ) then
          nk = nk + 1; k(nk) = trim(dsg%designName)//':'//trim(nm(5:))
       end if
    end if
    !> GDS/OASIS layers are stored as L<n>_D<m> but a CTR may name them by any alias the loader
    !> registers (<n>:<m>, L<n>_<m>, <n>_<m>).  Without the aliases the layer looked unused: it
    !> was never thawed for the line that reads it and was the first one frozen (MW4x4_HIER
    !> COPY d1_input:68:20 -> "CompactDecodeBlocks: layer is in the at-rest entropy form").
    pd = index( nm, '_D' )
    if( nm(1:1) == 'L' .and. pd > 2 ) then
       read( nm(2:pd-1), *, iostat=ios1 ) ln
       read( nm(pd+2:), *, iostat=ios2 ) dt
       if( ios1 == 0 .and. ios2 == 0 ) then
          write(k(nk+1),'(A,A,I0,A,I0)') trim(dsg%designName), ':', ln, ':', dt
          write(k(nk+2),'(A,A,I0,A,I0)') trim(dsg%designName), ':L', ln, '_', dt
          write(k(nk+3),'(A,A,I0,A,I0)') trim(dsg%designName), ':', ln, '_', dt
          nk = nk + 3
       end if
    end if
    do i = 1, n_dag_uses
       if( dag_use_line(i) < cur_line .or. dag_use_line(i) >= nu ) cycle
       if( any( dag_use_key(i) == k(1:nk) ) ) nu = dag_use_line(i)
    end do
  end function dag_next_use

  subroutine dag_record_ref( tok, line_no, last_use, db_refs )
    character(len=*), intent(in) :: tok
    integer, intent(in) :: line_no
    type(hash_type), intent(inout) :: last_use, db_refs
    integer :: c, prev, cnt
    logical :: found, ins
    character(len=:), allocatable :: db_part, lyr_part
    c = index( tok, ':' )
    if( c <= 1 .or. c >= len_trim(tok) ) return
    if( tok(1:1) == '/' .or. tok(1:1) == '.' ) return
    if( len_trim(tok) >= 9 ) then
       if( tok(1:9) == 'PROPERTY:' ) return
    end if
    db_part = tok(1:c-1)
    lyr_part = trim(tok(c+1:))
    if( lyr_part == 'nothing' ) return
    call dag_note_use( trim(tok), line_no )
    call hash_get( last_use, trim(tok), prev, found )
    if( .not. found .or. line_no > prev ) then
       call hash_put( last_use, trim(tok), line_no, ins )
    end if
    call hash_get( db_refs, db_part, cnt, found )
    if( .not. found ) cnt = 0
    call hash_put( db_refs, db_part, cnt + 1, ins )
  end subroutine dag_record_ref

  subroutine dag_record_refs_in_str( s, line_no, last_use, db_refs )
    character(len=*), intent(in) :: s
    integer, intent(in) :: line_no
    type(hash_type), intent(inout) :: last_use, db_refs
    integer :: i, j, n
    character(len=256) :: tok
    n = len_trim(s)
    i = 1
    do while( i <= n )
       do while( i <= n .and. (s(i:i) == ' ' .or. s(i:i) == achar(9)) )
          i = i + 1
       end do
       if( i > n ) exit
       j = i
       do while( j <= n .and. s(j:j) /= ' ' .and. s(j:j) /= achar(9) )
          j = j + 1
       end do
       tok = s(i:j-1)
       if( index(tok, ':') > 0 ) then
          !> strip trailing punctuation (e.g. ']', ')', ',')
          do while( len_trim(tok) > 0 )
             if( scan( tok(len_trim(tok):len_trim(tok)), ']),;' ) > 0 ) then
                tok(len_trim(tok):len_trim(tok)) = ' '
             else
                exit
             end if
          end do
          do while( len_trim(tok) > 0 )
             if( scan( tok(1:1), '[(' ) > 0 ) then
                tok = tok(2:)
             else
                exit
             end if
          end do
          call dag_record_ref( trim(tok), line_no, last_use, db_refs )
       end if
       i = j
    end do
  end subroutine dag_record_refs_in_str

  !> Pre-execution pass over the expanded CTR to compute per-layer last-use line numbers,
  !> referenced input layers (for demand-loading), and whole-DB barriers.
  subroutine dag_liveness_scan( path, last_use, db_refs, whole_db, has_flush, has_tech )
    character(len=*), intent(in) :: path
    type(hash_type), intent(out) :: last_use, db_refs, whole_db
    logical, intent(out) :: has_flush, has_tech
    integer :: u, ios, line_no, pos, eqp
    character(len=4096) :: raw, line, rest
    character(len=256) :: kw, sub, t1, t2, t3
    logical :: ins, too_long
    n_dag_uses = 0
    call hash_create( last_use, 1024 )
    call hash_create( db_refs, 64 )
    call hash_create( whole_db, 64 )
    has_flush = .false.
    has_tech = .false.
    open(newunit=u, file=path, status='old', action='read', iostat=ios)
    if( ios /= 0 ) return
    line_no = 0
    do
       call read_ctr_line( u, raw, ios, too_long )
       if( ios /= 0 ) exit
       line_no = line_no + 1
       call detab_line( raw )
       if( len_trim(raw) == 0 ) cycle
       line = adjustl(raw)
       if( len_trim(line) == 0 .or. line(1:1) == '#' ) cycle
       pos = index(line, ' ')
       if( pos == 0 ) then
          kw = trim(line); rest = ''
       else
          kw = line(1:pos-1); rest = adjustl(line(pos+1:))
       end if
       if( len_trim(kw) > 9 ) then
          if( kw(1:9) == 'PROPERTY:' ) then
             eqp = index(rest, '=')
             if( eqp > 0 ) call dag_record_refs_in_str( rest(eqp+1:), line_no, last_use, db_refs )
             cycle
          end if
       end if
       if( to_upper_f(trim(kw)) == 'CONNECT' ) kw = 'CONNECT'
       if( trim(kw) /= 'CONNECT' ) kw = lower_f( kw )
       select case (trim(kw))
       case ('var')
          pos = index(rest, ' ')
          if( pos > 1 ) then
             if( rest(1:pos-1) == 'tech' ) has_tech = .true.
          end if
       case ('flush')
          has_flush = .true.
       case ('CONNECT')
          t1 = ''; t2 = ''; t3 = ''
          read(rest, *, iostat=ios) t1, t2, t3
          if( trim(t1) == 'STACK' .and. len_trim(t3) > 0 ) then
             call hash_put( whole_db, trim(t3), 1, ins )
          else
             !> CONNECT layers stay live for NET_ID / netinfo / defcheck
             call dag_record_refs_in_str( rest, huge(line_no), last_use, db_refs )
          end if
       case ('exec')
          pos = index(rest, ' ')
          if( pos == 0 ) then
             sub = trim(rest); rest = ''
          else
             sub = rest(1:pos-1); rest = adjustl(rest(pos+1:))
          end if
          sub = lower_f( sub )
          select case (trim(sub))
          case ('run')
             eqp = index(rest, '=')
             if( eqp > 0 ) then
                call dag_record_refs_in_str( rest(eqp+1:), line_no, last_use, db_refs )
             end if
          case ('measure', 'count', 'area', 'bbox', 'oasout', 'propdump', 'propinfo', 'netinfo', 'defcheck', &
                'widthcheck', 'spacecheck', 'sepcheck', 'xsect', 'shapes', 'waferwarp', 'ebeampec', 'density', 'isoout')
             !> every exec that reads db:layer operands must record a use, or the GC frees the
             !> layer right after its defining op (exec count then printed count=0)
             call dag_record_refs_in_str( rest, line_no, last_use, db_refs )
             if( trim(sub) == 'oasout' ) then
                !> exec oasout DB file: every layer of DB is read here
                t1 = ''
                read(rest, *, iostat=ios) t1
                if( len_trim(t1) > 0 .and. index(t1, ':') == 0 ) call hash_put( whole_db, trim(t1), 1, ins )
             end if
          case ('tech')
             has_tech = .true.                     !> `exec tech` adds aliases as `var tech` does
          case ('antenna')
             !> the layers are named by GDS number in key=value form: record db:layer for each
             call dag_record_refs_in_str( AntennaRefsString( rest ), line_no, last_use, db_refs )
          case ('drc')
             call dag_record_refs_in_str( DrcRefsString( rest ), line_no, last_use, db_refs )
          case ('hierextent', 'hierinfo', 'netxcheck', 'hierbool')
             t1 = ''
             read(rest, *, iostat=ios) t1
             if( len_trim(t1) > 0 ) call hash_put( whole_db, trim(t1), 1, ins )
          end select
       end select
    end do
    close(u)
  end subroutine dag_liveness_scan

  !> Free or early-flush a layer once execution passes its last use in the CTR DAG.
  subroutine dag_gc_layer( dbs, db_idx, layer_idx, ctr_key, cur_line, last_use, whole_db, has_flush, compact_on )
    type(Design), intent(inout), target :: dbs(:)
    integer, intent(in) :: db_idx, layer_idx, cur_line
    character(len=*), intent(in) :: ctr_key
    type(hash_type), intent(in) :: last_use, whole_db
    logical, intent(in) :: has_flush, compact_on
    integer :: last_u, dummy
    logical :: found, is_whole, wrote
    if( db_idx <= 0 .or. layer_idx <= 0 ) return
    if( db_idx > size(dbs) ) return
    if( .not. allocated( dbs(db_idx)%layers ) ) return
    if( layer_idx > size( dbs(db_idx)%layers ) ) return
    if( len_trim(ctr_key) == 0 ) return
    if( allocated( dbs(db_idx)%designName ) ) then
       call hash_get( whole_db, trim(dbs(db_idx)%designName), dummy, is_whole )
       if( is_whole ) return
    end if
    call hash_get( last_use, trim(ctr_key), last_u, found )
    if( .not. found ) last_u = 0
    !> the same layer may be used later under another (tech alias) name
    if( allocated( dag_eff ) ) then
       if( db_idx <= size( dag_eff ) ) then
          if( allocated( dag_eff(db_idx)%last ) ) then
             if( layer_idx <= size( dag_eff(db_idx)%last ) ) last_u = max( last_u, dag_eff(db_idx)%last(layer_idx) )
          end if
       end if
    end if
    if( cur_line < last_u ) return
    call layer_thaw( dbs(db_idx)%layers(layer_idx) )
    associate( L => dbs(db_idx)%layers(layer_idx) )
      if( dbs(db_idx)%design_direction == DESIGN_DIRECTION_OUTPUT ) then
         if( has_flush ) then
            if( allocated( L%fileName ) ) then
               if( layer_has_output_ext( L%fileName ) ) then
                  if( LayerBoxCount( L ) > 0 ) call writeSingleLayer( dbs(db_idx), layer_idx, wrote )
                  return
               end if
            end if
            if( compact_on ) call LayerCompact( L )
         else
            call ClearLayer( L )
         end if
      else
         !> DESIGN_DIRECTION_MEMORY or DESIGN_DIRECTION_INPUT: dead after cur_line
         call ClearLayer( L )
         call drop_hier_out( db_idx, layer_idx )
      end if
    end associate
  end subroutine dag_gc_layer

  subroutine dag_gc_by_ref( dbs, ht, ref, cur_line, last_use, whole_db, has_flush, compact_on )
    type(Design), intent(inout), target :: dbs(:)
    type(hash_type), intent(in) :: ht, last_use, whole_db
    character(len=*), intent(in) :: ref
    integer, intent(in) :: cur_line
    logical, intent(in) :: has_flush, compact_on
    integer :: c, dbi, li
    logical :: found
    c = index( ref, ':' )
    if( c <= 1 .or. c >= len_trim(ref) ) return
    call hash_get( ht, ref(1:c-1), dbi, found )
    if( .not. found ) return
    call hash_get( dbs(dbi)%ht, trim(ref(c+1:)), li, found )
    if( .not. found ) return
    call dag_gc_layer( dbs, dbi, li, trim(ref), cur_line, last_use, whole_db, has_flush, compact_on )
  end subroutine dag_gc_by_ref

  !> helper function, hopefully we do not have to debug them often
  !---------------------------------------------------------------
  ! Skip blanks – tiny utility used everywhere.
  !---------------------------------------------------------------

  pure function to_upper_f(s) result(r)
    character(len=*), intent(in) :: s
    character(len=:), allocatable :: r
    integer :: i, c
    allocate(character(len=len(s)) :: r)
    r = s
    do i=1,len(s)
      c = iachar(s(i:i))
      if(c>=iachar('a') .and. c<=iachar('z')) r(i:i)=achar(c-32)
    end do
  end function to_upper_f

  !> EXTENT of an any-angle layer: the bounding box of its trapezoids and boxes, as a one-box
  !> (Manhattan) layer. Trapezoid corners are lattice points after snap rounding, so the
  !> floor/ceil MBR of trap_mbr is the exact bounding box. src may alias dst.
  subroutine AnyAngleExtentLayer( src, dst )
    use GeometryModule, only: Box
    use TrapezoidModule, only: trap_mbr
    type(Layer), intent(inout) :: src, dst
    integer(int64) :: x1, y1, x2, y2, a1, b1, a2, b2, j
    type(Box) :: mbr
    logical :: found
    found = .false.
    x1 = huge(x1); y1 = huge(y1); x2 = -huge(x2); y2 = -huge(y2)
    if( src%n_traps > 0 ) then
       call TrapLayerWarm( src )
       do j = 1, src%n_traps
          call trap_mbr( src%traps(j), a1, b1, a2, b2 )
          x1 = min( x1, a1 ); y1 = min( y1, b1 ); x2 = max( x2, a2 ); y2 = max( y2, b2 )
       end do
       found = .true.
    end if
    if( src%is_compact ) call LayerExpand( src, build_tree = .false. )
    if( src%n_used > 0 ) then
       do j = 1, src%n_used
          x1 = min( x1, int( src%layer_boxes(j)%x1, int64 ) ); y1 = min( y1, int( src%layer_boxes(j)%y1, int64 ) )
          x2 = max( x2, int( src%layer_boxes(j)%x2, int64 ) ); y2 = max( y2, int( src%layer_boxes(j)%y2, int64 ) )
       end do
       found = .true.
    end if
    call ClearLayer( dst )
    if( .not. found ) return
    mbr%x1 = int( x1, K_COORDINATE_KIND ); mbr%y1 = int( y1, K_COORDINATE_KIND )
    mbr%x2 = int( x2, K_COORDINATE_KIND ); mbr%y2 = int( y2, K_COORDINATE_KIND )
    call AssignFromBox( dst, mbr )
  end subroutine AnyAngleExtentLayer

  !> ---------------------------------------------------------------------------------------
  !> CTR front-end helpers (tokenizer, argument parser, temp-file and spill handling)
  !> ---------------------------------------------------------------------------------------

  pure function lower_f(s) result(r)
    character(len=*), intent(in) :: s
    character(len=len(s)) :: r
    integer :: i, c
    r = s
    do i = 1, len(s)
       c = iachar(s(i:i))
       if( c >= iachar('A') .and. c <= iachar('Z') ) r(i:i) = achar(c+32)
    end do
  end function lower_f

  !> Tabs (and CR from DOS line ends) outside double-quoted strings become blanks, so every
  !> keyword split treats a TAB like a space.
  subroutine detab_line( s )
    character(len=*), intent(inout) :: s
    integer :: i
    logical :: inq
    inq = .false.
    do i = 1, len_trim(s)
       if( s(i:i) == '"' ) inq = .not. inq
       if( .not. inq .and. ( s(i:i) == achar(9) .or. s(i:i) == achar(13) ) ) s(i:i) = ' '
    end do
  end subroutine detab_line

  !> Read one line into buf. too_long is set (and the rest of the record skipped) when the
  !> line does not fit, instead of silently truncating it. ios < 0 at end of file.
  subroutine read_ctr_line( u, buf, ios, too_long )
    use, intrinsic :: iso_fortran_env, only: iostat_eor, iostat_end
    integer, intent(in) :: u
    character(len=*), intent(out) :: buf
    integer, intent(out) :: ios
    logical, intent(out) :: too_long
    integer :: nread, ios2
    character(len=256) :: skip
    buf = ''
    too_long = .false.
    nread = 0
    read(u, '(A)', advance='no', size=nread, iostat=ios) buf
    if( ios == iostat_eor ) then
       ios = 0                                     !> whole line read
    else if( ios == 0 ) then
       !> buffer full and the record goes on (or ends exactly here: then the next read is EOR)
       read(u, '(A)', advance='no', iostat=ios2) skip
       if( ios2 == 0 ) then
          too_long = .true.
          do
             read(u, '(A)', advance='no', iostat=ios2) skip
             if( ios2 /= 0 ) exit
          end do
       else if( ios2 /= iostat_eor ) then
          too_long = .true.
       end if
    else if( ios == iostat_end .and. nread > 0 ) then
       ios = 0                                     !> last line without a newline
    end if
  end subroutine read_ctr_line

  !> POSIX shell single-quoting ('a'\''b' for a'b), so a path never reaches the shell as code.
  function shell_quote( s ) result(q)
    character(len=*), intent(in) :: s
    character(len=:), allocatable :: q
    integer :: i
    q = "'"
    do i = 1, len_trim(s)
       if( s(i:i) == "'" ) then
          q = q // "'" // achar(92) // "''"     !> achar(92) = backslash (nvfortran escapes "\")
       else
          q = q // s(i:i)
       end if
    end do
    q = q // "'"
  end function shell_quote

  !> dir + '/' + name with exactly one separator ('' dir = current directory).
  function path_join( dir, name ) result(p)
    character(len=*), intent(in) :: dir, name
    character(len=:), allocatable :: p
    integer :: n
    n = len_trim(dir)
    do while( n > 1 )
       if( dir(n:n) /= '/' ) exit
       n = n - 1
    end do
    if( n == 0 ) then
       p = trim(name)
    else if( dir(n:n) == '/' ) then
       p = dir(1:n) // trim(name)                  !> dir is '/'
    else
       p = dir(1:n) // '/' // trim(name)
    end if
  end function path_join

  !> Split s on blanks and tabs. ntok counts every token, also those beyond size(toks).
  subroutine ctr_tokenize( s, toks, ntok )
    character(len=*), intent(in) :: s
    character(len=*), intent(out) :: toks(:)
    integer, intent(out) :: ntok
    integer :: i, j, n
    toks = ''
    ntok = 0
    n = len_trim(s)
    i = 1
    do while( i <= n )
       if( s(i:i) == ' ' .or. s(i:i) == achar(9) ) then
          i = i + 1
          cycle
       end if
       j = i
       do while( j <= n )
          if( s(j:j) == ' ' .or. s(j:j) == achar(9) ) exit
          j = j + 1
       end do
       ntok = ntok + 1
       if( ntok <= size(toks) ) toks(ntok) = s(i:j-1)
       i = j
    end do
  end subroutine ctr_tokenize

  subroutine ctr_syntax_error( line_no, msg )
    integer, intent(in) :: line_no
    character(len=*), intent(in) :: msg
    ctr_errors = ctr_errors + 1
    write(*,'(A,I0,A,A)') 'ERROR: line ', line_no, ': ', msg
    error stop "CTR syntax error"
  end subroutine ctr_syntax_error

  !> One numeric argument: the whole token must be a number (no list-directed leniency:
  !> "1,2" or "0.5x" are errors).
  logical function parse_real_tok( tok, v ) result(ok)
    character(len=*), intent(in) :: tok
    real(real64), intent(out) :: v
    integer :: ios, i
    ok = .false.
    v = 0.0_real64
    if( len_trim(tok) == 0 ) return
    do i = 1, len_trim(tok)
       if( index( '0123456789+-.eEdD', tok(i:i) ) == 0 ) return
    end do
    read(tok, *, iostat=ios) v
    ok = ( ios == 0 )
  end function parse_real_tok

  !> exec run front end. text is everything after `run`:
  !>     LHS = RHS1 OP RHS2 [args]        (any blank/tab spacing, also around '=')
  !> OP is the token right after RHS1. A one-character Boolean (+ * @ ~ ! ^ %) takes exactly
  !> one more operand. A keyword operator (case-insensitive; multi-word forms such as
  !> NOT INSIDE EDGE are joined with '_') takes RHS2 (a layer or `nothing`) and the numeric
  !> arguments it allows: GROW/SHRINK 1 or 4, SIZE/OVERUNDER/UNDEROVER/ASSERT_THIN 1,
  !> GRID 0-2, WORMHOLE any, any-angle predicates up to 4 (checked by AnyAngleParsePredArgs),
  !> every other operator none. A missing operand, an extra token or a wrong or non-numeric
  !> argument stops the run with the line number. norm is the line rebuilt single-spaced with
  !> the canonical operator, args(1:nargs) the numeric arguments.
  subroutine NormalizeRunLine( text, line_no, norm, op, rhs2, nargs, args )
    character(len=*), intent(in) :: text
    integer, intent(in) :: line_no
    character(len=*), intent(out) :: norm, op, rhs2
    integer, intent(out) :: nargs
    real(real64), intent(out) :: args(:)
    character(len=256) :: toks(40), lt(2), u(5)
    integer :: eq, nl, ntok, k, i, nmin, nmax, j
    logical :: numeric
    character(len=:), allocatable :: tail
    norm = ''; op = ''; rhs2 = ''; nargs = 0; args = 0.0_real64
    eq = index( text, '=' )
    if( eq == 0 ) call ctr_syntax_error( line_no, 'exec run: missing "=" (expected: exec run db:x = db:a OP db:b)' )
    call ctr_tokenize( text(1:eq-1), lt, nl )
    if( nl /= 1 ) call ctr_syntax_error( line_no, 'exec run: expected exactly one result layer db:name before "="' )
    if( index( lt(1), ':' ) <= 1 ) call ctr_syntax_error( line_no, 'exec run: result "'//trim(lt(1))//'" is not db:layer' )
    call ctr_tokenize( text(eq+1:), toks, ntok )
    if( ntok > size(toks) ) call ctr_syntax_error( line_no, 'exec run: too many tokens' )
    if( ntok < 2 ) call ctr_syntax_error( line_no, 'exec run: expected an operand and an operator after "="' )
    if( index( toks(1), ':' ) <= 1 ) call ctr_syntax_error( line_no, 'exec run: operand "'//trim(toks(1))//'" is not db:layer' )
    if( len_trim(toks(2)) == 1 .and. index( '+*@~!^%', toks(2)(1:1) ) > 0 ) then
       if( ntok < 3 ) call ctr_syntax_error( line_no, 'exec run: missing second operand after "'//trim(toks(2))//'"' )
       if( ntok > 3 ) call ctr_syntax_error( line_no, 'exec run: unexpected "'//trim(toks(4))// &
            '" after "'//trim(toks(3))//'" (one operator per line; use a temporary layer)' )
       op = toks(2)
       rhs2 = toks(3)
       norm = trim(lt(1))//' = '//trim(toks(1))//' '//trim(op)//' '//trim(rhs2)
       return
    end if
    u = ''
    do i = 1, 5
       if( 1 + i <= ntok ) u(i) = to_upper_f( trim(toks(1+i)) )
    end do
    k = 1
    op = u(1)
    if( u(1) == 'POLY' .and. len_trim(u(2)) > 0 .and. index( u(2), ':' ) == 0 ) then
       !> POLY [NOT] <selector> [EDGE]  ->  POLY_[NOT_]<selector>[_EDGE]  (exact polygon selectors)
       op = 'POLY'; k = 1
       do i = 2, 5
          if( len_trim(u(i)) == 0 .or. index( u(i), ':' ) > 0 .or. trim(u(i)) == 'NOTHING' ) exit
          op = trim(op)//'_'//trim(u(i)); k = i
       end do
    else if( index( u(1), 'POLY_' ) == 1 ) then
       op = u(1)
    else if( u(1) == 'NOT' .and. u(2) == 'COINCIDENT' .and. ( u(3) == 'INSIDE' .or. u(3) == 'OUTSIDE' ) &
         .and. u(4) == 'EDGE' ) then
       op = 'NOT_COINCIDENT_'//trim(u(3))//'_EDGE'; k = 4
    else if( u(1) == 'COINCIDENT' .and. ( u(2) == 'INSIDE' .or. u(2) == 'OUTSIDE' ) .and. u(3) == 'EDGE' ) then
       op = 'COINCIDENT_'//trim(u(2))//'_EDGE'; k = 3
    else if( u(1) == 'NOT' .and. ( u(2) == 'INSIDE' .or. u(2) == 'OUTSIDE' ) .and. u(3) == 'EDGE' ) then
       op = 'NOT_'//trim(u(2))//'_EDGE'; k = 3
    else if( ( u(1) == 'INSIDE' .or. u(1) == 'OUTSIDE' ) .and. u(2) == 'EDGE' ) then
       op = trim(u(1))//'_EDGE'; k = 2
    else if( u(1) == 'NOT' .and. len_trim(u(2)) > 0 .and. index( u(2), ':' ) == 0 .and. &
         trim(u(2)) /= 'NOTHING' ) then
       !> NOT <selector|predicate>: NOT INTERACT, NOT IS_RECT, ... (NOT followed by a layer is
       !> the NOT Boolean)
       if( topo_select_code( 'NOT_'//trim(u(2)) ) > 0 ) then
          op = 'NOT_'//trim(u(2)); k = 2
       else if( AnyAnglePredCode( trim(u(2)) ) > 0 .and. AnyAnglePredCode( trim(u(2)) ) <= 100 ) then
          op = 'NOT_'//trim(u(2)); k = 2
       end if
    end if
    if( ntok < 2 + k ) call ctr_syntax_error( line_no, 'exec run: operator '//trim(op)// &
         ' needs a second operand (a layer, or nothing for a unary operator)' )
    rhs2 = toks(2+k)
    nargs = ntok - ( 2 + k )
    numeric = .true.
    select case( trim(op) )
    case( 'GROW', 'SHRINK' )
       nmin = 1; nmax = 4
       if( nargs /= 1 .and. nargs /= 4 ) call ctr_syntax_error( line_no, 'exec run: '//trim(op)// &
            ' takes 1 value (all sides) or 4 values (E N W S)' )
    case( 'SIZE', 'OVERUNDER', 'UNDEROVER', 'ASSERT_THIN' )
       nmin = 1; nmax = 1
    case( 'GRID' )
       nmin = 0; nmax = 2
    case( 'MOVE', 'MOVED', 'TRANSLATE' )
       nmin = 2; nmax = 2                          !> dx dy (user units)
    case( 'SNAP', 'SNAPPED' )
       nmin = 1; nmax = 2                          !> gx [gy] (user units)
    case( 'SCALE', 'SCALED' )
       nmin = 1; nmax = 2                          !> fx [fy]
    case( 'ROTATE', 'ROTATED', 'MIRROR', 'MIRRORED' )
       nmin = 1; nmax = 1                          !> degrees (multiple of 90) | axis (0 = x, 1 = y)
    case( 'TRANSFORM', 'TRANSFORMED' )
       nmin = 4; nmax = 4                          !> dx dy degrees mirror_x
    case( 'WORMHOLE' )
       nmin = 0; nmax = size(args)
    case( 'DIM_WIDTH', 'DIM_SPACE', 'DIM_ENCLOSURE' )
       nmin = 1; nmax = 1                          !> threshold (user units)
    case( 'POLY_AREA', 'POLY_NOT_AREA', 'POLY_PERIMETER', 'POLY_NOT_PERIMETER', 'POLY_BBOX_MIN', &
          'POLY_NOT_BBOX_MIN', 'POLY_BBOX_MAX', 'POLY_NOT_BBOX_MAX', 'POLY_EDGE_LENGTH', 'POLY_NOT_EDGE_LENGTH' )
       nmin = 1; nmax = 2                          !> lo [hi]: select lo <= value < hi
    case default
       if( AnyAnglePredCode( trim(op) ) > 0 ) then
          nmin = 0; nmax = 4; numeric = .false.   !> <cmp> <v> [<cmp> <v>] | <lo> <hi> | <W> <H>
       else
          nmin = 0; nmax = 0
       end if
    end select
    if( nargs < nmin .or. nargs > nmax ) then
       if( nmax == 0 ) then
          call ctr_syntax_error( line_no, 'exec run: unexpected "'//trim(toks(3+k))//'" after '// &
               trim(op)//' '//trim(rhs2)//' (operator takes no arguments)' )
       else
          ctr_errors = ctr_errors + 1
          write(*,'(A,I0,A,A,A,I0,A,I0,A,I0)') 'ERROR: line ', line_no, ': exec run: ', trim(op), &
               ' takes ', nmin, ' to ', nmax, ' argument(s), got ', nargs
          error stop "CTR syntax error"
       end if
    end if
    tail = ''
    do j = 1, nargs
       tail = tail//' '//trim(toks(2+k+j))
       if( numeric ) then
          if( .not. parse_real_tok( toks(2+k+j), args(j) ) ) call ctr_syntax_error( line_no, &
               'exec run: argument "'//trim(toks(2+k+j))//'" of '//trim(op)//' is not a number' )
       end if
    end do
    if( .not. numeric ) nargs = 0
    if( trim(op) == 'ASSERT_THIN' ) then
       if( args(1) < 1.0_real64 .or. args(1) /= aint(args(1)) ) call ctr_syntax_error( line_no, &
            'exec run: ASSERT_THIN needs an integer k >= 1 (dbu)' )
    end if
    norm = trim(lt(1))//' = '//trim(toks(1))//' '//trim(op)//' '//trim(rhs2)//tail
  end subroutine NormalizeRunLine

  !> Read a layer back from its spill/output file if its geometry lives only there.
  subroutine RestoreIfSpilled( L )
    type(Layer), intent(inout) :: L
    integer :: n
    logical :: have_file
    if( .not. L%on_disk ) return
    if( .not. allocated( L%fileName ) ) error stop "RestoreIfSpilled: layer has no backing file"
    n = len_trim( L%fileName )
    if( n >= 4 ) then
       if( L%fileName(n-3:n) == '.oas' ) then
          ctr_errors = ctr_errors + 1
          write(*,'(A,A,A)') 'ERROR: layer was flushed to the OASIS file ', trim(L%fileName), &
               ' and cannot be read back; use it before the flush or write it to .bin/.snap'
          error stop "flushed OASIS layer used as an operand"
       end if
    end if
    inquire( file=L%fileName, exist=have_file )
    if( .not. have_file ) then
       ctr_errors = ctr_errors + 1
       write(*,'(3A)') 'ERROR: layer was flushed into the file of its design and cannot be read back: ', trim(L%fileName), &
            '; use it before the flush'
       error stop "flushed layer used as an operand"
    end if
    call RestoreSnapToLayer( L, L%fileName )
    L%on_disk = .false.
  end subroutine RestoreIfSpilled

  !> The layer is about to receive a new value: a spill file of the old value is stale.
  !> Only memory-db spill files (this run's temporaries) are deleted, never output files.
  logical function is_stream_layout_name( fn )
    character(len=*), intent(in) :: fn
    character(len=:), allocatable :: ext
    ext = lower_f( trim( fn(index(fn, '.', back=.true.)+1:) ) )
    is_stream_layout_name = ext == 'oas' .or. ext == 'oasis' .or. ext == 'gds' .or. ext == 'gdsii'
  end function is_stream_layout_name

  integer function quarter_turns_of( degrees, line_no ) result(k)
    real(real64), intent(in) :: degrees
    integer, intent(in) :: line_no
    k = nint( degrees / 90.0_real64 )
    if( degrees /= 90.0_real64 * k ) call ctr_syntax_error( line_no, &
         'exec run: box layers rotate by multiples of 90 degrees only' )
  end function quarter_turns_of

  !> Checks (and the unimplemented WORMHOLE) do not write their LHS.
  pure logical function op_keeps_lhs( op )
    character(len=*), intent(in) :: op
    op_keeps_lhs = trim(op) == 'ASSERT_ZERO' .or. trim(op) == 'ASSERT_THIN' .or. trim(op) == 'WORMHOLE'
  end function op_keeps_lhs

  !> A result layer starts empty and stateless: boxes, trapezoids, R-tree, PNUM, properties and
  !> state bits of an earlier `exec run` with the same name must not leak into the new result.
  subroutine ResetResultLayer( L )
    type(Layer), intent(inout) :: L
    call ClearLayer( L )
    L%layerState = LAYER_STATE_NONE
  end subroutine ResetResultLayer

  !> Layer il of db idb (il = 0: all of them) is not what its source file holds.
  subroutine note_converted( copy, original )
    character(len=*), intent(in) :: copy, original
    character(len=1024), allocatable :: grown(:,:)
    if( .not. allocated( converted ) ) allocate( converted(2,16) )
    if( n_converted == size( converted, 2 ) ) then
       allocate( grown( 2, 2*n_converted ) )
       grown(:,1:n_converted) = converted(:,1:n_converted)
       call move_alloc( grown, converted )
    end if
    n_converted = n_converted + 1
    converted(1,n_converted) = copy; converted(2,n_converted) = original
  end subroutine note_converted

  !> The file a design was declared with. Its properties (DEF2OASIS nets) are not in a converted copy.
  function DeclaredFile( path ) result( original )
    character(len=*), intent(in) :: path
    character(len=:), allocatable :: original
    integer :: k
    original = trim(path)
    do k = 1, n_converted
       if( converted(1,k) == path ) original = trim( converted(2,k) )
    end do
  end function DeclaredFile

  subroutine MarkHierDirty( idb, il )
    integer, intent(in) :: idb, il
    character(len=32) :: key
    logical :: ins
    if( il > 0 ) then
       write(key,'(I0,A,I0)') idb, ':', il
    else
       write(key,'(I0,A)') idb, ':*'
    end if
    call hash_put( hier_dirty, trim(key), 1, ins )
  end subroutine MarkHierDirty

  subroutine drop_hier_out( idb, il )
    use iso_c_binding, only: c_int
    integer, intent(in) :: idb, il
    interface
       subroutine ldb_hier_drop_result_c(db_id, layer_id) bind(C, name="ldb_hier_drop_result")
         import :: c_int
         integer(c_int), value :: db_id, layer_id
       end subroutine ldb_hier_drop_result_c
    end interface
    call ldb_hier_drop_result_c( int(idb, c_int), int(il, c_int) )
  end subroutine drop_hier_out

  subroutine try_write_hier_oasout( idb, il, outpath, lno, dt, lname, wrote, status, msg )
    use iso_c_binding, only: c_int, c_int64_t, c_size_t, c_char, c_null_char
    integer, intent(in) :: idb, il
    character(len=*), intent(in) :: outpath, lname
    integer(int64), intent(in) :: lno, dt
    logical, intent(out) :: wrote
    integer, intent(out) :: status
    character(len=:), allocatable, intent(out) :: msg
    interface
       function ldb_hier_has_result_c(db_id, layer_id) bind(C, name="ldb_hier_has_result")
         import :: c_int
         integer(c_int) :: ldb_hier_has_result_c
         integer(c_int), value :: db_id, layer_id
       end function ldb_hier_has_result_c
       function ldb_hier_write_oasis_c(db_id, layer_id, path, lno, dt, grid, lname, errbuf, errsz) &
            bind(C, name="ldb_hier_write_oasis")
         import :: c_int, c_int64_t, c_size_t, c_char
         integer(c_int) :: ldb_hier_write_oasis_c
         integer(c_int), value :: db_id, layer_id
         character(kind=c_char), intent(in) :: path(*), lname(*)
         integer(c_int64_t), value :: lno, dt, grid
         character(kind=c_char), intent(out) :: errbuf(*)
         integer(c_size_t), value :: errsz
       end function ldb_hier_write_oasis_c
    end interface
    character(len=16) :: ev
    integer :: evlen, rc, k
    character(kind=c_char, len=512) :: errbuf
    wrote = .false.; status = 0; msg = ''
    call get_environment_variable( 'MAGPARSER_OASIS_HIER', ev, evlen )
    if( evlen > 0 ) then
       if( ev(1:1) == '0' ) return
    end if
    if( ldb_hier_has_result_c( int(idb, c_int), int(il, c_int) ) == 0_c_int ) return
    errbuf = c_null_char
    rc = ldb_hier_write_oasis_c( int(idb, c_int), int(il, c_int), trim(outpath)//c_null_char, &
         int(lno, c_int64_t), int(dt, c_int64_t), int(GetPrecision(), c_int64_t), &
         trim(lname)//c_null_char, errbuf, int(len(errbuf), c_size_t) )
    if( rc == 1_c_int ) return        ! the cells overlap: the flat boxes, which do not, are written
    wrote = .true.
    if( rc /= 0_c_int ) then
       status = 1
       k = index( errbuf, c_null_char )
       if( k <= 1 ) then
          msg = 'hierarchical OASIS write failed'
       else
          msg = 'hierarchical OASIS writer: '//errbuf(1:k-1)
       end if
    else
       write(*,'(A,A)') 'INFO: wrote OASIS ', trim(outpath)
    end if
  end subroutine try_write_hier_oasout

  !> dst = map(src), box by box. Boxes that collapse are dropped; leaving the coordinate range
  !> is an error, never a wrapped or clamped result.
  subroutine TransformBoxLayer( src, dst, line_no, map, scale )
    type(Layer), intent(in)    :: src
    type(Layer), intent(inout) :: dst
    integer, intent(in)        :: line_no
    type(LatticeTransform), intent(in), optional :: map
    real(real64), intent(in), optional :: scale(2)
    integer(int64) :: i, k, nbad
    logical :: ok
    call ResetResultLayer( dst )
    if( src%n_used == 0 ) return
    allocate( dst%layer_boxes(src%n_used) )
    nbad = 0
    !$omp parallel do if(src%n_used >= 65536) private(i, ok) reduction(+:nbad)
    do i = 1, src%n_used
       if( present(scale) ) then
          call scale_box( scale(1), scale(2), src%layer_boxes(i), dst%layer_boxes(i), ok )
       else
          call transform_box( map, src%layer_boxes(i), dst%layer_boxes(i), ok )
       end if
       nbad = nbad + merge( 0_int64, 1_int64, ok )
    end do
    if( nbad > 0 ) call ctr_syntax_error( line_no, 'transformed boxes leave the int32 coordinate range' )
    k = 0
    do i = 1, src%n_used
       if( dst%layer_boxes(i)%x2 <= dst%layer_boxes(i)%x1 .or. dst%layer_boxes(i)%y2 <= dst%layer_boxes(i)%y1 ) cycle
       k = k + 1
       if( k /= i ) dst%layer_boxes(k) = dst%layer_boxes(i)
    end do
    dst%n_used = k
    dst%n_alloc = src%n_used
  end subroutine TransformBoxLayer

  !> dst = the bounding box of every polygon of src (boxes of different polygons may overlap)
  subroutine PolygonExtentsLayer( src, dst, name )
    type(Layer), intent(inout) :: src, dst
    character(len=*), intent(in) :: name
    integer(int64) :: i, o, np
    type(Box), allocatable :: bb(:)
    if( src%n_used == 0 ) then
       call ResetResultLayer( dst )
       return
    end if
    call LayerEnsureProperties( src, name )
    np = src%props%n_poly
    if( size( src%props%box_ord, kind=int64 ) /= src%n_used ) error stop "EXTENTS: polygon index out of date"
    allocate( bb(np) )
    do o = 1, np
       bb(o)%x1 = huge(bb(o)%x1); bb(o)%y1 = huge(bb(o)%y1)
       bb(o)%x2 = -huge(bb(o)%x2); bb(o)%y2 = -huge(bb(o)%y2)
    end do
    do i = 1, src%n_used
       o = src%props%box_ord(i)
       bb(o)%x1 = min( bb(o)%x1, src%layer_boxes(i)%x1 ); bb(o)%y1 = min( bb(o)%y1, src%layer_boxes(i)%y1 )
       bb(o)%x2 = max( bb(o)%x2, src%layer_boxes(i)%x2 ); bb(o)%y2 = max( bb(o)%y2, src%layer_boxes(i)%y2 )
    end do
    call ResetResultLayer( dst )
    allocate( dst%layer_boxes(np) )
    dst%layer_boxes(1:np) = bb(1:np)
    dst%n_used = np
    dst%n_alloc = np
  end subroutine PolygonExtentsLayer

  !> dst = src with every coordinate on the grid (gx, gy) dbu: c -> g * floor( (c + g/2) / g )
  subroutine SnapBoxLayer( src, dst, gx, gy, line_no )
    type(Layer), intent(in)    :: src
    type(Layer), intent(inout) :: dst
    integer(int64), intent(in) :: gx, gy
    integer, intent(in)        :: line_no
    integer(int64) :: i, k, c(4), lim
    call ResetResultLayer( dst )
    if( src%n_used == 0 ) return
    allocate( dst%layer_boxes(src%n_used) )
    lim = int( huge( dst%layer_boxes(1)%x1 ), int64 )
    k = 0
    do i = 1, src%n_used
       c(1) = snap1( int( src%layer_boxes(i)%x1, int64 ), gx ); c(2) = snap1( int( src%layer_boxes(i)%y1, int64 ), gy )
       c(3) = snap1( int( src%layer_boxes(i)%x2, int64 ), gx ); c(4) = snap1( int( src%layer_boxes(i)%y2, int64 ), gy )
       if( any( abs(c) > lim ) ) call ctr_syntax_error( line_no, 'snapped boxes leave the int32 coordinate range' )
       if( c(3) <= c(1) .or. c(4) <= c(2) ) cycle
       k = k + 1
       dst%layer_boxes(k) = Box( int(c(1), K_COORDINATE_KIND), int(c(2), K_COORDINATE_KIND), &
                                 int(c(3), K_COORDINATE_KIND), int(c(4), K_COORDINATE_KIND) )
    end do
    dst%n_used = k
    dst%n_alloc = src%n_used
  contains
    pure integer(int64) function snap1( v, g ) result(r)
      integer(int64), intent(in) :: v, g
      r = v + g/2
      r = r - modulo( r, g )
    end function snap1
  end subroutine SnapBoxLayer

  subroutine ForgetSpill( D, L )
    type(Design), intent(in) :: D
    type(Layer), intent(inout) :: L
    if( D%design_direction == DESIGN_DIRECTION_MEMORY .and. allocated( L%fileName ) ) then
       if( TempFileRegistered( L%fileName ) ) call TempFileUnlink( L%fileName )
    end if
    L%on_disk = .false.
  end subroutine ForgetSpill

  !> Module/global interpreter state a previous run in the same process (RPC worker, tests)
  !> may have changed: start every ParseControlFile from the defaults.
  subroutine ResetInterpreterState()
    current_tech = ''
    abort_on_xor = 0
    abort_on_assert_zero = 0
    debug_verbosity = 0
    temporary_layers = K_TEMPORARY_LAYER_MEMORY
    netxcheck_mode = 1
    connect_mode = -1
    block
      integer :: r
      do r = 1, n_connect_records           ! hierarchical plans of an earlier run
         call ConnectHierDrop( r )
      end do
    end block
    n_dag_uses = 0
    if( allocated( dag_eff ) ) deallocate( dag_eff )
    call BandResetState()     !> band_override and the heal-once cache (band_exec.f90)
    call TrapMorphSetCorner( 2, 64 )
    call AnyAngleResetState() !> anyangle_on, cached AA env toggles, sweep arenas (anyangle_ops.f90)
  end subroutine ResetInterpreterState

  !> Tech aliases (`var tech`) give one layer several names (met1, MET1, L68_20 ...), but the
  !> liveness table is keyed by the spelled name. For design D (db index di, just loaded and
  !> aliased) compute the last use of every layer *index* over all names that resolve to it,
  !> so the GC never frees a layer that is still used under another name.
  subroutine dag_build_eff( D, di, ndb )
    type(Design), intent(in) :: D
    integer, intent(in) :: di, ndb
    integer :: i, c, li
    logical :: found
    if( .not. allocated( dag_eff ) ) allocate( dag_eff( ndb ) )
    if( di > size( dag_eff ) ) return
    if( allocated( dag_eff(di)%last ) ) deallocate( dag_eff(di)%last )
    if( .not. allocated( D%layers ) .or. .not. allocated( D%designName ) ) return
    allocate( dag_eff(di)%last( size( D%layers ) ) )
    dag_eff(di)%last = 0
    if( .not. allocated( dag_use_key ) ) return
    do i = 1, n_dag_uses
       c = index( dag_use_key(i), ':' )
       if( c <= 1 ) cycle
       if( dag_use_key(i)(1:c-1) /= D%designName ) cycle
       call hash_get( D%ht, trim(dag_use_key(i)(c+1:)), li, found )
       if( .not. found .or. li < 1 .or. li > size( D%layers ) ) cycle
       dag_eff(di)%last(li) = max( dag_eff(di)%last(li), dag_use_line(i) )
    end do
  end subroutine dag_build_eff

end module ControlModule

