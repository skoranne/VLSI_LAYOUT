! File   : anyangle_ops.f90
! Author : Sandeep Koranne (C) 2026. All rights reserved.
! Purpose: MAGPARSER integration of the any-angle engine (TrapMergeModule / TrapPNumModule).
!
!   * LoadAnyAngleLayers   after a design is loaded with `var anyangle 1` (or MAGPARSER_ANYANGLE=1):
!                          every layer with a non-axis-parallel edge is re-read exactly (polygon
!                          iterator, no strip approximation) and merged into its canonical
!                          trapezoid set (Layer%traps). Manhattan layers keep their boxes.
!   * AnyAngleBoolean      two-layer OR / AND / NOT / XOR and single-layer self-overlap AND on
!                          any operands (boxes, trapezoids or both): one joint snap rounding of
!                          A and B, one predicate sweep. A Manhattan result is stored as boxes
!                          (every downstream operation works on it), anything else as trapezoids.
!   * AnyAngleMeasure      `exec measure` of an any-angle layer: PNUM polygons, holes, vertices,
!                          exact area, perimeter (same definitions as measure.f90).
!   * AnyAngleDigest       content hash of an any-angle layer (MAGPARSER_LAYER_DIGEST).
!
! Operands that are any-angle layers are fed back to the engine as their exact lattice polygons
! (db/trap_out.cpp, ldb_trapset_polys). MAGPARSER_FORCE_TRAP=1 (testing) sends Manhattan operands
! through the engine as well.
module AnyAngleOpsModule
  use, intrinsic :: iso_fortran_env, only: int32, int64, real64
  use, intrinsic :: iso_c_binding
  use omp_lib
  use DesignModule
  use GeometryModule, only: reset_to_infinity, Box
  use CommonModule, only: GetPrecision
  use hash_mod, only: hash_create, hash_put
  use LayerMeasureModule, only: LayerMeasures
  use WideIntModule
  use TrapezoidModule
  use TrapOutCapiModule
  use TrapMergeModule
  use TrapPNumModule
  use TrapTopoModule
  use TrapMorphModule
  use TrapCompactModule
  use OutlineStoreModule
  use BandBooleanModule
  use TrapPredModule
  implicit none
  private

  public :: DxfUnitsPerMicron
  public :: AnyAngleEnabled, AnyAngleForce, AnyAngleSetEnabled, LoadAnyAngleLayers, LoadDxfDesign, AnyAngleLayerPolys
  public :: AnyAngleLayerOutlines
  public :: TOP_OR, TOP_AND, TOP_NOT, TOP_XOR, TOP_BNOTA, TOP_SELF2
  public :: AnyAngleTopo, AnyAngleTopoCode, AnyAngleMorph, AnyAngleMorphPair
  public :: AnyAnglePredCode, AnyAngleParsePredArgs, AnyAnglePredicate
  public :: AnyAngleLayerTraps, AnyAngleStoreTraps, AnyAngleLayerConnected
  public :: AnyAngleBoolean, AnyAngleMeasure, AnyAngleDigest, AnyAngleOpFromChar, AnyAngleOpFromName
  public :: AnyAngleResetState, AnyAngleSetBand

  !> per-run state (AnyAngleResetState clears it between RPC jobs): the any-angle switch and
  !> the cached MAGPARSER_AA_PROFILE / MAGPARSER_AA_POLYCACHE environment toggles
  logical, save :: anyangle_on = .false., anyangle_env_read = .false.
  logical, save :: aa_prof_init = .false., aa_prof_on = .false.
  logical, save :: aa_pc_init = .false., aa_pc_on = .true.
  !> Banded execution (BandBooleanModule; same result as one pass, bounded memory): edges per band,
  !> 0 = always one pass, < 0 = automatic. `var anyangle_band N` or MAGPARSER_AA_BAND_EDGES=N.
  integer(int64), save :: aa_band_edges = -1
  logical, save :: aa_band_set = .false., aa_band_env_read = .false.
  integer(int64), parameter :: K_AUTO_MIN = 400000_int64      !< automatic: one pass below this many edges
  integer(int64), parameter :: K_AUTO_LO = 16384_int64, K_AUTO_HI = 65536_int64   !< edges per band
  integer(int64), parameter :: K_AUTO_ALL = 2097152_int64     !< edges in all bands at work

  !> What shape_callback fills: the outlines of each selected layer, its polygons and the slanted ones.
  type :: ShapeCtx
     type(OutlineSet), allocatable :: s(:)
     integer(int64), allocatable :: np(:), nslant(:)
     integer :: status = 0
  end type ShapeCtx

  interface
     function ldb_stream_shapes(path, cell, nsel, layers, dts, cb, ud, nshapes, err, errsz) result(rc) &
          bind(c, name='ldb_stream_shapes')
       import :: c_ptr, c_funptr, c_char, c_int, c_int64_t, c_size_t
       character(kind=c_char), intent(in) :: path(*), cell(*)
       integer(c_int), value :: nsel
       integer(c_int), intent(in) :: layers(*), dts(*)
       type(c_funptr), value :: cb
       type(c_ptr), value :: ud
       integer(c_int64_t), intent(out) :: nshapes
       character(kind=c_char), intent(inout) :: err(*)
       integer(c_size_t), value :: errsz
       integer(c_int) :: rc
     end function ldb_stream_shapes
     function ldb_stream_slanted(layer, dt) result(r) bind(c, name='ldb_stream_slanted')
       import :: c_int
       integer(c_int), value :: layer, dt
       integer(c_int) :: r
     end function ldb_stream_slanted
     function ldb_polys_load(path, nsel, layers, dts, err, errsz) result(h) bind(c, name='ldb_polys_load')
       import :: c_ptr, c_char, c_int, c_size_t
       character(kind=c_char), intent(in) :: path(*)
       integer(c_int), value :: nsel
       integer(c_int), intent(in) :: layers(*), dts(*)
       character(kind=c_char), intent(inout) :: err(*)
       integer(c_size_t), value :: errsz
       type(c_ptr) :: h
     end function ldb_polys_load
     function ldb_polys_load2(path, nlibs, libs, nsel, layers, dts, win, err, errsz) result(h) &
          bind(c, name='ldb_polys_load2')
       import :: c_ptr, c_char, c_int, c_size_t
       character(kind=c_char), intent(in) :: path(*)
       integer(c_int), value :: nlibs
       type(c_ptr), intent(in) :: libs(*)
       integer(c_int), value :: nsel
       integer(c_int), intent(in) :: layers(*), dts(*)
       type(c_ptr), value :: win
       character(kind=c_char), intent(inout) :: err(*)
       integer(c_size_t), value :: errsz
       type(c_ptr) :: h
     end function ldb_polys_load2
     function ldb_polys_load3(path, nlibs, libs, nsel, layers, dts, win, cell, err, errsz) result(h) &
          bind(c, name='ldb_polys_load3')
       import :: c_ptr, c_char, c_int, c_size_t
       character(kind=c_char), intent(in) :: path(*)
       integer(c_int), value :: nlibs
       type(c_ptr), intent(in) :: libs(*)
       integer(c_int), value :: nsel
       integer(c_int), intent(in) :: layers(*), dts(*)
       type(c_ptr), value :: win
       character(kind=c_char), intent(in) :: cell(*)
       character(kind=c_char), intent(inout) :: err(*)
       integer(c_size_t), value :: errsz
       type(c_ptr) :: h
     end function ldb_polys_load3
     function ldb_polys_count(h, k, nvert) result(n) bind(c, name='ldb_polys_count')
       import :: c_ptr, c_int, c_int64_t
       type(c_ptr), value :: h
       integer(c_int), value :: k
       integer(c_int64_t), intent(out) :: nvert
       integer(c_int64_t) :: n
     end function ldb_polys_count
     subroutine ldb_polys_get(h, k, poff, xs, ys) bind(c, name='ldb_polys_get')
       import :: c_ptr, c_int, c_int64_t
       type(c_ptr), value :: h
       integer(c_int), value :: k
       integer(c_int64_t), intent(out) :: poff(*), xs(*), ys(*)
     end subroutine ldb_polys_get
     subroutine ldb_polys_free(h) bind(c, name='ldb_polys_free')
       import :: c_ptr
       type(c_ptr), value :: h
     end subroutine ldb_polys_free
     function ldb_dxf_load(path, tol_dbu, dbu_um, unit_um, layermap, err, errsz) result(h) &
          bind(c, name='ldb_dxf_load')
       import :: c_ptr, c_char, c_double, c_size_t
       character(kind=c_char), intent(in) :: path(*), layermap(*)
       real(c_double), value :: tol_dbu, dbu_um, unit_um
       character(kind=c_char), intent(inout) :: err(*)
       integer(c_size_t), value :: errsz
       type(c_ptr) :: h
     end function ldb_dxf_load
     function ldb_dxf_nlayers(h) result(n) bind(c, name='ldb_dxf_nlayers')
       import :: c_ptr, c_int
       type(c_ptr), value :: h
       integer(c_int) :: n
     end function ldb_dxf_nlayers
     subroutine ldb_dxf_layer(h, k, layer, dt, name, namesz) bind(c, name='ldb_dxf_layer')
       import :: c_ptr, c_int, c_char, c_size_t
       type(c_ptr), value :: h
       integer(c_int), value :: k
       integer(c_int), intent(out) :: layer, dt
       character(kind=c_char), intent(inout) :: name(*)
       integer(c_size_t), value :: namesz
     end subroutine ldb_dxf_layer
  end interface

contains

  ! ------------------------------------------------------------------ switches

  logical function AnyAngleEnabled()
    character(len=16) :: v
    integer :: ln, st
    if (.not. anyangle_env_read) then
       anyangle_env_read = .true.
       call get_environment_variable('MAGPARSER_ANYANGLE', v, ln, st)
       if (st == 0 .and. ln > 0) anyangle_on = v(1:1) /= '0'
    end if
    AnyAngleEnabled = anyangle_on
  end function AnyAngleEnabled

  subroutine AnyAngleSetEnabled(on)
    logical, intent(in) :: on
    anyangle_env_read = .true.
    anyangle_on = on
  end subroutine AnyAngleSetEnabled

  !> MAGPARSER_FORCE_TRAP=1: run every supported Boolean through the engine (testing).
  logical function AnyAngleForce()
    character(len=16) :: v
    integer :: ln, st
    call get_environment_variable('MAGPARSER_FORCE_TRAP', v, ln, st)
    AnyAngleForce = st == 0 .and. ln > 0 .and. v(1:1) /= '0'
  end function AnyAngleForce

  !> CTR operator character -> TOP_* (0: not a Boolean the engine handles).
  integer(int32) function AnyAngleOpFromChar(c) result(op)
    character(len=*), intent(in) :: c
    select case (c)
    case ('+');           op = TOP_OR
    case ('*');           op = TOP_AND
    case ('@', '!', '~'); op = TOP_NOT
    case ('^');           op = TOP_XOR
    case default;         op = -1
    end select
  end function AnyAngleOpFromChar

  !> CTR operator word -> TOP_* (-1: not handled). Single-layer AND (B = nothing) is TOP_SELF2.
  pure integer(int32) function AnyAngleOpFromName(w, single) result(op)
    character(len=*), intent(in) :: w
    logical, intent(in) :: single
    select case (w)
    case ('OR', 'OR2');            op = TOP_OR
    case ('AND2', 'FRAMEAND');     op = TOP_AND
    case ('NOT', 'FRAMENOT', 'ANDNOT'); op = TOP_NOT
    case ('XOR');                  op = TOP_XOR
    case ('AND')                   !> MAGPARSER AND is the single-layer self-overlap (B ignored)
       op = TOP_SELF2
    case default;                  op = -1
    end select
    if (single .and. op == TOP_SELF2) op = TOP_SELF2
  end function AnyAngleOpFromName

  ! ------------------------------------------------------------------ loading

  !> Re-read the layers of d that have non-Manhattan shapes exactly, as canonical trapezoids.
  !> lib_files: the library files of `decl hierdesign d = LIB... TOP` (cells of TOP are
  !> resolved through them; without them a wrapper top file re-reads as empty).
  subroutine LoadAnyAngleLayers(d, path, lib_files, n_libs, cell)
    type(Design), intent(inout), target :: d
    character(len=*), intent(in) :: path
    character(len=*), intent(in), optional :: lib_files(:)
    integer, intent(in), optional :: n_libs
    character(len=*), intent(in), optional :: cell     !> flatten from this cell only (decl celldesign)
    character(kind=c_char), allocatable :: ccell(:)
    character(kind=c_char), allocatable, target :: libbuf(:)
    type(c_ptr), allocatable :: libp(:)
    integer :: nl, ll, off
    integer(int64) :: npoly_total
    integer(c_int), allocatable :: lay(:), dt(:)
    integer, allocatable :: idx(:)
    integer :: i, nsel, ios, p, q
    type(c_ptr) :: h
    character(kind=c_char) :: err(1024)
    character(kind=c_char), allocatable :: cpath(:)
    integer(int64) :: npoly, nvert, j, nslant
    integer(int64), allocatable :: poff(:), px(:), py(:)
    type(OutlineSet) :: src
    integer :: status
    real(real64) :: t0, t1
    character(len=1024) :: nm
    logical :: done
    if (.not. allocated(d%layers)) return
    allocate(lay(size(d%layers)), dt(size(d%layers)), idx(size(d%layers)))
    nsel = 0
    do i = 1, size(d%layers)
       nm = d%layerNames(i)
       if (len_trim(nm) == 0) cycle                 ! unused layer slot
       p = index(nm, '_D')
       if (nm(1:1) /= 'L' .or. p == 0) then
          ! Not addressable by (layer, datatype): any slanted shapes on it stay strip-approximated.
          write(*, '(A,A,A)') 'WARNING: anyangle: layer ', trim(nm), &
               ' is not named L<n>_D<m>; it keeps the rectilinear strip approximation'
          cycle
       end if
       read(nm(2:p - 1), *, iostat=ios) lay(nsel + 1)
       if (ios /= 0) then
          write(*, '(A,A,A)') 'WARNING: anyangle: layer ', trim(nm), &
               ' has non-numeric layer id; it keeps the rectilinear strip approximation'
          cycle
       end if
       read(nm(p + 2:), *, iostat=ios) dt(nsel + 1)
       if (ios /= 0) then
          write(*, '(A,A,A)') 'WARNING: anyangle: layer ', trim(nm), &
               ' has non-numeric datatype; it keeps the rectilinear strip approximation'
          cycle
       end if
       nsel = nsel + 1
       idx(nsel) = i
    end do
    if (nsel == 0) return
    t0 = omp_get_wtime()
    allocate(cpath(len_trim(path) + 1))
    do q = 1, len_trim(path)
       cpath(q) = path(q:q)
    end do
    cpath(len_trim(path) + 1) = c_null_char
    err = c_null_char
    nl = 0
    if (present(lib_files) .and. present(n_libs)) nl = n_libs
    allocate(ccell(1)); ccell(1) = c_null_char
    if (present(cell)) then
       deallocate(ccell); allocate(ccell(len_trim(cell) + 1))
       do q = 1, len_trim(cell)
          ccell(q) = cell(q:q)
       end do
       ccell(len_trim(cell) + 1) = c_null_char
    end if
    npoly_total = 0
    if (nl == 0 .and. stream_shapes_on()) then
       call load_streamed(d, path, cpath, ccell, nsel, idx, lay, dt, npoly_total, done)
       if (done) then
          write(*, '(A,F0.3,A)') 'INFO: anyangle load done (', omp_get_wtime() - t0, ' s)'
          return
       end if
    end if
    if (nl > 0 .or. size(ccell) > 1) then
       allocate(libbuf(max(1, sum([(len_trim(lib_files(q)) + 1, q = 1, nl)]))), libp(max(nl, 1)))
       off = 0
       do q = 1, nl
          ll = len_trim(lib_files(q))
          do p = 1, ll
             libbuf(off + p) = lib_files(q)(p:p)
          end do
          libbuf(off + ll + 1) = c_null_char
          libp(q) = c_loc(libbuf(off + 1))
          off = off + ll + 1
       end do
       h = ldb_polys_load3(cpath, int(nl, c_int), libp, int(nsel, c_int), lay, dt, c_null_ptr, ccell, &
            err, int(size(err), c_size_t))
    else
       h = ldb_polys_load(cpath, int(nsel, c_int), lay, dt, err, int(size(err), c_size_t))
    end if
    if (.not. c_associated(h)) then
       write(*, '(A,A,A,I0,A)') 'ERROR: anyangle: cannot re-read ', trim(path), '; all ', nsel, &
            ' layers keep the rectilinear strip approximation (results are NOT exact)'
       return
    end if
    do i = 1, nsel
       npoly = ldb_polys_count(h, int(i - 1, c_int), nvert)
       npoly_total = npoly_total + npoly
       allocate(poff(npoly + 1), px(max(nvert, 1_int64)), py(max(nvert, 1_int64)))
       call ldb_polys_get(h, int(i - 1, c_int), poff, px, py)
       nslant = 0
       !$omp parallel do reduction(+:nslant) schedule(dynamic, 4096)
       do j = 1, npoly
          if (poly_is_slanted(px, py, poff(j), poff(j + 1) - 1)) nslant = nslant + 1
       end do
       !$omp end parallel do
       if (nslant > 0) then
          t1 = omp_get_wtime()
          call OutlineRelease(src)
          call OutlineAppend(src, npoly, poff, px, py, status)
          deallocate(poff, px, py)
          allocate(poff(1), px(1), py(1))
          if (status == 0) call merge_loaded(d, idx(i), src, npoly, nslant, t1)
          if (status /= 0) write(*, '(A,A,A,I0,A)') 'ERROR: anyangle: layer ', trim(d%layerNames(idx(i))), &
               ' keeps the rectilinear strip approximation of ', nslant, ' slanted polygons (results are NOT exact)'
       end if
       deallocate(poff, px, py)
    end do
    call ldb_polys_free(h)
    if (npoly_total == 0) then
       ! The exact re-read found nothing although the design has layers: e.g. a top file whose
       ! cells live in libraries that were not attached. Continuing would silently keep the
       ! strip approximation of every rotated shape.
       write(*, '(A,A,A,I0,A)') 'ERROR: anyangle: exact re-read of ', trim(path), ' returned no polygons for ', &
            nsel, ' loaded layers'
       error stop 'anyangle: exact re-read returned no polygons'
    end if
    write(*, '(A,F0.3,A)') 'INFO: anyangle load done (', omp_get_wtime() - t0, ' s)'
  end subroutine LoadAnyAngleLayers

  !> MAGPARSER_OASIS_STREAM=0: every design through the full reader, the exact shapes too.
  logical function stream_shapes_on()
    character(len=8) :: v
    integer :: ln, st
    call get_environment_variable('MAGPARSER_OASIS_STREAM', v, ln, st)
    stream_shapes_on = .not. (st == 0 .and. ln > 0 .and. v(1:1) == '0')
  end function stream_shapes_on

  !> The layer d%layers(l) becomes the merged polygons of src (npoly, of which nslant are slanted). A failure
  !> ends the run: the layer is lost, and its approximation would not be an exact result.
  subroutine merge_loaded(d, l, src, npoly, nslant, t1)
    type(Design), intent(inout), target :: d
    integer, intent(in) :: l
    type(OutlineSet), intent(inout) :: src
    integer(int64), intent(in) :: npoly, nslant
    real(real64), intent(in) :: t1
    type(OutlineSet) :: none
    type(TrapMergeStats) :: st
    integer(int64) :: ntrap
    integer :: status
    call prepare_outlines(src)
    call bool_outlines(src, none, TOP_OR, d%layers(l), st, status, seams=.false.)
    if (status /= 0 .or. st%anomalies /= 0) then
       write(*, '(A,A,A,I0,A,I0)') 'ERROR: anyangle: merge of ', trim(d%layerNames(l)), &
            ' failed: status=', status, ' anomalies=', st%anomalies
       error stop 'anyangle: merge of a loaded layer failed'
    end if
    ntrap = d%layers(l)%n_traps
    if (ntrap > 0) then                     !> else demoted to boxes: nothing slanted left
       call OutlineMove(src, d%layers(l)%outl)
       d%layers(l)%outl_n = -1
    end if
    write(*, '(A,A,A,I0,A,I0,A,I0,A,F0.3,A)') 'INFO: anyangle layer ', trim(d%layerNames(l)), &
         ': polygons=', npoly, ' slanted=', nslant, ' trapezoids=', ntrap, ' (', omp_get_wtime() - t1, ' s)'
  end subroutine merge_loaded

  !> The exact shapes of an OASIS file in batches, packed as they come: memory does not grow with the file
  !> once the packed sets go to disk (cold_file.c). done = .false.: not such a file, nothing changed.
  subroutine load_streamed(d, path, cpath, ccell, nsel, idx, lay, dt, npoly_total, done)
    type(Design), intent(inout), target :: d
    character(len=*), intent(in) :: path
    character(kind=c_char), intent(in) :: cpath(*), ccell(*)
    integer, intent(in) :: nsel, idx(:)
    integer(c_int), intent(in) :: lay(:), dt(:)
    integer(int64), intent(out) :: npoly_total
    logical, intent(out) :: done
    integer(int64), parameter :: K_SORT_VERT = 16777216_int64  !< vertices sorted in memory at once
    real(real64), parameter :: K_REACH = 2.0_real64            !< decodes per chunk before the set is sorted anew
    type(ShapeCtx), target :: ctx
    integer(c_int), allocatable :: l2(:), d2(:)
    integer, allocatable :: at(:)
    logical, allocatable :: must(:)
    integer(int64) :: band
    character(kind=c_char) :: err(1024)
    integer(c_int64_t) :: ns
    integer(c_int) :: rc, sl
    integer :: i, n, k, st
    real(real64) :: t1
    integer(int64) :: c
    done = .false.; npoly_total = 0
    allocate(l2(nsel), d2(nsel), at(nsel), must(nsel))
    n = 0
    do i = 1, nsel
       sl = ldb_stream_slanted(lay(i), dt(i))
       if (sl == 0) cycle                                      ! its boxes are exact
       n = n + 1
       l2(n) = lay(i); d2(n) = dt(i); at(n) = idx(i); must(n) = sl == 1
    end do
    if (n == 0) then
       done = .true.; return
    end if
    t1 = omp_get_wtime()
    allocate(ctx%s(n), ctx%np(n), ctx%nslant(n))
    ctx%np = 0; ctx%nslant = 0
    err = c_null_char
    rc = ldb_stream_shapes(cpath, ccell, int(n, c_int), l2, d2, c_funloc(shape_callback), c_loc(ctx), ns, &
         err, int(size(err), c_size_t))
    if (rc /= 0 .or. ctx%status /= 0) then
       do i = 1, n
          call OutlineRelease(ctx%s(i))
       end do
       if (any(must(1:n))) then
          write(*, '(A,A,A,I0,A,I0,1X,200A)') 'ERROR: anyangle: cannot read the shapes of ', trim(path), ': rc=', rc, &
               ' status=', ctx%status, (err(k), k = 1, min(200, first_null(err) - 1))
          error stop 'anyangle: exact shapes not readable'
       end if
       return
    end if
    npoly_total = ns
    if (npoly_total == 0 .and. .not. any(must(1:n))) return    ! the full reader reports it
    write(*, '(A,I0,A,F0.3,A)') 'INFO: anyangle shapes streamed: polygons=', sum(ctx%np), ' (', omp_get_wtime() - t1, ' s)'
    do i = 1, n
       if (ctx%nslant(i) == 0 .and. .not. must(i)) then
          call OutlineRelease(ctx%s(i))
          cycle
       end if
       if (ctx%np(i) == 0) then                                ! slanted shapes without area
          call ClearLayer(d%layers(at(i)))
          cycle
       end if
       t1 = omp_get_wtime()
       do c = 1, ctx%s(i)%nch
          associate (h => ctx%s(i)%ch(c))
            d%DESIGN_EXTENT%x1 = min(d%DESIGN_EXTENT%x1, int(h%x1, kind(d%DESIGN_EXTENT%x1)))
            d%DESIGN_EXTENT%y1 = min(d%DESIGN_EXTENT%y1, int(h%y1, kind(d%DESIGN_EXTENT%y1)))
            d%DESIGN_EXTENT%x2 = max(d%DESIGN_EXTENT%x2, int(h%x2, kind(d%DESIGN_EXTENT%x2)))
            d%DESIGN_EXTENT%y2 = max(d%DESIGN_EXTENT%y2, int(h%y2, kind(d%DESIGN_EXTENT%y2)))
          end associate
       end do
       band = aa_band_target()
       if (band < 0) band = K_AUTO_HI
       if (band > 0 .and. OutlineReach(ctx%s(i), max(1_int64, band)) > K_REACH) then
          call OutlineRegroup(ctx%s(i), K_SORT_VERT, st)
          write(*, '(A,A,A,F0.3,A)') 'INFO: anyangle layer ', trim(d%layerNames(at(i))), &
               ': outlines sorted by rows (', omp_get_wtime() - t1, ' s)'
       else
          call OutlineRecode(ctx%s(i), st)
       end if
       if (st /= 0) error stop 'anyangle: outlines not readable'
       call merge_loaded(d, at(i), ctx%s(i), ctx%np(i), ctx%nslant(i), t1)
       call OutlineRelease(ctx%s(i))
    end do
    done = .true.
  contains
    integer function first_null(e) result(j)
      character(kind=c_char), intent(in) :: e(:)
      do j = 1, size(e)
         if (e(j) == c_null_char) return
      end do
    end function first_null
  end subroutine load_streamed

  !> np polygons of selection k (from 0), n(i) vertices each; k < 0: what came so far does not count.
  integer(c_int) function shape_callback(ud, k, np, n, nv, xy) result(stop_now) bind(c)
    type(c_ptr), value :: ud, n, xy
    integer(c_int), value :: k
    integer(c_int64_t), value :: np, nv
    type(ShapeCtx), pointer :: ctx
    integer(c_int32_t), pointer :: cn(:), v(:,:)
    integer(int64), allocatable :: poff(:), px(:), py(:)
    integer(int64) :: i, ns
    integer :: j
    stop_now = 0
    call c_f_pointer(ud, ctx)
    if (k < 0) then
       do j = 1, size(ctx%s)
          call OutlineRelease(ctx%s(j))
       end do
       ctx%np = 0; ctx%nslant = 0
       return
    end if
    if (np <= 0) return
    call c_f_pointer(n, cn, [np]); call c_f_pointer(xy, v, [2_int64, int(nv, int64)])
    allocate(poff(np + 1), px(nv), py(nv))
    poff(1) = 1
    do i = 1, np
       poff(i + 1) = poff(i) + cn(i)
    end do
    ns = 0
    !$omp parallel
    !$omp do schedule(static)
    do i = 1, nv
       px(i) = v(1, i); py(i) = v(2, i)
    end do
    !$omp end do
    !$omp do reduction(+:ns) schedule(dynamic, 4096)
    do i = 1, np
       if (poly_is_slanted(px, py, poff(i), poff(i + 1) - 1)) ns = ns + 1
    end do
    !$omp end do
    !$omp end parallel
    j = int(k) + 1
    ctx%np(j) = ctx%np(j) + np; ctx%nslant(j) = ctx%nslant(j) + ns
    call OutlineAppend(ctx%s(j), int(np, int64), poff, px, py, ctx%status, quick=.true.)
    if (ctx%status /= 0) stop_now = 1
  end function shape_callback

  !> Database units per micron a DXF drawing is converted to: MAGPARSER_DXF_DBU (um), else the unit of the run.
  real(real64) function DxfUnitsPerMicron() result(u)
    character(len=64) :: v
    real(real64) :: dbu
    integer :: ln, ist
    u = real( GetPrecision(), real64 )
    call get_environment_variable('MAGPARSER_DXF_DBU', v, ln, ist)
    if (ist /= 0 .or. ln == 0) return
    read(v, *, iostat=ist) dbu
    if (ist == 0) then
       if (dbu > 0.0_real64) u = 1.0_real64 / dbu
    end if
  end function DxfUnitsPerMicron

  !> Load a DXF drawing (db/dxf_reader) as a design of exact any-angle layers.
  !> Curves are flattened to a chord sagitta <= MAGPARSER_DXF_TOL dbu (default 1); the database
  !> unit is MAGPARSER_DXF_DBU um (default 0.001); MAGPARSER_DXF_UNIT overrides $INSUNITS (um per
  !> drawing unit) and MAGPARSER_DXF_LAYERMAP names a "NAME L D" map. Every DXF layer becomes
  !> L<n>_D<m>; its loops are merged with their nesting orientation kept (cw holes subtract).
  !> Enables the any-angle engine for the rest of the run.
  subroutine LoadDxfDesign(d, MAX_LAYERS, path)
    type(Design), intent(inout), target :: d
    integer, intent(in) :: MAX_LAYERS
    character(len=*), intent(in) :: path
    character(kind=c_char), allocatable :: cpath(:), cmap(:)
    character(kind=c_char) :: err(1024), cname(256)
    character(len=1024) :: mapf
    character(len=64) :: a1, a2, a3, a4, v
    type(c_ptr) :: h
    integer :: k, q, nl, ln, ist, li
    integer(c_int) :: lnum, dnum
    real(c_double) :: tol, dbu, unit
    integer(int64) :: npoly, nvert, ntrap
    integer(int64), allocatable :: poff(:), px(:), py(:)
    type(Trapezoid), allocatable :: traps(:)
    type(TrapMergeStats) :: st
    integer :: status
    logical :: ins
    real(real64) :: t0
    t0 = omp_get_wtime()
    tol = 1.0_c_double; dbu = 1.0_c_double / DxfUnitsPerMicron(); unit = 0.0_c_double; mapf = ''
    call get_environment_variable('MAGPARSER_DXF_TOL', v, ln, ist)
    if (ist == 0 .and. ln > 0) read(v, *, iostat=ist) tol
    call get_environment_variable('MAGPARSER_DXF_UNIT', v, ln, ist)
    if (ist == 0 .and. ln > 0) read(v, *, iostat=ist) unit
    call get_environment_variable('MAGPARSER_DXF_LAYERMAP', mapf, ln, ist)
    if (ist /= 0) mapf = ''
    allocate(cpath(len_trim(path) + 1), cmap(len_trim(mapf) + 1))
    do q = 1, len_trim(path)
       cpath(q) = path(q:q)
    end do
    cpath(len_trim(path) + 1) = c_null_char
    do q = 1, len_trim(mapf)
       cmap(q) = mapf(q:q)
    end do
    cmap(len_trim(mapf) + 1) = c_null_char
    err = c_null_char
    if (allocated(d%layers)) deallocate(d%layers)
    if (allocated(d%layerNames)) deallocate(d%layerNames)
    allocate(d%layers(MAX_LAYERS), d%layerNames(MAX_LAYERS))
    d%layerNames = ''
    call hash_create(d%ht, MAX_LAYERS * 4)
    call reset_to_infinity(d%DESIGN_EXTENT)
    h = ldb_dxf_load(cpath, tol, dbu, unit, cmap, err, int(size(err), c_size_t))
    if (.not. c_associated(h)) then
       write(*, '(A,A)') 'ERROR: ', trim(c_to_f(err))
       error stop 'dxf: cannot load'
    end if
    call AnyAngleSetEnabled(.true.)
    nl = ldb_dxf_nlayers(h)
    if (nl > MAX_LAYERS) write(*, '(A,I0,A,I0,A)') 'WARNING: ', nl - MAX_LAYERS, &
         ' DXF layer(s) not loaded (max_layers=', MAX_LAYERS, ')'
    li = 0
    do k = 1, min(nl, MAX_LAYERS)
       cname = c_null_char
       call ldb_dxf_layer(h, int(k - 1, c_int), lnum, dnum, cname, int(size(cname), c_size_t))
       li = li + 1
       write(a1, '("L",I0,"_D",I0)') lnum, dnum
       write(a2, '("L",I0,"_",I0)') lnum, dnum
       write(a3, '(I0,":",I0)') lnum, dnum
       write(a4, '(I0,"_",I0)') lnum, dnum
       d%layerNames(li) = trim(a1)
       d%layers(li)%n_used = 0; d%layers(li)%n_alloc = 0
       d%layers(li)%layerState = LAYER_STATE_NONE
       call hash_put(d%ht, trim(a1), li, ins)
       call hash_put(d%ht, trim(a2), li, ins)
       call hash_put(d%ht, trim(a3), li, ins)
       call hash_put(d%ht, trim(a4), li, ins)
       npoly = ldb_polys_count(h, int(k - 1, c_int), nvert)
       allocate(poff(npoly + 1), px(max(nvert, 1_int64)), py(max(nvert, 1_int64)))
       call ldb_polys_get(h, int(k - 1, c_int), poff, px, py)
       if (nvert > 0) then
          d%DESIGN_EXTENT%x1 = int(min(int(d%DESIGN_EXTENT%x1, int64), minval(px(1:nvert))), kind(d%DESIGN_EXTENT%x1))
          d%DESIGN_EXTENT%y1 = int(min(int(d%DESIGN_EXTENT%y1, int64), minval(py(1:nvert))), kind(d%DESIGN_EXTENT%y1))
          d%DESIGN_EXTENT%x2 = int(max(int(d%DESIGN_EXTENT%x2, int64), maxval(px(1:nvert))), kind(d%DESIGN_EXTENT%x2))
          d%DESIGN_EXTENT%y2 = int(max(int(d%DESIGN_EXTENT%y2, int64), maxval(py(1:nvert))), kind(d%DESIGN_EXTENT%y2))
       end if
       st = TrapMergeStats()
       call TrapMergePolygons(npoly, poff, px, py, traps, ntrap, st, status, oriented=.true.)
       if (status /= 0 .or. st%anomalies /= 0) then
          write(*, '(A,A,A,I0,A,I0)') 'ERROR: dxf: merge of ', trim(a1), ' failed: status=', status, &
               ' anomalies=', st%anomalies
          error stop 'dxf: merge failed'
       end if
       ! Only the merged trapezoids are kept: the raw loops carry hole orientation, which the
       ! normalising re-merge of layer_polys would lose.
       call store_traps(d%layers(li), traps, ntrap)
       write(*, '(A,A,A,A,A,I0,A,I0,A,I0)') 'INFO: dxf layer ', trim(c_to_f(cname)), ' -> ', trim(a1), &
            ': loops=', npoly, ' vertices=', nvert, ' trapezoids=', ntrap
       deallocate(poff, px, py)
       if (allocated(traps)) deallocate(traps)
    end do
    call ldb_polys_free(h)
    write(*, '(A,I0,A,A,A,F0.3,A)') 'INFO: Loaded ', li, ' DXF layers from ', trim(path), ' (', &
         omp_get_wtime() - t0, ' s)'
  contains
    function c_to_f(cs) result(fs)
      character(kind=c_char), intent(in) :: cs(:)
      character(len=:), allocatable :: fs
      integer :: i, n
      n = 0
      do i = 1, size(cs)
         if (cs(i) == c_null_char) exit
         n = i
      end do
      allocate(character(len=n) :: fs)
      do i = 1, n
         fs(i:i) = cs(i)
      end do
    end function c_to_f
  end subroutine LoadDxfDesign

  pure logical function poly_is_slanted(px, py, a, b) result(sl)
    integer(int64), intent(in) :: px(:), py(:), a, b
    integer(int64) :: j, k
    sl = .false.
    do j = a, b
       k = j + 1
       if (k > b) k = a
       if (px(j) /= px(k) .and. py(j) /= py(k)) then
          sl = .true.; return
       end if
    end do
  end function poly_is_slanted

  ! ------------------------------------------------------------------ Booleans

  !> out = A op B (op: TOP_OR, TOP_AND, TOP_NOT, TOP_XOR, TOP_BNOTA, TOP_SELF2 (B ignored)).
  subroutine AnyAngleBoolean(A, B, out, op, status)
    type(Layer), intent(inout), target :: A, B, out
    integer(int32), intent(in) :: op
    integer, intent(out) :: status
    type(OutlineSet), target :: ta, tb
    type(OutlineSet), pointer :: sa, sb
    type(TrapMergeStats) :: st
    real(real64) :: t0, tp
    integer(int64) :: seam_g, band_rows, n
    logical :: band_check
    t0 = omp_get_wtime()
    call layer_outlines(A, ta, sa)
    if (op == TOP_SELF2) then
       sb => tb
    else
       call layer_outlines(B, tb, sb)
    end if
    tp = omp_get_wtime()
    st = TrapMergeStats()
    call prepare_outlines(sa); call prepare_outlines(sb)
    call bool_outlines(sa, sb, op, out, st, status)
    if (status /= 0) return
    n = max(out%n_traps, out%n_used)
    if (aa_profile()) write(*, '(A,11(A,F0.3))') 'PROFILE: anyangle bool', ' polys=', tp - t0, &
         ' edges=', st%t_edges, ' grid=', st%t_grid, ' cross=', st%t_cross, ' hot=', st%t_hot, &
         ' hits=', st%t_hits, ' frag=', st%t_frag, ' sweep=', st%t_sweep, ' stitch=', st%t_stitch, &
         ' total=', omp_get_wtime() - t0
    if (st%bands > 0 .and. st%crossings < 0) then
       write(*, '(A,I0,A,I0,A,I0,A,I0,A,F0.3,A)') 'INFO: anyangle op=', op, ' polygons=', st%polygons, &
            ' bands=', st%bands, ' trapezoids=', n, ' (', omp_get_wtime() - t0, ' s)'
    else
       write(*, '(A,I0,A,I0,A,I0,A,I0,A,I0,A,F0.3,A)') 'INFO: anyangle op=', op, ' polygons=', st%polygons, &
            ' crossings=', st%crossings, ' inexact=', st%crossings_inexact, ' trapezoids=', n, &
            ' (', omp_get_wtime() - t0, ' s)'
    end if
    !> seam rows change the snap-rounded geometry (band rows and thread counts do not): say so
    !> next to every result computed with them, so differing digests are explained
    call aa_seam_cfg(seam_g, band_rows, band_check)
    if (seam_g > 0) write(*, '(A,I0,A,I0,A)') 'INFO: anyangle op uses MAGPARSER_TRAP_SEAM_GRID=', seam_g, &
         ' (geometry differs from one-pass rounding; band_rows=', band_rows, ' does not change it)'
  end subroutine AnyAngleBoolean

  !> For the sets large enough to be computed in bands. A chunk that cannot be read is reported by the operation.
  subroutine prepare_outlines(S)
    type(OutlineSet), intent(inout) :: S
    integer :: st
    if (S%nv >= K_AUTO_MIN .and. aa_band_target() /= 0) call BandPrepare(S, st)
  end subroutine prepare_outlines

  !> out = SA op SB. Large operations run in bands (BandBoolean), small ones in one pass; the result
  !> is the same record for record. On failure out is empty and status is not 0. After a banded run
  !> st%crossings is -1: edges near a cut are rounded in several bands, so a sum would mislead.
  !> seams = .false.: never with the seam rows of MAGPARSER_TRAP_SEAM_GRID.
  !> oriented = .true.: the polygons of SA keep their orientation (SB must be empty).
  subroutine bool_outlines(SA, SB, op, out, st, status, seams, oriented)
    type(OutlineSet), intent(in) :: SA, SB
    integer(int32), intent(in) :: op
    type(Layer), intent(inout), target :: out
    type(TrapMergeStats), intent(inout) :: st
    integer, intent(out) :: status
    logical, intent(in), optional :: seams, oriented
    logical :: ori
    type(Trapezoid), allocatable :: t(:)
    type(TrapCold) :: R
    type(BandBooleanStats) :: bs
    integer(int64) :: seam_g, band_rows, nb, n
    logical :: band_check
    call aa_seam_cfg(seam_g, band_rows, band_check)
    if (present(seams)) then
       if (.not. seams) seam_g = 0
    end if
    ori = .false.
    if (present(oriented)) ori = oriented
    nb = 1
    if (seam_g == 0) nb = aa_band_plan(SA, SB)
    if (nb > 1) then
       call BandBoolean(SA, SB, op, nb, omp_get_max_threads(), R, bs, status, ori)
       st%polygons = SA%np + SB%np
       st%anomalies = bs%anomalies; st%bands = bs%bands; st%crossings = -1
       if (aa_profile()) write(*, '(A,I0,A,I0,A,I0,A,I0,4(A,F0.3))') 'PROFILE: anyangle band bands=', &
            bs%bands, ' edges=', bs%edges, ' max_band_edges=', bs%max_band_edges, &
            ' sum_band_edges=', bs%sum_band_edges, ' thread-s: select=', bs%t_select, ' snap=', bs%t_snap, &
            ' sweep=', bs%t_sweep, ' join=', bs%t_join
       if (status == 0 .and. aa_band_check()) call check_bands(SA, SB, op, ori, R, bs%bands, status)
       if (status == 0 .and. st%anomalies == 0) call store_cold(out, R, bs%boxes)
    else
       call bool_one_pass(SA, SB, op, ori, seam_g, band_rows, band_check, t, n, st, status)
       if (status == 0 .and. st%anomalies == 0) call store_move(out, t, n)
    end if
    if (status /= 0 .or. st%anomalies /= 0) then
       write(*, '(A,I0,A,I0)') 'ERROR: anyangle Boolean failed: status=', status, ' anomalies=', st%anomalies
       if (status == 0) status = 3
       call ClearLayer(out)
    end if
    call aa_release_heap()
  end subroutine bool_outlines

  !> One snap rounding and one sweep over all edges (seam_g > 0: with seam rows, see aa_seam_cfg).
  subroutine bool_one_pass(SA, SB, op, ori, seam_g, band_rows, band_check, t, n, st, status)
    type(OutlineSet), intent(in) :: SA, SB
    integer(int32), intent(in) :: op
    logical, intent(in) :: ori
    integer(int64), intent(in) :: seam_g, band_rows
    logical, intent(in) :: band_check
    type(Trapezoid), allocatable, intent(out) :: t(:)
    integer(int64), intent(out) :: n
    type(TrapMergeStats), intent(inout) :: st
    integer, intent(out) :: status
    integer(int64) :: npA, npB
    integer(int64), allocatable :: poA(:), xA(:), yA(:), poB(:), xB(:), yB(:)
    type(TrapList) :: res(1), ref(1)
    type(TrapMergeStats) :: st1
    integer(int32) :: ops(1)
    integer :: s1
    n = 0
    call OutlineDecodeAll(SA, npA, poA, xA, yA, status)
    if (status == 0 .and. ori) then
       call TrapMergePolygons(npA, poA, xA, yA, t, n, st, status, oriented=.true., op=op)
       return
    end if
    call OutlineDecodeAll(SB, npB, poB, xB, yB, s1)
    status = max(status, s1)
    if (status /= 0) return
    ops(1) = op
    if (seam_g > 0 .and. band_rows > 0) then
       call TrapBooleanBanded(npA, poA, xA, yA, npB, poB, xB, yB, 1, ops, res, st, status, seam_g, band_rows)
       if (band_check .and. status == 0) then
          !> one-pass seam reference: the banded result must be identical trapezoid by trapezoid
          st1 = TrapMergeStats()
          call TrapBooleanPolygons(npA, poA, xA, yA, npB, poB, xB, yB, 1, ops, ref, st1, s1, seam=seam_g)
          if (set_hash(res(1)) == set_hash(ref(1)) .and. res(1)%n == ref(1)%n) then
             write(*, '(A,I0,A,I0,A,I0)') 'BANDCHECK PASS op=', op, ' traps=', res(1)%n, ' bands=', st%bands
          else
             write(*, '(A,I0,A,I0,A,I0,A,I0)') 'BANDCHECK FAIL op=', op, ' banded traps=', res(1)%n, &
                  ' one-pass traps=', ref(1)%n, ' bands=', st%bands
             status = 4                    !> a failed self-check fails the operation
          end if
       end if
    else if (seam_g > 0) then
       call TrapBooleanPolygons(npA, poA, xA, yA, npB, poB, xB, yB, 1, ops, res, st, status, seam=seam_g)
    else
       call TrapBooleanPolygons(npA, poA, xA, yA, npB, poB, xB, yB, 1, ops, res, st, status)
    end if
    n = res(1)%n
    call move_alloc(res(1)%t, t)
  contains
    integer(int64) function set_hash(r) result(h)
      type(TrapList), intent(in) :: r
      integer(int64) :: i, hs, hx
      hs = 0; hx = 0
      do i = 1, r%n
         hs = hs + trap_hash(r%t(i)); hx = ieor(hx, trap_hash(r%t(i)))
      end do
      h = ieor(hs, ishftc(hx, 17))
    end function set_hash
  end subroutine bool_one_pass

  !> MAGPARSER_AA_BAND_CHECK=1: the one-pass Boolean must give the trapezoids of R, in the same order.
  subroutine check_bands(SA, SB, op, ori, R, bands, status)
    type(OutlineSet), intent(in) :: SA, SB
    integer(int32), intent(in) :: op
    logical, intent(in) :: ori
    type(TrapCold), intent(in) :: R
    integer(int64), intent(in) :: bands
    integer, intent(out) :: status
    type(Trapezoid), allocatable :: t(:), u(:)
    type(TrapMergeStats) :: st1
    integer(int64) :: n, i, ndiff
    st1 = TrapMergeStats()
    call bool_one_pass(SA, SB, op, ori, 0_int64, 0_int64, .false., t, n, st1, status)
    if (status == 0) call TrapColdDecode(R, u, status)
    ndiff = merge(1_int64, 0_int64, n /= R%n .or. status /= 0)
    if (ndiff == 0) then
       do i = 1, n
          if (.not. trap_same(t(i), u(i))) ndiff = ndiff + 1
       end do
    end if
    if (ndiff == 0) then
       write(*, '(A,I0,A,I0,A,I0)') 'AABANDCHECK PASS op=', op, ' traps=', n, ' bands=', bands
    else
       write(*, '(A,I0,A,I0,A,I0,A,I0,A,I0)') 'AABANDCHECK FAIL op=', op, ' banded traps=', R%n, &
            ' one-pass traps=', n, ' differing=', ndiff, ' bands=', bands
       status = 4
    end if
  end subroutine check_bands

  !> Bands for one Boolean (1: one pass).
  integer(int64) function aa_band_plan(SA, SB) result(nb)
    type(OutlineSet), intent(in) :: SA, SB
    integer(int64) :: tot, target, nt
    nb = 1
    tot = SA%nv + SB%nv
    target = aa_band_target()
    if (target == 0 .or. tot == 0) return
    if (target < 0) then
       if (tot < K_AUTO_MIN) return
       nt = omp_get_max_threads()
       target = min(K_AUTO_HI, max(K_AUTO_LO, min(tot/(3*nt), K_AUTO_ALL/nt)))
    end if
    nb = BandPlanCount(SA, SB, target)
  end function aa_band_plan

  !> After an any-angle operation: drop the sweep arenas and return free heap pages to the OS
  !> (glibc keeps freed blocks of the per-thread arenas; on a shared machine the resident set
  !> would otherwise stay at the high-water mark of the largest operation).
  !> Reset the module's per-run state so nothing persists from one interpreter run (RPC job) to
  !> the next: the any-angle switch (`var anyangle` / MAGPARSER_ANYANGLE, re-read on next use),
  !> the cached environment toggles, and the trapezoid sweep arenas.
  subroutine AnyAngleResetState()
    anyangle_on = .false.; anyangle_env_read = .false.
    aa_band_edges = -1; aa_band_set = .false.; aa_band_env_read = .false.
    aa_prof_init = .false.; aa_prof_on = .false.
    aa_pc_init = .false.; aa_pc_on = .true.
    call TrapReleaseArenas()
  end subroutine AnyAngleResetState

  subroutine aa_release_heap()
#ifndef __APPLE__
    interface
       integer(c_int) function malloc_trim(pad) bind(c, name='malloc_trim')
         import :: c_int, c_size_t
         integer(c_size_t), value :: pad
       end function malloc_trim
    end interface
    integer(c_int) :: r
#endif
    call TrapReleaseArenas()
#ifndef __APPLE__
    r = malloc_trim(0_c_size_t)
#endif
  end subroutine aa_release_heap

  !> Band-local snap rounding controls (plan D3):
  !>   MAGPARSER_TRAP_SEAM_GRID=G  seam rows every G dbu (0/unset: classic one-pass rounding)
  !>   MAGPARSER_TRAP_BAND_ROWS=m  compute in bands of m*G rows (needs G)
  !>   MAGPARSER_TRAP_BAND_CHECK=1 also compute the one-pass seam result and compare (BANDCHECK)
  subroutine aa_seam_cfg(g, m, chk)
    integer(int64), intent(out) :: g, m
    logical, intent(out) :: chk
    character(len=32) :: v
    integer :: ln, ist
    g = 0; m = 0; chk = .false.
    call get_environment_variable('MAGPARSER_TRAP_SEAM_GRID', v, ln, ist)
    if (ist == 0 .and. ln > 0) read(v, *, iostat=ist) g
    if (ist /= 0) g = 0
    call get_environment_variable('MAGPARSER_TRAP_BAND_ROWS', v, ln, ist)
    if (ist == 0 .and. ln > 0) read(v, *, iostat=ist) m
    if (ist /= 0) m = 0
    call get_environment_variable('MAGPARSER_TRAP_BAND_CHECK', v, ln, ist)
    chk = (ist == 0 .and. ln > 0 .and. v(1:1) /= '0')
    g = max(0_int64, g); m = max(0_int64, m)
  end subroutine aa_seam_cfg

  !> `var anyangle_band N`: any-angle Booleans in bands of about N edges (0: one pass, -1: automatic).
  subroutine AnyAngleSetBand(n)
    integer(int64), intent(in) :: n
    aa_band_edges = max(-1_int64, n); aa_band_set = .true.
  end subroutine AnyAngleSetBand

  integer(int64) function aa_band_target()
    character(len=32) :: v
    integer :: ln, ist
    integer(int64) :: n
    if (.not. aa_band_set .and. .not. aa_band_env_read) then
       aa_band_env_read = .true.
       call get_environment_variable('MAGPARSER_AA_BAND_EDGES', v, ln, ist)
       if (ist == 0 .and. ln > 0) then
          read(v, *, iostat=ist) n
          if (ist == 0) aa_band_edges = max(-1_int64, n)
       end if
    end if
    aa_band_target = aa_band_edges
  end function aa_band_target

  !> MAGPARSER_AA_BAND_CHECK=1: also run the one-pass Boolean and compare record for record.
  logical function aa_band_check()
    character(len=8) :: v
    integer :: ln, ist
    call get_environment_variable('MAGPARSER_AA_BAND_CHECK', v, ln, ist)
    aa_band_check = ist == 0 .and. ln > 0 .and. v(1:1) /= '0'
  end function aa_band_check

  pure logical function trap_same(a, b)
    type(Trapezoid), intent(in) :: a, b
    trap_same = a%y1 == b%y1 .and. a%y2 == b%y2 .and. a%l%ax == b%l%ax .and. a%l%k == b%l%k .and. &
                a%l%dx == b%l%dx .and. a%l%dy == b%l%dy .and. a%r%ax == b%r%ax .and. a%r%k == b%r%k .and. &
                a%r%dx == b%r%dx .and. a%r%dy == b%r%dy
  end function trap_same

  logical function aa_profile()
    character(len=8) :: v
    integer :: ln, ist
    if (.not. aa_prof_init) then
       call get_environment_variable('MAGPARSER_AA_PROFILE', v, ln, ist)
       aa_prof_on = (ist == 0 .and. ln > 0 .and. v(1:1) /= '0')
       aa_prof_init = .true.
    end if
    aa_profile = aa_prof_on
  end function aa_profile

  !> Store a canonical trapezoid set in L: all boxes -> box layer, else any-angle layer.
  subroutine store_traps(L, t, n)
    type(Layer), intent(inout), target :: L
    type(Trapezoid), intent(in) :: t(:)
    integer(int64), intent(in) :: n
    integer(int64) :: i, nbox
    nbox = 0
    !$omp parallel do reduction(+:nbox)
    do i = 1, n
       if (trap_is_box(t(i))) nbox = nbox + 1
    end do
    !$omp end parallel do
    call ClearLayer(L)
    if (n == 0) return
    if (nbox == n) then
       allocate(L%layer_boxes(n))
       !$omp parallel do
       do i = 1, n
          L%layer_boxes(i)%x1 = int(t(i)%l%ax, kind(L%layer_boxes(i)%x1))
          L%layer_boxes(i)%x2 = int(t(i)%r%ax, kind(L%layer_boxes(i)%x2))
          L%layer_boxes(i)%y1 = int(t(i)%y1, kind(L%layer_boxes(i)%y1))
          L%layer_boxes(i)%y2 = int(t(i)%y2, kind(L%layer_boxes(i)%y2))
       end do
       !$omp end parallel do
       L%n_used = n; L%n_alloc = n
    else
       allocate(L%traps(n))
       L%traps(1:n) = t(1:n)
       L%n_traps = n
    end if
    L%layerState = LAYER_STATE_NONE
  end subroutine store_traps

  !> store_traps that takes over t.
  subroutine store_move(L, t, n)
    type(Layer), intent(inout), target :: L
    type(Trapezoid), allocatable, intent(inout) :: t(:)
    integer(int64), intent(in) :: n
    integer(int64) :: i, nbox
    nbox = 0
    !$omp parallel do reduction(+:nbox)
    do i = 1, n
       if (trap_is_box(t(i))) nbox = nbox + 1
    end do
    !$omp end parallel do
    if (nbox == n .or. n < size(t, kind=int64)) then
       call store_traps(L, t, n)
       deallocate(t)
       return
    end if
    call ClearLayer(L)
    call move_alloc(t, L%traps)
    L%n_traps = n
    L%layerState = LAYER_STATE_NONE
  end subroutine store_move

  !> Store the packed canonical set R (nbox of its trapezoids are boxes) in L. R is taken over.
  subroutine store_cold(L, R, nbox)
    type(Layer), intent(inout), target :: L
    type(TrapCold), intent(inout) :: R
    integer(int64), intent(in) :: nbox
    type(Trapezoid), allocatable :: t(:)
    integer(int64) :: j, n
    integer :: s1, st
    n = R%n
    if (n < K_TC_LAYER_CHUNK) then
       call TrapColdDecode(R, t, st)
       if (st /= 0) error stop 'store_cold: decode failed'
       call store_traps(L, t, n)
       call TrapColdRelease(R)
       return
    end if
    call ClearLayer(L)
    if (nbox == n) then
       allocate(L%layer_boxes(n))
       st = 0
       !$omp parallel do schedule(dynamic, 1) private(s1) reduction(max:st)
       do j = 1, R%nch
          call unpack_boxes(R, j, L%layer_boxes, s1)
          st = max(st, s1)
       end do
       !$omp end parallel do
       if (st /= 0) error stop 'store_cold: decode failed'
       L%n_used = n; L%n_alloc = n
       call TrapColdRelease(R)
    else
       call TrapColdMove(R, L%tcold)
       L%is_tcold = .true.; L%n_traps = n
    end if
    L%layerState = LAYER_STATE_NONE
  end subroutine store_cold

  !> Chunk j of R, all boxes, to its place in b.
  subroutine unpack_boxes(R, j, b, status)
    type(TrapCold), intent(in) :: R
    integer(int64), intent(in) :: j
    type(Box), intent(inout) :: b(:)
    integer, intent(out) :: status
    type(Trapezoid), allocatable :: t(:)
    integer(int64) :: c0, m, i
    call TrapColdChunkRange(R, j, c0, m)
    call TrapColdChunkGet(R, j, t, m, status)
    if (status /= 0) return
    do i = 1, m
       b(c0 + i)%x1 = int(t(i)%l%ax, kind(b(1)%x1)); b(c0 + i)%x2 = int(t(i)%r%ax, kind(b(1)%x2))
       b(c0 + i)%y1 = int(t(i)%y1, kind(b(1)%y1)); b(c0 + i)%y2 = int(t(i)%y2, kind(b(1)%y2))
    end do
  end subroutine unpack_boxes

  !> Exact hole-free lattice polygons of a layer (boxes and trapezoids), e.g. for OASIS output.
  subroutine AnyAngleLayerPolys(L, np, poff, px, py)
    type(Layer), intent(inout), target :: L
    integer(int64), intent(out) :: np
    integer(int64), allocatable, intent(out) :: poff(:), px(:), py(:)
    type(OutlineSet), target :: tmp
    type(OutlineSet), pointer :: S
    integer :: st
    call layer_outlines(L, tmp, S)
    call OutlineDecodeAll(S, np, poff, px, py, st)
    if (st /= 0) error stop 'AnyAngleLayerPolys: decode failed'
  end subroutine AnyAngleLayerPolys

  !> The same polygons packed (the set kept in the layer, or tmp), to be decoded chunk by chunk.
  subroutine AnyAngleLayerOutlines(L, tmp, S)
    type(Layer), intent(inout), target :: L
    type(OutlineSet), intent(inout), target :: tmp
    type(OutlineSet), pointer, intent(out) :: S
    call layer_outlines(L, tmp, S)
  end subroutine AnyAngleLayerOutlines

  !> Exact polygons of a layer: boxes as rectangles, trapezoids as their lattice polygons. S points
  !> to the set kept in the layer, or to tmp.
  subroutine layer_outlines(L, tmp, S)
    type(Layer), intent(inout), target :: L
    type(OutlineSet), intent(inout), target :: tmp
    type(OutlineSet), pointer, intent(out) :: S
    integer(int64), parameter :: K_BLK = 1048576_int64
    integer(int64), allocatable :: poff(:), px(:), py(:)
    integer(int64) :: b, m
    integer :: st
    if (L%outl_n >= 0 .and. L%outl_n /= L%n_traps) then
       call OutlineRelease(L%outl)                  !> outlines of an earlier content
       L%outl_n = -1
    end if
    if (L%outl%np > 0) then
       S => L%outl; return
    end if
    call LayerExpand(L)
    if (L%n_traps > 0 .and. L%n_used == 0 .and. aa_polycache()) then
       call trap_outlines(L, L%outl)
       L%outl_n = L%n_traps
       S => L%outl; return
    end if
    S => tmp
    call OutlineRelease(tmp)
    allocate(poff(min(K_BLK, L%n_used) + 1), px(max(1_int64, 4*min(K_BLK, L%n_used))), &
             py(max(1_int64, 4*min(K_BLK, L%n_used))))
    do b = 0, L%n_used - 1, K_BLK
       m = min(K_BLK, L%n_used - b)
       call box_polys(L, b, m, poff, px, py)
       call OutlineAppend(tmp, m, poff, px, py, st)
       if (st /= 0) error stop 'layer_outlines: box layer cannot be encoded'
    end do
    deallocate(poff, px, py)
    if (L%n_traps > 0) call trap_outlines(L, tmp)
  end subroutine layer_outlines

  !> Append the lattice polygons of the trapezoids of L to S. The trapezoids are taken in parts, one per
  !> thread. A polygon is a group of trapezoids joined at corners that are not lattice points; the
  !> groups that leave their part are left over, and are done together at the end.
  subroutine trap_outlines(L, S)
    type(Layer), intent(in) :: L
    type(OutlineSet), intent(inout) :: S
    type :: Part
       type(OutlineSet) :: s
       integer(int64) :: nr = 0
       type(Trapezoid), allocatable :: rest(:)
    end type Part
    type(Part), allocatable :: P(:)
    type(Trapezoid), allocatable :: all(:), t(:), rest(:)
    integer(int64) :: np, j, m, c0, nr, anom
    integer :: st, s1
    logical :: packed
    packed = L%is_tcold .and. .not. L%is_tcompact
    if (L%is_tcompact) call TrapLayerDecodeCopy(L, all)
    if (packed) then
       np = L%tcold%nch
    else
       np = (L%n_traps + K_TC_LAYER_CHUNK - 1)/K_TC_LAYER_CHUNK
    end if
    allocate(P(np))
    st = 0; anom = 0
    !$omp parallel do schedule(dynamic, 1) private(m, c0, s1) reduction(max:st) reduction(+:anom)
    do j = 1, np
       s1 = 0
       if (packed) then
          call packed_polys(L%tcold, j, P(j)%s, P(j)%nr, P(j)%rest, anom, s1)
       else
          c0 = (j - 1)*K_TC_LAYER_CHUNK; m = min(K_TC_LAYER_CHUNK, L%n_traps - c0)
          if (allocated(all)) then
             call part_polys(m, all(c0 + 1:c0 + m), np == 1, P(j)%s, P(j)%nr, P(j)%rest, anom, s1)
          else
             call part_polys(m, L%traps(c0 + 1:c0 + m), np == 1, P(j)%s, P(j)%nr, P(j)%rest, anom, s1)
          end if
       end if
       st = max(st, s1)
    end do
    !$omp end parallel do
    nr = 0
    do j = 1, np
       call OutlineJoin(S, P(j)%s)
       nr = nr + P(j)%nr
    end do
    if (nr > 0) then
       allocate(rest(nr))
       nr = 0
       do j = 1, np
          if (P(j)%nr > 0) rest(nr + 1:nr + P(j)%nr) = P(j)%rest(1:P(j)%nr)
          nr = nr + P(j)%nr
       end do
       deallocate(P)
       call part_polys(nr, rest, .true., S, m, t, anom, s1)
       st = max(st, s1)
    end if
    if (anom /= 0) write(*, '(A,I0)') 'ERROR: anyangle: polygon export anomalies=', anom
    if (st /= 0) error stop 'trap_outlines: the outlines cannot be encoded'
  end subroutine trap_outlines

  !> part_polys of chunk j of C.
  subroutine packed_polys(C, j, S, nr, rest, anom, status)
    type(TrapCold), intent(in) :: C
    integer(int64), intent(in) :: j
    type(OutlineSet), intent(inout) :: S
    integer(int64), intent(out) :: nr
    type(Trapezoid), allocatable, intent(inout) :: rest(:)
    integer(int64), intent(inout) :: anom
    integer, intent(out) :: status
    type(Trapezoid), allocatable :: t(:)
    integer(int64) :: m
    nr = 0
    call TrapColdChunkGet(C, j, t, m, status)
    if (status == 0) call part_polys(m, t, C%nch == 1, S, nr, rest, anom, status)
  end subroutine packed_polys

  !> Polygons of t(1:n) -> S. last = .false.: t is a part of a set, the trapezoids of polygons that
  !> leave it are returned in rest(1:nr).
  subroutine part_polys(n, t, last, S, nr, rest, anom, status)
    integer(int64), intent(in) :: n
    type(Trapezoid), intent(in), contiguous :: t(:)
    logical, intent(in) :: last
    type(OutlineSet), intent(inout) :: S
    integer(int64), intent(out) :: nr
    type(Trapezoid), allocatable, intent(inout) :: rest(:)
    integer(int64), intent(inout) :: anom
    integer, intent(out) :: status
    integer(c_int64_t) :: st(8)
    integer(c_int8_t), allocatable :: open(:)
    integer(int64), allocatable :: po(:), x(:), y(:)
    integer(int64) :: np, nv, i
    type(c_ptr) :: h
    st = 0; nr = 0
    if (last) then
       h = ldb_trapset_polys(n, t, st)
    else
       allocate(open(n))
       h = ldb_trapset_polys_part(n, t, st, 1_c_int, open)
       nr = count(open /= 0, kind=int64)
       if (nr > 0) then
          allocate(rest(nr))
          nr = 0
          do i = 1, n
             if (open(i) == 0) cycle
             nr = nr + 1; rest(nr) = t(i)
          end do
       end if
       deallocate(open)
    end if
    anom = anom + st(7)
    np = ldb_trapset_polys_count(h, nv)
    allocate(po(np + 1), x(max(nv, 1_int64)), y(max(nv, 1_int64)))
    call ldb_trapset_polys_get(h, po, x, y)
    call ldb_trapset_polys_free(h)
    call OutlineAppend(S, np, po, x, y, status)
  end subroutine part_polys

  logical function aa_polycache()
    character(len=8) :: v
    integer :: ln, ist
    if (.not. aa_pc_init) then
       aa_pc_on = .true.
       call get_environment_variable('MAGPARSER_AA_POLYCACHE', v, ln, ist)
       if (ist == 0 .and. ln > 0) aa_pc_on = v(1:1) /= '0'
       aa_pc_init = .true.
    end if
    aa_polycache = aa_pc_on
  end function aa_polycache

  ! ------------------------------------------------------------------ topologicals

  !> CTR topological operator -> K_TOPO_* code (commonmodule), -1 when not handled on any-angle
  !> layers (the *_EDGE variants).
  integer(int64) function AnyAngleTopoCode(w) result(c)
    character(len=*), intent(in) :: w
    select case (w)
    case ('INTERACT');      c = 101
    case ('NOT_INTERACT');  c = 102
    case ('CUT');           c = 103
    case ('NOT_CUT');       c = 104
    case ('TOUCH');         c = 105
    case ('NOT_TOUCH');     c = 106
    case ('INSIDE');        c = 107
    case ('NOT_INSIDE');    c = 108
    case ('OUTSIDE');       c = 109
    case ('NOT_OUTSIDE');   c = 110
    case ('EQUAL');         c = 119
    case ('NOT_EQUAL');     c = 120
    case ('DISJOINT');      c = 121
    case ('NOT_DISJOINT');  c = 122
    case ('MEET');          c = 123
    case ('NOT_MEET');      c = 124
    case ('OVERLAPS');      c = 125
    case ('NOT_OVERLAPS');  c = 126
    case ('COVERS');        c = 127
    case ('NOT_COVERS');    c = 128
    case ('COVEREDBY');     c = 129
    case ('NOT_COVEREDBY'); c = 130
    case ('CONTAINS');      c = 131
    case ('NOT_CONTAINS');  c = 132
    case default;           c = -1
    end select
  end function AnyAngleTopoCode

  !> out = the PNUM polygons of A selected by their relation with B (TrapTopoModule; exact).
  subroutine AnyAngleTopo(A, B, out, code, status)
    type(Layer), intent(inout), target :: A, B, out
    integer(int64), intent(in) :: code
    integer, intent(out) :: status
    type(Trapezoid), allocatable :: tA(:), tB(:), sel(:)
    integer(int64) :: nA, nB, nsel
    type(TrapTopoStats) :: st
    status = 0
    call layer_traps(A, tA, nA, status); if (status /= 0) return
    call layer_traps(B, tB, nB, status); if (status /= 0) return
    call TrapTopoSelect(tA, nA, tB, nB, code, sel, nsel, st)
    if (st%anomalies /= 0) then
       write(*, '(A,I0)') 'ERROR: anyangle topological select anomalies=', st%anomalies
       status = 3
    end if
    call store_move(out, sel, nsel)
    write(*, '(A,I0,A,I0,A,I0,A,I0,A,I0,4(A,F0.3))') 'INFO: anyangle topo op=', code, ' polygons A=', st%polys_a, &
         ' B=', st%polys_b, ' selected=', st%selected, ' pairs=', st%pairs, ' t_pnum=', st%t_pnum, &
         ' t_pairs=', st%t_pairs, ' t_cover=', st%t_cover, ' t_total=', st%t_total
  end subroutine AnyAngleTopo

  !> out = GROW/SHRINK/SIZE of A (exact Minkowski collar + TrapBooleanPolygons).
  subroutine AnyAngleMorph(A, out, dE, dN, dW, dS, is_shrink, status)
    type(Layer), intent(inout), target :: A, out
    integer(int64), intent(in) :: dE, dN, dW, dS
    logical, intent(in) :: is_shrink
    integer, intent(out) :: status
    type(Trapezoid), allocatable :: tA(:), res(:)
    integer(int64) :: nA, nres
    type(TrapMorphStats) :: st
    status = 0
    if (morph_in_parts(A) .and. max(dE, dN, dW, dS) > 0 .and. min(dE, dN, dW, dS) >= 0) then
       call morph_parts(A, dE, dN, dW, dS, is_shrink, 1_int64, .false., out, st, status)
       nres = max(out%n_traps, out%n_used)
    else
       call layer_traps(A, tA, nA, status); if (status /= 0) return
       call TrapMorph(tA, nA, dE, dN, dW, dS, is_shrink, res, nres, st, status)
    end if
    if (status /= 0 .or. st%anomalies /= 0) then
       write(*, '(A,I0,A,I0)') 'ERROR: anyangle morph failed: status=', status, ' anomalies=', st%anomalies
       if (status == 0) status = 3
       call ClearLayer(out)
       return
    end if
    if (allocated(res)) call store_move(out, res, nres)
    write(*, '(A,L1,4(A,I0),3(A,I0),4(A,F0.3))') 'INFO: anyangle morph shrink=', is_shrink, &
         ' E=', dE, ' N=', dN, ' W=', dW, ' S=', dS, ' loops=', st%loops, ' collar=', st%collar_polys, &
         ' traps=', nres, ' t_loops=', st%t_loops, ' t_collar=', st%t_collar, &
         ' t_bool=', st%t_bool, ' t_total=', st%t_total
  end subroutine AnyAngleMorph

  !> Large layers: the collar is made in parts and the Boolean runs in bands (morph_parts).
  logical function morph_in_parts(A)
    type(Layer), intent(in) :: A
    integer(int64) :: t
    t = aa_band_target()
    morph_in_parts = A%n_traps > 0 .and. A%n_used == 0 .and. (t > 0 .or. (t < 0 .and. A%n_traps >= K_AUTO_MIN/4))
  end function morph_in_parts

  !> TrapMorph for a trapezoid layer of any size: the same result, stored in out. The trapezoids are read
  !> in canonical order in parts. The polygons that cannot reach the next part (all their trapezoids end
  !> below its first row) are finished: their collar goes to the compressed operand C. The others wait
  !> for the next part. ks, kinks: see TrapMorph.
  subroutine morph_parts(A, dE, dN, dW, dS, is_shrink, ks, kinks, out, st, status)
    type(Layer), intent(inout), target :: A, out
    integer(int64), intent(in) :: dE, dN, dW, dS, ks
    logical, intent(in) :: is_shrink, kinks
    type(TrapMorphStats), intent(out) :: st
    integer, intent(out) :: status
    integer(int64) :: part                               ! trapezoids per part
    type(OutlineSet), target :: tmp, big
    type(OutlineSet), pointer :: SA
    type(OutlineSet) :: C, none
    type(TrapMergeStats) :: bst
    type(Trapezoid), allocatable :: w(:), nxt(:)
    integer(int64) :: j, nw, mn, wait
    real(real64) :: t0, t1
    integer(int32) :: op
    st = TrapMorphStats()
    status = 0
    t0 = omp_get_wtime()
    part = 524288
    if (aa_band_target() > 0) part = min(part, aa_band_target())
    allocate(w(1)); nw = 0; j = 0
    call next_traps(A, part, j, nxt, mn, status)
    do while ((mn > 0 .or. nw > 0) .and. status == 0)
       wait = nw                                         ! read at least as much as is waiting: linear in all
       do while (mn > 0 .and. nw - wait < max(part, wait) .and. status == 0)
          call push_traps(w, nw, nxt, mn)
          call next_traps(A, part, j, nxt, mn, status)
       end do
       if (status /= 0) exit
       if (mn > 0) then
          call finished_collars(w, nw, int(nxt(1)%y1, int64), dE, dN, dW, dS, is_shrink, ks, kinks, C, st, status)
       else
          call finished_collars(w, nw, huge(1_int64), dE, dN, dW, dS, is_shrink, ks, kinks, C, st, status)
       end if
    end do
    if (allocated(nxt)) deallocate(nxt)
    deallocate(w)
    t1 = omp_get_wtime(); st%t_loops = t1 - t0 - st%t_collar
    if (status /= 0 .or. st%anomalies /= 0) return
    bst = TrapMergeStats()
    if (morph_contour(dE, dN, dW, dS)) then
       call bool_outlines(C, none, TOP_POSITIVE, out, bst, status, seams=.false., oriented=.true.)
    else
       op = merge(TOP_NOT, TOP_OR, is_shrink)
       ! the lattice polygons of A, as in TrapMorph: a loaded layer keeps the polygons of its file, which
       ! have the same region but other vertices
       if (A%outl_n >= 0) then
          call layer_outlines(A, tmp, SA)
       else
          call trap_outlines(A, tmp); SA => tmp
       end if
       if (ks > 1) then
          call OutlineTransform(SA, ks, 1_int64, big, status)
          SA => big
       end if
       if (status == 0) then
          call prepare_outlines(SA); call prepare_outlines(C)
          call bool_outlines(SA, C, op, out, bst, status, seams=.false.)
       end if
    end if
    st%anomalies = st%anomalies + bst%anomalies
    st%out_traps = max(out%n_traps, out%n_used)
    st%t_bool = omp_get_wtime() - t1; st%t_total = omp_get_wtime() - t0
  end subroutine morph_parts

  !> The next trapezoids of L in t(1:m); m = 0 after the last one. j counts the calls (0 at first). A
  !> layer that is not packed gives at most `part` at a time.
  subroutine next_traps(L, part, j, t, m, status)
    type(Layer), intent(in) :: L
    integer(int64), intent(in) :: part
    integer(int64), intent(inout) :: j
    type(Trapezoid), allocatable, intent(inout) :: t(:)
    integer(int64), intent(out) :: m
    integer, intent(out) :: status
    integer(int64) :: c0, step
    status = 0; m = 0
    if (L%is_tcompact) then
       if (j > 0) return
       if (allocated(t)) deallocate(t)
       call TrapLayerDecodeCopy(L, t); m = L%n_traps
    else if (L%is_tcold) then
       if (j >= L%tcold%nch) return
       call TrapColdChunkGet(L%tcold, j + 1, t, m, status)
    else
       step = min(K_TC_LAYER_CHUNK, part)
       c0 = j*step
       if (c0 >= L%n_traps) return
       m = min(step, L%n_traps - c0)
       if (allocated(t)) deallocate(t)
       allocate(t(m)); t(1:m) = L%traps(c0 + 1:c0 + m)
    end if
    j = j + 1
  end subroutine next_traps

  subroutine push_traps(w, n, t, m)
    type(Trapezoid), allocatable, intent(inout) :: w(:)
    integer(int64), intent(inout) :: n
    type(Trapezoid), intent(in) :: t(:)
    integer(int64), intent(in) :: m
    type(Trapezoid), allocatable :: g(:)
    if (n + m > size(w, kind=int64)) then
       allocate(g(max(n + m, n + n/2)))
       g(1:n) = w(1:n)
       call move_alloc(g, w)
    end if
    w(n + 1:n + m) = t(1:m)
    n = n + m
  end subroutine push_traps

  !> Append to C the collars of the polygons of w(1:n) that end below row ynext; keep the others in w.
  subroutine finished_collars(w, n, ynext, dE, dN, dW, dS, is_shrink, ks, kinks, C, st, status)
    type(Trapezoid), intent(inout) :: w(:)
    integer(int64), intent(inout) :: n
    integer(int64), intent(in) :: ynext, dE, dN, dW, dS, ks
    logical, intent(in) :: is_shrink, kinks
    type(OutlineSet), intent(inout) :: C
    type(TrapMorphStats), intent(inout) :: st
    integer, intent(out) :: status
    type(TrapPolys) :: P
    type(Trapezoid), allocatable :: f(:)
    integer(int64), allocatable :: id(:), lab(:), loff(:), lx(:), ly(:), po(:), x(:), y(:)
    integer(int64) :: i, np, nf, k, nloop, nv
    integer(c_int64_t) :: cs(8)
    type(c_ptr) :: h
    real(real64) :: t0
    status = 0
    call TrapPNum(w, n, P)
    ! Its check (an integer area) holds for whole polygons only. The finished ones are checked by the
    ! loops: every vertex must be a lattice point.
    if (ynext == huge(1_int64)) st%anomalies = st%anomalies + P%anomalies
    allocate(id(max(1_int64, P%np)), lab(n))
    id = 1
    do i = 1, n
       if (int(w(i)%y2, int64) >= ynext) id(P%lab(i)) = 0
    end do
    np = 0
    do i = 1, P%np
       if (id(i) == 0) cycle
       np = np + 1; id(i) = np
    end do
    nf = 0
    do i = 1, n
       if (id(P%lab(i)) > 0) nf = nf + 1
    end do
    allocate(f(max(1_int64, nf)))
    nf = 0; k = 0
    do i = 1, n
       if (id(P%lab(i)) > 0) then
          nf = nf + 1; f(nf) = w(i); lab(nf) = id(P%lab(i))
       else
          k = k + 1; w(k) = w(i)
       end if
    end do
    n = k
    deallocate(id, P%lab)
    if (nf == 0) return
    cs = 0
    h = ldb_trapset_loops(nf, f, lab, np, cs)
    st%anomalies = st%anomalies + cs(1)
    deallocate(f, lab)
    nloop = ldb_trapset_polys_count(h, nv)
    allocate(loff(nloop + 1), lx(max(nv, 1_int64)), ly(max(nv, 1_int64)))
    call ldb_trapset_polys_get(h, loff, lx, ly)
    call ldb_trapset_polys_free(h)
    t0 = omp_get_wtime()
    call TrapMorphCollar(nloop, loff, lx, ly, dE, dN, dW, dS, is_shrink, ks, kinks, np, po, x, y)
    call OutlineAppend(C, np, po, x, y, status)
    st%loops = st%loops + nloop; st%collar_polys = st%collar_polys + np
    st%t_collar = st%t_collar + (omp_get_wtime() - t0)
  end subroutine finished_collars

  !> TrapMorphPair for a trapezoid layer of any size (see there), result in out.
  subroutine morph_pair_parts(A, d, shrink_first, k, out, st, status)
    type(Layer), intent(inout), target :: A, out
    integer(int64), intent(in) :: d, k
    logical, intent(in) :: shrink_first
    type(TrapMorphStats), intent(out) :: st
    integer, intent(out) :: status
    type(Layer), target :: m1, m2
    type(TrapMorphStats) :: s1, s2
    type(OutlineSet), target :: tmp, r
    type(OutlineSet), pointer :: S
    type(OutlineSet) :: none
    type(TrapMergeStats) :: bst
    real(real64) :: t0
    st = TrapMorphStats()
    t0 = omp_get_wtime()
    call morph_step(A, shrink_first, k, .false., m1, s1)
    if (status == 0) call morph_step(m1, .not. shrink_first, 1_int64, .true., m2, s2)
    call ClearLayer(m1)
    st%loops = s1%loops + s2%loops; st%collar_polys = s1%collar_polys + s2%collar_polys
    st%anomalies = s1%anomalies + s2%anomalies
    st%t_loops = s1%t_loops + s2%t_loops; st%t_collar = s1%t_collar + s2%t_collar; st%t_bool = s1%t_bool + s2%t_bool
    if (status /= 0) return
    if (k == 1) then                                     ! nothing to round back
       call LayerMoveInto(out, m2)
       st%out_traps = max(out%n_traps, out%n_used); st%t_total = omp_get_wtime() - t0
       return
    end if
    call layer_outlines(m2, tmp, S)
    call OutlineTransform(S, 1_int64, k, r, status)
    call ClearLayer(m2); call OutlineRelease(tmp)
    if (status /= 0) return
    bst = TrapMergeStats()
    call prepare_outlines(r)
    call bool_outlines(r, none, TOP_OR, out, bst, status, seams=.false.)
    st%anomalies = st%anomalies + bst%anomalies
    st%out_traps = max(out%n_traps, out%n_used)
    st%t_total = omp_get_wtime() - t0
  contains
    !> The intermediate can be small, empty or all boxes: then in one piece.
    subroutine morph_step(X, shrink, ks, kinks, Y, sx)
      type(Layer), intent(inout), target :: X, Y
      logical, intent(in) :: shrink, kinks
      integer(int64), intent(in) :: ks
      type(TrapMorphStats), intent(out) :: sx
      type(Trapezoid), allocatable :: t(:), u(:)
      integer(int64) :: nt, nu
      if (morph_in_parts(X)) then
         call morph_parts(X, d*k, d*k, d*k, d*k, shrink, ks, kinks, Y, sx, status)
      else
         call layer_traps(X, t, nt, status)
         if (status == 0) call TrapMorph(t, nt, d*k, d*k, d*k, d*k, shrink, u, nu, sx, status, scale=ks, drop_kinks=kinks)
         if (status == 0) call store_move(Y, u, nu)
      end if
    end subroutine morph_step
  end subroutine morph_pair_parts

  !> out = OVERUNDER (shrink_first = .false.) or UNDEROVER (.true.) of A at distance d >= 0, fused
  !> with a k-times finer intermediate (TrapMorphPair). k is the largest power of two up to
  !> MAGPARSER_MORPH_FUSE_K (default 1024; 1 = the plain GROW/SHRINK chain) that keeps the
  !> magnified coordinates exact.
  subroutine AnyAngleMorphPair(A, out, d, shrink_first, status)
    type(Layer), intent(inout), target :: A, out
    integer(int64), intent(in) :: d
    logical, intent(in) :: shrink_first
    integer, intent(out) :: status
    type(Trapezoid), allocatable :: tA(:), res(:)
    integer(int64) :: nA, nres, kmax, k
    integer :: ios, ln
    character(len=32) :: ev
    type(TrapMorphStats) :: st
    status = 0
    kmax = 1024
    call get_environment_variable('MAGPARSER_MORPH_FUSE_K', ev, ln)
    if (ln > 0) then
       read(ev, *, iostat=ios) kmax
       if (ios /= 0 .or. kmax < 1) kmax = 1024
       write(*, '(A,I0,A)') 'INFO: MAGPARSER_MORPH_FUSE_K=', kmax, ' (changes the fused GROW/SHRINK result)'
    end if
    if (morph_in_parts(A) .and. d > 0) then
       k = pair_scale(A, d, kmax, status)
       if (status == 0) call morph_pair_parts(A, d, shrink_first, k, out, st, status)
       nres = max(out%n_traps, out%n_used)
    else
       call layer_traps(A, tA, nA, status); if (status /= 0) return
       k = TrapMorphPairScale(tA, nA, d, kmax)
       call TrapMorphPair(tA, nA, d, shrink_first, k, res, nres, st, status)
    end if
    if (status /= 0 .or. st%anomalies /= 0) then
       write(*, '(A,I0,A,I0)') 'ERROR: anyangle fused morph failed: status=', status, ' anomalies=', st%anomalies
       if (status == 0) status = 3
       call ClearLayer(out)
       return
    end if
    if (allocated(res)) call store_move(out, res, nres)
    write(*, '(A,A,3(A,I0),4(A,F0.3))') 'INFO: anyangle fused ', merge('UNDEROVER', 'OVERUNDER', shrink_first), &
         ' d=', d, ' k=', k, ' traps=', nres, ' t_loops=', st%t_loops, ' t_collar=', st%t_collar, &
         ' t_bool=', st%t_bool, ' t_total=', st%t_total
  end subroutine AnyAngleMorphPair

  !> TrapMorphPairScale of a trapezoid layer: the smallest over its parts.
  integer(int64) function pair_scale(L, d, kmax, status) result(k)
    type(Layer), intent(in) :: L
    integer(int64), intent(in) :: d, kmax
    integer, intent(out) :: status
    type(Trapezoid), allocatable :: t(:)
    integer(int64) :: j, m
    k = kmax; j = 0
    do
       call next_traps(L, K_TC_LAYER_CHUNK, j, t, m, status)
       if (m == 0 .or. status /= 0) exit
       k = min(k, TrapMorphPairScale(t, m, d, kmax))
    end do
  end function pair_scale

  ! ------------------------------------------------------------------ polygon predicates

  integer(int32) function pred_base_code(w) result(c)
    character(len=*), intent(in) :: w
    select case (trim(w))
    case ('AREA');                                                c = TPRED_AREA
    case ('PERIMETER');                                           c = TPRED_PERIMETER
    case ('VERTEX', 'VERTICES');                                  c = TPRED_VERTEX
    case ('HOLES');                                               c = TPRED_HOLES
    case ('WIDTH');                                               c = TPRED_WIDTH
    case ('LENGTH');                                              c = TPRED_LENGTH
    case ('ASPECT_RATIO');                                        c = TPRED_ASPECT
    case ('DIAMETER');                                            c = TPRED_DIAMETER
    case ('COMPACTNESS', 'CIRCULARITY');                          c = TPRED_COMPACTNESS
    case ('SOLIDITY', 'CONVEXITY');                               c = TPRED_SOLIDITY
    case ('CONVEX_CRITERIA', 'IS_CONVEX', 'CONVEX');              c = TPRED_CONVEX
    case ('CONCAVE_CRITERIA', 'IS_CONCAVE', 'CONCAVE');           c = TPRED_CONCAVE
    case ('IS_RECTANGLE_WITH_ROTATION', 'IS_ROTATED_RECTANGLE');  c = TPRED_IS_RECT_ROT
    case ('IS_SQUARE_WITH_ROTATION', 'IS_ROTATED_SQUARE');        c = TPRED_IS_SQ_ROT
    case ('IS_RECTANGLE');                                        c = TPRED_IS_RECT
    case ('IS_SQUARE');                                           c = TPRED_IS_SQ
    case ('IS_RECTILINEAR', 'IS_ORTHOGONAL');                     c = TPRED_IS_RECTILIN
    case ('IS_45', 'IS_OCTAGONAL');                               c = TPRED_IS_45
    case ('NOTCH');                                               c = TPRED_NOTCH
    case ('ENCLOSE_RECTANGLE');                                   c = TPRED_ENCLOSE_RECT
    case default;                                                 c = TPRED_NONE
    end select
  end function pred_base_code

  integer(int32) function AnyAnglePredCode(w) result(c)
    character(len=*), intent(in) :: w
    character(len=:), allocatable :: s
    integer(int32) :: base
    s = trim(adjustl(w))
    if (len(s) > 4) then
       if (s(1:4) == 'NOT_') then
          base = pred_base_code(s(5:))
          if (base > 0) then
             c = TPRED_NOT_OFFSET + base
             return
          end if
       end if
    end if
    c = pred_base_code(s)
  end function AnyAnglePredCode

  subroutine next_ws_tok(s, pos, tok)
    character(len=*), intent(in) :: s
    integer, intent(inout) :: pos
    character(len=*), intent(out) :: tok
    integer :: n, i0
    tok = ''
    n = len_trim(s)
    do while (pos <= n)
       if (s(pos:pos) /= ' ' .and. s(pos:pos) /= char(9)) exit
       pos = pos + 1
    end do
    if (pos > n) return
    i0 = pos
    do while (pos <= n)
       if (s(pos:pos) == ' ' .or. s(pos:pos) == char(9)) exit
       pos = pos + 1
    end do
    tok = s(i0:pos - 1)
  end subroutine next_ws_tok

  !> Parse trailing tokens of `[NOT] OP nothing [<cmp> <val> [<cmp2> <val2>] | <lo> <hi> | <W> <H>]`.
  !> Uses whitespace tokenization (not Fortran list-directed I/O) so `/=` is not truncated by `/`.
  subroutine AnyAngleParsePredArgs(rest, pred, cmp, v1, v2, status)
    character(len=*), intent(in) :: rest
    integer(int32), intent(in) :: pred
    integer(int32), intent(out) :: cmp
    real(real64), intent(out) :: v1, v2
    integer, intent(out), optional :: status
    character(len=128) :: tok, t1, t2, t3, t4
    integer :: pos, ios, st
    integer(int32) :: base_pred, c1, c2
    real(real64) :: x1, x2

    cmp = TCMP_NONE; v1 = 0.0_real64; v2 = 0.0_real64; st = 0
    base_pred = merge(pred - TPRED_NOT_OFFSET, pred, pred > TPRED_NOT_OFFSET)

    pos = 1
    call next_ws_tok(rest, pos, tok)  ! OP or NOT
    if (trim(tok) == 'NOT' .or. trim(tok) == 'not') then
       call next_ws_tok(rest, pos, tok) ! OP
    end if
    call next_ws_tok(rest, pos, tok)  ! rhs2 ('nothing')
    call next_ws_tok(rest, pos, t1)
    call next_ws_tok(rest, pos, t2)
    call next_ws_tok(rest, pos, t3)
    call next_ws_tok(rest, pos, t4)

    if (base_pred == TPRED_ENCLOSE_RECT) then
       if (len_trim(t1) == 0) then
          st = 1
       else
          read(t1, *, iostat=ios) v1
          if (ios /= 0) then
             st = 1
          else if (len_trim(t2) > 0) then
             read(t2, *, iostat=ios) v2
             if (ios /= 0) st = 1
          else
             v2 = v1
          end if
       end if
       if (present(status)) status = st
       return
    end if

    if (len_trim(t1) == 0) then
       if (present(status)) status = st
       return
    end if

    c1 = parse_cmp_tok(t1)
    if (c1 /= TCMP_NONE) then
       if (len_trim(t2) == 0) then
          st = 1
       else
          read(t2, *, iostat=ios) x1
          if (ios /= 0) then
             st = 1
          else if (len_trim(t3) > 0) then
             c2 = parse_cmp_tok(t3)
             if (c2 == TCMP_NONE .or. len_trim(t4) == 0) then
                st = 1
             else
                read(t4, *, iostat=ios) x2
                if (ios /= 0) then
                   st = 1
                else if ((c1 == TCMP_GT .or. c1 == TCMP_GE) .and. (c2 == TCMP_LT .or. c2 == TCMP_LE)) then
                   v1 = x1; v2 = x2
                   if (c1 == TCMP_GT .and. c2 == TCMP_LT) cmp = TCMP_RANGE_OO
                   if (c1 == TCMP_GT .and. c2 == TCMP_LE) cmp = TCMP_RANGE_OC
                   if (c1 == TCMP_GE .and. c2 == TCMP_LT) cmp = TCMP_RANGE_CO
                   if (c1 == TCMP_GE .and. c2 == TCMP_LE) cmp = TCMP_RANGE
                else if ((c2 == TCMP_GT .or. c2 == TCMP_GE) .and. (c1 == TCMP_LT .or. c1 == TCMP_LE)) then
                   v1 = x2; v2 = x1
                   if (c2 == TCMP_GT .and. c1 == TCMP_LT) cmp = TCMP_RANGE_OO
                   if (c2 == TCMP_GT .and. c1 == TCMP_LE) cmp = TCMP_RANGE_OC
                   if (c2 == TCMP_GE .and. c1 == TCMP_LT) cmp = TCMP_RANGE_CO
                   if (c2 == TCMP_GE .and. c1 == TCMP_LE) cmp = TCMP_RANGE
                else
                   st = 1
                end if
             end if
          else
             cmp = c1; v1 = x1
          end if
       end if
    else
       ! Bare numeric values: two values -> closed range [v1, v2]; one value -> == v1
       read(t1, *, iostat=ios) v1
       if (ios /= 0) then
          st = 1
       else if (len_trim(t2) > 0) then
          read(t2, *, iostat=ios) v2
          if (ios /= 0) then
             st = 1
          else
             cmp = TCMP_RANGE
          end if
       else
          cmp = TCMP_EQ
       end if
    end if
    if (present(status)) status = st
  end subroutine AnyAngleParsePredArgs

  pure integer(int32) function parse_cmp_tok(t) result(c)
    character(len=*), intent(in) :: t
    select case (trim(t))
    case ('>');         c = TCMP_GT
    case ('>=');        c = TCMP_GE
    case ('<');         c = TCMP_LT
    case ('<=');        c = TCMP_LE
    case ('==', '=');   c = TCMP_EQ
    case ('!=', '/=');  c = TCMP_NE
    case default;       c = TCMP_NONE
    end select
  end function parse_cmp_tok

  subroutine AnyAnglePredicate(A, out, pred, cmp, v1, v2, prec, status)
    type(Layer), intent(inout), target :: A, out
    integer(int32), intent(in) :: pred, cmp
    real(real64), intent(in) :: v1, v2, prec
    integer, intent(out) :: status
    type(Trapezoid), allocatable :: tA(:), sel(:)
    integer(int64) :: nA, nsel
    type(TrapPredStats) :: st
    status = 0
    call layer_traps(A, tA, nA, status); if (status /= 0) return
    call TrapPredSelect(tA, nA, pred, cmp, v1, v2, prec, sel, nsel, st)
    if (st%anomalies /= 0) then
       write(*, '(A,I0)') 'ERROR: anyangle predicate anomalies=', st%anomalies
       status = 3
    end if
    call store_move(out, sel, nsel)
    write(*, '(A,I0,A,I0,A,I0,A,I0,A,I0,3(A,F0.3))') 'INFO: poly pred=', pred, ' cmp=', cmp, &
         ' polys=', st%polys, ' selected=', st%selected, ' traps=', nsel, &
         ' t_pnum=', st%t_pnum, ' t_loops=', st%t_loops, ' t_total=', st%t_total
  end subroutine AnyAnglePredicate

  !> Canonical trapezoids of a layer: its own (any-angle) or its boxes merged exactly.
  !> canonical trapezoids of a layer (boxes merged); PIC checks / cross-sections (pic_ctr.f90)
  subroutine AnyAngleLayerTraps(L, t, n, status)
    type(Layer), intent(inout), target :: L
    type(Trapezoid), allocatable, intent(out) :: t(:)
    integer(int64), intent(out) :: n
    integer, intent(out) :: status
    call layer_traps(L, t, n, status)
  end subroutine AnyAngleLayerTraps

  !> Bounding boxes (x1, y1, x2, y2) and exact doubled areas of the connected polygons of a layer.
  subroutine AnyAngleLayerConnected(L, nc, box, area2, status)
    type(Layer), intent(inout), target :: L
    integer(int64), intent(out) :: nc
    integer(int64), allocatable, intent(out) :: box(:, :), area2(:)
    integer, intent(out) :: status
    type(Trapezoid), allocatable :: t(:)
    type(TrapPolys) :: P
    integer(int64) :: n, i
    nc = 0
    call layer_traps(L, t, n, status)
    if (status == 0 .and. n > 0) then
       call TrapPNum(t, n, P)
       if (P%anomalies /= 0) status = 3
       nc = P%np
    end if
    allocate(box(4, nc), area2(nc))
    do i = 1, nc
       box(:, i) = [P%x1(i), P%y1(i), P%x2(i), P%y2(i)]; area2(i) = P%area2(i)
    end do
  end subroutine AnyAngleLayerConnected

  subroutine AnyAngleStoreTraps(L, t, n)
    type(Layer), intent(inout), target :: L
    type(Trapezoid), intent(in) :: t(:)
    integer(int64), intent(in) :: n
    call store_traps(L, t, n)
  end subroutine AnyAngleStoreTraps

  subroutine layer_traps(L, t, n, status)
    type(Layer), intent(inout), target :: L
    type(Trapezoid), allocatable, intent(out) :: t(:)
    integer(int64), intent(out) :: n
    integer, intent(out) :: status
    integer(int64) :: np
    integer(int64), allocatable :: poff(:), px(:), py(:)
    type(TrapMergeStats) :: st
    status = 0
    if (L%n_traps > 0) then
       n = L%n_traps
       if (L%is_tcold) then
          call TrapLayerDecodeCopy(L, t)
       else
          allocate(t(n)); t(1:n) = L%traps(1:n)
       end if
       return
    end if
    if (L%n_used == 0 .and. .not. L%is_compact) then
       n = 0; allocate(t(1)); return
    end if
    call LayerExpand(L)
    np = L%n_used
    allocate(poff(np + 1), px(max(4*np, 1_int64)), py(max(4*np, 1_int64)))
    call box_polys(L, 0_int64, np, poff, px, py)
    st = TrapMergeStats()
    call TrapMergePolygons(np, poff, px, py, t, n, st, status)
    if (status /= 0 .or. st%anomalies /= 0) then
       write(*, '(A,I0,A,I0)') 'ERROR: anyangle: box layer merge failed: status=', status, ' anomalies=', st%anomalies
       if (status == 0) status = 3
    end if
  end subroutine layer_traps

  !> Boxes b0+1 .. b0+nb of L as rectangles.
  subroutine box_polys(L, b0, nb, poff, px, py)
    type(Layer), intent(in) :: L
    integer(int64), intent(in) :: b0, nb
    integer(int64), intent(inout) :: poff(:), px(:), py(:)
    integer(int64) :: i, v
    !$omp parallel do private(v)
    do i = 1, nb
       v = 4*(i - 1)
       poff(i) = v + 1
       px(v + 1) = L%layer_boxes(b0 + i)%x1; py(v + 1) = L%layer_boxes(b0 + i)%y1
       px(v + 2) = L%layer_boxes(b0 + i)%x2; py(v + 2) = L%layer_boxes(b0 + i)%y1
       px(v + 3) = L%layer_boxes(b0 + i)%x2; py(v + 3) = L%layer_boxes(b0 + i)%y2
       px(v + 4) = L%layer_boxes(b0 + i)%x1; py(v + 4) = L%layer_boxes(b0 + i)%y2
    end do
    !$omp end parallel do
    poff(nb + 1) = 4*nb + 1
  end subroutine box_polys

  ! ------------------------------------------------------------------ measure / digest

  subroutine AnyAngleMeasure(L, m)
    type(Layer), intent(inout), target :: L
    type(LayerMeasures), intent(out) :: m
    type(TrapPolys) :: P
    type(i128) :: a2
    integer(int64) :: i, q, r
    real(real64) :: perim
    call TrapLayerWarm(L)
    call TrapPNum(L%traps, L%n_traps, P)
    call TrapPolyOutline(L%traps, L%n_traps, P)
    m%boxes = L%n_traps
    m%polygons = P%np
    m%holes = sum(P%holes(1:P%np))
    m%vertices = sum(P%nvert(1:P%np))
    !> exact 2A in 128 bits (the int64 sum of a large layer's polygons can overflow), then
    !> area = 2A / 2: any-angle polygons can have half-integer area, which the integer field
    !> cannot hold, so it is rounded half up and the exact value is printed next to it
    a2 = i128_from_int64(0_int64); perim = 0
    do i = 1, P%np
       a2 = i128_add(a2, i128_from_int64(P%area2(i)))
       perim = perim + P%perim(i)
    end do
    if (abs(i128_to_real64(a2)) >= 1.8e19_real64) then   ! 2A / 2 would not fit int64
       m%area = huge(1_int64)
       write(*, '(A,ES23.16)') 'ERROR: anyangle measure: area exceeds int64: ', i128_to_real64(a2) / 2
    else
       call i128_divmod(a2, 2_int64, q, r)              ! floor(2A / 2), remainder 0 or 1
       m%area = q + r
       if (r /= 0) write(*, '(A,I0,A)') 'INFO: anyangle measure: exact area = ', q, &
            '.5 dbu^2 (half-integer; area= rounds half up)'
    end if
    m%perimeter = nint(perim, int64)
    m%euler4 = 4*(m%polygons - m%holes)
    if (P%anomalies + P%outline_anomalies /= 0) write(*, '(A,I0)') 'ERROR: anyangle measure anomalies=', &
         P%anomalies + P%outline_anomalies
  end subroutine AnyAngleMeasure

  !> Order-independent content hash of the trapezoid set (canonical, so equal regions hash equal).
  integer(int64) function AnyAngleDigest(L) result(h)
    type(Layer), intent(in) :: L
    integer(int64) :: i, j, m
    type(Trapezoid), allocatable :: tw(:)
    integer :: st, s1
    h = 0
    if (L%is_tcompact) then
       call TrapLayerDecodeCopy(L, tw)
       !$omp parallel do reduction(+:h)
       do i = 1, L%n_traps
          h = h + trap_hash(tw(i))
       end do
       !$omp end parallel do
       return
    end if
    if (L%is_tcold) then
       st = 0
       !$omp parallel do schedule(dynamic, 1) private(m, s1) reduction(+:h) reduction(max:st)
       do j = 1, L%tcold%nch
          call chunk_hash(L%tcold, j, m, s1)
          h = h + m
          st = max(st, s1)
       end do
       !$omp end parallel do
       if (st /= 0) then                         !> never report the hash of a part of the set
          write(*, '(A,I0)') 'ERROR: anyangle digest: cold layer decode failed, status=', st
          h = -1
       end if
       return
    end if
    !$omp parallel do reduction(+:h)
    do i = 1, L%n_traps
       h = h + trap_hash(L%traps(i))
    end do
    !$omp end parallel do
  end function AnyAngleDigest

  subroutine chunk_hash(C, j, h, status)
    type(TrapCold), intent(in) :: C
    integer(int64), intent(in) :: j
    integer(int64), intent(out) :: h
    integer, intent(out) :: status
    type(Trapezoid), allocatable :: t(:)
    integer(int64) :: m, i
    h = 0
    call TrapColdChunkGet(C, j, t, m, status)
    if (status /= 0) return
    do i = 1, m
       h = h + trap_hash(t(i))
    end do
  end subroutine chunk_hash

end module AnyAngleOpsModule
