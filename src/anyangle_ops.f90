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
  use GeometryModule, only: reset_to_infinity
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
  use TrapCompactModule, only: TrapColdDecode
  use CompactTrapModule, only: CompactTrapCanonSort
  use CompactLayerModule, only: CompactSortPairs
  use TrapPredModule
  implicit none
  private

  public :: DxfUnitsPerMicron
  public :: AnyAngleEnabled, AnyAngleForce, AnyAngleSetEnabled, LoadAnyAngleLayers, LoadDxfDesign, AnyAngleLayerPolys
  public :: TOP_OR, TOP_AND, TOP_NOT, TOP_XOR, TOP_BNOTA, TOP_SELF2
  public :: AnyAngleTopo, AnyAngleTopoCode, AnyAngleMorph, AnyAngleMorphPair
  public :: AnyAnglePredCode, AnyAngleParsePredArgs, AnyAnglePredicate
  public :: AnyAngleLayerTraps, AnyAngleStoreTraps, AnyAngleLayerConnected
  public :: AnyAngleBoolean, AnyAngleMeasure, AnyAngleDigest, AnyAngleOpFromChar, AnyAngleOpFromName
  public :: AnyAngleResetState, AnyAngleSetBand, AnyAngleBandedBoolean

  !> per-run state (AnyAngleResetState clears it between RPC jobs): the any-angle switch and
  !> the cached MAGPARSER_AA_PROFILE / MAGPARSER_AA_POLYCACHE environment toggles
  logical, save :: anyangle_on = .false., anyangle_env_read = .false.
  logical, save :: aa_prof_init = .false., aa_prof_on = .false.
  logical, save :: aa_pc_init = .false., aa_pc_on = .true.
  !> exact banded execution (AnyAngleBandedBoolean): target edges per band, 0 = off (one pass).
  !> `var anyangle_band N` sets it; MAGPARSER_AA_BAND_EDGES=N is read when no var was given.
  integer(int64), save :: aa_band_edges = 0
  logical, save :: aa_band_set = .false., aa_band_env_read = .false.

  !> statistics of the last AnyAngleBandedBoolean call
  type, public :: AnyAngleBandStats
     integer(int64) :: bands = 0, band_rows = 0, edges = 0, max_band_edges = 0, sum_band_edges = 0
     integer(int64) :: max_band_traps = 0, stitched = 0, anomalies = 0
     real(real64) :: t_select = 0, t_snap = 0, t_sweep = 0, t_stitch = 0
  end type AnyAngleBandStats

  interface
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
    integer(int64) :: npoly, nvert, ntrap, j, nslant
    integer(int64), allocatable :: poff(:), px(:), py(:)
    type(Trapezoid), allocatable :: traps(:)
    type(TrapMergeStats) :: st
    integer :: status
    real(real64) :: t0
    character(len=1024) :: nm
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
    npoly_total = 0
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
          st = TrapMergeStats()
          call TrapMergePolygons(npoly, poff, px, py, traps, ntrap, st, status)
          if (status /= 0 .or. st%anomalies /= 0) then
             write(*, '(A,A,A,I0,A,I0)') 'ERROR: anyangle: merge of ', trim(d%layerNames(idx(i))), &
                  ' failed: status=', status, ' anomalies=', st%anomalies
             write(*, '(A,A,A,I0,A)') 'WARNING: anyangle: layer ', trim(d%layerNames(idx(i))), &
                  ' keeps the rectilinear strip approximation of ', nslant, ' slanted polygons (results are NOT exact)'
          else
             call store_traps(d%layers(idx(i)), traps, ntrap)
             call store_raw(d%layers(idx(i)), npoly, poff, px, py)
             write(*, '(A,A,A,I0,A,I0,A,I0,A,F0.3,A)') 'INFO: anyangle layer ', trim(d%layerNames(idx(i))), &
                  ': polygons=', npoly, ' slanted=', nslant, ' trapezoids=', ntrap, ' (', st%t_total, ' s)'
          end if
          if (allocated(traps)) deallocate(traps)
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
    integer(int64) :: npA, npB
    integer(int64), allocatable :: poA(:), xA(:), yA(:), poB(:), xB(:), yB(:)
    type(TrapList) :: res(1)
    type(TrapMergeStats) :: st
    integer(int32) :: ops(1)
    real(real64) :: t0, tp, tb, ts
    integer(int64) :: seam_g, band_rows
    logical :: band_check
    t0 = omp_get_wtime()
    status = 0
    call layer_polys(A, npA, poA, xA, yA)
    if (op == TOP_SELF2) then
       npB = 0
       allocate(poB(1), xB(1), yB(1)); poB(1) = 1
    else
       call layer_polys(B, npB, poB, xB, yB)
    end if
    tp = omp_get_wtime()
    ops(1) = op
    st = TrapMergeStats()
    call aa_seam_cfg(seam_g, band_rows, band_check)
    if (seam_g == 0 .and. aa_band_target() > 0) then
       !> exact banding (no seam rows): identical to the one-pass result record for record
       block
         type(AnyAngleBandStats) :: bs
         type(Trapezoid), allocatable :: tb(:)
         integer(int64) :: nb
         call AnyAngleBandedBoolean(npA, poA, xA, yA, npB, poB, xB, yB, op, aa_band_target(), tb, nb, bs, status)
         st%polygons = npA + npB; st%anomalies = bs%anomalies; st%bands = bs%bands
         if (status == 0 .and. aa_band_check()) then
            block
              type(TrapList) :: ref(1)
              type(TrapMergeStats) :: st1
              integer :: st_ref
              integer(int64) :: i, ndiff
              st1 = TrapMergeStats()
              call TrapBooleanPolygons(npA, poA, xA, yA, npB, poB, xB, yB, 1, ops, ref, st1, st_ref)
              ndiff = 0
              if (ref(1)%n /= nb) then
                 ndiff = 1
              else
                 do i = 1, nb
                    if (.not. trap_same(tb(i), ref(1)%t(i))) ndiff = ndiff + 1
                 end do
              end if
              if (ndiff == 0 .and. st_ref == 0) then
                 write(*, '(A,I0,A,I0,A,I0)') 'AABANDCHECK PASS op=', op, ' traps=', nb, ' bands=', bs%bands
              else
                 write(*, '(A,I0,A,I0,A,I0,A,I0,A,I0)') 'AABANDCHECK FAIL op=', op, ' banded traps=', nb, &
                      ' one-pass traps=', ref(1)%n, ' differing=', ndiff, ' bands=', bs%bands
                 status = 4
              end if
            end block
         end if
         res(1)%op = op; res(1)%n = nb
         call move_alloc(tb, res(1)%t)
         if (aa_profile()) write(*, '(A,I0,A,I0,A,I0,A,I0,A,I0,4(A,F0.3))') 'PROFILE: anyangle band bands=', &
              bs%bands, ' rows=', bs%band_rows, ' edges=', bs%edges, ' max_band_edges=', bs%max_band_edges, &
              ' sum_band_edges=', bs%sum_band_edges, ' select=', bs%t_select, ' snap=', bs%t_snap, &
              ' sweep=', bs%t_sweep, ' stitch=', bs%t_stitch
       end block
    else if (seam_g > 0 .and. band_rows > 0) then
       call TrapBooleanBanded(npA, poA, xA, yA, npB, poB, xB, yB, 1, ops, res, st, status, seam_g, band_rows)
       if (band_check .and. status == 0) then
          !> one-pass seam reference: the banded result must be identical trapezoid by trapezoid
          block
            type(TrapList) :: ref(1)
            type(TrapMergeStats) :: st1
            integer :: st_ref
            integer(int64) :: hs1, hs2, hx1, hx2, i
            st1 = TrapMergeStats()
            call TrapBooleanPolygons(npA, poA, xA, yA, npB, poB, xB, yB, 1, ops, ref, st1, st_ref, seam=seam_g)
            hs1 = 0; hs2 = 0; hx1 = 0; hx2 = 0
            do i = 1, res(1)%n
               hs1 = hs1 + trap_hash(res(1)%t(i)); hx1 = ieor(hx1, trap_hash(res(1)%t(i)))
            end do
            do i = 1, ref(1)%n
               hs2 = hs2 + trap_hash(ref(1)%t(i)); hx2 = ieor(hx2, trap_hash(ref(1)%t(i)))
            end do
            if (res(1)%n == ref(1)%n .and. hs1 == hs2 .and. hx1 == hx2) then
               write(*, '(A,I0,A,I0,A,I0)') 'BANDCHECK PASS op=', op, ' traps=', res(1)%n, ' bands=', st%bands
            else
               write(*, '(A,I0,A,I0,A,I0,A,I0)') 'BANDCHECK FAIL op=', op, ' banded traps=', res(1)%n, &
                    ' one-pass traps=', ref(1)%n, ' bands=', st%bands
               status = 4                    !> a failed self-check fails the operation
            end if
          end block
       end if
    else if (seam_g > 0) then
       call TrapBooleanPolygons(npA, poA, xA, yA, npB, poB, xB, yB, 1, ops, res, st, status, seam=seam_g)
    else
       call TrapBooleanPolygons(npA, poA, xA, yA, npB, poB, xB, yB, 1, ops, res, st, status)
    end if
    tb = omp_get_wtime()
    deallocate(poA, xA, yA, poB, xB, yB)
    if (status /= 0 .or. st%anomalies /= 0) then
       write(*, '(A,I0,A,I0)') 'ERROR: anyangle Boolean failed: status=', status, ' anomalies=', st%anomalies
       if (status == 0) status = 3
       call ClearLayer(out)
       return
    end if
    call store_traps(out, res(1)%t, res(1)%n)
    call aa_release_heap()
    ts = omp_get_wtime()
    if (aa_profile()) write(*, '(A,11(A,F0.3))') 'PROFILE: anyangle bool', ' polys=', tp - t0, &
         ' edges=', st%t_edges, ' grid=', st%t_grid, ' cross=', st%t_cross, ' hot=', st%t_hot, &
         ' hits=', st%t_hits, ' frag=', st%t_frag, ' sweep=', st%t_sweep, ' stitch=', st%t_stitch, &
         ' store=', ts - tb, ' total=', ts - t0
    write(*, '(A,I0,A,I0,A,I0,A,I0,A,I0,A,F0.3,A)') 'INFO: anyangle op=', op, ' polygons=', st%polygons, &
         ' crossings=', st%crossings, ' inexact=', st%crossings_inexact, ' trapezoids=', res(1)%n, &
         ' (', omp_get_wtime() - t0, ' s)'
    !> seam rows change the snap-rounded geometry (band rows and thread counts do not): say so
    !> next to every result computed with them, so differing digests are explained
    if (seam_g > 0) write(*, '(A,I0,A,I0,A)') 'INFO: anyangle op uses MAGPARSER_TRAP_SEAM_GRID=', seam_g, &
         ' (geometry differs from one-pass rounding; band_rows=', band_rows, ' does not change it)'
  end subroutine AnyAngleBoolean

  !> After an any-angle operation: drop the sweep arenas and return free heap pages to the OS
  !> (glibc keeps freed blocks of the per-thread arenas; on a shared machine the resident set
  !> would otherwise stay at the high-water mark of the largest operation).
  !> Reset the module's per-run state so nothing persists from one interpreter run (RPC job) to
  !> the next: the any-angle switch (`var anyangle` / MAGPARSER_ANYANGLE, re-read on next use),
  !> the cached environment toggles, and the trapezoid sweep arenas.
  subroutine AnyAngleResetState()
    anyangle_on = .false.; anyangle_env_read = .false.
    aa_band_edges = 0; aa_band_set = .false.; aa_band_env_read = .false.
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

  !> `var anyangle_band N`: exact banded any-angle Booleans with about N edges per band (0 = off).
  subroutine AnyAngleSetBand(n)
    integer(int64), intent(in) :: n
    aa_band_edges = max(0_int64, n); aa_band_set = .true.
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
          if (ist == 0) aa_band_edges = max(0_int64, n)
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

  !> Exact banded A op B (plan P5): the same canonical trapezoids, in the same order, as the
  !> one-pass TrapBooleanPolygons (classic snap rounding, no seam rows), computed band by band
  !> so the snap-rounding / sweep working set is one band's polygons.
  !>
  !> Why a 1-dbu halo is not enough: Hobby snap rounding replaces an edge by the polyline
  !> through the centres of the hot pixels it meets, so the part of an edge inside a band
  !> depends on the nearest hot pixels on that edge *outside* the band, which can be anywhere
  !> along the edge (a crossing far below the band moves the edge's last segment before the
  !> band). Exactness needs every hot pixel of every edge that reaches the band:
  !>   S  = polygons whose rows [y1, y2] meet the band rows [lo, hi]; W = hull of their rows;
  !>   L  = polygons whose rows meet [W.lo - 1, W.hi + 1]   (whole polygons of A and B).
  !> Every hot pixel of an edge e of S lies on rows within e's rows (+-1/2) and is a vertex or
  !> crossing of edges whose rows reach it, so all of them are edges of L: snap rounding L gives
  !> every edge of S exactly its global snapped path (extra edges only add hot pixels that are
  !> global hot pixels too). A snapped path stays inside its edge's rows, so inside [lo, hi] the
  !> fragments are exactly the global ones, and so is the swept region. L is a set of whole
  !> polygons, so its windings are consistent on every row and the sweep's checks hold.
  !> The band's trapezoids are clipped to [lo, hi] (trap_clip_y re-anchors k, no rounding);
  !> bands are joined across the band rows (multiples of the band height) by TrapStitchSeams,
  !> and the result is put in canonical order (CompactTrapCanonSort).
  !> Cost: polygons taller than a band are processed by every band they reach (sum_band_polys).
  subroutine AnyAngleBandedBoolean(npA, poA, xA, yA, npB, poB, xB, yB, op, target, t, nt, bs, status)
    integer(int64), intent(in) :: npA, poA(:), xA(:), yA(:), npB, poB(:), xB(:), yB(:)
    integer(int32), intent(in) :: op
    integer(int64), intent(in) :: target
    type(Trapezoid), allocatable, intent(out) :: t(:)
    integer(int64), intent(out) :: nt
    type(AnyAngleBandStats), intent(out) :: bs
    integer, intent(out) :: status
    type(Trapezoid), allocatable :: grow(:)
    integer(int64), allocatable :: ys(:), py1(:), py2(:)
    integer(int32), allocatable :: perm(:)
    integer(int64) :: np, ymin, ymax, maxspan, H, lo0, nbt, b, lo, hi, ip
    integer(int64) :: nedge, mb, nbe, anom
    integer :: cst, kpar
    real(real64) :: tq, ts1, ts2, ts3
    type(Trapezoid), allocatable :: bl(:)
    type(TrapList), allocatable :: bt(:)
    integer(int64), allocatable :: bn(:), bne(:), ban(:)
    integer, allocatable :: bst(:)
    real(real64), allocatable :: bts(:,:)
    bs = AnyAngleBandStats()
    nt = 0; status = 0
    allocate(t(1024))
    np = npA + npB
    if (np == 0) return
    tq = omp_get_wtime()
    ! polygon rows (index ip <= npA: A, else B)
    allocate(py1(np), py2(np))
    !$omp parallel do
    do ip = 1, np
       if (ip <= npA) then
          py1(ip) = minval(yA(poA(ip):poA(ip + 1) - 1)); py2(ip) = maxval(yA(poA(ip):poA(ip + 1) - 1))
       else
          py1(ip) = minval(yB(poB(ip - npA):poB(ip - npA + 1) - 1))
          py2(ip) = maxval(yB(poB(ip - npA):poB(ip - npA + 1) - 1))
       end if
    end do
    !$omp end parallel do
    nedge = (poA(npA + 1) - 1) + (poB(npB + 1) - 1)
    bs%edges = nedge
    ymin = minval(py1); ymax = maxval(py2); maxspan = maxval(py2 - py1)
    if (np >= int(huge(1_int32), int64)) then
       write(*, '(A,I0,A)') 'ERROR: AnyAngleBandedBoolean: ', np, ' polygons exceed int32 index limit'
       status = 2; return
    end if
    allocate(ys(np), perm(np))
    !$omp parallel do
    do ip = 1, np
       ys(ip) = py1(ip) + 2147483648_int64; perm(ip) = int(ip, int32)
    end do
    !$omp end parallel do
    call CompactSortPairs(ys, perm, np)
    !$omp parallel do
    do ip = 1, np
       ys(ip) = ys(ip) - 2147483648_int64
    end do
    !$omp end parallel do
    nbt = max(1_int64, (nedge + max(1_int64, target) - 1) / max(1_int64, target))
    H = max(1_int64, (ymax - ymin + nbt - 1) / nbt)
    lo0 = ymin - modulo(ymin, H)
    nbt = max(1_int64, (ymax - lo0 + H - 1) / H)
    bs%band_rows = H
    bs%t_select = bs%t_select + (omp_get_wtime() - tq)
    kpar = aa_band_par()
    if (kpar <= 1) then
       do b = 0, nbt - 1
          lo = lo0 + b * H; hi = lo + H
          call aa_band_one(lo, hi, np, npA, poA, xA, yA, npB, poB, xB, yB, ys, perm, py1, py2, maxspan, &
                           op, bl, mb, nbe, anom, cst, ts1, ts2, ts3)
          call band_account()
          if (cst /= 0) then
             status = cst; exit
          end if
          if (nt + mb > size(t, kind=int64)) then
             allocate(grow(max(2 * size(t, kind=int64), nt + mb)))
             grow(1:nt) = t(1:nt)
             call move_alloc(grow, t)
          end if
          if (mb > 0) t(nt + 1:nt + mb) = bl(1:mb)
          nt = nt + mb
          if (allocated(bl)) deallocate(bl)
       end do
    else
       !> kpar bands at a time (one thread each; the engine's inner regions run serially)
       allocate(bt(0:nbt - 1), bn(0:nbt - 1), bne(0:nbt - 1), ban(0:nbt - 1), bst(0:nbt - 1), &
                bts(3, 0:nbt - 1))
       !$omp parallel do num_threads(kpar) schedule(dynamic, 1) private(lo, hi)
       do b = 0, nbt - 1
          lo = lo0 + b * H; hi = lo + H
          call aa_band_one(lo, hi, np, npA, poA, xA, yA, npB, poB, xB, yB, ys, perm, py1, py2, maxspan, &
                           op, bt(b)%t, bn(b), bne(b), ban(b), bst(b), bts(1, b), bts(2, b), bts(3, b))
       end do
       !$omp end parallel do
       do b = 0, nbt - 1
          mb = bn(b); nbe = bne(b); anom = ban(b); ts1 = bts(1, b); ts2 = bts(2, b); ts3 = bts(3, b)
          call band_account()
          if (bst(b) /= 0) status = bst(b)
       end do
       nt = sum(bn)
       if (nt > size(t, kind=int64)) then
          deallocate(t); allocate(t(nt))
       end if
       nt = 0
       do b = 0, nbt - 1
          if (bn(b) > 0) t(nt + 1:nt + bn(b)) = bt(b)%t(1:bn(b))
          nt = nt + bn(b)
          if (allocated(bt(b)%t)) deallocate(bt(b)%t)
       end do
    end if
    deallocate(ys, perm, py1, py2)
    tq = omp_get_wtime()
    mb = nt
    if (nbt > 1) call TrapStitchSeams(t, nt, H)
    bs%stitched = mb - nt
    call CompactTrapCanonSort(t, nt)
    bs%t_stitch = omp_get_wtime() - tq
    if (status == 0 .and. bs%anomalies /= 0) status = 3
  contains
    subroutine band_account()
      if (nbe > 0) then
         bs%bands = bs%bands + 1
         bs%max_band_edges = max(bs%max_band_edges, nbe); bs%sum_band_edges = bs%sum_band_edges + nbe
      end if
      bs%max_band_traps = max(bs%max_band_traps, mb)
      bs%anomalies = bs%anomalies + anom
      bs%t_select = bs%t_select + ts1; bs%t_snap = bs%t_snap + ts2; bs%t_sweep = bs%t_sweep + ts3
    end subroutine band_account
  end subroutine AnyAngleBandedBoolean

  !> MAGPARSER_AA_BAND_PAR=K: K bands at a time, one thread each (default min(8, threads)).
  !> K = 1 runs one band at a time with all threads inside the engine: the smallest working set
  !> (one band), but the engine's many short parallel regions make small bands slow; K > 1 holds
  !> K bands' working sets at once. The result does not depend on K.
  integer function aa_band_par() result(k)
    character(len=16) :: v
    integer :: ln, ist
    k = min(8, omp_get_max_threads())
    call get_environment_variable('MAGPARSER_AA_BAND_PAR', v, ln, ist)
    if (ist == 0 .and. ln > 0) read(v, *, iostat=ist) k
    if (ist /= 0) k = min(8, omp_get_max_threads())
    k = max(1, min(k, omp_get_max_threads()))
  end function aa_band_par

  !> One band [lo, hi] of AnyAngleBandedBoolean: select the closure polygons, run the one-pass
  !> Boolean on them, return its trapezoids clipped to the band rows in tb(1:nout).
  !> nedges = vertices of the selected polygons (0: empty band); anom = anomalies; ts* = select,
  !> snap and sweep seconds. All array arguments are read only (safe in a parallel loop).
  subroutine aa_band_one(lo, hi, np, npA, poA, xA, yA, npB, poB, xB, yB, ys, perm, py1, py2, maxspan, &
                         op, tb, nout, nedges, anom, status, tsel, tsnap, tsweep)
    integer(int64), intent(in) :: lo, hi, np, npA, poA(:), xA(:), yA(:), npB, poB(:), xB(:), yB(:)
    integer(int64), intent(in) :: ys(:), py1(:), py2(:), maxspan
    integer(int32), intent(in) :: perm(:), op
    type(Trapezoid), allocatable, intent(inout) :: tb(:)
    integer(int64), intent(out) :: nout, nedges, anom
    integer, intent(out) :: status
    real(real64), intent(out) :: tsel, tsnap, tsweep
    type(TrapList) :: res(1)
    type(TrapMergeStats) :: sk
    type(Trapezoid) :: c
    integer(int64), allocatable :: sel(:), oa(:), xa2(:), ya2(:), ob(:), xb2(:), yb2(:)
    integer(int64) :: j, j1, j2, ip, wlo, whi, nsel, na, nb2, nva, nvb, i, mb
    integer(int32) :: ops(1)
    integer :: cst
    real(real64) :: tq
    nout = 0; nedges = 0; anom = 0; status = 0; tsel = 0; tsnap = 0; tsweep = 0
    if (allocated(tb)) deallocate(tb)
    tq = omp_get_wtime()
    ! S: polygons with y1 <= hi and y2 >= lo; W = hull of their rows
    j1 = first_ge(ys, np, lo - maxspan); j2 = last_le(ys, np, hi)
    wlo = huge(wlo); whi = -huge(whi); nsel = 0
    do j = j1, j2
       ip = perm(j)
       if (py2(ip) >= lo) then
          nsel = nsel + 1
          wlo = min(wlo, py1(ip)); whi = max(whi, py2(ip))
       end if
    end do
    if (nsel == 0) then
       allocate(tb(1)); tsel = omp_get_wtime() - tq; return
    end if
    ! L: polygons whose rows meet [wlo - 1, whi + 1], in input order per operand
    j1 = first_ge(ys, np, wlo - 1 - maxspan); j2 = last_le(ys, np, whi + 1)
    allocate(sel(max(1_int64, j2 - j1 + 1)))
    nsel = 0
    do j = j1, j2
       ip = perm(j)
       if (py2(ip) >= wlo - 1) then
          nsel = nsel + 1; sel(nsel) = ip
       end if
    end do
    call sort_i64(sel, nsel)
    na = 0; nva = 0; nvb = 0
    do j = 1, nsel
       ip = sel(j)
       if (ip <= npA) then
          na = na + 1; nva = nva + poA(ip + 1) - poA(ip)
       else
          nvb = nvb + poB(ip - npA + 1) - poB(ip - npA)
       end if
    end do
    nb2 = nsel - na
    allocate(oa(na + 1), xa2(max(nva, 1_int64)), ya2(max(nva, 1_int64)), &
             ob(nb2 + 1), xb2(max(nvb, 1_int64)), yb2(max(nvb, 1_int64)))
    call gather(sel(1:na), poA, xA, yA, 0_int64, oa, xa2, ya2)
    call gather(sel(na + 1:nsel), poB, xB, yB, npA, ob, xb2, yb2)
    deallocate(sel)
    nedges = nva + nvb
    tsel = omp_get_wtime() - tq
    sk = TrapMergeStats()
    ops(1) = op
    call TrapBooleanPolygons(na, oa, xa2, ya2, nb2, ob, xb2, yb2, 1, ops, res, sk, status)
    deallocate(oa, xa2, ya2, ob, xb2, yb2)
    anom = sk%anomalies
    tsnap = sk%t_total - sk%t_sweep - sk%t_stitch
    tsweep = sk%t_sweep + sk%t_stitch
    if (aa_profile_level() >= 2) write(*, '(A,I0,A,I0,9(A,F0.3))') 'PROFILE: band lo=', lo, ' edges=', nedges, &
         ' edges_t=', sk%t_edges, ' grid=', sk%t_grid, ' cross=', sk%t_cross, ' hot=', sk%t_hot, &
         ' hits=', sk%t_hits, ' frag=', sk%t_frag, ' sweep=', sk%t_sweep, ' stitch=', sk%t_stitch, ' total=', sk%t_total
    mb = res(1)%n
    allocate(tb(max(1_int64, mb)))
    if (status /= 0) return
    ! clip to the band rows (exact re-anchoring of k, no rounding)
    do i = 1, mb
       associate (z => res(1)%t(i))
         if (z%y2 <= lo .or. z%y1 >= hi) cycle
         if (z%y1 >= lo .and. z%y2 <= hi) then
            nout = nout + 1; tb(nout) = z
         else
            call trap_clip_y(z, lo, hi, c, cst)
            if (cst == K_TRAP_OK) then
               nout = nout + 1; tb(nout) = c
            else if (cst /= K_TRAP_EMPTY) then
               anom = anom + 1
            end if
         end if
       end associate
    end do
    deallocate(res(1)%t)
  end subroutine aa_band_one

  !> polygons ids(:) (global ids, operand offset `base`) of (po, px, py) -> (o, x, y)
  subroutine gather(ids, po, px, py, base, o, x, y)
    integer(int64), intent(in) :: ids(:), po(:), px(:), py(:), base
    integer(int64), intent(out) :: o(:), x(:), y(:)
    integer(int64) :: k, p, v, m
    o(1) = 1
    do k = 1, size(ids, kind=int64)
       p = ids(k) - base
       m = po(p + 1) - po(p)
       do v = 0, m - 1
          x(o(k) + v) = px(po(p) + v); y(o(k) + v) = py(po(p) + v)
       end do
       o(k + 1) = o(k) + m
    end do
  end subroutine gather

  !> ascending sort of a(1:n) (polygon ids; keeps the input order of the operands)
  subroutine sort_i64(a, n)
    integer(int64), intent(inout) :: a(:)
    integer(int64), intent(in) :: n
    integer(int32), allocatable :: iv(:)
    integer(int64), allocatable :: k(:)
    integer(int64) :: q
    if (n < 2) return
    allocate(iv(n), k(n))
    do q = 1, n
       k(q) = a(q); iv(q) = int(q, int32)
    end do
    call CompactSortPairs(k, iv, n)
    a(1:n) = k(1:n)
  end subroutine sort_i64

  !> first j with a(j) >= v (n + 1 if none)
  pure integer(int64) function first_ge(a, n, v) result(r)
    integer(int64), intent(in) :: a(:), n, v
    integer(int64) :: l, h2, md
    l = 1; h2 = n + 1
    do while (l < h2)
       md = (l + h2) / 2
       if (a(md) >= v) then
          h2 = md
       else
          l = md + 1
       end if
    end do
    r = l
  end function first_ge

  !> last j with a(j) <= v (0 if none)
  pure integer(int64) function last_le(a, n, v) result(r)
    integer(int64), intent(in) :: a(:), n, v
    integer(int64) :: l, h2, md
    l = 0; h2 = n
    do while (l < h2)
       md = (l + h2 + 1) / 2
       if (a(md) <= v) then
          l = md
       else
          h2 = md - 1
       end if
    end do
    r = l
  end function last_le

  !> MAGPARSER_AA_PROFILE level (2: also one line per band of a banded Boolean)
  integer function aa_profile_level()
    character(len=8) :: v
    integer :: ln, ist
    aa_profile_level = 0
    call get_environment_variable('MAGPARSER_AA_PROFILE', v, ln, ist)
    if (ist == 0 .and. ln > 0) read(v, *, iostat=ist) aa_profile_level
    if (ist /= 0) aa_profile_level = 1
  end function aa_profile_level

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

  subroutine store_raw(L, np, poff, px, py)
    type(Layer), intent(inout) :: L
    integer(int64), intent(in) :: np, poff(:), px(:), py(:)
    integer(int64) :: nv, j
    if (L%n_traps == 0) return                   !> demoted to boxes: nothing slanted left
    nv = poff(np + 1) - 1
    allocate(L%raw_off(np + 1), L%raw_x(max(nv, 1_int64)), L%raw_y(max(nv, 1_int64)))
    L%raw_off(1:np + 1) = poff(1:np + 1)
    !$omp parallel do
    do j = 1, nv
       L%raw_x(j) = int(px(j), int32); L%raw_y(j) = int(py(j), int32)
    end do
    !$omp end parallel do
    L%raw_np = np
  end subroutine store_raw

  !> Exact hole-free lattice polygons of a layer (boxes and trapezoids), e.g. for OASIS output.
  subroutine AnyAngleLayerPolys(L, np, poff, px, py)
    type(Layer), intent(inout), target :: L
    integer(int64), intent(out) :: np
    integer(int64), allocatable, intent(out) :: poff(:), px(:), py(:)
    call layer_polys(L, np, poff, px, py)
  end subroutine AnyAngleLayerPolys

  !> Exact polygons of a layer: boxes as rectangles, trapezoids as their lattice polygons.
  subroutine layer_polys(L, np, poff, px, py)
    type(Layer), intent(inout), target :: L
    integer(int64), intent(out) :: np
    integer(int64), allocatable, intent(out) :: poff(:), px(:), py(:)
    integer(int64) :: nb, nt, ntv, i, b0, v0
    integer(int64), allocatable :: tpo(:), tx(:), ty(:)
    integer(c_int64_t) :: st(8)
    type(c_ptr) :: h
    if (L%raw_np > 0 .and. L%raw_cache_n >= 0 .and. L%raw_cache_n /= L%n_traps) then
       deallocate(L%raw_off, L%raw_x, L%raw_y)   !> stale outline cache
       L%raw_np = 0; L%raw_cache_n = -1
    end if
    if (L%raw_np > 0) then                       !> loaded any-angle layer (source polygons) or cached outlines
       np = L%raw_np
       ntv = L%raw_off(np + 1) - 1
       allocate(poff(np + 1), px(max(ntv, 1_int64)), py(max(ntv, 1_int64)))
       poff(1:np + 1) = L%raw_off(1:np + 1)
       !$omp parallel do
       do i = 1, ntv
          px(i) = L%raw_x(i); py(i) = L%raw_y(i)
       end do
       !$omp end parallel do
       return
    end if
    call LayerExpand(L)
    nb = L%n_used
    nt = 0; ntv = 0
    if (L%n_traps > 0) then
       call TrapLayerWarm(L)
       st = 0
       h = ldb_trapset_polys(L%n_traps, L%traps, st)
       if (st(7) /= 0) write(*, '(A,I0)') 'ERROR: anyangle: polygon export anomalies=', st(7)
       nt = ldb_trapset_polys_count(h, ntv)
       allocate(tpo(nt + 1), tx(max(ntv, 1_int64)), ty(max(ntv, 1_int64)))
       call ldb_trapset_polys_get(h, tpo, tx, ty)
       call ldb_trapset_polys_free(h)
    end if
    np = nb + nt
    allocate(poff(np + 1), px(max(4*nb + ntv, 1_int64)), py(max(4*nb + ntv, 1_int64)))
    !$omp parallel do private(b0)
    do i = 1, nb
       b0 = 4*(i - 1)
       poff(i) = b0 + 1
       px(b0 + 1) = L%layer_boxes(i)%x1; py(b0 + 1) = L%layer_boxes(i)%y1
       px(b0 + 2) = L%layer_boxes(i)%x2; py(b0 + 2) = L%layer_boxes(i)%y1
       px(b0 + 3) = L%layer_boxes(i)%x2; py(b0 + 3) = L%layer_boxes(i)%y2
       px(b0 + 4) = L%layer_boxes(i)%x1; py(b0 + 4) = L%layer_boxes(i)%y2
    end do
    !$omp end parallel do
    v0 = 4*nb
    do i = 1, nt
       poff(nb + i) = v0 + tpo(i)
    end do
    poff(np + 1) = v0 + ntv + 1
    if (nt > 0) then
       px(v0 + 1:v0 + ntv) = tx(1:ntv); py(v0 + 1:v0 + ntv) = ty(1:ntv)
       deallocate(tpo, tx, ty)
       !> a result layer is usually an operand of several later operations (memoised CTR
       !> sub-terms): keep its outlines so the trapezoid -> polygon export runs once
       if (nb == 0 .and. aa_polycache()) then
          call store_raw(L, np, poff, px, py)
          L%raw_cache_n = L%n_traps
       end if
    end if
  end subroutine layer_polys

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
    call store_traps(out, sel, nsel)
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
    call layer_traps(A, tA, nA, status); if (status /= 0) return
    call TrapMorph(tA, nA, dE, dN, dW, dS, is_shrink, res, nres, st, status)
    if (status /= 0 .or. st%anomalies /= 0) then
       write(*, '(A,I0,A,I0)') 'ERROR: anyangle morph failed: status=', status, ' anomalies=', st%anomalies
       if (status == 0) status = 3
       call ClearLayer(out)
       return
    end if
    call store_traps(out, res, nres)
    write(*, '(A,L1,4(A,I0),3(A,I0),4(A,F0.3))') 'INFO: anyangle morph shrink=', is_shrink, &
         ' E=', dE, ' N=', dN, ' W=', dW, ' S=', dS, ' loops=', st%loops, ' collar=', st%collar_polys, &
         ' traps=', nres, ' t_loops=', st%t_loops, ' t_collar=', st%t_collar, &
         ' t_bool=', st%t_bool, ' t_total=', st%t_total
  end subroutine AnyAngleMorph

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
    call layer_traps(A, tA, nA, status); if (status /= 0) return
    k = TrapMorphPairScale(tA, nA, d, kmax)
    call TrapMorphPair(tA, nA, d, shrink_first, k, res, nres, st, status)
    if (status /= 0 .or. st%anomalies /= 0) then
       write(*, '(A,I0,A,I0)') 'ERROR: anyangle fused morph failed: status=', status, ' anomalies=', st%anomalies
       if (status == 0) status = 3
       call ClearLayer(out)
       return
    end if
    call store_traps(out, res, nres)
    write(*, '(A,A,3(A,I0),4(A,F0.3))') 'INFO: anyangle fused ', merge('UNDEROVER', 'OVERUNDER', shrink_first), &
         ' d=', d, ' k=', k, ' traps=', nres, ' t_loops=', st%t_loops, ' t_collar=', st%t_collar, &
         ' t_bool=', st%t_bool, ' t_total=', st%t_total
  end subroutine AnyAngleMorphPair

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
    call store_traps(out, sel, nsel)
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
    call TrapLayerWarm(L)
    if (L%n_traps > 0) then
       n = L%n_traps
       allocate(t(n)); t(1:n) = L%traps(1:n)
       return
    end if
    if (L%n_used == 0 .and. .not. L%is_compact) then
       n = 0; allocate(t(1)); return
    end if
    call LayerExpand(L)
    np = L%n_used
    allocate(poff(np + 1), px(max(4*np, 1_int64)), py(max(4*np, 1_int64)))
    call box_polys(L, np, poff, px, py)
    st = TrapMergeStats()
    call TrapMergePolygons(np, poff, px, py, t, n, st, status)
    if (status /= 0 .or. st%anomalies /= 0) then
       write(*, '(A,I0,A,I0)') 'ERROR: anyangle: box layer merge failed: status=', status, ' anomalies=', st%anomalies
       if (status == 0) status = 3
    end if
  end subroutine layer_traps

  subroutine box_polys(L, nb, poff, px, py)
    type(Layer), intent(in) :: L
    integer(int64), intent(in) :: nb
    integer(int64), intent(inout) :: poff(:), px(:), py(:)
    integer(int64) :: i, b0
    !$omp parallel do private(b0)
    do i = 1, nb
       b0 = 4*(i - 1)
       poff(i) = b0 + 1
       px(b0 + 1) = L%layer_boxes(i)%x1; py(b0 + 1) = L%layer_boxes(i)%y1
       px(b0 + 2) = L%layer_boxes(i)%x2; py(b0 + 2) = L%layer_boxes(i)%y1
       px(b0 + 3) = L%layer_boxes(i)%x2; py(b0 + 3) = L%layer_boxes(i)%y2
       px(b0 + 4) = L%layer_boxes(i)%x1; py(b0 + 4) = L%layer_boxes(i)%y2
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
    integer(int64) :: i
    type(Trapezoid), allocatable :: tw(:)
    integer :: st
    h = 0
    if (L%is_tcold) then                         !> digest of a cold layer: decode a private copy
       st = 0
       if (L%is_tcompact) then
          call TrapLayerDecodeCopy(L, tw)
       else
          call TrapColdDecode(L%tcold, tw, st)
       end if
       if (st /= 0) then                         !> never hash a partially decoded set
          write(*, '(A,I0)') 'ERROR: anyangle digest: cold layer decode failed, status=', st
          h = -1
          return
       end if
       !$omp parallel do reduction(+:h)
       do i = 1, L%n_traps
          h = h + trap_hash(tw(i))
       end do
       !$omp end parallel do
       return
    end if
    !$omp parallel do reduction(+:h)
    do i = 1, L%n_traps
       h = h + trap_hash(L%traps(i))
    end do
    !$omp end parallel do
  end function AnyAngleDigest

end module AnyAngleOpsModule
