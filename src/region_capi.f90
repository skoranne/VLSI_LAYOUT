! File   : region_capi.f90
! Author : Sandeep Koranne (C) 2026. All rights reserved.
! Purpose: In-process C ABI (db/pic_api.h, mpr_*) of the exact all-angle region engine for
!          JuliaXLS / any FFI caller: regions are canonical trapezoid sets (TrapezoidModule);
!          Booleans run through TrapBooleanPolygons (joint snap rounding, one sweep), sizing
!          through TrapMorph (isotropic offset with KLayout corner modes or round joins).
!
! Handles are Fortran-allocated MPRegion objects passed as c_ptr; mpr_free releases them.
! Coordinates are int64 dbu; ring offsets are 0-based on the C side (converted here).
! Non-polymorphic: plain type(...) dummies only (see AGENTS.md, ifx RTTI hazard).
module RegionCAPIModule
  use, intrinsic :: iso_fortran_env, only: int32, int64, real64
  use, intrinsic :: iso_c_binding
  use TrapezoidModule
  use TrapMergeModule
  use TrapPNumModule
  use TrapMorphModule
  use WideIntModule, only: i128, i128_to_real64
  implicit none
  private

  type, public :: MPRegion
     integer(int64) :: n = 0
     type(Trapezoid), allocatable :: t(:)
     logical :: have_loops = .false.
     integer(int64) :: nloop = 0, nvert = 0, npoly = 0
     integer(int64), allocatable :: loff(:), lx(:), ly(:), poly_off(:)   !> 1-based (C++ handle layout)
  end type MPRegion

  public :: mpr_from_rings, mpr_bool, mpr_size, mpr_grow4, mpr_count, mpr_get, mpr_area2, mpr_ntraps
  public :: mpr_digest, mpr_write, mpr_free
  public :: RegionFromTraps, RegionPolys, RegionLoops

  interface
     function ldb_trapset_loops(n, rec, lab, np, stats) result(h) bind(c, name='ldb_trapset_loops')
       import :: c_ptr, c_int64_t, Trapezoid
       integer(c_int64_t), value :: n, np
       type(Trapezoid), intent(in) :: rec(*)
       integer(c_int64_t), intent(in) :: lab(*)
       integer(c_int64_t), intent(out) :: stats(*)
       type(c_ptr) :: h
     end function ldb_trapset_loops
     subroutine ldb_trapset_loops_poly_off(h, poff) bind(c, name='ldb_trapset_loops_poly_off')
       import :: c_ptr, c_int64_t
       type(c_ptr), value :: h
       integer(c_int64_t), intent(out) :: poff(*)
     end subroutine ldb_trapset_loops_poly_off
     function ldb_trapset_polys(n, rec, stats) result(h) bind(c, name='ldb_trapset_polys')
       import :: c_ptr, c_int64_t, Trapezoid
       integer(c_int64_t), value :: n
       type(Trapezoid), intent(in) :: rec(*)
       integer(c_int64_t), intent(out) :: stats(*)
       type(c_ptr) :: h
     end function ldb_trapset_polys
     function ldb_trapset_polys_count(h, nvert) result(n) bind(c, name='ldb_trapset_polys_count')
       import :: c_ptr, c_int64_t
       type(c_ptr), value :: h
       integer(c_int64_t), intent(out) :: nvert
       integer(c_int64_t) :: n
     end function ldb_trapset_polys_count
     subroutine ldb_trapset_polys_get(h, poff, xs, ys) bind(c, name='ldb_trapset_polys_get')
       import :: c_ptr, c_int64_t
       type(c_ptr), value :: h
       integer(c_int64_t), intent(out) :: poff(*), xs(*), ys(*)
     end subroutine ldb_trapset_polys_get
     subroutine ldb_trapset_polys_free(h) bind(c, name='ldb_trapset_polys_free')
       import :: c_ptr
       type(c_ptr), value :: h
     end subroutine ldb_trapset_polys_free
     function ldb_ow_trapset(h, layer, dt, n, rec, stats) result(rc) bind(c, name='ldb_ow_trapset')
       import :: c_ptr, c_int, c_int64_t, Trapezoid
       type(c_ptr), value :: h
       integer(c_int), value :: layer, dt
       integer(c_int64_t), value :: n
       type(Trapezoid), intent(in) :: rec(*)
       integer(c_int64_t), intent(out) :: stats(*)
       integer(c_int) :: rc
     end function ldb_ow_trapset
  end interface

contains

  ! ------------------------------------------------------------------ Fortran-side helpers

  !> new region handle owning a copy of t(1:n)
  function RegionFromTraps(t, n) result(h)
    type(Trapezoid), intent(in) :: t(:)
    integer(int64), intent(in) :: n
    type(c_ptr) :: h
    type(MPRegion), pointer :: r
    allocate(r)
    r%n = n
    allocate(r%t(max(n, 1_int64)))
    if (n > 0) r%t(1:n) = t(1:n)
    h = c_loc(r)
  end function RegionFromTraps

  !> exact hole-free lattice polygons (holes bridged) of a region, 1-based offsets
  subroutine RegionPolys(r, np, poff, px, py)
    type(MPRegion), intent(in) :: r
    integer(int64), intent(out) :: np
    integer(int64), allocatable, intent(out) :: poff(:), px(:), py(:)
    integer(c_int64_t) :: st(8), nv
    type(c_ptr) :: h
    if (r%n == 0) then
       np = 0; allocate(poff(1), px(1), py(1)); poff(1) = 1
       return
    end if
    st = 0
    h = ldb_trapset_polys(r%n, r%t, st)
    call report_anomalies('polygons', st(7))
    np = ldb_trapset_polys_count(h, nv)
    allocate(poff(np + 1), px(max(nv, 1_int64)), py(max(nv, 1_int64)))
    call ldb_trapset_polys_get(h, poff, px, py)
    call ldb_trapset_polys_free(h)
  end subroutine RegionPolys

  subroutine report_anomalies(what, n)
    character(len=*), intent(in) :: what
    integer(int64), intent(in) :: n
    if (n /= 0) write(*, '(3a,i0)') 'ERROR: region ', what, ': anomalies=', n
  end subroutine report_anomalies

  !> oriented unbridged loops (outer CCW, holes CW) grouped per polygon (cached in r)
  subroutine RegionLoops(r)
    type(MPRegion), intent(inout) :: r
    type(TrapPolys) :: P
    integer(c_int64_t) :: st(8)
    type(c_ptr) :: h
    if (r%have_loops) return
    r%have_loops = .true.
    if (r%n == 0) then
       r%nloop = 0; r%nvert = 0; r%npoly = 0
       allocate(r%loff(1), r%lx(1), r%ly(1), r%poly_off(1))
       r%loff(1) = 1; r%poly_off(1) = 1
       return
    end if
    call TrapPNum(r%t, r%n, P)
    st = 0
    h = ldb_trapset_loops(r%n, r%t, P%lab, P%np, st)
    call report_anomalies('loops', st(7) + P%anomalies)
    r%nloop = ldb_trapset_polys_count(h, r%nvert)
    allocate(r%loff(r%nloop + 1), r%lx(max(r%nvert, 1_int64)), r%ly(max(r%nvert, 1_int64)))
    call ldb_trapset_polys_get(h, r%loff, r%lx, r%ly)
    r%npoly = P%np
    allocate(r%poly_off(P%np + 1))
    call ldb_trapset_loops_poly_off(h, r%poly_off)
    call ldb_trapset_polys_free(h)
    call outer_first(r)
  end subroutine RegionLoops

  !> Reorder the loops of every polygon so its outer (CCW, positive area) loop comes first
  !> (ldb_trapset_loops groups the loops of a polygon but does not order them).
  subroutine outer_first(r)
    type(MPRegion), intent(inout) :: r
    integer(int64), allocatable :: nlx(:), nly(:), nloff(:)
    integer(int64) :: p, l, l0, l1, iv, k, a, b, lo
    real(real64) :: s, best
    allocate(nlx(size(r%lx)), nly(size(r%ly)), nloff(r%nloop + 1))
    iv = 1
    lo = 1
    do p = 1, r%npoly
       l0 = r%poly_off(p); l1 = r%poly_off(p + 1) - 1
       ! the outer loop: positive signed area (largest, for safety)
       k = l0; best = -huge(1.0_real64)
       do l = l0, l1
          a = r%loff(l); b = r%loff(l + 1) - 1
          s = loop_area2(r%lx, r%ly, a, b)
          if (s > best) then
             best = s; k = l
          end if
       end do
       call put_loop(k)
       do l = l0, l1
          if (l /= k) call put_loop(l)
       end do
    end do
    nloff(lo) = iv
    call move_alloc(nlx, r%lx); call move_alloc(nly, r%ly); call move_alloc(nloff, r%loff)
  contains
    subroutine put_loop(l)
      integer(int64), intent(in) :: l
      integer(int64) :: a, b, n
      a = r%loff(l); b = r%loff(l + 1) - 1; n = b - a + 1
      nloff(lo) = iv
      if (n > 0) then
         nlx(iv:iv + n - 1) = r%lx(a:b); nly(iv:iv + n - 1) = r%ly(a:b)
      end if
      iv = iv + n; lo = lo + 1
    end subroutine put_loop
  end subroutine outer_first

  pure real(real64) function loop_area2(x, y, a, b) result(s)
    integer(int64), intent(in) :: x(:), y(:), a, b
    integer(int64) :: i, j
    s = 0.0_real64
    do i = a, b
       j = i + 1
       if (j > b) j = a
       s = s + real(x(i) - x(a), real64) * real(y(j) - y(a), real64) - real(x(j) - x(a), real64) * real(y(i) - y(a), real64)
    end do
  end function loop_area2

  subroutine c_rings_to_f(nr, off, x, y, poff, px, py)
    integer(c_int64_t), intent(in) :: nr
    integer(c_int64_t), intent(in) :: off(*), x(*), y(*)
    integer(int64), allocatable, intent(out) :: poff(:), px(:), py(:)
    integer(int64) :: nv
    nv = off(nr + 1)
    allocate(poff(nr + 1), px(max(nv, 1_int64)), py(max(nv, 1_int64)))
    poff(1:nr + 1) = off(1:nr + 1) + 1
    if (nv > 0) then
       px(1:nv) = x(1:nv); py(1:nv) = y(1:nv)
    end if
  end subroutine c_rings_to_f

  ! ------------------------------------------------------------------ C ABI

  function mpr_from_rings(nr, off, x, y, status) result(h) bind(c, name='mpr_from_rings')
    integer(c_int64_t), value :: nr
    integer(c_int64_t), intent(in) :: off(*), x(*), y(*)
    integer(c_int64_t), intent(out) :: status
    type(c_ptr) :: h
    integer(int64), allocatable :: poff(:), px(:), py(:)
    type(Trapezoid), allocatable :: t(:)
    integer(int64) :: n
    type(TrapMergeStats) :: st
    integer :: ist
    status = 0
    if (nr <= 0) then
       allocate(t(1)); h = RegionFromTraps(t, 0_int64); return
    end if
    call c_rings_to_f(nr, off, x, y, poff, px, py)
    st = TrapMergeStats()
    call TrapMergePolygons(nr, poff, px, py, t, n, st, ist, oriented=.true.)
    status = ist
    if (st%anomalies /= 0 .and. status == 0) status = 3
    if (status /= 0) n = 0
    if (.not. allocated(t)) allocate(t(1))
    h = RegionFromTraps(t, n)
  end function mpr_from_rings

  function mpr_bool(op, a, b, status) result(h) bind(c, name='mpr_bool')
    integer(c_int32_t), value :: op
    type(c_ptr), value :: a, b
    integer(c_int64_t), intent(out) :: status
    type(c_ptr) :: h
    type(MPRegion), pointer :: ra, rb
    integer(int64) :: npA, npB
    integer(int64), allocatable :: poA(:), xA(:), yA(:), poB(:), xB(:), yB(:)
    type(TrapList) :: res(1)
    type(TrapMergeStats) :: st
    integer(int32) :: ops(1)
    integer :: ist
    type(Trapezoid) :: dummy(1)
    status = 0
    if (op < 1 .or. op > 4 .or. .not. c_associated(a) .or. .not. c_associated(b)) then
       status = 1; h = RegionFromTraps(dummy, 0_int64); return
    end if
    call c_f_pointer(a, ra); call c_f_pointer(b, rb)
    call RegionPolys(ra, npA, poA, xA, yA)
    call RegionPolys(rb, npB, poB, xB, yB)
    ops(1) = int(op, int32)
    st = TrapMergeStats()
    call TrapBooleanPolygons(npA, poA, xA, yA, npB, poB, xB, yB, 1, ops, res, st, ist)
    status = ist
    if (st%anomalies /= 0 .and. status == 0) status = 3
    if (status /= 0 .or. res(1)%n == 0 .or. .not. allocated(res(1)%t)) then
       h = RegionFromTraps(dummy, 0_int64)
    else
       h = RegionFromTraps(res(1)%t, res(1)%n)
    end if
  end function mpr_bool

  function mpr_size(a, d, mode, nseg, status) result(h) bind(c, name='mpr_size')
    type(c_ptr), value :: a
    integer(c_int64_t), value :: d
    integer(c_int32_t), value :: mode, nseg
    integer(c_int64_t), intent(out) :: status
    type(c_ptr) :: h
    type(MPRegion), pointer :: ra
    type(Trapezoid), allocatable :: res(:)
    type(Trapezoid) :: dummy(1)
    integer(int64) :: nres, ad
    type(TrapMorphStats) :: st
    integer :: ist, m0, n0
    status = 0
    if (.not. c_associated(a)) then
       status = 1; h = RegionFromTraps(dummy, 0_int64); return
    end if
    call c_f_pointer(a, ra)
    if (ra%n == 0) then
       h = RegionFromTraps(dummy, 0_int64); return
    end if
    ad = abs(d)
    !$omp critical (mpr_morph_mode)
    call TrapMorphGetCorner(m0, n0)
    if (mode >= 0) call TrapMorphSetCorner(int(mode), merge(int(nseg), n0, nseg > 0))
    call TrapMorph(ra%t, ra%n, ad, ad, ad, ad, d < 0, res, nres, st, ist)
    call TrapMorphSetCorner(m0, n0)
    !$omp end critical (mpr_morph_mode)
    status = ist
    if (st%anomalies /= 0 .and. status == 0) status = 3
    if (status /= 0 .or. nres == 0) then
       h = RegionFromTraps(dummy, 0_int64)
    else
       h = RegionFromTraps(res, nres)
    end if
  end function mpr_size

  function mpr_grow4(a, e, n, w, s, status) result(h) bind(c, name='mpr_grow4')
    type(c_ptr), value :: a
    integer(c_int64_t), value :: e, n, w, s
    integer(c_int64_t), intent(out) :: status
    type(c_ptr) :: h
    type(MPRegion), pointer :: ra
    type(Trapezoid), allocatable :: res(:)
    type(Trapezoid) :: dummy(1)
    integer(int64) :: nres
    type(TrapMorphStats) :: st
    integer :: ist
    status = 0
    if (.not. c_associated(a) .or. min(e, n, w, s) < 0) then
       status = 1; h = RegionFromTraps(dummy, 0_int64); return
    end if
    call c_f_pointer(a, ra)
    if (ra%n == 0) then
       h = RegionFromTraps(dummy, 0_int64); return
    end if
    call TrapMorph(ra%t, ra%n, e, n, w, s, .false., res, nres, st, ist)
    status = ist
    if (st%anomalies /= 0 .and. status == 0) status = 3
    if (status /= 0 .or. nres == 0) then
       h = RegionFromTraps(dummy, 0_int64)
    else
       h = RegionFromTraps(res, nres)
    end if
  end function mpr_grow4

  function mpr_count(r, nring, nvert) result(np) bind(c, name='mpr_count')
    type(c_ptr), value :: r
    integer(c_int64_t), intent(out) :: nring, nvert
    integer(c_int64_t) :: np
    type(MPRegion), pointer :: rr
    np = 0; nring = 0; nvert = 0
    if (.not. c_associated(r)) return
    call c_f_pointer(r, rr)
    call RegionLoops(rr)
    np = rr%npoly; nring = rr%nloop; nvert = rr%nvert
  end function mpr_count

  subroutine mpr_get(r, poly_off, ring_off, x, y) bind(c, name='mpr_get')
    type(c_ptr), value :: r
    integer(c_int64_t), intent(out) :: poly_off(*), ring_off(*), x(*), y(*)
    type(MPRegion), pointer :: rr
    if (.not. c_associated(r)) return
    call c_f_pointer(r, rr)
    call RegionLoops(rr)
    poly_off(1:rr%npoly + 1) = rr%poly_off(1:rr%npoly + 1) - 1
    ring_off(1:rr%nloop + 1) = rr%loff(1:rr%nloop + 1) - 1
    if (rr%nvert > 0) then
       x(1:rr%nvert) = rr%lx(1:rr%nvert); y(1:rr%nvert) = rr%ly(1:rr%nvert)
    end if
  end subroutine mpr_get

  function mpr_area2(r) result(a2) bind(c, name='mpr_area2')
    type(c_ptr), value :: r
    integer(c_int64_t) :: a2
    type(MPRegion), pointer :: rr
    type(i128) :: v
    logical :: isint
    a2 = 0
    if (.not. c_associated(r)) return
    call c_f_pointer(r, rr)
    if (rr%n == 0) return
    call trap_area2(rr%t, rr%n, v, isint)
    if (v%hi == 0 .or. v%hi == 1) then           ! 0 .. 2**63 - 1: exact
       a2 = v%hi*4611686018427387904_int64 + v%lo
    else
       a2 = huge(a2)                             ! does not fit
    end if
  end function mpr_area2

  function mpr_ntraps(r) result(n) bind(c, name='mpr_ntraps')
    type(c_ptr), value :: r
    integer(c_int64_t) :: n
    type(MPRegion), pointer :: rr
    n = 0
    if (.not. c_associated(r)) return
    call c_f_pointer(r, rr)
    n = rr%n
  end function mpr_ntraps

  function mpr_digest(r) result(h) bind(c, name='mpr_digest')
    type(c_ptr), value :: r
    integer(c_int64_t) :: h
    type(MPRegion), pointer :: rr
    integer(int64) :: i
    h = 0
    if (.not. c_associated(r)) return
    call c_f_pointer(r, rr)
    do i = 1, rr%n
       h = iand(h + trap_hash(rr%t(i)), int(z'FFFFFFFFFFFF', int64))
    end do
  end function mpr_digest

  function mpr_write(ow, r, layer, datatype) result(rc) bind(c, name='mpr_write')
    type(c_ptr), value :: ow, r
    integer(c_int32_t), value :: layer, datatype
    integer(c_int) :: rc
    type(MPRegion), pointer :: rr
    integer(c_int64_t) :: st(8)
    rc = 1
    if (.not. c_associated(r) .or. .not. c_associated(ow)) return
    call c_f_pointer(r, rr)
    rc = 0
    if (rr%n == 0) return
    st = 0
    rc = ldb_ow_trapset(ow, int(layer, c_int), int(datatype, c_int), rr%n, rr%t, st)
  end function mpr_write

  subroutine mpr_free(r) bind(c, name='mpr_free')
    type(c_ptr), value :: r
    type(MPRegion), pointer :: rr
    if (.not. c_associated(r)) return
    call c_f_pointer(r, rr)
    deallocate(rr)
  end subroutine mpr_free

end module RegionCAPIModule
