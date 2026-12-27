! File   : repl_trap.f90
! Author : Sandeep Koranne (C) 2026. All rights reserved.
! Purpose: replicated (compact) any-angle layers and the band program (plan D2/D4, phase 4).
!
! A `decl arraydesign ... ROT theta` design is one library cell flattened once under
! (theta, mirror) about the origin plus a list of integer instance offsets o_ij (array_synth.cpp:
! every instance is an exact integer translate). Here the cell's polygons are kept once per layer
! (int32 vertices, bucketed by seam rows) and never replicated: a band of rows lo..hi is
! materialised on demand (ReplExtract) from the instances that meet it, and the any-angle
! Booleans run on it with band-local snap rounding (TrapBooleanBand, seam grid G). A 1e11-trapezoid
! array therefore costs the leaf polygons (~GB) plus one band of working memory.
!
! The band program (BandRunOne) computes, for a layer pair (A, B), the jointly snapped results
! OR, AND, A NOT B, XOR, B NOT A, A, B on the band and reduces them to a BandResult: per op the
! trapezoid count, the exact twice-area (i128; integer because every band corner is a seam hot
! pixel centre) and an order-independent digest (sum and xor of trap_hash over the trapezoids cut
! at every seam row, so it does not depend on the band plan). Band results are exact partial sums:
! the global census is their sum, identical for any band height, any band order, any host.
! Band-local identities checked exactly: OR = AND + NOT + BNOTA, XOR = NOT + BNOTA,
! A = AND + NOT, B = AND + BNOTA (areas), plus zero anomalies (patterns mode sweeps only AND, NOT
! and BNOTA and derives the other areas, so there only the anomaly count is checked).
!
! No type-bound procedures, no class(): plain types (ifx RTTI hazard, AGENTS.md).
module ReplTrapModule
  use, intrinsic :: iso_fortran_env, only: int32, int64, real64
  use, intrinsic :: iso_c_binding
  use omp_lib
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use TrapezoidModule
  use TrapMergeModule
  use WideIntModule
  use TrapDedupModule, only: TrapDedupStream, TrapDedupStreamAppend
#ifdef MAGPARSER_OFFLOAD
  use DeviceRegistryModule, only: DevicePrepare
#endif
  implicit none
#include "omp_requires.inc"
  private

  integer, parameter, public :: K_BAND_NOPS = 7
  integer(int32), parameter, public :: BAND_OPS(K_BAND_NOPS) = &
       [TOP_OR, TOP_AND, TOP_NOT, TOP_XOR, TOP_BNOTA, TOP_A, TOP_B]
  character(len=5), parameter, public :: BAND_OPNAME(K_BAND_NOPS) = &
       ['OR   ', 'AND  ', 'NOT  ', 'XOR  ', 'BNOTA', 'A    ', 'B    ']

  !> One layer of the leaf cell (already rotated): polygons with int32 vertices, bucketed by
  !> rows of height bh (polygon p is listed in every bucket its y range meets).
  type, public :: ReplLeaf
     integer(int64) :: np = 0, nv = 0
     integer(int64), allocatable :: poff(:)            !< 1-based vertex start, np+1 entries
     integer(int32), allocatable :: x(:), y(:)
     integer(int32), allocatable :: pymin(:), pymax(:)
     integer(int64) :: ymin = 0, ymax = -1, xmin = 0, xmax = -1
     integer(int64) :: bh = 65536, b0 = 0, nbk = 0     !< bucket k covers rows b0+k*bh .. b0+(k+1)*bh-1
     integer(int64), allocatable :: boff(:)
     integer(int32), allocatable :: bid(:)
  end type ReplLeaf

  type, public :: ReplDesign
     integer :: nlay = 0
     type(ReplLeaf), allocatable :: leaf(:)
     integer(int64) :: ninst = 0
     integer(int64), allocatable :: ox(:), oy(:)
     integer(int64) :: seam = 65536
     integer(int64) :: ymin = 0, ymax = -1               !< rows covered by the arrayed design
     real(real64) :: angle = 0
     integer :: mirror = 0
     integer(int64) :: cext(4) = 0                       !< unrotated cell bbox
     !> memo mode (ReplMemoize): bands run on the leaf alone (ox = oy = 0) and every result is
     !> replicated to the instance offsets mtx/mty (exact: instances are disjoint integer translates)
     logical :: memo = .false.
     integer(int64) :: nmemo = 0
     integer(int64), allocatable :: mtx(:), mty(:)
     logical :: patterns = .false.                       !< sweep AND, NOT, BNOTA only; derive the rest
  end type ReplDesign

  type, public :: BandResult
     integer(int64) :: band = 0, lo = 0, hi = 0
     integer(int64) :: edges = 0, anomalies = 0, ninst = 0
     integer(int64) :: n(K_BAND_NOPS) = 0
     type(i128) :: a2(K_BAND_NOPS)
     integer(int64) :: hsum(K_BAND_NOPS) = 0, hxor(K_BAND_NOPS) = 0
     integer :: status = 0                               !< 0 ok, 1 boolean status, 2 identity, 3 non-integer area
     real(real64) :: secs = 0
  end type BandResult

  public :: ReplLoad, ReplExtract, BandRunOne, BandResultAdd, BandResultLine, ReplRelease
  public :: ReplTotalRange, TrapCutDigest, BandResultParse, ReplMemoize, ReplFootprint, ReplStoreAppend

  interface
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
     integer(c_int) function ldb_array_write(lib, cell, outp, top, cols, rows, sx, sy, gap, ang, &
          ox, oy, mirror, ext, info, err, errsz) bind(c, name='ldb_array_write')
       import :: c_char, c_int, c_int64_t, c_double, c_size_t
       character(kind=c_char), intent(in) :: lib(*), cell(*), outp(*), top(*)
       integer(c_int64_t), value :: cols, rows, sx, sy, gap
       real(c_double), value :: ang
       integer(c_int64_t), value :: ox, oy
       integer(c_int), value :: mirror
       integer(c_int64_t), intent(out) :: ext(4), info(5)
       character(kind=c_char), intent(inout) :: err(*)
       integer(c_size_t), value :: errsz
     end function ldb_array_write
     integer(c_int) function ldb_array_offsets(lib, cell, cols, rows, sx, sy, gap, ang, ox, oy, &
          offs, ext, info, err, errsz) bind(c, name='ldb_array_offsets')
       import :: c_char, c_int, c_int64_t, c_double, c_size_t
       character(kind=c_char), intent(in) :: lib(*), cell(*)
       integer(c_int64_t), value :: cols, rows, sx, sy, gap
       real(c_double), value :: ang
       integer(c_int64_t), value :: ox, oy
       integer(c_int64_t), intent(out) :: offs(*), ext(4), info(5)
       character(kind=c_char), intent(inout) :: err(*)
       integer(c_size_t), value :: errsz
     end function ldb_array_offsets
  end interface

contains

  pure function cstr_arr(s) result(c)
    character(len=*), intent(in) :: s
    character(kind=c_char) :: c(len_trim(s) + 1)
    integer :: i, m
    m = len_trim(s)
    do i = 1, m
       c(i) = s(i:i)
    end do
    c(m + 1) = c_null_char
  end function cstr_arr

  !> Load the leaf cell `cell` of `lib` rotated by `angle` (and mirrored) about the origin on the
  !> given layers, and the cols x rows instance offsets. leaf_tmp: path of a scratch wrapper file.
  !> win (optional, leaf frame x0,y0,x1,y1): keep only leaf polygons whose bbox meets it.
  !> status: 0 ok, 1 C error (msg), 2 coordinate range.
  subroutine ReplLoad(lib, cell, cols, rows, sx, sy, gap, angle, mirror, nlay, lays, dts, seam, &
                      leaf_tmp, D, status, msg, win)
    character(len=*), intent(in) :: lib, cell, leaf_tmp
    integer(int64), intent(in) :: cols, rows, sx, sy, gap, seam
    real(real64), intent(in) :: angle
    integer, intent(in) :: mirror, nlay
    integer(c_int), intent(in) :: lays(:), dts(:)
    type(ReplDesign), intent(inout) :: D
    integer, intent(out) :: status
    character(len=*), intent(out) :: msg
    integer(int64), intent(in), optional :: win(4)
    integer(c_int64_t), target :: cwin(4)
    type(c_ptr) :: pwin
    character(kind=c_char) :: err(512)
    character(kind=c_char, len=:), allocatable, target :: libz
    type(c_ptr) :: libs(1), h
    integer(c_int64_t) :: ext(4), info(5), nvert
    integer(c_int64_t), allocatable :: offs(:), poff(:), xs(:), ys(:)
    integer(int64) :: k, n, i
    integer :: rc
    status = 0; msg = ''
    err = c_null_char
    call ReplRelease(D)
    D%seam = seam; D%angle = angle; D%mirror = mirror
    rc = ldb_array_write(cstr_arr(lib), cstr_arr(cell), cstr_arr(leaf_tmp), cstr_arr('REPL_LEAF'), &
                         1_c_int64_t, 1_c_int64_t, &
                         0_c_int64_t, 0_c_int64_t, 0_c_int64_t, real(angle, c_double), 0_c_int64_t, &
                         0_c_int64_t, int(mirror, c_int), ext, info, err, size(err, kind=c_size_t))
    if (rc /= 0) then
       status = 1; msg = 'leaf: '//c2f(err); return
    end if
    D%ninst = cols * rows
    allocate(offs(2 * D%ninst), D%ox(D%ninst), D%oy(D%ninst))
    rc = ldb_array_offsets(cstr_arr(lib), cstr_arr(cell), cols, rows, sx, sy, gap, real(angle, c_double), &
                           0_c_int64_t, 0_c_int64_t, offs, ext, info, err, size(err, kind=c_size_t))
    if (rc /= 0) then
       status = 1; msg = 'offsets: '//c2f(err); return
    end if
    do i = 1, D%ninst
       D%ox(i) = offs(2*i - 1); D%oy(i) = offs(2*i)
    end do
    D%cext = ext
    libz = trim(lib)//c_null_char
    libs(1) = c_loc(libz)
    pwin = c_null_ptr
    if (present(win)) then
       cwin = win; pwin = c_loc(cwin)
    end if
    h = ldb_polys_load2(cstr_arr(leaf_tmp), 1_c_int, libs, int(nlay, c_int), lays, dts, pwin, err, &
                        size(err, kind=c_size_t))
    if (.not. c_associated(h)) then
       status = 1; msg = 'load: '//c2f(err); return
    end if
    D%nlay = nlay
    allocate(D%leaf(nlay))
    do k = 1, nlay
       n = ldb_polys_count(h, int(k - 1, c_int), nvert)
       allocate(poff(n + 1), xs(max(nvert, 1_int64)), ys(max(nvert, 1_int64)))
       call ldb_polys_get(h, int(k - 1, c_int), poff, xs, ys)
       if (nvert > 0) then
          if (maxval(abs(xs(1:nvert))) > huge(1_int32) / 2 .or. maxval(abs(ys(1:nvert))) > huge(1_int32) / 2) then
             status = 2; msg = 'leaf coordinates exceed int32/2'
             deallocate(poff, xs, ys)
             call ldb_polys_free(h)
             call ReplRelease(D)
             return
          end if
       end if
       if (n >= int(huge(1_int32), int64)) then
          status = 2; msg = 'leaf polygon count exceeds int32 limit'
          deallocate(poff, xs, ys)
          call ldb_polys_free(h)
          call ReplRelease(D)
          return
       end if
       call leaf_build(D%leaf(k), n, poff, xs, ys, seam)
       deallocate(poff, xs, ys)
    end do
    call ldb_polys_free(h)
    call ReplTotalRange(D, D%ymin, D%ymax)
  contains
    function c2f(e) result(s)
      character(kind=c_char), intent(in) :: e(:)
      character(len=512) :: s
      integer :: j
      s = ''
      do j = 1, size(e)
         if (e(j) == c_null_char) exit
         s(j:j) = e(j)
      end do
    end function c2f
  end subroutine ReplLoad

  subroutine leaf_build(L, n, poff, xs, ys, bh)
    type(ReplLeaf), intent(inout) :: L
    integer(int64), intent(in) :: n, poff(:), xs(:), ys(:), bh
    integer(int64) :: p, b, b1, b2, tot
    integer(int64), allocatable :: cnt(:), pos(:)
    L%np = n; L%nv = poff(n + 1) - 1; L%bh = bh
    allocate(L%poff(n + 1), L%x(max(L%nv, 1_int64)), L%y(max(L%nv, 1_int64)), &
             L%pymin(max(n, 1_int64)), L%pymax(max(n, 1_int64)))
    L%poff = poff(1:n + 1)
    L%x(1:L%nv) = int(xs(1:L%nv), int32); L%y(1:L%nv) = int(ys(1:L%nv), int32)
    if (n == 0) then
       L%nbk = 0; allocate(L%boff(1), L%bid(1)); L%boff = 0; return
    end if
    !$omp parallel do
    do p = 1, n
       L%pymin(p) = minval(L%y(poff(p):poff(p + 1) - 1)); L%pymax(p) = maxval(L%y(poff(p):poff(p + 1) - 1))
    end do
    !$omp end parallel do
    L%ymin = minval(L%pymin(1:n)); L%ymax = maxval(L%pymax(1:n))
    L%xmin = minval(L%x(1:L%nv)); L%xmax = maxval(L%x(1:L%nv))
    L%b0 = L%ymin - modulo(L%ymin, bh)
    L%nbk = (L%ymax - L%b0) / bh + 1
    allocate(cnt(L%nbk), L%boff(L%nbk + 1), pos(L%nbk))
    cnt = 0
    do p = 1, n
       b1 = (L%pymin(p) - L%b0) / bh + 1; b2 = (L%pymax(p) - L%b0) / bh + 1
       do b = b1, b2
          cnt(b) = cnt(b) + 1
       end do
    end do
    L%boff(1) = 0
    do b = 1, L%nbk
       L%boff(b + 1) = L%boff(b) + cnt(b)
    end do
    tot = L%boff(L%nbk + 1)
    allocate(L%bid(max(tot, 1_int64)))
    pos = L%boff(1:L%nbk)
    do p = 1, n
       b1 = (L%pymin(p) - L%b0) / bh + 1; b2 = (L%pymax(p) - L%b0) / bh + 1
       do b = b1, b2
          pos(b) = pos(b) + 1; L%bid(pos(b)) = int(p, int32)
       end do
    end do
  end subroutine leaf_build

  subroutine ReplRelease(D)
    type(ReplDesign), intent(inout) :: D
    if (allocated(D%leaf)) deallocate(D%leaf)
    if (allocated(D%ox)) deallocate(D%ox)
    if (allocated(D%oy)) deallocate(D%oy)
    if (allocated(D%mtx)) deallocate(D%mtx)
    if (allocated(D%mty)) deallocate(D%mty)
    D%nlay = 0; D%ninst = 0
    D%memo = .false.; D%nmemo = 0; D%patterns = .false.
  end subroutine ReplRelease

  !> Rows covered by the arrayed design (all layers, all instances).
  subroutine ReplTotalRange(D, ymin, ymax)
    type(ReplDesign), intent(in) :: D
    integer(int64), intent(out) :: ymin, ymax
    integer :: k
    ymin = huge(ymin); ymax = -huge(ymax)
    if (D%ninst == 0) return
    do k = 1, D%nlay
       if (D%leaf(k)%np == 0) cycle
       ymin = min(ymin, minval(D%oy) + D%leaf(k)%ymin)
       ymax = max(ymax, maxval(D%oy) + D%leaf(k)%ymax)
    end do
  end subroutine ReplTotalRange

  !> Polygons of layer k of the arrayed design with a vertex row range meeting wlo..whi (whole
  !> polygons, translated by their instance offset), in the TrapBooleanPolygons layout.
  subroutine ReplExtract(D, k, wlo, whi, np, poff, px, py, ninst_hit)
    type(ReplDesign), intent(in) :: D
    integer, intent(in) :: k
    integer(int64), intent(in) :: wlo, whi
    integer(int64), intent(out) :: np, ninst_hit
    integer(int64), allocatable, intent(out) :: poff(:), px(:), py(:)
    integer(int64), allocatable :: cp(:), cv(:), op(:), ov(:)
    integer(int64) :: i, ip, iv
    if (D%leaf(k)%np == 0 .or. D%ninst == 0) then
       np = 0; ninst_hit = 0
       allocate(poff(1), px(1), py(1)); poff(1) = 1; return
    end if
    allocate(cp(D%ninst), cv(D%ninst), op(D%ninst + 1), ov(D%ninst + 1))
    !$omp parallel do schedule(dynamic, 1)
    do i = 1, D%ninst
       call inst_scan(D%leaf(k), wlo - D%oy(i), whi - D%oy(i), cp(i), cv(i), .false., 0_int64, 0_int64, &
                      0_int64, 0_int64)
    end do
    !$omp end parallel do
    op(1) = 0; ov(1) = 0
    do i = 1, D%ninst
       op(i + 1) = op(i) + cp(i); ov(i + 1) = ov(i) + cv(i)
    end do
    np = op(D%ninst + 1)
    ninst_hit = count(cp > 0)
    allocate(poff(np + 1), px(max(ov(D%ninst + 1), 1_int64)), py(max(ov(D%ninst + 1), 1_int64)))
    poff(np + 1) = ov(D%ninst + 1) + 1
    !$omp parallel do schedule(dynamic, 1) private(ip, iv)
    do i = 1, D%ninst
       if (cp(i) == 0) cycle
       call inst_scan(D%leaf(k), wlo - D%oy(i), whi - D%oy(i), ip, iv, .true., op(i), ov(i), D%ox(i), D%oy(i))
    end do
    !$omp end parallel do
  contains
    !> Count (fill=.false.) or emit the leaf polygons meeting rows qlo..qhi (leaf frame).
    subroutine inst_scan(L, qlo, qhi, cpo, cvo, fill, p0, v0, tx, ty)
      type(ReplLeaf), intent(in) :: L
      integer(int64), intent(in) :: qlo, qhi, p0, v0, tx, ty
      integer(int64), intent(out) :: cpo, cvo
      logical, intent(in) :: fill
      integer(int64) :: b1, b2, b, j, p, a, z, m, bf
      cpo = 0; cvo = 0
      if (qhi < L%ymin .or. qlo > L%ymax) return
      b1 = (max(qlo, L%ymin) - L%b0) / L%bh + 1; b2 = (min(qhi, L%ymax) - L%b0) / L%bh + 1
      do b = b1, b2
         do j = L%boff(b) + 1, L%boff(b + 1)
            p = L%bid(j)
            bf = (L%pymin(p) - L%b0) / L%bh + 1          ! first bucket of p: report p once
            if (b > b1 .and. bf /= b) cycle
            if (L%pymax(p) < qlo .or. L%pymin(p) > qhi) cycle
            a = L%poff(p); z = L%poff(p + 1) - 1
            if (fill) then
               poff(p0 + cpo + 1) = v0 + cvo + 1
               do m = a, z
                  px(v0 + cvo + 1 + m - a) = L%x(m) + tx
                  py(v0 + cvo + 1 + m - a) = L%y(m) + ty
               end do
            end if
            cpo = cpo + 1; cvo = cvo + (z - a + 1)
         end do
      end do
    end subroutine inst_scan
  end subroutine ReplExtract

  !> Order-independent digest of a trapezoid set cut at every seam row: sum and xor of trap_hash.
  subroutine TrapCutDigest(t, n, seam, hsum, hxor)
    type(Trapezoid), intent(in) :: t(:)
    integer(int64), intent(in) :: n, seam
    integer(int64), intent(out) :: hsum, hxor
    type(Trapezoid) :: c
    integer(int64) :: i, a, b, r, h
    integer :: st
    hsum = 0; hxor = 0
    !$omp parallel do private(a, b, r, c, st, h) reduction(+:hsum) reduction(ieor:hxor)
    do i = 1, n
       a = t(i)%y1
       do while (a < t(i)%y2)
          r = a - modulo(a, seam) + seam               ! next seam row above a
          b = min(r, int(t(i)%y2, int64))
          if (a == t(i)%y1 .and. b == t(i)%y2) then
             h = trap_hash(t(i))
          else
             call trap_clip_y(t(i), a, b, c, st)
             h = trap_hash(c)
          end if
          hsum = hsum + h; hxor = ieor(hxor, h)
          a = b
       end do
    end do
    !$omp end parallel do
  end subroutine TrapCutDigest

  !> Run the band program on rows lo..hi (multiples of the seam) for layers ka, kb.
  !> keep (optional): the per-op band results, keep(k) for op slot k (unswept ops: n = 0), for
  !> TRAPCENSUS -store.
  subroutine BandRunOne(D, ka, kb, band, lo, hi, R, keep)
    type(ReplDesign), intent(in) :: D
    integer, intent(in) :: ka, kb
    integer(int64), intent(in) :: band, lo, hi
    type(BandResult), intent(out) :: R
    type(TrapList), intent(inout), optional :: keep(K_BAND_NOPS)
    integer(int64) :: npA, npB, nia, nib, i
    integer(int64), allocatable :: poA(:), xA(:), yA(:), poB(:), xB(:), yB(:)
    type(TrapList) :: res(K_BAND_NOPS)
    type(TrapMergeStats) :: st
    integer :: k, status, nop
    integer(int32) :: ops(K_BAND_NOPS)
    integer :: slot(K_BAND_NOPS)
    logical :: isint
    real(real64) :: t0, t1
    t0 = omp_get_wtime()
    R%band = band; R%lo = lo; R%hi = hi
    do k = 1, K_BAND_NOPS
       R%a2(k) = i128_from_int64(0_int64)
    end do
    if (present(keep)) then
       do k = 1, K_BAND_NOPS
          keep(k)%n = 0
          if (allocated(keep(k)%t)) deallocate(keep(k)%t)
       end do
    end if
    call ReplExtract(D, ka, lo - 1, hi + 1, npA, poA, xA, yA, nia)
    call ReplExtract(D, kb, lo - 1, hi + 1, npB, poB, xB, yB, nib)
    R%ninst = max(nia, nib)
    if (npA + npB == 0) then
       R%secs = omp_get_wtime() - t0; return
    end if
    t1 = omp_get_wtime()
    st = TrapMergeStats()
    if (D%patterns) then                 ! AND, NOT, BNOTA swept; OR, XOR, A, B derived (areas only)
       nop = 3; ops(1:3) = [TOP_AND, TOP_NOT, TOP_BNOTA]; slot(1:3) = [2, 3, 5]
    else
       nop = K_BAND_NOPS; ops = BAND_OPS; slot = [(k, k = 1, K_BAND_NOPS)]
    end if
    call TrapBooleanBand(npA, poA, xA, yA, npB, poB, xB, yB, nop, ops, res, st, status, D%seam, lo, hi)
    deallocate(poA, xA, yA, poB, xB, yB)
    R%edges = st%edges; R%anomalies = st%anomalies
    if (band_profile()) write(*, '(a,i0,a,i0,a,8(f0.2,a))') 'BANDPROFILE band=', band, ' frags=', st%fragments, &
         ' extract=', t1 - t0, ' grid=', st%t_grid, ' cross=', st%t_cross, ' hot=', st%t_hot, ' hits=', &
         st%t_hits, ' frag=', st%t_frag, ' sweep=', st%t_sweep, ' stitch=', st%t_stitch, ''
    if (status /= 0) R%status = 1
    do i = 1, nop
       k = slot(i)
       R%n(k) = res(i)%n
       if (res(i)%n > 0) then
          call trap_area2(res(i)%t, res(i)%n, R%a2(k), isint)
          if (.not. isint) R%status = max(R%status, 3)
          if (D%memo) then
             call TrapCutDigestT(res(i)%t, res(i)%n, D%seam, D%mtx, D%mty, D%nmemo, R%hsum(k), R%hxor(k))
             R%n(k) = R%n(k) * D%nmemo
             R%a2(k) = i128_mul_i64(R%a2(k), D%nmemo)
          else
             call TrapCutDigest(res(i)%t, res(i)%n, D%seam, R%hsum(k), R%hxor(k))
          end if
       end if
       if (present(keep)) then
          keep(k)%n = res(i)%n
          if (allocated(res(i)%t)) call move_alloc(res(i)%t, keep(k)%t)
       end if
       if (allocated(res(i)%t)) deallocate(res(i)%t)
    end do
    if (D%memo) R%ninst = D%nmemo
    if (D%patterns) then
       ! OR, XOR, A and B are not swept in patterns mode: their areas are DEFINED by the identities
       ! below, so checking the identities here would compare each derived value with its own
       ! definition (it could never fail; the old code did exactly that). There is no independent
       ! value to check against without sweeping those ops (A' and B' are the jointly snapped
       ! operands, whose areas differ from the raw polygon areas), so patterns mode verifies only
       ! the anomaly count; run without patterns to check the identities.
       R%a2(1) = i128_add(R%a2(2), i128_add(R%a2(3), R%a2(5)))
       R%a2(4) = i128_add(R%a2(3), R%a2(5))
       R%a2(6) = i128_add(R%a2(2), R%a2(3))
       R%a2(7) = i128_add(R%a2(2), R%a2(5))
    else
       ! exact band-local identities (areas): OR = AND+NOT+BNOTA, XOR = NOT+BNOTA, A = AND+NOT,
       ! B = AND+BNOTA; all seven ops were swept independently
       if (i128_cmp(R%a2(1), i128_add(R%a2(2), i128_add(R%a2(3), R%a2(5)))) /= 0 .or. &
           i128_cmp(R%a2(4), i128_add(R%a2(3), R%a2(5))) /= 0 .or. &
           i128_cmp(R%a2(6), i128_add(R%a2(2), R%a2(3))) /= 0 .or. &
           i128_cmp(R%a2(7), i128_add(R%a2(2), R%a2(5))) /= 0) R%status = max(R%status, 2)
    end if
    if (R%anomalies /= 0) R%status = max(R%status, 2)
    R%secs = omp_get_wtime() - t0
  end subroutine BandRunOne

  !> TrapCutDigest of the set replicated to nt translations (tx(j), ty(j)); the seam cut is in the
  !> untranslated frame (instance-relative seams, the seams of memo mode).
  subroutine TrapCutDigestT(t, n, seam, tx, ty, nt, hsum, hxor)
    type(Trapezoid), intent(in) :: t(:)
    integer(int64), intent(in) :: n, seam, nt, tx(:), ty(:)
    integer(int64), intent(out) :: hsum, hxor
    type(Trapezoid), allocatable :: c(:)
    type(Trapezoid) :: z
    integer(int64), allocatable :: pc(:)
    integer(int64) :: i, a, b, r, h, j, m, p
    integer(int32), allocatable :: dx(:), dy(:)
    integer :: st
    hsum = 0; hxor = 0
    if (n <= 0) return
    ! 1. seam cuts (instance-relative seams: the cut is the same for every copy)
    allocate(pc(0:n))
    pc(0) = 0
    !$omp parallel do private(a)
    do i = 1, n
       a = t(i)%y1
       pc(i) = (int(t(i)%y2, int64) - 1 - (a - modulo(a, seam))) / seam + 1
    end do
    !$omp end parallel do
    do i = 1, n
       pc(i) = pc(i) + pc(i - 1)
    end do
    m = pc(n)
    allocate(c(m))
    !$omp parallel do schedule(dynamic, 4096) private(a, b, r, st, p)
    do i = 1, n
       a = t(i)%y1; p = pc(i - 1)
       do while (a < t(i)%y2)
          r = a - modulo(a, seam) + seam
          b = min(r, int(t(i)%y2, int64))
          p = p + 1
          if (a == t(i)%y1 .and. b == t(i)%y2) then
             c(p) = t(i)
          else
             call trap_clip_y(t(i), a, b, c(p), st)
          end if
          a = b
       end do
    end do
    !$omp end parallel do
    if (nt > 0) then
       if (maxval(abs(tx(1:nt))) > int(huge(1_int32), int64) .or. &
           maxval(abs(ty(1:nt))) > int(huge(1_int32), int64)) then
          error stop 'TrapCutDigestT: translation exceeds int32 range'
       end if
    end if
    allocate(dx(nt), dy(nt))
    dx = int(tx(1:nt), int32); dy = int(ty(1:nt), int32)
    ! 2. hash every translated copy (m * nt hashes: the GPU kernel of memo mode)
#ifdef MAGPARSER_OFFLOAD
    if (digest_gpu() .and. m > 0 .and. nt > 0) then
       block
         use, intrinsic :: iso_c_binding, only: c_loc, c_size_t
         call DevicePrepare(c_loc(c(1)), int(m, c_size_t) * int(storage_size(c(1)) / 8, c_size_t))
         call DevicePrepare(c_loc(dx(1)), int(nt, c_size_t) * 4_c_size_t)
         call DevicePrepare(c_loc(dy(1)), int(nt, c_size_t) * 4_c_size_t)
       end block
       !$omp target teams distribute parallel do collapse(2) private(z, h) &
       !$omp& map(to: c(1:m), dx(1:nt), dy(1:nt)) map(tofrom: hsum, hxor) &
       !$omp& reduction(+:hsum) reduction(ieor:hxor)
       do i = 1, m
          do j = 1, nt
             z = c(i)
             z%y1 = int(int(z%y1, int64) + int(dy(j), int64), int32)
             z%y2 = int(int(z%y2, int64) + int(dy(j), int64), int32)
             z%l%ax = int(int(z%l%ax, int64) + int(dx(j), int64), int32)
             z%r%ax = int(int(z%r%ax, int64) + int(dx(j), int64), int32)
             h = trap_hash(z)
             hsum = hsum + h; hxor = ieor(hxor, h)
          end do
       end do
       !$omp end target teams distribute parallel do
       return
    end if
#endif
    !$omp parallel do schedule(static) private(z, h, j) reduction(+:hsum) reduction(ieor:hxor)
    do i = 1, m
       do j = 1, nt
          z = c(i)
          z%y1 = int(int(z%y1, int64) + int(dy(j), int64), int32)
          z%y2 = int(int(z%y2, int64) + int(dy(j), int64), int32)
          z%l%ax = int(int(z%l%ax, int64) + int(dx(j), int64), int32)
          z%r%ax = int(int(z%r%ax, int64) + int(dx(j), int64), int32)
          h = trap_hash(z)
          hsum = hsum + h; hxor = ieor(hxor, h)
       end do
    end do
    !$omp end parallel do
  end subroutine TrapCutDigestT

  !> MAGPARSER_DIGEST_GPU=0 keeps the memo digest on the host (offload builds default to the GPU
  !> only when a device exists and OMP_TARGET_OFFLOAD is not DISABLED).
  logical function digest_gpu()
    character(len=32) :: v
    integer :: ln, ios
    digest_gpu = .false.
    if (omp_get_num_devices() <= 0) return
    call get_environment_variable('OMP_TARGET_OFFLOAD', v, ln, ios)
    if (ios == 0 .and. ln > 0) then
       if (trim(v) == 'DISABLED' .or. trim(v) == 'disabled') return
    end if
    digest_gpu = .true.
    call get_environment_variable('MAGPARSER_DIGEST_GPU', v, ln, ios)
    if (ios == 0 .and. ln > 0) digest_gpu = v(1:1) /= '0'
  end function digest_gpu

  !> Switch D to memo mode: the instances must be pairwise disjoint with a margin of `margin` dbu
  !> (rotated cell rectangles, separating-axis test), so no hot pixel of one instance can touch
  !> another and the array's snap rounding (with instance-relative seams) is the leaf's, translated.
  !> status: 0 ok, 1 instances not disjoint (memo refused).
  !>
  !> Only nearby pairs are tested: instance i is bucketed by its offset projected on the two edge
  !> directions of the rotated rectangle, (u, v) = (o . e1, o . e2), in cells of size
  !> cu = wu + max(margin, 0) + slack (wu = the rectangle's extent along e1; cv likewise). Two
  !> instances whose u (or v) cells differ by 2 or more have |du| > cu, so their projections on e1
  !> are more than margin + slack apart and the pair test below separates them; slack (16 dbu plus
  !> 1e-6 of the coordinate magnitude) dwarfs the rounding error of the floating-point projections,
  !> so the skipped pairs are exactly those the all-pairs loop would have passed. The result is the
  !> same as testing all pairs, in O(ninst log ninst) for any array of disjoint instances.
  subroutine ReplMemoize(D, margin, status)
    type(ReplDesign), intent(inout) :: D
    real(real64), intent(in) :: margin
    integer, intent(out) :: status
    real(real64) :: qx(4), qy(4), cs, sn, ax(2), ay(2), dd, wu, wv, cu, cv, big, slack, u, v
    integer(int64), allocatable :: iu(:), iv(:), idx(:)
    integer(int64) :: i, j, a, b, lo, hi, mid, n
    integer :: k
    logical :: bucketed
    real(real64), parameter :: PI = 3.14159265358979323846_real64
    status = 0
    cs = cos(D%angle * PI / 180); sn = sin(D%angle * PI / 180)
    qx = real([D%cext(1), D%cext(3), D%cext(3), D%cext(1)], real64)
    qy = real([D%cext(2), D%cext(2), D%cext(4), D%cext(4)], real64)
    if (D%mirror /= 0) qy = -qy
    do k = 1, 4
       dd = cs*qx(k) - sn*qy(k); qy(k) = sn*qx(k) + cs*qy(k); qx(k) = dd
    end do
    ax = [cs, -sn]; ay = [sn, cs]                       ! the two edge normals of the rotated rectangle
    n = D%ninst
    ! bucket sizes along e1 = (ax(1), ay(1)) and e2 = (ax(2), ay(2))
    wu = maxval(ax(1)*qx + ay(1)*qy) - minval(ax(1)*qx + ay(1)*qy)
    wv = maxval(ax(2)*qx + ay(2)*qy) - minval(ax(2)*qx + ay(2)*qy)
    big = maxval(abs(qx)) + maxval(abs(qy)) + abs(margin)
    if (n > 0) big = big + real(maxval(abs(D%ox(1:n))), real64) + real(maxval(abs(D%oy(1:n))), real64)
    slack = 16 + 1.0e-6_real64 * big
    cu = wu + max(margin, 0.0_real64) + slack; cv = wv + max(margin, 0.0_real64) + slack
    ! all pairs when small, or when the bucket arithmetic is not trustworthy (NaN/inf, huge ratios)
    bucketed = n >= 32 .and. ieee_is_finite(cu) .and. ieee_is_finite(cv) .and. ieee_is_finite(big)
    if (bucketed) bucketed = big / cu < 1.0e15_real64 .and. big / cv < 1.0e15_real64
    if (.not. bucketed) then
       do i = 1, n
          do j = i + 1, n
             if (inst_overlap(D, i, j, qx, qy, ax, ay, margin)) then
                status = 1; return
             end if
          end do
       end do
    else
       allocate(iu(n), iv(n), idx(n))
       do i = 1, n
          u = (ax(1)*real(D%ox(i), real64) + ay(1)*real(D%oy(i), real64)) / cu
          v = (ax(2)*real(D%ox(i), real64) + ay(2)*real(D%oy(i), real64)) / cv
          iu(i) = int(floor(u), int64); iv(i) = int(floor(v), int64); idx(i) = i
       end do
       call sort_cells(iu, iv, idx, n)                  ! by (iu, iv); idx = instance
       do a = 1, n
          ! same u cell: the following entries with iv <= iv(a) + 1
          b = a + 1
          do while (b <= n)
             if (iu(b) /= iu(a) .or. iv(b) > iv(a) + 1) exit
             if (inst_overlap(D, idx(a), idx(b), qx, qy, ax, ay, margin)) then
                status = 1; return
             end if
             b = b + 1
          end do
          ! next u cell: entries with iv(a) - 1 <= iv <= iv(a) + 1 (first one by binary search)
          lo = a + 1; hi = n + 1
          do while (lo < hi)
             mid = (lo + hi) / 2
             if (iu(mid) < iu(a) + 1 .or. (iu(mid) == iu(a) + 1 .and. iv(mid) < iv(a) - 1)) then
                lo = mid + 1
             else
                hi = mid
             end if
          end do
          b = lo
          do while (b <= n)
             if (iu(b) /= iu(a) + 1 .or. iv(b) > iv(a) + 1) exit
             if (inst_overlap(D, idx(a), idx(b), qx, qy, ax, ay, margin)) then
                status = 1; return
             end if
             b = b + 1
          end do
       end do
    end if
    D%memo = .true.; D%nmemo = D%ninst
    call move_alloc(D%ox, D%mtx); call move_alloc(D%oy, D%mty)
    allocate(D%ox(1), D%oy(1)); D%ox = 0; D%oy = 0; D%ninst = 1
    call ReplTotalRange(D, D%ymin, D%ymax)
  end subroutine ReplMemoize

  !> Instances i and j (rotated cell rectangles qx/qy at their offsets) are NOT separated with
  !> margin along either edge normal (separating-axis test; the pair test of ReplMemoize).
  logical function inst_overlap(D, i, j, qx, qy, ax, ay, margin) result(ov)
    type(ReplDesign), intent(in) :: D
    integer(int64), intent(in) :: i, j
    real(real64), intent(in) :: qx(4), qy(4), ax(2), ay(2), margin
    real(real64) :: p0, p1, q0, q1, dd
    integer :: k, m
    logical :: sep
    sep = .false.
    do m = 1, 2
       p0 = huge(p0); p1 = -huge(p1); q0 = huge(q0); q1 = -huge(q1)
       do k = 1, 4
          dd = ax(m)*(qx(k) + D%ox(i)) + ay(m)*(qy(k) + D%oy(i)); p0 = min(p0, dd); p1 = max(p1, dd)
          dd = ax(m)*(qx(k) + D%ox(j)) + ay(m)*(qy(k) + D%oy(j)); q0 = min(q0, dd); q1 = max(q1, dd)
       end do
       if (p1 + margin < q0 .or. q1 + margin < p0) sep = .true.
    end do
    ov = .not. sep
  end function inst_overlap

  !> Sort (iu, iv) lexicographically, idx carried along (bottom-up merge sort, iterative).
  subroutine sort_cells(iu, iv, idx, n)
    integer(int64), intent(inout) :: iu(:), iv(:), idx(:)
    integer(int64), intent(in) :: n
    integer(int64), allocatable :: u2(:), v2(:), i2(:)
    integer(int64) :: w, lo, mid, hi, a, b, r
    logical :: tb
    if (n < 2) return
    allocate(u2(n), v2(n), i2(n))
    w = 1
    do while (w < n)
       lo = 1
       do while (lo + w <= n)
          mid = lo + w - 1; hi = min(lo + 2 * w - 1, n)
          a = lo; b = mid + 1; r = lo
          do while (a <= mid .and. b <= hi)
             tb = iu(b) < iu(a) .or. (iu(b) == iu(a) .and. iv(b) < iv(a))
             if (tb) then
                u2(r) = iu(b); v2(r) = iv(b); i2(r) = idx(b); b = b + 1
             else
                u2(r) = iu(a); v2(r) = iv(a); i2(r) = idx(a); a = a + 1
             end if
             r = r + 1
          end do
          do while (a <= mid)
             u2(r) = iu(a); v2(r) = iv(a); i2(r) = idx(a); a = a + 1; r = r + 1
          end do
          do while (b <= hi)
             u2(r) = iu(b); v2(r) = iv(b); i2(r) = idx(b); b = b + 1; r = r + 1
          end do
          iu(lo:hi) = u2(lo:hi); iv(lo:hi) = v2(lo:hi); idx(lo:hi) = i2(lo:hi)
          lo = lo + 2 * w
       end do
       w = 2 * w
    end do
  end subroutine sort_cells

  !> The instance footprint: the cell bbox (mirrored, rotated as the leaf), relative to an
  !> instance offset; a convex quad.
  subroutine ReplFootprint(D, qx, qy)
    type(ReplDesign), intent(in) :: D
    real(real64), intent(out) :: qx(4), qy(4)
    real(real64) :: cs, sn, dd
    integer :: k
    real(real64), parameter :: PI = 3.14159265358979323846_real64
    cs = cos(D%angle * PI / 180); sn = sin(D%angle * PI / 180)
    qx = real([D%cext(1), D%cext(3), D%cext(3), D%cext(1)], real64)
    qy = real([D%cext(2), D%cext(2), D%cext(4), D%cext(4)], real64)
    if (D%mirror /= 0) qy = -qy
    do k = 1, 4
       dd = cs*qx(k) - sn*qy(k); qy(k) = sn*qx(k) + cs*qy(k); qx(k) = dd
    end do
  end subroutine ReplFootprint

  !> TRAPCENSUS -store: append the band results keep(k) of the selected ops to their streams
  !> Zs(k), the ops concurrently (each with its share of the threads; nested parallelism), since
  !> every op's encoder has serial phases. status = the first non-zero append status.
  subroutine ReplStoreAppend(Zs, keep, sel, blo, status)
    type(TrapDedupStream), intent(inout) :: Zs(K_BAND_NOPS)
    type(TrapList), intent(inout) :: keep(K_BAND_NOPS)
    logical, intent(in) :: sel(K_BAND_NOPS)
    integer(int64), intent(in) :: blo
    integer, intent(out) :: status
    integer :: idx(K_BAND_NOPS), nsel, j, k, st, nth, inner, lev, nout
    type(Trapezoid) :: dummy(1)
    nsel = 0
    do k = 1, K_BAND_NOPS
       if (sel(k)) then
          nsel = nsel + 1; idx(nsel) = k
       end if
    end do
    status = 0
    nth = omp_get_max_threads()
    lev = omp_get_max_active_levels()
#if defined(__NVCOMPILER)
    nout = 1                     ! nvomp 26.1 segfaults in nested __kmpc_fork_call: ops one after another
#else
    nout = min(nth, nsel)
    call omp_set_max_active_levels(max(2, lev))
#endif
    inner = max(1, nth / max(1, nout))
    !$omp parallel do num_threads(nout) if(nout > 1) schedule(dynamic, 1) private(k, st) reduction(max:status)
    do j = 1, nsel
       k = idx(j)
       call omp_set_num_threads(inner)
       if (keep(k)%n > 0) then
          call TrapDedupStreamAppend(Zs(k), keep(k)%t, keep(k)%n, blo, st)
       else
          call TrapDedupStreamAppend(Zs(k), dummy, 0_int64, blo, st)
       end if
       status = max(status, st)
       if (allocated(keep(k)%t)) deallocate(keep(k)%t)
    end do
    !$omp end parallel do
    call omp_set_max_active_levels(lev)
    call omp_set_num_threads(nth)
  end subroutine ReplStoreAppend

  logical function band_profile()
    character(len=8) :: v
    integer :: ln, ist
    call get_environment_variable('TRAPCENSUS_PROFILE', v, ln, ist)
    band_profile = ist == 0 .and. ln > 0 .and. v(1:1) /= '0'
  end function band_profile

  !> Tot += R (census reduction; order independent).
  subroutine BandResultAdd(Tot, R)
    type(BandResult), intent(inout) :: Tot
    type(BandResult), intent(in) :: R
    integer :: k
    Tot%edges = Tot%edges + R%edges; Tot%anomalies = Tot%anomalies + R%anomalies
    Tot%status = max(Tot%status, R%status); Tot%secs = Tot%secs + R%secs
    do k = 1, K_BAND_NOPS
       Tot%n(k) = Tot%n(k) + R%n(k)
       Tot%a2(k) = i128_add(Tot%a2(k), R%a2(k))
       Tot%hsum(k) = Tot%hsum(k) + R%hsum(k); Tot%hxor(k) = ieor(Tot%hxor(k), R%hxor(k))
    end do
  end subroutine BandResultAdd

  !> One JSON line (checkpoint / cluster record). a2 as (hi, lo) with value hi*2^62 + lo.
  function BandResultLine(R) result(s)
    type(BandResult), intent(in) :: R
    character(len=2048) :: s
    character(len=1600) :: v
    integer :: k
    write(s, '(a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a,f0.3,a)') '{"band":', R%band, ',"lo":', R%lo, ',"hi":', R%hi, &
         ',"edges":', R%edges, ',"anom":', R%anomalies, ',"ninst":', R%ninst, ',"status":', R%status, &
         ',"secs":', R%secs, ',"n":['
    v = ''
    do k = 1, K_BAND_NOPS
       write(v(len_trim(v) + 1:), '(i0,a)') R%n(k), trim(merge(',', ']', k < K_BAND_NOPS))
    end do
    s = trim(s)//trim(v)//',"a2hi":['
    v = ''
    do k = 1, K_BAND_NOPS
       write(v(len_trim(v) + 1:), '(i0,a)') R%a2(k)%hi, trim(merge(',', ']', k < K_BAND_NOPS))
    end do
    s = trim(s)//trim(v)//',"a2lo":['
    v = ''
    do k = 1, K_BAND_NOPS
       write(v(len_trim(v) + 1:), '(i0,a)') R%a2(k)%lo, trim(merge(',', ']', k < K_BAND_NOPS))
    end do
    s = trim(s)//trim(v)//',"hsum":['
    v = ''
    do k = 1, K_BAND_NOPS
       write(v(len_trim(v) + 1:), '(i0,a)') R%hsum(k), trim(merge(',', ']', k < K_BAND_NOPS))
    end do
    s = trim(s)//trim(v)//',"hxor":['
    v = ''
    do k = 1, K_BAND_NOPS
       write(v(len_trim(v) + 1:), '(i0,a)') R%hxor(k), trim(merge(',', ']', k < K_BAND_NOPS))
    end do
    s = trim(s)//trim(v)//'}'
  end function BandResultLine

  !> Read a BandResultLine back.
  subroutine BandResultParse(s, Rr, okk)
    character(len=*), intent(in) :: s
    type(BandResult), intent(out) :: Rr
    logical, intent(out) :: okk
    integer :: ist
    integer(int64) :: v(K_BAND_NOPS)
    okk = .false.
    if (index(s, '"band":') == 0) return
    Rr%band = scal(s, '"band":', ist); if (ist /= 0) return
    Rr%lo = scal(s, '"lo":', ist); if (ist /= 0) return
    Rr%hi = scal(s, '"hi":', ist); if (ist /= 0) return
    Rr%edges = scal(s, '"edges":', ist); if (ist /= 0) return
    Rr%anomalies = scal(s, '"anom":', ist); if (ist /= 0) return
    Rr%ninst = scal(s, '"ninst":', ist); if (ist /= 0) return
    Rr%status = int(scal(s, '"status":', ist)); if (ist /= 0) return
    call vec(s, '"n":[', v, ist); if (ist /= 0) return
    Rr%n = v
    call vec(s, '"a2hi":[', v, ist); if (ist /= 0) return
    Rr%a2(:)%hi = v
    call vec(s, '"a2lo":[', v, ist); if (ist /= 0) return
    Rr%a2(:)%lo = v
    call vec(s, '"hsum":[', v, ist); if (ist /= 0) return
    Rr%hsum = v
    call vec(s, '"hxor":[', v, ist); if (ist /= 0) return
    Rr%hxor = v
    okk = .true.
  end subroutine BandResultParse

  integer(int64) function scal(s, key, istat)
    character(len=*), intent(in) :: s
    character(len=*), intent(in) :: key
    integer, intent(out) :: istat
    integer :: p, q
    scal = 0; istat = 1
    p = index(s, key); if (p == 0) return
    p = p + len(key); q = p
    do while (q <= len_trim(s))
       if (index('-0123456789', s(q:q)) == 0) exit
       q = q + 1
    end do
    read(s(p:q - 1), *, iostat=istat) scal
  end function scal
  subroutine vec(s, key, out, istat)
    character(len=*), intent(in) :: s
    character(len=*), intent(in) :: key
    integer(int64), intent(out) :: out(:)
    integer, intent(out) :: istat
    integer :: p, q
    istat = 1; out = 0
    p = index(s, key); if (p == 0) return
    p = p + len(key); q = index(s(p:), ']') + p - 2
    read(s(p:q), *, iostat=istat) out
  end subroutine vec

end module ReplTrapModule
