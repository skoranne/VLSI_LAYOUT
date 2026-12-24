! File   : slab_pairs.f90
! Author : Sandeep Koranne (C) 2026. All rights reserved.
! Purpose: Output-sensitive search in one crowded cell of the snap rounding grid: the proper
!          crossings of its n edges, and the hot pixels each edge passes through. All pairs of a
!          crowded cell is quadratic. This is O((n + k) log**2 n) for k results, for any layout.
!
! Method (Balaban's slabs). Take the horizontal slab of rows a+1 .. b, bounded by the half rows
! a + 1/2 and b + 1/2, so no edge ends on a boundary.
!   1. The edges that span the slab are sorted by x on its lower boundary, and a chain D of edges
!      that keep this order on the upper boundary is taken out. Every other spanning edge crosses D.
!   2. D is ordered on every row of the slab. So the edges of D that another edge crosses (or that
!      pass through a pixel) are consecutive, and two binary searches find them.
!   3. The other edges go on to the two halves of the slab. An edge ends in at most two slabs of a
!      level, and an edge that spans but is not in D has a crossing to pay for it.
!   4. In a slab of one row y, what is left starts or ends on y. The edges above y are a set that
!      spans [y, y + 1/2], and their crossings are the inversions between the two orders. Below y
!      likewise.
! All comparisons are exact (doubled rows, i128).
!
! The edges must not overlap on a line (TrapMergeModule cuts such edges first).
module SlabPairsModule
  use, intrinsic :: iso_fortran_env, only: int32, int64, real64
  use WideIntModule
  use ExactPredicatesModule
  implicit none
#include "omp_requires.inc"
  private
  public :: I64Buf, buf_push, SlabCell, SlabInit, SlabCrossings, SlabHits, cross_point, edge_hits_pixel, sort_by_key

  integer(int64), parameter :: KB = 1073741824_int64        ! 2**30, key bias
  integer(int64), parameter :: K31 = 2147483648_int64       ! 2**31
  integer(int64), parameter :: K_SMALL = 24                 !< test all pairs up to this many edges
  real(real64), parameter :: K_FEPS = 1.0e-14_real64          !< relative error bound of a comparison

  type :: I64Buf
     integer(int64) :: n = 0
     integer(int64), allocatable :: v(:)
  end type I64Buf

  !> The edges of one cell. (x1,y1)-(x2,y2): y1 <= y2. [ta, tb]: the rows of the part near the cell.
  !> xl, xr: a horizontal edge near the cell.
  type :: SlabCell
     integer(int64) :: n = 0
     integer(int64) :: x0 = 0, x1 = 0, y0 = 0, y1 = 0            !< cell: owns the points with this floor
     integer(int64), allocatable :: id(:), ax(:), ay(:), bx(:), by(:), ta(:), tb(:), xl(:), xr(:)
  end type SlabCell

contains

  subroutine buf_push(b, v)
    type(I64Buf), intent(inout) :: b
    integer(int64), intent(in) :: v
    integer(int64), allocatable :: t(:)
    if (.not. allocated(b%v)) allocate(b%v(4096))
    if (b%n >= size(b%v, kind=int64)) then
       allocate(t(2*size(b%v, kind=int64)))
       t(1:b%n) = b%v(1:b%n)
       call move_alloc(t, b%v)
    end if
    b%n = b%n + 1
    b%v(b%n) = v
  end subroutine buf_push

  !> r = 0: the bounding boxes are apart; 1: no proper crossing; 2 / 3: a proper crossing (3: not a
  !> lattice point) with floor (fx, fy). key: its hot pixel (rounded half up), packed
  !> (y + KB)*K31 + (x + KB). row: its row rounded half down.
  !> Integer / i128 arithmetic only (exact on host and device).
  pure subroutine cross_point(ax1, ay1, ax2, ay2, bx1, by1, bx2, by2, r, fx, fy, row, key)
    !$omp declare target
    integer(int64), intent(in) :: ax1, ay1, ax2, ay2, bx1, by1, bx2, by2
    integer, intent(out) :: r
    integer(int64), intent(out) :: fx, fy, row, key
    type(i128) :: xn, yn
    integer(int64) :: den, rx, ry, hx, hy
    logical :: ok
    r = 0; key = 0; fx = 0; fy = 0; row = 0
    if (max(ax1, ax2) < min(bx1, bx2)) return
    if (min(ax1, ax2) > max(bx1, bx2)) return
    if (ay2 < by1 .or. ay1 > by2) return
    r = 1
    if (seg_intersect_kind(ax1, ay1, ax2, ay2, bx1, by1, bx2, by2) /= K_SEG_PROPER) return
    call seg_intersection_rational(ax1, ay1, ax2, ay2, bx1, by1, bx2, by2, xn, yn, den, ok)
    if (.not. ok) return
    call i128_divmod(xn, den, fx, rx)
    call i128_divmod(yn, den, fy, ry)
    r = 2
    if (rx /= 0 .or. ry /= 0) r = 3
    hx = fx; hy = fy; row = fy
    if (rx >= den - rx) hx = hx + 1
    if (ry >= den - ry) hy = hy + 1
    if (ry > den - ry) row = row + 1
    key = (hy + KB)*K31 + (hx + KB)
  end subroutine cross_point

  !> Does the edge (x1,y1)-(x2,y2) pass through the hot pixel (hx, hy), not counting its own ends?
  pure logical function edge_hits_pixel(x1, y1, x2, y2, hx, hy) result(hit)
    integer(int64), intent(in) :: x1, y1, x2, y2, hx, hy
    hit = .false.
    if (hx < min(x1, x2) - 1 .or. hx > max(x1, x2) + 1) return
    if (hy < y1 - 1 .or. hy > y2 + 1) return
    if (hx == x1 .and. hy == y1) return
    if (hx == x2 .and. hy == y2) return
    hit = pixel_hits_segment(hx, hy, x1, y1, x2, y2)
  end function edge_hits_pixel

  !> C = the edges reg(:) of the arrays, for the cell of side s at (x0, y0).
  subroutine SlabInit(C, x1, y1, x2, y2, reg, x0, y0, s)
    type(SlabCell), intent(out) :: C
    integer(int64), intent(in) :: x1(:), y1(:), x2(:), y2(:), x0, y0, s
    integer(int32), intent(in) :: reg(:)
    integer(int64) :: i, k, m, xlo, xhi
    real(real64) :: a, b, slope
    k = size(reg, kind=int64)
    C%x0 = x0; C%x1 = x0 + s - 1; C%y0 = y0; C%y1 = y0 + s - 1
    allocate(C%id(k), C%ax(k), C%ay(k), C%bx(k), C%by(k), C%ta(k), C%tb(k), C%xl(k), C%xr(k))
    xlo = x0 - 3; xhi = x0 + s + 3
    m = 0
    do k = 1, size(reg, kind=int64)
       i = reg(k); m = m + 1
       C%id(m) = i
       C%ax(m) = x1(i); C%ay(m) = y1(i); C%bx(m) = x2(i); C%by(m) = y2(i)
       C%ta(m) = y1(i); C%tb(m) = y2(i)
       C%xl(m) = max(min(x1(i), x2(i)), xlo); C%xr(m) = min(max(x1(i), x2(i)), xhi)
       if (x1(i) /= x2(i) .and. y1(i) /= y2(i)) then           ! rows where the edge is in xlo..xhi
          slope = real(y2(i) - y1(i), real64) / real(x2(i) - x1(i), real64)
          a = real(y1(i), real64) + real(xlo - x1(i), real64)*slope
          b = real(y1(i), real64) + real(xhi - x1(i), real64)*slope
          C%ta(m) = max(C%ta(m), floor(max(min(a, b), -4.0e9_real64), int64) - 1)
          C%tb(m) = min(C%tb(m), ceiling(min(max(a, b), 4.0e9_real64), int64) + 1)
       end if
       C%ta(m) = max(C%ta(m), min(y0 - 3, C%by(m))); C%tb(m) = min(C%tb(m), max(y0 + s + 3, C%ay(m)))
       if (C%ta(m) > C%tb(m)) m = m - 1
    end do
    C%n = m
  end subroutine SlabInit

  ! ---------------------------------------------------------------- crossings

  !> The proper crossings whose floor lies in the cell: keys to out, counts added.
  subroutine SlabCrossings(C, out, ncross, ninexact, ntest)
    type(SlabCell), intent(in) :: C
    type(I64Buf), intent(inout) :: out
    integer(int64), intent(inout) :: ncross, ninexact, ntest
    integer(int64), allocatable :: list(:)
    integer(int64) :: i
    allocate(list(C%n))
    do i = 1, C%n
       list(i) = i
    end do
    call cross_slab(C, list, C%n, C%y0 - 1, C%y1 + 1, out, ncross, ninexact, ntest)
  end subroutine SlabCrossings

  recursive subroutine cross_slab(C, list, n, a, b, out, ncross, ninexact, ntest)
    type(SlabCell), intent(in) :: C
    integer(int64), intent(in) :: list(:), n, a, b
    type(I64Buf), intent(inout) :: out
    integer(int64), intent(inout) :: ncross, ninexact, ntest
    integer(int64), allocatable :: chain(:), rest(:), sub(:)
    integer(int64) :: nd, nr, i, j, k, p, q, m, ylo, yhi
    if (n < 2) return
    if (n <= K_SMALL) then
       do p = 1, n - 1
          do q = p + 1, n
             call try(list(p), list(q))
          end do
       end do
       return
    end if
    call take_chain(C, list, n, a, b, chain, nd, rest, nr)
    do k = 1, nr                                            ! chain x rest
       i = rest(k)
       if (C%ay(i) == C%by(i)) then
          p = count_left(C, chain, nd, 2*C%xl(i), 2*C%ay(i), .false.)
          q = count_left(C, chain, nd, 2*C%xr(i), 2*C%ay(i), .true.)
       else
          ylo = max(2*C%ta(i), 2*a + 1); yhi = min(2*C%tb(i), 2*b + 1)
          if (ylo > yhi) cycle
          p = min(count_before(C, chain, nd, i, ylo, .false.), count_before(C, chain, nd, i, yhi, .false.))
          q = max(count_before(C, chain, nd, i, ylo, .true.), count_before(C, chain, nd, i, yhi, .true.))
       end if
       do j = p + 1, q
          call try(chain(j), i)
       end do
    end do
    deallocate(chain)
    if (b - a > 1) then
       m = split_row(C, rest, nr, a, b)
       allocate(sub(nr))
       call in_rows(C, rest, nr, a + 1, m, sub, p)
       call cross_slab(C, sub, p, a, m, out, ncross, ninexact, ntest)
       call in_rows(C, rest, nr, m + 1, b, sub, p)
       call cross_slab(C, sub, p, m, b, out, ncross, ninexact, ntest)
    else if (nd > 0) then                                   ! one row: next chain, until none spans it
       call cross_slab(C, rest, nr, a, b, out, ncross, ninexact, ntest)
    else
       call inversions(2*b, 2*b + 1)
       call inversions(2*b - 1, 2*b)
    end if
  contains
    subroutine try(i, j)
      integer(int64), intent(in) :: i, j
      integer(int64) :: fx, fy, row, key
      integer :: r
      call cross_point(C%ax(i), C%ay(i), C%bx(i), C%by(i), C%ax(j), C%ay(j), C%bx(j), C%by(j), r, fx, fy, row, key)
      if (r == 0) return
      ntest = ntest + 1
      if (r == 1) return
      if (row <= a .or. row > b) return                     ! in another slab
      if (fx < C%x0 .or. fx > C%x1 .or. fy < C%y0 .or. fy > C%y1) return
      ncross = ncross + 1
      if (r == 3) ninexact = ninexact + 1
      call buf_push(out, key)
    end subroutine try

    !> Crossings among the edges of rest that span the half row [ya, yb] (doubled) and end on the
    !> full row of the two: the pairs whose order differs.
    subroutine inversions(ya, yb)
      integer(int64), intent(in) :: ya, yb
      integer(int64), allocatable :: s(:)
      integer(int64) :: k, m, e, p, c0
      logical :: ends_meet
      allocate(s(nr))
      m = 0
      do k = 1, nr
         e = rest(k)
         if (C%ay(e) == C%by(e)) cycle
         if (2*C%ta(e) <= ya .and. 2*C%tb(e) >= yb) then
            m = m + 1; s(m) = e
         end if
      end do
      call sort_edges(C, s, m, ya, yb)
      ends_meet = mod(yb, 2_int64) == 0                     ! equal on yb: a common end, no crossing
      do k = 2, m                                           ! insertion into the order on yb
         e = s(k); p = k - 1
         do while (p >= 1)
            c0 = cmp_edges(C, s(p), e, yb)
            if (c0 < 0 .or. (c0 == 0 .and. ends_meet)) exit
            call try(s(p), e)
            s(p + 1) = s(p); p = p - 1
         end do
         s(p + 1) = e
      end do
    end subroutine inversions
  end subroutine cross_slab

  ! ---------------------------------------------------------------- hits

  !> The pairs (edge, hot pixel) of the cell as id*2**31 + pixel index. hot(:): pixel indices.
  subroutine SlabHits(C, hpx, hpy, hot, out)
    type(SlabCell), intent(in) :: C
    integer(int64), intent(in) :: hpx(:), hpy(:)
    integer(int32), intent(in) :: hot(:)
    type(I64Buf), intent(inout) :: out
    integer(int64), allocatable :: list(:), pix(:), key(:)
    integer(int64) :: i, m
    m = size(hot, kind=int64)
    allocate(list(C%n), pix(m), key(m))
    do i = 1, C%n
       list(i) = i
    end do
    do i = 1, m
       pix(i) = hot(i); key(i) = (hpy(pix(i)) + KB)*K31 + hpx(pix(i)) + KB
    end do
    call sort_by_key(key, pix, m)
    if (m > 0) call hits_slab(C, hpx, hpy, list, C%n, pix, hpy(pix(1)) - 1, hpy(pix(m)), out)
  end subroutine SlabHits

  !> pix(:): the pixels of rows a+1 .. b, by row, then x.
  recursive subroutine hits_slab(C, hpx, hpy, list, n, pix, a, b, out)
    type(SlabCell), intent(in) :: C
    integer(int64), intent(in) :: hpx(:), hpy(:), list(:), n, pix(:), a, b
    type(I64Buf), intent(inout) :: out
    integer(int64), allocatable :: chain(:), rest(:), sub(:)
    integer(int64) :: nd, nr, m, p, q, i, j, h, k, row, xa, xb
    m = size(pix, kind=int64)
    if (n < 1 .or. m < 1) return
    if (n <= K_SMALL .or. m <= 4) then
       do q = 1, m
          do p = 1, n
             call try(list(p), pix(q))
          end do
       end do
       return
    end if
    if (b - a == 1) then                                    ! one row: the pixels along each edge
       do p = 1, n
          i = list(p)
          call x_range(C, i, b, xa, xb)
          q = first_at_least(xa)
          do while (q <= m)
             if (hpx(pix(q)) > xb) exit
             call try(i, pix(q))
             q = q + 1
          end do
       end do
       return
    end if
    call take_chain(C, list, n, a, b, chain, nd, rest, nr)
    do k = 1, m                                             ! chain x pixels
       h = pix(k)
       p = min(count_left(C, chain, nd, 2*hpx(h) - 1, 2*hpy(h) - 1, .false.), &
               count_left(C, chain, nd, 2*hpx(h) - 1, 2*hpy(h) + 1, .false.))
       q = max(count_left(C, chain, nd, 2*hpx(h) + 1, 2*hpy(h) - 1, .true.), &
               count_left(C, chain, nd, 2*hpx(h) + 1, 2*hpy(h) + 1, .true.))
       do j = p + 1, q
          call try(chain(j), h)
       end do
    end do
    deallocate(chain)
    row = hpy(pix((m + 1)/2))                               ! rows a+1 .. row and row+1 .. b
    if (row == b) row = row - 1
    k = 0
    do while (k < m)
       if (hpy(pix(k + 1)) > row) exit
       k = k + 1
    end do
    allocate(sub(nr))
    call in_rows(C, rest, nr, a + 1, row, sub, p)
    call hits_slab(C, hpx, hpy, sub, p, pix(1:k), a, row, out)
    call in_rows(C, rest, nr, row + 1, b, sub, p)
    call hits_slab(C, hpx, hpy, sub, p, pix(k + 1:m), row, b, out)
  contains
    subroutine try(i, h)
      integer(int64), intent(in) :: i, h
      if (edge_hits_pixel(C%ax(i), C%ay(i), C%bx(i), C%by(i), hpx(h), hpy(h))) &
           call buf_push(out, C%id(i)*K31 + h)
    end subroutine try

    integer(int64) function first_at_least(x) result(lo)
      integer(int64), intent(in) :: x
      integer(int64) :: hi, mid
      lo = 1; hi = m + 1
      do while (lo < hi)
         mid = (lo + hi)/2
         if (hpx(pix(mid)) < x) then
            lo = mid + 1
         else
            hi = mid
         end if
      end do
    end function first_at_least
  end subroutine hits_slab

  ! ---------------------------------------------------------------- slabs

  !> chain(1:nd): spanning edges of the slab of rows a+1 .. b that have one order throughout, left
  !> to right. rest(1:nr): the other edges of list(1:n).
  subroutine take_chain(C, list, n, a, b, chain, nd, rest, nr)
    type(SlabCell), intent(in) :: C
    integer(int64), intent(in) :: list(:), n, a, b
    integer(int64), allocatable, intent(out) :: chain(:), rest(:)
    integer(int64), intent(out) :: nd, nr
    integer(int64) :: k, i, ns
    logical :: keep
    allocate(chain(n), rest(n))
    ns = 0; nr = 0
    do k = 1, n
       i = list(k)
       if (C%ta(i) <= a .and. C%tb(i) > b) then
          ns = ns + 1; chain(ns) = i
       else
          nr = nr + 1; rest(nr) = i
       end if
    end do
    call sort_edges(C, chain, ns, 2*a + 1, 2*b + 1)
    nd = 0
    do k = 1, ns
       keep = nd == 0
       if (.not. keep) keep = cmp_edges(C, chain(nd), chain(k), 2*b + 1) < 0
       if (keep) then
          nd = nd + 1; chain(nd) = chain(k)
       else
          nr = nr + 1; rest(nr) = chain(k)
       end if
    end do
  end subroutine take_chain

  !> The edges with a part in rows lo - 1/2 .. hi + 1/2.
  subroutine in_rows(C, list, n, lo, hi, sub, m)
    type(SlabCell), intent(in) :: C
    integer(int64), intent(in) :: list(:), n, lo, hi
    integer(int64), intent(inout) :: sub(:)
    integer(int64), intent(out) :: m
    integer(int64) :: k
    m = 0
    do k = 1, n
       if (C%ta(list(k)) <= hi .and. C%tb(list(k)) >= lo) then
          m = m + 1; sub(m) = list(k)
       end if
    end do
  end subroutine in_rows

  !> Last row of the lower half of rows a+1 .. b (b > a+1): the median end in the slab.
  integer(int64) function split_row(C, list, n, a, b) result(m)
    type(SlabCell), intent(in) :: C
    integer(int64), intent(in) :: list(:), n, a, b
    integer(int64), allocatable :: row(:), dum(:)
    integer(int64) :: k, c0
    allocate(row(2*n), dum(2*n))
    c0 = 0
    do k = 1, n
       if (C%ta(list(k)) > a) then
          c0 = c0 + 1; row(c0) = C%ta(list(k)) + 4*KB
       end if
       if (C%tb(list(k)) <= b) then
          c0 = c0 + 1; row(c0) = C%tb(list(k)) + 4*KB
       end if
    end do
    if (c0 == 0) then
       m = a + (b - a)/2
    else
       dum(1:c0) = 0
       call sort_by_key(row, dum, c0)
       m = min(max(row((c0 + 1)/2) - 4*KB, a + 1), b - 1)
    end if
  end function split_row

  !> x of edge i minus x of edge j on the doubled row y: sign.
  pure integer(int32) function cmp_edges(C, i, j, y) result(s)
    type(SlabCell), intent(in) :: C
    integer(int64), intent(in) :: i, j, y
    integer(int64) :: di, dj
    real(real64) :: ti, tj, d
    di = C%by(i) - C%ay(i); dj = C%by(j) - C%ay(j)
    ! in floating point first: every rounding is below 2**-52 of a term, there are fewer than 16
    if (di > 0 .and. dj > 0) then
       ti = real(y - 2*C%ay(i), real64)*real(C%bx(i) - C%ax(i), real64)/real(di, real64)
       tj = real(y - 2*C%ay(j), real64)*real(C%bx(j) - C%ax(j), real64)/real(dj, real64)
       d = real(2*(C%ax(i) - C%ax(j)), real64) + (ti - tj)
       if (abs(d) > K_FEPS*(abs(ti) + abs(tj) + abs(d) + 1.0_real64)) then
          s = merge(1, -1, d > 0.0_real64)
          return
       end if
    end if
    s = i128_cmp(i128_mul_i64(num(C, i, y), dj), i128_mul_i64(num(C, j, y), di))
  end function cmp_edges

  !> x of edge i on the doubled row y minus the doubled x: sign.
  pure integer(int32) function cmp_point(C, i, x, y) result(s)
    type(SlabCell), intent(in) :: C
    integer(int64), intent(in) :: i, x, y
    integer(int64) :: di
    real(real64) :: t, d
    di = C%by(i) - C%ay(i)
    if (di > 0) then
       t = real(y - 2*C%ay(i), real64)*real(C%bx(i) - C%ax(i), real64)/real(di, real64)
       d = real(2*C%ax(i) - x, real64) + t
       if (abs(d) > K_FEPS*(abs(t) + abs(d) + 1.0_real64)) then
          s = merge(1, -1, d > 0.0_real64)
          return
       end if
    end if
    s = i128_cmp(num(C, i, y), i128_mul64(x, di))
  end function cmp_point

  !> 2 x dy on the doubled row y.
  pure function num(C, i, y) result(v)
    type(SlabCell), intent(in) :: C
    integer(int64), intent(in) :: i, y
    type(i128) :: v
    v = i128_add(i128_mul64(2*C%ax(i), C%by(i) - C%ay(i)), i128_mul64(y - 2*C%ay(i), C%bx(i) - C%ax(i)))
  end function num

  !> How many edges of the chain are left of edge i (or on it, with `on`) on the doubled row y.
  pure integer(int64) function count_before(C, chain, n, i, y, on) result(lo)
    type(SlabCell), intent(in) :: C
    integer(int64), intent(in) :: chain(:), n, i, y
    logical, intent(in) :: on
    integer(int64) :: hi, mid
    integer(int32) :: s
    lo = 0; hi = n
    do while (lo < hi)
       mid = (lo + hi + 1)/2
       s = cmp_edges(C, chain(mid), i, y)
       if (s < 0 .or. (on .and. s == 0)) then
          lo = mid
       else
          hi = mid - 1
       end if
    end do
  end function count_before

  !> The same for the point (x, y), both doubled.
  pure integer(int64) function count_left(C, chain, n, x, y, on) result(lo)
    type(SlabCell), intent(in) :: C
    integer(int64), intent(in) :: chain(:), n, x, y
    logical, intent(in) :: on
    integer(int64) :: hi, mid
    integer(int32) :: s
    lo = 0; hi = n
    do while (lo < hi)
       mid = (lo + hi + 1)/2
       s = cmp_point(C, chain(mid), x, y)
       if (s < 0 .or. (on .and. s == 0)) then
          lo = mid
       else
          hi = mid - 1
       end if
    end do
  end function count_left

  !> Bounds of the pixels edge i can meet in pixel row y.
  subroutine x_range(C, i, y, xa, xb)
    type(SlabCell), intent(in) :: C
    integer(int64), intent(in) :: i, y
    integer(int64), intent(out) :: xa, xb
    real(real64) :: slope, u, v
    if (C%ay(i) == C%by(i)) then
       xa = C%xl(i) - 1; xb = C%xr(i) + 1
       return
    end if
    slope = real(C%bx(i) - C%ax(i), real64)/real(C%by(i) - C%ay(i), real64)
    u = real(C%ax(i), real64) + (max(real(C%ay(i), real64), y - 0.5_real64) - C%ay(i))*slope
    v = real(C%ax(i), real64) + (min(real(C%by(i), real64), y + 0.5_real64) - C%ay(i))*slope
    xa = floor(min(u, v), int64) - 1; xb = ceiling(max(u, v), int64) + 1
  end subroutine x_range

  !> Merge sort of the edges s(1:n) by x on the doubled row ya, ties by x on yb.
  subroutine sort_edges(C, s, n, ya, yb)
    type(SlabCell), intent(in) :: C
    integer(int64), intent(inout) :: s(:)
    integer(int64), intent(in) :: n, ya, yb
    integer(int64), allocatable :: t(:)
    integer(int64) :: width, lo, mid, hi, i, j, k
    integer(int32) :: c0
    logical :: right
    if (n < 2) return
    allocate(t(n))
    width = 1
    do while (width < n)
       do lo = 1, n, 2*width
          mid = min(lo + width - 1, n); hi = min(lo + 2*width - 1, n)
          i = lo; j = mid + 1
          do k = lo, hi
             if (i > mid) then
                right = .true.
             else if (j > hi) then
                right = .false.
             else
                c0 = cmp_edges(C, s(i), s(j), ya)
                if (c0 == 0) c0 = cmp_edges(C, s(i), s(j), yb)
                right = c0 > 0
             end if
             if (right) then
                t(k) = s(j); j = j + 1
             else
                t(k) = s(i); i = i + 1
             end if
          end do
       end do
       s(1:n) = t(1:n)
       width = 2*width
    end do
  end subroutine sort_edges

  !> Merge sort of idx(1:n) by key(1:n) (both reordered).
  subroutine sort_by_key(key, idx, n)
    integer(int64), intent(inout) :: key(:), idx(:)
    integer(int64), intent(in) :: n
    integer(int64), allocatable :: tk(:), ti(:)
    integer(int64) :: width, lo, mid, hi, i, j, k
    logical :: right
    if (n < 2) return
    allocate(tk(n), ti(n))
    width = 1
    do while (width < n)
       do lo = 1, n, 2*width
          mid = min(lo + width - 1, n); hi = min(lo + 2*width - 1, n)
          i = lo; j = mid + 1
          do k = lo, hi
             if (i > mid) then
                right = .true.
             else if (j > hi) then
                right = .false.
             else
                right = key(i) > key(j)
             end if
             if (right) then
                tk(k) = key(j); ti(k) = idx(j); j = j + 1
             else
                tk(k) = key(i); ti(k) = idx(i); i = i + 1
             end if
          end do
       end do
       key(1:n) = tk(1:n); idx(1:n) = ti(1:n)
       width = 2*width
    end do
  end subroutine sort_by_key
end module SlabPairsModule
