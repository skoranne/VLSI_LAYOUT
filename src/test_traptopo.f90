! File   : test_traptopo.f90
! Author : Sandeep Koranne (C) 2026. All rights reserved.
! Purpose: Unit test for TrapTopoModule (polygon-level topological selects on any-angle layers).
!          The per-piece coverage test TrapTopoPieceCover (slab sweep) is compared against a copy
!          of the original O(nc**2..nc**3) implementation (ref_piece_cover below, kept verbatim):
!          1. random small layers A, B on a 0..40 grid (rectangles, triangles, quads, slanted
!             parallelograms; identical, nested, edge-sharing and corner-touching shapes, so
!             degeneracies are frequent), canonical trapezoids from TrapMergePolygons:
!             - every piece of A against B and of B against A, candidates all / shuffled / random
!               subsets: (outside, boundary) must be identical;
!             - TrapTopoSelect for every op code, once with the new coverage and once with the
!               reference (trap_topo_cover_hook): identical selections.
!          2. timing: one piece covered by many candidates (grid of squares; split strips), old vs new.
!          Exit status 1 on any mismatch; prints "test_traptopo: PASS".
module test_traptopo_ref
  use, intrinsic :: iso_fortran_env, only: int32, int64
  use TrapezoidModule
  implicit none
  private
  public :: ref_piece_cover

contains

  !> The original piece_cover of trap_topo.f90 (before the slab sweep), GQ%x1/x2 passed as qx1/qx2.
  subroutine ref_piece_cover(p, px1, px2, tQ, qx1, qx2, cand, nc, outside, boundary)
    type(Trapezoid), intent(in) :: p, tQ(:)
    integer(int64), intent(in) :: px1, px2, nc, cand(:), qx1(:), qx2(:)
    logical, intent(out) :: outside, boundary
    integer(int64), allocatable :: rows(:)
    type(Trapezoid), allocatable :: cl(:)
    type(Trapezoid) :: pc, g, tmp
    type(TrapSide) :: prev
    integer(int64) :: nr, j, s, r0, r1, m, ylo, yhi, xlo, xhi, k, q
    integer :: status
    logical :: in_p
    outside = .false.; boundary = .false.
    ylo = int(p%y1, int64) - 1; yhi = int(p%y2, int64) + 1
    xlo = px1 - 2; xhi = px2 + 2
    allocate(rows(2 * nc + 4), cl(max(nc, 1_int64)))
    nr = 0
    rows(1) = ylo; rows(2) = p%y1; rows(3) = p%y2; rows(4) = yhi; nr = 4
    do j = 1, nc
       q = cand(j)
       xlo = min(xlo, qx1(q) - 2); xhi = max(xhi, qx2(q) + 2)
       if (tQ(q)%y1 > ylo .and. tQ(q)%y1 < yhi) then
          nr = nr + 1; rows(nr) = tQ(q)%y1
       end if
       if (tQ(q)%y2 > ylo .and. tQ(q)%y2 < yhi) then
          nr = nr + 1; rows(nr) = tQ(q)%y2
       end if
    end do
    call isort(rows, nr)
    m = 0
    do j = 1, nr
       if (m > 0) then
          if (rows(m) == rows(j)) cycle
       end if
       m = m + 1; rows(m) = rows(j)
    end do
    nr = m
    do s = 1, nr - 1
       r0 = rows(s); r1 = rows(s + 1)
       in_p = r0 >= p%y1 .and. r1 <= p%y2
       m = 0
       do j = 1, nc
          q = cand(j)
          if (tQ(q)%y1 >= r1 .or. tQ(q)%y2 <= r0) cycle
          call trap_clip_y(tQ(q), r0, r1, tmp, status)
          if (status /= K_TRAP_OK) cycle
          m = m + 1; cl(m) = tmp
          k = m
          do while (k > 1)
             if (.not. left_before(cl(k), cl(k - 1), r0, r1)) exit
             tmp = cl(k); cl(k) = cl(k - 1); cl(k - 1) = tmp
             k = k - 1
          end do
       end do
       if (in_p) then
          call trap_clip_y(p, r0, r1, pc, status)
       end if
       prev = side_vertical(int(xlo, int32))
       do j = 1, m + 1
          g%y1 = int(r0, int32); g%y2 = int(r1, int32)
          g%l = prev
          if (j <= m) then
             g%r = cl(j)%l
          else
             g%r = side_vertical(int(xhi, int32))
          end if
          if (j <= m) prev = cl(j)%r
          if (side_equal(g%l, g%r)) cycle
          if (in_p) then
             if (trap_overlap_positive(pc, g)) then
                outside = .true.; return
             end if
          end if
          if (.not. boundary) then
             if (trap_contact(p, g) == 2) boundary = .true.
          end if
       end do
    end do
  end subroutine ref_piece_cover

  pure logical function left_before(a, b, r0, r1) result(lt)
    type(Trapezoid), intent(in) :: a, b
    integer(int64), intent(in) :: r0, r1
    integer :: c
    c = side_x_cmp(a%l, int(a%y1, int64), b%l, int(b%y1, int64), r0)
    if (c == 0) c = side_x_cmp(a%l, int(a%y1, int64), b%l, int(b%y1, int64), r1)
    lt = c < 0
  end function left_before

  subroutine isort(v, n)
    integer(int64), intent(inout) :: v(:)
    integer(int64), intent(in) :: n
    integer(int64) :: i, j, x
    do i = 2, n
       x = v(i); j = i - 1
       do while (j >= 1)
          if (v(j) <= x) exit
          v(j + 1) = v(j); j = j - 1
       end do
       v(j + 1) = x
    end do
  end subroutine isort

end module test_traptopo_ref

program test_traptopo
  use, intrinsic :: iso_fortran_env, only: int32, int64, real64
  use omp_lib
  use TrapezoidModule
  use TrapMergeModule
  use TrapTopoModule
  use test_traptopo_ref
  implicit none

  integer(int64), parameter :: OPS(24) = [101_int64, 102_int64, 103_int64, 104_int64, 105_int64, 106_int64, &
       107_int64, 108_int64, 109_int64, 110_int64, 119_int64, 120_int64, 121_int64, 122_int64, 123_int64, &
       124_int64, 125_int64, 126_int64, 127_int64, 128_int64, 129_int64, 130_int64, 131_int64, 132_int64]
  integer(int64) :: rng = 88172645463325252_int64
  integer :: nfail, ncase, nskip, icase
  integer(int64) :: npiece_checks, nsel_checks, nsel_nonempty
  integer(int64) :: cnt_out, cnt_bnd

  nfail = 0; nskip = 0; npiece_checks = 0; nsel_checks = 0; nsel_nonempty = 0
  cnt_out = 0; cnt_bnd = 0
  ncase = 1000
  ! 1000 tiny layers: every one opens many parallel regions, and with a thread on each of 48 busy
  ! processors the test did not end in minutes.  Eight threads find the same races.
  call omp_set_num_threads(min(8, omp_get_max_threads()))
  do icase = 1, ncase
     call random_case(icase)
  end do
  write(*, '(a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a,i0)') 'random cases=', ncase, ' skipped=', nskip, &
       ' piece checks=', npiece_checks, ' (outside=', cnt_out, ' boundary=', cnt_bnd, &
       ') select checks=', nsel_checks, ' nonempty=', nsel_nonempty
  call timing_grid(50_int64)
  call timing_strips(700_int64)
  if (nfail == 0) then
     write(*, '(a)') 'test_traptopo: PASS'
  else
     write(*, '(a,i0)') 'test_traptopo: FAIL nfail=', nfail
     error stop 1
  end if

contains

  integer(int64) function rnd(n)
    integer(int64), intent(in) :: n
    rng = ieor(rng, shiftl(rng, 13)); rng = ieor(rng, shiftr(rng, 7)); rng = ieor(rng, shiftl(rng, 17))
    rnd = modulo(rng, n)
  end function rnd

  !> Append polygon (xs, ys) to the polygon list.
  subroutine add_poly(np, poff, px, py, xs, ys)
    integer(int64), intent(inout) :: np
    integer(int64), allocatable, intent(inout) :: poff(:), px(:), py(:)
    integer(int64), intent(in) :: xs(:), ys(:)
    integer(int64), allocatable :: t(:)
    integer(int64) :: nv, k
    nv = poff(np + 1) - 1; k = size(xs, kind=int64)
    if (nv + k > size(px, kind=int64)) then
       allocate(t(2 * (nv + k))); t(1:nv) = px(1:nv); call move_alloc(t, px)
       allocate(t(2 * (nv + k))); t(1:nv) = py(1:nv); call move_alloc(t, py)
    end if
    if (np + 2 > size(poff, kind=int64)) then
       allocate(t(2 * (np + 2))); t(1:np + 1) = poff(1:np + 1); call move_alloc(t, poff)
    end if
    px(nv + 1:nv + k) = xs; py(nv + 1:nv + k) = ys
    np = np + 1; poff(np + 1) = nv + k + 1
  end subroutine add_poly

  !> One random shape on the 0..G grid.
  subroutine rand_shape(G, xs, ys)
    integer(int64), intent(in) :: G
    integer(int64), allocatable, intent(out) :: xs(:), ys(:)
    integer(int64) :: x1, y1, w, h, s, kind_, a(3), b(3), cr
    real(real64) :: ang(4), cx, cy
    integer(int64) :: qx(4), qy(4), i, j, t
    kind_ = rnd(4_int64)
    select case (kind_)
    case (0)                                       ! rectangle
       x1 = rnd(G - 1); y1 = rnd(G - 1); w = 1 + rnd(min(15_int64, G - x1)); h = 1 + rnd(min(15_int64, G - y1))
       xs = [x1, x1 + w, x1 + w, x1]; ys = [y1, y1, y1 + h, y1 + h]
    case (1)                                       ! triangle
       do
          do i = 1, 3
             a(i) = rnd(G + 1); b(i) = rnd(G + 1)
          end do
          cr = (a(2) - a(1)) * (b(3) - b(1)) - (b(2) - b(1)) * (a(3) - a(1))
          if (cr /= 0) exit
       end do
       xs = a; ys = b
    case (2)                                       ! quad, points sorted by angle
       do
          do i = 1, 4
             qx(i) = rnd(G + 1); qy(i) = rnd(G + 1)
          end do
          cx = sum(real(qx, real64)) / 4; cy = sum(real(qy, real64)) / 4
          do i = 1, 4
             ang(i) = atan2(real(qy(i), real64) - cy, real(qx(i), real64) - cx)
          end do
          do i = 2, 4                              ! insertion sort by angle
             j = i
             do while (j > 1)
                if (ang(j - 1) <= ang(j)) exit
                cx = ang(j); ang(j) = ang(j - 1); ang(j - 1) = cx
                t = qx(j); qx(j) = qx(j - 1); qx(j - 1) = t
                t = qy(j); qy(j) = qy(j - 1); qy(j - 1) = t
                j = j - 1
             end do
          end do
          if (all(ang(2:4) > ang(1:3)) .and. shoelace(qx, qy) > 0) exit
       end do
       xs = qx; ys = qy
    case default                                   ! slanted parallelogram
       x1 = rnd(G / 2); y1 = rnd(G - 2); w = 1 + rnd(12_int64); h = 1 + rnd(min(12_int64, G - y1))
       s = rnd(9_int64) - 4
       if (x1 + s < 0) s = -x1
       xs = [x1, x1 + w, x1 + w + s, x1 + s]; ys = [y1, y1, y1 + h, y1 + h]
    end select
  end subroutine rand_shape

  integer(int64) function shoelace(x, y) result(a2)
    integer(int64), intent(in) :: x(:), y(:)
    integer :: i, n
    n = size(x); a2 = 0
    do i = 1, n
       a2 = a2 + x(i) * y(modulo(i, n) + 1) - x(modulo(i, n) + 1) * y(i)
    end do
  end function shoelace

  subroutine merge_layer(np, poff, px, py, t, n, ok)
    integer(int64), intent(in) :: np
    integer(int64), intent(in) :: poff(:), px(:), py(:)
    type(Trapezoid), allocatable, intent(out) :: t(:)
    integer(int64), intent(out) :: n
    logical, intent(out) :: ok
    type(TrapMergeStats) :: st
    integer :: status
    st = TrapMergeStats()
    call TrapMergePolygons(np, poff, px, py, t, n, st, status)
    ok = status == 0 .and. st%anomalies == 0
  end subroutine merge_layer

  subroutine random_case(icase)
    integer, intent(in) :: icase
    integer(int64), allocatable :: poA(:), xA(:), yA(:), poB(:), xB(:), yB(:), xs(:), ys(:)
    integer(int64) :: npA, npB, k, nk, G, rel, i, dx, dy, w
    type(Trapezoid), allocatable :: tA(:), tB(:)
    integer(int64) :: nA, nB
    logical :: okA, okB
    G = merge(12_int64, 40_int64, mod(icase, 3) == 0)          ! small grids: more coincidences
    allocate(poA(8), xA(32), yA(32), poB(8), xB(32), yB(32))
    poA(1) = 1; poB(1) = 1; npA = 0; npB = 0
    nk = 1 + rnd(5_int64)
    do k = 1, nk
       call rand_shape(G, xs, ys)
       call add_poly(npA, poA, xA, yA, xs, ys)
       rel = rnd(7_int64)
       select case (rel)
       case (0)                                                 ! identical shape in B
          call add_poly(npB, poB, xB, yB, xs, ys)
       case (1)                                                 ! translated copy (shared/touching edges)
          dx = rnd(5_int64) - 2; dy = rnd(5_int64) - 2
          call add_poly(npB, poB, xB, yB, xs + dx, ys + dy)
       case (2)                                                 ! nested rectangle / enclosing rectangle
          i = rnd(2_int64)
          w = 1 + rnd(3_int64)
          if (i == 0) then
             call add_poly(npB, poB, xB, yB, [minval(xs) - w, maxval(xs) + w, maxval(xs) + w, minval(xs) - w], &
                  [minval(ys) - w, minval(ys) - w, maxval(ys) + w, maxval(ys) + w])
          else if (maxval(xs) - minval(xs) > 2 .and. maxval(ys) - minval(ys) > 2) then
             call add_poly(npB, poB, xB, yB, [minval(xs) + 1, maxval(xs) - 1, maxval(xs) - 1, minval(xs) + 1], &
                  [minval(ys) + 1, minval(ys) + 1, maxval(ys) - 1, maxval(ys) - 1])
          end if
       case (3)                                                 ! corner touch at bbox top-right
          call add_poly(npB, poB, xB, yB, [maxval(xs), maxval(xs) + 3, maxval(xs) + 3, maxval(xs)], &
               [maxval(ys), maxval(ys), maxval(ys) + 2, maxval(ys) + 2])
       case (4)                                                 ! edge-sharing box right of the bbox
          call add_poly(npB, poB, xB, yB, [maxval(xs), maxval(xs) + 4, maxval(xs) + 4, maxval(xs)], &
               [minval(ys), minval(ys), maxval(ys), maxval(ys)])
       case default                                             ! independent random shape
          call rand_shape(G, xs, ys)
          call add_poly(npB, poB, xB, yB, xs, ys)
       end select
    end do
    if (rnd(3_int64) == 0) then                                 ! an extra independent shape in B
       call rand_shape(G, xs, ys)
       call add_poly(npB, poB, xB, yB, xs, ys)
    end if
    call merge_layer(npA, poA, xA, yA, tA, nA, okA)
    if (npB > 0) then
       call merge_layer(npB, poB, xB, yB, tB, nB, okB)
    else
       nB = 0; allocate(tB(1)); okB = .true.
    end if
    if (.not. (okA .and. okB) .or. nA == 0) then
       nskip = nskip + 1; return
    end if
    call check_pieces(tA, nA, tB, nB, icase)
    call check_pieces(tB, nB, tA, nA, icase)
    call check_selects(tA, nA, tB, nB, icase)
  end subroutine random_case

  !> Every piece of P against Q: candidates all (in order, shuffled) and a random subset.
  subroutine check_pieces(tP, nP, tQ, nQ, icase)
    type(Trapezoid), intent(in) :: tP(:), tQ(:)
    integer(int64), intent(in) :: nP, nQ
    integer, intent(in) :: icase
    integer(int64), allocatable :: qx1(:), qx2(:), cand(:)
    integer(int64) :: i, j, k, t, nc, px1, px2, y1, y2
    logical :: o1, b1, o2, b2
    integer :: v
    if (nP == 0) return
    allocate(qx1(max(nQ, 1_int64)), qx2(max(nQ, 1_int64)), cand(max(nQ, 1_int64)))
    do j = 1, nQ
       call trap_mbr(tQ(j), qx1(j), y1, qx2(j), y2)
    end do
    do i = 1, nP
       call trap_mbr(tP(i), px1, y1, px2, y2)
       do v = 1, 3
          nc = 0
          do j = 1, nQ
             if (v == 3 .and. rnd(3_int64) == 0) cycle
             nc = nc + 1; cand(nc) = j
          end do
          if (v >= 2) then
             do j = nc, 2, -1
                k = 1 + rnd(j); t = cand(j); cand(j) = cand(k); cand(k) = t
             end do
          end if
          call ref_piece_cover(tP(i), px1, px2, tQ, qx1, qx2, cand, nc, o1, b1)
          call TrapTopoPieceCover(tP(i), px1, px2, tQ, qx1, qx2, cand, nc, o2, b2)
          npiece_checks = npiece_checks + 1
          if (o1) cnt_out = cnt_out + 1
          if (b1 .and. .not. o1) cnt_bnd = cnt_bnd + 1
          if ((o1 .neqv. o2) .or. (b1 .neqv. b2)) then
             nfail = nfail + 1
             if (nfail <= 10) write(*, '(a,i0,a,i0,a,i0,a,4l2)') 'FAIL piece case=', icase, ' piece=', i, &
                  ' variant=', v, ' ref/new outside,boundary:', o1, b1, o2, b2
          end if
       end do
    end do
  end subroutine check_pieces

  !> TrapTopoSelect for every op with the new coverage and with the reference coverage.
  subroutine check_selects(tA, nA, tB, nB, icase)
    type(Trapezoid), intent(in) :: tA(:), tB(:)
    integer(int64), intent(in) :: nA, nB
    integer, intent(in) :: icase
    type(Trapezoid), allocatable :: s1(:), s2(:)
    integer(int64) :: n1, n2, i
    type(TrapTopoStats) :: st
    integer :: k
    logical :: same
    do k = 1, size(OPS)
       trap_topo_cover_hook => null()
       call TrapTopoSelect(tA, nA, tB, nB, OPS(k), s1, n1, st)
       trap_topo_cover_hook => ref_piece_cover
       call TrapTopoSelect(tA, nA, tB, nB, OPS(k), s2, n2, st)
       trap_topo_cover_hook => null()
       nsel_checks = nsel_checks + 1
       if (n1 > 0) nsel_nonempty = nsel_nonempty + 1
       same = n1 == n2
       if (same) then
          do i = 1, n1
             if (.not. trap_equal(s1(i), s2(i))) same = .false.
          end do
       end if
       if (.not. same) then
          nfail = nfail + 1
          if (nfail <= 10) write(*, '(a,i0,a,i0,a,i0,a,i0)') 'FAIL select case=', icase, ' op=', OPS(k), &
               ' n new=', n1, ' n ref=', n2
       end if
    end do
  end subroutine check_selects

  !> Time old vs new on one piece p and candidates tQ (all, shuffled); results must agree.
  subroutine time_one(name, p, tQ, nQ)
    character(len=*), intent(in) :: name
    type(Trapezoid), intent(in) :: p, tQ(:)
    integer(int64), intent(in) :: nQ
    integer(int64), allocatable :: qx1(:), qx2(:), cand(:)
    integer(int64) :: j, k, t, px1, px2, y1, y2
    logical :: o1, b1, o2, b2
    real(real64) :: t0, told, tnew
    allocate(qx1(nQ), qx2(nQ), cand(nQ))
    do j = 1, nQ
       call trap_mbr(tQ(j), qx1(j), y1, qx2(j), y2)
       cand(j) = j
    end do
    do j = nQ, 2, -1
       k = 1 + rnd(j); t = cand(j); cand(j) = cand(k); cand(k) = t
    end do
    call trap_mbr(p, px1, y1, px2, y2)
    t0 = omp_get_wtime()
    call ref_piece_cover(p, px1, px2, tQ, qx1, qx2, cand, nQ, o1, b1)
    told = omp_get_wtime() - t0
    t0 = omp_get_wtime()
    call TrapTopoPieceCover(p, px1, px2, tQ, qx1, qx2, cand, nQ, o2, b2)
    tnew = omp_get_wtime() - t0
    write(*, '(a,a,a,i0,a,f0.4,a,f0.4,a,2l2)') 'timing ', name, ' nc=', nQ, ' old=', told, 's new=', tnew, &
         's outside,boundary=', o2, b2
    if ((o1 .neqv. o2) .or. (b1 .neqv. b2)) then
       nfail = nfail + 1
       write(*, '(a,a)') 'FAIL timing result mismatch ', name
    end if
  end subroutine time_one

  !> p = [0, 4k]^2 covered exactly by k x k squares of side 4 (no gap: the whole sweep runs).
  subroutine timing_grid(k)
    integer(int64), intent(in) :: k
    type(Trapezoid), allocatable :: tQ(:)
    type(Trapezoid) :: p
    integer(int64) :: i, j, n
    allocate(tQ(k * k))
    n = 0
    do j = 0, k - 1
       do i = 0, k - 1
          n = n + 1
          tQ(n) = trap_from_box_coords(int(4 * i, int32), int(4 * j, int32), int(4 * i + 4, int32), &
               int(4 * j + 4, int32))
       end do
    end do
    p = trap_from_box_coords(0_int32, 0_int32, int(4 * k, int32), int(4 * k, int32))
    call time_one('grid', p, tQ, n)
  end subroutine timing_grid

  !> p = [0, 2n] x [0, H] covered by n columns of width 2, column i split at a distinct row c(i):
  !> n slabs with n pieces each (no gap).
  subroutine timing_strips(n)
    integer(int64), intent(in) :: n
    type(Trapezoid), allocatable :: tQ(:)
    type(Trapezoid) :: p
    integer(int64), allocatable :: c(:)
    integer(int64) :: i, k, t, H
    H = n + 1
    allocate(c(n), tQ(2 * n))
    do i = 1, n
       c(i) = i
    end do
    do i = n, 2, -1
       k = 1 + rnd(i); t = c(i); c(i) = c(k); c(k) = t
    end do
    do i = 0, n - 1
       tQ(2 * i + 1) = trap_from_box_coords(int(2 * i, int32), 0_int32, int(2 * i + 2, int32), int(c(i + 1), int32))
       tQ(2 * i + 2) = trap_from_box_coords(int(2 * i, int32), int(c(i + 1), int32), int(2 * i + 2, int32), &
            int(H, int32))
    end do
    p = trap_from_box_coords(0_int32, 0_int32, int(2 * n, int32), int(H, int32))
    call time_one('strips', p, tQ, 2 * n)
  end subroutine timing_strips

end program test_traptopo
