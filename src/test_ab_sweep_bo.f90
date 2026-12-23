! test_ab_sweep_bo.f90 - A/B: Boost-GTL incidence-mark scanline (MAGPARSER style)
! vs Bentley-Ottmann rectangular active-edge sweep (Cairo style).
! Rectangular union/fracture: same input rectangles -> non-overlapping boxes.
! Metrics: wall time, output count, area correctness, peak tracked memory.
program test_ab_sweep_bo
  use, intrinsic :: iso_fortran_env, only: int32, int64, real64
  implicit none

  integer(int64), parameter :: COORD_MAX = 1000000_int64
  type :: Box
     integer(int64) :: x1, y1, x2, y2
  end type Box

  type :: Event   ! incidence mark event (Boost GTL / MAGPARSER style)
     integer(int64) :: x, y
     integer(int32) :: delta   ! +1 or -1
  end type Event

  type :: Rect    ! rectangle for BO sweep (Cairo style)
     integer(int64) :: x1, x2, y1, y2
     integer(int32) :: ldir, rdir  ! +1 / -1
  end type Rect

  type :: Edge    ! active edge for BO sweep
     integer(int64) :: x, top
     integer(int32) :: dir
     integer(int32) :: prev, nxt   ! indices, 0 = null
     integer(int64) :: rx          ! paired right edge x (for open trap), -HUGE if none
     integer(int64) :: rtop
     logical :: has_right
  end type Edge

  integer :: nargs
  character(len=64) :: arg
  integer(int64) :: nrect, niter, seed
  integer :: k

  nrect = 20000_int64
  niter = 5_int64
  seed  = 12345_int64
  nargs = command_argument_count()
  if (nargs >= 1) then; call get_command_argument(1,arg); read(arg,*) nrect; end if
  if (nargs >= 2) then; call get_command_argument(2,arg); read(arg,*) niter; end if
  if (nargs >= 3) then; call get_command_argument(3,arg); read(arg,*) seed; end if

  call run_case(nrect, niter, seed)
contains

  subroutine run_case(nrect, niter, seed)
    integer(int64), intent(in) :: nrect, niter, seed
    type(Box), allocatable :: boxes(:)
    type(Box), allocatable :: outA(:), outB(:)
    integer(int64) :: nA, nB, i, iter
    integer(int64) :: areaA, areaB, refArea
    real(real64) :: t0, t1, tA, tB
    integer(int64) :: memA, memB
    integer(int64) :: capA, capB

    allocate(boxes(nrect))
    call gen_boxes(boxes, nrect, seed)

    refArea = reference_area(boxes)
    write(*,'(A)') '=== A/B sweep: Boost-GTL incidence-mark (A) vs Cairo Bentley-Ottmann rectangular (B) ==='
    write(*,'(A,I0,A,I0,A,I0)') 'nrect=', nrect, '  niter=', niter, '  seed=', seed
    write(*,'(A,I0)') 'reference union area (grid-sampled on coarse grid / exact for small): ', refArea

    ! warm / correctness
    call sweep_incidence_gtl(boxes, nrect, outA, nA, memA)
    call sweep_bo_rectangular(boxes, nrect, outB, nB, memB)
    areaA = total_area(outA, nA)
    areaB = total_area(outB, nB)
    write(*,'(A)') '--- correctness (one run) ---'
    write(*,'(A,I0,A,I0)') 'A out_boxes=', nA, '  area=', areaA
    write(*,'(A,I0,A,I0)') 'B out_boxes=', nB, '  area=', areaB
    write(*,'(A,I0)')     'area match (A==B): ', merge(1,0,areaA==areaB)
    write(*,'(A,I0)')     'A matches ref:     ', merge(1,0,areaA==refArea)
    write(*,'(A,I0)')     'B matches ref:     ', merge(1,0,areaB==refArea)
    write(*,'(A,I0,A)')   'A peak tracked mem: ', memA, ' bytes'
    write(*,'(A,I0,A)')   'B peak tracked mem: ', memB, ' bytes'

    ! timing
    tA = 0.0_real64; tB = 0.0_real64
    capA = 0; capB = 0
    do iter = 1, niter
       call cpu_time(t0)
       call sweep_incidence_gtl(boxes, nrect, outA, nA, memA)
       call cpu_time(t1); tA = tA + (t1-t0)
       capA = max(capA, memA)

       call cpu_time(t0)
       call sweep_bo_rectangular(boxes, nrect, outB, nB, memB)
       call cpu_time(t1); tB = tB + (t1-t0)
       capB = max(capB, memB)
    end do
    write(*,'(A)') '--- performance ---'
    write(*,'(A,F10.6,A)') 'A total: ', tA, ' s'
    write(*,'(A,F10.6,A)') 'B total: ', tB, ' s'
    write(*,'(A,F10.6,A)') 'A avg:   ', tA/real(niter,real64), ' s'
    write(*,'(A,F10.6,A)') 'B avg:   ', tB/real(niter,real64), ' s'
    if (tA > 0.0_real64) write(*,'(A,F10.4)') 'B/A speed ratio (>1 means A faster): ', tB/tA
    write(*,'(A,I0,A)') 'A peak tracked mem (max over iters): ', capA, ' bytes'
    write(*,'(A,I0,A)') 'B peak tracked mem (max over iters): ', capB, ' bytes'
    write(*,'(A)') '--- notes ---'
    write(*,'(A)') 'A = Boost-GTL-style: vertex incidence marks (+1/-1) on Y per X-event, X-sweep,'
    write(*,'(A)') '    accumulate lap count over active Y list, diff consecutive X slices -> boxes.'
    write(*,'(A)') '    (faithful to MAGPARSER polygon_fracture.f90:scanline_fracture logic)'
    write(*,'(A)') 'B = Cairo-style Bentley-Ottmann rectangular: Y-sweep (top/bottom event queue),'
    write(*,'(A)') '    active X edge list with +1/-1 dir, winding walk emits trapezoids/boxes.'
    write(*,'(A)') '    (faithful to cairo-bentley-ottmann-rectangular.c structure)'
  end subroutine run_case

  ! -------------------- generators / reference --------------------
  subroutine gen_boxes(boxes, n, seed)
    type(Box), intent(out) :: boxes(:)
    integer(int64), intent(in) :: n, seed
    integer(int64) :: i, x, y, w, h, s
    s = seed
    do i = 1, n
       s = lcg(s); x = mod(abs(s), 10000_int64)
       s = lcg(s); y = mod(abs(s), 10000_int64)
       s = lcg(s); w = 1_int64 + mod(abs(s), 200_int64)
       s = lcg(s); h = 1_int64 + mod(abs(s), 200_int64)
       boxes(i)%x1 = x; boxes(i)%y1 = y
       boxes(i)%x2 = x + w; boxes(i)%y2 = y + h
    end do
  end subroutine gen_boxes

  integer(int64) function lcg(s)
    integer(int64), intent(in) :: s
    lcg = mod(6364136223846793005_int64 * s + 1442695040888963407_int64, 9223372036854775807_int64)
    if (lcg < 0) lcg = -lcg
  end function lcg

  integer(int64) function total_area(boxes, n)
    type(Box), intent(in) :: boxes(:)
    integer(int64), intent(in) :: n
    integer(int64) :: i
    total_area = 0_int64
    do i = 1, n
       if (boxes(i)%x2 > boxes(i)%x1 .and. boxes(i)%y2 > boxes(i)%y1) then
          total_area = total_area + (boxes(i)%x2 - boxes(i)%x1) * (boxes(i)%y2 - boxes(i)%y1)
       end if
    end do
  end function total_area

  integer(int64) function reference_area(boxes)
    ! Exact reference for the generated coordinate range by scanline over unique Y breaks
    ! and X coverage counting. O(n^2 log n) but only used for correctness on moderate n.
    type(Box), intent(in) :: boxes(:)
    integer(int64), allocatable :: ys(:), xs(:,:)
    integer(int64) :: n, ny, i, j, y0, y1, area, k, nx, cur, cov
    logical :: used
    n = size(boxes)
    allocate(ys(2*n))
    do i = 1, n
       ys(2*i-1) = boxes(i)%y1
       ys(2*i)   = boxes(i)%y2
    end do
    call sort_i64(ys)
    ny = uniq_i64(ys)
    area = 0_int64
    allocate(xs(2*n,2))
    do i = 1, ny-1
       y0 = ys(i); y1 = ys(i+1)
       if (y1 <= y0) cycle
       nx = 0
       do j = 1, n
          if (boxes(j)%y1 < y1 .and. boxes(j)%y2 > y0) then
             nx = nx + 1
             xs(nx,1) = boxes(j)%x1
             xs(nx,2) = 1  ! +1
             nx = nx + 1
             xs(nx,1) = boxes(j)%x2
             xs(nx,2) = -1 ! -1
          end if
       end do
       if (nx == 0) cycle
       call sort_pairs(xs, nx)
       cur = 0; cov = 0
       do k = 1, nx
          if (cur > 0 .and. xs(k,1) > xs(k-1,1)) then
             cov = cov + (xs(k,1) - xs(k-1,1))
          end if
          if (xs(k,2) > 0) then
             cur = cur + 1
          else
             cur = cur - 1
          end if
          if (cur > 0) then
             ! coverage continues to next event
          end if
       end do
       ! recompute properly with active count
       cov = covered_x(xs, nx)
       area = area + cov * (y1 - y0)
    end do
    reference_area = area
  end function reference_area

  integer(int64) function covered_x(xs, nx)
    integer(int64), intent(in) :: xs(:,:)
    integer(int64), intent(in) :: nx
    integer(int64) :: i, cur, cov, lastx
    cov = 0; cur = 0; lastx = 0
    do i = 1, nx
       if (cur > 0) cov = cov + (xs(i,1) - lastx)
       cur = cur + xs(i,2)
       lastx = xs(i,1)
    end do
    covered_x = cov
  end function covered_x

  subroutine sort_pairs(a, n)
    integer(int64), intent(inout) :: a(:,:)
    integer(int64), intent(in) :: n
    integer(int64) :: i, j, kx, kd, tx, td
    ! insertion sort (n small per slab)
    do i = 2, n
       kx = a(i,1); kd = a(i,2); j = i-1
       do while (j >= 1)
          if (a(j,1) < kx) exit
          if (a(j,1) == kx .and. a(j,2) >= kd) exit  ! +1 before -1? keep stable-ish
          a(j+1,1)=a(j,1); a(j+1,2)=a(j,2); j=j-1
       end do
       a(j+1,1)=kx; a(j+1,2)=kd
    end do
  end subroutine sort_pairs

  subroutine sort_i64(a)
    integer(int64), intent(inout) :: a(:)
    integer(int64) :: i, j, key
    do i = 2, size(a)
       key = a(i); j = i-1
       do while (j >= 1 .and. a(j) > key)
          a(j+1)=a(j); j=j-1
       end do
       a(j+1)=key
    end do
  end subroutine sort_i64

  integer(int64) function uniq_i64(a)
    integer(int64), intent(inout) :: a(:)
    integer(int64) :: i, n, w
    n = size(a); if (n == 0) then; uniq_i64=0; return; end if
    w = 1
    do i = 2, n
       if (a(i) /= a(w)) then; w = w+1; a(w)=a(i); end if
    end do
    uniq_i64 = w
  end function uniq_i64
  ! -------------------- A: Boost-GTL style incidence-mark scanline --------------------
  ! Faithful model of MAGPARSER polygon_fracture.f90:scanline_fracture:
  !  - each rectangle becomes 4 vertex incidence marks (+1/-1) at (x,y)
  !  - sort events by X then Y
  !  - sweep X slices; for each slice update active Y edge list by lap_delta
  !  - walk active Y list accumulating lap to find covered intervals (lap>0)
  !  - diff consecutive X slices to emit maximal rectangles
  subroutine sweep_incidence_gtl(boxes, n, out, nout, mempeak)
    type(Box), intent(in) :: boxes(:)
    integer(int64), intent(in) :: n
    type(Box), allocatable, intent(out) :: out(:)
    integer(int64), intent(out) :: nout, mempeak
    type(Event), allocatable :: ev(:)
    integer(int64), allocatable :: ys(:), lap(:)
    integer(int64) :: ne, i, j, k, m, curx, nx, lapcur, ystart
    integer(int64) :: nprev, ncurr, p, c, maxout
    type(Box), allocatable :: prevI(:), currI(:), tmpI(:), tout(:), tmpO(:)
    integer(int64) :: bytes

    ne = 4*n
    allocate(ev(ne))
    do i = 1, n
       ev(4*i-3) = Event(boxes(i)%x1, boxes(i)%y1,  1_int32)
       ev(4*i-2) = Event(boxes(i)%x1, boxes(i)%y2, -1_int32)
       ev(4*i-1) = Event(boxes(i)%x2, boxes(i)%y1, -1_int32)
       ev(4*i  ) = Event(boxes(i)%x2, boxes(i)%y2,  1_int32)
    end do
    call sort_events(ev, ne)

    ! active Y structure: sorted unique Y with lap deltas (array-based; algorithmically
    ! equivalent to the skiplist active_edges in scanline_fracture)
    allocate(ys(2*n + 4)); allocate(lap(2*n + 4))
    ys = 0; lap = 0
    m = 0  ! number of active y entries

    maxout = max(16_int64, n)
    allocate(tout(maxout)); nout = 0
    allocate(prevI(max(16_int64,n))); allocate(currI(max(16_int64,n)))
    nprev = 0

    bytes = int(ne, int64)*16_int64 + int(size(ys),int64)*16_int64 + int(size(lap),int64)*8_int64 &
          + int(maxout, int64)*32_int64 + int(size(prevI),int64)*32_int64 + int(size(currI),int64)*32_int64
    mempeak = bytes

    i = 1
    do while (i <= ne)
       curx = ev(i)%x
       ! apply all events at this X
       do while (i <= ne .and. ev(i)%x == curx)
          call apply_y_delta(ys, lap, m, ev(i)%y, int(ev(i)%delta, int64))
          i = i + 1
       end do
       ! build current covered Y intervals from active list
       ncurr = 0
       lapcur = 0
       j = 1
       do while (j <= m)
          if (lapcur <= 0 .and. lapcur + lap(j) > 0) then
             ystart = ys(j)
          else if (lapcur > 0 .and. lapcur + lap(j) <= 0) then
             ncurr = ncurr + 1
             if (ncurr > size(currI)) call grow_boxes(currI)
             currI(ncurr)%y1 = ystart
             currI(ncurr)%y2 = ys(j)
             currI(ncurr)%x1 = curx
             currI(ncurr)%x2 = curx
          end if
          lapcur = lapcur + lap(j)
          j = j + 1
       end do

       ! merge touching/overlapping y intervals (like sort_and_merge_regions)
       if (ncurr > 1) call merge_y_intervals(currI, ncurr)

       ! diff with previous slice, emit finished boxes
       p = 1; c = 1
       do while (p <= nprev .and. c <= ncurr)
          if (prevI(p)%y1 == currI(c)%y1 .and. prevI(p)%y2 == currI(c)%y2) then
             currI(c)%x1 = prevI(p)%x1
             p = p + 1; c = c + 1
          else if (prevI(p)%y1 < currI(c)%y1 .or. &
                  (prevI(p)%y1 == currI(c)%y1 .and. prevI(p)%y2 < currI(c)%y2)) then
             call emit_box(tout, nout, maxout, prevI(p)%x1, curx, prevI(p)%y1, prevI(p)%y2)
             p = p + 1
          else
             c = c + 1
          end if
       end do
       do while (p <= nprev)
          call emit_box(tout, nout, maxout, prevI(p)%x1, curx, prevI(p)%y1, prevI(p)%y2)
          p = p + 1
       end do

       ! swap prev/curr
       if (ncurr > 0) then
          call swap_box_arrays(prevI, currI)
       end if
       nprev = ncurr
       bytes = int(ne, int64)*16_int64 + int(size(ys),int64)*16_int64 + int(size(lap),int64)*8_int64 &
             + int(maxout, int64)*32_int64 + int(size(prevI),int64)*32_int64 + int(size(currI),int64)*32_int64
       if (bytes > mempeak) mempeak = bytes
    end do

    allocate(out(nout))
    if (nout > 0) out(1:nout) = tout(1:nout)
  end subroutine sweep_incidence_gtl

  subroutine apply_y_delta(ys, lap, m, y, delta)
    integer(int64), allocatable, intent(inout) :: ys(:), lap(:)
    integer(int64), intent(inout) :: m
    integer(int64), intent(in) :: y, delta
    integer(int64) :: lo, hi, mid, pos
    integer(int64), allocatable :: y2(:), l2(:)
    if (delta == 0) return
    ! binary search for y
    lo = 1; hi = m; pos = m+1
    do while (lo <= hi)
       mid = (lo+hi)/2
       if (ys(mid) == y) then; pos = mid; exit
       else if (ys(mid) < y) then; lo = mid+1
       else; hi = mid-1; pos = mid
       end if
    end do
    if (pos >= 1 .and. pos <= m) then
       if (ys(pos) == y) then
          lap(pos) = lap(pos) + delta
          if (lap(pos) == 0) then
             ! remove entry
             if (pos < m) then
                ys(pos:m-1) = ys(pos+1:m)
                lap(pos:m-1) = lap(pos+1:m)
             end if
             m = m - 1
          end if
          return
       end if
    end if
    ! insert at lo
    if (m+1 > size(ys)) then
       allocate(y2(2*size(ys))); allocate(l2(2*size(lap)))
       y2(1:m)=ys(1:m); l2(1:m)=lap(1:m)
       call move_alloc(y2, ys); call move_alloc(l2, lap)
    end if
    if (lo <= m) then
       ys(lo+1:m+1) = ys(lo:m)
       lap(lo+1:m+1) = lap(lo:m)
    end if
    ys(lo) = y; lap(lo) = delta; m = m + 1
  end subroutine apply_y_delta

  subroutine merge_y_intervals(arr, n)
    type(Box), intent(inout) :: arr(:)
    integer(int64), intent(inout) :: n
    integer(int64) :: i, j, w
    type(Box) :: tmp
    ! insertion sort by y1
    do i = 2, n
       tmp = arr(i); j = i-1
       do while (j >= 1 .and. arr(j)%y1 > tmp%y1)
          arr(j+1)=arr(j); j=j-1
       end do
       arr(j+1)=tmp
    end do
    w = 0
    do i = 1, n
       if (w == 0) then
          w = 1; arr(w)=arr(i)
       else
          if (arr(i)%y1 <= arr(w)%y2) then
             if (arr(i)%y2 > arr(w)%y2) arr(w)%y2 = arr(i)%y2
          else
             w = w + 1; arr(w)=arr(i)
          end if
       end if
    end do
    n = w
  end subroutine merge_y_intervals

  subroutine emit_box(out, nout, maxout, x1, x2, y1, y2)
    type(Box), allocatable, intent(inout) :: out(:)
    integer(int64), intent(inout) :: nout, maxout
    integer(int64), intent(in) :: x1,x2,y1,y2
    type(Box), allocatable :: tmp(:)
    if (x2 <= x1 .or. y2 <= y1) return
    if (nout + 1 > maxout) then
       maxout = maxout * 2
       allocate(tmp(maxout))
       tmp(1:nout) = out(1:nout)
       call move_alloc(tmp, out)
    end if
    nout = nout + 1
    out(nout)%x1=x1; out(nout)%x2=x2; out(nout)%y1=y1; out(nout)%y2=y2
  end subroutine emit_box

  subroutine grow_boxes(a)
    type(Box), allocatable, intent(inout) :: a(:)
    type(Box), allocatable :: t(:)
    allocate(t(max(4_int64,2*size(a))))
    t(1:size(a)) = a
    call move_alloc(t,a)
  end subroutine grow_boxes

  subroutine swap_box_arrays(a,b)
    type(Box), allocatable, intent(inout) :: a(:), b(:)
    type(Box), allocatable :: t(:)
    call move_alloc(a,t)
    call move_alloc(b,a)
    call move_alloc(t,b)
  end subroutine swap_box_arrays

  subroutine sort_events(ev, n)
    type(Event), intent(inout) :: ev(:)
    integer(int64), intent(in) :: n
    ! quicksort by x then y then delta
    call qsort_ev(ev, 1_int64, n)
  end subroutine sort_events

  recursive subroutine qsort_ev(a, lo, hi)
    type(Event), intent(inout) :: a(:)
    integer(int64), intent(in) :: lo, hi
    integer(int64) :: i, j
    type(Event) :: p, t
    if (lo >= hi) return
    p = a((lo+hi)/2); i = lo; j = hi
    do
       do while (ev_less(a(i), p)); i=i+1; end do
       do while (ev_less(p, a(j))); j=j-1; end do
       if (i >= j) exit
       t=a(i); a(i)=a(j); a(j)=t; i=i+1; j=j-1
    end do
    call qsort_ev(a, lo, j)
    call qsort_ev(a, j+1, hi)
  end subroutine qsort_ev

  logical function ev_less(a,b)
    type(Event), intent(in) :: a,b
    if (a%x /= b%x) then; ev_less = a%x < b%x
    else if (a%y /= b%y) then; ev_less = a%y < b%y
    else; ev_less = a%delta < b%delta
    end if
  end function ev_less
  ! -------------------- B: Cairo-style Bentley-Ottmann rectangular sweep --------------------
  ! Faithful model of cairo-bentley-ottmann-rectangular.c:
  !  - rectangles sorted by top (start Y); min-heap by bottom (stop Y)
  !  - sweep advances in Y; at each Y boundary: delete stopping rects, insert starting rects
  !  - active edges maintained as X-sorted doubly-linked list (index-based here)
  !  - pending inserts buffered then merged into active list (Cairo's insert/merge pattern)
  !  - active_edges_to_traps walks active list with winding/evenodd rule emitting boxes
  subroutine sweep_bo_rectangular(boxes, n, out, nout, mempeak)
    type(Box), intent(in) :: boxes(:)
    integer(int64), intent(in) :: n
    type(Box), allocatable, intent(out) :: out(:)
    integer(int64), intent(out) :: nout, mempeak
    integer(int64), allocatable :: startOrd(:)
    integer(int64) :: nstop
    integer(int32), allocatable :: stopHeap(:)  ! indices into rect arrays
    integer(int64), allocatable :: rx1(:), rx2(:), ry1(:), ry2(:)
    integer(int32), allocatable :: rldir(:), rrdir(:)
    ! active edge list as arrays (doubly linked), 0 = sentinel head/tail
    integer(int32), allocatable :: enext(:), eprev(:)
    integer(int64), allocatable :: ex(:), etop(:), erightx(:)
    integer(int32), allocatable :: edir(:)
    logical, allocatable :: ehas(:)
    integer(int32) :: head, tail, cursor, insertHead
    integer(int64) :: insertX
    integer(int64) :: curY, lastY
    integer(int32) :: iRect, si
    integer(int64) :: i
    integer(int32) :: stopIdx
    logical :: update
    integer(int64) :: maxout, bytes
    type(Box), allocatable :: tout(:)

    allocate(rx1(n), rx2(n), ry1(n), ry2(n), rldir(n), rrdir(n))
    allocate(startOrd(n))
    do i = 1, n
       rx1(i)=boxes(i)%x1; rx2(i)=boxes(i)%x2; ry1(i)=boxes(i)%y1; ry2(i)=boxes(i)%y2
       rldir(i)=1; rrdir(i)=-1
       startOrd(i)=int(i,int32)
    end do
    call sort_start(rx1,ry1,ry2,rx2,rldir,rrdir,startOrd,n)

    ! edge storage: 2 per rect (left/right) + 2 sentinels
    allocate(enext(2*n+2), eprev(2*n+2), ex(2*n+2), etop(2*n+2), erightx(2*n+2), edir(2*n+2), ehas(2*n+2))
    head = int(2*n+1, int32); tail = int(2*n+2, int32)
    enext = 0; eprev = 0; ex = 0; etop = 0; erightx = 0; edir = 0; ehas = .false.
    ex(head) = -huge(1_int64)/4; enext(head)=tail; eprev(head)=0
    ex(tail) =  huge(1_int64)/4; eprev(tail)=head; enext(tail)=0
    cursor = tail
    insertHead = 0; insertX = huge(1_int64)/4

    allocate(stopHeap(n)); nstop = 0

    maxout = max(16_int64, n)
    allocate(tout(maxout)); nout = 0
    bytes = n*6_int64*8_int64 + n*8_int64 + (2*n+2)*(4*8_int64 + 3*4_int64 + 1_int64) + n*4_int64 + maxout*32_int64
    mempeak = bytes

    curY = -huge(1_int64)/4; lastY = -huge(1_int64)/4
    update = .false.
    si = 1
    do while (si <= n)
       if (ry1(startOrd(si)) /= curY) then
          ! drain stops below this start
          do while (nstop > 0)
             stopIdx = stopHeap(1)
             if (ry2(stopIdx) >= ry1(startOrd(si))) exit
             if (ry2(stopIdx) /= curY) then
                if (update) then
                   call bo_emit_active(enext,eprev,ex,etop,erightx,edir,ehas,head,tail,cursor, &
                        insertHead,insertX,lastY,curY,tout,nout,maxout)
                   update = .false.
                end if
                curY = ry2(stopIdx)
             end if
             update = bo_delete_rect(enext,eprev,ex,etop,erightx,edir,ehas,head,tail,cursor,stopIdx,n, &
                  tout,nout,maxout,curY) .or. update
             call heap_pop(stopHeap,nstop,ry2)
          end do
          if (update) then
             call bo_emit_active(enext,eprev,ex,etop,erightx,edir,ehas,head,tail,cursor, &
                  insertHead,insertX,lastY,curY,tout,nout,maxout)
             update = .false.
          end if
          curY = ry1(startOrd(si))
       end if
       ! insert all starting at curY
       do while (si <= n .and. ry1(startOrd(si)) == curY)
          call bo_insert_rect(enext,eprev,ex,etop,erightx,edir,ehas,insertHead,insertX, &
               stopHeap,nstop,ry2,int(startOrd(si),int32),n,rx1,rx2,rldir,rrdir)
          si = si + 1
          update = .true.
       end do
    end do

    do while (nstop > 0)
       stopIdx = stopHeap(1)
       if (ry2(stopIdx) /= curY) then
          if (update) then
             call bo_emit_active(enext,eprev,ex,etop,erightx,edir,ehas,head,tail,cursor, &
                  insertHead,insertX,lastY,curY,tout,nout,maxout)
             update = .false.
          end if
          curY = ry2(stopIdx)
       end if
       update = bo_delete_rect(enext,eprev,ex,etop,erightx,edir,ehas,head,tail,cursor,stopIdx,n, &
            tout,nout,maxout,curY) .or. update
       call heap_pop(stopHeap,nstop,ry2)
    end do

    bytes = n*6_int64*8_int64 + n*8_int64 + int(size(enext),int64)*(4*8_int64 + 3*4_int64 + 1_int64) &
          + n*4_int64 + int(maxout, int64)*32_int64
    if (bytes > mempeak) mempeak = bytes

    allocate(out(nout))
    if (nout > 0) out(1:nout) = tout(1:nout)
  end subroutine sweep_bo_rectangular
  subroutine bo_insert_rect(enext,eprev,ex,etop,erightx,edir,ehas,insertHead,insertX, &
       stopHeap,nstop,ry2,ri,n,rx1,rx2,rldir,rrdir)
    integer(int32), intent(inout) :: enext(:), eprev(:), edir(:)
    integer(int64), intent(inout) :: ex(:), etop(:), erightx(:)
    logical, intent(inout) :: ehas(:)
    integer(int32), intent(inout) :: insertHead
    integer(int64), intent(inout) :: insertX
    integer(int32), intent(inout) :: stopHeap(:)
    integer(int64), intent(inout) :: nstop
    integer(int64), intent(in) :: ry2(:), rx1(:), rx2(:)
    integer(int32), intent(in) :: rldir(:), rrdir(:)
    integer(int32), intent(in) :: ri
    integer(int64), intent(in) :: n
    integer(int32) :: le, re
    le = ri
    re = int(n, int32) + ri
    ex(le)=rx1(ri); edir(le)=rldir(ri); ehas(le)=.false.; erightx(le)=0; etop(le)=0
    ex(re)=rx2(ri); edir(re)=rrdir(ri); ehas(re)=.false.; erightx(re)=0; etop(re)=0
    ! link as pair: left.next=right, right.prev=left, prepend to insert list
    if (insertHead /= 0) eprev(insertHead) = re
    enext(re) = insertHead
    eprev(re) = le
    enext(le) = re
    eprev(le) = 0
    insertHead = le
    if (ex(le) < insertX) insertX = ex(le)
    ! push stop heap
    nstop = nstop + 1
    stopHeap(nstop) = ri
    call heap_sift_up(stopHeap, nstop, ry2)
  end subroutine bo_insert_rect

  logical function bo_delete_rect(enext,eprev,ex,etop,erightx,edir,ehas,head,tail,cursor,ri,n, &
       tout,nout,maxout,curY) result(update)
    integer(int32), intent(inout) :: enext(:), eprev(:), edir(:)
    integer(int64), intent(inout) :: ex(:), etop(:), erightx(:)
    logical, intent(inout) :: ehas(:)
    integer(int32), intent(in) :: head, tail, ri
    integer(int32), intent(inout) :: cursor
    integer(int64), intent(in) :: n, curY
    type(Box), allocatable, intent(inout) :: tout(:)
    integer(int64), intent(inout) :: nout, maxout
    integer(int32) :: le, re
    le = ri
    re = int(n, int32) + ri
    update = .true.
    call bo_delete_edge(enext,eprev,ex,etop,erightx,edir,ehas,head,tail,cursor,le,tout,nout,maxout,curY)
    call bo_delete_edge(enext,eprev,ex,etop,erightx,edir,ehas,head,tail,cursor,re,tout,nout,maxout,curY)
  end function bo_delete_rect

  subroutine bo_delete_edge(enext,eprev,ex,etop,erightx,edir,ehas,head,tail,cursor,e, &
       tout,nout,maxout,curY)
    integer(int32), intent(inout) :: enext(:), eprev(:), edir(:)
    integer(int64), intent(inout) :: ex(:), etop(:), erightx(:)
    logical, intent(inout) :: ehas(:)
    integer(int32), intent(in) :: head, tail, e
    integer(int32), intent(inout) :: cursor
    integer(int64), intent(in) :: curY
    type(Box), allocatable, intent(inout) :: tout(:)
    integer(int64), intent(inout) :: nout, maxout
    integer(int32) :: ne
    if (ehas(e)) then
       ne = enext(e)
       if (ne /= 0 .and. ne /= tail .and. ex(ne) == ex(e)) then
          ! continuation on left: transfer trap to next
          etop(ne) = etop(e); erightx(ne)=erightx(e); ehas(ne)=.true.
       else
          call emit_box(tout,nout,maxout,ex(e),erightx(e),etop(e),curY)
       end if
       ehas(e)=.false.
    end if
    if (cursor == e) cursor = eprev(e)
    if (eprev(e) /= 0) enext(eprev(e)) = enext(e)
    if (enext(e) /= 0) eprev(enext(e)) = eprev(e)
    enext(e)=0; eprev(e)=0
  end subroutine bo_delete_edge

  subroutine bo_emit_active(enext,eprev,ex,etop,erightx,edir,ehas,head,tail,cursor, &
       insertHead,insertX,lastY,curY,tout,nout,maxout)
    integer(int32), intent(inout) :: enext(:), eprev(:), edir(:)
    integer(int64), intent(inout) :: ex(:), etop(:), erightx(:)
    logical, intent(inout) :: ehas(:)
    integer(int32), intent(in) :: head, tail
    integer(int32), intent(inout) :: cursor, insertHead
    integer(int64), intent(inout) :: insertX
    integer(int64), intent(inout) :: lastY
    integer(int64), intent(in) :: curY
    type(Box), allocatable, intent(inout) :: tout(:)
    integer(int64), intent(inout) :: nout, maxout
    integer(int32) :: pos, left, right, nxt
    integer(int32) :: winding, count

    if (lastY == curY) return
    if (insertHead /= 0) call bo_activate_inserts(enext,eprev,ex,head,tail,cursor,insertHead,insertX)

    pos = enext(head)
    if (pos == tail) then
       lastY = curY; return
    end if

    ! winding rule walk (like Cairo CAIRO_FILL_RULE_WINDING)
    do while (pos /= tail)
       left = pos
       winding = edir(left)
       right = enext(left)
       ! co-linear edges with same x: adjust winding
       do while (right /= tail .and. ex(right) == ex(left))
          if (ehas(right)) then
             if (.not. ehas(left)) then
                etop(left)=etop(right); erightx(left)=erightx(right); ehas(left)=.true.
             end if
             ehas(right)=.false.
          end if
          winding = winding + edir(right)
          right = enext(right)
       end do
       if (winding == 0) then
          if (ehas(left)) then
             call emit_box(tout,nout,maxout,ex(left),erightx(left),etop(left),curY)
             ehas(left)=.false.
          end if
          pos = right
          cycle
       end if
       do
          if (ehas(right)) then
             call emit_box(tout,nout,maxout,ex(right),erightx(right),etop(right),curY)
             ehas(right)=.false.
          end if
          winding = winding + edir(right)
          nxt = enext(right)
          if (winding == 0 .and. .not. (nxt /= tail .and. ex(nxt) == ex(right))) exit
          right = nxt
          if (right == tail) exit
       end do
       ! start or continue box from left to right
       call bo_start_or_continue(tout,nout,maxout,ex,etop,erightx,ehas,left,right,curY)
       pos = enext(right)
    end do
    lastY = curY
  end subroutine bo_emit_active

  subroutine bo_start_or_continue(tout,nout,maxout,ex,etop,erightx,ehas,left,right,top)
    type(Box), allocatable, intent(inout) :: tout(:)
    integer(int64), intent(inout) :: nout, maxout
    integer(int64), intent(inout) :: ex(:), etop(:), erightx(:)
    logical, intent(inout) :: ehas(:)
    integer(int32), intent(in) :: left, right
    integer(int64), intent(in) :: top
    if (ehas(left)) then
       if (erightx(left) == ex(right)) then
          ! continuation on right
          return
       end if
       call emit_box(tout,nout,maxout,ex(left),erightx(left),etop(left),top)
       ehas(left)=.false.
    end if
    if (ex(left) /= ex(right)) then
       etop(left)=top; erightx(left)=ex(right); ehas(left)=.true.
    end if
  end subroutine bo_start_or_continue

  subroutine bo_activate_inserts(enext,eprev,ex,head,tail,cursor,insertHead,insertX)
    ! Merge pending unsorted insert list into active X-sorted list.
    ! Cairo does: sort pending list then merge into active list. We do insertion by x.
    integer(int32), intent(inout) :: enext(:), eprev(:)
    integer(int64), intent(in) :: ex(:)
    integer(int32), intent(in) :: head, tail
    integer(int32), intent(inout) :: cursor, insertHead
    integer(int64), intent(inout) :: insertX
    integer(int32) :: cur, nxt, prevNode, pos
    ! collect list nodes starting at insertHead following enext until 0 (it's a small linked list
    ! of pairs: left-right-left-right...) but easier to just detach each pair
    cur = insertHead
    do while (cur /= 0)
       nxt = enext(cur)  ! right of pair
       if (nxt == 0) exit
       ! detach pair (cur, nxt)
       pos = enext(nxt)  ! next pair's left
       enext(nxt)=0; eprev(cur)=0
       ! insert edge 'cur' and 'nxt' in order cur.x, nxt.x into active list
       call bo_link_edge(enext,eprev,ex,head,tail,cursor,cur)
       call bo_link_edge(enext,eprev,ex,head,tail,cursor,nxt)
       cur = pos
    end do
    insertHead = 0
    insertX = huge(1_int64)/4
  end subroutine bo_activate_inserts

  subroutine bo_link_edge(enext,eprev,ex,head,tail,cursor,e)
    integer(int32), intent(inout) :: enext(:), eprev(:)
    integer(int64), intent(in) :: ex(:)
    integer(int32), intent(in) :: head, tail, e
    integer(int32), intent(inout) :: cursor
    integer(int32) :: prevNode
    prevNode = cursor
    if (prevNode == 0) prevNode = head
    if (ex(prevNode) > ex(e)) then
       do while (prevNode /= head .and. ex(prevNode) > ex(e))
          prevNode = eprev(prevNode)
       end do
    else
       do while (enext(prevNode) /= tail .and. ex(enext(prevNode)) < ex(e))
          prevNode = enext(prevNode)
       end do
    end if
    ! insert after prevNode
    enext(e) = enext(prevNode)
    eprev(e) = prevNode
    eprev(enext(prevNode)) = e
    enext(prevNode) = e
    cursor = e
  end subroutine bo_link_edge
  subroutine heap_sift_up(heap, n, key)
    integer(int32), intent(inout) :: heap(:)
    integer(int64), intent(in) :: n
    integer(int64), intent(in) :: key(:)
    integer(int64) :: i, p
    integer(int32) :: tmp
    i = n
    do while (i > 1)
       p = i/2
       if (key(heap(p)) <= key(heap(i))) exit
       tmp=heap(p); heap(p)=heap(i); heap(i)=tmp
       i = p
    end do
  end subroutine heap_sift_up

  subroutine heap_pop(heap, n, key)
    integer(int32), intent(inout) :: heap(:)
    integer(int64), intent(inout) :: n
    integer(int64), intent(in) :: key(:)
    integer(int64) :: i, l, r, s
    integer(int32) :: tmp
    if (n <= 0) return
    heap(1) = heap(n)
    n = n - 1
    i = 1
    do
       l = 2*i; r = l+1; s = i
       if (l <= n) then
          if (key(heap(l)) < key(heap(s))) s = l
       end if
       if (r <= n) then
          if (key(heap(r)) < key(heap(s))) s = r
       end if
       if (s == i) exit
       tmp=heap(i); heap(i)=heap(s); heap(s)=tmp
       i = s
    end do
  end subroutine heap_pop

  subroutine sort_start(rx1,ry1,ry2,rx2,rldir,rrdir,ord,n)
    integer(int64), intent(inout) :: rx1(:),ry1(:),ry2(:),rx2(:)
    integer(int32), intent(inout) :: rldir(:),rrdir(:)
    integer(int64), intent(inout) :: ord(:)
    integer(int64), intent(in) :: n
    ! simple quicksort by ry1 then rx1
    call qs_start(rx1,ry1,ry2,rx2,rldir,rrdir,ord,1_int64,n)
  end subroutine sort_start

  recursive subroutine qs_start(rx1,ry1,ry2,rx2,rldir,rrdir,ord,lo,hi)
    integer(int64), intent(inout) :: rx1(:),ry1(:),ry2(:),rx2(:)
    integer(int32), intent(inout) :: rldir(:),rrdir(:)
    integer(int64), intent(inout) :: ord(:)
    integer(int64), intent(in) :: lo,hi
    integer(int64) :: i,j,pm,py,px,tx
    if (lo>=hi) return
    pm = ord((lo+hi)/2); py = ry1(pm); px = rx1(pm); i=lo; j=hi
    do
       do while (ry1(ord(i)) < py .or. (ry1(ord(i))==py .and. rx1(ord(i)) < px))
          i=i+1
       end do
       do while (ry1(ord(j)) > py .or. (ry1(ord(j))==py .and. rx1(ord(j)) > px))
          j=j-1
       end do
       if (i>=j) exit
       tx=ord(i); ord(i)=ord(j); ord(j)=tx
       i=i+1; j=j-1
    end do
    call qs_start(rx1,ry1,ry2,rx2,rldir,rrdir,ord,lo,j)
    call qs_start(rx1,ry1,ry2,rx2,rldir,rrdir,ord,j+1,hi)
  end subroutine qs_start

end program test_ab_sweep_bo
