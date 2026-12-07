! File   : test_replmemo.f90
! Author : Sandeep Koranne (C) 2026. All rights reserved.
! Purpose: Unit test for ReplMemoize (repl_trap.f90): the bucketed neighbour test must return the
!          same status as the original all-pairs separating-axis loop (ref_memoize below, kept
!          verbatim) on rotated/mirrored instance arrays with pitches around the touching distance,
!          several margins, random scatters and large offsets; then a timing case.
!          Exit status 1 on any mismatch; prints "test_replmemo: PASS".
program test_replmemo
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use omp_lib
  use ReplTrapModule
  implicit none
  real(real64), parameter :: PI = 3.14159265358979323846_real64
  real(real64), parameter :: ANGLES(9) = [0.0_real64, 90.0_real64, 180.0_real64, 15.0_real64, 30.0_real64, &
       45.0_real64, 33.7_real64, 137.25_real64, 271.0_real64]
  real(real64), parameter :: MARGINS(6) = [0.0_real64, 0.5_real64, 1.0_real64, 2.0_real64, 3.0_real64, -1.0_real64]
  integer(int64) :: rng = 2463534242_int64
  integer :: nfail, icase, nok, nref
  integer(int64), allocatable :: ox(:), oy(:)
  integer(int64) :: cext(4), n
  real(real64) :: ang, margin
  integer :: mir

  nfail = 0; nok = 0; nref = 0
  do icase = 1, 1500
     call make_case(icase, cext, ang, mir, margin, ox, oy, n)
     call compare(icase, cext, ang, mir, margin, ox, oy, n)
  end do
  write(*, '(a,i0,a,i0)') 'cases=1500 separated (status 0)=', nok, ' refused (status 1)=', nref
  call timing(100_int64, .true.)
  call timing(1000_int64, .false.)
  if (nfail == 0) then
     write(*, '(a)') 'test_replmemo: PASS'
  else
     write(*, '(a,i0)') 'test_replmemo: FAIL nfail=', nfail
     error stop 1
  end if

contains

  integer(int64) function rnd(m)
    integer(int64), intent(in) :: m
    rng = ieor(rng, shiftl(rng, 13)); rng = ieor(rng, shiftr(rng, 7)); rng = ieor(rng, shiftl(rng, 17))
    rnd = modulo(rng, m)
  end function rnd

  !> cols x rows array (pitch around the rotated cell size) or a random scatter.
  subroutine make_case(icase, cext, ang, mir, margin, ox, oy, n)
    integer, intent(in) :: icase
    integer(int64), intent(out) :: cext(4), n
    real(real64), intent(out) :: ang, margin
    integer, intent(out) :: mir
    integer(int64), allocatable, intent(out) :: ox(:), oy(:)
    integer(int64) :: w, h, x0, y0, cols, rows, sx, sy, i, j, k, base, L
    real(real64) :: cs, sn
    w = 1 + rnd(40_int64); h = 1 + rnd(40_int64)
    x0 = rnd(21_int64) - 10; y0 = rnd(21_int64) - 10
    cext = [x0, y0, x0 + w, y0 + h]
    if (rnd(4_int64) == 0) then
       ang = real(rnd(36000_int64), real64) / 100
    else
       ang = ANGLES(1 + rnd(size(ANGLES, kind=int64)))
    end if
    mir = int(rnd(2_int64))
    margin = MARGINS(1 + rnd(size(MARGINS, kind=int64)))
    base = 0
    if (rnd(5_int64) == 0) base = 100000000_int64 + rnd(1000_int64)      ! large offsets
    cs = cos(ang * PI / 180); sn = sin(ang * PI / 180)
    if (mod(icase, 4) /= 0) then                                          ! rotated array
       cols = 1 + rnd(50_int64); rows = 1 + rnd(50_int64)
       sx = w + rnd(6_int64) - 1; sy = h + rnd(6_int64) - 1
       if (rnd(3_int64) == 0) then
          sx = w + ceiling(max(margin, 0.0_real64)); sy = h + ceiling(max(margin, 0.0_real64))
       end if
       n = cols * rows
       allocate(ox(n), oy(n))
       k = 0
       do j = 0, rows - 1
          do i = 0, cols - 1
             k = k + 1
             ox(k) = base + nint(cs * real(i * sx, real64) - sn * real(j * sy, real64), int64)
             oy(k) = base + nint(sn * real(i * sx, real64) + cs * real(j * sy, real64), int64)
          end do
       end do
       if (rnd(10_int64) == 0 .and. n > 2) then                           ! one duplicate instance
          ox(n) = ox(1 + rnd(n - 1)); oy(n) = oy(1)
       end if
    else                                                                  ! random scatter
       n = 1 + rnd(1500_int64)
       L = int(sqrt(real(n, real64)) * real(max(w, h), real64) * (1 + rnd(8_int64)), int64) + 1
       allocate(ox(n), oy(n))
       do k = 1, n
          ox(k) = base + rnd(L) - L / 2; oy(k) = base + rnd(L) - L / 2
       end do
    end if
  end subroutine make_case

  subroutine setup(D, cext, ang, mir, ox, oy, n)
    type(ReplDesign), intent(out) :: D
    integer(int64), intent(in) :: cext(4), ox(:), oy(:), n
    real(real64), intent(in) :: ang
    integer, intent(in) :: mir
    D%nlay = 0; D%cext = cext; D%angle = ang; D%mirror = mir
    D%ninst = n
    allocate(D%ox(n), D%oy(n))
    D%ox = ox(1:n); D%oy = oy(1:n)
  end subroutine setup

  subroutine compare(icase, cext, ang, mir, margin, ox, oy, n)
    integer, intent(in) :: icase
    integer(int64), intent(in) :: cext(4), ox(:), oy(:), n
    real(real64), intent(in) :: ang, margin
    integer, intent(in) :: mir
    type(ReplDesign) :: D
    integer :: s1, s2
    call setup(D, cext, ang, mir, ox, oy, n)
    s1 = ref_memoize(D, margin)
    call ReplMemoize(D, margin, s2)
    if (s1 == 0) nok = nok + 1
    if (s1 /= 0) nref = nref + 1
    if (s1 /= s2) then
       nfail = nfail + 1
       write(*, '(a,i0,a,i0,a,i0,a,i0)') 'FAIL case=', icase, ' n=', n, ' ref=', s1, ' new=', s2
       return
    end if
    if (s2 == 0) then                                                     ! memo state
       if (.not. D%memo .or. D%nmemo /= n .or. D%ninst /= 1 .or. any(D%mtx(1:n) /= ox(1:n)) .or. &
           any(D%mty(1:n) /= oy(1:n))) then
          nfail = nfail + 1
          write(*, '(a,i0)') 'FAIL memo state case=', icase
       end if
    else if (D%memo .or. D%ninst /= n) then
       nfail = nfail + 1
       write(*, '(a,i0)') 'FAIL refused but state changed case=', icase
    end if
  end subroutine compare

  !> The original all-pairs test of ReplMemoize (status only; D unchanged).
  integer function ref_memoize(D, margin) result(status)
    type(ReplDesign), intent(in) :: D
    real(real64), intent(in) :: margin
    real(real64) :: qx(4), qy(4), cs, sn, ax(2), ay(2), p0, p1, q0, q1, dd
    integer(int64) :: i, j
    integer :: k, m
    logical :: sep
    status = 0
    cs = cos(D%angle * PI / 180); sn = sin(D%angle * PI / 180)
    qx = real([D%cext(1), D%cext(3), D%cext(3), D%cext(1)], real64)
    qy = real([D%cext(2), D%cext(2), D%cext(4), D%cext(4)], real64)
    if (D%mirror /= 0) qy = -qy
    do k = 1, 4
       dd = cs*qx(k) - sn*qy(k); qy(k) = sn*qx(k) + cs*qy(k); qx(k) = dd
    end do
    ax = [cs, -sn]; ay = [sn, cs]
    do i = 1, D%ninst
       do j = i + 1, D%ninst
          sep = .false.
          do m = 1, 2
             p0 = huge(p0); p1 = -huge(p1); q0 = huge(q0); q1 = -huge(q1)
             do k = 1, 4
                dd = ax(m)*(qx(k) + D%ox(i)) + ay(m)*(qy(k) + D%oy(i)); p0 = min(p0, dd); p1 = max(p1, dd)
                dd = ax(m)*(qx(k) + D%ox(j)) + ay(m)*(qy(k) + D%oy(j)); q0 = min(q0, dd); q1 = max(q1, dd)
             end do
             if (p1 + margin < q0 .or. q1 + margin < p0) sep = .true.
          end do
          if (.not. sep) then
             status = 1; return
          end if
       end do
    end do
  end function ref_memoize

  !> k x k array at 30 degrees, pitch = cell + 4 (all disjoint: every pair is examined by ref).
  subroutine timing(k, with_ref)
    integer(int64), intent(in) :: k
    logical, intent(in) :: with_ref
    type(ReplDesign) :: D
    integer(int64), allocatable :: ox(:), oy(:)
    integer(int64) :: i, j, n, c(4)
    real(real64) :: cs, sn, t0, told, tnew
    integer :: s1, s2
    n = k * k
    allocate(ox(n), oy(n))
    cs = cos(30 * PI / 180); sn = sin(30 * PI / 180)
    n = 0
    do j = 0, k - 1
       do i = 0, k - 1
          n = n + 1
          ox(n) = nint(cs * real(i * 104, real64) - sn * real(j * 54, real64), int64)
          oy(n) = nint(sn * real(i * 104, real64) + cs * real(j * 54, real64), int64)
       end do
    end do
    c = [0_int64, 0_int64, 100_int64, 50_int64]
    call setup(D, c, 30.0_real64, 0, ox, oy, n)
    told = -1; s1 = 0
    if (with_ref) then
       t0 = omp_get_wtime(); s1 = ref_memoize(D, 1.0_real64); told = omp_get_wtime() - t0
    end if
    t0 = omp_get_wtime(); call ReplMemoize(D, 1.0_real64, s2); tnew = omp_get_wtime() - t0
    write(*, '(a,i0,a,f0.4,a,f0.4,a,i0)') 'timing ninst=', n, ' old=', told, 's new=', tnew, 's status=', s2
    if (s2 /= 0 .or. (with_ref .and. s1 /= s2)) then
       nfail = nfail + 1; write(*, '(a)') 'FAIL timing status'
    end if
  end subroutine timing

end program test_replmemo
