program test_em
  use fc_kinds
  use fc_krylov, only: solve_report
  use fc_electrostatics
  use fc_fdtd2d
  use fc_check
  implicit none
  call layered_plates(); call coaxial(); call three_wires()
  call cavity_mode(); call open_space(); call unstable_input()
  call finish()
contains
  !> Plates with two dielectrics in series: exact on any grid that resolves the interfaces.
  subroutine layered_plates()
    real(dp) :: eps(7, 12)
    integer :: cond(7, 12)
    real(dp), allocatable :: c(:,:)
    type(solve_report) :: rep
    eps = 3.9_dp; eps(:, 6:) = 7.5_dp
    cond = 0; cond(:, 1) = 1; cond(:, 12) = 2
    call capacitance_matrix(eps, cond, 0.1_dp, 0.05_dp, c, rep, 1e-13_dp)
    call check_close('capacitance: two layers in series', c(1,1), 0.7_dp/(0.2_dp/3.9_dp + 0.3_dp/7.5_dp), 1e-9_dp)
    call check_close('capacitance: mutual = -self for two plates', c(1,2), -c(1,1), 1e-9_dp)
  end subroutine layered_plates

  !> Coaxial line, 2 pi eps / ln(b/a): on staircase circles.
  subroutine coaxial()
    real(dp) :: e(2)
    e = [coax_error(80), coax_error(320)]
    call check('capacitance: coaxial line within 0.3 % on 80 and 320 cells', all(e < 3e-3_dp))
  end subroutine coaxial

  function coax_error(n) result(err)
    integer, intent(in) :: n
    real(dp) :: err, h, r, want
    real(dp), allocatable :: eps(:,:), c(:,:)
    integer, allocatable :: cond(:,:)
    type(solve_report) :: rep
    integer :: i, j
    allocate(eps(n, n), cond(n, n))
    eps = 2.0_dp; cond = 0; h = 2.2_dp/n
    do j = 1, n
       do i = 1, n
          r = hypot((i - 0.5_dp)*h - 1.1_dp, (j - 0.5_dp)*h - 1.1_dp)
          if (r < 0.4_dp) cond(i,j) = 1
          if (r > 1.0_dp) cond(i,j) = 2
       end do
    end do
    call capacitance_matrix(eps, cond, h, h, c, rep)
    want = 2*PI*2.0_dp/log(1.0_dp/0.4_dp)
    err = huge(err)
    if (rep%status == FC_OK) err = abs(c(1,1)/want - 1.0_dp)
  end function coax_error

  !> Maxwell capacitance matrix of wires over a plane: symmetric, C(i,j) < 0, zero row sums.
  subroutine three_wires()
    real(dp) :: eps(60, 40)
    integer :: cond(60, 40)
    real(dp), allocatable :: c(:,:)
    type(solve_report) :: rep
    eps = 3.9_dp; eps(:, 25:) = 1.0_dp
    cond = 0
    cond(:, 1) = 1; cond(10:19, 12:18) = 2; cond(25:30, 12:18) = 3; cond(40:52, 20:26) = 4
    call capacitance_matrix(eps, cond, 0.05_dp, 0.05_dp, c, rep, 1e-12_dp)
    call check('capacitance: symmetric', maxval(abs(c - transpose(c))) < 1e-8_dp)
    call check('capacitance: charge neutral', maxval(abs(sum(c, 1))) < 1e-8_dp)
    call check('capacitance: signs', all(c(2:4,1) < 0) .and. c(2,3) < 0 .and. c(2,2) > 0)
  end subroutine three_wires

  !> A mode of a perfectly conducting box is an exact eigenvector of the Yee scheme: it must
  !> follow cos(w t), w from the discrete dispersion relation, to round-off for any time.
  subroutine cavity_mode()
    integer, parameter :: NX = 41, NY = 31, NT = 5000
    real(dp), parameter :: DX = 1.0_dp/(NX-1), DY = 0.7_dp/(NY-1), EPS = 2.25_dp
    type(fdtd2d) :: s
    real(dp) :: mode(NX, NY), w, w0, err
    integer :: i, j, n, st
    do j = 1, NY
       do i = 1, NX
          mode(i,j) = sin(2*PI*(i-1)/(NX-1))*sin(PI*(j-1)/(NY-1))
       end do
    end do
    call fdtd_create(spread(spread(EPS, 1, NX), 2, NY), DX, DY, s, st)
    s%ez = mode
    call fdtd_start_from_rest(s)
    w = 2/s%dt*asin(s%dt/sqrt(EPS)*sqrt((sin(PI/(NX-1))/DX)**2 + (sin(0.5_dp*PI/(NY-1))/DY)**2))
    err = 0.0_dp
    do n = 1, NT
       call fdtd_step(s)
       err = max(err, maxval(abs(s%ez - mode*cos(w*n*s%dt))))
    end do
    call check('fdtd: cavity mode exact over 5000 steps', st == FC_OK .and. err < 1e-10_dp)
    w0 = PI*sqrt((2.0_dp/1.0_dp)**2 + (1.0_dp/0.7_dp)**2)/sqrt(EPS)
    call check('fdtd: discrete frequency near the physical one', abs(w/w0 - 1) < 3e-3_dp)
  end subroutine cavity_mode

  !> A pulse leaving through the PML against the same pulse in a domain too large to reflect.
  subroutine open_space()
    integer, parameter :: N = 61, BIG = 401, NP = 12, NT = 260
    type(fdtd2d) :: s, r
    real(dp) :: t, src, err, peak, e0
    integer :: k, st(2), o
    call fdtd_create(spread(spread(1.0_dp, 1, N), 2, N), 1.0_dp, 1.0_dp, s, st(1), 0.7_dp, NP)
    call fdtd_create(spread(spread(1.0_dp, 1, BIG), 2, BIG), 1.0_dp, 1.0_dp, r, st(2), 0.7_dp)
    o = (BIG - N)/2
    err = 0.0_dp; peak = 0.0_dp; e0 = 0.0_dp
    do k = 1, NT
       t = (k*s%dt - 20.0_dp)/6.0_dp
       src = -t*exp(-t*t)
       call fdtd_step(s, [31, 31], src)
       call fdtd_step(r, [31 + o, 31 + o], src)
       err = max(err, abs(s%ez(16, 40) - r%ez(16 + o, 40 + o)))
       peak = max(peak, abs(r%ez(16 + o, 40 + o)))
       e0 = max(e0, fdtd_energy(s))
    end do
    call check('fdtd: PML reflection below 1e-4', all(st == FC_OK) .and. err < 1e-4_dp*peak)
    call check('fdtd: the pulse has left', fdtd_energy(s) < 1e-3_dp*e0)
  end subroutine open_space

  subroutine unstable_input()
    type(fdtd2d) :: s
    integer :: st
    call fdtd_create(spread(spread(1.0_dp, 1, 9), 2, 9), 1.0_dp, 1.0_dp, s, st, courant=1.01_dp)
    call check('fdtd: a step beyond the stability limit is refused', st == FC_BAD_ARGUMENT)
  end subroutine unstable_input
end program test_em
