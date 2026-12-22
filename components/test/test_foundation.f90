program test_foundation
  use fc_kinds
  use fc_sort, only: argsort
  use fc_sparse
  use fc_krylov
  use fc_quadrature
  use fc_polygon
  use fc_check
  implicit none
  call sorting(); call sparse(); call krylov(); call quadrature(); call polygons()
  call finish()
contains
  subroutine sorting()
    integer(i8) :: key(1000), perm(1000), k
    real(dp) :: r(6), nan
    real(dp) :: u(1000)
    call random_number(u)
    key = int(20*u, i8) - 10
    call argsort(key, perm)
    call check('argsort: ascending and stable', all([( key(perm(k)) < key(perm(k+1)) .or. &
         (key(perm(k)) == key(perm(k+1)) .and. perm(k) < perm(k+1)), k = 1, 999 )]))
    nan = transfer(int(z'7FF8000000000000', i8), 1.0_dp)
    r = [3.0_dp, nan, -0.0_dp, 0.0_dp, -huge(1.0_dp), -1.5_dp]
    call argsort(r, perm(1:6))
    call check('argsort: reals, signed zeros, NaN last', all(perm(1:6) == [5, 6, 3, 4, 1, 2]))
    call argsort(key(1:0), perm(1:0))
    call check('argsort: empty', .true.)
  end subroutine sorting

  subroutine sparse()
    integer, parameter :: N = 40, NT = 900
    integer(i4) :: i(NT), j(NT)
    real(dp) :: u(3, NT), v(NT), dense(N, N), x(N), y(N)
    type(csr_matrix) :: a
    integer :: st, k
    call random_number(u)
    i = int(1 + N*u(1,:), i4); j = int(1 + N*u(2,:), i4); v = u(3,:) - 0.5_dp
    dense = 0.0_dp
    do k = 1, NT
       dense(i(k), j(k)) = dense(i(k), j(k)) + v(k)
    end do
    call csr_from_triplets(N, N, i, j, v, a, st)
    call random_number(x)
    call a%apply(x, y)
    call check('csr: triplets = dense', st == FC_OK .and. maxval(abs(y - matmul(dense, x))) < 1e-13_dp)
    call check('csr: columns strictly ascending', all([( all(a%col(a%ptr(k)+1:a%ptr(k+1)-1) > &
         a%col(a%ptr(k):a%ptr(k+1)-2)), k = 1, N )]))
    call check('csr: diagonal', maxval(abs(csr_diagonal(a) - [( dense(k,k), k = 1, N )])) < 1e-14_dp)
    i(5) = N + 1
    call csr_from_triplets(N, N, i, j, v, a, st)
    call check('csr: index out of range is reported', st == FC_BAD_ARGUMENT)
  end subroutine sparse

  subroutine krylov()
    integer, parameter :: N = 200
    integer(i4) :: i(3*N), j(3*N)
    real(dp) :: v(3*N), b(N), x(N), xs(N)
    type(csr_matrix) :: a
    type(solve_report) :: rep
    integer :: k, st
    do k = 1, N                                    ! 1D Laplacian; the clamped entries are 0
       i(3*k-2:3*k) = k
       j(3*k-2:3*k) = [max(k-1, 1), k, min(k+1, N)]
       v(3*k-2:3*k) = [merge(-1.0_dp, 0.0_dp, k > 1), 2.0_dp, merge(-1.0_dp, 0.0_dp, k < N)]
    end do
    call csr_from_triplets(N, N, i, j, v, a, st)
    call random_number(xs)
    call a%apply(xs, b)
    x = 0.0_dp
    call cg_solve(a, b, x, rep, csr_diagonal(a), 1e-13_dp)
    call check('cg: converges to the solution', rep%status == FC_OK .and. maxval(abs(x - xs)) < 1e-9_dp)
    call check('cg: at most n + few iterations', rep%iterations <= N + 5)
    a%val = -a%val
    x = 0.0_dp
    call cg_solve(a, b, x, rep)
    call check('cg: a negative definite matrix is reported', rep%status == FC_BREAKDOWN)
  end subroutine krylov

  subroutine quadrature()
    real(dp) :: x(12), w(12), err
    type(rule2d) :: q
    integer :: n, d, e
    err = 0.0_dp
    do n = 1, 12
       call gauss_legendre(n, x(:n), w(:n))
       do d = 0, 2*n - 1
          err = max(err, abs(sum(w(:n)*x(:n)**d) - merge(2.0_dp/(d+1), 0.0_dp, mod(d,2) == 0)))
       end do
    end do
    call check('gauss: exact to degree 2n-1, n = 1..12', err < 2e-14_dp)
    err = 0.0_dp                                   ! int x^d y^e over the triangle = d! e! / (d+e+2)!
    do n = 1, 6
       q = triangle_rule(n)
       do d = 0, 2*n - 2
          do e = 0, 2*n - 2 - d
             err = max(err, abs(sum(q%w*q%xi(1,:)**d*q%xi(2,:)**e) &
                  - gamma(d+1.0_dp)*gamma(e+1.0_dp)/gamma(d+e+3.0_dp)))
          end do
       end do
    end do
    call check('triangle: exact to total degree 2n-2, n = 1..6', err < 1e-14_dp)
  end subroutine quadrature

  subroutine polygons()
    integer(i8), parameter :: L = 1000000000_i8
    integer(i8) :: x(6) = [0, 4, 4, 2, 2, 0], y(6) = [0, 0, 2, 2, 5, 5]      ! an L shape
    call check('polygon: area', twice_signed_area(x, y) == 28 .and. twice_signed_area(x(6:1:-1), y(6:1:-1)) == -28)
    call check('polygon: location', locate_point(x, y, 1_i8, 4_i8) == INSIDE .and. &
         locate_point(x, y, 3_i8, 4_i8) == OUTSIDE .and. locate_point(x, y, 2_i8, 3_i8) == ON_BOUNDARY .and. &
         locate_point(x, y, 1_i8, 2_i8) == INSIDE)
    ! one unit off a diagonal of length 2.8e9: beyond the resolution of a double cross product
    call check('polygon: exact near a long diagonal', &
         locate_point([-L, L, -L], [-L, L, L], 0_i8, 0_i8) == ON_BOUNDARY .and. &
         locate_point([-L, L, -L], [-L, L, L], 999999998_i8, 999999999_i8) == INSIDE .and. &
         locate_point([-L, L, -L], [-L, L, L], 999999999_i8, 999999998_i8) == OUTSIDE)
    call check('polygon: simple or not', is_simple(x, y) .and. &
         .not. is_simple([0_i8, 2_i8, 2_i8, 0_i8], [0_i8, 2_i8, 0_i8, 2_i8]) .and. &
         .not. is_simple([0_i8, 4_i8, 2_i8], [0_i8, 0_i8, 0_i8]))
  end subroutine polygons
end program test_foundation
