!> Compressed sparse row matrices: assembly from triplets, product, Dirichlet conditions.
module fc_sparse
  use fc_kinds, only: dp, i4, i8, FC_OK, FC_BAD_ARGUMENT
  use fc_operator, only: linear_operator
  implicit none
  private
  public :: csr_from_triplets, csr_diagonal, csr_impose_dirichlet

  type, extends(linear_operator), public :: csr_matrix
     integer :: nrow = 0, ncol = 0
     integer(i8), allocatable :: ptr(:)     !< nrow+1; row i is ptr(i) .. ptr(i+1)-1
     integer(i4), allocatable :: col(:)     !< ascending within a row, no duplicates
     real(dp), allocatable    :: val(:)
   contains
     procedure :: apply => csr_apply
  end type csr_matrix

contains

  !> A(i,j) = sum of v over all triplets (i,j,v). Two counting sorts (by column, then stably by
  !> row): O(n + nrow + ncol), and the same result bit for bit on every run.
  subroutine csr_from_triplets(nrow, ncol, i, j, v, a, status)
    integer, intent(in) :: nrow, ncol
    integer(i4), intent(in) :: i(:), j(:)
    real(dp), intent(in) :: v(:)
    type(csr_matrix), intent(out) :: a
    integer, intent(out) :: status
    integer(i8), allocatable :: by_col(:), by_row(:), cnt(:)
    integer(i4), allocatable :: col(:)
    real(dp), allocatable :: val(:)
    integer(i8) :: n, k, t, nz
    integer :: r
    n = size(v, kind=i8)
    status = FC_BAD_ARGUMENT
    if (nrow < 0 .or. ncol < 0 .or. size(i, kind=i8) /= n .or. size(j, kind=i8) /= n) return
    if (n > 0) then
       if (minval(i) < 1 .or. maxval(i) > nrow .or. minval(j) < 1 .or. maxval(j) > ncol) return
    end if
    status = FC_OK
    allocate(by_col(n), by_row(n))
    call counting_order(j, ncol, by_col, cnt)
    call counting_order(i, nrow, by_row, cnt, by_col)       ! cnt(r) .. cnt(r+1)-1 : triplets of row r
    a%nrow = nrow; a%ncol = ncol
    allocate(a%ptr(nrow + 1), col(n), val(n))
    nz = 0
    do r = 1, nrow
       a%ptr(r) = nz + 1
       do k = cnt(r), cnt(r+1) - 1
          t = by_row(k)
          if (nz >= a%ptr(r)) then
             if (col(nz) == j(t)) then
                val(nz) = val(nz) + v(t)
                cycle
             end if
          end if
          nz = nz + 1
          col(nz) = j(t); val(nz) = v(t)
       end do
    end do
    a%ptr(nrow + 1) = nz + 1
    allocate(a%col(nz), a%val(nz))
    do k = 1, nz
       a%col(k) = col(k); a%val(k) = val(k)
    end do
  end subroutine csr_from_triplets

  !> Stable order of key (1..nkey), optionally composed after an earlier order.
  pure subroutine counting_order(key, nkey, order, start, prior)
    integer(i4), intent(in)  :: key(:)
    integer, intent(in)      :: nkey
    integer(i8), intent(out) :: order(:)
    integer(i8), allocatable, intent(out) :: start(:)
    integer(i8), intent(in), optional :: prior(:)
    integer(i8), allocatable :: next(:)
    integer(i8) :: k, t
    integer :: r
    allocate(start(nkey + 1), source=0_i8)
    do k = 1, size(key, kind=i8)
       start(key(k) + 1) = start(key(k) + 1) + 1
    end do
    start(1) = 1
    do r = 1, nkey
       start(r + 1) = start(r + 1) + start(r)
    end do
    allocate(next, source=start)
    do k = 1, size(key, kind=i8)
       t = k
       if (present(prior)) t = prior(k)
       order(next(key(t))) = t
       next(key(t)) = next(key(t)) + 1
    end do
  end subroutine counting_order

  subroutine csr_apply(self, x, y)
    class(csr_matrix), intent(in) :: self
    real(dp), contiguous, intent(in)  :: x(:)
    real(dp), contiguous, intent(out) :: y(:)
    call csr_product(self%nrow, self%ptr, self%col, self%val, x, y)
  end subroutine csr_apply

  !> Monomorphic kernel on plain arrays: no descriptors or type tags inside the loop.
  subroutine csr_product(nrow, ptr, col, val, x, y)
    integer, intent(in) :: nrow
    integer(i8), intent(in) :: ptr(nrow + 1)
    integer(i4), intent(in) :: col(*)
    real(dp), intent(in)  :: val(*), x(*)
    real(dp), intent(out) :: y(nrow)
    integer :: r
    integer(i8) :: k
    real(dp) :: s
    !$omp parallel do private(k, s) schedule(static) if(nrow >= 4096)
    do r = 1, nrow
       s = 0.0_dp
       !$omp simd reduction(+:s)
       do k = ptr(r), ptr(r+1) - 1
          s = s + val(k)*x(col(k))
       end do
       y(r) = s
    end do
  end subroutine csr_product

  pure function csr_diagonal(a) result(d)
    type(csr_matrix), intent(in) :: a
    real(dp), allocatable :: d(:)
    integer :: r
    integer(i8) :: k
    allocate(d(a%nrow), source=0.0_dp)
    do r = 1, a%nrow
       do k = a%ptr(r), a%ptr(r+1) - 1
          if (a%col(k) == r) d(r) = a%val(k)
       end do
    end do
  end function csr_diagonal

  !> Fix x(i) = value(i) where fixed(i), by symmetric elimination: a symmetric positive
  !> definite matrix stays so. The fixed rows become the identity.
  pure subroutine csr_impose_dirichlet(a, b, fixed, value)
    type(csr_matrix), intent(inout) :: a
    real(dp), intent(inout) :: b(:)
    logical, intent(in)     :: fixed(:)
    real(dp), intent(in)    :: value(:)
    integer :: r, c
    integer(i8) :: k
    do r = 1, a%nrow
       do k = a%ptr(r), a%ptr(r+1) - 1
          c = a%col(k)
          if (.not. fixed(r) .and. fixed(c)) b(r) = b(r) - a%val(k)*value(c)
          if (fixed(r) .or. fixed(c)) a%val(k) = merge(1.0_dp, 0.0_dp, r == c)
       end do
       if (fixed(r)) b(r) = value(r)
    end do
  end subroutine csr_impose_dirichlet
end module fc_sparse
