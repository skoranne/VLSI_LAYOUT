!> The one abstraction between discretisations and solvers: y = A x on real(dp) vectors.
!> The dynamic dispatch happens once per application, outside every hot loop.
module fc_operator
  use fc_kinds, only: dp
  implicit none
  private

  type, abstract, public :: linear_operator
   contains
     procedure(apply_i), deferred :: apply
  end type linear_operator

  abstract interface
     subroutine apply_i(self, x, y)
       import :: linear_operator, dp
       class(linear_operator), intent(in) :: self
       real(dp), contiguous, intent(in)  :: x(:)
       real(dp), contiguous, intent(out) :: y(:)
     end subroutine apply_i
  end interface
end module fc_operator
