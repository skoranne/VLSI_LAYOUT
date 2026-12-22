!> Kinds, status codes and constants shared by every component. Nothing else is global.
module fc_kinds
  use, intrinsic :: iso_fortran_env, only: sp => real32, dp => real64, i4 => int32, i8 => int64
  implicit none
  private
  public :: sp, dp, i4, i8

  !> Status codes. Library procedures return one of these; they never print and never stop.
  integer, parameter, public :: FC_OK            = 0
  integer, parameter, public :: FC_BAD_ARGUMENT  = 1
  integer, parameter, public :: FC_NOT_CONVERGED = 2
  integer, parameter, public :: FC_BREAKDOWN     = 3   !< e.g. CG on a matrix that is not positive definite

  real(dp), parameter, public :: PI = 3.141592653589793238462643383279502884_dp
end module fc_kinds
