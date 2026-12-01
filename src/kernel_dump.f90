! File    : kernel_dump.f90
! Purpose : MAGPARSER_DUMP_KERNEL_INPUTS=<dir> writes the inputs of the hot kernels (largest calls
!           first come, up to MAGPARSER_DUMP_MAX per kernel, default 3, inputs >= 1M items) as
!           raw stream files that bench_kernels.exe replays:
!             <dir>/cc_<k>.bin  : n, ne, edges(2,ne)                         (PNum components)
!             <dir>/not_<k>.bin : nnodes, nB, root, nA, nodes, boxesB, boxesA (box NOT)
module KernelDumpModule
  use, intrinsic :: iso_fortran_env, only: int64
  use GeometryModule, only: Box
  use RTreeBuilder, only: RTreeNode
  implicit none
  private
  public :: dump_cc_input, dump_not_input
  integer, save :: n_cc = 0, n_not = 0, max_dumps = -1
  character(len=512), save :: ddir = ''
contains
  logical function dump_on(cnt)
    integer, intent(in) :: cnt
    integer :: l, st
    character(len=16) :: v
    if (max_dumps < 0) then
       max_dumps = 0
       call get_environment_variable('MAGPARSER_DUMP_KERNEL_INPUTS', ddir, length=l, status=st)
       if (st == 0 .and. l > 0) then
          max_dumps = 3
          call get_environment_variable('MAGPARSER_DUMP_MAX', v, length=l, status=st)
          if (st == 0 .and. l > 0) read(v, *, iostat=st) max_dumps
       end if
    end if
    dump_on = (cnt < max_dumps)
  end function dump_on

  subroutine dump_cc_input(n, ne, edges)
    integer(int64), intent(in) :: n, ne
    integer(int64), intent(in) :: edges(:,:)
    integer :: u
    character(len=600) :: fn
    if (ne < 1000000_int64) return
    if (.not. dump_on(n_cc)) return
    n_cc = n_cc + 1
    write(fn, '(A,A,I0,A)') trim(ddir), '/cc_', n_cc, '.bin'
    open(newunit=u, file=trim(fn), access='stream', form='unformatted', status='replace')
    write(u) n, ne
    write(u) edges(1:2, 1:ne)
    close(u)
    write(*, '(A,A,A,I0,A,I0)') 'INFO: dumped ', trim(fn), ' n=', n, ' edges=', ne
  end subroutine dump_cc_input

  subroutine dump_not_input(nodes, nnodes, bB, nB, root, bA, nA)
    integer(int64), intent(in) :: nnodes, nB, root, nA
    type(RTreeNode), intent(in) :: nodes(nnodes)
    type(Box), intent(in) :: bB(nB), bA(nA)
    integer :: u
    character(len=600) :: fn
    if (nA < 1000000_int64) return
    if (.not. dump_on(n_not)) return
    n_not = n_not + 1
    write(fn, '(A,A,I0,A)') trim(ddir), '/not_', n_not, '.bin'
    open(newunit=u, file=trim(fn), access='stream', form='unformatted', status='replace')
    write(u) nnodes, nB, root, nA
    write(u) nodes, bB, bA
    close(u)
    write(*, '(A,A,A,I0,A,I0)') 'INFO: dumped ', trim(fn), ' nA=', nA, ' nB=', nB
  end subroutine dump_not_input
end module KernelDumpModule
