! File   : rictcmp_main.f90
! Author : Sandeep Koranne (C) 2026. All rights reserved.
! Purpose: Differential test of the two any-angle Boolean kernels on one input:
!            TRAP  TrapBooleanPolygons (snap rounding + banded scan-line sweep)
!            RICT  RictBooleanPolygons (snap rounding + randomized incremental trapezoidal map)
!          Both see the same snapped fragments, so their canonical trapezoid sets must be
!          identical (bit for bit) for every op. Reports per op: counts, order-independent
!          digests, exact area2, equality; and the RICT build statistics.
!
!   RICTCMP.exe IN.(oas|gds) LA/DA LB/DB [-ops OR,AND,NOT,XOR,BNOTA,A,B] [-seeds K] [-rict-only]
!                [-trap-only]
! -seeds K runs RICT with K different insertion orders (the map, hence the result, must not
! depend on the order). Exit status: number of mismatching (op, seed) pairs (capped at 125).
program rictcmp_main
  use, intrinsic :: iso_fortran_env, only: int32, int64, real64, output_unit
  use, intrinsic :: iso_c_binding
  use omp_lib
  use WideIntModule
  use TrapezoidModule
  use TrapMergeModule
  use RictModule
  implicit none

  interface
     function ldb_polys_load(path, nsel, layers, dts, err, errsz) result(h) bind(c, name='ldb_polys_load')
       import :: c_ptr, c_char, c_int, c_size_t
       character(kind=c_char), intent(in) :: path(*)
       integer(c_int), value :: nsel
       integer(c_int), intent(in) :: layers(*), dts(*)
       character(kind=c_char), intent(inout) :: err(*)
       integer(c_size_t), value :: errsz
       type(c_ptr) :: h
     end function ldb_polys_load
     function ldb_polys_count(h, k, nvert) result(n) bind(c, name='ldb_polys_count')
       import :: c_ptr, c_int, c_int64_t
       type(c_ptr), value :: h
       integer(c_int), value :: k
       integer(c_int64_t), intent(out) :: nvert
       integer(c_int64_t) :: n
     end function ldb_polys_count
     subroutine ldb_polys_get(h, k, poff, xs, ys) bind(c, name='ldb_polys_get')
       import :: c_ptr, c_int, c_int64_t
       type(c_ptr), value :: h
       integer(c_int), value :: k
       integer(c_int64_t), intent(out) :: poff(*), xs(*), ys(*)
     end subroutine ldb_polys_get
     subroutine ldb_polys_free(h) bind(c, name='ldb_polys_free')
       import :: c_ptr
       type(c_ptr), value :: h
     end subroutine ldb_polys_free
  end interface

  character(len=4096) :: fin, arg, opsarg
  character(kind=c_char) :: err(1024)
  character(len=8) :: opn(16), tok
  integer(int32) :: ops(16)
  integer(c_int) :: lay(2), dt(2)
  integer :: nargs, i, k, nin, ios, slash, nops, p0, p1, nseed, sd, status, bad
  logical :: rict_only, trap_only, same
  type(c_ptr) :: hp
  integer(int64) :: npA, npB, nvA, nvB, j
  integer(int64), allocatable :: poffA(:), pxA(:), pyA(:), poffB(:), pxB(:), pyB(:)
  type(TrapList), allocatable :: rt(:), rr(:)
  type(TrapMergeStats) :: st
  type(RictStats) :: rs
  type(i128) :: a2t, a2r
  logical :: isint
  real(real64) :: t0, tt, tr

  nargs = command_argument_count()
  if (nargs < 3) then
     write(*, '(a)') 'usage: RICTCMP.exe IN LA/DA LB/DB [-ops OR,AND,NOT,XOR,BNOTA,A,B] [-seeds K] [-rict-only] [-trap-only]'
     stop 1
  end if
  call get_command_argument(1, fin)
  opsarg = 'OR,AND,NOT,XOR,BNOTA'; nseed = 1; nin = 0; rict_only = .false.; trap_only = .false.
  i = 2
  do while (i <= nargs)
     call get_command_argument(i, arg)
     select case (trim(arg))
     case ('-ops');  i = i + 1; call get_command_argument(i, opsarg)
     case ('-seeds'); i = i + 1; call get_command_argument(i, arg); read(arg, *) nseed
     case ('-rict-only'); rict_only = .true.
     case ('-trap-only'); trap_only = .true.
     case default
        slash = index(arg, '/')
        if (slash == 0) slash = index(arg, ':')
        nin = nin + 1
        if (nin > 2 .or. slash == 0) stop 'RICTCMP: two layers L/D expected'
        read(arg(1:slash - 1), *, iostat=ios) lay(nin)
        read(arg(slash + 1:), *, iostat=ios) dt(nin)
     end select
     i = i + 1
  end do
  if (nin /= 2) stop 'RICTCMP: two layers L/D expected'
  nops = 0; p0 = 1
  do
     p1 = index(opsarg(p0:), ',')
     if (p1 == 0) then
        tok = opsarg(p0:len_trim(opsarg))
     else
        tok = opsarg(p0:p0 + p1 - 2)
     end if
     nops = nops + 1; opn(nops) = tok
     select case (trim(tok))
     case ('OR');    ops(nops) = TOP_OR
     case ('AND');   ops(nops) = TOP_AND
     case ('NOT');   ops(nops) = TOP_NOT
     case ('XOR');   ops(nops) = TOP_XOR
     case ('BNOTA'); ops(nops) = TOP_BNOTA
     case ('A');     ops(nops) = TOP_A
     case ('B');     ops(nops) = TOP_B
     case default
        write(*, '(a)') 'RICTCMP: unknown op '//trim(tok); stop 1
     end select
     if (p1 == 0) exit
     p0 = p0 + p1
  end do
  err = c_null_char
  hp = ldb_polys_load(trim(fin)//c_null_char, 2_c_int, lay, dt, err, int(size(err), c_size_t))
  if (.not. c_associated(hp)) then
     write(*, '(a)') 'RICTCMP: cannot open '//trim(fin); stop 1
  end if
  npA = ldb_polys_count(hp, 0_c_int, nvA)
  allocate(poffA(npA + 1), pxA(max(nvA, 1_int64)), pyA(max(nvA, 1_int64)))
  call ldb_polys_get(hp, 0_c_int, poffA, pxA, pyA)
  npB = ldb_polys_count(hp, 1_c_int, nvB)
  allocate(poffB(npB + 1), pxB(max(nvB, 1_int64)), pyB(max(nvB, 1_int64)))
  call ldb_polys_get(hp, 1_c_int, poffB, pxB, pyB)
  call ldb_polys_free(hp)
  write(*, '(a,a,4(a,i0),a,i0)') 'RICTCMP file=', trim(fin), ' A=', lay(1), '/', dt(1), ' B=', lay(2), '/', dt(2), &
       ' threads=', omp_get_max_threads()
  flush(output_unit)
  allocate(rt(nops), rr(nops))
  bad = 0
  tt = 0
  if (.not. rict_only) then
     st = TrapMergeStats()
     t0 = omp_get_wtime()
     call TrapBooleanPolygons(npA, poffA, pxA, pyA, npB, poffB, pxB, pyB, nops, ops, rt, st, status)
     tt = omp_get_wtime() - t0
     if (status /= 0) then
        write(*, '(a,i0)') 'RICTCMP trap status=', status; stop 1
     end if
     write(*, '(a,a,a,f0.3)') 'RICTCMP trap ', trim(TrapMergeStatsLine(st)), ' t=', tt
     flush(output_unit)
     do k = 1, nops
        call trap_sort(rt(k)%t, rt(k)%n)
     end do
  end if
  if (trap_only) then
     do k = 1, nops
        call report(k, rt(k), rt(k), .true.)
     end do
     stop
  end if
  do sd = 1, nseed
     st = TrapMergeStats(); rs = RictStats()
     t0 = omp_get_wtime()
     call RictBooleanPolygons(npA, poffA, pxA, pyA, npB, poffB, pxB, pyB, nops, ops, rr, st, rs, status, &
          int(sd - 1, int64)*7919_int64)
     tr = omp_get_wtime() - t0
     if (status /= 0) then
        write(*, '(a,i0)') 'RICTCMP rict status=', status; stop 1
     end if
     write(*, '(a,i0,a,a,a,f0.3,a,f0.3)') 'RICTCMP seed=', sd, ' ', trim(RictStatsLine(rs)), ' t=', tr, ' t_trap=', tt
     flush(output_unit)
     if (rs%anomalies /= 0) bad = bad + 1
     do k = 1, nops
        call trap_sort(rr(k)%t, rr(k)%n)
        if (rict_only) then
           call report(k, rr(k), rr(k), .true.)
           cycle
        end if
        same = rt(k)%n == rr(k)%n
        if (same) then
           do j = 1, rt(k)%n
              if (.not. trap_equal(rt(k)%t(j), rr(k)%t(j))) then
                 same = .false.; exit
              end if
           end do
        end if
        call report(k, rt(k), rr(k), same)
        if (.not. same) bad = bad + 1
     end do
  end do
  write(*, '(a,i0)') 'RICTCMP RESULT mismatches=', bad
  if (bad > 0) stop min(bad, 125)
contains
  subroutine report(k, a, b, same)
    integer, intent(in) :: k
    type(TrapList), intent(in) :: a, b
    logical, intent(in) :: same
    integer(int64) :: hs1, hx1, hs2, hx2
    call digest(a, hs1, hx1); call digest(b, hs2, hx2)
    call trap_area2(a%t, a%n, a2t, isint)
    call trap_area2(b%t, b%n, a2r, isint)
    write(*, '(a,a,a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a,a,a,a,a,l1)') 'RICTCMP op=', trim(opn(k)), &
         ' trap_n=', a%n, ' rict_n=', b%n, ' trap_hsum=', hs1, ' rict_hsum=', hs2, ' trap_hxor=', hx1, &
         ' rict_hxor=', hx2, ' trap_area2=', trim(i128_str(a2t)), ' rict_area2=', trim(i128_str(a2r)), &
         ' equal=', same
  end subroutine report
  subroutine digest(a, hs, hx)
    type(TrapList), intent(in) :: a
    integer(int64), intent(out) :: hs, hx
    integer(int64) :: jj, h
    hs = 0; hx = 0
    do jj = 1, a%n
       h = trap_hash(a%t(jj))
       hs = hs + h; hx = ieor(hx, h)
    end do
  end subroutine digest
  function i128_str(a) result(s)
    type(i128), intent(in) :: a
    character(len=48) :: s
    integer(int64) :: q, r
    type(i128) :: x
    character(len=48) :: buf
    integer :: p
    logical :: neg
    x = a; neg = i128_sign(a) < 0
    if (neg) x = i128_neg(a)
    buf = ''; p = 48
    do
       call i128_divmod(x, 10_int64, q, r)
       buf(p:p) = achar(48 + int(r)); p = p - 1
       x = i128_from_int64(q)
       if (q == 0) exit
    end do
    if (neg) then
       buf(p:p) = '-'; p = p - 1
    end if
    s = adjustl(buf(p + 1:48))
  end function i128_str
end program rictcmp_main
