! File   : trapfig_main.f90
! Author : Sandeep Koranne (C) 2026. All rights reserved.
! Purpose: TRAPFIG.exe - dumps every intermediate stage of the any-angle Boolean pipeline
!          (TrapMergeModule) for two small operand sets, as plain text for the figures of the
!          any-angle engine guide (docs/anyangle/figs/make_figs.py). Not a production tool.
!
!   TRAPFIG.exe polys.txt [seam]                       polygons from text:
!        "P <A|B> <nv>" followed by nv lines "x y" (integer dbu, any orientation)
!   TRAPFIG.exe IN.oas LA/DA LB/DB x0 y0 x1 y1 [seam]   polygons of two layers whose bounding
!        boxes meet the window (exact any-angle reader, ldb_polys_load)
!
! Output (stdout), one record per line:
!   PA|PB <i> <x> <y>          input vertex of polygon i of operand A|B
!   E  x1 y1 x2 y2 wa wb        oriented input edge (y1 < y2; horizontal edges skipped), winding
!   F  x1 y1 x2 y2 wa wb        snap-rounded fragment (y1 <= y2), winding contribution
!   T  <op> y1 y2 l.ax l.k l.dx l.dy r.ax r.k r.dx r.dy     result trapezoid, one-pass
!   S  <op> ...                 the same with seam rows every `seam` dbu (if seam > 0)
!   STAT key value              pipeline statistics
program trapfig_main
  use, intrinsic :: iso_fortran_env, only: int32, int64
  use, intrinsic :: iso_c_binding
  use TrapezoidModule
  use TrapMergeModule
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

  integer(int32), parameter :: OPS(5) = [TOP_OR, TOP_AND, TOP_NOT, TOP_XOR, TOP_BNOTA]
  character(len=5), parameter :: OPN(5) = ['OR   ', 'AND  ', 'NOT  ', 'XOR  ', 'BNOTA']
  integer(int64), allocatable :: poffA(:), pxA(:), pyA(:), poffB(:), pxB(:), pyB(:)
  integer(int64) :: npA, npB, seam, i
  character(len=1024) :: a1, a
  type(FragSet) :: EA, EB, E, F
  type(TrapMergeStats) :: st
  type(TrapList) :: res(5)
  integer :: status, st2, k, na

  na = command_argument_count()
  if (na < 1) then
     write(*, '(a)') 'usage: TRAPFIG.exe polys.txt [seam] | IN.oas LA/DA LB/DB x0 y0 x1 y1 [seam]'
     stop 1
  end if
  call get_command_argument(1, a1)
  seam = 0
  if (index(a1, '.oas') > 0 .or. index(a1, '.gds') > 0) then
     call load_oasis(trim(a1))
     if (na >= 8) then
        call get_command_argument(8, a); read(a, *) seam
     end if
  else
     call load_text(trim(a1))
     if (na >= 2) then
        call get_command_argument(2, a); read(a, *) seam
     end if
  end if
  call dump_polys('PA', npA, poffA, pxA, pyA)
  call dump_polys('PB', npB, poffB, pxB, pyB)

  ! stage 1-2: oriented edges with packed winding, joint snap rounding of A and B
  call TrapBuildEdges(npA, poffA, pxA, pyA, EA, status)
  call TrapBuildEdges(npB, poffB, pxB, pyB, EB, st2)
  if (status /= 0 .or. st2 /= 0) error stop 'TRAPFIG: coordinate out of range'
  call TrapConcatEdges(EA, EB, E)
  call dump_set('E', E)
  call TrapSnapRound(E, F, st)
  call dump_set('F', F)
  write(*, '(a,i0)') 'STAT edges ', E%n
  write(*, '(a,i0)') 'STAT crossings ', st%crossings
  write(*, '(a,i0)') 'STAT hot_pixels ', st%hot_pixels
  write(*, '(a,i0)') 'STAT fragments ', F%n

  ! stage 3-4: predicate sweeps -> canonical trapezoids (one pass, then with seam rows)
  st = TrapMergeStats()
  call TrapBooleanPolygons(npA, poffA, pxA, pyA, npB, poffB, pxB, pyB, 5, OPS, res, st, status)
  do k = 1, 5
     call dump_traps('T', OPN(k), res(k))
  end do
  if (seam > 0) then
     st = TrapMergeStats()
     call TrapBooleanPolygons(npA, poffA, pxA, pyA, npB, poffB, pxB, pyB, 5, OPS, res, st, status, seam=seam)
     do k = 1, 5
        call dump_traps('S', OPN(k), res(k))
     end do
     write(*, '(a,i0)') 'STAT seam ', seam
  end if

contains

  subroutine load_text(path)
    character(len=*), intent(in) :: path
    integer :: u, ios, nv, j
    character(len=1) :: lay
    character(len=8) :: tag
    integer(int64) :: x, y
    integer(int64), allocatable :: tx(:), ty(:), toff(:), tl(:)
    integer(int64) :: np, nvt
    allocate(tx(0), ty(0), toff(1), tl(0))
    toff(1) = 1; np = 0; nvt = 0
    open(newunit=u, file=path, status='old', action='read')
    do
       read(u, *, iostat=ios) tag, lay, nv
       if (ios /= 0) exit
       if (tag /= 'P') cycle
       do j = 1, nv
          read(u, *) x, y
          tx = [tx, x]; ty = [ty, y]
       end do
       np = np + 1; nvt = nvt + nv
       toff = [toff, nvt + 1]
       tl = [tl, merge(0_int64, 1_int64, lay == 'A')]
    end do
    close(u)
    call split(0_int64, np, toff, tx, ty, tl, npA, poffA, pxA, pyA)
    call split(1_int64, np, toff, tx, ty, tl, npB, poffB, pxB, pyB)
  end subroutine load_text

  subroutine split(which, np, toff, tx, ty, tl, n, poff, px, py)
    integer(int64), intent(in) :: which, np, toff(:), tx(:), ty(:), tl(:)
    integer(int64), intent(out) :: n
    integer(int64), allocatable, intent(out) :: poff(:), px(:), py(:)
    integer(int64) :: i, m
    n = count(tl(1:np) == which)
    allocate(poff(n + 1)); poff(1) = 1
    m = 0
    do i = 1, np
       if (tl(i) == which) m = m + (toff(i + 1) - toff(i))
    end do
    allocate(px(max(m, 1_int64)), py(max(m, 1_int64)))
    n = 0; m = 0
    do i = 1, np
       if (tl(i) /= which) cycle
       px(m + 1:m + toff(i + 1) - toff(i)) = tx(toff(i):toff(i + 1) - 1)
       py(m + 1:m + toff(i + 1) - toff(i)) = ty(toff(i):toff(i + 1) - 1)
       m = m + (toff(i + 1) - toff(i))
       n = n + 1; poff(n + 1) = m + 1
    end do
  end subroutine split

  subroutine load_oasis(path)
    character(len=*), intent(in) :: path
    integer(c_int) :: lays(2), dts(2)
    character(kind=c_char) :: err(512)
    type(c_ptr) :: h
    integer(int64) :: w(4), nvA, nvB, j
    integer :: p
    do j = 1, 2
       call get_command_argument(int(j) + 1, a)
       p = index(a, '/')
       read(a(1:p - 1), *) lays(j); read(a(p + 1:), *) dts(j)
    end do
    do j = 1, 4
       call get_command_argument(int(j) + 3, a); read(a, *) w(j)
    end do
    err = c_null_char
    h = ldb_polys_load(trim(path)//c_null_char, 2_c_int, lays, dts, err, 512_c_size_t)
    if (.not. c_associated(h)) error stop 'TRAPFIG: cannot read the layout'
    npA = ldb_polys_count(h, 0_c_int, nvA)
    allocate(poffA(npA + 1), pxA(max(nvA, 1_int64)), pyA(max(nvA, 1_int64)))
    call ldb_polys_get(h, 0_c_int, poffA, pxA, pyA)
    npB = ldb_polys_count(h, 1_c_int, nvB)
    allocate(poffB(npB + 1), pxB(max(nvB, 1_int64)), pyB(max(nvB, 1_int64)))
    call ldb_polys_get(h, 1_c_int, poffB, pxB, pyB)
    call ldb_polys_free(h)
    call window(npA, poffA, pxA, pyA, w)
    call window(npB, poffB, pxB, pyB, w)
  end subroutine load_oasis

  !> Keep the polygons whose bounding box meets the window w = (x0, y0, x1, y1).
  subroutine window(n, poff, px, py, w)
    integer(int64), intent(inout) :: n
    integer(int64), allocatable, intent(inout) :: poff(:), px(:), py(:)
    integer(int64), intent(in) :: w(4)
    integer(int64), allocatable :: qo(:), qx(:), qy(:)
    integer(int64) :: i, m, c, a0, b0
    allocate(qo(n + 1), qx(size(px)), qy(size(py)))
    qo(1) = 1; m = 0; c = 0
    do i = 1, n
       a0 = poff(i); b0 = poff(i + 1) - 1
       if (maxval(px(a0:b0)) < w(1) .or. minval(px(a0:b0)) > w(3) .or. &
           maxval(py(a0:b0)) < w(2) .or. minval(py(a0:b0)) > w(4)) cycle
       qx(m + 1:m + b0 - a0 + 1) = px(a0:b0); qy(m + 1:m + b0 - a0 + 1) = py(a0:b0)
       m = m + b0 - a0 + 1; c = c + 1; qo(c + 1) = m + 1
    end do
    n = c
    call move_alloc(qo, poff); call move_alloc(qx, px); call move_alloc(qy, py)
  end subroutine window

  subroutine dump_polys(tag, n, poff, px, py)
    character(len=*), intent(in) :: tag
    integer(int64), intent(in) :: n, poff(:), px(:), py(:)
    integer(int64) :: i, j
    do i = 1, n
       do j = poff(i), poff(i + 1) - 1
          write(*, '(a,3(1x,i0))') tag, i, px(j), py(j)
       end do
    end do
  end subroutine dump_polys

  subroutine dump_set(tag, S)
    character(len=*), intent(in) :: tag
    type(FragSet), intent(in) :: S
    integer(int64) :: i, wa, wb
    do i = 1, S%n
       call wunpack(S%w(i), wa, wb)
       write(*, '(a,6(1x,i0))') tag, S%x1(i), S%y1(i), S%x2(i), S%y2(i), wa, wb
    end do
  end subroutine dump_set

  subroutine dump_traps(tag, opn, R)
    character(len=*), intent(in) :: tag, opn
    type(TrapList), intent(in) :: R
    integer(int64) :: i
    do i = 1, R%n
       associate (t => R%t(i))
         write(*, '(a,1x,a,10(1x,i0))') tag, trim(opn), t%y1, t%y2, t%l%ax, t%l%k, t%l%dx, t%l%dy, &
              t%r%ax, t%r%k, t%r%dx, t%r%dy
       end associate
    end do
  end subroutine dump_traps

end program trapfig_main
