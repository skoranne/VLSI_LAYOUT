! File   : trapcensus_main.f90
! Author : Sandeep Koranne (C) 2026. All rights reserved.
! Purpose: exact banded census of a rotated ARRAY design without flattening it (plan D2/D4).
!
!   TRAPCENSUS.exe LIB.oas CELL|- COLS ROWS GAP ROT LA/DA LB/DB [-G seam] [-m band_rows]
!                  [-o bands.jsonl] [-bands b0:b1] [-flat array.oas] [-tmp dir] [-mirror]
!
! The array is the one `decl arraydesign d = LIB.oas CELL c COLS .. ROWS .. GAP .. ROT ..` builds.
! For the layer pair (A, B) every band of band_rows seam rows runs BandRunOne (OR, AND, NOT, XOR,
! BNOTA, A, B jointly snapped with band-local snap rounding) and appends its BandResult to the
! jsonl file; bands already in the file are skipped (checkpoint/resume) and -bands restricts the
! run to a band range (cluster split). The census (sum over all bands in the file) is printed
! with the exact identities. -flat additionally writes the array as OASIS, flattens it with the
! ordinary loader and computes the one-pass seam Booleans: areas and cut digests must equal the
! census exactly (FLATCHECK), which validates the replicated extraction end to end.
program trapcensus
  use iso_fortran_env, only: int32, int64, real64
  use iso_c_binding
  use omp_lib
  use WideIntModule
  use TrapezoidModule
  use TrapMergeModule
  use ReplTrapModule
  implicit none
  character(len=1024) :: lib, cell, arg, outj, flatp, tmpd
  integer(int64) :: cols, rows, gap, seam, mrows, b0, b1, nb, b, lo, hi, H, ymin, ymax, done_n
  real(real64) :: angle, t0, tall
  integer :: mirror, i, nargs, status, ios, u, k
  integer(c_int) :: lays(2), dts(2)
  type(ReplDesign) :: D
  type(BandResult) :: R, Tot
  character(len=512) :: msg
  logical, allocatable :: done(:)
  logical :: ex, ok, memo = .false., patterns = .false.

  nargs = command_argument_count()
  if (nargs < 8) then
     write(*, '(a)') 'usage: TRAPCENSUS.exe LIB.oas CELL|- COLS ROWS GAP ROT LA/DA LB/DB [-G seam] [-m rows]'// &
          ' [-o bands.jsonl] [-bands b0:b1] [-flat array.oas] [-tmp dir] [-mirror]'
     stop 2
  end if
  call get_command_argument(1, lib); call get_command_argument(2, cell)
  call get_command_argument(3, arg); read(arg, *) cols
  call get_command_argument(4, arg); read(arg, *) rows
  call get_command_argument(5, arg); read(arg, *) gap
  call get_command_argument(6, arg); read(arg, *) angle
  call get_command_argument(7, arg); call parse_ld(arg, lays(1), dts(1))
  call get_command_argument(8, arg); call parse_ld(arg, lays(2), dts(2))
  seam = 65536; mrows = 4; outj = ''; flatp = ''; tmpd = '.'; mirror = 0; b0 = 0; b1 = huge(b1)
  i = 9
  do while (i <= nargs)
     call get_command_argument(i, arg)
     select case (trim(arg))
     case ('-G'); i = i + 1; call get_command_argument(i, arg); read(arg, *) seam
     case ('-m'); i = i + 1; call get_command_argument(i, arg); read(arg, *) mrows
     case ('-o'); i = i + 1; call get_command_argument(i, outj)
     case ('-flat'); i = i + 1; call get_command_argument(i, flatp)
     case ('-tmp'); i = i + 1; call get_command_argument(i, tmpd)
     case ('-mirror'); mirror = 1
     case ('-memo'); memo = .true.
     case ('-patterns'); patterns = .true.
     case ('-bands')
        i = i + 1; call get_command_argument(i, arg)
        k = index(arg, ':'); read(arg(1:k - 1), *) b0; read(arg(k + 1:), *) b1
     case default
        write(*, '(a,a)') 'TRAPCENSUS unknown option ', trim(arg); stop 2
     end select
     i = i + 1
  end do
  if (len_trim(outj) == 0) outj = trim(tmpd)//'/trapcensus_bands.jsonl'

  t0 = omp_get_wtime()
  call ReplLoad(lib, cell, cols, rows, 0_int64, 0_int64, gap, angle, mirror, 2, lays, dts, seam, &
                trim(tmpd)//'/trapcensus_leaf.oas', D, status, msg)
  if (status /= 0) then
     write(*, '(a,a)') 'TRAPCENSUS ERROR ', trim(msg); stop 2
  end if
  D%patterns = patterns
  if (memo) then
     call ReplMemoize(D, 4.0_real64, status)
     if (status /= 0) then
        write(*, '(a)') 'TRAPCENSUS ERROR -memo: instances are not disjoint (margin 4 dbu)'; stop 2
     end if
     write(*, '(a,i0,a)') 'TRAPCENSUS memo: ', D%nmemo, ' disjoint instances, bands run on the leaf'
  end if
  ymin = D%ymin; ymax = D%ymax
  H = max(1_int64, mrows) * seam
  lo = ymin - modulo(ymin, seam)
  nb = (ymax - lo + H - 1) / H
  if (nb * H + lo <= ymax) nb = nb + 1
  write(*, '(a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a,f0.2,a)') 'TRAPCENSUS leaf polys A=', D%leaf(1)%np, &
       ' B=', D%leaf(2)%np, ' verts=', D%leaf(1)%nv + D%leaf(2)%nv, ' instances=', D%ninst, &
       ' rows=', ymin, '..', ymax, ' bands=', nb, ' G=', seam, ' load_s=', omp_get_wtime() - t0, ''
  write(*, '(a,f0.3,a)') 'TRAPCENSUS leaf memory ', &
       real(sum([(8*D%leaf(k)%nv + 16*D%leaf(k)%np + 4*size(D%leaf(k)%bid, kind=int64), k = 1, 2)]), real64) / 1e9, ' GB'

  ! checkpoint: bands already in the jsonl
  allocate(done(0:nb - 1)); done = .false.
  inquire(file=trim(outj), exist=ex)
  done_n = 0
  if (ex) then
     open(newunit=u, file=trim(outj), status='old', action='read')
     do
        read(u, '(a)', iostat=ios) msg
        if (ios /= 0) exit
        call BandResultParse(msg, R, ok)
        if (ok .and. R%band >= 0 .and. R%band < nb) then
           done(R%band) = .true.; done_n = done_n + 1
        end if
     end do
     close(u)
  end if
  open(newunit=u, file=trim(outj), position='append', action='write')
  tall = omp_get_wtime()
  do b = max(0_int64, b0), min(nb - 1, b1)
     if (done(b)) cycle
     call BandRunOne(D, 1, 2, b, lo + b*H, lo + (b + 1)*H, R)
     write(u, '(a)') trim(BandResultLine(R))
     flush(u)
     write(*, '(a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a,f0.2,a)') 'TRAPCENSUS band ', b, '/', nb, ' inst=', R%ninst, &
          ' edges=', R%edges, ' OR=', R%n(1), ' status=', R%status, ' (', R%secs, ' s)'
  end do
  close(u)
  tall = omp_get_wtime() - tall

  ! census = sum of every band in the file
  call census_from_file(trim(outj), nb, Tot, done_n)
  write(*, '(a,i0,a,i0,a,f0.1,a)') 'CENSUS bands=', done_n, '/', nb, ' run_s=', tall, ''
  do k = 1, K_BAND_NOPS
     write(*, '(a,a,a,i0,a,es24.16,a,i0,a,i0,a,i0,a,i0)') 'CENSUS op=', trim(BAND_OPNAME(k)), ' n=', Tot%n(k), &
          ' area2=', i128_to_real64(Tot%a2(k)), ' a2hi=', Tot%a2(k)%hi, ' a2lo=', Tot%a2(k)%lo, &
          ' hsum=', Tot%hsum(k), ' hxor=', Tot%hxor(k)
  end do
  write(*, '(a,a,a,i0,a,i0)') 'CENSUS identities ', trim(merge('PASS', 'FAIL', Tot%status == 0)), &
       ' status=', Tot%status, ' anomalies=', Tot%anomalies
  status = Tot%status
  if (done_n == nb .and. len_trim(flatp) > 0 .and. .not. memo .and. .not. patterns) call flat_check(status)
  if (status /= 0) stop 1

contains

  subroutine parse_ld(s, l, d)
    character(len=*), intent(in) :: s
    integer(c_int), intent(out) :: l, d
    integer :: j
    j = index(s, '/')
    read(s(1:j - 1), *) l; read(s(j + 1:), *) d
  end subroutine parse_ld


  subroutine census_from_file(path, nband, T, ndone)
    character(len=*), intent(in) :: path
    integer(int64), intent(in) :: nband
    type(BandResult), intent(out) :: T
    integer(int64), intent(out) :: ndone
    type(BandResult) :: Rr
    logical, allocatable :: seen(:)
    integer :: uu, ist, kk
    character(len=4096) :: line
    logical :: okk
    allocate(seen(0:nband - 1)); seen = .false.
    do kk = 1, K_BAND_NOPS
       T%a2(kk) = i128_from_int64(0_int64)
    end do
    ndone = 0
    open(newunit=uu, file=path, status='old', action='read')
    do
       read(uu, '(a)', iostat=ist) line
       if (ist /= 0) exit
       call BandResultParse(line, Rr, okk)
       if (.not. okk) cycle
       if (Rr%band < 0 .or. Rr%band >= nband) cycle
       if (seen(Rr%band)) cycle                       ! a re-run band counts once
       seen(Rr%band) = .true.; ndone = ndone + 1
       call BandResultAdd(T, Rr)
    end do
    close(uu)
  end subroutine census_from_file

  !> One-pass reference on the flattened array file (small arrays only).
  subroutine flat_check(stt)
    integer, intent(inout) :: stt
    interface
       integer(c_int) function ldb_array_write(libp, cellp, outp, top, c, r, sx, sy, g, ang, &
            ox, oy, mir, ext, info, err, errsz) bind(c, name='ldb_array_write')
         import :: c_char, c_int, c_int64_t, c_double, c_size_t
         character(kind=c_char), intent(in) :: libp(*), cellp(*), outp(*), top(*)
         integer(c_int64_t), value :: c, r, sx, sy, g
         real(c_double), value :: ang
         integer(c_int64_t), value :: ox, oy
         integer(c_int), value :: mir
         integer(c_int64_t), intent(out) :: ext(4), info(5)
         character(kind=c_char), intent(inout) :: err(*)
         integer(c_size_t), value :: errsz
       end function ldb_array_write
       function ldb_polys_load2(path, nlibs, libs, nsel, layers, dtsx, win, err, errsz) result(h) &
            bind(c, name='ldb_polys_load2')
         import :: c_ptr, c_char, c_int, c_size_t
         character(kind=c_char), intent(in) :: path(*)
         integer(c_int), value :: nlibs
         type(c_ptr), intent(in) :: libs(*)
         integer(c_int), value :: nsel
         integer(c_int), intent(in) :: layers(*), dtsx(*)
         type(c_ptr), value :: win
         character(kind=c_char), intent(inout) :: err(*)
         integer(c_size_t), value :: errsz
         type(c_ptr) :: h
       end function ldb_polys_load2
       function ldb_polys_count(h, kk, nvert) result(n) bind(c, name='ldb_polys_count')
         import :: c_ptr, c_int, c_int64_t
         type(c_ptr), value :: h
         integer(c_int), value :: kk
         integer(c_int64_t), intent(out) :: nvert
         integer(c_int64_t) :: n
       end function ldb_polys_count
       subroutine ldb_polys_get(h, kk, poff, xs, ys) bind(c, name='ldb_polys_get')
         import :: c_ptr, c_int, c_int64_t
         type(c_ptr), value :: h
         integer(c_int), value :: kk
         integer(c_int64_t), intent(out) :: poff(*), xs(*), ys(*)
       end subroutine ldb_polys_get
       subroutine ldb_polys_free(h) bind(c, name='ldb_polys_free')
         import :: c_ptr
         type(c_ptr), value :: h
       end subroutine ldb_polys_free
    end interface
    character(kind=c_char) :: err(512)
    character(kind=c_char, len=:), allocatable, target :: libz
    type(c_ptr) :: libs(1), h
    integer(c_int64_t) :: ext(4), info(5), nvA, nvB, npA, npB
    integer(c_int64_t), allocatable :: poA(:), xA(:), yA(:), poB(:), xB(:), yB(:)
    type(TrapList) :: res(K_BAND_NOPS)
    type(TrapMergeStats) :: st
    type(i128) :: a2
    integer(int64) :: hs, hx
    integer :: rc, kk, st2, nbad
    logical :: isint
    err = c_null_char
    rc = ldb_array_write(trim(lib)//c_null_char, trim(cell)//c_null_char, trim(flatp)//c_null_char, &
                         'CENSUS_ARRAY'//c_null_char, cols, rows, 0_c_int64_t, 0_c_int64_t, gap, &
                         real(angle, c_double), 0_c_int64_t, 0_c_int64_t, int(mirror, c_int), ext, info, err, &
                         size(err, kind=c_size_t))
    if (rc /= 0) then
       write(*, '(a)') 'FLATCHECK ERROR array write'; stt = max(stt, 4); return
    end if
    libz = trim(lib)//c_null_char
    libs(1) = c_loc(libz)
    h = ldb_polys_load2(trim(flatp)//c_null_char, 1_c_int, libs, 2_c_int, lays, dts, c_null_ptr, err, &
                        size(err, kind=c_size_t))
    if (.not. c_associated(h)) then
       write(*, '(a)') 'FLATCHECK ERROR load'; stt = max(stt, 4); return
    end if
    npA = ldb_polys_count(h, 0_c_int, nvA); npB = ldb_polys_count(h, 1_c_int, nvB)
    allocate(poA(npA + 1), xA(max(nvA, 1_int64)), yA(max(nvA, 1_int64)))
    allocate(poB(npB + 1), xB(max(nvB, 1_int64)), yB(max(nvB, 1_int64)))
    call ldb_polys_get(h, 0_c_int, poA, xA, yA); call ldb_polys_get(h, 1_c_int, poB, xB, yB)
    call ldb_polys_free(h)
    st = TrapMergeStats()
    call TrapBooleanPolygons(npA, poA, xA, yA, npB, poB, xB, yB, K_BAND_NOPS, BAND_OPS, res, st, st2, seam=seam)
    nbad = 0
    do kk = 1, K_BAND_NOPS
       a2 = i128_from_int64(0_int64); hs = 0; hx = 0
       if (res(kk)%n > 0) then
          call trap_area2(res(kk)%t, res(kk)%n, a2, isint)
          call TrapCutDigest(res(kk)%t, res(kk)%n, seam, hs, hx)
       end if
       ok = i128_cmp(a2, Tot%a2(kk)) == 0 .and. hs == Tot%hsum(kk) .and. hx == Tot%hxor(kk)
       if (.not. ok) nbad = nbad + 1
       write(*, '(a,a,a,a,a,i0,a,es24.16)') 'FLATCHECK op=', trim(BAND_OPNAME(kk)), ' ', &
            trim(merge('PASS', 'FAIL', ok)), ' flat_n=', res(kk)%n, ' area2=', i128_to_real64(a2)
    end do
    write(*, '(a,a,a,i0,a,i0)') 'FLATCHECK ', trim(merge('PASS', 'FAIL', nbad == 0 .and. st2 == 0)), &
         ' polys=', npA + npB, ' status=', st2
    if (nbad /= 0 .or. st2 /= 0) stt = max(stt, 5)
  end subroutine flat_check

end program trapcensus
