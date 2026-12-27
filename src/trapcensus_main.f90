! File   : trapcensus_main.f90
! Author : Sandeep Koranne (C) 2026. All rights reserved.
! Purpose: exact banded census of a rotated ARRAY design without flattening it (plan D2/D4).
!
!   TRAPCENSUS.exe LIB.oas CELL|- COLS ROWS GAP ROT LA/DA LB/DB [-G seam] [-m band_rows]
!                  [-o bands.jsonl] [-bands b0:b1] [-flat array.oas] [-tmp dir] [-mirror]
!                  [-memo] [-patterns] [-store FILE|mem]
!
! -store materialises the census: every band's per-op result (global seams, no memo) is appended
! to a streaming content-deduplicated store per op (TrapDedupStream*, TRAP_DEDUP.md), with the
! array instances as the pattern frames. At the end each store is finished (with FILE also written
! to FILE.<op> and read back), its bytes and B/trap are reported, and every band is decoded from
! the store and its count, exact twice-area and seam-cut digest are recomputed and compared with
! the band's census values (STOREVERIFY PASS|FAIL). With -store, bands already in the jsonl are
! run again (the store needs their trapezoids).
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
  use TrapDedupModule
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
  logical :: ex, ok, memo = .false., patterns = .false., store = .false.
  character(len=1024) :: storep
  type(TrapDedupStream) :: Zs(K_BAND_NOPS)
  type(TrapList) :: keep(K_BAND_NOPS)
  type(BandResult), allocatable :: Rb(:)
  type(Trapezoid) :: dummy1(1)
  logical :: sop(K_BAND_NOPS)
  real(real64) :: tenc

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
     case ('-store'); i = i + 1; call get_command_argument(i, storep); store = .true.
     case ('-bands')
        i = i + 1; call get_command_argument(i, arg)
        k = index(arg, ':'); read(arg(1:k - 1), *) b0; read(arg(k + 1:), *) b1
     case default
        write(*, '(a,a)') 'TRAPCENSUS unknown option ', trim(arg); stop 2
     end select
     i = i + 1
  end do
  if (len_trim(outj) == 0) outj = trim(tmpd)//'/trapcensus_bands.jsonl'
  if (store .and. memo) then
     write(*, '(a)') 'TRAPCENSUS ERROR -store needs the global-seam census (not -memo)'; stop 2
  end if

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
       real(sum([(8*D%leaf(k)%nv + 16*D%leaf(k)%np + 4*size(D%leaf(k)%bid, kind=int64), k = 1, 2)]), real64) / 1.0e9_real64, ' GB'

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
  if (store) call store_init()
  open(newunit=u, file=trim(outj), position='append', action='write')
  tall = omp_get_wtime()
  tenc = 0
  do b = max(0_int64, b0), min(nb - 1, b1)
     if (done(b) .and. .not. store) cycle
     if (store) then
        call BandRunOne(D, 1, 2, b, lo + b*H, lo + (b + 1)*H, R, keep)
        call store_band(b, lo + b*H, R)
     else
        call BandRunOne(D, 1, 2, b, lo + b*H, lo + (b + 1)*H, R)
     end if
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
  if (store) call store_finish(status)
  if (status /= 0) stop 1

contains

  ! ------------------------------------------------------------------ -store

  subroutine store_init()
    real(real64) :: qx(4), qy(4)
    integer :: kk
    if (patterns) then
       sop = .false.; sop([2, 3, 5]) = .true.
    else
       sop = .true.
    end if
    call ReplFootprint(D, qx, qy)
    do kk = 1, K_BAND_NOPS
       if (sop(kk)) call TrapDedupStreamSetFrames(Zs(kk), D%ninst, D%ox, D%oy, qx, qy)
       if (sop(kk)) call TrapDedupStreamSetSeam(Zs(kk), seam)
    end do
    allocate(Rb(0:nb - 1))
    Rb(:)%band = -1
    write(*, '(a,a,a,i0,a)') 'STORE mode=', trim(storep), ' frames=', D%ninst, ' (array instances = pattern members)'
  end subroutine store_init

  subroutine store_band(bb, blo, Rr)
    integer(int64), intent(in) :: bb, blo
    type(BandResult), intent(in) :: Rr
    integer :: kk, st
    real(real64) :: t1
    integer(int64) :: mem
    Rb(bb) = Rr
    t1 = omp_get_wtime()
    mem = 0
    call ReplStoreAppend(Zs, keep, sop, blo, st)
    if (st /= 0) then
       write(*, '(a,i0)') 'STORE ERROR append status=', st; stop 1
    end if
    do kk = 1, K_BAND_NOPS
       if (sop(kk)) mem = mem + TrapDedupStreamMem(Zs(kk))
    end do
    t1 = omp_get_wtime() - t1; tenc = tenc + t1
    write(*, '(a,i0,a,i0,a,f0.3,a,f0.3,a,f0.3,a,f0.1,a,3(f0.2,a))') 'STORE band ', bb, ' traps=', &
         sum(Rr%n, mask=sop), ' enc_s=', t1, ' enc_Mtps=', real(sum(Rr%n, mask=sop), real64) / max(t1, 1.0e-9_real64) / 1.0e6_real64, &
         ' encoder_GB=', real(mem, real64) / 1.0e9_real64, ' rss_GB=', rss_gb('VmRSS:'), ' cum_cluster/dict/place_s=', &
         sum(Zs(:)%t_cluster), '/', sum(Zs(:)%t_dict), '/', sum(Zs(:)%t_place), ''
  end subroutine store_band

  !> /proc/self/status value (kB) of key, in GB.
  real(real64) function rss_gb(key)
    character(len=*), intent(in) :: key
    character(len=256) :: line
    integer :: uu, ist
    integer(int64) :: kb
    rss_gb = 0
    open(newunit=uu, file='/proc/self/status', action='read', status='old', iostat=ist)
    if (ist /= 0) return
    do
       read(uu, '(a)', iostat=ist) line
       if (ist /= 0) exit
       if (index(line, key) == 1) then
          read(line(len(key) + 1:), *, iostat=ist) kb
          if (ist == 0) rss_gb = real(kb, real64) / 1.0e6_real64
          exit
       end if
    end do
    close(uu)
  end function rss_gb

  subroutine store_finish(stt)
    integer, intent(inout) :: stt
    type(TrapDedup) :: S, S2
    type(TrapDedupView) :: V
    type(Trapezoid), allocatable :: tt(:)
    integer(int64) :: nn, bb, hs, hx, ntot, btot, nbad, nver, by_, nall
    type(i128) :: a2
    integer :: kk, st
    logical :: isint, okb
    real(real64) :: t1, tfin, topen, tdec, tchk, tc(4)
    character(len=1100) :: fn
    ntot = 0; btot = 0; nall = 0
    do kk = 1, K_BAND_NOPS
       if (.not. sop(kk)) cycle
       write(*, '(a,a,a,a)') 'STORE stream op=', trim(BAND_OPNAME(kk)), ' ', trim(TrapDedupStreamStatsLine(Zs(kk)))
       t1 = omp_get_wtime()
       call TrapDedupStreamFinish(Zs(kk), S, st)
       tfin = omp_get_wtime() - t1
       if (st /= 0) then
          write(*, '(a,a)') 'STORE ERROR finish op=', trim(BAND_OPNAME(kk)); stt = max(stt, 6); cycle
       end if
       tc(1) = S%t_cluster; tc(2) = S%t_dict; tc(3) = S%t_place; tc(4) = S%t_total
       if (trim(storep) /= 'mem') then             ! file round trip: the verified store is the one read back
          fn = trim(storep)//'.'//trim(BAND_OPNAME(kk))
          call TrapDedupWrite(S, trim(fn), st)
          call TrapDedupRelease(S)
          if (st == 0) call TrapDedupRead(trim(fn), S, st)
          if (st /= 0) then
             write(*, '(a,a)') 'STORE ERROR file I/O ', trim(fn); stt = max(stt, 6); cycle
          end if
       end if
       t1 = omp_get_wtime()
       S%t_cluster = tc(1); S%t_dict = tc(2); S%t_place = tc(3); S%t_total = tc(4)
       call TrapDedupOpen(S, V, st)
       topen = omp_get_wtime() - t1
       if (st /= 0) then
          write(*, '(a,a)') 'STORE ERROR open op=', trim(BAND_OPNAME(kk)); stt = max(stt, 6); cycle
       end if
       nbad = 0; nver = 0; tdec = 0; tchk = 0; nn = 0
       do bb = 0, nb - 1
          if (Rb(bb)%band < 0) cycle
          t1 = omp_get_wtime()
          call TrapDedupDecodeBand(V, Rb(bb)%lo, Rb(bb)%hi, .false., tt, nn)
          tdec = tdec + (omp_get_wtime() - t1)
          t1 = omp_get_wtime()
          a2 = i128_from_int64(0_int64); hs = 0; hx = 0
          if (nn > 0) then
             call trap_area2(tt, nn, a2, isint)
             call TrapCutDigest(tt, nn, seam, hs, hx)
          end if
          tchk = tchk + (omp_get_wtime() - t1)
          okb = nn == Rb(bb)%n(kk) .and. i128_cmp(a2, Rb(bb)%a2(kk)) == 0 .and. hs == Rb(bb)%hsum(kk) .and. &
                hx == Rb(bb)%hxor(kk)
          nver = nver + nn
          if (.not. okb) then
             nbad = nbad + 1
             write(*, '(a,a,a,i0,a,i0,a,i0)') 'STOREVERIFY FAIL op=', trim(BAND_OPNAME(kk)), ' band=', bb, &
                  ' decoded_n=', nn, ' census_n=', Rb(bb)%n(kk)
          end if
       end do
       by_ = TrapDedupBytes(S)
       write(*, '(a,a,a,i0,a,i0,a,f0.4,a,f0.1,a,f0.1,a,f0.1,a,f0.2,a,f0.2,a,f0.2)') 'STORE op=', trim(BAND_OPNAME(kk)), &
            ' n=', S%n, ' bytes=', by_, ' B/trap=', real(by_, real64) / real(max(1_int64, S%n), real64), &
            ' enc_Mtps=', real(S%n, real64) / max(S%t_total, 1.0e-9_real64) / 1.0e6_real64, &
            ' dec_Mtps=', real(nver, real64) / max(tdec, 1.0e-9_real64) / 1.0e6_real64, &
            ' open_Mtps=', real(S%n, real64) / max(topen, 1.0e-9_real64) / 1.0e6_real64, &
            ' finish_s=', tfin, ' open_s=', topen, ' check_s=', tchk
       write(*, '(a,a,a,a)') 'STORE stats op=', trim(BAND_OPNAME(kk)), ' ', trim(TrapDedupStatsLine(S))
       write(*, '(a,a,a,f0.2,a,f0.2,a,f0.2)') 'STORE times op=', trim(BAND_OPNAME(kk)), ' cluster_s=', S%t_cluster, &
            ' dict_s=', S%t_dict, ' place_s=', S%t_place
       write(*, '(a,a,a,a,a,i0,a,i0)') 'STOREVERIFY op=', trim(BAND_OPNAME(kk)), ' ', &
            trim(merge('PASS', 'FAIL', nbad == 0 .and. nver == S%n)), ' bad_bands=', nbad, ' decoded=', nver
       if (nbad /= 0 .or. nver /= S%n) stt = max(stt, 7)
       ntot = ntot + S%n; btot = btot + by_
       nall = nall + 1
       call TrapDedupViewRelease(V); call TrapDedupRelease(S)
    end do
    write(*, '(a,i0,a,i0,a,i0,a,f0.4,a,f0.2,a,f0.2,a,f0.2)') 'STORE total ops=', nall, ' n=', ntot, ' bytes=', btot, &
         ' B/trap=', real(btot, real64) / real(max(1_int64, ntot), real64), &
         ' enc_Mtps=', real(ntot, real64) / max(tenc, 1.0e-9_real64) / 1.0e6_real64, &
         ' peak_rss_GB=', rss_gb('VmHWM:'), ' sweep_s=', tall - tenc
  end subroutine store_finish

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
