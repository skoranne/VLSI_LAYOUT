! File   : test_trap_dedup.f90
! Author : Sandeep Koranne (C) 2026. All rights reserved.
! Purpose: unit test and measurement driver for TrapDedupModule (trap_dedup.f90, TRAP_DEDUP.md).
!
!   test_trap_dedup.exe                      synthetic suite (exit status = number of failures)
!   test_trap_dedup.exe real LIB CELL|- COLS ROWS GAP ROT LA/DA LB/DB OP [-G seam] [-m band_rows]
!                       [-mode global|phase|memo] [-win r0:r1] [-k K] [-tmp dir]
!
! real: the trapezoids of OP (AND|NOT|BNOTA|OR|XOR|A|B) of a `decl arraydesign` design, computed
! with band-local snap rounding (seam G) band by band and stitched (= the one-pass seam result):
!   global  the array as placed (exact global-seam result; instances at their real seam phases);
!   phase   the first K instances keep their real seam phase oy mod G but are moved side by side
!           (ox = i * pitch, oy = oy mod G), so a row window shows the same leaf slice of every
!           instance: the global-seam content of K instances of that slice;
!   memo    the leaf result (instance-relative seams, = TRAPCENSUS -memo) placed at the K offsets.
! -win r0:r1 restricts the rows to absolute seam rows r0..r1 (rows r0*G .. r1*G; for phase/memo
! these are leaf-frame rows, since every instance sits at oy in [0, G) or is the leaf itself).
! Every run checks the bit-exact round trip (decode, canonical sort, compare) and band decodes.
program test_trap_dedup
  use iso_fortran_env, only: int32, int64, real64
  use iso_c_binding
  use omp_lib
  use TrapezoidModule
  use TrapMergeModule
  use TrapCompactModule
  use TrapDedupModule
  use ReplTrapModule
  use CompactLayerModule, only: CompactSortPairs
  implicit none
  integer :: nfail
  character(len=64) :: a1

  nfail = 0
  if (command_argument_count() >= 1) then
     call get_command_argument(1, a1)
     if (trim(a1) == 'real') then
        call real_run(nfail)
        if (nfail /= 0) stop 1
        stop
     end if
  end if
  call synth_suite(nfail)
  write(*, '(a,i0,a)') 'test_trap_dedup: ', nfail, ' failure(s)'
  if (nfail /= 0) stop 1

contains

  ! ------------------------------------------------------------------ helpers

  !> Canonical order (trap_less): key sort on (y1, l%ax), then ties in place.
  subroutine canon_sort(t, n)
    type(Trapezoid), intent(inout) :: t(:)
    integer(int64), intent(in) :: n
    integer(int64), allocatable :: key(:)
    integer(int32), allocatable :: p(:)
    type(Trapezoid), allocatable :: g(:)
    integer(int64) :: i, j
    if (n < 2) return
    allocate(key(n), p(n))
    !$omp parallel do
    do i = 1, n
       key(i) = (int(t(i)%y1, int64) + 1073741824_int64) * 4294967296_int64 + (int(t(i)%l%ax, int64) + 2147483648_int64)
       p(i) = int(i, int32)
    end do
    !$omp end parallel do
    call CompactSortPairs(key, p, n)
    allocate(g(n))
    !$omp parallel do
    do i = 1, n
       g(i) = t(p(i))
    end do
    !$omp end parallel do
    deallocate(p)
    i = 1
    do while (i <= n)
       j = i
       do while (j < n)
          if (key(j + 1) /= key(i)) exit
          j = j + 1
       end do
       if (j > i) call trap_sort(g(i:j), j - i + 1)
       i = j + 1
    end do
    t(1:n) = g
  end subroutine canon_sort

  logical function same_sets(a, na, b, nb)
    type(Trapezoid), intent(inout) :: a(:), b(:)
    integer(int64), intent(in) :: na, nb
    integer(int64) :: i, bad
    same_sets = .false.
    if (na /= nb) return
    call canon_sort(a, na); call canon_sort(b, nb)
    bad = 0
    !$omp parallel do reduction(+:bad)
    do i = 1, na
       if (.not. trap_equal(a(i), b(i))) bad = bad + 1
    end do
    !$omp end parallel do
    same_sets = bad == 0
  end function same_sets

  !> Round trip + band partition checks of the whole-set encoder (ver 1) and of the streaming band
  !> encoder (ver 2, bands of the set by y1, and bands of the set clipped at the band rows), with
  !> the array frames when given; prints RESULT / STATS lines. Returns failures.
  !> Checks: decode == input (bit exact, as multisets); stream decode == whole-set decode; the
  !> store file round trip; whole and clipped band decodes of both stores == the input selected /
  !> clipped (the band index gives exactly the brute-force answer).
  integer function check_store(tag, t, n, nbands_check, fox, foy, qx, qy) result(nf)
    character(len=*), intent(in) :: tag
    type(Trapezoid), intent(inout) :: t(:)
    integer(int64), intent(in) :: n
    integer, intent(in) :: nbands_check
    integer(int64), intent(in), optional :: fox(:), foy(:)
    real(real64), intent(in), optional :: qx(4), qy(4)
    type(TrapDedup) :: S, S2, S3
    type(TrapCold) :: C
    type(Trapezoid), allocatable :: d(:), d2(:), tc(:)
    integer(int64) :: nd, nd2, ntc, nfr
    integer :: st, ib
    real(real64) :: t0, tenc, tdec, tcold, tenc2, tdec2, tband
    logical :: ok
    character(len=256) :: fn
    nf = 0
    nfr = 0
    if (present(fox)) nfr = size(fox, kind=int64)
    t0 = omp_get_wtime()
    call TrapDedupEncode(t, n, S, st)
    tenc = omp_get_wtime() - t0
    if (st /= 0) then
       write(*, '(a,a,a,i0)') 'FAIL ', tag, ' encode status ', st; nf = 1; return
    end if
    t0 = omp_get_wtime()
    call TrapDedupDecode(S, d, nd, st)
    tdec = omp_get_wtime() - t0
    t0 = omp_get_wtime()
    call TrapColdEncode(t, n, C, ib)
    tcold = omp_get_wtime() - t0
    ok = st == 0
    if (ok) ok = same_sets(t, n, d, nd)          ! sorts t and d in place (canonical order)
    if (.not. ok) then
       write(*, '(a,a,a,i0,a,i0,a,i0)') 'FAIL ', tag, ' round trip: n=', n, ' decoded=', nd, ' status=', st
       nf = nf + 1
    end if
    tband = 0
    nf = nf + band_checks(tag//' v1', S, t, n, nbands_check, tband)
    ! ---- streaming encoder, bands by y1 (t is canonical, so each band is a contiguous slice)
    t0 = omp_get_wtime()
    if (nfr > 0) then
       call stream_encode(t, n, .false., S2, st, fox, foy, qx, qy)
    else
       call stream_encode(t, n, .false., S2, st)
    end if
    tenc2 = omp_get_wtime() - t0
    if (st /= 0) then
       write(*, '(a,a,a,i0)') 'FAIL ', tag, ' stream encode status ', st; nf = nf + 1
    end if
    t0 = omp_get_wtime()
    call TrapDedupDecode(S2, d2, nd2, st)
    tdec2 = omp_get_wtime() - t0
    ok = st == 0
    if (ok) ok = same_sets(t, n, d2, nd2)
    if (.not. ok) then
       write(*, '(a,a,a,i0,a,i0)') 'FAIL ', tag, ' stream round trip: n=', n, ' decoded=', nd2; nf = nf + 1
    end if
    if (.not. same_sets(d, nd, d2, nd2)) then
       write(*, '(a,a,a)') 'FAIL ', tag, ' stream decode /= whole-set decode'; nf = nf + 1
    end if
    nf = nf + band_checks(tag//' v2', S2, t, n, nbands_check, t0)
    ! store file round trip
    fn = 'test_trap_dedup_store.bin'
    call TrapDedupWrite(S2, trim(fn), st)
    if (st == 0) call TrapDedupRead(trim(fn), S3, st)
    if (st == 0) call TrapDedupDecode(S3, d2, nd2, st)
    if (st /= 0 .or. TrapDedupBytes(S3) /= TrapDedupBytes(S2)) then
       write(*, '(a,a,a)') 'FAIL ', tag, ' store file round trip'; nf = nf + 1
    else if (.not. same_sets(t, n, d2, nd2)) then
       write(*, '(a,a,a)') 'FAIL ', tag, ' store file decode'; nf = nf + 1
    end if
    open(newunit=ib, file=trim(fn), status='old', iostat=st)
    if (st == 0) close(ib, status='delete')
    write(*, '(a,a,a,i0,a,f0.3,a,f0.3,a,f0.3,a,i0,a,f0.3,a,f0.3,a,f0.1,a,f0.1,a,f0.1,a,f0.1,a,f0.1,a,a)') 'RESULT ', &
         tag, ' n=', n, ' cold_Bpt=', real(TrapColdBytes(C), real64) / max(1_int64, n), &
         ' dedup_Bpt=', real(TrapDedupBytes(S), real64) / max(1_int64, n), &
         ' stream_Bpt=', real(TrapDedupBytes(S2), real64) / max(1_int64, n), ' dedup_B=', TrapDedupBytes(S), &
         ' enc_s=', tenc, ' stream_enc_s=', tenc2, ' enc_Mtps=', n / max(tenc, 1e-9_real64) / 1e6, &
         ' stream_enc_Mtps=', n / max(tenc2, 1e-9_real64) / 1e6, &
         ' dec_Mtps=', n / max(tdec, 1e-9_real64) / 1e6, ' stream_dec_Mtps=', n / max(tdec2, 1e-9_real64) / 1e6, &
         ' cold_enc_Mtps=', n / max(tcold, 1e-9_real64) / 1e6, ' roundtrip=', trim(merge('PASS', 'FAIL', nf == 0))
    write(*, '(a,a,a,a)') 'STATS  ', tag, ' ', trim(TrapDedupStatsLine(S))
    write(*, '(a,a,a,a)') 'STATS2 ', tag, ' ', trim(TrapDedupStatsLine(S2))
    write(*, '(a,a,a,f0.3,a,f0.3,a,f0.3,a,f0.3,a,f0.3,a,f0.3)') 'TIMES  ', tag, ' cluster_s=', S%t_cluster, &
         ' dict_s=', S%t_dict, ' place_s=', S%t_place, ' stream_cluster_s=', S2%t_cluster, &
         ' stream_dict_s=', S2%t_dict, ' stream_place_s=', S2%t_place
    call TrapDedupRelease(S); call TrapDedupRelease(S2); call TrapDedupRelease(S3)
    ! ---- streaming encoder on the set clipped at the band rows (the TRAPCENSUS -store input)
    if (n > 0) then
       if (nfr > 0) then
          call stream_encode(t, n, .true., S2, st, fox, foy, qx, qy, tc, ntc)
       else
          call stream_encode(t, n, .true., S2, st, tcut=tc, ncut=ntc)
       end if
       call TrapDedupDecode(S2, d2, nd2, st)
       call TrapDedupEncode(tc, ntc, S, ib)
       call TrapDedupDecode(S, d, nd, ib)
       ok = st == 0 .and. ib == 0
       if (ok) ok = same_sets(tc, ntc, d2, nd2)
       if (ok) ok = same_sets(d, nd, d2, nd2)
       if (.not. ok) then
          write(*, '(a,a,a,i0,a,i0)') 'FAIL ', tag, ' clipped-band stream: n=', ntc, ' decoded=', nd2; nf = nf + 1
       end if
       nf = nf + band_checks(tag//' v2cut', S2, tc, ntc, nbands_check, t0)
       write(*, '(a,a,a,i0,a,f0.3,a,f0.3,a,a)') 'RESULT ', tag, '_cut n=', ntc, &
            ' dedup_Bpt=', real(TrapDedupBytes(S), real64) / max(1_int64, ntc), &
            ' stream_Bpt=', real(TrapDedupBytes(S2), real64) / max(1_int64, ntc), ' roundtrip=', &
            trim(merge('PASS', 'FAIL', nf == 0))
       call TrapDedupRelease(S); call TrapDedupRelease(S2)
    end if
    call TrapColdRelease(C)
  end function check_store

  !> Stream-encode t(1:n) (canonical order) in K_SBANDS bands of equal row height: by y1 (cut =
  !> .false.) or clipped at the band rows (cut = .true.; the clipped set is returned in tcut).
  subroutine stream_encode(t, n, cut, S, status, fox, foy, qx, qy, tcut, ncut)
    type(Trapezoid), intent(in) :: t(:)
    integer(int64), intent(in) :: n
    logical, intent(in) :: cut
    type(TrapDedup), intent(inout) :: S
    integer, intent(out) :: status
    integer(int64), intent(in), optional :: fox(:), foy(:)
    real(real64), intent(in), optional :: qx(4), qy(4)
    type(Trapezoid), allocatable, intent(inout), optional :: tcut(:)
    integer(int64), intent(out), optional :: ncut
    integer, parameter :: K_SBANDS = 7
    type(TrapDedupStream) :: Z
    type(Trapezoid), allocatable :: w(:)
    integer(int64) :: ymin, ymax, lo, hi, k, i, i0, m, nc
    integer :: st
    status = 0
    if (present(fox)) call TrapDedupStreamSetFrames(Z, size(fox, kind=int64), fox, foy, qx, qy)
    if (cut) then
       allocate(tcut(max(1_int64, K_SBANDS * n))); nc = 0
    end if
    if (n > 0) then
       ymin = minval(t(1:n)%y1); ymax = maxval(t(1:n)%y2)
       i0 = 1
       allocate(w(max(1_int64, n)))
       do k = 0, K_SBANDS - 1
          lo = ymin + ((ymax - ymin) * k) / K_SBANDS; hi = ymin + ((ymax - ymin) * (k + 1)) / K_SBANDS
          if (k == K_SBANDS - 1) hi = ymax + 1
          m = 0
          if (cut) then
             do i = 1, n
                if (t(i)%y1 < hi .and. t(i)%y2 > lo) then
                   m = m + 1; call trap_clip_y(t(i), lo, hi, w(m), st)
                end if
             end do
             tcut(nc + 1:nc + m) = w(1:m); nc = nc + m
          else
             do while (i0 <= n)
                if (t(i0)%y1 >= hi) exit
                m = m + 1; w(m) = t(i0); i0 = i0 + 1
             end do
          end if
          call TrapDedupStreamAppend(Z, w, m, lo, st)
          if (st /= 0) status = st
       end do
    end if
    if (cut) ncut = nc
    call TrapDedupStreamFinish(Z, S, st)
    if (st /= 0) status = st
  end subroutine stream_encode

  !> Whole and clipped band decodes of S over a band partition == the input (t canonical).
  integer function band_checks(tag, S, t, n, nbands_check, tband) result(nf)
    character(len=*), intent(in) :: tag
    type(TrapDedup), intent(in) :: S
    type(Trapezoid), intent(inout) :: t(:)
    integer(int64), intent(in) :: n
    integer, intent(in) :: nbands_check
    real(real64), intent(inout) :: tband
    type(TrapDedupView) :: V
    type(Trapezoid), allocatable :: b(:), e(:)
    integer(int64) :: nd, ymin, ymax, lo, hi, k, nb, nsel, i, nacc, ne
    integer :: st
    real(real64) :: t0
    nf = 0
    if (n <= 0 .or. nbands_check <= 0) return
    call TrapDedupOpen(S, V, st)
    if (st /= 0) then
       write(*, '(a,a,a)') 'FAIL ', tag, ' open'; nf = 1; return
    end if
    ymin = minval(t(1:n)%y1); ymax = maxval(t(1:n)%y2)
    nb = nbands_check
    nacc = 0
    allocate(e(max(1_int64, n)))
    do k = 0, nb - 1
       lo = ymin + ((ymax - ymin) * k) / nb; hi = ymin + ((ymax - ymin) * (k + 1)) / nb
       if (k == nb - 1) hi = ymax + 1
       t0 = omp_get_wtime()
       call TrapDedupDecodeBand(V, lo, hi, .false., b, nd)
       tband = tband + (omp_get_wtime() - t0)
       ! whole trapezoids meeting the band == the input's (brute force), and those starting in it
       ne = 0
       do i = 1, n
          if (t(i)%y1 < hi .and. t(i)%y2 > lo) then
             ne = ne + 1; e(ne) = t(i)
          end if
       end do
       if (.not. same_sets(e, ne, b, nd)) then
          write(*, '(a,a,a,i0,a,i0,a,i0)') 'FAIL ', tag, ' band (whole) ', k, ' got ', nd, ' want ', ne; nf = nf + 1
       end if
       nsel = 0
       do i = 1, nd
          if (b(i)%y1 >= lo .and. b(i)%y1 < hi) nsel = nsel + 1
       end do
       nacc = nacc + nsel
       ! clipped
       call TrapDedupDecodeBand(V, lo, hi, .true., b, nd)
       ne = 0
       do i = 1, n
          if (t(i)%y1 < hi .and. t(i)%y2 > lo) then
             ne = ne + 1; call trap_clip_y(t(i), lo, hi, e(ne), st)
          end if
       end do
       if (.not. same_sets(e, ne, b, nd)) then
          write(*, '(a,a,a,i0)') 'FAIL ', tag, ' band (clipped) ', k; nf = nf + 1
       end if
    end do
    if (nacc /= n) then
       write(*, '(a,a,a)') 'FAIL ', tag, ' band partition count'; nf = nf + 1
    end if
    call TrapDedupViewRelease(V)
  end function band_checks

  ! ------------------------------------------------------------------ synthetic

  subroutine synth_suite(nf)
    integer, intent(inout) :: nf
    type(Trapezoid), allocatable :: t(:)
    integer(int64) :: n
    integer(int64), allocatable :: fx(:), fy(:)
    real(real64), parameter :: QX(4) = [-100.0_real64, 4100.0_real64, 4100.0_real64, -100.0_real64]
    real(real64), parameter :: QY(4) = [-100.0_real64, -100.0_real64, 4100.0_real64, 4100.0_real64]
    ! empty and single
    allocate(t(1)); n = 0
    nf = nf + check_store('empty', t, n, 0)
    t(1) = trap_from_box_coords(5_int32, 7_int32, 11_int32, 13_int32); n = 1
    nf = nf + check_store('single', t, n, 1)
    deallocate(t)
    ! hand-made translates with slanted sides, incl. negative coordinates
    call handmade(t, n)
    nf = nf + check_store('handmade', t, n, 3)
    ! sweep output of a replicated cell: exact array (0 deg), irregular integer offsets, flat random
    call synth_layout(t, n, 1, 0_int64);  nf = nf + check_store('array_regular', t, n, 4)
    call synth_layout(t, n, 2, 0_int64);  nf = nf + check_store('array_irregular', t, n, 4)
    call synth_layout(t, n, 2, 4096_int64); nf = nf + check_store('array_irregular_seam4096', t, n, 4)
    call synth_layout(t, n, 3, 0_int64);  nf = nf + check_store('flat_random', t, n, 4)
    ! the same arrays with their instance frames (streaming pattern records across bands)
    call synth_frames(1, fx, fy)
    call synth_layout(t, n, 1, 0_int64);  nf = nf + check_store('array_regular_frames', t, n, 4, fx, fy, QX, QY)
    call synth_frames(2, fx, fy)
    call synth_layout(t, n, 2, 0_int64);  nf = nf + check_store('array_irregular_frames', t, n, 4, fx, fy, QX, QY)
    call synth_layout(t, n, 2, 4096_int64)
    nf = nf + check_store('array_irregular_seam4096_frames', t, n, 5, fx, fy, QX, QY)
    ! wrong frames (shifted by half a pitch): compression only, decode must stay exact
    call synth_layout(t, n, 2, 0_int64)
    nf = nf + check_store('array_irregular_badframes', t, n, 3, fx + 2250, fy + 2150, QX, QY)
    ! near the coordinate limits (normalisation overflow fallback)
    call far_traps(t, n)
    nf = nf + check_store('far_coords', t, n, 2)
  end subroutine synth_suite

  !> Instance offsets of synth_layout kinds 1 and 2 (same formula).
  subroutine synth_frames(kind, fx, fy)
    integer, intent(in) :: kind
    integer(int64), allocatable, intent(inout) :: fx(:), fy(:)
    integer(int64) :: i, j, ni, nj, k
    ni = merge(6, 7, kind == 1); nj = merge(5, 6, kind == 1)
    if (allocated(fx)) deallocate(fx, fy)
    allocate(fx(ni * nj), fy(ni * nj))
    k = 0
    do i = 0, ni - 1
       do j = 0, nj - 1
          k = k + 1; fx(k) = i * 4500_int64; fy(k) = j * 4300_int64
          if (kind == 2) then
             fx(k) = fx(k) + mod(i * 37 + j * 11, 23); fy(k) = fy(k) + mod(i * 13 + j * 29, 31)
          end if
       end do
    end do
  end subroutine synth_frames

  subroutine handmade(t, n)
    type(Trapezoid), allocatable, intent(inout) :: t(:)
    integer(int64), intent(out) :: n
    integer :: i, j, st
    type(Trapezoid) :: b(3)
    if (allocated(t)) deallocate(t)
    allocate(t(3 * 30))
    ! a slanted trapezoid stacked on a box stacked on another slanted one (one cluster)
    call trap_make(0_int64, 7_int64, 0_int64, 0_int64, 3_int64, 7_int64, 20_int64, 0_int64, 17_int64, 7_int64, b(1), st)
    call trap_make(7_int64, 12_int64, 3_int64, 7_int64, 3_int64, 12_int64, 17_int64, 7_int64, 17_int64, 12_int64, b(2), st)
    call trap_make(12_int64, 19_int64, 3_int64, 12_int64, -2_int64, 19_int64, 17_int64, 12_int64, 25_int64, 19_int64, b(3), st)
    n = 0
    do i = 0, 5
       do j = 0, 4
          n = n + 1; t(n) = tr(b(1), -500 + 61*i + 3*j, -300 + 47*j - i)
          n = n + 1; t(n) = tr(b(2), -500 + 61*i + 3*j, -300 + 47*j - i)
          n = n + 1; t(n) = tr(b(3), -500 + 61*i + 3*j, -300 + 47*j - i)
       end do
    end do
  end subroutine handmade

  !> Translate via side_reanchor/side_from_points semantics: recompute the sides from two points
  !> of each line (independent of the module's formula) so the test checks the translation rule.
  function tr(a, tx, ty) result(o)
    type(Trapezoid), intent(in) :: a
    integer, intent(in) :: tx, ty
    type(Trapezoid) :: o
    integer(int64) :: y1
    integer :: st
    y1 = a%y1
    o%y1 = a%y1 + ty; o%y2 = a%y2 + ty
    call side_from_points(int(a%l%ax, int64) + tx, y1 - a%l%k + ty, int(a%l%ax + a%l%dx, int64) + tx, &
                          y1 - a%l%k + a%l%dy + ty, int(o%y1, int64), o%l, st)
    call side_from_points(int(a%r%ax, int64) + tx, y1 - a%r%k + ty, int(a%r%ax + a%r%dx, int64) + tx, &
                          y1 - a%r%k + a%r%dy + ty, int(o%y1, int64), o%r, st)
  end function tr

  subroutine far_traps(t, n)
    type(Trapezoid), allocatable, intent(inout) :: t(:)
    integer(int64), intent(out) :: n
    integer :: st
    integer(int64), parameter :: L = 1073741000_int64
    if (allocated(t)) deallocate(t)
    allocate(t(4))
    call trap_make(-L, -L + 100, -L, -L, -L + 30, -L + 100, L, -L, L - 7, -L + 100, t(1), st)
    call trap_make(-L + 100, -L + 200, -L + 30, -L + 100, -L + 30, -L + 200, L - 7, -L + 100, L - 7, -L + 200, t(2), st)
    call trap_make(L - 300, L - 200, -L, L - 300, -L + 30, L - 200, L, L - 300, L - 7, L - 200, t(3), st)
    call trap_make(L - 200, L - 100, -L + 30, L - 200, -L + 30, L - 100, L - 7, L - 200, L - 7, L - 100, t(4), st)
    n = 4
  end subroutine far_traps

  !> kind 1: 6x5 array, exact pitch; 2: 7x6 array, irregular integer offsets; 3: same polygon
  !> count scattered at random (no repetition). Cell: 60 rotated rectangles / triangles.
  subroutine synth_layout(t, n, kind, seam)
    type(Trapezoid), allocatable, intent(inout) :: t(:)
    integer(int64), intent(out) :: n
    integer, intent(in) :: kind
    integer(int64), intent(in) :: seam
    integer, parameter :: NP = 60
    real(real64) :: cx(NP), cy(NP), w(NP), h(NP), th(NP), r(5)
    integer(int64), allocatable :: poff(:), px(:), py(:), pbo(:), bx(:), by(:)
    integer(int64) :: np_, nv, ox, oy, i, j, p, q, ni, nj
    real(real64) :: c, s, ux(4), uy(4)
    type(TrapList) :: res(1)
    type(TrapMergeStats) :: st
    integer :: status
    integer, allocatable :: seed(:)
    integer :: ns
    call random_seed(size=ns); allocate(seed(ns)); seed = 12345 + 7 * kind; call random_seed(put=seed)
    do p = 1, NP
       call random_number(r)
       cx(p) = 200 + 3600 * r(1); cy(p) = 200 + 3600 * r(2); w(p) = 40 + 400 * r(3); h(p) = 20 + 120 * r(4)
       th(p) = merge(0.0_real64, 3.14159265358979_real64 * r(5), mod(p, 3) == 0)
    end do
    ni = merge(6, 7, kind == 1); nj = merge(5, 6, kind == 1)
    allocate(poff(ni * nj * NP + 1), px(ni * nj * NP * 4), py(ni * nj * NP * 4))
    np_ = 0; nv = 0
    do i = 0, ni - 1
       do j = 0, nj - 1
          ox = i * 4500_int64; oy = j * 4300_int64
          if (kind == 2) then
             ox = ox + mod(i * 37 + j * 11, 23); oy = oy + mod(i * 13 + j * 29, 31)
          end if
          do p = 1, NP
             c = cos(th(p)); s = sin(th(p))
             ux = [-w(p), w(p), w(p), -w(p)] / 2; uy = [-h(p), -h(p), h(p), h(p)] / 2
             np_ = np_ + 1; poff(np_) = nv + 1
             if (kind == 3) then
                call random_number(r)
                ox = int(r(1) * (ni * 4500)); oy = int(r(2) * (nj * 4300))
             end if
             do q = 1, merge(3, 4, mod(p, 5) == 0)
                nv = nv + 1
                px(nv) = ox + nint(cx(p) + c * ux(q) - s * uy(q), int64)
                py(nv) = oy + nint(cy(p) + s * ux(q) + c * uy(q), int64)
             end do
          end do
       end do
    end do
    poff(np_ + 1) = nv + 1
    allocate(pbo(1), bx(1), by(1)); pbo(1) = 1
    if (seam > 0) then
       call TrapBooleanPolygons(np_, poff, px, py, 0_int64, pbo, bx, by, 1, [TOP_A], res, st, status, seam=seam)
    else
       call TrapBooleanPolygons(np_, poff, px, py, 0_int64, pbo, bx, by, 1, [TOP_A], res, st, status)
    end if
    if (allocated(t)) deallocate(t)
    n = res(1)%n
    call move_alloc(res(1)%t, t)
    if (status /= 0) write(*, '(a,i0)') 'synth_layout: boolean status ', status
  end subroutine synth_layout

  ! ------------------------------------------------------------------ real data

  subroutine real_run(nf)
    integer, intent(inout) :: nf
    character(len=1024) :: lib, cell, arg, mode, tmpd, opn
    integer(int64) :: cols, rows, gap, seam, mrows, r0, r1, kk, lo, hi, H, ymin, ymax, i, n, cap, b, nleaf
    integer(int64) :: xpitch, j, xmin
    real(real64) :: angle, t0, qx(4), qy(4)
    integer(c_int) :: lays(2), dts(2)
    integer :: nargs, status, k, op_
    type(ReplDesign) :: D
    character(len=512) :: msg
    type(Trapezoid), allocatable :: t(:), lt(:), grow(:)
    integer(int64), allocatable :: rx(:), ry(:)
    nargs = command_argument_count()
    if (nargs < 10) then
       write(*, '(a)') 'usage: test_trap_dedup.exe real LIB CELL|- COLS ROWS GAP ROT LA/DA LB/DB OP'// &
            ' [-G seam] [-m band_rows] [-mode global|phase|memo] [-win r0:r1] [-k K] [-tmp dir]'
       nf = 1; return
    end if
    call get_command_argument(2, lib); call get_command_argument(3, cell)
    call get_command_argument(4, arg); read(arg, *) cols
    call get_command_argument(5, arg); read(arg, *) rows
    call get_command_argument(6, arg); read(arg, *) gap
    call get_command_argument(7, arg); read(arg, *) angle
    call get_command_argument(8, arg); call parse_ld(arg, lays(1), dts(1))
    call get_command_argument(9, arg); call parse_ld(arg, lays(2), dts(2))
    call get_command_argument(10, opn)
    select case (trim(opn))
    case ('OR'); op_ = TOP_OR
    case ('AND'); op_ = TOP_AND
    case ('NOT'); op_ = TOP_NOT
    case ('XOR'); op_ = TOP_XOR
    case ('BNOTA'); op_ = TOP_BNOTA
    case ('A'); op_ = TOP_A
    case ('B'); op_ = TOP_B
    case default
       write(*, '(a)') 'unknown OP'; nf = 1; return
    end select
    seam = 65536; mrows = 4; mode = 'global'; r0 = -1; r1 = -1; kk = -1; tmpd = '.'
    k = 11
    do while (k <= nargs)
       call get_command_argument(k, arg)
       select case (trim(arg))
       case ('-G'); k = k + 1; call get_command_argument(k, arg); read(arg, *) seam
       case ('-m'); k = k + 1; call get_command_argument(k, arg); read(arg, *) mrows
       case ('-mode'); k = k + 1; call get_command_argument(k, mode)
       case ('-k'); k = k + 1; call get_command_argument(k, arg); read(arg, *) kk
       case ('-tmp'); k = k + 1; call get_command_argument(k, tmpd)
       case ('-win')
          k = k + 1; call get_command_argument(k, arg)
          i = index(arg, ':'); read(arg(1:i - 1), *) r0; read(arg(i + 1:), *) r1
       case default
          write(*, '(a,a)') 'unknown option ', trim(arg); nf = 1; return
       end select
       k = k + 1
    end do
    t0 = omp_get_wtime()
    if ((r0 /= -1 .or. r1 /= -1) .and. trim(mode) /= 'global') then
       ! -win r0:r1 = absolute seam rows (leaf frame for phase/memo); load only polygons near them
       call ReplLoad(lib, cell, cols, rows, 0_int64, 0_int64, gap, angle, 0, 2, lays, dts, seam, &
                     trim(tmpd)//'/dedup_leaf.oas', D, status, msg, &
                     win=[-4000000000_int64, r0 * seam - seam - 4, 4000000000_int64, (r1 + 1) * seam + 4])
    else
       call ReplLoad(lib, cell, cols, rows, 0_int64, 0_int64, gap, angle, 0, 2, lays, dts, seam, &
                     trim(tmpd)//'/dedup_leaf.oas', D, status, msg)
    end if
    if (status /= 0) then
       write(*, '(a,a)') 'ReplLoad: ', trim(msg); nf = 1; return
    end if
    if (kk < 0 .or. kk > D%ninst) kk = D%ninst
    write(*, '(a,i0,a,i0,a,i0,a,i0,a,a,a,i0,a,f0.1)') 'REAL leaf polys A=', D%leaf(1)%np, ' B=', D%leaf(2)%np, &
         ' instances=', D%ninst, ' K=', kk, ' mode=', trim(mode), ' G=', seam, ' load_s=', omp_get_wtime() - t0
    select case (trim(mode))
    case ('global')
       continue
    case ('phase')
       xpitch = 0
       do k = 1, 2
          if (D%leaf(k)%np > 0) xpitch = max(xpitch, D%leaf(k)%xmax - D%leaf(k)%xmin)
       end do
       xpitch = xpitch + 1000
       do i = 1, kk
          D%oy(i) = modulo(D%oy(i), seam); D%ox(i) = (i - 1) * xpitch
       end do
       D%ninst = kk
       D%ox = D%ox(1:kk); D%oy = D%oy(1:kk)
       call ReplTotalRange(D, D%ymin, D%ymax)
    case ('memo')
       allocate(rx(kk), ry(kk)); rx = D%ox(1:kk); ry = D%oy(1:kk)
       D%ninst = 1
       deallocate(D%ox, D%oy); allocate(D%ox(1), D%oy(1)); D%ox = 0; D%oy = 0
       call ReplTotalRange(D, D%ymin, D%ymax)
    case default
       write(*, '(a)') 'unknown mode'; nf = 1; return
    end select
    if (trim(mode) == 'global' .and. kk /= D%ninst) then
       D%ninst = kk; D%ox = D%ox(1:kk); D%oy = D%oy(1:kk); call ReplTotalRange(D, D%ymin, D%ymax)
    end if
    ymin = D%ymin; ymax = D%ymax
    lo = ymin - modulo(ymin, seam)
    write(*, '(a,i0,a,i0,a,i0)') 'REAL rows ', ymin, '..', ymax, ' seam rows=', (ymax - lo) / seam + 1
    if (r0 /= -1 .or. r1 /= -1) then
       lo = max(lo, r0 * seam); ymax = min(ymax, r1 * seam)
       ! phase: instance i shows leaf rows r0*G..r1*G at absolute rows + oy(i), oy(i) in [0, G)
       if (trim(mode) == 'phase') ymax = min(D%ymax, (r1 + 1) * seam)
    end if
    H = max(1_int64, mrows) * seam
    cap = 1048576_int64
    allocate(t(cap)); n = 0
    t0 = omp_get_wtime()
    b = 0
    do while (lo < ymax)
       hi = lo + H
       call band_op(D, op_, lo, hi, seam, lt, nleaf, status)
       if (status /= 0) then
          write(*, '(a,i0)') 'band status ', status; nf = 1; return
       end if
       if (n + nleaf > cap) then
          cap = max(2 * cap, n + nleaf)
          allocate(grow(cap)); grow(1:n) = t(1:n); call move_alloc(grow, t)
       end if
       t(n + 1:n + nleaf) = lt(1:nleaf); n = n + nleaf
       lo = hi; b = b + 1
    end do
    call TrapStitchSeams(t, n, seam)
    write(*, '(a,i0,a,i0,a,f0.1)') 'REAL op result n=', n, ' bands=', b, ' sweep_s=', omp_get_wtime() - t0
    if (trim(mode) == 'phase' .and. (r0 /= -1 .or. r1 /= -1)) then
       ! keep the trapezoids of instance i whose y1 - oy(i) lies in the leaf slice r0*G .. r1*G
       ! (an instance-relative rule: every instance keeps the same leaf trapezoids, whole)
       xmin = huge(xmin)
       do k = 1, 2
          if (D%leaf(k)%np > 0) xmin = min(xmin, D%leaf(k)%xmin)
       end do
       nleaf = 0
       do i = 1, n
          j = (side_x_floor(t(i)%l, int(t(i)%y1, int64), int(t(i)%y1, int64)) - xmin) / xpitch + 1
          j = max(1_int64, min(kk, j))
          if (t(i)%y1 - D%oy(j) >= r0 * seam .and. t(i)%y1 - D%oy(j) < r1 * seam) then
             nleaf = nleaf + 1; t(nleaf) = t(i)
          end if
       end do
       write(*, '(a,i0,a,i0)') 'REAL phase slice kept ', nleaf, ' of ', n
       n = nleaf
    end if
    if (trim(mode) == 'memo') then
       ! replicate the leaf result to the K instance offsets
       nleaf = n
       allocate(grow(nleaf * kk))
       !$omp parallel do private(j)
       do i = 1, kk
          do j = 1, nleaf
             grow((i - 1) * nleaf + j) = t(j)
             grow((i - 1) * nleaf + j)%y1 = t(j)%y1 + int(ry(i), int32)
             grow((i - 1) * nleaf + j)%y2 = t(j)%y2 + int(ry(i), int32)
             grow((i - 1) * nleaf + j)%l%ax = t(j)%l%ax + int(rx(i), int32)
             grow((i - 1) * nleaf + j)%r%ax = t(j)%r%ax + int(rx(i), int32)
          end do
       end do
       !$omp end parallel do
       call move_alloc(grow, t); n = nleaf * kk
    end if
    call ReplFootprint(D, qx, qy)
    if (trim(mode) == 'memo') then
       nf = nf + check_store(trim(mode)//'_'//trim(opn), t, n, 3, rx, ry, qx, qy)
    else
       nf = nf + check_store(trim(mode)//'_'//trim(opn), t, n, 3, D%ox(1:D%ninst), D%oy(1:D%ninst), qx, qy)
    end if
  end subroutine real_run

  subroutine band_op(D, op_, lo, hi, seam, t, n, status)
    type(ReplDesign), intent(in) :: D
    integer, intent(in) :: op_
    integer(int64), intent(in) :: lo, hi, seam
    type(Trapezoid), allocatable, intent(inout) :: t(:)
    integer(int64), intent(out) :: n
    integer, intent(out) :: status
    integer(int64) :: npA, npB, nia, nib
    integer(int64), allocatable :: poA(:), xA(:), yA(:), poB(:), xB(:), yB(:)
    type(TrapList) :: res(1)
    type(TrapMergeStats) :: st
    call ReplExtract(D, 1, lo - 1, hi + 1, npA, poA, xA, yA, nia)
    call ReplExtract(D, 2, lo - 1, hi + 1, npB, poB, xB, yB, nib)
    status = 0; n = 0
    if (npA + npB == 0) then
       if (allocated(t)) deallocate(t)
       allocate(t(1)); return
    end if
    st = TrapMergeStats()
    call TrapBooleanBand(npA, poA, xA, yA, npB, poB, xB, yB, 1, [int(op_, int32)], res, st, status, seam, lo, hi)
    if (st%anomalies /= 0) status = 9
    n = res(1)%n
    if (allocated(t)) deallocate(t)
    call move_alloc(res(1)%t, t)
  end subroutine band_op

  subroutine parse_ld(s, l, d)
    character(len=*), intent(in) :: s
    integer(c_int), intent(out) :: l, d
    integer :: j
    j = index(s, '/')
    read(s(1:j - 1), *) l; read(s(j + 1:), *) d
  end subroutine parse_ld

end program test_trap_dedup
