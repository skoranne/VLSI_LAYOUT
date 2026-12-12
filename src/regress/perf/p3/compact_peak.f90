! File   : compact_peak.f90
! Purpose: P3 perf regression driver. Measures the transient peak memory (bytes/box) and wall time
!          of compact-layer encoding (CompactEncode, CompactPack), part merging (CompactMergeParts)
!          and spilling (SaveLayerToSnap) on a fixed synthetic box layer, and prints a content
!          digest of the result so two builds can be compared bit for bit.
!   compact_peak.exe <mode> <n> [nshape] [nparts]
!     mode = encode | merge | save
!   P3_KLBIN=<file.bin>: use the first n boxes of a KLBIN file instead of the synthetic layer.
! Peak RSS is measured with VmHWM after resetting it through /proc/self/clear_refs ("5"), so a
! phase's peak is reported relative to the RSS held before it (the input boxes stay resident).
! Output lines:  PEAK <phase> n=<n> total_B_per_box=<x> transient_B_per_box=<y> sec=<t>
!                REST n=<n> B_per_box=<z>       DIGEST <hex>
program compact_peak
  use iso_fortran_env, only: int64, int32, real64
  use GeometryModule, only: Box
  use CompactLayerModule
  use DesignModule, only: Layer, SaveLayerToSnap
  use omp_lib
  implicit none
  character(len=64) :: arg, mode
  character(len=1024) :: klbin
  integer :: iu
  integer(kind=int64) :: n, i, nshape, rss_base, rss_in, hwm, rss_after, h, np8
  integer :: st, np, p
  type(Box), allocatable :: boxes(:)
  type(CompactLayer) :: cl
  type(CompactLayer), allocatable :: parts(:)
  type(Layer) :: L
  real(kind=real64) :: t0, t1

  call get_command_argument(1, mode)
  call get_command_argument(2, arg); read(arg, *) n
  nshape = 64
  if (command_argument_count() >= 3) then
     call get_command_argument(3, arg); read(arg, *) nshape
  end if
  np = 8
  if (command_argument_count() >= 4) then
     call get_command_argument(4, arg); read(arg, *) np
  end if

  ! warm-up: OpenMP pool, CUDA context (GPU sort policy) and C++ runtime are set up before the
  ! baseline RSS is taken, so they are not charged to the boxes
  allocate(boxes(100000))
  call gen_boxes(boxes, 100000_int64, nshape)
  call CompactEncode(boxes, 100000_int64, cl, st)
  call CompactPack(cl)
  call CompactRelease(cl)
  deallocate(boxes)
  rss_base = rss_bytes()
  allocate(boxes(n))
  call get_environment_variable('P3_KLBIN', klbin, status=st)
  if (st == 0 .and. len_trim(klbin) > 0) then      ! real layer: first n boxes of a KLBIN file
     open(newunit=iu, file=trim(klbin), access='stream', form='unformatted', status='old', action='read')
     read(iu) boxes
     close(iu)
  else
     call gen_boxes(boxes, n, nshape)
  end if
  rss_in = rss_bytes()

  select case (trim(mode))
  case ('encode')
     call reset_hwm()
     t0 = omp_get_wtime()
     call CompactEncode(boxes, n, cl, st)
     t1 = omp_get_wtime() - t0
     if (st /= 0) error stop 'encode failed'
     hwm = hwm_bytes()
     call report('encode', hwm, t1)
     call reset_hwm()
     t0 = omp_get_wtime()
     call CompactPack(cl)
     t1 = omp_get_wtime() - t0
     hwm = hwm_bytes()
     call report('pack', hwm, t1)
     deallocate(boxes)
     rss_after = rss_bytes()
     write(*,'(a,i0,a,f8.3)') 'REST n=', n, ' B_per_box=', real(max(0_int64, rss_after - rss_base), real64) / n
     call digest_cold(cl)
  case ('merge')
     allocate(parts(np))
     np8 = np
     do p = 1, np
        block
          integer(kind=int64) :: a0, a1
          a0 = (p - 1) * n / np8 + 1; a1 = p * n / np8
          call CompactEncode(boxes(a0:a1), a1 - a0 + 1, parts(p), st)
          if (st /= 0) error stop 'part encode failed'
          call CompactPack(parts(p))
        end block
     end do
     deallocate(boxes)
     rss_in = rss_bytes()
     call reset_hwm()
     t0 = omp_get_wtime()
     call CompactMergeParts(parts, np, cl, st)
     t1 = omp_get_wtime() - t0
     if (st /= 0) error stop 'merge failed'
     hwm = hwm_bytes()
     call report('merge', hwm, t1)
     call CompactPack(cl)
     call digest_cold(cl)
  case ('save')
     call move_alloc(boxes, L%layer_boxes)
     L%n_used = n; L%n_alloc = n
     call reset_hwm()
     t0 = omp_get_wtime()
     call SaveLayerToSnap(L, 'compact_peak_tmp.snap', 1)
     t1 = omp_get_wtime() - t0
     hwm = hwm_bytes()
     call report('save', hwm, t1)
     call digest_file('compact_peak_tmp.snap')
  case default
     error stop 'mode must be encode|merge|save'
  end select

contains

  subroutine report(phase, hwm, t)
    character(*), intent(in) :: phase
    integer(kind=int64), intent(in) :: hwm
    real(kind=real64), intent(in) :: t
    write(*,'(a,a,a,i0,a,f8.3,a,f8.3,a,f9.4)') 'PEAK ', phase, ' n=', n, &
         ' total_B_per_box=', real(hwm - rss_base, real64) / n, &
         ' transient_B_per_box=', real(max(0_int64, hwm - rss_in), real64) / n, ' sec=', t
  end subroutine report

  !> Deterministic layer: nshape (w,h) shapes, centres on a 5-DBU grid, ~0.1% duplicates.
  subroutine gen_boxes(b, n, nshape)
    type(Box), intent(out) :: b(:)
    integer(kind=int64), intent(in) :: n, nshape
    integer(kind=int64) :: i, r, s, side, x, y, w, hh
    side = max(1000_int64, int(sqrt(real(n, real64)) * 40.0_real64, int64))
    !$omp parallel do private(r, s, x, y, w, hh) schedule(static)
    do i = 1, n
       r = mix(i - mod(i, 997_int64) / 996_int64)    ! every 997th box repeats its predecessor
       s = mod(iand(r, 65535_int64), nshape)
       w = 10 + 2 * s; hh = 10 * (1 + mod(s * 7, 53_int64))
       x = 5 * mod(iand(shiftr(r, 16), int(z'FFFFFF', int64)), side)
       y = 5 * mod(iand(shiftr(r, 40), int(z'FFFFFF', int64)), side)
       b(i)%x1 = int(x, int32); b(i)%y1 = int(y, int32)
       b(i)%x2 = int(x + w, int32); b(i)%y2 = int(y + hh, int32)
    end do
  end subroutine gen_boxes

  pure integer(kind=int64) function mix(v) result(z)
    integer(kind=int64), intent(in) :: v
    z = v * int(z'9E3779B97F4A7C15', int64)
    z = ieor(z, shiftr(z, 30)) * int(z'BF58476D1CE4E5B9', int64)
    z = ieor(z, shiftr(z, 27)) * int(z'94D049BB133111EB', int64)
    z = iand(ieor(z, shiftr(z, 31)), huge(z))
  end function mix

  subroutine digest_cold(c)
    type(CompactLayer), intent(in) :: c
    integer(kind=int64) :: k, hh
    hh = c%n * 31 + c%ox * 7 + c%oy * 11 + c%grid * 13 + c%cbits * 17 + c%sbits * 19 + c%nblk
    do k = 1, size(c%packed, kind=int64)
       hh = mix(ieor(hh, c%packed(k)) + k)
    end do
    do k = 1, c%nblk
       hh = mix(ieor(hh, c%blk_base(k)) + int(c%blk_width(k), int64) + c%blk_bitoff(k))
       hh = mix(hh + c%blk_mbr(k)%x1 + 3 * c%blk_mbr(k)%y1 + 5 * c%blk_mbr(k)%x2 + 7 * c%blk_mbr(k)%y2)
    end do
    do k = 1, size(c%shape_w, kind=int64)
       hh = mix(hh + c%shape_w(k) * 65537_int64 + c%shape_h(k))
    end do
    if (allocated(c%sidpack)) then
       do k = 1, size(c%sidpack, kind=int64)
          hh = mix(ieor(hh, c%sidpack(k)) + k)
       end do
    end if
    write(*,'(a,z16.16,a,i0,a,l1)') 'DIGEST ', hh, ' nunique=', c%n, ' wide=', c%wide
  end subroutine digest_cold

  subroutine digest_file(fn)
    character(*), intent(in) :: fn
    integer :: u, ios
    integer(kind=int64) :: sz, k, hh
    integer(kind=1), allocatable :: buf(:)
    open(newunit=u, file=fn, access='stream', form='unformatted', status='old')
    inquire(unit=u, size=sz)
    allocate(buf(sz))
    read(u, iostat=ios) buf
    close(u, status='delete')
    hh = sz
    do k = 1, sz
       hh = hh * 1099511628211_int64 + int(buf(k), int64)
    end do
    write(*,'(a,z16.16,a,i0)') 'DIGEST ', hh, ' bytes=', sz
  end subroutine digest_file

  integer(kind=int64) function status_kb(key) result(v)
    character(*), intent(in) :: key
    character(len=256) :: line
    integer :: u, ios
    v = 0
    open(newunit=u, file='/proc/self/status', action='read', iostat=ios)
    if (ios /= 0) return
    do
       read(u, '(a)', iostat=ios) line
       if (ios /= 0) exit
       if (line(1:len(key)) == key) then
          read(line(len(key)+1:), *) v
          exit
       end if
    end do
    close(u)
  end function status_kb

  integer(kind=int64) function rss_bytes()
    rss_bytes = 1024_int64 * status_kb('VmRSS:')
  end function rss_bytes

  integer(kind=int64) function hwm_bytes()
    hwm_bytes = 1024_int64 * status_kb('VmHWM:')
  end function hwm_bytes

  subroutine reset_hwm()
    use iso_c_binding, only: c_int, c_char, c_null_char, c_size_t, c_long
    interface
       integer(c_int) function c_open(path, flags) bind(c, name='open')
         import :: c_int, c_char
         character(kind=c_char), intent(in) :: path(*)
         integer(c_int), value :: flags
       end function c_open
       integer(c_long) function c_write(fd, buf, cnt) bind(c, name='write')
         import :: c_int, c_char, c_size_t, c_long
         integer(c_int), value :: fd
         character(kind=c_char), intent(in) :: buf(*)
         integer(c_size_t), value :: cnt
       end function c_write
       integer(c_int) function c_close(fd) bind(c, name='close')
         import :: c_int
         integer(c_int), value :: fd
       end function c_close
    end interface
    integer(c_int) :: fd, rc
    integer(c_long) :: nw
    fd = c_open('/proc/self/clear_refs' // c_null_char, 1_c_int)   ! O_WRONLY
    if (fd < 0) error stop 'cannot reset VmHWM (/proc/self/clear_refs)'
    nw = c_write(fd, '5', 1_c_size_t)
    rc = c_close(fd)
    if (nw /= 1) error stop 'cannot reset VmHWM (write)'
  end subroutine reset_hwm
end program compact_peak
