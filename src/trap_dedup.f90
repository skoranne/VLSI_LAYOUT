! File   : trap_dedup.f90
! Author : Sandeep Koranne (C) 2026. All rights reserved.
! Purpose: content-deduplicated store of a canonical trapezoid set (design note: TRAP_DEDUP.md).
!
! A stored set is exact and queryable: TrapDedupDecode gives back the very same trapezoids
! (bit identical, as a multiset; sort both sides with trap_less to compare) and
! TrapDedupDecodeBand gives the trapezoids meeting a row range. Nothing is counted or
! extrapolated here; every trapezoid of the input is reproduced from the store.
!
! Representation
!   1. Clusters. The set is partitioned into clusters: connected components of the relation
!      "the integer hulls [floor x_l(Y), ceil x_r(Y)] of two trapezoids overlap on a row Y that
!      is the bottom or top row of both" (vertical closure contact, slightly conservative). The
!      relation is computed from the geometry only, and floor/ceil commute with integer shifts,
!      so a translated copy of a region is partitioned into translated copies of its clusters.
!      The partition is only a compression device: any partition decodes exactly.
!   2. Normalisation by an exact integer translation. A side (ax, k, dx, dy) of a trapezoid
!      with lower row y1 is the lattice line through (ax, y1 - k) with primitive direction
!      (dx, dy). Translating by (tx, ty) (integers) maps the line's lattice points
!      (ax + j dx, y1 - k + j dy) to (ax + tx + j dx, y1 + ty - k + j dy): these are exactly the
!      lattice points of the translated line, and the highest one at or below the new lower row
!      y1 + ty is still j = 0. So the canonical encoding (invariant I3) of the translate is
!      y1+ty, y2+ty, (ax+tx, k, dx, dy) for both sides: k, dx, dy never change, and the round
!      trip (subtract then add the same integers) is exact. trap_less compares the fields
!      (y1, l.ax, l.k, l.dx, l.dy, y2, r.ax, ...) lexicographically; a translation adds the same
!      constant to y1 and y2 and to l.ax and r.ax of every trapezoid, so it preserves the
!      canonical order. A cluster is normalised by (tx, ty) = (l.ax, y1) of its first trapezoid in
!      canonical order (its lowest row, so normalised rows start at 0).
!   3. Dictionary. Normalised clusters are hashed (64-bit) and compared field by field on a
!      hash hit; each distinct cluster is stored once, concatenated, in the TrapCold form
!      (delta columns + byte shuffle + zstd, trap_compact.f90), plus its size (varint, zstd).
!   4. Placements. Each cluster occurrence is a placement (u, tx, ty). The placements of one
!      dictionary entry u are encoded as records:
!        * pattern record (p, bx, by, missing list): pattern p is a list of relative offsets
!          (the instance offsets of an array, discovered automatically as the most frequent
!          relative placement lists); the record means u at (bx, by) + m for every member m of
!          p except the listed missing members (a cluster that a seam row cuts differently in
!          a few instances is missing there and stored separately);
!        * run record (bx, by, cnt, px, py): OASIS-style arithmetic progression, cnt >= 1.
!      Records are sorted by u, written as delta / zigzag varints (one interleaved stream per
!      thread block, field->stream map stored) and zstd'ed.
!   bytes(store) = dictionary + sizes + patterns + records + a fixed header, all counted.
!
! No type-bound procedures, no class(): plain types (ifx RTTI hazard, AGENTS.md).
module TrapDedupModule
  use iso_fortran_env, only: int8, int32, int64, real64
  use iso_c_binding
  use omp_lib
  use TrapezoidModule, only: Trapezoid, TrapSide, side_x_floor, side_x_ceil, trap_less, trap_clip_y, &
                             trap_sort
  use TrapCompactModule
  use CompactLayerModule, only: CompactSortPairs
  use GeomBackendModule, only: K_SCHEME_PLAIN, gb_require_plain
  implicit none
  private

  integer, parameter :: K_MAXPAT = 255          !< patterns kept
  integer, parameter :: K_MINPAT = 3            !< shortest pattern
  integer(int64), parameter :: K_HDR = 64       !< fixed header bytes counted in TrapDedupBytes
  integer, parameter :: K_NCOL = 6              !< record fields: tag, pattern, dbx, dby, params, missing
  !> field -> stream. Default: one interleaved stream (measured smaller than column-major on SDT16:
  !> zstd matches whole repeated records). MAGPARSER_DEDUP_COLMAP="a b c d e f" overrides.

  real(real64), save :: dprof(12) = 0                      !< MAGPARSER_DEDUP_PROF=1 phase times (serial callers)
  integer(int64), parameter :: K_SEAL = 4194304_int64      !< stream: dictionary traps per sealed TrapCold chunk
  integer(int64), parameter :: K_RCHUNK = 33554432_int64   !< stream: raw record bytes per zstd chunk

  !> One zstd'ed chunk of the record stream of a streamed store (ver 2).
  type, public :: ZChunk
     integer(int64) :: nrec = 0, raw = 0
     integer(int8), allocatable :: z(:)
  end type ZChunk

  !> The stored set (all of it is counted by TrapDedupBytes).
  !> ver 1: whole-set encoder (one TrapCold dictionary, one record stream).
  !> ver 2: streaming band encoder (dictionary in sealed TrapCold chunks dch, records in chunks rch).
  type, public :: TrapDedup
     integer :: ver = 1
     integer(int64) :: n = 0            !< trapezoids represented
     integer(int64) :: nclu = 0         !< cluster occurrences (placements)
     integer(int64) :: nu = 0           !< distinct (normalised) clusters
     integer(int64) :: nut = 0          !< trapezoids in the dictionary
     integer(int64) :: npat = 0, nrec = 0
     integer :: cm(K_NCOL) = 1          !< record field -> stream map (colmap at encode time)
     !> block scheme of the dictionary geometry (GeomBackendModule; 0 plain, FHE ids reserved).
     !> The placement records (lattice / runs) are structure, kept in the clear by default.
     integer(int32) :: scheme = K_SCHEME_PLAIN
     type(TrapCold) :: dict
     integer(int64) :: rawsz = 0, rawpat = 0, rawrec = 0
     integer(int8), allocatable :: zsz(:), zpat(:), zrec(:)
     integer(int64) :: ndch = 0, nrch = 0
     type(TrapCold), allocatable :: dch(:)
     type(ZChunk), allocatable :: rch(:)
     ! statistics (not needed to decode)
     integer(int64) :: nrec_pat = 0, nrec_run = 0, nrec_one = 0, nmiss = 0, npl_pat = 0, npl_run = 0
     integer(int64) :: nu_single = 0, nut_single = 0   !< dictionary entries placed once
     real(real64) :: t_cluster = 0, t_dict = 0, t_place = 0, t_total = 0
  end type TrapDedup

  !> Decoded control data of a store (dictionary trapezoids + records), for band queries.
  !> Records: pattern records cover members rk0..rk1 of pattern rp minus the missing list
  !> rmiss(rmoff(k)+1 : rmoff(k+1)) (absolute member numbers, ascending); runs/singles (rp = 0)
  !> cover rcnt occurrences (rbx + j*rpx, rby + j*rpy). The band index (built by Open) groups the
  !> records by (pattern, height class) and sorts each group by its row key, so a band query
  !> visits only the records whose occurrences can meet the queried rows.
  type, public :: TrapDedupView
     integer(int64) :: nu = 0, nrec = 0, npat = 0, n = 0
     type(Trapezoid), allocatable :: u(:)
     integer(int64), allocatable :: uoff(:)         !< nu+1, 0-based trap offsets
     integer(int32), allocatable :: uh(:)           !< normalised cluster height (max y2)
     integer(int64), allocatable :: poff(:)         !< npat+1
     integer(int32), allocatable :: pdx(:), pdy(:)
     integer(int32), allocatable :: ru(:), rp(:), rbx(:), rby(:), rcnt(:), rpx(:), rpy(:), rk0(:), rk1(:)
     integer(int64), allocatable :: rmoff(:)        !< nrec+1
     integer(int32), allocatable :: rmiss(:)
     ! band index
     integer(int64) :: ng = 0
     integer(int32), allocatable :: gp(:)           !< group pattern (0: runs / singles)
     integer(int64), allocatable :: gU(:)           !< max cluster height (pattern) / max span (runs)
     integer(int64), allocatable :: goff(:)         !< ng+1
     integer(int32), allocatable :: gidx(:)         !< record ids, sorted by gkey within a group
     integer(int64), allocatable :: gkey(:)         !< base row (pattern) / span start row (runs)
  end type TrapDedupView

  type :: ByteStream
     integer(int64) :: n = 0
     integer(int8), allocatable :: b(:)
  end type ByteStream

  !> Records of one band before they are written (8 fields per record, see batch_emit).
  type :: RecBatch
     integer(int64) :: n = 0, nm = 0
     integer(int64), allocatable :: f(:), moff(:)
     integer(int32), allocatable :: miss(:)
  end type RecBatch

  !> Streaming band encoder state (TrapDedupStream*). Memory: the dictionary (exact compare keys
  !> in an arena + sealed TrapCold chunks), the open pattern records, and one band.
  type, public :: TrapDedupStream
     integer(int64) :: n = 0, nclu = 0, nbands = 0
     integer(int64) :: ylast = -huge(1_int64)
     ! dictionary: canonical varint serialisations (exact compare), entry tables, hash table
     integer(int8), allocatable :: ar(:)
     integer(int64) :: arn = 0
     integer(int64) :: nu = 0, nut = 0
     integer(int64), allocatable :: eoff(:)                  !< arena start (0-based) of entry, nu+1 used
     integer(int32), allocatable :: ecnt(:), enpl(:)          !< traps, placements of entry
     integer(int64), allocatable :: ehash(:)
     integer(int64), allocatable :: tab(:)                   !< hash slot -> entry id (0 empty)
     integer(int64) :: tcap = 0
     ! sealed dictionary
     integer(int64) :: nsu = 0, ndch = 0
     type(TrapCold), allocatable :: dch(:)
     ! pattern from frames (array instances): members sorted by (oy, ox)
     integer(int64) :: nf = 0
     integer(int32), allocatable :: pdx(:), pdy(:)
     integer(int64), allocatable :: fox(:), foy(:)
     real(real64) :: qx(4) = 0, qy(4) = 0, qymin = 0, qymax = 0, qsgn = 1
     ! open pattern records
     integer(int64) :: nopen = 0, ocap = 0, nofree = 0
     integer(int32), allocatable :: ou(:), obx(:), oby(:), ok0(:), okl(:), ocnt(:), omh(:), omt(:), onm(:)
     integer(int32), allocatable :: ofree(:)
     integer(int32), allocatable :: otab(:)                  !< slot -> record (0 empty, -1 deleted)
     integer(int64) :: otcap = 0, otn = 0, ottomb = 0
     integer(int64), allocatable :: hk(:)                    !< min-heap of close rows
     integer(int32), allocatable :: hid(:)
     integer(int64) :: hn = 0
     integer(int32), allocatable :: mk(:), mnx(:)            !< missing-member pool (linked lists)
     integer(int64) :: mn = 0, mfree = 0
     ! record output
     type(ByteStream) :: Br
     integer(int64) :: brec = 0, pu = 0, pbx = 0, pby = 0
     integer(int64) :: nrch = 0
     type(ZChunk), allocatable :: rch(:)
     ! statistics
     integer(int64) :: nrec = 0, nrec_pat = 0, nrec_run = 0, nrec_one = 0, nmiss = 0, npl_pat = 0, npl_run = 0
     integer(int64) :: peak_mem = 0
     ! seam statistics (TrapDedupStreamSetSeam): traps of clusters touching a seam row y = kG, and
     ! the arena bytes of the new dictionary entries among them / among all new entries
     integer(int64) :: seam = 0, n_seam = 0, ar_seam_new = 0
     real(real64) :: t_cluster = 0, t_dict = 0, t_place = 0, t_seal = 0, t_total = 0
  end type TrapDedupStream

  public :: TrapDedupEncode, TrapDedupDecode, TrapDedupOpen, TrapDedupDecodeBand, TrapDedupBytes
  public :: TrapDedupRelease, TrapDedupViewRelease, TrapDedupStatsLine
  public :: TrapDedupStreamSetFrames, TrapDedupStreamAppend, TrapDedupStreamFinish, TrapDedupStreamBytes
  public :: TrapDedupStreamMem, TrapDedupStreamRelease, TrapDedupWrite, TrapDedupRead
  public :: TrapDedupStreamSetSeam, TrapDedupStreamStatsLine

  interface
     function ZSTD_compressBound(n) bind(c, name='ZSTD_compressBound')
       import :: c_size_t
       integer(c_size_t), value :: n
       integer(c_size_t) :: ZSTD_compressBound
     end function ZSTD_compressBound
     function ZSTD_compress(dst, cap, src, n, lev) bind(c, name='ZSTD_compress')
       import :: c_ptr, c_size_t, c_int
       type(c_ptr), value :: dst, src
       integer(c_size_t), value :: cap, n
       integer(c_int), value :: lev
       integer(c_size_t) :: ZSTD_compress
     end function ZSTD_compress
     function ZSTD_decompress(dst, cap, src, n) bind(c, name='ZSTD_decompress')
       import :: c_ptr, c_size_t
       type(c_ptr), value :: dst, src
       integer(c_size_t), value :: cap, n
       integer(c_size_t) :: ZSTD_decompress
     end function ZSTD_decompress
     function ZSTD_isError(code) bind(c, name='ZSTD_isError')
       import :: c_size_t, c_int
       integer(c_size_t), value :: code
       integer(c_int) :: ZSTD_isError
     end function ZSTD_isError
  end interface

contains

  ! ------------------------------------------------------------------ small helpers

  integer(int64) function TrapDedupBytes(S)
    type(TrapDedup), intent(in) :: S
    TrapDedupBytes = K_HDR + TrapColdBytes(S%dict)
    if (allocated(S%zsz)) TrapDedupBytes = TrapDedupBytes + size(S%zsz, kind=int64)
    if (allocated(S%zpat)) TrapDedupBytes = TrapDedupBytes + size(S%zpat, kind=int64)
    if (allocated(S%zrec)) TrapDedupBytes = TrapDedupBytes + size(S%zrec, kind=int64)
    block
      integer(int64) :: i
      ! ver 2: every chunk, with its offset table (dictionary) / 16 B header (records)
      do i = 1, S%ndch
         TrapDedupBytes = TrapDedupBytes + TrapColdBytes(S%dch(i)) + 8 * (S%dch(i)%nch + 2)
      end do
      do i = 1, S%nrch
         TrapDedupBytes = TrapDedupBytes + size(S%rch(i)%z, kind=int64) + 16
      end do
    end block
  end function TrapDedupBytes

  subroutine TrapDedupRelease(S)
    type(TrapDedup), intent(inout) :: S
    type(TrapDedup) :: empty
    call TrapColdRelease(S%dict)
    if (allocated(S%dch)) deallocate(S%dch)
    if (allocated(S%rch)) deallocate(S%rch)
    if (allocated(S%zsz)) deallocate(S%zsz)
    if (allocated(S%zpat)) deallocate(S%zpat)
    if (allocated(S%zrec)) deallocate(S%zrec)
    S = empty
  end subroutine TrapDedupRelease

  subroutine TrapDedupViewRelease(V)
    type(TrapDedupView), intent(inout) :: V
    type(TrapDedupView) :: empty
    V = empty
  end subroutine TrapDedupViewRelease

  function TrapDedupStatsLine(S) result(s_)
    type(TrapDedup), intent(in) :: S
    character(len=600) :: s_
    integer(int64) :: zs, zp, zr
    integer(int64) :: zd, i
    zs = 0; zp = 0; zr = 0
    if (allocated(S%zsz)) zs = size(S%zsz, kind=int64)
    if (allocated(S%zpat)) zp = size(S%zpat, kind=int64)
    if (allocated(S%zrec)) zr = size(S%zrec, kind=int64)
    zd = TrapColdBytes(S%dict)
    do i = 1, S%ndch
       zd = zd + TrapColdBytes(S%dch(i)) + 8 * (S%dch(i)%nch + 2)
    end do
    do i = 1, S%nrch
       zr = zr + size(S%rch(i)%z, kind=int64) + 16
    end do
    write(s_, '(a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a,i0)') &
         'ver=', S%ver, ' n=', S%n, ' clusters=', S%nclu, ' uniq=', S%nu, ' uniq_traps=', S%nut, &
         ' uniq_once=', S%nu_single, ' uniq_once_traps=', S%nut_single, ' patterns=', S%npat, &
         ' records=', S%nrec, ' pat_rec=', S%nrec_pat, ' run_rec=', S%nrec_run, ' one_rec=', S%nrec_one, &
         ' missing=', S%nmiss, ' B_dict=', zd, ' B_sizes=', zs, ' B_pat=', zp, &
         ' B_rec=', zr, ' B_total=', TrapDedupBytes(S)
  end function TrapDedupStatsLine

  function colmap() result(cm)
    integer :: cm(K_NCOL)
    character(len=64) :: v
    integer :: ln, ist
    cm = 1
    call get_environment_variable('MAGPARSER_DEDUP_COLMAP', v, ln, ist)
    if (ist == 0 .and. ln > 0) then
       read(v, *, iostat=ist) cm
       if (ist /= 0 .or. any(cm < 1) .or. any(cm > K_NCOL)) cm = 1
    end if
  end function colmap

  pure elemental integer(int64) function zz64(v)
    integer(int64), intent(in) :: v
    zz64 = ieor(ishft(v, 1), ishft(v, -63) * (-1_int64))
  end function zz64

  pure elemental integer(int64) function unzz64(u)
    integer(int64), intent(in) :: u
    unzz64 = ieor(ishft(u, -1), -iand(u, 1_int64))
  end function unzz64

  subroutine bs_put(B, v)                   ! unsigned LEB128 varint (v >= 0)
    type(ByteStream), intent(inout) :: B
    integer(int64), intent(in) :: v
    integer(int64) :: x
    integer(int8), allocatable :: g(:)
    if (.not. allocated(B%b)) allocate(B%b(4096))
    if (B%n + 10 > size(B%b, kind=int64)) then
       allocate(g(2 * size(B%b, kind=int64) + 16)); g(1:B%n) = B%b(1:B%n); call move_alloc(g, B%b)
    end if
    x = v
    do
       if (x < 128_int64) then
          B%n = B%n + 1; B%b(B%n) = int(x - merge(256_int64, 0_int64, x > 127), int8)
          exit
       end if
       B%n = B%n + 1
       B%b(B%n) = int(ior(iand(x, 127_int64), 128_int64) - 256_int64, int8)
       x = ishft(x, -7)
    end do
  end subroutine bs_put

  integer(int64) function bs_get(b, pos)
    integer(int8), intent(in) :: b(:)
    integer(int64), intent(inout) :: pos
    integer(int64) :: v, sh, c
    v = 0; sh = 0
    do
       pos = pos + 1
       c = iand(int(b(pos), int64), 255_int64)
       v = ior(v, ishft(iand(c, 127_int64), sh))
       if (c < 128_int64) exit
       sh = sh + 7
    end do
    bs_get = v
  end function bs_get

  subroutine bs_cat(A, B)                   ! A := A // B
    type(ByteStream), intent(inout) :: A
    type(ByteStream), intent(in) :: B
    integer(int8), allocatable :: g(:)
    if (B%n == 0) return
    if (.not. allocated(A%b)) allocate(A%b(max(4096_int64, B%n)))
    if (A%n + B%n > size(A%b, kind=int64)) then
       allocate(g(A%n + B%n + 16)); g(1:A%n) = A%b(1:A%n); call move_alloc(g, A%b)
    end if
    A%b(A%n + 1:A%n + B%n) = B%b(1:B%n); A%n = A%n + B%n
  end subroutine bs_cat

  subroutine zpack(B, z, lev, status)
    type(ByteStream), intent(inout), target :: B
    integer(int8), allocatable, intent(out) :: z(:)
    integer, intent(in) :: lev
    integer, intent(inout) :: status
    integer(int8), allocatable, target :: tmp(:)
    integer(c_size_t) :: cap, r
    if (B%n == 0) then
       allocate(z(0)); return
    end if
    cap = ZSTD_compressBound(int(B%n, c_size_t))
    allocate(tmp(cap))
    r = ZSTD_compress(c_loc(tmp), cap, c_loc(B%b), int(B%n, c_size_t), int(lev, c_int))
    if (ZSTD_isError(r) /= 0) then
       status = 1; allocate(z(0)); return
    end if
    allocate(z(r)); z = tmp(1:r)
  end subroutine zpack

  subroutine zunpack(z, n, b, status)
    integer(int8), intent(in), target, contiguous :: z(:)
    integer(int64), intent(in) :: n
    integer(int8), allocatable, target, intent(out) :: b(:)
    integer, intent(inout) :: status
    integer(c_size_t) :: r
    allocate(b(max(1_int64, n)))
    if (n == 0) return
    r = ZSTD_decompress(c_loc(b), int(n, c_size_t), c_loc(z), int(size(z, kind=int64), c_size_t))
    if (ZSTD_isError(r) /= 0 .or. r /= int(n, c_size_t)) status = 1
  end subroutine zunpack

  pure elemental integer(int64) function mix64(x)
    integer(int64), intent(in) :: x
    integer(int64) :: z
    z = x + (-7046029254386353131_int64)            ! 0x9E3779B97F4A7C15
    z = ieor(z, ishft(z, -30)) * (-4658895280553007687_int64)
    z = ieor(z, ishft(z, -27)) * (-7723592293110705685_int64)
    mix64 = ieor(z, ishft(z, -31))
  end function mix64

  integer(int64) function find_root(par, i)
    integer(int32), intent(inout) :: par(:)
    integer(int64), intent(in) :: i
    integer(int64) :: r, j, nx
    r = i
    do while (par(r) /= r)
       r = par(r)
    end do
    j = i
    do while (par(j) /= r)
       nx = par(j); par(j) = int(r, int32); j = nx
    end do
    find_root = r
  end function find_root

  !> Translate t by (tx, ty); exact (see the header): only y1, y2, l%ax, r%ax change.
  pure elemental function tshift(t, tx, ty) result(o)
    type(Trapezoid), intent(in) :: t
    integer(int32), intent(in) :: tx, ty
    type(Trapezoid) :: o
    o = t
    o%y1 = t%y1 + ty; o%y2 = t%y2 + ty; o%l%ax = t%l%ax + tx; o%r%ax = t%r%ax + tx
  end function tshift

  ! ------------------------------------------------------------------ encode

  !> Encode t(1:n) (any order; a canonical, interior-disjoint set is the intended input).
  !> status: 0 ok, 1 zstd error, 2 too many trapezoids (n > 2**30).
  subroutine TrapDedupEncode(t, n, S, status)
    type(Trapezoid), intent(in) :: t(:)
    integer(int64), intent(in) :: n
    type(TrapDedup), intent(inout) :: S
    integer, intent(out) :: status
    integer(int64), parameter :: B30 = 1073741824_int64, B31 = 2147483648_int64, B32 = 4294967296_int64
    integer(int64), allocatable :: coff(:), chash(:), tab(:), ucnt(:), uoff(:), plk(:)
    integer(int64), allocatable :: plx(:), ply(:)
    integer(int32), allocatable :: corder(:), cu(:), ctx(:), cty(:)
    integer(int32), allocatable :: pl(:), crep(:)
    type(Trapezoid), allocatable :: ct(:), ut(:)
    integer(int64) :: j, m, nclu, c, h, slot, mask, nu, a, z, k
    integer(int64) :: nut
    integer :: st
    logical :: eq
    real(real64) :: t0, t1
    type(ByteStream) :: Bsz
    t0 = omp_get_wtime()
    call TrapDedupRelease(S)
    status = 0
    S%n = n
    if (n > B30) then
       status = 2; return
    end if
    if (n == 0) then
       allocate(S%zsz(0), S%zpat(0), S%zrec(0)); return
    end if
    ! ---- 1. clusters: union of trapezoids whose integer hulls overlap on a shared bottom/top row
    call make_clusters(t, n, ct, coff, nclu, ctx, cty, corder)
    S%nclu = nclu
    ! hash of every normalised cluster
    allocate(chash(nclu))
    !$omp parallel do schedule(dynamic, 256) private(a, z, m, h, j)
    do c = 1, nclu
       a = coff(c) + 1; z = coff(c + 1); m = z - a + 1
       h = mix64(m)
       do j = a, z
          h = mix64(ieor(h, int(ct(j)%y1 - cty(c), int64) + ishft(int(ct(j)%y2 - cty(c), int64), 32)))
          h = mix64(ieor(h, int(ct(j)%l%ax - ctx(c), int64) + ishft(int(ct(j)%r%ax - ctx(c), int64), 32)))
          h = mix64(ieor(h, int(ct(j)%l%k, int64) + ishft(int(ct(j)%r%k, int64), 32)))
          h = mix64(ieor(h, int(ct(j)%l%dx, int64) + ishft(int(ct(j)%r%dx, int64), 32)))
          h = mix64(ieor(h, int(ct(j)%l%dy, int64) + ishft(int(ct(j)%r%dy, int64), 32)))
       end do
       chash(c) = h
    end do
    !$omp end parallel do
    t1 = omp_get_wtime(); S%t_cluster = t1 - t0
    ! ---- 2. dictionary: distinct normalised clusters, numbered by first occurrence
    mask = 1
    do while (mask < 2 * nclu)
       mask = 2 * mask
    end do
    allocate(tab(mask), cu(nclu), crep(nclu))
    tab = 0
    nu = 0; nut = 0
    mask = mask - 1
    do k = 1, nclu
       c = corder(k)
       slot = iand(chash(c), mask) + 1
       do
          if (tab(slot) == 0) then
             nu = nu + 1; tab(slot) = c; cu(c) = int(nu, int32); crep(nu) = int(c, int32)
             nut = nut + (coff(c + 1) - coff(c))
             exit
          end if
          j = tab(slot)
          if (chash(j) == chash(c)) then
             eq = same_norm(ct(coff(c) + 1:coff(c + 1)), ctx(c), cty(c), ct(coff(j) + 1:coff(j + 1)), ctx(j), cty(j))
             if (eq) then
                cu(c) = cu(j); exit
             end if
          end if
          slot = iand(slot, mask) + 1
       end do
    end do
    deallocate(tab)
    S%nu = nu; S%nut = nut
    allocate(ut(nut), uoff(nu + 1))
    uoff(1) = 0
    do k = 1, nu
       c = crep(k)
       uoff(k + 1) = uoff(k) + (coff(c + 1) - coff(c))
    end do
    !$omp parallel do schedule(dynamic, 256) private(c, j)
    do k = 1, nu
       c = crep(k)
       do j = 1, coff(c + 1) - coff(c)
          ut(uoff(k) + j) = tshift(ct(coff(c) + j), -ctx(c), -cty(c))
       end do
    end do
    !$omp end parallel do
    deallocate(ct, crep)
    call TrapColdEncode(ut, nut, S%dict, st)
    if (st /= 0) status = 1
    do k = 1, nu
       call bs_put(Bsz, uoff(k + 1) - uoff(k))
    end do
    S%rawsz = Bsz%n
    call zpack(Bsz, S%zsz, 9, status)
    deallocate(ut)
    t0 = omp_get_wtime(); S%t_dict = t0 - t1
    ! ---- 3. placements: per dictionary entry, sorted by (ty, tx) (= cluster order)
    allocate(ucnt(nu), pl(nclu), plk(nclu))
    ucnt = 0
    do c = 1, nclu
       ucnt(cu(c)) = ucnt(cu(c)) + 1
    end do
    deallocate(uoff); allocate(uoff(nu + 1))
    uoff(1) = 0
    do k = 1, nu
       uoff(k + 1) = uoff(k) + ucnt(k)
    end do
    ucnt = uoff(1:nu)
    do k = 1, nclu
       c = corder(k)
       ucnt(cu(c)) = ucnt(cu(c)) + 1; pl(ucnt(cu(c))) = int(c, int32)
    end do
    allocate(plx(nclu), ply(nclu))
    do k = 1, nclu
       c = pl(k); plk(k) = (int(cty(c), int64) + B30) * B32 + (int(ctx(c), int64) + B31)
       plx(k) = ctx(c); ply(k) = cty(c)
    end do
    S%nu_single = 0; S%nut_single = 0
    do k = 1, nu
       if (uoff(k + 1) - uoff(k) == 1) then
          S%nu_single = S%nu_single + 1
          c = pl(uoff(k) + 1); S%nut_single = S%nut_single + (coff(c + 1) - coff(c))
       end if
    end do
    deallocate(ucnt, corder, chash, coff, cu, ctx, cty, pl)
    call encode_placements(nu, uoff, plk, plx, ply, S, status)
    S%t_place = omp_get_wtime() - t0
    S%t_total = S%t_cluster + S%t_dict + S%t_place
  contains
    logical function same_norm(a_, ax_, ay_, b_, bx_, by_)
      type(Trapezoid), intent(in) :: a_(:), b_(:)
      integer(int32), intent(in) :: ax_, ay_, bx_, by_
      integer(int64) :: q
      same_norm = .false.
      if (size(a_) /= size(b_)) return
      do q = 1, size(a_, kind=int64)
         if (a_(q)%y1 - ay_ /= b_(q)%y1 - by_ .or. a_(q)%y2 - ay_ /= b_(q)%y2 - by_) return
         if (a_(q)%l%ax - ax_ /= b_(q)%l%ax - bx_ .or. a_(q)%r%ax - ax_ /= b_(q)%r%ax - bx_) return
         if (a_(q)%l%k /= b_(q)%l%k .or. a_(q)%l%dx /= b_(q)%l%dx .or. a_(q)%l%dy /= b_(q)%l%dy) return
         if (a_(q)%r%k /= b_(q)%r%k .or. a_(q)%r%dx /= b_(q)%r%dx .or. a_(q)%r%dy /= b_(q)%r%dy) return
      end do
      same_norm = .true.
    end function same_norm
  end subroutine TrapDedupEncode

  !> Clusters of t(1:n) (see the header, 1.): ct = the trapezoids grouped by cluster, cluster c is
  !> ct(coff(c)+1 : coff(c+1)) in canonical order, anchored at (ctx(c), cty(c)) = (l%ax, y1) of its
  !> first trapezoid ((0, 0) when normalising would overflow int32); corder = the clusters in
  !> order of their anchor (y1, l%ax), which makes every numbering derived from it deterministic.
  !> Edge discovery runs in parallel over row chunks of the sorted events; the union-find that
  !> joins the edges is serial (path halving, union by smaller index).
  subroutine make_clusters(t, n, ct, coff, nclu, ctx, cty, corder)
    type(Trapezoid), intent(in) :: t(:)
    integer(int64), intent(in) :: n
    type(Trapezoid), allocatable, intent(inout) :: ct(:)
    integer(int64), allocatable, intent(inout) :: coff(:)
    integer(int64), intent(out) :: nclu
    integer(int32), allocatable, intent(inout) :: ctx(:), cty(:), corder(:)
    integer(int64), parameter :: B30 = 1073741824_int64, B31 = 2147483648_int64, B32 = 4294967296_int64
    integer(int64), allocatable :: key(:), cnt(:), ckey(:), cb(:), ne(:)
    integer(int32), allocatable :: ev(:), par(:), hi(:), cid(:), ea(:), eb(:)
    integer(int64) :: i, j, e, y, lo, nev, a, z, c, m, nch, ich, ntot
    integer :: nth
    real(real64) :: tq
    if (allocated(ct)) deallocate(ct)
    if (allocated(coff)) deallocate(coff)
    if (allocated(ctx)) deallocate(ctx)
    if (allocated(cty)) deallocate(cty)
    if (allocated(corder)) deallocate(corder)
    tq = omp_get_wtime()
    nev = 2 * n
    allocate(key(nev), ev(nev), hi(nev), par(n))
    !$omp parallel do private(y, lo)
    do i = 1, n
       par(i) = int(i, int32)
       y = t(i)%y1
       lo = sx_floor(t(i)%l, int(t(i)%y1, int64), y)
       hi(2*i - 1) = int(sx_ceil(t(i)%r, int(t(i)%y1, int64), y), int32)
       key(2*i - 1) = (y + B30) * B32 + (lo + B31); ev(2*i - 1) = int(2*i - 1, int32)
       y = t(i)%y2
       lo = sx_floor(t(i)%l, int(t(i)%y1, int64), y)
       hi(2*i) = int(sx_ceil(t(i)%r, int(t(i)%y1, int64), y), int32)
       key(2*i) = (y + B30) * B32 + (lo + B31); ev(2*i) = int(2*i, int32)
    end do
    !$omp end parallel do
    dprof(1) = dprof(1) + (omp_get_wtime() - tq); tq = omp_get_wtime()
    call rsort_pairs(key, ev, nev)
    dprof(2) = dprof(2) + (omp_get_wtime() - tq); tq = omp_get_wtime()
    ! event chunks starting at row boundaries; each chunk lists its edges (rep, i)
    nth = max(1, omp_get_max_threads())
    nch = 1
    if (nev > 262144) nch = 4 * nth
    allocate(cb(nch + 1), ne(nch + 1))
    cb(1) = 1
    do ich = 2, nch
       e = max(cb(ich - 1), ((ich - 1) * nev) / nch + 1)
       do while (e <= nev)
          if (e == 1) exit
          if (key(e) / B32 /= key(e - 1) / B32) exit
          e = e + 1
       end do
       cb(ich) = min(e, nev + 1)
    end do
    cb(nch + 1) = nev + 1
    allocate(ea(nev), eb(nev))           ! edges of chunk ich live in ea/eb(cb(ich) : cb(ich+1)-1)
    !$omp parallel do schedule(dynamic, 1) private(e, j, i, y, lo, a, z, c, m)
    do ich = 1, nch
       a = -1; z = 0; c = 0; m = cb(ich) - 1    ! a = current row, z = current hull end, c = rep
       do e = cb(ich), cb(ich + 1) - 1
          j = ev(e); i = (j + 1) / 2
          y = key(e) / B32
          lo = modulo(key(e), B32) - B31
          if (y /= a .or. lo > z) then
             a = y; z = hi(j); c = i
          else
             m = m + 1; ea(m) = int(c, int32); eb(m) = int(i, int32)
             z = max(z, int(hi(j), int64))
          end if
       end do
       ne(ich) = m - (cb(ich) - 1)
    end do
    !$omp end parallel do
    deallocate(key, ev, hi)
    dprof(3) = dprof(3) + (omp_get_wtime() - tq); tq = omp_get_wtime()
    do ich = 1, nch
       do e = cb(ich), cb(ich) + ne(ich) - 1
          a = find_root(par, int(ea(e), int64)); z = find_root(par, int(eb(e), int64))
          if (a /= z) par(max(a, z)) = int(min(a, z), int32)
       end do
    end do
    deallocate(ea, eb, cb, ne)
    ! roots -> dense cluster ids (in order of the smallest trapezoid index of the cluster)
    allocate(cid(n))
    nclu = 0
    do i = 1, n
       if (par(i) == i) then
          nclu = nclu + 1; cid(i) = int(nclu, int32)
       else
          cid(i) = cid(find_root(par, i))         ! root index < i, already numbered
       end if
    end do
    deallocate(par)
    ! counting sort of the trapezoids by cluster
    allocate(cnt(nclu), coff(nclu + 1), ct(n))
    cnt = 0
    do i = 1, n
       cnt(cid(i)) = cnt(cid(i)) + 1
    end do
    coff(1) = 0
    do c = 1, nclu
       coff(c + 1) = coff(c) + cnt(c)
    end do
    cnt = coff(1:nclu)
    do i = 1, n
       c = cid(i); cnt(c) = cnt(c) + 1; ct(cnt(c)) = t(i)
    end do
    deallocate(cid, cnt)
    dprof(4) = dprof(4) + (omp_get_wtime() - tq); tq = omp_get_wtime()
    ! canonical order inside each cluster; anchor
    allocate(ckey(nclu), ctx(nclu), cty(nclu))
    !$omp parallel do schedule(dynamic, 256) private(a, z, m)
    do c = 1, nclu
       a = coff(c) + 1; z = coff(c + 1); m = z - a + 1
       if (m > 1) call sort_slice(ct(a:z), m)
       cty(c) = ct(a)%y1; ctx(c) = ct(a)%l%ax
       if (.not. norm_ok(ct(a:z), ctx(c), cty(c))) then
          ctx(c) = 0; cty(c) = 0                   ! normalising would overflow int32: keep as is
       end if
       ckey(c) = (int(cty(c), int64) + B30) * B32 + (int(ctx(c), int64) + B31)
    end do
    !$omp end parallel do
    dprof(5) = dprof(5) + (omp_get_wtime() - tq); tq = omp_get_wtime()
    ! clusters in canonical order of their first trapezoid (y1, l%ax): deterministic numbering
    allocate(corder(nclu))
    !$omp parallel do
    do c = 1, nclu
       corder(c) = int(c, int32)
    end do
    !$omp end parallel do
    ntot = nclu
    call rsort_pairs(ckey, corder, ntot)
    deallocate(ckey)
    dprof(6) = dprof(6) + (omp_get_wtime() - tq)
  end subroutine make_clusters

  !> Stable LSD radix sort of (key, val) pairs by key (any int64 keys whose range max - min is
  !> below 2**62), 11-bit digits, only as many passes as the key range needs. Parallel: per-thread
  !> chunk histograms, the scatter keeps the input order of equal keys, so the result does not
  !> depend on the thread count. Equal keys keep their input order (CompactSortPairs orders them
  !> by val; every caller here passes ascending vals, so the two agree).
  subroutine rsort_pairs(key, val, n)
    integer(int64), intent(inout) :: key(:)
    integer(int32), intent(inout) :: val(:)
    integer(int64), intent(in) :: n
    integer, parameter :: DB = 11
    integer(int64), parameter :: NBK = 2048
    integer(int64), allocatable :: k2(:), cnt(:, :)
    integer(int32), allocatable :: v2(:)
    integer(int64) :: kmin, kmax, i, d, s, tmp
    integer :: nth, it, pass, npass, nbits
    if (n < 2) return
    kmin = huge(kmin); kmax = -huge(kmax)
    !$omp parallel do reduction(min:kmin) reduction(max:kmax)
    do i = 1, n
       kmin = min(kmin, key(i)); kmax = max(kmax, key(i))
    end do
    !$omp end parallel do
    if (kmax == kmin) return
    nbits = bitlen(kmax - kmin)
    npass = (nbits + DB - 1) / DB
    nth = int(max(1_int64, min(int(omp_get_max_threads(), int64), n / 32768_int64)))
    allocate(k2(n), v2(n), cnt(0:NBK - 1, nth))
    !$omp parallel do num_threads(nth)
    do i = 1, n
       key(i) = key(i) - kmin
    end do
    !$omp end parallel do
    do pass = 0, npass - 1
       !$omp parallel num_threads(nth) private(it, i, d, tmp)
       it = omp_get_thread_num() + 1
       cnt(:, it) = 0
       do i = (n * (it - 1)) / nth + 1, (n * it) / nth
          d = iand(ishft(key(i), -DB * pass), NBK - 1)
          cnt(d, it) = cnt(d, it) + 1
       end do
       !$omp barrier
       !$omp single
       s = 0
       do d = 0, NBK - 1
          do i = 1, nth
             tmp = cnt(d, i); cnt(d, i) = s; s = s + tmp
          end do
       end do
       !$omp end single
       do i = (n * (it - 1)) / nth + 1, (n * it) / nth
          d = iand(ishft(key(i), -DB * pass), NBK - 1)
          cnt(d, it) = cnt(d, it) + 1
          k2(cnt(d, it)) = key(i); v2(cnt(d, it)) = val(i)
       end do
       !$omp barrier
       do i = (n * (it - 1)) / nth + 1, (n * it) / nth
          key(i) = k2(i); val(i) = v2(i)
       end do
       !$omp end parallel
    end do
    !$omp parallel do num_threads(nth)
    do i = 1, n
       key(i) = key(i) + kmin
    end do
    !$omp end parallel do
  end subroutine rsort_pairs

  !> floor / ceil of the x of side s (trapezoid lower row y1) at row y, in int64 when the product
  !> fits (always for int32 geometry), else through the exact i128 routines.
  elemental integer(int64) function sx_floor(s, y1, y)
    type(TrapSide), intent(in) :: s
    integer(int64), intent(in) :: y1, y
    integer(int64) :: a, num, q
    a = y - y1 + s%k
    if (s%dy > 0 .and. abs(a) < 2147483648_int64) then
       num = a * s%dx; q = num / s%dy
       if (q * s%dy > num) q = q - 1
       sx_floor = s%ax + q
    else
       sx_floor = side_x_floor(s, y1, y)
    end if
  end function sx_floor

  elemental integer(int64) function sx_ceil(s, y1, y)
    type(TrapSide), intent(in) :: s
    integer(int64), intent(in) :: y1, y
    integer(int64) :: a, num, q
    a = y - y1 + s%k
    if (s%dy > 0 .and. abs(a) < 2147483648_int64) then
       num = a * s%dx; q = num / s%dy
       if (q * s%dy < num) q = q + 1
       sx_ceil = s%ax + q
    else
       sx_ceil = side_x_ceil(s, y1, y)
    end if
  end function sx_ceil

  logical function norm_ok(cs, tx, ty)
    type(Trapezoid), intent(in) :: cs(:)
    integer(int32), intent(in) :: tx, ty
    integer(int64), parameter :: B31 = 2147483648_int64
    integer(int64) :: q
    norm_ok = .true.
    do q = 1, size(cs, kind=int64)
       if (abs(int(cs(q)%l%ax, int64) - tx) > B31 - 1 .or. abs(int(cs(q)%r%ax, int64) - tx) > B31 - 1 .or. &
           abs(int(cs(q)%y2, int64) - ty) > B31 - 1) then
          norm_ok = .false.; return
       end if
    end do
  end function norm_ok

  !> Canonical (trap_less) order of a small slice: insertion sort, merge sort when large.
  subroutine sort_slice(a, m)
    type(Trapezoid), intent(inout) :: a(:)
    integer(int64), intent(in) :: m
    type(Trapezoid) :: x
    integer(int64) :: i, j
    if (m > 32) then
       call trap_sort(a, m); return
    end if
    do i = 2, m
       x = a(i); j = i - 1
       do while (j >= 1)
          if (.not. trap_less(x, a(j))) exit
          a(j + 1) = a(j); j = j - 1
       end do
       a(j + 1) = x
    end do
  end subroutine sort_slice

  !> Pattern discovery and record coding. Placements of dictionary entry u are
  !> uoff(u)+1 : uoff(u+1) of (plx, ply), sorted by key plk = (ty + 2**30) * 2**32 + (tx + 2**31)
  !> (a bijection for |ty| < 2**30, tx in int32; used only for ordering and look-up of real
  !> placements, every geometric quantity is carried as explicit integer components).
  subroutine encode_placements(nu, uoff, plk, plx, ply, S, status)
    integer(int64), intent(in) :: nu, uoff(:), plk(:), plx(:), ply(:)
    type(TrapDedup), intent(inout) :: S
    integer, intent(inout) :: status
    integer(int64), allocatable :: hk(:), poff(:), pdx(:), pdy(:), cand_u(:), cand_b(:)
    integer(int32), allocatable :: hu(:), pord(:)
    integer(int64) :: u, a, z, m, h, j, nh, i, run, npat, q
    type(ByteStream) :: Bp
    type(ByteStream), allocatable :: Bu(:, :)
    integer(int64), allocatable :: nr(:), npr(:), nrr(:), nro(:), nms(:), nplp(:), nplr(:)
    integer :: nth, cm(K_NCOL), itp
    integer(int64) :: ubp, uep, uup, pbxp, pbyp
    logical :: dbg_on
    character(len=8) :: dv
    integer :: dl, ds
    call get_environment_variable('MAGPARSER_DEDUP_DEBUG', dv, dl, ds)   ! prints the top patterns
    dbg_on = ds == 0 .and. dl > 0
    cm = colmap(); S%cm = cm

    ! ---- pattern candidates: exact relative placement lists of entries with >= K_MINPAT copies
    nh = 0
    do u = 1, nu
       if (uoff(u + 1) - uoff(u) >= K_MINPAT) nh = nh + 1
    end do
    allocate(hk(max(nh, 1_int64)), hu(max(nh, 1_int64)))
    nh = 0
    do u = 1, nu
       a = uoff(u) + 1; z = uoff(u + 1); m = z - a + 1
       if (m < K_MINPAT) cycle
       h = mix64(m)
       do j = a + 1, z
          h = mix64(ieor(h, mix64(plx(j) - plx(a)) + (ply(j) - ply(a))))
       end do
       nh = nh + 1; hk(nh) = ishft(h, -1); hu(nh) = int(u, int32)       ! non-negative key
    end do
    npat = 0
    allocate(poff(1), pdx(1), pdy(1)); poff(1) = 0
    if (nh > 0) then
       call CompactSortPairs(hk, hu, nh)
       allocate(cand_u(nh), cand_b(nh))
       q = 0; i = 1
       do while (i <= nh)                     ! runs of equal hash -> candidate, benefit freq * len
          run = 1
          do while (i + run <= nh)
             if (hk(i + run) /= hk(i)) exit
             run = run + 1
          end do
          if (run >= 2) then
             q = q + 1; cand_u(q) = hu(i)
             cand_b(q) = run * (uoff(hu(i) + 1) - uoff(hu(i)))
          end if
          i = i + run
       end do
       if (q > 0) then
          allocate(pord(q))
          pord = [(int(j, int32), j = 1, q)]
          cand_b(1:q) = -cand_b(1:q)
          call sort_by_key(cand_b, pord, q)
          npat = min(q, int(K_MAXPAT, int64))
          deallocate(poff, pdx, pdy)
          allocate(poff(npat + 1)); poff(1) = 0
          do j = 1, npat
             u = cand_u(pord(j)); poff(j + 1) = poff(j) + (uoff(u + 1) - uoff(u))
          end do
          allocate(pdx(poff(npat + 1)), pdy(poff(npat + 1)))
          do j = 1, npat
             u = cand_u(pord(j))
             do i = 1, uoff(u + 1) - uoff(u)
                pdx(poff(j) + i) = plx(uoff(u) + i) - plx(uoff(u) + 1)
                pdy(poff(j) + i) = ply(uoff(u) + i) - ply(uoff(u) + 1)
             end do
          end do
       end if
    end if
    S%npat = npat
    if (dbg_on) then
       do j = 1, min(npat, 12_int64)
          write(*, '(a,i0,a,i0,a,8(1x,i0))') 'DEDUPDBG pattern ', j, ' len=', poff(j + 1) - poff(j), ' first:', &
               (pdx(poff(j) + i), pdy(poff(j) + i), i = 1, min(4_int64, poff(j + 1) - poff(j)))
       end do
    end if
    ! pattern table: count, then per pattern its length and member deltas (dy, dx)
    call bs_put(Bp, npat)
    do j = 1, npat
       call bs_put(Bp, poff(j + 1) - poff(j))
       do i = poff(j) + 2, poff(j + 1)
          call bs_put(Bp, zz64(pdy(i) - pdy(i - 1)))
          call bs_put(Bp, zz64(pdx(i) - pdx(i - 1)))
       end do
    end do
    S%rawpat = Bp%n
    call zpack(Bp, S%zpat, 19, status)
    ! ---- records, per contiguous block of dictionary entries (one block per thread)
    nth = max(1, omp_get_max_threads())
    if (nu < 4096) nth = 1
    allocate(Bu(K_NCOL, nth), nr(nth), npr(nth), nrr(nth), nro(nth), nms(nth), nplp(nth), nplr(nth))
    nr = 0; npr = 0; nrr = 0; nro = 0; nms = 0; nplp = 0; nplr = 0
    ! (no BLOCK inside the parallel region: nvfortran does not implement it)
    !$omp parallel num_threads(nth) private(itp, ubp, uep, uup, pbxp, pbyp)
    itp = omp_get_thread_num() + 1
    ubp = (nu * (itp - 1)) / nth + 1; uep = (nu * itp) / nth
    pbxp = 0; pbyp = 0
    do uup = ubp, uep
       call cover_entry(uup, Bu(:, itp), cm, pbxp, pbyp, nr(itp), npr(itp), nrr(itp), nro(itp), nms(itp), &
                        nplp(itp), nplr(itp))
    end do
    !$omp end parallel
    block
      type(ByteStream) :: Br
      integer :: it, ic
      ! header: block count; per block its record count and column lengths; then column-major
      ! data (column 1 of every block, column 2 of every block, ...) so zstd sees like with like
      call bs_put(Br, int(nth, int64))
      do it = 1, nth
         call bs_put(Br, nr(it))
         do ic = 1, K_NCOL
            call bs_put(Br, Bu(ic, it)%n)
         end do
      end do
      do ic = 1, K_NCOL
         do it = 1, nth
            call bs_cat(Br, Bu(ic, it))
         end do
      end do
      S%rawrec = Br%n
      call zpack(Br, S%zrec, 9, status)
    end block
    S%nrec = sum(nr); S%nrec_pat = sum(npr); S%nrec_run = sum(nrr); S%nrec_one = sum(nro)
    S%nmiss = sum(nms); S%npl_pat = sum(nplp); S%npl_run = sum(nplr)
  contains
    !> Index (1..m_) of placement (x, y) among entry placements a_..z_, or 0.
    integer(int64) function find_pl(a_, z_, x, y)
      integer(int64), intent(in) :: a_, z_, x, y
      integer(int64) :: k
      find_pl = 0
      if (y + 1073741824_int64 < 0 .or. y >= 1073741824_int64) return
      if (x + 2147483648_int64 < 0 .or. x >= 2147483648_int64) return
      k = (y + 1073741824_int64) * 4294967296_int64 + (x + 2147483648_int64)
      find_pl = bsearch(plk(a_:z_), k)
      if (find_pl > 0) then                   ! the key is a bijection; the check is belt and braces
         if (plx(a_ + find_pl - 1) /= x .or. ply(a_ + find_pl - 1) /= y) find_pl = 0
      end if
    end function find_pl

    !> Records of entry uu. Tag = 4*(first record of the entry) + kind (0 single, 1 run, 2 pattern).
    !>  single: tag, zz(dbx), zz(dby)
    !>  run   : tag, zz(dbx), zz(dby), cnt-2, zz(px), zz(py)
    !>  patt. : tag, p-1, zz(dbx), zz(dby), nmiss, missing member gaps
    subroutine cover_entry(uu, B, cm, pbx, pby, nr_, npr_, nrr_, nro_, nms_, nplp_, nplr_)
      integer(int64), intent(in) :: uu
      type(ByteStream), intent(inout) :: B(:)
      integer, intent(in) :: cm(:)
      integer(int64), intent(inout) :: pbx, pby, nr_, npr_, nrr_, nro_, nms_, nplp_, nplr_
      integer(int64) :: a_, z_, m_, p, lp, need, hits, besth, bbx, bby, cbx, cby, ii, jj, kk, ni, nj
      integer(int64) :: rem, r0, ddx, ddy, cntr, miss_prev, nh_, cur
      logical, allocatable :: used(:), hit(:)
      logical :: first
      a_ = uoff(uu) + 1; z_ = uoff(uu + 1); m_ = z_ - a_ + 1
      allocate(used(m_)); used = .false.
      rem = m_
      first = .true.
      do p = 1, npat
         if (rem < 2) exit
         lp = poff(p + 1) - poff(p)
         if (lp > 2 * rem + 8) cycle
         cur = 1
         do
            need = max(2_int64, (lp + 1) / 2)
            if (rem < need) exit
            besth = 0; bbx = 0; bby = 0
            ni = 0
            ! bases: one of the first members of p on an unused placement at or after the cursor;
            ! placements that start no match are skipped (cursor); for the 8 best patterns of at
            ! most 64 members up to 32 bases are tried per match, for the others the first 3
            do ii = cur, m_
               if (used(ii)) cycle
               ni = ni + 1
               if ((p > 8 .or. lp > 64) .and. ni > 3) exit
               if (ni > 32) exit                   ! bound the work: 32 failing bases in a row
               nj = min(4_int64, lp)
               do jj = 1, nj
                  cbx = plx(a_ + ii - 1) - pdx(poff(p) + jj); cby = ply(a_ + ii - 1) - pdy(poff(p) + jj)
                  hits = count_hits(cbx, cby, p, lp, a_, z_, used, max(need, besth + 1))
                  if (hits > besth) then
                     besth = hits; bbx = cbx; bby = cby
                  end if
               end do
               if (besth >= need) exit
               cur = ii + 1
            end do
            if (besth < need) exit
            allocate(hit(lp)); hit = .false.
            do kk = 1, lp
               jj = find_pl(a_, z_, bbx + pdx(poff(p) + kk), bby + pdy(poff(p) + kk))
               if (jj > 0) then
                  if (.not. used(jj)) then
                     used(jj) = .true.; hit(kk) = .true.
                  end if
               end if
            end do
            nh_ = count(hit)
            rem = rem - nh_
            call bs_put(B(cm(1)), merge(4_int64, 0_int64, first) + 2_int64); first = .false.
            call bs_put(B(cm(2)), p - 1)
            call bs_put(B(cm(3)), zz64(bbx - pbx)); call bs_put(B(cm(4)), zz64(bby - pby)); pbx = bbx; pby = bby
            call bs_put(B(cm(5)), lp - nh_)
            miss_prev = 0
            do kk = 1, lp
               if (.not. hit(kk)) then
                  call bs_put(B(cm(6)), kk - miss_prev - 1); miss_prev = kk
               end if
            end do
            nr_ = nr_ + 1; npr_ = npr_ + 1; nms_ = nms_ + (lp - nh_); nplp_ = nplp_ + nh_
            deallocate(hit)
         end do
      end do
      ! leftovers: arithmetic-progression runs over the sorted unused placements
      ii = 1
      do while (ii <= m_)
         if (used(ii)) then
            ii = ii + 1; cycle
         end if
         jj = ii + 1
         do while (jj <= m_)
            if (.not. used(jj)) exit
            jj = jj + 1
         end do
         cntr = 1; ddx = 0; ddy = 0
         if (jj <= m_) then
            ddx = plx(a_ + jj - 1) - plx(a_ + ii - 1); ddy = ply(a_ + jj - 1) - ply(a_ + ii - 1)
            cntr = 2; kk = jj
            do
               r0 = kk + 1
               do while (r0 <= m_)
                  if (.not. used(r0)) exit
                  r0 = r0 + 1
               end do
               if (r0 > m_) exit
               if (plx(a_ + r0 - 1) - plx(a_ + kk - 1) /= ddx .or. ply(a_ + r0 - 1) - ply(a_ + kk - 1) /= ddy) exit
               cntr = cntr + 1; kk = r0
            end do
         end if
         cbx = plx(a_ + ii - 1); cby = ply(a_ + ii - 1)
         call bs_put(B(cm(1)), merge(4_int64, 0_int64, first) + merge(1_int64, 0_int64, cntr > 1)); first = .false.
         call bs_put(B(cm(3)), zz64(cbx - pbx)); call bs_put(B(cm(4)), zz64(cby - pby)); pbx = cbx; pby = cby
         if (cntr > 1) then
            call bs_put(B(cm(5)), cntr - 2); call bs_put(B(cm(5)), zz64(ddx)); call bs_put(B(cm(5)), zz64(ddy))
            nrr_ = nrr_ + 1
         else
            nro_ = nro_ + 1
         end if
         nplr_ = nplr_ + cntr; nr_ = nr_ + 1
         used(ii) = .true.                      ! mark the run members used
         kk = ii; r0 = 1
         do while (r0 < cntr)
            kk = kk + 1
            if (used(kk)) cycle
            used(kk) = .true.; r0 = r0 + 1
         end do
         ii = ii + 1
      end do
    end subroutine cover_entry

    !> Unused placements hit by pattern p at base (bx, by); 0 as soon as fewer than `want` can be hit.
    integer(int64) function count_hits(bx, by, p, lp, a_, z_, used, want)
      integer(int64), intent(in) :: bx, by, p, lp, a_, z_, want
      logical, intent(in) :: used(:)
      integer(int64) :: kk, jj, miss
      count_hits = 0; miss = 0
      do kk = 1, lp
         jj = find_pl(a_, z_, bx + pdx(poff(p) + kk), by + pdy(poff(p) + kk))
         if (jj > 0) then
            if (.not. used(jj)) then
               count_hits = count_hits + 1; cycle
            end if
         end if
         miss = miss + 1
         if (lp - miss < want) then
            count_hits = 0; return
         end if
      end do
    end function count_hits
  end subroutine encode_placements

  pure integer(int64) function key_y(k)
    integer(int64), intent(in) :: k
    key_y = k / 4294967296_int64 - 1073741824_int64
  end function key_y
  pure integer(int64) function key_x(k)
    integer(int64), intent(in) :: k
    key_x = modulo(k, 4294967296_int64) - 2147483648_int64
  end function key_x

  !> 1-based index of v in sorted a, or 0.
  pure integer(int64) function bsearch(a, v)
    integer(int64), intent(in) :: a(:), v
    integer(int64) :: lo, hi, mid
    lo = 1; hi = size(a, kind=int64); bsearch = 0
    do while (lo <= hi)
       mid = (lo + hi) / 2
       if (a(mid) == v) then
          bsearch = mid; return
       else if (a(mid) < v) then
          lo = mid + 1
       else
          hi = mid - 1
       end if
    end do
  end function bsearch

  subroutine sort_by_key(k, v, n)                ! small n: insertion via merge on int64 keys
    integer(int64), intent(inout) :: k(:)
    integer(int32), intent(inout) :: v(:)
    integer(int64), intent(in) :: n
    integer(int64), allocatable :: kk(:)
    integer(int64) :: i, sh
    ! keys may be negative: shift to non-negative for the unsigned pair sort
    if (n < 2) return
    sh = minval(k(1:n))
    allocate(kk(n)); kk = k(1:n) - sh
    call CompactSortPairs(kk, v, n)
    do i = 1, n
       k(i) = kk(i) + sh
    end do
  end subroutine sort_by_key

  ! ------------------------------------------------------------------ decode

  !> Decode the control data and the dictionary of S into V (for band queries / full decode).
  subroutine TrapDedupOpen(S, V, status)
    type(TrapDedup), intent(in) :: S
    type(TrapDedupView), intent(inout) :: V
    integer, intent(out) :: status
    integer(int8), allocatable :: b(:)
    integer(int64) :: pos, k, j, m, q, x, y
    integer :: st
    status = 0
    if (S%scheme /= K_SCHEME_PLAIN) call gb_require_plain(S%scheme, 'TrapDedupOpen')
    call TrapDedupViewRelease(V)
    V%nu = S%nu; V%n = S%n
    if (S%n == 0) return
    st = 0
    if (S%ver == 2) then
       call open_dict_chunks(S, V%u, st)
    else
       call TrapColdDecode(S%dict, V%u, st)
    end if
    if (st /= 0) status = 1
    call zunpack(S%zsz, S%rawsz, b, status)
    allocate(V%uoff(S%nu + 1), V%uh(S%nu))
    pos = 0; V%uoff(1) = 0
    do k = 1, S%nu
       V%uoff(k + 1) = V%uoff(k) + bs_get(b, pos)
    end do
    if (V%uoff(S%nu + 1) /= S%nut) status = 1
    !$omp parallel do private(j)
    do k = 1, S%nu
       V%uh(k) = 0
       do j = V%uoff(k) + 1, V%uoff(k + 1)
          V%uh(k) = max(V%uh(k), V%u(j)%y2)
       end do
    end do
    !$omp end parallel do
    deallocate(b)
    ! patterns
    call zunpack(S%zpat, S%rawpat, b, status)
    pos = 0
    V%npat = bs_get(b, pos)
    allocate(V%poff(V%npat + 1)); V%poff(1) = 0
    allocate(V%pdx(max(1_int64, S%rawpat)), V%pdy(max(1_int64, S%rawpat)))   ! upper bound
    q = 0
    do k = 1, V%npat
       m = bs_get(b, pos)
       V%poff(k + 1) = V%poff(k) + m
       x = 0; y = 0
       q = q + 1; V%pdx(q) = 0; V%pdy(q) = 0
       do j = 2, m
          y = y + unzz64(bs_get(b, pos)); x = x + unzz64(bs_get(b, pos))
          q = q + 1; V%pdx(q) = int(x, int32); V%pdy(q) = int(y, int32)
       end do
    end do
    deallocate(b)
    if (S%ver == 2) then
       call open_records_v2(S, V, status)
    else
       call open_records_v1(S, V, status)
    end if
    call build_index(V)
  end subroutine TrapDedupOpen

  !> ver 2 dictionary: the sealed TrapCold chunks, concatenated.
  subroutine open_dict_chunks(S, u, status)
    type(TrapDedup), intent(in) :: S
    type(Trapezoid), allocatable, intent(inout) :: u(:)
    integer, intent(inout) :: status
    type(Trapezoid), allocatable :: w(:)
    integer(int64) :: i, o
    integer :: st
    if (allocated(u)) deallocate(u)
    allocate(u(max(1_int64, S%nut)))
    o = 0
    do i = 1, S%ndch
       call TrapColdDecode(S%dch(i), w, st)
       if (st /= 0 .or. o + S%dch(i)%n > S%nut) then
          status = 1; return
       end if
       u(o + 1:o + S%dch(i)%n) = w(1:S%dch(i)%n); o = o + S%dch(i)%n
    end do
    if (o /= S%nut) status = 1
  end subroutine open_dict_chunks

  subroutine alloc_records(V, cap, nmiss)
    type(TrapDedupView), intent(inout) :: V
    integer(int64), intent(in) :: cap, nmiss
    allocate(V%ru(max(1_int64, cap)), V%rp(max(1_int64, cap)), V%rbx(max(1_int64, cap)), V%rby(max(1_int64, cap)), &
             V%rcnt(max(1_int64, cap)), V%rpx(max(1_int64, cap)), V%rpy(max(1_int64, cap)), &
             V%rk0(max(1_int64, cap)), V%rk1(max(1_int64, cap)), V%rmoff(cap + 1))
    allocate(V%rmiss(max(1_int64, nmiss)))
  end subroutine alloc_records

  !> ver 1 records (whole-set encoder), see cover_entry for the field layout.
  subroutine open_records_v1(S, V, status)
    type(TrapDedup), intent(in) :: S
    type(TrapDedupView), intent(inout) :: V
    integer, intent(inout) :: status
    integer(int8), allocatable :: b(:)
    integer(int64) :: pos, k, j, nth, it, nrt, blen, q, tag, u, bx, by, nmiss, kk
    integer(int64), allocatable :: tnr(:), tlen(:), cp(:, :)
    integer :: ic, cm(K_NCOL)
    cm = S%cm
    call zunpack(S%zrec, S%rawrec, b, status)
    V%nrec = S%nrec
    call alloc_records(V, S%nrec, S%nmiss)
    pos = 0
    nth = bs_get(b, pos)
    allocate(tnr(nth), tlen(K_NCOL * nth), cp(K_NCOL, nth))
    do it = 1, nth
       tnr(it) = bs_get(b, pos)
       do ic = 1, K_NCOL
          tlen((it - 1) * K_NCOL + ic) = bs_get(b, pos)
       end do
    end do
    blen = pos                                     ! column cursors (0-based positions in b)
    do ic = 1, K_NCOL
       do it = 1, nth
          cp(ic, it) = blen; blen = blen + tlen((it - 1) * K_NCOL + ic)
       end do
    end do
    u = 0; k = 0; q = 0
    V%rmoff(1) = 0
    do it = 1, nth
       bx = 0; by = 0
       do nrt = 1, tnr(it)
          k = k + 1
          tag = bs_get(b, cp(cm(1), it))
          if (tag >= 4) then
             u = u + 1; tag = tag - 4
          end if
          V%ru(k) = int(u, int32)
          V%rpx(k) = 0; V%rpy(k) = 0; V%rcnt(k) = 1; V%rp(k) = 0
          if (tag == 2) then
             V%rp(k) = int(bs_get(b, cp(cm(2), it)) + 1, int32)
          end if
          bx = bx + unzz64(bs_get(b, cp(cm(3), it))); by = by + unzz64(bs_get(b, cp(cm(4), it)))
          V%rbx(k) = int(bx, int32); V%rby(k) = int(by, int32)
          if (tag == 1) then
             V%rcnt(k) = int(bs_get(b, cp(cm(5), it)) + 2, int32)
             V%rpx(k) = int(unzz64(bs_get(b, cp(cm(5), it))), int32); V%rpy(k) = int(unzz64(bs_get(b, cp(cm(5), it))), int32)
          else if (tag == 2) then
             nmiss = bs_get(b, cp(cm(5), it))
             kk = 0
             do j = 1, nmiss
                kk = kk + bs_get(b, cp(cm(6), it)) + 1
                q = q + 1; V%rmiss(q) = int(kk, int32)
             end do
             V%rcnt(k) = int(V%poff(V%rp(k) + 1) - V%poff(V%rp(k)) - nmiss, int32)
          end if
          V%rk0(k) = 1
          if (tag == 2) then
             V%rk1(k) = int(V%poff(V%rp(k) + 1) - V%poff(V%rp(k)), int32)
          else
             V%rk1(k) = V%rcnt(k)
          end if
          V%rmoff(k + 1) = q
       end do
    end do
    blen = cp(K_NCOL, nth)                         ! the last column ends the stream
    if (k /= S%nrec .or. u /= S%nu .or. blen /= S%rawrec) status = 1
  end subroutine open_records_v1

  !> ver 2 records (streaming encoder), see rec_write for the layout.
  subroutine open_records_v2(S, V, status)
    type(TrapDedup), intent(in) :: S
    type(TrapDedupView), intent(inout) :: V
    integer, intent(inout) :: status
    integer(int8), allocatable :: b(:)
    integer(int64) :: pos, k, q, ic, r, tag, pu, pbx, pby, k0, k1, nm, prev, j
    V%nrec = S%nrec
    call alloc_records(V, S%nrec, S%nmiss)
    k = 0; q = 0
    V%rmoff(1) = 0
    do ic = 1, S%nrch
       call zunpack(S%rch(ic)%z, S%rch(ic)%raw, b, status)
       pos = 0; pu = 0; pbx = 0; pby = 0
       do r = 1, S%rch(ic)%nrec
          k = k + 1
          if (k > S%nrec) then
             status = 1; return
          end if
          tag = bs_get(b, pos)
          pu = pu + unzz64(bs_get(b, pos)); pbx = pbx + unzz64(bs_get(b, pos)); pby = pby + unzz64(bs_get(b, pos))
          V%ru(k) = int(pu, int32); V%rbx(k) = int(pbx, int32); V%rby(k) = int(pby, int32)
          V%rp(k) = 0; V%rpx(k) = 0; V%rpy(k) = 0; V%rcnt(k) = 1; V%rk0(k) = 1; V%rk1(k) = 1
          if (tag == 1) then
             V%rcnt(k) = int(bs_get(b, pos) + 2, int32)
             V%rpx(k) = int(unzz64(bs_get(b, pos)), int32); V%rpy(k) = int(unzz64(bs_get(b, pos)), int32)
             V%rk1(k) = V%rcnt(k)
          else if (tag == 2) then
             V%rp(k) = int(bs_get(b, pos) + 1, int32)
             k0 = bs_get(b, pos) + 1; k1 = k0 + bs_get(b, pos); nm = bs_get(b, pos)
             prev = k0
             do j = 1, nm
                prev = prev + bs_get(b, pos) + 1
                q = q + 1
                if (q > max(1_int64, S%nmiss)) then
                   status = 1; return
                end if
                V%rmiss(q) = int(prev, int32)
             end do
             V%rk0(k) = int(k0, int32); V%rk1(k) = int(k1, int32); V%rcnt(k) = int(k1 - k0 + 1 - nm, int32)
          end if
          V%rmoff(k + 1) = q
       end do
       if (pos /= S%rch(ic)%raw) status = 1
    end do
    if (k /= S%nrec .or. q /= S%nmiss) status = 1
  end subroutine open_records_v2

  pure integer function bitlen(v)
    integer(int64), intent(in) :: v
    integer(int64) :: x
    bitlen = 0; x = max(0_int64, v)
    do while (x > 0)
       bitlen = bitlen + 1; x = ishft(x, -1)
    end do
  end function bitlen

  !> Band index: records grouped by (pattern, bit length of the cluster height) for pattern
  !> records, by bit length of the row span for runs / singles; each group sorted by its key
  !> (base row + lowest cluster row, resp. span start row). gU = the largest height / span.
  subroutine build_index(V)
    type(TrapDedupView), intent(inout) :: V
    integer, parameter :: NC = 64
    integer(int64), parameter :: SH = 1099511627776_int64       ! 2**40: keys made non-negative
    integer(int64), allocatable :: gk(:), cnt(:), kk(:), ul(:)
    integer(int32), allocatable :: gc(:), gmap(:)
    integer(int64) :: k, u, s0, s1, ext, g, ng, a, z, m, j
    allocate(ul(max(1_int64, V%nu)))
    !$omp parallel do private(j)
    do k = 1, V%nu
       ul(k) = 0
       if (V%uoff(k + 1) > V%uoff(k)) ul(k) = V%u(V%uoff(k) + 1)%y1      ! canonical order: lowest y1 first
       do j = V%uoff(k) + 1, V%uoff(k + 1)
          ul(k) = min(ul(k), int(V%u(j)%y1, int64))
       end do
    end do
    !$omp end parallel do
    allocate(gk(max(1_int64, V%nrec)), gc(max(1_int64, V%nrec)))
    !$omp parallel do private(u, s0, s1, ext)
    do k = 1, V%nrec
       u = V%ru(k)
       if (V%rp(k) > 0) then
          ext = V%uh(u) - ul(u)
          gc(k) = int(V%rp(k) * NC + bitlen(ext), int32)
          gk(k) = int(V%rby(k), int64) + ul(u)
       else
          s0 = int(V%rby(k), int64) + ul(u) + min(0_int64, int(V%rcnt(k) - 1, int64) * V%rpy(k))
          s1 = int(V%rby(k), int64) + V%uh(u) + max(0_int64, int(V%rcnt(k) - 1, int64) * V%rpy(k))
          gc(k) = int(bitlen(s1 - s0), int32)
          gk(k) = s0
       end if
    end do
    !$omp end parallel do
    allocate(gmap(0:(V%npat + 1) * NC - 1)); gmap = 0
    ng = 0
    do k = 1, V%nrec
       if (gmap(gc(k)) == 0) then
          ng = ng + 1; gmap(gc(k)) = int(ng, int32)
       end if
    end do
    V%ng = ng
    allocate(V%gp(max(1_int64, ng)), V%gU(max(1_int64, ng)), V%goff(ng + 1), V%gidx(max(1_int64, V%nrec)), &
             V%gkey(max(1_int64, V%nrec)), cnt(max(1_int64, ng)))
    cnt = 0; V%gU = 0
    do g = 0, size(gmap, kind=int64) - 1
       if (gmap(g) > 0) V%gp(gmap(g)) = int(g / NC, int32)
    end do
    do k = 1, V%nrec
       g = gmap(gc(k)); cnt(g) = cnt(g) + 1
       u = V%ru(k)
       if (V%rp(k) > 0) then
          V%gU(g) = max(V%gU(g), V%uh(u) - ul(u))
       else
          s0 = int(V%rby(k), int64) + ul(u) + min(0_int64, int(V%rcnt(k) - 1, int64) * V%rpy(k))
          s1 = int(V%rby(k), int64) + V%uh(u) + max(0_int64, int(V%rcnt(k) - 1, int64) * V%rpy(k))
          V%gU(g) = max(V%gU(g), s1 - s0)
       end if
    end do
    V%goff(1) = 0
    do g = 1, ng
       V%goff(g + 1) = V%goff(g) + cnt(g)
    end do
    cnt(1:ng) = V%goff(1:ng)
    do k = 1, V%nrec
       g = gmap(gc(k)); cnt(g) = cnt(g) + 1
       V%gidx(cnt(g)) = int(k, int32); V%gkey(cnt(g)) = gk(k) + SH
    end do
    deallocate(gk, gc, gmap, cnt, ul)
    do g = 1, ng
       a = V%goff(g) + 1; z = V%goff(g + 1); m = z - a + 1
       if (m > 1) then
          allocate(kk(m)); kk = V%gkey(a:z)
          call rsort_pairs(kk, V%gidx(a:z), m)
          V%gkey(a:z) = kk; deallocate(kk)
       end if
    end do
    V%gkey(1:V%nrec) = V%gkey(1:V%nrec) - SH
  end subroutine build_index

  !> All trapezoids of S (order: by record, unsorted). t is (re)allocated, n = S%n on success.
  subroutine TrapDedupDecode(S, t, n, status)
    type(TrapDedup), intent(in) :: S
    type(Trapezoid), allocatable, intent(inout) :: t(:)
    integer(int64), intent(out) :: n
    integer, intent(out) :: status
    type(TrapDedupView) :: V
    call TrapDedupOpen(S, V, status)
    call TrapDedupDecodeBand(V, -huge(1_int64), huge(1_int64), .false., t, n)
    if (n /= S%n) status = 1
    call TrapDedupViewRelease(V)
  end subroutine TrapDedupDecode

  !> First index i in a(1:m) with a(i) >= v (m+1 if none).
  pure integer(int64) function lower_bound(a, m, v)
    integer(int64), intent(in) :: a(:), m, v
    integer(int64) :: lo, hi, mid
    lo = 1; hi = m + 1
    do while (lo < hi)
       mid = (lo + hi) / 2
       if (a(mid) < v) then
          lo = mid + 1
       else
          hi = mid
       end if
    end do
    lower_bound = lo
  end function lower_bound

  !> Trapezoids of the stored set meeting rows ylo < y < yhi (positive-height overlap), whole
  !> (clip = .false.) or clipped to ylo..yhi (clip = .true., exact re-anchoring).
  !> Work items (group, member, record range) come from binary searches in the band index, so
  !> only records with an occurrence whose rows can meet ylo..yhi are visited.
  subroutine TrapDedupDecodeBand(V, ylo, yhi, clip, t, n)
    type(TrapDedupView), intent(in) :: V
    integer(int64), intent(in) :: ylo, yhi
    logical, intent(in) :: clip
    type(Trapezoid), allocatable, intent(inout) :: t(:)
    integer(int64), intent(out) :: n
    integer(int64), parameter :: LIM = 1099511627776_int64, CH = 2048
    integer(int64), allocatable :: ig(:), im(:), i0(:), i1(:), ioff(:)
    integer(int64) :: ni, g, a, z, m, p, mm, dy, klo, khi, r0, r1, yl, yh, it, pos
    type(Trapezoid) :: dummy(1)
    yl = max(ylo, -LIM); yh = min(yhi, LIM)
    ni = 0
    allocate(ig(1024), im(1024), i0(1024), i1(1024))
    do g = 1, V%ng
       a = V%goff(g) + 1; z = V%goff(g + 1); m = z - a + 1
       if (m <= 0) cycle
       if (V%gp(g) > 0) then
          p = V%gp(g)
          do mm = 1, V%poff(p + 1) - V%poff(p)
             dy = V%pdy(V%poff(p) + mm)
             klo = yl - V%gU(g) - dy + 1; khi = yh - dy - 1
             r0 = lower_bound(V%gkey(a:z), m, klo) + a - 1
             r1 = lower_bound(V%gkey(a:z), m, khi + 1) + a - 2
             call add_items(g, mm, r0, r1)
          end do
       else
          klo = yl - V%gU(g) + 1; khi = yh - 1
          r0 = lower_bound(V%gkey(a:z), m, klo) + a - 1
          r1 = lower_bound(V%gkey(a:z), m, khi + 1) + a - 2
          call add_items(g, 0_int64, r0, r1)
       end if
    end do
    allocate(ioff(ni + 1))
    ! pass 1: count
    !$omp parallel do schedule(dynamic, 4) private(pos)
    do it = 1, ni
       pos = 0
       call band_item(V, ig(it), im(it), i0(it), i1(it), ylo, yhi, clip, .false., dummy, pos)
       ioff(it + 1) = pos
    end do
    !$omp end parallel do
    ioff(1) = 0
    do it = 1, ni
       ioff(it + 1) = ioff(it + 1) + ioff(it)
    end do
    n = ioff(ni + 1)
    if (allocated(t)) deallocate(t)
    allocate(t(max(1_int64, n)))
    ! pass 2: fill
    !$omp parallel do schedule(dynamic, 4) private(pos)
    do it = 1, ni
       pos = ioff(it)
       call band_item(V, ig(it), im(it), i0(it), i1(it), ylo, yhi, clip, .true., t, pos)
    end do
    !$omp end parallel do
  contains
    subroutine add_items(g_, m_, r0_, r1_)
      integer(int64), intent(in) :: g_, m_, r0_, r1_
      integer(int64) :: c0
      integer(int64), allocatable :: w(:)
      c0 = r0_
      do while (c0 <= r1_)
         if (ni == size(ig, kind=int64)) then
            allocate(w(2 * ni)); w(1:ni) = ig(1:ni); call move_alloc(w, ig)
            allocate(w(2 * ni)); w(1:ni) = im(1:ni); call move_alloc(w, im)
            allocate(w(2 * ni)); w(1:ni) = i0(1:ni); call move_alloc(w, i0)
            allocate(w(2 * ni)); w(1:ni) = i1(1:ni); call move_alloc(w, i1)
         end if
         ni = ni + 1; ig(ni) = g_; im(ni) = m_; i0(ni) = c0; i1(ni) = min(r1_, c0 + CH - 1)
         c0 = c0 + CH
      end do
    end subroutine add_items
  end subroutine TrapDedupDecodeBand

  !> One work item of a band query: records gidx(r0:r1) of group g, member mm (pattern groups) or
  !> every occurrence (runs / singles). fill = .false.: only count (pos += count).
  subroutine band_item(V, g, mm, r0, r1, ylo, yhi, clip, fill, t, pos)
    type(TrapDedupView), intent(in) :: V
    integer(int64), intent(in) :: g, mm, r0, r1, ylo, yhi
    logical, intent(in) :: clip, fill
    type(Trapezoid), intent(inout) :: t(:)
    integer(int64), intent(inout) :: pos
    integer(int64) :: r, k, u, p, tx, ty, j, ma, mz, lo, hi, mid
    logical :: miss
    p = V%gp(g)
    do r = r0, r1
       k = V%gidx(r); u = V%ru(k)
       if (p > 0) then
          if (mm < V%rk0(k) .or. mm > V%rk1(k)) cycle
          ma = V%rmoff(k) + 1; mz = V%rmoff(k + 1)
          miss = .false.
          if (mz >= ma) then                       ! binary search in the ascending missing list
             lo = ma; hi = mz
             do while (lo <= hi)
                mid = (lo + hi) / 2
                if (V%rmiss(mid) == mm) then
                   miss = .true.; exit
                else if (V%rmiss(mid) < mm) then
                   lo = mid + 1
                else
                   hi = mid - 1
                end if
             end do
          end if
          if (miss) cycle
          tx = int(V%rbx(k), int64) + V%pdx(V%poff(p) + mm); ty = int(V%rby(k), int64) + V%pdy(V%poff(p) + mm)
          call emit_occ(V, u, tx, ty, ylo, yhi, clip, fill, t, pos)
       else
          do j = 0, V%rcnt(k) - 1
             tx = int(V%rbx(k), int64) + j * V%rpx(k); ty = int(V%rby(k), int64) + j * V%rpy(k)
             call emit_occ(V, u, tx, ty, ylo, yhi, clip, fill, t, pos)
          end do
       end if
    end do
  end subroutine band_item

  !> The trapezoids of dictionary entry u translated by (tx, ty) that meet rows ylo..yhi.
  subroutine emit_occ(V, u, tx, ty, ylo, yhi, clip, fill, t, pos)
    type(TrapDedupView), intent(in) :: V
    integer(int64), intent(in) :: u, tx, ty, ylo, yhi
    logical, intent(in) :: clip, fill
    type(Trapezoid), intent(inout) :: t(:)
    integer(int64), intent(inout) :: pos
    integer(int64) :: q
    type(Trapezoid) :: c
    integer :: st
    if (ty + V%uh(u) <= ylo) return
    do q = V%uoff(u) + 1, V%uoff(u + 1)
       if (V%u(q)%y1 + ty >= yhi) exit             ! canonical order: y1 ascending
       if (V%u(q)%y2 + ty > ylo) then
          pos = pos + 1
          if (fill) then
             t(pos) = tshift(V%u(q), int(tx, int32), int(ty, int32))
             if (clip) then
                call trap_clip_y(t(pos), ylo, yhi, c, st)
                t(pos) = c
             end if
          end if
       end if
    end do
  end subroutine emit_occ

  ! ------------------------------------------------------------------ store file I/O

  !> Write S to path (binary stream). status: 0 ok, 1 I/O error.
  subroutine TrapDedupWrite(S, path, status)
    type(TrapDedup), intent(in) :: S
    character(len=*), intent(in) :: path
    integer, intent(out) :: status
    interface
       integer(c_int) function c_rename(from, to) bind(c, name='rename')
         import :: c_int, c_char
         character(kind=c_char), intent(in) :: from(*), to(*)
       end function c_rename
    end interface
    integer :: u, ios
    integer(int64) :: i
    status = 0
    open(newunit=u, file=path//'.tmp', access='stream', form='unformatted', status='replace', action='write', iostat=ios)
    if (ios /= 0) then
       status = 1; return
    end if
    !> 'TDDS' = TDDP layout preceded by the int32 block scheme of the dictionary geometry
    !> (GeomBackendModule: 0 plain, FHE ids reserved); readers also accept the older 'TDDP'.
    write(u, iostat=ios) 'TDDS', S%scheme
    if (ios /= 0) status = 1
    write(u, iostat=ios) S%ver, S%n, S%nclu, S%nu, S%nut, S%npat, S%nrec, S%cm, S%rawsz, S%rawpat, &
         S%rawrec, S%nrec_pat, S%nrec_run, S%nrec_one, S%nmiss, S%npl_pat, S%npl_run, S%nu_single, S%nut_single
    if (ios /= 0) status = 1
    call wcold(S%dict)
    call wbytes(S%zsz); call wbytes(S%zpat); call wbytes(S%zrec)
    write(u, iostat=ios) S%ndch, S%nrch
    if (ios /= 0) status = 1
    do i = 1, S%ndch
       call wcold(S%dch(i))
    end do
    do i = 1, S%nrch
       write(u, iostat=ios) S%rch(i)%nrec, S%rch(i)%raw
       if (ios /= 0) status = 1
       call wbytes(S%rch(i)%z)
    end do
    close(u, iostat=ios)
    if (ios /= 0) status = 1
    if (status == 0) then                            ! a reader never sees a partial file
       if (c_rename(path//'.tmp'//c_null_char, path//c_null_char) /= 0) status = 1
    end if
  contains
    subroutine wbytes(b)
      integer(int8), allocatable, intent(in) :: b(:)
      integer(int64) :: m
      m = -1
      if (allocated(b)) m = size(b, kind=int64)
      write(u, iostat=ios) m
      if (ios /= 0) status = 1
      if (m > 0) write(u, iostat=ios) b
      if (ios /= 0) status = 1
    end subroutine wbytes
    subroutine wcold(C)
      type(TrapCold), intent(in) :: C
      integer(int64) :: mo, mb
      mo = -1; mb = -1
      if (allocated(C%off)) mo = size(C%off, kind=int64)
      if (allocated(C%buf)) mb = size(C%buf, kind=int64)
      write(u, iostat=ios) C%n, C%nch, mo, mb
      if (ios /= 0) status = 1
      if (mo > 0) write(u, iostat=ios) C%off
      if (ios /= 0) status = 1
      if (mb > 0) write(u, iostat=ios) C%buf
      if (ios /= 0) status = 1
    end subroutine wcold
  end subroutine TrapDedupWrite

  !> Read a store written by TrapDedupWrite. status: 0 ok, 1 I/O error or bad file.
  subroutine TrapDedupRead(path, S, status)
    character(len=*), intent(in) :: path
    type(TrapDedup), intent(inout) :: S
    integer, intent(out) :: status
    integer :: u, ios
    integer(int64) :: i
    character(len=4) :: mg
    call TrapDedupRelease(S)
    status = 0
    open(newunit=u, file=path, access='stream', form='unformatted', status='old', action='read', iostat=ios)
    if (ios /= 0) then
       status = 1; return
    end if
    read(u, iostat=ios) mg
    if (ios /= 0 .or. (mg /= 'TDDP' .and. mg /= 'TDDS')) then
       status = 1; close(u); return
    end if
    S%scheme = K_SCHEME_PLAIN
    if (mg == 'TDDS') read(u, iostat=ios) S%scheme
    if (ios /= 0) status = 1
    read(u, iostat=ios) S%ver, S%n, S%nclu, S%nu, S%nut, S%npat, S%nrec, S%cm, S%rawsz, S%rawpat, &
         S%rawrec, S%nrec_pat, S%nrec_run, S%nrec_one, S%nmiss, S%npl_pat, S%npl_run, S%nu_single, S%nut_single
    if (ios /= 0) then
       status = 1; close(u); return
    end if
    call rcold(S%dict)
    call rbytes(S%zsz); call rbytes(S%zpat); call rbytes(S%zrec)
    read(u, iostat=ios) S%ndch, S%nrch
    if (ios /= 0) then
       status = 1; close(u); return
    end if
    allocate(S%dch(max(1_int64, S%ndch)), S%rch(max(1_int64, S%nrch)))
    do i = 1, S%ndch
       call rcold(S%dch(i))
    end do
    do i = 1, S%nrch
       read(u, iostat=ios) S%rch(i)%nrec, S%rch(i)%raw
       if (ios /= 0) status = 1
       call rbytes(S%rch(i)%z)
    end do
    if (ios /= 0) status = 1
    close(u)
  contains
    subroutine rbytes(b)
      integer(int8), allocatable, intent(inout) :: b(:)
      integer(int64) :: m
      read(u, iostat=ios) m
      if (ios /= 0) then
         status = 1; return
      end if
      if (m >= 0) then
         allocate(b(m))
         if (m > 0) read(u, iostat=ios) b
         if (ios /= 0) status = 1
      end if
      if (ios /= 0) status = 1
    end subroutine rbytes
    subroutine rcold(C)
      type(TrapCold), intent(inout) :: C
      integer(int64) :: mo, mb
      read(u, iostat=ios) C%n, C%nch, mo, mb
      if (ios /= 0) then
         status = 1; return
      end if
      if (mo >= 0) then
         allocate(C%off(mo))
         if (mo > 0) read(u, iostat=ios) C%off
         if (ios /= 0) status = 1
      end if
      if (mb >= 0) then
         allocate(C%buf(mb))
         if (mb > 0) read(u, iostat=ios) C%buf
         if (ios /= 0) status = 1
      end if
      if (ios /= 0) status = 1
    end subroutine rcold
  end subroutine TrapDedupRead

  ! ------------------------------------------------------------------ streaming band encoder
  !
  ! TrapDedupStreamAppend(Z, t, n, ylo) takes one band at a time (bands in increasing row order;
  ! every trapezoid of a later call has y1 >= its ylo). Per band:
  !   1. clusters of the band (make_clusters; a cluster never spans two bands);
  !   2. every normalised cluster is serialised canonically (varints of the TrapCold delta
  !      fields) and hashed; the global dictionary maps hash -> entry and compares the bytes
  !      exactly, so equal entries are equal clusters. New entries are appended to the arena and,
  !      every K_SEAL trapezoids, sealed into a TrapCold chunk (the stored dictionary);
  !   3. placements (u, tx, ty). With frames (TrapDedupStreamSetFrames: the instance offsets of an
  !      array and the instance footprint) a cluster is assigned to the instance k whose footprint
  !      contains it, and its placement is (u, base + P_k) with base = (tx, ty) - P_k and P the
  !      instance offsets sorted by (oy, ox). Placements of the same (u, base) are collected in an
  !      open pattern record across bands (members k0..k1, missing members listed); the record is
  !      closed when the band rows have passed its last member (min-heap on base + max P_y).
  !      Placements without a frame become per-band runs / singles.
  !   4. closed records are written (sorted by entry) to a varint stream, zstd'ed per K_RCHUNK.
  ! Memory: dictionary (arena ~ 12-20 B per distinct trapezoid + 28 B per entry + sealed chunks),
  ! open records (~40 B each), and one band.

  !> Seam grid G of the band results (statistics only: traps in clusters touching a seam row).
  subroutine TrapDedupStreamSetSeam(Z, seam)
    type(TrapDedupStream), intent(inout) :: Z
    integer(int64), intent(in) :: seam
    Z%seam = seam
  end subroutine TrapDedupStreamSetSeam

  !> One line of the streaming statistics (call before Finish).
  function TrapDedupStreamStatsLine(Z) result(s_)
    type(TrapDedupStream), intent(in) :: Z
    character(len=300) :: s_
    write(s_, '(a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a,i0)') 'n=', Z%n, ' seam_traps=', Z%n_seam, ' arena_B=', Z%arn, &
         ' arena_seam_new_B=', Z%ar_seam_new, ' uniq=', Z%nu, ' uniq_traps=', Z%nut, ' open_records=', Z%nopen
  end function TrapDedupStreamStatsLine

  !> Array frames: nf instances at integer offsets (ox, oy); qx, qy = the instance footprint
  !> (convex quad, relative to the instance offset). Call before the first band.
  subroutine TrapDedupStreamSetFrames(Z, nf, ox, oy, qx, qy)
    type(TrapDedupStream), intent(inout) :: Z
    integer(int64), intent(in) :: nf, ox(:), oy(:)
    real(real64), intent(in) :: qx(4), qy(4)
    integer(int64), allocatable :: key(:), kx(:)
    integer(int32), allocatable :: perm(:), p2(:)
    integer(int64) :: i, m
    real(real64) :: a2
    Z%nf = nf
    if (nf <= 0) return
    ! sort by (oy, ox): sort by ox, then stable by rank (two key sorts, no stability assumption)
    allocate(key(nf), perm(nf), kx(nf), p2(nf))
    do i = 1, nf
       kx(i) = ox(i) + 4611686018427387904_int64 / 2; perm(i) = int(i, int32)
    end do
    m = nf
    call CompactSortPairs(kx, perm, m)
    do i = 1, nf
       key(i) = (oy(perm(i)) + 2147483648_int64) * 4294967296_int64 + (i - 1); p2(i) = perm(i)
    end do
    call CompactSortPairs(key, p2, m)
    allocate(Z%fox(nf), Z%foy(nf), Z%pdx(nf), Z%pdy(nf))
    do i = 1, nf
       Z%fox(i) = ox(p2(i)); Z%foy(i) = oy(p2(i))
    end do
    do i = 1, nf
       Z%pdx(i) = int(Z%fox(i) - Z%fox(1), int32); Z%pdy(i) = int(Z%foy(i) - Z%foy(1), int32)
    end do
    Z%qx = qx; Z%qy = qy
    Z%qymin = minval(qy); Z%qymax = maxval(qy)
    a2 = 0
    do i = 1, 4
       a2 = a2 + qx(i) * qy(mod(i, 4) + 1) - qx(mod(i, 4) + 1) * qy(i)
    end do
    Z%qsgn = merge(1.0_real64, -1.0_real64, a2 >= 0)
  end subroutine TrapDedupStreamSetFrames

  subroutine grow64(a, need)
    integer(int64), allocatable, intent(inout) :: a(:)
    integer(int64), intent(in) :: need
    integer(int64), allocatable :: w(:)
    integer(int64) :: m
    if (.not. allocated(a)) then
       allocate(a(max(need, 1024_int64))); return
    end if
    m = size(a, kind=int64)
    if (need <= m) return
    allocate(w(max(need, 2 * m))); w(1:m) = a; call move_alloc(w, a)
  end subroutine grow64

  subroutine grow32(a, need)
    integer(int32), allocatable, intent(inout) :: a(:)
    integer(int64), intent(in) :: need
    integer(int32), allocatable :: w(:)
    integer(int64) :: m
    if (.not. allocated(a)) then
       allocate(a(max(need, 1024_int64))); return
    end if
    m = size(a, kind=int64)
    if (need <= m) return
    allocate(w(max(need, 2 * m))); w(1:m) = a; call move_alloc(w, a)
  end subroutine grow32

  subroutine grow8(a, need)
    integer(int8), allocatable, intent(inout) :: a(:)
    integer(int64), intent(in) :: need
    integer(int8), allocatable :: w(:)
    integer(int64) :: m
    if (.not. allocated(a)) then
       allocate(a(max(need, 65536_int64))); return
    end if
    m = size(a, kind=int64)
    if (need <= m) return
    allocate(w(max(need, m + m / 2))); w(1:m) = a; call move_alloc(w, a)
  end subroutine grow8

  pure integer(int64) function vlen(v)
    integer(int64), intent(in) :: v
    integer(int64) :: x
    vlen = 1; x = ishft(v, -7)
    do while (x /= 0)
       vlen = vlen + 1; x = ishft(x, -7)
    end do
  end function vlen

  pure subroutine put_v(b, pos, v)
    integer(int8), intent(inout) :: b(:)
    integer(int64), intent(inout) :: pos
    integer(int64), intent(in) :: v
    integer(int64) :: x
    x = v
    do
       if (x < 128_int64) then
          pos = pos + 1; b(pos) = int(x, int8)
          exit
       end if
       pos = pos + 1; b(pos) = int(ior(iand(x, 127_int64), 128_int64) - 256_int64, int8)
       x = ishft(x, -7)
    end do
  end subroutine put_v

  !> The 10 canonical serialisation fields of t, normalised by (tx, ty); py1 / plax = normalised
  !> y1 / l%ax of the previous trapezoid of the cluster (0 for the first).
  pure subroutine ser_fields(t, py1, plax, tx, ty, f)
    type(Trapezoid), intent(in) :: t
    integer(int64), intent(in) :: py1, plax, tx, ty
    integer(int64), intent(out) :: f(10)
    f(1) = zz64(int(t%y1, int64) - ty - py1); f(2) = zz64(int(t%y2, int64) - t%y1)
    f(3) = zz64(int(t%l%ax, int64) - tx - plax); f(4) = zz64(int(t%r%ax, int64) - t%l%ax)
    f(5) = zz64(int(t%l%k, int64)); f(6) = zz64(int(t%l%dx, int64)); f(7) = zz64(int(t%l%dy, int64))
    f(8) = zz64(int(t%r%k, int64)); f(9) = zz64(int(t%r%dx, int64)); f(10) = zz64(int(t%r%dy, int64))
  end subroutine ser_fields

  !> Normalised trapezoids of arena bytes b(pos+1 ...) (m of them) -> o(1:m).
  subroutine deser(b, pos, m, o)
    integer(int8), intent(in) :: b(:)
    integer(int64), intent(inout) :: pos
    integer(int64), intent(in) :: m
    type(Trapezoid), intent(inout) :: o(:)
    integer(int64) :: j, y1, lax
    y1 = 0; lax = 0
    do j = 1, m
       y1 = y1 + unzz64(bs_get(b, pos)); o(j)%y1 = int(y1, int32)
       o(j)%y2 = int(y1 + unzz64(bs_get(b, pos)), int32)
       lax = lax + unzz64(bs_get(b, pos)); o(j)%l%ax = int(lax, int32)
       o(j)%r%ax = int(lax + unzz64(bs_get(b, pos)), int32)
       o(j)%l%k = int(unzz64(bs_get(b, pos)), int32); o(j)%l%dx = int(unzz64(bs_get(b, pos)), int32)
       o(j)%l%dy = int(unzz64(bs_get(b, pos)), int32)
       o(j)%r%k = int(unzz64(bs_get(b, pos)), int32); o(j)%r%dx = int(unzz64(bs_get(b, pos)), int32)
       o(j)%r%dy = int(unzz64(bs_get(b, pos)), int32)
    end do
  end subroutine deser

  !> Dictionary look-up (read only, thread safe): entry with hash h and serialisation b(1:nb), or 0.
  integer(int64) function dict_find(Z, h, b, nb, m)
    type(TrapDedupStream), intent(in) :: Z
    integer(int64), intent(in) :: h, nb, m
    integer(int8), intent(in) :: b(:)
    integer(int64) :: slot, e, q, a
    logical :: eq
    dict_find = 0
    if (Z%tcap == 0) return
    slot = iand(h, Z%tcap - 1) + 1
    do
       e = Z%tab(slot)
       if (e == 0) return
       if (Z%ehash(e) == h .and. Z%ecnt(e) == m .and. Z%eoff(e + 1) - Z%eoff(e) == nb) then
          a = Z%eoff(e); eq = .true.
          do q = 1, nb
             if (Z%ar(a + q) /= b(q)) then
                eq = .false.; exit
             end if
          end do
          if (eq) then
             dict_find = e; return
          end if
       end if
       slot = iand(slot, Z%tcap - 1) + 1
    end do
  end function dict_find

  subroutine dict_slot_put(Z, e)
    type(TrapDedupStream), intent(inout) :: Z
    integer(int64), intent(in) :: e
    integer(int64) :: slot
    slot = iand(Z%ehash(e), Z%tcap - 1) + 1
    do while (Z%tab(slot) /= 0)
       slot = iand(slot, Z%tcap - 1) + 1
    end do
    Z%tab(slot) = e
  end subroutine dict_slot_put

  !> Append a new entry (serialisation b(1:nb), m trapezoids, hash h); returns its id.
  integer(int64) function dict_insert(Z, h, b, nb, m)
    type(TrapDedupStream), intent(inout) :: Z
    integer(int64), intent(in) :: h, nb, m
    integer(int8), intent(in) :: b(:)
    integer(int64) :: e
    call grow8(Z%ar, Z%arn + nb)
    Z%ar(Z%arn + 1:Z%arn + nb) = b(1:nb)
    Z%nu = Z%nu + 1; e = Z%nu
    call grow64(Z%eoff, e + 1); call grow32(Z%ecnt, e); call grow32(Z%enpl, e); call grow64(Z%ehash, e)
    Z%eoff(e) = Z%arn; Z%arn = Z%arn + nb; Z%eoff(e + 1) = Z%arn
    Z%ecnt(e) = int(m, int32); Z%enpl(e) = 0; Z%ehash(e) = h
    Z%nut = Z%nut + m
    if (2 * Z%nu > Z%tcap) then                    ! rehash at load 1/2
       Z%tcap = max(1048576_int64, 2 * Z%tcap)
       if (allocated(Z%tab)) deallocate(Z%tab)
       allocate(Z%tab(Z%tcap)); Z%tab = 0
       block
         integer(int64) :: q
         do q = 1, Z%nu
            call dict_slot_put(Z, q)
         end do
       end block
    else
       call dict_slot_put(Z, e)
    end if
    dict_insert = e
  end function dict_insert

  !> Seal entries nsu+1..nu (all of them if force, else only when >= K_SEAL trapezoids wait).
  subroutine dict_seal(Z, force, status)
    type(TrapDedupStream), intent(inout) :: Z
    logical, intent(in) :: force
    integer, intent(inout) :: status
    integer(int64) :: e, m, pos, o, ntr
    integer(int64), allocatable :: to(:)
    type(Trapezoid), allocatable :: w(:)
    type(TrapCold), allocatable :: g(:)
    integer :: st
    if (Z%nsu >= Z%nu) return
    ntr = 0
    do e = Z%nsu + 1, Z%nu
       ntr = ntr + Z%ecnt(e)
    end do
    if (.not. force .and. ntr < K_SEAL) return
    allocate(w(max(1_int64, ntr)), to(Z%nu - Z%nsu + 1))
    to(1) = 0
    do e = Z%nsu + 1, Z%nu
       to(e - Z%nsu + 1) = to(e - Z%nsu) + Z%ecnt(e)
    end do
    !$omp parallel do schedule(dynamic, 1024) private(pos, o, m)
    do e = Z%nsu + 1, Z%nu
       pos = Z%eoff(e); o = to(e - Z%nsu); m = Z%ecnt(e)
       call deser(Z%ar, pos, m, w(o + 1:o + m))
    end do
    !$omp end parallel do
    if (.not. allocated(Z%dch)) allocate(Z%dch(16))
    if (Z%ndch == size(Z%dch, kind=int64)) then
       allocate(g(2 * Z%ndch))
       do e = 1, Z%ndch
          call move_cold(Z%dch(e), g(e))
       end do
       call move_alloc(g, Z%dch)
    end if
    Z%ndch = Z%ndch + 1
    call TrapColdEncode(w, ntr, Z%dch(Z%ndch), st)
    if (st /= 0) status = 1
    Z%nsu = Z%nu
  end subroutine dict_seal

  subroutine move_cold(a, b)
    type(TrapCold), intent(inout) :: a, b
    b%n = a%n; b%nch = a%nch
    if (allocated(a%off)) call move_alloc(a%off, b%off)
    if (allocated(a%buf)) call move_alloc(a%buf, b%buf)
  end subroutine move_cold

  ! ---- open pattern records: hash (u, bx, by) -> record, heap on close row, missing lists

  pure integer(int64) function okey(u, bx, by)
    integer(int64), intent(in) :: u, bx, by
    okey = mix64(ieor(mix64(u * 4294967296_int64 + (bx + 2147483648_int64)), by + 2147483648_int64))
  end function okey

  integer(int64) function open_find(Z, u, bx, by)
    type(TrapDedupStream), intent(in) :: Z
    integer(int64), intent(in) :: u, bx, by
    integer(int64) :: slot, r
    open_find = 0
    if (Z%otcap == 0) return
    slot = iand(okey(u, bx, by), Z%otcap - 1) + 1
    do
       r = Z%otab(slot)
       if (r == 0) return
       if (r > 0) then
          if (Z%ou(r) == u .and. Z%obx(r) == bx .and. Z%oby(r) == by) then
             open_find = r; return
          end if
       end if
       slot = iand(slot, Z%otcap - 1) + 1
    end do
  end function open_find

  subroutine open_slot_put(Z, r)
    type(TrapDedupStream), intent(inout) :: Z
    integer(int64), intent(in) :: r
    integer(int64) :: slot
    slot = iand(okey(int(Z%ou(r), int64), int(Z%obx(r), int64), int(Z%oby(r), int64)), Z%otcap - 1) + 1
    do while (Z%otab(slot) > 0)
       slot = iand(slot, Z%otcap - 1) + 1
    end do
    if (Z%otab(slot) < 0) Z%ottomb = Z%ottomb - 1
    Z%otab(slot) = int(r, int32)
    Z%otn = Z%otn + 1
  end subroutine open_slot_put

  subroutine open_rehash(Z)
    type(TrapDedupStream), intent(inout) :: Z
    integer(int32), allocatable :: old(:)
    integer(int64) :: i
    if (allocated(Z%otab)) call move_alloc(Z%otab, old)
    Z%otcap = 1048576
    do while (Z%otcap < 4 * (Z%nopen + 1))
       Z%otcap = 2 * Z%otcap
    end do
    allocate(Z%otab(Z%otcap)); Z%otab = 0
    Z%otn = 0; Z%ottomb = 0
    if (allocated(old)) then
       do i = 1, size(old, kind=int64)
          if (old(i) > 0) call open_slot_put(Z, int(old(i), int64))
       end do
    end if
  end subroutine open_rehash

  subroutine open_slot_del(Z, r)
    type(TrapDedupStream), intent(inout) :: Z
    integer(int64), intent(in) :: r
    integer(int64) :: slot
    slot = iand(okey(int(Z%ou(r), int64), int(Z%obx(r), int64), int(Z%oby(r), int64)), Z%otcap - 1) + 1
    do while (Z%otab(slot) /= r)
       slot = iand(slot, Z%otcap - 1) + 1
    end do
    Z%otab(slot) = -1; Z%otn = Z%otn - 1; Z%ottomb = Z%ottomb + 1
  end subroutine open_slot_del

  subroutine heap_push(Z, key, id)
    type(TrapDedupStream), intent(inout) :: Z
    integer(int64), intent(in) :: key, id
    integer(int64) :: i, p, tk
    integer(int32) :: ti
    Z%hn = Z%hn + 1
    call grow64(Z%hk, Z%hn); call grow32(Z%hid, Z%hn)
    i = Z%hn; Z%hk(i) = key; Z%hid(i) = int(id, int32)
    do while (i > 1)
       p = i / 2
       if (Z%hk(p) <= Z%hk(i)) exit
       tk = Z%hk(p); Z%hk(p) = Z%hk(i); Z%hk(i) = tk
       ti = Z%hid(p); Z%hid(p) = Z%hid(i); Z%hid(i) = ti
       i = p
    end do
  end subroutine heap_push

  integer(int64) function heap_pop(Z)
    type(TrapDedupStream), intent(inout) :: Z
    integer(int64) :: i, c, tk
    integer(int32) :: ti
    heap_pop = Z%hid(1)
    Z%hk(1) = Z%hk(Z%hn); Z%hid(1) = Z%hid(Z%hn); Z%hn = Z%hn - 1
    i = 1
    do
       c = 2 * i
       if (c > Z%hn) exit
       if (c + 1 <= Z%hn) then
          if (Z%hk(c + 1) < Z%hk(c)) c = c + 1
       end if
       if (Z%hk(i) <= Z%hk(c)) exit
       tk = Z%hk(c); Z%hk(c) = Z%hk(i); Z%hk(i) = tk
       ti = Z%hid(c); Z%hid(c) = Z%hid(i); Z%hid(i) = ti
       i = c
    end do
  end function heap_pop

  !> New open record for (u, base) with first member k; returns its id.
  integer(int64) function open_new(Z, u, bx, by, k)
    type(TrapDedupStream), intent(inout) :: Z
    integer(int64), intent(in) :: u, bx, by, k
    integer(int64) :: r
    if (Z%nofree > 0) then
       r = Z%ofree(Z%nofree); Z%nofree = Z%nofree - 1
    else
       Z%ocap = Z%ocap + 1; r = Z%ocap
       call grow32(Z%ou, r); call grow32(Z%obx, r); call grow32(Z%oby, r); call grow32(Z%ok0, r)
       call grow32(Z%okl, r); call grow32(Z%ocnt, r); call grow32(Z%omh, r); call grow32(Z%omt, r)
       call grow32(Z%onm, r)
    end if
    Z%ou(r) = int(u, int32); Z%obx(r) = int(bx, int32); Z%oby(r) = int(by, int32)
    Z%ok0(r) = int(k, int32); Z%okl(r) = int(k, int32); Z%ocnt(r) = 1
    Z%omh(r) = 0; Z%omt(r) = 0; Z%onm(r) = 0
    Z%nopen = Z%nopen + 1
    if (2 * (Z%otn + Z%ottomb + 1) > Z%otcap) call open_rehash(Z)
    call open_slot_put(Z, r)
    call heap_push(Z, by + Z%pdy(Z%nf), r)
    open_new = r
  end function open_new

  !> Member k arrives for open record r (k > okl(r)): members okl+1..k-1 are missing.
  subroutine open_add(Z, r, k)
    type(TrapDedupStream), intent(inout) :: Z
    integer(int64), intent(in) :: r, k
    integer(int64) :: mm, nd
    do mm = Z%okl(r) + 1, k - 1
       if (Z%mfree > 0) then
          nd = Z%mfree; Z%mfree = Z%mnx(nd)
       else
          Z%mn = Z%mn + 1; nd = Z%mn
          call grow32(Z%mk, nd); call grow32(Z%mnx, nd)
       end if
       Z%mk(nd) = int(mm, int32); Z%mnx(nd) = 0
       if (Z%omt(r) > 0) then
          Z%mnx(Z%omt(r)) = int(nd, int32)
       else
          Z%omh(r) = int(nd, int32)
       end if
       Z%omt(r) = int(nd, int32); Z%onm(r) = Z%onm(r) + 1
    end do
    Z%okl(r) = int(k, int32); Z%ocnt(r) = Z%ocnt(r) + 1
  end subroutine open_add

  ! ---- record batches (one per band): sorted by entry, then written

  subroutine batch_add(Bt, kind, u, bx, by, a1, a2, a3, a4)
    type(RecBatch), intent(inout) :: Bt
    integer(int64), intent(in) :: kind, u, bx, by, a1, a2, a3, a4
    integer(int64) :: i
    Bt%n = Bt%n + 1; i = Bt%n
    call grow64(Bt%f, 8 * i)
    Bt%f(8*i - 7) = kind; Bt%f(8*i - 6) = u; Bt%f(8*i - 5) = bx; Bt%f(8*i - 4) = by
    Bt%f(8*i - 3) = a1; Bt%f(8*i - 2) = a2; Bt%f(8*i - 1) = a3; Bt%f(8*i) = a4
    call grow64(Bt%moff, i + 1)
    if (i == 1) Bt%moff(1) = 0
    Bt%moff(i + 1) = Bt%nm
  end subroutine batch_add

  subroutine batch_miss(Bt, mm)
    type(RecBatch), intent(inout) :: Bt
    integer(int64), intent(in) :: mm
    Bt%nm = Bt%nm + 1
    call grow32(Bt%miss, Bt%nm)
    Bt%miss(Bt%nm) = int(mm, int32)
    Bt%moff(Bt%n + 1) = Bt%nm
  end subroutine batch_miss

  !> Close open record r into the batch (a record with one member becomes a single).
  subroutine open_close(Z, r, Bt)
    type(TrapDedupStream), intent(inout) :: Z
    integer(int64), intent(in) :: r
    type(RecBatch), intent(inout) :: Bt
    integer(int64) :: k0, nd, nx
    k0 = Z%ok0(r)
    if (Z%ocnt(r) == 1) then
       call batch_add(Bt, 0_int64, int(Z%ou(r), int64), int(Z%obx(r), int64) + Z%pdx(k0), &
                      int(Z%oby(r), int64) + Z%pdy(k0), 1_int64, 0_int64, 0_int64, 0_int64)
       Z%npl_run = Z%npl_run + 1
    else
       call batch_add(Bt, 2_int64, int(Z%ou(r), int64), int(Z%obx(r), int64), int(Z%oby(r), int64), &
                      1_int64, k0, int(Z%okl(r), int64), int(Z%onm(r), int64))
       nd = Z%omh(r)
       do while (nd > 0)
          call batch_miss(Bt, int(Z%mk(nd), int64))
          nd = Z%mnx(nd)
       end do
       Z%nmiss = Z%nmiss + Z%onm(r); Z%npl_pat = Z%npl_pat + Z%ocnt(r)
    end if
    if (Z%omh(r) > 0) then                        ! the missing list goes back to the free pool
       nx = Z%omt(r)
       Z%mnx(nx) = int(Z%mfree, int32); Z%mfree = Z%omh(r)
    end if
    call open_slot_del(Z, r)
    Z%nofree = Z%nofree + 1
    call grow32(Z%ofree, Z%nofree)
    Z%ofree(Z%nofree) = int(r, int32)
    Z%nopen = Z%nopen - 1
  end subroutine open_close

  !> Write the batch (sorted by entry; ties in insertion order) to the record stream.
  !> Record: tag (0 single, 1 run, 2 pattern), zz(du), zz(dbx), zz(dby), then
  !>   run: cnt-2, zz(px), zz(py);  pattern: p-1, k0-1, k1-k0, nmiss, gaps (m - prev - 1, prev from k0).
  subroutine batch_emit(Z, Bt, status)
    type(TrapDedupStream), intent(inout) :: Z
    type(RecBatch), intent(inout) :: Bt
    integer, intent(inout) :: status
    integer(int64), allocatable :: key(:)
    integer(int32), allocatable :: ord(:)
    integer(int64) :: i, j, r, kind, prev, m
    if (Bt%n == 0) return
    allocate(key(Bt%n), ord(Bt%n))
    do i = 1, Bt%n
       key(i) = Bt%f(8*i - 6) * 4294967296_int64 + (i - 1); ord(i) = int(i, int32)
    end do
    m = Bt%n
    call rsort_pairs(key, ord, m)
    do j = 1, Bt%n
       r = ord(j); kind = Bt%f(8*r - 7)
       call bs_put(Z%Br, kind)
       call bs_put(Z%Br, zz64(Bt%f(8*r - 6) - Z%pu)); Z%pu = Bt%f(8*r - 6)
       call bs_put(Z%Br, zz64(Bt%f(8*r - 5) - Z%pbx)); Z%pbx = Bt%f(8*r - 5)
       call bs_put(Z%Br, zz64(Bt%f(8*r - 4) - Z%pby)); Z%pby = Bt%f(8*r - 4)
       if (kind == 1) then
          call bs_put(Z%Br, Bt%f(8*r - 3) - 2); call bs_put(Z%Br, zz64(Bt%f(8*r - 2)))
          call bs_put(Z%Br, zz64(Bt%f(8*r - 1)))
          Z%nrec_run = Z%nrec_run + 1
       else if (kind == 2) then
          call bs_put(Z%Br, Bt%f(8*r - 3) - 1); call bs_put(Z%Br, Bt%f(8*r - 2) - 1)
          call bs_put(Z%Br, Bt%f(8*r - 1) - Bt%f(8*r - 2)); call bs_put(Z%Br, Bt%f(8*r))
          prev = Bt%f(8*r - 2)
          do i = Bt%moff(r) + 1, Bt%moff(r + 1)
             call bs_put(Z%Br, Bt%miss(i) - prev - 1); prev = Bt%miss(i)
          end do
          Z%nrec_pat = Z%nrec_pat + 1
       else
          Z%nrec_one = Z%nrec_one + 1
       end if
       Z%brec = Z%brec + 1; Z%nrec = Z%nrec + 1
    end do
    Bt%n = 0; Bt%nm = 0
    if (Z%Br%n >= K_RCHUNK) call rec_flush(Z, status)
  end subroutine batch_emit

  subroutine rec_flush(Z, status)
    type(TrapDedupStream), intent(inout) :: Z
    integer, intent(inout) :: status
    type(ZChunk), allocatable :: g(:)
    integer(int64) :: i
    if (Z%brec == 0) return
    if (.not. allocated(Z%rch)) allocate(Z%rch(16))
    if (Z%nrch == size(Z%rch, kind=int64)) then
       allocate(g(2 * Z%nrch))
       do i = 1, Z%nrch
          g(i)%nrec = Z%rch(i)%nrec; g(i)%raw = Z%rch(i)%raw
          call move_alloc(Z%rch(i)%z, g(i)%z)
       end do
       call move_alloc(g, Z%rch)
    end if
    Z%nrch = Z%nrch + 1
    Z%rch(Z%nrch)%nrec = Z%brec; Z%rch(Z%nrch)%raw = Z%Br%n
    call zpack(Z%Br, Z%rch(Z%nrch)%z, 9, status)
    Z%Br%n = 0; Z%brec = 0; Z%pu = 0; Z%pbx = 0; Z%pby = 0
  end subroutine rec_flush

  !> Append one band: the trapezoids t(1:n), all with y1 >= ylo; bands must come in
  !> non-decreasing ylo. status: 0 ok, 1 zstd error, 3 ylo decreased.
  subroutine TrapDedupStreamAppend(Z, t, n, ylo, status)
    type(TrapDedupStream), intent(inout) :: Z
    type(Trapezoid), intent(in) :: t(:)
    integer(int64), intent(in) :: n, ylo
    integer, intent(out) :: status
    integer(int64), parameter :: B31 = 2147483648_int64
    type(Trapezoid), allocatable :: ct(:)
    integer(int64), allocatable :: coff(:), slen(:), soff(:), chash(:), lk(:), lx(:), ly(:), lu(:), bko(:)
    integer(int32), allocatable :: ctx(:), cty(:), corder(:), cu(:), kf(:), cand(:), ord(:), perm(:), rf(:)
    integer(int8), allocatable :: sb(:)
    integer(int64) :: nclu, c, a, ze, m, j, h, pos, py1, plax, f(10), k, nc, e, r, nl, bx, by, i, ii, jj, nb
    integer(int64) :: dxr, dyr, cntr, ymaxb
    real(real64) :: t0, t1, px, py, ex, ey, crs, ln, qxmin, qxmax
    real(real64), parameter :: TOL = 2.0_real64
    logical :: inside, isnorm, stouch
    type(RecBatch) :: Bt
    status = 0
    if (ylo < Z%ylast) then
       status = 3; return
    end if
    Z%ylast = ylo
    t0 = omp_get_wtime()
    ! records whose last member lies below this band are complete
    do while (Z%hn > 0)
       if (Z%hk(1) >= ylo) exit
       r = heap_pop(Z)
       call open_close(Z, r, Bt)
    end do
    if (n <= 0) then
       call batch_emit(Z, Bt, status); return
    end if
    Z%nbands = Z%nbands + 1; Z%n = Z%n + n
    ! ---- 1. clusters
    call make_clusters(t, n, ct, coff, nclu, ctx, cty, corder)
    Z%nclu = Z%nclu + nclu
    dprof(7) = dprof(7) + (omp_get_wtime() - t0)
    ! ---- 2. canonical serialisation + hash
    allocate(slen(nclu), soff(nclu + 1), chash(nclu))
    !$omp parallel do schedule(dynamic, 1024) private(a, ze, py1, plax, j, f, k)
    do c = 1, nclu
       a = coff(c) + 1; ze = coff(c + 1)
       slen(c) = 0; py1 = 0; plax = 0
       do j = a, ze
          call ser_fields(ct(j), py1, plax, int(ctx(c), int64), int(cty(c), int64), f)
          do k = 1, 10
             slen(c) = slen(c) + vlen(f(k))
          end do
          py1 = int(ct(j)%y1, int64) - cty(c); plax = int(ct(j)%l%ax, int64) - ctx(c)
       end do
    end do
    !$omp end parallel do
    soff(1) = 0
    do c = 1, nclu
       soff(c + 1) = soff(c) + slen(c)
    end do
    allocate(sb(max(1_int64, soff(nclu + 1))))
    !$omp parallel do schedule(dynamic, 1024) private(a, ze, py1, plax, j, f, h, pos, k)
    do c = 1, nclu
       a = coff(c) + 1; ze = coff(c + 1)
       py1 = 0; plax = 0; pos = soff(c); h = mix64(ze - a + 1)
       do j = a, ze
          call ser_fields(ct(j), py1, plax, int(ctx(c), int64), int(cty(c), int64), f)
          do k = 1, 10
             call put_v(sb, pos, f(k))
          end do
          h = mix64(ieor(h, f(1) + ishft(f(2), 32))); h = mix64(ieor(h, f(3) + ishft(f(4), 32)))
          h = mix64(ieor(h, f(5) + ishft(f(6), 21) + ishft(f(7), 42)))
          h = mix64(ieor(h, f(8) + ishft(f(9), 21) + ishft(f(10), 42)))
          py1 = int(ct(j)%y1, int64) - cty(c); plax = int(ct(j)%l%ax, int64) - ctx(c)
       end do
       chash(c) = h
    end do
    !$omp end parallel do
    t1 = omp_get_wtime(); Z%t_cluster = Z%t_cluster + (t1 - t0)
    ! ---- 3. dictionary: parallel read-only look-up, then serial insert of the new clusters
    allocate(cu(nclu))
    !$omp parallel do schedule(dynamic, 1024)
    do c = 1, nclu
       cu(c) = int(dict_find(Z, chash(c), sb(soff(c) + 1:soff(c + 1)), slen(c), coff(c + 1) - coff(c)), int32)
    end do
    !$omp end parallel do
    do k = 1, nclu
       c = corder(k)
       if (Z%seam > 0) then
          stouch = modulo(int(cty(c), int64), Z%seam) == 0 .or. modulo(maxval(ct(coff(c) + 1:coff(c + 1))%y2), Z%seam) == 0
          if (stouch) Z%n_seam = Z%n_seam + (coff(c + 1) - coff(c))
       end if
       if (cu(c) == 0) then
          e = dict_find(Z, chash(c), sb(soff(c) + 1:soff(c + 1)), slen(c), coff(c + 1) - coff(c))
          if (e == 0) then
             e = dict_insert(Z, chash(c), sb(soff(c) + 1:soff(c + 1)), slen(c), coff(c + 1) - coff(c))
             if (Z%seam > 0) then
                if (stouch) Z%ar_seam_new = Z%ar_seam_new + slen(c)
             end if
          end if
          cu(c) = int(e, int32)
       end if
       Z%enpl(cu(c)) = Z%enpl(cu(c)) + 1
    end do
    deallocate(sb, slen, soff, chash)
    call dict_seal(Z, .false., status)
    t0 = omp_get_wtime(); Z%t_dict = Z%t_dict + (t0 - t1)
    ! ---- 4. frames: instance of every cluster (0 = none)
    allocate(kf(nclu)); kf = 0
    if (Z%nf > 0) then
       ymaxb = maxval(t(1:n)%y2)
       allocate(cand(Z%nf)); nc = 0
       do k = 1, Z%nf
          if (Z%foy(k) + Z%qymin - TOL <= ymaxb .and. Z%foy(k) + Z%qymax + TOL >= ylo) then
             nc = nc + 1; cand(nc) = int(k, int32)
          end if
       end do
       qxmin = minval(Z%qx) - TOL; qxmax = maxval(Z%qx) + TOL
       !$omp parallel do schedule(dynamic, 1024) private(a, isnorm, px, py, j, k, inside, i, ex, ey, crs, ln)
       do c = 1, nclu
          a = coff(c) + 1
          isnorm = ct(a)%y1 == cty(c) .and. ct(a)%l%ax == ctx(c)
          if (.not. isnorm) cycle
          px = 0.5_real64 * real(sx_floor(ct(a)%l, int(ct(a)%y1, int64), int(ct(a)%y1, int64)) + &
                                 sx_ceil(ct(a)%r, int(ct(a)%y1, int64), int(ct(a)%y1, int64)), real64)
          py = real(ct(a)%y1, real64) + 0.5_real64
          do j = 1, nc
             k = cand(j)
             if (px - Z%fox(k) < qxmin .or. px - Z%fox(k) > qxmax) cycle
             if (py - Z%foy(k) < Z%qymin - TOL .or. py - Z%foy(k) > Z%qymax + TOL) cycle
             inside = .true.
             do i = 1, 4
                ex = Z%qx(mod(i, 4) + 1) - Z%qx(i); ey = Z%qy(mod(i, 4) + 1) - Z%qy(i)
                crs = Z%qsgn * (ex * (py - Z%foy(k) - Z%qy(i)) - ey * (px - Z%fox(k) - Z%qx(i)))
                ln = sqrt(ex * ex + ey * ey)
                if (crs < -TOL * ln) then
                   inside = .false.; exit
                end if
             end do
             if (inside) then
                kf(c) = int(k, int32); exit
             end if
          end do
       end do
       !$omp end parallel do
    end if
    ! ---- 5. placements: open records in member order, the rest to per-band runs / singles
    allocate(lu(nclu), lx(nclu), ly(nclu)); nl = 0
    allocate(ord(nclu), bko(Z%nf + 2)); bko = 0
    do k = 1, nclu                                   ! counting sort by member (stable in anchor order)
       c = corder(k); bko(kf(c) + 2) = bko(kf(c) + 2) + 1
    end do
    do k = 2, Z%nf + 2
       bko(k) = bko(k) + bko(k - 1)
    end do
    do k = 1, nclu
       c = corder(k); bko(kf(c) + 1) = bko(kf(c) + 1) + 1; ord(bko(kf(c) + 1)) = int(c, int32)
    end do
    ! read-only look-up of the records open before this band (parallel); new records are
    ! created serially below (a second look-up finds those created earlier in this band)
    allocate(rf(nclu))
    !$omp parallel do schedule(dynamic, 4096) private(c, k, bx, by)
    do i = 1, nclu
       c = ord(i); k = kf(c); rf(i) = 0
       if (k > 0) then
          bx = int(ctx(c), int64) - Z%pdx(k); by = int(cty(c), int64) - Z%pdy(k)
          if (abs(bx) < B31 .and. abs(by) < B31) rf(i) = int(open_find(Z, int(cu(c), int64), bx, by), int32)
       end if
    end do
    !$omp end parallel do
    do i = 1, nclu
       c = ord(i); k = kf(c)
       if (k > 0) then
          bx = int(ctx(c), int64) - Z%pdx(k); by = int(cty(c), int64) - Z%pdy(k)
          if (abs(bx) < B31 .and. abs(by) < B31) then
             r = rf(i)
             if (r == 0) r = open_find(Z, int(cu(c), int64), bx, by)
             if (r == 0) then
                r = open_new(Z, int(cu(c), int64), bx, by, k)
                cycle
             else if (k > Z%okl(r)) then
                call open_add(Z, r, k)
                cycle
             end if
          end if
       end if
       nl = nl + 1; lu(nl) = cu(c); lx(nl) = ctx(c); ly(nl) = cty(c)
    end do
    deallocate(ord, bko, kf, ct, coff, ctx, cty, corder, cu, rf)
    ! leftovers: sorted by (u, ty, tx), arithmetic-progression runs
    if (nl > 0) then
       allocate(lk(nl), perm(nl), ord(nl))
       do i = 1, nl
          lk(i) = (ly(i) + 1073741824_int64) * 4294967296_int64 + (lx(i) + B31); perm(i) = int(i, int32)
       end do
       call rsort_pairs(lk, perm, nl)
       do i = 1, nl
          lk(i) = lu(perm(i)) * 4294967296_int64 + (i - 1); ord(i) = perm(i)
       end do
       call rsort_pairs(lk, ord, nl)
       ii = 1
       do while (ii <= nl)
          i = ord(ii); cntr = 1; dxr = 0; dyr = 0
          if (ii < nl) then
             jj = ord(ii + 1)
             if (lu(jj) == lu(i)) then
                dxr = lx(jj) - lx(i); dyr = ly(jj) - ly(i); cntr = 2
                do while (ii + cntr <= nl)
                   jj = ord(ii + cntr)
                   if (lu(jj) /= lu(i)) exit
                   if (lx(jj) - lx(ord(ii + cntr - 1)) /= dxr .or. ly(jj) - ly(ord(ii + cntr - 1)) /= dyr) exit
                   cntr = cntr + 1
                end do
             end if
          end if
          if (cntr > 1) then
             call batch_add(Bt, 1_int64, lu(i), lx(i), ly(i), cntr, dxr, dyr, 0_int64)
          else
             call batch_add(Bt, 0_int64, lu(i), lx(i), ly(i), 1_int64, 0_int64, 0_int64, 0_int64)
          end if
          Z%npl_run = Z%npl_run + cntr
          ii = ii + cntr
       end do
    end if
    call batch_emit(Z, Bt, status)
    nb = TrapDedupStreamMem(Z)
    Z%peak_mem = max(Z%peak_mem, nb + 160 * n)
    Z%t_place = Z%t_place + (omp_get_wtime() - t0)
  end subroutine TrapDedupStreamAppend

  !> Close every open record, seal the dictionary and move everything into S (ver 2); Z is released.
  subroutine TrapDedupStreamFinish(Z, S, status)
    type(TrapDedupStream), intent(inout) :: Z
    type(TrapDedup), intent(inout) :: S
    integer, intent(out) :: status
    type(RecBatch) :: Bt
    type(ByteStream) :: Bsz, Bp
    integer(int64) :: r, k, i
    real(real64) :: t0
    t0 = omp_get_wtime()
    status = 0
    call TrapDedupRelease(S)
    do while (Z%hn > 0)
       r = heap_pop(Z)
       call open_close(Z, r, Bt)
    end do
    call batch_emit(Z, Bt, status)
    call rec_flush(Z, status)
    call dict_seal(Z, .true., status)
    S%ver = 2
    S%n = Z%n; S%nclu = Z%nclu; S%nu = Z%nu; S%nut = Z%nut; S%nrec = Z%nrec
    S%nrec_pat = Z%nrec_pat; S%nrec_run = Z%nrec_run; S%nrec_one = Z%nrec_one; S%nmiss = Z%nmiss
    S%npl_pat = Z%npl_pat; S%npl_run = Z%npl_run
    S%nu_single = 0; S%nut_single = 0
    do k = 1, Z%nu
       call bs_put(Bsz, int(Z%ecnt(k), int64))
       if (Z%enpl(k) == 1) then
          S%nu_single = S%nu_single + 1; S%nut_single = S%nut_single + Z%ecnt(k)
       end if
    end do
    S%rawsz = Bsz%n
    call zpack(Bsz, S%zsz, 9, status)
    S%npat = merge(1_int64, 0_int64, Z%nf > 0)
    call bs_put(Bp, S%npat)
    if (Z%nf > 0) then
       call bs_put(Bp, Z%nf)
       do i = 2, Z%nf
          call bs_put(Bp, zz64(int(Z%pdy(i) - Z%pdy(i - 1), int64)))
          call bs_put(Bp, zz64(int(Z%pdx(i) - Z%pdx(i - 1), int64)))
       end do
    end if
    S%rawpat = Bp%n
    call zpack(Bp, S%zpat, 19, status)
    allocate(S%zrec(0))
    S%ndch = Z%ndch; S%nrch = Z%nrch
    if (allocated(Z%dch)) call move_alloc(Z%dch, S%dch)
    if (allocated(Z%rch)) call move_alloc(Z%rch, S%rch)
    S%t_cluster = Z%t_cluster; S%t_dict = Z%t_dict; S%t_place = Z%t_place + (omp_get_wtime() - t0)
    S%t_total = S%t_cluster + S%t_dict + S%t_place
    call TrapDedupStreamRelease(Z)
    block
      character(len=8) :: v
      integer :: ln, ist
      call get_environment_variable('MAGPARSER_DEDUP_PROF', v, ln, ist)
      if (ist == 0 .and. ln > 0) write(*, '(a,12(1x,f0.3))') 'DEDUPPROF events/sort/edges/union+csort/clsort/corder/'// &
           'cluster_total ...', dprof
    end block
  end subroutine TrapDedupStreamFinish

  subroutine TrapDedupStreamRelease(Z)
    type(TrapDedupStream), intent(inout) :: Z
    type(TrapDedupStream) :: empty
    Z = empty
  end subroutine TrapDedupStreamRelease

  !> Bytes the stored set would have now (sealed dictionary + record chunks + pending raw bytes;
  !> the unsealed dictionary tail counted at its arena size).
  integer(int64) function TrapDedupStreamBytes(Z)
    type(TrapDedupStream), intent(in) :: Z
    integer(int64) :: i
    TrapDedupStreamBytes = K_HDR + Z%Br%n
    do i = 1, Z%ndch
       TrapDedupStreamBytes = TrapDedupStreamBytes + TrapColdBytes(Z%dch(i)) + 8 * (Z%dch(i)%nch + 2)
    end do
    do i = 1, Z%nrch
       TrapDedupStreamBytes = TrapDedupStreamBytes + size(Z%rch(i)%z, kind=int64) + 16
    end do
    if (Z%nu > Z%nsu) TrapDedupStreamBytes = TrapDedupStreamBytes + (Z%arn - Z%eoff(Z%nsu + 1))
  end function TrapDedupStreamBytes

  !> Working memory of the encoder (allocated arrays).
  integer(int64) function TrapDedupStreamMem(Z)
    type(TrapDedupStream), intent(in) :: Z
    integer(int64) :: s, i
    s = 0
    if (allocated(Z%ar)) s = s + size(Z%ar, kind=int64)
    if (allocated(Z%eoff)) s = s + 8 * size(Z%eoff, kind=int64)
    if (allocated(Z%ecnt)) s = s + 4 * size(Z%ecnt, kind=int64)
    if (allocated(Z%enpl)) s = s + 4 * size(Z%enpl, kind=int64)
    if (allocated(Z%ehash)) s = s + 8 * size(Z%ehash, kind=int64)
    if (allocated(Z%tab)) s = s + 8 * size(Z%tab, kind=int64)
    if (allocated(Z%ou)) s = s + 4 * 9 * size(Z%ou, kind=int64)
    if (allocated(Z%ofree)) s = s + 4 * size(Z%ofree, kind=int64)
    if (allocated(Z%otab)) s = s + 4 * size(Z%otab, kind=int64)
    if (allocated(Z%hk)) s = s + 12 * size(Z%hk, kind=int64)
    if (allocated(Z%mk)) s = s + 8 * size(Z%mk, kind=int64)
    if (allocated(Z%Br%b)) s = s + size(Z%Br%b, kind=int64)
    do i = 1, Z%ndch
       s = s + TrapColdBytes(Z%dch(i))
    end do
    do i = 1, Z%nrch
       s = s + size(Z%rch(i)%z, kind=int64)
    end do
    TrapDedupStreamMem = s
  end function TrapDedupStreamMem

end module TrapDedupModule
