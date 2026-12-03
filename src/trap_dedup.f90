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

  !> The stored set (all of it is counted by TrapDedupBytes).
  type, public :: TrapDedup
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
     ! statistics (not needed to decode)
     integer(int64) :: nrec_pat = 0, nrec_run = 0, nrec_one = 0, nmiss = 0, npl_pat = 0, npl_run = 0
     integer(int64) :: nu_single = 0, nut_single = 0   !< dictionary entries placed once
     real(real64) :: t_cluster = 0, t_dict = 0, t_place = 0, t_total = 0
  end type TrapDedup

  !> Decoded control data of a store (dictionary trapezoids + records), for band queries.
  type, public :: TrapDedupView
     integer(int64) :: nu = 0, nrec = 0, npat = 0, n = 0
     type(Trapezoid), allocatable :: u(:)
     integer(int64), allocatable :: uoff(:)         !< nu+1, 0-based trap offsets
     integer(int32), allocatable :: uh(:)           !< normalised cluster height (max y2)
     integer(int64), allocatable :: poff(:)         !< npat+1
     integer(int32), allocatable :: pdx(:), pdy(:)
     integer(int32), allocatable :: ru(:), rp(:), rbx(:), rby(:), rcnt(:), rpx(:), rpy(:)
     integer(int64), allocatable :: rmoff(:)        !< nrec+1
     integer(int32), allocatable :: rmiss(:)
  end type TrapDedupView

  type :: ByteStream
     integer(int64) :: n = 0
     integer(int8), allocatable :: b(:)
  end type ByteStream

  public :: TrapDedupEncode, TrapDedupDecode, TrapDedupOpen, TrapDedupDecodeBand, TrapDedupBytes
  public :: TrapDedupRelease, TrapDedupViewRelease, TrapDedupStatsLine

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
  end function TrapDedupBytes

  subroutine TrapDedupRelease(S)
    type(TrapDedup), intent(inout) :: S
    call TrapColdRelease(S%dict)
    if (allocated(S%zsz)) deallocate(S%zsz)
    if (allocated(S%zpat)) deallocate(S%zpat)
    if (allocated(S%zrec)) deallocate(S%zrec)
    S = TrapDedup()
  end subroutine TrapDedupRelease

  subroutine TrapDedupViewRelease(V)
    type(TrapDedupView), intent(inout) :: V
    V = TrapDedupView()
  end subroutine TrapDedupViewRelease

  function TrapDedupStatsLine(S) result(s_)
    type(TrapDedup), intent(in) :: S
    character(len=600) :: s_
    integer(int64) :: zs, zp, zr
    zs = 0; zp = 0; zr = 0
    if (allocated(S%zsz)) zs = size(S%zsz, kind=int64)
    if (allocated(S%zpat)) zp = size(S%zpat, kind=int64)
    if (allocated(S%zrec)) zr = size(S%zrec, kind=int64)
    write(s_, '(a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a,i0)') &
         'n=', S%n, ' clusters=', S%nclu, ' uniq=', S%nu, ' uniq_traps=', S%nut, &
         ' uniq_once=', S%nu_single, ' uniq_once_traps=', S%nut_single, ' patterns=', S%npat, &
         ' records=', S%nrec, ' pat_rec=', S%nrec_pat, ' run_rec=', S%nrec_run, ' one_rec=', S%nrec_one, &
         ' missing=', S%nmiss, ' B_dict=', TrapColdBytes(S%dict), ' B_sizes=', zs, ' B_pat=', zp, &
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
    integer(int8), intent(in), target :: z(:)
    integer(int64), intent(in) :: n
    integer(int8), allocatable, target, intent(out) :: b(:)
    integer, intent(inout) :: status
    integer(c_size_t) :: r
    allocate(b(max(1_int64, n)))
    if (n == 0) return
    r = ZSTD_decompress(c_loc(b), int(n, c_size_t), c_loc(z), int(size(z), c_size_t))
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
    integer(int64), allocatable :: key(:), coff(:), cnt(:), ckey(:), chash(:), tab(:), ucnt(:), uoff(:), plk(:)
    integer(int64), allocatable :: plx(:), ply(:)
    integer(int32), allocatable :: ev(:), par(:), hi(:), cid(:), corder(:), perm(:), cu(:), ctx(:), cty(:)
    integer(int32), allocatable :: pl(:), crep(:)
    type(Trapezoid), allocatable :: ct(:), ut(:)
    integer(int64) :: i, j, e, m, nev, y, lo, cur, curhi, rep, nclu, c, h, slot, mask, nu, a, z, tsz, k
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
    nev = 2 * n
    allocate(key(nev), ev(nev), hi(nev), par(n))
    !$omp parallel do private(y, lo)
    do i = 1, n
       par(i) = int(i, int32)
       y = t(i)%y1
       lo = side_x_floor(t(i)%l, int(t(i)%y1, int64), y)
       hi(2*i - 1) = int(side_x_ceil(t(i)%r, int(t(i)%y1, int64), y), int32)
       key(2*i - 1) = (y + B30) * B32 + (lo + B31); ev(2*i - 1) = int(2*i - 1, int32)
       y = t(i)%y2
       lo = side_x_floor(t(i)%l, int(t(i)%y1, int64), y)
       hi(2*i) = int(side_x_ceil(t(i)%r, int(t(i)%y1, int64), y), int32)
       key(2*i) = (y + B30) * B32 + (lo + B31); ev(2*i) = int(2*i, int32)
    end do
    !$omp end parallel do
    call CompactSortPairs(key, ev, nev)
    cur = -1; curhi = 0; rep = 0
    do e = 1, nev
       j = ev(e); i = (j + 1) / 2
       y = key(e) / B32
       lo = modulo(key(e), B32) - B31
       if (y /= cur .or. lo > curhi) then
          cur = y; curhi = hi(j); rep = i
       else
          a = find_root(par, rep); z = find_root(par, i)
          if (a /= z) par(max(a, z)) = int(min(a, z), int32)
          curhi = max(curhi, int(hi(j), int64))
       end if
    end do
    deallocate(key, ev, hi)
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
    S%nclu = nclu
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
    ! canonical order inside each cluster; anchor; normalise; hash
    allocate(ckey(nclu), chash(nclu), ctx(nclu), cty(nclu))
    !$omp parallel do schedule(dynamic, 256) private(a, z, m, h, j, k)
    do c = 1, nclu
       a = coff(c) + 1; z = coff(c + 1); m = z - a + 1
       if (m > 1) call sort_slice(ct(a:z), m)
       cty(c) = ct(a)%y1; ctx(c) = ct(a)%l%ax
       if (.not. norm_ok(ct(a:z), ctx(c), cty(c))) then
          ctx(c) = 0; cty(c) = 0                   ! normalising would overflow int32: keep as is
       end if
       h = mix64(m)
       do j = a, z
          h = mix64(ieor(h, int(ct(j)%y1 - cty(c), int64) + ishft(int(ct(j)%y2 - cty(c), int64), 32)))
          h = mix64(ieor(h, int(ct(j)%l%ax - ctx(c), int64) + ishft(int(ct(j)%r%ax - ctx(c), int64), 32)))
          h = mix64(ieor(h, int(ct(j)%l%k, int64) + ishft(int(ct(j)%r%k, int64), 32)))
          h = mix64(ieor(h, int(ct(j)%l%dx, int64) + ishft(int(ct(j)%r%dx, int64), 32)))
          h = mix64(ieor(h, int(ct(j)%l%dy, int64) + ishft(int(ct(j)%r%dy, int64), 32)))
       end do
       ! an anchored-cluster hash keyed by the (x, y) of its anchor for ordering below
       chash(c) = h
       ckey(c) = (int(cty(c), int64) + B30) * B32 + (int(ctx(c), int64) + B31)
    end do
    !$omp end parallel do
    ! clusters in canonical order of their first trapezoid (y1, l%ax): deterministic numbering
    allocate(corder(nclu))
    corder = [(int(c, int32), c = 1, nclu)]
    call CompactSortPairs(ckey, corder, nclu)
    deallocate(ckey)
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
    logical function norm_ok(cs, tx, ty)
      type(Trapezoid), intent(in) :: cs(:)
      integer(int32), intent(in) :: tx, ty
      integer(int64) :: q
      norm_ok = .true.
      do q = 1, size(cs, kind=int64)
         if (abs(int(cs(q)%l%ax, int64) - tx) > B31 - 1 .or. abs(int(cs(q)%r%ax, int64) - tx) > B31 - 1 .or. &
             abs(int(cs(q)%y2, int64) - ty) > B31 - 1) then
            norm_ok = .false.; return
         end if
      end do
    end function norm_ok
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
    integer :: nth, cm(K_NCOL)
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
    !$omp parallel num_threads(nth)
    block
      integer :: it
      integer(int64) :: ub, ue, uu, pbx, pby
      it = omp_get_thread_num() + 1
      ub = (nu * (it - 1)) / nth + 1; ue = (nu * it) / nth
      pbx = 0; pby = 0
      do uu = ub, ue
         call cover_entry(uu, Bu(:, it), cm, pbx, pby, nr(it), npr(it), nrr(it), nro(it), nms(it), nplp(it), nplr(it))
      end do
    end block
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
    integer(int64) :: pos, k, j, m, nth, it, nrt, blen, cap, q, x, y, tag, u, bx, by, nmiss, kk
    integer(int64), allocatable :: tnr(:), tlen(:), cp(:, :)
    integer :: st, ic, cm(K_NCOL)
    status = 0
    if (S%scheme /= K_SCHEME_PLAIN) call gb_require_plain(S%scheme, 'TrapDedupOpen')
    cm = S%cm
    call TrapDedupViewRelease(V)
    V%nu = S%nu; V%n = S%n
    if (S%n == 0) return
    call TrapColdDecode(S%dict, V%u, st)
    if (st /= 0) status = 1
    call zunpack(S%zsz, S%rawsz, b, status)
    allocate(V%uoff(S%nu + 1), V%uh(S%nu))
    pos = 0; V%uoff(1) = 0
    do k = 1, S%nu
       V%uoff(k + 1) = V%uoff(k) + bs_get(b, pos)
    end do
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
    ! records
    call zunpack(S%zrec, S%rawrec, b, status)
    V%nrec = S%nrec
    cap = S%nrec
    allocate(V%ru(cap), V%rp(cap), V%rbx(cap), V%rby(cap), V%rcnt(cap), V%rpx(cap), V%rpy(cap), &
             V%rmoff(cap + 1))
    allocate(V%rmiss(max(1_int64, S%nmiss)))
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
          V%rmoff(k + 1) = q
       end do
    end do
    blen = cp(K_NCOL, nth)                         ! the last column ends the stream
    if (k /= S%nrec .or. u /= S%nu .or. blen /= S%rawrec) status = 1
  end subroutine TrapDedupOpen

  !> Member offset (mx, my) of occurrence j (1-based) of record k, or present = .false.
  subroutine rec_member(V, k, j, mx, my, mi)
    type(TrapDedupView), intent(in) :: V
    integer(int64), intent(in) :: k, j
    integer(int64), intent(out) :: mx, my, mi
    integer(int64) :: p
    p = V%rp(k)
    if (p == 0) then
       mx = (j - 1) * V%rpx(k); my = (j - 1) * V%rpy(k); mi = j
    else
       mi = j
       mx = V%pdx(V%poff(p) + mi); my = V%pdy(V%poff(p) + mi)
    end if
  end subroutine rec_member

  !> Number of pattern members of record k (all occurrences incl. missing; runs: rcnt).
  pure integer(int64) function rec_slots(V, k)
    type(TrapDedupView), intent(in) :: V
    integer(int64), intent(in) :: k
    if (V%rp(k) == 0) then
       rec_slots = V%rcnt(k)
    else
       rec_slots = V%poff(V%rp(k) + 1) - V%poff(V%rp(k))
    end if
  end function rec_slots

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

  !> Trapezoids of the stored set meeting rows ylo < y < yhi (positive-height overlap), whole
  !> (clip = .false.) or clipped to ylo..yhi (clip = .true., exact re-anchoring).
  subroutine TrapDedupDecodeBand(V, ylo, yhi, clip, t, n)
    type(TrapDedupView), intent(in) :: V
    integer(int64), intent(in) :: ylo, yhi
    logical, intent(in) :: clip
    type(Trapezoid), allocatable, intent(inout) :: t(:)
    integer(int64), intent(out) :: n
    integer(int64), allocatable :: rn(:), ro(:)
    integer(int64) :: k, j, ns, mx, my, mi, u, ty, q, pos, mp
    integer :: st
    type(Trapezoid) :: c
    allocate(rn(max(1_int64, V%nrec)), ro(max(1_int64, V%nrec) + 1))
    ! pass 1: count
    !$omp parallel do schedule(dynamic, 1024) private(j, ns, mx, my, mi, u, ty, q, mp)
    do k = 1, V%nrec
       rn(k) = 0
       u = V%ru(k)
       ns = rec_slots(V, k)
       mp = V%rmoff(k) + 1
       do j = 1, ns
          if (V%rp(k) /= 0 .and. mp <= V%rmoff(k + 1)) then
             if (V%rmiss(mp) == j) then
                mp = mp + 1; cycle
             end if
          end if
          call rec_member(V, k, j, mx, my, mi)
          ty = V%rby(k) + my
          if (ty >= yhi .or. ty + V%uh(u) <= ylo) cycle
          do q = V%uoff(u) + 1, V%uoff(u + 1)
             if (V%u(q)%y1 + ty < yhi .and. V%u(q)%y2 + ty > ylo) rn(k) = rn(k) + 1
          end do
       end do
    end do
    !$omp end parallel do
    ro(1) = 0
    do k = 1, V%nrec
       ro(k + 1) = ro(k) + rn(k)
    end do
    n = ro(V%nrec + 1)
    if (allocated(t)) deallocate(t)
    allocate(t(max(1_int64, n)))
    !$omp parallel do schedule(dynamic, 1024) private(j, ns, mx, my, mi, u, ty, q, pos, c, st, mp)
    do k = 1, V%nrec
       u = V%ru(k)
       pos = ro(k)
       ns = rec_slots(V, k)
       mp = V%rmoff(k) + 1
       do j = 1, ns
          if (V%rp(k) /= 0 .and. mp <= V%rmoff(k + 1)) then
             if (V%rmiss(mp) == j) then
                mp = mp + 1; cycle
             end if
          end if
          call rec_member(V, k, j, mx, my, mi)
          ty = V%rby(k) + my
          if (ty >= yhi .or. ty + V%uh(u) <= ylo) cycle
          do q = V%uoff(u) + 1, V%uoff(u + 1)
             if (V%u(q)%y1 + ty < yhi .and. V%u(q)%y2 + ty > ylo) then
                pos = pos + 1
                t(pos) = tshift(V%u(q), int(V%rbx(k) + mx, int32), int(ty, int32))
                if (clip) then
                   call trap_clip_y(t(pos), ylo, yhi, c, st)
                   t(pos) = c
                end if
             end if
          end do
       end do
    end do
    !$omp end parallel do
  end subroutine TrapDedupDecodeBand

end module TrapDedupModule
