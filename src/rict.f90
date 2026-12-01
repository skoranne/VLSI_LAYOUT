! File   : rict.f90
! Author : Sandeep Koranne (C) 2026. All rights reserved.
! Purpose: Mulmuley / Seidel randomized incremental construction of the trapezoidal map (RICT)
!          with its history DAG, as an alternative kernel for the any-angle Booleans.
!
! S mode (this module): the map is built over the snap-rounded fragments F of TrapSnapRound.
! The fragments of F are non-crossing, meet only at common endpoints and lie on the integer grid
! (Hershberger snap rounding, see docs/anyangle/ch03c), so every predicate is an exact integer
! orientation test. The map uses horizontal walls (y-slabs) with ties in y broken
! lexicographically by x, i.e. a symbolic shear (x, y) -> (x, y + eps x); orientation is
! preserved by the shear, so all tests are consistent.
!
! After the build, windings are propagated across fragments (W right = W left + w(s), the
! TrapBuildEdges convention) from the unbounded trapezoids (W = 0). The trapezoids selected by
! TrapInside(op, W) are written as raw trapezoids (integer rows, bounding fragment ids) and
! canonicalised by the sweep's own stitch (TrapCanonicalize), so the result is bit-identical to
! TrapSweepUnion / TrapSweepMulti on the same F: a strong differential check of both kernels.
!
! Data layout (SoA, int32 indices; all growable):
!   trapezoids  bot/top point ids (int32: every corner is a fragment endpoint or +-INF),
!               left/right fragment (0 = unbounded), DAG leaf, live flag, visit stamp (25 B);
!   DAG nodes   kind (X point / Y segment / leaf), ref = point id (X), fragment (Y) or
!               trapezoid (leaf), lo / hi children (X: below / above, Y: left / right), visit
!               stamp (17 B). RictDropDag frees the DAG and packs the live trapezoids once the
!               map is built (the windings and the output need only the map).
! Band parallelism (RictBooleanPolygons, MAGPARSER_RICT_BANDS, default 8 per thread; 1 = one map):
! the y-range is cut at integer rows into bands of equal event counts; each band builds its own
! map over the fragments meeting its open slab, propagates windings and emits raw rows clipped to
! the slab, concurrently (OpenMP); the rows of all bands are canonicalised once. The result does
! not depend on the band count. 24.5M segments (SDT16S R015 li1/met1): 476 s / >40 GB serial ->
! 43 s / 16 GB peak with 160 bands on 20 cores. The incremental insertion itself (pointer chasing
! through a growing DAG, data-dependent splits) does not map to OpenMP target offload; the GPU
! is better used by running TRAP and RICT concurrently or for batch point location (planned).
!
! Insertion locates all trapezoids met by the segment by a stack walk of the DAG (no neighbour
! pointers are needed): an X node is passed on to one or both sides depending on the segment's
! endpoints, a Y node to the side the segment lies on.
module RictModule
  use, intrinsic :: iso_fortran_env, only: int8, int32, int64, real64
  use omp_lib
  use ExactPredicatesModule, only: orient2d, seg_intersect_kind, K_SEG_PROPER, K_SEG_OVERLAP, K_SEG_TOUCH, &
       on_closed_segment
  use TrapezoidModule, only: Trapezoid
  use TrapMergeModule
  implicit none
  private

  integer(int8), parameter :: NK_X = 1_int8, NK_Y = 2_int8, NK_LEAF = 3_int8
  integer(int64), parameter :: INF = 4611686018427387904_int64      ! 2**62 sentinel coordinate

  !> Trapezoidal map + history DAG over the non-horizontal fragments of a FragSet.
  type, public :: RictMap
     integer(int32) :: nt = 0, nn = 0, ns = 0
     ! segments (copied from F, upward: (x1, y1) < (x2, y2) lexicographically in (y, x))
     integer(int64), allocatable :: sx1(:), sy1(:), sx2(:), sy2(:), sw(:)
     integer(int64), allocatable :: sgid(:)               !< fragment index in F
     ! trapezoids: bot / top as point ids (0 = (-INF,-INF), -1 = (+INF,+INF), 2s-1 / 2s = lower /
     ! upper endpoint of segment s): every trapezoid corner point is a segment endpoint
     integer(int32), allocatable :: tb(:), tt(:)
     integer(int32), allocatable :: tl(:), tr(:), tnode(:), tstamp(:)
     logical, allocatable :: talive(:)
     ! DAG
     integer(int8), allocatable :: nk(:)
     integer(int32), allocatable :: nref(:), nlo(:), nhi(:)   ! nref: X point id / Y segment / leaf trap
     integer(int32), allocatable :: nstamp(:)    ! last insertion that visited the node
     ! insertion workspace (per map, so bands can be built concurrently)
     integer(int32), allocatable :: wstk(:), whit(:), wlid(:), wrid(:)
     ! statistics
     integer(int64) :: visits = 0, maxdepth = 0, anomalies = 0
     integer(int64) :: atype(8) = 0
  end type RictMap

  !> raw output rows of one op (integer rows bounded by fragments of F)
  type :: RictRaw
     integer(int64) :: n = 0
     integer(int64), allocatable :: ry1(:), ry2(:), rl(:), rr(:)
  end type RictRaw

  type, public :: RictStats
     integer(int64) :: segments = 0, traps_live = 0, traps_created = 0, nodes = 0, visits = 0
     integer(int64) :: anomalies = 0, bytes = 0, bands = 1
     real(real64) :: t_build = 0, t_wind = 0, t_out = 0
  end type RictStats

  public :: RictBuild, RictFree, RictDropDag, RictSelectMulti, RictBooleanPolygons, RictStatsLine, RictValidate

contains

  ! ======================================================================= helpers

  !> coordinates of a point id (see RictMap)
  pure integer(int64) function pxi(M, id)
    type(RictMap), intent(in) :: M
    integer(int32), intent(in) :: id
    if (id > 0) then
       if (iand(id, 1_int32) == 1) then
          pxi = M%sx1((id + 1) / 2)
       else
          pxi = M%sx2(id / 2)
       end if
    else if (id == 0) then
       pxi = -INF
    else
       pxi = INF
    end if
  end function pxi
  pure integer(int64) function pyi(M, id)
    type(RictMap), intent(in) :: M
    integer(int32), intent(in) :: id
    if (id > 0) then
       if (iand(id, 1_int32) == 1) then
          pyi = M%sy1((id + 1) / 2)
       else
          pyi = M%sy2(id / 2)
       end if
    else if (id == 0) then
       pyi = -INF
    else
       pyi = INF
    end if
  end function pyi

  pure logical function plt(ax, ay, bx, by)
    integer(int64), intent(in) :: ax, ay, bx, by
    plt = ay < by .or. (ay == by .and. ax < bx)
  end function plt

  pure logical function peq(ax, ay, bx, by)
    integer(int64), intent(in) :: ax, ay, bx, by
    peq = ax == bx .and. ay == by
  end function peq

  subroutine grow_i64(a, n)
    integer(int64), allocatable, intent(inout) :: a(:)
    integer(int64), intent(in) :: n
    integer(int64), allocatable :: t(:)
    if (size(a, kind=int64) >= n) return
    allocate(t(max(n, 2*size(a, kind=int64))))
    t(1:size(a)) = a
    call move_alloc(t, a)
  end subroutine grow_i64

  subroutine grow_i32(a, n)
    integer(int32), allocatable, intent(inout) :: a(:)
    integer(int64), intent(in) :: n
    integer(int32), allocatable :: t(:)
    if (size(a, kind=int64) >= n) return
    allocate(t(max(n, 2*size(a, kind=int64))))
    t(1:size(a)) = a
    call move_alloc(t, a)
  end subroutine grow_i32

  subroutine grow_i8(a, n)
    integer(int8), allocatable, intent(inout) :: a(:)
    integer(int64), intent(in) :: n
    integer(int8), allocatable :: t(:)
    if (size(a, kind=int64) >= n) return
    allocate(t(max(n, 2*size(a, kind=int64))))
    t(1:size(a)) = a
    call move_alloc(t, a)
  end subroutine grow_i8

  subroutine grow_l(a, n)
    logical, allocatable, intent(inout) :: a(:)
    integer(int64), intent(in) :: n
    logical, allocatable :: t(:)
    if (size(a, kind=int64) >= n) return
    allocate(t(max(n, 2*size(a, kind=int64))))
    t(1:size(a)) = a
    call move_alloc(t, a)
  end subroutine grow_l

  integer(int32) function new_trap(M, b, tp, l, r) result(t)
    type(RictMap), intent(inout) :: M
    integer(int32), intent(in) :: b, tp, l, r
    integer(int64) :: n
    integer(int32) :: cb, ct, cl, cr
    ! the arguments may be elements of M's own arrays (e.g. M%tl(d0)): copy them before the
    ! arrays are reallocated
    cb = b; ct = tp; cl = l; cr = r
    n = int(M%nt, int64) + 1
    if (n > size(M%tb, kind=int64)) then
       call grow_i32(M%tb, n); call grow_i32(M%tt, n)
       call grow_i32(M%tl, n); call grow_i32(M%tr, n); call grow_i32(M%tnode, n); call grow_i32(M%tstamp, n)
       call grow_l(M%talive, n)
    end if
    M%nt = M%nt + 1; t = M%nt
    M%tb(t) = cb; M%tt(t) = ct
    M%tl(t) = cl; M%tr(t) = cr; M%tnode(t) = 0; M%tstamp(t) = 0; M%talive(t) = .true.
  end function new_trap

  integer(int32) function new_node(M) result(k)
    type(RictMap), intent(inout) :: M
    integer(int64) :: n
    n = int(M%nn, int64) + 1
    if (n > size(M%nk, kind=int64)) then
       call grow_i8(M%nk, n)
       call grow_i32(M%nref, n); call grow_i32(M%nlo, n); call grow_i32(M%nhi, n); call grow_i32(M%nstamp, n)
    end if
    M%nn = M%nn + 1; k = M%nn
    M%nk(k) = NK_LEAF; M%nref(k) = 0; M%nlo(k) = 0; M%nhi(k) = 0
    M%nstamp(k) = 0
  end function new_node

  !> Leaf node for trapezoid t (created once per trapezoid).
  integer(int32) function leaf_of(M, t) result(k)
    type(RictMap), intent(inout) :: M
    integer(int32), intent(in) :: t
    if (M%tnode(t) == 0) then
       k = new_node(M)
       M%nk(k) = NK_LEAF; M%nref(k) = t
       M%tnode(t) = k
    end if
    k = M%tnode(t)
  end function leaf_of

  !> Side of the inserted segment s relative to the stored segment t, inside a region of the
  !> DAG where their (sheared) y-ranges overlap: -1 left of t, +1 right of t.
  integer function seg_side(M, s, t) result(sd)
    type(RictMap), intent(in) :: M
    integer(int32), intent(in) :: s, t
    integer(int64) :: px, py, qx, qy, ax, ay, bx, by
    integer(int32) :: o
    px = M%sx1(s); py = M%sy1(s); qx = M%sx2(s); qy = M%sy2(s)
    ax = M%sx1(t); ay = M%sy1(t); bx = M%sx2(t); by = M%sy2(t)
    if (plt(px, py, ax, ay) .and. plt(ax, ay, qx, qy)) then
       o = orient2d(px, py, qx, qy, ax, ay)            ! t's lower end against s
       if (o /= 0) then
          sd = merge(1, -1, o > 0); return              ! t's end left of s -> s right of t
       end if
    end if
    if (plt(px, py, bx, by) .and. plt(bx, by, qx, qy)) then
       o = orient2d(px, py, qx, qy, bx, by)
       if (o /= 0) then
          sd = merge(1, -1, o > 0); return
       end if
    end if
    if (.not. (peq(px, py, ax, ay) .or. peq(px, py, bx, by))) then
       o = orient2d(ax, ay, bx, by, px, py)
       if (o /= 0) then
          sd = merge(-1, 1, o > 0); return              ! s's end left of t -> s left of t
       end if
    end if
    o = orient2d(ax, ay, bx, by, qx, qy)
    sd = merge(-1, 1, o > 0)
    if (o == 0) sd = 0                                  ! collinear overlap: not in S-mode input
  end function seg_side

  ! ======================================================================= build

  !> Build the trapezoidal map of the non-horizontal fragments of F, inserted in a seeded
  !> random order (the map does not depend on the order; the DAG does).
  subroutine RictBuild(F, M, rs, seed, ids)
    type(FragSet), intent(in) :: F
    type(RictMap), intent(inout) :: M
    type(RictStats), intent(inout) :: rs
    integer(int64), intent(in), optional :: seed
    integer(int64), intent(in), optional :: ids(:)     !< build over these fragments only (bands)
    integer(int64) :: i, j, n, rng, cap, k2, nsrc
    integer(int32), allocatable :: perm(:)
    integer(int32) :: t, k
    real(real64) :: t0
    t0 = omp_get_wtime()
    call RictFree(M)
    n = 0
    if (present(ids)) then
       do j = 1, size(ids, kind=int64)
          i = ids(j)
          if (F%y1(i) /= F%y2(i)) n = n + 1
       end do
    else
       do i = 1, F%n
          if (F%y1(i) /= F%y2(i)) n = n + 1
       end do
    end if
    allocate(M%sx1(max(n, 1_int64)), M%sy1(max(n, 1_int64)), M%sx2(max(n, 1_int64)), M%sy2(max(n, 1_int64)), &
             M%sw(max(n, 1_int64)), M%sgid(max(n, 1_int64)))
    j = 0
    nsrc = F%n
    if (present(ids)) nsrc = size(ids, kind=int64)
    do k2 = 1, nsrc
       if (present(ids)) then
          i = ids(k2)
       else
          i = k2
       end if
       if (F%y1(i) == F%y2(i)) cycle
       j = j + 1
       M%sx1(j) = F%x1(i); M%sy1(j) = F%y1(i); M%sx2(j) = F%x2(i); M%sy2(j) = F%y2(i)
       M%sw(j) = F%w(i); M%sgid(j) = i
    end do
    M%ns = int(n, int32)
    block
      character(len=8) :: ev
      integer :: evl, evs
      integer(int64) :: a, b, ncr, nov, ntj
      integer(int32) :: kk
      call get_environment_variable('MAGPARSER_RICT_CHECK', ev, evl, evs)
      if (evs == 0 .and. evl > 0 .and. ev(1:1) /= '0') then
         ncr = 0; nov = 0; ntj = 0
         do a = 1, n
            do b = a + 1, n
               kk = seg_intersect_kind(M%sx1(a), M%sy1(a), M%sx2(a), M%sy2(a), M%sx1(b), M%sy1(b), M%sx2(b), M%sy2(b))
               if (kk == K_SEG_PROPER) ncr = ncr + 1
               if (kk == K_SEG_OVERLAP) nov = nov + 1
               if (kk == K_SEG_TOUCH) then
                  if (.not. (peq(M%sx1(a), M%sy1(a), M%sx1(b), M%sy1(b)) .or. peq(M%sx1(a), M%sy1(a), M%sx2(b), M%sy2(b)) .or. &
                             peq(M%sx2(a), M%sy2(a), M%sx1(b), M%sy1(b)) .or. peq(M%sx2(a), M%sy2(a), M%sx2(b), M%sy2(b)))) then
                     ntj = ntj + 1
                     if (ntj <= 5) write(*, '(a,8(1x,i0),2(1x,i0))') 'RICT tjunction', M%sx1(a), M%sy1(a), M%sx2(a), M%sy2(a), &
                          M%sx1(b), M%sy1(b), M%sx2(b), M%sy2(b), M%sgid(a), M%sgid(b)
                  end if
               end if
            end do
         end do
         write(*, '(a,3(1x,i0))') 'RICT check: proper crossings, overlaps, T-junctions:', ncr, nov, ntj
      end if
    end block
    cap = 4*n + 16
    allocate(M%tb(cap), M%tt(cap), M%tl(cap), M%tr(cap), M%tnode(cap), M%tstamp(cap), M%talive(cap))
    allocate(M%nk(3*cap), M%nref(3*cap), M%nlo(3*cap), M%nhi(3*cap), M%nstamp(3*cap))
    t = new_trap(M, 0_int32, -1_int32, 0_int32, 0_int32)
    k = leaf_of(M, t)                                       ! root = node 1
    allocate(perm(max(n, 1_int64)))
    do i = 1, n
       perm(i) = int(i, int32)
    end do
    rng = 88172645463325252_int64
    if (present(seed)) rng = ieor(rng, seed)
    do i = n, 2, -1                                         ! Fisher-Yates, xorshift64
       rng = ieor(rng, ishft(rng, 13)); rng = ieor(rng, ishft(rng, -7)); rng = ieor(rng, ishft(rng, 17))
       j = 1 + modulo(rng, i)
       k = perm(i); perm(i) = perm(j); perm(j) = k
    end do
    do i = 1, n
       call insert_segment(M, perm(i), int(i, int32))
    end do
    rs%segments = n
    rs%traps_created = M%nt
    rs%nodes = M%nn
    rs%traps_live = count(M%talive(1:M%nt))
    rs%visits = M%visits
    rs%anomalies = rs%anomalies + M%anomalies
    if (M%anomalies /= 0) write(*, '(a,8(1x,i0))') 'RICT build anomaly types:', M%atype
    rs%bytes = int(M%nt, int64)*(6*4 + 1) + int(M%nn, int64)*(1 + 4*4) + n*6*8
    rs%t_build = rs%t_build + (omp_get_wtime() - t0)
  end subroutine RictBuild

  !> Free the history DAG and pack the live trapezoids (dead ones are ~2/3 of those created).
  !> The map alone is enough for windings, selection and output; point location / refinement
  !> needs the DAG, so call this only when the map is final.
  subroutine RictDropDag(M)
    type(RictMap), intent(inout) :: M
    integer(int32) :: t, k
    if (allocated(M%nk)) deallocate(M%nk, M%nref, M%nlo, M%nhi, M%nstamp)
    if (allocated(M%tnode)) deallocate(M%tnode)
    if (allocated(M%tstamp)) deallocate(M%tstamp)
    k = 0
    do t = 1, M%nt
       if (.not. M%talive(t)) cycle
       k = k + 1
       M%tb(k) = M%tb(t); M%tt(k) = M%tt(t); M%tl(k) = M%tl(t); M%tr(k) = M%tr(t)
    end do
    M%nt = k
    call shrink32(M%tb); call shrink32(M%tt); call shrink32(M%tl); call shrink32(M%tr)
    deallocate(M%talive); allocate(M%talive(max(k, 1_int32))); M%talive = .true.
  contains
    subroutine shrink32(a)
      integer(int32), allocatable, intent(inout) :: a(:)
      integer(int32), allocatable :: b(:)
      allocate(b(max(k, 1_int32))); b(1:k) = a(1:k)
      deallocate(a); call move_alloc(b, a)
    end subroutine shrink32
  end subroutine RictDropDag

  subroutine RictFree(M)
    type(RictMap), intent(inout) :: M
    M = RictMap()
  end subroutine RictFree

  subroutine insert_segment(M, s, stamp)
    type(RictMap), intent(inout) :: M
    integer(int32), intent(in) :: s, stamp
    integer(int32) :: sp, nh, nd, t, i, j, cl, cr, a, b, ys, xq, d0, tmp, la, lb
    integer(int64) :: px, py, qx, qy, wx, wy
    integer(int32) :: o, pid, qid, wid
    if (.not. allocated(M%wstk)) allocate(M%wstk(1024), M%whit(1024), M%wlid(1024), M%wrid(1024))
    px = M%sx1(s); py = M%sy1(s); qx = M%sx2(s); qy = M%sy2(s)
    pid = 2*s - 1; qid = 2*s
    ! ---- 1. all trapezoids met by s: stack walk of the DAG
    sp = 1; M%wstk(1) = 1; nh = 0
    do while (sp > 0)
       nd = M%wstk(sp); sp = sp - 1
       ! the history is a DAG: a node reachable along several paths is expanded once per
       ! insertion (without this the walk revisits shared subtrees, ~sqrt(n) visits/segment)
       if (M%nstamp(nd) == stamp) cycle
       M%nstamp(nd) = stamp
       M%visits = M%visits + 1
       select case (M%nk(nd))
       case (NK_LEAF)
          t = M%nref(nd)
          if (M%tstamp(t) /= stamp) then
             M%tstamp(t) = stamp
             nh = nh + 1
             if (nh > size(M%whit)) call grow32s(M%whit, int(nh, int64))
             M%whit(nh) = t
          end if
       case (NK_X)
          if (sp + 2 > size(M%wstk)) call grow32s(M%wstk, int(sp + 2, int64))
          wx = pxi(M, M%nref(nd)); wy = pyi(M, M%nref(nd))
          if (.not. plt(wx, wy, qx, qy)) then                        ! q <= r: below only
             sp = sp + 1; M%wstk(sp) = M%nlo(nd)
          else if (.not. plt(px, py, wx, wy)) then                   ! p >= r: above only
             sp = sp + 1; M%wstk(sp) = M%nhi(nd)
          else
             sp = sp + 1; M%wstk(sp) = M%nlo(nd)
             sp = sp + 1; M%wstk(sp) = M%nhi(nd)
          end if
       case (NK_Y)
          if (sp + 1 > size(M%wstk)) call grow32s(M%wstk, int(sp + 1, int64))
          sp = sp + 1
          if (seg_side(M, s, M%nref(nd)) < 0) then
             M%wstk(sp) = M%nlo(nd)
          else
             M%wstk(sp) = M%nhi(nd)
          end if
       end select
    end do
    if (nh == 0) then
       M%anomalies = M%anomalies + 1; M%atype(1) = M%atype(1) + 1; return
    end if
    ! ---- 2. order along s (by bottom point; the trapezoids met form a chain)
    do i = 2, nh                                                ! insertion sort: k is small
       tmp = M%whit(i); j = i - 1
       do while (j >= 1)
          if (.not. plt(pxi(M, M%tb(tmp)), pyi(M, M%tb(tmp)), pxi(M, M%tb(M%whit(j))), pyi(M, M%tb(M%whit(j))))) exit
          M%whit(j + 1) = M%whit(j); j = j - 1
       end do
       M%whit(j + 1) = tmp
    end do
    if (nh > size(M%wlid)) then
       call grow32s(M%wlid, int(nh, int64)); call grow32s(M%wrid, int(nh, int64))
    end if
    d0 = M%whit(1)
    if (plt(px, py, pxi(M, M%tb(d0)), pyi(M, M%tb(d0))) .or. .not. plt(qx, qy, pxi(M, M%tt(M%whit(nh))), pyi(M, M%tt(M%whit(nh)))) .and. &
        .not. peq(qx, qy, pxi(M, M%tt(M%whit(nh))), pyi(M, M%tt(M%whit(nh))))) then
       M%anomalies = M%anomalies + 1; M%atype(2) = M%atype(2) + 1
    end if
    do j = 2, nh
       if (.not. peq(pxi(M, M%tb(M%whit(j))), pyi(M, M%tb(M%whit(j))), pxi(M, M%tt(M%whit(j - 1))), pyi(M, M%tt(M%whit(j - 1))))) then
          M%anomalies = M%anomalies + 1; M%atype(7) = M%atype(7) + 1
          if (M%atype(7) <= 2) then
             write(*, '(a,i0,a,4(1x,i0),a,i0)') 'RICT chain gap: segment ', s, ' p,q', px, py, qx, qy, ' hits ', nh
             do i = 1, nh
                write(*, '(a,i0,4(1x,i0),a,2(1x,i0))') '   trap ', M%whit(i), pxi(M, M%tb(M%whit(i))), pyi(M, M%tb(M%whit(i))), &
                     pxi(M, M%tt(M%whit(i))), pyi(M, M%tt(M%whit(i))), ' l/r', M%tl(M%whit(i)), M%tr(M%whit(i))
             end do
          end if
       end if
    end do
    ! ---- 3. left / right pieces, merged across walls that s cuts off
    cl = new_trap(M, pid, qid, M%tl(d0), s)
    cr = new_trap(M, pid, qid, s, M%tr(d0))
    M%wlid(1) = cl; M%wrid(1) = cr
    do j = 2, nh
       t = M%whit(j)
       wid = M%tb(t)                                           ! wall point between j-1 and j
       wx = pxi(M, wid); wy = pyi(M, wid)
       o = orient2d(px, py, qx, qy, wx, wy)
       if (o < 0) then                                         ! wall right of s: left piece continues
          M%tt(cr) = wid
          cr = new_trap(M, wid, qid, s, M%tr(t))
       else if (o > 0) then                                    ! wall left of s
          M%tt(cl) = wid
          cl = new_trap(M, wid, qid, M%tl(t), s)
       else
          M%anomalies = M%anomalies + 1; M%atype(3) = M%atype(3) + 1
       end if
       M%wlid(j) = cl; M%wrid(j) = cr
    end do
    ! ---- 4. the bottom / top remainders and the DAG
    a = 0; b = 0
    if (.not. peq(px, py, pxi(M, M%tb(d0)), pyi(M, M%tb(d0)))) a = new_trap(M, M%tb(d0), pid, M%tl(d0), M%tr(d0))
    t = M%whit(nh)
    if (.not. peq(qx, qy, pxi(M, M%tt(t)), pyi(M, M%tt(t)))) b = new_trap(M, qid, M%tt(t), M%tl(t), M%tr(t))
    do j = 1, nh
       t = M%whit(j)
       nd = M%tnode(t)
       M%talive(t) = .false.
       ys = new_node(M)
       M%nk(ys) = NK_Y; M%nref(ys) = s
       la = leaf_of(M, M%wlid(j)); lb = leaf_of(M, M%wrid(j))     ! (may grow the node arrays)
       M%nlo(ys) = la; M%nhi(ys) = lb
       if (nh == 1 .and. b /= 0) then                         ! X(q) above the Y node
          xq = new_node(M)
          M%nk(xq) = NK_X; M%nref(xq) = qid
          lb = leaf_of(M, b)
          M%nlo(xq) = ys; M%nhi(xq) = lb
          ys = xq
       else if (j == nh .and. b /= 0) then
          xq = new_node(M)
          M%nk(xq) = NK_X; M%nref(xq) = qid
          lb = leaf_of(M, b)
          M%nlo(xq) = ys; M%nhi(xq) = lb
          ys = xq
       end if
       if (j == 1 .and. a /= 0) then                          ! X(p): below -> A, above -> rest
          la = leaf_of(M, a)
          M%nk(nd) = NK_X; M%nref(nd) = pid; M%nlo(nd) = la; M%nhi(nd) = ys
       else                                                    ! the old leaf becomes the subtree root
          M%nk(nd) = M%nk(ys)
          M%nref(nd) = M%nref(ys); M%nlo(nd) = M%nlo(ys); M%nhi(nd) = M%nhi(ys)
       end if
    end do
  contains
    subroutine grow32s(v, n)
      integer(int32), allocatable, intent(inout) :: v(:)
      integer(int64), intent(in) :: n
      integer(int32), allocatable :: w(:)
      allocate(w(max(n, 2*size(v, kind=int64))))
      w(1:size(v)) = v
      call move_alloc(w, v)
    end subroutine grow32s
  end subroutine insert_segment

  !> Structural check of the map: every live trapezoid lies within the y-span of its bounding
  !> segments, its bot/top points are weakly right of the left and weakly left of the right
  !> segment. Returns the number of violations (types in nbad(1:4)).
  integer function RictValidate(M, nbad) result(nv)
    type(RictMap), intent(in) :: M
    integer(int64), intent(out) :: nbad(4)
    integer(int32) :: t, s
    nbad = 0
    do t = 1, M%nt
       if (.not. M%talive(t)) cycle
       if (.not. plt(pxi(M, M%tb(t)), pyi(M, M%tb(t)), pxi(M, M%tt(t)), pyi(M, M%tt(t)))) nbad(1) = nbad(1) + 1
       s = M%tl(t)
       if (s /= 0) then
          if (plt(pxi(M, M%tb(t)), pyi(M, M%tb(t)), M%sx1(s), M%sy1(s)) .or. plt(M%sx2(s), M%sy2(s), pxi(M, M%tt(t)), pyi(M, M%tt(t)))) &
               nbad(2) = nbad(2) + 1
          if (orient2d(M%sx1(s), M%sy1(s), M%sx2(s), M%sy2(s), pxi(M, M%tb(t)), pyi(M, M%tb(t))) > 0 .or. &
              orient2d(M%sx1(s), M%sy1(s), M%sx2(s), M%sy2(s), pxi(M, M%tt(t)), pyi(M, M%tt(t))) > 0) nbad(3) = nbad(3) + 1
       end if
       s = M%tr(t)
       if (s /= 0) then
          if (plt(pxi(M, M%tb(t)), pyi(M, M%tb(t)), M%sx1(s), M%sy1(s)) .or. plt(M%sx2(s), M%sy2(s), pxi(M, M%tt(t)), pyi(M, M%tt(t)))) &
               nbad(2) = nbad(2) + 1
          if (orient2d(M%sx1(s), M%sy1(s), M%sx2(s), M%sy2(s), pxi(M, M%tb(t)), pyi(M, M%tb(t))) < 0 .or. &
              orient2d(M%sx1(s), M%sy1(s), M%sx2(s), M%sy2(s), pxi(M, M%tt(t)), pyi(M, M%tt(t))) < 0) nbad(4) = nbad(4) + 1
       end if
    end do
    block
      character(len=8) :: ev
      integer :: evl, evs, shown
      integer(int32) :: u, l, r
      real(real64) :: ym, xl, xr, xu
      call get_environment_variable('MAGPARSER_RICT_CHECK', ev, evl, evs)
      if (evs == 0 .and. evl > 0 .and. ev(1:1) /= '0') then
         shown = 0
         do t = 1, M%nt
            if (.not. M%talive(t)) cycle
            l = M%tl(t); r = M%tr(t)
            if (l == 0 .or. r == 0 .or. pyi(M, M%tt(t)) <= pyi(M, M%tb(t))) cycle
            ym = 0.5_real64*(real(pyi(M, M%tb(t)), real64) + real(pyi(M, M%tt(t)), real64))
            xl = xat(l, ym); xr = xat(r, ym)
            if (xl > xr) then
               nbad(1) = nbad(1) + 1; cycle
            end if
            do u = 1, M%ns
               if (u == l .or. u == r) cycle
               if (real(M%sy1(u), real64) >= ym .or. real(M%sy2(u), real64) <= ym) cycle
               xu = xat(u, ym)
               if (xu > xl + 1e-6_real64 .and. xu < xr - 1e-6_real64) then
                  nbad(1) = nbad(1) + 1
                  if (shown < 5) then
                     shown = shown + 1
                     write(*, '(a,i0,a,2(1x,i0),a,2(1x,i0),a,i0,1x,i0,a,i0,a,f0.1)') 'RICT gap trap ', t, ' bot', pxi(M, M%tb(t)), &
                          pyi(M, M%tb(t)), ' top', pxi(M, M%tt(t)), pyi(M, M%tt(t)), ' l/r ', l, r, ' inner seg ', u, ' at y=', ym
                  end if
                  exit
               end if
            end do
         end do
      end if
    end block
    nv = int(sum(nbad))
  contains
    real(real64) function xat(sg, y)
      integer(int32), intent(in) :: sg
      real(real64), intent(in) :: y
      xat = real(M%sx1(sg), real64) + (y - real(M%sy1(sg), real64)) * real(M%sx2(sg) - M%sx1(sg), real64) / &
            real(M%sy2(sg) - M%sy1(sg), real64)
    end function xat
  end function RictValidate

  ! ======================================================================= windings, output

  !> Windings and raw output restricted to the slab ylo < y < yhi (rows). The map may be built
  !> over just the fragments meeting the slab (a band): inside the slab it then has every
  !> fragment, so the windings there are exact (W right of s = W left + w(s), propagated only
  !> through y-overlaps inside the slab from the unbounded trapezoids, W = 0). For every op the
  !> selected horizontal runs (bounded by result-boundary fragments) are appended to raw(op) as
  !> integer rows clipped to the slab; TrapCanonicalize later joins them across band rows.
  subroutine RictRawMulti(M, ylo, yhi, nops, ops, raw, rs)
    type(RictMap), intent(inout) :: M
    integer(int64), intent(in) :: ylo, yhi
    integer, intent(in) :: nops
    integer(int32), intent(in) :: ops(:)
    type(RictRaw), intent(inout) :: raw(:)
    type(RictStats), intent(inout) :: rs
    integer(int64), allocatable :: W(:), WL(:)
    integer(int64), allocatable :: sy0(:), sy1v(:)
    integer(int32), allocatable :: stt(:), slb(:)
    integer(int32) :: nst, cap2, v
    integer(int64) :: ya, yb
    logical, allocatable :: bnd(:)
    logical, allocatable :: known(:)
    integer(int32), allocatable :: cnt(:), off(:), lst(:), q(:)
    integer(int32) :: t, u, s, i, nq, head, lo, hi, mid, k
    integer(int64) :: nraw
    integer :: op
    real(real64) :: t0
    t0 = omp_get_wtime()
    ! traps grouped by their left segment, each group sorted by bottom point
    allocate(cnt(0:M%ns + 1), off(0:M%ns + 1))
    cnt = 0
    do t = 1, M%nt
       if (M%talive(t)) cnt(M%tl(t)) = cnt(M%tl(t)) + 1
    end do
    off(0) = 0
    do s = 1, M%ns + 1
       off(s) = off(s - 1) + cnt(s - 1)
    end do
    allocate(lst(max(off(M%ns + 1), 1_int32)))
    cnt = 0
    do t = 1, M%nt
       if (.not. M%talive(t)) cycle
       s = M%tl(t)
       cnt(s) = cnt(s) + 1; lst(off(s) + cnt(s)) = t
    end do
    do s = 1, M%ns
       call sort_by_bot(lst(off(s) + 1:off(s) + cnt(s)))
    end do
    allocate(W(M%nt), known(M%nt), q(M%nt), WL(0:M%ns))
    known = .false.; W = 0; WL = 0
    nq = 0
    ! Only trapezoids of positive height are used: a horizontal line at a non-integer height
    ! crosses no (dropped) horizontal fragment, so W is well defined there. Zero-height
    ! trapezoids (sheared ties) are never selected.
    do i = 1, cnt(0)                                            ! unbounded on the left: W = 0
       t = lst(off(0) + i)
       if (min(pyi(M, M%tt(t)), yhi) <= max(pyi(M, M%tb(t)), ylo)) cycle
       known(t) = .true.; nq = nq + 1; q(nq) = t
    end do
    head = 0
    do while (head < nq)
       head = head + 1; t = q(head)
       s = M%tr(t)
       if (s == 0) cycle
       WL(s) = W(t)
       ! positive-height trapezoids right of s whose y-range overlaps t's (open intervals)
       lo = off(s) + 1; hi = off(s) + cnt(s)
       do while (lo < hi)                                       ! first u with top.y > t.bot.y
          mid = (lo + hi) / 2
          u = lst(mid)
          if (pyi(M, M%tt(u)) > pyi(M, M%tb(t))) then
             hi = mid
          else
             lo = mid + 1
          end if
       end do
       do k = lo, off(s) + cnt(s)
          u = lst(k)
          if (pyi(M, M%tb(u)) >= pyi(M, M%tt(t))) exit
          if (min(pyi(M, M%tt(u)), pyi(M, M%tt(t)), yhi) <= max(pyi(M, M%tb(u)), pyi(M, M%tb(t)), ylo)) cycle
          if (.not. known(u)) then
             known(u) = .true.; W(u) = W(t) + M%sw(s)
             nq = nq + 1; q(nq) = u
          else if (W(u) /= W(t) + M%sw(s)) then
             rs%anomalies = rs%anomalies + 1; M%atype(4) = M%atype(4) + 1
          end if
       end do
    end do
    do t = 1, M%nt
       if (M%talive(t) .and. min(pyi(M, M%tt(t)), yhi) > max(pyi(M, M%tb(t)), ylo) .and. .not. known(t)) then
          rs%anomalies = rs%anomalies + 1; M%atype(5) = M%atype(5) + 1
       end if
    end do
    rs%t_wind = rs%t_wind + (omp_get_wtime() - t0)
    t0 = omp_get_wtime()
    allocate(bnd(0:M%ns))
    allocate(stt(1024), sy0(1024), sy1v(1024), slb(1024))
    do k = 1, nops
       op = ops(k)
       ! a fragment bounds the result iff the selection differs on its two sides (the windings
       ! on either side of a fragment are constant along it: fragments do not cross)
       bnd(0) = .true.
       do s = 1, M%ns
          bnd(s) = TrapInside(op, WL(s)) .neqv. TrapInside(op, WL(s) + M%sw(s))
       end do
       ! raw trapezoids: horizontal runs of selected trapezoids from a bounding fragment on the
       ! left to the next bounding fragment on the right, split where the runs' spans differ
       nraw = raw(k)%n
       if (.not. allocated(raw(k)%ry1)) then
          cap2 = max(M%nt, 16)
          allocate(raw(k)%ry1(cap2), raw(k)%ry2(cap2), raw(k)%rl(cap2), raw(k)%rr(cap2))
       end if
       do t = 1, M%nt
          if (.not. M%talive(t)) cycle
          if (min(pyi(M, M%tt(t)), yhi) <= max(pyi(M, M%tb(t)), ylo)) cycle
          if (.not. TrapInside(op, W(t))) cycle
          if (.not. bnd(M%tl(t))) cycle
          if (M%tl(t) == 0) then
             rs%anomalies = rs%anomalies + 1; M%atype(6) = M%atype(6) + 1; cycle
          end if
          nst = 1; stt(1) = t; sy0(1) = max(pyi(M, M%tb(t)), ylo); sy1v(1) = min(pyi(M, M%tt(t)), yhi)
          slb(1) = M%tl(t)
          do while (nst > 0)
             v = stt(nst); ya = sy0(nst); yb = sy1v(nst); u = slb(nst); nst = nst - 1
             s = M%tr(v)
             if (s == 0) then
                rs%anomalies = rs%anomalies + 1; M%atype(6) = M%atype(6) + 1; cycle
             end if
             if (bnd(s)) then
                nraw = nraw + 1
                if (nraw > size(raw(k)%ry1)) then
                   call grow_i64(raw(k)%ry1, nraw); call grow_i64(raw(k)%ry2, nraw)
                   call grow_i64(raw(k)%rl, nraw); call grow_i64(raw(k)%rr, nraw)
                end if
                raw(k)%ry1(nraw) = ya; raw(k)%ry2(nraw) = yb
                raw(k)%rl(nraw) = M%sgid(u); raw(k)%rr(nraw) = M%sgid(s)
                cycle
             end if
             ! first trapezoid right of s with top.y > ya (binary search: long segments
             ! carry many trapezoids, a linear scan per visit is quadratic)
             lo = off(s) + 1; hi = off(s) + cnt(s) + 1
             do while (lo < hi)
                i = (lo + hi) / 2
                if (pyi(M, M%tt(lst(i))) > ya) then
                   hi = i
                else
                   lo = i + 1
                end if
             end do
             do i = lo, off(s) + cnt(s)
                mid = lst(i)
                if (pyi(M, M%tb(mid)) >= yb) exit
                if (pyi(M, M%tt(mid)) <= pyi(M, M%tb(mid)) .or. pyi(M, M%tt(mid)) <= ya) cycle
                nst = nst + 1
                if (nst > size(stt)) then
                   call grow_i32(stt, int(nst, int64)); call grow_i64(sy0, int(nst, int64))
                   call grow_i64(sy1v, int(nst, int64)); call grow_i32(slb, int(nst, int64))
                end if
                stt(nst) = mid; sy0(nst) = max(ya, pyi(M, M%tb(mid))); sy1v(nst) = min(yb, pyi(M, M%tt(mid))); slb(nst) = u
             end do
          end do
       end do
       raw(k)%n = nraw
    end do
    rs%t_out = rs%t_out + (omp_get_wtime() - t0)
    if (any(M%atype(4:6) /= 0)) write(*, '(a,8(1x,i0))') 'RICT select anomaly types:', M%atype
    deallocate(W, WL, known, q, lst, cnt, off, bnd, stt, sy0, sy1v, slb)
  contains
    subroutine sort_by_bot(v)
      integer(int32), intent(inout) :: v(:)
      integer(int32) :: ii, jj, x
      if (size(v) < 2) return
      if (size(v) > 32) then
         call msort(v)
         return
      end if
      do ii = 2, size(v)
         x = v(ii); jj = ii - 1
         do while (jj >= 1)
            if (.not. plt(pxi(M, M%tb(x)), pyi(M, M%tb(x)), pxi(M, M%tb(v(jj))), pyi(M, M%tb(v(jj))))) exit
            v(jj + 1) = v(jj); jj = jj - 1
         end do
         v(jj + 1) = x
      end do
    end subroutine sort_by_bot
    !> bottom-up merge sort by bottom point (no recursion)
    subroutine msort(v)
      integer(int32), intent(inout) :: v(:)
      integer(int32), allocatable :: tmpv(:)
      integer :: n, width, i0, i1, i2, a, b, c
      n = size(v)
      allocate(tmpv(n))
      width = 1
      do while (width < n)
         i0 = 1
         do while (i0 <= n)
            i1 = min(i0 + width, n + 1); i2 = min(i0 + 2*width, n + 1)
            a = i0; b = i1; c = i0
            do while (c < i2)
               if (a < i1 .and. (b >= i2 .or. .not. plt(pxi(M, M%tb(v(b))), pyi(M, M%tb(v(b))), pxi(M, M%tb(v(a))), pyi(M, M%tb(v(a)))))) then
                  tmpv(c) = v(a); a = a + 1
               else
                  tmpv(c) = v(b); b = b + 1
               end if
               c = c + 1
            end do
            i0 = i2
         end do
         v = tmpv
         width = 2*width
      end do
    end subroutine msort
  end subroutine RictRawMulti

  !> Windings of all live trapezoids, then for every op the selected trapezoids canonicalised
  !> exactly like the sweep's output (one map over all of F).
  subroutine RictSelectMulti(F, M, nops, ops, res, rs, st)
    type(FragSet), intent(in) :: F
    type(RictMap), intent(inout) :: M
    integer, intent(in) :: nops
    integer(int32), intent(in) :: ops(:)
    type(TrapList), intent(inout) :: res(:)
    type(RictStats), intent(inout) :: rs
    type(TrapMergeStats), intent(inout) :: st
    type(RictRaw), allocatable :: raw(:)
    integer :: k
    real(real64) :: t0
    allocate(raw(nops))
    call RictRawMulti(M, -INF, INF, nops, ops, raw, rs)
    t0 = omp_get_wtime()
    do k = 1, nops
       res(k)%op = ops(k)
       if (allocated(res(k)%t)) deallocate(res(k)%t)
       call canon(F, raw(k), res(k), st)
    end do
    rs%t_out = rs%t_out + (omp_get_wtime() - t0)
  end subroutine RictSelectMulti

  subroutine canon(F, r, res, st)
    type(FragSet), intent(in) :: F
    type(RictRaw), intent(inout) :: r
    type(TrapList), intent(inout) :: res
    type(TrapMergeStats), intent(inout) :: st
    if (.not. allocated(r%ry1)) then
       allocate(r%ry1(1), r%ry2(1), r%rl(1), r%rr(1)); r%n = 0
    end if
    call TrapCanonicalize(F, r%ry1, r%ry2, r%rl, r%rr, r%n, res%t, res%n, st)
    res%traps_raw = r%n
  end subroutine canon


  !> Same contract as TrapBooleanPolygons, through the RICT S-mode kernel: build edges of A and
  !> B, one joint snap rounding, one trapezoidal map, all ops selected from it.
  subroutine RictBooleanPolygons(npA, poffA, pxA, pyA, npB, poffB, pxB, pyB, nops, ops, res, st, rs, status, seed)
    integer(int64), intent(in) :: npA, poffA(:), pxA(:), pyA(:)
    integer(int64), intent(in) :: npB, poffB(:), pxB(:), pyB(:)
    integer, intent(in) :: nops
    integer(int32), intent(in) :: ops(:)
    type(TrapList), intent(inout) :: res(:)
    type(TrapMergeStats), intent(inout) :: st
    type(RictStats), intent(inout) :: rs
    integer, intent(out) :: status
    integer(int64), intent(in), optional :: seed
    type(FragSet) :: EA, EB, E, F
    type(RictMap) :: M
    integer :: k, st2, nb
    real(real64) :: t0
    t0 = omp_get_wtime()
    st%polygons = npA + npB
    call TrapBuildEdges(npA, poffA, pxA, pyA, EA, status)
    call TrapBuildEdges(npB, poffB, pxB, pyB, EB, st2)
    status = max(status, st2)
    do k = 1, nops
       res(k)%op = ops(k); res(k)%n = 0
       if (allocated(res(k)%t)) deallocate(res(k)%t)
    end do
    if (status /= 0) then
       do k = 1, nops
          allocate(res(k)%t(0))
       end do
       return
    end if
    call TrapConcatEdges(EA, EB, E)
    call free_set(EA); call free_set(EB)
    st%edges = E%n
    st%t_edges = omp_get_wtime() - t0
    call TrapSnapRound(E, F, st)
    call free_set(E)
    nb = rict_bands()
    if (nb <= 1) then
       call RictBuild(F, M, rs, seed)
       call RictDropDag(M)
       block
         integer(int64) :: nbv(4)
         if (RictValidate(M, nbv) /= 0) then
            write(*, '(a,4(1x,i0))') 'RICT validate violations:', nbv
            rs%anomalies = rs%anomalies + sum(nbv)
         end if
       end block
       call RictSelectMulti(F, M, nops, ops, res, rs, st)
       call RictFree(M)
       rs%bands = 1
    else
       call rict_banded(F, nb, nops, ops, res, rs, st, seed)
    end if
    do k = 1, nops
       st%traps = st%traps + res(k)%n
    end do
    st%anomalies = st%anomalies + rs%anomalies
    call free_set(F)
    st%t_total = omp_get_wtime() - t0
  end subroutine RictBooleanPolygons

  !> Bands for RictBooleanPolygons: MAGPARSER_RICT_BANDS (default 8 per thread; 1 = one map).
  integer function rict_bands()
    character(len=32) :: v
    integer :: ln, ist
    rict_bands = 8*omp_get_max_threads()
    call get_environment_variable('MAGPARSER_RICT_BANDS', v, ln, ist)
    if (ist == 0 .and. ln > 0) then
       read(v, *, iostat=ist) rict_bands
       if (ist /= 0) rict_bands = 8*omp_get_max_threads()
    end if
  end function rict_bands

  !> Band-parallel RICT: the y-range is cut at integer rows into nb bands with equal numbers of
  !> fragment endpoints. Each band builds its own map over the fragments meeting its open slab
  !> (complete there, so its windings are exact), drops the DAG, and emits raw rows clipped to
  !> the slab; the bands run concurrently (OpenMP dynamic schedule). Raw rows of all bands are
  !> concatenated per op and canonicalised once (TrapCanonicalize joins rows across band rows by
  !> their lines), so the result is identical for every band count and to the sweep's.
  !> Memory: only the maps of the bands in flight are alive (about nthreads * n/nb segments).
  subroutine rict_banded(F, nbw, nops, ops, res, rs, st, seed)
    type(FragSet), intent(in) :: F
    integer, intent(in) :: nbw, nops
    integer(int32), intent(in) :: ops(:)
    type(TrapList), intent(inout) :: res(:)
    type(RictStats), intent(inout) :: rs
    type(TrapMergeStats), intent(inout) :: st
    integer(int64), intent(in), optional :: seed
    integer(int64), parameter :: NBIN = 65536
    integer(int64) :: ymin, ymax, span, i, j, acc, tot, nnh, b, b0, b1, nb, sd, m
    integer(int64), allocatable :: hist(:), ybnd(:), bcnt(:), boff(:), bids(:), bpos(:)
    type(RictRaw), allocatable :: raw(:, :), cat(:)
    type(RictStats), allocatable :: rsb(:)
    integer :: k
    real(real64) :: t0, t1
    t0 = omp_get_wtime()
    nnh = 0; ymin = huge(ymin); ymax = -huge(ymax)
    do i = 1, F%n
       if (F%y1(i) == F%y2(i)) cycle
       nnh = nnh + 1
       ymin = min(ymin, F%y1(i)); ymax = max(ymax, F%y2(i))
    end do
    do k = 1, nops
       res(k)%op = ops(k); res(k)%n = 0
       if (allocated(res(k)%t)) deallocate(res(k)%t)
    end do
    if (nnh == 0) then
       do k = 1, nops
          allocate(res(k)%t(0))
       end do
       return
    end if
    span = ymax - ymin
    allocate(hist(0:NBIN - 1)); hist = 0
    do i = 1, F%n
       if (F%y1(i) == F%y2(i)) cycle
       j = ((F%y1(i) - ymin)*NBIN) / (span + 1); hist(j) = hist(j) + 1
       j = ((F%y2(i) - ymin)*NBIN) / (span + 1); hist(j) = hist(j) + 1
    end do
    allocate(ybnd(0:nbw))
    nb = 0; ybnd(0) = ymin; acc = 0; tot = 2*nnh
    do j = 0, NBIN - 1
       acc = acc + hist(j)
       if (acc*nbw >= (nb + 1)*tot .and. nb + 1 < nbw) then
          i = ymin + ((j + 1)*(span + 1) + NBIN - 1) / NBIN
          if (i > ybnd(nb) .and. i < ymax) then
             nb = nb + 1; ybnd(nb) = i
          end if
       end if
    end do
    nb = nb + 1; ybnd(nb) = ymax
    ! non-horizontal fragments meeting the open slab (ybnd(b), ybnd(b+1)) of each band
    allocate(bcnt(0:nb - 1), boff(0:nb))
    bcnt = 0
    do i = 1, F%n
       if (F%y1(i) == F%y2(i)) cycle
       b0 = band_of_row(F%y1(i)); b1 = band_of_row(F%y2(i) - 1)
       bcnt(b0:b1) = bcnt(b0:b1) + 1
    end do
    boff(0) = 0
    do b = 0, nb - 1
       boff(b + 1) = boff(b) + bcnt(b)
    end do
    allocate(bids(max(boff(nb), 1_int64)), bpos(0:nb - 1))
    bpos = boff(0:nb - 1)
    do i = 1, F%n
       if (F%y1(i) == F%y2(i)) cycle
       b0 = band_of_row(F%y1(i)); b1 = band_of_row(F%y2(i) - 1)
       do b = b0, b1
          bpos(b) = bpos(b) + 1; bids(bpos(b)) = i
       end do
    end do
    allocate(raw(nops, 0:nb - 1), rsb(0:nb - 1))
    sd = 0
    if (present(seed)) sd = seed
    t1 = omp_get_wtime()
    !$omp parallel do schedule(dynamic, 1)
    do b = 0, nb - 1
       if (bcnt(b) == 0) cycle
       call rict_band_job(F, bids(boff(b) + 1:boff(b + 1)), ybnd(b), ybnd(b + 1), nops, ops, raw(:, b), rsb(b), &
            ieor(sd, (b + 1)*7919_int64))
    end do
    !$omp end parallel do
    rs%t_build = rs%t_build + (omp_get_wtime() - t1)
    do b = 0, nb - 1
       rs%segments = rs%segments + rsb(b)%segments
       rs%traps_live = rs%traps_live + rsb(b)%traps_live
       rs%traps_created = rs%traps_created + rsb(b)%traps_created
       rs%nodes = rs%nodes + rsb(b)%nodes
       rs%visits = rs%visits + rsb(b)%visits
       rs%anomalies = rs%anomalies + rsb(b)%anomalies
       rs%bytes = rs%bytes + rsb(b)%bytes
    end do
    rs%bands = nb
    ! concatenate per op (band order) and canonicalise
    t1 = omp_get_wtime()
    allocate(cat(nops))
    do k = 1, nops
       m = 0
       do b = 0, nb - 1
          m = m + raw(k, b)%n
       end do
       allocate(cat(k)%ry1(max(m, 1_int64)), cat(k)%ry2(max(m, 1_int64)), cat(k)%rl(max(m, 1_int64)), &
                cat(k)%rr(max(m, 1_int64)))
       m = 0
       do b = 0, nb - 1
          j = raw(k, b)%n
          if (j > 0) then
             cat(k)%ry1(m + 1:m + j) = raw(k, b)%ry1(1:j); cat(k)%ry2(m + 1:m + j) = raw(k, b)%ry2(1:j)
             cat(k)%rl(m + 1:m + j) = raw(k, b)%rl(1:j); cat(k)%rr(m + 1:m + j) = raw(k, b)%rr(1:j)
             deallocate(raw(k, b)%ry1, raw(k, b)%ry2, raw(k, b)%rl, raw(k, b)%rr)
          end if
          m = m + j
       end do
       cat(k)%n = m
       call canon(F, cat(k), res(k), st)
       deallocate(cat(k)%ry1, cat(k)%ry2, cat(k)%rl, cat(k)%rr)
    end do
    rs%t_out = rs%t_out + (omp_get_wtime() - t1)
  contains
    integer(int64) function band_of_row(y)              ! band whose slab contains row y .. y+1
      integer(int64), intent(in) :: y
      integer(int64) :: lo, hi, mid
      lo = 0; hi = nb - 1
      do while (lo < hi)
         mid = (lo + hi + 1) / 2
         if (ybnd(mid) <= y) then
            lo = mid
         else
            hi = mid - 1
         end if
      end do
      band_of_row = lo
    end function band_of_row
  end subroutine rict_banded

  !> One band: its own map (a fresh local per call, so concurrent bands share nothing).
  recursive subroutine rict_band_job(F, ids, ylo, yhi, nops, ops, raw, rs, seed)
    type(FragSet), intent(in) :: F
    integer(int64), intent(in) :: ids(:), ylo, yhi, seed
    integer, intent(in) :: nops
    integer(int32), intent(in) :: ops(:)
    type(RictRaw), intent(inout) :: raw(:)
    type(RictStats), intent(inout) :: rs
    type(RictMap) :: Mb
    call RictBuild(F, Mb, rs, seed, ids)
    call RictDropDag(Mb)
    call RictRawMulti(Mb, ylo, yhi, nops, ops, raw, rs)
    call RictFree(Mb)
  end subroutine rict_band_job

  function RictStatsLine(rs) result(line)
    type(RictStats), intent(in) :: rs
    character(len=:), allocatable :: line
    character(len=512) :: b
    write(b, '(a,i0,a,i0,a,i0,a,i0,a,i0,a,f0.1,a,f0.1,a,i0,a,f0.3,a,f0.3,a,f0.3)') 'RICT bands=', rs%bands, &
         ' segments=', rs%segments, &
         ' traps_live=', rs%traps_live, ' traps_created=', rs%traps_created, ' nodes=', rs%nodes, &
         ' visits/seg=', real(rs%visits, real64)/max(1_int64, rs%segments), &
         ' bytes/seg=', real(rs%bytes, real64)/max(1_int64, rs%segments), ' anomalies=', rs%anomalies, &
         ' t_build=', rs%t_build, ' t_wind=', rs%t_wind, ' t_out=', rs%t_out
    line = trim(b)
  end function RictStatsLine

end module RictModule
