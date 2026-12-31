! File   : trap_merge.f90
! Author : Sandeep Koranne (C) 2026. All rights reserved.
! Purpose: Single-layer OR (merge) of any-angle polygons into canonical, interior-disjoint
!          horizontal trapezoids (TrapezoidModule), exactly, on integer coordinates.
!
! Pipeline (TrapMergePolygons):
!   1. TrapBuildEdges  polygons -> directed edges. Every polygon is oriented counter-clockwise
!                      (exact i128 signed area), so it contributes winding +1 inside; the union
!                      is the nonzero-winding region. An edge is stored with y1 < y2 and
!                      w = +1 when the polygon ran downwards (the region is on its right), -1
!                      otherwise; horizontal edges have w = 0.
!   2. TrapSnapRound   Hobby / Guibas-Marimont snap rounding. Hot pixels are the half-open unit
!                      squares around every vertex and around every proper crossing rounded half
!                      up. Every edge is replaced by the polyline through the centres of the hot
!                      pixels it meets, in order. Afterwards no two fragments cross, no fragment
!                      passes through a vertex of another, and fragments that overlap are
!                      identical (they are merged, windings added). Each point moves by at most
!                      sqrt(2)/2 dbu; when every crossing is a lattice point (Manhattan data,
!                      45-degree data on lattice points) nothing moves and the result is exact.
!                      Crossings and pixel hits are found in a uniform cell grid (each edge
!                      registered in the cells along it, each pair/hit handled in exactly one
!                      cell); everything is parallel (OpenMP) and deterministic.
!   3. TrapSweepUnion  band-parallel sweep over integer rows. Fragments do not cross, so the
!                      order of the active fragments changes only at rows with events, and only
!                      inside the x-intervals of the row's event points and horizontal
!                      fragments (clusters). The active fragments are kept in a treap ordered by
!                      exact x (real64 filter, i128 fallback) and augmented with subtree winding
!                      sums and boundary-flag counts. A trapezoid is a maximal inside interval
!                      of a row, bounded by two boundary fragments; it stays open while its two
!                      bounding lines stay the same, so the output is canonical: it depends only
!                      on the region, not on the number of bands or threads.
!   4. TrapStitch      trapezoids cut at band rows are joined (same two lines, vertically
!                      adjacent), then converted to Trapezoid (lattice-line sides).
!
! Coordinates must satisfy |c| <= 2**30 - 1 (invariant I0); status 2 otherwise.
! Every internal consistency check that fails increments stats%anomalies; a correct run has 0.
module TrapMergeModule
  use, intrinsic :: iso_fortran_env, only: int8, int32, int64, real64
  use, intrinsic :: iso_c_binding, only: c_ptr, c_loc, c_int32_t, c_int64_t, c_int, c_size_t
  use omp_lib
  use WideIntModule
  use ExactPredicatesModule
  use TrapezoidModule
  use TrapArenaModule
  use CompactLayerModule, only: CompactSortPairs
  use RegionSplitModule
  use SlabPairsModule
#if defined(MAGPARSER_OFFLOAD)
  use DeviceRegistryModule, only: DevicePrepare
#endif
  implicit none
#include "omp_requires.inc"
  private

  integer(int64), parameter :: KB = 1073741824_int64        ! 2**30, key bias
  integer(int64), parameter :: K31 = 2147483648_int64       ! 2**31
  !> Region predicates of the sweep on the packed winding pair (WA, WB) of the snapped operands.
  !> TOP_NONZERO is the single-operand merge (W /= 0, any packing).
  integer(int32), parameter, public :: TOP_NONZERO = 0, TOP_OR = 1, TOP_AND = 2, TOP_NOT = 3, &
       TOP_XOR = 4, TOP_BNOTA = 5, TOP_SELF2 = 6, TOP_A = 7, TOP_B = 8, TOP_POSITIVE = 9
  integer(int64), parameter :: K32 = 4294967296_int64       ! 2**32, operand B weight
  real(real64), parameter :: K_LOAD = 32.0_real64             !< edges in a cell: try a finer grid
  integer(int64), parameter :: K_CROWDED = 256                !< edges in one cell: look for overlaps
  integer(int64), parameter :: K_DEEP = 8                     !< edges on one another worth cutting
  integer, parameter :: MAXOPS = 8                            !< ops per multi-op sweep
  !> Element counts of one call that int32 ids (edges, hot pixels, fragments, raw trapezoids)
  !> can index; larger calls are refused with an anomaly instead of wrapping silently.
  integer(int64), parameter :: I32LIM = 2147483647_int64

  !> Edges or fragments (SoA). Non-horizontal: y1 < y2. Horizontal: y1 == y2, x1 < x2, w = 0.
  type, public :: FragSet
     integer(int64) :: n = 0
     integer(int64), allocatable :: x1(:), y1(:), x2(:), y2(:)
     integer(int64), allocatable :: w(:)          !> packed winding pair wA + 2**32 wB (wpack)
  end type FragSet

  type, public :: TrapMergeStats
     integer(int64) :: polygons = 0, edges = 0, crossings = 0, crossings_inexact = 0
     integer(int64) :: hot_pixels = 0, hits = 0, fragments = 0, fragments_merged = 0
     integer(int64) :: cells = 0, max_cell = 0, registrations = 0, pair_tests = 0
     integer(int64) :: traps_raw = 0, traps = 0, boxes = 0, bands = 0, anomalies = 0
     real(real64) :: t_edges = 0, t_grid = 0, t_cross = 0, t_hot = 0, t_hits = 0, t_frag = 0
     real(real64) :: t_sweep = 0, t_stitch = 0, t_total = 0
  end type TrapMergeStats

  !> One Boolean result (canonical trapezoids).
  type, public :: TrapList
     integer(int32) :: op = 0
     integer(int64) :: n = 0
     type(Trapezoid), allocatable :: t(:)
     real(real64) :: t_sweep = 0, t_stitch = 0
     integer(int64) :: traps_raw = 0, boxes = 0, anomalies = 0
  end type TrapList

  type, public :: CellGrid
     integer(int64) :: s = 1, gx0 = 0, gy0 = 0, ncx = 1, ncy = 1
  end type CellGrid

  !> Intermediate results of one snap rounding, kept for MAGPARSER_TRAP_GPU_CHECK=1: the
  !> registrations sorted by cell (rkey, rval), the crossing hot pixel keys (any order), the
  !> unique hot pixel keys (ascending, band window applied) and the sorted hits.
  type :: SnapCapture
     integer(int64) :: nr = 0, nu = 0, maxc = 0, ncross = 0, ninexact = 0, npairs = 0
     integer(int64), allocatable :: rkey(:), cross(:), hot(:), hits(:)
     integer(int32), allocatable :: rval(:)
  end type SnapCapture

#if defined(MAGPARSER_OFFLOAD)
  !> Device-pointer primitives of the GPU snap rounding chain (gpu_morton.cu, CUB). Arguments
  !> are device addresses of OpenMP-mapped arrays (use_device_addr) unless named h_*.
  !> Result 0 = success; nonzero = CUDA error or no device memory (CPU fallback).
  interface
     integer(c_int32_t) function trap_gpu_sort_u64_i32(k, v, n, endbit) bind(c, name='trap_gpu_sort_u64_i32')
       import :: c_ptr, c_int64_t, c_int32_t
       type(c_ptr), value :: k, v
       integer(c_int64_t), value :: n
       integer(c_int32_t), value :: endbit
     end function trap_gpu_sort_u64_i32
     integer(c_int32_t) function trap_gpu_sort_u64(k, n, endbit) bind(c, name='trap_gpu_sort_u64')
       import :: c_ptr, c_int64_t, c_int32_t
       type(c_ptr), value :: k
       integer(c_int64_t), value :: n
       integer(c_int32_t), value :: endbit
     end function trap_gpu_sort_u64
     integer(c_int32_t) function trap_gpu_scan_i64(din, dout, n, total) bind(c, name='trap_gpu_scan_i64')
       import :: c_ptr, c_int64_t, c_int32_t
       type(c_ptr), value :: din, dout
       integer(c_int64_t), value :: n
       integer(c_int64_t), intent(out) :: total
     end function trap_gpu_scan_i64
     integer(c_int32_t) function trap_gpu_runs(k, n, ukey, ustart, nu, maxrun) bind(c, name='trap_gpu_runs')
       import :: c_ptr, c_int64_t, c_int32_t
       type(c_ptr), value :: k, ukey, ustart
       integer(c_int64_t), value :: n
       integer(c_int64_t), intent(out) :: nu, maxrun
     end function trap_gpu_runs
     integer(c_int32_t) function trap_gpu_hot_unique(hk, n0, windowed, wlo, whi, nhot) &
          bind(c, name='trap_gpu_hot_unique')
       import :: c_ptr, c_int64_t, c_int32_t
       type(c_ptr), value :: hk
       integer(c_int64_t), value :: n0, wlo, whi
       integer(c_int32_t), value :: windowed
       integer(c_int64_t), intent(out) :: nhot
     end function trap_gpu_hot_unique
     integer(c_int32_t) function trap_gpu_hot_cells(hk, nhot, gs, gx0, gy0, ncx, ncy, hpx, hpy, hck, hval, &
          hcell, hstart, nhu) bind(c, name='trap_gpu_hot_cells')
       import :: c_ptr, c_int64_t, c_int32_t
       type(c_ptr), value :: hk, hpx, hpy, hck, hval, hcell, hstart
       integer(c_int64_t), value :: nhot, gs, gx0, gy0, ncx, ncy
       integer(c_int64_t), intent(out) :: nhu
     end function trap_gpu_hot_cells
     integer(c_int32_t) function trap_gpu_frag_count(n, y1, y2, hits, nh, wlo, whi, hoff, foff, nf) &
          bind(c, name='trap_gpu_frag_count')
       import :: c_ptr, c_int64_t, c_int32_t
       type(c_ptr), value :: y1, y2, hits, hoff, foff
       integer(c_int64_t), value :: n, nh, wlo, whi
       integer(c_int64_t), intent(out) :: nf
     end function trap_gpu_frag_count
     integer(c_int32_t) function trap_gpu_frag_fill(n, x1, y1, x2, y2, w, hits, hpx, hpy, wlo, whi, hoff, foff, &
          nf, gx1, gy1, gx2, gy2, gw, keep, pos, m) bind(c, name='trap_gpu_frag_fill')
       import :: c_ptr, c_int64_t, c_int32_t
       type(c_ptr), value :: x1, y1, x2, y2, w, hits, hpx, hpy, hoff, foff, gx1, gy1, gx2, gy2, gw, keep, pos
       integer(c_int64_t), value :: n, wlo, whi, nf
       integer(c_int64_t), intent(out) :: m
     end function trap_gpu_frag_fill
     integer(c_int) function sr_gpu_mem_info(free_b, total_b) bind(c, name='magparser_gpu_mem_info')
       import :: c_int, c_size_t
       integer(c_size_t), intent(out) :: free_b, total_b
     end function sr_gpu_mem_info
     integer(c_int32_t) function trap_gpu_compact_d2h(src, keep, pos, n, m, hdst) bind(c, name='trap_gpu_compact_d2h')
       import :: c_ptr, c_int64_t, c_int32_t
       type(c_ptr), value :: src, keep, pos, hdst
       integer(c_int64_t), value :: n, m
     end function trap_gpu_compact_d2h
  end interface
#endif

  !> Sweep state of one band. Node 0 is the null sentinel (all sums 0).
  type :: Sweep
     integer(int32) :: nn = 0, root = 0
     integer(int64) :: y = 0
     integer(int64) :: anomalies = 0
     integer(int64) :: atype(8) = 0
     integer(int64) :: n_init = 0, n_ev = 0, n_rows = 0, n_clu = 0   !< profile counters
     real(real64) :: t_setup = 0, t_init = 0, t_rows = 0, t_close = 0
     integer(int32) :: rng = -1831433054_int32
     integer(int64), allocatable :: x1(:), y1(:), x2(:), y2(:), dx(:), dy(:)
     !> Region predicates swept jointly (multi-op sweep): the treap order and winding sums are
     !> shared, the boundary flags / open-trapezoid records are per op (first index q = 1..nop).
     integer :: nop = 1
     integer(int32) :: ops(MAXOPS) = TOP_NONZERO
     integer(int64), allocatable :: w(:), sw(:)
     integer(int32), allocatable :: lc(:), rc(:), par(:), pri(:)
     integer(int32), allocatable :: slb(:,:), srb(:,:), rec_r(:,:)
     integer(int64), allocatable :: rec_y(:,:)
     integer(int64), allocatable :: gid(:)
     integer(int8), allocatable :: flb(:,:), frb(:,:)
     ! work arrays (grown on demand)
     integer(int32), allocatable :: seq(:)
     integer(int32), allocatable :: oL(:,:), oR(:,:), nL(:), nR(:)
     logical, allocatable :: oLin(:,:), oRin(:,:), nLin(:), nRin(:), used(:)
     integer(int64), allocatable :: oys(:,:), nys(:)
     integer :: nold(MAXOPS) = 0
     integer(int32) :: nseq = 0
     ! persistent per-thread event & cluster scratch (grown on high-water mark, never freed between bands)
     integer(int64), allocatable :: sk(:), sv(:), ek(:), ev(:), hk(:), hv(:), iv(:), stk(:), sti(:)
     integer(int64), allocatable :: ca(:), cb(:), ce0(:), cs0(:), ce1(:), cs1(:)
     integer(int32), allocatable :: starts(:), ends(:)
     ! output: raw trapezoids (y1, y2, left fragment, right fragment), global fragment ids
     integer(int64) :: nout = 0
     integer(int64), allocatable :: oy1(:), oy2(:), outl(:), outr(:)
    integer(int8), allocatable :: outq(:)
  end type Sweep

  !> Persistent per-thread sweep arena pool (Tier 1 consing elimination).
  type(Sweep), allocatable, save :: g_sw(:)

  public :: TrapMergePolygons, TrapBuildEdges, TrapSnapRound, TrapSweepUnion, TrapSweepMulti
  public :: TrapBooleanPolygons, TrapReleaseArenas, TrapBooleanBanded, TrapStitchSeams, TrapBooleanBand
  public :: TrapMergeStatsLine, TrapConcatEdges, TrapInside, wpack, wunpack, free_set
  public :: TrapCanonicalize, TrapIdentReps, edge_cells, TrapPolygonPlain


contains

  ! ======================================================================= driver

  !> Merge (single-layer OR) of npoly polygons. Polygon i has the vertices
  !> (px(j), py(j)), j = poff(i) .. poff(i+1)-1 (implicitly closed, any orientation).
  !> nbands <= 0 picks 8 bands per thread. status: 0 ok, 2 coordinate out of range.
  !> oriented = .true. keeps the given orientation (ccw adds +1, cw adds -1; non-zero winding):
  !> cw holes inside ccw hulls are subtracted, as in DXF/curvilinear inputs.
  subroutine TrapMergePolygons(npoly, poff, px, py, traps, ntrap, st, status, nbands, oriented, op)
    integer(int64), intent(in) :: npoly, poff(:), px(:), py(:)
    type(Trapezoid), allocatable, intent(out) :: traps(:)
    integer(int64), intent(out) :: ntrap
    type(TrapMergeStats), intent(inout) :: st
    integer, intent(out) :: status
    integer, intent(in), optional :: nbands
    logical, intent(in), optional :: oriented
    integer(int32), intent(in), optional :: op     !> region rule (default TOP_NONZERO; TOP_POSITIVE)
    type(FragSet) :: E, F
    real(real64) :: t0, t1
    integer :: nb
    nb = 0
    if (present(nbands)) nb = nbands
    t0 = omp_get_wtime()
    st%polygons = npoly
    call TrapBuildEdges(npoly, poff, px, py, E, status, oriented)
    t1 = omp_get_wtime(); st%t_edges = t1 - t0
    ntrap = 0
    if (status /= 0) then
       allocate(traps(0)); return
    end if
    st%edges = E%n
    call TrapSnapRound(E, F, st)
    call free_set(E)
    if (present(op)) then
       call TrapSweepUnion(F, nb, traps, ntrap, st, op)
    else
       call TrapSweepUnion(F, nb, traps, ntrap, st)
    end if
    st%t_total = omp_get_wtime() - t0
  end subroutine TrapMergePolygons

  !> Two-operand Booleans on any-angle polygons. A and B are snapped together (one joint snap
  !> rounding: every hot pixel is shared, coincident edges of A and B become identical fragments),
  !> then one predicate sweep per requested op (TOP_*; see TrapInside) on the same fragments, so
  !> all results are exact set operations on the same snapped operands A' and B':
  !> area(OR) + area(AND) = area(A') + area(B'), XOR = OR - AND, NOT = A' - AND, ...
  !> res(k) receives ops(k). st collects the shared stages; per-op sweep data is in res(k).
  subroutine TrapBooleanPolygons(npA, poffA, pxA, pyA, npB, poffB, pxB, pyB, nops, ops, res, &
                                 st, status, nbands, seam)
    integer(int64), intent(in) :: npA, poffA(:), pxA(:), pyA(:)
    integer(int64), intent(in) :: npB, poffB(:), pxB(:), pyB(:)
    integer, intent(in) :: nops
    integer(int32), intent(in) :: ops(:)
    type(TrapList), intent(inout) :: res(:)
    type(TrapMergeStats), intent(inout) :: st
    integer, intent(out) :: status
    integer, intent(in), optional :: nbands
    integer(int64), intent(in), optional :: seam
    type(FragSet) :: EA, EB, E, F
    type(TrapMergeStats) :: sk
    real(real64) :: t0, t1
    integer :: nb, k, st2
    nb = 0
    if (present(nbands)) nb = nbands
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
    t1 = omp_get_wtime(); st%t_edges = t1 - t0
    st%edges = E%n
    if (present(seam)) then
       call TrapSnapRound(E, F, st, seam=seam)
    else
       call TrapSnapRound(E, F, st)
    end if
    call free_set(E)
    if (multi_sweep() .and. nops > 1 .and. nops <= MAXOPS) then
       sk = TrapMergeStats()
       call TrapSweepMulti(F, nb, nops, ops, res, sk)
       do k = 1, nops
          res(k)%t_sweep = sk%t_sweep / nops; res(k)%t_stitch = sk%t_stitch / nops
       end do
       st%anomalies = st%anomalies + sk%anomalies
       st%t_sweep = st%t_sweep + sk%t_sweep; st%t_stitch = st%t_stitch + sk%t_stitch
       st%bands = sk%bands
       st%traps = st%traps + sk%traps
       st%traps_raw = st%traps_raw + sk%traps_raw; st%boxes = st%boxes + sk%boxes
    else
       do k = 1, nops
          sk = TrapMergeStats()
          call TrapSweepUnion(F, nb, res(k)%t, res(k)%n, sk, ops(k))
          res(k)%t_sweep = sk%t_sweep; res(k)%t_stitch = sk%t_stitch
          res(k)%traps_raw = sk%traps_raw; res(k)%boxes = sk%boxes; res(k)%anomalies = sk%anomalies
          st%anomalies = st%anomalies + sk%anomalies
          st%t_sweep = st%t_sweep + sk%t_sweep; st%t_stitch = st%t_stitch + sk%t_stitch
          st%bands = sk%bands
          st%traps = st%traps + res(k)%n
          st%traps_raw = st%traps_raw + sk%traps_raw; st%boxes = st%boxes + sk%boxes
       end do
    end if
    call free_set(F)
    st%t_total = omp_get_wtime() - t0
    if (sweep_profile()) write(*, '(a,i0,9(a,f0.3))') 'SWEEPPROFILE edges=', st%edges, ' build=', st%t_edges, &
         ' grid=', st%t_grid, ' cross=', st%t_cross, ' hot=', st%t_hot, ' hits=', st%t_hits, ' frag=', st%t_frag, &
         ' sweep=', st%t_sweep, ' stitch=', st%t_stitch, ' total=', st%t_total
  end subroutine TrapBooleanPolygons

  !> Band-local snap rounding (plan D3): the same Booleans as TrapBooleanPolygons with seam
  !> rows every `seam` dbu, computed band by band over horizontal bands of band_rows*seam rows.
  !> Each band rounds only the edges meeting it (plus a 1-row halo) with TrapSnapRound in band
  !> mode, sweeps them, and the bands' trapezoids are joined across the seam rows
  !> (TrapStitchSeams). The result equals the one-pass seam result
  !> (TrapBooleanPolygons(..., seam=seam)) for every band height: the property the out-of-core
  !> and cluster band executors rely on.
  subroutine TrapBooleanBanded(npA, poffA, pxA, pyA, npB, poffB, pxB, pyB, nops, ops, res, &
                               st, status, seam, band_rows)
    integer(int64), intent(in) :: npA, poffA(:), pxA(:), pyA(:)
    integer(int64), intent(in) :: npB, poffB(:), pxB(:), pyB(:)
    integer, intent(in) :: nops
    integer(int32), intent(in) :: ops(:)
    type(TrapList), intent(inout) :: res(:)
    type(TrapMergeStats), intent(inout) :: st
    integer, intent(out) :: status
    integer(int64), intent(in) :: seam, band_rows
    type(FragSet) :: EA, EB, E, Eband, Fband
    type(TrapMergeStats) :: sk
    type(Trapezoid), allocatable :: tb(:), grow(:)
    integer(int64), allocatable :: nacc(:), bcnt(:), boff(:), bfill(:), bedge(:)
    real(real64) :: t0
    integer(int64) :: ymin, ymax, H, lo, hi, i, m, nb_band, lo0, nbt, b, b0, b1, j
    integer :: k, st2
    t0 = omp_get_wtime()
    st%polygons = npA + npB
    call TrapBuildEdges(npA, poffA, pxA, pyA, EA, status)
    call TrapBuildEdges(npB, poffB, pxB, pyB, EB, st2)
    status = max(status, st2)
    do k = 1, nops
       res(k)%op = ops(k); res(k)%n = 0
       if (allocated(res(k)%t)) deallocate(res(k)%t)
    end do
    if (status /= 0 .or. seam <= 0) then
       if (status == 0) status = 4
       do k = 1, nops
          allocate(res(k)%t(0))
       end do
       return
    end if
    call TrapConcatEdges(EA, EB, E)
    call free_set(EA); call free_set(EB)
    st%edges = E%n
    do k = 1, nops
       allocate(res(k)%t(1024))
       res(k)%anomalies = 0; res(k)%traps_raw = 0; res(k)%boxes = 0
    end do
    allocate(nacc(nops)); nacc = 0
    if (E%n > 0) then
       ymin = minval(E%y1(1:E%n)); ymax = maxval(E%y2(1:E%n))
       H = max(1_int64, band_rows) * seam
       lo0 = ymin - modulo(ymin, seam)                ! floor to a seam row
       nbt = 0                                        ! bands lo0 + b*H, b = 0 .. nbt-1, lo < ymax
       if (ymax > lo0) nbt = (ymax - lo0 + H - 1) / H
       ! bucket the edges by band once: edge i meets band b (rows lo-1 .. hi+1) for
       ! b0 <= b <= b1; buckets keep the edge order, so each band sees the same edge list as a scan
       allocate(bcnt(0:max(nbt, 1_int64) - 1), boff(0:max(nbt, 1_int64)), bfill(0:max(nbt, 1_int64) - 1))
       bcnt = 0
       do i = 1, E%n
          call edge_bands(E%y1(i), E%y2(i), lo0, H, nbt, b0, b1)
          do b = b0, b1
             bcnt(b) = bcnt(b) + 1
          end do
       end do
       boff(0) = 0
       do b = 0, nbt - 1
          boff(b + 1) = boff(b) + bcnt(b)
       end do
       allocate(bedge(max(boff(nbt), 1_int64)))
       bfill(0:nbt - 1) = boff(0:nbt - 1)
       do i = 1, E%n
          call edge_bands(E%y1(i), E%y2(i), lo0, H, nbt, b0, b1)
          do b = b0, b1
             bfill(b) = bfill(b) + 1; bedge(bfill(b)) = i
          end do
       end do
       nb_band = 0
       do b = 0, nbt - 1
          lo = lo0 + b*H
          hi = lo + H
          m = bcnt(b)                                 ! edges meeting rows lo-1 .. hi+1
          if (m > 0) then
             call alloc_set(Eband, m)
             do j = 1, m
                i = bedge(boff(b) + j)
                Eband%x1(j) = E%x1(i); Eband%y1(j) = E%y1(i); Eband%x2(j) = E%x2(i); Eband%y2(j) = E%y2(i)
                Eband%w(j) = E%w(i)
             end do
             sk = TrapMergeStats()
             call TrapSnapRound(Eband, Fband, sk, seam=seam, rlo=lo, rhi=hi)
             call free_set(Eband)
             st%hot_pixels = st%hot_pixels + sk%hot_pixels
             st%crossings = st%crossings + sk%crossings
             st%anomalies = st%anomalies + sk%anomalies
             do k = 1, nops
                sk = TrapMergeStats()
                call TrapSweepUnion(Fband, 0, tb, m, sk, ops(k))
                st%anomalies = st%anomalies + sk%anomalies
                res(k)%anomalies = res(k)%anomalies + sk%anomalies
                res(k)%traps_raw = res(k)%traps_raw + sk%traps_raw
                st%traps_raw = st%traps_raw + sk%traps_raw
                if (m > 0) then
                   if (nacc(k) + m > size(res(k)%t, kind=int64)) then
                      allocate(grow(max(2*size(res(k)%t, kind=int64), nacc(k) + m)))
                      grow(1:nacc(k)) = res(k)%t(1:nacc(k))
                      call move_alloc(grow, res(k)%t)
                   end if
                   res(k)%t(nacc(k) + 1:nacc(k) + m) = tb(1:m)
                   nacc(k) = nacc(k) + m
                end if
             end do
             call free_set(Fband)
          end if
          nb_band = nb_band + 1
       end do
       st%bands = nb_band
    end if
    call free_set(E)
    do k = 1, nops
       call TrapStitchSeams(res(k)%t, nacc(k), seam)
       call canon_sort(res(k)%t, nacc(k))
       res(k)%n = nacc(k)
       st%traps = st%traps + nacc(k)
       res(k)%boxes = count(trap_is_box(res(k)%t(1:nacc(k))), kind=int64)
       st%boxes = st%boxes + res(k)%boxes
    end do
    st%t_total = omp_get_wtime() - t0
  end subroutine TrapBooleanBanded

  !> One band of TrapBooleanBanded: the result of the seam-G Booleans restricted to rows lo..hi
  !> (lo, hi multiples of seam). The polygons must include every polygon with an edge meeting
  !> rows lo-1..hi+1 (whole polygons, unclipped; extra polygons are harmless). Every trapezoid
  !> of the result lies in lo <= y <= hi and its corners on rows lo and hi are lattice points
  !> (seam hot pixel centres), so per-band exact areas are integers and sum to the global area.
  subroutine TrapBooleanBand(npA, poffA, pxA, pyA, npB, poffB, pxB, pyB, nops, ops, res, &
                             st, status, seam, lo, hi)
    integer(int64), intent(in) :: npA, poffA(:), pxA(:), pyA(:)
    integer(int64), intent(in) :: npB, poffB(:), pxB(:), pyB(:)
    integer, intent(in) :: nops
    integer(int32), intent(in) :: ops(:)
    type(TrapList), intent(inout) :: res(:)
    type(TrapMergeStats), intent(inout) :: st
    integer, intent(out) :: status
    integer(int64), intent(in) :: seam, lo, hi
    type(FragSet) :: EA, EB, E, F
    type(TrapMergeStats) :: sk
    integer :: k, st2
    real(real64) :: t0
    t0 = omp_get_wtime()
    call TrapBuildEdges(npA, poffA, pxA, pyA, EA, status)
    call TrapBuildEdges(npB, poffB, pxB, pyB, EB, st2)
    status = max(status, st2)
    do k = 1, nops
       res(k)%op = ops(k); res(k)%n = 0
       if (allocated(res(k)%t)) deallocate(res(k)%t)
    end do
    if (status /= 0 .or. seam <= 0 .or. modulo(lo, seam) /= 0 .or. modulo(hi, seam) /= 0) then
       if (status == 0) status = 4
       do k = 1, nops
          allocate(res(k)%t(0))
       end do
       return
    end if
    call TrapConcatEdges(EA, EB, E)
    call free_set(EA); call free_set(EB)
    st%edges = st%edges + E%n
    sk = TrapMergeStats()
    call TrapSnapRound(E, F, sk, seam=seam, rlo=lo, rhi=hi)
    call free_set(E)
    st%hot_pixels = st%hot_pixels + sk%hot_pixels; st%crossings = st%crossings + sk%crossings
    st%anomalies = st%anomalies + sk%anomalies
    st%t_grid = st%t_grid + sk%t_grid; st%t_cross = st%t_cross + sk%t_cross; st%t_hot = st%t_hot + sk%t_hot
    st%t_hits = st%t_hits + sk%t_hits; st%t_frag = st%t_frag + sk%t_frag
    st%fragments = st%fragments + F%n
    if (multi_sweep() .and. nops > 1 .and. nops <= MAXOPS) then
       sk = TrapMergeStats()
       call TrapSweepMulti(F, band_sweep_bands(), nops, ops, res, sk)
       st%anomalies = st%anomalies + sk%anomalies
       st%traps = st%traps + sk%traps
       st%t_sweep = st%t_sweep + sk%t_sweep; st%t_stitch = st%t_stitch + sk%t_stitch
    else
       do k = 1, nops
          sk = TrapMergeStats()
          call TrapSweepUnion(F, band_sweep_bands(), res(k)%t, res(k)%n, sk, ops(k))
          st%anomalies = st%anomalies + sk%anomalies
          st%traps = st%traps + res(k)%n
          st%t_sweep = st%t_sweep + sk%t_sweep; st%t_stitch = st%t_stitch + sk%t_stitch
       end do
    end if
    call free_set(F)
    st%t_total = st%t_total + (omp_get_wtime() - t0)
  end subroutine TrapBooleanBand

  !> Bands b0 .. b1 (of 0 .. nbt-1, band b = rows lo0 + b*H .. lo0 + (b+1)*H) whose rows lo-1 ..
  !> hi+1 meet the edge rows y1 .. y2 (empty when b0 > b1).
  pure subroutine edge_bands(y1, y2, lo0, H, nbt, b0, b1)
    integer(int64), intent(in) :: y1, y2, lo0, H, nbt
    integer(int64), intent(out) :: b0, b1
    ! y2 >= lo0 + b*H - 1  <=>  b <= floor((y2 + 1 - lo0) / H)
    ! y1 <= lo0 + (b+1)*H + 1  <=>  b >= ceil((y1 - 1 - lo0) / H) - 1
    b1 = min(nbt - 1, fdiv(y2 + 1 - lo0, H))
    b0 = max(0_int64, -fdiv(-(y1 - 1 - lo0), H) - 1)
  end subroutine edge_bands

  !> Multi-op sweep (one treap walk for all ops of a Boolean call); MAGPARSER_MULTI_SWEEP=0
  !> falls back to one sweep per op (identical output).
  logical function multi_sweep()
    character(len=16) :: v
    integer :: ln, ios
    multi_sweep = .true.
    call get_environment_variable('MAGPARSER_MULTI_SWEEP', v, ln, ios)
    if (ios == 0 .and. ln > 0) multi_sweep = v(1:1) /= '0'
  end function multi_sweep

  !> MAGPARSER_STITCH_ALL=1: stitch every raw trapezoid (reference for the interior-row filter).
  logical function stitch_all()
    character(len=16) :: v
    integer :: ln, ios
    stitch_all = .false.
    call get_environment_variable('MAGPARSER_STITCH_ALL', v, ln, ios)
    if (ios == 0 .and. ln > 0) stitch_all = v(1:1) == '1'
  end function stitch_all

  logical function sweep_profile()
    character(len=8) :: v
    integer :: ln, ist
    call get_environment_variable('MAGPARSER_SWEEP_PROFILE', v, ln, ist)
    sweep_profile = ist == 0 .and. ln > 0 .and. v(1:1) /= '0'
  end function sweep_profile

  !> Sweep sub-bands for one band (MAGPARSER_BAND_SWEEP_BANDS, default 0 = TrapSweepUnion's 8/thread).
  integer function band_sweep_bands()
    character(len=16) :: v
    integer :: ln, ist
    band_sweep_bands = 0
    call get_environment_variable('MAGPARSER_BAND_SWEEP_BANDS', v, ln, ist)
    if (ist == 0 .and. ln > 0) read(v, *, iostat=ist) band_sweep_bands
    if (ist /= 0) band_sweep_bands = 0
  end function band_sweep_bands

  !> Join trapezoids that continue each other across a seam row (y = k*seam): same left and
  !> right lattice lines and a%y2 == b%y1 on a seam row. Compacts t(1:n) in place.
  !> Inside a band the sweep's stitch already made vertical runs maximal, so afterwards the
  !> banded result has the representation of the one-pass result.
  subroutine TrapStitchSeams(t, n, seam)
    type(Trapezoid), intent(inout) :: t(:)
    integer(int64), intent(inout) :: n
    integer(int64), intent(in) :: seam
    integer(int64), allocatable :: ke(:), ks(:), nxt(:)
    integer(int32), allocatable :: ie(:), is(:)
    logical, allocatable :: hasprev(:), alive(:)
    integer(int64) :: i, ne, ns, a, b, j, m, cur
    if (n < 2 .or. seam <= 0) return
    if (n >= I32LIM) error stop 'TrapStitchSeams: trapezoid count exceeds int32 index limit'
    allocate(ke(n), ks(n), ie(n), is(n), nxt(n), hasprev(n), alive(n))
    ne = 0; ns = 0
    do i = 1, n
       if (modulo(int(t(i)%y2, int64), seam) == 0) then
          ne = ne + 1; ke(ne) = seam_key(t(i), int(t(i)%y2, int64)); ie(ne) = int(i, int32)
       end if
       if (modulo(int(t(i)%y1, int64), seam) == 0) then
          ns = ns + 1; ks(ns) = seam_key(t(i), int(t(i)%y1, int64)); is(ns) = int(i, int32)
       end if
    end do
    if (ne > 1) call CompactSortPairs(ke, ie, ne)
    if (ns > 1) call CompactSortPairs(ks, is, ns)
    nxt = 0; hasprev = .false.
    j = 1
    do i = 1, ne
       do while (j <= ns)
          if (ks(j) >= ke(i)) exit
          j = j + 1
       end do
       m = j
       do while (m <= ns)
          if (ks(m) /= ke(i)) exit
          a = ie(i); b = is(m)
          if (t(b)%y1 == t(a)%y2 .and. .not. hasprev(b)) then
             if (same_line(t(a)%l, t(a)%y1, t(b)%l, t(b)%y1) .and. &
                 same_line(t(a)%r, t(a)%y1, t(b)%r, t(b)%y1)) then
                nxt(a) = b; hasprev(b) = .true.
                exit
             end if
          end if
          m = m + 1
       end do
    end do
    alive = .true.
    do i = 1, n
       if (hasprev(i) .or. nxt(i) == 0) cycle
       cur = i
       do while (nxt(cur) /= 0)
          cur = nxt(cur); alive(cur) = .false.
       end do
       t(i)%y2 = t(cur)%y2
    end do
    m = 0
    do i = 1, n
       if (.not. alive(i)) cycle
       m = m + 1
       if (m /= i) t(m) = t(i)
    end do
    n = m
  contains
    integer(int64) function seam_key(z, y) result(h)
      type(Trapezoid), intent(in) :: z
      integer(int64), intent(in) :: y
      h = shiftr(mix64(mix64(mix64(mix64(line_c(z%l, int(z%y1, int64)) + z%l%dx) + z%l%dy) &
                 + line_c(z%r, int(z%y1, int64)) + z%r%dx) + z%r%dy + y), 1)
    end function seam_key
    integer(int64) function line_c(sd, y1)
      type(TrapSide), intent(in) :: sd
      integer(int64), intent(in) :: y1
      line_c = int(sd%ax, int64) * sd%dy - (y1 - sd%k) * sd%dx
    end function line_c
    logical function same_line(s1, y1a, s2, y1b)
      type(TrapSide), intent(in) :: s1, s2
      integer(int32), intent(in) :: y1a, y1b
      same_line = s1%dx == s2%dx .and. s1%dy == s2%dy .and. &
                  line_c(s1, int(y1a, int64)) == line_c(s2, int(y1b, int64))
    end function same_line
  end subroutine TrapStitchSeams

  !> Free the per-thread sweep arenas (kept between the bands of one operation; between
  !> operations they only pin the high-water mark of the largest band ever swept).
  subroutine TrapReleaseArenas()
    if (allocated(g_sw)) deallocate(g_sw)
  end subroutine TrapReleaseArenas

  function TrapMergeStatsLine(st) result(s)
    type(TrapMergeStats), intent(in) :: st
    character(len=1024) :: s
    write(s, '(a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a,i0)') &
         'polygons=', st%polygons, ' edges=', st%edges, ' crossings=', st%crossings, &
         ' inexact=', st%crossings_inexact, ' hot=', st%hot_pixels, ' hits=', st%hits, &
         ' fragments=', st%fragments, ' merged_frags=', st%fragments_merged, &
         ' cells=', st%cells, ' max_cell=', st%max_cell, ' traps_raw=', st%traps_raw, &
         ' traps=', st%traps, ' bands=', st%bands, ' anomalies=', st%anomalies
  end function TrapMergeStatsLine


  !> Packed winding: wA + 2**32 wB. Exact (and additive) while |wA|, |wB| < 2**31.
  pure integer(int64) function wpack(wa, wb) result(w)
    integer(int64), intent(in) :: wa, wb
    w = wa + K32*wb
  end function wpack

  pure subroutine wunpack(w, wa, wb)
    integer(int64), intent(in) :: w
    integer(int64), intent(out) :: wa, wb
    integer(int64) :: t
    t = w + K31                                     ! wb = floor((w + 2**31) / 2**32)
    if (t >= 0) then
       wb = t / K32
    else
       wb = -((-t + K32 - 1) / K32)
    end if
    wa = w - K32*wb
  end subroutine wunpack

  !> Is the point with packed winding W inside the result of op?
  pure logical function TrapInside(op, W) result(r)
    integer(int32), intent(in) :: op
    integer(int64), intent(in) :: W
    integer(int64) :: wa, wb
    if (op == TOP_NONZERO .or. op == TOP_OR) then
       r = W /= 0; return
    end if
    call wunpack(W, wa, wb)
    select case (op)
    case (TOP_AND);   r = wa /= 0 .and. wb /= 0
    case (TOP_NOT);   r = wa /= 0 .and. wb == 0
    case (TOP_XOR);   r = (wa /= 0) .neqv. (wb /= 0)
    case (TOP_BNOTA); r = wb /= 0 .and. wa == 0
    case (TOP_SELF2); r = abs(wa) >= 2
    case (TOP_A);     r = wa /= 0
    case (TOP_B);     r = wb /= 0
    case (TOP_POSITIVE); r = wa > 0        !> single operand, positive winding (offset contours)
    case default;     r = .false.
    end select
  end function TrapInside

  !> E = A followed by B, B's windings moved to the second operand (wA -> wB).
  subroutine TrapConcatEdges(A, B, E)
    type(FragSet), intent(in) :: A, B
    type(FragSet), intent(inout) :: E
    integer(int64) :: i
    call alloc_set(E, A%n + B%n)
    !$omp parallel do
    do i = 1, A%n
       E%x1(i) = A%x1(i); E%y1(i) = A%y1(i); E%x2(i) = A%x2(i); E%y2(i) = A%y2(i); E%w(i) = A%w(i)
    end do
    !$omp end parallel do
    !$omp parallel do
    do i = 1, B%n
       E%x1(A%n + i) = B%x1(i); E%y1(A%n + i) = B%y1(i); E%x2(A%n + i) = B%x2(i)
       E%y2(A%n + i) = B%y2(i); E%w(A%n + i) = K32*B%w(i)
    end do
    !$omp end parallel do
  end subroutine TrapConcatEdges

  subroutine free_set(S)
    type(FragSet), intent(inout) :: S
    if (allocated(S%x1)) deallocate(S%x1, S%y1, S%x2, S%y2, S%w)
    S%n = 0
  end subroutine free_set

  subroutine alloc_set(S, n)
    type(FragSet), intent(inout) :: S
    integer(int64), intent(in) :: n
    call free_set(S)
    allocate(S%x1(max(n, 1_int64)), S%y1(max(n, 1_int64)), S%x2(max(n, 1_int64)), &
             S%y2(max(n, 1_int64)), S%w(max(n, 1_int64)))
    S%n = n
  end subroutine alloc_set

  ! ======================================================================= 1. edges

  !> Directed edges of npoly polygons. By default every polygon is normalised to ccw (each one
  !> adds +1 inside); with oriented = .true. the given orientation is kept (cw adds -1).
  !>
  !> Self-intersecting polygons (default mode). A polygon is one shape: its region is the set of
  !> points with nonzero winding number of its own boundary (the nonzero rule; KLayout gives a
  !> raw bow-tie both lobes, a pentagram its centre). Normalising by the sign of the net area is
  !> right only when the polygon's winding takes the values {0, s}, s = sign of the net area.
  !> A polygon with a self-contact (two non-adjacent edges that meet, or two adjacent edges that
  !> fold back on each other; poly_contact) is checked: it is snap rounded alone with its natural
  !> orientation (poly_resolve) and the winding on both sides of every fragment is computed.
  !> If every value is in {0, s} (keyholes, touching loops) the polygon is emitted as before.
  !> Otherwise (bow-tie, figure-eight, pentagram, multiply traversed loops) it is replaced by its
  !> resolved boundary: the snapped fragments with winding ind(W_right /= 0) - ind(W_left /= 0),
  !> which add exactly 1 inside the nonzero region and 0 elsewhere. Such a polygon is rounded twice
  !> (alone, then with the others), so its vertices move by up to 2 x sqrt(2)/2 dbu instead of one.
  !> plain(i) (optional): polygon i is known to need no resolution of its self-contacts (TrapPolygonPlain).
  subroutine TrapBuildEdges(npoly, poff, px, py, E, status, oriented, plain)
    integer(int64), intent(in) :: npoly, poff(:), px(:), py(:)
    type(FragSet), intent(inout) :: E
    integer, intent(out) :: status
    logical, intent(in), optional :: oriented, plain(:)
    integer(int64), allocatable :: cnt(:), off(:), craw(:), flist(:)
    integer(int32), allocatable :: ori(:)
    logical, allocatable :: cpx(:), resolved(:)
    type(FragSet), allocatable :: R(:)
    integer(int64), allocatable :: rid(:)
    integer(int64) :: i, tot, nfl, k, m
    integer :: st1
    logical :: keep, cons
    keep = .false.
    if (present(oriented)) keep = oriented
    status = 0
    allocate(cnt(max(npoly, 1_int64)), ori(max(npoly, 1_int64)), off(max(npoly, 1_int64) + 1))
    allocate(craw(max(npoly, 1_int64)), cpx(max(npoly, 1_int64)))
    !$omp parallel do schedule(dynamic, 1024) private(st1) reduction(max:status)
    do i = 1, npoly
       call poly_scan(px, py, poff(i), poff(i + 1) - 1, cnt(i), ori(i), st1, craw(i))
       status = max(status, st1)
       cpx(i) = .false.
       if (present(plain)) then
          if (plain(i)) cycle
       end if
       if (st1 == 0 .and. .not. keep .and. craw(i) >= 3) &
            cpx(i) = poly_contact(px, py, poff(i), poff(i + 1) - 1, craw(i))
    end do
    !$omp end parallel do
    if (status /= 0) then
       call alloc_set(E, 0_int64); return
    end if
    if (keep) where (ori /= 0) ori = 1_int32      ! emit as given: cw loops contribute -1
    ! self-contact polygons: check the winding values, resolve the inconsistent ones
    nfl = count(cpx(1:npoly))
    allocate(rid(max(npoly, 1_int64)), resolved(max(nfl, 1_int64)), R(max(nfl, 1_int64)), flist(max(nfl, 1_int64)))
    rid = 0
    if (nfl > 0) then
       k = 0
       do i = 1, npoly
          if (cpx(i)) then
             k = k + 1; flist(k) = i; rid(i) = k
          end if
       end do
       !$omp parallel do schedule(dynamic, 1) private(i, cons)
       do k = 1, nfl
          i = flist(k)
          call poly_resolve(px, py, poff(i), poff(i + 1) - 1, craw(i), ori(i), R(k), cons)
          resolved(k) = .not. cons
       end do
       !$omp end parallel do
       do k = 1, nfl
          i = flist(k)
          if (resolved(k)) then
             cnt(i) = R(k)%n
          else
             rid(i) = 0; call free_set(R(k))
          end if
       end do
    end if
    off(1) = 0
    do i = 1, npoly
       off(i + 1) = off(i) + cnt(i)
    end do
    tot = off(npoly + 1)
    call alloc_set(E, tot)
    !$omp parallel do schedule(dynamic, 1024) private(k, m)
    do i = 1, npoly
       if (cnt(i) <= 0) cycle
       if (rid(i) > 0) then
          k = rid(i)
          do m = 1, cnt(i)
             E%x1(off(i) + m) = R(k)%x1(m); E%y1(off(i) + m) = R(k)%y1(m)
             E%x2(off(i) + m) = R(k)%x2(m); E%y2(off(i) + m) = R(k)%y2(m); E%w(off(i) + m) = R(k)%w(m)
          end do
       else
          call poly_emit(px, py, poff(i), poff(i + 1) - 1, ori(i), off(i), E)
       end if
    end do
    !$omp end parallel do
  end subroutine TrapBuildEdges

  !> .true.: TrapBuildEdges takes the edges of the polygon px(a:b), py(a:b) as they are, because it does not touch
  !> itself or its windings are right all the same.
  logical function TrapPolygonPlain(px, py, a, b) result(plain)
    integer(int64), intent(in) :: px(:), py(:), a, b
    type(FragSet) :: R
    integer(int64) :: cnt, craw
    integer(int32) :: ori
    integer :: st
    plain = .true.
    call poly_scan(px, py, a, b, cnt, ori, st, craw)
    if (st /= 0 .or. craw < 3) return
    if (.not. poly_contact(px, py, a, b, craw)) return
    call poly_resolve(px, py, a, b, craw, ori, R, plain)
  end function TrapPolygonPlain

  !> Count the non-degenerate edges of one polygon and its orientation (+1 ccw, -1 cw, 0 flat).
  !> cnt and ori are 0 for a polygon with net area 0 or fewer than 3 edges; craw is the edge
  !> count before that rule (a self-intersecting polygon can have net area 0).
  subroutine poly_scan(px, py, a, b, cnt, ori, status, craw)
    integer(int64), intent(in) :: px(:), py(:), a, b
    integer(int64), intent(out) :: cnt
    integer(int32), intent(out) :: ori
    integer, intent(out) :: status
    integer(int64), intent(out) :: craw
    type(i128) :: acc
    integer(int64) :: j, k
    cnt = 0; ori = 0; status = 0; craw = 0
    if (b - a + 1 < 3) return
    acc = i128_from_int64(0_int64)
    do j = a, b
       if (abs(px(j)) > K_SAFE_COORD .or. abs(py(j)) > K_SAFE_COORD) then
          status = 2; return
       end if
       k = j + 1
       if (k > b) k = a
       if (px(j) /= px(k) .or. py(j) /= py(k)) cnt = cnt + 1
       acc = i128_add(acc, i128_from_int64(px(j)*py(k) - px(k)*py(j)))
    end do
    craw = cnt
    ori = i128_sign(acc)
    if (ori == 0 .or. cnt < 3) then
       cnt = 0; ori = 0
    end if
  end subroutine poly_scan

  !> Does the polygon touch itself? .true. when two non-adjacent edges have a common point, or
  !> two adjacent edges overlap (a fold back). Exact. m = number of non-degenerate edges.
  !> Small polygons test all pairs; large ones refine their bounding box (contact_region).
  logical function poly_contact(px, py, a, b, m) result(touch)
    integer(int64), intent(in) :: px(:), py(:), a, b, m
    integer(int64), allocatable :: vx(:), vy(:)
    integer(int64) :: j, k, nv, p, budget
    type(Region) :: r
    touch = .false.
    allocate(vx(m + 1), vy(m + 1))
    nv = 0
    do j = a, b
       k = j + 1
       if (k > b) k = a
       if (px(j) == px(k) .and. py(j) == py(k)) cycle
       nv = nv + 1; vx(nv) = px(j); vy(nv) = py(j)
    end do
    if (nv < 3) return
    vx(nv + 1) = vx(1); vy(nv + 1) = vy(1)
    ! folds: adjacent edges j, j+1 collinear and opposite
    do j = 1, nv
       k = j + 1; if (k > nv) k = 1
       p = k + 1; if (p > nv) p = 1
       if (orient2d(vx(j), vy(j), vx(k), vy(k), vx(p), vy(p)) == 0) then
          ! collinear: opposite directions iff one non-zero component product is negative
          if (vx(k) /= vx(j)) then
             if ((vx(k) - vx(j))*(vx(p) - vx(k)) < 0) touch = .true.
          else
             if ((vy(k) - vy(j))*(vy(p) - vy(k)) < 0) touch = .true.
          end if
          if (touch) return
       end if
    end do
    if (nv <= 32) then
       do j = 1, nv - 2
          do k = j + 2, nv
             if (j == 1 .and. k == nv) cycle
             if (edges_meet(vx, vy, j, k)) then
                touch = .true.; return
             end if
          end do
       end do
       return
    end if
    ! larger ones: k-d refinement of the bounding box
    r = Region(minval(vx), maxval(vx), minval(vy), maxval(vy))
    budget = 200*nv                                 ! item visits
    touch = contact_region(vx, vy, nv, [(j, j = 1, nv)], nv, r, budget)
  end function poly_contact

  !> May two non-adjacent edges among list(1:n) of the closed polygon vx, vy (nv edges) meet? Exact
  !> until the budget is used up, then .true.: poly_resolve finds out and leaves a simple polygon
  !> as it is.
  recursive logical function contact_region(vx, vy, nv, list, n, r, budget) result(touch)
    integer(int64), intent(in) :: vx(:), vy(:), nv, list(:), n
    type(Region), intent(in) :: r
    integer(int64), intent(inout) :: budget
    integer(int64), allocatable :: ext(:, :), sub(:)
    integer(int64) :: at, m, p, q, i, j
    integer :: axis, k
    type(Region) :: half(2)
    touch = .false.
    if (n < 2) return
    touch = budget < 0
    if (touch) return
    if (n > K_REGION_LEAF) then
       allocate(ext(4, n))
       do p = 1, n
          i = list(p)
          if (vy(i) <= vy(i + 1)) then
             ext(:, p) = SegmentExtent(vx(i), vy(i), vx(i + 1), vy(i + 1), r)
          else
             ext(:, p) = SegmentExtent(vx(i + 1), vy(i + 1), vx(i), vy(i), r)
          end if
       end do
       call RegionPlan(ext, n, r, axis, at)
       budget = budget - n
       if (axis /= 0) then
          call RegionHalves(r, axis, at, half(1), half(2))
          do k = 1, 2
             call RegionPack(ext, list, n, half(k), sub, m)
             touch = contact_region(vx, vy, nv, sub, m, half(k), budget)
             if (touch) return
             deallocate(sub)
          end do
          return
       end if
    end if
    do p = 1, n - 1
       i = list(p)
       do q = p + 1, n
          j = list(q)
          if (abs(j - i) == 1 .or. abs(j - i) == nv - 1) cycle     ! adjacent (folds done by the caller)
          if (max(vx(j), vx(j + 1)) < min(vx(i), vx(i + 1))) cycle
          if (min(vx(j), vx(j + 1)) > max(vx(i), vx(i + 1))) cycle
          if (max(vy(j), vy(j + 1)) < min(vy(i), vy(i + 1))) cycle
          if (min(vy(j), vy(j + 1)) > max(vy(i), vy(i + 1))) cycle
          touch = edges_meet(vx, vy, min(j, i), max(j, i))
          if (touch) return
       end do
       budget = budget - n/4
       if (budget < 0) exit
    end do
    if (budget < 0) touch = .true.
  end function contact_region

  !> Do the closed polygon edges i1 and i2 (vertex arrays closed by vx(nv+1) = vx(1)) meet?
  logical function edges_meet(vx, vy, i1, i2)
    integer(int64), intent(in) :: vx(:), vy(:), i1, i2
    edges_meet = seg_intersect_kind(vx(i1), vy(i1), vx(i1 + 1), vy(i1 + 1), &
                                    vx(i2), vy(i2), vx(i2 + 1), vy(i2 + 1)) /= K_SEG_NONE
  end function edges_meet

  !> Check / resolve one self-contact polygon (see TrapBuildEdges). s = sign of its net area.
  !> consistent = .true.: its winding only takes the values {0, s}; R is left empty.
  !> Otherwise R = the resolved boundary (fragments, winding +-1 on the nonzero region's
  !> boundary, horizontal fragments with 0), in TrapBuildEdges' edge convention.
  subroutine poly_resolve(px, py, a, b, m, s, R, consistent)
    integer(int64), intent(in) :: px(:), py(:), a, b, m
    integer(int32), intent(in) :: s
    type(FragSet), intent(inout) :: R
    logical, intent(out) :: consistent
    type(FragSet) :: E1, F1
    type(TrapMergeStats) :: st1
    integer(int64), allocatable :: wl(:), nw(:)
    integer(int64) :: i, j, n
    call alloc_set(E1, m)
    call poly_emit(px, py, a, b, 1_int32, 0_int64, E1)    ! natural orientation
    call TrapSnapRound(E1, F1, st1, cpu_only=.true.)
    call free_set(E1)
    n = F1%n
    allocate(wl(max(n, 1_int64)), nw(max(n, 1_int64)))
    call left_windings(F1, wl)
    consistent = .true.
    do i = 1, n                                     ! every winding value in {0, s}?
       if (F1%y1(i) == F1%y2(i)) cycle
       if (wl(i) /= 0 .and. (s == 0 .or. wl(i) /= s)) consistent = .false.
       if (wl(i) + F1%w(i) /= 0 .and. (s == 0 .or. wl(i) + F1%w(i) /= s)) consistent = .false.
    end do
    if (consistent) then
       call free_set(F1); return
    end if
    j = 0
    do i = 1, n
       if (F1%y1(i) == F1%y2(i)) then
          nw(i) = 0; j = j + 1
       else
          nw(i) = merge(1_int64, 0_int64, wl(i) + F1%w(i) /= 0) - merge(1_int64, 0_int64, wl(i) /= 0)
          if (nw(i) /= 0) j = j + 1
       end if
    end do
    call alloc_set(R, j)
    j = 0
    do i = 1, n
       if (F1%y1(i) /= F1%y2(i) .and. nw(i) == 0) cycle
       j = j + 1
       R%x1(j) = F1%x1(i); R%y1(j) = F1%y1(i); R%x2(j) = F1%x2(i); R%y2(j) = F1%y2(i); R%w(j) = nw(i)
    end do
    call free_set(F1)
  end subroutine poly_resolve

  !> wl(i) = sum of the windings of the fragments left of fragment i at its middle row (0 for a
  !> horizontal one). The fragments meet only at their ends (snap rounded), so their left-to-right
  !> order never changes: a sweep in y keeps the ones that span the row in a treap with subtree
  !> sums. O(n log n).
  subroutine left_windings(F, wl)
    type(FragSet), intent(in) :: F
    integer(int64), intent(out) :: wl(:)
    integer(int64), allocatable :: key(:), ev(:), prio(:), tot(:), up(:), child(:, :)
    integer(int64) :: i, j, k, m, n, root, node
    integer :: side
    n = F%n
    wl = 0
    allocate(key(3*n), ev(3*n), prio(n), tot(0:n), up(n), child(2, n))
    m = 0
    do i = 1, n
       if (F%y1(i) == F%y2(i)) cycle
       ! order at one row: leave (0), enter (1), ask (2); a fragment spans [y1, y2)
       key(m + 1) = 3*(2*F%y2(i) + 2*KB); ev(m + 1) = 3*i
       key(m + 2) = 3*(2*F%y1(i) + 2*KB) + 1; ev(m + 2) = 3*i + 1
       key(m + 3) = 3*(F%y1(i) + F%y2(i) + 2*KB) + 2; ev(m + 3) = 3*i + 2
       m = m + 3
       prio(i) = mix64(i)
    end do
    call radix_sort_pairs(key, ev, m)
    root = 0; tot(0) = 0
    do k = 1, m
       i = ev(k) / 3
       select case (mod(ev(k), 3_int64))
       case (0)                                         ! leave: rotate down to a leaf, cut it off
          do
             if (child(1, i) == 0 .and. child(2, i) == 0) exit
             if (child(1, i) == 0) then
                call rotate_up(child(2, i))
             else if (child(2, i) == 0) then
                call rotate_up(child(1, i))
             else
                call rotate_up(merge(child(1, i), child(2, i), prio(child(1, i)) > prio(child(2, i))))
             end if
          end do
          node = up(i)
          if (node == 0) then
             root = 0
          else
             where (child(:, node) == i) child(:, node) = 0
             do while (node /= 0)
                tot(node) = tot(node) - F%w(i); node = up(node)
             end do
          end if
       case (1)                                         ! enter
          child(:, i) = 0; tot(i) = F%w(i); up(i) = 0
          if (root == 0) then
             root = i; cycle
          end if
          node = root
          do
             tot(node) = tot(node) + F%w(i)
             side = merge(1, 2, enters_left_of(F, i, node))
             if (child(side, node) == 0) exit
             node = child(side, node)
          end do
          child(side, node) = i; up(i) = node
          do
             if (up(i) == 0) exit
             if (prio(up(i)) >= prio(i)) exit
             call rotate_up(i)
          end do
       case (2)                                         ! ask: sum of everything before i
          wl(i) = tot(child(1, i)); j = i; node = up(i)
          do while (node /= 0)
             if (child(2, node) == j) wl(i) = wl(i) + F%w(node) + tot(child(1, node))
             j = node; node = up(node)
          end do
       end select
    end do
  contains
    !> Rotate c above its parent.
    subroutine rotate_up(c)
      integer(int64), value :: c
      integer(int64) :: p, gp, t
      integer :: s
      p = up(c); gp = up(p)
      s = merge(1, 2, child(1, p) == c)
      t = child(3 - s, c)
      child(s, p) = t
      if (t /= 0) up(t) = p
      child(3 - s, c) = p; up(p) = c; up(c) = gp
      if (gp == 0) then
         root = c
      else
         where (child(:, gp) == p) child(:, gp) = c
      end if
      tot(c) = tot(p)
      tot(p) = F%w(p) + tot(child(1, p)) + tot(child(2, p))
    end subroutine rotate_up
  end subroutine left_windings

  !> Is fragment i, which starts at its row y1, left of fragment j, which spans that row? When it
  !> starts on j the directions decide.
  pure logical function enters_left_of(F, i, j) result(left)
    type(FragSet), intent(in) :: F
    integer(int64), intent(in) :: i, j
    integer(int64) :: dxi, dyi, dxj, dyj
    integer(int32) :: c
    dxi = F%x2(i) - F%x1(i); dyi = F%y2(i) - F%y1(i)
    dxj = F%x2(j) - F%x1(j); dyj = F%y2(j) - F%y1(j)
    c = i128_cmp_prod(F%x1(i) - F%x1(j), dyj, F%y1(i) - F%y1(j), dxj)
    if (c == 0) c = i128_cmp_prod(dxi, dyj, dxj, dyi)
    left = c < 0
  end function enters_left_of

  subroutine poly_emit(px, py, a, b, ori, off, E)
    integer(int64), intent(in) :: px(:), py(:), a, b, off
    integer(int32), intent(in) :: ori
    type(FragSet), intent(inout) :: E
    integer(int64) :: j, k, m
    m = off
    do j = a, b
       k = j + 1
       if (k > b) k = a
       if (px(j) == px(k) .and. py(j) == py(k)) cycle
       m = m + 1
       if (py(j) == py(k)) then
          E%x1(m) = min(px(j), px(k)); E%x2(m) = max(px(j), px(k))
          E%y1(m) = py(j); E%y2(m) = py(j); E%w(m) = 0
       else if (py(k) < py(j)) then              ! downwards: region on the right (ccw)
          E%x1(m) = px(k); E%y1(m) = py(k); E%x2(m) = px(j); E%y2(m) = py(j)
          E%w(m) = ori
       else
          E%x1(m) = px(j); E%y1(m) = py(j); E%x2(m) = px(k); E%y2(m) = py(k)
          E%w(m) = -ori
       end if
    end do
  end subroutine poly_emit

  ! ======================================================================= 2. snap rounding

  pure integer(int64) function cell_x(g, x)
    type(CellGrid), intent(in) :: g
    integer(int64), intent(in) :: x
    cell_x = min(max((x - g%gx0) / g%s, 0_int64), g%ncx - 1)
  end function cell_x

  pure integer(int64) function cell_y(g, y)
    type(CellGrid), intent(in) :: g
    integer(int64), intent(in) :: y
    cell_y = min(max((y - g%gy0) / g%s, 0_int64), g%ncy - 1)
  end function cell_y

  !> Cells along edge (x1,y1)-(x2,y2) (y1 <= y2), with a margin of 2 dbu, so that the edge is
  !> registered in the cell of every point within 1 dbu of it. Counts them (store = .false.)
  !> or writes the cell ids to cells(base+1:).
  subroutine edge_cells(g, x1, y1, x2, y2, cnt, store, cells, base)
    type(CellGrid), intent(in) :: g
    integer(int64), intent(in) :: x1, y1, x2, y2
    integer(int64), intent(out) :: cnt
    logical, intent(in) :: store
    integer(int64), intent(inout) :: cells(:)
    integer(int64), intent(in) :: base
    integer(int64) :: cy, cy0, cy1, cx, cx0, cx1, yb0, yb1, ya, yb, xa, xb
    real(real64) :: ra, rb, slope
    cnt = 0
    cy0 = cell_y(g, y1 - 2); cy1 = cell_y(g, y2 + 2)
    if (y1 /= y2) slope = real(x2 - x1, real64) / real(y2 - y1, real64)
    do cy = cy0, cy1
       if (y1 == y2) then
          xa = min(x1, x2) - 2; xb = max(x1, x2) + 2
       else
          yb0 = g%gy0 + cy*g%s - 2; yb1 = g%gy0 + (cy + 1)*g%s + 2
          ya = max(yb0, y1); yb = min(yb1, y2)
          if (ya > yb) cycle
          ra = real(x1, real64) + real(ya - y1, real64)*slope
          rb = real(x1, real64) + real(yb - y1, real64)*slope
          xa = floor(min(ra, rb), int64) - 2; xb = ceiling(max(ra, rb), int64) + 2
       end if
       cx0 = cell_x(g, xa); cx1 = cell_x(g, xb)
       do cx = cx0, cx1
          cnt = cnt + 1
          if (store) cells(base + cnt) = cy*g%ncx + cx
       end do
    end do
  end subroutine edge_cells

  !> Unique keys of a sorted key array: ukey(1:nu), ustart(1:nu+1) (positions).
  subroutine run_starts(key, n, ukey, ustart, nu)
    integer(int64), intent(in) :: key(:), n
    integer(int64), allocatable, intent(out) :: ukey(:), ustart(:)
    integer(int64), intent(out) :: nu
    integer(int64) :: i
    nu = 0
    do i = 1, n
       if (i == 1) then
          nu = nu + 1
       else if (key(i) /= key(i - 1)) then
          nu = nu + 1
       end if
    end do
    allocate(ukey(max(nu, 1_int64)), ustart(nu + 1))
    nu = 0
    do i = 1, n
       if (i > 1) then
          if (key(i) == key(i - 1)) cycle
       end if
       nu = nu + 1
       ukey(nu) = key(i); ustart(nu) = i
    end do
    ustart(nu + 1) = n + 1
  end subroutine run_starts

  !> One candidate pair (a, b) of the grid cell `own` in the crossings phase of TrapSnapRound,
  !> shared by the CPU loop and the GPU kernels so both make exactly the same decisions.
  !> r = 0: rejected by the bounding boxes; 1: tested, no proper crossing owned by `own`;
  !> 2 / 3: a proper crossing whose floor lies in cell `own` (3 if it is not a lattice point),
  !> key = its hot pixel (rounded half up), packed (y + KB)*K31 + (x + KB).
  !> Integer / i128 arithmetic only (exact on host and device).
  pure subroutine cross_pair(ax1, ay1, ax2, ay2, bx1, by1, bx2, by2, gs, gx0, gy0, ncx, ncy, own, &
                             r, key)
    !$omp declare target
    integer(int64), intent(in) :: ax1, ay1, ax2, ay2, bx1, by1, bx2, by2
    integer(int64), intent(in) :: gs, gx0, gy0, ncx, ncy, own
    integer, intent(out) :: r
    integer(int64), intent(out) :: key
    integer(int64) :: fx, fy, cx, cy, row
    call cross_point(ax1, ay1, ax2, ay2, bx1, by1, bx2, by2, r, fx, fy, row, key)
    if (r < 2) return
    cx = min(max((fx - gx0) / gs, 0_int64), ncx - 1)        ! cell_x / cell_y
    cy = min(max((fy - gy0) / gs, 0_int64), ncy - 1)
    if (cy*ncx + cx /= own) then
       r = 1; key = 0
    end if
  end subroutine cross_pair

  !> cut_collinear for the edges marked in crowd, the others after them as they are.
  subroutine cut_crowded(E, crowd, C, cut)
    type(FragSet), intent(in) :: E
    logical, intent(in) :: crowd(:)
    type(FragSet), intent(inout) :: C
    logical, intent(out) :: cut
    type(FragSet) :: S, T
    integer(int64) :: i, m
    m = count(crowd, kind=int64)
    call alloc_set(S, m)
    m = 0
    do i = 1, E%n
       if (crowd(i)) call copy(E, i, S, m)
    end do
    call cut_collinear(S, T, cut)
    if (.not. cut) return
    call alloc_set(C, T%n + E%n - S%n)
    m = 0
    do i = 1, T%n
       call copy(T, i, C, m)
    end do
    do i = 1, E%n
       if (.not. crowd(i)) call copy(E, i, C, m)
    end do
  contains
    subroutine copy(A, k, B, m)
      type(FragSet), intent(in) :: A
      integer(int64), intent(in) :: k
      type(FragSet), intent(inout) :: B
      integer(int64), intent(inout) :: m
      m = m + 1
      B%x1(m) = A%x1(k); B%y1(m) = A%y1(k); B%x2(m) = A%x2(k); B%y2(m) = A%y2(k); B%w(m) = A%w(k)
    end subroutine copy
  end subroutine cut_crowded

  !> Edges that overlap on one line, cut at each other's ends into pieces that are disjoint or
  !> identical, identical pieces merged (windings added; pieces with winding 0 are kept, their ends
  !> and crossings still make hot pixels). The ends are hot pixels of the line anyway, so the snap
  !> rounded fragments do not change, but each is made once. cut = .false. (C empty): no more than K_DEEP
  !> edges overlap anywhere, not worth a cut.
  subroutine cut_collinear(E, C, cut)
    type(FragSet), intent(in) :: E
    type(FragSet), intent(inout) :: C
    logical, intent(out) :: cut
    integer(int64), allocatable :: lk(:, :), key(:), wt(:), id(:), ukey(:), ustart(:)
    integer(int32), allocatable :: ord(:)
    integer(int64) :: i, j, m, a, b, n, w, u, nu
    integer :: pass
    n = E%n; cut = .false.
    if (2*n >= I32LIM) return
    allocate(lk(6, 2*n), key(2*n), ord(2*n), wt(2*n), id(2*n))
    !$omp parallel do schedule(static)
    do i = 1, n                                                 ! i: start of edge i, n + i: its end
       call line_key(E, i, lk(1, i), lk(2, i), lk(3, i))
       lk(1:3, n + i) = lk(1:3, i)
       if (E%y1(i) == E%y2(i)) then                             ! 4: position along the line
          lk(4, i) = min(E%x1(i), E%x2(i)); lk(4, n + i) = max(E%x1(i), E%x2(i))
       else
          lk(4, i) = E%y1(i); lk(4, n + i) = E%y2(i)
       end if
       lk(5, i) = 1; lk(5, n + i) = 0; lk(6, i) = 0; lk(6, n + i) = 0      ! 5: ends before starts
       wt(i) = E%w(i); wt(n + i) = -E%w(i)
       key(i) = shiftr(mix64(mix64(mix64(lk(1, i)) + lk(2, i)) + lk(3, i)), 1); key(n + i) = key(i)
       ord(i) = int(i, int32); ord(n + i) = int(n + i, int32)
       id(i) = i; id(n + i) = n + i
    end do
    !$omp end parallel do
    call CompactSortPairs(key, ord, 2*n)
    call run_starts(key, 2*n, ukey, ustart, nu)
    !$omp parallel do schedule(dynamic, 1024)
    do u = 1, nu
       if (ustart(u + 1) - ustart(u) > 2) call sort_group(lk, id, id, ord(ustart(u):ustart(u + 1) - 1))
    end do
    !$omp end parallel do
    do pass = 1, 2                                              ! count, then write
       m = 0; b = 0; w = 0                                      ! pieces, open edges, their winding
       a = ord(1)
       do i = 1, 2*n
          j = ord(i)
          if (b > 0 .and. lk(4, j) > lk(4, a)) then             ! an open edge: j is on the line of a
             m = m + 1
             if (pass == 2) call put_piece(m, merge(a, a - n, a <= n), lk(4, a), lk(4, j), w)
          end if
          b = b + merge(1, -1, j <= n); w = w + wt(j)
          if (b > K_DEEP) cut = .true.
          a = j
       end do
       if (.not. cut) return
       if (pass == 1) call alloc_set(C, m)
    end do
  contains
    !> Piece m = the part [ta, tb] of the line of edge k.
    subroutine put_piece(m, k, ta, tb, w)
      integer(int64), intent(in) :: m, k, ta, tb, w
      C%w(m) = w
      if (lk(2, k) == 0) then
         C%x1(m) = ta; C%x2(m) = tb; C%y1(m) = E%y1(k); C%y2(m) = E%y1(k)
      else
         C%y1(m) = ta; C%x1(m) = x_at(k, ta)
         C%y2(m) = tb; C%x2(m) = x_at(k, tb)
      end if
    end subroutine put_piece

    !> x of the lattice point of edge k's line on row y (an end of an edge on it).
    integer(int64) function x_at(k, y)
      integer(int64), intent(in) :: k, y
      x_at = E%x1(k) + ((y - E%y1(k))/lk(2, k))*lk(1, k)
    end function x_at
  end subroutine cut_collinear

  subroutine crowded_cell(E, g, u, reg, cell)
    type(FragSet), intent(in) :: E
    type(CellGrid), intent(in) :: g
    integer(int64), intent(in) :: u
    integer(int32), intent(in) :: reg(:)
    type(SlabCell), intent(inout) :: cell
    call SlabInit(cell, E%x1, E%y1, E%x2, E%y2, reg, g%gx0 + mod(u, g%ncx)*g%s, g%gy0 + (u/g%ncx)*g%s, g%s)
  end subroutine crowded_cell

  !> Where TrapSnapRound runs: 0 CPU, 1 GPU chain, 2 both (check mode, every phase compared).
  !> MAGPARSER_TRAP_GPU=0 forces the CPU, =1 forces the GPU (any size, also inside a host
  !> parallel region); unset: GPU when the edge count is at least MAGPARSER_TRAP_GPU_MIN
  !> (default 500000; measured crossover on the GB10, docs/perf/perf_p1.md) and not inside a parallel region.
  !> MAGPARSER_TRAP_GPU_CHECK=1 runs both and compares. Always 0 without an offload build,
  !> without a device, or with OMP_TARGET_OFFLOAD=DISABLED.
  integer function trap_gpu_mode(nedges) result(mode)
    integer(int64), intent(in) :: nedges
    mode = 0
#if defined(MAGPARSER_OFFLOAD)
    block
      character(len=32) :: v
      integer :: ln, ios
      integer(int64) :: wmin
      if (omp_get_num_devices() <= 0) return
      call get_environment_variable('OMP_TARGET_OFFLOAD', v, ln, ios)
      if (ios == 0 .and. ln > 0) then
         if (trim(v) == 'DISABLED' .or. trim(v) == 'disabled') return
      end if
      call get_environment_variable('MAGPARSER_TRAP_GPU', v, ln, ios)
      if (ios == 0 .and. ln > 0) then
         if (trim(v) == '0') return
      end if
      call get_environment_variable('MAGPARSER_TRAP_GPU_CHECK', v, ln, ios)
      if (ios == 0 .and. ln > 0) then
         if (trim(v) /= '0') then
            mode = 2; return
         end if
      end if
      call get_environment_variable('MAGPARSER_TRAP_GPU', v, ln, ios)
      if (ios == 0 .and. ln > 0) then
         if (trim(v) == '1') then
            mode = 1; return
         end if
      end if
      if (omp_in_parallel()) return
      wmin = 500000_int64
      call get_environment_variable('MAGPARSER_TRAP_GPU_MIN', v, ln, ios)
      if (ios == 0 .and. ln > 0) then
         read(v, *, iostat=ios) wmin
         if (ios /= 0) wmin = 500000_int64
      end if
      if (nedges >= wmin) mode = 1
    end block
#else
    if (nedges < 0) mode = 0      ! (argument unused without offload)
#endif
  end function trap_gpu_mode

  logical function trap_gpu_profile()
    character(len=16) :: v
    integer :: ln, ios
    trap_gpu_profile = .false.
    call get_environment_variable('MAGPARSER_TRAP_GPU_PROFILE', v, ln, ios)
    if (ios == 0 .and. ln > 0) trap_gpu_profile = trim(v) /= '0'
  end function trap_gpu_profile

  !> Bits needed for the non-negative key k (radix sort end bit).
  pure integer function key_bits(k) result(b)
    integer(int64), intent(in) :: k
    if (k <= 1_int64) then
       b = 1
    else
       b = min(63, 64 - leadz(k))
    end if
  end function key_bits

  !> floor(a / b) for b > 0 (exact; host and device).
  pure integer(int64) function fdiv(a, b) result(q)
    !$omp declare target
    integer(int64), intent(in) :: a, b
    q = a / b
    if (mod(a, b) /= 0 .and. a < 0) q = q - 1
  end function fdiv

  !> Exact reject filter for pixel_hits_segment (GPU hits kernels): .true. when the line through
  !> (ax,ay)-(bx,by) misses the closed unit square around (px,py), so the segment cannot hit
  !> the pixel. The line value L = dx*(y-ay) - dy*(x-ax) at the four corners is
  !> S +- dx/2 +- dy/2 (S at the centre): all corners strictly on one side iff
  !> |2S| > |dx| + |dy|. Int64 only, used only when every factor is below 2**30 (|2S| < 2**63);
  !> otherwise .false. (no decision, pixel_hits_segment decides).
  pure logical function pix_line_miss(px, py, ax, ay, bx, by) result(miss)
    !$omp declare target
    integer(int64), intent(in) :: px, py, ax, ay, bx, by
    integer(int64), parameter :: LIM = 1073741824_int64
    integer(int64) :: dx, dy, ux, uy, s
    miss = .false.
    dx = bx - ax; dy = by - ay; ux = px - ax; uy = py - ay
    if (abs(dx) >= LIM .or. abs(dy) >= LIM .or. abs(ux) >= LIM .or. abs(uy) >= LIM) return
    s = dx*uy - dy*ux
    miss = 2*abs(s) > abs(dx) + abs(dy)
  end function pix_line_miss

#if defined(MAGPARSER_OFFLOAD)
  !> GPU snap rounding chain (ANYANGLE_PLAN G1): the whole of TrapSnapRound on the device, with
  !> the same result as the CPU path (exact integer / i128 arithmetic, stable radix sorts):
  !>  grid    registrations counted, scanned and filled by OpenMP target kernels (the cell walk of
  !>          edge_cells), sorted by cell with CUB (trap_gpu_sort_u64_i32), runs on the device;
  !>  cross   one work item per registration (cross_pair, declare target), two passes (count +
  !>          first key; slots by an atomic counter); seam pixels counted / scanned / filled;
  !>          all keys (vertices, crossings, seam) are written into one device array;
  !>  hot     CUB sort + unique + band window, pixel cells sorted with the pixel index, runs;
  !>  hits    per registration: the hot pixels of its cell (pixel_hits_segment), count / scan /
  !>          fill, CUB sort;
  !>  frag    chains and identical-fragment merge in CUDA (trap_gpu_frag_fill, exact
  !>          lexicographic sort instead of the CPU hash), survivors compacted and copied home.
  !> Only E goes to the device and only F comes back (plus scalars), except in check mode
  !> (cap present), where every intermediate is copied home for comparison.
  !> nvfortran 26.1 caveat: conditional array stores in target loops are written as
  !> "if (...) cycle; j = j + 1; a(base + j) = v", the only form verified so far (other
  !> equivalent forms silently dropped stores); no shiftl/shiftr in device code. Rerun
  !> MAGPARSER_TRAP_GPU_CHECK=1 after any change here.
  !> rc: 0 ok; > 0 device failure (nothing of F is valid, the caller runs the CPU path).
  subroutine prep_i64_buf(a, n)
    integer(int64), intent(in) :: n
    integer(int64), intent(in), target :: a(*)
    if (n > 0_int64) call DevicePrepare(c_loc(a(1)), int(n, c_size_t) * 8_c_size_t)
  end subroutine prep_i64_buf

  subroutine prep_i32_buf(a, n)
    integer(int64), intent(in) :: n
    integer(int32), intent(in), target :: a(*)
    if (n > 0_int64) call DevicePrepare(c_loc(a(1)), int(n, c_size_t) * 4_c_size_t)
  end subroutine prep_i32_buf

  subroutine snap_gpu_chain(n, x1, y1, x2, y2, w, gs, gx0, gy0, ncx, ncy, sg, wlo, whi, windowed, &
                            F, st, rc, cap)
    integer(int64), intent(in) :: n, gs, gx0, gy0, ncx, ncy, sg, wlo, whi
    integer(int64), intent(in), target :: x1(n), y1(n), x2(n), y2(n), w(n)
    logical, intent(in) :: windowed
    type(FragSet), intent(inout) :: F
    type(TrapMergeStats), intent(inout) :: st
    integer, intent(out) :: rc
    type(SnapCapture), intent(inout), optional :: cap
    integer(int64), allocatable, target :: e4(:,:), nreg(:), roff(:), rkey(:), ucell(:), ustart(:), k1(:)
    integer(int64), allocatable, target :: cnt(:), coff(:)
    integer(int64), allocatable, target :: nsm(:), soff(:), hk(:), hpx(:), hpy(:), hck(:), hcell(:), hstart(:)
    integer(int64), allocatable, target :: hlo(:), hhi(:), cntp(:), hoffp(:), hits(:), hoff(:), foff(:)
    integer(int64), allocatable, target :: gx1(:), gy1(:), gx2(:), gy2(:), gw(:), keep(:), pos(:)
    integer(int32), allocatable, target :: rval(:), pu(:), hval(:)
    integer(int64) :: i, j, c, cy, cy0, cy1, cx, cx0, cx1, yb0, yb1, ya, yb, xa, xb, base
    integer(int64) :: nr, nu, maxc, nc, nc_scan, ni, np, nseam, nhot0, nhot, nhu, nh, nf, m, off, la, lb
    integer(int64) :: p, q, u, ea, eb, qe, own, key, c8, lo, hi, mid, h, ks, ksn, ksd, kq, kr, hx, mm, klo, khi
    integer :: r, cc
    integer(c_int32_t) :: crc
    real(real64) :: ra, rb, slope, t0, t1, tt(6)
    logical :: prof

    rc = 0; crc = 0
    prof = trap_gpu_profile()
    t0 = omp_get_wtime(); tt = 0
    nr = 0; nu = 0; maxc = 0; nc = 0; nc_scan = 0; ni = 0; np = 0; nseam = 0; nhot = 0; nhu = 0; nh = 0
    nf = 0; m = 0

    if (.not. sr_gpu_fits(n * 11_int64 * 8_int64)) then
       rc = 99; return
    end if
    ! ---- grid: registrations, sorted by cell
    allocate(e4(4, n), nreg(n), roff(n))
    call prep_i64_buf(x1, n); call prep_i64_buf(y1, n); call prep_i64_buf(x2, n)
    call prep_i64_buf(y2, n); call prep_i64_buf(w, n)
    call prep_i64_buf(e4, 4_int64 * n); call prep_i64_buf(nreg, n); call prep_i64_buf(roff, n)
    !$omp target enter data map(to: x1, y1, x2, y2, w) map(alloc: e4, nreg, roff)
    t1 = omp_get_wtime(); tt(1) = t1 - t0
    !$omp target teams distribute parallel do private(c, cy, cy0, cy1, cx0, cx1, yb0, yb1, ya, yb, xa, xb, &
    !$omp& ra, rb, slope)
    do i = 1, n
       e4(1, i) = x1(i); e4(2, i) = y1(i); e4(3, i) = x2(i); e4(4, i) = y2(i)
       c = 0
       cy0 = min(max((y1(i) - 2 - gy0) / gs, 0_int64), ncy - 1)
       cy1 = min(max((y2(i) + 2 - gy0) / gs, 0_int64), ncy - 1)
       slope = 0
       if (y1(i) /= y2(i)) slope = real(x2(i) - x1(i), real64) / real(y2(i) - y1(i), real64)
       do cy = cy0, cy1
          if (y1(i) == y2(i)) then
             xa = min(x1(i), x2(i)) - 2; xb = max(x1(i), x2(i)) + 2
          else
             yb0 = gy0 + cy*gs - 2; yb1 = gy0 + (cy + 1)*gs + 2
             ya = max(yb0, y1(i)); yb = min(yb1, y2(i))
             if (ya > yb) cycle
             ra = real(x1(i), real64) + real(ya - y1(i), real64)*slope
             rb = real(x1(i), real64) + real(yb - y1(i), real64)*slope
             xa = floor(min(ra, rb), int64) - 2; xb = ceiling(max(ra, rb), int64) + 2
          end if
          cx0 = min(max((xa - gx0) / gs, 0_int64), ncx - 1)
          cx1 = min(max((xb - gx0) / gs, 0_int64), ncx - 1)
          c = c + (cx1 - cx0 + 1)
       end do
       nreg(i) = c
    end do
    !$omp end target teams distribute parallel do
    !$omp target data use_device_addr(nreg, roff)
    crc = trap_gpu_scan_i64(c_loc(nreg(1)), c_loc(roff(1)), n, nr)
    !$omp end target data
    if (crc /= 0) then
       rc = 1; goto 900
    end if
    !$omp target exit data map(delete: nreg)
    deallocate(nreg)
    if (.not. sr_gpu_fits(max(nr, 1_int64) * 32_int64)) then
       rc = 99; goto 900
    end if
    allocate(rkey(max(nr, 1_int64)), rval(max(nr, 1_int64)))
    call prep_i64_buf(rkey, max(nr, 1_int64)); call prep_i32_buf(rval, max(nr, 1_int64))
    !$omp target enter data map(alloc: rkey, rval)
    !$omp target teams distribute parallel do private(c, cy, cy0, cy1, cx, cx0, cx1, yb0, yb1, ya, yb, xa, &
    !$omp& xb, ra, rb, slope, base)
    do i = 1, n
       base = roff(i)
       c = 0
       cy0 = min(max((y1(i) - 2 - gy0) / gs, 0_int64), ncy - 1)
       cy1 = min(max((y2(i) + 2 - gy0) / gs, 0_int64), ncy - 1)
       slope = 0
       if (y1(i) /= y2(i)) slope = real(x2(i) - x1(i), real64) / real(y2(i) - y1(i), real64)
       do cy = cy0, cy1
          if (y1(i) == y2(i)) then
             xa = min(x1(i), x2(i)) - 2; xb = max(x1(i), x2(i)) + 2
          else
             yb0 = gy0 + cy*gs - 2; yb1 = gy0 + (cy + 1)*gs + 2
             ya = max(yb0, y1(i)); yb = min(yb1, y2(i))
             if (ya > yb) cycle
             ra = real(x1(i), real64) + real(ya - y1(i), real64)*slope
             rb = real(x1(i), real64) + real(yb - y1(i), real64)*slope
             xa = floor(min(ra, rb), int64) - 2; xb = ceiling(max(ra, rb), int64) + 2
          end if
          cx0 = min(max((xa - gx0) / gs, 0_int64), ncx - 1)
          cx1 = min(max((xb - gx0) / gs, 0_int64), ncx - 1)
          do cx = cx0, cx1
             c = c + 1
             rkey(base + c) = cy*ncx + cx
             rval(base + c) = int(i, int32)
          end do
       end do
    end do
    !$omp end target teams distribute parallel do
    !$omp target exit data map(delete: roff)
    deallocate(roff)
    !$omp target data use_device_addr(rkey, rval)
    crc = trap_gpu_sort_u64_i32(c_loc(rkey(1)), c_loc(rval(1)), nr, int(key_bits(ncx*ncy), c_int32_t))
    !$omp end target data
    if (crc /= 0) then
       rc = 2; goto 900
    end if
    allocate(ucell(max(nr, 1_int64)), ustart(nr + 1))
    call prep_i64_buf(ucell, max(nr, 1_int64)); call prep_i64_buf(ustart, nr + 1)
    !$omp target enter data map(alloc: ucell, ustart)
    !$omp target data use_device_addr(rkey, ucell, ustart)
    crc = trap_gpu_runs(c_loc(rkey(1)), nr, c_loc(ucell(1)), c_loc(ustart(1)), nu, maxc)
    !$omp end target data
    if (crc /= 0) then
       rc = 3; goto 900
    end if
    if (nu >= I32LIM) then
       rc = 13; goto 900
    end if
    ! Crowded cells would go O(maxc**2) on the GPU; hand back to CPU adaptive grid + SlabCrossings.
    if (.not. present(cap) .and. maxc > K_CROWDED) then
       rc = 98; goto 900
    end if
    if (present(cap)) then
       !$omp target update from(rkey, rval)
       cap%nr = nr; cap%nu = nu; cap%maxc = maxc
       cap%rkey = rkey(1:nr); cap%rval = rval(1:nr)
    end if
    !$omp target exit data map(delete: rkey)
    deallocate(rkey)
    st%registrations = nr; st%cells = nu; st%max_cell = maxc
    t1 = omp_get_wtime(); st%t_grid = t1 - t0; t0 = t1

    ! ---- proper crossings (as the CPU loop: each found in the cell containing it)
    if (.not. sr_gpu_fits(max(nr, 1_int64) * 28_int64)) then
       rc = 99; goto 900
    end if
    allocate(pu(max(nr, 1_int64)), cnt(max(nr, 1_int64)), coff(max(nr, 1_int64)), k1(max(nr, 1_int64)))
    call prep_i32_buf(pu, max(nr, 1_int64)); call prep_i64_buf(cnt, max(nr, 1_int64))
    call prep_i64_buf(coff, max(nr, 1_int64)); call prep_i64_buf(k1, max(nr, 1_int64))
    !$omp target enter data map(alloc: pu, cnt, coff, k1)
    !$omp target teams distribute parallel do private(p)
    do u = 1, nu
       do p = ustart(u), ustart(u + 1) - 1
          pu(p) = int(u, int32)
       end do
    end do
    !$omp end target teams distribute parallel do
    !$omp target teams distribute parallel do private(ea, eb, u, qe, own, q, r, key, cc) &
    !$omp& map(tofrom: nc, ni, np) reduction(+:nc, ni, np)
    do p = 1, nr
       ea = rval(p); u = pu(p); own = ucell(u); qe = ustart(u + 1) - 1
       cc = 0
       do q = p + 1, qe
          eb = rval(q)
          call cross_pair(e4(1, ea), e4(2, ea), e4(3, ea), e4(4, ea), &
                          e4(1, eb), e4(2, eb), e4(3, eb), e4(4, eb), &
                          gs, gx0, gy0, ncx, ncy, own, r, key)
          if (r == 0) cycle
          np = np + 1
          if (r == 1) cycle
          nc = nc + 1
          if (r == 3) ni = ni + 1
          cc = cc + 1
          if (cc == 1) k1(p) = key
       end do
       cnt(p) = int(cc, int64)
    end do
    !$omp end target teams distribute parallel do
    if (nc > 0) then
       !$omp target data use_device_addr(cnt, coff)
       crc = trap_gpu_scan_i64(c_loc(cnt(1)), c_loc(coff(1)), nr, nc_scan)
       !$omp end target data
       if (crc /= 0 .or. nc_scan /= nc) then
          rc = 5; goto 900
       end if
    end if
    ! seam pixels: rows y = k*sg strictly inside an edge (and in rows wlo-1..whi+1)
    if (sg > 0) then
       allocate(nsm(n), soff(n))
       call prep_i64_buf(nsm, n); call prep_i64_buf(soff, n)
       !$omp target enter data map(alloc: nsm, soff)
       !$omp target teams distribute parallel do private(c, klo, khi)
       do i = 1, n
          c = 0
          if (y2(i) - y1(i) >= 2) then
             ! seam rows k*sg strictly inside the edge and inside rows wlo-1 .. whi+1
             klo = max(fdiv(y1(i), sg) + 1, -fdiv(-(wlo - 1), sg))
             khi = min(-fdiv(-y2(i), sg) - 1, fdiv(whi + 1, sg))
             c = max(0_int64, khi - klo + 1)
          end if
          nsm(i) = c
       end do
       !$omp end target teams distribute parallel do
       !$omp target data use_device_addr(nsm, soff)
       crc = trap_gpu_scan_i64(c_loc(nsm(1)), c_loc(soff(1)), n, nseam)
       !$omp end target data
       if (crc /= 0) then
          rc = 4; goto 900
       end if
    end if
    nhot0 = 2*n + nc + nseam
    if (nhot0 >= I32LIM) then
       rc = 14; goto 900
    end if
    if (.not. sr_gpu_fits(max(nhot0, 1_int64) * 8_int64)) then
       rc = 99; goto 900
    end if
    allocate(hk(nhot0))
    call prep_i64_buf(hk, nhot0)
    !$omp target enter data map(alloc: hk)
    !$omp target teams distribute parallel do
    do i = 1, n
       hk(2*i - 1) = (y1(i) + KB)*K31 + (x1(i) + KB)
       hk(2*i) = (y2(i) + KB)*K31 + (x2(i) + KB)
    end do
    !$omp end target teams distribute parallel do
    off = 2*n
    if (nc > 0) then
       !$omp target teams distribute parallel do private(ea, eb, u, qe, own, q, r, key, mm, j, c8)
       do p = 1, nr
          c8 = cnt(p)
          if (c8 == 0) cycle
          mm = coff(p)
          if (c8 == 1) then
             hk(off + mm + 1) = k1(p)
          else
             ea = rval(p); u = pu(p); own = ucell(u); qe = ustart(u + 1) - 1
             j = 0
             do q = p + 1, qe
                eb = rval(q)
                call cross_pair(e4(1, ea), e4(2, ea), e4(3, ea), e4(4, ea), &
                                e4(1, eb), e4(2, eb), e4(3, eb), e4(4, eb), &
                                gs, gx0, gy0, ncx, ncy, own, r, key)
                if (r < 2) cycle
                j = j + 1
                hk(off + mm + j) = key
             end do
          end if
       end do
       !$omp end target teams distribute parallel do
    end if
    if (nseam > 0) then
       off = 2*n + nc
       !$omp target teams distribute parallel do private(ks, ksn, ksd, kq, kr, hx, j, base, klo, khi)
       do i = 1, n
          if (y2(i) - y1(i) < 2) cycle
          base = off + soff(i)
          klo = max(fdiv(y1(i), sg) + 1, -fdiv(-(wlo - 1), sg))
          khi = min(-fdiv(-y2(i), sg) - 1, fdiv(whi + 1, sg))
          j = 0
          do ks = klo, khi
             ksd = y2(i) - y1(i)
             ksn = x1(i) * ksd + (x2(i) - x1(i)) * (ks * sg - y1(i))
             kq = ksn / ksd; kr = ksn - kq * ksd
             if (kr < 0) then
                kq = kq - 1; kr = kr + ksd
             end if
             hx = kq
             if (kr >= ksd - kr) hx = hx + 1
             j = j + 1
             hk(base + j) = (ks * sg + KB)*K31 + (hx + KB)
          end do
       end do
       !$omp end target teams distribute parallel do
    end if
    if (present(cap)) then
       cap%ncross = nc; cap%ninexact = ni; cap%npairs = np
       allocate(cap%cross(max(nc, 1_int64)))
       if (nc > 0) then
          !$omp target update from(hk(2*n + 1:2*n + nc))
          cap%cross(1:nc) = hk(2*n + 1:2*n + nc)
       end if
    end if
    !$omp target exit data map(delete: cnt, coff, k1, e4)
    deallocate(cnt, coff, k1, e4)
    if (allocated(nsm)) then
       !$omp target exit data map(delete: nsm, soff)
       deallocate(nsm, soff)
    end if
    st%crossings = nc; st%crossings_inexact = ni; st%pair_tests = np
    t1 = omp_get_wtime(); st%t_cross = t1 - t0; t0 = t1

    ! ---- hot pixels: sort, unique, band window; then by cell
    !$omp target data use_device_addr(hk)
    crc = trap_gpu_hot_unique(c_loc(hk(1)), nhot0, merge(1_c_int32_t, 0_c_int32_t, windowed), wlo, whi, nhot)
    !$omp end target data
    if (crc /= 0) then
       rc = 6; goto 900
    end if
    if (present(cap)) then
       allocate(cap%hot(max(nhot, 1_int64)))
       if (nhot > 0) then
          !$omp target update from(hk(1:nhot))
          cap%hot(1:nhot) = hk(1:nhot)
       end if
    end if
    if (.not. sr_gpu_fits(max(nhot, 1_int64) * 44_int64)) then
       rc = 99; goto 900
    end if
    allocate(hpx(max(nhot, 1_int64)), hpy(max(nhot, 1_int64)), hck(max(nhot, 1_int64)), &
             hval(max(nhot, 1_int64)), hcell(max(nhot, 1_int64)), hstart(nhot + 1))
    call prep_i64_buf(hpx, max(nhot, 1_int64)); call prep_i64_buf(hpy, max(nhot, 1_int64))
    call prep_i64_buf(hck, max(nhot, 1_int64)); call prep_i32_buf(hval, max(nhot, 1_int64))
    call prep_i64_buf(hcell, max(nhot, 1_int64)); call prep_i64_buf(hstart, nhot + 1)
    !$omp target enter data map(alloc: hpx, hpy, hck, hval, hcell, hstart)
    !$omp target data use_device_addr(hk, hpx, hpy, hck, hval, hcell, hstart)
    crc = trap_gpu_hot_cells(c_loc(hk(1)), nhot, gs, gx0, gy0, ncx, ncy, c_loc(hpx(1)), c_loc(hpy(1)), &
                             c_loc(hck(1)), c_loc(hval(1)), c_loc(hcell(1)), c_loc(hstart(1)), nhu)
    !$omp end target data
    if (crc /= 0) then
       rc = 7; goto 900
    end if
    !$omp target exit data map(delete: hk, hck)
    deallocate(hk, hck)
    st%hot_pixels = nhot
    t1 = omp_get_wtime(); st%t_hot = t1 - t0; t0 = t1

    ! ---- hits: (edge, hot pixel) for pixels met by the edge other than its own endpoints
    allocate(hlo(max(nu, 1_int64)), hhi(max(nu, 1_int64)), cntp(max(nr, 1_int64)), hoffp(max(nr, 1_int64)))
    call prep_i64_buf(hlo, max(nu, 1_int64)); call prep_i64_buf(hhi, max(nu, 1_int64))
    call prep_i64_buf(cntp, max(nr, 1_int64)); call prep_i64_buf(hoffp, max(nr, 1_int64))
    !$omp target enter data map(alloc: hlo, hhi, cntp, hoffp)
    !$omp target teams distribute parallel do private(lo, hi, mid, la, lb)
    do u = 1, nu
       lo = 1; hi = nhu
       do while (lo < hi)
          mid = (lo + hi) / 2
          if (hcell(mid) < ucell(u)) then
             lo = mid + 1
          else
             hi = mid
          end if
       end do
       la = 1; lb = 0
       if (nhu >= 1) then
          if (hcell(lo) == ucell(u)) then
             la = hstart(lo); lb = hstart(lo + 1) - 1
          end if
       end if
       hlo(u) = la; hhi(u) = lb
    end do
    !$omp end target teams distribute parallel do
    !$omp target teams distribute parallel do private(u, ea, c, q, h)
    do p = 1, nr
       u = pu(p); ea = rval(p)
       c = 0
       do q = hlo(u), hhi(u)
          h = hval(q)
          if (hpx(h) < min(x1(ea), x2(ea)) - 1 .or. hpx(h) > max(x1(ea), x2(ea)) + 1) cycle
          if (hpy(h) < y1(ea) - 1 .or. hpy(h) > y2(ea) + 1) cycle
          if (hpx(h) == x1(ea) .and. hpy(h) == y1(ea)) cycle
          if (hpx(h) == x2(ea) .and. hpy(h) == y2(ea)) cycle
          if (pix_line_miss(hpx(h), hpy(h), x1(ea), y1(ea), x2(ea), y2(ea))) cycle
          if (.not. pixel_hits_segment(hpx(h), hpy(h), x1(ea), y1(ea), x2(ea), y2(ea))) cycle
          c = c + 1
       end do
       cntp(p) = c
    end do
    !$omp end target teams distribute parallel do
    !$omp target data use_device_addr(cntp, hoffp)
    crc = trap_gpu_scan_i64(c_loc(cntp(1)), c_loc(hoffp(1)), nr, nh)
    !$omp end target data
    if (crc /= 0) then
       rc = 8; goto 900
    end if
    if (.not. sr_gpu_fits(max(nh, 1_int64) * 8_int64)) then
       rc = 99; goto 900
    end if
    allocate(hits(max(nh, 1_int64)))
    call prep_i64_buf(hits, max(nh, 1_int64))
    !$omp target enter data map(alloc: hits)
    if (nh > 0) then
       !$omp target teams distribute parallel do private(u, ea, j, q, h, base)
       do p = 1, nr
          u = pu(p); ea = rval(p)
          base = hoffp(p)
          j = 0
          do q = hlo(u), hhi(u)
             h = hval(q)
             if (hpx(h) < min(x1(ea), x2(ea)) - 1 .or. hpx(h) > max(x1(ea), x2(ea)) + 1) cycle
             if (hpy(h) < y1(ea) - 1 .or. hpy(h) > y2(ea) + 1) cycle
             if (hpx(h) == x1(ea) .and. hpy(h) == y1(ea)) cycle
             if (hpx(h) == x2(ea) .and. hpy(h) == y2(ea)) cycle
             if (pix_line_miss(hpx(h), hpy(h), x1(ea), y1(ea), x2(ea), y2(ea))) cycle
             if (.not. pixel_hits_segment(hpx(h), hpy(h), x1(ea), y1(ea), x2(ea), y2(ea))) cycle
             j = j + 1
             hits(base + j) = ea*K31 + h
          end do
       end do
       !$omp end target teams distribute parallel do
       !$omp target data use_device_addr(hits)
       crc = trap_gpu_sort_u64(c_loc(hits(1)), nh, int(key_bits(n + 1) + 31, c_int32_t))
       !$omp end target data
       if (crc /= 0) then
          rc = 9; goto 900
       end if
    end if
    if (present(cap)) then
       allocate(cap%hits(max(nh, 1_int64)))
       if (nh > 0) then
          !$omp target update from(hits(1:nh))
          cap%hits(1:nh) = hits(1:nh)
       end if
    end if
    !$omp target exit data map(delete: pu, rval, ucell, ustart, hval, hcell, hstart, hlo, hhi, cntp, hoffp)
    deallocate(pu, rval, ucell, ustart, hval, hcell, hstart, hlo, hhi, cntp, hoffp)
    st%hits = nh
    t1 = omp_get_wtime(); st%t_hits = t1 - t0; t0 = t1

    ! ---- fragments and the merge of identical fragments
    allocate(hoff(n + 1), foff(n + 1))
    call prep_i64_buf(hoff, n + 1); call prep_i64_buf(foff, n + 1)
    !$omp target enter data map(alloc: hoff, foff)
    !$omp target data use_device_addr(y1, y2, hits, hoff, foff)
    crc = trap_gpu_frag_count(n, c_loc(y1(1)), c_loc(y2(1)), c_loc(hits(1)), nh, wlo, whi, &
                              c_loc(hoff(1)), c_loc(foff(1)), nf)
    !$omp end target data
    if (crc /= 0) then
       rc = 10; goto 900
    end if
    t1 = omp_get_wtime(); tt(2) = t1 - t0
    if (.not. sr_gpu_fits(max(nf, 1_int64) * 56_int64)) then
       rc = 99; goto 900
    end if
    allocate(gx1(max(nf, 1_int64)), gy1(max(nf, 1_int64)), gx2(max(nf, 1_int64)), gy2(max(nf, 1_int64)), &
             gw(max(nf, 1_int64)), keep(nf + 1), pos(nf + 1))
    call prep_i64_buf(gx1, max(nf, 1_int64)); call prep_i64_buf(gy1, max(nf, 1_int64))
    call prep_i64_buf(gx2, max(nf, 1_int64)); call prep_i64_buf(gy2, max(nf, 1_int64))
    call prep_i64_buf(gw, max(nf, 1_int64)); call prep_i64_buf(keep, nf + 1); call prep_i64_buf(pos, nf + 1)
    !$omp target enter data map(alloc: gx1, gy1, gx2, gy2, gw, keep, pos)
    !$omp target data use_device_addr(x1, y1, x2, y2, w, hits, hpx, hpy, hoff, foff, gx1, gy1, gx2, gy2, gw, &
    !$omp& keep, pos)
    crc = trap_gpu_frag_fill(n, c_loc(x1(1)), c_loc(y1(1)), c_loc(x2(1)), c_loc(y2(1)), c_loc(w(1)), &
                             c_loc(hits(1)), c_loc(hpx(1)), c_loc(hpy(1)), wlo, whi, c_loc(hoff(1)), &
                             c_loc(foff(1)), nf, c_loc(gx1(1)), c_loc(gy1(1)), c_loc(gx2(1)), c_loc(gy2(1)), &
                             c_loc(gw(1)), c_loc(keep(1)), c_loc(pos(1)), m)
    !$omp end target data
    if (crc /= 0) then
       rc = 11; goto 900
    end if
    t1 = omp_get_wtime(); tt(3) = t1 - t0
    call alloc_set(F, m)
    ! Single combined first-touch pass over all 5 output arrays before D2H compaction.
    !$omp parallel do schedule(static) if(m > 32768_int64)
    do i = 1, m
       F%x1(i) = 0; F%y1(i) = 0; F%x2(i) = 0; F%y2(i) = 0; F%w(i) = 0
    end do
    !$omp end parallel do
    !$omp target data use_device_addr(gx1, gy1, gx2, gy2, gw, keep, pos)
    crc = trap_gpu_compact_d2h(c_loc(gx1(1)), c_loc(keep(1)), c_loc(pos(1)), nf, m, c_loc(F%x1(1)))
    if (crc == 0) crc = trap_gpu_compact_d2h(c_loc(gy1(1)), c_loc(keep(1)), c_loc(pos(1)), nf, m, c_loc(F%y1(1)))
    if (crc == 0) crc = trap_gpu_compact_d2h(c_loc(gx2(1)), c_loc(keep(1)), c_loc(pos(1)), nf, m, c_loc(F%x2(1)))
    if (crc == 0) crc = trap_gpu_compact_d2h(c_loc(gy2(1)), c_loc(keep(1)), c_loc(pos(1)), nf, m, c_loc(F%y2(1)))
    if (crc == 0) crc = trap_gpu_compact_d2h(c_loc(gw(1)),  c_loc(keep(1)), c_loc(pos(1)), nf, m, c_loc(F%w(1)))
    !$omp end target data
    if (crc /= 0) then
       rc = 12; goto 900
    end if
    st%fragments = nf; st%fragments_merged = m
    t1 = omp_get_wtime(); st%t_frag = t1 - t0; t0 = t1

900 continue
    ! release whatever is still mapped (also after a failure)
    if (allocated(e4)) then
       !$omp target exit data map(delete: e4)
       deallocate(e4)
    end if
    if (allocated(nreg)) then
       !$omp target exit data map(delete: nreg)
       deallocate(nreg)
    end if
    if (allocated(roff)) then
       !$omp target exit data map(delete: roff)
       deallocate(roff)
    end if
    if (allocated(rkey)) then
       !$omp target exit data map(delete: rkey)
       deallocate(rkey)
    end if
    if (allocated(rval)) then
       !$omp target exit data map(delete: rval)
       deallocate(rval)
    end if
    if (allocated(ucell)) then
       !$omp target exit data map(delete: ucell, ustart)
       deallocate(ucell, ustart)
    end if
    if (allocated(pu)) then
       !$omp target exit data map(delete: pu)
       deallocate(pu)
    end if
    if (allocated(cnt)) then
       !$omp target exit data map(delete: cnt, coff, k1)
       deallocate(cnt, coff, k1)
    end if
    if (allocated(nsm)) then
       !$omp target exit data map(delete: nsm, soff)
       deallocate(nsm, soff)
    end if
    if (allocated(hk)) then
       !$omp target exit data map(delete: hk)
       deallocate(hk)
    end if
    if (allocated(hck)) then
       !$omp target exit data map(delete: hck)
       deallocate(hck)
    end if
    if (allocated(hval)) then
       !$omp target exit data map(delete: hval, hcell, hstart)
       deallocate(hval, hcell, hstart)
    end if
    if (allocated(hlo)) then
       !$omp target exit data map(delete: hlo, hhi, cntp, hoffp)
       deallocate(hlo, hhi, cntp, hoffp)
    end if
    if (allocated(hits)) then
       !$omp target exit data map(delete: hits)
       deallocate(hits)
    end if
    if (allocated(hpx)) then
       !$omp target exit data map(delete: hpx, hpy)
       deallocate(hpx, hpy)
    end if
    if (allocated(hoff)) then
       !$omp target exit data map(delete: hoff, foff)
       deallocate(hoff, foff)
    end if
    if (allocated(gx1)) then
       !$omp target exit data map(delete: gx1, gy1, gx2, gy2, gw, keep, pos)
       deallocate(gx1, gy1, gx2, gy2, gw, keep, pos)
    end if
    ! release (not delete): inputs already mapped by the caller (ident_compact_gpu) stay mapped
    !$omp target exit data map(release: x1, y1, x2, y2, w)
    if (rc /= 0) then                                  ! F may be partly built
       call free_set(F)
    end if
    if (prof) write(*, '(a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a,f0.4,a,9(f0.4,a))') 'TRAP_GPU chain: rc=', rc, &
         ' edges=', n, ' nr=', nr, ' crossings=', nc, ' hot=', nhot, ' hits=', nh, ' h2d=', tt(1), &
         ' grid=', st%t_grid, ' cross=', st%t_cross, ' hot=', st%t_hot, ' hits=', st%t_hits, &
         ' frag=', st%t_frag, ' (count=', tt(2), ' fill_merge=', tt(3) - tt(2), ' d2h=', st%t_frag - tt(3), &
         ') release=', omp_get_wtime() - t0, ' s'
  end subroutine snap_gpu_chain
#endif

  !> Hobby snap rounding of the edge set E into fragments F.
  !> seam (optional, > 0): every crossing of an edge with a row y = k*seam is a hot pixel too,
  !>   so each edge is split at every seam row (plan D3, band-local snap rounding).
  !> rlo, rhi (optional, with seam): band mode. Only hot pixels in pixel rows rlo..rhi are kept
  !>   and only fragments between kept chain points are emitted; E must contain every edge that
  !>   meets rows rlo-1..rhi+1. With rlo, rhi on seam rows the fragments equal the global
  !>   (seam) result restricted to rlo <= y <= rhi, so bands can be rounded independently.
  !>   A window without a seam is rejected (anomaly, F empty): the chains would stop short of
  !>   the window rows.
  !> cpu_only (optional): never use the GPU chain (per-polygon checks in TrapBuildEdges).
  !> Identical edges are merged first (windings added; an edge whose windings cancel stays, with
  !> winding 0, for its hot pixels): the fragments are exactly those of the full edge set (every
  !> fragment of a duplicate coincides with one of its first copy, merge_identical keeps the
  !> lowest index), and the cost no longer grows with the square of the copies per grid cell.
  !> Limits: fewer than 2**31 edges and hot pixel candidates per call (int32 ids; else an
  !> anomaly and F empty).
  subroutine TrapSnapRound(E, F, st, seam, rlo, rhi, cpu_only)
    type(FragSet), intent(in) :: E
    type(FragSet), intent(inout) :: F
    type(TrapMergeStats), intent(inout) :: st
    integer(int64), intent(in), optional :: seam, rlo, rhi
    logical, intent(in), optional :: cpu_only
    integer(int64) :: sg, wlo, whi, ndup, i, m
    integer(int64), allocatable :: rep(:), pos(:)
    logical :: windowed, cpu
    type(FragSet) :: Ed
    real(real64) :: tdup, tdup2
    integer(int64) :: j, xmin, xmax, ymin, ymax
    integer :: gmode, grc
    sg = 0
    if (present(seam)) sg = max(0_int64, seam)
    windowed = present(rlo) .and. present(rhi)
    cpu = .false.
    if (present(cpu_only)) cpu = cpu_only
    wlo = -huge(wlo) / 4; whi = huge(whi) / 4          ! no overflow in wlo-1, whi+1
    if (windowed) then
       wlo = rlo; whi = rhi
       if (sg <= 0) then
          write(*, '(a)') 'ERROR: TrapSnapRound: a row window (rlo, rhi) needs a seam > 0'
          st%anomalies = st%anomalies + 1
          call alloc_set(F, 0_int64); return
       end if
    end if
    if (E%n >= I32LIM) then
       write(*, '(a,i0,a)') 'ERROR: TrapSnapRound: ', E%n, ' edges in one call (limit 2**31-1)'
       st%anomalies = st%anomalies + 1
       call alloc_set(F, 0_int64); return
    end if
    if (E%n == 0) then
       call alloc_set(F, 0_int64); return
    end if
    tdup = omp_get_wtime()
    gmode = 0
    if (.not. cpu) gmode = trap_gpu_mode(E%n)
#if defined(MAGPARSER_OFFLOAD)
    if (gmode == 1 .and. ident_gpu_on()) then
       ! device-resident path: identical edges merged and compacted on the device, the snap
       ! rounding chain then runs on the device copy (its host arrays are never written)
       call ident_compact_gpu(E, Ed, ndup, grc)
       if (trap_gpu_profile()) write(*, '(a,i0,a,i0,a,i0,a,f0.4,a)') 'TRAP_PROFILE ident_compact_gpu: edges=', &
            E%n, ' dups=', ndup, ' rc=', grc, ' t=', omp_get_wtime() - tdup, ' s'
       if (grc == 0) then
          xmin = huge(xmin); ymin = huge(ymin); xmax = -huge(xmax); ymax = -huge(ymax)
          !$omp parallel do reduction(min:xmin,ymin) reduction(max:xmax,ymax)
          do i = 1, E%n
             xmin = min(xmin, E%x1(i), E%x2(i)); xmax = max(xmax, E%x1(i), E%x2(i))
             ymin = min(ymin, E%y1(i)); ymax = max(ymax, E%y2(i))
          end do
          !$omp end parallel do
          call snap_core(Ed, F, st, sg, wlo, whi, windowed, 1, [xmin, xmax, ymin, ymax], .true., grc)
          if (grc /= 0) then                         ! chain failed: the CPU path on the merged edges
             call dev_home5(Ed%n, Ed%x1, Ed%y1, Ed%x2, Ed%y2, Ed%w)
             call dev_drop5(Ed%n, Ed%x1, Ed%y1, Ed%x2, Ed%y2, Ed%w)
             call snap_core(Ed, F, st, sg, wlo, whi, windowed, 0, [xmin, xmax, ymin, ymax])
          else
             call dev_drop5(Ed%n, Ed%x1, Ed%y1, Ed%x2, Ed%y2, Ed%w)
          end if
          call free_set(Ed)
          return
       end if
       if (grc /= 99) write(*, '(a,i0,a)') 'TRAP_GPU: identical-edge merge failed on the device (rc=', grc, &
            '), using the CPU path'
       if (allocated(Ed%x1)) call free_set(Ed)
    end if
#endif
    allocate(rep(E%n))
    call TrapIdentReps(E%n, E%x1, E%y1, E%x2, E%y2, rep, ndup, gmode, st)
    if (trap_gpu_profile()) write(*, '(a,i0,a,i0,a,i0,a,f0.4,a)') 'TRAP_PROFILE ident_reps: edges=', E%n, &
         ' dups=', ndup, ' gpu_mode=', gmode, ' t=', omp_get_wtime() - tdup, ' s'
    if (ndup == 0) then
       deallocate(rep)
       call snap_core(E, F, st, sg, wlo, whi, windowed, gmode)
       return
    end if
    ! compaction (parallel; the winding sums are integer, so the atomic order does not matter)
    allocate(pos(E%n))
    call keep_positions(E%n, rep, pos, m)
    tdup2 = omp_get_wtime()
    call alloc_set(Ed, m)
    !$omp parallel do schedule(static)
    do i = 1, E%n
       if (rep(i) /= i) cycle
       Ed%x1(pos(i)) = E%x1(i); Ed%y1(pos(i)) = E%y1(i); Ed%x2(pos(i)) = E%x2(i); Ed%y2(pos(i)) = E%y2(i)
       Ed%w(pos(i)) = E%w(i)
    end do
    !$omp end parallel do
    !$omp parallel do schedule(static) private(j)
    do i = 1, E%n
       if (rep(i) == i) cycle
       j = pos(rep(i))
       !$omp atomic update
       Ed%w(j) = Ed%w(j) + E%w(i)
    end do
    !$omp end parallel do
    deallocate(rep, pos)
    if (trap_gpu_profile()) write(*, '(a,f0.4,a,f0.4,a)') 'TRAP_PROFILE ident_reps+compact: t=', &
         omp_get_wtime() - tdup, ' s (fill ', omp_get_wtime() - tdup2, ' s)'
    call snap_core(Ed, F, st, sg, wlo, whi, windowed, gmode)
    call free_set(Ed)
  end subroutine TrapSnapRound

  !> pos(i) = rank of i among the indices with rep(i) == i (1-based; pos of a duplicate is the
  !> count so far, unused); m = number of kept indices. Blocked parallel prefix sum,
  !> deterministic for any thread count.
  subroutine keep_positions(n, rep, pos, m)
    integer(int64), intent(in) :: n, rep(:)
    integer(int64), intent(out) :: pos(:), m
    integer(int64), allocatable :: bs(:)
    integer(int64) :: nb, b, i, lo, hi, c
    integer(int64), parameter :: BLK = 65536
    nb = (n + BLK - 1) / BLK
    allocate(bs(0:nb))
    bs = 0
    !$omp parallel do schedule(static) private(lo, hi, c, i)
    do b = 1, nb
       lo = (b - 1)*BLK + 1; hi = min(n, b*BLK); c = 0
       do i = lo, hi
          if (rep(i) == i) c = c + 1
       end do
       bs(b) = c
    end do
    !$omp end parallel do
    do b = 1, nb
       bs(b) = bs(b) + bs(b - 1)
    end do
    !$omp parallel do schedule(static) private(lo, hi, c, i)
    do b = 1, nb
       lo = (b - 1)*BLK + 1; hi = min(n, b*BLK); c = bs(b - 1)
       do i = lo, hi
          if (rep(i) == i) c = c + 1
          pos(i) = c
       end do
    end do
    !$omp end parallel do
    m = bs(nb)
  end subroutine keep_positions

  !> rep(i) = the smallest j with segment j == segment i (see ident_reps), ndup = #{i: rep(i) /= i}.
  !> gmode (trap_gpu_mode): 0 CPU (ident_reps); 1 GPU (ident_reps_gpu, CPU fallback on a device
  !> failure or when the device memory does not fit); 2 both, compared element by element
  !> ("TRAP_GPU_CHECK ident: PASS|FAIL", FAIL counts an anomaly in st; rep stays the CPU result).
  !> The result is unique (defined by exact coordinate equality), so GPU and CPU agree exactly.
  subroutine TrapIdentReps(n, x1, y1, x2, y2, rep, ndup, gmode, st)
    integer(int64), intent(in) :: n, x1(:), y1(:), x2(:), y2(:)
    integer(int64), intent(out) :: rep(:)
    integer(int64), intent(out) :: ndup
    integer, intent(in) :: gmode
    type(TrapMergeStats), intent(inout) :: st
#if defined(MAGPARSER_OFFLOAD)
    integer(int64), allocatable :: rg(:)
    integer(int64) :: ndg, nbad, i
    integer :: rc
    if (gmode == 1 .and. n > 0 .and. ident_gpu_on()) then
       call ident_reps_gpu(n, x1, y1, x2, y2, rep, ndup, rc)
       if (rc == 0) return
       if (rc /= 99) write(*, '(a,i0,a)') 'TRAP_GPU: ident_reps failed on the device (rc=', rc, &
            '), using the CPU path'
    end if
    call ident_reps(n, x1, y1, x2, y2, rep, ndup)
    if (gmode == 2 .and. n > 0) then
       allocate(rg(n))
       call ident_reps_gpu(n, x1, y1, x2, y2, rg, ndg, rc)
       nbad = 0
       if (rc == 0) then
          !$omp parallel do reduction(+:nbad)
          do i = 1, n
             if (rg(i) /= rep(i)) nbad = nbad + 1
          end do
          !$omp end parallel do
       end if
       if (rc == 0 .and. nbad == 0 .and. ndg == ndup) then
          write(*, '(a,i0,a,i0)') 'TRAP_GPU_CHECK ident: PASS n=', n, ' dups=', ndup
       else
          write(*, '(a,i0,a,i0,a,i0,a,i0)') 'TRAP_GPU_CHECK ident: FAIL rc=', rc, ' mismatches=', nbad, &
               ' dups cpu=', ndup, ' gpu=', ndg
          st%anomalies = st%anomalies + 1
       end if
    end if
#else
    call ident_reps(n, x1, y1, x2, y2, rep, ndup)
    if (gmode < 0) st%anomalies = st%anomalies + 1        ! (unused without offload)
#endif
  end subroutine TrapIdentReps

#if defined(MAGPARSER_OFFLOAD)
  !> MAGPARSER_TRAP_GPU_IDENT=0 keeps the identical-edge merge on the host in GPU mode (the
  !> snap rounding chain then copies the merged edges to the device, the pre-P1 behaviour).
  logical function ident_gpu_on() result(on)
    character(len=16) :: v
    integer :: ln, ios
    on = .true.
    call get_environment_variable('MAGPARSER_TRAP_GPU_IDENT', v, ln, ios)
    if (ios == 0 .and. ln > 0) on = trim(v) /= '0'
  end function ident_gpu_on

  !> .true. when `need` more device bytes fit: below MAGPARSER_GPU_MEM_BUDGET (GB, when set) and
  !> below 90% of the device's free memory.
  logical function sr_gpu_fits(need) result(ok)
    integer(int64), intent(in) :: need
    integer(c_size_t) :: fb, tb
    character(len=32) :: v
    integer :: ln, ios
    real(real64) :: gb
    ok = .true.
    call get_environment_variable('MAGPARSER_GPU_MEM_BUDGET', v, ln, ios)
    if (ios == 0 .and. ln > 0) then
       read(v, *, iostat=ios) gb
       if (ios == 0 .and. gb > 0) then
          if (real(need, real64) > gb*1073741824.0_real64) ok = .false.
       end if
    end if
    if (sr_gpu_mem_info(fb, tb) == 0) then
       if (real(need, real64) > 0.9_real64*real(fb, real64)) ok = .false.
    end if
  end function sr_gpu_fits

  !> ident_reps on the device (same result: rep is defined by exact equality). Keys: any hash
  !> of the four coordinates (the result does not depend on it), stable CUB radix sort of
  !> (key, index) so equal keys keep ascending indices, runs of equal keys; per run, each segment
  !> takes the first earlier segment of its run with the same coordinates (the smallest index),
  !> O(run) for a run of identical segments, O(run**2) only for hash collisions.
  !> Device memory ~ 56 B per segment. rc: 0 ok; 99 does not fit the memory budget; other > 0
  !> device failure (rep undefined, the caller runs ident_reps).
  subroutine ident_reps_gpu(n, x1, y1, x2, y2, rep, ndup, rc)
    integer(int64), intent(in) :: n
    integer(int64), intent(in), target :: x1(n), y1(n), x2(n), y2(n)
    integer(int64), intent(out), target :: rep(n)
    integer(int64), intent(out) :: ndup
    integer, intent(out) :: rc
    integer(int64), allocatable, target :: key(:), ukey(:), ustart(:)
    integer(int32), allocatable, target :: idx(:)
    integer(int64) :: i, z, nu, maxr, u, p, q, a, b, r, nd
    integer(int64), parameter :: M1 = -7046029254386353131_int64, M2 = -4658895280553007687_int64
    integer(int64), parameter :: M3 = -7723592293110705685_int64, P30 = 1073741824_int64
    integer(c_int32_t) :: crc
    real(real64) :: tt(7)
    rc = 0; ndup = 0; nd = 0
    if (n <= 0) return
    if (.not. sr_gpu_fits(n*(4*8 + 8 + 4 + 8 + 8 + 8 + 8))) then
       rc = 99; return
    end if
    tt(1) = omp_get_wtime()
    allocate(key(n), idx(n), ukey(n), ustart(n + 1))
    ! first touch of rep by all host threads (the D2H into untouched pageable memory faults its
    ! pages in one at a time, see snap_gpu_chain)
    !$omp parallel do schedule(static)
    do i = 1, n
       rep(i) = 0
    end do
    !$omp end parallel do
    call prep_i64_buf(x1, n); call prep_i64_buf(y1, n); call prep_i64_buf(x2, n); call prep_i64_buf(y2, n)
    call prep_i64_buf(key, n); call prep_i32_buf(idx, n); call prep_i64_buf(ukey, n)
    call prep_i64_buf(ustart, n + 1); call prep_i64_buf(rep, n)
    !$omp target enter data map(to: x1, y1, x2, y2) map(alloc: key, idx, ukey, ustart, rep)
    ! hash (wrapping int64 arithmetic; z / 2**k is not a logical shift but any fixed mixing
    ! works), masked to 63 bits for the radix sort
    tt(2) = omp_get_wtime()
    !$omp target teams distribute parallel do private(z)
    do i = 1, n
       z = x1(i)*M1 + y1(i)
       z = ieor(z, z / P30)*M2 + x2(i)
       z = ieor(z, z / (P30*4))*M3 + y2(i)
       z = ieor(z, z / (P30*2))*M1
       key(i) = iand(z, huge(z))
       idx(i) = int(i, int32)
    end do
    !$omp end target teams distribute parallel do
    tt(3) = omp_get_wtime()
    !$omp target data use_device_addr(key, idx)
    crc = trap_gpu_sort_u64_i32(c_loc(key(1)), c_loc(idx(1)), n, 63_c_int32_t)
    !$omp end target data
    if (crc /= 0) then
       rc = 1; goto 900
    end if
    tt(4) = omp_get_wtime()
    !$omp target data use_device_addr(key, ukey, ustart)
    crc = trap_gpu_runs(c_loc(key(1)), n, c_loc(ukey(1)), c_loc(ustart(1)), nu, maxr)
    !$omp end target data
    if (crc /= 0) then
       rc = 2; goto 900
    end if
    tt(5) = omp_get_wtime()
    !$omp target teams distribute parallel do private(p, q, a, b, r) map(tofrom: nd) reduction(+:nd)
    do u = 1, nu
       b = idx(ustart(u))
       rep(b) = b
       do p = ustart(u) + 1, ustart(u + 1) - 1
          a = idx(p)
          r = a
          if (x1(a) == x1(b) .and. y1(a) == y1(b) .and. x2(a) == x2(b) .and. y2(a) == y2(b)) then
             r = b
          else
             do q = ustart(u) + 1, p - 1
                if (x1(a) /= x1(idx(q)) .or. y1(a) /= y1(idx(q)) .or. x2(a) /= x2(idx(q)) &
                    .or. y2(a) /= y2(idx(q))) cycle
                r = idx(q)
                exit
             end do
          end if
          rep(a) = r
          if (r /= a) nd = nd + 1
       end do
    end do
    !$omp end target teams distribute parallel do
    tt(6) = omp_get_wtime()
    !$omp target update from(rep)
    ndup = nd
    tt(7) = omp_get_wtime()
    if (trap_gpu_profile()) write(*, '(a,i0,a,i0,a,i0,6(a,f0.4),a)') 'TRAP_GPU ident: n=', n, ' runs=', nu, &
         ' maxrun=', maxr, ' h2d=', tt(2) - tt(1), ' hash=', tt(3) - tt(2), ' sort=', tt(4) - tt(3), &
         ' runs=', tt(5) - tt(4), ' reps=', tt(6) - tt(5), ' d2h=', tt(7) - tt(6), ' s'
900 continue
    !$omp target exit data map(delete: key, idx, ukey, ustart, rep)
    !$omp target exit data map(release: x1, y1, x2, y2)
    deallocate(key, idx, ukey, ustart)
  end subroutine ident_reps_gpu

  !> ident_reps + compaction on the device (TrapSnapRound, GPU chain mode): D = the edges of E
  !> with identical copies merged (windings added, first copy kept, input order), as
  !> TrapSnapRound's CPU compaction. D's host arrays are allocated but NOT written: the valid
  !> copy is the device mapping (refcount 1), consumed in place by snap_gpu_chain; the caller
  !> drops it with dev_drop5 (or copies it home with dev_home5). Peak device memory ~ 104 B per
  !> edge (inputs, rep, keep/pos, D). rc: 0 ok; 99 does not fit (nothing mapped);
  !> other > 0 device failure (nothing mapped, D unallocated).
  subroutine ident_compact_gpu(E, D, ndup, rc)
    type(FragSet), intent(in), target :: E
    type(FragSet), intent(inout) :: D
    integer(int64), intent(out) :: ndup
    integer, intent(out) :: rc
    integer(int64) :: n
    real(real64) :: t0
    n = E%n; ndup = 0
    t0 = omp_get_wtime()
    if (.not. sr_gpu_fits(n*(5*8 + 8 + 4 + 8 + 8 + 8 + 8))) then
       rc = 99; return
    end if
    if (trap_gpu_profile()) write(*, '(a,f0.4,a)') 'TRAP_GPU ident: memory check (incl. device init) ', &
         omp_get_wtime() - t0, ' s'
    call ident_compact_dev(n, E%x1, E%y1, E%x2, E%y2, E%w, D, ndup, rc)
  end subroutine ident_compact_gpu

  subroutine ident_compact_dev(n, x1, y1, x2, y2, w, D, ndup, rc)
    integer(int64), intent(in) :: n
    integer(int64), intent(in), target :: x1(n), y1(n), x2(n), y2(n), w(n)
    type(FragSet), intent(inout) :: D
    integer(int64), intent(out) :: ndup
    integer, intent(out) :: rc
    integer(int64), allocatable, target :: key(:), ukey(:), ustart(:), rep(:)
    integer(int64), allocatable, target :: dx1(:), dy1(:), dx2(:), dy2(:), dw(:)
    integer(int32), allocatable, target :: idx(:)
    integer(int64) :: i, j, z, nu, maxr, u, p, q, a, b, r, nd, m
    integer(int64), parameter :: M1 = -7046029254386353131_int64, M2 = -4658895280553007687_int64
    integer(int64), parameter :: M3 = -7723592293110705685_int64, P30 = 1073741824_int64
    integer(c_int32_t) :: crc
    real(real64) :: tt(6)
    logical :: prof
    rc = 0; ndup = 0; nd = 0; m = 0
    prof = trap_gpu_profile()
    tt(1) = omp_get_wtime()
    allocate(key(n), idx(n), ukey(n), ustart(n + 1), rep(n))
    call prep_i64_buf(x1, n); call prep_i64_buf(y1, n); call prep_i64_buf(x2, n)
    call prep_i64_buf(y2, n); call prep_i64_buf(w, n)
    call prep_i64_buf(key, n); call prep_i32_buf(idx, n); call prep_i64_buf(ukey, n)
    call prep_i64_buf(ustart, n + 1); call prep_i64_buf(rep, n)
    !$omp target enter data map(to: x1, y1, x2, y2, w) map(alloc: key, idx, ukey, ustart, rep)
    tt(2) = omp_get_wtime()
    ! any fixed hash works (rep is defined by exact equality); masked to 63 bits for the sort
    !$omp target teams distribute parallel do private(z)
    do i = 1, n
       z = x1(i)*M1 + y1(i)
       z = ieor(z, z / P30)*M2 + x2(i)
       z = ieor(z, z / (P30*4))*M3 + y2(i)
       z = ieor(z, z / (P30*2))*M1
       key(i) = iand(z, huge(z))
       idx(i) = int(i, int32)
    end do
    !$omp end target teams distribute parallel do
    !$omp target data use_device_addr(key, idx)
    crc = trap_gpu_sort_u64_i32(c_loc(key(1)), c_loc(idx(1)), n, 63_c_int32_t)
    !$omp end target data
    if (crc /= 0) then
       rc = 1; goto 900
    end if
    !$omp target data use_device_addr(key, ukey, ustart)
    crc = trap_gpu_runs(c_loc(key(1)), n, c_loc(ukey(1)), c_loc(ustart(1)), nu, maxr)
    !$omp end target data
    if (crc /= 0) then
       rc = 2; goto 900
    end if
    tt(3) = omp_get_wtime()
    ! equal keys keep ascending indices (stable sort): the first segment of a run with the same
    ! coordinates is the smallest index of its group
    !$omp target teams distribute parallel do private(p, q, a, b, r) map(tofrom: nd) reduction(+:nd)
    do u = 1, nu
       b = idx(ustart(u))
       rep(b) = b
       do p = ustart(u) + 1, ustart(u + 1) - 1
          a = idx(p)
          r = a
          if (x1(a) == x1(b) .and. y1(a) == y1(b) .and. x2(a) == x2(b) .and. y2(a) == y2(b)) then
             r = b
          else
             do q = ustart(u) + 1, p - 1
                if (x1(a) /= x1(idx(q)) .or. y1(a) /= y1(idx(q)) .or. x2(a) /= x2(idx(q)) &
                    .or. y2(a) /= y2(idx(q))) cycle
                r = idx(q)
                exit
             end do
          end if
          rep(a) = r
          if (r /= a) nd = nd + 1
       end do
    end do
    !$omp end target teams distribute parallel do
    ndup = nd
    !$omp target exit data map(delete: idx, ustart)
    deallocate(idx, ustart)
    ! keep flags (key) -> exclusive scan (ukey) = 0-based output slot of each kept edge
    !$omp target teams distribute parallel do
    do i = 1, n
       key(i) = 0
       if (rep(i) == i) key(i) = 1
    end do
    !$omp end target teams distribute parallel do
    !$omp target data use_device_addr(key, ukey)
    crc = trap_gpu_scan_i64(c_loc(key(1)), c_loc(ukey(1)), n, m)
    !$omp end target data
    if (crc /= 0) then
       rc = 3; goto 900
    end if
    tt(4) = omp_get_wtime()
    allocate(dx1(max(m, 1_int64)), dy1(max(m, 1_int64)), dx2(max(m, 1_int64)), dy2(max(m, 1_int64)), &
             dw(max(m, 1_int64)))
    call prep_i64_buf(dx1, max(m, 1_int64)); call prep_i64_buf(dy1, max(m, 1_int64))
    call prep_i64_buf(dx2, max(m, 1_int64)); call prep_i64_buf(dy2, max(m, 1_int64))
    call prep_i64_buf(dw, max(m, 1_int64))
    !$omp target enter data map(alloc: dx1, dy1, dx2, dy2, dw)
    !$omp target teams distribute parallel do private(j)
    do i = 1, n
       if (rep(i) /= i) cycle
       j = ukey(i) + 1
       dx1(j) = x1(i); dy1(j) = y1(i); dx2(j) = x2(i); dy2(j) = y2(i); dw(j) = w(i)
    end do
    !$omp end target teams distribute parallel do
    if (nd > 0) then
       !$omp target teams distribute parallel do private(j)
       do i = 1, n
          if (rep(i) == i) cycle
          j = ukey(rep(i)) + 1
          !$omp atomic update
          dw(j) = dw(j) + w(i)
       end do
       !$omp end target teams distribute parallel do
    end if
    tt(5) = omp_get_wtime()
    call free_set(D)
    D%n = m
    call move_alloc(dx1, D%x1); call move_alloc(dy1, D%y1); call move_alloc(dx2, D%x2)
    call move_alloc(dy2, D%y2); call move_alloc(dw, D%w)
900 continue
    if (allocated(idx)) then
       !$omp target exit data map(delete: idx, ustart)
       deallocate(idx, ustart)
    end if
    !$omp target exit data map(delete: key, ukey, rep)
    deallocate(key, ukey, rep)
    !$omp target exit data map(release: x1, y1, x2, y2, w)
    tt(6) = omp_get_wtime()
    if (prof) write(*, '(a,i0,a,i0,a,i0,a,i0,6(a,f0.4),a)') 'TRAP_GPU ident: rc=', rc, ' n=', n, &
         ' dups=', nd, ' kept=', m, ' h2d=', tt(2) - tt(1), ' hash_sort_runs=', tt(3) - tt(2), &
         ' reps_scan=', tt(4) - tt(3), ' compact=', tt(5) - tt(4), ' release=', tt(6) - tt(5), &
         ' total=', tt(6) - tt(1), ' s'
  end subroutine ident_compact_dev

  !> Unmap (delete) a device-resident edge set of ident_compact_gpu.
  subroutine dev_drop5(n, a, b, c, d, e)
    integer(int64), intent(in) :: n
    integer(int64), intent(inout) :: a(n), b(n), c(n), d(n), e(n)
    !$omp target exit data map(delete: a, b, c, d, e)
  end subroutine dev_drop5

  !> Copy a device-resident edge set of ident_compact_gpu to its host arrays (mapping kept).
  subroutine dev_home5(n, a, b, c, d, e)
    integer(int64), intent(in) :: n
    integer(int64), intent(inout) :: a(n), b(n), c(n), d(n), e(n)
    !$omp target update from(a, b, c, d, e)
  end subroutine dev_home5
#endif

  !> rep(i) = the smallest j such that segment j equals segment i (rep(i) = i for the first
  !> copy); ndup = number of i with rep(i) /= i. Hash buckets, each split into its groups of
  !> equal segments in O(bucket size x groups) (no all-pairs scan).
  subroutine ident_reps(n, x1, y1, x2, y2, rep, ndup)
    integer(int64), intent(in) :: n, x1(:), y1(:), x2(:), y2(:)
    integer(int64), intent(out) :: rep(:)
    integer(int64), intent(out) :: ndup
    integer(int64), allocatable :: key(:), ukey(:), ustart(:)
    integer(int32), allocatable :: idx(:)
    integer(int64) :: i, nu, u, p, a, best, left
    ndup = 0
    if (n <= 0) return
    allocate(key(n), idx(n))
    !$omp parallel do
    do i = 1, n
       key(i) = shiftr(mix64(mix64(mix64(mix64(x1(i)) + y1(i)) + x2(i)) + y2(i)), 1)
       idx(i) = int(i, int32)
       rep(i) = i
    end do
    !$omp end parallel do
    call CompactSortPairs(key, idx, n)
    call run_starts(key, n, ukey, ustart, nu)
    !$omp parallel do schedule(dynamic, 4096) private(p, a, best, left) reduction(+:ndup)
    do u = 1, nu
       if (ustart(u + 1) - ustart(u) < 2) cycle
       do p = ustart(u), ustart(u + 1) - 1
          rep(idx(p)) = 0                                   ! unassigned
       end do
       left = ustart(u + 1) - ustart(u)
       do while (left > 0)
          best = huge(best)                                 ! lowest unassigned index = next group
          do p = ustart(u), ustart(u + 1) - 1
             if (rep(idx(p)) == 0) best = min(best, int(idx(p), int64))
          end do
          do p = ustart(u), ustart(u + 1) - 1
             a = idx(p)
             if (rep(a) /= 0) cycle
             if (x1(a) == x1(best) .and. y1(a) == y1(best) .and. x2(a) == x2(best) .and. y2(a) == y2(best)) then
                rep(a) = best; left = left - 1
                if (a /= best) ndup = ndup + 1
             end if
          end do
       end do
    end do
    !$omp end parallel do
  end subroutine ident_reps

  !> TrapSnapRound on a duplicate-free edge set (sg, wlo, whi, windowed already resolved).
  !> gmode: trap_gpu_mode of the call (0 CPU, 1 GPU chain, 2 both + compare).
  !> bb (optional): xmin, xmax, ymin, ymax of E (else computed here).
  !> dev (optional, .true.): E is mapped on the device and only the device copy is valid (the
  !> host arrays are allocated but not written, ident_compact_gpu); needs gmode 1. On a chain
  !> failure snap_core returns at once with devrc = the chain's rc (F empty); the caller copies
  !> E home (dev_home5) and calls again on the CPU.
  recursive subroutine snap_core(E, F, st, sg, wlo, whi, windowed, gmode, bb, dev, devrc)
    type(FragSet), intent(in) :: E
    type(FragSet), intent(inout) :: F
    type(TrapMergeStats), intent(inout) :: st
    integer(int64), intent(in) :: sg, wlo, whi
    logical, intent(in) :: windowed
    integer, intent(in) :: gmode
    integer(int64), intent(in), optional :: bb(4)
    logical, intent(in), optional :: dev
    integer, intent(out), optional :: devrc
    integer(int64) :: npt_e, nbad
    type(CellGrid) :: g, g2
    integer :: pass
    real(real64) :: load, last
    integer(int64) :: xmin, xmax, ymin, ymax, i, j, nr, nu, nhu, nhot0, nhot, ncross, ninexact
    integer(int64) :: u, p, ea, h, cnt, tot, npairs, maxc, wbox, hbox, target
    integer(int64), allocatable :: nreg(:), roff(:), rkey(:), ucell(:), ustart(:)
    integer(int64), allocatable :: hk(:), hpx(:), hpy(:), hck(:), hcell(:), hstart(:)
    integer(int64), allocatable :: hits(:), hoff(:), foff(:)
    integer(int32), allocatable :: rval(:), hval(:), dummy(:)
    integer :: gpu_mode, grc
    type(I64Buf), allocatable :: tb(:)
    integer :: nt, tid
    logical :: capt
    type(SnapCapture) :: cc
    type(FragSet) :: Ec
    logical :: cut
    logical, allocatable :: crowd(:)
    real(real64) :: t0, tg(3)

    t0 = omp_get_wtime()
    nt = omp_get_max_threads()
    if (present(devrc)) devrc = 0
    if (present(bb)) then
       xmin = bb(1); xmax = bb(2); ymin = bb(3); ymax = bb(4)
    else
       xmin = huge(xmin); ymin = huge(ymin); xmax = -huge(xmax); ymax = -huge(ymax)
       !$omp parallel do reduction(min:xmin,ymin) reduction(max:xmax,ymax)
       do i = 1, E%n
          xmin = min(xmin, E%x1(i), E%x2(i)); xmax = max(xmax, E%x1(i), E%x2(i))
          ymin = min(ymin, E%y1(i)); ymax = max(ymax, E%y2(i))
       end do
       !$omp end parallel do
    end if
    wbox = xmax - xmin + 9; hbox = ymax - ymin + 9
    target = max(1_int64, E%n)
    g%s = max(16_int64, int(ceiling(sqrt(real(wbox, real64)*real(hbox, real64)/real(target, real64))), int64))
    do
       g%ncx = wbox / g%s + 1; g%ncy = hbox / g%s + 1
       if (real(g%ncx, real64)*real(g%ncy, real64) < 2.0e9_real64) exit
       g%s = g%s * 2
    end do
    g%gx0 = xmin - 4; g%gy0 = ymin - 4

    ! ---- GPU chain (trap_gpu_mode): the whole snap rounding on the device; on a device
    ! failure (e.g. no memory) the CPU path below runs instead
    gpu_mode = gmode
    capt = gpu_mode == 2
    grc = 0
#if defined(MAGPARSER_OFFLOAD)
    if (gpu_mode == 1) then
       tg(1) = omp_get_wtime() - t0
       call snap_gpu_chain(E%n, E%x1, E%y1, E%x2, E%y2, E%w, g%s, g%gx0, g%gy0, g%ncx, g%ncy, sg, wlo, whi, &
                           windowed, F, st, grc)
       if (grc == 0) then
          st%t_grid = st%t_grid + tg(1)
          return
       end if
       write(*, '(a,i0,a)') 'TRAP_GPU: device chain failed (rc=', grc, '), using the CPU path'
       if (present(dev)) then
          if (dev) then
             if (present(devrc)) devrc = grc
             return
          end if
       end if
       t0 = omp_get_wtime()
    end if
#endif

    ! ---- registrations, sorted by cell
    allocate(nreg(E%n), roff(E%n + 1))
    load = huge(load)
    do pass = 1, 4
       if (allocated(rkey)) deallocate(rkey)
       if (allocated(rval)) deallocate(rval)
       allocate(rkey(1))
       !$omp parallel do schedule(dynamic, 4096) private(cnt)
       do i = 1, E%n
          call edge_cells(g, E%x1(i), E%y1(i), E%x2(i), E%y2(i), cnt, .false., rkey, 0_int64)
          nreg(i) = cnt
       end do
       !$omp end parallel do
       roff(1) = 0
       do i = 1, E%n
          roff(i + 1) = roff(i) + nreg(i)
       end do
       nr = roff(E%n + 1)
       deallocate(rkey)
       allocate(rkey(nr), rval(nr))
       !$omp parallel do schedule(dynamic, 4096) private(cnt, j)
       do i = 1, E%n
          call edge_cells(g, E%x1(i), E%y1(i), E%x2(i), E%y2(i), cnt, .true., rkey, roff(i))
          do j = roff(i) + 1, roff(i) + cnt
             rval(j) = int(i, int32)
          end do
       end do
       !$omp end parallel do
       tg(1) = omp_get_wtime()
       call CompactSortPairs(rkey, rval, nr)
       tg(2) = omp_get_wtime()
       call run_starts(rkey, nr, ucell, ustart, nu)
       tg(3) = omp_get_wtime()
       ! Shapes in clusters far apart (tiles of a chip with nothing between) crowd into few cells of
       ! a grid made for the bounding box. What the grid is does not change the result.
       if (capt .or. nr == 0) exit
       last = load
       load = 0
       do u = 1, nu
          load = load + real(ustart(u + 1) - ustart(u), real64)**2
       end do
       load = load/real(nr, real64)                         ! edges in the cell of an average edge
       if (pass == 4 .or. load < K_LOAD .or. load > 0.7_real64*last .or. g%s <= 16) exit
       g2 = g
       g2%s = max(16_int64, int(real(g%s, real64)*sqrt(K_LOAD/(4*load)), int64))
       do while (g2%s < g%s)                                ! long edges must not fill too many cells
          g2%ncx = wbox/g2%s + 1; g2%ncy = hbox/g2%s + 1
          cnt = 0
          if (real(g2%ncx, real64)*real(g2%ncy, real64) < 4.0e18_real64) then
             !$omp parallel do schedule(dynamic, 4096) private(p) reduction(+:cnt)
             do i = 1, E%n
                call edge_cells(g2, E%x1(i), E%y1(i), E%x2(i), E%y2(i), p, .false., rkey, 0_int64)
                cnt = cnt + p
             end do
             !$omp end parallel do
             if (cnt <= max(nr, 4*E%n)) exit
          end if
          g2%s = g2%s*2
       end do
       if (g2%s >= g%s) exit
       g = g2
    end do
    if (capt) then
       cc%rkey = rkey(1:nr); cc%rval = rval(1:nr)
    end if
    deallocate(rkey, nreg)
    st%registrations = nr; st%cells = nu
    maxc = 0
    do u = 1, nu
       maxc = max(maxc, ustart(u + 1) - ustart(u))
    end do
    if (maxc > K_CROWDED .and. .not. capt) then
       ! n edges overlapping on one line would each be cut at all ends on it: n**2 fragments
       allocate(crowd(E%n))
       crowd = .false.
       do u = 1, nu
          if (ustart(u + 1) - ustart(u) > K_CROWDED) crowd(rval(ustart(u):ustart(u + 1) - 1)) = .true.
       end do
       call cut_crowded(E, crowd, Ec, cut)
       deallocate(crowd)
       if (cut) then
          deallocate(roff, rval, ucell, ustart)
          call snap_core(Ec, F, st, sg, wlo, whi, windowed, 0)
          return
       end if
    end if
    st%max_cell = maxc
    st%t_grid = omp_get_wtime() - t0
    if (trap_gpu_profile()) write(*, '(a,i0,a,i0,a,4(f0.4,a))') 'TRAP_PROFILE grid: edges=', E%n, &
         ' registrations=', nr, ' t_count_fill=', tg(1) - t0, ' t_sort=', tg(2) - tg(1), &
         ' t_runs=', tg(3) - tg(2), ' t_rest=', st%t_grid - (tg(3) - t0), ' s'
    t0 = omp_get_wtime()

    ! ---- proper crossings: each found in the cell containing the exact crossing point
    ! Worker subroutines avoid OpenMP private(cell) on allocatable-component SlabCell
    ! (nvfortran 26.1 crash hazard) and keep per-thread I64Buf stack-local (no false sharing).
    allocate(tb(0:nt - 1))
    ncross = 0; ninexact = 0; npairs = 0
    !$omp parallel default(shared) reduction(+:ncross, ninexact, npairs)
    call snap_crossings_worker(E, g, ucell, ustart, rval, nu, capt, tb, ncross, ninexact, npairs)
    !$omp end parallel
    if (capt) then
       cc%ncross = ncross; cc%ninexact = ninexact; cc%npairs = npairs
       allocate(cc%cross(max(ncross, 1_int64)))
       j = 0
       do tid = 0, nt - 1
          if (tb(tid)%n > 0) cc%cross(j + 1:j + tb(tid)%n) = tb(tid)%v(1:tb(tid)%n)
          j = j + tb(tid)%n
       end do
    end if
    st%crossings = ncross; st%crossings_inexact = ninexact; st%pair_tests = npairs
    ! ---- seam pixels: edge crossings with the rows y = k*sg (strictly inside the edge), the
    ! exact point (x1 + (x2-x1)(y-y1)/(y2-y1), y) rounded half up like the crossings above
    if (sg > 0) then
       !$omp parallel default(shared)
       call snap_seams_worker(E, sg, wlo, whi, tb)
       !$omp end parallel
    end if
    st%t_cross = omp_get_wtime() - t0; t0 = omp_get_wtime()

    ! ---- hot pixels: all vertices + rounded crossings, unique
    nhot0 = 2*E%n
    do tid = 0, nt - 1
       nhot0 = nhot0 + tb(tid)%n
    end do
    if (nhot0 >= I32LIM) then
       write(*, '(a,i0,a)') 'ERROR: TrapSnapRound: ', nhot0, ' hot pixel candidates in one call (limit 2**31-1)'
       st%anomalies = st%anomalies + 1
       do tid = 0, nt - 1
          if (allocated(tb(tid)%v)) deallocate(tb(tid)%v)
       end do
       call alloc_set(F, 0_int64); return
    end if
    allocate(hk(nhot0), hval(nhot0))
    !$omp parallel do
    do i = 1, E%n
       hk(2*i - 1) = (E%y1(i) + KB)*K31 + (E%x1(i) + KB)
       hk(2*i) = (E%y2(i) + KB)*K31 + (E%x2(i) + KB)
       hval(2*i - 1) = 0; hval(2*i) = 0
    end do
    !$omp end parallel do
    j = 2*E%n
    do tid = 0, nt - 1
       if (tb(tid)%n > 0) then
          hk(j + 1:j + tb(tid)%n) = tb(tid)%v(1:tb(tid)%n)
          hval(j + 1:j + tb(tid)%n) = 0
          j = j + tb(tid)%n
          deallocate(tb(tid)%v)
       end if
       tb(tid)%n = 0
    end do
    call CompactSortPairs(hk, hval, nhot0)
    nhot = 0
    do i = 1, nhot0
       if (i > 1) then
          if (hk(i) == hk(i - 1)) cycle
       end if
       if (windowed) then                                ! band mode: rows rlo..rhi only
          if (hk(i) / K31 - KB < wlo .or. hk(i) / K31 - KB > whi) cycle
       end if
       nhot = nhot + 1
       hk(nhot) = hk(i)
    end do
    if (capt) cc%hot = hk(1:nhot)
    allocate(hpx(nhot), hpy(nhot), hck(nhot))
    deallocate(hval); allocate(hval(nhot))
    !$omp parallel do
    do i = 1, nhot
       hpy(i) = hk(i) / K31 - KB
       hpx(i) = mod(hk(i), K31) - KB
       hck(i) = cell_y(g, hpy(i))*g%ncx + cell_x(g, hpx(i))
       hval(i) = int(i, int32)
    end do
    !$omp end parallel do
    deallocate(hk)
    call CompactSortPairs(hck, hval, nhot)
    call run_starts(hck, nhot, hcell, hstart, nhu)
    st%hot_pixels = nhot
    st%t_hot = omp_get_wtime() - t0; t0 = omp_get_wtime()

    ! ---- hits: (edge, hot pixel) for pixels met by the edge other than its own endpoints
    !$omp parallel default(shared)
    call snap_hits_worker(E, g, ucell, ustart, rval, nu, hcell, hstart, hval, nhu, hpx, hpy, capt, tb)
    !$omp end parallel
    deallocate(rval, ucell, ustart, hval, hcell, hstart, hck)
    tot = 0
    do tid = 0, nt - 1
       tot = tot + tb(tid)%n
    end do
    allocate(hits(max(tot, 1_int64)), dummy(max(tot, 1_int64)))
    j = 0
    do tid = 0, nt - 1
       if (tb(tid)%n > 0) then
          hits(j + 1:j + tb(tid)%n) = tb(tid)%v(1:tb(tid)%n)
          j = j + tb(tid)%n
          deallocate(tb(tid)%v)
       end if
    end do
    deallocate(tb)
    if (tot > 0) dummy(1:tot) = 0
    if (tot > 1) call CompactSortPairs(hits, dummy, tot)
    if (capt) cc%hits = hits(1:tot)
    st%hits = tot
    st%t_hits = omp_get_wtime() - t0; t0 = omp_get_wtime()

    ! ---- fragments: per edge, through the hit pixel centres in order along the edge
    allocate(hoff(E%n + 1), foff(E%n + 1))
    hoff = 0
    do i = 1, tot
       ea = hits(i) / K31
       hoff(ea + 1) = hoff(ea + 1) + 1
    end do
    hoff(1) = 0; foff(1) = 0
    do i = 1, E%n
       ! chain = [start vertex] + hits + [end vertex]; in band mode a vertex outside rows
       ! rlo..rhi is not a chain point (the seam pixel on the band edge takes its place)
       npt_e = hoff(i + 1) + merge(1, 0, E%y1(i) >= wlo .and. E%y1(i) <= whi) &
                           + merge(1, 0, E%y2(i) >= wlo .and. E%y2(i) <= whi)
       foff(i + 1) = foff(i) + max(npt_e - 1, 0_int64)
       hoff(i + 1) = hoff(i) + hoff(i + 1)
    end do
    block
      type(FragSet) :: G
      integer(int64) :: nf, a, b, m, c, r, npt
      integer(int64), allocatable :: ptx(:), pty(:)
      call alloc_set(G, foff(E%n + 1))
      nbad = 0
      !$omp parallel default(shared) private(i, a, b, m, c, r, npt, ptx, pty, h, j, nf)
      allocate(ptx(16), pty(16))
      !$omp do schedule(dynamic, 4096) reduction(+:nbad)
      do i = 1, E%n
         a = hoff(i) + 1; b = hoff(i + 1)
         npt = b - a + 3
         if (npt > size(ptx, kind=int64)) then
            deallocate(ptx, pty); allocate(ptx(2*npt), pty(2*npt))
         end if
         m = 0
         if (E%y1(i) >= wlo .and. E%y1(i) <= whi) then
            m = 1; ptx(1) = E%x1(i); pty(1) = E%y1(i)
         end if
         ! hot pixels sorted by (y, x) ascending; along the edge y is non-decreasing and x is
         ! monotone in the direction of dx, so reverse runs of equal y when dx < 0
         c = a
         do while (c <= b)
            r = c
            do while (r < b)
               if (hpy(mod(hits(r + 1), K31)) /= hpy(mod(hits(c), K31))) exit
               r = r + 1
            end do
            if (E%x2(i) < E%x1(i)) then
               do j = r, c, -1
                  h = mod(hits(j), K31); m = m + 1; ptx(m) = hpx(h); pty(m) = hpy(h)
               end do
            else
               do j = c, r
                  h = mod(hits(j), K31); m = m + 1; ptx(m) = hpx(h); pty(m) = hpy(h)
               end do
            end if
            c = r + 1
         end do
         if (E%y2(i) >= wlo .and. E%y2(i) <= whi) then
            m = m + 1; ptx(m) = E%x2(i); pty(m) = E%y2(i)
         end if
         do j = 1, m - 1
            nf = foff(i) + j
            if (pty(j) == pty(j + 1)) then
               G%x1(nf) = min(ptx(j), ptx(j + 1)); G%x2(nf) = max(ptx(j), ptx(j + 1))
               G%y1(nf) = pty(j); G%y2(nf) = pty(j); G%w(nf) = 0
            else
               G%x1(nf) = ptx(j); G%y1(nf) = pty(j); G%x2(nf) = ptx(j + 1); G%y2(nf) = pty(j + 1)
               G%w(nf) = E%w(i)
               if (pty(j + 1) < pty(j)) then             ! cannot happen (chains are monotone)
                  G%w(nf) = 0; nbad = nbad + 1
               end if
            end if
         end do
      end do
      !$omp end do
      deallocate(ptx, pty)
      !$omp end parallel
      deallocate(hits, dummy, hoff, foff, hpx, hpy)
      if (nbad > 0) then
         write(*, '(a,i0,a)') 'ERROR: TrapSnapRound: ', nbad, ' non-monotone fragments (dropped)'
         st%anomalies = st%anomalies + nbad
      end if
      st%fragments = G%n
      call merge_identical(G, F, st)
      call free_set(G)
    end block
    st%t_frag = omp_get_wtime() - t0
#if defined(MAGPARSER_OFFLOAD)
    if (capt) call snap_gpu_check(E, g, sg, wlo, whi, windowed, F, st, cc)
#endif
  end subroutine snap_core

  !> OpenMP workers for snap_core: stack-local I64Buf eliminates false sharing on tb(tid),
  !> and local SlabCell avoids OpenMP private(cell) on allocatable-component types.
  subroutine snap_crossings_worker(E, g, ucell, ustart, rval, nu, capt, tb, ncross, ninexact, npairs)
    type(FragSet), intent(in) :: E
    type(CellGrid), intent(in) :: g
    integer(int64), intent(in) :: ucell(:), ustart(:), nu
    integer(int32), intent(in) :: rval(:)
    logical, intent(in) :: capt
    type(I64Buf), intent(inout) :: tb(0:)
    integer(int64), intent(inout) :: ncross, ninexact, npairs
    integer :: tid, skind
    integer(int64) :: u, p, q, ea, eb, hx, lc, li, lp
    type(I64Buf) :: lb
    type(SlabCell) :: cell
    tid = omp_get_thread_num()
    lc = 0; li = 0; lp = 0
    !$omp do schedule(dynamic, 64)
    do u = 1, nu
       if (ustart(u + 1) - ustart(u) > K_CROWDED .and. .not. capt) then
          call crowded_cell(E, g, ucell(u), rval(ustart(u):ustart(u + 1) - 1), cell)
          call SlabCrossings(cell, lb, lc, li, lp)
          cycle
       end if
       do p = ustart(u), ustart(u + 1) - 2
          ea = rval(p)
          do q = p + 1, ustart(u + 1) - 1
             eb = rval(q)
             call cross_pair(E%x1(ea), E%y1(ea), E%x2(ea), E%y2(ea), &
                             E%x1(eb), E%y1(eb), E%x2(eb), E%y2(eb), &
                             g%s, g%gx0, g%gy0, g%ncx, g%ncy, ucell(u), skind, hx)
             if (skind == 0) cycle
             lp = lp + 1
             if (skind == 1) cycle
             lc = lc + 1
             if (skind == 3) li = li + 1
             call buf_push(lb, hx)
          end do
       end do
    end do
    !$omp end do
    if (allocated(lb%v)) call move_alloc(lb%v, tb(tid)%v)
    tb(tid)%n = lb%n
    ncross = ncross + lc; ninexact = ninexact + li; npairs = npairs + lp
  end subroutine snap_crossings_worker

  subroutine snap_seams_worker(E, sg, wlo, whi, tb)
    type(FragSet), intent(in) :: E
    integer(int64), intent(in) :: sg, wlo, whi
    type(I64Buf), intent(inout) :: tb(0:)
    integer :: tid
    integer(int64) :: i, ks, ksd, hx, klo, khi
    type(I64Buf) :: lb
    tid = omp_get_thread_num()
    if (allocated(tb(tid)%v)) call move_alloc(tb(tid)%v, lb%v)
    lb%n = tb(tid)%n
    !$omp do schedule(dynamic, 4096)
    do i = 1, E%n
       if (E%y2(i) - E%y1(i) < 2) cycle
       klo = max(fdiv(E%y1(i), sg) + 1, -fdiv(-(wlo - 1), sg))
       khi = min(-fdiv(-E%y2(i), sg) - 1, fdiv(whi + 1, sg))
       do ks = klo, khi
          ksd = E%y2(i) - E%y1(i)
          hx = E%x1(i) + i128_round_div(i128_mul64(E%x2(i) - E%x1(i), ks * sg - E%y1(i)), ksd)
          call buf_push(lb, (ks * sg + KB)*K31 + (hx + KB))
       end do
    end do
    !$omp end do
    if (allocated(lb%v)) call move_alloc(lb%v, tb(tid)%v)
    tb(tid)%n = lb%n
  end subroutine snap_seams_worker

  subroutine snap_hits_worker(E, g, ucell, ustart, rval, nu, hcell, hstart, hval, nhu, hpx, hpy, capt, tb)
    type(FragSet), intent(in) :: E
    type(CellGrid), intent(in) :: g
    integer(int64), intent(in) :: ucell(:), ustart(:), nu, hcell(:), hstart(:), nhu, hpx(:), hpy(:)
    integer(int32), intent(in) :: rval(:), hval(:)
    logical, intent(in) :: capt
    type(I64Buf), intent(inout) :: tb(0:)
    integer :: tid
    integer(int64) :: u, lo, hi, mid, p, q, ea, h, cnt, m
    type(I64Buf) :: lb
    type(SlabCell) :: cell
    tid = omp_get_thread_num()
    !$omp do schedule(dynamic, 64)
    do u = 1, nu
       lo = 1; hi = nhu
       do while (lo < hi)
          mid = (lo + hi) / 2
          if (hcell(mid) < ucell(u)) then
             lo = mid + 1
          else
             hi = mid
          end if
       end do
       if (nhu < 1) cycle
       if (hcell(lo) /= ucell(u)) cycle
       cnt = ustart(u + 1) - ustart(u); m = hstart(lo + 1) - hstart(lo)
       if (min(cnt, m) > 8 .and. cnt*m > K_CROWDED**2/2 .and. .not. capt) then
          call crowded_cell(E, g, ucell(u), rval(ustart(u):ustart(u + 1) - 1), cell)
          call SlabHits(cell, hpx, hpy, hval(hstart(lo):hstart(lo + 1) - 1), lb)
          cycle
       end if
       do q = hstart(lo), hstart(lo + 1) - 1
          h = hval(q)
          do p = ustart(u), ustart(u + 1) - 1
             ea = rval(p)
             if (edge_hits_pixel(E%x1(ea), E%y1(ea), E%x2(ea), E%y2(ea), hpx(h), hpy(h))) call buf_push(lb, ea*K31 + h)
          end do
       end do
    end do
    !$omp end do
    if (allocated(lb%v)) call move_alloc(lb%v, tb(tid)%v)
    tb(tid)%n = lb%n
  end subroutine snap_hits_worker

#if defined(MAGPARSER_OFFLOAD)
  !> MAGPARSER_TRAP_GPU_CHECK=1: run the GPU chain on the same edges and compare every phase
  !> with the CPU result just computed (F, st, cc): registrations (sorted keys and edges, cell
  !> count, largest cell), crossings (counters and the key multiset), hot pixels, hits and the
  !> final fragments, element by element. Prints "TRAP_GPU_CHECK: PASS|FAIL ..." (FAIL adds an
  !> anomaly). F stays the CPU result.
  subroutine snap_gpu_check(E, g, sg, wlo, whi, windowed, F, st, cc)
    type(FragSet), intent(in) :: E, F
    type(CellGrid), intent(in) :: g
    integer(int64), intent(in) :: sg, wlo, whi
    logical, intent(in) :: windowed
    type(TrapMergeStats), intent(inout) :: st
    type(SnapCapture), intent(inout) :: cc
    type(FragSet) :: Fg
    type(TrapMergeStats) :: sk
    type(SnapCapture) :: gc
    integer :: grc
    integer(int64) :: k, n
    logical :: okg, okc, okh, okt, okf
    integer(int32), allocatable :: d1(:)
    call snap_gpu_chain(E%n, E%x1, E%y1, E%x2, E%y2, E%w, g%s, g%gx0, g%gy0, g%ncx, g%ncy, sg, wlo, whi, &
                        windowed, Fg, sk, grc, gc)
    if (grc /= 0) then
       write(*, '(a,i0,a)') 'TRAP_GPU_CHECK: FAIL device chain error rc=', grc, ' (nothing compared)'
       st%anomalies = st%anomalies + 1
       return
    end if
    okg = sk%registrations == st%registrations .and. sk%cells == st%cells .and. sk%max_cell == st%max_cell
    if (okg) then
       n = st%registrations
       okg = all(gc%rkey(1:n) == cc%rkey(1:n)) .and. all(gc%rval(1:n) == cc%rval(1:n))
    end if
    okc = sk%crossings == st%crossings .and. sk%crossings_inexact == st%crossings_inexact .and. &
          sk%pair_tests == st%pair_tests
    n = st%crossings
    if (okc .and. n > 0) then
       allocate(d1(n))
       d1 = 0
       call CompactSortPairs(cc%cross, d1, n)
       d1 = 0
       call CompactSortPairs(gc%cross, d1, n)
       okc = all(gc%cross(1:n) == cc%cross(1:n))
       deallocate(d1)
    end if
    okh = sk%hot_pixels == st%hot_pixels
    n = st%hot_pixels
    if (okh) okh = all(gc%hot(1:n) == cc%hot(1:n))
    okt = sk%hits == st%hits
    n = st%hits
    if (okt) okt = all(gc%hits(1:n) == cc%hits(1:n))
    okf = sk%fragments == st%fragments .and. sk%fragments_merged == st%fragments_merged .and. Fg%n == F%n
    n = F%n
    if (okf) okf = all(Fg%x1(1:n) == F%x1(1:n)) .and. all(Fg%y1(1:n) == F%y1(1:n)) .and. &
                   all(Fg%x2(1:n) == F%x2(1:n)) .and. all(Fg%y2(1:n) == F%y2(1:n)) .and. &
                   all(Fg%w(1:n) == F%w(1:n))
    k = count([okg, okc, okh, okt, okf])
    write(*, '(a,a,5(a,a),a,i0,a,i0,a,i0,a,i0,a,i0,a,i0)') 'TRAP_GPU_CHECK: ', merge('PASS', 'FAIL', k == 5), &
         ' grid=', merge('ok ', 'BAD', okg), ' cross=', merge('ok ', 'BAD', okc), ' hot=', merge('ok ', 'BAD', okh), &
         ' hits=', merge('ok ', 'BAD', okt), ' frag=', merge('ok ', 'BAD', okf), &
         ' registrations=', st%registrations, ' crossings=', st%crossings, ' hot_pixels=', st%hot_pixels, &
         ' hits=', st%hits, ' fragments=', st%fragments, ' merged=', st%fragments_merged
    if (.not. okg) write(*, '(a,6(i0,a))') 'TRAP_GPU_CHECK detail grid: nr ', st%registrations, '/', &
         sk%registrations, ' cells ', st%cells, '/', sk%cells, ' max_cell ', st%max_cell, '/', sk%max_cell
    if (.not. okc) write(*, '(a,6(i0,a))') 'TRAP_GPU_CHECK detail cross: crossings ', st%crossings, '/', &
         sk%crossings, ' inexact ', st%crossings_inexact, '/', sk%crossings_inexact, ' pairs ', &
         st%pair_tests, '/', sk%pair_tests
    if (.not. okf) write(*, '(a,6(i0,a))') 'TRAP_GPU_CHECK detail frag: fragments ', st%fragments, '/', &
         sk%fragments, ' merged ', st%fragments_merged, '/', sk%fragments_merged, ' n ', F%n, '/', Fg%n
    if (k /= 5) st%anomalies = st%anomalies + 1
    if (trap_gpu_profile()) write(*, '(a,10(f0.4,a))') 'TRAP_GPU_CHECK times cpu/gpu: grid ', st%t_grid, '/', &
         sk%t_grid, ' cross ', st%t_cross, '/', sk%t_cross, ' hot ', st%t_hot, '/', sk%t_hot, ' hits ', &
         st%t_hits, '/', sk%t_hits, ' frag ', st%t_frag, '/', sk%t_frag, ' s'
    call free_set(Fg)
  end subroutine snap_gpu_check
#endif

  pure integer(int64) function mix64(a) result(z)
    integer(int64), intent(in) :: a
    z = a + (-7046029254386353131_int64)
    z = ieor(z, shiftr(z, 30)) * (-4658895280553007687_int64)
    z = ieor(z, shiftr(z, 27)) * (-7723592293110705685_int64)
    z = ieor(z, shiftr(z, 31))
  end function mix64

  !> Identical fragments (after snap rounding overlapping fragments are identical) become one,
  !> with the windings added; non-horizontal fragments with total winding 0 are dropped,
  !> horizontal duplicates are dropped. Survivors (the lowest index of each group) keep their
  !> original relative order. Linear in the group sizes (ident_reps), not quadratic.
  subroutine merge_identical(G, F, st)
    type(FragSet), intent(inout) :: G
    type(FragSet), intent(inout) :: F
    type(TrapMergeStats), intent(inout) :: st
    integer(int64), allocatable :: rep(:), pos(:)
    logical, allocatable :: keep(:)
    integer(int64) :: i, m, ndup
    if (G%n >= I32LIM) then
       write(*, '(a,i0,a)') 'ERROR: TrapSnapRound: ', G%n, ' fragments in one call (limit 2**31-1)'
       st%anomalies = st%anomalies + 1
       call alloc_set(F, 0_int64); return
    end if
    allocate(rep(max(G%n, 1_int64)), keep(max(G%n, 1_int64)))
    call ident_reps(G%n, G%x1, G%y1, G%x2, G%y2, rep, ndup)
    if (ndup > 0) then
       do i = 1, G%n                                  ! serial: groups are summed in index order
          if (rep(i) /= i) G%w(rep(i)) = G%w(rep(i)) + G%w(i)
       end do
    end if
    m = 0
    allocate(pos(max(G%n, 1_int64)))
    do i = 1, G%n
       keep(i) = rep(i) == i
       if (keep(i) .and. G%y1(i) /= G%y2(i) .and. G%w(i) == 0) keep(i) = .false.
       if (keep(i)) m = m + 1
       pos(i) = m
    end do
    call alloc_set(F, m)
    !$omp parallel do
    do i = 1, G%n
       if (keep(i)) then
          F%x1(pos(i)) = G%x1(i); F%y1(pos(i)) = G%y1(i)
          F%x2(pos(i)) = G%x2(i); F%y2(pos(i)) = G%y2(i); F%w(pos(i)) = G%w(i)
       end if
    end do
    !$omp end parallel do
    st%fragments_merged = m
  end subroutine merge_identical

  ! ======================================================================= 3. sweep

  !> Serial LSD radix sort of non-negative keys (< 2**63) carrying idx, reusing caller workspace.
  subroutine radix_sort_pairs_ws(key, idx, n, tk, ti)
    integer(int64), intent(inout) :: key(:)
    integer(int64), intent(inout) :: idx(:)
    integer(int64), intent(in) :: n
    integer(int64), allocatable, intent(inout) :: tk(:), ti(:)
    integer(int64) :: cnt(0:2047), i, j, d, s, kk, ii
    integer :: pass
    if (n < 2) return
    if (n < 48) then
       do i = 2, n
          kk = key(i); ii = idx(i); j = i - 1
          do while (j >= 1)
             if (key(j) <= kk) exit
             key(j + 1) = key(j); idx(j + 1) = idx(j); j = j - 1
          end do
          key(j + 1) = kk; idx(j + 1) = ii
       end do
       return
    end if
    call arena_ensure_i64(tk, n); call arena_ensure_i64(ti, n)
    do pass = 0, 5
       cnt = 0
       do i = 1, n
          d = iand(shiftr(key(i), 11*pass), 2047_int64)
          cnt(d) = cnt(d) + 1
       end do
       if (maxval(cnt) == n) cycle
       s = 0
       do d = 0, 2047
          j = cnt(d); cnt(d) = s; s = s + j
       end do
       do i = 1, n
          d = iand(shiftr(key(i), 11*pass), 2047_int64)
          cnt(d) = cnt(d) + 1
          tk(cnt(d)) = key(i); ti(cnt(d)) = idx(i)
       end do
       key(1:n) = tk(1:n); idx(1:n) = ti(1:n)
    end do
  end subroutine radix_sort_pairs_ws

  subroutine radix_sort_pairs(key, idx, n)
    integer(int64), intent(inout) :: key(:)
    integer(int64), intent(inout) :: idx(:)
    integer(int64), intent(in) :: n
    integer(int64), allocatable :: tk(:), ti(:)
    if (n < 2) return
    call radix_sort_pairs_ws(key, idx, n, tk, ti)
  end subroutine radix_sort_pairs

  !> op (default TOP_NONZERO) selects the region: see TrapInside.
  subroutine TrapSweepUnion(F, nbands_req, traps, ntrap, st, op)
    type(FragSet), intent(in) :: F
    integer, intent(in) :: nbands_req
    type(Trapezoid), allocatable, intent(out) :: traps(:)
    integer(int64), intent(out) :: ntrap
    type(TrapMergeStats), intent(inout) :: st
    integer(int32), intent(in), optional :: op
    type(TrapList) :: r1(1)
    integer(int32) :: o1(1)
    o1(1) = TOP_NONZERO
    if (present(op)) o1(1) = op
    call TrapSweepMulti(F, nbands_req, 1, o1, r1, st)
    ntrap = r1(1)%n
    call move_alloc(r1(1)%t, traps)
  end subroutine TrapSweepUnion

  !> Sweep of several region predicates at once (multi-op sweep): one treap walk over the
  !> fragments, per-op boundary flags and outputs; res(q) gets the canonical trapezoids of
  !> ops(q) (identical to separate TrapSweepUnion calls). nops <= MAXOPS.
  !> rows (optional): sweep only rows(1) <= y <= rows(2), as one band; trapezoids are cut there.
  subroutine TrapSweepMulti(F, nbands_req, nops, ops, res, st, rows)
    type(FragSet), intent(in) :: F
    integer, intent(in) :: nbands_req, nops
    integer(int32), intent(in) :: ops(:)
    type(TrapList), intent(inout) :: res(:)
    type(TrapMergeStats), intent(inout) :: st
    integer(int64), intent(in), optional :: rows(2)
    integer(int64), parameter :: NBIN = 65536
    integer(int64) :: ymin, ymax, i, nnh, tot, acc, b, nb, b0, b1, j, span
    integer(int64), allocatable :: hist(:), ybnd(:), bcnt(:), boff(:), bids(:), bpos(:)
    integer :: nbw, nt, q
    real(real64) :: t0

    if (nops < 1 .or. nops > MAXOPS) error stop 'TrapSweepMulti: 1 <= nops <= MAXOPS'
    t0 = omp_get_wtime()
    do q = 1, nops
       res(q)%op = ops(q); res(q)%n = 0
       if (allocated(res(q)%t)) deallocate(res(q)%t)
    end do
    nnh = 0
    ymin = huge(ymin); ymax = -huge(ymax)
    do i = 1, F%n
       if (F%y1(i) == F%y2(i)) cycle
       if (present(rows)) then
          if (F%y2(i) <= rows(1) .or. F%y1(i) >= rows(2)) cycle
       end if
       nnh = nnh + 1
       ymin = min(ymin, F%y1(i)); ymax = max(ymax, F%y2(i))
    end do
    if (nnh == 0) then
       do q = 1, nops
          allocate(res(q)%t(0))
       end do
       st%t_sweep = omp_get_wtime() - t0; return
    end if
    if (omp_in_parallel() .and. omp_get_active_level() >= omp_get_max_active_levels()) then
       nt = 1
    else
       nt = max(1, omp_get_max_threads())
    end if
    nbw = nbands_req
    if (nbw <= 0) then
       if (nt == 1) then
          nbw = 1
       else
          nbw = 8*nt
       end if
    end if
    if (present(rows)) then
       nb = 1
       allocate(ybnd(0:1))
       ybnd = rows
    else
       call band_rows()
    end if
    st%bands = nb
    ! fragments per band
    allocate(bcnt(0:nb - 1), boff(0:nb))
    bcnt = 0
    do i = 1, F%n
       if (F%y1(i) == F%y2(i)) then
          b0 = band_of(ybnd, nb, F%y1(i))
          if (F%y1(i) > ybnd(b0) .and. F%y1(i) < ybnd(b0 + 1)) bcnt(b0) = bcnt(b0) + 1
       else if (F%y2(i) > ybnd(0) .and. F%y1(i) < ybnd(nb)) then
          b0 = band_of(ybnd, nb, F%y1(i)); b1 = band_of(ybnd, nb, F%y2(i) - 1)
          bcnt(b0:b1) = bcnt(b0:b1) + 1
       end if
    end do
    boff(0) = 0
    do b = 0, nb - 1
       boff(b + 1) = boff(b) + bcnt(b)
    end do
    allocate(bids(max(boff(nb), 1_int64)), bpos(0:nb - 1))
    bpos(0:nb - 1) = boff(0:nb - 1)
    do i = 1, F%n
       if (F%y1(i) == F%y2(i)) then
          b0 = band_of(ybnd, nb, F%y1(i))
          if (F%y1(i) > ybnd(b0) .and. F%y1(i) < ybnd(b0 + 1)) then
             bpos(b0) = bpos(b0) + 1; bids(bpos(b0)) = i
          end if
       else if (F%y2(i) > ybnd(0) .and. F%y1(i) < ybnd(nb)) then
          b0 = band_of(ybnd, nb, F%y1(i)); b1 = band_of(ybnd, nb, F%y2(i) - 1)
          do b = b0, b1
             bpos(b) = bpos(b) + 1; bids(bpos(b)) = i
          end do
       end if
    end do
    if (omp_in_parallel()) then
       ! called from inside a parallel region (another thread may be using g_sw): own arenas
       block
         type(Sweep), allocatable :: loc(:)
         allocate(loc(0:nt - 1))
         call sweep_bands(F, nb, ybnd, bids, boff, bcnt, nops, ops, res, st, nt, loc, t0)
         deallocate(loc)
       end block
    else
       if (.not. allocated(g_sw)) then
          allocate(g_sw(0:nt - 1))
       else if (size(g_sw) < nt) then
          deallocate(g_sw)
          allocate(g_sw(0:nt - 1))
       end if
       call sweep_bands(F, nb, ybnd, bids, boff, bcnt, nops, ops, res, st, nt, g_sw, t0)
    end if
  contains
    !> ybnd(0:nb): rows with about the same number of events between them
    subroutine band_rows()
      span = ymax - ymin
      allocate(hist(0:NBIN - 1))
      hist = 0
      do i = 1, F%n
         if (F%y1(i) == F%y2(i)) cycle
         j = ((F%y1(i) - ymin)*NBIN) / (span + 1); hist(j) = hist(j) + 1
         j = ((F%y2(i) - ymin)*NBIN) / (span + 1); hist(j) = hist(j) + 1
      end do
      allocate(ybnd(0:nbw))
      nb = 0; ybnd(0) = ymin
      acc = 0; tot = 2*nnh
      do j = 0, NBIN - 1
         acc = acc + hist(j)
         if (acc*nbw >= (nb + 1)*tot .and. nb + 1 < nbw) then
            i = ymin + ((j + 1)*(span + 1) + NBIN - 1) / NBIN        ! first row of the next bin
            if (i > ybnd(nb) .and. i < ymax) then
               nb = nb + 1; ybnd(nb) = i
            end if
         end if
      end do
      nb = nb + 1; ybnd(nb) = ymax
    end subroutine band_rows
  end subroutine TrapSweepMulti

  !> The band sweeps of TrapSweepMulti with the per-thread arenas SW(0:nt-1), then the gather
  !> and the stitch. The raw trapezoids are gathered in band order (not in the order the threads
  !> finished their bands), and the stitched result is put in canonical order (canon_sort), so
  !> the output is identical for every run, thread count and band count.
  subroutine sweep_bands(F, nb, ybnd, bids, boff, bcnt, nops, ops, res, st, nt, SW, t0)
    type(FragSet), intent(in) :: F
    integer(int64), intent(in) :: nb, ybnd(0:), bids(:), boff(0:), bcnt(0:)
    integer, intent(in) :: nops, nt
    integer(int32), intent(in) :: ops(:)
    type(TrapList), intent(inout) :: res(:)
    type(TrapMergeStats), intent(inout) :: st
    type(Sweep), intent(inout) :: SW(0:)
    real(real64), intent(in) :: t0
    integer(int64), allocatable :: ry1(:), ry2(:), rl(:), rr(:)
    integer(int64), allocatable :: qcnt(:,:), qoff(:,:), qbeg(:), sbeg(:), send(:)
    integer, allocatable :: stid(:)
    integer(int64) :: atot(8), nq, tot, b, i, j, anom
    integer :: tid, q
    real(real64) :: t1, t2
    type(TrapMergeStats) :: sq
    do tid = 0, nt - 1
       SW(tid)%nop = nops
       SW(tid)%ops = TOP_NONZERO
       SW(tid)%ops(1:nops) = ops(1:nops)
       SW(tid)%nout = 0
       SW(tid)%anomalies = 0
       SW(tid)%atype = 0
       SW(tid)%rng = -1831433054_int32
       SW(tid)%n_init = 0; SW(tid)%n_ev = 0; SW(tid)%n_clu = 0
       SW(tid)%t_setup = 0; SW(tid)%t_init = 0; SW(tid)%t_rows = 0; SW(tid)%t_close = 0
    end do
    allocate(sbeg(0:nb - 1), send(0:nb - 1), stid(0:nb - 1))
    !$omp parallel do schedule(dynamic, 1) private(tid)
    do b = 0, nb - 1
       tid = omp_get_thread_num()
       stid(b) = tid; sbeg(b) = SW(tid)%nout
       call sweep_band(F, bids(boff(b) + 1:boff(b + 1)), bcnt(b), ybnd(b), ybnd(b + 1), SW(tid))
       send(b) = SW(tid)%nout
    end do
    !$omp end parallel do
    tot = 0
    atot = 0
    anom = 0
    do tid = 0, nt - 1
       tot = tot + SW(tid)%nout
       anom = anom + SW(tid)%anomalies
       atot = atot + SW(tid)%atype
    end do
    st%anomalies = st%anomalies + anom
    if (tot >= I32LIM) then
       write(*, '(a,i0,a)') 'ERROR: TrapSweepMulti: ', tot, ' raw trapezoids in one call (limit 2**31-1)'
       st%anomalies = st%anomalies + 1
       do q = 1, nops
          allocate(res(q)%t(0)); res(q)%anomalies = anom + 1
       end do
       return
    end if
    if (any(atot /= 0)) write(*, '(a,8(1x,i0))') 'TrapSweepUnion anomaly types:', atot
    if (sweep_profile()) write(*, '(a,i0,a,i0,a,i0,a,i0,a,i0,a,4(f0.2,a),f0.2)') 'SWEEPPROFILE nops=', nops, &
         ' bands=', nb, ' init=', sum(SW(0:nt - 1)%n_init), ' events=', sum(SW(0:nt - 1)%n_ev), &
         ' clusters=', sum(SW(0:nt - 1)%n_clu), ' thread-s setup=', sum(SW(0:nt - 1)%t_setup), ' init=', &
         sum(SW(0:nt - 1)%t_init), ' rows=', sum(SW(0:nt - 1)%t_rows), ' close=', &
         sum(SW(0:nt - 1)%t_close), ' max_thread_rows=', maxval(SW(0:nt - 1)%t_rows)
    st%traps_raw = st%traps_raw + tot
    t1 = omp_get_wtime()
    st%t_sweep = st%t_sweep + (t1 - t0)
    ! per-(op, band) counts and offsets (op-major, then band order), parallel scatter
    allocate(qcnt(nops, 0:nb - 1), qoff(nops, 0:nb - 1))
    !$omp parallel do private(i, q, tid)
    do b = 0, nb - 1
       qcnt(:, b) = 0
       tid = stid(b)
       do i = sbeg(b) + 1, send(b)
          q = SW(tid)%outq(i); qcnt(q, b) = qcnt(q, b) + 1
       end do
    end do
    !$omp end parallel do
    allocate(qbeg(nops + 1))
    j = 0
    do q = 1, nops
       qbeg(q) = j
       do b = 0, nb - 1
          qoff(q, b) = j; j = j + qcnt(q, b)
       end do
    end do
    qbeg(nops + 1) = j
    allocate(ry1(max(j, 1_int64)), ry2(max(j, 1_int64)), rl(max(j, 1_int64)), rr(max(j, 1_int64)))
    !$omp parallel do private(i, q, nq, tid)
    do b = 0, nb - 1
       tid = stid(b)
       do i = sbeg(b) + 1, send(b)
          q = SW(tid)%outq(i)
          qoff(q, b) = qoff(q, b) + 1; nq = qoff(q, b)
          ry1(nq) = SW(tid)%oy1(i); ry2(nq) = SW(tid)%oy2(i)
          rl(nq) = SW(tid)%outl(i); rr(nq) = SW(tid)%outr(i)
       end do
    end do
    !$omp end parallel do
    t2 = omp_get_wtime()
    do q = 1, nops
       nq = qbeg(q + 1) - qbeg(q)
       sq = TrapMergeStats()
       associate (a1 => ry1(qbeg(q) + 1:qbeg(q + 1)), a2 => ry2(qbeg(q) + 1:qbeg(q + 1)), &
                  a3 => rl(qbeg(q) + 1:qbeg(q + 1)), a4 => rr(qbeg(q) + 1:qbeg(q + 1)))
       if (stitch_all()) then
          call stitch(F, a1, a2, a3, a4, nq, res(q)%t, res(q)%n, sq)
       else
          call stitch(F, a1, a2, a3, a4, nq, res(q)%t, res(q)%n, sq, ybnd, nb)
       end if
       end associate
       ! per-op statistics: the sweep's anomalies are shared by all ops of one joint sweep
       res(q)%traps_raw = nq; res(q)%boxes = sq%boxes; res(q)%anomalies = anom + sq%anomalies
       st%anomalies = st%anomalies + sq%anomalies
       st%boxes = st%boxes + sq%boxes
       st%traps = st%traps + res(q)%n
    end do
    if (sweep_profile()) write(*, '(a,f0.3,a,f0.3)') 'SWEEPPROFILE gather=', t2 - t1, ' stitch=', omp_get_wtime() - t2
    st%t_stitch = st%t_stitch + (omp_get_wtime() - t1)
  end subroutine sweep_bands

  pure integer(int64) function band_of(ybnd, nb, y) result(b)
    integer(int64), intent(in) :: ybnd(0:), nb, y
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
    b = lo
  end function band_of

  ! ---------------------------------------------------------------- treap

  subroutine tr_pull(S, n)
    type(Sweep), intent(inout) :: S
    integer(int32), intent(in) :: n
    integer :: q
    integer(int32) :: l, r
    l = S%lc(n); r = S%rc(n)
    S%sw(n) = S%w(n) + S%sw(l) + S%sw(r)
    do q = 1, S%nop
       S%slb(q, n) = S%flb(q, n) + S%slb(q, l) + S%slb(q, r)
       S%srb(q, n) = S%frb(q, n) + S%srb(q, l) + S%srb(q, r)
    end do
  end subroutine tr_pull

  subroutine tr_pull_up(S, n0)
    type(Sweep), intent(inout) :: S
    integer(int32), intent(in) :: n0
    integer(int32) :: n
    n = n0
    do while (n /= 0)
       call tr_pull(S, n)
       n = S%par(n)
    end do
  end subroutine tr_pull_up

  !> Rotate x above its parent.
  subroutine tr_rotate_up(S, x)
    type(Sweep), intent(inout) :: S
    integer(int32), intent(in) :: x
    integer(int32) :: p, g, b
    p = S%par(x); g = S%par(p)
    if (S%lc(p) == x) then
       b = S%rc(x); S%lc(p) = b; S%rc(x) = p
    else
       b = S%lc(x); S%rc(p) = b; S%lc(x) = p
    end if
    if (b /= 0) S%par(b) = p
    S%par(p) = x; S%par(x) = g
    if (g == 0) then
       S%root = x
    else if (S%lc(g) == p) then
       S%lc(g) = x
    else
       S%rc(g) = x
    end if
    call tr_pull(S, p); call tr_pull(S, x)
  end subroutine tr_rotate_up

  !> Sign of x_a(y) - x_b(y) at the current row (exact).
  integer(int32) function x_cmp(S, a, b) result(c)
    type(Sweep), intent(in) :: S
    integer(int32), intent(in) :: a, b
    real(real64) :: xa, xb
    type(i128) :: t
    xa = real(S%x1(a), real64) + real(S%y - S%y1(a), real64)*real(S%dx(a), real64)/real(S%dy(a), real64)
    xb = real(S%x1(b), real64) + real(S%y - S%y1(b), real64)*real(S%dx(b), real64)/real(S%dy(b), real64)
    if (xa < xb - 1.0e-3_real64) then
       c = -1; return
    else if (xa > xb + 1.0e-3_real64) then
       c = 1; return
    end if
    t = i128_add(i128_mul64((S%x1(a) - S%x1(b))*S%dy(a), S%dy(b)), &
                 i128_mul64((S%y - S%y1(a))*S%dx(a), S%dy(b)))
    t = i128_sub(t, i128_mul64((S%y - S%y1(b))*S%dx(b), S%dy(a)))
    c = i128_sign(t)
  end function x_cmp

  !> Sign of x_n(y) - X at the current row (exact, int64 under I0).
  pure integer(int32) function x_cmp_int(S, n, X) result(c)
    type(Sweep), intent(in) :: S
    integer(int32), intent(in) :: n
    integer(int64), intent(in) :: X
    integer(int64) :: v
    v = (S%x1(n) - X)*S%dy(n) + (S%y - S%y1(n))*S%dx(n)
    c = 0
    if (v < 0) c = -1
    if (v > 0) c = 1
  end function x_cmp_int

  !> a left of b just above the current row.
  logical function tr_less(S, a, b) result(lt)
    type(Sweep), intent(inout) :: S
    integer(int32), intent(in) :: a, b
    integer(int32) :: c
    integer(int64) :: sa, sb
    c = x_cmp(S, a, b)
    if (c /= 0) then
       lt = c < 0; return
    end if
    sa = S%dx(a)*S%dy(b); sb = S%dx(b)*S%dy(a)
    if (sa /= sb) then
       lt = sa < sb; return
    end if
    S%anomalies = S%anomalies + 1; S%atype(1) = S%atype(1) + 1
    lt = S%gid(a) < S%gid(b)
  end function tr_less

  integer(int32) function next_pri(S) result(p)
    type(Sweep), intent(inout) :: S
    S%rng = ieor(S%rng, shiftl(S%rng, 13))
    S%rng = ieor(S%rng, shiftr(S%rng, 17))
    S%rng = ieor(S%rng, shiftl(S%rng, 5))
    p = S%rng
  end function next_pri

  subroutine tr_insert(S, e)
    type(Sweep), intent(inout) :: S
    integer(int32), intent(in) :: e
    integer(int32) :: cur
    S%lc(e) = 0; S%rc(e) = 0; S%par(e) = 0; S%flb(:, e) = 0; S%frb(:, e) = 0
    S%pri(e) = next_pri(S)
    call tr_pull(S, e)
    if (S%root == 0) then
       S%root = e; return
    end if
    cur = S%root
    do
       if (tr_less(S, e, cur)) then
          if (S%lc(cur) == 0) then
             S%lc(cur) = e; exit
          end if
          cur = S%lc(cur)
       else
          if (S%rc(cur) == 0) then
             S%rc(cur) = e; exit
          end if
          cur = S%rc(cur)
       end if
    end do
    S%par(e) = cur
    do while (S%par(e) /= 0)
       if (S%pri(e) <= S%pri(S%par(e))) exit
       call tr_rotate_up(S, e)
    end do
    call tr_pull_up(S, S%par(e))
  end subroutine tr_insert

  subroutine tr_delete(S, e)
    type(Sweep), intent(inout) :: S
    integer(int32), intent(in) :: e
    integer(int32) :: c, p
    do while (S%lc(e) /= 0 .or. S%rc(e) /= 0)
       if (S%lc(e) == 0) then
          c = S%rc(e)
       else if (S%rc(e) == 0) then
          c = S%lc(e)
       else if (S%pri(S%lc(e)) > S%pri(S%rc(e))) then
          c = S%lc(e)
       else
          c = S%rc(e)
       end if
       call tr_rotate_up(S, c)
    end do
    p = S%par(e)
    if (p == 0) then
       S%root = 0
    else if (S%lc(p) == e) then
       S%lc(p) = 0
    else
       S%rc(p) = 0
    end if
    S%par(e) = 0
    call tr_pull_up(S, p)
  end subroutine tr_delete

  integer(int32) function tr_first(S) result(n)
    type(Sweep), intent(in) :: S
    n = S%root
    if (n == 0) return
    do while (S%lc(n) /= 0)
       n = S%lc(n)
    end do
  end function tr_first

  integer(int32) function tr_succ(S, n0) result(n)
    type(Sweep), intent(in) :: S
    integer(int32), intent(in) :: n0
    integer(int32) :: p
    n = n0
    if (S%rc(n) /= 0) then
       n = S%rc(n)
       do while (S%lc(n) /= 0)
          n = S%lc(n)
       end do
       return
    end if
    p = S%par(n)
    do while (p /= 0)
       if (S%lc(p) == n) exit
       n = p; p = S%par(n)
    end do
    n = p
  end function tr_succ

  !> Last node with x(y) < X (0 if none).
  integer(int32) function tr_last_lt(S, X) result(cand)
    type(Sweep), intent(in) :: S
    integer(int64), intent(in) :: X
    integer(int32) :: n
    cand = 0; n = S%root
    do while (n /= 0)
       if (x_cmp_int(S, n, X) < 0) then
          cand = n; n = S%rc(n)
       else
          n = S%lc(n)
       end if
    end do
  end function tr_last_lt

  !> First node with x(y) > X (0 if none).
  integer(int32) function tr_first_gt(S, X) result(cand)
    type(Sweep), intent(in) :: S
    integer(int64), intent(in) :: X
    integer(int32) :: n
    cand = 0; n = S%root
    do while (n /= 0)
       if (x_cmp_int(S, n, X) > 0) then
          cand = n; n = S%lc(n)
       else
          n = S%rc(n)
       end if
    end do
  end function tr_first_gt

  !> Sum of w over all nodes up to and including n.
  integer(int64) function tr_prefix_w(S, n0) result(tot)
    type(Sweep), intent(in) :: S
    integer(int32), intent(in) :: n0
    integer(int32) :: n, p
    n = n0
    tot = S%sw(S%lc(n)) + S%w(n)
    p = S%par(n)
    do while (p /= 0)
       if (S%rc(p) == n) tot = tot + S%sw(S%lc(p)) + S%w(p)
       n = p; p = S%par(n)
    end do
  end function tr_prefix_w

  !> Last node at or before n with the left-boundary flag (0 if none).
  integer(int32) function tr_pred_lb(S, n0, q) result(r)
    type(Sweep), intent(in) :: S
    integer(int32), intent(in) :: n0
    integer, intent(in) :: q
    integer(int32) :: n, p, t
    r = 0
    n = n0
    if (S%flb(q, n) /= 0) then
       r = n; return
    end if
    t = S%lc(n)
    if (S%slb(q, t) > 0) then
       r = max_lb(S, t, q); return
    end if
    p = S%par(n)
    do while (p /= 0)
       if (S%rc(p) == n) then
          if (S%flb(q, p) /= 0) then
             r = p; return
          end if
          if (S%slb(q, S%lc(p)) > 0) then
             r = max_lb(S, S%lc(p), q); return
          end if
       end if
       n = p; p = S%par(n)
    end do
  end function tr_pred_lb

  integer(int32) function max_lb(S, t0, q) result(t)
    type(Sweep), intent(in) :: S
    integer(int32), intent(in) :: t0
    integer, intent(in) :: q
    t = t0
    do
       if (S%slb(q, S%rc(t)) > 0) then
          t = S%rc(t)
       else if (S%flb(q, t) /= 0) then
          return
       else
          t = S%lc(t)
       end if
    end do
  end function max_lb

  !> First node at or after n with the right-boundary flag (0 if none).
  integer(int32) function tr_succ_rb(S, n0, q) result(r)
    type(Sweep), intent(in) :: S
    integer(int32), intent(in) :: n0
    integer, intent(in) :: q
    integer(int32) :: n, p, t
    r = 0
    n = n0
    if (S%frb(q, n) /= 0) then
       r = n; return
    end if
    t = S%rc(n)
    if (S%srb(q, t) > 0) then
       r = min_rb(S, t, q); return
    end if
    p = S%par(n)
    do while (p /= 0)
       if (S%lc(p) == n) then
          if (S%frb(q, p) /= 0) then
             r = p; return
          end if
          if (S%srb(q, S%rc(p)) > 0) then
             r = min_rb(S, S%rc(p), q); return
          end if
       end if
       n = p; p = S%par(n)
    end do
  end function tr_succ_rb

  integer(int32) function min_rb(S, t0, q) result(t)
    type(Sweep), intent(in) :: S
    integer(int32), intent(in) :: t0
    integer, intent(in) :: q
    t = t0
    do
       if (S%srb(q, S%lc(t)) > 0) then
          t = S%lc(t)
       else if (S%frb(q, t) /= 0) then
          return
       else
          t = S%rc(t)
       end if
    end do
  end function min_rb

  !> Set the boundary flags of op q (q = 0: every op) on node n; lb/rb < 0 keep the flag.
  subroutine tr_set_flags(S, n, lb, rb, q)
    type(Sweep), intent(inout) :: S
    integer(int32), intent(in) :: n
    integer, intent(in) :: lb, rb, q
    if (q == 0) then
       if (lb >= 0) S%flb(1:S%nop, n) = int(lb, int8)
       if (rb >= 0) S%frb(1:S%nop, n) = int(rb, int8)
    else
       if (lb >= 0) S%flb(q, n) = int(lb, int8)
       if (rb >= 0) S%frb(q, n) = int(rb, int8)
    end if
    call tr_pull_up(S, n)
  end subroutine tr_set_flags

  ! ---------------------------------------------------------------- band sweep

  logical function same_line(S, a, b)
    type(Sweep), intent(in) :: S
    integer(int32), intent(in) :: a, b
    if (a == b) then
       same_line = .true.; return
    end if
    same_line = S%dx(a)*S%dy(b) == S%dx(b)*S%dy(a) .and. &
                (S%x1(b) - S%x1(a))*S%dy(a) == (S%y1(b) - S%y1(a))*S%dx(a)
  end function same_line

  subroutine emit(S, q, ya, yb, l, r)
    type(Sweep), intent(inout) :: S
    integer, intent(in) :: q
    integer(int64), intent(in) :: ya, yb
    integer(int32), intent(in) :: l, r
    integer(int64), allocatable :: t(:)
    integer(int8), allocatable :: t8(:)
    integer(int64) :: m
    if (yb <= ya) then
       if (yb < ya) then
          S%anomalies = S%anomalies + 1; S%atype(2) = S%atype(2) + 1
       end if
       return
    end if
    if (S%nout >= size(S%oy1, kind=int64)) then
       m = 2*size(S%oy1, kind=int64)
       allocate(t(m)); t(1:S%nout) = S%oy1(1:S%nout); call move_alloc(t, S%oy1)
       allocate(t(m)); t(1:S%nout) = S%oy2(1:S%nout); call move_alloc(t, S%oy2)
       allocate(t(m)); t(1:S%nout) = S%outl(1:S%nout); call move_alloc(t, S%outl)
       allocate(t(m)); t(1:S%nout) = S%outr(1:S%nout); call move_alloc(t, S%outr)
       allocate(t8(m)); t8(1:S%nout) = S%outq(1:S%nout); call move_alloc(t8, S%outq)
    end if
    S%nout = S%nout + 1
    S%outq(S%nout) = int(q, int8)
    S%oy1(S%nout) = ya; S%oy2(S%nout) = yb
    S%outl(S%nout) = S%gid(l); S%outr(S%nout) = S%gid(r)
  end subroutine emit

  !> Capacity n for the interval arrays (contents not kept); S%seq is only created here (it is
  !> grown, keeping its contents, by grow_seq).
  subroutine grow_work(S, n)
    type(Sweep), intent(inout) :: S
    integer, intent(in) :: n
    integer :: m
    if (.not. allocated(S%seq)) allocate(S%seq(max(64, n)))
    if (allocated(S%oL)) then
       if (size(S%oL, 1) >= n .and. size(S%nL) >= n .and. size(S%oL, 2) == S%nop) return
       deallocate(S%oL, S%oR, S%nL, S%nR, S%oLin, S%oRin, S%nLin, S%nRin, S%used, S%oys, S%nys)
    end if
    m = max(64, 2*n)
    allocate(S%oL(m, S%nop), S%oR(m, S%nop), S%nL(m), S%nR(m), S%oLin(m, S%nop), &
             S%oRin(m, S%nop), S%nLin(m), S%nRin(m), S%used(m), S%oys(m, S%nop), S%nys(m))
  end subroutine grow_work

  !> Capacity for the new-interval arrays (old-interval arrays are kept).
  subroutine grow_new(S, n)
    type(Sweep), intent(inout) :: S
    integer, intent(in) :: n
    integer :: m
    if (size(S%nL) >= n) return
    m = max(2*n, size(S%oL, 1))
    deallocate(S%nL, S%nR, S%nLin, S%nRin, S%nys, S%used)
    allocate(S%nL(m), S%nR(m), S%nLin(m), S%nRin(m), S%nys(m), S%used(m))
  end subroutine grow_new

  !> Active nodes strictly between L and R (L = 0: from the first) into S%seq.
  subroutine collect_seq(S, L, R)
    type(Sweep), intent(inout) :: S
    integer(int32), intent(in) :: L, R
    integer(int32) :: n
    S%nseq = 0
    if (L == 0) then
       n = tr_first(S)
    else
       n = tr_succ(S, L)
    end if
    do while (n /= 0 .and. n /= R)
       if (S%nseq + 2 > size(S%seq)) call grow_seq(S)
       S%nseq = S%nseq + 1
       S%seq(S%nseq) = n
       n = tr_succ(S, n)
    end do
  end subroutine collect_seq

  subroutine grow_seq(S)
    type(Sweep), intent(inout) :: S
    integer(int32), allocatable :: t(:)
    allocate(t(2*size(S%seq)))
    t(1:S%nseq) = S%seq(1:S%nseq)
    call move_alloc(t, S%seq)
  end subroutine grow_seq

  !> Maximal inside intervals touching the span (L, R): IL/IR are their bounding nodes, ILin /
  !> IRin tell whether the bound lies in S%seq (else it is the left boundary A at or before L,
  !> or the right boundary B at or after R). wend = winding just left of R.
  subroutine build_iv(S, q, W0, L, R, IL, IR, ILin, IRin, ni, wend)
    type(Sweep), intent(inout) :: S
    integer, intent(in) :: q
    integer(int64), intent(in) :: W0
    integer(int32), intent(in) :: L, R
    integer(int32), intent(inout) :: IL(:), IR(:)
    logical, intent(inout) :: ILin(:), IRin(:)
    integer, intent(out) :: ni
    integer(int64), intent(out) :: wend
    integer(int64) :: W
    integer(int32) :: n, curL, A, B
    logical :: prev, now, curLin
    integer :: k
    ni = 0; W = W0; prev = TrapInside(S%ops(q), W0)
    curL = 0; curLin = .false.
    if (prev) then
       A = 0
       if (L /= 0) A = tr_pred_lb(S, L, q)
       if (A == 0) then
          S%anomalies = S%anomalies + 1; S%atype(3) = S%atype(3) + 1
       end if
       curL = A
    end if
    do k = 1, S%nseq
       n = S%seq(k)
       W = W + S%w(n)
       now = TrapInside(S%ops(q), W)
       if (prev .and. .not. now) then
          ni = ni + 1; IL(ni) = curL; IR(ni) = n; ILin(ni) = curLin; IRin(ni) = .true.
       else if (.not. prev .and. now) then
          curL = n; curLin = .true.
       end if
       prev = now
    end do
    if (prev) then
       B = 0
       if (R /= 0) B = tr_succ_rb(S, R, q)
       if (B == 0) then
          S%anomalies = S%anomalies + 1; S%atype(4) = S%atype(4) + 1
       end if
       ni = ni + 1; IL(ni) = curL; IR(ni) = B; ILin(ni) = curLin; IRin(ni) = .false.
    end if
    wend = W
  end subroutine build_iv

  subroutine process_cluster(S, xa, xb, ends, e0, e1, starts, s0, s1)
    type(Sweep), intent(inout) :: S
    integer(int64), intent(in) :: xa, xb
    integer(int32), intent(in) :: ends(:), starts(:)
    integer(int64), intent(in) :: e0, e1, s0, s1
    integer(int32) :: L, R, n
    integer(int64) :: W0, wold, wnew
    integer :: nold, nnew, k, j, jj, q
    integer(int64) :: i
    L = tr_last_lt(S, xa)
    R = tr_first_gt(S, xb)
    W0 = 0
    if (L /= 0) W0 = tr_prefix_w(S, L)
    call collect_seq(S, L, R)
    call grow_work(S, S%nseq + 2)
    ! old intervals of every op (before the structure changes)
    do q = 1, S%nop
       call build_iv(S, q, W0, L, R, S%oL(:, q), S%oR(:, q), S%oLin(:, q), S%oRin(:, q), nold, wold)
       S%nold(q) = nold
       do k = 1, nold
          if (S%oL(k, q) == 0 .or. S%oR(k, q) == 0) cycle
          S%oys(k, q) = S%rec_y(q, S%oL(k, q))
          if (S%rec_r(q, S%oL(k, q)) /= S%oR(k, q)) then
             S%anomalies = S%anomalies + 1; S%atype(5) = S%atype(5) + 1
          end if
       end do
    end do
    ! shared structural update
    do i = e0, e1
       call tr_delete(S, ends(i))
    end do
    do k = 1, S%nseq
       n = S%seq(k)
       if (S%y2(n) /= S%y) call tr_set_flags(S, n, 0, 0, 0)
    end do
    do i = s0, s1
       call tr_insert(S, starts(i))
    end do
    call collect_seq(S, L, R)
    call grow_new(S, S%nseq + 2)
    ! new intervals, matching and emission per op
    do q = 1, S%nop
       nold = S%nold(q)
       call build_iv(S, q, W0, L, R, S%nL, S%nR, S%nLin, S%nRin, nnew, wnew)
       if (q == 1 .and. wnew /= wold) then
          S%anomalies = S%anomalies + 1; S%atype(6) = S%atype(6) + 1
       end if
       ! match new intervals with old ones bounded by the same two lines. Both lists are in x
       ! order at row y (by their left boundary, which is exact at y), and a match has the same
       ! left line, hence the same x: one merge pass (two pointers) instead of all pairs. At most
       ! one active fragment lies on a line, so the match is unique (same result as the first
       ! unused match of an all-pairs scan).
       S%used(1:max(nold, 1)) = .false.
       j = 1
       do k = 1, nnew
          S%nys(k) = S%y
          if (S%nL(k) == 0 .or. S%nR(k) == 0) cycle
          do while (j <= nold)                       ! skip old intervals left of new interval k
             if (S%oL(j, q) /= 0) then
                if (x_cmp(S, S%oL(j, q), S%nL(k)) >= 0) exit
             end if
             j = j + 1
          end do
          jj = j
          do while (jj <= nold)                      ! old intervals whose left boundary is at the same x
             if (S%oL(jj, q) /= 0) then
                if (x_cmp(S, S%oL(jj, q), S%nL(k)) > 0) exit
                if (.not. S%used(jj) .and. S%oR(jj, q) /= 0) then
                   if (same_line(S, S%oL(jj, q), S%nL(k)) .and. same_line(S, S%oR(jj, q), S%nR(k))) then
                      S%used(jj) = .true.; S%nys(k) = S%oys(jj, q); exit
                   end if
                end if
             end if
             jj = jj + 1
          end do
       end do
       do j = 1, nold
          if (S%used(j) .or. S%oL(j, q) == 0 .or. S%oR(j, q) == 0) cycle
          call emit(S, q, S%oys(j, q), S%y, S%oL(j, q), S%oR(j, q))
       end do
       do k = 1, nnew
          if (S%nL(k) == 0 .or. S%nR(k) == 0) cycle
          S%rec_y(q, S%nL(k)) = S%nys(k); S%rec_r(q, S%nL(k)) = S%nR(k)
          if (S%nLin(k)) call tr_set_flags(S, S%nL(k), 1, -1, q)
          if (S%nRin(k)) call tr_set_flags(S, S%nR(k), -1, 1, q)
       end do
    end do
  end subroutine process_cluster

  !> a(1:k, 0:n) capacity (contents not kept); first extent must equal k.
  subroutine ensure2_i32(a, k, n)
    integer(int32), allocatable, intent(inout) :: a(:,:)
    integer, intent(in) :: k
    integer(int64), intent(in) :: n
    integer(int64) :: m
    if (allocated(a)) then
       if (size(a, 1) == k .and. ubound(a, 2, kind=int64) >= n) return
       ! grow geometrically only when the rows run out; a change of the op count k alone
       ! keeps the capacity (doubling on every k change grew without bound when merges
       ! (k = 1) and multi-op Booleans alternated on one arena: TB-sized ALLOCATE requests)
       m = ubound(a, 2, kind=int64)
       if (n > m) m = max(n, 2_int64*m)
       deallocate(a)
    else
       m = max(n, 256_int64)
    end if
    allocate(a(k, 0:m))
  end subroutine ensure2_i32

  subroutine ensure2_i64(a, k, n)
    integer(int64), allocatable, intent(inout) :: a(:,:)
    integer, intent(in) :: k
    integer(int64), intent(in) :: n
    integer(int64) :: m
    if (allocated(a)) then
       if (size(a, 1) == k .and. ubound(a, 2, kind=int64) >= n) return
       ! grow geometrically only when the rows run out; a change of the op count k alone
       ! keeps the capacity (doubling on every k change grew without bound when merges
       ! (k = 1) and multi-op Booleans alternated on one arena: TB-sized ALLOCATE requests)
       m = ubound(a, 2, kind=int64)
       if (n > m) m = max(n, 2_int64*m)
       deallocate(a)
    else
       m = max(n, 256_int64)
    end if
    allocate(a(k, 0:m))
  end subroutine ensure2_i64

  subroutine ensure2_i8(a, k, n)
    integer(int8), allocatable, intent(inout) :: a(:,:)
    integer, intent(in) :: k
    integer(int64), intent(in) :: n
    integer(int64) :: m
    if (allocated(a)) then
       if (size(a, 1) == k .and. ubound(a, 2, kind=int64) >= n) return
       ! grow geometrically only when the rows run out; a change of the op count k alone
       ! keeps the capacity (doubling on every k change grew without bound when merges
       ! (k = 1) and multi-op Booleans alternated on one arena: TB-sized ALLOCATE requests)
       m = ubound(a, 2, kind=int64)
       if (n > m) m = max(n, 2_int64*m)
       deallocate(a)
    else
       m = max(n, 256_int64)
    end if
    allocate(a(k, 0:m))
  end subroutine ensure2_i8

  !> Sweep one band [ylo, yhi]: fragments ids(1:nid) (global indices into F).
  !> Reuses thread-local persistent arena buffers inside S (zero per-band alloc/free after warmup).
  subroutine sweep_band(F, ids, nid, ylo, yhi, S)
    type(FragSet), intent(in) :: F
    integer(int64), intent(in) :: ids(:), nid, ylo, yhi
    type(Sweep), intent(inout) :: S
    integer(int64) :: i, g, nn, nh, ns, ne, ni, y, ps, pe, ph, ys, ye, yh, pe1, ps1, ph1, xa, xb
    integer(int64) :: nc, c, c2
    integer(int64) :: qe, qs, qh, x0, x1v, which
    integer(int32) :: n, curL, R
    integer(int64) :: W
    logical :: now, prevq(MAXOPS)
    integer(int32) :: curLq(MAXOPS)
    integer :: q
    integer(int64), parameter :: BIG = huge(1_int64)
    real(real64) :: tq0, tq1

    tq0 = omp_get_wtime()
    S%rng = -1831433054_int32          ! treap priorities depend on the band only, not on the thread
    nn = 0; nh = 0
    do i = 1, nid
       if (F%y1(ids(i)) == F%y2(ids(i))) then
          nh = nh + 1
       else
          nn = nn + 1
       end if
    end do
    S%nn = int(nn, int32)
    call arena_ensure0_i64(S%x1, nn); call arena_ensure0_i64(S%y1, nn)
    call arena_ensure0_i64(S%x2, nn); call arena_ensure0_i64(S%y2, nn)
    call arena_ensure0_i64(S%dx, nn); call arena_ensure0_i64(S%dy, nn)
    call arena_ensure0_i64(S%w, nn)
    call arena_ensure0_i64(S%sw, nn); call arena_ensure0_i64(S%gid, nn)
    call arena_ensure0_i32(S%lc, nn); call arena_ensure0_i32(S%rc, nn)
    call arena_ensure0_i32(S%par, nn); call arena_ensure0_i32(S%pri, nn)
    call ensure2_i32(S%slb, S%nop, nn); call ensure2_i32(S%srb, S%nop, nn)
    call ensure2_i32(S%rec_r, S%nop, nn); call ensure2_i64(S%rec_y, S%nop, nn)
    call ensure2_i8(S%flb, S%nop, nn); call ensure2_i8(S%frb, S%nop, nn)
    S%lc(0:nn) = 0; S%rc(0:nn) = 0; S%par(0:nn) = 0; S%sw(0:nn) = 0; S%w(0:nn) = 0
    S%slb(:, 0:nn) = 0; S%srb(:, 0:nn) = 0; S%flb(:, 0:nn) = 0; S%frb(:, 0:nn) = 0
    S%dy(0) = 1; S%dx(0) = 0; S%x1(0) = 0; S%y1(0) = 0; S%rec_y(:, 0:nn) = 0; S%rec_r(:, 0:nn) = 0
    if (.not. allocated(S%oy1)) then
       allocate(S%oy1(65536), S%oy2(65536), S%outl(65536), S%outr(65536), S%outq(65536))
    end if
    S%root = 0
    call grow_work(S, 64)
    call arena_ensure_i64(S%sk, max(nn, 1_int64)); call arena_ensure_i64(S%sv, max(nn, 1_int64))
    call arena_ensure_i64(S%ek, max(nn, 1_int64)); call arena_ensure_i64(S%ev, max(nn, 1_int64))
    call arena_ensure_i64(S%hk, max(nh, 1_int64)); call arena_ensure_i64(S%hv, max(nh, 1_int64))
    call arena_ensure_i64(S%iv, max(nn, 1_int64))
    nn = 0; nh = 0; ns = 0; ne = 0; ni = 0
    do i = 1, nid
       g = ids(i)
       if (F%y1(g) == F%y2(g)) then
          nh = nh + 1; S%hk(nh) = (F%y1(g) + KB)*K31 + (F%x1(g) + KB); S%hv(nh) = g
          cycle
       end if
       nn = nn + 1
       S%x1(nn) = F%x1(g); S%y1(nn) = F%y1(g); S%x2(nn) = F%x2(g); S%y2(nn) = F%y2(g)
       S%dx(nn) = F%x2(g) - F%x1(g); S%dy(nn) = F%y2(g) - F%y1(g)
       S%w(nn) = F%w(g); S%gid(nn) = g
       if (F%y1(g) <= ylo) then
          ni = ni + 1; S%iv(ni) = nn
       else
          ns = ns + 1; S%sk(ns) = (F%y1(g) + KB)*K31 + (F%x1(g) + KB); S%sv(ns) = nn
       end if
       if (F%y2(g) < yhi) then
          ne = ne + 1; S%ek(ne) = (F%y2(g) + KB)*K31 + (F%x2(g) + KB); S%ev(ne) = nn
       end if
    end do
    call radix_sort_pairs_ws(S%sk, S%sv, ns, S%stk, S%sti)
    call radix_sort_pairs_ws(S%ek, S%ev, ne, S%stk, S%sti)
    call radix_sort_pairs_ws(S%hk, S%hv, nh, S%stk, S%sti)
    call arena_ensure_i32(S%starts, max(ns, 1_int64)); call arena_ensure_i32(S%ends, max(ne, 1_int64))
    S%starts(1:ns) = int(S%sv(1:ns), int32); S%ends(1:ne) = int(S%ev(1:ne), int32)

    ! ---- initial state at ylo
    tq1 = omp_get_wtime(); S%t_setup = S%t_setup + (tq1 - tq0); tq0 = tq1
    S%n_init = S%n_init + ni; S%n_ev = S%n_ev + ns + ne + nh
    S%y = ylo
    do i = 1, ni
       call tr_insert(S, int(S%iv(i), int32))
    end do
    W = 0; prevq = .false.; curLq = 0
    n = tr_first(S)
    do while (n /= 0)
       W = W + S%w(n)
       do q = 1, S%nop
          now = TrapInside(S%ops(q), W)
          if (.not. prevq(q) .and. now) then
             curLq(q) = n
          else if (prevq(q) .and. .not. now) then
             curL = curLq(q)
             call tr_set_flags(S, curL, 1, -1, q); call tr_set_flags(S, n, -1, 1, q)
             S%rec_y(q, curL) = ylo; S%rec_r(q, curL) = n
          end if
          prevq(q) = now
       end do
       n = tr_succ(S, n)
    end do
    if (W /= 0) then
       S%anomalies = S%anomalies + 1; S%atype(7) = S%atype(7) + 1
    end if

    ! ---- event rows
    tq1 = omp_get_wtime(); S%t_init = S%t_init + (tq1 - tq0); tq0 = tq1
    call arena_ensure_i64(S%ca, 64_int64); call arena_ensure_i64(S%cb, 64_int64)
    call arena_ensure_i64(S%ce0, 64_int64); call arena_ensure_i64(S%cs0, 64_int64)
    call arena_ensure_i64(S%ce1, 64_int64); call arena_ensure_i64(S%cs1, 64_int64)
    ps = 1; pe = 1; ph = 1
    do
       ys = BIG; ye = BIG; yh = BIG
       if (ps <= ns) ys = S%sk(ps) / K31 - KB
       if (pe <= ne) ye = S%ek(pe) / K31 - KB
       if (ph <= nh) yh = S%hk(ph) / K31 - KB
       y = min(ys, ye, yh)
       if (y == BIG) exit
       S%y = y
       ps1 = ps; pe1 = pe; ph1 = ph
       do while (ps1 <= ns)
          if (S%sk(ps1) / K31 - KB /= y) exit
          ps1 = ps1 + 1
       end do
       do while (pe1 <= ne)
          if (S%ek(pe1) / K31 - KB /= y) exit
          pe1 = pe1 + 1
       end do
       do while (ph1 <= nh)
          if (S%hk(ph1) / K31 - KB /= y) exit
          ph1 = ph1 + 1
       end do
       ! clusters: x-intervals of end points, start points and horizontal fragments
       nc = 0
       block
         qe = pe; qs = ps; qh = ph
         do while (qe < pe1 .or. qs < ps1 .or. qh < ph1)
            x0 = BIG; which = 0
            if (qe < pe1) then
               if (mod(S%ek(qe), K31) - KB < x0) then
                  x0 = mod(S%ek(qe), K31) - KB; which = 1
               end if
            end if
            if (qs < ps1) then
               if (mod(S%sk(qs), K31) - KB < x0) then
                  x0 = mod(S%sk(qs), K31) - KB; which = 2
               end if
            end if
            if (qh < ph1) then
               if (mod(S%hk(qh), K31) - KB < x0) then
                  x0 = mod(S%hk(qh), K31) - KB; which = 3
               end if
            end if
            x1v = x0
            if (which == 3) x1v = F%x2(S%hv(qh))
            if (nc == 0) then
               call new_cluster()
            else if (x0 > S%cb(nc)) then
               call new_cluster()
            else
               S%cb(nc) = max(S%cb(nc), x1v)
            end if
            select case (which)
            case (1); qe = qe + 1
            case (2); qs = qs + 1
            case default; qh = qh + 1
            end select
         end do
         if (nc > 0) then
            S%ce1(nc) = pe1 - 1; S%cs1(nc) = ps1 - 1
            do c = 1, nc - 1
               S%ce1(c) = S%ce0(c + 1) - 1; S%cs1(c) = S%cs0(c + 1) - 1
            end do
         end if
         c = 1
         do while (c <= nc)
            xa = S%ca(c); xb = S%cb(c); c2 = c
            do
               R = tr_first_gt(S, xb)
               if (R == 0 .or. c2 >= nc) exit
               if (x_cmp_int(S, R, S%ca(c2 + 1)) < 0) exit
               c2 = c2 + 1; xb = S%cb(c2)
            end do
            S%n_clu = S%n_clu + 1
            call process_cluster(S, xa, xb, S%ends, S%ce0(c), S%ce1(c2), S%starts, S%cs0(c), S%cs1(c2))
            c = c2 + 1
         end do
       end block
       ps = ps1; pe = pe1; ph = ph1
    end do

    ! ---- close everything at yhi
    tq1 = omp_get_wtime(); S%t_rows = S%t_rows + (tq1 - tq0); tq0 = tq1
    S%y = yhi
    n = tr_first(S)
    do while (n /= 0)
       do q = 1, S%nop
          if (S%flb(q, n) /= 0) call emit(S, q, S%rec_y(q, n), yhi, n, S%rec_r(q, n))
       end do
       n = tr_succ(S, n)
    end do
    S%t_close = S%t_close + (omp_get_wtime() - tq0)
  contains
    subroutine new_cluster()
      if (nc >= size(S%ca, kind=int64)) then
         call arena_grow_i64(S%ca, nc, 2 * nc)
         call arena_grow_i64(S%cb, nc, 2 * nc)
         call arena_grow_i64(S%ce0, nc, 2 * nc)
         call arena_grow_i64(S%cs0, nc, 2 * nc)
         call arena_grow_i64(S%ce1, nc, 2 * nc)
         call arena_grow_i64(S%cs1, nc, 2 * nc)
      end if
      nc = nc + 1
      S%ca(nc) = x0; S%cb(nc) = x1v; S%ce0(nc) = qe; S%cs0(nc) = qs
    end subroutine new_cluster
  end subroutine sweep_band

  ! ======================================================================= 4. stitch

  !> Canonical trapezoids from raw trapezoids (integer rows ry1 < ry2 bounded by the fragments
  !> rl / rr of F): the same full stitch as the sweep, so kernels that produce raw trapezoids
  !> over the same fragments (RICT S mode) yield bit-identical results. ry*/rl/rr are reordered.
  subroutine TrapCanonicalize(F, ry1, ry2, rl, rr, n, traps, ntrap, st)
    type(FragSet), intent(in) :: F
    integer(int64), intent(inout) :: ry1(:), ry2(:), rl(:), rr(:)
    integer(int64), intent(in) :: n
    type(Trapezoid), allocatable, intent(out) :: traps(:)
    integer(int64), intent(out) :: ntrap
    type(TrapMergeStats), intent(inout) :: st
    call stitch(F, ry1, ry2, rl, rr, n, traps, ntrap, st)
  end subroutine TrapCanonicalize

  !> Join vertically adjacent raw trapezoids with the same two lines, build Trapezoids.
  !> ybnd(0:nbnd) (optional): the sweep's band rows. A band sweep already returns maximal
  !> trapezoids (one stays open while its two lines stay the same), so only raw trapezoids
  !> starting or ending on an interior band row can join; the others are final as they are.
  subroutine stitch(F, ry1, ry2, rl, rr, n, traps, ntrap, st, ybnd, nbnd)
    type(FragSet), intent(in) :: F
    integer(int64), intent(inout) :: ry1(:), ry2(:), rl(:), rr(:)
    integer(int64), intent(in) :: n
    type(Trapezoid), allocatable, intent(out) :: traps(:)
    integer(int64), intent(out) :: ntrap
    type(TrapMergeStats), intent(inout) :: st
    integer(int64), intent(in), optional :: ybnd(0:), nbnd
    integer(int64), allocatable :: lk(:, :), key(:), ukey(:), ustart(:), pos(:), cid(:)
    integer(int32), allocatable :: idx(:)
    logical, allocatable :: alive(:)
    integer(int64) :: i, nu, u, p, q, a, b, m, j, t, nb, nc
    integer :: status, st2
    real(real64) :: tp(5)
    tp(1) = omp_get_wtime()
    if (n >= I32LIM) then
       write(*, '(a,i0,a)') 'ERROR: stitch: ', n, ' raw trapezoids in one call (limit 2**31-1)'
       st%anomalies = st%anomalies + 1
       allocate(traps(1)); ntrap = 0; return
    end if
    allocate(alive(max(n, 1_int64)), cid(max(n, 1_int64)))
    alive(1:n) = .true.
    if (present(ybnd)) then
       nc = 0
       do i = 1, n
          if (interior_row(ybnd, nbnd, ry1(i)) .or. interior_row(ybnd, nbnd, ry2(i))) then
             nc = nc + 1; cid(nc) = i
          end if
       end do
    else
       nc = n
       do i = 1, n
          cid(i) = i
       end do
    end if
    allocate(lk(6, max(nc, 1_int64)), key(max(nc, 1_int64)), idx(max(nc, 1_int64)))
    !$omp parallel do private(t)
    do i = 1, nc
       t = cid(i)
       call line_key(F, rl(t), lk(1, i), lk(2, i), lk(3, i))
       call line_key(F, rr(t), lk(4, i), lk(5, i), lk(6, i))
       key(i) = shiftr(mix64(mix64(mix64(mix64(mix64(mix64(lk(1, i)) + lk(2, i)) + lk(3, i)) &
                 + lk(4, i)) + lk(5, i)) + lk(6, i)), 1)
       idx(i) = int(i, int32)
    end do
    !$omp end parallel do
    tp(2) = omp_get_wtime()
    if (nc > 1) call CompactSortPairs(key, idx, nc)
    tp(3) = omp_get_wtime()
    call run_starts(key, nc, ukey, ustart, nu)
    !$omp parallel do schedule(dynamic, 1024) private(p, q, a, b, nb)
    do u = 1, nu
       nb = ustart(u + 1) - ustart(u)
       if (nb < 2) cycle
       call sort_group(lk, ry1, cid, idx(ustart(u):ustart(u + 1) - 1))
       p = ustart(u)
       do while (p < ustart(u + 1))
          a = idx(p); q = p + 1
          do while (q < ustart(u + 1))
             b = idx(q)
             if (any(lk(:, a) /= lk(:, b))) exit
             if (ry1(cid(b)) /= ry2(cid(a))) exit
             ry2(cid(a)) = ry2(cid(b)); alive(cid(b)) = .false.
             q = q + 1
          end do
          p = q
       end do
    end do
    !$omp end parallel do
    tp(4) = omp_get_wtime()
    allocate(pos(max(n, 1_int64)))
    m = 0
    do i = 1, n
       if (alive(i)) m = m + 1
       pos(i) = m
    end do
    allocate(traps(max(m, 1_int64)))
    ntrap = m
    j = 0
    !$omp parallel do private(status, st2) reduction(+:j)
    do i = 1, n
       if (.not. alive(i)) cycle
       call side_from_points(F%x1(rl(i)), F%y1(rl(i)), F%x2(rl(i)), F%y2(rl(i)), ry1(i), traps(pos(i))%l, status)
       call side_from_points(F%x1(rr(i)), F%y1(rr(i)), F%x2(rr(i)), F%y2(rr(i)), ry1(i), traps(pos(i))%r, st2)
       traps(pos(i))%y1 = int(ry1(i), int32); traps(pos(i))%y2 = int(ry2(i), int32)
       if (status /= K_TRAP_OK .or. st2 /= K_TRAP_OK) j = j + 1
       if (.not. trap_valid(traps(pos(i)))) j = j + 1
    end do
    !$omp end parallel do
    st%anomalies = st%anomalies + j
    st%boxes = st%boxes + count(trap_is_box(traps(1:ntrap)), kind=int64)
    call canon_sort(traps, ntrap)
    tp(5) = omp_get_wtime()
    if (sweep_profile()) write(*, '(a,i0,a,i0,5(a,f0.3))') 'STITCHPROFILE n=', n, ' cand=', nc, ' keys=', &
         tp(2) - tp(1), ' sort=', tp(3) - tp(2), ' join=', tp(4) - tp(3), ' convert=', omp_get_wtime() - tp(4)
  end subroutine stitch

  !> stitch: raw trapezoid x before y in the (line keys, y1) order. Module procedure with
  !> explicit arguments (no host association of the caller's arrays inside its OpenMP loop).
  !> Heap sort of the raw trapezoids idx by (line keys, y1).
  subroutine sort_group(lk, ry1, cid, idx)
    integer(int64), intent(in) :: lk(:, :), ry1(:), cid(:)
    integer(int32), intent(inout) :: idx(:)
    integer(int64) :: n, k, last, i, c
    integer(int32) :: t
    n = size(idx, kind=int64)
    do k = n/2 + n - 1, 1, -1
       if (k >= n) then                       ! build the heap
          i = k - n + 1; last = n; t = idx(i)
       else                                   ! take the largest off it
          i = 1; last = k; t = idx(k + 1); idx(k + 1) = idx(1)
       end if
       do
          c = 2*i
          if (c > last) exit
          if (c < last) then
             if (raw_less(lk, ry1, cid, int(idx(c), int64), int(idx(c + 1), int64))) c = c + 1
          end if
          if (.not. raw_less(lk, ry1, cid, int(t, int64), int(idx(c), int64))) exit
          idx(i) = idx(c); i = c
       end do
       idx(i) = t
    end do
  end subroutine sort_group

  logical function raw_less(lk, ry1, cid, x, y)
    integer(int64), intent(in) :: lk(:, :), ry1(:), cid(:), x, y
    integer :: k
    do k = 1, 6
       if (lk(k, x) /= lk(k, y)) then
          raw_less = lk(k, x) < lk(k, y); return
       end if
    end do
    raw_less = ry1(cid(x)) < ry1(cid(y))
  end function raw_less

  !> Is y one of the interior band rows ybnd(1:nbnd-1)?
  logical function interior_row(ybnd, nbnd, y)
    integer(int64), intent(in) :: ybnd(0:), nbnd, y
    integer(int64) :: lo, hi, mid
    interior_row = .false.
    lo = 1; hi = nbnd - 1
    do while (lo <= hi)
       mid = (lo + hi) / 2
       if (ybnd(mid) == y) then
          interior_row = .true.; return
       else if (ybnd(mid) < y) then
          lo = mid + 1
       else
          hi = mid - 1
       end if
    end do
  end function interior_row

  !> Canonical order of an interior-disjoint trapezoid set: by y1, then by a 32-bit hash of the
  !> left side, ties (equal key) by trap_less. (y1, left side) identifies a trapezoid of such a
  !> set, so the order depends only on the set: not on bands, threads or the input order.
  subroutine canon_sort(t, n)
    type(Trapezoid), intent(inout) :: t(:)
    integer(int64), intent(in) :: n
    integer(int64), allocatable :: key(:)
    integer(int32), allocatable :: idx(:)
    type(Trapezoid), allocatable :: tmp(:)
    type(Trapezoid) :: tv
    integer(int64) :: i, p, q, r, iv
    if (n < 2) return
    if (n >= I32LIM) error stop 'canon_sort: trapezoid count exceeds int32 index limit'
    allocate(key(n), idx(n))
    !$omp parallel do
    do i = 1, n
       key(i) = (int(t(i)%y1, int64) + KB)*4294967296_int64 + iand(mix64(mix64(mix64(mix64( &
                int(t(i)%l%ax, int64)) + t(i)%l%k) + t(i)%l%dx) + t(i)%l%dy), 4294967295_int64)
       idx(i) = int(i, int32)
    end do
    !$omp end parallel do
    call CompactSortPairs(key, idx, n)
    ! equal keys: order the run by trap_less (insertion sort; runs are almost always single)
    p = 1
    do while (p <= n)
       r = p
       do while (r < n)
          if (key(r + 1) /= key(p)) exit
          r = r + 1
       end do
       do q = p + 1, r
          iv = idx(q); tv = t(iv); i = q - 1
          do while (i >= p)
             if (.not. trap_less(tv, t(idx(i)))) exit
             idx(i + 1) = idx(i); i = i - 1
          end do
          idx(i + 1) = int(iv, int32)
       end do
       p = r + 1
    end do
    allocate(tmp(n))
    !$omp parallel do
    do i = 1, n
       tmp(i) = t(idx(i))
    end do
    !$omp end parallel do
    t(1:n) = tmp(1:n)
  end subroutine canon_sort

  !> Canonical key of the line through fragment f: primitive (dx, dy), dy > 0, and c = x dy - y dx.
  subroutine line_key(F, fi, dx, dy, c)
    type(FragSet), intent(in) :: F
    integer(int64), intent(in) :: fi
    integer(int64), intent(out) :: dx, dy, c
    integer(int64) :: g, a, b, t
    dx = F%x2(fi) - F%x1(fi); dy = F%y2(fi) - F%y1(fi)
    a = abs(dx); b = dy
    do while (b /= 0)
       t = mod(a, b); a = b; b = t
    end do
    g = max(a, 1_int64)
    dx = dx / g; dy = dy / g
    c = F%x1(fi)*dy - F%y1(fi)*dx
  end subroutine line_key

end module TrapMergeModule
