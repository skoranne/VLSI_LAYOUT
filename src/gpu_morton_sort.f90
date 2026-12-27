! File   : gpu_morton_sort.f90
! Author : Sandeep Koranne (C) 2026.
! Purpose: Simple Morton coded sort using OpenMP target

module MortonSortOMT
   use CommonModule
   use GeometryModule
   use, intrinsic :: iso_c_binding
   use, intrinsic :: iso_fortran_env, only: int32, int64, real64
   use omp_lib
   implicit none
#include "omp_requires.inc"
   private
   public:: SortBoxesDirect, SortBoxesIndirect, thrust_exclusive_scan_i64
   public:: GpuSortAllowed, TrySortBoxesDirectGPU, SortBoxesHost

   ! ---------------------------------------------------------------------------
   ! C/C++ Interface Bindings to Thrust Wrappers
   ! ---------------------------------------------------------------------------
   interface
      function thrust_sort_boxes_direct_host(h_boxes, n) result(rc) bind(c, name="thrust_sort_boxes_direct_host")
         import :: c_ptr, c_int64_t, c_int32_t
         type(c_ptr), value :: h_boxes
         integer(c_int64_t), value :: n
         integer(c_int32_t) :: rc
      end function thrust_sort_boxes_direct_host

      function thrust_sort_boxes_indirect_host(h_boxes, h_indices, n) result(rc) bind(c, name="thrust_sort_boxes_indirect_host")
         import :: c_ptr, c_int64_t, c_int32_t
         type(c_ptr), value :: h_boxes
         type(c_ptr), value :: h_indices
         integer(c_int64_t), value :: n
         integer(c_int32_t) :: rc
      end function thrust_sort_boxes_indirect_host

      !> gpu_morton.cu: 1 if this sort may run on the device (offload not DISABLED,
      !> MAGPARSER_GPU_SORT /= 0, a CUDA device exists, n >= MAGPARSER_GPU_SORT_MIN).
      function magparser_gpu_sort_allowed(n) result(ok) bind(c, name="magparser_gpu_sort_allowed")
         import :: c_int64_t, c_int32_t
         integer(c_int64_t), value :: n
         integer(c_int32_t) :: ok
      end function magparser_gpu_sort_allowed

      !> Host stable sort by the same Morton key as the Thrust radix sort (same order).
      function magparser_cpu_sort_boxes_morton(h_boxes, n) result(rc) bind(c, name="magparser_cpu_sort_boxes_morton")
         import :: c_ptr, c_int64_t, c_int32_t
         type(c_ptr), value :: h_boxes
         integer(c_int64_t), value :: n
         integer(c_int32_t) :: rc
      end function magparser_cpu_sort_boxes_morton

      function magparser_cpu_sort_boxes_morton_indirect(h_boxes, h_indices, n) result(rc) &
           bind(c, name="magparser_cpu_sort_boxes_morton_indirect")
         import :: c_ptr, c_int64_t, c_int32_t
         type(c_ptr), value :: h_boxes
         type(c_ptr), value :: h_indices
         integer(c_int64_t), value :: n
         integer(c_int32_t) :: rc
      end function magparser_cpu_sort_boxes_morton_indirect

      function thrust_exclusive_scan_i64(d_in, d_out, n, h_total) result(rc) bind(c, name="thrust_exclusive_scan_i64")
         import :: c_ptr, c_int64_t, c_int32_t
         type(c_ptr), value :: d_in
         type(c_ptr), value :: d_out
         integer(c_int64_t), value :: n
         integer(c_int64_t), intent(out) :: h_total
         integer(c_int32_t) :: rc
      end function thrust_exclusive_scan_i64
   end interface

contains

   !> True if a box/key sort of n elements should run on the device: never when the build
   !> has no offload, OMP_TARGET_OFFLOAD=DISABLED, no device is present, or n is below
   !> MAGPARSER_GPU_SORT_MIN (default 65536). MAGPARSER_GPU_SORT=0 forces host sorts.
   logical function GpuSortAllowed(n)
      integer(kind=int64), intent(in) :: n
      GpuSortAllowed = .false.
#if defined(MAGPARSER_OFFLOAD)
      if (n <= 1) return
      if (omp_get_num_devices() <= 0) return
      GpuSortAllowed = (magparser_gpu_sort_allowed(int(n, c_int64_t)) /= 0_c_int32_t)
#else
      if (n < 0) GpuSortAllowed = .false.
#endif
   end function GpuSortAllowed

   !> Thrust Morton sort of Boxes(1:N) on the device. Returns .false. when the device call
   !> fails (e.g. scratch allocation out of memory on a shared GB10); every failure before the
   !> final D2H copy leaves Boxes untouched, so the caller can sort on the host instead.
   logical function TrySortBoxesDirectGPU(Boxes, N) result(ok)
      type(Box), intent(inout), contiguous, target :: Boxes(:)
      integer(kind=int64), intent(in) :: N
      integer(c_int32_t) :: rc
      ok = .true.
      if (N <= 1) return
      rc = thrust_sort_boxes_direct_host(c_loc(Boxes(1)), N)
      ok = (rc == 0_c_int32_t)
      if (.not. ok) write(*,'(A,I0,A,I0,A)') 'WARNING: GPU box sort failed (rc=', rc, ', n=', N, &
           '); sorting on the host'
   end function TrySortBoxesDirectGPU

   !> Host Morton sort of Boxes(1:N) (multithreaded C++, gpu_morton.cu): same key and same
   !> order as the Thrust sort. Replaces the serial Fortran quicksort of MortonSortModule.
   subroutine SortBoxesHost(Boxes, N)
      type(Box), intent(inout), contiguous, target :: Boxes(:)
      integer(kind=int64), intent(in) :: N
      integer(c_int32_t) :: rc
      if (N <= 1) return
      rc = magparser_cpu_sort_boxes_morton(c_loc(Boxes(1)), N)
      if (rc /= 0_c_int32_t) call host_sort_failed(Boxes, N, rc)
   end subroutine SortBoxesHost

   !> The host Morton sort failed (rc /= 0: e.g. its 24 B/box scratch could not be allocated;
   !> the boxes are untouched then). Fall back to the in-place OMT packing: a valid R-tree order,
   !> though not the Morton order (box sets and op results are the same; only the order differs).
   subroutine host_sort_failed(Boxes, N, rc)
      type(Box), intent(inout), contiguous :: Boxes(:)
      integer(kind=int64), intent(in) :: N
      integer(c_int32_t), intent(in) :: rc
      write(*,'(A,I0,A,I0,A)') 'WARNING: host Morton box sort failed (rc=', rc, ', n=', N, &
           '); packing with omt_pack instead'
      call omt_pack(Boxes(1:N), K_LEAF_CAPACITY)
   end subroutine host_sort_failed

   !> Direct Sort: Physically sorts the array of Boxes based on Morton Code. Runs on the
   !> device when GpuSortAllowed, otherwise (or if the device call fails) on the host with
   !> the same key and the same (stable) order.
   subroutine SortBoxesDirect(Boxes, N)
      type(Box), intent(inout), contiguous, target :: Boxes(:)
      integer(kind=int64), intent(in) :: N
      integer(c_int32_t) :: rc

      if (N <= 1) return
      if (GpuSortAllowed(N)) then
         if (TrySortBoxesDirectGPU(Boxes, N)) return
      end if
      rc = magparser_cpu_sort_boxes_morton(c_loc(Boxes(1)), N)
      if (rc /= 0_c_int32_t) call host_sort_failed(Boxes, N, rc)
   end subroutine SortBoxesDirect

   !> Indirect Sort: Leaves Boxes untouched, returns an array of sorted indices.
   !> Ideal for keeping massive layout structures in immutable memory.
   subroutine SortBoxesIndirect(Boxes, N, SortedIndices)
      type(Box), intent(in), contiguous, target :: Boxes(:)
      integer(kind=int64), intent(in) :: N
      integer(kind=int64), intent(out), contiguous, target :: SortedIndices(:)
      integer(c_int32_t) :: rc

      if (N <= 1) then
         if (N == 1) SortedIndices(1) = 1_int64
         return
      end if

      if (GpuSortAllowed(N)) then
         rc = thrust_sort_boxes_indirect_host(c_loc(Boxes(1)), c_loc(SortedIndices(1)), N)
         if (rc == 0_c_int32_t) return
         write(*,'(A,I0,A)') 'WARNING: GPU indirect box sort failed (rc=', rc, '); sorting on the host'
      end if
      rc = magparser_cpu_sort_boxes_morton_indirect(c_loc(Boxes(1)), c_loc(SortedIndices(1)), N)
      if (rc /= 0_c_int32_t) then
         !> a valid (identity) permutation rather than an undefined one
         write(*,'(A,I0,A)') 'WARNING: host indirect Morton sort failed (rc=', rc, '); using the identity order'
         block
           integer(kind=int64) :: k
           do k = 1, N
              SortedIndices(k) = k
           end do
         end block
      end if
   end subroutine SortBoxesIndirect

end module MortonSortOMT
