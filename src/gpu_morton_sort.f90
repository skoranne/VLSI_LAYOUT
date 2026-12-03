! File   : gpu_morton_sort.f90
! Author : Sandeep Koranne (C) 2026.
! Purpose: Simple Morton coded sort using OpenMP target

module MortonSortOMT
   use CommonModule
   use GeometryModule
   use iso_c_binding
   use iso_fortran_env, only: int32, int64, real64
   use omp_lib
   implicit none
#include "omp_requires.inc"
   ! Bit-mask constants for 64-bit Morton Code generation
   integer(kind=int64), parameter :: MASK1 = int(Z'0000FFFF0000FFFF', kind=int64)
   integer(kind=int64), parameter :: MASK2 = int(Z'00FF00FF00FF00FF', kind=int64)
   integer(kind=int64), parameter :: MASK3 = int(Z'0F0F0F0F0F0F0F0F', kind=int64)
   integer(kind=int64), parameter :: MASK4 = int(Z'3333333333333333', kind=int64)
   integer(kind=int64), parameter :: MASK5 = int(Z'5555555555555555', kind=int64)
   public:: SortBoxesDirect, SortBoxesIndirect, thrust_exclusive_scan_i64
   public:: GpuSortAllowed, TrySortBoxesDirectGPU, SortBoxesHost

   ! ---------------------------------------------------------------------------
   ! C/C++ Interface Bindings to Thrust Wrappers
   ! ---------------------------------------------------------------------------
   interface
      subroutine thrust_sort_boxes_direct(d_boxes, n) bind(c, name="thrust_sort_boxes_direct")
         import :: c_ptr, c_int64_t
         type(c_ptr), value :: d_boxes
         integer(c_int64_t), value :: n
      end subroutine thrust_sort_boxes_direct

      subroutine thrust_sort_boxes_indirect(d_boxes, d_indices, n) bind(c, name="thrust_sort_boxes_indirect")
         import :: c_ptr, c_int64_t
         type(c_ptr), value :: d_boxes
         type(c_ptr), value :: d_indices
         integer(c_int64_t), value :: n
      end subroutine thrust_sort_boxes_indirect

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
      type(Box), intent(inout), target :: Boxes(:)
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
      type(Box), intent(inout), target :: Boxes(:)
      integer(kind=int64), intent(in) :: N
      integer(c_int32_t) :: rc
      if (N <= 1) return
      rc = magparser_cpu_sort_boxes_morton(c_loc(Boxes(1)), N)
   end subroutine SortBoxesHost

   !> Direct Sort: Physically sorts the array of Boxes based on Morton Code. Runs on the
   !> device when GpuSortAllowed, otherwise (or if the device call fails) on the host with
   !> the same key and the same (stable) order.
   subroutine SortBoxesDirect(Boxes, N)
      type(Box), intent(inout), target :: Boxes(:)
      integer(kind=int64), intent(in) :: N
      integer(c_int32_t) :: rc

      if (N <= 1) return
      if (GpuSortAllowed(N)) then
         if (TrySortBoxesDirectGPU(Boxes, N)) return
      end if
      rc = magparser_cpu_sort_boxes_morton(c_loc(Boxes(1)), N)
   end subroutine SortBoxesDirect

   !> Indirect Sort: Leaves Boxes untouched, returns an array of sorted indices.
   !> Ideal for keeping massive layout structures in immutable memory.
   subroutine SortBoxesIndirect(Boxes, N, SortedIndices)
      type(Box), intent(in), target :: Boxes(:)
      integer(kind=int64), intent(in) :: N
      integer(kind=int64), intent(out), target :: SortedIndices(:)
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

   end subroutine SortBoxesIndirect


   !> Direct Sort: Physically sorts the array of Boxes based on Morton Code
   subroutine SortBoxesDirectOld(Boxes, N)
      type(Box), intent(inout) :: Boxes(:)
      integer(kind=int64), intent(in) :: N

      integer(kind=int64) :: M, I, J, K
      integer(kind=int64) :: I0, IXJ0
      logical :: Dir

      ! Device padded arrays (Bitonic sort strictly requires power-of-2 size)
      type(Box), allocatable :: BoxesPad(:)
      integer(kind=int64), allocatable :: MortonPad(:)

      integer(kind=int64) :: TempM, CX, CY, MX, MY
      type(Box) :: TempB

      ! 1. Calculate next power of 2 for Bitonic Sort padding
      M = 1
      do while (M < N)
         M = M * 2
      end do

      allocate(BoxesPad(M))
      allocate(MortonPad(M))

      ! Map data to GPU and persist it across all sorting phases
      !$omp target enter data map(to: Boxes(1:N)) &
      !$omp map(alloc: BoxesPad(1:M), MortonPad(1:M))
      ! ==========================================
      ! PHASE 1: Initialize Pads and Inline Morton
      ! ==========================================
      !$omp target teams distribute parallel do private(I, CX, CY, MX, MY)
      do I = 1, M
         if (I <= N) then
            BoxesPad(I) = Boxes(I)

            ! Use center of box for Morton Code (avoiding negative coordinate issues)
            CX = (BoxesPad(I)%X1 + BoxesPad(I)%X2) / 2
            CY = (BoxesPad(I)%Y1 + BoxesPad(I)%Y2) / 2

            ! Inline Morton Code generation (Expand X)
            MX = CX
            MX = iand(ior(MX, ishft(MX, 16)), MASK1)
            MX = iand(ior(MX, ishft(MX,  8)), MASK2)
            MX = iand(ior(MX, ishft(MX,  4)), MASK3)
            MX = iand(ior(MX, ishft(MX,  2)), MASK4)
            MX = iand(ior(MX, ishft(MX,  1)), MASK5)

            ! Inline Morton Code generation (Expand Y)
            MY = CY
            MY = iand(ior(MY, ishft(MY, 16)), MASK1)
            MY = iand(ior(MY, ishft(MY,  8)), MASK2)
            MY = iand(ior(MY, ishft(MY,  4)), MASK3)
            MY = iand(ior(MY, ishft(MY,  2)), MASK4)
            MY = iand(ior(MY, ishft(MY,  1)), MASK5)

            ! Interleave
            MortonPad(I) = ior(ishft(MY, 1), MX)
         else
            ! Pad out-of-bounds with maximum possible values
            BoxesPad(I)%X1 = HUGE(1_K_COORDINATE_KIND)
            BoxesPad(I)%Y1 = HUGE(1_K_COORDINATE_KIND)
            BoxesPad(I)%X2 = HUGE(1_K_COORDINATE_KIND)
            BoxesPad(I)%Y2 = HUGE(1_K_COORDINATE_KIND)
            MortonPad(I)  = HUGE(1_int64)
         end if
      end do

      ! ==========================================
      ! PHASE 2: Parallel Bitonic Sort
      ! ==========================================
      ! Outer loops run on CPU, dispatching lightweight concurrent kernels to GPU.
      ! This guarantees cross-block synchronization without device-side locks.
      K = 2
      do while (K <= M)
         J = K / 2
         do while (J > 0)

            !$omp target teams distribute parallel do private(I, I0, IXJ0, Dir, TempM, TempB)
            do I = 1, M
               I0 = I - 1
               IXJ0 = ieor(I0, J)

               if (I0 < IXJ0) then
                  ! Determine if we are in an ascending or descending bitonic block
                  Dir = (iand(I0, K) == 0)

                  ! Elegant logical equivalence to handle both asc and desc sorts
                  if (Dir .eqv. (MortonPad(I) > MortonPad(IXJ0 + 1))) then
                     ! Swap Morton Codes
                     TempM = MortonPad(I)
                     MortonPad(I) = MortonPad(IXJ0 + 1)
                     MortonPad(IXJ0 + 1) = TempM

                     ! Swap Boxes
                     TempB = BoxesPad(I)
                     BoxesPad(I) = BoxesPad(IXJ0 + 1)
                     BoxesPad(IXJ0 + 1) = TempB
                  end if
               end if
            end do

            J = J / 2
         end do
         K = K * 2
      end do

      ! ==========================================
      ! PHASE 3: Copy Back Valid Data
      ! ==========================================
      !$omp target teams distribute parallel do private(I)
      do I = 1, N
         Boxes(I) = BoxesPad(I)
      end do
      !$omp target exit data map(release:  Boxes(1:N)) map(delete: BoxesPad(1:M), MortonPad(1:M))    !> leave the boxes on the device
      !$komp target exit data map(delete: Boxes(1:N), BoxesPad(1:M), MortonPad(1:M))

      deallocate(BoxesPad)
      deallocate(MortonPad)

   end subroutine SortBoxesDirectOld

   !> Indirect Sort: Leaves Boxes untouched, returns an array of sorted indices.
   !> Ideal for keeping massive layout structures in immutable memory.
   subroutine SortBoxesIndirectOld(Boxes, N, SortedIndices)
      type(Box), intent(in) :: Boxes(:)
      integer(kind=int64), intent(in) :: N
      integer(kind=int64), intent(out) :: SortedIndices(:)

      integer(kind=int64) :: M, I, J, K
      integer(kind=int64) :: I0, IXJ0
      logical :: Dir

      integer(kind=int64), allocatable :: IndicesPad(:)
      integer(kind=int64), allocatable :: MortonPad(:)

      integer(kind=int64) :: TempM, TempIdx, CX, CY, MX, MY

      M = 1
      do while (M < N)
         M = M * 2
      end do

      allocate(IndicesPad(M))
      allocate(MortonPad(M))
      !$omp target enter data map(to: Boxes(1:N)) &
      !$omp map(alloc: SortedIndices(1:N)) map(alloc: IndicesPad(1:M), MortonPad(1:M))

      !$omp target teams distribute parallel do private(I, CX, CY, MX, MY)
      do I = 1, M
         if (I <= N) then
            IndicesPad(I) = I

            CX = (Boxes(I)%X1 + Boxes(I)%X2) / 2
            CY = (Boxes(I)%Y1 + Boxes(I)%Y2) / 2

            MX = CX
            MX = iand(ior(MX, ishft(MX, 16)), MASK1)
            MX = iand(ior(MX, ishft(MX,  8)), MASK2)
            MX = iand(ior(MX, ishft(MX,  4)), MASK3)
            MX = iand(ior(MX, ishft(MX,  2)), MASK4)
            MX = iand(ior(MX, ishft(MX,  1)), MASK5)

            MY = CY
            MY = iand(ior(MY, ishft(MY, 16)), MASK1)
            MY = iand(ior(MY, ishft(MY,  8)), MASK2)
            MY = iand(ior(MY, ishft(MY,  4)), MASK3)
            MY = iand(ior(MY, ishft(MY,  2)), MASK4)
            MY = iand(ior(MY, ishft(MY,  1)), MASK5)

            MortonPad(I) = ior(ishft(MY, 1), MX)
         else
            IndicesPad(I) = HUGE(1_int64)
            MortonPad(I)  = HUGE(1_int64)
         end if
      end do

      K = 2
      do while (K <= M)
         J = K / 2
         do while (J > 0)

            !$omp target teams distribute parallel do private(I, I0, IXJ0, Dir, TempM, TempIdx)
            do I = 1, M
               I0 = I - 1
               IXJ0 = ieor(I0, J)

               if (I0 < IXJ0) then
                  Dir = (iand(I0, K) == 0)

                  if (Dir .eqv. (MortonPad(I) > MortonPad(IXJ0 + 1))) then
                     ! Swap Morton Codes
                     TempM = MortonPad(I)
                     MortonPad(I) = MortonPad(IXJ0 + 1)
                     MortonPad(IXJ0 + 1) = TempM

                     ! Swap Indices
                     TempIdx = IndicesPad(I)
                     IndicesPad(I) = IndicesPad(IXJ0 + 1)
                     IndicesPad(IXJ0 + 1) = TempIdx
                  end if
               end if
            end do

            J = J / 2
         end do
         K = K * 2
      end do

      !$omp target teams distribute parallel do private(I)
      do I = 1, N
         SortedIndices(I) = IndicesPad(I)
      end do

      !$omp target exit data map(from: SortedIndices(1:N)) &
      !$omp map(release: Boxes(1:N)) map(delete: IndicesPad(1:M), MortonPad(1:M))
      !> There is a good opportunity to keep the boxes on the GPU, then
      !> do not delete these here
      deallocate(IndicesPad)
      deallocate(MortonPad)

   end subroutine SortBoxesIndirectOld
   subroutine merge_sort_events_gpu(arr)
      ! Note: Removed 'pure' prefix as OpenMP target directives perform
      ! hardware level synchronization and memory allocations.

      ! The 'contiguous' keyword is highly recommended for GPU offload to prevent
      ! performance hits or mapping failures from strided array slices.
      type(Event), intent(inout), contiguous :: arr(:)
      type(Event), allocatable :: temp(:)

      integer :: n, width, i
      integer :: l, m, r, p1, p2, k

      n = size(arr)
      if (n <= 1) return

      ! Allocate temporary workspace array needed for Merge Sort
      allocate(temp(n))

      ! Map the data to the device ONCE for the entire sorting process
      ! arr is copied to the GPU at the start, and back to the CPU at the end.
      ! temp is allocated purely in device memory.
      !$omp target data map(tofrom: arr) map(alloc: temp)

      width = 1
      do while (width < n)

         ! Farm out the independent merges across GPU teams and threads
         ! Variables updated inside the loop MUST be marked as private
         !$omp target teams distribute parallel do private(l, m, r, p1, p2, k)
         do i = 1, n, 2 * width
            l = i
            m = min(i + width - 1, n)
            r = min(i + 2 * width - 1, n)

            p1 = l
            p2 = m + 1
            k  = l

            ! Merge the two sorted halves into the temp array
            do while (p1 <= m .and. p2 <= r)
               ! <= maintains stable sorting, keeping relative order of equal x's
               if (arr(p1)%x <= arr(p2)%x) then
                  temp(k) = arr(p1)
                  p1 = p1 + 1
               else
                  temp(k) = arr(p2)
                  p2 = p2 + 1
               end if
               k = k + 1
            end do

            ! Exhaust left half (if any elements remain)
            do while (p1 <= m)
               temp(k) = arr(p1)
               p1 = p1 + 1
               k = k + 1
            end do

            ! Exhaust right half (if any elements remain)
            do while (p2 <= r)
               temp(k) = arr(p2)
               p2 = p2 + 1
               k = k + 1
            end do
         end do

         ! Synchronize and copy the merged segments back to the main array
         !$omp target teams distribute parallel do
         do i = 1, n
            arr(i) = temp(i)
         end do

         ! Double the merge width for the next pass
         width = width * 2
      end do

      !$omp end target data

      deallocate(temp)
   end subroutine merge_sort_events_gpu

end module MortonSortOMT
