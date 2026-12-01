// File    : gpu_portable.h
// Purpose : Single-source CUDA / HIP portability shim for the small native kernels
//           (pnum_cc.cu, box_not.cu, ...). Build with nvcc (-DUSE_GPU) on NVIDIA, or with
//           hipcc (-DUSE_GPU -DUSE_HIP) on AMD Instinct / APU (MI300A, MI350).  Without
//           USE_GPU the .cu files compile as plain C++ and the entry points return
//           GPU_NATIVE_UNAVAILABLE so the Fortran OpenMP path is used.
#pragma once
#include <cstdint>

#define GPU_NATIVE_UNAVAILABLE (-100)

#if defined(USE_GPU)
#  if defined(USE_HIP) || defined(__HIPCC__)
#    include <hip/hip_runtime.h>
#    include <thrust/execution_policy.h>
#    include <thrust/scan.h>
#    include <thrust/count.h>
#    define gpuError_t            hipError_t
#    define gpuSuccess            hipSuccess
#    define gpuMalloc             hipMalloc
#    define gpuMallocAsync        hipMallocAsync
#    define gpuFree               hipFree
#    define gpuFreeAsync          hipFreeAsync
#    define gpuMemcpy             hipMemcpy
#    define gpuMemcpyAsync        hipMemcpyAsync
#    define gpuMemset             hipMemset
#    define gpuMemsetAsync        hipMemsetAsync
#    define gpuMemcpyHostToDevice hipMemcpyHostToDevice
#    define gpuMemcpyDeviceToHost hipMemcpyDeviceToHost
#    define gpuMemcpyDeviceToDevice hipMemcpyDeviceToDevice
#    define gpuStream_t           hipStream_t
#    define gpuStreamCreate       hipStreamCreate
#    define gpuStreamDestroy      hipStreamDestroy
#    define gpuStreamSynchronize  hipStreamSynchronize
#    define gpuDeviceSynchronize  hipDeviceSynchronize
#    define gpuEvent_t            hipEvent_t
#    define gpuEventCreate        hipEventCreate
#    define gpuEventRecord        hipEventRecord
#    define gpuEventSynchronize   hipEventSynchronize
#    define gpuEventElapsedTime   hipEventElapsedTime
#    define gpuEventDestroy       hipEventDestroy
#    define gpuGetLastError       hipGetLastError
#    define gpuMemGetInfo         hipMemGetInfo
#    define GPU_THRUST_POLICY(s)  thrust::hip::par.on(s)
#  else
#    include <cuda_runtime.h>
#    include <thrust/execution_policy.h>
#    include <thrust/scan.h>
#    include <thrust/count.h>
#    define gpuError_t            cudaError_t
#    define gpuSuccess            cudaSuccess
#    define gpuMalloc             cudaMalloc
#    define gpuMallocAsync        cudaMallocAsync
#    define gpuFree               cudaFree
#    define gpuFreeAsync          cudaFreeAsync
#    define gpuMemcpy             cudaMemcpy
#    define gpuMemcpyAsync        cudaMemcpyAsync
#    define gpuMemset             cudaMemset
#    define gpuMemsetAsync        cudaMemsetAsync
#    define gpuMemcpyHostToDevice cudaMemcpyHostToDevice
#    define gpuMemcpyDeviceToHost cudaMemcpyDeviceToHost
#    define gpuMemcpyDeviceToDevice cudaMemcpyDeviceToDevice
#    define gpuStream_t           cudaStream_t
#    define gpuStreamCreate       cudaStreamCreate
#    define gpuStreamDestroy      cudaStreamDestroy
#    define gpuStreamSynchronize  cudaStreamSynchronize
#    define gpuDeviceSynchronize  cudaDeviceSynchronize
#    define gpuEvent_t            cudaEvent_t
#    define gpuEventCreate        cudaEventCreate
#    define gpuEventRecord        cudaEventRecord
#    define gpuEventSynchronize   cudaEventSynchronize
#    define gpuEventElapsedTime   cudaEventElapsedTime
#    define gpuEventDestroy       cudaEventDestroy
#    define gpuGetLastError       cudaGetLastError
#    define gpuMemGetInfo         cudaMemGetInfo
#    define GPU_THRUST_POLICY(s)  thrust::cuda::par.on(s)
#  endif
#  define GPU_CHECK(x) do { gpuError_t e_ = (x); if (e_ != gpuSuccess) { rc = (int)e_; goto fail; } } while (0)
#endif
