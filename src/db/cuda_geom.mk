# cuda_geom.mk -- Auto-detection of CUDA/NVCC for GPU-accelerated computational geometry
# in src/db/ (gpu_flat_kernel.cu: Manhattan Booleans, morphology, selectors, DRC, density).
#
#   GPU_FLAT=1 / GPU_FLAT=0   force on / off (default: auto when nvcc + cuda_runtime.h + cub exist)
#   GPU=0                     also forces GPU_FLAT=0 (CPU-only builds)
#   CUDA_HOME                 CUDA toolkit root (default: /usr/local/cuda)
#   CUDA_GEOM_ARCH            nvcc -arch target (default: native)
#
# Exports:
#   CUDA_GEOM_ENABLED   1 when building gpu_flat_kernel.cu with nvcc, 0 for CPU stub
#   CUDA_GEOM_NVCC      nvcc binary path
#   CUDA_GEOM_NVCCFLAGS flags for compiling gpu_flat_kernel.cu (-fPIC for liblayoutdb.so)
#   CUDA_GEOM_CXXFLAGS  extra C++ compile flags (-DLAYOUTDB_USE_CUDA_GEOM when enabled)
#   CUDA_GEOM_CUDART    -lcudart link flags (when enabled and not already provided by nvcomp.mk)

CUDA_HOME ?= /usr/local/cuda
CUDA_GEOM_ARCH ?= native

ifeq ($(GPU),0)
  GPU_FLAT := 0
endif

ifeq ($(origin GPU_FLAT),undefined)
  CUDA_GEOM_NVCC := $(firstword $(wildcard $(CUDA_HOME)/bin/nvcc $(shell command -v nvcc 2>/dev/null)))
  ifneq ($(CUDA_GEOM_NVCC),)
    ifneq ($(wildcard $(CUDA_HOME)/include/cuda_runtime.h),)
      ifneq ($(wildcard $(CUDA_HOME)/include/cccl/cub/cub.cuh $(CUDA_HOME)/include/cub/cub.cuh),)
        GPU_FLAT := 1
      endif
    endif
  endif
else
  CUDA_GEOM_NVCC := $(firstword $(wildcard $(CUDA_HOME)/bin/nvcc $(shell command -v nvcc 2>/dev/null)))
endif

ifeq ($(GPU_FLAT),1)
  CUDA_GEOM_ENABLED := 1
  CUDA_GEOM_CCCL_INC := $(if $(wildcard $(CUDA_HOME)/include/cccl/cub/cub.cuh),-I$(CUDA_HOME)/include/cccl,)
  CUDA_GEOM_NVCCFLAGS := -O3 -std=c++17 -arch=$(CUDA_GEOM_ARCH) -lineinfo -DLAYOUTDB_USE_CUDA_GEOM \
                         -I. -I$(CUDA_HOME)/include $(CUDA_GEOM_CCCL_INC) \
                         -Xcompiler -fPIC -Xcompiler -O3
  CUDA_GEOM_CXXFLAGS := -DLAYOUTDB_USE_CUDA_GEOM
  CUDA_GEOM_LDLIBS := -L$(CUDA_HOME)/lib64 -Wl,-rpath,$(CUDA_HOME)/lib64 -lcudart
  ifeq ($(NVCOMP_CUDART),)
    CUDA_GEOM_CUDART := $(CUDA_GEOM_LDLIBS)
  else
    CUDA_GEOM_CUDART :=
  endif
else
  CUDA_GEOM_ENABLED := 0
  CUDA_GEOM_NVCCFLAGS :=
  CUDA_GEOM_CXXFLAGS :=
  CUDA_GEOM_LDLIBS :=
  CUDA_GEOM_CUDART :=
endif
