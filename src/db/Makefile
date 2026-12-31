CXX ?= g++
AR ?= ar
CXXFLAGS ?= -O2 -std=c++17 -Wall -Wextra -I. -DLAYOUTDB_USE_ZLIB
# Position-independent so the same objects build liblayoutdb.so (Julia ccall shims).
CXXFLAGS += -fPIC
LDFLAGS ?= -lz
# The Fortran link on macOS (ifort) targets an older libc++ than the default
# SDK; without a matching deployment target std::function leaves undefined
# symbols (bad_function_call) in MAGPARSER.exe.
OPENMP_FLAG ?= -fopenmp
ifeq ($(shell uname -s),Darwin)
CXXFLAGS += -mmacosx-version-min=11.0
# Apple clang does not support -fopenmp.
OPENMP_FLAG :=
endif
NVCC ?= nvcc
# GPU CBLOCK decompression via nvCOMP: auto-detected (see nvcomp.mk; NVCOMP=0 disables).
include $(dir $(lastword $(MAKEFILE_LIST)))nvcomp.mk
# GPU Manhattan geometry engine (gpu_flat_kernel.cu): auto-detected (see cuda_geom.mk; GPU_FLAT=0 disables).
include $(dir $(lastword $(MAKEFILE_LIST)))cuda_geom.mk
CXXFLAGS += $(NVCOMP_CXXFLAGS) $(CUDA_GEOM_CXXFLAGS)
LDFLAGS += $(NVCOMP_LDLIBS) $(NVCOMP_CUDART) $(CUDA_GEOM_CUDART) -pthread

CORE_SRCS = layoutdb.cpp layoutdb_hier.cpp layoutdb_flatplan.cpp anyangle_capi.cpp array_synth.cpp iso_cells.cpp trap_out.cpp gdsii.cpp oasis.cpp oasis_writer.cpp multigon.cpp contour_codec.cpp trap_codec.cpp oasis_model_writer.cpp db_stats.cpp nvcomp_support.cpp lefdef_export.cpp oasis_tables.cpp oasis_sidecar.cpp prop_oasis_writer.cpp def_probe.cpp net_xcheck.cpp hier_engine.cpp hier_topo.cpp hier_min.cpp hier_connect.cpp hier_group_rebuild.cpp hier_flat.cpp flat_kernel.cpp box_select.cpp hierbool_lib.cpp dxf_reader.cpp keyhole.cpp dxf_model.cpp pic_geom.cpp pic_route.cpp drc_engine.cpp drc_checks.cpp metal_fill.cpp
CORE_CPP_OBJS = $(CORE_SRCS:.cpp=.o)
GPU_FLAT_OBJ = $(if $(filter 1,$(CUDA_GEOM_ENABLED)),gpu_flat_kernel_cu.o,gpu_flat_kernel_stub.o)
CORE_OBJS = $(CORE_CPP_OBJS) $(GPU_FLAT_OBJ)

TESTS = MPW_MERGE db_extent db_extent_by_cell_layer db_hierarchy db_propnames db_roundtrip db_oasis2lefdef db_hier_extent bin2oas db_oasinfo db_oas_stats db_mvi db_defcheck db_def2oas db_oasis_selftest db_rotcheck db_def2oasis db_oasis2def db_netxcheck db_hierbool db_hierconnect test_hier_engine test_hier_connect test_hier_topo test_hier_dim test_hier_min test_hier_group_rebuild test_hier_flat test_flat_plan test_stream_codecs test_hier_oasout db_dxf2oas db_multigon db_keyhole_test db_dxf2oasis db_oasis2dxf db_picroute db_drc db_multibeam_writer db_metalfill db_defpdn db_oascheck

all: $(TESTS) liblayoutdb.a liblayoutdb.so

# What the objects were compiled with.  Changing it (GPU_FLAT, GPU, NVCOMP, CXX, flags) compiles them
# again, so the library never keeps the engine of an earlier configuration.
BUILD_CONFIG := $(CXX) $(CXXFLAGS) | $(if $(filter 1,$(CUDA_GEOM_ENABLED)),$(CUDA_GEOM_NVCC) $(CUDA_GEOM_NVCCFLAGS),no GPU kernel)
$(shell echo '$(BUILD_CONFIG)' | cmp -s - .build_config || echo '$(BUILD_CONFIG)' > .build_config)
.build_config: ;
$(CORE_OBJS) oasis_rec.o lefdef_model.o: .build_config

# Header dependencies: generated per object by the compiler (-MMD -MP -> *.d, included below);
# the explicit list stays as a fallback for the first build.
DEPFLAGS = -MMD -MP
$(CORE_CPP_OBJS): %.o: %.cpp layoutdb.h layoutdb_internal.hpp db_stats.h fracture.hpp oasis_codec.hpp multigon.hpp nvcomp_support.hpp oasis_parser.hpp oasis_writer.hpp flat_xform.hpp str_table.hpp ldb_guard.hpp pic_api.h drc_engine.hpp drc_checks.hpp metal_fill.hpp
	$(CXX) $(CXXFLAGS) $(DEPFLAGS) -c $< -o $@

ifeq ($(CUDA_GEOM_ENABLED),1)
gpu_flat_kernel_cu.o: gpu_flat_kernel.cu gpu_flat_dev.cuh gpu_flat_kernel.hpp flat_kernel.hpp kernel_util.hpp hier_group_rebuild.hpp
	$(CUDA_GEOM_NVCC) $(CUDA_GEOM_NVCCFLAGS) -c gpu_flat_kernel.cu -o $@
else
gpu_flat_kernel_stub.o: gpu_flat_kernel_stub.cpp gpu_flat_kernel.hpp flat_kernel.hpp hier_group_rebuild.hpp
	$(CXX) $(CXXFLAGS) $(DEPFLAGS) -c gpu_flat_kernel_stub.cpp -o $@
endif

liblayoutdb.a: $(CORE_OBJS)
	rm -f $@ && $(AR) rcs $@ $^

# Shared library for Julia (julia/LayoutDB) and other FFI users.
liblayoutdb.so: $(CORE_OBJS)
	$(CXX) -shared $^ -o $@ $(LDFLAGS)

db_picroute: db_picroute.cpp pic_api.h $(CORE_OBJS)
	$(CXX) $(CXXFLAGS) $(filter %.cpp %.o %.a,$^) -o $@ $(LDFLAGS)

db_mvi: db_mvi.cpp $(CORE_OBJS)
	$(CXX) $(CXXFLAGS) $^ -o $@ $(LDFLAGS)

# DEF/DEF.gz (+ LEF) vs layout cross-check (regressions/defcheck_mkALU.sh)
db_defcheck: db_defcheck.cpp def_reader.hpp $(CORE_OBJS)
	$(CXX) $(CXXFLAGS) $(filter %.cpp %.o %.a,$^) -o $@ $(LDFLAGS)

db_def2oas: db_def2oas.cpp def_reader.hpp oasis_codec.hpp $(CORE_OBJS)
	$(CXX) $(CXXFLAGS) $(filter %.cpp %.o %.a,$^) -o $@ $(LDFLAGS)

# Lossless LEF/DEF <-> OASIS data lake (regressions/def2oas_rt, DEF_OASIS_SCHEMA.md)
lefdef_model.o: lefdef_model.cpp lefdef_model.hpp
	$(CXX) $(CXXFLAGS) $(DEPFLAGS) -c $< -o $@

db_def2oasis: db_def2oasis.cpp lefdef_model.o lefdef_model.hpp def_oasis_schema.hpp str_table.hpp $(CORE_OBJS)
	$(CXX) $(CXXFLAGS) $(filter %.cpp %.o %.a,$^) -o $@ $(LDFLAGS)

db_multibeam_writer: db_multibeam_writer.cpp $(CORE_OBJS)
	$(CXX) $(CXXFLAGS) $(filter %.cpp %.o %.a,$^) -o $@ $(LDFLAGS)

# Integrity of an OASIS file of any size in constant memory (signature, records, reference ranges)
db_oascheck: db_oascheck.cpp oasis_rec.o multigon.o keyhole.o nvcomp_support.o oasis_rec.hpp oasis_codec.hpp
	$(CXX) $(CXXFLAGS) db_oascheck.cpp oasis_rec.o multigon.o keyhole.o nvcomp_support.o -o $@ $(LDFLAGS) -pthread

db_netxcheck: db_netxcheck.cpp net_xcheck.hpp $(CORE_OBJS)
	$(CXX) $(CXXFLAGS) $(filter %.cpp %.o %.a,$^) -o $@ $(LDFLAGS)

db_hierbool: db_hierbool.cpp $(CORE_OBJS)
	$(CXX) $(CXXFLAGS) $(filter %.cpp %.o %.a,$^) -o $@ $(LDFLAGS)

# polygons and nets of a layer stack without flattening: db_hierconnect FILE L:D L:D L:D [--verify]
db_hierconnect: db_hierconnect.cpp $(CORE_OBJS)
	$(CXX) $(CXXFLAGS) $(filter %.cpp %.o %.a,$^) -o $@ $(LDFLAGS)

# HPLAN H2 property test (pure engine, no I/O): ./test_hier_engine [n_dags] [seed]
flat_kernel.o box_select.o hierbool_lib.o hier_flat.o layoutdb_flatplan.o layoutdb_hier.o: flat_kernel.hpp gpu_flat_kernel.hpp kernel_util.hpp box_select.hpp region_split.hpp hier_flat.hpp hier_engine.hpp hier_topo.hpp cell_split.hpp
test_hier_engine: test_hier_engine.cpp hier_engine.o hier_engine.hpp
	$(CXX) $(CXXFLAGS) test_hier_engine.cpp hier_engine.o -o $@ -lpthread
# exact polygon / edge topological selectors: flat vs pixel oracle, decomposition independence,
# D4xZ2 equivariance, hierarchical vs flat on random deep/arrayed DAGs: ./test_hier_topo [n_dags] [seed]
test_hier_topo: test_hier_topo.cpp hier_topo.o hier_min.o hier_flat.o flat_kernel.o $(GPU_FLAT_OBJ) hier_engine.o hier_topo.hpp hier_engine.hpp
	$(CXX) $(CXXFLAGS) test_hier_topo.cpp hier_topo.o hier_min.o hier_flat.o flat_kernel.o $(GPU_FLAT_OBJ) hier_engine.o -o $@ $(CUDA_GEOM_LDLIBS) -lpthread
# DIMENSIONAL checks + polygon / edge predicates: pixel oracle, multi-threshold, D4xZ2, hier vs flat
# (random DAGs + exhaustive placement space): ./test_hier_dim [n_dags] [seed]
test_hier_dim: test_hier_dim.cpp hier_topo.o hier_min.o hier_flat.o flat_kernel.o $(GPU_FLAT_OBJ) hier_engine.o hier_topo.hpp hier_engine.hpp
	$(CXX) $(CXXFLAGS) test_hier_dim.cpp hier_topo.o hier_min.o hier_flat.o flat_kernel.o $(GPU_FLAT_OBJ) hier_engine.o -o $@ $(CUDA_GEOM_LDLIBS) -lpthread

# polygons and nets of a layer stack, hierarchical vs flat union-find vs pixel oracle: ./test_hier_connect [n_random] [seed]
test_hier_connect: test_hier_connect.cpp hier_connect.o hier_engine.o hier_connect.hpp hier_engine.hpp hier_prune.hpp
	$(CXX) $(CXXFLAGS) test_hier_connect.cpp hier_connect.o hier_engine.o -o $@ -lpthread

# minimal promotion (hier_min.cpp): Booleans vs flat, promoted set == Lean conflict set (oracle),
# variant sharing, determinism: ./test_hier_min [n_random] [seed]
test_hier_min: test_hier_min.cpp hier_topo.o hier_min.o hier_flat.o flat_kernel.o $(GPU_FLAT_OBJ) hier_engine.o hier_topo.hpp hier_engine.hpp
	$(CXX) $(CXXFLAGS) test_hier_min.cpp hier_topo.o hier_min.o hier_flat.o flat_kernel.o $(GPU_FLAT_OBJ) hier_engine.o -o $@ $(CUDA_GEOM_LDLIBS) -lpthread

# group-theoretic N x M x L product, D4 x Z^2 optimal hierarchy rebuild, abutting-array coalescing,
# hierarchical CMP density (incl. 100B-box reticle), and vectorized multi-op batching:
test_hier_group_rebuild: test_hier_group_rebuild.cpp hier_group_rebuild.o hier_topo.o hier_min.o hier_flat.o flat_kernel.o $(GPU_FLAT_OBJ) hier_engine.o hier_group_rebuild.hpp hier_topo.hpp hier_engine.hpp
	$(CXX) $(CXXFLAGS) test_hier_group_rebuild.cpp hier_group_rebuild.o hier_topo.o hier_min.o hier_flat.o flat_kernel.o $(GPU_FLAT_OBJ) hier_engine.o -o $@ $(CUDA_GEOM_LDLIBS) -lpthread

# large flat inputs: tiled / parallel kernels vs their sequential forms, flat pass vs hierarchical
# plan on deep random hierarchies: ./test_hier_flat [seed]
test_hier_flat: test_hier_flat.cpp hier_topo.o hier_min.o hier_flat.o flat_kernel.o $(GPU_FLAT_OBJ) box_select.o hier_engine.o hier_topo.hpp hier_engine.hpp hier_flat.hpp flat_kernel.hpp kernel_util.hpp box_select.hpp
	$(CXX) $(CXXFLAGS) test_hier_flat.cpp hier_topo.o hier_min.o hier_flat.o flat_kernel.o $(GPU_FLAT_OBJ) box_select.o hier_engine.o -o $@ $(CUDA_GEOM_LDLIBS) -lpthread

# GPU vs CPU flat Manhattan computational geometry benchmark & parity self-test:
test_gpu_flat_kernel: test_gpu_flat_kernel.cpp hier_group_rebuild.o hier_topo.o hier_min.o hier_flat.o flat_kernel.o $(GPU_FLAT_OBJ) box_select.o hier_engine.o gpu_flat_kernel.hpp
	$(CXX) $(CXXFLAGS) test_gpu_flat_kernel.cpp hier_group_rebuild.o hier_topo.o hier_min.o hier_flat.o flat_kernel.o $(GPU_FLAT_OBJ) box_select.o hier_engine.o -o $@ $(CUDA_GEOM_LDLIBS) -lpthread

# every CUDA check of the flat GPU kernels made to fail, one at a time: the CPU answer each time
test_gpu_flat_fault: test_gpu_flat_fault.cpp hier_group_rebuild.o hier_topo.o hier_min.o hier_flat.o flat_kernel.o $(GPU_FLAT_OBJ) box_select.o hier_engine.o gpu_flat_kernel.hpp
	$(CXX) $(CXXFLAGS) test_gpu_flat_fault.cpp hier_group_rebuild.o hier_topo.o hier_min.o hier_flat.o flat_kernel.o $(GPU_FLAT_OBJ) box_select.o hier_engine.o -o $@ $(CUDA_GEOM_LDLIBS) -lpthread

# exact shapes streamed == the model's, and the coders of the disk blocks: ./test_stream_codecs [seed] [files]
test_stream_codecs: test_stream_codecs.cpp liblayoutdb.a
	$(CXX) $(CXXFLAGS) $< liblayoutdb.a -o $@ $(LDFLAGS) -lpthread

# the loader's flatten plan == the box iterator, on random files: ./test_flat_plan [seed]
test_flat_plan: test_flat_plan.cpp liblayoutdb.a
	$(CXX) $(CXXFLAGS) $< liblayoutdb.a -o $@ $(LDFLAGS) -lpthread

test_hier_oasout: test_hier_oasout.cpp liblayoutdb.a
	$(CXX) $(CXXFLAGS) $< liblayoutdb.a -o $@ $(LDFLAGS) -lpthread

# SKY130HD power grid (pdngen's sky130hd.pdn.tcl) written into a DEF; regressions/defpdn
db_defpdn: db_defpdn.cpp
	$(CXX) $(CXXFLAGS) $< -o $@ -lz

db_oasis2def: db_oasis2def.cpp lefdef_model.o lefdef_model.hpp def_oasis_schema.hpp $(CORE_OBJS)
	$(CXX) $(CXXFLAGS) $(filter %.cpp %.o %.a,$^) -o $@ $(LDFLAGS)

# sky130 periphery DRC on a GDSII/OASIS file (drc_engine.cpp; MAGPARSER `exec drc`, regress/drc)
db_drc: db_drc.cpp drc_engine.hpp $(CORE_OBJS)
	$(CXX) $(CXXFLAGS) $(filter %.cpp %.o,$^) -o $@ $(LDFLAGS)

# SKY130 dummy metal fill (metal_fill.cpp; MAGPARSER `exec metalfill`, regress/metalfill)
db_metalfill: db_metalfill.cpp metal_fill.hpp $(CORE_OBJS)
	$(CXX) $(CXXFLAGS) $(filter %.cpp %.o,$^) -o $@ $(LDFLAGS)

db_oasinfo: db_oasinfo.cpp $(CORE_OBJS)
	$(CXX) $(CXXFLAGS) $^ -o $@ $(LDFLAGS)


# MULTIGON records: facts, text form, plain polygons (regress/multigon)
db_multigon: db_multigon.cpp multigon.hpp oasis_writer.hpp layoutdb_internal.hpp $(CORE_OBJS)
	$(CXX) $(CXXFLAGS) $(filter %.cpp %.o,$^) -o $@ $(LDFLAGS)

db_dxf2oas: db_dxf2oas.cpp dxf_reader.hpp keyhole.hpp $(CORE_OBJS)
	$(CXX) $(CXXFLAGS) $(filter %.cpp %.o,$^) -o $@ $(LDFLAGS)

# Lossless DXF <-> OASIS data lake (DXF_OASIS_SCHEMA.md).
db_dxf2oasis: db_dxf2oasis.cpp dxf_model.hpp dxf_oasis_schema.hpp dxf_reader.hpp keyhole.hpp $(CORE_OBJS)
	$(CXX) $(CXXFLAGS) $(filter %.cpp %.o,$^) -o $@ $(LDFLAGS)

db_oasis2dxf: db_oasis2dxf.cpp dxf_oasis_schema.hpp $(CORE_OBJS)
	$(CXX) $(CXXFLAGS) $(filter %.cpp %.o,$^) -o $@ $(LDFLAGS)

# Keyhole hole cutting self-test / benchmark (regress/keyhole/run_keyhole_regression.sh).
db_keyhole_test: db_keyhole_test.cpp keyhole.hpp $(CORE_OBJS)
	$(CXX) $(CXXFLAGS) $(filter %.cpp %.o,$^) -o $@ $(LDFLAGS)

# Layer/bbox/text/property stats for OASIS/GDSII -> parseable text for CTR generation.
db_oas_stats: db_oas_stats.cpp $(CORE_OBJS)
	$(CXX) $(CXXFLAGS) $^ -o $@ $(LDFLAGS)

# OASIS/GDSII conformance self-test (spec tables, every record type, writer round trips);
# regressions/oasis_conformance.sh compares its outputs with KLayout.
db_oasis_selftest: db_oasis_selftest.cpp $(CORE_OBJS) oasis_rec.o
	$(CXX) $(CXXFLAGS) $^ -o $@ $(LDFLAGS)

bin2oas: bin2oas.cpp oasis_writer.o multigon.o keyhole.o oasis_writer.hpp oasis_codec.hpp
	$(CXX) $(CXXFLAGS) -O3 $(OPENMP_FLAG) bin2oas.cpp oasis_writer.o multigon.o keyhole.o -o $@ -lz

# Rotation check of the flatten logic (regress/rotation)
db_rotcheck: db_rotcheck.cpp $(CORE_OBJS)
	$(CXX) $(CXXFLAGS) $^ -o $@ $(LDFLAGS)

db_extent: db_extent.cpp $(CORE_OBJS)
	$(CXX) $(CXXFLAGS) $^ -o $@ $(LDFLAGS)

db_extent_by_cell_layer: db_extent_by_cell_layer.cpp $(CORE_OBJS)
	$(CXX) $(CXXFLAGS) $^ -o $@ $(LDFLAGS)

db_hierarchy: db_hierarchy.cpp $(CORE_OBJS)
	$(CXX) $(CXXFLAGS) $^ -o $@ $(LDFLAGS)

db_propnames: db_propnames.cpp $(CORE_OBJS)
	$(CXX) $(CXXFLAGS) $^ -o $@ $(LDFLAGS)

db_roundtrip: db_roundtrip.cpp $(CORE_OBJS)
	$(CXX) $(CXXFLAGS) $^ -o $@ $(LDFLAGS)

db_oasis2lefdef: db_oasis2lefdef.cpp $(CORE_OBJS)
	$(CXX) $(CXXFLAGS) $^ -o $@ $(LDFLAGS)

# oasis_rec.o is not part of liblayoutdb (record scanner of MPW_MERGE and the self-test).
oasis_rec.o: oasis_rec.cpp oasis_rec.hpp oasis_codec.hpp fracture.hpp nvcomp_support.hpp
	$(CXX) $(CXXFLAGS) $(DEPFLAGS) -c $< -o $@

# MPW shuttle assembly: per-slot OASIS files -> one OASIS with scribe lanes
MPW_MERGE: mpw_merge.cpp oasis_rec.o multigon.o keyhole.o nvcomp_support.o oasis_rec.hpp oasis_codec.hpp
	$(CXX) $(CXXFLAGS) mpw_merge.cpp oasis_rec.o multigon.o keyhole.o nvcomp_support.o -o $@ $(LDFLAGS) -pthread

db_hier_extent: db_hier_extent.cpp $(CORE_OBJS)
	$(CXX) $(CXXFLAGS) $^ -o $@ $(LDFLAGS)

# Sources of the core library (regressions/fuzz/run_fuzz.sh builds them with sanitizers).
print-core-srcs:
	@echo $(CORE_SRCS) gpu_flat_kernel_stub.cpp
# Link flags a program linking liblayoutdb.a needs (zlib, nvCOMP/cudart when enabled).
print-ldflags:
	@echo $(LDFLAGS)

clean:
	rm -f $(CORE_OBJS) oasis_rec.o lefdef_model.o $(TESTS) liblayoutdb.a liblayoutdb.so .build_config *.rt *.oas.out *.d

.PHONY: all clean print-core-srcs print-ldflags
net_xcheck.o: net_xcheck.hpp def_oasis_schema.hpp lefdef_model.hpp
def_probe.o: net_xcheck.hpp

-include $(wildcard $(CORE_OBJS:.o=.d) oasis_rec.d lefdef_model.d)
