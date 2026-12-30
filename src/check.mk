# check.mk: `make -f Makefile.<x> check`, included by Makefile.nvf, Makefile.ifx and Makefile.gfortran.
#
#   check-deps    tools/check_deps.py: DEPENDENCIES.txt has every Fortran `use` edge
#   check-unit    builds and RUNS the self-checking unit tests (CHECK_UNIT); any nonzero exit fails
#   check-db      src/db/regressions/fuzz/run_fuzz.sh (hostile inputs, ASan/UBSan, CHECK_FUZZ_ITERS)
#   check-review  every src/regress/review/*/run.sh with ./MAGPARSER.exe
#   check-hotpath tools/hotpath_audit.py: ifx polymorphism / allocatable-copy / per-iteration
#                 allocation / false-sharing hazards in OpenMP regions (warning only, never fails;
#                 HOTPATH_MIN_SCORE, default 8, selects how hot a finding must be to be listed)
#   check         all of the above; check-nodata = everything that needs no external design data
#                 and no GPU (the CI subset: check-deps check-unit check-db)
#
# Uses FORTRAN_COMPILER, FCFLAGS, LIBRARY, LDFLAGS, LDLIBS of the including makefile.
# CHECK_UNIT_EXTRA adds tests (e.g. GPU-only ones) without editing the list.

CHECK_UNIT ?= test_size.exe test_hash_table.exe test_datastructures.exe test_boxmerge.exe test_morton.exe \
              test_alloc_issue.exe test_memoryallocator.exe test_rectboolean.exe test_omp1.exe \
              test_bitonic.exe test_qsortgpu.exe test_qsortgpu2.exe test_viewer_index.exe \
              test_compact_layer.exe test_geom_backend.exe test_wide_int.exe \
              test_predicates.exe test_measure.exe test_trapmerge.exe test_trapbool.exe test_trapoverlap.exe test_band_boolean.exe \
              test_compact_trap.exe test_trapezoid.exe test_placement_lambda.exe test_review_fixes.exe $(CHECK_UNIT_EXTRA)
# CHECK_UNIT_SKIP: tests a compiler cannot build (set by the including makefile)
CHECK_RUN = $(filter-out $(CHECK_UNIT_SKIP),$(CHECK_UNIT))
# (test_contour.exe is not listed: it needs a .bin layer dump as input)
CHECK_FUZZ_ITERS ?= 300
# per checkout, so concurrent `make check` runs in different worktrees do not share files
CHECK_TMP ?= $(or $(TMPDIR),/tmp)/magparser_check_$(USER)_$(shell printf '%s' '$(CURDIR)' | cksum | cut -d' ' -f1)

# Arguments for tests that are benchmarks by default (small sizes for the check run).
CHECK_ARGS_test_bitonic.exe = 1000 1024
CHECK_ARGS_test_qsortgpu.exe = 200000
CHECK_ARGS_test_qsortgpu2.exe = 200000
CHECK_ARGS_test_viewer_index.exe = $(CHECK_TMP)/seeds/wr_strict.oas 40 8 0.2
CHECK_ENV_test_viewer_index.exe = TVI_VERIFY=1

.PHONY: check check-nodata check-deps check-unit check-db check-review check-seeds check-hotpath

check: check-deps check-hotpath check-unit check-db check-review
check-nodata: check-deps check-hotpath check-unit check-db

HOTPATH_MIN_SCORE ?= 8
check-hotpath:
	-@python3 tools/hotpath_audit.py . --min-score=$(HOTPATH_MIN_SCORE) || true

check-deps:
	python3 tools/check_deps.py .

# test_viewer_index reads an OASIS file: one the db self-test writes.
check-seeds:
	@mkdir -p $(CHECK_TMP)/seeds
	@$(MAKE) -s -C db db_oasis_selftest NVCOMP=$(or $(NVCOMP),0) > /dev/null
	@db/db_oasis_selftest $(CHECK_TMP)/seeds > $(CHECK_TMP)/seeds.log 2>&1 || { echo "FAIL db_oasis_selftest (see $(CHECK_TMP)/seeds.log)"; exit 1; }

check-unit: check-seeds $(CHECK_RUN)
	@fail=0; \
	for t in $(CHECK_RUN); do \
	  case $$t in \
	    test_bitonic.exe) args="$(CHECK_ARGS_test_bitonic.exe)"; envs="" ;; \
	    test_qsortgpu.exe) args="$(CHECK_ARGS_test_qsortgpu.exe)"; envs="" ;; \
	    test_qsortgpu2.exe) args="$(CHECK_ARGS_test_qsortgpu2.exe)"; envs="" ;; \
	    test_viewer_index.exe) args="$(CHECK_ARGS_test_viewer_index.exe)"; envs="$(CHECK_ENV_test_viewer_index.exe)" ;; \
	    *) args=""; envs="" ;; \
	  esac; \
	  if env $$envs ./$$t $$args > $(CHECK_TMP)/$$t.log 2>&1; then echo "PASS $$t"; \
	  else echo "FAIL $$t (exit $$?, log $(CHECK_TMP)/$$t.log)"; fail=$$((fail+1)); fi; \
	done; \
	echo "== check-unit: $$fail failure(s)"; test $$fail -eq 0

check-db:
	bash db/regressions/fuzz/run_fuzz.sh $(CHECK_TMP)/fuzz $(CHECK_FUZZ_ITERS)

check-review: MAGPARSER.exe
	@fail=0; \
	for r in regress/review/*/run.sh; do \
	  [ -f "$$r" ] || continue; \
	  if bash "$$r" "$(CURDIR)/MAGPARSER.exe"; then echo "PASS $$r"; else echo "FAIL $$r"; fail=$$((fail+1)); fi; \
	done; \
	echo "== check-review: $$fail failure(s)"; test $$fail -eq 0

# --- unit tests without a rule of their own in the including makefile -------------------
test_compact_trap.exe: test_compact_trap.o $(LIBRARY)
	$(FORTRAN_COMPILER) $(FCFLAGS) $^ -o $@ $(LDFLAGS) $(LDLIBS)
placement_lambda_capi.o test_placement_lambda.o: placement_lambda_codec.o
test_placement_lambda.exe: test_placement_lambda.o placement_lambda_codec.o placement_lambda_capi.o
	$(FORTRAN_COMPILER) $(FCFLAGS) $^ -o $@
test_size.exe: test_size.f90
	$(FORTRAN_COMPILER) $(FCFLAGS) $< -o $@
test_omp1.exe: test_omp1.f90
	$(FORTRAN_COMPILER) $(FCFLAGS) $< -o $@
test_bitonic.exe: test_bitonic.f90
	$(FORTRAN_COMPILER) $(FCFLAGS) $< -o $@
test_qsortgpu.exe: test_qsortgpu.f90
	$(FORTRAN_COMPILER) $(FCFLAGS) $< -o $@
test_qsortgpu2.exe: test_qsortgpu2.f90
	$(FORTRAN_COMPILER) $(FCFLAGS) $< -o $@
rectboolean.o: commonmodule.o
test_memoryallocator.o: memoryallocator.o
memoryallocator.o: geometry.o
test_memoryallocator.exe: test_memoryallocator.o memoryallocator.o $(LIBRARY) db/liblayoutdb.a
	$(FORTRAN_COMPILER) $(FCFLAGS) test_memoryallocator.o memoryallocator.o $(LIBRARY) -o $@ $(LDFLAGS) $(LDLIBS)
test_rectboolean.o: rectboolean.o
test_rectboolean.exe: test_rectboolean.o rectboolean.o $(LIBRARY)
	$(FORTRAN_COMPILER) $(FCFLAGS) $^ -o $@ $(LDFLAGS) $(LDLIBS)
# the modules a test uses come from the library: build it first
$(filter-out test_size.o test_omp1.o test_bitonic.o test_qsortgpu.o test_qsortgpu2.o,$(CHECK_UNIT:.exe=.o)): | $(LIBRARY)
# fallback for tests the including makefile has no rule for (explicit rules win)
test_%.exe: test_%.o $(LIBRARY) db/liblayoutdb.a $(OMP_STUBS)
	$(FORTRAN_COMPILER) $(FCFLAGS) $< $(LIBRARY) $(OMP_STUBS) -o $@ $(LDFLAGS) $(LDLIBS)
