# Reusable numerical components (libfc.a) and their tests.
#   make FC=gfortran|ifx|nvfortran [DEBUG=1] [OMP=0] check
FC ?= gfortran
ifeq ($(FC),f77)
  FC := gfortran
endif
OMP ?= 1
NAME := $(notdir $(firstword $(FC)))
B := build/$(NAME)$(if $(DEBUG),-debug)
ifeq ($(NAME),ifx)
  FLAGS = -fpp -stand f18 -warn all,noexternals -module $(B) $(if $(DEBUG),-g -O0 -check all,-g -O2 -xHost)
  OMPFLAG = -qopenmp
else ifeq ($(NAME),nvfortran)
  FLAGS = -Mpreprocess -module $(B) $(if $(DEBUG),-g -O0 -Mbounds,-g -O2)
  OMPFLAG = -mp
else
  FLAGS = -cpp -std=f2018 -Wall -Wextra -Wno-maybe-uninitialized -ffree-line-length-none -J$(B) \
          $(if $(DEBUG),-g -O0 -fcheck=all -ffpe-trap=invalid$(,)zero$(,)overflow,-g -O2)
  OMPFLAG = -fopenmp
endif
, := ,
ifneq ($(OMP),0)
  FLAGS += $(OMPFLAG)
endif
VPATH = src:test:../src
MODS  = wide_int exact_predicates fc_kinds fc_sort fc_operator fc_sparse fc_krylov fc_quadrature fc_mesh \
        fc_fem fc_electrostatics fc_fdtd2d fc_polygon
TESTS = test_foundation test_fem test_em
O = $(addprefix $(B)/,$(addsuffix .o,$(1)))

all: $(B)/libfc.a
$(B)/libfc.a: $(call O,$(MODS))
	ar rcs $@ $^
$(B)/%.o: %.f90 | $(B)
	$(FC) $(FLAGS) -I../src -c $< -o $@
$(B)/%.exe: $(B)/%.o $(B)/fc_check.o $(B)/libfc.a
	$(FC) $(FLAGS) $^ -o $@
$(B):
	mkdir -p $@
check: $(addprefix $(B)/,$(TESTS:=.exe))
	@fail=0; for t in $^; do echo "== $$t"; ./$$t || fail=1; done; exit $$fail
clean:
	rm -rf build
.PHONY: all check clean
.SECONDARY:

$(call O,exact_predicates): $(call O,wide_int)
$(call O,fc_sort fc_operator fc_quadrature fc_mesh fc_fdtd2d fc_check): $(call O,fc_kinds)
$(call O,fc_sparse fc_krylov): $(call O,fc_kinds fc_operator)
$(call O,fc_fem): $(call O,fc_kinds fc_mesh fc_quadrature fc_sparse)
$(call O,fc_electrostatics): $(call O,fc_kinds fc_operator fc_krylov)
$(call O,fc_polygon): $(call O,fc_kinds exact_predicates)
$(call O,$(TESTS)): $(call O,$(MODS) fc_check)
