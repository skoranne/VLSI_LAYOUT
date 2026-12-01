! omp_requires.inc -- included in the specification part of every module that contains OpenMP
! target / declare target constructs (OpenMP requires the directive in all such units).
! MAGPARSER_APU (Makefile.amd APU=1): host and device share one HBM pool (MI300A-class), so
! `map` clauses become no-ops and layers are not duplicated; device_registry.f90 is disabled.
#if defined(MAGPARSER_APU)
!$omp requires unified_shared_memory
#endif
