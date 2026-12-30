# The CI tests of ARES: fast cases with their checks, each a test/<case>/run.sh that exits 0 when every check
# passes. They need python3 (standard library only), not ATLAS nor CoolProp: the real-fluid tables are committed.
#   ctest --test-dir build -L ci --output-on-failure
# The validation cases (flat plates, HTD, Prt-correction, compressible-nozzle) take minutes to hours and are run by
# hand (docs/development/testing.md).

# ares_test(<name> <case folder> <processors> <description> [run.sh arguments])
function(ares_test name dir procs desc)
  add_test(NAME ${name} COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/${dir}/run.sh ${ARGN})
  set_tests_properties(${name} PROPERTIES
    ENVIRONMENT "ARES_BIN=$<TARGET_FILE:${solver}>"
    LABELS "ci"
    PROCESSORS ${procs}
    TIMEOUT 600)
endfunction()

ares_test(RealFluidShockTube real-fluid-shock-tube 1
  "CO2 shock tube vs the exact solution of the CoolProp equation of state")
ares_test(LowMachCylinder low-mach-cylinder 3
  "Preconditioning: Mach-independent Cp of CO2 past a cylinder, prim loses it")
ares_test(Manifold manifold 1
  "Manifold (501): a CO2 duct cut in two joined by a lumped plenum gives the one-block duct; the ratios of the link act")

# Outputs replaced only by complete files (atomic-output): a failed output warns and leaves the previous file, nosync,
# false (in place), the default of hydra (the driver unit/atomic_default_check.f90), the temporary files of a stopped run
# removed at the start and at the end of a run, a value not allowed refused
add_fortran_executable(atomic_default_check unit/atomic_default_check.f90)
ares_test(AtomicOutput atomic-output 1
  "outputs replaced only by complete files: a failed output warns and keeps the old file, false, nosync, the default of hydra, leftovers removed")
set_tests_properties(AtomicOutput PROPERTIES
  ENVIRONMENT "ARES_BIN=$<TARGET_FILE:${solver}>;ARES_ATOMIC_DEFAULT_BIN=$<TARGET_FILE:atomic_default_check>")

# A full disk: the third solution in a row not written stops the run; a row of the residual history or of a probe that cannot
# be written is lost whole, and the file goes on when there is space (the driver unit/rows_check.f90)
add_fortran_executable(rows_check unit/rows_check.f90)
target_sources(rows_check PRIVATE unit/file_limit.c)
ares_test(FullDisk full-disk 1
  "a full disk: the third solution in a row not written stops the run, a row that cannot be written is lost whole")
set_tests_properties(FullDisk PROPERTIES
  ENVIRONMENT "ARES_BIN=$<TARGET_FILE:${solver}>;ARES_ROWS_BIN=$<TARGET_FILE:rows_check>")

# The multigrid cycle (FAS) on a two-block turbulent flat plate, three grid levels, each in its own runs/<mode>
ares_test(Multigrid.NoneInert multigrid-fas 1
  "cycle = none with the other keys of the FAS cycle set writes the files of the run without them, bit for bit" inert)
ares_test(Multigrid.Start multigrid-fas 1
  "FAS cycle from cycle-start and Spalart-Allmaras in it from cycle-turbulence-start: as a restart, bit for bit" start)
ares_test(Multigrid.Checks multigrid-fas 1
  "a FAS cycle that cannot work stops at the set-up and at a reading of input.ini, the grid level in the shell line"
  checks)

# The manifold across MPI ranks: the two sides of the manifold on two ranks give the fields of one rank bit for bit. It
# runs mpiexec ($ARES_MPIEXEC), so it is not a ci test (those run as one process): ctest -L mpi
if(USE_MPI)
  add_test(NAME MPIManifold COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/manifold/run.sh mpi)
  set_tests_properties(MPIManifold PROPERTIES
    ENVIRONMENT "ARES_BIN=$<TARGET_FILE:${solver}>;ARES_MPIEXEC=${MPIEXEC_EXECUTABLE}"
    LABELS "mpi"
    PROCESSORS 2
    TIMEOUT 600)
  # The FAS cycle across MPI ranks: the two blocks of the flat plate of multigrid-fas on two ranks, the correction of the
  # coarse levels prolongated across the connection face between them, give the files of one rank bit for bit
  add_test(NAME MPIMultigrid COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/multigrid-fas/run.sh mpi)
  set_tests_properties(MPIMultigrid PROPERTIES
    ENVIRONMENT "ARES_BIN=$<TARGET_FILE:${solver}>;ARES_MPIEXEC=${MPIEXEC_EXECUTABLE}"
    LABELS "mpi"
    PROCESSORS 2
    TIMEOUT 600)
endif()

# One test per turbulence model, each in its own runs/<model>: short runs from a turbulent boundary layer (smoke tests,
# not accuracy: the flat-plate verification is test/flat-plate-turbulent-tmr). SAcomp is refused by ARES at set-up.
foreach(model SA SA-R SA-RC SA-QCR2000 SA-rough SA-rough-QCR2000 SST SST-RC Wilcox2006
              SSGLRR SSGLRR-SD SSGLRR-w2019 SSGLRR-w2019-SD)
  ares_test(TurbulenceSmoke.${model} turbulence-smoke 1 "300 iterations of ${model} on a coarse flat plate" ${model})
endforeach()
