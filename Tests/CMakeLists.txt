#=============================================================================
# PeleC Testing
#
# The cases are registered with PelePhysics' shared testing support
# (Submodules/PelePhysics/Support/testing: pele_testing_setup describes how
# PeleC's runs are driven, pele_add_case registers a case with its checks).
# Every case runs 10 steps from Exec/RegTests/<EXE_DIR>/<NAME>.inp, under MPI
# with FPE traps when AMReX is built for them; the checks read the
# DiagSummary the run writes (pele_summary.csv). PELE_SAVE_GOLDS /
# PELE_ENABLE_FCOMPARE_FOR_TESTS save or compare the final plot file, as
# CI's comparison with the base branch does.
#=============================================================================

configure_file(${CMAKE_CURRENT_SOURCE_DIR}/CTestCustom.cmake ${CMAKE_BINARY_DIR}/CTestCustom.cmake)
include(${CMAKE_SOURCE_DIR}/Submodules/PelePhysics/Support/testing/PeleTesting.cmake)

pele_testing_setup(
  MAX_STEP_KEY max_step
  DIAG_PREFIX pelec
  RUNTIME_OPTIONS amrex.the_arena_is_managed=0 amrex.the_arena_init_size=0
                  amr.checkpoint_files_output=0 amr.plot_files_output=0
  CONSERVED density rho_E
  BOUNDS_FIELDS density Temp "Y(*)"  # quoted: CMake splits it at the parentheses
  PLOT_OPTIONS amr.plot_files_output=1 amr.plot_file=@PREFIX@ amr.plot_int=@INT@
               amr.file_name_digits=5
  NO_PLOT_OPTIONS amr.plot_files_output=0
  CHECKPOINT_OPTIONS amr.checkpoint_files_output=1 amr.check_file=chk amr.check_int=@STEP@
                     amr.file_name_digits=5
  RESTART_OPTIONS amr.restart=@CHECKPOINT@ amr.checkpoint_files_output=0)

# The sprays' box-size and restart test (test_spray.py): two box sizes,
# each run to step 9 and restarted from step 5, their plot files compared
# with fcompare. Threads as pele_add_case gives its cases.
function(add_test_spray NAME)
  set(src ${CMAKE_SOURCE_DIR}/Exec/RegTests/${NAME})
  set(dir ${CMAKE_BINARY_DIR}/Exec/RegTests/${NAME})
  set(exe ${dir}/${PROJECT_NAME}-${NAME})
  file(GLOB dat "${src}/*.dat")
  file(COPY ${src}/${NAME}.inp ${dat} DESTINATION ${dir})
  _pele_fcompare(fcompare)
  add_test(NAME ${NAME} COMMAND bash -c "set -o pipefail && ${PELE_TESTING_PYTHON} \
${CMAKE_CURRENT_SOURCE_DIR}/test_spray.py --test_dir ${dir} --run_cmd '${PELE_TESTING_MPI}' \
--pele_exec ${exe} --fcomp_exec ${fcompare} --input_file ${NAME}.inp 2>&1 | tee ${NAME}.log")
  set_tests_properties(${NAME} PROPERTIES
    TIMEOUT 18000 PROCESSORS ${PELE_NP} WORKING_DIRECTORY ${dir}
    LABELS "regression;verification" ATTACHED_FILES "${dir}/${NAME}.log")
  if(PELE_ENABLE_OPENMP AND PELE_OMP_THREADS
     AND NOT (PELE_ENABLE_CUDA OR PELE_ENABLE_HIP OR PELE_ENABLE_SYCL))
    math(EXPR procs "${PELE_NP} * ${PELE_OMP_THREADS}")
    set_tests_properties(${NAME} PROPERTIES PROCESSORS ${procs})
    set_property(TEST ${NAME} APPEND PROPERTY ENVIRONMENT_MODIFICATION
                 OMP_NUM_THREADS=set:${PELE_OMP_THREADS}
                 OMPI_MCA_hwloc_base_binding_policy=set:none
                 PRTE_MCA_hwloc_default_binding_policy=set:none)
  endif()
endfunction()

#=============================================================================
# Cases
#
# Checks (see PeleTesting.cmake): conservation (closed domains: the volume
# integrals of density and rho_E constant to 1e-13); bounds (finite; Temp,
# density > 0; Y in [0, 1]); order (observed order of accuracy of the MMS
# errors); script (the case's own check, with pytest). A case without checks
# must finish, and its plot file is compared with the base branch's. The
# COSTs (seconds, measured) let ctest start the longest cases first.
#=============================================================================

# Run in CI
pele_add_case(NAME multispecsod-1 EXE_DIR MultiSpecSod COST 119.76)
pele_add_case(NAME pmf-lidryer-arkode EXE_DIR PMF COST 1009.96)
pele_add_case(NAME pmf-lidryer-arkode-10dx EXE_DIR PMF COST 1014.52)
# Multicomponent diffusion (PelePhysics extended transport API; the PMF case
# enables the LCT conductivity models). Costs estimated from the measured
# 1.9x and 2.6x per-step ratios to pmf-lidryer-cvode
pele_add_case(NAME pmf-lidryer-matrixdiff EXE_DIR PMF COST 1250.0)
pele_add_case(NAME pmf-lidryer-multicomp EXE_DIR PMF COST 1700.0)
pele_add_case(NAME pmf-srk-1 EXE_DIR PMF-SRK COST 1965.39)
pele_add_case(NAME masscons-mol-1 EXE_DIR MassCons CHECKS conservation COST 25.26)
pele_add_case(NAME masscons-mol-2 EXE_DIR MassCons CHECKS conservation COST 25.03)
pele_add_case(NAME masscons-mol-eb EXE_DIR MassCons CHECKS conservation COST 71.78)
pele_add_case(NAME masscons-plm EXE_DIR MassCons CHECKS conservation COST 28.61)
pele_add_case(NAME masscons-plm-eb EXE_DIR MassCons CHECKS conservation COST 193.64)
pele_add_case(NAME masscons-ppm EXE_DIR MassCons CHECKS conservation COST 26.1)
pele_add_case(NAME masscons-isothermal EXE_DIR MassCons CHECKS conservation COST 24.41)
pele_add_case(NAME masscons-isothermal-whydro EXE_DIR MassCons COST 31.38)
pele_add_case(NAME tg-1 EXE_DIR TG CHECKS conservation COST 1759.65)
pele_add_case(NAME tg-2 EXE_DIR TG CHECKS conservation COST 1020.4)
pele_add_case(NAME tgreact EXE_DIR TGReact CHECKS conservation COST 651.04)
pele_add_case(NAME hit-1 EXE_DIR HIT CHECKS conservation COST 288.92)
pele_add_case(NAME hit-2 EXE_DIR HIT CHECKS conservation COST 293.6)
pele_add_case(NAME hit-3 EXE_DIR HIT CHECKS conservation COST 286.03)
if(PELE_DIM GREATER 2)
  pele_add_case(NAME hit-les EXE_DIR HIT CHECKS conservation COST 70.53)
endif()
pele_add_case(NAME sod-1 EXE_DIR Sod COST 610.43)
# The 2-D NSCBC protocols: their inputs carry 2-D geometry, so they are
# dim-gated like hit-les; the -3d pair below covers three dimensions.
if(PELE_DIM EQUAL 2)
  pele_add_case(NAME nscbc-acoustic EXE_DIR NSCBC-Acoustic)
  pele_add_case(NAME nscbc-acoustic-amr EXE_DIR NSCBC-Acoustic)
  pele_add_case(NAME nscbc-acoustic-eb EXE_DIR NSCBC-Acoustic)
  pele_add_case(NAME nscbc-covo EXE_DIR NSCBC-COVO)
  pele_add_case(NAME nscbc-pulse2d EXE_DIR NSCBC-COVO)
  # The acoustic tests and nscbc-pulse2d are still bitwise ambient at their
  # faces after the ten steps (the flame cases are not, but run with the
  # registers off); this one puts a signal on two faces and a corner, with
  # the NDNR registers and the beta < 1 transverse terms (and pad) on.
  pele_add_case(NAME nscbc-pulse2d-registers EXE_DIR NSCBC-COVO)
  pele_add_case(NAME nscbc-flameoutflow EXE_DIR NSCBC-FlameOutflow)
  pele_add_case(NAME nscbc-pmf EXE_DIR NSCBC-PMF)
  pele_add_case(NAME nscbc-flameoutflow-drm EXE_DIR NSCBC-FlameOutflow-DRM)
endif()
if(PELE_DIM EQUAL 3)
  pele_add_case(NAME nscbc-acoustic-3d EXE_DIR NSCBC-Acoustic)
  pele_add_case(NAME nscbc-acoustic-3d-radial EXE_DIR NSCBC-Acoustic)
endif()
pele_add_case(NAME sod-2 EXE_DIR Sod COST 562.62)
pele_add_case(NAME sod-3 EXE_DIR Sod CHECKS conservation COST 70.84)
pele_add_case(NAME sod-4 EXE_DIR Sod CHECKS conservation COST 1181.49)
pele_add_case(NAME channel-1 EXE_DIR ChannelFlow COST 2680.3)
# No FPE traps
pele_add_case(NAME eb-c3 EXE_DIR EB-C3 COST 243.98
              OPTIONS amrex.signal_handling=0 amrex.abort_on_unused_inputs=0)
pele_add_case(NAME eb-c4 EXE_DIR EB-C4-5 COST 83.75)
pele_add_case(NAME eb-c5 EXE_DIR EB-C4-5 COST 85.58)
if(PELE_DIM GREATER 2)
  pele_add_case(NAME eb-c8-rere-plm EXE_DIR EB-C8 COST 2948.3)
  pele_add_case(NAME tc EXE_DIR EB-TaylorCouette CHECKS conservation COST 1235.12)
endif()
pele_add_case(NAME eb-c9 EXE_DIR EB-C9 CHECKS conservation COST 182.88)
pele_add_case(NAME eb-c10 EXE_DIR EB-C10 COST 263.63)
pele_add_case(NAME eb-c11 EXE_DIR EB-C11 CHECKS conservation COST 411.33)
pele_add_case(NAME eb-c12 EXE_DIR EB-C12 CHECKS conservation COST 122.61)
if(PELE_DIM EQUAL 2)
  pele_add_case(NAME eb-flowpastcylinder-re500 EXE_DIR EB-FlowPastCylinder)
  pele_add_case(NAME auxquantities_eb EXE_DIR AuxQuantities)
endif()
# pele_add_case(NAME eb-c14 EXE_DIR EB-C14) # disabled: FPE in ghost cells
pele_add_case(NAME eb-converging-nozzle EXE_DIR EB-ConvergingNozzle COST 2092.07)
pele_add_case(NAME eb-inflowbc EXE_DIR EB-InflowBC COST 2087.4)
if(PELE_DIM GREATER 2)
  # Can run in 2D, with a different input
  pele_add_case(NAME shock-cylinder EXE_DIR Sod COST 159.72)
endif()
if(PELE_ENABLE_PARTICLES AND NOT PELE_SKIP_NON_FCOMPARE_TESTS AND PELE_DIM EQUAL 2)
  add_test_spray(Spray-Conv)
endif()
if(PELE_ENABLE_MASA)
  pele_add_case(NAME mms-3 EXE_DIR MMS COST 55.21)
  pele_add_case(NAME mms-1 EXE_DIR MMS COST 56.97)
  pele_add_case(NAME mms-2 EXE_DIR MMS COST 155.09)
  pele_add_case(NAME mms-4 EXE_DIR MMS COST 58.69)
  pele_add_case(NAME ebmms-1 EXE_DIR EB-C1 COST 105.59)
  pele_add_case(NAME ebmms-2 EXE_DIR EB-C1 COST 190.29)
  if(PELE_DIM GREATER 2)
    pele_add_case(NAME mms-5 EXE_DIR MMS COST 65.89)
  endif()
endif()
if(PELE_ENABLE_HDF5)
  # HDF5 plot files, which fcompare does not read: no gold files
  pele_add_case(NAME pmf-hdf5 EXE_DIR PMF NO_GOLDS COST 683.51)
  pele_add_case(NAME eb-converging-nozzle-hdf5 EXE_DIR EB-ConvergingNozzle NO_GOLDS COST 1835.36)
  if(PELE_ENABLE_HDF5_ZFP)
    pele_add_case(NAME pmf-hdf5-zfp EXE_DIR PMF NO_GOLDS COST 677.14)
    pele_add_case(NAME eb-converging-nozzle-hdf5-zfp EXE_DIR EB-ConvergingNozzle NO_GOLDS
                  COST 1835.36)
  endif()
endif()
if(PELE_ENABLE_ASCENT)
  pele_add_case(NAME pmf-ascent EXE_DIR PMF)
endif()
pele_add_case(NAME soot-zerod EXE_DIR Soot-ZeroD COST 94.86)

# Not run in CI
pele_add_case(NAME pmf-lidryer-rk64 EXE_DIR PMF NO_CI COST 676.01)
pele_add_case(NAME pmf-lidryer-cvode EXE_DIR PMF NO_CI COST 655.63)
pele_add_case(NAME sedov-1 EXE_DIR Sedov NO_CI COST 946.91)
pele_add_case(NAME shu-osher-1 EXE_DIR Shu-Osher NO_CI COST 34.23)
pele_add_case(NAME zerod-1 EXE_DIR zeroD NO_CI COST 59.04)
if(PELE_ENABLE_PARTICLES AND PELE_ENABLE_FCOMPARE_FOR_TESTS)
  pele_add_case(NAME spray-eb EXE_DIR Spray-EB NO_CI COST 1842.63)
  pele_add_case(NAME spray-a-wbreakup EXE_DIR Spray-A-Wbreakup NO_CI COST 321.69)
endif()
pele_add_case(NAME soot-flame EXE_DIR Soot-Flame NO_CI COST 565.77)
pele_add_case(NAME eb-c7 EXE_DIR EB-C7 NO_CI COST 2332.14)
pele_add_case(NAME eb-bluffbody-1 EXE_DIR EB-BluffBody NO_CI COST 1088.9)
if(PELE_DIM GREATER 2)
  pele_add_case(NAME eb-c8 EXE_DIR EB-C8 NO_CI COST 4651.67)
  pele_add_case(NAME eb-c8-rere-mol EXE_DIR EB-C8 NO_CI COST 2512.36)
  pele_add_case(NAME rotor EXE_DIR EB-Rotor4Blade NO_CI COST 1554.57)
  pele_add_case(NAME tg-3 EXE_DIR TG NO_CI COST 1216.44)
  pele_add_case(NAME tg-4 EXE_DIR TG NO_CI COST 1198.06)
endif()

#=============================================================================
# Verification
#=============================================================================
if(PELE_ENABLE_MASA AND PELE_DIM GREATER 2)
  # The MMS errors symmetric in x, y and z (the case's script reads PeleC's
  # mmslog)
  pele_add_case(NAME symmetry EXE_DIR MMS CHECKS script CHECK_SCRIPT symmetry.py COST 250.5)
  pele_add_case(NAME eb-symmetry-mol EXE_DIR EB-C1 CHECKS script CHECK_SCRIPT eb-symmetry.py
                COST 515.05)
  pele_add_case(NAME eb-symmetry-plm EXE_DIR EB-C1 CHECKS script CHECK_SCRIPT eb-symmetry.py
                COST 764.82)

  # Second order over 12, 16 and 24 cells: the finest pair's observed order
  # within 0.25 of 2. Too slow with the sanitizers.
  if(NOT (PELE_ENABLE_SANITIZE_FOR_TESTS OR PELE_SANITIZERS))
    foreach(name IN ITEMS cns-no-amr cns-no-amr-mol cns-les-no-amr)
      pele_add_case(NAME ${name} EXE_DIR MMS CHECKS order RESOLUTIONS 12 16 24
                    ORDER_VARS rhommserror ummserror vmmserror wmmserror pmmserror
                    ORDER_EXPECTED 2 ORDER_PAIRS finest NO_CI)
    endforeach()
  endif()
endif()
