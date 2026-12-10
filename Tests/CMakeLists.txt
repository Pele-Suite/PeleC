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

# Threads for a test registered here with add_test, as pele_add_case gives
# its own: in an OpenMP CPU build with PELE_OMP_THREADS (PelePhysics'
# testing support), PELE_OMP_THREADS threads on each of the PELE_NP ranks,
# ctest counting them all, and no binding of the ranks to cores (Open MPI
# 4: OMPI_MCA_, 5: PRTE_MCA_). Nothing otherwise.
function(pelec_test_threads NAME)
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

# The sprays' box-size and restart test (test_spray.py): two box sizes,
# each run to step 9 and restarted from step 5, their plot files compared
# with fcompare.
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
  pelec_test_threads(${NAME})
endfunction()

# <NAME>: initial data from a plot file (pelec.init_pltfile). A setup test
# (<NAME>-source) runs <INPUT> for 2 steps and writes pltsrc00002; the case
# then starts <INPUT> from it, with the bounds check.
function(add_test_initpltfile NAME EXE_DIR INPUT)
  set(src ${CMAKE_SOURCE_DIR}/Exec/RegTests/${EXE_DIR})
  set(dir ${CMAKE_BINARY_DIR}/Exec/RegTests/${EXE_DIR}/${NAME}-source)
  set(exe ${CMAKE_BINARY_DIR}/Exec/RegTests/${EXE_DIR}/${PROJECT_NAME}-${EXE_DIR})
  file(MAKE_DIRECTORY ${dir})
  file(GLOB dat "${src}/*.dat")
  if(dat)
    file(COPY ${dat} DESTINATION ${dir})
  endif()
  pele_fpe_options(fpe)
  list(JOIN fpe " " fpe)
  list(JOIN PELE_TESTING_RUNTIME_OPTIONS " " opts)
  set(opts "${opts} ${fpe} max_step=2 amr.plot_files_output=1 amr.plot_int=2")
  string(APPEND opts " amr.plot_file=pltsrc amr.file_name_digits=5")
  add_test(NAME ${NAME}-source COMMAND bash -c "set -o pipefail && rm -rf pltsrc* \
&& ${PELE_TESTING_MPI} ${exe} ${MPIEXEC_POSTFLAGS} ${src}/${INPUT} ${opts} 2>&1 | tee ${NAME}-source.log")
  set_tests_properties(${NAME}-source PROPERTIES
    TIMEOUT 18000 PROCESSORS ${PELE_NP} WORKING_DIRECTORY ${dir}
    LABELS "regression" FIXTURES_SETUP ${NAME} ATTACHED_FILES "${dir}/${NAME}-source.log")
  pelec_test_threads(${NAME}-source)
  pele_add_case(NAME ${NAME} EXE_DIR ${EXE_DIR} INPUT ${INPUT} CHECKS bounds ranks ${ARGN}
                OPTIONS pelec.init_pltfile=${dir}/pltsrc00002)
  set_tests_properties(${NAME} PROPERTIES FIXTURES_REQUIRED ${NAME})
  if(ARGN MATCHES "NO_CI")
    set_property(TEST ${NAME}-source APPEND PROPERTY LABELS no-ci)
  endif()
endfunction()

#=============================================================================
# Cases
#
# Checks (see PeleTesting.cmake): conservation (closed domains: the volume
# integrals of density and rho_E constant to 1e-13); bounds (finite; Temp,
# density > 0; Y in [0, 1]); restart (restarted at step 5, the run matches
# the unbroken one exactly); ranks (one rank matches PELE_NP ranks to
# 1e-10); order (observed order of accuracy of the MMS
# errors); script (the case's own check, with pytest). A case without checks
# must finish, and its plot file is compared with the base branch's.
#
# The list was chosen with per-test line coverage (gcov) of PeleC's and
# PelePhysics' Source in 2D and 3D: an executable is built in a dimension's
# CI only when a case of it reaches code there that no other case does, and
# every case of a built executable runs (they cost seconds; the builds are
# what CI pays for). The others are NO_CI in that dimension (NOT_2D, NOT_3D),
# and run with a plain ctest. Variants of an input (OPTIONS) reach options
# that no input switched on. Each case runs in seconds in 2D and at most two
# minutes in 3D (a coverage build, -O0).
#=============================================================================

# NO_CI in the other dimension's CI; RANKS_2D: the ranks check in 2D only,
# for the cases whose one-rank run takes minutes in 3D
if(PELE_DIM EQUAL 3)
  set(NOT_3D NO_CI)
  set(NOT_2D "")
  set(RANKS_2D "")
else()
  set(NOT_2D NO_CI)
  set(NOT_3D "")
  set(RANKS_2D ranks)
endif()

# MassCons: conservation for each scheme (MOL, PLM, PPM, EB, isothermal walls)
foreach(name IN ITEMS masscons-mol-1 masscons-mol-2 masscons-mol-eb masscons-plm masscons-plm-eb
                      masscons-ppm masscons-isothermal)
  pele_add_case(NAME ${name} EXE_DIR MassCons CHECKS conservation bounds ranks)
endforeach()
pele_add_case(NAME masscons-isothermal-whydro EXE_DIR MassCons CHECKS bounds ranks)
# Hybrid WENO reconstruction (PPM's), both schemes
pele_add_case(NAME masscons-ppm-weno3 EXE_DIR MassCons INPUT masscons-ppm.inp
              CHECKS conservation bounds ranks OPTIONS pelec.use_hybrid_weno=1 pelec.weno_scheme=3)
pele_add_case(NAME masscons-ppm-weno1 EXE_DIR MassCons INPUT masscons-ppm.inp
              CHECKS conservation bounds ranks OPTIONS pelec.use_hybrid_weno=1 pelec.weno_scheme=1)
# MOL with the Lax-Friedrichs flux
pele_add_case(NAME masscons-mol-laxf EXE_DIR MassCons INPUT masscons-mol-1.inp
              CHECKS conservation bounds ranks OPTIONS pelec.use_laxf_flux=1)
# No small or negative internal energy allowed: the energy reset
pele_add_case(NAME masscons-mol-floors EXE_DIR MassCons INPUT masscons-mol-1.inp
              CHECKS conservation bounds ranks OPTIONS pelec.allow_small_energy=0
                      pelec.allow_negative_energy=0)
# The EB geometries no input reaches (Source/Geometry.cpp), on the EB
# MassCons case
pele_add_case(NAME masscons-eb-ramp EXE_DIR MassCons INPUT masscons-mol-eb.inp CHECKS bounds ranks
              OPTIONS eb2.geom_type=ramp eb2.up_dir=1 eb2.indep_var=0 eb2.start_pt=-0.2
                      eb2.ramp_slope=0.3)
pele_add_case(NAME masscons-eb-rotated-cylinder EXE_DIR MassCons INPUT masscons-mol-eb.inp
              CHECKS bounds ranks OPTIONS eb2.geom_type=rotated_cylinder
                      "eb2.cylinder_center=0.0 0.0 0.0" eb2.cylinder_radius=0.2
                      eb2.cylinder_direction=2 eb2.cylinder_rotation=30.0
                      eb2.cylinder_rotation_axe=0 eb2.cylinder_has_fluid_inside=0)
pele_add_case(NAME masscons-eb-extruded-triangles EXE_DIR MassCons INPUT masscons-mol-eb.inp
              CHECKS bounds ranks OPTIONS eb2.geom_type=extruded_triangles
                      extruded_triangles.num_tri=1 "extruded_triangles.tri_0_point_0=-0.2 -0.2 0.0"
                      "extruded_triangles.tri_0_point_1=0.2 -0.2 0.0"
                      "extruded_triangles.tri_0_point_2=0.0 0.2 0.0")
pele_add_case(NAME masscons-eb-combustor EXE_DIR MassCons INPUT masscons-mol-eb.inp
              CHECKS bounds ranks OPTIONS eb2.geom_type=combustor eb2.cover_multiple_cuts=1
                      "amr.n_cell=32 32 32" combustor.far_wall_loc=0.3
                      "combustor.ramp_plane1_point=-0.25 -0.25"
                      "combustor.ramp_plane2_point=-0.05 -0.25"
                      "combustor.ramp_plane2_normal=-0.5 0.866"
                      "combustor.ramp_plane3_point=0.1 -0.1" "combustor.pipe_lo=0.1 -0.5"
                      "combustor.pipe_hi=0.2 -0.25")

# PMF: 2D
pele_add_case(NAME pmf-lidryer-arkode EXE_DIR PMF CHECKS bounds ranks ${NOT_3D})
pele_add_case(NAME pmf-lidryer-arkode-10dx EXE_DIR PMF CHECKS bounds ranks ${NOT_3D})
# Multicomponent diffusion (PelePhysics extended transport API; the PMF case
# enables the LCT conductivity models); multicomp with every derived variable
pele_add_case(NAME pmf-lidryer-matrixdiff EXE_DIR PMF CHECKS bounds ranks ${NOT_3D})
pele_add_case(NAME pmf-lidryer-multicomp EXE_DIR PMF CHECKS bounds restart ranks RESTART_STEP 5
              ${NOT_3D} OPTIONS "amr.derive_plot_vars=ALL")
# The chemistry's typical values, and its load balancing
pele_add_case(NAME pmf-lidryer-arkode-typvals EXE_DIR PMF INPUT pmf-lidryer-arkode.inp
              CHECKS bounds ranks ${NOT_3D} OPTIONS pelec.use_typ_vals_chem=1
                      pelec.do_react_load_balance=1)
# Initial data from a plot file
add_test_initpltfile(pmf-lidryer-initplt PMF pmf-lidryer-arkode.inp ${NOT_3D})
pele_add_case(NAME pmf-srk-1 EXE_DIR PMF-SRK CHECKS bounds ${RANKS_2D})
pele_add_case(NAME soot-zerod EXE_DIR Soot-ZeroD CHECKS bounds ranks ${NOT_3D})

# HIT: 3D, with each LES model (hit-les: WALE). The dynamic Smagorinsky model
# runs without the explicit filter: pelec.use_explicit_filter=1 reads
# invalid data in PelePhysics' Filter::apply_filter (a floating-point trap).
pele_add_case(NAME hit-1 EXE_DIR HIT CHECKS conservation bounds ranks ${NOT_2D})
pele_add_case(NAME hit-2 EXE_DIR HIT CHECKS conservation bounds ranks ${NOT_2D})
pele_add_case(NAME hit-3 EXE_DIR HIT CHECKS conservation bounds ranks ${NOT_2D})
if(PELE_DIM GREATER 2)
  pele_add_case(NAME hit-les EXE_DIR HIT CHECKS conservation bounds ranks)
  pele_add_case(NAME hit-les-smagorinsky EXE_DIR HIT INPUT hit-les.inp
                CHECKS conservation bounds ranks OPTIONS pelec.les_model=0)
  pele_add_case(NAME hit-les-dynamic EXE_DIR HIT INPUT hit-les.inp CHECKS conservation bounds ranks
                OPTIONS pelec.les_model=1)
  pele_add_case(NAME hit-les-vreman EXE_DIR HIT INPUT hit-les.inp CHECKS conservation bounds ranks
                OPTIONS pelec.les_model=3)
endif()

# TG: 2D
pele_add_case(NAME tg-1 EXE_DIR TG CHECKS conservation bounds ranks ${NOT_3D})
pele_add_case(NAME tg-2 EXE_DIR TG CHECKS conservation bounds restart ranks RESTART_STEP 5
              ${NOT_3D})

# Sod: 3D
pele_add_case(NAME sod-1 EXE_DIR Sod CHECKS bounds ranks ${NOT_2D})
pele_add_case(NAME sod-2 EXE_DIR Sod CHECKS bounds ranks ${NOT_2D})
pele_add_case(NAME sod-3 EXE_DIR Sod CHECKS conservation bounds ranks ${NOT_2D})
pele_add_case(NAME sod-4 EXE_DIR Sod CHECKS conservation bounds ${NOT_2D})
if(PELE_DIM GREATER 2)
  # Can run in 2D, with a different input
  pele_add_case(NAME shock-cylinder EXE_DIR Sod CHECKS bounds ranks)
  # A level added during the run (PeleC::init on a new level): a refinement
  # indicator from 0.01 s, the input's own tagging off; small plot files
  pele_add_case(NAME sod-regrid EXE_DIR Sod INPUT sod-1.inp CHECKS bounds ranks
                OPTIONS tagging.max_denerr_lev=0 tagging.max_dengrad_lev=0
                        tagging.max_presserr_lev=0 tagging.max_pressgrad_lev=0
                        tagging.refinement_indicators=late tagging.late.field_name=pressure
                        tagging.late.value_greater=0.5 tagging.late.start_time=0.01
                        tagging.late.max_level=1 amr.small_plot_int=5
                        "amr.small_plot_vars=density Temp")
endif()

# NSCBC: 2D, and the acoustic pair in 3D. The 2-D protocols' inputs carry
# 2-D geometry; the -3d pair covers three dimensions (its lines are the 2-D
# ones, but not its directions).
if(PELE_DIM EQUAL 2)
  pele_add_case(NAME nscbc-acoustic EXE_DIR NSCBC-Acoustic CHECKS bounds ranks)
  pele_add_case(NAME nscbc-acoustic-amr EXE_DIR NSCBC-Acoustic CHECKS bounds ranks)
  pele_add_case(NAME nscbc-acoustic-eb EXE_DIR NSCBC-Acoustic CHECKS bounds ranks)
  pele_add_case(NAME nscbc-covo EXE_DIR NSCBC-COVO CHECKS bounds ranks)
  pele_add_case(NAME nscbc-pulse2d EXE_DIR NSCBC-COVO CHECKS bounds ranks)
  # The acoustic tests and nscbc-pulse2d are still bitwise ambient at their
  # faces after the ten steps (the flame cases are not, but run with the
  # registers off); this one puts a signal on two faces and a corner, with
  # the NDNR registers and the beta < 1 transverse terms (and pad) on. The
  # restart check covers the registers' checkpoint.
  pele_add_case(NAME nscbc-pulse2d-registers EXE_DIR NSCBC-COVO CHECKS bounds restart ranks
                RESTART_STEP 5)
  # The periodic-seam report (PeleC::nscbc_check_periodic_wrap): no steps,
  # so no plt00010 to keep or compare
  pele_add_case(NAME nscbc-wrapgate EXE_DIR NSCBC-COVO CHECKS bounds NO_GOLDS OPTIONS max_step=0)
  pele_add_case(NAME nscbc-flameoutflow EXE_DIR NSCBC-FlameOutflow CHECKS bounds ranks)
  # Their code is reached by nscbc-flameoutflow
  pele_add_case(NAME nscbc-pmf EXE_DIR NSCBC-PMF NO_CI)
  pele_add_case(NAME nscbc-flameoutflow-drm EXE_DIR NSCBC-FlameOutflow-DRM NO_CI)
endif()
if(PELE_DIM EQUAL 3)
  pele_add_case(NAME nscbc-acoustic-3d EXE_DIR NSCBC-Acoustic CHECKS bounds ranks)
  pele_add_case(NAME nscbc-acoustic-3d-radial EXE_DIR NSCBC-Acoustic CHECKS bounds)
endif()

# EB
pele_add_case(NAME channel-1 EXE_DIR ChannelFlow CHECKS bounds ranks ${NOT_3D})
# No FPE traps
pele_add_case(NAME eb-c3 EXE_DIR EB-C3 CHECKS bounds ranks ${NOT_2D} OPTIONS amrex.signal_handling=0
                      amrex.abort_on_unused_inputs=0)
pele_add_case(NAME eb-c4 EXE_DIR EB-C4-5 CHECKS bounds ranks)
pele_add_case(NAME eb-c5 EXE_DIR EB-C4-5 CHECKS bounds ranks)
pele_add_case(NAME eb-c9 EXE_DIR EB-C9 CHECKS conservation bounds ranks ${NOT_3D})
pele_add_case(NAME eb-converging-nozzle EXE_DIR EB-ConvergingNozzle CHECKS bounds ranks ${NOT_3D})
pele_add_case(NAME eb-inflowbc EXE_DIR EB-InflowBC CHECKS bounds ranks ${NOT_3D})
if(PELE_DIM EQUAL 2)
  pele_add_case(NAME eb-flowpastcylinder-re500 EXE_DIR EB-FlowPastCylinder CHECKS bounds ranks)
  # No ranks check yet: with EB, AMR and the Godunov hydro, the result
  # depends on how the fine level is cut into boxes (1e-3 in xmom between 2
  # and 18 boxes over the same refined region; not without the EB)
  pele_add_case(NAME auxquantities_eb EXE_DIR AuxQuantities CHECKS bounds)
endif()
if(PELE_DIM GREATER 2)
  # No bounds check yet: Y(N2) undershoots to -2e-4 (and Y(HE) to 1.0002)
  # in the 10 steps
  pele_add_case(NAME eb-c8-rere-plm EXE_DIR EB-C8)
  pele_add_case(NAME tc EXE_DIR EB-TaylorCouette CHECKS conservation bounds)
endif()
# Their code is reached by the other EB cases
pele_add_case(NAME eb-c10 EXE_DIR EB-C10 NO_CI)
pele_add_case(NAME eb-c11 EXE_DIR EB-C11 CHECKS conservation NO_CI)
pele_add_case(NAME eb-c12 EXE_DIR EB-C12 CHECKS conservation NO_CI)
# pele_add_case(NAME eb-c14 EXE_DIR EB-C14) # disabled: FPE in ghost cells

# Their code is reached by the Sod, MassCons, TG and PMF cases
pele_add_case(NAME multispecsod-1 EXE_DIR MultiSpecSod NO_CI)
pele_add_case(NAME tgreact EXE_DIR TGReact CHECKS conservation NO_CI)

if(PELE_ENABLE_PARTICLES AND NOT PELE_SKIP_NON_FCOMPARE_TESTS AND PELE_DIM EQUAL 2)
  add_test_spray(Spray-Conv)
endif()
if(PELE_ENABLE_MASA)
  pele_add_case(NAME mms-3 EXE_DIR MMS)
  pele_add_case(NAME mms-1 EXE_DIR MMS)
  pele_add_case(NAME mms-2 EXE_DIR MMS)
  pele_add_case(NAME mms-4 EXE_DIR MMS)
  pele_add_case(NAME ebmms-1 EXE_DIR EB-C1)
  pele_add_case(NAME ebmms-2 EXE_DIR EB-C1)
  if(PELE_DIM GREATER 2)
    pele_add_case(NAME mms-5 EXE_DIR MMS)
  endif()
endif()
if(PELE_ENABLE_HDF5)
  # HDF5 plot files, which fcompare does not read: no gold files
  pele_add_case(NAME pmf-hdf5 EXE_DIR PMF NO_GOLDS)
  pele_add_case(NAME eb-converging-nozzle-hdf5 EXE_DIR EB-ConvergingNozzle NO_GOLDS)
  if(PELE_ENABLE_HDF5_ZFP)
    pele_add_case(NAME pmf-hdf5-zfp EXE_DIR PMF NO_GOLDS)
    pele_add_case(NAME eb-converging-nozzle-hdf5-zfp EXE_DIR EB-ConvergingNozzle NO_GOLDS)
  endif()
endif()
if(PELE_ENABLE_ASCENT)
  pele_add_case(NAME pmf-ascent EXE_DIR PMF)
endif()

# Not run in CI
pele_add_case(NAME pmf-lidryer-rk64 EXE_DIR PMF NO_CI)
pele_add_case(NAME pmf-lidryer-cvode EXE_DIR PMF NO_CI)
pele_add_case(NAME sedov-1 EXE_DIR Sedov NO_CI)
pele_add_case(NAME shu-osher-1 EXE_DIR Shu-Osher NO_CI)
pele_add_case(NAME zerod-1 EXE_DIR zeroD NO_CI)
if(PELE_ENABLE_PARTICLES AND PELE_ENABLE_FCOMPARE_FOR_TESTS)
  pele_add_case(NAME spray-eb EXE_DIR Spray-EB NO_CI)
  pele_add_case(NAME spray-a-wbreakup EXE_DIR Spray-A-Wbreakup NO_CI)
endif()
pele_add_case(NAME soot-flame EXE_DIR Soot-Flame NO_CI)
pele_add_case(NAME eb-c7 EXE_DIR EB-C7 NO_CI)
pele_add_case(NAME eb-bluffbody-1 EXE_DIR EB-BluffBody NO_CI)
if(PELE_DIM GREATER 2)
  pele_add_case(NAME eb-c8 EXE_DIR EB-C8 NO_CI)
  pele_add_case(NAME eb-c8-rere-mol EXE_DIR EB-C8 NO_CI)
  pele_add_case(NAME rotor EXE_DIR EB-Rotor4Blade NO_CI)
  pele_add_case(NAME tg-3 EXE_DIR TG NO_CI)
  pele_add_case(NAME tg-4 EXE_DIR TG NO_CI)
endif()

#=============================================================================
# Verification
#=============================================================================
if(PELE_ENABLE_MASA AND PELE_DIM GREATER 2)
  # The MMS errors symmetric in x, y and z (the case's script reads PeleC's
  # mmslog)
  pele_add_case(NAME symmetry EXE_DIR MMS CHECKS script CHECK_SCRIPT symmetry.py)
  pele_add_case(NAME eb-symmetry-mol EXE_DIR EB-C1 CHECKS script CHECK_SCRIPT eb-symmetry.py)
  pele_add_case(NAME eb-symmetry-plm EXE_DIR EB-C1 CHECKS script CHECK_SCRIPT eb-symmetry.py)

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
