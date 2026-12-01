cmake_minimum_required(VERSION 3.25)

project(hermes-3 LANGUAGES CXX C)

# Extra CMake scripts in cmake/ subdirectory
set(CMAKE_MODULE_PATH "${PROJECT_SOURCE_DIR}/cmake" ${CMAKE_MODULE_PATH})

option(HERMES_UPDATE_GIT_SUBMODULE
       "Check submodules are up-to-date during build" ON)
# Adapted from
# https://cliutils.gitlab.io/modern-cmake/chapters/projects/submodule.html
# Update submodules as needed
function(hermes_update_submodules)
  if(NOT HERMES_UPDATE_GIT_SUBMODULE)
    return()
  endif()
  find_package(Git QUIET)
  if(GIT_FOUND AND EXISTS "${PROJECT_SOURCE_DIR}/.git")
    message(STATUS "Submodule update")
    execute_process(
      COMMAND ${GIT_EXECUTABLE} -c submodule.recurse=false submodule update
              --init --recursive
      WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}
      RESULT_VARIABLE GIT_SUBMOD_RESULT)
    if(NOT GIT_SUBMOD_RESULT EQUAL "0")
      message(
        FATAL_ERROR
          "git submodule update --init failed with ${GIT_SUBMOD_RESULT}, please checkout submodules"
      )
    endif()
  endif()
endfunction()
hermes_update_submodules()

# Get the Git revision
include(GetGitRevisionDescription)
get_git_head_revision(GIT_REFSPEC HERMES_REVISION)
if(HERMES_REVISION STREQUAL "GITDIR-NOTFOUND")
  set(HERMES_REVISION "Unknown")
endif()
message(STATUS "Git revision: ${HERMES_REVISION}")

option(BUILD_SHARED_LIBS "Build shared libs" ON)

# BOUT++ is a dependency
option(HERMES_BUILD_BOUT "Build BOUT++ in external/BOUT-dev" ON)
if(HERMES_BUILD_BOUT)
  set(BOUT_BUILD_EXAMPLES, OFF) # Don't create example makefiles
  set(HERMES_BOUT_SRC
      "external/BOUT-dev"
      CACHE STRING "Directory of BOUT++ dir")
  # Set a consistent variable for the build location with the `find_package`
  # call when we're not building BOUT++ here
  set(bout++_DIR
      ${CMAKE_CURRENT_BINARY_DIR}/external/BOUT-dev
      CACHE FILEPATH "BOUT++ build directory" FORCE)

  add_subdirectory(${HERMES_BOUT_SRC} ${bout++_DIR} SYSTEM)
  # BOUT++ sets this in its own directory scope; expose it to Hermes too.
  set(BOUT_USE_METRIC_3D ${BOUT_ENABLE_METRIC_3D})
else()
  find_package(bout++ REQUIRED)
endif()

include("./cmake/Sanitizers.cmake")

set(HERMES_SOURCES
    src/amjuel_data.cxx
    src/braginskii_collisions.cxx
    src/braginskii_conduction.cxx
    src/braginskii_electron_viscosity.cxx
    src/braginskii_friction.cxx
    src/braginskii_heat_exchange.cxx
    src/braginskii_thermal_force.cxx
    src/braginskii_ion_viscosity.cxx
    src/classical_diffusion.cxx
    src/component.cxx
    src/component_scheduler.cxx
    src/cx_reaction.cxx
    src/ionisation.cxx
    src/izn_rec_reaction.cxx
    src/div_ops.cxx
    src/radial_wall.cxx
    src/neutral_mixed.cxx
    src/neutral_full_velocity.cxx
    src/electromagnetic.cxx
    src/electron_force_balance.cxx
    src/evolve_density.cxx
    src/evolve_energy.cxx
    src/evolve_pressure.cxx
    src/evolve_momentum.cxx
    src/evolve_vorticity_ion_energy.cxx
    src/external_apar.cxx
    src/guarded_options.cxx
    src/isothermal.cxx
    src/quasineutral.cxx
    src/diamagnetic_drift.cxx
    src/recalculate_metric.cxx
    src/relax_potential.cxx
    src/sheath_closure.cxx
    src/sheath_boundary.cxx
    src/sheath_boundary_fci.cxx
    src/sheath_boundary_simple.cxx
    src/sheath_boundary_insulating.cxx
    src/snb_conduction.cxx
    src/fixed_fraction_ions.cxx
    src/sound_speed.cxx
    src/zero_current.cxx
    src/anomalous_diffusion.cxx
    src/selflimiting_source.cxx
    src/binormal_stpm.cxx
    src/recycling.cxx
    src/adas_reaction.cxx
    src/noflow_boundary.cxx
    src/neutral_parallel_diffusion.cxx
    src/neutral_boundary.cxx
    src/permissions.cxx
    src/polarisation_drift.cxx
    src/solkit_neutral_parallel_diffusion.cxx
    src/solkit_hydrogen_charge_exchange.cxx
    src/upstream_density_feedback.cxx
    src/temperature_feedback.cxx
    src/detachment_controller.cxx
    src/reaction.cxx
    src/reaction_data.cxx
    src/reaction_parser.cxx
    src/species_parser.cxx
    src/fieldline_geometry.cxx
    src/fv_laplace_xz.cxx
    src/transform.cxx
    src/vorticity.cxx
    include/adas_reaction.hxx
    include/adas_carbon.hxx
    include/adas_neon.hxx
    include/amjuel_data.hxx
    include/anomalous_diffusion.hxx
    include/selflimiting_source.hxx
    include/classical_diffusion.hxx
    include/cx_reaction.hxx
    include/binormal_stpm.hxx
    include/braginskii_collisions.hxx
    include/braginskii_conduction.hxx
    include/braginskii_electron_viscosity.hxx
    include/braginskii_friction.hxx
    include/braginskii_heat_exchange.hxx
    include/braginskii_ion_viscosity.hxx
    include/braginskii_thermal_force.hxx
    include/component.hxx
    include/component_scheduler.hxx
    include/diamagnetic_drift.hxx
    include/div_ops.hxx
    include/radial_wall.hxx
    include/electromagnetic.hxx
    include/electron_force_balance.hxx
    include/evolve_density.hxx
    include/evolve_energy.hxx
    include/evolve_momentum.hxx
    include/evolve_pressure.hxx
    include/evolve_vorticity_ion_energy.hxx
    include/external_apar.hxx
    include/fixed_density.hxx
    include/fixed_fraction_ions.hxx
    include/fixed_velocity.hxx
    include/guarded_options.hxx
    include/neutral_full_velocity.hxx
    include/hermes_utils.hxx
    include/solkit_hydrogen_charge_exchange.hxx
    include/integrate.hxx
    include/ionisation.hxx
    include/izn_rec_reaction.hxx
    include/neutral_boundary.hxx
    include/neutral_mixed.hxx
    include/neutral_parallel_diffusion.hxx
    include/solkit_neutral_parallel_diffusion.hxx
    include/noflow_boundary.hxx
    include/permissions.hxx
    include/polarisation_drift.hxx
    include/quasineutral.hxx
    include/reaction.hxx
    include/reaction_data.hxx
    include/reaction_settings.hxx
    include/recalculate_metric.hxx
    include/recycling.hxx
    include/relax_potential.hxx
    include/sheath_boundary.hxx
    include/sheath_boundary_fci.hxx
    include/sheath_boundary_simple.hxx
    include/sheath_boundary_insulating.hxx
    include/simple_conduction.hxx
    include/snb_conduction.hxx
    include/sheath_closure.hxx
    include/sound_speed.hxx
    include/species_parser.hxx
    include/upstream_density_feedback.hxx
    include/temperature_feedback.hxx
    include/detachment_controller.hxx
    include/vorticity.hxx
    include/zero_current.hxx
    include/transform.hxx
    include/fixed_fraction_radiation.hxx
    include/simple_pump.hxx
    include/fieldline_geometry.hxx
    include/fv_laplace_xz.hxx
    include/lagged_max.hxx)

# Compile Hermes sources into a library, which can be used for unit tests
add_library(hermes-3-lib ${HERMES_SOURCES})

target_link_libraries(hermes-3-lib PRIVATE bout++::bout++)

target_compile_features(hermes-3-lib PUBLIC cxx_std_17)
set_target_properties(hermes-3-lib PROPERTIES CXX_EXTENSIONS OFF)

target_include_directories(
  hermes-3-lib
  PUBLIC $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
         $<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}/include>
         $<INSTALL_INTERFACE:include>)

# Have hermes-3-lib look for dynamic libs in ./ before searching elsewhere
set_target_properties(hermes-3-lib PROPERTIES BUILD_RPATH "$ORIGIN")

enable_sanitizers(hermes-3-lib)

# The main executable target
add_executable(hermes-3 hermes-3.cxx
                        ${CMAKE_CURRENT_BINARY_DIR}/include/revision.hxx)

target_link_libraries(hermes-3 PRIVATE bout++::bout++ hermes-3-lib)

target_include_directories(
  hermes-3
  PUBLIC $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
         $<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}/include>
         $<INSTALL_INTERFACE:include>)

# Have hermes-3 look for dynamic libs in ./ before searching elsewhere
set_target_properties(hermes-3 PROPERTIES BUILD_RPATH "$ORIGIN")

option(HERMES_ENABLE_WARNINGS "Enable compiler warnings"
       ${PROJECT_IS_TOP_LEVEL})
option(HERMES_ERROR_ON_WARNINGS "Enable compiler warnings" OFF)
include(CompilerWarnings)
add_library(hermes_warnings INTERFACE)
hermes_set_project_warnings(hermes_warnings ${HERMES_ERROR_ON_WARNINGS} "" ""
                            "" "")

if(HERMES_ENABLE_WARNINGS)
  target_link_libraries(hermes-3-lib PRIVATE hermes_warnings)
  target_link_libraries(hermes-3 PRIVATE hermes_warnings)
endif()

# Build the file containing just the commit hash This will be rebuilt on every
# commit!
configure_file("${PROJECT_SOURCE_DIR}/include/revision.hxx.in"
               "${PROJECT_BINARY_DIR}/include/revision.hxx")

# Once built, copy the data and test directories
option(HERMES_COPY_EXAMPLES_TO_BUILD "Copy the examples to the build directory"
       ON)

option(HERMES_COPY_JSON_DATABASE_TO_BUILD
       "Copy the json database to the build directory" ON)

if(HERMES_COPY_EXAMPLES_TO_BUILD OR HERMES_COPY_JSON_DATABASE_TO_BUILD)
  add_custom_target(setup-examples ALL)
else()
  add_custom_target(setup-examples)
endif()

# Tests
option(HERMES_COPY_TESTS_TO_BUILD "Copy the tests to the build directory" ON)
option(HERMES_TESTS "Build the tests" ON)
if(HERMES_COPY_TESTS_TO_BUILD OR HERMES_TESTS)
  add_custom_target(setup-test ALL)
else()
  add_custom_target(setup-test)
endif()

# copy the data and test directories
if(EXISTS ${CMAKE_SOURCE_DIR}/examples)
  add_custom_command(
    TARGET setup-examples
    PRE_BUILD
    COMMAND ${CMAKE_COMMAND} -E copy_directory ${CMAKE_SOURCE_DIR}/examples
            $<TARGET_FILE_DIR:${PROJECT_NAME}>/examples)
endif()

if(EXISTS ${CMAKE_SOURCE_DIR}/json_database)
  add_custom_command(
    TARGET setup-examples
    PRE_BUILD
    COMMAND
      ${CMAKE_COMMAND} -E copy_directory ${CMAKE_SOURCE_DIR}/json_database
      $<TARGET_FILE_DIR:${PROJECT_NAME}>/json_database)
endif()

if(EXISTS ${CMAKE_SOURCE_DIR}/tests)
  add_custom_command(
    TARGET setup-test
    PRE_BUILD
    COMMAND ${CMAKE_COMMAND} -E copy_directory ${CMAKE_SOURCE_DIR}/tests
            $<TARGET_FILE_DIR:${PROJECT_NAME}>/tests)
endif()

if(HERMES_TESTS)
  enable_testing()

  if(BOUT_USE_METRIC_3D)
    find_program(PYTHON_EXECUTABLE NAMES python3.12 python3 REQUIRED)

    add_custom_command(
      TARGET setup-test
      PRE_BUILD
      COMMAND ${PYTHON_EXECUTABLE} create_fci_grids.py
      WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}/grids)
    file(CREATE_LINK ${CMAKE_CURRENT_SOURCE_DIR}/grids
         ${CMAKE_CURRENT_BINARY_DIR}/grids SYMBOLIC)
  endif()

  add_executable(hermes_sheath_rollover_test
                 tests/integrated/sheath-rollover/sheath.cxx)
  target_link_libraries(hermes_sheath_rollover_test PRIVATE bout++::bout++
                                                            hermes-3-lib)
  target_include_directories(hermes_sheath_rollover_test PRIVATE include)

  # Integrated tests:
  #
  # * TEST_EXECUTABLE: name of the test executable, default: `runtest`
  #
  # * REQUIRES: list of variables that must be true to enable test (note: use
  #   `CONFLICTS` to negate the variable, rather than `NOT VARIABLE`)
  #
  # * CONFLICTS: list of variables that must be false to enable test
  function(hermes_add_integrated_test TESTNAME)
    set(oneValueArgs DOWNLOAD DOWNLOAD_NAME TEST_EXECUTABLE INTERPRETER)
    set(multiValueArgs REQUIRES CONFLICTS ARGUMENTS FILES)
    cmake_parse_arguments(HERMES_TEST_OPTIONS "${options}" "${oneValueArgs}"
                          "${multiValueArgs}" ${ARGN})

    foreach(REQUIREMENT IN LISTS HERMES_TEST_OPTIONS_REQUIRES)
      if(NOT ${REQUIREMENT})
        message(
          STATUS
            "Not building test ${TESTNAME}, requirement not met: ${REQUIREMENT}"
        )
        return()
      endif()
    endforeach()

    foreach(CONFLICT IN LISTS HERMES_TEST_OPTIONS_CONFLICTS)
      if(${CONFLICT})
        message(
          STATUS "Not building test ${TESTNAME}, conflicts with: ${CONFLICT}")
        return()
      endif()
    endforeach()

    if(NOT HERMES_TEST_OPTIONS_TEST_EXECUTABLE)
      set(HERMES_TEST_OPTIONS_TEST_EXECUTABLE runtest)
    endif()

    if(HERMES_COPY_TESTS_TO_BUILD)
      set(INT_TEST_SRC ${CMAKE_CURRENT_SOURCE_DIR}/tests/integrated/${TESTNAME})
      set(INT_TEST_DEST
          ${CMAKE_CURRENT_BINARY_DIR}/tests/integrated/${TESTNAME})

      # Make copies of the test exec and input file in the build directory and
      # keep them up to date
      configure_file(
        ${INT_TEST_SRC}/${HERMES_TEST_OPTIONS_TEST_EXECUTABLE}
        ${INT_TEST_DEST}/${HERMES_TEST_OPTIONS_TEST_EXECUTABLE} COPYONLY)

      foreach(TEST_FILE IN LISTS HERMES_TEST_OPTIONS_FILES)
        configure_file(${INT_TEST_SRC}/${TEST_FILE}
                       ${INT_TEST_DEST}/${TEST_FILE} COPYONLY)
      endforeach()

      if(EXISTS ${INT_TEST_SRC}/data/BOUT.inp)
        configure_file(${INT_TEST_SRC}/data/BOUT.inp
                       ${INT_TEST_DEST}/data/BOUT.inp COPYONLY)
      elseif(EXISTS ${INT_TEST_DEST}/data/BOUT.inp)
        file(REMOVE ${INT_TEST_DEST}/data/BOUT.inp)
      endif()
    else()
      set(INT_TEST_DEST
          ${CMAKE_CURRENT_SOURCE_DIR}/tests/integrated/${TESTNAME})
    endif()

    add_test(
      NAME ${TESTNAME}
      WORKING_DIRECTORY ${INT_TEST_DEST}
      COMMAND
        ${HERMES_TEST_OPTIONS_INTERPRETER}
        ${INT_TEST_DEST}/${HERMES_TEST_OPTIONS_TEST_EXECUTABLE}
        ${HERMES_TEST_OPTIONS_ARGUMENTS})
    set_tests_properties(${TESTNAME} PROPERTIES LABELS integration)

    if(HERMES_TEST_OPTIONS_DOWNLOAD)
      if(NOT HERMES_TEST_OPTIONS_DOWNLOAD_NAME)
        message(FATAL_ERROR "We need DOWNLOAD_NAME if we should DOWNLOAD!")
      endif()
      file(REAL_PATH ${HERMES_TEST_OPTIONS_DOWNLOAD_NAME} DOWNLOAD_DEST_PATH
           BASE_DIRECTORY ${INT_TEST_DEST})
      add_custom_command(
        OUTPUT ${HERMES_TEST_OPTIONS_DOWNLOAD_NAME}
        COMMAND wget -nv ${HERMES_TEST_OPTIONS_DOWNLOAD} -O
                ${HERMES_TEST_OPTIONS_DOWNLOAD_NAME}
        WORKING_DIRECTORY ${INT_TEST_DEST}
        COMMENT "Downloading test data to ${DOWNLOAD_DEST_PATH}")
      # Custom target to run download command; use sanitised absolute path for
      # the target name
      string(REPLACE "/" "_" DOWNLOAD_TARGET_NAME ${DOWNLOAD_DEST_PATH})
      add_custom_target(
        ${DOWNLOAD_TARGET_NAME} ALL
        DEPENDS ${HERMES_TEST_OPTIONS_DOWNLOAD_NAME}
        DEPENDS setup-test)
    endif()
  endfunction()

  find_program(HERMES_SHEATH_PYTHON NAMES python3 REQUIRED)
  add_test(
    NAME sheath-rollover
    COMMAND
      ${HERMES_SHEATH_PYTHON}
      ${CMAKE_CURRENT_SOURCE_DIR}/tests/integrated/sheath-rollover/runtest
      --exe $<TARGET_FILE:hermes_sheath_rollover_test>)
  set_tests_properties(sheath-rollover PROPERTIES PROCESSORS 4 TIMEOUT 180)

  hermes_add_integrated_test(1D-density)
  hermes_add_integrated_test(1D-fluid)
  hermes_add_integrated_test(1D-recycling CONFLICTS BOUT_USE_METRIC_3D)
  hermes_add_integrated_test(1D-recycling-dthe CONFLICTS BOUT_USE_METRIC_3D)
  hermes_add_integrated_test(1D-sheath-insulating CONFLICTS BOUT_USE_METRIC_3D
                             TEST_EXECUTABLE test_sheath_insulating.py)
  hermes_add_integrated_test(1D-sheath-simple CONFLICTS BOUT_USE_METRIC_3D
                             TEST_EXECUTABLE test_sheath_simple.py)
  hermes_add_integrated_test(1D-sheath CONFLICTS BOUT_USE_METRIC_3D
                             TEST_EXECUTABLE test_sheath.py)
  hermes_add_integrated_test(diffusion)
  hermes_add_integrated_test(evolve_density)
  hermes_add_integrated_test(neutral_mixed)
  hermes_add_integrated_test(vorticity CONFLICTS BOUT_USE_METRIC_3D)
  hermes_add_integrated_test(sod-shock)
  hermes_add_integrated_test(sod-shock-energy)
  hermes_add_integrated_test(drift-wave CONFLICTS BOUT_USE_METRIC_3D)
  hermes_add_integrated_test(alfven-wave CONFLICTS BOUT_USE_METRIC_3D)
  hermes_add_integrated_test(collfreq-braginskii-afn CONFLICTS
                             BOUT_USE_METRIC_3D)
  hermes_add_integrated_test(collfreq-multispecies CONFLICTS BOUT_USE_METRIC_3D)
  hermes_add_integrated_test(2D-production CONFLICTS BOUT_USE_METRIC_3D)
  find_package(Python3 COMPONENTS Interpreter)
  set(HERMES_ENERGY_PYTHON
      "${Python3_EXECUTABLE}"
      CACHE FILEPATH "Python interpreter for xhermes integrated tests")
  option(HERMES_ION_ENERGY_MMS "Register the long 3D ion-energy slab MMS" OFF)
  if(HERMES_ENERGY_PYTHON)
    execute_process(
      COMMAND "${HERMES_ENERGY_PYTHON}" -c "import xhermes.balance, boutdata"
      RESULT_VARIABLE ENERGY_IMPORT_STATUS
      ERROR_QUIET)
    if(ENERGY_IMPORT_STATUS EQUAL 0 AND NOT BOUT_USE_METRIC_3D)
      hermes_add_integrated_test(
        ion-energy-closed
        INTERPRETER
        ${HERMES_ENERGY_PYTHON}
        FILES
        ../ion_energy_test.py
        ARGUMENTS
        --exe
        $<TARGET_FILE:${PROJECT_NAME}>)
      set_tests_properties(
        ion-energy-closed PROPERTIES PROCESSORS 2 TIMEOUT 60 LABELS
                                     "integration;energy;ci")
      hermes_add_integrated_test(
        polarisation-density-limit
        INTERPRETER
        ${HERMES_ENERGY_PYTHON}
        FILES
        ../ion_energy_test.py
        ../ion-energy-closed/data/BOUT.inp
        ARGUMENTS
        --exe
        $<TARGET_FILE:${PROJECT_NAME}>)
      set_tests_properties(
        polarisation-density-limit PROPERTIES PROCESSORS 4 TIMEOUT 300 LABELS
                                              "integration;energy;ci")
      hermes_add_integrated_test(
        fv-ion-energy
        INTERPRETER
        ${HERMES_ENERGY_PYTHON}
        FILES
        ../ion_energy_test.py
        ARGUMENTS
        --exe
        $<TARGET_FILE:${PROJECT_NAME}>)
      set_tests_properties(
        fv-ion-energy PROPERTIES PROCESSORS 8 TIMEOUT 900 LABELS
                                 "integration;energy;ci")
      hermes_add_integrated_test(
        radial-wall-boundary
        INTERPRETER
        ${HERMES_ENERGY_PYTHON}
        FILES
        ../ion_energy_test.py
        ../fv-ion-energy/data/BOUT.inp
        ARGUMENTS
        --exe
        $<TARGET_FILE:${PROJECT_NAME}>)
      set_tests_properties(
        radial-wall-boundary PROPERTIES PROCESSORS 16 TIMEOUT 1800 LABELS
                                        "integration;energy;ci")
      if(HERMES_ION_ENERGY_MMS)
        hermes_add_integrated_test(
          ion-energy-mms
          INTERPRETER
          ${HERMES_ENERGY_PYTHON}
          FILES
          ../ion_energy_test.py
          base.inp
          mms.py
          manufactured.py
          analyse.py
          ARGUMENTS
          --exe
          $<TARGET_FILE:${PROJECT_NAME}>
          --levels
          2
          --verify)
        set_tests_properties(
          ion-energy-mms PROPERTIES PROCESSORS 2 TIMEOUT 36000 LABELS
                                    "integration;energy;mms;validation")
      endif()
    else()
      message(
        STATUS
          "Ion-energy integrated tests require xhermes and standard metrics")
    endif()
  endif()
  hermes_add_integrated_test(2D-recycling CONFLICTS BOUT_USE_METRIC_3D)
  hermes_add_integrated_test(examples CONFLICTS BOUT_USE_METRIC_3D)
  hermes_add_integrated_test(component-order CONFLICTS BOUT_USE_METRIC_3D)

  hermes_add_integrated_test(
    diamagnetic-drift ARGUMENTS --exe $<TARGET_FILE:${PROJECT_NAME}> --grid
    ${CMAKE_CURRENT_SOURCE_DIR}/examples/tokamak-3D/tokamak.nc)
  set_tests_properties(diamagnetic-drift PROPERTIES PROCESSORS 6 TIMEOUT 120)

  hermes_add_integrated_test(1D-selflimiting-source)
  hermes_add_integrated_test(1D-density-fci REQUIRES BOUT_USE_METRIC_3D)
  hermes_add_integrated_test(1D-momentum-fci REQUIRES BOUT_USE_METRIC_3D)
  hermes_add_integrated_test(1D-pressure-fci REQUIRES BOUT_USE_METRIC_3D)
  hermes_add_integrated_test(1D-ionviscosity-fci REQUIRES BOUT_USE_METRIC_3D)
  hermes_add_integrated_test(1D-electronviscosity-fci REQUIRES
                             BOUT_USE_METRIC_3D)
  hermes_add_integrated_test(2D-density-anomalous-fci REQUIRES
                             BOUT_USE_METRIC_3D)
  hermes_add_integrated_test(2D-fluid-anomalous-fci REQUIRES BOUT_USE_METRIC_3D)
  hermes_add_integrated_test(1D-conduction-fci REQUIRES BOUT_USE_METRIC_3D)
  hermes_add_integrated_test(1D-golden-answer-fci REQUIRES BOUT_USE_METRIC_3D)

  option(HERMES_UNIT_TESTS "Build the unit tests" ON)
  option(HERMES_DIVOPS_MMS_TESTS "Build the differential operator MMS tests" ON)

  add_executable(hermes_fv_xz_solver_test
                 tests/integrated/fv-xz-solver/solver.cxx)
  target_link_libraries(hermes_fv_xz_solver_test PRIVATE bout++::bout++
                                                         hermes-3-lib)
  add_executable(hermes_wall_recovery_test
                 tests/integrated/wall-recovery/recovery.cxx)
  target_link_libraries(hermes_wall_recovery_test PRIVATE bout++::bout++
                                                          hermes-3-lib)
  if(Python3_EXECUTABLE)
    hermes_add_integrated_test(
      wall-recovery INTERPRETER ${Python3_EXECUTABLE} ARGUMENTS --exe
      $<TARGET_FILE:hermes_wall_recovery_test>)
    set_tests_properties(
      wall-recovery PROPERTIES PROCESSORS 16 TIMEOUT 600 LABELS
                               "integration;energy;ci")
    set(FV_METRIC_ARGUMENTS)
    if(BOUT_USE_METRIC_3D)
      list(APPEND FV_METRIC_ARGUMENTS --metric3d)
    endif()
    hermes_add_integrated_test(
      fv-xz-solver
      INTERPRETER
      ${Python3_EXECUTABLE}
      ARGUMENTS
      --exe
      $<TARGET_FILE:hermes_fv_xz_solver_test>
      ${FV_METRIC_ARGUMENTS})
    set_tests_properties(fv-xz-solver PROPERTIES PROCESSORS 4 TIMEOUT 300
                                                 LABELS "integration;energy;ci")
  endif()

  if(HERMES_UNIT_TESTS OR HERMES_DIVOPS_MMS_TESTS)
    if(NOT BOUT_TESTS)
      # Not running BOUT++ tests Since BOUT++ includes googletest, adding it
      # again causes errors
      add_subdirectory(external/googletest)
    endif()
  endif()

  # Unit tests
  if(HERMES_UNIT_TESTS)
    file(GLOB_RECURSE TEST_SOURCES tests/unit/test_*.cxx)

    add_executable(hermes_unit_tests tests/unit/main.cxx ${TEST_SOURCES})

    target_link_libraries(hermes_unit_tests PRIVATE hermes_warnings)

    add_test(NAME hermes_unit_tests COMMAND hermes_unit_tests)
    set_tests_properties(hermes_unit_tests PROPERTIES LABELS unit)
    target_link_libraries(
      hermes_unit_tests
      PRIVATE gtest bout++::bout++
              # Make sure ALL components are linked into the binary.
              "$<LINK_LIBRARY:WHOLE_ARCHIVE,hermes-3-lib>")
    # Have hermes_unit_tests look for dynamic libs in ./ before searching
    # elsewhere
    set_target_properties(hermes_unit_tests PROPERTIES BUILD_RPATH "$ORIGIN")
  endif()

  # Method of manufactured solutions (MMS) tests of operators
  if(HERMES_DIVOPS_MMS_TESTS)
    if(BOUT_USE_METRIC_3D)
      message(STATUS "CONFLICT mms-operator-tests and BOUT_USE_METRIC_3D")
    else()
      # TEST_SOURCES=
      add_executable(hermes_mms_operator_tests tests/mms_operator/main.cxx)
      # ${TEST_SOURCES})
      target_link_libraries(hermes_mms_operator_tests
                            PRIVATE gtest bout++::bout++ hermes-3-lib)
      add_test(
        NAME differential_operators_mms_orthogonal
        WORKING_DIRECTORY tests/mms_operator/
        COMMAND python3 orthogonal_test.py)
      set_tests_properties(differential_operators_mms_orthogonal
                           PROPERTIES LABELS integration)
      add_test(
        NAME differential_operators_mms_nonorthogonal
        WORKING_DIRECTORY tests/mms_operator/
        COMMAND python3 nonorthogonal_test.py)
      set_tests_properties(differential_operators_mms_nonorthogonal
                           PROPERTIES LABELS integration)
      add_test(
        NAME rhs_mms_neutral_mixed
        WORKING_DIRECTORY tests/mms_operator/
        COMMAND python3 neutral_mixed_ddt_test.py)
      set_tests_properties(rhs_mms_neutral_mixed PROPERTIES LABELS integration)
    endif()
  endif()
endif()

# Compile-time options

set(SLOPE_LIMITERS MC VanAlbada WENO3 MinMod Upwind Superbee)
set(HERMES_SLOPE_LIMITER
    MC
    CACHE STRING "Set advection slope limiter")
set_property(CACHE HERMES_SLOPE_LIMITER PROPERTY STRINGS ${SLOPE_LIMITERS})
message(STATUS "Slope limiter: ${HERMES_SLOPE_LIMITER}")

# Generate the build config header

if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/include/hermes_build_config.hxx")
  # If we do in source builds, this is fine
  if(NOT ${CMAKE_CURRENT_SOURCE_DIR} STREQUAL ${CMAKE_CURRENT_BINARY_DIR})
    message(
      FATAL_ERROR
        "Generated hermes_build_config.hxx header already exists; please remove '${CMAKE_CURRENT_SOURCE_DIR}/include/hermes_build_config.hxx' before continuing"
    )
  endif()
endif()

configure_file(include/hermes_build_config.hxx.in
               include/hermes_build_config.hxx)

configure_file(cmake/hermesconfig.py.in hermesconfig.py)

# Installation
if(BUILD_SHARED_LIBS)
  install(TARGETS hermes-3 hermes-3-lib)
else()
  install(TARGETS hermes-3)
endif()
