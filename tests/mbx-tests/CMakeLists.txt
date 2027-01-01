add_executable(unit_tests_mbx energy.cpp engine.cpp mbx.cpp reporting.cpp component_validation.cpp
  volume_integration.cpp guest_ewald_mbx.cpp dispersion_mesh.cpp autotune_options.cpp)
raspa_target_link_libraries(unit_tests_mbx)
target_link_libraries(unit_tests_mbx PRIVATE raspakit GTest::gtest_main)
target_compile_definitions(unit_tests_mbx PRIVATE
  MBX_SETTINGS_FILE="${CMAKE_SOURCE_DIR}/examples/advanced/8_mbx_co2_in_mfi/mbx.json")
set_source_files_properties(guest_ewald_mbx.cpp dispersion_mesh.cpp PROPERTIES
  INCLUDE_DIRECTORIES "${RASPA_MBX_INCLUDE_DIRS};${FFTW3_INCLUDE_DIR};${OpenMP_CXX_INCLUDE_DIRS}")
target_link_libraries(unit_tests_mbx PRIVATE ${RASPA_MBX_LIBRARIES} OpenMP::OpenMP_CXX)
gtest_add_tests(TARGET unit_tests_mbx)

add_executable(mbx_local_water_clusters local_water_clusters.cpp)
raspa_target_link_libraries(mbx_local_water_clusters)
target_include_directories(mbx_local_water_clusters PRIVATE ${RASPA_MBX_INCLUDE_DIRS} ${FFTW3_INCLUDE_DIR})
target_link_libraries(mbx_local_water_clusters PRIVATE raspakit ${RASPA_MBX_LIBRARIES} ${FFTW3_LIBRARY} OpenMP::OpenMP_CXX)
add_dependencies(unit_tests_mbx mbx_local_water_clusters)
add_test(NAME MBX.LocalWaterClusters COMMAND mbx_local_water_clusters)
set_tests_properties(MBX.LocalWaterClusters PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1")

add_executable(mbx_local_co2_clusters local_co2_clusters.cpp)
raspa_target_link_libraries(mbx_local_co2_clusters)
target_include_directories(mbx_local_co2_clusters PRIVATE ${RASPA_MBX_INCLUDE_DIRS} ${FFTW3_INCLUDE_DIR})
target_link_libraries(mbx_local_co2_clusters PRIVATE raspakit ${RASPA_MBX_LIBRARIES} ${FFTW3_LIBRARY} OpenMP::OpenMP_CXX)
add_dependencies(unit_tests_mbx mbx_local_co2_clusters)
add_test(NAME MBX.LocalCO2Clusters COMMAND mbx_local_co2_clusters)
set_tests_properties(MBX.LocalCO2Clusters PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1")

# The updates of the real-space dispersion, compiled without MBX (the functions of this file are in the prepared MBX
# too). The header that the file includes next to the electrostatics of MBX is put where its path leads; the flags are
# those of MBX, whose tests for infinities and NaN -ffast-math removes.
configure_file(${CMAKE_SOURCE_DIR}/src/raspakit/mbx/model_traits.hpp
  ${CMAKE_CURRENT_BINARY_DIR}/local-dispersion/electrostatics/raspa_model_traits.hpp COPYONLY)
add_executable(mbx_local_dispersion_history local_dispersion_history.cpp)
raspa_target_link_libraries(mbx_local_dispersion_history)
target_include_directories(mbx_local_dispersion_history PRIVATE
  ${CMAKE_CURRENT_BINARY_DIR}/local-dispersion/electrostatics)
if(CMAKE_CXX_COMPILER_FRONTEND_VARIANT STREQUAL "MSVC")
  target_compile_options(mbx_local_dispersion_history PRIVATE /fp:precise)
else()
  target_compile_options(mbx_local_dispersion_history PRIVATE -fno-fast-math)
endif()
target_link_libraries(mbx_local_dispersion_history PRIVATE GTest::gtest_main)
add_dependencies(unit_tests_mbx mbx_local_dispersion_history)
gtest_add_tests(TARGET mbx_local_dispersion_history)

add_executable(mbx_accepted_dimers accepted_dimers.cpp)
raspa_target_link_libraries(mbx_accepted_dimers)
target_include_directories(mbx_accepted_dimers PRIVATE ${RASPA_MBX_INCLUDE_DIRS} ${FFTW3_INCLUDE_DIR})
target_link_libraries(mbx_accepted_dimers PRIVATE raspakit ${RASPA_MBX_LIBRARIES} ${FFTW3_LIBRARY} OpenMP::OpenMP_CXX)
add_dependencies(unit_tests_mbx mbx_accepted_dimers)
add_test(NAME MBX.AcceptedDimers COMMAND mbx_accepted_dimers)
set_tests_properties(MBX.AcceptedDimers PROPERTIES
  ENVIRONMENT "OMP_NUM_THREADS=1;MBX_VERIFY_GPU_DIMER_LIST=1;MBX_VERIFY_GPU_DIMER_UPDATES=1")

if(BUILD_MBX_GPU_PME AND MBX_GPU_PME_LIBRARY AND UNIX AND NOT APPLE)
  include(CheckLibraryExists)
  check_library_exists("${MBX_GPU_PME_LIBRARY}" raspa_gpu_co2_trial_geometry_inline "" RASPA_TEST_MBX_INLINE_ROTATIONS)
  if(RASPA_TEST_MBX_INLINE_ROTATIONS)
    add_executable(mbx_inline_co2_geometry inline_co2_geometry.cpp)
    # The test compares the bits of the device with a sum of the host: -ffast-math may not change its order.
    target_compile_options(mbx_inline_co2_geometry PRIVATE -fno-associative-math)
    target_link_libraries(mbx_inline_co2_geometry PRIVATE "${MBX_GPU_PME_LIBRARY}")
    add_dependencies(unit_tests_mbx mbx_inline_co2_geometry)
    add_test(NAME MBX.InlineCO2Geometry COMMAND mbx_inline_co2_geometry)
    set_tests_properties(MBX.InlineCO2Geometry PROPERTIES SKIP_RETURN_CODE 77)
  endif()
  check_library_exists("${MBX_GPU_PME_LIBRARY}" raspa_gpu_water_trimer_state "" RASPA_TEST_MBX_WATER_TRIMER)
  if(RASPA_TEST_MBX_WATER_TRIMER)
    target_compile_definitions(mbx_local_water_clusters PRIVATE RASPA_TEST_WATER_TRIMER_CUDA=1)
    target_link_libraries(mbx_local_water_clusters PRIVATE "${MBX_GPU_PME_LIBRARY}")
    add_test(NAME MBX.WaterTrimerGPU COMMAND mbx_local_water_clusters --gpu-water-trimers)
    set_tests_properties(MBX.WaterTrimerGPU PROPERTIES SKIP_RETURN_CODE 77 ENVIRONMENT "OMP_NUM_THREADS=1")
  endif()
  check_library_exists("${MBX_GPU_PME_LIBRARY}" raspa_pair_pip_evaluate_v2 "" RASPA_TEST_MBX_DIMER_LIST)
  if(RASPA_TEST_MBX_DIMER_LIST)
    target_compile_definitions(mbx_accepted_dimers PRIVATE RASPA_TEST_DIMER_CUDA=1)
    target_link_libraries(mbx_accepted_dimers PRIVATE "${MBX_GPU_PME_LIBRARY}")
    add_test(NAME MBX.AcceptedDimersGPU COMMAND mbx_accepted_dimers gpu)
    set_tests_properties(MBX.AcceptedDimersGPU PROPERTIES SKIP_RETURN_CODE 77
      ENVIRONMENT "OMP_NUM_THREADS=1;MBX_VERIFY_GPU_DIMER_LIST=1;MBX_VERIFY_GPU_DIMER_UPDATES=1")
  endif()
endif()

if(BUILD_MBX_GPU_PME)
  add_executable(mbx_cbmc_trial_pairs cbmc_trial_pairs.cpp)
  raspa_target_link_libraries(mbx_cbmc_trial_pairs)
  target_link_libraries(mbx_cbmc_trial_pairs PRIVATE raspakit)
  add_dependencies(unit_tests_mbx mbx_cbmc_trial_pairs)
  add_test(NAME MBX.CBMCTrialPairs COMMAND mbx_cbmc_trial_pairs)
  set_tests_properties(MBX.CBMCTrialPairs PROPERTIES SKIP_RETURN_CODE 77)
endif()

add_executable(mbx_co2_esp_numerics co2_esp_numerics.cpp)
add_dependencies(unit_tests_mbx mbx_co2_esp_numerics)
add_test(NAME MBX.CO2ESPNumerics COMMAND mbx_co2_esp_numerics)

add_executable(guest_ewald_standalone guest_ewald_standalone.cpp)
raspa_target_link_libraries(guest_ewald_standalone)
add_dependencies(unit_tests_mbx guest_ewald_standalone)
add_test(NAME MBX.GuestEwaldStandalone COMMAND guest_ewald_standalone)

if(RASPA_MBX_DEVICE_ELECTROSTATICS)
  # The electrostatics of MBX on the device contexts (OpenCL, Metal, CUDA): each available device against the CPU.
  add_executable(unit_tests_mbx_device device_electrostatics.cpp)
  raspa_target_link_libraries(unit_tests_mbx_device)
  target_link_libraries(unit_tests_mbx_device PRIVATE raspakit GTest::gtest_main)
  gtest_add_tests(TARGET unit_tests_mbx_device)
endif()

if(BUILD_APP)
  add_test(NAME MBX.RestartRequiresMatchingModel
    COMMAND ${CMAKE_COMMAND} -DRASPA=$<TARGET_FILE:raspa3>
            -DFIXTURE=${CMAKE_SOURCE_DIR}/examples/advanced/8_mbx_co2_in_mfi
            -DWORK=${CMAKE_CURRENT_BINARY_DIR}/restart-model -P ${CMAKE_CURRENT_SOURCE_DIR}/restart.cmake)
endif()

find_package(Python3 QUIET COMPONENTS Interpreter)
if(Python3_Interpreter_FOUND)
  add_test(NAME MBX.ExampleInputs COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_SOURCE_DIR}/verify_mbx_examples.py")
  if(RASPA_MBX_SOURCE_DIR)
    # MBX is prepared here: an installation of this tree (MBX_ROOT) has every header that RASPA includes.
    add_test(NAME MBX.InstalledHeadersAreComplete COMMAND "${Python3_EXECUTABLE}" -B
      ${CMAKE_CURRENT_SOURCE_DIR}/verify_mbx_headers.py ${RASPA_MBX_SOURCE_DIR}
      bblock/system.h tools/constants.h potential/electrostatics/gammq.h potential/electrostatics/helpme.h
      potential/electrostatics/guest_pme_cuda.h potential/electrostatics/mbx_full_solver.hpp
      potential/electrostatics/framework_field_cuda.h potential/dispersion/dispersion.h)
  endif()
  add_test(NAME MBX.GrandBlockDetailedBalance
    COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_SOURCE_DIR}/grand_block_balance.py")
  if(BUILD_APP)
    add_test(NAME MBX.CBMCInverseProposalSupport
      COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_SOURCE_DIR}/verify_cbmc_retrace_support.py" $<TARGET_FILE:raspa3>)
    add_test(NAME MBX.InductionFraction
      COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_SOURCE_DIR}/verify_mbx_induction_fraction.py" $<TARGET_FILE:raspa3>)
    add_test(NAME MBX.EquilibrationBlocks
      COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_SOURCE_DIR}/verify_equilibration_blocks.py" $<TARGET_FILE:raspa3>)
    add_test(NAME MBX.BulkAndMixture
      COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_SOURCE_DIR}/verify_bulk_mixture.py" $<TARGET_FILE:raspa3>)
    add_test(NAME MBX.FlexibleWater
      COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_SOURCE_DIR}/verify_flexible_water.py" $<TARGET_FILE:raspa3>)
    add_test(NAME MBX.FlexibleWaterTrimerMinimization
      COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_SOURCE_DIR}/verify_minimization.py" $<TARGET_FILE:raspa3>)
    add_test(NAME MBX.VariableCellMinimization
      COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_SOURCE_DIR}/verify_variable_cell.py" --binary $<TARGET_FILE:raspa3>)
    add_test(NAME MBX.DefaultReuseAndPMESettings
      COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_SOURCE_DIR}/verify_default_reuse_and_pme_settings.py" $<TARGET_FILE:raspa3>)
    if(RASPA_MBX_DEVICE_ELECTROSTATICS)
      # (the comparisons of unit_tests_mbx_device; the scripts below are those of the CUDA companion library)
    elseif(BUILD_MBX_GPU_PME)
      add_test(NAME MBX.GPUPME COMMAND "${Python3_EXECUTABLE}" -B
        "${CMAKE_CURRENT_SOURCE_DIR}/verify_gpu_pme.py" $<TARGET_FILE:raspa3>)
      set_tests_properties(MBX.GPUPME PROPERTIES ENVIRONMENT "MBX_GPU_ELECTROSTATICS=0")
      file(STRINGS "${MBX_INCLUDE_DIR}/potential/electrostatics/guest_pme_cuda.h" full_gpu_api
        REGEX "^#define MBX_HAS_RASPA_MC_ELECTROSTATICS 1$")
      if(full_gpu_api)
        find_package(OpenMP REQUIRED COMPONENTS CXX)
        add_executable(mbx_full_api full_electrostatics_api.cpp)
        target_include_directories(mbx_full_api PRIVATE "${MBX_INCLUDE_DIR}" "${MBX_CONFIG_INCLUDE_DIR}")
        target_link_libraries(mbx_full_api PRIVATE "${MBX_LIBRARY}" "${MBX_GPU_PME_LIBRARY}" "${FFTW3_LIBRARY}" OpenMP::OpenMP_CXX)
        file(STRINGS "${MBX_INCLUDE_DIR}/potential/electrostatics/guest_pme_cuda.h" framework_gpu_api
          REGEX "^#define MBX_HAS_RASPA_GPU_FRAMEWORK_FIELD 1$")
        if(framework_gpu_api)
          add_test(NAME MBX.GPUFrameworkField COMMAND "${Python3_EXECUTABLE}" -B
            "${CMAKE_CURRENT_SOURCE_DIR}/verify_gpu_framework_field.py" $<TARGET_FILE:raspa3>)
        endif()
        include(CheckLibraryExists)
        check_library_exists("${MBX_GPU_PME_LIBRARY}" raspa_gpu_water_trimer_workspace_eval "" RASPA_TEST_MBX_PERIODIC_TRIMERS)
        if(RASPA_TEST_MBX_PERIODIC_TRIMERS)
          add_test(NAME MBX.VariableCellMinimizationGPU COMMAND "${Python3_EXECUTABLE}" -B
            "${CMAKE_CURRENT_SOURCE_DIR}/verify_variable_cell.py" --binary $<TARGET_FILE:raspa3> --gpu)
        endif()
        check_library_exists("${MBX_GPU_PME_LIBRARY}" raspa_gpu_water_trimer_energy_gradient "" RASPA_TEST_MBX_WATER_TRIMER_GRADIENT)
        if(RASPA_TEST_MBX_WATER_TRIMER_GRADIENT)
          add_test(NAME MBX.MinimizationGPUWaterTrimer COMMAND "${Python3_EXECUTABLE}" -B
            "${CMAKE_CURRENT_SOURCE_DIR}/verify_minimization.py" $<TARGET_FILE:raspa3> --gpu-trimer)
        endif()
        check_library_exists("${MBX_GPU_PME_LIBRARY}" mbx_gpu_pme_set_molecular_pcg "" RASPA_TEST_MBX_MOLECULAR_PCG)
        check_library_exists("${MBX_GPU_PME_LIBRARY}" mbx_gpu_set_co2_esp "" RASPA_TEST_MBX_CO2_ESP)
        check_library_exists("${MBX_GPU_PME_LIBRARY}" mbx_gpu_full_scf_counters "" RASPA_TEST_MBX_FULL_SCF_COUNTERS)
        check_library_exists("${MBX_GPU_PME_LIBRARY}" mbx_gpu_water_set_native_cg "" RASPA_TEST_MBX_WATER_NATIVE_CG)
        if(RASPA_TEST_MBX_FULL_SCF_COUNTERS AND RASPA_TEST_MBX_WATER_NATIVE_CG)
          add_test(NAME MBX.FlexibleWaterGPU COMMAND "${Python3_EXECUTABLE}" -B
            "${CMAKE_CURRENT_SOURCE_DIR}/verify_flexible_water.py" $<TARGET_FILE:raspa3> --gpu --library "${MBX_LIBRARY}")
          if(RASPA_TEST_MBX_MOLECULAR_PCG)
            add_test(NAME MBX.FlexibleWaterMolecularPCG COMMAND "${Python3_EXECUTABLE}" -B
              "${CMAKE_CURRENT_SOURCE_DIR}/verify_flexible_water.py" $<TARGET_FILE:raspa3>
              --gpu --molecular-pcg --library "${MBX_LIBRARY}")
          endif()
          check_library_exists("${MBX_GPU_PME_LIBRARY}" raspa_gpu_local_dispersion_base "" RASPA_TEST_MBX_FULL_WATER_DISPERSION)
          if(RASPA_TEST_MBX_FULL_WATER_DISPERSION)
            add_test(NAME MBX.FlexibleWaterGPUPressure COMMAND "${Python3_EXECUTABLE}" -B
              "${CMAKE_CURRENT_SOURCE_DIR}/verify_flexible_water_pressure.py" $<TARGET_FILE:raspa3>)
            add_test(NAME MBX.FlexibleWaterPressureStencil COMMAND "${Python3_EXECUTABLE}" -B
              "${CMAKE_CURRENT_SOURCE_DIR}/verify_pressure_stencil.py" $<TARGET_FILE:raspa3>)
            add_test(NAME MBX.FlexibleWaterExcludedTermsPressure COMMAND "${Python3_EXECUTABLE}" -B
              "${CMAKE_CURRENT_SOURCE_DIR}/verify_pressure_water_exclusions.py" $<TARGET_FILE:raspa3>)
          endif()
        endif()
        if(framework_gpu_api AND RASPA_TEST_MBX_CO2_ESP AND RASPA_TEST_MBX_MOLECULAR_PCG)
          add_test(NAME MBX.CO2ESPCheckpoint COMMAND "${Python3_EXECUTABLE}" -B
            "${CMAKE_CURRENT_SOURCE_DIR}/verify_co2_esp.py" $<TARGET_FILE:raspa3>)
        endif()
        if(RASPA_TEST_MBX_WATER_TRIMER AND RASPA_TEST_MBX_MOLECULAR_PCG)
          add_test(NAME MBX.Tier1CheckpointOptions COMMAND "${Python3_EXECUTABLE}" -B
            "${CMAKE_CURRENT_SOURCE_DIR}/verify_tier1_restart.py" $<TARGET_FILE:raspa3>)
          add_test(NAME MBX.Tier15CheckpointOptions COMMAND "${Python3_EXECUTABLE}" -B
            "${CMAKE_CURRENT_SOURCE_DIR}/verify_tier15_restart.py" $<TARGET_FILE:raspa3>)
        endif()
        if(RASPA_TEST_MBX_MOLECULAR_PCG)
          add_test(NAME MBX.MolecularPCGCheckpoint COMMAND "${Python3_EXECUTABLE}" -B
            "${CMAKE_CURRENT_SOURCE_DIR}/verify_molecular_pcg_restart.py" $<TARGET_FILE:raspa3>)
        endif()
        if(RASPA_TEST_MBX_MOLECULAR_PCG AND RASPA_MBX_HAS_INDUCTION_STREAM_OVERLAP_SETTER
           AND RASPA_MBX_HAS_INDUCTION_STREAM_OVERLAP_COUNTER AND RASPA_MBX_HAS_INDUCTION_GEOMETRY_GUESS_SETTER
           AND RASPA_MBX_HAS_INDUCTION_GEOMETRY_GUESS_COUNTER)
          add_test(NAME MBX.InductionSolverOptions COMMAND "${Python3_EXECUTABLE}" -B
            "${CMAKE_CURRENT_SOURCE_DIR}/verify_induction_solver_options.py" $<TARGET_FILE:raspa3>)
        endif()
        check_library_exists("${MBX_GPU_PME_LIBRARY}" mbx_full_water_framework "" RASPA_TEST_MBX_WATER_FRAMEWORK)
        if(RASPA_TEST_MBX_WATER_FRAMEWORK AND RASPA_TEST_MBX_WATER_TRIMER AND RASPA_TEST_MBX_DIMER_LIST)
          add_executable(mbx_framework_water_sites framework_water_sites.cpp)
          target_include_directories(mbx_framework_water_sites PRIVATE "${MBX_INCLUDE_DIR}" "${MBX_CONFIG_INCLUDE_DIR}")
          target_link_libraries(mbx_framework_water_sites PRIVATE "${MBX_LIBRARY}" "${MBX_GPU_PME_LIBRARY}" "${FFTW3_LIBRARY}" OpenMP::OpenMP_CXX)
          add_dependencies(unit_tests_mbx mbx_framework_water_sites)
          add_test(NAME MBX.WaterFrameworkSites COMMAND mbx_framework_water_sites)
          set_tests_properties(MBX.WaterFrameworkSites PROPERTIES
            ENVIRONMENT "MBX_GPU_ELECTROSTATICS=1;RASPA_MBX_CACHE_STATS=1;OMP_NUM_THREADS=1"
            PASS_REGULAR_EXPRESSION "fallback=0 framework_water_exact=3")
          add_test(NAME MBX.WaterFrameworkTMMC COMMAND "${Python3_EXECUTABLE}" -B
            "${CMAKE_CURRENT_SOURCE_DIR}/verify_tmmc_water_framework.py" $<TARGET_FILE:raspa3>)
        endif()
        add_test(NAME MBX.FullGPUKeepsNativeOutputs COMMAND mbx_full_api)
        set_tests_properties(MBX.FullGPUKeepsNativeOutputs PROPERTIES
          ENVIRONMENT "MBX_GPU_ELECTROSTATICS=1;OMP_NUM_THREADS=1")
        add_test(NAME MBX.FullGPUElectrostatics COMMAND "${Python3_EXECUTABLE}" -B
          "${CMAKE_CURRENT_SOURCE_DIR}/verify_full_electrostatics.py" $<TARGET_FILE:raspa3>)
      endif()
    else()
      add_test(NAME MBX.GPUPMEUnavailable COMMAND "${Python3_EXECUTABLE}" -B
        "${CMAKE_CURRENT_SOURCE_DIR}/verify_gpu_pme.py" $<TARGET_FILE:raspa3> --cpu-build)
    endif()
    add_test(NAME MBX.ClassicalBlock
      COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_SOURCE_DIR}/verify_classical_block.py" $<TARGET_FILE:raspa3>)
    add_test(NAME MBX.GuestEwaldBlock
      COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_SOURCE_DIR}/verify_guest_ewald_block.py" $<TARGET_FILE:raspa3>)
    add_test(NAME MBX.GuestEwaldBulk
      COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_SOURCE_DIR}/verify_guest_ewald_bulk.py" $<TARGET_FILE:raspa3>)
    add_test(NAME MBX.FrameworkSiteCache
      COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_SOURCE_DIR}/verify_framework_site_cache.py" $<TARGET_FILE:raspa3>)
    add_test(NAME MBX.BlockWasteRecycling
      COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_SOURCE_DIR}/verify_block_waste_recycling.py" $<TARGET_FILE:raspa3>)
  endif()
endif()
