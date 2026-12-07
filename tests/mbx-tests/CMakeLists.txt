add_executable(unit_tests_mbx energy.cpp mbx.cpp reporting.cpp component_validation.cpp volume_integration.cpp)
raspa_target_link_libraries(unit_tests_mbx)
target_link_libraries(unit_tests_mbx PRIVATE raspakit GTest::gtest_main)
target_compile_definitions(unit_tests_mbx PRIVATE
  MBX_SETTINGS_FILE="${CMAKE_SOURCE_DIR}/examples/advanced/8_mbx_co2_in_mfi/mbx.json")
gtest_add_tests(TARGET unit_tests_mbx)

if(BUILD_APP)
  add_test(NAME MBX.RestartRequiresMatchingModel
    COMMAND ${CMAKE_COMMAND} -DRASPA=$<TARGET_FILE:raspa3>
            -DFIXTURE=${CMAKE_SOURCE_DIR}/examples/advanced/8_mbx_co2_in_mfi
            -DWORK=${CMAKE_CURRENT_BINARY_DIR}/restart-model -P ${CMAKE_CURRENT_SOURCE_DIR}/restart.cmake)
endif()

find_package(Python3 QUIET COMPONENTS Interpreter)
if(Python3_Interpreter_FOUND)
  add_test(NAME MBX.GrandBlockDetailedBalance
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/grand_block_balance.py")
  if(BUILD_APP)
    add_test(NAME MBX.CBMCInverseProposalSupport
      COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_SOURCE_DIR}/verify_cbmc_retrace_support.py" $<TARGET_FILE:raspa3>)
    add_test(NAME MBX.InductionFraction
      COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_SOURCE_DIR}/verify_mbx_induction_fraction.py" $<TARGET_FILE:raspa3>)
    add_test(NAME MBX.EquilibrationBlocks
      COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_SOURCE_DIR}/verify_equilibration_blocks.py" $<TARGET_FILE:raspa3>)
    add_test(NAME MBX.BulkAndMixture
      COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_SOURCE_DIR}/verify_bulk_mixture.py" $<TARGET_FILE:raspa3>)
    add_test(NAME MBX.DefaultReuseAndPMESettings
      COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_SOURCE_DIR}/verify_default_reuse_and_pme_settings.py" $<TARGET_FILE:raspa3>)
    if(BUILD_MBX_GPU_PME)
      add_test(NAME MBX.GPUPME COMMAND "${Python3_EXECUTABLE}" -B
        "${CMAKE_CURRENT_SOURCE_DIR}/verify_gpu_pme.py" $<TARGET_FILE:raspa3>)
    else()
      add_test(NAME MBX.GPUPMEUnavailable COMMAND "${Python3_EXECUTABLE}" -B
        "${CMAKE_CURRENT_SOURCE_DIR}/verify_gpu_pme.py" $<TARGET_FILE:raspa3> --cpu-build)
    endif()
    add_test(NAME MBX.FrameworkSiteCache
      COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_SOURCE_DIR}/verify_framework_site_cache.py" $<TARGET_FILE:raspa3>)
    add_test(NAME MBX.BlockWasteRecycling
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/verify_block_waste_recycling.py" $<TARGET_FILE:raspa3>)
  endif()
endif()
