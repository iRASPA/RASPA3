if(BUILD_TESTING_MATHKIT)
add_subdirectory(mathkit-tests)
endif()

if(BUILD_TESTING_FOUNDATIONKIT)
add_subdirectory(foundationkit-tests)
endif()

if(BUILD_TESTING_SYMMETRYKIT)
add_subdirectory(symmetrykit-tests)
endif()

if(BUILD_TESTING_STRUCTUREKIT)
add_subdirectory(structurekit-tests)
endif()

if(BUILD_TESTING_RASPAKIT)
add_subdirectory(raspakit-tests)
endif()

if(BUILD_TESTING_RASPA3)
add_subdirectory(raspa3-tests)
endif()

if(BUILD_MBX AND (BUILD_TESTING_MBX OR BUILD_TESTING_RASPAKIT))
  add_subdirectory(mbx-tests)
endif()

set(RASPA_BOND_DIPOLE_BASELINE "" CACHE FILEPATH "Reference raspa3 executable for paired performance tests")
if(RASPA_BOND_DIPOLE_BASELINE AND TARGET raspa3)
  find_package(Python3 3.10 REQUIRED COMPONENTS Interpreter)
  add_test(NAME bond_dipoles_performance
           COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_SOURCE_DIR}/check_bond_dipoles_performance.py"
                   --exe "$<TARGET_FILE:raspa3>" --baseline-exe "${RASPA_BOND_DIPOLE_BASELINE}")
  set_tests_properties(bond_dipoles_performance PROPERTIES LABELS performance RUN_SERIAL TRUE)
endif()
