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
