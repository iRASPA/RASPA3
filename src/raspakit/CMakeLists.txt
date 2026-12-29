project(raspakit)

# The simulation engine: systems, components and molecules, the force field and the interactions between
# atoms, the Monte Carlo moves and the CBMC growth behind them, the dynamics integrators and thermostats,
# minimisation, the equations of state, and the properties and averages a run reports.
#
# It stands on the three kits below it and is what the executables, the Python module and the tests are built
# against. The structural analysis beside it is not part of it and must not become part of it; what it is, is
# something this library is allowed to call. A component asking for its blocking pockets to be worked out from
# the framework rather than listed by hand is the engine asking the analysis a question, and the answer arrives
# before the first molecule is placed, so it has to be asked from in here. The arrow points this way only:
# structurekit still links nothing above the three kits, and the compiler still refuses it if that changes.

file(GLOB RASPAKIT_CPP_FILES
  ${PROJECT_SOURCE_DIR}/*.cpp
  ${PROJECT_SOURCE_DIR}/drivers/*.cpp
  ${PROJECT_SOURCE_DIR}/drivers/internal/*.cpp
  ${PROJECT_SOURCE_DIR}/preparation/*.cpp
  ${PROJECT_SOURCE_DIR}/cbmc/api/*.cpp
  ${PROJECT_SOURCE_DIR}/cbmc/plan/*.cpp
  ${PROJECT_SOURCE_DIR}/cbmc/engine/*.cpp
  ${PROJECT_SOURCE_DIR}/cbmc/schemes/*.cpp
  ${PROJECT_SOURCE_DIR}/cbmc/energy/*.cpp
  ${PROJECT_SOURCE_DIR}/cbmc/device/*.cpp
  ${PROJECT_SOURCE_DIR}/interactions/*.cpp
  ${PROJECT_SOURCE_DIR}/forcefield/*.cpp
  ${PROJECT_SOURCE_DIR}/minimization/*.cpp
  ${PROJECT_SOURCE_DIR}/mc_moves/*.cpp
  ${PROJECT_SOURCE_DIR}/mc_moves/component/*.cpp
  ${PROJECT_SOURCE_DIR}/mc_moves/system/*.cpp
  ${PROJECT_SOURCE_DIR}/mc_moves/group/*.cpp
  ${PROJECT_SOURCE_DIR}/mc_moves/cross_system/*.cpp
  ${PROJECT_SOURCE_DIR}/potentials/*.cpp
  ${PROJECT_SOURCE_DIR}/potentials/intramolecular/*.cpp
  ${PROJECT_SOURCE_DIR}/potentials/interpolation/*.cpp
  ${PROJECT_SOURCE_DIR}/lammps/*.cpp
  ${PROJECT_SOURCE_DIR}/amber/*.cpp
  ${PROJECT_SOURCE_DIR}/properties/*.cpp
  ${PROJECT_SOURCE_DIR}/properties_time_evolution/*.cpp
  ${PROJECT_SOURCE_DIR}/integrators/*.cpp
  ${PROJECT_SOURCE_DIR}/spatial_decomposition/*.cpp
  ${PROJECT_SOURCE_DIR}/spatial_decomposition/device/*.cpp
  ${PROJECT_SOURCE_DIR}/spatial_decomposition/opencl/*.cpp
  ${PROJECT_SOURCE_DIR}/utilities/*.cpp)

file(GLOB RASPAKIT_IXX_FILES
  ${PROJECT_SOURCE_DIR}/*.ixx
  ${PROJECT_SOURCE_DIR}/drivers/*.ixx
  ${PROJECT_SOURCE_DIR}/drivers/internal/*.ixx
  ${PROJECT_SOURCE_DIR}/preparation/*.ixx
  ${PROJECT_SOURCE_DIR}/cbmc/api/*.ixx
  ${PROJECT_SOURCE_DIR}/cbmc/plan/*.ixx
  ${PROJECT_SOURCE_DIR}/cbmc/engine/*.ixx
  ${PROJECT_SOURCE_DIR}/cbmc/schemes/*.ixx
  ${PROJECT_SOURCE_DIR}/cbmc/energy/*.ixx
  ${PROJECT_SOURCE_DIR}/cbmc/device/*.ixx
  ${PROJECT_SOURCE_DIR}/interactions/*.ixx
  ${PROJECT_SOURCE_DIR}/forcefield/*.ixx
  ${PROJECT_SOURCE_DIR}/minimization/*.ixx
  ${PROJECT_SOURCE_DIR}/mc_moves/*.ixx
  ${PROJECT_SOURCE_DIR}/mc_moves/component/*.ixx
  ${PROJECT_SOURCE_DIR}/mc_moves/system/*.ixx
  ${PROJECT_SOURCE_DIR}/mc_moves/group/*.ixx
  ${PROJECT_SOURCE_DIR}/mc_moves/cross_system/*.ixx
  ${PROJECT_SOURCE_DIR}/potentials/*.ixx
  ${PROJECT_SOURCE_DIR}/potentials/intramolecular/*.ixx
  ${PROJECT_SOURCE_DIR}/potentials/interpolation/*.ixx
  ${PROJECT_SOURCE_DIR}/lammps/*.ixx
  ${PROJECT_SOURCE_DIR}/amber/*.ixx
  ${PROJECT_SOURCE_DIR}/properties/*.ixx
  ${PROJECT_SOURCE_DIR}/properties_time_evolution/*.ixx
  ${PROJECT_SOURCE_DIR}/integrators/*.ixx
  ${PROJECT_SOURCE_DIR}/spatial_decomposition/*.ixx
  ${PROJECT_SOURCE_DIR}/spatial_decomposition/device/*.ixx
  ${PROJECT_SOURCE_DIR}/spatial_decomposition/opencl/*.ixx
  ${PROJECT_SOURCE_DIR}/utilities/*.ixx)

# One library, and no -march anywhere below it: the released packages have to run on any processor of the
# architecture they were built for, so nothing here may assume more than the baseline instruction set.
add_library(${PROJECT_NAME} STATIC ${PCH_HEADER} ${PCH_SOURCE})
set_target_properties(${PROJECT_NAME} PROPERTIES POSITION_INDEPENDENT_CODE TRUE)
target_sources(${PROJECT_NAME} PRIVATE ${RASPAKIT_CPP_FILES})
option(BUILD_PHAST_CUDA "Use CUDA double-precision linear algebra for PHAST induction and dispersion" OFF)
if(BUILD_PHAST_CUDA)
  find_package(CUDAToolkit REQUIRED)
  # Keep the CUDA headers and include paths out of the C++ module compilation.
  add_library(phast_cuda STATIC interactions/cuda/phast_cuda.cpp)
  set_target_properties(phast_cuda PROPERTIES POSITION_INDEPENDENT_CODE TRUE CXX_SCAN_FOR_MODULES OFF)
  target_link_libraries(phast_cuda PRIVATE CUDA::cudart CUDA::cublas CUDA::cusolver)
  target_link_libraries(${PROJECT_NAME} PRIVATE phast_cuda)
  set_property(SOURCE interactions/phast.cpp interactions/phast_mbd.cpp APPEND PROPERTY COMPILE_DEFINITIONS RASPA_PHAST_CUDA)
endif()
option(BUILD_MBX_UFF_CUDA "Build the optional CUDA evaluator for fixed-cell UFF framework Monte Carlo" OFF)
if(BUILD_MBX_UFF_CUDA)
  if(NOT BUILD_MBX)
    message(FATAL_ERROR "BUILD_MBX_UFF_CUDA needs BUILD_MBX")
  endif()
  find_package(CUDAToolkit REQUIRED)
  set(RASPA_UFF_ARCH "native" CACHE STRING "CUDA architecture for UFF framework MC")
  set(uff_obj "${CMAKE_CURRENT_BINARY_DIR}/uff_host_gpu.o")
  add_custom_command(OUTPUT "${uff_obj}"
    COMMAND "${CUDAToolkit_NVCC_EXECUTABLE}" -std=c++17 -O3 --fmad=false -Xcompiler=-fPIC
            -arch=${RASPA_UFF_ARCH} -c "${CMAKE_CURRENT_SOURCE_DIR}/mbx/uff_host_gpu.cu" -o "${uff_obj}"
    DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/mbx/uff_host_gpu.cu" "${CMAKE_CURRENT_SOURCE_DIR}/mbx/uff_md_forces.cuh" VERBATIM)
  set_source_files_properties("${uff_obj}" PROPERTIES EXTERNAL_OBJECT TRUE GENERATED TRUE)
  target_sources(${PROJECT_NAME} PRIVATE "${uff_obj}")
  set_property(SOURCE mbx/system_mbx.cpp APPEND PROPERTY COMPILE_DEFINITIONS RASPA_UFF_CUDA)
  target_link_libraries(${PROJECT_NAME} PRIVATE CUDA::cudart)
endif()
target_sources(${PROJECT_NAME} PUBLIC FILE_SET CXX_MODULES FILES ${RASPAKIT_IXX_FILES})

# The Metal backend of the spatial-decomposition device step (macOS only): the C++ module files of
# spatial_decomposition/metal and the Objective-C++ bridge (bridge.mm), compiled as OBJCXX with the project
# compiler against a plain C interface (no C++ types cross it, so the bridge is independent of the C++ runtime
# the rest of the library is linked against). RASPA_DEVICE_METAL marks the C++ side.
if(APPLE)
  option(RASPA_DEVICE_METAL "Build the Metal backend of the device pair kernel" ON)
endif()
if(APPLE AND RASPA_DEVICE_METAL)
  if(NOT DEFINED CMAKE_OBJCXX_COMPILER)
    set(CMAKE_OBJCXX_COMPILER ${CMAKE_CXX_COMPILER} CACHE FILEPATH "Objective-C++ compiler")
  endif()
  enable_language(OBJCXX)
  file(GLOB RASPAKIT_METAL_CPP_FILES ${PROJECT_SOURCE_DIR}/spatial_decomposition/metal/*.cpp)
  file(GLOB RASPAKIT_METAL_IXX_FILES ${PROJECT_SOURCE_DIR}/spatial_decomposition/metal/*.ixx)
  file(GLOB RASPAKIT_METAL_MM_FILES ${PROJECT_SOURCE_DIR}/spatial_decomposition/metal/*.mm)
  target_sources(${PROJECT_NAME} PRIVATE ${RASPAKIT_METAL_CPP_FILES} ${RASPAKIT_METAL_MM_FILES})
  target_sources(${PROJECT_NAME} PUBLIC FILE_SET CXX_MODULES FILES ${RASPAKIT_METAL_IXX_FILES})
  # no objc_msgSend selector stubs: lld does not synthesize them for the deployment target of the executables.
  # Only Apple's clang emits the stubs and knows the flags; the LLVM clang of conda-forge refuses them as unknown.
  include(CheckCompilerFlag)
  set(RASPAKIT_METAL_MM_OPTIONS -fobjc-arc)
  check_compiler_flag(OBJCXX -fno-objc-msgsend-selector-stubs RASPA_OBJCXX_HAS_NO_MSGSEND_SELECTOR_STUBS)
  if(RASPA_OBJCXX_HAS_NO_MSGSEND_SELECTOR_STUBS)
    list(APPEND RASPAKIT_METAL_MM_OPTIONS -fno-objc-msgsend-selector-stubs)
  endif()
  check_compiler_flag(OBJCXX -fno-objc-msgsend-class-selector-stubs RASPA_OBJCXX_HAS_NO_MSGSEND_CLASS_SELECTOR_STUBS)
  if(RASPA_OBJCXX_HAS_NO_MSGSEND_CLASS_SELECTOR_STUBS)
    list(APPEND RASPAKIT_METAL_MM_OPTIONS -fno-objc-msgsend-class-selector-stubs)
  endif()
  set_source_files_properties(${RASPAKIT_METAL_MM_FILES} PROPERTIES COMPILE_OPTIONS "${RASPAKIT_METAL_MM_OPTIONS}")
  target_compile_definitions(${PROJECT_NAME} PUBLIC RASPA_DEVICE_METAL)
  target_link_libraries(${PROJECT_NAME} PUBLIC "-framework Metal" "-framework Foundation")
endif()

# The CUDA backend of the spatial-decomposition device step (Linux and Windows): the driver API and NVRTC are
# declared in spatial_decomposition/cuda/api.h and loaded at run time (dlopen), so the build needs no CUDA toolkit
# and the executables run without one; the backend reports no device where the libraries are missing.
# RASPA_DEVICE_CUDA marks the C++ side.
if(NOT APPLE)
  option(RASPA_DEVICE_CUDA "Build the CUDA backend of the device pair kernel" ON)
endif()
if(NOT APPLE AND RASPA_DEVICE_CUDA)
  file(GLOB RASPAKIT_CUDA_CPP_FILES ${PROJECT_SOURCE_DIR}/spatial_decomposition/cuda/*.cpp)
  file(GLOB RASPAKIT_CUDA_IXX_FILES ${PROJECT_SOURCE_DIR}/spatial_decomposition/cuda/*.ixx)
  target_sources(${PROJECT_NAME} PRIVATE ${RASPAKIT_CUDA_CPP_FILES})
  target_sources(${PROJECT_NAME} PUBLIC FILE_SET CXX_MODULES FILES ${RASPAKIT_CUDA_IXX_FILES})
  target_compile_definitions(${PROJECT_NAME} PUBLIC RASPA_DEVICE_CUDA)
  target_link_libraries(${PROJECT_NAME} PUBLIC ${CMAKE_DL_LIBS})
endif()

# Embedded PACMAN neural-network model weights (DDEC6, Bader, CM5, REPEAT), converted from binary weight files
# into plain C data translation units at build time so the library requires no external runtime weight files.
set(PACMAN_EMBEDDED_C_FILES "")
foreach(pacman_model IN ITEMS ddec6 bader cm5 repeat)
  set(pacman_bin "${CMAKE_CURRENT_SOURCE_DIR}/utilities/pacman_${pacman_model}.bin")
  set(pacman_c "${CMAKE_CURRENT_BINARY_DIR}/pacman_${pacman_model}_data.c")
  add_custom_command(OUTPUT "${pacman_c}"
          COMMAND ${CMAKE_COMMAND}
                  -DINPUT=${pacman_bin}
                  -DOUTPUT=${pacman_c}
                  -DSYMBOL=raspa_pacman_${pacman_model}_blob
                  -P "${CMAKE_CURRENT_SOURCE_DIR}/utilities/embed_binary.cmake"
          DEPENDS "${pacman_bin}" "${CMAKE_CURRENT_SOURCE_DIR}/utilities/embed_binary.cmake"
          COMMENT "Embedding PACMAN ${pacman_model} model weights"
          VERBATIM)
  list(APPEND PACMAN_EMBEDDED_C_FILES "${pacman_c}")
endforeach()
if(NOT CMAKE_C_COMPILER_FRONTEND_VARIANT STREQUAL "MSVC")
  set_source_files_properties(${PACMAN_EMBEDDED_C_FILES} PROPERTIES COMPILE_OPTIONS "-O0")
endif()
target_sources(${PROJECT_NAME} PRIVATE ${PACMAN_EMBEDDED_C_FILES})

# The commit and compile date behind the 'build_info' module, shown by --help / --version and written at the
# top of every output file. The script runs on every build (a git call) and rewrites the file only when the
# commit or the dirty state changes, so it costs a recompile of this one file and a relink only then.
set(BUILD_INFO_CPP ${CMAKE_CURRENT_BINARY_DIR}/build_info.cpp)
add_custom_target(${PROJECT_NAME}_build_info
        COMMAND ${CMAKE_COMMAND}
                -DSOURCE_DIR=${CMAKE_SOURCE_DIR}
                -DOUTPUT=${BUILD_INFO_CPP}
                -DVERSION=${CMAKE_PROJECT_VERSION}
                -P ${CMAKE_CURRENT_SOURCE_DIR}/build_info.cmake
        BYPRODUCTS ${BUILD_INFO_CPP}
        COMMENT "Recording git commit for ${PROJECT_NAME}"
        VERBATIM)
add_dependencies(${PROJECT_NAME} ${PROJECT_NAME}_build_info)
target_sources(${PROJECT_NAME} PRIVATE ${BUILD_INFO_CPP})
target_include_directories(${PROJECT_NAME} PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
target_compile_options(${PROJECT_NAME} PUBLIC $<$<COMPILE_LANGUAGE:CXX>:${PROJECT_WARNINGS_CXX}>)
target_link_libraries(${PROJECT_NAME} PUBLIC structurekit symmetrykit mathkit foundationkit)

# FFTW carries the mesh part of the particle-mesh Ewald sum of the spatial-decomposition MD engine
# (spatial_decomposition/pppm.cpp). The libraries themselves arrive through structurekit, which links them
# PUBLIC; only the header location has to be repeated here.
find_path(FFTW3_INCLUDE_DIR fftw3.h PATHS /opt/homebrew/include /usr/local/include REQUIRED)
target_include_directories(${PROJECT_NAME} PRIVATE ${FFTW3_INCLUDE_DIR})

# Energy-bias grid tabulation screens out singular / non-finite probe energies with std::isfinite, which Clang/GCC
# otherwise fold to 'true' under -ffast-math (-ffinite-math-only).
if(CMAKE_CXX_COMPILER_ID MATCHES "Clang|GNU" AND NOT MSVC)
  set_property(SOURCE energy_bias_grid.cpp APPEND PROPERTY COMPILE_OPTIONS -fno-finite-math-only)
endif()

# The MBX many-body potentials: the 'mbx_engine' module is the only place that touches MBX. Its implementation
# (mbx/engine.cpp) includes the MBX headers and calls the library the root CMakeLists.txt provides when BUILD_MBX
# is set; mbx/unavailable.cpp refuses an MBX calculation otherwise.
target_sources(${PROJECT_NAME} PUBLIC FILE_SET CXX_MODULES FILES
               ${PROJECT_SOURCE_DIR}/mbx/mbx_autotune.ixx
               ${PROJECT_SOURCE_DIR}/mbx/mbx_block_clock.ixx
               ${PROJECT_SOURCE_DIR}/mbx/mbx_cbmc_options.ixx
               ${PROJECT_SOURCE_DIR}/mbx/mbx_derivatives.ixx
               ${PROJECT_SOURCE_DIR}/mbx/mbx_energy_log.ixx
               ${PROJECT_SOURCE_DIR}/mbx/mbx_engine.ixx
               ${PROJECT_SOURCE_DIR}/mbx/mbx_input.ixx
               ${PROJECT_SOURCE_DIR}/mbx/mbx_minimization.ixx
               ${PROJECT_SOURCE_DIR}/mbx/mbx_monte_carlo.ixx
               ${PROJECT_SOURCE_DIR}/mbx/mbx_production_performance.ixx
               ${PROJECT_SOURCE_DIR}/mbx/mbx_proposal_performance.ixx
               ${PROJECT_SOURCE_DIR}/mbx/mbx_restart.ixx
               ${PROJECT_SOURCE_DIR}/mbx/mbx_scope_diagnostics.ixx
               ${PROJECT_SOURCE_DIR}/mbx/mbx_state.ixx
               ${PROJECT_SOURCE_DIR}/mbx/mbx_trial.ixx)
# The MBX members of System, the MBX part of the input and of the restart: compiled with and without BUILD_MBX.
target_sources(${PROJECT_NAME} PRIVATE mbx/system_mbx.cpp mbx/mbx_autotune.cpp mbx/mbx_block_clock.cpp
               mbx/mbx_derivatives.cpp mbx/mbx_energy_log.cpp mbx/mbx_input.cpp mbx/mbx_minimization.cpp
               mbx/mbx_monte_carlo.cpp mbx/mbx_restart.cpp mbx/mbx_trial.cpp)
if(BUILD_MBX)
  target_compile_definitions(${PROJECT_NAME} PUBLIC BUILD_MBX)
  # Only the independent candidate loop needs OpenMP flags: keep all module interfaces identical.
  add_library(cbmc_trial_workers OBJECT cbmc/energy/trial_workers.cc)
  set_target_properties(cbmc_trial_workers PROPERTIES POSITION_INDEPENDENT_CODE TRUE CXX_SCAN_FOR_MODULES OFF)
  target_link_libraries(cbmc_trial_workers PRIVATE OpenMP::OpenMP_CXX)
  target_sources(${PROJECT_NAME} PRIVATE $<TARGET_OBJECTS:cbmc_trial_workers>)
  target_sources(${PROJECT_NAME} PRIVATE mbx/engine.cpp)
  set_source_files_properties(mbx/engine.cpp PROPERTIES INCLUDE_DIRECTORIES "${RASPA_MBX_INCLUDE_DIRS}")
  # The energy caches that mbx/engine.cpp includes refuse an energy that is not a number with std::isfinite and
  # with comparisons written to be false for one. Under -ffinite-math-only (part of the -ffast-math of the release
  # flags) clang answers both as if no such value existed, also inside '#pragma float_control(precise, on)': an
  # energy that is not a number was kept as a state of those caches. The module interfaces stay as they are.
  if(CMAKE_CXX_COMPILER_ID MATCHES "Clang|GNU" AND NOT MSVC)
    set_property(SOURCE mbx/engine.cpp mbx/device/mbx_device_electrostatics.cpp APPEND PROPERTY COMPILE_OPTIONS -fno-finite-math-only)
  endif()
  target_link_libraries(${PROJECT_NAME} PRIVATE "${RASPA_MBX_LIBRARIES}" "${FFTW3_LIBRARY}"
                        "$<LINK_ONLY:OpenMP::OpenMP_CXX>")
  if(RASPA_MBX_DIPOLE_SCALE)
    # the MBX sources of this tree have the gradients without mutual induction (see the root CMakeLists.txt)
    set_property(SOURCE mbx/engine.cpp APPEND PROPERTY COMPILE_DEFINITIONS RASPA_MBX_DIPOLE_SCALE)
  endif()
  if(BUILD_MBX_GPU_PME)
    set_property(SOURCE cbmc/energy/external_energy.cpp cbmc/energy/trial_pairs.cpp
                 APPEND PROPERTY COMPILE_DEFINITIONS RASPA_MBX_GPU_CBMC)
    set_property(SOURCE mbx/engine.cpp APPEND PROPERTY COMPILE_DEFINITIONS BUILD_MBX_GPU_PME)
    if(RASPA_MBX_DEVICE_ELECTROSTATICS)
      # The electrostatics of MBX on the device contexts of the spatial decomposition (OpenCL, Metal, CUDA), for
      # the MBX sources of this tree (see the root CMakeLists.txt).
      target_sources(${PROJECT_NAME} PRIVATE mbx/device/mbx_device_electrostatics.cpp mbx/device/kernel_source.cpp)
      target_sources(${PROJECT_NAME} PUBLIC FILE_SET CXX_MODULES FILES
                     ${PROJECT_SOURCE_DIR}/mbx/device/mbx_device_electrostatics.ixx)
      set_source_files_properties(mbx/device/mbx_device_electrostatics.cpp PROPERTIES
                                  INCLUDE_DIRECTORIES "${RASPA_MBX_INCLUDE_DIRS}")
      target_compile_definitions(${PROJECT_NAME} PUBLIC RASPA_MBX_DEVICE_ELECTROSTATICS)
    else()
      # The CUDA extension is part of an installed MBX that mbx/gpu-pme prepared (see the root CMakeLists.txt).
      if(WIN32)
        # Older installed CUDA companions can lack individual optional setters. COFF has no ELF weak imports.
        include(CheckLibraryExists)
        unset(RASPA_MBX_HAS_BATCHED_CHECK_SETTER CACHE)
        check_library_exists("${MBX_GPU_PME_LIBRARY}" mbx_gpu_pme_set_batched_induction_checks "" RASPA_MBX_HAS_BATCHED_CHECK_SETTER)
        if(NOT RASPA_MBX_HAS_BATCHED_CHECK_SETTER)
          set_property(SOURCE mbx/engine.cpp APPEND PROPERTY COMPILE_DEFINITIONS RASPA_MBX_NO_BATCHED_CHECK_SETTER)
        endif()
        unset(RASPA_MBX_HAS_MOLECULAR_PCG_SETTER CACHE)
        unset(RASPA_MBX_HAS_MOLECULAR_PCG_COUNTER CACHE)
        check_library_exists("${MBX_GPU_PME_LIBRARY}" mbx_gpu_pme_set_molecular_pcg "" RASPA_MBX_HAS_MOLECULAR_PCG_SETTER)
        check_library_exists("${MBX_GPU_PME_LIBRARY}" mbx_gpu_pme_molecular_pcg_calls "" RASPA_MBX_HAS_MOLECULAR_PCG_COUNTER)
        if(NOT RASPA_MBX_HAS_MOLECULAR_PCG_SETTER OR NOT RASPA_MBX_HAS_MOLECULAR_PCG_COUNTER)
          set_property(SOURCE mbx/engine.cpp APPEND PROPERTY COMPILE_DEFINITIONS RASPA_MBX_NO_MOLECULAR_PCG)
        endif()
        unset(RASPA_MBX_HAS_SPLINE_SETTER CACHE)
        check_library_exists("${MBX_GPU_PME_LIBRARY}" mbx_gpu_pme_set_co2_spline_reuse "" RASPA_MBX_HAS_SPLINE_SETTER)
        if(NOT RASPA_MBX_HAS_SPLINE_SETTER)
          set_property(SOURCE mbx/engine.cpp APPEND PROPERTY COMPILE_DEFINITIONS RASPA_MBX_NO_SPLINE_SETTER)
        endif()
      endif()
      if(WIN32 OR APPLE OR BUILD_TESTING OR BUILD_TESTING_MBX)
        include(CheckLibraryExists)
        unset(RASPA_MBX_HAS_CO2_ESP_SETTER CACHE)
        unset(RASPA_MBX_HAS_CO2_ESP_COUNTER CACHE)
        check_library_exists("${MBX_GPU_PME_LIBRARY}" mbx_gpu_set_co2_esp "" RASPA_MBX_HAS_CO2_ESP_SETTER)
        check_library_exists("${MBX_GPU_PME_LIBRARY}" mbx_gpu_co2_esp_evaluations "" RASPA_MBX_HAS_CO2_ESP_COUNTER)
        if(RASPA_MBX_HAS_CO2_ESP_SETTER AND RASPA_MBX_HAS_CO2_ESP_COUNTER)
          set_property(SOURCE mbx/engine.cpp APPEND PROPERTY COMPILE_DEFINITIONS RASPA_MBX_HAS_CO2_ESP)
        endif()
        foreach(geometry IN ITEMS trial_geometry trial_geometry_inline)
          string(TOUPPER "${geometry}" geometry_upper)
          unset(RASPA_MBX_HAS_CO2_${geometry_upper} CACHE)
          check_library_exists("${MBX_GPU_PME_LIBRARY}" "raspa_gpu_co2_${geometry}" "" RASPA_MBX_HAS_CO2_${geometry_upper})
          if(RASPA_MBX_HAS_CO2_${geometry_upper})
            set_property(SOURCE cbmc/engine/operators.cpp APPEND PROPERTY COMPILE_DEFINITIONS RASPA_MBX_HAS_CO2_${geometry_upper})
          endif()
        endforeach()
        foreach(feature IN ITEMS native_cg pair_tensor_reuse permanent_pair_reuse)
          string(TOUPPER "${feature}" feature_upper)
          unset(RASPA_MBX_HAS_CO2_${feature_upper}_SETTER CACHE)
          check_library_exists("${MBX_GPU_PME_LIBRARY}" "mbx_gpu_co2_set_${feature}" "" RASPA_MBX_HAS_CO2_${feature_upper}_SETTER)
        endforeach()
        if(RASPA_MBX_HAS_CO2_NATIVE_CG_SETTER AND RASPA_MBX_HAS_CO2_PAIR_TENSOR_REUSE_SETTER AND RASPA_MBX_HAS_CO2_PERMANENT_PAIR_REUSE_SETTER)
          set_property(SOURCE mbx/engine.cpp APPEND PROPERTY COMPILE_DEFINITIONS RASPA_MBX_HAS_CO2_NATIVE_CG)
        endif()
        foreach(feature IN ITEMS induction_geometry_guess induction_stream_overlap)
          string(TOUPPER "${feature}" feature_upper)
          unset(RASPA_MBX_HAS_${feature_upper}_SETTER CACHE)
          unset(RASPA_MBX_HAS_${feature_upper}_COUNTER CACHE)
          check_library_exists("${MBX_GPU_PME_LIBRARY}" "mbx_gpu_pme_set_${feature}" "" RASPA_MBX_HAS_${feature_upper}_SETTER)
          check_library_exists("${MBX_GPU_PME_LIBRARY}" "mbx_gpu_pme_${feature}_calls" "" RASPA_MBX_HAS_${feature_upper}_COUNTER)
          if(RASPA_MBX_HAS_${feature_upper}_SETTER AND RASPA_MBX_HAS_${feature_upper}_COUNTER)
            set_property(SOURCE mbx/engine.cpp APPEND PROPERTY COMPILE_DEFINITIONS RASPA_MBX_HAS_${feature_upper})
          endif()
        endforeach()
      endif()
      target_link_libraries(${PROJECT_NAME} PRIVATE "${MBX_GPU_PME_LIBRARY}")
    endif()
  endif()
else()
  target_sources(${PROJECT_NAME} PRIVATE mbx/unavailable.cpp)
endif()
