# CMakeLists.txt
cmake_minimum_required(VERSION 4.3.0)

# Gate for experimental `import std` on CMake 4.3 and 4.4 (graduated in CMake 4.5+).
# Must be set before project() so the toolchain check can see it.
if(CMAKE_VERSION VERSION_LESS "4.5.0")
  if(CMAKE_VERSION VERSION_GREATER_EQUAL "4.4.0")
    set(CMAKE_EXPERIMENTAL_CXX_IMPORT_STD "f35a9ac6-8463-4d38-8eec-5d6008153e7d")
  else()
    set(CMAKE_EXPERIMENTAL_CXX_IMPORT_STD "451f2fe2-a8a2-47c3-bc32-94786d8fc91b")
  endif()
endif()

# Auto-detect Homebrew prefix, LLVM toolchain, and libc++ module metadata on macOS before project() probes `import std`.
if(CMAKE_HOST_APPLE)
  set(RASPA_HOMEBREW_PREFIX "$ENV{HOMEBREW_PREFIX}")
  if(CMAKE_OSX_ARCHITECTURES STREQUAL "x86_64" AND EXISTS "/usr/local/opt/llvm")
    set(RASPA_HOMEBREW_PREFIX "/usr/local")
  elseif(CMAKE_OSX_ARCHITECTURES STREQUAL "arm64" AND EXISTS "/opt/homebrew/opt/llvm")
    set(RASPA_HOMEBREW_PREFIX "/opt/homebrew")
  elseif(NOT RASPA_HOMEBREW_PREFIX)
    if(CMAKE_HOST_SYSTEM_PROCESSOR STREQUAL "x86_64" AND EXISTS "/usr/local/opt/llvm")
      set(RASPA_HOMEBREW_PREFIX "/usr/local")
    elseif(EXISTS "/opt/homebrew/opt/llvm")
      set(RASPA_HOMEBREW_PREFIX "/opt/homebrew")
    elseif(EXISTS "/usr/local/opt/llvm")
      set(RASPA_HOMEBREW_PREFIX "/usr/local")
    endif()
  endif()
  if(NOT CONDA AND RASPA_HOMEBREW_PREFIX)
    if(EXISTS "${RASPA_HOMEBREW_PREFIX}/opt/llvm/bin/clang++" AND NOT DEFINED ENV{CXX})
      if(NOT CMAKE_C_COMPILER OR CMAKE_C_COMPILER STREQUAL "clang")
        set(CMAKE_C_COMPILER "${RASPA_HOMEBREW_PREFIX}/opt/llvm/bin/clang" CACHE FILEPATH "" FORCE)
      endif()
      if(NOT CMAKE_CXX_COMPILER OR CMAKE_CXX_COMPILER STREQUAL "clang++")
        set(CMAKE_CXX_COMPILER "${RASPA_HOMEBREW_PREFIX}/opt/llvm/bin/clang++" CACHE FILEPATH "" FORCE)
      endif()
    endif()
    if((NOT CMAKE_CXX_STDLIB_MODULES_JSON OR NOT EXISTS "${CMAKE_CXX_STDLIB_MODULES_JSON}") AND
       EXISTS "${RASPA_HOMEBREW_PREFIX}/opt/llvm/lib/c++/libc++.modules.json")
      set(CMAKE_CXX_STDLIB_MODULES_JSON "${RASPA_HOMEBREW_PREFIX}/opt/llvm/lib/c++/libc++.modules.json")
    endif()
  endif()
endif()
# Keep OFF while FetchContent pulls gtest/hdf5 (they must not inherit CXX_MODULE_STD).
# Turned on below, just before our own module targets.
set(CMAKE_CXX_MODULE_STD OFF)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Set the version of C++ for the project
if(WIN32)
  set(CMAKE_CXX_STANDARD 23)
else()
  set(CMAKE_CXX_STANDARD 26)
endif()

# Turning off extensions avoids an issue with the clang 16 compiler
# clang 17 and greater can avoid this setting
set(CMAKE_CXX_EXTENSIONS OFF)

# Keep all internal functions (including the static C++ library) private. 
# Only show the specific Python entry point.
set(CMAKE_CXX_VISIBILITY_PRESET hidden)
set(CMAKE_VISIBILITY_INLINES_HIDDEN ON)

project(raspa3
  VERSION 3.1.0
  DESCRIPTION ""
  HOMEPAGE_URL "https://github.com/iraspa/raspa3"
  LANGUAGES C CXX)

option(BUILD_MBX "Enable the MBX many-body potential for rigid-molecule Monte Carlo" OFF)
option(RASPA_USE_SYSTEM_MBX "Use an installed MBX library instead of FetchContent" OFF)
option(BUILD_MBX_GPU_PME "Enable the CUDA guest electrostatic PME extension for MBX" OFF)
if(BUILD_MBX_GPU_PME AND NOT BUILD_MBX)
  message(FATAL_ERROR "BUILD_MBX_GPU_PME requires BUILD_MBX=ON")
endif()
option(RASPA_USE_SYSTEM_GTEST "Use an installed GoogleTest package instead of FetchContent" OFF)
option(RASPA_USE_SYSTEM_HDF5 "Use an installed HDF5 package instead of FetchContent" OFF)
option(BUILD_TESTING_MBX "Enable MBX tests when the general RASPA tests are disabled" OFF)

list(APPEND CMAKE_MODULE_PATH "${CMAKE_SOURCE_DIR}/cmake")

# An lld that is newer than the clang that compiled the objects cannot be trusted to strip dead symbols under
# ThinLTO. From LLVM 23 on the dead symbols of a module are found by a GUID stored in the bitcode, which the
# bitcode of an older clang does not have: a dead template instantiation with copies in several object files is
# then kept while the dead functions it calls are removed, and the link fails on undefined symbols (seen in the
# unit tests, with the clang 22 and lld 23 that conda-forge resolved to). Where the two disagree the dead-symbol
# computation is switched off, which costs only size.
if(CMAKE_INTERPROCEDURAL_OPTIMIZATION AND CMAKE_CXX_COMPILER_ID STREQUAL "Clang"
   AND CMAKE_CXX_COMPILER_LINKER_ID STREQUAL "LLD" AND CMAKE_CXX_COMPILER_LINKER_VERSION)
  string(REGEX MATCH "^[0-9]+" RASPA_CLANG_MAJOR "${CMAKE_CXX_COMPILER_VERSION}")
  string(REGEX MATCH "^[0-9]+" RASPA_LLD_MAJOR "${CMAKE_CXX_COMPILER_LINKER_VERSION}")
  if(RASPA_LLD_MAJOR GREATER RASPA_CLANG_MAJOR)
    message(WARNING "lld ${CMAKE_CXX_COMPILER_LINKER_VERSION} is newer than clang ${CMAKE_CXX_COMPILER_VERSION}: "
                    "ThinLTO dead-symbol stripping is switched off; use an lld of the version of the compiler")
    add_link_options(LINKER:-mllvm,-compute-dead=false)
  endif()
endif()

add_definitions(-DVERSION=${PROJECT_VERSION})


# The static zlib of vcpkg is 'libzs.lib' from zlib 1.4 on and 'zlib.lib' before: when the library of the preset
# is not there, take the one that is in that directory.
if(WIN32 AND ZLIB_LIBRARY AND NOT EXISTS "${ZLIB_LIBRARY}")
  get_filename_component(RASPA_ZLIB_DIRECTORY "${ZLIB_LIBRARY}" DIRECTORY)
  unset(ZLIB_LIBRARY CACHE)
  unset(ZLIB_LIBRARY)
  find_library(ZLIB_LIBRARY NAMES libzs zs zlib PATHS "${RASPA_ZLIB_DIRECTORY}" NO_DEFAULT_PATH)
endif()

find_package(ZLIB)
find_package(BLAS REQUIRED)
find_package(LAPACK)
find_package(OpenCL)

set(MSVC_WARNINGS /W4 /w14242 /w14254 /w14263 /w14265 /w14287 /we4289 /w14296 /w14311 /w14545 /w14546 /w14547 /w14549 /w14555 /w14619 /w14640 /w14826 /w14826 /w14905 /w14906 /w14928 /permissive-)

set(CLANG_WARNINGS -Wall -Wextra -Wshadow -Wnon-virtual-dtor -Wold-style-cast -Wcast-align -Wunused -Woverloaded-virtual -Wpedantic -Wconversion -Wsign-conversion -Wnull-dereference -Wdouble-promotion -Wformat=2 -Wimplicit-fallthrough -Wno-gnu-anonymous-struct -Wno-error=deprecated-declarations -Wno-error=nan-infinity-disabled -Wno-deprecated-declarations -Wno-nan-infinity-disabled -Wno-unknown-warning-option)

set(GCC_WARNINGS -Wall -Wextra -Wmisleading-indentation -Wduplicated-cond -Wduplicated-branches -Wlogical-op -Wuseless-cast -Wsuggest-override)

if(MSVC)
  set(PROJECT_WARNINGS_CXX ${MSVC_WARNINGS})
elseif(CMAKE_CXX_COMPILER_ID MATCHES ".*Clang")
  set(PROJECT_WARNINGS_CXX ${CLANG_WARNINGS})
elseif(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
  set(PROJECT_WARNINGS_CXX ${GCC_WARNINGS})
endif()

if(BUILD_LIBTORCH)
  find_package(Torch REQUIRED)
  add_definitions(-DBUILD_LIBTORCH -Wno-invalid-specialization)
  message("TORCH_LIBRARIES: ${TORCH_LIBRARIES}")
  include_directories(
    "${TORCH_INCLUDE_DIRS}" # libtorch headers
  )
endif()


# (BUILD_TESTING_MBX asks for the MBX tests alone when the other tests are off: it was read only inside tests/,
# which is not entered without BUILD_TESTING)
if(BUILD_TESTING OR (BUILD_MBX AND BUILD_TESTING_MBX))
  enable_testing()

  if(RASPA_USE_SYSTEM_GTEST)
    find_package(GTest CONFIG REQUIRED)
  else()
    include(FetchContent)
    FetchContent_Declare(googletest
      GIT_REPOSITORY https://github.com/google/googletest.git
      GIT_TAG v1.17.0
      EXCLUDE_FROM_ALL)

    # For Windows: Prevent overriding the parent project's compiler/linker settings
    set(gtest_force_shared_crt ON CACHE BOOL "" FORCE)
    FetchContent_MakeAvailable(googletest)

    include_directories(${gtest_SOURCE_DIR}/include ${gtest_SOURCE_DIR})
    include_directories(${gmock_SOURCE_DIR}/include ${gmock_SOURCE_DIR})
  endif()
  include(GoogleTest)
endif()

include_directories(${CMAKE_CURRENT_SOURCE_DIR}/src)

include(FetchContent)

if(RASPA_USE_SYSTEM_HDF5)
  find_package(HDF5 REQUIRED COMPONENTS C CXX HL)
  set(RASPA_HDF5_LIBRARIES ${HDF5_LIBRARIES} ${HDF5_HL_LIBRARIES})
else()
  set(BUILD_SHARED_LIBS OFF CACHE BOOL "Build shared libraries" FORCE)
  set(BUILD_STATIC_LIBS ON CACHE BOOL "Build static libraries" FORCE)
  set(HDF5_BUILD_CPP_LIB ON CACHE BOOL "Build static libraries" FORCE)
  set(HDF5_ENABLE_NONSTANDARD_FEATURE_FLOAT16 OFF CACHE BOOL "Build static libraries" FORCE)
  set(HDF5_BUILD_EXAMPLES OFF CACHE BOOL "Do not build HDF5 examples" FORCE)
  FetchContent_Declare(hdf5
    GIT_REPOSITORY https://github.com/HDFGroup/hdf5.git
    GIT_TAG 2.1.1
    EXCLUDE_FROM_ALL)
  # Shadow BUILD_TESTING with a normal variable so HDF5 does not register its own
  # tools/HL/C++ tests; the cache value is restored for our tests by the unset below.
  set(BUILD_TESTING OFF)
  FetchContent_MakeAvailable(hdf5)
  unset(BUILD_TESTING)
  set(HDF5_INCLUDE_DIRS "$<BUILD_INTERFACE:${hdf5_SOURCE_DIR}/src/;${hdf5_SOURCE_DIR}/src/H5FDsubfiling;${hdf5_SOURCE_DIR}/c++/src;${hdf5_BINARY_DIR};${hdf5_BINARY_DIR}/src>")
  set(RASPA_HDF5_LIBRARIES hdf5-static;hdf5_tools-static;hdf5_hl-static;hdf5_cpp-static;hdf5_hl_cpp-static)
endif()
include_directories(${HDF5_INCLUDE_DIRS})
# An OpenCL installation may share a prefix with a different HDF5 release. Apply its include path
# only to RASPA targets, after the bundled HDF5 targets have been configured.
include_directories(${OpenCL_INCLUDE_DIRS})

# The MBX many-body potentials (https://github.com/paesanilab/MBX). MBX passes std::string and std::vector across
# its interface, so it has to be compiled by our compiler against our C++ runtime: the pinned release is fetched
# and built here, as a C++17 library without `import std`. An installation is used instead when MBX_ROOT names
# one (or RASPA_USE_SYSTEM_MBX is set); it must have been built with the same compiler and C++ ABI.
if(BUILD_MBX)
  # Homebrew installs libomp keg-only (/opt/homebrew/opt/libomp or /usr/local/opt/libomp) so FindOpenMP needs hints.
  if(APPLE AND NOT CONDA AND RASPA_HOMEBREW_PREFIX AND EXISTS "${RASPA_HOMEBREW_PREFIX}/opt/libomp")
    if(NOT OpenMP_omp_LIBRARY AND EXISTS "${RASPA_HOMEBREW_PREFIX}/opt/libomp/lib/libomp.dylib")
      set(OpenMP_C_FLAGS "-Xclang -fopenmp -I${RASPA_HOMEBREW_PREFIX}/opt/libomp/include" CACHE STRING "" FORCE)
      set(OpenMP_CXX_FLAGS "-Xclang -fopenmp -I${RASPA_HOMEBREW_PREFIX}/opt/libomp/include" CACHE STRING "" FORCE)
      set(OpenMP_C_LIB_NAMES "omp" CACHE STRING "" FORCE)
      set(OpenMP_CXX_LIB_NAMES "omp" CACHE STRING "" FORCE)
      set(OpenMP_omp_LIBRARY "${RASPA_HOMEBREW_PREFIX}/opt/libomp/lib/libomp.dylib" CACHE FILEPATH "" FORCE)
    endif()
  endif()
  find_package(OpenMP REQUIRED COMPONENTS CXX)  # MBX 1.4.0 calls the OpenMP API unguarded
  set(_raspa_fftw_include_paths /opt/homebrew/include /usr/local/include)
  set(_raspa_fftw_lib_paths /opt/homebrew/lib /usr/local/lib)
  if(RASPA_HOMEBREW_PREFIX)
    list(PREPEND _raspa_fftw_include_paths "${RASPA_HOMEBREW_PREFIX}/include")
    list(PREPEND _raspa_fftw_lib_paths "${RASPA_HOMEBREW_PREFIX}/lib")
  endif()
  find_path(FFTW3_INCLUDE_DIR fftw3.h PATHS ${_raspa_fftw_include_paths} REQUIRED)
  find_library(FFTW3_LIBRARY fftw3 PATHS ${_raspa_fftw_lib_paths} REQUIRED)
  # (an MBX_ROOT that is set to nothing names no installation)
  if(RASPA_USE_SYSTEM_MBX OR NOT "${MBX_ROOT}" STREQUAL "" OR NOT "$ENV{MBX_ROOT}" STREQUAL "")
    find_path(MBX_INCLUDE_DIR bblock/system.h HINTS "${MBX_ROOT}" ENV MBX_ROOT PATH_SUFFIXES include REQUIRED)
    find_path(MBX_CONFIG_INCLUDE_DIR mbx_version.h HINTS "${MBX_INCLUDE_DIR}" REQUIRED)
    find_library(MBX_LIBRARY mbx HINTS "${MBX_ROOT}" ENV MBX_ROOT PATH_SUFFIXES lib lib64 REQUIRED)
    set(RASPA_MBX_INCLUDE_DIRS "${MBX_INCLUDE_DIR};${MBX_CONFIG_INCLUDE_DIR}")
    set(RASPA_MBX_LIBRARIES "${MBX_LIBRARY}")
    if(BUILD_MBX_GPU_PME)
      if(NOT EXISTS "${MBX_INCLUDE_DIR}/potential/electrostatics/guest_pme_cuda.h")
        message(FATAL_ERROR "BUILD_MBX_GPU_PME requires the patched MBX headers. See src/raspakit/mbx/gpu-pme.")
      endif()
      get_filename_component(MBX_LIBRARY_DIR "${MBX_LIBRARY}" DIRECTORY)
      find_library(MBX_GPU_PME_LIBRARY mbx_guest_pme_cuda HINTS "${MBX_LIBRARY_DIR}" REQUIRED)
    endif()
    # A separately installed MBX can also have been prepared by RASPA. Check
    # the two direct-polarization entry points together, including at relink.
    include(CheckCXXSourceCompiles)
    include(CMakePushCheckState)
    cmake_push_check_state(RESET)
    set(CMAKE_REQUIRED_LIBRARIES "${MBX_LIBRARY}" "${FFTW3_LIBRARY}" OpenMP::OpenMP_CXX)
    if(BUILD_MBX_GPU_PME)
      list(APPEND CMAKE_REQUIRED_LIBRARIES "${MBX_GPU_PME_LIBRARY}")
    endif()
    unset(RASPA_MBX_HAS_DIRECT_DERIVATIVES CACHE)
    check_cxx_source_compiles([=[
      extern "C" double* raspa_mbx_dipole_scale();
      extern "C" int* raspa_mbx_direct_only();
      int main() { return !raspa_mbx_dipole_scale() || !raspa_mbx_direct_only(); }
    ]=] RASPA_MBX_HAS_DIRECT_DERIVATIVES)
    cmake_pop_check_state()
    set(RASPA_MBX_DIPOLE_SCALE "${RASPA_MBX_HAS_DIRECT_DERIVATIVES}")
  else()
    include(FetchContent)
    FetchContent_Declare(mbx
      GIT_REPOSITORY https://github.com/paesanilab/MBX.git
      GIT_TAG 0e01b75b47611d7d51f27a34b112bdc5e2090a50  # v1.4.0
      EXCLUDE_FROM_ALL)
    FetchContent_MakeAvailable(mbx)  # MBX has no CMakeLists.txt: this only fetches the sources
    # MBX is built from a copy of the fetched sources that mbx/gpu-pme/prepare.py has put the hooks of RASPA into
    # (the script accepts the pinned sources only; the fetched ones stay as they are). Every build has the hooks
    # that need MBX alone: the gradients without mutual induction (the DIRECT_ONLY of MBX at run time) and the
    # reciprocal dispersion that keeps its transforms. BUILD_MBX_GPU_PME adds those of the electrostatics on a
    # device (src/raspakit/mbx/device: OpenCL, Metal and CUDA through the device contexts of the spatial
    # decomposition). (With MBX_ROOT nothing is prepared here, and the option selects the CUDA companion library
    # that mbx/gpu-pme/install.sh built.)
    find_package(Python3 REQUIRED COMPONENTS Interpreter)
    set(RASPA_MBX_SOURCE_DIR ${CMAKE_BINARY_DIR}/_deps/mbx-prepared-src)
    if(NOT EXISTS ${RASPA_MBX_SOURCE_DIR}/src/bblock/system.h)
      file(COPY ${mbx_SOURCE_DIR}/src ${mbx_SOURCE_DIR}/mbx_version.h.in DESTINATION ${RASPA_MBX_SOURCE_DIR})
    endif()
    set(RASPA_MBX_PREPARE_OPTIONS)
    if(BUILD_MBX_GPU_PME)
      set(RASPA_MBX_DEVICE_ELECTROSTATICS ON)
      # (with the hook that leaves the field of a rigid framework at the sites to the device)
      set(RASPA_MBX_PREPARE_OPTIONS --with-cuda-framework-field)
    else()
      set(RASPA_MBX_PREPARE_OPTIONS --without-device-hooks)
    endif()
    # (what the preparation reads: a change of it prepares the sources again)
    file(GLOB RASPA_MBX_PREPARE_INPUTS
      ${CMAKE_SOURCE_DIR}/src/raspakit/mbx/model_traits.hpp
      ${CMAKE_SOURCE_DIR}/src/raspakit/mbx/gpu-pme/*.py
      ${CMAKE_SOURCE_DIR}/src/raspakit/mbx/gpu-pme/*.inc
      ${CMAKE_SOURCE_DIR}/src/raspakit/mbx/gpu-pme/*.h
      ${CMAKE_SOURCE_DIR}/src/raspakit/mbx/gpu-pme/full-electrostatics/mixed*
      ${CMAKE_SOURCE_DIR}/src/raspakit/mbx/gpu-pme/full-electrostatics/solver.hpp
      ${CMAKE_SOURCE_DIR}/src/raspakit/mbx/gpu-pme/full-electrostatics/dispatch.inc
      ${CMAKE_SOURCE_DIR}/src/raspakit/mbx/gpu-pme/dispersion/*.inc
      ${CMAKE_SOURCE_DIR}/src/raspakit/mbx/gpu-pme/dispersion/*.hpp)
    set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS ${RASPA_MBX_PREPARE_INPUTS})
    execute_process(
      COMMAND ${Python3_EXECUTABLE} -B ${CMAKE_SOURCE_DIR}/src/raspakit/mbx/gpu-pme/prepare.py
              ${RASPA_MBX_SOURCE_DIR} --fetched ${mbx_SOURCE_DIR} ${RASPA_MBX_PREPARE_OPTIONS}
      RESULT_VARIABLE RASPA_MBX_PREPARE_RESULT)
    if(NOT RASPA_MBX_PREPARE_RESULT EQUAL 0)
      message(FATAL_ERROR "BUILD_MBX: could not put the hooks of RASPA into the MBX sources")
    endif()
    set(RASPA_MBX_DIPOLE_SCALE ON)
    set(PACKAGE_VERSION 1.4.0)
    configure_file(${RASPA_MBX_SOURCE_DIR}/mbx_version.h.in ${mbx_BINARY_DIR}/mbx_version.h @ONLY)
    unset(PACKAGE_VERSION)
    # The sources of libmbx in src/Makefile.am: everything in these directories but the optional NMA potential
    # and the files that are not part of the library.
    file(GLOB MBX_SOURCES
      ${RASPA_MBX_SOURCE_DIR}/src/bblock/*.cpp
      ${RASPA_MBX_SOURCE_DIR}/src/tools/*.cpp
      ${RASPA_MBX_SOURCE_DIR}/src/io_tools/*.cpp
      ${RASPA_MBX_SOURCE_DIR}/src/potential/*/*.cpp)
    list(FILTER MBX_SOURCES EXCLUDE REGEX "A1B1C1D3E1F1G1H3|_oldswitch")
    add_library(mbx STATIC EXCLUDE_FROM_ALL ${MBX_SOURCES})
    # MBX is C++17 (it does not compile as C++20 or later) and is built as its own configure script builds it:
    # -O2 without -ffast-math, and the N2O5 polynomials without optimization.
    set_target_properties(mbx PROPERTIES CXX_STANDARD 17 POSITION_INDEPENDENT_CODE TRUE
                          INTERPROCEDURAL_OPTIMIZATION FALSE)
    # The particle-mesh Ewald of MBX (helpme.h) calls fftw_cleanup() between destroying the plans of its three
    # transforms. FFTW leaves every plan undefined after that call: FFTW 3.3.11 crashes on the next plan, and the
    # plans of our own particle-mesh code would go with them. The call is sent to a function of mbx/engine.cpp
    # that does nothing.
    target_compile_definitions(mbx PRIVATE HAVE_FFTWD=1 fftw_cleanup=raspa_mbx_fftw_cleanup)
    # the polynomial sources use std::fill without <algorithm>, which a current libc++ no longer brings along
    set(MBX_UNOPTIMIZED_SOURCES
      ${RASPA_MBX_SOURCE_DIR}/src/potential/1b/poly_1b_A1B2C4_deg5_v1.cpp
      ${RASPA_MBX_SOURCE_DIR}/src/potential/1b/poly_1b_A1B2C4_deg5_v1x.cpp
      ${RASPA_MBX_SOURCE_DIR}/src/potential/1b/x1b_A1B2C4_deg5_v1x.cpp
      ${RASPA_MBX_SOURCE_DIR}/src/potential/3b/poly_3b_A1B2C4_D1E2_D1E2_deg3_grad_v1.cpp
      ${RASPA_MBX_SOURCE_DIR}/src/potential/3b/poly_3b_A1B2C4_D1E2_D1E2_deg3_nograd_v1.cpp)
    if(CMAKE_CXX_COMPILER_FRONTEND_VARIANT STREQUAL "MSVC")
      # the same in the spelling of cl and clang-cl (the flags below are those of the GCC and Clang drivers)
      target_compile_options(mbx PRIVATE /w /O2 /fp:precise "SHELL:${OpenMP_CXX_FLAGS}" /FIalgorithm)
      set_source_files_properties(${MBX_UNOPTIMIZED_SOURCES} PROPERTIES COMPILE_OPTIONS /Od)
    else()
      target_compile_options(mbx PRIVATE -w -g0 -O2 -fno-fast-math "SHELL:${OpenMP_CXX_FLAGS}"
                             "SHELL:-include algorithm")
      set_source_files_properties(${MBX_UNOPTIMIZED_SOURCES} PROPERTIES COMPILE_OPTIONS -O0)
    endif()
    target_include_directories(mbx SYSTEM PRIVATE ${RASPA_MBX_SOURCE_DIR}/src ${mbx_BINARY_DIR} ${FFTW3_INCLUDE_DIR}
                               ${OpenMP_CXX_INCLUDE_DIRS})
    set(RASPA_MBX_INCLUDE_DIRS "${RASPA_MBX_SOURCE_DIR}/src;${mbx_BINARY_DIR}")
    set(RASPA_MBX_LIBRARIES mbx)
    if(APPLE AND RASPA_MBX_DEVICE_ELECTROSTATICS)
      # The hooks look up these functions of the CUDA companion library at run time and do without them when their
      # address is null. The linker of macOS refuses a weak function that no library defines, unless it is named.
      foreach(optional_function IN ITEMS mbx_full_water_framework mbx_gpu_co2_get_bulk_electrostatics)
        target_link_libraries(mbx INTERFACE "-Wl,-U,_${optional_function}")
      endforeach()
    endif()
  endif()
endif()

# Our kits and drivers use `import std`; enable it only for targets created from here on.
set(CMAKE_CXX_MODULE_STD ON)

function(raspa_target_link_libraries target_name)
  if(CONDA)
    target_link_libraries(${target_name}
      PUBLIC
      ${BLAS_LIBRARIES}
      ${LAPACK_LIBRARIES}
      ${RASPA_HDF5_LIBRARIES}
      ${TORCH_LIBRARIES}
      OpenCL::OpenCL
      ZLIB::ZLIB
      -lpthread)
  elseif(LINUX)
    target_link_libraries(${target_name}
      PUBLIC
      -static-libgcc
      ${BLAS_LIBRARIES}
      ${LAPACK_LIBRARIES}
      ${RASPA_HDF5_LIBRARIES}
      ${TORCH_LIBRARIES}
      -Wl,--as-needed OpenCL::OpenCL
      -nostdlib++
      -l:libc++.a
      -l:libc++abi.a
      -l:libunwind.a
      -lm
      -ldl
      ${ZLIB_LIBRARIES}
      -lpthread)
  elseif(WIN32)
    target_link_libraries(${target_name}
      PUBLIC
      ${BLAS_LIBRARIES}
      ${LAPACK_LIBRARIES}
      ${HDF5_LIBRARIES_TO_EXPORT}
      ${TORCH_LIBRARIES}
      OpenCL::OpenCL
      -nostdlib++
      ${ZLIB_LIBRARIES})
  elseif(APPLE)
    set(_raspa_llvm_prefix "${RASPA_HOMEBREW_PREFIX}/opt/llvm")
    target_link_libraries(${target_name}
      PUBLIC
      ${BLAS_LIBRARIES}
      ${LAPACK_LIBRARIES}
      ${RASPA_HDF5_LIBRARIES}
      ${TORCH_LIBRARIES}
      OpenCL::OpenCL
      ${ZLIB_LIBRARIES}
      -static-libstdc++
      -nostdlib++  # Prevent linking system libstdc++ or system libc++
      ${_raspa_llvm_prefix}/lib/c++/libc++.a
      ${_raspa_llvm_prefix}/lib/c++/libc++abi.a
      ${_raspa_llvm_prefix}/lib/unwind/libunwind.a
      -lpthread)
  endif()
endfunction()

add_subdirectory(src)

if(BUILD_PYTHON)
  add_subdirectory(raspa)
endif()

if(BUILD_APP)
  add_subdirectory(data)
  add_subdirectory(examples)

  add_subdirectory(app)
endif()

if(BUILD_DOXYGEN)
  add_subdirectory(docs)
endif()

add_subdirectory(packaging)

if(BUILD_TESTING)
  add_subdirectory(tests)
elseif(BUILD_MBX AND BUILD_TESTING_MBX)
  add_subdirectory(tests/mbx-tests)
endif()

if(BUILD_BENCHMARKS)
  add_subdirectory(benchmarks)
endif()

