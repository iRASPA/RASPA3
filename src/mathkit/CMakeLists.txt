project(mathkit)

# Vectors, matrices and quaternions in two, three and four dimensions, the eigensolvers and the Hessian
# layouts, random numbers, marching cubes, interpolation and the ring arithmetic the symmetry search needs.
#
# It reaches down into foundationkit for archiving and JSON, so that these types can serialise themselves,
# and nowhere else.
file(GLOB MATHKIT_CPP_FILES ${PROJECT_SOURCE_DIR}/*.cpp)
file(GLOB MATHKIT_IXX_FILES CONFIGURE_DEPENDS ${PROJECT_SOURCE_DIR}/*.ixx)

add_library(${PROJECT_NAME} STATIC ${PCH_HEADER} ${PCH_SOURCE})
set_target_properties(${PROJECT_NAME} PROPERTIES POSITION_INDEPENDENT_CODE TRUE)
target_sources(${PROJECT_NAME} PRIVATE ${MATHKIT_CPP_FILES})
target_sources(${PROJECT_NAME} PUBLIC FILE_SET CXX_MODULES FILES ${MATHKIT_IXX_FILES})
target_compile_options(${PROJECT_NAME} PUBLIC $<$<COMPILE_LANGUAGE:CXX>:${PROJECT_WARNINGS_CXX}>)
target_link_libraries(${PROJECT_NAME} PUBLIC foundationkit)

# 2F1 returns NaN outside its real domain and signed infinity at poles. Under finite-only math
# Clang can replace a quiet_NaN() return with an unrelated finite result even after a bitwise check.
if(MSVC)
  set_property(SOURCE special_functions.cpp cubic.cpp APPEND PROPERTY COMPILE_OPTIONS /fp:precise)
elseif(CMAKE_CXX_COMPILER_ID MATCHES "Clang|GNU")
  set_property(SOURCE special_functions.cpp cubic.cpp APPEND PROPERTY COMPILE_OPTIONS -fno-finite-math-only)
endif()
