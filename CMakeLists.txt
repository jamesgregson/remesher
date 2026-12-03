cmake_minimum_required(VERSION 3.16)

project(remesher LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

set(CMAKE_RUNTIME_OUTPUT_DIRECTORY         ${CMAKE_SOURCE_DIR}/bin)
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY_DEBUG   ${CMAKE_SOURCE_DIR}/bin)
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY_RELEASE ${CMAKE_SOURCE_DIR}/bin)

# header-only helpers vendored from https://github.com/jamesgregson/utilities
add_library(utilities INTERFACE)
target_include_directories(utilities SYSTEM INTERFACE ${CMAKE_SOURCE_DIR}/third_party/utilities/include)

# remeshing library
add_library(remesher_lib STATIC
  src/mesh.cpp
  src/obj_io.cpp
  src/remesher.cpp
  include/mesh.h
  include/obj_io.h
  include/remesher.h
)
target_include_directories(remesher_lib PUBLIC ${CMAKE_SOURCE_DIR}/include)
target_link_libraries(remesher_lib PUBLIC utilities)
target_compile_options(remesher_lib PRIVATE
  $<$<CXX_COMPILER_ID:GNU,Clang,AppleClang>:-Wall -Wextra>
  $<$<CXX_COMPILER_ID:MSVC>:/W4>
)

# command line tool
add_executable(remesher src/main.cpp)
target_link_libraries(remesher PRIVATE remesher_lib)

# tests
include(CTest)
if(BUILD_TESTING)
  add_executable(remesher_tests tests/remesher_tests.cpp)
  target_link_libraries(remesher_tests PRIVATE remesher_lib)
  target_compile_definitions(remesher_tests PRIVATE MESH_DIR="${CMAKE_SOURCE_DIR}/meshes")
  add_test(NAME remesher_tests COMMAND remesher_tests)

  add_test(NAME cli_remesh
           COMMAND remesher -input ${CMAKE_SOURCE_DIR}/meshes/lever_arm.obj
                            -output ${CMAKE_BINARY_DIR}/cli_remesh_out.obj -iters 2)
  add_test(NAME cli_missing_arguments COMMAND remesher)
  add_test(NAME cli_missing_input_file
           COMMAND remesher -input ${CMAKE_BINARY_DIR}/does_not_exist.obj
                            -output ${CMAKE_BINARY_DIR}/unused.obj)
  set_tests_properties(cli_missing_arguments cli_missing_input_file PROPERTIES WILL_FAIL TRUE)
endif()
