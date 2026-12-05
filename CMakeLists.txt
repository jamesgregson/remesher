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
  src/cap_removal.cpp
  src/merge_vertices.cpp
  src/planar_flip.cpp
  src/remesher.cpp
  include/cap_removal.h
  include/mesh.h
  include/merge_vertices.h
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

# interactive viewer (needs GLFW and system OpenGL; slikui is vendored)
option(REMESHER_BUILD_VIEWER "Build the interactive remesher_viewer" ON)
if(REMESHER_BUILD_VIEWER)
  find_package(glfw3 QUIET)
  if(NOT glfw3_FOUND)
    message(STATUS "GLFW not found - skipping remesher_viewer (macOS: brew install glfw, Debian/Ubuntu: apt install libglfw3-dev)")
  elseif(NOT APPLE AND NOT UNIX)
    message(STATUS "remesher_viewer is only set up for macOS and Linux - skipping")
  else()
    add_executable(remesher_viewer
      viewer/feature_edit.cpp
      viewer/main.cpp
      viewer/mesh_data.cpp
      viewer/render.cpp
    )
    # slikui needs C++20; the library itself stays C++17
    target_compile_features(remesher_viewer PRIVATE cxx_std_20)
    set_target_properties(remesher_viewer PROPERTIES CXX_STANDARD 20)
    target_include_directories(remesher_viewer SYSTEM PRIVATE ${CMAKE_SOURCE_DIR}/third_party/slikui/include)
    target_compile_definitions(remesher_viewer PRIVATE REMESHER_MESH_DIR="${CMAKE_SOURCE_DIR}/meshes")
    target_link_libraries(remesher_viewer PRIVATE remesher_lib glfw)
    target_compile_options(remesher_viewer PRIVATE $<$<CXX_COMPILER_ID:GNU,Clang,AppleClang>:-Wall -Wextra>)
    if(APPLE)
      target_link_libraries(remesher_viewer PRIVATE "-framework OpenGL")
    else()
      find_package(OpenGL REQUIRED)
      target_link_libraries(remesher_viewer PRIVATE OpenGL::GL)
    endif()
  endif()
endif()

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
