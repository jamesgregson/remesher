# remeshing library
add_library(remesher_lib STATIC
  src/cap_removal.cpp
  src/merge_vertices.cpp
  src/mesh.cpp
  src/obj_io.cpp
  src/planar_flip.cpp
  src/remesher.cpp
  include/remesher/cap_removal.h
  include/remesher/closest_point_on_mesh.h
  include/remesher/merge_vertices.h
  include/remesher/mesh.h
  include/remesher/obj_io.h
  include/remesher/octree.h
  include/remesher/planar_flip.h
  include/remesher/remesher.h
  include/remesher/triangle.h
  include/remesher/vec3.h
)
add_library(remesher::remesher ALIAS remesher_lib)
target_include_directories(remesher_lib PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_compile_options(remesher_lib PRIVATE
  $<$<CXX_COMPILER_ID:GNU,Clang,AppleClang>:-Wall -Wextra>
  $<$<CXX_COMPILER_ID:MSVC>:/W4>
)
