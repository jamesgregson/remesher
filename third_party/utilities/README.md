# utilities (vendored)

Subset of headers from https://github.com/jamesgregson/utilities
(commit 0030cc9c0755234316b0f097ea10ebe2a077f8aa), copied unmodified.
Only the headers required by remesher are included.

The geometry headers the library uses (`vec3.h`, `triangle.h`, `octree.h`,
`closest_point_on_mesh.h`) have moved to `remesher/include/remesher/`, with
include paths and compiler warnings fixed. The headers left here are used
only by the command line tool.
