remesher
========

A feature-preserving isotropic remesher for triangle meshes. It turns a mesh of any quality (CAD exports full of slivers, scans, coarse models) into one with near-uniform, well-shaped triangles. Sharp creases and boundaries stay in place. It works by splitting and collapsing edges, flipping edges and smoothing vertices. Each vertex is projected back onto the input by walking the input surface.

The remesher library and command line tool:
- **Depends only on the C++17 standard library.**
- Supports detecting and preserving sharp features.
- Optionally can adapt triangle size to surface curvature.
- Produces generally clean and high quality meshes even with mildly degenerate input.
- Gently cleans and filters the input to increase chances of generating a high quality mesh.

The included but optional viewer:
- **Depends on GLFW and OpenGL 3.3, and needs a C++20 compiler.** Runs on macOS and Linux with a [slikui](https://github.com/jamesgregson/slikui) GUI.
- Shows the input and the remeshed result side by side, and remeshes in the background as you change parameters.
- Shows sharp features, boundaries, degenerate triangles and irregular vertices on either mesh.
- Compares the quality of the input and the result with counts and a histogram of triangle angles.
- Lets you edit features by clicking edges on the input, then saves the result as OBJ.

## Gallery

<table>
  <tr>
    <td width="33%"><a href="images/bunny.png"><img src="images/bunny.png" alt="bunny" width="100%"></a></td>
    <td width="33%"><a href="images/dragon.png"><img src="images/dragon.png" alt="dragon" width="100%"></a></td>
    <td width="33%"><a href="images/fertility.png"><img src="images/fertility.png" alt="fertility" width="100%"></a></td>
  </tr>
  <tr>
    <td width="33%"><a href="images/cad1.png"><img src="images/cad1.png" alt="CAD model" width="100%"></a></td>
    <td width="33%"><a href="images/cad2.png"><img src="images/cad2.png" alt="CAD model" width="100%"></a></td>
    <td width="33%"><a href="images/cad3.png"><img src="images/cad3.png" alt="CAD model" width="100%"></a></td>
  </tr>
</table>

<table>
  <tr>
    <td width="50%"><a href="images/arm.png"><img src="images/arm.png" alt="arm" width="100%"></a></td>
    <td width="50%"><a href="images/max.png"><img src="images/max.png" alt="Max Planck" width="100%"></a></td>
  </tr>
  <tr>
    <td width="50%"><a href="images/cad4.png"><img src="images/cad4.png" alt="CAD model" width="100%"></a></td>
    <td width="50%"><a href="images/cad5.png"><img src="images/cad5.png" alt="CAD model" width="100%"></a></td>
  </tr>
</table>

## Building

The library and command line tool need only a C++17 compiler and CMake 3.16 or newer. There is nothing to install or download.

The viewer is optional. It needs GLFW and OpenGL 3.3 (`brew install glfw` or `apt install libglfw3-dev`). Without GLFW, CMake skips the viewer and builds everything else.

```
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
cd build && ctest --output-on-failure
```

This puts `remesher` (command line tool) and `remesher_viewer` (interactive viewer) in `bin/`. It also builds the static library `remesher_lib`.

## Usage

```
./bin/remesher -input meshes/bunny.obj -output bunny_remesh.obj -size 0.01 -feat 180
./bin/remesher_viewer meshes/fandisk.obj
```

```cpp
#include "remesher/remesher.h"

trimesh::remesher_options opts;
opts.target_edge_length = 0.5;   // model units
opts.feature_angle      = 30.0;  // degrees
trimesh::remesh(opts, coords, tris, out_coords, out_tris);
```

## Documentation

- [Command line tool](docs/cli.md): every option, and the sample suite.
- [Interactive viewer](docs/viewer.md): controls, overlays, feature editing.
- [Library API](docs/api.md): `remesher_options`, `remesh()` and the helper functions.
- [How it works](docs/algorithm.md): feature selection, sizing, and the quality steps.

## Layout

| Path | Contents |
|---|---|
| `remesher/` | the remeshing library: public headers in `remesher/include/remesher/`, sources in `remesher/src/` |
| `apps/cli/` | the command line tool |
| `apps/viewer/` | the interactive viewer |
| `tests/` | unit and CLI tests, run with CTest |
| `meshes/` | sample models (sources and licences in [meshes/SOURCES.md](meshes/SOURCES.md)) |
| `docs/` | documentation |
| `third_party/` | vendored command line helpers from [utilities](https://github.com/jamesgregson/utilities), and [slikui](https://github.com/jamesgregson/slikui) |
