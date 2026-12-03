# Mesh sources

Most models in this folder are CAD parts. The following were added as extra test cases from public research collections; see the linked repositories for each model's original source and terms of use.

| File | Source | Why it is here |
|---|---|---|
| `fandisk.obj` | [common-3d-test-models](https://github.com/alecjacobson/common-3d-test-models) | standard benchmark for sharp-feature preservation |
| `rocker_arm.obj` | [common-3d-test-models](https://github.com/alecjacobson/common-3d-test-models) (`rocker-arm.obj`) | smooth CAD part with creases, genus 1 |
| `beetle.obj` | [common-3d-test-models](https://github.com/alecjacobson/common-3d-test-models) | two components, open boundaries, non-manifold edges |
| `teapot.obj` | [common-3d-test-models](https://github.com/alecjacobson/common-3d-test-models) | four separate open patches |
| `max_planck.obj` | [common-3d-test-models](https://github.com/alecjacobson/common-3d-test-models) (`max-planck.obj`) | large scanned surface with an open boundary |
| `screwdriver.obj` | [libigl-tutorial-data](https://github.com/libigl/libigl-tutorial-data) (`screwdriver.off`) | closed part with sharp and smooth regions |
| `camelhead.obj` | [libigl-tutorial-data](https://github.com/libigl/libigl-tutorial-data) (`camelhead.off`) | organic surface with an open boundary |
| `fertility.obj` | [libigl-tutorial-data](https://github.com/libigl/libigl-tutorial-data) (`fertility.off`) | organic, genus 4 |

The files were converted to triangle-only OBJ (OFF converted, polygons fan-triangulated, texture and normal data dropped); geometry is unchanged.
