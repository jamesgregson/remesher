# Interactive viewer

`remesher_viewer` loads a mesh and shows the remeshed result next to the input. It remeshes again whenever you change a parameter. Remeshing runs in the background, and a newer request cancels an older one, so the window stays responsive.

<a href="../images/cad5.png"><img src="../images/cad5.png" alt="The viewer showing a CAD model" width="100%"></a>

```
./bin/remesher_viewer                          # opens meshes/bunny.obj
./bin/remesher_viewer meshes/gear2.obj --up z
./bin/remesher_viewer meshes/fandisk.obj --smooth
```

| Argument | Meaning |
|---|---|
| `mesh.obj` | Mesh to open (default `meshes/bunny.obj`). |
| `--up x\|y\|z` | Up axis of the model. |
| `--smooth` | Start with smooth shading. |
| `--snapshot out.ppm` | Render one frame after the first remesh, write it as PPM and exit. |
| `--focus-next` | With `--snapshot`, first move the camera to the first degenerate triangle. |

Requires GLFW and OpenGL 3.3 (macOS or Linux). The viewer is built with [slikui](https://github.com/jamesgregson/slikui).

## Controls

| Input | Action |
|---|---|
| Drag | Rotate (arcball; drag near the edge of the view to roll) |
| Right-drag or scroll | Zoom |
| Middle-drag or Shift-drag | Pan |
| Double-click | Fit the mesh to the view, keeping its orientation |
| Ctrl/Cmd+R | Remesh |
| Ctrl/Cmd+Z | Undo a feature edit |

Rotation always turns about the mesh centre, or about the triangle that Previous or Next last moved to.

## Side panel

- **View**: Input, Remeshed, or Compare (side by side).
- **Mesh**: open an OBJ file, or pick one of the bundled examples.
- **Feature selection**: the feature angle, and a switch to turn crease detection off. *Advanced* holds vertex merging, zero-area flips, the thin-strip width and the minimum crease length.
- **Remeshing**: the edge length (fraction of model size, with the absolute value shown), curvature refinement and boundary remeshing. *Advanced* holds the iteration count, max refinement, minimum loop vertices, feature split and collapse, and a switch for each quality step (see [cli.md](cli.md)). It also holds surface walking and multi-threading. Every control has a tooltip. Leave the pre-split option off; it is problematic.
- **Update automatically**: remesh on every change. Turn it off to use the **Remesh** button. **Reset** restores the defaults and keeps your feature edits.
- **Save remeshed mesh...** writes the result as OBJ.

## Overlays

Each view has a layers button in its top right corner. It opens that view's toggles, with that mesh's counts:

- **Feature edges** and **Boundary edges**, drawn as thick orange lines. They are the remesher's own features: on the input, the ones selected with the current settings and edits; on the result, the ones it preserved.
- **Degenerate triangles**, each kind in its own colour:
  - *Coincident vertices*: two corners at the same position.
  - *Zero-area caps*: three distinct corners on a line.
  - *Thin caps*: smallest angle below the threshold and one angle over 150°.
  - *Needles*: smallest angle below the threshold and no angle near 180°.
- **Irregular vertices**: interior vertices with fewer than 6 neighbours (green) or more than 6 (violet). Off by default.
- **Back faces only (see inside)**.
- For both views: **Wireframe**, **Smooth shading** and **Quality stats**.

The **Quality** panel compares the input and the result. It has degenerate counts, the thin threshold (default 20°), and a histogram of each triangle's smallest angle. **Previous** and **Next** step the camera through the degenerate triangles that are shown.

## Editing features

Clicking in the input view edits the features. Dragging still rotates.

- **Click**: toggle the nearest edge (within 10 points). A feature stops being one; any other edge becomes one.
- **Shift-click**: remove every feature edge of the triangle under the cursor.
- **Ctrl/Cmd+Z**: undo.

Boundary edges are always features. Edits are passed to the remesher as `added_features` and `removed_features`, so the feature angle and filters never override them. Opening another mesh discards them, after asking.
