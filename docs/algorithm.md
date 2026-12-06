# How it works

The remesher is an isotropic remesher in the usual style. Each iteration splits long edges and collapses short ones (4/3 and 4/5 of the target length). It then flips edges to improve valence and shape, and finally smooths the vertices tangentially. Every move is projected back onto the input. On top of that loop, the remesher prepares the input, selects features carefully, and adds several quality steps. Each of these can be turned off ([CLI](cli.md), [API](api.md)).

## Input preparation

Runs once, before features are selected.

1. **Merge coincident vertices** (`-nomerge` turns this off). Meshes exported one patch at a time, and STL files, repeat a vertex wherever patches meet. Without merging, every seam would be an open boundary. Triangles that lose a corner, and repeated triangles, are dropped.
2. **Flip zero-area triangles.** A triangle whose third corner lies inside an edge is removed by flipping that edge. The surface doesn't change, and creases along the edge survive.
3. **Flip planar edges** (`-noflip`). Where two coplanar triangles form a convex quad, their shared edge is flipped if that raises the smallest angle. This only changes how flat faces are split into triangles, never the shape.
4. **Remove caps on creases** (`-nocaps`). A cap has a smallest angle under 1° and a largest over 150°. Its normal is meaningless and creates false creases. The cap's apex is inserted into the opposite edge, and the apex moves to the minimum of a quadric error made of the surrounding planes and the real creases. A removal is made only if:
   - the apex moves at most 1% of the target edge length;
   - nothing turns over;
   - no new cap is made;
   - the mesh stays manifold.

## Feature selection

These edges are features:
- edges with a dihedral angle above `-feat`;
- every boundary edge;
- any edge added by hand.

Vertices where a feature line ends, where three or more lines meet, or where a line bends by more than the feature angle are fixed in place. Other feature vertices slide along their line.

Thin input triangles (needles, slivers, caps) have unreliable normals, so the raw dihedral test marks many false creases. These are often two parallel lines a fraction of an edge apart, which no output edge length can resolve. Two filters judge creases at the scale of the output:

- **Strip test** (`-stripwidth`, default 0.3 × the local edge length). From points near the ends and middle of a candidate crease, a straight line is walked across the surface on each side.
  - If the surface at the two ends of the walk turns by less than the feature angle, the crease is a fold of bad triangles and is dropped.
  - If a walk crosses a sharper edge, the crease gives way to it, so a crease split over a sliver stays one line.
  - A crease is dropped only if every walk agrees.
  - A walk that reaches a boundary drops the crease.
  - Closed loops with no junction, such as hole rims, are always kept.
- **Minimum length** (`-minfeature`, default 1 × the local edge length). This drops dangling crease lines, and clusters of creases with no loop, that are shorter than this. Loops and boundaries are never dropped.

No triangle with a smallest angle under 20° gets features on all three edges, except by hand edits. During selection, the crease with the least support is dropped. During remeshing, collapses that would create such a triangle are refused.

Closed feature loops are never coarsened below `-minloop` vertices (default 8), so small holes stay round.

## Sizing

The edge length is uniform by default. With `-curv`, edges are shortened where the input curves, so that the normal turns by at most that angle along one edge. Edges never go shorter than `-size` / `-maxrefine`, and sizes grow back gradually away from curved regions. Input facets larger than the target are flat, so they are not refined. Smoothing weights each triangle by its area relative to the local target, so it doesn't undo the sizing.

## Projection

Each output vertex remembers the input triangle it lies on. After it moves, the nearest input point is found by walking across the neighbouring input triangles from there. Unlike a global nearest-point search, this can't snap a vertex onto the far side of a thin wall or fin. `-untracked` uses the global search instead.

## Quality steps

These run during or after each iteration.

- **Curvature-aligned diagonals** (`-noalign`, `-alignangle`). Of a quad's two diagonals, the one running along the direction of least curvature bends the surface less. The one across the curvature dents it, which shows as chipping on fillets and cylinders. The direction comes from the input's curvature tensor (Cohen-Steiner and Morvan), averaged over each quad's neighbourhood. Edges are flipped toward alignment unless a new angle would fall below `-alignangle`.
- **Angle flips** (`-noangleflip`). A non-feature edge is flipped when that raises the smallest angle of its two triangles. The flip must not raise the dihedral angle, must not move the surface by more than 15% of the edge length, and must not create a feature.
- **Valence-5 pair collapse** (`-novalence`). An edge between two valence-5 vertices is collapsed into one valence-6 vertex. The collapse is skipped if a triangle would invert, tilt past the feature angle, or get an angle under 10°.
- **Valence balancing** (`-nobalance`). Where a vertex below valence 6 meets one above 6, an edge is flipped to move a neighbour from one to the other. Of the flips that qualify, the one with the best smallest angle is used.
- **Valence-3 and valence-4 removal** (`-novalence3`, `-novalence4`). These interior vertices are removed and their ring is re-triangulated.
- **Feature fans** (`-nofeaturefans`). Next to a feature vertex with a triangle under 20°, three options are compared: keep the vertex, collapse it onto the feature vertex, or remove it and re-triangulate. Whichever gives the largest smallest angle wins.
- **Feature end protection** (`-noendprotect`). Near the free end of a feature line, splits that would fold the surface past the feature angle are refused.

Each iteration ends with smoothing, after all connectivity changes, so every new or reconnected vertex is relaxed.
