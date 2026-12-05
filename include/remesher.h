#ifndef TRIMESH_REMESHER_H
#define TRIMESH_REMESHER_H

#include <functional>
#include <vector>

namespace trimesh {

struct remesher_options {
    // Desired edge length, in the same units as the input coordinates.
    // Edges longer than 4/3 of this are split, edges shorter than 4/5 of
    // it are collapsed (unless that would leave an edge longer than 4/3).
    double target_edge_length = 1.0;

    // Edges whose dihedral angle (the angle between the normals of the
    // two adjacent triangles) exceeds this many degrees are treated as
    // sharp features and preserved. Boundary edges are always features.
    double feature_angle = 45.0;

    // Creases closer together than the output can resolve are not kept
    // separately. Each candidate crease is judged at the scale
    // w = feature_strip_width times the local target edge length: from
    // points near both ends and the middle of the edge, a straight line is
    // walked across the surface on either side, perpendicular to it, for w.
    // If the surface at the ends of the walks turns by less than
    // feature_angle, the crease is a fold (often made by the unreliable
    // normal of a needle, sliver or cap) and is dropped; if a walk crosses
    // a sharper edge, the crease gives way to it, so a crease split over a
    // sliver stays one line. A crease is dropped only if all its walks
    // agree, so lines meeting at a shallow angle keep their length. A walk
    // reaching a boundary drops the crease (the boundary is the line kept).
    // Closed crease loops with no junction on them (hole rims) are always
    // kept whole; only removed_features removes them. 0 disables.
    double feature_strip_width = 0.3;

    // Creases (not boundaries) smaller than min_feature_length times the
    // local target edge length are dropped: lines with a free end shorter
    // than that (spurs, short pieces), and groups of connected creases that
    // contain no loop, touch no boundary and fit in a box with a shorter
    // diagonal. Loops are never dropped; only removed_features removes
    // them. 0 disables.
    double min_feature_length = 1.0;

    // Edits to the features found automatically, each a list of edges as
    // pairs of indices into the input coords (as given to remesh()). Edges
    // in added_features are always features, whatever their angle and the
    // filters above (they must be edges of the input; others are ignored).
    // Edges in removed_features are never creases; boundary edges are
    // always features and cannot be removed.
    std::vector<int> added_features;
    std::vector<int> removed_features;

    // Number of split/collapse/flip + smoothing passes to perform.
    int iterations = 10;

    // Whether feature edges may be split / collapsed along their length.
    bool refine_features = true;
    bool coarsen_features = true;

    // Whether boundary edges are split and collapsed too, as feature edges
    // (following refine_features and coarsen_features; their vertices stay
    // on the input's boundary). Off: boundary edges are kept as they are.
    bool remesh_boundaries = true;

    // Before the first iteration, split every edge longer than 4/3 of the
    // target length (halving them pass by pass, with flips) so smoothing
    // never acts next to triangles much larger than the target.
    bool presplit = false;

    // Curvature-adaptive edge length: where the input curves sharply, edges
    // are shortened so the surface normal turns by at most about this many
    // degrees along one edge, down to target_edge_length / max_refinement.
    // Sizes change gradually away from curved regions. 0 keeps every edge at
    // target_edge_length.
    double curvature_angle = 0.0;

    // The largest ratio of target_edge_length to the shortest target that
    // curvature_angle may ask for (at least 1; 1 means no refinement).
    double max_refinement = 10.0;

    // Closed feature lines of the input with no junction or line end on
    // them (e.g. the rim of a hole, a closed boundary) are never coarsened
    // below this many vertices, so small holes stay round. 0 means no
    // limit; loops that start with fewer vertices are not coarsened.
    int min_loop_vertices = 8;

    // Keep diagonals along the input's curvature: of the two diagonals of a
    // quad of triangles, the one running along the direction in which the
    // input curves less bends the surface less; the other one, across the
    // curvature, dents it. The direction comes from the input's curvature
    // tensor, averaged over each quad's neighbourhood. When on, no valence
    // or balancing flip may swap a diagonal for a clearly worse aligned one
    // (angle flips may, to repair thin triangles), and after each
    // iteration edges are flipped to the better aligned diagonal, as long as
    // no triangle gets an angle below align_min_angle (degrees, 0 to 60)
    // that neither old triangle had. Where the surface curves about equally
    // in every direction (spheres, noisy scans, flat regions), neither
    // diagonal is preferred. A lower align_min_angle aligns more diagonals
    // at the cost of thinner triangles.
    bool align_diagonals = true;
    double align_min_angle = 30.0;

    // Before remeshing, merge input vertices with exactly the same
    // coordinates (see merge_coincident_vertices()), joining patches that
    // were exported separately so their seams are not treated as boundaries.
    bool merge_vertices = true;

    // Input preparation, before features are selected (after merging):
    // remove triangles with zero area whose third corner lies inside an
    // edge by flipping that edge (see flip_zero_area_triangles()). The
    // surface does not change, and the two edges that cover the flipped one
    // remain, so creases along it are still found.
    bool flip_zero_area = true;

    // Whether creases are selected from the input's dihedral angles
    // (feature_angle, feature_strip_width, min_feature_length). Off: the
    // features are the boundary edges and added_features only.
    bool detect_features = true;

    // Run the remeshing's parallel parts on 5 threads (a pool shared by
    // the whole program, used by one remesh at a time). Off: everything runs
    // on the calling thread, so many remeshes can run side by side, e.g. a
    // batch on threads of the caller's own. The result is the same either way.
    bool multithreading = false;

    // Before remeshing, flip edges between coplanar input triangles where
    // that raises the smallest angle of the pair (see flip_planar_edges()).
    // This removes slivers on flat faces without changing the shape, so
    // projection and feature detection start from better triangles.
    bool flip_planar_input = true;

    // Before remeshing (after the planar flips), remove input caps that
    // touch the crease network: triangles with a smallest angle below 1
    // degree and a largest above 150, whose meaningless normals make false
    // creases. Each cap's apex is inserted into the opposite edge and moved
    // to its quadric-error minimum, by at most 1% of target_edge_length
    // (see remove_feature_caps()).
    bool remove_feature_caps = true;

    // After each iteration, flip non-feature edges where that raises the
    // smallest angle of the two adjacent triangles, does not raise the
    // dihedral angle between them, and moves the surface (the distance
    // between the two diagonals) by at most 15% of the target edge length,
    // as long as no edge around them would become a feature.
    bool flip_for_angles = true;

    // Each iteration, collapse edges between two valence-5 vertices into a
    // single valence-6 vertex, if no triangle inverts and every triangle
    // around the merged vertex keeps all its angles at 10 degrees or more.
    // Only ordinary (non-feature) vertices take part.
    bool collapse_valence5_pairs = true;

    // Each iteration, for edges joining an ordinary vertex of valence below
    // 6 to one above 6, flip whichever neighbouring edge at the high-valence
    // vertex moves an edge from it to the low-valence one, subject to the
    // same checks as the valence-5 collapse, choosing the flip that leaves
    // the largest smallest angle.
    bool balance_valence = true;

    // Each iteration, remove ordinary (non-feature) vertices of valence 4,
    // filling the gap with whichever of the two possible pairs of
    // triangles passes the same checks as the valence-5 collapse and has
    // the larger smallest angle.
    bool remove_valence4 = true;

    // Each iteration, remove every ordinary (non-feature) vertex of
    // valence 3, replacing its three triangles with one.
    bool remove_valence3 = true;

    // Each iteration, for each ordinary vertex v joined to a feature (or
    // boundary) vertex f by an edge with a triangle whose smallest angle
    // is below 20 degrees, compare leaving v's triangles as they are,
    // collapsing (f, v) into f, and removing v and filling its ring with
    // the triangulation that has the largest smallest angle; keep
    // whichever has the largest smallest angle.
    bool improve_feature_fans = true;

    // Within the local target edge length of a line end (a feature vertex
    // with one feature edge, not on a boundary), splits may not fold the
    // surface: no two triangles may come to meet at more than the feature
    // angle across a non-feature edge, unless they already did and the
    // split makes it no worse. (Smoothing moves are held to this
    // everywhere.)
    bool protect_feature_ends = true;

    // How points are projected back onto the input surface. Tracked: each
    // vertex remembers the input triangle it lies on, and projection walks
    // across neighbouring input triangles from there while that gets
    // strictly closer, so a vertex stays on its own side of a thin wall.
    // Untracked: the nearest point anywhere within reach, refused if it
    // lies on surface facing the other way.
    bool tracked_projection = true;

    // Called before each iteration with (iteration, total), 1-based.
    // It may throw to abort remeshing; the exception propagates out of
    // remesh() and the output vectors are left untouched.
    std::function<void(int, int)> progress;
};

// Remeshes the triangle mesh given as flat xyz coordinates and 0-based
// triangle indices into a more isotropic one, preserving sharp features.
// The output vectors are overwritten.
//
// Throws std::invalid_argument for invalid options or input indices, and
// std::logic_error if the mesh becomes inconsistent during remeshing.
void remesh(const remesher_options& options,
            const std::vector<double>& coords, const std::vector<int>& tris,
            std::vector<double>& out_coords, std::vector<int>& out_tris);

// As above, also returning the feature edges the remesher preserved, as
// pairs of indices into out_coords: exactly the edges it treated as sharp
// creases or boundaries, not a recomputation from the output's angles.
void remesh(const remesher_options& options,
            const std::vector<double>& coords, const std::vector<int>& tris,
            std::vector<double>& out_coords, std::vector<int>& out_tris, std::vector<int>& out_features);

// Remeshing in two steps, so that the features can be edited between them
// and the mesh remeshed several times without selecting them again.
//
// select_features() selects the feature edges on the input as given (its
// vertices merged first if the options say so, which changes no edge): the
// boundary edges and the creases kept by the options' criteria, with the
// options' feature edits applied. Every feature is an edge of the input.
//
// remesh() with a selection uses its features exactly as given. It merges
// vertices, flips planar edges (never a feature) and removes caps on the
// features (a feature split by a cap's apex carries over to both halves)
// as the options say, then remeshes.
struct feature_selection {
    // The feature edges, as pairs of input vertex indices (with merged
    // vertices, the first input vertex at each position). May be edited
    // before remeshing; boundary edges are features whether listed or not.
    std::vector<int> features;
    // The features the user added (pairs). They count as the user's in the
    // rule that keeps a thin triangle from having three feature edges, and
    // caps on them are left alone.
    std::vector<int> added;
    // For the creases selected: the normals of the surface on either side
    // as selection judged them, past thin triangles (6 per pair in
    // crease_edges). Used to place vertices on those creases.
    std::vector<int> crease_edges;
    std::vector<double> crease_sides;
};

// The input's triangles as features are selected on them: after merging
// (as indices of the first input vertex at each position) and the zero-area
// flips, as the options say. Throws as remesh() does.
void prepare_input(const remesher_options& options,
                   const std::vector<double>& coords, const std::vector<int>& tris,
                   std::vector<int>& out_tris);

// Throws as remesh() does.
void select_features(const remesher_options& options,
                     const std::vector<double>& coords, const std::vector<int>& tris,
                     feature_selection& out);

// Remeshes with the given features. The options' feature selection
// settings and feature edits are not used.
void remesh(const remesher_options& options,
            const std::vector<double>& coords, const std::vector<int>& tris, const feature_selection& selection,
            std::vector<double>& out_coords, std::vector<int>& out_tris, std::vector<int>& out_features);

// The feature edges the remesher finds on the input before remeshing
// (including the options' feature edits), as pairs of indices into coords.
// Where vertices were merged (merge_vertices), each index is the first
// input vertex at that position. Throws as remesh() does.
void find_feature_edges(const remesher_options& options,
                        const std::vector<double>& coords, const std::vector<int>& tris,
                        std::vector<int>& out_features);

}  // namespace trimesh

#endif
