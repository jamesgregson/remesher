#ifndef TRIMESH_REMESHER_H
#define TRIMESH_REMESHER_H

#include <functional>
#include <vector>

namespace trimesh {

struct remesher_options {
    // Desired edge length, in the same units as the input coordinates.
    // Edges longer than twice this are split, edges shorter than half
    // of it are collapsed.
    double target_edge_length = 1.0;

    // Edges whose dihedral angle (the angle between the normals of the
    // two adjacent triangles) exceeds this many degrees are treated as
    // sharp features and preserved. Boundary edges are always features.
    double feature_angle = 45.0;

    // Number of split/collapse/flip + smoothing passes to perform.
    int iterations = 10;

    // Whether feature edges may be split / collapsed along their length.
    bool refine_features = true;
    bool coarsen_features = true;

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

}  // namespace trimesh

#endif
