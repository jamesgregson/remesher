// Picking for editing the input's feature edges by hand.
#ifndef VIEWER_FEATURE_EDIT_H
#define VIEWER_FEATURE_EDIT_H

#include "mesh_data.h"

#include <functional>
#include <limits>
#include <set>
#include <utility>
#include <vector>

namespace viewer {

using edge_key = std::pair<int, int>;  // vertex indices, smaller first

inline edge_key make_edge_key(int a, int b) { return a < b ? edge_key(a, b) : edge_key(b, a); }

// The input's edge graph for editing. With merged vertices, every vertex is
// identified with the first vertex at its position (its canonical vertex),
// as the remesher reports and accepts features then; otherwise each vertex
// is its own.
class feature_editor {
public:
    // Projects a point (model coordinates relative to the mesh centre) to
    // the screen; false if it is behind the camera. depth grows away from it.
    using projector = std::function<bool(const double p[3], float& x, float& y, float& depth)>;

    void build(const mesh_data& m, const double origin[3], bool merge);
    bool built_for(const mesh_data* m, bool merge) const { return m == mesh_ && m && merge == merge_; }

    int canonical(int v) const { return canon_[size_t(v)]; }
    bool is_boundary(const edge_key& e) const { return boundary_.count(e) != 0; }

    // What is under screen point (x, y): the frontmost triangle there, the
    // nearest of the edges at its corners and the nearest of its corners
    // (canonical), with their distances on screen. hit is false if no
    // triangle is under the point.
    struct pick {
        bool hit = false;
        edge_key edge{-1, -1};
        float edge_distance = std::numeric_limits<float>::infinity();
        int vertex = -1;
        float vertex_distance = std::numeric_limits<float>::infinity();
        int corners[3] = {-1, -1, -1};  // the triangle under the point (canonical)
    };
    pick pick_at(float x, float y, const projector& project) const;

private:
    const mesh_data* mesh_ = nullptr;
    bool merge_ = false;
    std::vector<double> pos_;  // relative to the mesh centre
    std::vector<int> canon_;
    std::vector<int> tris_;  // canonical corners, degenerate ones dropped
    std::vector<std::vector<int>> adj_;  // neighbours of canonical vertices
    std::set<edge_key> boundary_;
};

}  // namespace viewer

#endif
