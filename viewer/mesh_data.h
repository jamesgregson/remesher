// CPU-side mesh analysis for the viewer: bounds, edges, feature edges and
// quality statistics. No GL or UI dependencies.
#ifndef VIEWER_MESH_DATA_H
#define VIEWER_MESH_DATA_H

#include <utility>
#include <vector>

namespace viewer {

struct mesh_data {
    std::vector<double> coords;  // flat x,y,z
    std::vector<int> tris;       // 0-based, 3 per triangle

    int num_vertices() const { return static_cast<int>(coords.size() / 3); }
    int num_triangles() const { return static_cast<int>(tris.size() / 3); }
    bool empty() const { return tris.empty(); }
};

struct bounds {
    double center[3] = {0, 0, 0};
    double radius = 1.0;        // half the bounding box diagonal
    double longest_side = 1.0;  // what the CLI's -size is relative to
};

bounds compute_bounds(const mesh_data& m);

using edge_list = std::vector<std::pair<int, int>>;

// Every undirected edge once.
edge_list unique_edges(const mesh_data& m);

// Boundary edges, and edges whose dihedral angle exceeds feature_angle
// degrees - the same rule the remesher uses to find sharp features.
edge_list feature_edges(const mesh_data& m, double feature_angle);

struct quality_stats {
    double mean_edge_length = 0;
    double edge_length_cv = 0;    // standard deviation / mean
    double worst_min_angle = 0;   // degrees, smallest angle in the mesh
    double frac_below_30 = 0;     // fraction of triangles with an angle < 30 degrees
    // fraction of triangles whose smallest angle falls in each 5 degree
    // bin from 0 to 60 degrees
    std::vector<double> min_angle_histogram;
    static constexpr int kBins = 12;
    static constexpr double kBinWidth = 5.0;
};

quality_stats compute_quality(const mesh_data& m);

// Kinds of degenerate or nearly degenerate triangle. Each triangle gets at
// most one kind, checked in this order.
enum class degeneracy {
    coincident,  // two corners at the same position (a zero-length edge)
    zero_area,   // three distinct corners on one line
    cap,         // smallest angle below the threshold, one angle near 180:
                 // a corner almost on the opposite edge
    needle,      // smallest angle below the threshold, no angle near 180:
                 // one edge much shorter than the other two
};
constexpr int kDegeneracyKinds = 4;

// Triangle indices of each kind (indexed by int(degeneracy)).
struct degeneracy_report {
    std::vector<int> tris[kDegeneracyKinds];
    int count(degeneracy d) const { return int(tris[int(d)].size()); }
};

// thin_angle: triangles whose smallest angle is below this many degrees
// count as caps or needles.
degeneracy_report find_degeneracies(const mesh_data& m, double thin_angle);

// Interior vertices whose valence (number of edges) is below or above 6,
// the valence of a vertex in a regular triangle grid. Boundary vertices are
// left out: their regular valence depends on the boundary's shape.
struct valence_report {
    std::vector<int> low, high;  // vertex indices
};

valence_report find_irregular_vertices(const mesh_data& m);

}  // namespace viewer

#endif
