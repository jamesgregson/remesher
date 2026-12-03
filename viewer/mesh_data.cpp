#include "mesh_data.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <unordered_map>

namespace viewer {

namespace {

constexpr double kPi = 3.14159265358979323846;

struct vec {
    double x, y, z;
    vec operator-(const vec& o) const { return {x - o.x, y - o.y, z - o.z}; }
    double dot(const vec& o) const { return x * o.x + y * o.y + z * o.z; }
    vec cross(const vec& o) const { return {y * o.z - z * o.y, z * o.x - x * o.z, x * o.y - y * o.x}; }
    double length() const { return std::sqrt(dot(*this)); }
};

vec point(const mesh_data& m, int i) {
    return {m.coords[3 * i], m.coords[3 * i + 1], m.coords[3 * i + 2]};
}

vec tri_normal(const mesh_data& m, int t) {
    const vec a = point(m, m.tris[3 * t]);
    return (point(m, m.tris[3 * t + 1]) - a).cross(point(m, m.tris[3 * t + 2]) - a);
}

// angle at a in triangle abc, in radians; robust for thin triangles
double corner_angle(const vec& a, const vec& b, const vec& c) {
    const vec u = b - a, v = c - a;
    return std::atan2(u.cross(v).length(), u.dot(v));
}

std::uint64_t edge_key(int a, int b) {
    if (a > b) std::swap(a, b);
    return (std::uint64_t(std::uint32_t(a)) << 32) | std::uint32_t(b);
}

// for each undirected edge: its endpoints and up to two adjacent triangles
struct edge_info {
    int a, b;
    int tri[2] = {-1, -1};
    int count = 0;
};

std::vector<edge_info> build_edges(const mesh_data& m) {
    std::unordered_map<std::uint64_t, int> index;
    index.reserve(m.tris.size());
    std::vector<edge_info> edges;
    for (int t = 0; t < m.num_triangles(); t++) {
        for (int k = 0; k < 3; k++) {
            const int a = m.tris[3 * t + k], b = m.tris[3 * t + (k + 1) % 3];
            auto [it, inserted] = index.try_emplace(edge_key(a, b), int(edges.size()));
            if (inserted) edges.push_back({std::min(a, b), std::max(a, b)});
            edge_info& e = edges[it->second];
            if (e.count < 2) e.tri[e.count] = t;
            e.count++;
        }
    }
    return edges;
}

}  // namespace

bounds compute_bounds(const mesh_data& m) {
    bounds b;
    if (m.coords.empty()) return b;
    double lo[3], hi[3];
    for (int k = 0; k < 3; k++) lo[k] = hi[k] = m.coords[k];
    for (size_t i = 0; i < m.coords.size(); i += 3) {
        for (int k = 0; k < 3; k++) {
            lo[k] = std::min(lo[k], m.coords[i + k]);
            hi[k] = std::max(hi[k], m.coords[i + k]);
        }
    }
    double diag2 = 0;
    b.longest_side = 0;
    for (int k = 0; k < 3; k++) {
        b.center[k] = 0.5 * (lo[k] + hi[k]);
        diag2 += (hi[k] - lo[k]) * (hi[k] - lo[k]);
        b.longest_side = std::max(b.longest_side, hi[k] - lo[k]);
    }
    b.radius = std::max(0.5 * std::sqrt(diag2), 1e-9);
    b.longest_side = std::max(b.longest_side, 1e-9);
    return b;
}

edge_list unique_edges(const mesh_data& m) {
    edge_list out;
    for (const edge_info& e : build_edges(m)) out.emplace_back(e.a, e.b);
    return out;
}

edge_list feature_edges(const mesh_data& m, double feature_angle) {
    const double thresh = std::cos(feature_angle * kPi / 180.0);
    edge_list out;
    for (const edge_info& e : build_edges(m)) {
        bool feature = e.count != 2;  // boundary (or non-manifold)
        if (!feature) {
            vec n1 = tri_normal(m, e.tri[0]), n2 = tri_normal(m, e.tri[1]);
            const double l = n1.length() * n2.length();
            feature = l > 0 && n1.dot(n2) / l < thresh;
        }
        if (feature) out.emplace_back(e.a, e.b);
    }
    return out;
}

quality_stats compute_quality(const mesh_data& m) {
    quality_stats q;
    q.min_angle_histogram.assign(quality_stats::kBins, 0.0);
    if (m.empty()) return q;

    double sum = 0, sum2 = 0;
    const std::vector<edge_info> edges = build_edges(m);
    for (const edge_info& e : edges) {
        const double l = (point(m, e.a) - point(m, e.b)).length();
        sum += l;
        sum2 += l * l;
    }
    const double n = double(edges.size());
    q.mean_edge_length = sum / n;
    q.edge_length_cv = q.mean_edge_length > 0
                           ? std::sqrt(std::max(0.0, sum2 / n - q.mean_edge_length * q.mean_edge_length)) /
                                 q.mean_edge_length
                           : 0;

    q.worst_min_angle = 180.0;
    int below_30 = 0;
    for (int t = 0; t < m.num_triangles(); t++) {
        const vec a = point(m, m.tris[3 * t]), b = point(m, m.tris[3 * t + 1]), c = point(m, m.tris[3 * t + 2]);
        const double min_angle =
            std::min({corner_angle(a, b, c), corner_angle(b, c, a), corner_angle(c, a, b)}) * 180.0 / kPi;
        q.worst_min_angle = std::min(q.worst_min_angle, min_angle);
        if (min_angle < 30.0) below_30++;
        const int bin = std::clamp(int(min_angle / quality_stats::kBinWidth), 0, quality_stats::kBins - 1);
        q.min_angle_histogram[bin] += 1.0;
    }
    for (double& h : q.min_angle_histogram) h /= m.num_triangles();
    q.frac_below_30 = double(below_30) / m.num_triangles();
    return q;
}

degeneracy_report find_degeneracies(const mesh_data& m, double thin_angle) {
    // a triangle is a cap rather than a needle if its largest angle exceeds this
    constexpr double kCapAngle = 150.0;
    // zero area up to rounding: |cross| <= eps * longest edge^2
    constexpr double kZeroArea = 1e-10;

    degeneracy_report r;
    for (int t = 0; t < m.num_triangles(); t++) {
        const vec p[3] = {point(m, m.tris[3 * t]), point(m, m.tris[3 * t + 1]), point(m, m.tris[3 * t + 2])};
        const double e[3] = {(p[1] - p[0]).length(), (p[2] - p[1]).length(), (p[0] - p[2]).length()};
        const double longest = std::max({e[0], e[1], e[2]});
        degeneracy kind;
        if (std::min({e[0], e[1], e[2]}) == 0.0) {
            kind = degeneracy::coincident;
        } else if ((p[1] - p[0]).cross(p[2] - p[0]).length() <= kZeroArea * longest * longest) {
            kind = degeneracy::zero_area;
        } else {
            const double a[3] = {corner_angle(p[0], p[1], p[2]), corner_angle(p[1], p[2], p[0]),
                                 corner_angle(p[2], p[0], p[1])};
            if (std::min({a[0], a[1], a[2]}) * 180.0 / kPi >= thin_angle) continue;
            kind = std::max({a[0], a[1], a[2]}) * 180.0 / kPi > kCapAngle ? degeneracy::cap : degeneracy::needle;
        }
        r.tris[int(kind)].push_back(t);
    }
    return r;
}

valence_report find_irregular_vertices(const mesh_data& m) {
    std::vector<int> valence(size_t(m.num_vertices()), 0);
    std::vector<bool> boundary(size_t(m.num_vertices()), false);
    for (const edge_info& e : build_edges(m)) {
        valence[size_t(e.a)]++;
        valence[size_t(e.b)]++;
        if (e.count != 2) boundary[size_t(e.a)] = boundary[size_t(e.b)] = true;
    }
    valence_report r;
    for (int v = 0; v < m.num_vertices(); v++) {
        if (boundary[size_t(v)] || valence[size_t(v)] == 0) continue;  // unused vertices have no valence
        if (valence[size_t(v)] < 6) r.low.push_back(v);
        else if (valence[size_t(v)] > 6) r.high.push_back(v);
    }
    return r;
}

}  // namespace viewer
