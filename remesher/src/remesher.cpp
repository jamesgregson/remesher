#include "remesher/remesher.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <string>
#include <tuple>
#include <cstdint>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <stdexcept>
#include <unordered_map>
#include <unordered_set>
#include <atomic>
#include <condition_variable>
#include <functional>
#include <mutex>
#include <thread>
#include <utility>
#include <vector>

#include "remesher/closest_point_on_mesh.h"

#include "remesher/mesh.h"
#include "remesher/cap_removal.h"
#include "remesher/merge_vertices.h"
#include "remesher/planar_flip.h"

namespace trimesh {

namespace {

// an undirected edge stored as a pair of vertex ids, which (unlike
// pointers) stay valid if a vertex is deleted while edges are processed
using edge = std::pair<int, int>;

// Edges longer than kSplitRatio times their target length are split and
// edges shorter than kCollapseRatio times it are collapsed (Botsch and
// Kobbelt). A collapse may not leave an edge longer than the split limit,
// or the two would undo each other.
constexpr double kSplitRatio = 4.0 / 3.0;
constexpr double kCollapseRatio = 4.0 / 5.0;

// Collapses may not leave the local worst angle below this (radians),
// unless it was already worse before.
constexpr double kMinCollapseAngle = 1.0 * pi / 180.0;

// An angle-improving flip must raise the smallest angle by more than this
// (radians), so rounding noise cannot make an edge flip back and forth.
constexpr double kMinFlipGain = 1e-6;

// Diagonals follow the surface's curvature: of the two diagonals of a quad
// of triangles, the one along the direction in which the input curves less
// bends the surface less, while the one across the curvature dents it (a
// chip). Curvature along a direction comes from the input's curvature
// tensor (see curvature_field). A diagonal counts as worse aligned when the
// curvature along it exceeds the other's by more than this fraction of the
// largest curvature there.
constexpr double kAlignTolerance = 0.1;
// Where the surface turns by less than this (radians) across the quad,
// either diagonal fits and they are not compared.
constexpr double kAlignFlatAngle = 1.0 * pi / 180.0;
// Collapsing a pair of valence-5 vertices must leave every triangle around
// the merged vertex with all angles at least this (radians).
constexpr double kValenceCollapseAngle = 10.0 * pi / 180.0;

// An angle-improving flip may move the surface (the distance between the
// quad's two diagonals) by at most this fraction of the local target edge
// length.
constexpr double kAngleFlipDeviation = 0.15;


// How far (as a fraction of the target edge length) removing an input cap
// may move its apex (see remesher_options::remove_feature_caps).
constexpr double kCapTolerance = 0.01;

// Triangles with a smallest angle below this (radians) are low quality: no
// automatic step gives one feature edges on all three sides (see
// drop_closed_low_quality_triangles() and try_collapse()).
constexpr double kLowQualityAngle = 20.0 * pi / 180.0;

// Edges whose two triangles meet at a dihedral angle below this (radians)
// count as nearly coplanar: collapses never turn them into features.
// smoothing moves may not make two triangles meet past this (cosine of 90 degrees)
constexpr double kFoldCos = 0.0;
constexpr double kCoplanarAngle = 10.0 * pi / 180.0;

// The input's feature edges (sharp creases and boundaries) as line
// segments, bucketed in a uniform grid for closest-point queries. New
// feature vertices are placed on these so features keep their original
// shape instead of drifting onto the neighbouring faces.
class feature_lines {
public:
    // A feature edge of the input, with the unit normals of the triangles
    // on either side (n1 is zero for a boundary edge).
    struct segment {
        vec3d a, b, n0, n1;
    };

    void build(std::vector<segment> segments, double cell_size) {
        m_segments = std::move(segments);
        m_cell = cell_size;
        m_grid.clear();
        for (size_t i = 0; i < m_segments.size(); i++) {
            // record every cell the segment passes through by sampling it
            // at half-cell steps; queries also search one extra cell ring,
            // which covers segments that only clip a cell's corner
            const vec3d a = m_segments[i].a, ab = m_segments[i].b - a;
            const int steps = 1 + int(2.0 * ab.length() / m_cell);
            std::uint64_t last = ~std::uint64_t(0);
            for (int k = 0; k <= steps; k++) {
                const std::uint64_t key = cell_key(a + ab * (double(k) / steps));
                if (key != last) {
                    std::vector<int>& bucket = m_grid[key];
                    if (bucket.empty() || bucket.back() != int(i))
                        bucket.push_back(int(i));
                    last = key;
                }
            }
        }
    }

    // Closest point to p on any feature segment no farther than radius
    // whose two faces match r0 and r1, the normals of the two remeshed
    // triangles beside the edge being placed: each must face within 60
    // degrees of a different one of the segment's faces. On a thin curved
    // wall the feature line along the opposite rim can be closer than the
    // right one (a chord's midpoint lies inside the curve), but its faces
    // point the other way. Zero normals accept every segment. Returns false
    // if there is none.
    bool closest(const vec3d& p, double radius, vec3d r0, vec3d r1, vec3d& out) const {
        const bool check = r0.normalize() > 0.0 && r1.normalize() > 0.0;
        if (m_segments.empty())
            return false;
        const int r = 1 + int(std::ceil(radius / m_cell));
        const int c[3] = {coord(p[0]), coord(p[1]), coord(p[2])};
        double best = radius * radius;
        bool found = false;
        for (int x = c[0] - r; x <= c[0] + r; x++)
            for (int y = c[1] - r; y <= c[1] + r; y++)
                for (int z = c[2] - r; z <= c[2] + r; z++) {
                    auto it = m_grid.find(pack(x, y, z));
                    if (it == m_grid.end())
                        continue;
                    for (int i : it->second) {
                        const segment& seg = m_segments[size_t(i)];
                        if (check && !matches(seg, r0, r1))
                            continue;
                        const vec3d q = closest_on_segment(seg, p);
                        const double d2 = (q - p).length_squared();
                        if (d2 <= best) {
                            best = d2;
                            out = q;
                            found = true;
                        }
                    }
                }
        return found;
    }

private:
    static bool matches(const segment& s, const vec3d& r0, const vec3d& r1) {
        constexpr double kMatch = 0.5;  // cos 60 degrees
        if (s.n1.length_squared() == 0.0)  // boundary: one face to match
            return s.n0.dot(r0) > kMatch || s.n0.dot(r1) > kMatch;
        return (s.n0.dot(r0) > kMatch && s.n1.dot(r1) > kMatch) || (s.n0.dot(r1) > kMatch && s.n1.dot(r0) > kMatch);
    }

    static vec3d closest_on_segment(const segment& s, const vec3d& p) {
        const vec3d ab = s.b - s.a;
        const double len2 = ab.length_squared();
        const double t = len2 > 0.0 ? std::clamp(ab.dot(p - s.a) / len2, 0.0, 1.0) : 0.0;
        return s.a + ab * t;
    }
    int coord(double v) const { return int(std::floor(v / m_cell)); }
    static std::uint64_t pack(int x, int y, int z) {
        const auto u = [](int v) { return std::uint64_t(std::uint32_t(v + (1 << 20)) & 0x1FFFFF); };
        return (u(x) << 42) | (u(y) << 21) | u(z);
    }
    std::uint64_t cell_key(const vec3d& p) const { return pack(coord(p[0]), coord(p[1]), coord(p[2])); }

    std::vector<segment> m_segments;
    std::unordered_map<std::uint64_t, std::vector<int>> m_grid;
    double m_cell = 1.0;
};

// The input surface for "tracked" projection: each remeshed vertex keeps
// the input triangle it lies on, and projecting a point walks from there to
// neighbouring triangles (sharing a corner) while that brings it strictly
// closer. The result is the nearest point on the stretch of surface the
// vertex is already on, so a point can never jump through a thin wall to
// the opposite side, which is only reachable the long way round.
class input_surface {
public:
    void build(const std::vector<vec3d>& verts, const std::vector<int>& tris) {
        m_verts = verts;
        m_tris = tris;
        m_vertex_tris.assign(verts.size(), {});
        for (size_t t = 0; t + 2 < tris.size(); t += 3)
            for (int k = 0; k < 3; k++)
                m_vertex_tris[size_t(tris[t + k])].push_back(int(t / 3));
    }

    // some triangle using input vertex v, or -1
    int triangle_of_vertex(int v) const {
        return v >= 0 && size_t(v) < m_vertex_tris.size() && !m_vertex_tris[size_t(v)].empty()
                   ? m_vertex_tris[size_t(v)].front()
                   : -1;
    }

    // Closest point to p on the input, found by walking the surface from
    // triangle tri, which contains (or touches) origin, a point already on
    // the input. The closest point is no farther from p than origin is, so
    // the search visits every triangle connected to tri through triangles
    // (sharing a corner) that come within that distance of p, and takes
    // the nearest point among them. Surface that is near in space but only
    // reachable the long way round, like the far side of a thin wall, is
    // never visited. Sets tri to the triangle the result lies on.
    vec3d closest(const vec3d& p, int& tri, const vec3d& origin) const {
        const double bound = (p - origin).length_squared() * (1.0 + 1e-9) + 1e-300;
        // per-thread buffers, reused across calls: the walk's stack, and a
        // stamp per input triangle marking those seen in this call
        thread_local std::vector<int> stack;
        thread_local std::vector<std::uint32_t> seen_stamp;
        thread_local std::uint32_t stamp = 0;
        const size_t ntris = m_tris.size() / 3;
        if (seen_stamp.size() < ntris)
            seen_stamp.resize(ntris, 0);
        if (++stamp == 0) {  // wrapped: clear the old marks
            std::fill(seen_stamp.begin(), seen_stamp.end(), 0);
            stamp = 1;
        }
        auto first_visit = [&](int u) {
            if (seen_stamp[size_t(u)] == stamp)
                return false;
            seen_stamp[size_t(u)] = stamp;
            return true;
        };
        stack.clear();
        stack.push_back(tri);
        first_visit(tri);
        vec3d best_q = origin;
        double best = std::numeric_limits<double>::infinity();
        int found = tri;
        while (!stack.empty()) {
            const int t = stack.back();
            stack.pop_back();
            const vec3d q = closest_on(t, p);
            const double d = (q - p).length_squared();
            if (d > bound && t != tri)
                continue;  // outside the search ball: don't walk through it
            if (d < best) {
                best = d;
                best_q = q;
                found = t;
            }
            for (int k = 0; k < 3; k++)
                for (int u : m_vertex_tris[size_t(m_tris[3 * size_t(t) + size_t(k)])])
                    if (first_visit(u))
                        stack.push_back(u);
        }
        tri = found;
        return best_q;
    }

private:
    const vec3d& corner(int tri, int k) const { return m_verts[size_t(m_tris[3 * size_t(tri) + size_t(k)])]; }

    vec3d closest_on(int tri, const vec3d& p) const {
        const vec3d &a = corner(tri, 0), &b = corner(tri, 1), &c = corner(tri, 2);
        const vec3d n = triangle_normal(a, b, c);
        const double l2 = std::max({(b - a).length_squared(), (c - b).length_squared(), (a - c).length_squared()});
        if (n.length() <= 1e-12 * l2) {  // degenerate: the nearest of its edges
            const vec3d e[3] = {on_segment(a, b, p), on_segment(b, c, p), on_segment(c, a, p)};
            int k = 0;
            for (int i = 1; i < 3; i++)
                if ((e[i] - p).length_squared() < (e[k] - p).length_squared())
                    k = i;
            return e[k];
        }
        // Ericson, Real-Time Collision Detection, 5.1.5
        const vec3d ab = b - a, ac = c - a, ap = p - a;
        const double d1 = ab.dot(ap), d2 = ac.dot(ap);
        if (d1 <= 0.0 && d2 <= 0.0)
            return a;
        const vec3d bp = p - b;
        const double d3 = ab.dot(bp), d4 = ac.dot(bp);
        if (d3 >= 0.0 && d4 <= d3)
            return b;
        const double vc = d1 * d4 - d3 * d2;
        if (vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0)
            return a + ab * (d1 / (d1 - d3));
        const vec3d cp = p - c;
        const double d5 = ab.dot(cp), d6 = ac.dot(cp);
        if (d6 >= 0.0 && d5 <= d6)
            return c;
        const double vb = d5 * d2 - d1 * d6;
        if (vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0)
            return a + ac * (d2 / (d2 - d6));
        const double va = d3 * d6 - d5 * d4;
        if (va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0)
            return b + (c - b) * ((d4 - d3) / ((d4 - d3) + (d5 - d6)));
        const double denom = 1.0 / (va + vb + vc);
        return a + ab * (vb * denom) + ac * (vc * denom);
    }

    static vec3d on_segment(const vec3d& a, const vec3d& b, const vec3d& p) {
        const vec3d ab = b - a;
        const double len2 = ab.length_squared();
        const double t = len2 > 0.0 ? std::clamp(ab.dot(p - a) / len2, 0.0, 1.0) : 0.0;
        return a + ab * t;
    }

    std::vector<vec3d> m_verts;
    std::vector<int> m_tris;
    std::vector<std::vector<int>> m_vertex_tris;
};

// Curvature-adaptive sizing (remesher_options::curvature_angle). Each
// usable input triangle gets a size limit: the length over which the
// surface normal turns by the curvature angle there. The size at any point
// is the smallest limit plus half the distance from the triangle that set
// it, so edge lengths change gradually, never above the target and never
// below the target divided by remesher_options::max_refinement.
class sizing_field {
public:
    // how fast the size may grow with distance from a curved region
    static constexpr double kGradation = 0.5;
    // triangles with an angle below this (radians) have no reliable normal
    static constexpr double kUsableAngle = 1.0 * pi / 180.0;

    // verts, tris: the input. turn: the curvature angle (radians); 0 makes
    // the field uniform. crease: cosine of the feature angle. max_ratio:
    // sizes never go below target / max_ratio (at least 1).
    void build(const std::vector<vec3d>& verts, const std::vector<int>& tris, double target, double turn,
               double crease, double max_ratio) {
        m_target = target;
        m_limits.clear();
        m_grid.clear();
        if (!(turn > 0.0) || tris.empty())
            return;
        const double cos_turn = std::cos(turn);
        const int nt = int(tris.size() / 3);
        auto corner = [&](int t, int k) -> const vec3d& { return verts[size_t(tris[3 * size_t(t) + size_t(k)])]; };

        // centroid, unit normal (zero if unusable) and reach of each triangle
        std::vector<vec3d> centre(static_cast<size_t>(nt)), normal(static_cast<size_t>(nt));
        std::vector<double> reach(static_cast<size_t>(nt));
        for (int t = 0; t < nt; t++) {
            const vec3d &a = corner(t, 0), &b = corner(t, 1), &c = corner(t, 2);
            centre[size_t(t)] = (a + b + c) / 3.0;
            reach[size_t(t)] = std::max({(a - centre[size_t(t)]).length(), (b - centre[size_t(t)]).length(),
                                         (c - centre[size_t(t)]).length()});
            vec3d n = triangle_normal(a, b, c);
            if (min_triangle_angle(a, b, c) < kUsableAngle || n.normalize() <= 0.0)
                n = vec3d(0.0, 0.0, 0.0);
            normal[size_t(t)] = n;
        }

        // triangles across each edge; edges with other than two triangles
        // (boundaries, non-manifold edges) are not crossed
        std::unordered_map<std::uint64_t, std::vector<int>> edge_tris;
        auto key = [](int a, int b) {
            if (a > b)
                std::swap(a, b);
            return (std::uint64_t(std::uint32_t(a)) << 32) | std::uint32_t(b);
        };
        for (int t = 0; t < nt; t++)
            for (int k = 0; k < 3; k++)
                edge_tris[key(tris[3 * size_t(t) + size_t(k)], tris[3 * size_t(t) + size_t(k + 1) % 3])].push_back(t);
        std::vector<std::array<int, 3>> across(size_t(nt), {-1, -1, -1});
        for (int t = 0; t < nt; t++)
            for (int k = 0; k < 3; k++) {
                const auto& ts = edge_tris[key(tris[3 * size_t(t) + size_t(k)], tris[3 * size_t(t) + size_t(k + 1) % 3])];
                if (ts.size() == 2)
                    across[size_t(t)][size_t(k)] = ts[0] == t ? ts[1] : ts[0];
            }

        // From each usable triangle, walk the surface out to one target
        // length (between centroids) without crossing a crease: a step into
        // a usable triangle whose normal differs from the last usable
        // normal on the way by more than the feature angle. Unusable
        // triangles are walked through but never compared. The limit is the
        // distance to the nearest triangle whose normal has turned by more
        // than the curvature angle.
        std::vector<int> seen(size_t(nt), -1);
        std::vector<std::pair<int, vec3d>> stack;  // triangle, last usable normal on the way
        for (int t = 0; t < nt; t++) {
            const vec3d& n0 = normal[size_t(t)];
            if (n0.length_squared() == 0.0)
                continue;
            double nearest = target;
            stack.assign(1, {t, n0});
            seen[size_t(t)] = t;
            while (!stack.empty()) {
                const auto [s, last] = stack.back();
                stack.pop_back();
                for (int k = 0; k < 3; k++) {
                    const int u = across[size_t(s)][size_t(k)];
                    if (u < 0 || seen[size_t(u)] == t)
                        continue;
                    const double d = (centre[size_t(u)] - centre[size_t(t)]).length();
                    if (d > nearest)
                        continue;  // beyond the target, or a closer turn is known
                    const vec3d& nu = normal[size_t(u)];
                    const bool usable = nu.length_squared() > 0.0;
                    if (usable && nu.dot(last) < crease)
                        continue;
                    seen[size_t(u)] = t;
                    if (usable && nu.dot(n0) < cos_turn)
                        nearest = d;  // farther triangles can't lower it
                    stack.push_back({u, usable ? nu : last});
                }
            }
            const double limit = std::max(target / max_ratio, nearest);
            if (limit < target)
                m_limits.push_back({centre[size_t(t)], reach[size_t(t)], limit});
        }

        // bucket the limits by the farthest they can reach below the target
        m_cell = target;
        for (size_t i = 0; i < m_limits.size(); i++) {
            const limit& l = m_limits[i];
            const double r = l.reach + (m_target - l.size) / kGradation;
            m_max_radius = std::max(m_max_radius, r);
            m_grid[cell_key(l.centre)].push_back(int(i));
        }
    }

    double operator()(const vec3d& p) const {
        if (m_limits.empty())
            return m_target;
        double size = m_target;
        const int r = int(std::ceil(m_max_radius / m_cell));
        const int cx = coord(p[0]), cy = coord(p[1]), cz = coord(p[2]);
        for (int x = cx - r; x <= cx + r; x++)
            for (int y = cy - r; y <= cy + r; y++)
                for (int z = cz - r; z <= cz + r; z++) {
                    auto it = m_grid.find(pack(x, y, z));
                    if (it == m_grid.end())
                        continue;
                    for (int i : it->second) {
                        const limit& l = m_limits[size_t(i)];
                        const double d = std::max(0.0, (p - l.centre).length() - l.reach);
                        size = std::min(size, l.size + kGradation * d);
                    }
                }
        return size;
    }

private:
    struct limit {
        vec3d centre;
        double reach;  // centroid to farthest corner
        double size;
    };
    int coord(double v) const { return int(std::floor(v / m_cell)); }
    static std::uint64_t pack(int x, int y, int z) {
        return (std::uint64_t(std::uint32_t(x) & 0x1fffff) << 42) | (std::uint64_t(std::uint32_t(y) & 0x1fffff) << 21) |
               std::uint64_t(std::uint32_t(z) & 0x1fffff);
    }
    std::uint64_t cell_key(const vec3d& p) const { return pack(coord(p[0]), coord(p[1]), coord(p[2])); }

    double m_target = 1.0, m_cell = 1.0, m_max_radius = 0.0;
    std::vector<limit> m_limits;
    std::unordered_map<std::uint64_t, std::vector<int>> m_grid;
};

// The input's curvature as a tensor field (Cohen-Steiner and Morvan, 2003):
// over a ball, the sum of beta(e) * |e| * e e^T for the input edges in it,
// divided by the area of the input triangles in it, where beta(e) is the
// signed angle between the normals of the edge's two triangles. For a unit
// direction d in the tangent plane with normal n, the normal curvature along
// d is q^T T q with q = n x d (the tensor's large eigenvectors point along
// the directions of least curvature). Averaging over a ball keeps a coarse
// input's facets, and single bad triangles, from dominating. Edges next to
// a triangle with no reliable normal (an angle under 1 degree, or zero
// area), feature creases and boundaries contribute nothing.
class curvature_field {
public:
    struct tensor {
        double xx = 0, xy = 0, xz = 0, yy = 0, yz = 0, zz = 0;
        vec3d apply(const vec3d& v) const {
            return vec3d(xx * v[0] + xy * v[1] + xz * v[2], xy * v[0] + yy * v[1] + yz * v[2],
                         xz * v[0] + yz * v[1] + zz * v[2]);
        }
        double along(const vec3d& q) const { return q.dot(apply(q)); }
    };

    // crease: cosine of the feature angle
    void build(const std::vector<vec3d>& verts, const std::vector<int>& tris, double crease) {
        m_edges.clear();
        m_tris.clear();
        m_grid.clear();
        const int nt = int(tris.size() / 3);
        if (nt == 0)
            return;
        auto corner = [&](int t, int k) -> const vec3d& { return verts[size_t(tris[3 * size_t(t) + size_t(k % 3)])]; };
        std::vector<vec3d> normal(static_cast<size_t>(nt));
        std::vector<double> lengths;
        for (int t = 0; t < nt; t++) {
            const vec3d &a = corner(t, 0), &b = corner(t, 1), &c = corner(t, 2);
            vec3d n = triangle_normal(a, b, c);
            const double area = 0.5 * n.length();
            if (min_triangle_angle(a, b, c) < 1.0 * pi / 180.0 || n.normalize() <= 0.0)
                n = vec3d(0.0, 0.0, 0.0);
            normal[size_t(t)] = n;
            m_tris.push_back({(a + b + c) / 3.0, area});
            for (int k = 0; k < 3; k++)
                lengths.push_back((corner(t, k + 1) - corner(t, k)).length());
        }
        std::nth_element(lengths.begin(), lengths.begin() + long(lengths.size() / 2), lengths.end());
        m_spacing = lengths[lengths.size() / 2];

        // directed edge -> triangle and the corner opposite it
        std::unordered_map<std::uint64_t, std::pair<int, int>> half;
        auto key = [](int a, int b) { return (std::uint64_t(std::uint32_t(a)) << 32) | std::uint32_t(b); };
        for (int t = 0; t < nt; t++)
            for (int k = 0; k < 3; k++)
                half[key(tris[3 * size_t(t) + size_t(k)], tris[3 * size_t(t) + size_t((k + 1) % 3)])] = {
                    t, tris[3 * size_t(t) + size_t((k + 2) % 3)]};
        for (const auto& [k, tv] : half) {
            const int a = int(k >> 32), b = int(k & 0xffffffffu);
            if (a > b)
                continue;
            auto twin = half.find(key(b, a));
            if (twin == half.end())
                continue;
            const vec3d &n0 = normal[size_t(tv.first)], &n1 = normal[size_t(twin->second.first)];
            if (n0.length_squared() == 0.0 || n1.length_squared() == 0.0)
                continue;
            const double c = std::clamp(n0.dot(n1), -1.0, 1.0);
            if (c < crease)
                continue;
            // convex if the far corner of the other triangle is below this one
            const vec3d& pa = verts[size_t(a)];
            const double sign = n0.dot(verts[size_t(twin->second.second)] - pa) > 0.0 ? -1.0 : 1.0;
            vec3d e = verts[size_t(b)] - pa;
            const double len = e.normalize();
            if (len <= 0.0)
                continue;
            const double w = sign * std::acos(c) * len;
            tensor t;
            t.xx = w * e[0] * e[0], t.xy = w * e[0] * e[1], t.xz = w * e[0] * e[2];
            t.yy = w * e[1] * e[1], t.yz = w * e[1] * e[2], t.zz = w * e[2] * e[2];
            m_edges.push_back({(pa + verts[size_t(b)]) * 0.5, t});
        }

        m_cell = std::max(2.0 * m_spacing, 1e-300);
        for (size_t i = 0; i < m_tris.size(); i++)
            m_grid[cell_key(m_tris[i].centre)].tris.push_back(int(i));
        for (size_t i = 0; i < m_edges.size(); i++)
            m_grid[cell_key(m_edges[i].mid)].edges.push_back(int(i));
    }

    // the tensor averaged over the ball of radius r around p, widened to
    // take in at least a couple of input edges; zero if there is no input
    tensor at(const vec3d& p, double r) const {
        tensor sum;
        if (m_tris.empty())
            return sum;
        r = std::max(r, 2.0 * m_spacing);
        double area = 0.0;
        const int reach = int(std::ceil(r / m_cell));
        const int cx = coord(p[0]), cy = coord(p[1]), cz = coord(p[2]);
        for (int x = cx - reach; x <= cx + reach; x++)
            for (int y = cy - reach; y <= cy + reach; y++)
                for (int z = cz - reach; z <= cz + reach; z++) {
                    auto it = m_grid.find(pack(x, y, z));
                    if (it == m_grid.end())
                        continue;
                    for (int i : it->second.tris)
                        if ((m_tris[size_t(i)].centre - p).length_squared() <= r * r)
                            area += m_tris[size_t(i)].area;
                    for (int i : it->second.edges) {
                        const edge_term& e = m_edges[size_t(i)];
                        if ((e.mid - p).length_squared() > r * r)
                            continue;
                        sum.xx += e.t.xx, sum.xy += e.t.xy, sum.xz += e.t.xz;
                        sum.yy += e.t.yy, sum.yz += e.t.yz, sum.zz += e.t.zz;
                    }
                }
        if (area > 0.0) {
            const double s = 1.0 / area;
            sum.xx *= s, sum.xy *= s, sum.xz *= s, sum.yy *= s, sum.yz *= s, sum.zz *= s;
        }
        return sum;
    }

private:
    struct edge_term {
        vec3d mid;
        tensor t;
    };
    struct tri_term {
        vec3d centre;
        double area;
    };
    struct cell {
        std::vector<int> tris, edges;
    };
    int coord(double v) const { return int(std::floor(v / m_cell)); }
    static std::uint64_t pack(int x, int y, int z) {
        return (std::uint64_t(std::uint32_t(x) & 0x1fffff) << 42) | (std::uint64_t(std::uint32_t(y) & 0x1fffff) << 21) |
               std::uint64_t(std::uint32_t(z) & 0x1fffff);
    }
    std::uint64_t cell_key(const vec3d& p) const { return pack(coord(p[0]), coord(p[1]), coord(p[2])); }

    double m_spacing = 1.0, m_cell = 1.0;
    std::vector<edge_term> m_edges;
    std::vector<tri_term> m_tris;
    std::unordered_map<std::uint64_t, cell> m_grid;
};

// The user's feature edits in the remesher's own vertex numbering (after
// preprocessing): pairs of vertex indices.
struct feature_edits {
    std::vector<int> added, removed;
};

// The input as remeshing starts from it: preprocessed, with its features
// (see feature_selection) in its own vertex numbering.
struct prepared_input {
    std::vector<double> coords;
    std::vector<int> tris;
    std::vector<int> features, added, crease_edges;
    std::vector<double> crease_sides;
};

// The number of threads parallel loops use, the calling one included.
constexpr size_t kThreads = 5;

// Worker threads that live for the whole program and run the parallel
// loops, so no thread is started per loop. One loop runs at a time (a
// remesh started while another is finishing waits its turn). Work is handed
// out in chunks from a shared counter, so faster threads take more.
class thread_pool {
public:
    static thread_pool& get() {
        static thread_pool pool(kThreads - 1);
        return pool;
    }

    // Runs body(begin, end) over [0, n) in chunks, on the workers and the
    // calling thread, and returns when all are done.
    void run(size_t n, size_t chunk, const std::function<void(size_t, size_t)>& body) {
        std::lock_guard<std::mutex> one_at_a_time(m_run);
        {
            std::lock_guard<std::mutex> lock(m_mutex);
            m_body = &body;
            m_n = n;
            m_chunk = chunk;
            m_next.store(0);
            m_busy = m_workers.size();
            m_generation++;
        }
        m_wake.notify_all();
        work();
        std::unique_lock<std::mutex> lock(m_mutex);
        m_done.wait(lock, [this] { return m_busy == 0; });
        m_body = nullptr;
    }

    ~thread_pool() {
        {
            std::lock_guard<std::mutex> lock(m_mutex);
            m_stop = true;
            m_generation++;
        }
        m_wake.notify_all();
        for (std::thread& t : m_workers)
            t.join();
    }

private:
    explicit thread_pool(size_t workers) {
        for (size_t k = 0; k < workers; k++)
            m_workers.emplace_back([this] { loop(); });
    }

    void work() {
        for (;;) {
            const size_t begin = m_next.fetch_add(m_chunk);
            if (begin >= m_n)
                return;
            (*m_body)(begin, std::min(m_n, begin + m_chunk));
        }
    }

    void loop() {
        std::uint64_t seen = 0;
        for (;;) {
            {
                std::unique_lock<std::mutex> lock(m_mutex);
                m_wake.wait(lock, [&] { return m_generation != seen; });
                seen = m_generation;
                if (m_stop)
                    return;
            }
            work();
            {
                std::lock_guard<std::mutex> lock(m_mutex);
                if (--m_busy == 0)
                    m_done.notify_one();
            }
        }
    }

    std::vector<std::thread> m_workers;
    std::mutex m_run, m_mutex;
    std::condition_variable m_wake, m_done;
    const std::function<void(size_t, size_t)>* m_body = nullptr;
    size_t m_n = 0, m_chunk = 1, m_busy = 0;
    std::atomic<size_t> m_next{0};
    std::uint64_t m_generation = 0;
    bool m_stop = false;
};

// Whether the remesh running on this thread may use the pool
// (remesher_options::multithreading); set for the call by threads_scope.
thread_local bool t_multithreading = false;

struct threads_scope {
    bool was;
    explicit threads_scope(bool on) : was(t_multithreading) { t_multithreading = on; }
    ~threads_scope() { t_multithreading = was; }
};

// Runs f(i) for i in [0, n) as separate tasks on the pool, however few, or
// one after another on this thread without multithreading.
template <class F>
void parallel_tasks(size_t n, const F& f) {
    if (!t_multithreading) {
        for (size_t i = 0; i < n; i++)
            f(i);
        return;
    }
    const std::function<void(size_t, size_t)> body = [&f](size_t begin, size_t end) {
        for (size_t i = begin; i < end; i++)
            f(i);
    };
    thread_pool::get().run(n, 1, body);
}

// Runs f(i) for i in [0, n) on kThreads threads (see thread_pool), or on
// this thread without multithreading or for small loops. f must only read
// shared state, or write to its own slot.
template <class F>
void parallel_for(size_t n, const F& f) {
    constexpr size_t kMinParallel = 2048;
    if (!t_multithreading || n < kMinParallel || kThreads <= 1) {
        for (size_t i = 0; i < n; i++)
            f(i);
        return;
    }
    // chunks small enough to balance the load, large enough to keep the
    // shared counter quiet
    const size_t chunk = std::max<size_t>(64, n / (kThreads * 16));
    const std::function<void(size_t, size_t)> body = [&f](size_t begin, size_t end) {
        for (size_t i = begin; i < end; i++)
            f(i);
    };
    thread_pool::get().run(n, chunk, body);
}

class remesher {
public:
    // features_only: set up just enough to find the input's features (no
    // projection, sizing or curvature data); run() must not be called
    remesher(const remesher_options& opts, const std::vector<double>& coords, const std::vector<int>& tris,
             const feature_edits& edits, bool features_only = false)
        : m_opts(opts),
          m_features_only(features_only),
          m_feature_threshold(std::cos(opts.feature_angle * pi / 180.0)),
          // never stricter than the feature test itself
          m_coplanar_threshold(std::cos(std::min(kCoplanarAngle, opts.feature_angle * pi / 180.0))),
          m_closest_point_search_radius(2.0 * opts.target_edge_length) {
        build_mesh(coords, tris);
        label_features(edits);
        build_feature_lines();
    }

    // Starts from a prepared input, with its features exactly as given.
    explicit remesher(const remesher_options& opts, const prepared_input& in)
        : m_opts(opts),
          m_features_only(false),
          m_feature_threshold(std::cos(opts.feature_angle * pi / 180.0)),
          m_coplanar_threshold(std::cos(std::min(kCoplanarAngle, opts.feature_angle * pi / 180.0))),
          m_closest_point_search_radius(2.0 * opts.target_edge_length) {
        build_mesh(in.coords, in.tris);
        const int n = int(in.coords.size() / 3);
        auto valid = [n](int a, int b) { return a >= 0 && b >= 0 && a < n && b < n && a != b; };
        // boundary edges are always features
        for (auto& kv : m_mesh.triangles())
            for (int i = 0; i < 3; i++) {
                vertex* a = kv.second->vtx(i);
                vertex* b = kv.second->vtx((i + 1) % 3);
                if (!m_mesh.tri_for_edge(b, a))
                    m_mesh.mark_as_feature(a, b);
            }
        for (size_t i = 0; i + 1 < in.features.size(); i += 2) {
            if (!valid(in.features[i], in.features[i + 1]))
                throw std::invalid_argument("remesh: a prepared feature edge references a vertex index out of range");
            vertex* a = m_mesh.find_vertex(in.features[i]);
            vertex* b = m_mesh.find_vertex(in.features[i + 1]);
            if (a && b && (m_mesh.tri_for_edge(a, b) || m_mesh.tri_for_edge(b, a)))
                m_mesh.mark_as_feature(a, b);
        }
        for (size_t i = 0; i + 1 < in.added.size(); i += 2)
            if (valid(in.added[i], in.added[i + 1]))
                m_forced.insert({std::min(in.added[i], in.added[i + 1]), std::max(in.added[i], in.added[i + 1])});
        for (size_t i = 0; i + 1 < in.crease_edges.size() && 3 * (i + 2) <= in.crease_sides.size(); i += 2) {
            const double* s = &in.crease_sides[3 * i];
            m_crease_normals[{in.crease_edges[i], in.crease_edges[i + 1]}] = {vec3d(s[0], s[1], s[2]),
                                                                              vec3d(s[3], s[4], s[5])};
        }
        build_feature_lines();
    }

    // The features as found.
    template <class Out>
    void export_selection(Out& out) const {
        out.features.clear();
        for (const auto& [a, b] : feature_edges())
            out.features.insert(out.features.end(), {a, b});
        out.added.clear();
        for (const auto& [a, b] : m_forced)
            out.added.insert(out.added.end(), {a, b});
        out.crease_edges.clear();
        out.crease_sides.clear();
        for (const auto& [e, sides] : m_crease_normals) {
            out.crease_edges.insert(out.crease_edges.end(), {e.first, e.second});
            for (const vec3d* v : {&sides.first, &sides.second})
                out.crease_sides.insert(out.crease_sides.end(), {(*v)[0], (*v)[1], (*v)[2]});
        }
    }

    void run() {
        if (m_opts.presplit)
            split_long_edges();
        for (int i = 0; i < m_opts.iterations; i++) {
            if (m_opts.progress)
                m_opts.progress(i + 1, m_opts.iterations);
            find_line_ends();
            update_edges();
            if (m_opts.collapse_valence5_pairs)
                collapse_valence5_pairs();
            if (m_opts.flip_for_angles)
                flip_for_angles();
            // last, so the angle flips don't undo it within the iteration
            if (m_opts.balance_valence)
                balance_valence();
            // after balancing, which can leave a vertex with valence 3 or 4;
            // repeated, since removing a vertex of either kind lowers its
            // neighbours' valences and can leave one with valence 3 or 4
            for (int pass = 0; pass < 10; pass++) {
                const int removed4 = m_opts.remove_valence4 ? remove_valence4_vertices() : 0;
                const int removed3 = m_opts.remove_valence3 ? remove_valence3_vertices() : 0;
                if (removed4 + removed3 == 0)
                    break;
            }
            if (m_opts.improve_feature_fans)
                for (int pass = 0; pass < 10; pass++)
                    if (improve_feature_fans() == 0)
                        break;
            if (m_opts.align_diagonals)
                align_diagonals();
            // last, so every vertex the connectivity passes above added or
            // reconnected is relaxed before the next iteration (and output)
            smooth();
            smooth();
        }
    }

    // Before the first smoothing, splits edges longer than kSplitRatio
    // times the target size until none is left or a pass splits nothing:
    // next to triangles much larger than the target, a vertex's smoothing
    // target is several edge lengths away and the move can fold the
    // surface. Each pass halves every long edge once, flipping as the main
    // pass does (valence flips before each split, then angle flips), so the
    // halving doesn't leave fans of slivers.
    void split_long_edges() {
        constexpr int kMaxPasses = 64;
        for (int pass = 0; pass < kMaxPasses; pass++) {
            std::vector<edge> edge_list;
            for (auto& kv : m_mesh.triangles()) {
                const triangle* tri = kv.second;
                for (int j = 0; j < 3; j++) {
                    const int id0 = tri->vtx(j)->id(), id1 = tri->vtx((j + 1) % 3)->id();
                    // each interior edge once; boundary edges have no twin
                    if (id0 < id1 || !m_mesh.tri_for_edge(tri->vtx((j + 1) % 3), tri->vtx(j)))
                        edge_list.push_back(edge(id0, id1));
                }
            }
            int splits = 0;
            for (const edge& e : edge_list) {
                vertex* a = m_mesh.find_vertex(e.first);
                vertex* b = m_mesh.find_vertex(e.second);
                if (!a || !b)
                    continue;
                triangle* t0 = m_mesh.tri_for_edge(a, b);
                triangle* t1 = m_mesh.tri_for_edge(b, a);
                if (!t0 && !t1)
                    continue;
                if (!t0 || !t1) {
                    if (!m_opts.remesh_boundaries)
                        continue;
                    if (!t0) {  // so that t0 = (a,b,c)
                        std::swap(a, b);
                        std::swap(t0, t1);
                    }
                } else if (try_flip(a, b, t0, t1)) {
                    continue;
                }
                const double limit = kSplitRatio * target_size((a->pos() + b->pos()) / 2.0);
                if ((a->pos() - b->pos()).length_squared() > limit * limit && try_split(a, b, t0, t1))
                    splits++;
            }
            if (m_opts.flip_for_angles)
                flip_for_angles();
            if (splits == 0)
                break;
        }
    }

    void get_mesh(std::vector<double>& coords, std::vector<int>& tris, std::vector<int>* features = nullptr) const {
        m_mesh.get_mesh(coords, tris, features);
    }

    // the feature edges, as pairs of vertex ids (before run(), these are
    // indices into the coords given to the constructor), each once
    std::vector<std::pair<int, int>> feature_edges() const {
        std::vector<std::pair<int, int>> out;
        for (auto& kv : m_mesh.triangles()) {
            const triangle* t = kv.second;
            for (int i = 0; i < 3; i++) {
                const vertex* a = t->vtx(i);
                const vertex* b = t->vtx((i + 1) % 3);
                if (m_mesh.edge_is_feature(a, b) && (a->id() < b->id() || !m_mesh.tri_for_edge(b, a)))
                    out.emplace_back(a->id(), b->id());
            }
        }
        return out;
    }

private:
    // target edge length at pos: uniform, or smaller where the input curves
    // sharply (see sizing_field)
    double target_size(const vec3d& pos) const {
        return m_sizing(pos);
    }

    // Closest point on the input to p, for a point near vertex `from`
    // (e.g. `from` moved, or the midpoint of an edge at `from`).
    //
    // With tracked projection, the search walks the input surface from the
    // triangle `from` lies on, bounded by p's distance to `from` (see
    // input_surface::closest), so it stays on the stretch of surface the
    // vertex is on; tri is set to the triangle the result lies on.
    //
    // Otherwise the nearest point anywhere within reach is used. On a thin
    // wall that can be on the opposite side, which would pull the two sides
    // together, so ok is set false if the closest point lies on input
    // surface facing the other way from ref (the normal of the remeshed
    // surface around the point) and callers keep the vertex where it is.
    vec3d project(const vec3d& p, const vertex* from, const vec3d& ref, bool& ok, int& tri) const {
        if (m_opts.tracked_projection && (tri = home(from)) >= 0) {
            ok = true;
            return m_surface.closest(p, tri, from->pos());
        }
        tri = -1;
        vec3d nrm;
        const vec3d out = m_proj(p, m_closest_point_search_radius, nrm);
        ok = ref.length_squared() == 0.0 || nrm.dot(ref) > 0.0;
        return out;
    }

    // Records that vertex id lies on input triangle tri. Grows the table
    // as needed, which threads working at once must not do (see
    // update_edges(), which sizes it in advance).
    void set_home_tri(int id, int tri) {
        if (size_t(id) >= m_home.size())
            m_home.resize(size_t(id) + 1, -1);
        m_home[size_t(id)] = tri;
    }

    // the input triangle vertex v lies on, or -1 if not known
    int home(const vertex* v) const {
        const size_t id = size_t(v->id());
        return id < m_home.size() ? m_home[id] : -1;
    }

    // Records the input triangle under v, just placed at its current
    // position (already on the input), starting from triangle near_tri,
    // which contains origin.
    void set_home(const vertex* v, int near_tri, const vec3d& origin) {
        if (!m_opts.tracked_projection || near_tri < 0)
            return;
        m_surface.closest(v->pos(), near_tri, origin);
        set_home_tri(v->id(), near_tri);
    }

    void build_mesh(const std::vector<double>& coords, const std::vector<int>& tris) {
        std::vector<vertex*> vtx;
        std::vector<vec3d> vtxpos;
        for (size_t i = 0; i + 2 < coords.size(); i += 3) {
            const vec3d pos(coords[i + 0], coords[i + 1], coords[i + 2]);
            vtxpos.push_back(pos);
            vtx.push_back(m_mesh.add_vertex(pos));
        }

        const int nverts = static_cast<int>(vtx.size());
        for (int id : tris) {
            if (id < 0 || id >= nverts)
                throw std::invalid_argument("remesh: triangle references a vertex index out of range");
        }

        if (!m_features_only) {
            m_proj.initialize(vtxpos, tris);
            m_curvature.build(vtxpos, tris, m_feature_threshold);
        }
        // feature detection uses the local target size too
        m_sizing.build(vtxpos, tris, m_opts.target_edge_length, m_opts.curvature_angle * pi / 180.0,
                       m_feature_threshold, m_opts.max_refinement);
        m_surface.build(vtxpos, tris);
        for (int i = 0; i < nverts; i++) {
            const int t = m_surface.triangle_of_vertex(i);
            if (t >= 0)
                set_home_tri(vtx[size_t(i)]->id(), t);
        }

        // triangles that would make the mesh non-manifold are dropped
        for (size_t i = 0; i + 2 < tris.size(); i += 3)
            m_mesh.add_triangle(vtx[tris[i + 0]], vtx[tris[i + 1]], vtx[tris[i + 2]]);
    }

    // Marks boundary edges, and edges whose dihedral angle exceeds the
    // feature threshold, as features, except creases on thin triangles that
    // the output cannot resolve and short crease fragments (see
    // remesher_options::feature_strip_width and min_feature_length). The
    // user's edits override that: removed edges are never creases, added
    // ones always are, and the filters leave them alone.
    void label_features(const feature_edits& edits) {
        using key = std::pair<int, int>;
        auto key_of = [](int a, int b) { return key(std::min(a, b), std::max(a, b)); };
        std::set<key> removed, forced;
        for (size_t i = 0; i + 1 < edits.removed.size(); i += 2)
            removed.insert(key_of(edits.removed[i], edits.removed[i + 1]));
        for (size_t i = 0; i + 1 < edits.added.size(); i += 2)
            forced.insert(key_of(edits.added[i], edits.added[i + 1]));

        struct crease {
            vertex *a, *b;
            triangle *t, *n;  // t holds a->b, n holds b->a
            double cos;       // cosine of the dihedral angle
        };
        std::vector<crease> creases;
        for (auto& kv : m_mesh.triangles()) {
            triangle* t = kv.second;
            for (int i = 0; i < 3; i++) {
                vertex* a = t->vtx(i);
                vertex* b = t->vtx((i + 1) % 3);
                triangle* n = m_mesh.tri_for_edge(b, a);
                if (!n) {
                    m_mesh.mark_as_feature(a, b);
                    continue;
                }
                if (a->id() > b->id())
                    continue;  // each interior edge once
                if (removed.count(key_of(a->id(), b->id())) || forced.count(key_of(a->id(), b->id())))
                    continue;  // decided by the user
                if (!m_opts.detect_features)
                    continue;
                // past triangles with no area, which have no normal
                const vec3d nt = normal_past(t, a, b), nn = normal_past(n, a, b);
                if (nt.length_squared() == 0.0 || nn.length_squared() == 0.0)
                    continue;
                const double c = nt.dot(nn);
                if (c < m_feature_threshold)
                    creases.push_back({a, b, t, n, c});
            }
        }

        std::vector<char> keep(creases.size());
        std::vector<std::pair<vec3d, vec3d>> sides(creases.size());
        std::vector<std::vector<key>> reached(creases.size());  // creases within w
        for (size_t i = 0; i < creases.size(); i++) {
            const crease& e = creases[i];
            sides[i] = {unit_normal(e.t), unit_normal(e.n)};
            keep[i] = keep_crease(e.a, e.b, e.t, e.n, e.cos, sides[i].first, sides[i].second, &reached[i]);
        }

        // A closed loop of creases with no junction or line end on it (the
        // rim of a hole, say) is kept whole: removing a loop changes what
        // the mesh is, so only the user may (removed_features). Not the
        // three edges of a single triangle, though: those are judged edge
        // by edge like any other creases. Nor a loop the strip filter
        // dropped every crease of: the rule only fills the gaps in a loop
        // the filter kept part of. Nor a loop running beside a kept
        // crease: of two lines closer than the strip width, one is kept.
        // Loops go sharpest first (by mean dihedral cosine), so of two
        // close loops the sharper is the one kept; a loop is skipped if a
        // crease the strip filter dropped from it is within the strip width
        // of a kept crease not on the loop, or of a crease on the loop that
        // it shares no vertex with (the loop is narrower than the strip
        // width there, like a step lower than it).
        {
            std::map<key, size_t> index_of;
            for (size_t i = 0; i < creases.size(); i++)
                index_of[key_of(creases[i].a->id(), creases[i].b->id())] = i;
            std::vector<std::vector<size_t>> loops;
            std::map<int, std::vector<size_t>> at;  // vertex id -> creases
            for (size_t i = 0; i < creases.size(); i++) {
                at[creases[i].a->id()].push_back(i);
                at[creases[i].b->id()].push_back(i);
            }
            std::vector<char> seen(creases.size(), 0);
            for (size_t first = 0; first < creases.size(); first++) {
                if (seen[first])
                    continue;
                std::vector<size_t> loop = {first};
                seen[first] = 1;
                const vertex* start = creases[first].a;
                const vertex* cur = creases[first].b;
                size_t prev = first;
                bool closed = false;
                while (true) {
                    if (cur == start) {
                        closed = true;
                        break;
                    }
                    const std::vector<size_t>& here = at[cur->id()];
                    if (here.size() != 2 || boundary_degree(cur) != 0)
                        break;
                    const size_t next = here[0] == prev ? here[1] : here[0];
                    if (seen[next])
                        break;
                    seen[next] = 1;
                    loop.push_back(next);
                    cur = creases[next].a == cur ? creases[next].b : creases[next].a;
                    prev = next;
                }
                if (!closed || at[start->id()].size() != 2 || boundary_degree(start) != 0)
                    continue;
                if (loop.size() == 3 && is_triangle_loop(creases[loop[0]].a, creases[loop[0]].b,
                                                         creases[loop[1]].a == creases[loop[0]].a ||
                                                                 creases[loop[1]].a == creases[loop[0]].b
                                                             ? creases[loop[1]].b
                                                             : creases[loop[1]].a))
                    continue;
                loops.push_back(std::move(loop));
            }
            std::vector<std::pair<double, size_t>> order;
            for (size_t l = 0; l < loops.size(); l++) {
                double sum = 0.0;
                for (size_t i : loops[l]) sum += creases[i].cos;
                order.emplace_back(sum / double(loops[l].size()), l);
            }
            std::sort(order.begin(), order.end());
            for (const auto& [mean_cos, l] : order) {
                const std::vector<size_t>& loop = loops[l];
                const std::set<size_t> members(loop.begin(), loop.end());
                // a loop the strip filter dropped whole is too small or
                // too flat for the output; it only fills in loops it kept
                // part of
                if (std::none_of(loop.begin(), loop.end(), [&](size_t i) { return keep[i] != 0; }))
                    continue;
                bool beside_kept = false;
                for (size_t i : loop) {
                    if (keep[i])
                        continue;
                    for (const key& k : reached[i]) {
                        auto it = index_of.find(k);
                        if (it == index_of.end())
                            continue;
                        const size_t j = it->second;
                        if (members.count(j)) {
                            // the loop is narrower than the strip width
                            const crease &x = creases[i], &y = creases[j];
                            if (x.a != y.a && x.a != y.b && x.b != y.a && x.b != y.b)
                                beside_kept = true;
                        } else if (keep[j]) {
                            beside_kept = true;
                        }
                    }
                }
                if (beside_kept)
                    continue;
                for (size_t i : loop) {
                    if (!keep[i])
                        sides[i] = {unit_normal(creases[i].t), unit_normal(creases[i].n)};
                    keep[i] = true;
                }
            }
        }

        std::vector<std::pair<vertex*, vertex*>> kept;
        for (size_t i = 0; i < creases.size(); i++) {
            if (!keep[i])
                continue;
            kept.emplace_back(creases[i].a, creases[i].b);
            m_crease_normals[{creases[i].a->id(), creases[i].b->id()}] = sides[i];
        }
        // the user's additions: interior edges of the mesh
        for (const key& k : forced) {
            vertex* a = m_mesh.find_vertex(k.first);
            vertex* b = m_mesh.find_vertex(k.second);
            if (a && b && m_mesh.tri_for_edge(a, b) && m_mesh.tri_for_edge(b, a))
                kept.emplace_back(a, b);
        }
        drop_closed_low_quality_triangles(kept, forced);
        if (m_opts.min_feature_length > 0.0)
            drop_short_creases(kept, forced);
        for (auto& e : kept)
            m_mesh.mark_as_feature(e.first, e.second);
        m_forced = std::move(forced);
    }

    // Keeps low-quality triangles (smallest angle below kLowQualityAngle)
    // from having all three edges as features: for each one that does, the
    // crease (in creases; not a boundary, not in keep, the user's
    // additions) opposite the corner with the fewest other feature edges is
    // dropped, so the line through that corner stays connected. Thinnest
    // triangles first. Triangles whose three feature edges are all
    // boundaries or the user's keep all three.
    void drop_closed_low_quality_triangles(std::vector<std::pair<vertex*, vertex*>>& creases,
                                           const std::set<std::pair<int, int>>& keep) const {
        using key = std::pair<int, int>;
        auto key_of = [](const vertex* a, const vertex* b) {
            return key(std::min(a->id(), b->id()), std::max(a->id(), b->id()));
        };
        std::set<key> alive;
        for (auto& e : creases) alive.insert(key_of(e.first, e.second));
        auto is_boundary = [&](const vertex* a, const vertex* b) {
            return !m_mesh.tri_for_edge(a, b) || !m_mesh.tri_for_edge(b, a);
        };
        auto is_feature = [&](const vertex* a, const vertex* b) {
            return is_boundary(a, b) || alive.count(key_of(a, b)) != 0;
        };
        // feature edges at v other than to u and w
        auto others = [&](const vertex* v, const vertex* u, const vertex* w) {
            std::set<const vertex*> seen;
            int n = 0;
            for (const triangle* t : v->triangles())
                for (int k = 0; k < 3; k++) {
                    const vertex* x = t->vtx(k);
                    if (x == v || x == u || x == w || !seen.insert(x).second)
                        continue;
                    n += is_feature(v, x) ? 1 : 0;
                }
            return n;
        };

        std::vector<std::pair<double, const triangle*>> thin;
        for (auto& kv : m_mesh.triangles()) {
            const double m = min_component(kv.second->angles());
            if (m < kLowQualityAngle)
                thin.emplace_back(m, kv.second);
        }
        std::sort(thin.begin(), thin.end(), [](const auto& x, const auto& y) {
            return x.first < y.first || (x.first == y.first && x.second->id() < y.second->id());
        });
        for (const auto& [angle, t] : thin) {
            const vertex* v[3] = {t->vtx(0), t->vtx(1), t->vtx(2)};
            if (!is_feature(v[0], v[1]) || !is_feature(v[1], v[2]) || !is_feature(v[2], v[0]))
                continue;
            int best = -1, best_others = 0;
            for (int k = 0; k < 3; k++) {
                // the edge opposite corner k
                const vertex *u = v[(k + 1) % 3], *w = v[(k + 2) % 3];
                const key e = key_of(u, w);
                if (is_boundary(u, w) || keep.count(e) || !alive.count(e))
                    continue;
                const int n = others(v[k], u, w);
                if (best < 0 || n < best_others) {
                    best = k;
                    best_others = n;
                }
            }
            if (best >= 0)
                alive.erase(key_of(v[(best + 1) % 3], v[(best + 2) % 3]));
        }
        std::vector<std::pair<vertex*, vertex*>> out;
        for (auto& e : creases)
            if (alive.count(key_of(e.first, e.second)))
                out.push_back(e);
        creases.swap(out);
    }

    // whether a, b and c are the corners of one triangle of the mesh
    bool is_triangle_loop(const vertex* a, const vertex* b, const vertex* c) const {
        const triangle* t = m_mesh.tri_for_edge(a, b);
        const triangle* u = m_mesh.tri_for_edge(b, a);
        return (t && t->has_vertex(c)) || (u && u->has_vertex(c));
    }

    // the number of boundary edges at v, each found in its only triangle
    int boundary_degree(const vertex* v) const {
        int d = 0;
        for (const triangle* t : v->triangles()) {
            const vertex* u = t->next(v);  // t holds v->u and p->v
            const vertex* p = t->next(u);
            d += m_mesh.tri_for_edge(u, v) ? 0 : 1;
            d += m_mesh.tri_for_edge(v, p) ? 0 : 1;
        }
        return d;
    }

    static vec3d unit_normal(const triangle* t) {
        vec3d n = t->normal();
        n.normalize();
        return n;
    }

    // The unit normal of t; if t has no area, that of the first triangle
    // with area reached by crossing such triangles as walk_across() does,
    // entering t by edge (x, y) and leaving through the longer of its other
    // two edges. Zero if there is none (a boundary, or only triangles with
    // no area).
    vec3d normal_past(const triangle* t, const vertex* x, const vertex* y) const {
        constexpr int kMaxSteps = 64;
        for (int step = 0; step < kMaxSteps && t; step++) {
            vec3d n = t->normal();
            if (n.normalize() > 0.0)
                return n;
            const vertex* z = t->other(x, y);
            const bool xz = (z->pos() - x->pos()).length_squared() >= (z->pos() - y->pos()).length_squared();
            const vertex* u = xz ? x : z;
            const vertex* v = xz ? z : y;
            t = across(t, u, v);
            x = u;
            y = v;
        }
        return vec3d(0.0, 0.0, 0.0);
    }

    // the triangle across edge (x, y) of t, or nullptr on a boundary
    triangle* across(const triangle* t, const vertex* x, const vertex* y) const {
        return t->next(x) == y ? m_mesh.tri_for_edge(y, x) : m_mesh.tri_for_edge(x, y);
    }

    // Unit vector in the plane of a triangle, perpendicular to its edge
    // (u, v) and pointing towards its third vertex o; zero if the triangle
    // has no area.
    static vec3d inward(const vertex* u, const vertex* v, const vertex* o) {
        vec3d e = v->pos() - u->pos();
        if (e.normalize() <= 0.0)
            return vec3d(0.0, 0.0, 0.0);
        vec3d m = o->pos() - u->pos();
        m = m - e * m.dot(e);
        if (m.normalize() <= 0.0)
            return vec3d(0.0, 0.0, 0.0);
        return m;
    }

    // The surface on one side of crease (a, b), found by walking a
    // straight line across the surface (unfolded over each edge crossed)
    // from the point at fraction f along the crease, perpendicular to it,
    // into triangle t, for a distance w. A triangle with no area has no
    // width, so the walk crosses it through its longest other edge without
    // moving.
    struct strip_side {
        vec3d normal;            // of the triangle the walk ends in
        bool boundary = false;   // the walk ran into a boundary
        // the sharpest edge crossed: its dihedral cosine and (min, max) ids
        double min_cos = 2.0;
        std::pair<int, int> min_key{-1, -1};
        vec3d start_dir;  // the direction the walk set off in
    };
    strip_side walk_across(const triangle* t, const vertex* a, const vertex* b, double f, double w) const {
        constexpr int kMaxSteps = 64;
        // a triangle the line crosses in less than this fraction of w does
        // not end the walk, so the normal used is never a sliver's
        constexpr double kMinChord = 0.1;
        strip_side s;
        const vertex *x = a, *y = b;  // the edge of t the walk entered by
        vec3d p = a->pos() + (b->pos() - a->pos()) * f;
        vec3d d = inward(x, y, t->other(x, y));
        s.start_dir = d;
        double travelled = 0.0;
        for (int step = 0; step < kMaxSteps; step++) {
            const vertex* z = t->other(x, y);
            // where the line leaves t: through (x, z) or (z, y)
            const vertex *eu = nullptr, *ev = nullptr;
            double chord = std::numeric_limits<double>::infinity();
            const vertex* edges[2][3] = {{x, z, y}, {z, y, x}};  // edge, opposite vertex
            for (auto& e : edges) {
                const vec3d m = inward(e[0], e[1], e[2]);
                const double rate = -d.dot(m);
                if (rate <= 0.0)
                    continue;
                const double dist = std::max(0.0, (p - e[0]->pos()).dot(m));
                if (dist / rate < chord) {
                    chord = dist / rate;
                    eu = e[0];
                    ev = e[1];
                }
            }
            if (!eu) {  // no area: leave through the longer other edge
                const bool xz = (z->pos() - x->pos()).length_squared() >= (z->pos() - y->pos()).length_squared();
                eu = xz ? x : z;
                ev = xz ? z : y;
                chord = 0.0;
            }
            if (travelled + chord >= w && chord >= kMinChord * w)
                break;
            const triangle* next = across(t, eu, ev);
            if (!next) {
                s.boundary = true;
                return s;
            }
            if (travelled + chord >= 2.0 * w)
                break;  // past w with only slivers; stop in the last one
            const double c = unit_normal(t).dot(unit_normal(next));
            const std::pair<int, int> key(std::min(eu->id(), ev->id()), std::max(eu->id(), ev->id()));
            if (std::make_pair(c, key) < std::make_pair(s.min_cos, s.min_key)) {
                s.min_cos = c;
                s.min_key = key;
            }
            // move to the exit edge and carry the direction over it
            vec3d e = ev->pos() - eu->pos();
            if (std::isfinite(chord) && chord > 0.0) {
                p = p + d * chord;
            } else if (e.length_squared() > 0.0) {
                const double r = std::clamp((p - eu->pos()).dot(e) / e.length_squared(), 0.0, 1.0);
                p = eu->pos() + e * r;
            }
            travelled += chord;
            e.normalize();
            const vec3d m = inward(eu, ev, next->other(eu, ev));
            if (m.length_squared() > 0.0) {
                const double along = d.dot(e);
                d = e * along + m * std::sqrt(std::max(0.0, 1.0 - along * along));
            }
            t = next;
            x = eu;
            y = ev;
        }
        s.normal = unit_normal(t);
        return s;
    }

    // Whether candidate crease (a, b), between triangles t and n with
    // dihedral cosine c, stays a feature (see feature_strip_width). If so,
    // nt and nn are set to the normals of the surface on either side.
    //
    // The surface w across the crease on either side decides: if it turns
    // by less than the feature angle, the crease is a fold too narrow for
    // the output (often made by a needle, sliver or cap) and is dropped.
    // Otherwise the crease is kept only if it is the sharpest edge crossed
    // on the way, so two creases closer than w become one line. Lines are
    // only too close if they are so along the whole crease: it is tested
    // from points near both ends and the middle, and kept if any passes
    // (two lines that meet at a shallow angle are close only near where
    // they meet).
    //
    // reached, if given, receives the sharpest edge each walk crossed when
    // that edge is itself sharper than the feature angle: the creases
    // within w of this one.
    bool keep_crease(const vertex* a, const vertex* b, const triangle* t, const triangle* n, double c,
                     vec3d& nt, vec3d& nn, std::vector<std::pair<int, int>>* reached = nullptr) const {
        if (!(m_opts.feature_strip_width > 0.0))
            return true;
        const double w = m_opts.feature_strip_width * target_size((a->pos() + b->pos()) * 0.5);
        const std::pair<int, int> key(std::min(a->id(), b->id()), std::max(a->id(), b->id()));
        bool kept = false;
        for (double f : {0.5, 0.1, 0.9}) {
            const strip_side st = walk_across(t, a, b, f, w), sn = walk_across(n, a, b, f, w);
            if (reached)
                for (const strip_side* s : {&st, &sn})
                    if (s->min_cos < m_feature_threshold)
                        reached->push_back(s->min_key);
            if (kept)
                continue;
            // a crease within w of a boundary: the boundary is the line kept
            if (st.boundary || sn.boundary)
                continue;
            if (st.normal.dot(sn.normal) >= m_feature_threshold)
                continue;
            if (sharpest(c, key, st) && sharpest(c, key, sn)) {
                nt = st.normal;
                nn = sn.normal;
                kept = true;
                if (!reached)
                    return true;
            }
        }
        return kept;
    }

    // Whether a crease with dihedral cosine c and vertex ids key is sharper
    // than the sharpest edge its walk s crossed. Equally sharp creases are
    // common (a narrow face between two right angles); the tie goes by the
    // direction from one to the other against a fixed direction, so along a
    // strip the same side wins every time instead of alternating.
    static bool sharpest(double c, const std::pair<int, int>& key, const strip_side& s) {
        constexpr double kTie = 1e-6;
        if (c < s.min_cos - kTie)
            return true;
        if (c > s.min_cos + kTie)
            return false;
        const double side = s.start_dir.dot(vec3d(0.5773502691896258, 0.5773502691896258, 0.5773502691896258) +
                                            vec3d(0.0001, 0.00037, -0.00023));
        if (std::abs(side) > kTie)
            return side < 0.0;
        return key < s.min_key;
    }

    // Removes from creases (edges as vertex pairs; boundaries are not in it)
    // what is shorter than min_feature_length times the local target: whole
    // groups of connected creases that contain no loop, touch no boundary
    // and fit in a box with a diagonal that short, and chains that end in a
    // free end. Loops are never removed. Removing a spur can turn a junction
    // into a free end or a chain point, so this repeats until nothing
    // changes.
    // Edges in keep (vertex id pairs, smaller first) are never removed, nor
    // is any chain or group that contains one.
    void drop_short_creases(std::vector<std::pair<vertex*, vertex*>>& creases,
                            const std::set<std::pair<int, int>>& keep) const {
        using key = std::pair<int, int>;
        auto edge_key = [](const vertex* a, const vertex* b) {
            return key(std::min(a->id(), b->id()), std::max(a->id(), b->id()));
        };
        std::set<key> alive;
        std::map<int, std::vector<vertex*>> nbrs;  // along crease edges
        for (auto& e : creases) {
            alive.insert(edge_key(e.first, e.second));
            nbrs[e.first->id()].push_back(e.second);
            nbrs[e.second->id()].push_back(e.first);
        }
        // the number of feature edges (creases still alive, and boundaries) at v
        auto degree = [&](const vertex* v) {
            int d = boundary_degree(v);
            for (const vertex* u : nbrs[v->id()])
                d += alive.count(edge_key(v, u)) ? 1 : 0;
            return d;
        };
        auto next_alive = [&](const vertex* v, const vertex* prev) -> vertex* {
            for (vertex* u : nbrs[v->id()])
                if (u != prev && alive.count(edge_key(v, u)))
                    return u;
            return nullptr;
        };

        // connected groups, by size
        {
            std::set<int> visited;
            for (auto& kv : nbrs) {
                if (visited.count(kv.first))
                    continue;
                std::vector<int> stack = {kv.first}, members;
                visited.insert(kv.first);
                vec3d lo = m_mesh.find_vertex(kv.first)->pos(), hi = lo;
                bool touches_boundary = false;
                while (!stack.empty()) {
                    const int id = stack.back();
                    stack.pop_back();
                    members.push_back(id);
                    const vertex* v = m_mesh.find_vertex(id);
                    touches_boundary |= boundary_degree(v) > 0;
                    for (int k = 0; k < 3; k++) {
                        lo[k] = std::min(lo[k], v->pos()[k]);
                        hi[k] = std::max(hi[k], v->pos()[k]);
                    }
                    for (const vertex* u : nbrs[id])
                        if (visited.insert(u->id()).second)
                            stack.push_back(u->id());
                }
                bool kept_by_user = false;
                size_t ends = 0;  // twice the number of edges
                for (int id : members) {
                    ends += nbrs[id].size();
                    for (const vertex* u : nbrs[id])
                        kept_by_user |= keep.count(edge_key(m_mesh.find_vertex(id), u)) > 0;
                }
                // a group with as many edges as vertices contains a loop,
                // unless it is just the three edges of one triangle
                const bool triangle = members.size() == 3 && ends == 6 &&
                                      is_triangle_loop(m_mesh.find_vertex(members[0]), m_mesh.find_vertex(members[1]),
                                                       m_mesh.find_vertex(members[2]));
                const bool has_loop = ends / 2 >= members.size() && !triangle;
                if (touches_boundary || kept_by_user || has_loop ||
                    (hi - lo).length() >= m_opts.min_feature_length * target_size(m_mesh.find_vertex(kv.first)->pos()))
                    continue;
                for (int id : members)
                    for (const vertex* u : nbrs[id])
                        alive.erase(edge_key(m_mesh.find_vertex(id), u));
            }
        }

        for (int pass = 0; pass < 100; pass++) {
            bool changed = false;
            for (auto& kv : nbrs) {
                vertex* start = m_mesh.find_vertex(kv.first);
                // a free end starts a spur; a chain point may be on a loop
                const int d0 = degree(start);
                if (d0 != 1 && d0 != 2)
                    continue;
                vertex* first = next_alive(start, nullptr);
                if (!first)
                    continue;
                std::vector<key> chain = {edge_key(start, first)};
                double length = (first->pos() - start->pos()).length();
                vertex *prev = start, *cur = first;
                bool closed = false;
                while (true) {
                    if (cur == start) {
                        closed = true;
                        break;
                    }
                    const int d = degree(cur);
                    if (d != 2)
                        break;
                    vertex* next = next_alive(cur, prev);
                    if (!next)
                        break;  // continues along a boundary
                    chain.push_back(edge_key(cur, next));
                    length += (next->pos() - cur->pos()).length();
                    prev = cur;
                    cur = next;
                }
                // only chains with a free end: from a chain point a walk in
                // one direction measures part of a longer line, and closed
                // loops are never removed
                if (d0 != 1 || closed)
                    continue;
                if (length >= m_opts.min_feature_length * target_size(start->pos()))
                    continue;
                if (std::any_of(chain.begin(), chain.end(), [&](const key& k) { return keep.count(k) > 0; }))
                    continue;
                for (const key& k : chain)
                    alive.erase(k);
                changed = true;
            }
            if (!changed)
                break;
        }

        std::vector<std::pair<vertex*, vertex*>> out;
        for (auto& e : creases)
            if (alive.count(edge_key(e.first, e.second)))
                out.push_back(e);
        creases.swap(out);
    }

    // Records the feature edges found by label_features() as the reference
    // feature lines. Must run before any vertex moves.
    void build_feature_lines() {
        std::vector<feature_lines::segment> segments;
        for (auto& kv : m_mesh.triangles()) {
            const triangle* t = kv.second;
            for (int i = 0; i < 3; i++) {
                const vertex* a = t->vtx(i);
                const vertex* b = t->vtx((i + 1) % 3);
                const triangle* twin = m_mesh.tri_for_edge(b, a);
                // each interior edge once; boundary edges have no twin
                if (!m_mesh.edge_is_feature(a, b) || (a->id() > b->id() && twin))
                    continue;
                vec3d n0 = t->normal(), n1(0.0, 0.0, 0.0);
                n0.normalize();
                if (twin) {
                    // a crease's sides as label_features() judged them,
                    // past any thin triangles, whose normals mean little
                    auto it = m_crease_normals.find({a->id(), b->id()});
                    auto rev = m_crease_normals.find({b->id(), a->id()});
                    if (it != m_crease_normals.end()) {
                        n0 = it->second.first;
                        n1 = it->second.second;
                    } else if (rev != m_crease_normals.end()) {
                        n0 = rev->second.second;
                        n1 = rev->second.first;
                    } else {
                        n1 = twin->normal();
                        n1.normalize();
                    }
                }
                segments.push_back({a->pos(), b->pos(), n0, n1});
            }
        }
        // cells about the size of the edges that get split, so a query
        // touches only a few of them
        m_feature_lines.build(std::move(segments), 2.0 * m_opts.target_edge_length);

        // Feature-features: the features of the feature-line network, found
        // the same way features of the surface are. A feature vertex is one
        // if it ends a feature line or joins three or more (not exactly two
        // feature edges), or if the line turns there by more than the
        // feature angle, the same threshold as the dihedral angle between
        // triangles. They stay fixed instead of sliding along the line.
        const double turn_limit = m_opts.feature_angle * pi / 180.0;
        for (auto& kv : m_mesh.vertices()) {
            const vertex* v = kv.second;
            if (!v->is_feature())
                continue;
            const std::vector<vertex*> n = feature_neighbours(v);
            bool ff = n.size() != 2;
            if (!ff) {
                vec3d in = v->pos() - n[0]->pos(), out = n[1]->pos() - v->pos();
                ff = in.normalize() <= 0.0 || out.normalize() <= 0.0 ||
                     std::acos(std::clamp(in.dot(out), -1.0, 1.0)) > turn_limit;
            }
            if (ff)
                m_feature_features.insert(v->id());
            if (n.size() >= 3)
                m_junctions.insert(v->id());
        }

        // Feature loops: closed chains of feature edges with no junction or
        // line end on them, like the rim of a hole or a closed boundary.
        // Coarsening may not take one below min_loop_vertices.
        std::unordered_set<int> visited;
        for (auto& kv : m_mesh.vertices()) {
            vertex* start = kv.second;
            if (!start->is_feature() || visited.count(start->id()))
                continue;
            std::vector<vertex*> n = feature_neighbours(start);
            if (n.size() != 2)
                continue;
            std::vector<int> chain = {start->id()};
            visited.insert(start->id());
            vertex *prev = start, *cur = n[0];
            bool closed = false;
            while (true) {
                if (cur == start) {
                    closed = true;
                    break;
                }
                if (visited.count(cur->id()))
                    break;
                n = feature_neighbours(cur);
                if (n.size() != 2)
                    break;
                chain.push_back(cur->id());
                visited.insert(cur->id());
                vertex* next = n[0] == prev ? n[1] : n[0];
                prev = cur;
                cur = next;
            }
            if (!closed)
                continue;
            for (int id : chain)
                m_loop_of[id] = int(m_loop_size.size());
            m_loop_size.push_back(int(chain.size()));
        }
    }

    // index of the feature loop v is on, or -1
    int loop_of(const vertex* v) const {
        auto it = m_loop_of.find(v->id());
        return it == m_loop_of.end() ? -1 : it->second;
    }

    // The vertices joined to v by feature edges.
    // True for line ends, junctions and sharp bends of the feature-line
    // network (see build_feature_lines()), and for any junction now.
    bool is_feature_feature(const vertex* v) const {
        return m_feature_features.count(v->id()) || is_junction(v);
    }

    // True if three or more feature edges meet at v, now or in the input.
    // Input junctions are kept by identity: merging nearby feature vertices
    // can drop one of a junction's feature edges without its corner going.
    bool is_junction(const vertex* v) const {
        return m_junctions.count(v->id()) || (v->is_feature() && feature_neighbours(v).size() >= 3);
    }

    std::vector<vertex*> feature_neighbours(const vertex* v) const {
        std::vector<vertex*> out;
        for (triangle* t : v->triangles()) {
            for (vertex* u : {t->next(v), t->next(t->next(v))}) {
                if (m_mesh.edge_is_feature(v, u) && std::find(out.begin(), out.end(), u) == out.end())
                    out.push_back(u);
            }
        }
        return out;
    }

    // Replaces the triangles in rmtri with those listed (as vertex
    // triples) in addtrivtx. If any new triangle cannot be added, the
    // mesh is restored to its original state and false is returned.
    bool update_mesh_guarded(const std::vector<triangle*>& rmtri, const std::vector<vertex*>& addtrivtx) {
        std::vector<vertex*> rmtrivtx;
        for (triangle* t : rmtri) {
            for (int i = 0; i < 3; i++)
                rmtrivtx.push_back(t->vtx(i));
            m_mesh.remove_triangle(t);
        }

        std::vector<triangle*> added;
        for (size_t i = 0; i < addtrivtx.size(); i += 3) {
            triangle* t = m_mesh.add_triangle(addtrivtx[i + 0], addtrivtx[i + 1], addtrivtx[i + 2]);
            if (!t) {
                for (triangle* a : added)
                    m_mesh.remove_triangle(a);
                for (size_t j = 0; j < rmtrivtx.size(); j += 3)
                    m_mesh.add_triangle(rmtrivtx[j + 0], rmtrivtx[j + 1], rmtrivtx[j + 2]);
                return false;
            }
            added.push_back(t);
        }
        return true;
    }

    // Weight of triangle t (area-weighted, centroid c) in a smoothing
    // average: its area relative to the target area there, so smoothing
    // evens out triangle sizes relative to the sizing field rather than
    // making them all the same size, which would fight a curvature-adapted
    // field (splits and collapses undoing smoothing every iteration).
    double smoothing_weight(const triangle* t, const vec3d& c) const {
        const double ts = target_size(c);
        return t->normal().length() / (ts * ts);
    }

    // Tangential smoothing: moves each non-feature vertex towards the
    // weighted average (see smoothing_weight) of the centroids of its
    // adjacent triangles,
    // but only within its tangent plane, then projects it back onto the
    // input surface. Dropping the normal component keeps vertices from
    // being pulled off the surface (and the projection from having to
    // pull them back, which can snap them onto sharp creases).
    void smooth() {
        // colour the vertices so that no two neighbours share a colour; the
        // vertices of one colour move at once, each seeing its neighbours
        // where they are, as one after another would
        int max_id = 0;
        for (auto& kv : m_mesh.vertices())
            max_id = std::max(max_id, kv.first);
        std::vector<int> colour(size_t(max_id) + 1, -1);
        std::vector<std::vector<vertex*>> groups;
        std::vector<char> taken;
        for (auto& kv : m_mesh.vertices()) {
            vertex* v = kv.second;
            taken.assign(groups.size() + 1, 0);
            for (const triangle* t : v->triangles())
                for (int k = 0; k < 3; k++) {
                    const int c = colour[size_t(t->vtx(k)->id())];
                    if (c >= 0)
                        taken[size_t(c)] = 1;
                }
            const int c = int(std::find(taken.begin(), taken.end(), 0) - taken.begin());
            colour[size_t(v->id())] = c;
            if (size_t(c) == groups.size())
                groups.emplace_back();
            groups[size_t(c)].push_back(v);
        }

        struct step {
            bool moved = false;
            vec3d to;
            int tri = -1;
        };
        std::vector<step> steps;
        for (const std::vector<vertex*>& group : groups) {
            steps.assign(group.size(), step{});
            parallel_for(group.size(), [&](size_t i) {
                const vertex* v = group[i];
                step& s = steps[i];
                s.moved = v->is_feature() ? slide_target(v, s.to) : smooth_target(v, s.to, s.tri);
            });
            for (size_t i = 0; i < group.size(); i++) {
                vertex* v = group[i];
                const step& s = steps[i];
                if (!s.moved)
                    continue;
                const vec3d was = v->pos();
                v->pos() = s.to;
                if (v->is_feature())
                    set_home(v, home(v), was);
                else if (s.tri >= 0)
                    set_home_tri(v->id(), s.tri);
            }
        }
    }

    // Line ends: feature vertices with exactly one feature edge, which is
    // not a boundary edge. They never move (see slide_target), so their
    // positions are collected once per iteration into cells of the target
    // edge length for near_line_end().
    void find_line_ends() {
        m_end_cells.clear();
        if (!m_opts.protect_feature_ends)
            return;
        m_end_cell = m_opts.target_edge_length;
        for (auto& kv : m_mesh.vertices()) {
            const vertex* v = kv.second;
            if (!v->is_feature())
                continue;
            const std::vector<vertex*> n = feature_neighbours(v);
            if (n.size() != 1 || !m_mesh.tri_for_edge(v, n[0]) || !m_mesh.tri_for_edge(n[0], v))
                continue;
            m_end_cells[end_cell_key(end_cell_of(v->pos()))].push_back(v->pos());
        }
    }

    std::array<std::int64_t, 3> end_cell_of(const vec3d& p) const {
        return {std::int64_t(std::floor(p[0] / m_end_cell)), std::int64_t(std::floor(p[1] / m_end_cell)),
                std::int64_t(std::floor(p[2] / m_end_cell))};
    }
    static std::int64_t end_cell_key(const std::array<std::int64_t, 3>& c) {
        return (c[0] & 0x1fffff) | ((c[1] & 0x1fffff) << 21) | ((c[2] & 0x1fffff) << 42);
    }

    // Whether p is within the local target edge length of a line end: the
    // zone where splits must not fold the surface (see
    // remesher_options::protect_feature_ends).
    bool near_line_end(const vec3d& p) const {
        if (m_end_cells.empty())
            return false;
        const double r = target_size(p);
        const std::int64_t reach = std::int64_t(std::ceil(r / m_end_cell));
        const std::array<std::int64_t, 3> c = end_cell_of(p);
        for (std::int64_t x = -reach; x <= reach; x++)
            for (std::int64_t y = -reach; y <= reach; y++)
                for (std::int64_t z = -reach; z <= reach; z++) {
                    auto it = m_end_cells.find(end_cell_key({c[0] + x, c[1] + y, c[2] + z}));
                    if (it == m_end_cells.end())
                        continue;
                    for (const vec3d& e : it->second)
                        if ((e - p).length_squared() < r * r)
                            return true;
                }
        return false;
    }

    // The smallest cosine between the normals of the triangles tris (vertex
    // triples) where two of them share an edge, and between each and the
    // mesh triangle across its other edges (not feature edges; not one in
    // replaced, the triangles tris stand in for). Vertex `moved` is taken
    // to be at `at`; it may be nullptr for a vertex not in the mesh yet.
    // 1 if there is no such pair.
    double min_fold_cos(const std::vector<const vertex*>& tris, const std::vector<const triangle*>& replaced,
                        const vertex* moved, const vec3d& at) const {
        auto pos = [&](const vertex* x) { return x == moved ? at : x->pos(); };
        const size_t n = tris.size() / 3;
        std::vector<vec3d> normals(n);
        for (size_t i = 0; i < n; i++) {
            normals[i] = triangle_normal(pos(tris[3 * i]), pos(tris[3 * i + 1]), pos(tris[3 * i + 2]));
            normals[i].normalize();
        }
        double worst = 1.0;
        for (size_t i = 0; i < n; i++)
            for (int e = 0; e < 3; e++) {
                const vertex* x = tris[3 * i + e];
                const vertex* y = tris[3 * i + (e + 1) % 3];
                bool shared = false;
                for (size_t j = 0; j < n && !shared; j++)
                    for (int f = 0; f < 3; f++)
                        if (j != i && tris[3 * j + f] == y && tris[3 * j + (f + 1) % 3] == x) {
                            if (!x || !y || !m_mesh.edge_is_feature(x, y))
                                worst = std::min(worst, normals[i].dot(normals[j]));
                            shared = true;
                            break;
                        }
                if (shared || !x || !y || m_mesh.edge_is_feature(x, y))
                    continue;
                const triangle* nb = m_mesh.tri_for_edge(y, x);
                if (!nb || std::find(replaced.begin(), replaced.end(), nb) != replaced.end())
                    continue;
                vec3d nn = nb->normal();
                if (nn.normalize() > 0.0)
                    worst = std::min(worst, normals[i].dot(nn));
            }
        return worst;
    }

    // Whether a change (a smoothing move, or a split near a line end) that
    // turns triangles with smallest fold cosine old_cos into ones with
    // new_cos is allowed: it may not
    // fold the surface past the feature angle unless it was already folded
    // that much, and then not further.
    bool keeps_unfolded(double old_cos, double new_cos, double limit) const {
        return new_cos >= std::min(old_cos, limit);
    }
    bool keeps_unfolded(double old_cos, double new_cos) const {
        return keeps_unfolded(old_cos, new_cos, m_feature_threshold);
    }

    // Whether splitting interior edge (a,b) of triangles t0 = (a,b,c) and
    // t1 = (b,a,d) at p keeps the surface unfolded (see keeps_unfolded).
    bool end_split_ok(const vertex* a, const vertex* b, const triangle* t0, const triangle* t1,
                      const vec3d& p) const {
        const vertex* c = t0->other(a, b);
        const vertex* d = t1->other(a, b);
        const std::vector<const triangle*> replaced = {t0, t1};
        const double old_cos = min_fold_cos({a, b, c, b, a, d}, replaced, nullptr, p);
        const double new_cos =
            min_fold_cos({a, nullptr, c, a, d, nullptr, b, nullptr, d, b, c, nullptr}, replaced, nullptr, p);
        return keeps_unfolded(old_cos, new_cos);
    }

    // Where tangential smoothing moves non-feature vertex v: towards the
    // weighted average (see smoothing_weight) of the centroids of its
    // triangles, within its tangent plane, projected back onto the input
    // (tri: the input triangle it lands on, or -1). False if it stays.
    bool smooth_target(const vertex* v, vec3d& out, int& tri) const {
        vec3d target(0.0, 0.0, 0.0);
        vec3d normal(0.0, 0.0, 0.0);
        double wgt = 0.0;
        for (triangle* t : v->triangles()) {
            const vec3d n = t->normal();
            const vec3d c = (t->vtx(0)->pos() + t->vtx(1)->pos() + t->vtx(2)->pos()) / 3.0;
            const double w = smoothing_weight(t, c);
            target += w * c;
            normal += n;
            wgt += w;
        }
        // isolated vertices (e.g. unreferenced in the input) have no
        // neighbourhood to average over
        if (wgt <= 0.0)
            return false;
        target /= wgt;

        vec3d move = target - v->pos();
        const double nn = normal.length_squared();
        if (nn > 0.0)
            move -= normal * (normal.dot(move) / nn);

        // Projection can snap a vertex next to a crease onto the crease
        // itself, flattening triangles it shares with vertices already
        // there. move_is_safe rejects that; try shorter steps before giving
        // up on the move.
        for (double step = 1.0; step > 0.1; step *= 0.5) {
            bool same_side;
            const vec3d p = project(v->pos() + step * move, v, normal, same_side, tri);
            if (same_side && move_is_safe(v, p)) {
                out = p;
                return true;
            }
        }
        return false;
    }

    // Slides a feature vertex along its feature line, then snaps it back
    // onto the input's feature lines, without changing the line's shape.
    // Two targets are tried: the midpoint of its two feature neighbours,
    // which evens out spacing along the line, and the weighted centroid
    // of its triangles (the interior vertices' target), which also responds
    // to the triangles beside the line, e.g. across a narrow strip between
    // two parallel features. Neither is right everywhere: the centroid of a
    // fan of large triangles drags the vertices of a finely spaced line (a
    // small hole rim kept at min_loop_vertices) together, and the midpoint
    // leaves the two sides of a strip out of step. The vertex goes to
    // whichever gives its triangles the larger smallest angle.
    // Feature-features (line ends, junctions and sharp bends) stay fixed, as
    // does any vertex whose move would flip a triangle, create a degenerate
    // one, or land on another vertex.
    // Where smoothing moves feature vertex v (see above); false if it stays.
    bool slide_target(const vertex* v, vec3d& out) const {
        if (is_feature_feature(v))
            return false;
        const std::vector<vertex*> n = feature_neighbours(v);
        if (n.size() != 2)
            return false;

        vec3d tangent = n[1]->pos() - n[0]->pos();
        if (tangent.normalize() <= 0.0)
            return false;
        vec3d centroid(0.0, 0.0, 0.0);
        double wgt = 0.0;
        for (triangle* t : v->triangles()) {
            const vec3d c = (t->vtx(0)->pos() + t->vtx(1)->pos() + t->vtx(2)->pos()) / 3.0;
            const double w = smoothing_weight(t, c);
            centroid += w * c;
            wgt += w;
        }
        const vec3d midpoint = (n[0]->pos() + n[1]->pos()) * 0.5;

        // stay on the stretch of feature line between the two neighbours
        const double reach = 0.5 * std::min((n[0]->pos() - v->pos()).length(), (n[1]->pos() - v->pos()).length());
        // the faces beside the feature line here, from one of its edges
        const triangle* s0 = m_mesh.tri_for_edge(v, n[1]);
        const triangle* s1 = m_mesh.tri_for_edge(n[1], v);
        const vec3d r0 = s0 ? s0->normal() : vec3d(0.0, 0.0, 0.0);
        const vec3d r1 = s1 ? s1->normal() : vec3d(0.0, 0.0, 0.0);

        // A feature vertex off the input's feature lines (placed there by
        // something other than a split or a slide) is first moved back onto
        // the nearest line within reach of its neighbours, searching from
        // where it is: the search below starts from points along its own
        // (off-line) tangent and reaches only half its spacing.
        {
            vec3d on_line;
            const double tiny = 1e-6 * m_opts.target_edge_length;
            if (!m_feature_lines.closest(v->pos(), tiny, r0, r1, on_line)) {
                const double far = std::max((n[0]->pos() - v->pos()).length(), (n[1]->pos() - v->pos()).length());
                if (m_feature_lines.closest(v->pos(), far, r0, r1, on_line) && move_is_safe(v, on_line)) {
                    out = on_line;
                    return true;
                }
            }
        }

        bool found = false;
        vec3d best;
        double best_quality = -1.0;
        for (int k = 0; k < 2; k++) {
            if (k == 1 && wgt <= 0.0)
                break;
            const vec3d target = k == 0 ? midpoint : centroid / wgt;
            const vec3d moved = v->pos() + tangent * tangent.dot(target - v->pos());
            vec3d p;
            if (!m_feature_lines.closest(moved, reach, r0, r1, p) || !move_is_safe(v, p))
                continue;
            double quality = pi;
            for (const triangle* t : v->triangles()) {
                const vertex* b = t->next(v);
                quality = std::min(quality, min_triangle_angle(p, b->pos(), t->next(b)->pos()));
            }
            if (quality > best_quality) {
                best_quality = quality;
                best = p;
                found = true;
            }
        }
        if (found)
            out = best;
        return found;
    }

    // True if the triangle with normal n (|n| = twice its area) and these
    // corners has zero area up to rounding.
    static bool is_degenerate(const vec3d& n, const vec3d& a, const vec3d& b, const vec3d& c) {
        const double l2 = std::max({(b - a).length_squared(), (c - b).length_squared(), (a - c).length_squared()});
        return n.length() <= 1e-10 * l2;
    }

    // True if v can move to p without landing on another vertex, flipping
    // one of its triangles, folding the surface (see keeps_unfolded: two of
    // its triangles, or one and the triangle across its far edge, meeting
    // at more than the feature angle across a non-feature edge), or making
    // its neighbourhood degenerate (worst angle under 1 degree, and worse
    // than before). A projected point can land exactly on an input corner
    // a neighbour already holds, or on a crease next to vertices already
    // on it. Turning each triangle by less than 90 degrees is not enough:
    // two neighbours turning opposite ways fold onto each other.
    bool move_is_safe(const vertex* v, const vec3d& p) const {
        if (near_existing_vertex(p, v, v, 1e-3 * m_opts.target_edge_length, v))
            return false;
        double old_min = pi, new_min = pi;
        vec3d ring(0.0, 0.0, 0.0);
        for (const triangle* t : v->triangles())
            ring += t->normal();
        for (const triangle* t : v->triangles()) {
            const vertex* b = t->next(v);
            const vertex* c = t->next(b);
            const vec3d cur = triangle_normal(v->pos(), b->pos(), c->pos());
            const vec3d next = triangle_normal(p, b->pos(), c->pos());
            // an already degenerate triangle has no reliable orientation of
            // its own: it must come out facing the same way as v's ring
            if (is_degenerate(cur, v->pos(), b->pos(), c->pos())) {
                if (next.dot(ring) <= 0.0)
                    return false;
            } else if (next.dot(cur) <= 0.0) {
                return false;
            }
            old_min = std::min(old_min, min_triangle_angle(v->pos(), b->pos(), c->pos()));
            new_min = std::min(new_min, min_triangle_angle(p, b->pos(), c->pos()));
        }
        if (new_min < kMinCollapseAngle && new_min < old_min)
            return false;
        std::vector<const vertex*> star;
        std::vector<const triangle*> tris;
        for (const triangle* t : v->triangles()) {
            tris.push_back(t);
            const vertex* b = t->next(v);
            star.insert(star.end(), {v, b, t->next(b)});
        }
        return keeps_unfolded(min_fold_cos(star, tris, v, v->pos()), min_fold_cos(star, tris, v, p), kFoldCos);
    }

    // Visits every edge once, flipping, splitting or collapsing it as
    // needed to improve valence and move towards the target edge length.
    void update_edges() {
        std::vector<edge> edge_list;
        for (auto& kv : m_mesh.triangles()) {
            triangle* tri = kv.second;
            for (int j = 0; j < 3; j++) {
                const int id0 = tri->vtx(j)->id();
                const int id1 = tri->vtx((j + 1) % 3)->id();
                // each interior edge once; boundary edges have no twin
                if (id0 < id1 || !m_mesh.tri_for_edge(tri->vtx((j + 1) % 3), tri->vtx(j)))
                    edge_list.push_back(edge(id0, id1));
            }
        }
        if (edge_list.size() < kMinPartitionedEdges) {
            for (const edge& e : edge_list)
                update_edge(e);
            return;
        }

        // Patches: the vertices in order along a Morton (Z-order) curve
        // through their bounding box, cut into kPatches runs of equal size,
        // so each patch is a compact part of the mesh.
        const int nids = m_mesh.next_vertex_id();
        std::vector<int> patch_of(size_t(nids), -1);
        {
            vec3d lo(1e300, 1e300, 1e300), hi(-1e300, -1e300, -1e300);
            for (auto& kv : m_mesh.vertices())
                for (int k = 0; k < 3; k++) {
                    lo[k] = std::min(lo[k], kv.second->pos()[k]);
                    hi[k] = std::max(hi[k], kv.second->pos()[k]);
                }
            std::vector<std::pair<std::uint64_t, int>> order;
            for (auto& kv : m_mesh.vertices())
                order.emplace_back(morton_key(kv.second->pos(), lo, hi), kv.first);
            std::sort(order.begin(), order.end());
            for (size_t i = 0; i < order.size(); i++)
                patch_of[size_t(order[i].second)] = int(i * kPatches / order.size());
        }
        // the patch every vertex of the triangles at a and b is in, or -1
        auto owner = [&patch_of](const vertex* a, const vertex* b) {
            const int p = patch_of[size_t(a->id())];
            for (const vertex* v : {a, b})
                for (const triangle* t : v->triangles())
                    for (int k = 0; k < 3; k++)
                        if (patch_of[size_t(t->vtx(k)->id())] != p)
                            return -1;
            return p;
        };

        // An edge belongs to a patch if every vertex of the triangles at its
        // ends does: that is all an operation on it reads or changes, so the
        // patches can be worked on at once. Edges across patch borders,
        // boundary edges and feature edges (feature loops share a vertex
        // count) are left to the end.
        std::vector<std::vector<size_t>> patch_edges(kPatches);
        std::vector<size_t> later;
        for (size_t i = 0; i < edge_list.size(); i++) {
            const vertex* a = m_mesh.find_vertex(edge_list[i].first);
            const vertex* b = m_mesh.find_vertex(edge_list[i].second);
            const int p = m_mesh.tri_for_edge(a, b) && m_mesh.tri_for_edge(b, a) && !m_mesh.edge_is_feature(a, b)
                              ? owner(a, b)
                              : -1;
            if (p >= 0)
                patch_edges[size_t(p)].push_back(i);
            else
                later.push_back(i);
        }

        // ids for what each patch creates, taken in patch order so they do
        // not depend on how the threads are scheduled: at most one new
        // vertex per edge (a split), and a generous number of triangles
        std::vector<mesh::id_block> ids(kPatches);
        for (int p = 0; p < kPatches; p++) {
            const int n = int(patch_edges[size_t(p)].size());
            ids[size_t(p)] = m_mesh.take_ids(n, kTrianglesPerEdge * n + kMaxNewTriangles);
            const mesh::id_block& b = ids[size_t(p)];
            patch_of.resize(size_t(b.end_vertex), -1);
            std::fill(patch_of.begin() + b.next_vertex, patch_of.begin() + b.end_vertex, p);
        }
        if (m_home.size() < size_t(m_mesh.next_vertex_id()))
            m_home.resize(size_t(m_mesh.next_vertex_id()), -1);

        // each patch in edge order, as the plain loop would; an edge whose
        // neighbourhood has come to reach outside the patch, or that the
        // patch's ids might not cover, is left to the end too
        std::vector<std::vector<size_t>> deferred(kPatches);
        parallel_tasks(size_t(kPatches), [&](size_t p) {
            mesh::use_ids(&ids[p]);
            for (size_t i : patch_edges[p]) {
                const vertex* a = m_mesh.find_vertex(edge_list[i].first);
                const vertex* b = m_mesh.find_vertex(edge_list[i].second);
                if (!a || !b)
                    continue;
                if (ids[p].vertices_left() < 1 || ids[p].triangles_left() < kMaxNewTriangles ||
                    owner(a, b) != int(p)) {
                    deferred[p].push_back(i);
                    continue;
                }
                update_edge(edge_list[i]);
            }
            mesh::use_ids(nullptr);
        });

        // the rest, in edge order, one at a time
        for (const std::vector<size_t>& d : deferred)
            later.insert(later.end(), d.begin(), d.end());
        std::sort(later.begin(), later.end());
        for (size_t i : later)
            update_edge(edge_list[i]);

        compact_ids();
    }

    // The patches the splits and collapses work in at once (see
    // update_edges()), and the meshes too small to bother. Fixed, not tied
    // to the number of threads, so the result is the same with or without
    // multithreading.
    static constexpr int kPatches = 10;
    static constexpr size_t kMinPartitionedEdges = 4096;
    // ids taken per edge of a patch for the triangles it may create, and
    // the most one operation creates (a collapse makes as many as the
    // removed vertex had, less two)
    static constexpr int kTrianglesPerEdge = 6;
    static constexpr int kMaxNewTriangles = 64;

    // Position along a Morton (Z-order) curve through box [lo, hi].
    static std::uint64_t morton_key(const vec3d& p, const vec3d& lo, const vec3d& hi) {
        std::uint64_t key = 0;
        std::uint32_t c[3];
        for (int k = 0; k < 3; k++) {
            const double extent = hi[k] - lo[k];
            const double t = extent > 0.0 ? (p[k] - lo[k]) / extent : 0.0;
            c[k] = std::uint32_t(std::clamp(t, 0.0, 1.0) * double((1u << 21) - 1));
        }
        for (int bit = 20; bit >= 0; bit--)
            for (int k = 0; k < 3; k++)
                key = (key << 1) | ((c[k] >> bit) & 1u);
        return key;
    }

    // Renumbers the mesh's vertices and triangles densely (see
    // mesh::compact_ids) and everything that holds vertex ids with them.
    void compact_ids() {
        std::vector<int> to;
        m_mesh.compact_ids(to);
        auto map = [&to](int id) { return size_t(id) < to.size() ? to[size_t(id)] : -1; };
        std::vector<int> home(m_mesh.vertices().size(), -1);
        for (size_t id = 0; id < m_home.size() && id < to.size(); id++)
            if (to[id] >= 0)
                home[size_t(to[id])] = m_home[id];
        m_home = std::move(home);
        std::unordered_map<int, int> loop_of;
        for (const auto& [id, loop] : m_loop_of)
            if (map(id) >= 0)
                loop_of[map(id)] = loop;
        m_loop_of = std::move(loop_of);
        for (std::unordered_set<int>* ids : {&m_feature_features, &m_junctions}) {
            std::unordered_set<int> next;
            for (int id : *ids)
                if (map(id) >= 0)
                    next.insert(map(id));
            *ids = std::move(next);
        }
        std::set<std::pair<int, int>> forced;
        for (const auto& [a, b] : m_forced)
            if (map(a) >= 0 && map(b) >= 0)
                forced.insert({std::min(map(a), map(b)), std::max(map(a), map(b))});
        m_forced = std::move(forced);
        m_crease_normals.clear();  // read only when the remesher is set up
    }

    // Flips, splits or collapses edge e as needed to improve valence and
    // move towards the target edge length.
    void update_edge(const edge& e) {
        // earlier operations in this pass may have removed the edge's
        // vertices or triangles
        vertex* a = m_mesh.find_vertex(e.first);
        vertex* b = m_mesh.find_vertex(e.second);
        if (!a || !b)
            return;
        triangle* t0 = m_mesh.tri_for_edge(a, b);
        triangle* t1 = m_mesh.tri_for_edge(b, a);
        if (!t0 && !t1)
            return;
        if (!t0 || !t1) {
            // a boundary edge: split and collapsed as a feature edge when
            // asked, never flipped
            if (!m_opts.remesh_boundaries)
                return;
            if (!t0) {  // so that t0 = (a,b,c)
                std::swap(a, b);
                std::swap(t0, t1);
            }
        } else if (try_flip(a, b, t0, t1)) {
            return;
        }

        const double len_sq = (a->pos() - b->pos()).length_squared();
        const double ts = target_size((a->pos() + b->pos()) / 2.0);

        if (len_sq > (kSplitRatio * ts) * (kSplitRatio * ts) && try_split(a, b, t0, t1))
            return;

        if (len_sq < (kCollapseRatio * ts) * (kCollapseRatio * ts))
            try_collapse(a, b);
    }

    // Flips edge (a,b) to (c,d) if the quad formed by its two triangles is
    // convex, the flip improves vertex valences (and, next to features, the
    // minimum angle) and it creates no fold or new feature edge. Returns
    // true if the edge was flipped.
    bool try_flip(vertex* a, vertex* b, triangle* t0, triangle* t1) {
        return valence_flip_ok(a, b, t0, t1) && flip_edge(a, b);
    }

    // Whether try_flip() would flip edge (a,b). Only reads the mesh.
    bool valence_flip_ok(vertex* a, vertex* b, triangle* t0, triangle* t1) const {
        vertex* c = t0->other(a, b);
        vertex* d = t1->other(a, b);

        // the sum of the angles at a and at b must be well below 180
        // degrees for the unfolded quad to be convex
        const vec3d t0_angles = triangle_angles(a->pos(), b->pos(), c->pos());
        const vec3d t1_angles = triangle_angles(a->pos(), b->pos(), d->pos());
        const double convex_threshold = 0.9 * pi;
        if (!(t0_angles[0] + t1_angles[0] < convex_threshold && t0_angles[1] + t1_angles[1] < convex_threshold))
            return false;

        // flipping removes one edge from a and b and adds one to c and d;
        // minimizing the sum of squared valences pushes them towards 6
        int va = a->valence();
        int vb = b->valence();
        int vc = c->valence();
        int vd = d->valence();
        const int init_L2 = va * va + vb * vb + vc * vc + vd * vd;
        va--;
        vb--;
        vc++;
        vd++;
        const int final_L2 = va * va + vb * vb + vc * vc + vd * vd;

        const double newminangle = min_component(
            triangle_angles(a->pos(), d->pos(), c->pos()).min(triangle_angles(b->pos(), c->pos(), d->pos())));
        const double oldminangle = min_component(t0_angles.min(t1_angles));

        bool should_flip = !m_mesh.edge_is_feature(a, b);
        should_flip &= init_L2 > final_L2 && newminangle > 5 * pi / 180.0;
        if (a->is_feature() || b->is_feature())
            should_flip &= newminangle > oldminangle;
        return should_flip && flip_keeps_shape(a, b, c, d);
    }

    // Splits edge (a,b) at its midpoint, projected onto the input surface,
    // or for feature edges onto the input's feature lines. Returns true if
    // the edge was eligible for splitting.
    bool try_split(vertex* a, vertex* b, triangle* t0, triangle* t1) {
        if (!t1)
            return try_split_boundary(a, b, t0);
        const split_plan plan = plan_split(a, b, t0, t1);
        if (!plan.eligible)
            return false;
        if (plan.ok)
            apply_split(a, b, t0, t1, plan);
        return true;
    }

    // Where try_split() puts the new vertex on interior edge (a,b), found
    // without changing anything.
    struct split_plan {
        bool eligible = false;  // the edge may be split at all
        bool ok = false;        // and a position was found
        bool feature = false;
        vec3d pos, projected;
        int tri = -1;  // the input triangle of the projection, or -1
    };
    split_plan plan_split(const vertex* a, const vertex* b, const triangle* t0, const triangle* t1) const {
        split_plan plan;
        const bool is_feature_edge = m_mesh.edge_is_feature(a, b);
        if (is_feature_edge && !m_opts.refine_features)
            return plan;
        plan.eligible = true;
        plan.feature = is_feature_edge;

        const vertex* c = t0->other(a, b);
        const vertex* d = t1->other(a, b);
        const vec3d mid = (a->pos() + b->pos()) * 0.5;
        vec3d pos = mid;
        int tri = -1;
        vec3d projected = mid;
        if (!is_feature_edge) {
            bool same_side;
            pos = project(mid, a, t0->normal() + t1->normal(), same_side, tri);
            if (!same_side)
                pos = mid;
            projected = pos;
        } else {
            // Feature vertices only ever slide along the original feature
            // lines, so put this one on a line now. Searching no farther
            // than half the edge keeps the point between a and b. A feature
            // vertex off its line can't be projected back later, so if no
            // feature line is that close, or the point on it fails the
            // checks below, the edge is not split in this pass.
            vec3d on_line;
            const double len = (b->pos() - a->pos()).length();
            if (!m_feature_lines.closest(mid, std::min(0.5 * len, 4.0 * m_opts.target_edge_length), t0->normal(),
                                         t1->normal(), on_line) ||
                near_existing_vertex(on_line, a, b, 1e-3 * len))
                return plan;
            pos = on_line;
        }
        // Projection can put the new vertex in line with existing ones (e.g.
        // snap it onto a sharp crease), making a new triangle degenerate;
        // keep the plain midpoint then (not for a feature edge: see above).
        if (split_min_angle(a, b, c, d, pos) < kMinCollapseAngle &&
            split_min_angle(a, b, c, d, mid) > split_min_angle(a, b, c, d, pos)) {
            if (is_feature_edge)
                return plan;
            pos = mid;
        }
        // The midpoint of an edge that cuts across a gap in the input (e.g.
        // between two points on the rim of a hole) projects sideways onto
        // the rim, which can turn a new triangle over; fall back to the
        // midpoint (not for a feature edge), and don't split if that fails
        // too.
        if (!split_keeps_orientation(a, b, c, d, t0, t1, pos)) {
            if (is_feature_edge || !split_keeps_orientation(a, b, c, d, t0, t1, mid))
                return plan;
            pos = mid;
        }
        // Near a line end the split may not fold the surface; try the plain
        // midpoint, and don't split if that folds it too.
        if (!is_feature_edge && near_line_end(mid) && !end_split_ok(a, b, t0, t1, pos)) {
            if ((pos - mid).length_squared() == 0.0 || !end_split_ok(a, b, t0, t1, mid))
                return plan;
            pos = mid;
        }
        plan.ok = true;
        plan.pos = pos;
        plan.projected = projected;
        plan.tri = tri;
        return plan;
    }

    // Splits interior edge (a,b) as planned (plan.ok).
    void apply_split(vertex* a, vertex* b, triangle* t0, triangle* t1, const split_plan& plan) {
        vertex* c = t0->other(a, b);
        vertex* d = t1->other(a, b);
        const bool is_feature_edge = plan.feature;
        const vec3d& pos = plan.pos;
        const vec3d& projected = plan.projected;
        const int tri = plan.tri;
        vertex* m = m_mesh.add_vertex(pos);

        if (update_mesh_guarded({t0, t1}, {a, m, c, a, d, m, b, m, d, b, c, m})) {
            if (is_feature_edge) {
                m_mesh.mark_as_feature(a, m);
                m_mesh.mark_as_feature(m, b);
                const int loop = loop_of(a);
                if (loop >= 0 && loop == loop_of(b)) {
                    m_loop_of[m->id()] = loop;
                    m_loop_size[size_t(loop)]++;
                }
            }
            // the walk's triangle is only right if pos is still its result
            if (tri >= 0 && (pos - projected).length_squared() == 0.0)
                set_home_tri(m->id(), tri);
            else
                set_home(m, home(a), a->pos());
        } else {
            m_mesh.remove_vertex(m);
        }
    }

    // Splits boundary edge (a,b) of triangle t0 = (a,b,c) at a point on the
    // input's boundary near its midpoint. Returns true if the edge was
    // eligible for splitting.
    bool try_split_boundary(vertex* a, vertex* b, triangle* t0) {
        if (!m_opts.refine_features)
            return false;
        vertex* c = t0->other(a, b);
        const vec3d mid = (a->pos() + b->pos()) * 0.5;
        // the new vertex goes on the input's boundary line, or the edge is
        // not split in this pass (as for feature edges in plan_split)
        vec3d pos;
        const double len = (b->pos() - a->pos()).length();
        if (!m_feature_lines.closest(mid, std::min(0.5 * len, 4.0 * m_opts.target_edge_length), t0->normal(),
                                     vec3d(0.0, 0.0, 0.0), pos) ||
            near_existing_vertex(pos, a, b, 1e-3 * len))
            return true;
        auto min_angle = [&](const vec3d& p) {
            return std::min(min_triangle_angle(a->pos(), p, c->pos()), min_triangle_angle(p, b->pos(), c->pos()));
        };
        auto keeps = [&](const vec3d& p) {
            return keeps_orientation(t0->normal(), triangle_normal(a->pos(), p, c->pos())) &&
                   keeps_orientation(t0->normal(), triangle_normal(p, b->pos(), c->pos()));
        };
        if (min_angle(pos) < kMinCollapseAngle && min_angle(mid) > min_angle(pos))
            return true;
        if (!keeps(pos))
            return true;
        vertex* m = m_mesh.add_vertex(pos);
        if (update_mesh_guarded({t0}, {a, m, c, m, b, c})) {
            m_mesh.mark_as_feature(a, m);
            m_mesh.mark_as_feature(m, b);
            const int loop = loop_of(a);
            if (loop >= 0 && loop == loop_of(b)) {
                m_loop_of[m->id()] = loop;
                m_loop_size[size_t(loop)]++;
            }
            set_home(m, home(a), a->pos());
        } else {
            m_mesh.remove_vertex(m);
        }
        return true;
    }

    // Collapses edges joining two valence-5 vertices into a single
    // valence-6 vertex at their projected midpoint. Only ordinary (non-
    // feature) vertices take part, and the collapse is skipped if it would
    // invert a triangle, tilt one past the feature angle, or leave any
    // triangle around the new vertex with an angle under kValenceCollapseAngle.
    void collapse_valence5_pairs() {
        std::vector<edge> edge_list;
        for (auto& kv : m_mesh.triangles()) {
            triangle* tri = kv.second;
            for (int j = 0; j < 3; j++) {
                const int id0 = tri->vtx(j)->id();
                const int id1 = tri->vtx((j + 1) % 3)->id();
                if (id0 < id1)
                    edge_list.push_back(edge(id0, id1));
            }
        }
        for (const edge& e : edge_list) {
            vertex* a = m_mesh.find_vertex(e.first);
            vertex* b = m_mesh.find_vertex(e.second);
            if (a && b)
                try_valence5_collapse(a, b);
        }
    }

    bool try_valence5_collapse(vertex* a, vertex* b) {
        if (a->is_feature() || b->is_feature() || a->valence() != 5 || b->valence() != 5)
            return false;
        triangle* t0 = m_mesh.tri_for_edge(a, b);
        triangle* t1 = m_mesh.tri_for_edge(b, a);
        if (!t0 || !t1)
            return false;

        // link condition: a and b may share only the two vertices opposite
        // the edge, or the collapse would pinch the surface
        const vertex* c = t0->other(a, b);
        const vertex* d = t1->other(a, b);
        for (const triangle* t : a->triangles())
            for (int i = 0; i < 3; i++) {
                const vertex* q = t->vtx(i);
                if (q == a || q == b || q == c || q == d)
                    continue;
                for (const triangle* u : b->triangles())
                    if (u->has_vertex(q))
                        return false;
            }

        vec3d around(0.0, 0.0, 0.0);
        for (const vertex* v : {a, b})
            for (const triangle* t : v->triangles())
                around += t->normal();
        bool same_side;
        int tri;
        const vec3d p = project((a->pos() + b->pos()) * 0.5, a, around, same_side, tri);
        if (!same_side)
            return false;

        // every surviving triangle, with a or b moved to p
        for (vertex* v : {a, b}) {
            for (const triangle* t : v->triangles()) {
                if (t->has_vertex(a) && t->has_vertex(b))
                    continue;  // t0 and t1 disappear
                const vertex* x = t->next(v);
                const vertex* y = t->next(x);
                vec3d cur = triangle_normal(v->pos(), x->pos(), y->pos());
                vec3d next = triangle_normal(p, x->pos(), y->pos());
                if (next.dot(cur) <= 0.0)
                    return false;
                if (cur.normalize() > 0.0 && next.normalize() > 0.0 && next.dot(cur) < m_feature_threshold)
                    return false;
                if (min_triangle_angle(p, x->pos(), y->pos()) < kValenceCollapseAngle)
                    return false;
            }
        }

        // b's triangles are rebuilt around a, which moves to p
        std::vector<triangle*> rmtri;
        std::vector<vertex*> addtrivtx;
        for (triangle* t : b->triangles()) {
            rmtri.push_back(t);
            if (t->has_vertex(a))
                continue;
            vertex* x = t->next(b);
            vertex* y = t->next(x);
            addtrivtx.insert(addtrivtx.end(), {a, x, y});
        }
        const vec3d old_pos = a->pos();
        a->pos() = p;
        if (!update_mesh_guarded(rmtri, addtrivtx)) {
            a->pos() = old_pos;
            return false;
        }
        if (tri >= 0)
            set_home_tri(a->id(), tri);
        m_mesh.remove_vertex(b);
        return true;
    }

    // Removes every ordinary (non-feature) vertex of valence 3: its three
    // triangles become the one triangle of its neighbours. Skipped only
    // where that would break the mesh: a neighbour with valence 3 (it
    // would be left with two triangles sharing two edges, e.g. a
    // tetrahedron) or an open fan.
    // Returns the number of vertices removed.
    int remove_valence3_vertices() {
        std::vector<int> ids;
        for (auto& kv : m_mesh.vertices())
            if (!kv.second->is_feature() && kv.second->valence() == 3)
                ids.push_back(kv.second->id());
        int removed = 0;
        for (int id : ids)
            if (vertex* v = m_mesh.find_vertex(id))
                removed += try_remove_valence3(v);
        return removed;
    }

    bool try_remove_valence3(vertex* v) {
        if (v->is_feature() || v->valence() != 3)
            return false;
        // the ring of neighbours, in the triangles' winding order
        vertex* n[4];
        n[0] = (*v->triangles().begin())->next(v);
        std::vector<triangle*> old;
        for (int i = 0; i < 3; i++) {
            triangle* t = m_mesh.tri_for_edge(v, n[i]);
            if (!t)
                return false;  // not a closed fan
            old.push_back(t);
            n[i + 1] = t->next(n[i]);
        }
        if (n[3] != n[0])
            return false;
        for (int i = 0; i < 3; i++)
            if (n[i]->valence() <= 3)
                return false;
        if (!update_mesh_guarded(old, {n[0], n[1], n[2]}))
            return false;
        m_mesh.remove_vertex(v);
        return true;
    }

    // Removes ordinary (non-feature) vertices of valence 4, filling the
    // quad left by their four triangles with whichever diagonal passes the
    // checks of the valence-5 collapse (no inversion, no tilt past the
    // feature angle, no new crease, every angle at least
    // kValenceCollapseAngle) and has the larger smallest angle.
    // Returns the number removed.
    int remove_valence4_vertices() {
        std::vector<int> ids;
        for (auto& kv : m_mesh.vertices())
            if (!kv.second->is_feature() && kv.second->valence() == 4)
                ids.push_back(kv.second->id());
        int removed = 0;
        for (int id : ids)
            if (vertex* v = m_mesh.find_vertex(id))
                removed += try_remove_valence4(v) ? 1 : 0;
        return removed;
    }

    bool try_remove_valence4(vertex* v) {
        if (v->is_feature() || v->valence() != 4)
            return false;

        // the ring of neighbours, in the triangles' winding order
        vertex* n[5];
        n[0] = (*v->triangles().begin())->next(v);
        std::vector<triangle*> old;
        for (int i = 0; i < 4; i++) {
            triangle* t = m_mesh.tri_for_edge(v, n[i]);
            if (!t)
                return false;  // not a closed fan
            old.push_back(t);
            n[i + 1] = t->next(n[i]);
        }
        if (n[4] != n[0] || n[0] == n[2] || n[1] == n[3])
            return false;

        vec3d old_n(0.0, 0.0, 0.0);
        for (const triangle* t : old)
            old_n += t->normal();

        // diagonal 0: (n0,n2), triangles (n0,n1,n2) and (n0,n2,n3);
        // diagonal 1: (n1,n3), triangles (n1,n2,n3) and (n1,n3,n0)
        int best = -1;
        double best_angle = kValenceCollapseAngle;
        for (int k = 0; k < 2; k++) {
            vertex *a = n[k], *b = n[k + 1], *c = n[k + 2], *d = n[(k + 3) % 4];
            const double angle = valence4_fill_quality(a, b, c, d, old_n);
            if (angle >= best_angle) {
                best = k;
                best_angle = angle;
            }
        }
        if (best < 0)
            return false;
        vertex *a = n[best], *b = n[best + 1], *c = n[best + 2], *d = n[(best + 3) % 4];
        if (!update_mesh_guarded(old, {a, b, c, a, c, d}))
            return false;
        m_mesh.remove_vertex(v);
        return true;
    }

    // Smallest angle of the quad a-b-c-d filled with diagonal (a,c), or -1
    // if that filling fails the checks. old_n is the summed normal of the
    // four triangles being replaced.
    double valence4_fill_quality(vertex* a, vertex* b, vertex* c, vertex* d, const vec3d& old_n) const {
        // b and d lose an edge (to the removed vertex); a and c swap theirs
        // for the diagonal, which must not exist already
        if (b->valence() <= 3 || d->valence() <= 3 || m_mesh.tri_for_edge(a, c) || m_mesh.tri_for_edge(c, a))
            return -1.0;
        vec3d m0 = triangle_normal(a->pos(), b->pos(), c->pos());
        vec3d m1 = triangle_normal(a->pos(), c->pos(), d->pos());
        if (m0.dot(old_n) <= 0.0 || m1.dot(old_n) <= 0.0)
            return -1.0;
        vec3d avg = old_n;
        if (m0.normalize() <= 0.0 || m1.normalize() <= 0.0 || avg.normalize() <= 0.0)
            return -1.0;
        if (m0.dot(avg) < m_feature_threshold || m1.dot(avg) < m_feature_threshold ||
            m0.dot(m1) < m_feature_threshold)
            return -1.0;
        // the quad's edges against the triangles outside it
        const struct {
            vertex *from, *to;
            const vec3d& n;
        } outer[4] = {{a, b, m0}, {b, c, m0}, {c, d, m1}, {d, a, m1}};
        for (const auto& o : outer) {
            if (m_mesh.edge_is_feature(o.from, o.to))
                continue;
            const triangle* nb = m_mesh.tri_for_edge(o.to, o.from);
            if (!nb)
                continue;
            vec3d nn = nb->normal();
            if (nn.normalize() > 0.0 && o.n.dot(nn) < m_feature_threshold)
                return -1.0;
        }
        return std::min(min_triangle_angle(a->pos(), b->pos(), c->pos()),
                        min_triangle_angle(a->pos(), c->pos(), d->pos()));
    }

    // The neighbours of v in the winding order of its triangles, which are
    // fan[i] = (v, ring[i], ring[i+1]); false if the fan is not closed or a
    // neighbour appears twice.
    bool vertex_ring(vertex* v, std::vector<vertex*>& ring, std::vector<triangle*>& fan) const {
        ring.clear();
        fan.clear();
        const size_t n = v->triangles().size();
        if (n < 3)
            return false;
        vertex* first = (*v->triangles().begin())->next(v);
        vertex* cur = first;
        for (size_t i = 0; i < n; i++) {
            triangle* t = m_mesh.tri_for_edge(v, cur);
            if (!t)
                return false;
            ring.push_back(cur);
            fan.push_back(t);
            cur = t->next(cur);
            if (cur == first)
                break;
        }
        if (cur != first || ring.size() != n)
            return false;
        std::vector<vertex*> sorted = ring;
        std::sort(sorted.begin(), sorted.end());
        return std::adjacent_find(sorted.begin(), sorted.end()) == sorted.end();
    }

    // For the triangle (ring[i], ring[j], ring[m]) filling part of the ring
    // of a removed vertex whose fan had summed normal old_n (avg: the same,
    // normalized): its smallest angle, or -1 if it fails the checks of
    // valence4_fill_quality(): it faces against old_n, tilts past the
    // feature angle from avg or from the triangle across a ring edge that
    // is not a feature, or has an edge across the ring that the mesh
    // already has or that is longer than the split limit.
    double ring_triangle_quality(const std::vector<vertex*>& ring, size_t i, size_t j, size_t m,
                                 const vec3d& old_n, const vec3d& avg) const {
        const size_t k = ring.size();
        const vertex *a = ring[i], *b = ring[j], *c = ring[m];
        vec3d n = triangle_normal(a->pos(), b->pos(), c->pos());
        if (n.dot(old_n) <= 0.0 || n.normalize() <= 0.0 || n.dot(avg) < m_feature_threshold)
            return -1.0;
        const size_t idx[3] = {i, j, m};
        for (int e = 0; e < 3; e++) {
            const size_t p = idx[e], q = idx[(e + 1) % 3];
            const vertex *x = ring[p], *y = ring[q];
            if (q == (p + 1) % k) {  // a ring edge: against the triangle outside
                if (m_mesh.edge_is_feature(x, y))
                    continue;
                const triangle* nb = m_mesh.tri_for_edge(y, x);
                if (!nb)
                    continue;
                vec3d nn = nb->normal();
                if (nn.normalize() > 0.0 && n.dot(nn) < m_feature_threshold)
                    return -1.0;
            } else if (m_mesh.tri_for_edge(x, y) || m_mesh.tri_for_edge(y, x)) {
                return -1.0;
            } else {
                // as in try_collapse: no new edge may come out long enough
                // to split (on a coarse mesh the ring can hold vertices far
                // away, and an edge to one would be a chord across the input)
                const double limit = kSplitRatio * target_size((x->pos() + y->pos()) * 0.5);
                if ((x->pos() - y->pos()).length_squared() > limit * limit)
                    return -1.0;
            }
        }
        return min_triangle_angle(a->pos(), b->pos(), c->pos());
    }

    // The smallest angle of the triangles tris (ring index triples) filling
    // the ring, or -1 if one fails ring_triangle_quality(), two of them
    // meet at more than the feature angle, or a ring vertex would be left
    // in fewer than three triangles (and fewer than it had).
    double ring_fill_quality(const std::vector<vertex*>& ring, const std::vector<size_t>& tris,
                             const vec3d& old_n, const vec3d& avg) const {
        const size_t k = ring.size();
        double q = pi;
        std::vector<vec3d> normals;
        std::vector<int> count(k, 0);
        for (size_t t = 0; t + 2 < tris.size(); t += 3) {
            const double a = ring_triangle_quality(ring, tris[t], tris[t + 1], tris[t + 2], old_n, avg);
            if (a < 0.0)
                return -1.0;
            q = std::min(q, a);
            vec3d n = triangle_normal(ring[tris[t]]->pos(), ring[tris[t + 1]]->pos(), ring[tris[t + 2]]->pos());
            n.normalize();
            normals.push_back(n);
            for (int e = 0; e < 3; e++)
                count[tris[t + e]]++;
        }
        // triangles sharing an edge across the ring
        for (size_t s = 0; s < normals.size(); s++)
            for (size_t t = s + 1; t < normals.size(); t++) {
                int shared = 0;
                for (int e = 0; e < 3; e++)
                    for (int f = 0; f < 3; f++)
                        shared += tris[3 * s + e] == tris[3 * t + f] ? 1 : 0;
                if (shared == 2 && normals[s].dot(normals[t]) < m_feature_threshold)
                    return -1.0;
            }
        // each ring vertex loses the two triangles of the fan it was in
        for (size_t i = 0; i < k; i++) {
            const int before = int(ring[i]->triangles().size());
            const int after = before - 2 + count[i];
            if (after < 3 && after < before)
                return -1.0;
        }
        return q;
    }

    // The triangulation of the ring (as ring index triples) with the
    // largest smallest angle among those whose triangles each pass
    // ring_triangle_quality(); empty if there is none.
    std::vector<size_t> best_ring_fill(const std::vector<vertex*>& ring, const vec3d& old_n,
                                       const vec3d& avg) const {
        const size_t k = ring.size();
        // best[i][j]: the best smallest angle filling ring[i..j] (j > i)
        // below the chord (i, j); split[i][j] the apex chosen
        std::vector<std::vector<double>> best(k, std::vector<double>(k, -1.0));
        std::vector<std::vector<size_t>> split(k, std::vector<size_t>(k, 0));
        for (size_t i = 0; i + 1 < k; i++)
            best[i][i + 1] = pi;
        for (size_t len = 2; len < k; len++)
            for (size_t i = 0; i + len < k; i++) {
                const size_t j = i + len;
                for (size_t m = i + 1; m < j; m++) {
                    const double sub = std::min(best[i][m], best[m][j]);
                    if (sub <= best[i][j])
                        continue;
                    const double q = std::min(sub, ring_triangle_quality(ring, i, m, j, old_n, avg));
                    if (q > best[i][j]) {
                        best[i][j] = q;
                        split[i][j] = m;
                    }
                }
            }
        std::vector<size_t> tris;
        if (best[0][k - 1] < 0.0)
            return tris;
        std::vector<std::pair<size_t, size_t>> todo = {{0, k - 1}};
        while (!todo.empty()) {
            const auto [i, j] = todo.back();
            todo.pop_back();
            if (j - i < 2)
                continue;
            const size_t m = split[i][j];
            tris.insert(tris.end(), {i, m, j});
            todo.push_back({i, m});
            todo.push_back({m, j});
        }
        return tris;
    }

    // See remesher_options::improve_feature_fans. For each ordinary vertex
    // v with a feature (or boundary) neighbour f whose edge (f, v) has a
    // triangle with smallest angle below kLowQualityAngle, three outcomes
    // are compared by the smallest angle over v's triangles or those that
    // replace them: leaving them, collapsing (f, v) into f (the fan of
    // v's ring from f; each such f is tried), and removing v and filling
    // its ring with the triangulation that has the largest smallest angle.
    // Fillings must pass ring_fill_quality(). Ties keep the mesh as it is.
    // Returns the number of vertices removed.
    int improve_feature_fans() {
        std::vector<int> ids;
        for (auto& kv : m_mesh.vertices())
            if (!kv.second->is_feature())
                ids.push_back(kv.first);
        int removed = 0;
        std::vector<vertex*> ring;
        std::vector<triangle*> fan;
        for (int id : ids) {
            vertex* v = m_mesh.find_vertex(id);
            if (!v || v->is_feature() || !vertex_ring(v, ring, fan))
                continue;
            const size_t k = ring.size();
            std::vector<size_t> sources;  // the f to collapse towards
            for (size_t i = 0; i < k; i++) {
                if (!ring[i]->is_feature())
                    continue;
                // the two triangles on (v, ring[i])
                const triangle* after = fan[i];
                const triangle* before = fan[(i + k - 1) % k];
                if (min_component(after->angles()) < kLowQualityAngle ||
                    min_component(before->angles()) < kLowQualityAngle)
                    sources.push_back(i);
            }
            if (sources.empty())
                continue;

            vec3d old_n(0.0, 0.0, 0.0);
            double best = pi;
            for (const triangle* t : fan) {
                old_n += t->normal();
                best = std::min(best, min_component(t->angles()));
            }
            vec3d avg = old_n;
            if (avg.normalize() <= 0.0)
                continue;
            std::vector<size_t> chosen;
            for (size_t s : sources) {
                std::vector<size_t> tris;
                for (size_t t = 1; t + 1 < k; t++)
                    tris.insert(tris.end(), {s, (s + t) % k, (s + t + 1) % k});
                const double q = ring_fill_quality(ring, tris, old_n, avg);
                if (q > best) {
                    best = q;
                    chosen = tris;
                }
            }
            const std::vector<size_t> fill = best_ring_fill(ring, old_n, avg);
            if (!fill.empty()) {
                const double q = ring_fill_quality(ring, fill, old_n, avg);
                if (q > best) {
                    best = q;
                    chosen = fill;
                }
            }
            if (chosen.empty())
                continue;
            std::vector<vertex*> add;
            for (size_t i : chosen)
                add.push_back(ring[i]);
            if (!update_mesh_guarded(fan, add))
                continue;
            m_mesh.remove_vertex(v);
            removed++;
        }
        return removed;
    }

    // For each edge joining an ordinary vertex u of valence below 6 to one,
    // w, above 6, considers the two other edges of its triangles that meet
    // at w. Flipping either moves an edge from w to u. Candidates must pass
    // the checks of the valence-5 collapse (no inversion, no tilt past the
    // feature angle, every new angle at least kValenceCollapseAngle) and
    // must lower the total squared distance from valence 6 of the four
    // vertices involved; the one whose new triangles have the largest
    // smallest angle is flipped.
    void balance_valence() {
        std::vector<edge> edge_list;
        for (auto& kv : m_mesh.triangles()) {
            triangle* tri = kv.second;
            for (int j = 0; j < 3; j++) {
                const int id0 = tri->vtx(j)->id();
                const int id1 = tri->vtx((j + 1) % 3)->id();
                if (id0 < id1)
                    edge_list.push_back(edge(id0, id1));
            }
        }
        for (const edge& e : edge_list) {
            vertex* u = m_mesh.find_vertex(e.first);
            vertex* w = m_mesh.find_vertex(e.second);
            if (!u || !w || u->is_feature() || w->is_feature())
                continue;
            if (u->valence() > 6)
                std::swap(u, w);
            if (!(u->valence() < 6 && w->valence() > 6))
                continue;
            triangle* t0 = m_mesh.tri_for_edge(u, w);
            triangle* t1 = m_mesh.tri_for_edge(w, u);
            if (!t0 || !t1)
                continue;

            vertex* best = nullptr;
            double best_angle = kValenceCollapseAngle;
            for (vertex* x : {t0->other(u, w), t1->other(u, w)}) {
                const double angle = valence_flip_quality(w, x);
                if (angle >= best_angle) {
                    best = x;
                    best_angle = angle;
                }
            }
            if (best)
                flip_edge(w, best);
        }
    }

    // Smallest angle after flipping edge (a,b), or -1 if the flip is not
    // allowed for valence balancing.
    double valence_flip_quality(vertex* a, vertex* b) const {
        if (m_mesh.edge_is_feature(a, b))
            return -1.0;
        const triangle* ta = m_mesh.tri_for_edge(a, b);
        const triangle* tb = m_mesh.tri_for_edge(b, a);
        if (!ta || !tb)
            return -1.0;
        vertex* c = ta->other(a, b);
        vertex* d = tb->other(a, b);
        if (c == d || a->valence() <= 3 || b->valence() <= 3 || m_mesh.tri_for_edge(c, d) ||
            m_mesh.tri_for_edge(d, c))
            return -1.0;

        // a and b lose an edge, c and d gain one
        const auto dev = [](int v) { return (v - 6) * (v - 6); };
        const int before = dev(a->valence()) + dev(b->valence()) + dev(c->valence()) + dev(d->valence());
        const int after =
            dev(a->valence() - 1) + dev(b->valence() - 1) + dev(c->valence() + 1) + dev(d->valence() + 1);
        if (after >= before)
            return -1.0;

        if (!flip_keeps_shape(a, b, c, d))
            return -1.0;
        return std::min(min_triangle_angle(a->pos(), d->pos(), c->pos()),
                        min_triangle_angle(b->pos(), c->pos(), d->pos()));
    }

    // Flips edge (a,b), shared by (a,b,c) and (b,a,d), to (c,d).
    bool flip_edge(vertex* a, vertex* b) {
        triangle* t0 = m_mesh.tri_for_edge(a, b);
        triangle* t1 = m_mesh.tri_for_edge(b, a);
        vertex* c = t0->other(a, b);
        vertex* d = t1->other(a, b);
        return update_mesh_guarded({t0, t1}, {a, d, c, b, c, d});
    }

    // Flips non-feature edges where that raises the smallest angle of the two
    // triangles, does not raise the dihedral angle between them, and moves
    // the surface by at most kAngleFlipDeviation of the target edge length,
    // repeating until no flip helps (or a pass limit is reached). A flip is
    // skipped if it would fold the surface or push any edge of the quad past
    // the feature angle: flips may tidy the triangulation but never create
    // a crease.
    // Flips every non-feature edge whose quad's other diagonal follows the
    // input's curvature clearly better (see kAlignTolerance), unless that
    // would fold the surface, create a feature edge or leave a triangle with
    // an angle below remesher_options::align_min_angle that neither old
    // triangle had.
    // Smoothing, collapses and vertex removal can all leave diagonals across
    // the curvature; this runs last in each iteration.
    void align_diagonals() {
        flip_in_parallel([this](vertex* a, vertex* b) { return align_flip_ok(a, b); }, 3);
    }

    bool try_align_flip(vertex* a, vertex* b) { return align_flip_ok(a, b) && flip_edge(a, b); }

    // Whether try_align_flip() would flip edge (a,b). Only reads the mesh.
    bool align_flip_ok(vertex* a, vertex* b) const {
        if (m_mesh.edge_is_feature(a, b))
            return false;
        triangle* t0 = m_mesh.tri_for_edge(a, b);
        triangle* t1 = m_mesh.tri_for_edge(b, a);
        if (!t0 || !t1)
            return false;
        vertex* c = t0->other(a, b);
        vertex* d = t1->other(a, b);
        if (c == d || m_mesh.tri_for_edge(c, d) || m_mesh.tri_for_edge(d, c))
            return false;
        const vec3d &pa = a->pos(), &pb = b->pos(), &pc = c->pos(), &pd = d->pos();
        const double old_min = std::min(min_triangle_angle(pa, pb, pc), min_triangle_angle(pb, pa, pd));
        const double new_min = std::min(min_triangle_angle(pa, pd, pc), min_triangle_angle(pb, pc, pd));
        if (new_min < std::min(m_opts.align_min_angle * pi / 180.0, old_min))
            return false;
        return alignment_gain(a, b, c, d) > kAlignTolerance && flip_keeps_shape(a, b, c, d);
    }

    void flip_for_angles() {
        flip_in_parallel([this](vertex* a, vertex* b) { return angle_flip_ok(a, b); }, 10);
    }

    // Flips the edges ok(a, b) accepts, pass by pass, until a pass flips
    // nothing or max_passes are done. Each pass tests every edge at once on
    // several threads (ok only reads the mesh), then makes the accepted
    // flips in edge order, skipping any whose quad shares a vertex with a
    // quad already flipped in the pass: a flip's test reads only its quad's
    // vertices and the triangles on the quad's edges, so flips with
    // vertex-disjoint quads cannot change each other's outcome. Skipped
    // edges are tested again in the next pass.
    template <class Ok>
    void flip_in_parallel(const Ok& ok, int max_passes) {
        for (int pass = 0; pass < max_passes; pass++) {
            std::vector<edge> edge_list;
            int max_id = 0;
            for (auto& kv : m_mesh.triangles()) {
                triangle* tri = kv.second;
                for (int j = 0; j < 3; j++) {
                    const int id0 = tri->vtx(j)->id();
                    const int id1 = tri->vtx((j + 1) % 3)->id();
                    max_id = std::max(max_id, id0);
                    if (id0 < id1)
                        edge_list.push_back(edge(id0, id1));
                }
            }
            std::vector<char> accepted(edge_list.size(), 0);
            parallel_for(edge_list.size(), [&](size_t i) {
                vertex* a = m_mesh.find_vertex(edge_list[i].first);
                vertex* b = m_mesh.find_vertex(edge_list[i].second);
                accepted[i] = a && b && ok(a, b);
            });
            std::vector<char> used(size_t(max_id) + 1, 0);
            int flips = 0;
            for (size_t i = 0; i < edge_list.size(); i++) {
                if (!accepted[i])
                    continue;
                vertex* a = m_mesh.find_vertex(edge_list[i].first);
                vertex* b = m_mesh.find_vertex(edge_list[i].second);
                triangle* t0 = m_mesh.tri_for_edge(a, b);
                triangle* t1 = m_mesh.tri_for_edge(b, a);
                vertex* c = t0->other(a, b);
                vertex* d = t1->other(a, b);
                if (used[size_t(a->id())] || used[size_t(b->id())] || used[size_t(c->id())] || used[size_t(d->id())])
                    continue;
                if (flip_edge(a, b)) {
                    flips++;
                    for (const vertex* v : {a, b, c, d})
                        used[size_t(v->id())] = 1;
                }
            }
            if (flips == 0)
                break;
        }
    }

    // Flips edge (a,b), shared by (a,b,c) and (b,a,d), to (c,d) under the
    // conditions described at flip_for_angles().
    bool try_angle_flip(vertex* a, vertex* b) { return angle_flip_ok(a, b) && flip_edge(a, b); }

    // Whether try_angle_flip() would flip edge (a,b). Only reads the mesh.
    bool angle_flip_ok(vertex* a, vertex* b) const {
        if (m_mesh.edge_is_feature(a, b))
            return false;
        triangle* t0 = m_mesh.tri_for_edge(a, b);
        triangle* t1 = m_mesh.tri_for_edge(b, a);
        if (!t0 || !t1)
            return false;
        vertex* c = t0->other(a, b);
        vertex* d = t1->other(a, b);
        // a and b each lose an edge; with valence 3 one would be left with
        // two coincident triangles. (c,d) must not already be an edge.
        if (c == d || a->valence() <= 3 || b->valence() <= 3 || m_mesh.tri_for_edge(c, d) ||
            m_mesh.tri_for_edge(d, c))
            return false;

        const vec3d &pa = a->pos(), &pb = b->pos(), &pc = c->pos(), &pd = d->pos();

        // the dihedral angle across the new diagonal may not exceed the one
        // across the old edge (a triangle with no area bends by any amount)
        vec3d n0 = triangle_normal(pa, pb, pc), n1 = triangle_normal(pb, pa, pd);
        vec3d m0 = triangle_normal(pa, pd, pc), m1 = triangle_normal(pb, pc, pd);
        if (m0.normalize() <= 0.0 || m1.normalize() <= 0.0)
            return false;
        const double cos_before = n0.normalize() > 0.0 && n1.normalize() > 0.0 ? n0.dot(n1) : -1.0;
        if (m0.dot(m1) < cos_before)
            return false;

        // the surface moves by the distance between the two diagonals
        vec3d across = (pb - pa).cross(pd - pc);
        const double moved = across.normalize() > 0.0 ? std::abs((pc - pa).dot(across)) : 0.0;
        if (moved > kAngleFlipDeviation * target_size((pa + pb + pc + pd) * 0.25))
            return false;
        const double before = std::min(min_triangle_angle(pa, pb, pc), min_triangle_angle(pb, pa, pd));
        const double after = std::min(min_triangle_angle(pa, pd, pc), min_triangle_angle(pb, pc, pd));
        if (!(after > before + kMinFlipGain))
            return false;

        // angle flips repair thin triangles, so they aren't held to the
        // alignment test; the alignment pass runs after them
        return flip_keeps_shape(a, b, c, d, false);
    }

    // How much better diagonal (c,d) follows the input's curvature than
    // (a,b), in the quad of triangles (a,b,c) and (b,a,d): the curvature
    // along (a,b) minus that along (c,d) (absolute normal curvatures), as a
    // fraction of the largest curvature in the quad's tangent plane.
    // Positive means (c,d) runs more along the direction of least curvature.
    // 0 where the surface turns by under kAlignFlatAngle across the quad.
    double alignment_gain(const vertex* a, const vertex* b, const vertex* c, const vertex* d) const {
        const vec3d &pa = a->pos(), &pb = b->pos(), &pc = c->pos(), &pd = d->pos();
        vec3d n = triangle_normal(pa, pb, pc) + triangle_normal(pb, pa, pd);
        if (n.normalize() <= 0.0)
            return 0.0;
        vec3d ab = pb - pa, cd = pd - pc;
        const double lab = ab.normalize(), lcd = cd.normalize();
        if (lab <= 0.0 || lcd <= 0.0)
            return 0.0;
        const double size = std::max(lab, lcd);
        const curvature_field::tensor t = m_curvature.at((pa + pb + pc + pd) * 0.25, size);
        // largest curvature in the tangent plane, from the 2x2 restriction
        vec3d u = ab - n * n.dot(ab);
        if (u.normalize() <= 0.0)
            return 0.0;
        const vec3d v = n.cross(u);
        const double puu = t.along(u), pvv = t.along(v), puv = u.dot(t.apply(v));
        const double mean = 0.5 * (puu + pvv), dev = std::sqrt(0.25 * (puu - pvv) * (puu - pvv) + puv * puv);
        const double kmax = std::max(std::abs(mean + dev), std::abs(mean - dev));
        if (kmax * size < kAlignFlatAngle)
            return 0.0;
        // normal curvature along a direction e is the tensor along n x e
        auto along = [&](const vec3d& e) {
            vec3d q = n.cross(e);
            return q.normalize() > 0.0 ? std::abs(t.along(q)) : 0.0;
        };
        return (along(ab) - along(cd)) / kmax;
    }

    // For flipping edge (a,b), shared by (a,b,c) and (b,a,d), to (c,d):
    // true if the new triangles (a,d,c) and (b,c,d) face the same way as
    // the old pair (no fold), the new diagonal is not clearly worse aligned
    // with the input's curvature than the old one (see kAlignTolerance;
    // skipped when check_alignment is false), and
    // neither the new edge nor any edge of the quad that is not already a
    // feature would exceed the feature angle.
    bool flip_keeps_shape(vertex* a, vertex* b, vertex* c, vertex* d, bool check_alignment = true) const {
        const vec3d &pa = a->pos(), &pb = b->pos(), &pc = c->pos(), &pd = d->pos();
        const vec3d old_n = triangle_normal(pa, pb, pc) + triangle_normal(pb, pa, pd);
        vec3d m0 = triangle_normal(pa, pd, pc), m1 = triangle_normal(pb, pc, pd);
        if (m0.dot(old_n) <= 0.0 || m1.dot(old_n) <= 0.0)
            return false;
        if (m0.normalize() <= 0.0 || m1.normalize() <= 0.0)
            return false;
        if (m0.dot(m1) < m_feature_threshold)
            return false;
        if (check_alignment && m_opts.align_diagonals && alignment_gain(a, b, c, d) < -kAlignTolerance)
            return false;
        // each quad edge as (from, to) along the new triangle holding it,
        // with that triangle's unit normal; the neighbour holds (to, from)
        const struct {
            vertex *from, *to;
            const vec3d& n;
        } outer[4] = {{c, a, m0}, {a, d, m0}, {b, c, m1}, {d, b, m1}};
        for (const auto& o : outer) {
            if (m_mesh.edge_is_feature(o.from, o.to))
                continue;
            const triangle* nb = m_mesh.tri_for_edge(o.to, o.from);
            if (!nb)
                continue;  // a boundary, so a feature already
            vec3d nn = nb->normal();
            if (nn.normalize() > 0.0 && o.n.dot(nn) < m_feature_threshold)
                return false;
        }
        return true;
    }

    // True if splitting edge (a,b) of triangles t0 = (a,b,c) and
    // t1 = (b,a,d) at p leaves each new triangle facing within the feature
    // angle of the triangle it came from (and never turned over).
    bool split_keeps_orientation(const vertex* a, const vertex* b, const vertex* c, const vertex* d,
                                 const triangle* t0, const triangle* t1, const vec3d& p) const {
        const vec3d both = t0->normal() + t1->normal();
        const struct {
            vec3d x, y;
            const triangle* parent;
        } kids[4] = {{a->pos(), c->pos(), t0}, {c->pos(), b->pos(), t0}, {d->pos(), a->pos(), t1}, {b->pos(), d->pos(), t1}};
        for (const auto& k : kids) {
            vec3d ref = k.parent->normal();
            if (is_degenerate(ref, k.parent->vtx(0)->pos(), k.parent->vtx(1)->pos(), k.parent->vtx(2)->pos()))
                ref = both;
            if (!keeps_orientation(ref, triangle_normal(k.x, p, k.y)))
                return false;
        }
        return true;
    }

    // True if a triangle whose normal was cur and is now next has not
    // turned over or tilted by more than the feature angle.
    bool keeps_orientation(vec3d cur, vec3d next) const {
        if (next.dot(cur) <= 0.0)
            return false;
        if (cur.normalize() <= 0.0 || next.normalize() <= 0.0)
            return false;
        return next.dot(cur) >= m_feature_threshold;
    }

    // True if both triangles on edge (a,b) exist and meet at a dihedral
    // angle below the coplanar threshold. Boundary edges are never coplanar.
    bool is_nearly_coplanar(const vertex* a, const vertex* b) const {
        const triangle* t0 = m_mesh.tri_for_edge(a, b);
        const triangle* t1 = m_mesh.tri_for_edge(b, a);
        if (!t0 || !t1)
            return false;
        vec3d n0 = t0->normal(), n1 = t1->normal();
        if (n0.normalize() <= 0.0 || n1.normalize() <= 0.0)
            return false;  // degenerate: no meaningful dihedral angle
        return n0.dot(n1) > m_coplanar_threshold;
    }

    // True if p is within tol of a vertex in the one-ring of a or b (a and
    // b included), ignoring `exclude`. A projected point can land exactly on
    // an input corner that a nearby vertex already occupies; the two would
    // end up coincident.
    static bool near_existing_vertex(const vec3d& p, const vertex* a, const vertex* b, double tol,
                                     const vertex* exclude = nullptr) {
        for (const vertex* v : {a, b})
            for (const triangle* t : v->triangles())
                for (int i = 0; i < 3; i++) {
                    const vertex* q = t->vtx(i);
                    if (q != exclude && (q->pos() - p).length() <= tol)
                        return true;
                }
        return false;
    }

    // Smallest angle of the four triangles made by splitting edge (a,b),
    // shared by triangles (a,b,c) and (b,a,d), at point p.
    static double split_min_angle(const vertex* a, const vertex* b, const vertex* c, const vertex* d,
                                  const vec3d& p) {
        return std::min({min_triangle_angle(a->pos(), p, c->pos()), min_triangle_angle(p, b->pos(), c->pos()),
                         min_triangle_angle(b->pos(), p, d->pos()), min_triangle_angle(p, a->pos(), d->pos())});
    }

    // Collapses edge (a,b) by merging b into a, unless that would turn a
    // triangle over, create a degenerate one, or alter a feature.
    void try_collapse(vertex* a, vertex* b) {
        // b is the vertex that disappears. A junction (three or more
        // feature edges) is never merged away: that would disconnect the
        // lines meeting there. Nor is any other feature-feature merged into
        // an ordinary vertex, which would round off a bend or shorten a
        // line; but two line ends or bends closer than the collapse length
        // are detail below the target resolution, so one may go.
        if (is_junction(b)) {
            if (is_junction(a))
                return;
            std::swap(a, b);
        } else if (is_feature_feature(b) && !is_feature_feature(a)) {
            std::swap(a, b);
        }
        const bool is_feature_edge = m_mesh.edge_is_feature(a, b);
        if (is_feature_edge && !m_opts.coarsen_features)
            return;
        // keep feature loops (hole rims, closed boundaries) from being
        // coarsened below min_loop_vertices
        const int loop = is_feature_edge && loop_of(a) == loop_of(b) ? loop_of(b) : -1;
        if (loop >= 0 && m_loop_size[size_t(loop)] <= m_opts.min_loop_vertices)
            return;
        // moving b along a non-feature edge would distort b's features
        if (!is_feature_edge && b->is_feature())
            return;
        // a boundary edge (only reached with remesh_boundaries): its ends
        // may share no neighbour but the third corner of its triangle, or
        // the collapse would pinch the mesh into a non-manifold vertex
        {
            const triangle* ab = m_mesh.tri_for_edge(a, b);
            const triangle* ba = m_mesh.tri_for_edge(b, a);
            if (!ab || !ba) {
                const vertex* apex = (ab ? ab : ba)->other(a, b);
                std::unordered_set<const vertex*> around_a;
                for (const triangle* t : a->triangles())
                    for (int i = 0; i < 3; i++)
                        around_a.insert(t->vtx(i));
                for (const triangle* t : b->triangles())
                    for (int i = 0; i < 3; i++) {
                        const vertex* x = t->vtx(i);
                        if (x != a && x != b && x != apex && around_a.count(x))
                            return;
                    }
            }
        }

        // worst angle around b now; the collapse must not make it worse if
        // that would leave a degenerate triangle
        double old_min = pi;
        for (triangle* t : b->triangles())
            old_min = std::min(old_min, min_component(t->angles()));

        double new_min = pi;
        std::vector<triangle*> rmtri;
        std::vector<vertex*> addtrivtx;
        std::vector<std::pair<vertex*, vertex*>> newfeatures;
        vec3d ring(0.0, 0.0, 0.0);
        for (const triangle* t : b->triangles())
            ring += t->normal();
        for (triangle* t : b->triangles()) {
            // triangles using both a and b disappear in the collapse; a
            // feature edge (b, x) of one carries over to (a, x), which the
            // mesh already has (with an ear, two boundary edges (a, b) and
            // (b, x), the interior edge (a, x) becomes a boundary)
            if (t->has_vertex(a)) {
                vertex* x = t->other(a, b);
                if (m_mesh.edge_is_feature(b, x))
                    newfeatures.emplace_back(a, x);
                rmtri.push_back(t);
                continue;
            }
            // the remaining triangles have b replaced by a; reject the
            // collapse if any of them would turn over
            vertex* t1 = t->next(b);
            vertex* t2 = t->next(t1);
            vec3d curnrm = triangle_normal(b->pos(), t1->pos(), t2->pos());
            const vec3d newnrm = triangle_normal(a->pos(), t1->pos(), t2->pos());
            if (is_degenerate(curnrm, b->pos(), t1->pos(), t2->pos()))
                curnrm = ring;  // no reliable orientation of its own
            // turning over is never allowed; tilting is (a tilt limit here
            // blocks collapses that clear slivers on curved CAD parts),
            // except for a triangle hinged on a feature edge: tilting it
            // past the feature angle flattens or folds that crease, and a
            // later collapse along the crease can then drop it
            if (newnrm.dot(curnrm) <= 0.0)
                return;
            if (m_mesh.edge_is_feature(t1, t2) && !keeps_orientation(curnrm, newnrm))
                return;
            new_min = std::min(new_min, min_triangle_angle(a->pos(), t1->pos(), t2->pos()));
            // b's edges move to a; none may come out long enough to split
            for (const vertex* u : {t1, t2}) {
                const double limit = kSplitRatio * target_size((a->pos() + u->pos()) / 2.0);
                if ((a->pos() - u->pos()).length_squared() > limit * limit)
                    return;
            }

            if (m_mesh.edge_is_feature(b, t1))
                newfeatures.emplace_back(a, t1);
            if (m_mesh.edge_is_feature(b, t2))
                newfeatures.emplace_back(a, t2);

            rmtri.push_back(t);
            addtrivtx.push_back(a);
            addtrivtx.push_back(t1);
            addtrivtx.push_back(t2);
        }

        // The normal test above misses triangles that collapse flat (e.g.
        // three vertices along a straight feature line): their normals
        // vanish but can round to a tiny positive dot product.
        if (new_min < kMinCollapseAngle && new_min < old_min)
            return;

        // no low-quality triangle may come out with feature edges on all
        // three sides, unless the user added all three
        {
            auto feature_after = [&](const vertex* x, const vertex* y) {
                if (m_mesh.edge_is_feature(x, y))
                    return true;
                for (const auto& f : newfeatures)
                    if ((f.first == x && f.second == y) || (f.first == y && f.second == x))
                        return true;
                return false;
            };
            auto forced = [&](const vertex* x, const vertex* y) {
                return m_forced.count({std::min(x->id(), y->id()), std::max(x->id(), y->id())}) != 0;
            };
            for (size_t i = 0; i + 2 < addtrivtx.size(); i += 3) {
                const vertex *x = addtrivtx[i], *y = addtrivtx[i + 1], *z = addtrivtx[i + 2];
                if (min_triangle_angle(x->pos(), y->pos(), z->pos()) >= kLowQualityAngle)
                    continue;
                if (feature_after(x, y) && feature_after(y, z) && feature_after(z, x) &&
                    !(forced(x, y) && forced(y, z) && forced(z, x)))
                    return;
            }
        }

        if (update_mesh_guarded(rmtri, addtrivtx)) {
            m_mesh.remove_vertex(b);
            if (loop >= 0)
                m_loop_size[size_t(loop)]--;
            // b's feature edges carry over to a, except where the new edge
            // lies in a (nearly) flat region: when b was a bend of a
            // feature line, the new edge can cut across a face instead. Not
            // on a feature loop: its edges are features by selection, and
            // flat triangles there bridge the hole it rims (a counterbore
            // too shallow to resolve, say) rather than mark a lost crease.
            for (auto& f : newfeatures) {
                if (loop >= 0 || !is_nearly_coplanar(f.first, f.second))
                    m_mesh.mark_as_feature(f.first, f.second);
            }
        }
    }

    remesher_options                          m_opts;
    bool                                      m_features_only;
    double                                    m_feature_threshold;
    double                                    m_coplanar_threshold;
    double                                    m_closest_point_search_radius;
    geom::closest_point_on_mesh<double, vec3d> m_proj;
    input_surface                             m_surface;
    sizing_field                              m_sizing;
    curvature_field                           m_curvature;
    std::vector<int>                          m_home;  // vertex id -> input triangle (tracked projection), -1 if unknown
    feature_lines                             m_feature_lines;
    // label_features(): for each crease kept, keyed (a, b) with a->b in the
    // triangle on the first side, the normals of the surface on its sides
    std::map<std::pair<int, int>, std::pair<vec3d, vec3d>> m_crease_normals;
    // the user's added feature edges, as (min, max) vertex ids
    std::set<std::pair<int, int>> m_forced;
    std::unordered_set<int>                   m_feature_features;  // ids; see build_feature_lines()
    std::unordered_set<int>                   m_junctions;         // ids of input junctions
    std::unordered_map<std::int64_t, std::vector<vec3d>> m_end_cells;  // line ends by cell (find_line_ends)
    double                                    m_end_cell = 1.0;    // their cell size
    std::unordered_map<int, int>              m_loop_of;           // vertex id -> feature loop
    std::vector<int>                          m_loop_size;         // vertices on each feature loop
    mesh                                      m_mesh;
};

}  // namespace

namespace {

void check_options(const remesher_options& options) {
    if (!(options.target_edge_length > 0.0))
        throw std::invalid_argument("remesh: target_edge_length must be positive");
    if (options.iterations < 0)
        throw std::invalid_argument("remesh: iterations must be non-negative");
    if (!(options.curvature_angle >= 0.0))
        throw std::invalid_argument("remesh: curvature_angle must be non-negative");
    if (!(options.max_refinement >= 1.0))
        throw std::invalid_argument("remesh: max_refinement must be at least 1");
    if (!(options.align_min_angle >= 0.0 && options.align_min_angle <= 60.0))
        throw std::invalid_argument("remesh: align_min_angle must be between 0 and 60");
    if (!(options.feature_strip_width >= 0.0))
        throw std::invalid_argument("remesh: feature_strip_width must be non-negative");
    if (!(options.min_feature_length >= 0.0))
        throw std::invalid_argument("remesh: min_feature_length must be non-negative");
    if (options.min_loop_vertices < 0)
        throw std::invalid_argument("remesh: min_loop_vertices must be non-negative");
}

// The input with its vertices merged and its zero-area triangles flipped
// away, if the options say so; old_to_new
// receives each input vertex's index in it (-1 if dropped).
void merge_stage(const remesher_options& options, const std::vector<double>& coords, const std::vector<int>& tris,
                 std::vector<double>& out_coords, std::vector<int>& out_tris, std::vector<int>& old_to_new) {
    if (coords.size() % 3 != 0 || tris.size() % 3 != 0)
        throw std::invalid_argument("remesh: coords and tris must have a multiple of 3 entries");
    const int nverts = int(coords.size() / 3);
    out_coords = coords;
    out_tris = tris;
    if (options.merge_vertices) {
        merge_coincident_vertices(out_coords, out_tris, &old_to_new);
    } else {
        old_to_new.resize(size_t(nverts));
        for (int v = 0; v < nverts; v++)
            old_to_new[size_t(v)] = v;
    }
    if (options.flip_zero_area)
        flip_zero_area_triangles(out_coords, out_tris);
}

// Pairs of input vertex indices carried to the merged numbering; pairs that
// collapse or reference a dropped vertex are left out. Throws if an index is
// out of range.
std::vector<int> carry_pairs(const std::vector<int>& pairs, const std::vector<int>& old_to_new, const char* what) {
    if (pairs.size() % 2 != 0)
        throw std::invalid_argument(std::string("remesh: ") + what + " must hold pairs of indices");
    std::vector<int> out;
    for (size_t i = 0; i + 1 < pairs.size(); i += 2) {
        for (int id : {pairs[i], pairs[i + 1]})
            if (id < 0 || size_t(id) >= old_to_new.size())
                throw std::invalid_argument(std::string("remesh: ") + what + " references a vertex index out of range");
        const int a = old_to_new[size_t(pairs[i])], b = old_to_new[size_t(pairs[i + 1])];
        if (a >= 0 && b >= 0 && a != b)
            out.insert(out.end(), {a, b});
    }
    return out;
}

}  // namespace

void prepare_input(const remesher_options& options,
                   const std::vector<double>& coords, const std::vector<int>& tris,
                   std::vector<int>& out_tris) {
    std::vector<double> in_coords;
    std::vector<int> old_to_new;
    merge_stage(options, coords, tris, in_coords, out_tris, old_to_new);
    std::vector<int> new_to_old(in_coords.size() / 3, -1);
    for (size_t v = old_to_new.size(); v-- > 0;)
        if (old_to_new[v] >= 0)
            new_to_old[size_t(old_to_new[v])] = int(v);
    for (int& id : out_tris)
        id = new_to_old[size_t(id)];
}

void select_features(const remesher_options& options,
                     const std::vector<double>& coords, const std::vector<int>& tris,
                     feature_selection& out) {
    check_options(options);
    const threads_scope threads(options.multithreading);
    std::vector<double> in_coords;
    std::vector<int> in_tris, old_to_new;
    merge_stage(options, coords, tris, in_coords, in_tris, old_to_new);
    feature_edits edits;
    edits.added = carry_pairs(options.added_features, old_to_new, "added_features");
    edits.removed = carry_pairs(options.removed_features, old_to_new, "removed_features");
    const remesher rm(options, in_coords, in_tris, edits, true);
    rm.export_selection(out);
    // back to input vertex indices: the first input vertex of each
    std::vector<int> new_to_old(in_coords.size() / 3, -1);
    for (size_t v = old_to_new.size(); v-- > 0;)
        if (old_to_new[v] >= 0)
            new_to_old[size_t(old_to_new[v])] = int(v);
    for (std::vector<int>* list : {&out.features, &out.added, &out.crease_edges})
        for (int& id : *list)
            id = new_to_old[size_t(id)];
}

void remesh(const remesher_options& options,
            const std::vector<double>& coords, const std::vector<int>& tris, const feature_selection& selection,
            std::vector<double>& out_coords, std::vector<int>& out_tris, std::vector<int>& out_features) {
    check_options(options);
    const threads_scope threads(options.multithreading);
    prepared_input in;
    std::vector<int> old_to_new;
    merge_stage(options, coords, tris, in.coords, in.tris, old_to_new);
    in.features = carry_pairs(selection.features, old_to_new, "a selected feature");
    in.added = carry_pairs(selection.added, old_to_new, "a selected feature");
    if (selection.crease_sides.size() != 3 * selection.crease_edges.size())
        throw std::invalid_argument("remesh: crease_sides must hold 6 values per pair in crease_edges");
    // crease sides keyed in the merged numbering
    std::map<std::pair<int, int>, std::array<double, 6>> sides;
    for (size_t i = 0; i + 1 < selection.crease_edges.size(); i += 2) {
        const std::vector<int> e = carry_pairs({selection.crease_edges[i], selection.crease_edges[i + 1]}, old_to_new,
                                               "a selected crease");
        if (e.empty())
            continue;
        std::array<double, 6> v;
        std::copy_n(selection.crease_sides.begin() + long(3 * i), 6, v.begin());
        sides[{e[0], e[1]}] = v;
    }
    // a feature edge (a,b) replaced by (a,p) and (p,b): its sides carry over
    auto carry_sides = [&sides](const std::vector<int>& splits) {
        for (size_t i = 0; i + 2 < splits.size(); i += 3) {
            const int a = splits[i], b = splits[i + 1], p = splits[i + 2];
            for (const auto& [x, y, flip] : {std::tuple<int, int, bool>{a, b, false}, {b, a, true}}) {
                auto it = sides.find({x, y});
                if (it == sides.end())
                    continue;
                std::array<double, 6> v = it->second;
                if (flip)  // stored for (b,a): its first side is (a,b)'s second
                    v = {v[3], v[4], v[5], v[0], v[1], v[2]};
                sides.erase(it);
                sides[{a, p}] = v;
                sides[{p, b}] = v;
            }
        }
    };
    // the features stay where they are: planar flips flip a feature edge
    // only to remove a triangle with zero area lying along it, and cap
    // removal splits one only at a cap's apex; either way the feature
    // carries over to both halves
    if (options.flip_planar_input) {
        std::vector<int> splits;
        flip_planar_edges(in.coords, in.tris, nullptr, &in.features, &splits);
        carry_sides(splits);
    }
    if (options.remove_feature_caps) {
        std::vector<int> splits;
        remove_feature_caps(in.coords, in.tris, options.feature_angle, kCapTolerance * options.target_edge_length,
                            &in.added, &in.features, &splits);
        carry_sides(splits);
    }
    for (const auto& [e, v] : sides) {
        in.crease_edges.insert(in.crease_edges.end(), {e.first, e.second});
        in.crease_sides.insert(in.crease_sides.end(), v.begin(), v.end());
    }
    remesher rm(options, in);
    rm.run();
    out_coords.clear();
    out_tris.clear();
    out_features.clear();
    rm.get_mesh(out_coords, out_tris, &out_features);
}

void remesh(const remesher_options& options,
            const std::vector<double>& coords, const std::vector<int>& tris,
            std::vector<double>& out_coords, std::vector<int>& out_tris, std::vector<int>& out_features) {
    feature_selection selection;
    select_features(options, coords, tris, selection);
    remesh(options, coords, tris, selection, out_coords, out_tris, out_features);
}

void remesh(const remesher_options& options,
            const std::vector<double>& coords, const std::vector<int>& tris,
            std::vector<double>& out_coords, std::vector<int>& out_tris) {
    std::vector<int> features;
    remesh(options, coords, tris, out_coords, out_tris, features);
}

void find_feature_edges(const remesher_options& options,
                        const std::vector<double>& coords, const std::vector<int>& tris,
                        std::vector<int>& out_features) {
    feature_selection selection;
    select_features(options, coords, tris, selection);
    out_features = std::move(selection.features);
}

}  // namespace trimesh
