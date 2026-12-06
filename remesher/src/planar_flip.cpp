#include "remesher/planar_flip.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <deque>
#include <stdexcept>
#include <unordered_map>
#include <unordered_set>
#include <utility>

#include "remesher/vec3.h"

namespace trimesh {

namespace {

using vec3d = geom::vec3<double>;

// Two triangles count as coplanar if the far corner of one lies within this
// distance of the other's plane, relative to the longest edge of the quad.
// Loose enough for coordinates written with about six significant digits,
// tight enough that a flip never visibly changes the surface.
constexpr double kPlanarTolerance = 1e-6;

// Two triangles that both have area must also meet within this dihedral
// angle (radians). The distance test alone passes a very thin triangle whose
// far corner sits just off the shared edge even when it is steeply tilted,
// e.g. a narrow chamfer strip, and flipping that edge would erase a crease.
constexpr double kPlanarAngle = 1.0 * 3.14159265358979323846 / 180.0;

// A flip must raise the smallest angle by more than this (radians), so that
// rounding noise between equally good diagonals (e.g. four points on a
// circle) cannot make an edge flip back and forth.
constexpr double kMinGain = 1e-9;

std::uint64_t key(int a, int b) {
    return (std::uint64_t(std::uint32_t(a)) << 32) | std::uint32_t(b);
}

// angle at a in triangle abc; atan2 stays accurate for slivers
double corner_angle(const vec3d& a, const vec3d& b, const vec3d& c) {
    const vec3d u = b - a, v = c - a;
    return std::atan2(u.cross(v).length(), u.dot(v));
}

double min_angle(const vec3d& a, const vec3d& b, const vec3d& c) {
    return std::min({corner_angle(a, b, c), corner_angle(b, c, a), corner_angle(c, a, b)});
}

class flipper {
public:
    flipper(const std::vector<double>& coords, std::vector<int>& tris) : m_tris(tris) {
        const int nverts = int(coords.size() / 3);
        for (size_t i = 0; i + 2 < coords.size(); i += 3)
            m_pos.emplace_back(coords[i], coords[i + 1], coords[i + 2]);
        for (int id : tris)
            if (id < 0 || id >= nverts)
                throw std::invalid_argument("flip_planar_edges: triangle references a vertex index out of range");

        for (int t = 0; t < num_tris(); t++) {
            for (int k = 0; k < 3; k++) {
                const int a = vtx(t, k), b = vtx(t, k + 1);
                // a directed edge used twice means a non-manifold edge or
                // inconsistent orientation: never touch it
                if (!m_half.emplace(key(a, b), t).second)
                    m_fixed.insert(key(std::min(a, b), std::max(a, b)));
            }
        }
    }

    // never flip edge (a, b)
    void fix(int a, int b) { m_fixed.insert(key(std::min(a, b), std::max(a, b))); }
    // flip only to remove a triangle with zero area lying along the edge
    bool zero_area_only = false;
    // flip feature edge (a, b) only to remove a triangle with zero area on it
    void feature(int a, int b) { m_features.insert(key(std::min(a, b), std::max(a, b))); }
    // the features after the flips, as pairs
    std::vector<int> features() const {
        std::vector<int> out;
        for (std::uint64_t k : m_features) out.insert(out.end(), {int(k >> 32), int(k & 0xffffffffu)});
        return out;
    }
    std::vector<int> splits;  // (a, b, c) for each feature edge flipped away

    int run() {
        std::deque<std::pair<int, int>> queue;
        for (int t = 0; t < num_tris(); t++)
            for (int k = 0; k < 3; k++)
                if (vtx(t, k) < vtx(t, k + 1))
                    queue.emplace_back(vtx(t, k), vtx(t, k + 1));

        // each flip strictly improves the sorted angle list, so this ends;
        // the cap only guards against rounding pathologies
        const long long max_flips = 100LL * num_tris() + 1000;
        int flips = 0;
        while (!queue.empty() && flips < max_flips) {
            const auto [a, b] = queue.front();
            queue.pop_front();
            if (try_flip(a, b)) {
                flips++;
                // the quad's outer edges may now be worth flipping
                const int c = m_last_c, d = m_last_d;
                for (auto e : {std::make_pair(a, c), std::make_pair(c, b), std::make_pair(b, d),
                               std::make_pair(d, a)})
                    queue.push_back(e);
            }
        }
        return flips;
    }

private:
    int num_tris() const { return int(m_tris.size() / 3); }
    int vtx(int t, int k) const { return m_tris[3 * t + k % 3]; }

    int tri(int a, int b) const {
        auto it = m_half.find(key(a, b));
        return it == m_half.end() ? -1 : it->second;
    }

    // the corner of triangle t that is neither a nor b
    int third(int t, int a, int b) const {
        for (int k = 0; k < 3; k++)
            if (vtx(t, k) != a && vtx(t, k) != b)
                return vtx(t, k);
        return -1;
    }

    // Flips edge (a,b), shared by triangles (a,b,c) and (b,a,d), to (c,d)
    // if the two are coplanar, the quad a-d-b-c is convex and the flip
    // raises the smallest angle.
    bool try_flip(int a, int b) {
        if (m_fixed.count(key(std::min(a, b), std::max(a, b))))
            return false;
        const int t0 = tri(a, b), t1 = tri(b, a);
        if (t0 < 0 || t1 < 0 || t0 == t1)
            return false;  // boundary edge, or the edge no longer exists
        const int c = third(t0, a, b), d = third(t1, a, b);
        if (c < 0 || d < 0 || c == d || tri(c, d) >= 0 || tri(d, c) >= 0)
            return false;

        const vec3d &pa = m_pos[a], &pb = m_pos[b], &pc = m_pos[c], &pd = m_pos[d];
        const double len = std::max({(pb - pa).length(), (pc - pa).length(), (pc - pb).length(),
                                     (pd - pa).length(), (pd - pb).length()});
        if (len <= 0.0)
            return false;

        // the plane of the larger triangle; the other's apex must lie on it
        const vec3d n0 = (pb - pa).cross(pc - pa), n1 = (pa - pb).cross(pd - pb);
        const bool use0 = n0.length() >= n1.length();
        vec3d n = use0 ? n0 : n1;
        if (n.normalize() <= 0.0)
            return false;
        const double off_plane = std::abs(n.dot((use0 ? pd : pc) - pa));
        if (off_plane > kPlanarTolerance * len)
            return false;
        // a triangle with zero area has no direction of its own, so only
        // the distance test applies to it
        const double zero = 1e-10 * len * len;
        if (n0.length() > zero && n1.length() > zero) {
            vec3d u0 = n0, u1 = n1;
            u0.normalize();
            u1.normalize();
            if (u0.dot(u1) < std::cos(kPlanarAngle))
                return false;
        }

        // Neither triangle may face the other way (a fold), and both new
        // triangles must face the same way as the plane: then (c,d) is an
        // interior diagonal of a convex quad. One old triangle may have
        // zero area (d on segment ab); flipping that away is the point.
        const double tiny = 1e-12 * len * len;
        if (n0.dot(n) < -tiny || n1.dot(n) < -tiny)
            return false;
        if ((pa - pc).cross(pd - pc).dot(n) <= tiny || (pb - pd).cross(pc - pd).dot(n) <= tiny)
            return false;

        if (zero_area_only) {
            // one triangle with zero area, its third corner inside (a,b);
            // the other with area (then the flip keeps its plane)
            const bool z0 = n0.length() <= zero, z1 = n1.length() <= zero;
            if (z0 == z1)
                return false;
            const vec3d ab = pb - pa;
            const double s = ((z0 ? pc : pd) - pa).dot(ab) / ab.length_squared();
            if (!(s > 0.0 && s < 1.0))
                return false;
        }

        const double before = std::min(min_angle(pa, pb, pc), min_angle(pb, pa, pd));
        const double after = std::min(min_angle(pc, pa, pd), min_angle(pd, pb, pc));
        if (!(after > before + kMinGain))
            return false;

        // a feature edge goes only if one of its triangles has zero area
        // with its third corner on the edge, which keeps the line covered
        int middle = -1;
        const bool is_feature = m_features.count(key(std::min(a, b), std::max(a, b))) != 0;
        if (is_feature) {
            const vec3d ab = pb - pa;
            for (const auto& [m, nm] : {std::pair<int, const vec3d*>{c, &n0}, {d, &n1}}) {
                if (nm->length() > zero) continue;
                const double s = (m_pos[m] - pa).dot(ab) / ab.length_squared();
                if (s > 0.0 && s < 1.0) middle = m;
            }
            if (middle < 0)
                return false;
        }

        // t0 becomes (c,a,d) and t1 becomes (d,b,c), keeping orientation
        m_half.erase(key(a, b));
        m_half.erase(key(b, a));
        set_tri(t0, c, a, d);
        set_tri(t1, d, b, c);
        m_last_c = c;
        m_last_d = d;
        if (is_feature) {
            m_features.erase(key(std::min(a, b), std::max(a, b)));
            m_features.insert(key(std::min(a, middle), std::max(a, middle)));
            m_features.insert(key(std::min(middle, b), std::max(middle, b)));
            splits.insert(splits.end(), {a, b, middle});
        }
        return true;
    }

    void set_tri(int t, int x, int y, int z) {
        m_tris[3 * t] = x;
        m_tris[3 * t + 1] = y;
        m_tris[3 * t + 2] = z;
        m_half[key(x, y)] = t;
        m_half[key(y, z)] = t;
        m_half[key(z, x)] = t;
    }

    std::vector<int>& m_tris;
    std::vector<vec3d> m_pos;
    std::unordered_map<std::uint64_t, int> m_half;  // directed edge -> triangle
    std::unordered_set<std::uint64_t> m_fixed;      // undirected edges never flipped
    std::unordered_set<std::uint64_t> m_features;   // undirected; see feature()
    int m_last_c = -1, m_last_d = -1;
};

}  // namespace

int flip_zero_area_triangles(const std::vector<double>& coords, std::vector<int>& tris) {
    if (tris.size() % 3 != 0)
        throw std::invalid_argument("flip_zero_area_triangles: tris must have a multiple of 3 entries");
    flipper f(coords, tris);
    f.zero_area_only = true;
    return f.run();
}

int flip_planar_edges(const std::vector<double>& coords, std::vector<int>& tris, const std::vector<int>* fixed_edges,
                      std::vector<int>* features, std::vector<int>* splits) {
    if (tris.size() % 3 != 0)
        throw std::invalid_argument("flip_planar_edges: tris must have a multiple of 3 entries");
    flipper f(coords, tris);
    if (fixed_edges)
        for (size_t i = 0; i + 1 < fixed_edges->size(); i += 2)
            f.fix((*fixed_edges)[i], (*fixed_edges)[i + 1]);
    if (features)
        for (size_t i = 0; i + 1 < features->size(); i += 2)
            f.feature((*features)[i], (*features)[i + 1]);
    const int flips = f.run();
    if (features)
        *features = f.features();
    if (splits)
        *splits = f.splits;
    return flips;
}

}  // namespace trimesh
