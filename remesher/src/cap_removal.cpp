#include "remesher/cap_removal.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <set>
#include <stdexcept>
#include <unordered_map>
#include <utility>

#include "remesher/vec3.h"

namespace trimesh {

namespace {

using vec3d = geom::vec3<double>;

constexpr double kPi = 3.14159265358979323846;
constexpr double kCapSmallest = 1.0 * kPi / 180.0;  // a cap's smallest angle is below this
constexpr double kCapLargest = 150.0 * kPi / 180.0;  // and its largest above this
// constraint planes outweigh the area-weighted face planes by this factor
constexpr double kConstraintWeight = 1e3;
constexpr int kMaxPasses = 10;

std::uint64_t key(int a, int b) { return (std::uint64_t(std::uint32_t(a)) << 32) | std::uint32_t(b); }

// interior angles at the three corners; zeros if a side has no length
std::array<double, 3> angles(const vec3d& p0, const vec3d& p1, const vec3d& p2) {
    const vec3d p[3] = {p0, p1, p2};
    std::array<double, 3> out{};
    for (int k = 0; k < 3; k++) {
        const vec3d u = p[(k + 1) % 3] - p[k], v = p[(k + 2) % 3] - p[k];
        const double s = u.cross(v).length(), c = u.dot(v);
        out[size_t(k)] = (s == 0.0 && c == 0.0) ? 0.0 : std::atan2(s, c);
    }
    return out;
}

// a quadric: the sum of w (n.x + d)^2 over planes
struct quadric {
    double a[3][3] = {};
    double b[3] = {};
    double c = 0.0;
    void add_plane(const vec3d& n, double d, double w) {
        for (int i = 0; i < 3; i++) {
            for (int j = 0; j < 3; j++) a[i][j] += w * n[i] * n[j];
            b[i] += w * n[i] * d;
        }
        c += w * d * d;
    }
    double operator()(const vec3d& x) const {
        double e = c;
        for (int i = 0; i < 3; i++) {
            for (int j = 0; j < 3; j++) e += x[i] * a[i][j] * x[j];
            e += 2.0 * b[i] * x[i];
        }
        return e;
    }
    // the minimiser, if the system is well conditioned
    bool minimum(vec3d& x) const {
        const double det = a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1]) -
                           a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0]) +
                           a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0]);
        const double scale = a[0][0] + a[1][1] + a[2][2];
        if (!(scale > 0.0) || std::abs(det) <= 1e-9 * scale * scale * scale) return false;
        double inv[3][3];
        inv[0][0] = (a[1][1] * a[2][2] - a[1][2] * a[2][1]) / det;
        inv[0][1] = (a[0][2] * a[2][1] - a[0][1] * a[2][2]) / det;
        inv[0][2] = (a[0][1] * a[1][2] - a[0][2] * a[1][1]) / det;
        inv[1][0] = (a[1][2] * a[2][0] - a[1][0] * a[2][2]) / det;
        inv[1][1] = (a[0][0] * a[2][2] - a[0][2] * a[2][0]) / det;
        inv[1][2] = (a[0][2] * a[1][0] - a[0][0] * a[1][2]) / det;
        inv[2][0] = (a[1][0] * a[2][1] - a[1][1] * a[2][0]) / det;
        inv[2][1] = (a[0][1] * a[2][0] - a[0][0] * a[2][1]) / det;
        inv[2][2] = (a[0][0] * a[1][1] - a[0][1] * a[1][0]) / det;
        for (int i = 0; i < 3; i++) x[i] = -(inv[i][0] * b[0] + inv[i][1] * b[1] + inv[i][2] * b[2]);
        return true;
    }
};

class cap_remover {
public:
    cap_remover(std::vector<double>& coords, std::vector<int>& tris, double feature_angle, double tolerance,
                const std::vector<int>* fixed, std::vector<int>* features, std::vector<int>* splits)
        : m_coords(coords), m_tris(tris), m_crease(std::cos(feature_angle * kPi / 180.0)), m_tol(tolerance),
          m_features_out(features), m_splits(splits) {
        if (features) {
            m_given = true;
            for (size_t i = 0; i + 1 < features->size(); i += 2)
                m_features.insert({std::min((*features)[i], (*features)[i + 1]), std::max((*features)[i], (*features)[i + 1])});
        }
        const int nverts = int(coords.size() / 3);
        for (int id : tris)
            if (id < 0 || id >= nverts)
                throw std::invalid_argument("remove_feature_caps: triangle references a vertex index out of range");
        m_vt.assign(size_t(nverts), {});
        std::unordered_map<std::uint64_t, int> uses;  // undirected edge -> triangles on it
        for (int t = 0; t < num_tris(); t++) {
            for (int k = 0; k < 3; k++) {
                const int a = vtx(t, k), b = vtx(t, k + 1);
                // a directed edge used twice (non-manifold, or inconsistent
                // orientation) or an edge with more than two triangles:
                // caps touching it are left alone
                if (!m_half.emplace(key(a, b), t).second || ++uses[key(std::min(a, b), std::max(a, b))] > 2)
                    m_fixed.insert({std::min(a, b), std::max(a, b)});
                m_vt[size_t(a)].push_back(t);
            }
        }
        if (fixed)
            for (size_t i = 0; i + 1 < fixed->size(); i += 2)
                m_fixed.insert({std::min((*fixed)[i], (*fixed)[i + 1]), std::max((*fixed)[i], (*fixed)[i + 1])});
    }

    int run() {
        int removed = 0;
        for (int pass = 0; pass < kMaxPasses; pass++) {
            // caps touching the crease network, thinnest first
            std::vector<std::pair<double, int>> caps;
            for (int t = 0; t < num_tris(); t++) {
                if (!alive(t) || !is_cap(t)) continue;
                bool touches = false;
                for (int k = 0; k < 3 && !touches; k++) touches = is_crease(vtx(t, k), vtx(t, k + 1));
                if (touches) caps.emplace_back(smallest_angle(t), t);
            }
            std::sort(caps.begin(), caps.end());
            int made = 0;
            for (const auto& [angle, t] : caps)
                if (alive(t) && is_cap(t) && try_remove(t)) made++;
            removed += made;
            if (made == 0) break;
        }
        // drop deleted triangles
        std::vector<int> out;
        out.reserve(m_tris.size());
        for (int t = 0; t < num_tris(); t++)
            if (alive(t)) out.insert(out.end(), {vtx(t, 0), vtx(t, 1), vtx(t, 2)});
        m_tris.swap(out);
        if (m_features_out) {
            m_features_out->clear();
            for (const auto& [a, b] : m_features) m_features_out->insert(m_features_out->end(), {a, b});
        }
        return removed;
    }

private:
    int num_tris() const { return int(m_tris.size() / 3); }
    int vtx(int t, int k) const { return m_tris[3 * size_t(t) + size_t(k % 3)]; }
    bool alive(int t) const { return m_tris[3 * size_t(t)] >= 0; }
    vec3d pos(int v) const { return {m_coords[3 * size_t(v)], m_coords[3 * size_t(v) + 1], m_coords[3 * size_t(v) + 2]}; }
    void set_pos(int v, const vec3d& p) {
        for (int k = 0; k < 3; k++) m_coords[3 * size_t(v) + size_t(k)] = p[k];
    }
    int tri(int a, int b) const {
        auto it = m_half.find(key(a, b));
        return it == m_half.end() ? -1 : it->second;
    }
    int third(int t, int a, int b) const {
        for (int k = 0; k < 3; k++)
            if (vtx(t, k) != a && vtx(t, k) != b) return vtx(t, k);
        return -1;
    }
    vec3d normal(int t) const { return (pos(vtx(t, 1)) - pos(vtx(t, 0))).cross(pos(vtx(t, 2)) - pos(vtx(t, 0))); }
    std::array<double, 3> tri_angles(int t) const { return angles(pos(vtx(t, 0)), pos(vtx(t, 1)), pos(vtx(t, 2))); }
    double smallest_angle(int t) const {
        const auto a = tri_angles(t);
        return std::min({a[0], a[1], a[2]});
    }
    static bool cap_angles(const std::array<double, 3>& a) {
        return std::min({a[0], a[1], a[2]}) < kCapSmallest && std::max({a[0], a[1], a[2]}) > kCapLargest;
    }
    bool is_cap(int t) const { return cap_angles(tri_angles(t)); }
    // a triangle whose normal means nothing: smallest angle below 1 degree
    bool unreliable(int t) const { return smallest_angle(t) < kCapSmallest; }

    // boundary, or one of the given features, or (none given) a dihedral
    // angle above the feature angle
    bool is_crease(int a, int b) const {
        const int t0 = tri(a, b), t1 = tri(b, a);
        if (t0 < 0 || t1 < 0) return true;
        if (m_given) return m_features.count({std::min(a, b), std::max(a, b)}) != 0;
        vec3d n0 = normal(t0), n1 = normal(t1);
        if (n0.normalize() <= 0.0 || n1.normalize() <= 0.0) return true;
        return n0.dot(n1) < m_crease;
    }
    // a crease not made by a triangle with a meaningless normal
    bool is_real_crease(int a, int b) const {
        const int t0 = tri(a, b), t1 = tri(b, a);
        if ((t0 >= 0 && unreliable(t0)) || (t1 >= 0 && unreliable(t1))) return false;
        return is_crease(a, b);
    }
    bool fixed(int a, int b) const { return m_fixed.count({std::min(a, b), std::max(a, b)}) != 0; }

    // Inserts the apex of cap t into the opposite edge (see
    // remove_feature_caps()); false, changing nothing, if not allowed.
    bool try_remove(int t) {
        const auto ang = tri_angles(t);
        const int k = int(std::max_element(ang.begin(), ang.end()) - ang.begin());
        const int p = vtx(t, k), a = vtx(t, k + 1), b = vtx(t, k + 2);  // t holds p->a->b
        if (fixed(p, a) || fixed(a, b) || fixed(b, p)) return false;
        // a cap with no area: any triangle with area that replaces it is
        // better, even a cap
        const bool no_area = normal(t).length_squared() == 0.0;
        const int x_tri = tri(b, a);  // holds b->a->x
        const int x = x_tri >= 0 ? third(x_tri, a, b) : -1;
        if (x_tri >= 0) {
            if (x == p || tri(p, x) >= 0 || tri(x, p) >= 0) return false;  // would not stay manifold
        }

        // planes the apex must stay near: its other triangles and the split one
        struct plane {
            vec3d n;
            double d;
        };
        std::vector<plane> planes;
        quadric q;
        double weight = 0.0;
        auto add_face = [&](int f) {
            vec3d n = normal(f);
            const double area2 = n.normalize();
            if (area2 <= 0.0 || unreliable(f)) return;
            const double d = -n.dot(pos(vtx(f, 0)));
            planes.push_back({n, d});
            q.add_plane(n, d, area2);
            weight = std::max(weight, area2);
        };
        for (int f : m_vt[size_t(p)])
            if (f != t && alive(f)) add_face(f);
        if (x_tri >= 0) add_face(x_tri);
        if (planes.empty()) return false;

        // creases at the apex not made by caps: lines it must stay on
        std::vector<std::pair<vec3d, vec3d>> lines;  // point, unit direction
        std::set<int> neighbours;
        for (int f : m_vt[size_t(p)])
            if (f != t && alive(f))
                for (int j = 0; j < 3; j++)
                    if (vtx(f, j) != p) neighbours.insert(vtx(f, j));
        for (int other : neighbours) {
            if (!is_real_crease(p, other)) continue;
            vec3d dir = pos(other) - pos(p);
            if (dir.normalize() <= 0.0) continue;
            lines.push_back({pos(p), dir});
            for (int g : {tri(p, other), tri(other, p)}) {
                if (g < 0) continue;
                vec3d n = normal(g);
                if (n.normalize() <= 0.0) continue;
                vec3d m = n.cross(dir);
                if (m.normalize() <= 0.0) continue;
                q.add_plane(m, -m.dot(pos(p)), kConstraintWeight * weight);
            }
        }

        // where to put the apex: the quadric's minimum, or the best of the
        // apex, its foot on the edge and halfway between
        const vec3d pa = pos(a), pb = pos(b), pp = pos(p);
        vec3d ab = pb - pa;
        const double ab2 = ab.length_squared();
        if (ab2 <= 0.0) return false;
        const vec3d foot = pa + ab * std::clamp((pp - pa).dot(ab) / ab2, 0.0, 1.0);
        std::vector<vec3d> candidates = {pp, foot, (pp + foot) * 0.5};
        vec3d best_q;
        if (q.minimum(best_q)) candidates.push_back(best_q);
        vec3d target = candidates[0];
        double best = std::numeric_limits<double>::infinity();
        for (const vec3d& c : candidates) {
            const double e = q(c);
            if (e < best) {
                best = e;
                target = c;
            }
        }

        // the apex may move at most the tolerance from those planes and lines
        for (const plane& pl : planes)
            if (std::abs(pl.n.dot(target) + pl.d) > m_tol) return false;
        for (const auto& [origin, dir] : lines) {
            const vec3d r = target - origin;
            if ((r - dir * r.dot(dir)).length() > m_tol) return false;
        }

        // try it: move the apex, split the triangle across the edge
        const std::vector<int> around = m_vt[size_t(p)];
        std::vector<std::pair<int, vec3d>> before;  // normals of the triangles that change
        for (int f : around)
            if (f != t && alive(f)) before.emplace_back(f, normal(f));
        const vec3d x_normal = x_tri >= 0 ? normal(x_tri) : vec3d(0, 0, 0);
        std::vector<char> was_cap, was_unreliable;
        for (const auto& [f, n] : before) {
            was_cap.push_back(is_cap(f) ? 1 : 0);
            was_unreliable.push_back(unreliable(f) ? 1 : 0);
        }

        set_pos(p, target);
        bool ok = true;
        for (size_t i = 0; i < before.size() && ok; i++) {
            const int f = before[i].first;
            const vec3d n = normal(f);
            if (n.length_squared() <= 0.0 && before[i].second.length_squared() > 0.0) ok = false;  // lost its area
            else if (!was_unreliable[i] && n.dot(before[i].second) <= 0.0) ok = false;
            else if (!was_cap[i] && is_cap(f) && !no_area) ok = false;
        }
        if (ok && x_tri >= 0) {
            const vec3d px = pos(x);
            for (const auto& [u, w] : {std::pair<int, int>{b, p}, std::pair<int, int>{p, a}}) {
                const vec3d n = (pos(w) - pos(u)).cross(px - pos(u));
                if (n.length_squared() <= 0.0 || n.dot(x_normal) <= 0.0 ||
                    (cap_angles(angles(pos(u), pos(w), px)) && !no_area))
                    ok = false;
            }
        }
        if (!ok) {
            set_pos(p, pp);
            return false;
        }

        // commit: the cap's slot becomes (b,p,x), the split triangle (p,a,x)
        auto unlink = [&](int f) {
            for (int j = 0; j < 3; j++) {
                m_half.erase(key(vtx(f, j), vtx(f, j + 1)));
                auto& list = m_vt[size_t(vtx(f, j))];
                list.erase(std::remove(list.begin(), list.end(), f), list.end());
            }
        };
        auto link = [&](int f, int u, int v, int w) {
            m_tris[3 * size_t(f)] = u;
            m_tris[3 * size_t(f) + 1] = v;
            m_tris[3 * size_t(f) + 2] = w;
            for (int j = 0; j < 3; j++) {
                m_half[key(vtx(f, j), vtx(f, j + 1))] = f;
                m_vt[size_t(vtx(f, j))].push_back(f);
            }
        };
        // a feature on the edge split carries over to its two halves
        if (m_given && m_features.erase({std::min(a, b), std::max(a, b)})) {
            m_features.insert({std::min(a, p), std::max(a, p)});
            m_features.insert({std::min(p, b), std::max(p, b)});
        }
        if (m_splits) m_splits->insert(m_splits->end(), {a, b, p});
        unlink(t);
        if (x_tri >= 0) {
            unlink(x_tri);
            link(t, b, p, x);
            link(x_tri, p, a, x);
        } else {
            m_tris[3 * size_t(t)] = m_tris[3 * size_t(t) + 1] = m_tris[3 * size_t(t) + 2] = -1;
        }
        return true;
    }

    std::vector<double>& m_coords;
    std::vector<int>& m_tris;
    double m_crease;  // cosine of the feature angle
    double m_tol;
    std::unordered_map<std::uint64_t, int> m_half;  // directed edge -> triangle
    std::vector<std::vector<int>> m_vt;             // vertex -> triangles
    std::set<std::pair<int, int>> m_fixed;
    bool m_given = false;
    std::set<std::pair<int, int>> m_features;  // given crease network (min, max)
    std::vector<int>* m_features_out;
    std::vector<int>* m_splits;
};

}  // namespace

int remove_feature_caps(std::vector<double>& coords, std::vector<int>& tris, double feature_angle, double tolerance,
                        const std::vector<int>* fixed_edges, std::vector<int>* features, std::vector<int>* splits) {
    if (coords.size() % 3 != 0 || tris.size() % 3 != 0)
        throw std::invalid_argument("remove_feature_caps: coords and tris must have a multiple of 3 entries");
    if (!(tolerance > 0.0)) return 0;
    return cap_remover(coords, tris, feature_angle, tolerance, fixed_edges, features, splits).run();
}

}  // namespace trimesh
