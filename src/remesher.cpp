#include "remesher.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <memory>
#include <stdexcept>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include <closest_point_on_mesh.h>

#include "mesh.h"
#include "planar_flip.h"

namespace trimesh {

namespace {

// an undirected edge stored as a pair of vertex ids, which (unlike
// pointers) stay valid if a vertex is deleted while edges are processed
using edge = std::pair<int, int>;

// Collapses may not leave the local worst angle below this (radians),
// unless it was already worse before.
constexpr double kMinCollapseAngle = 1.0 * pi / 180.0;

// An angle-improving flip must raise the smallest angle by more than this
// (radians), so rounding noise cannot make an edge flip back and forth.
constexpr double kMinFlipGain = 1e-6;

// Collapsing a pair of valence-5 vertices must leave every triangle around
// the merged vertex with all angles at least this (radians).
constexpr double kValenceCollapseAngle = 10.0 * pi / 180.0;

// Angle-improving flips only touch edges whose dihedral angle is below this
// fraction of the feature angle, so they reshape nearly flat regions only.
constexpr double kAngleFlipFraction = 0.2;


// Edges whose two triangles meet at a dihedral angle below this (radians)
// count as nearly coplanar: collapses never turn them into features.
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
        std::vector<int> stack = {tri};
        std::unordered_set<int> seen = {tri};
        vec3d best_q = origin;
        double best = std::numeric_limits<double>::infinity();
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
                m_found = t;
            }
            for (int k = 0; k < 3; k++)
                for (int u : m_vertex_tris[size_t(m_tris[3 * size_t(t) + size_t(k)])])
                    if (seen.insert(u).second)
                        stack.push_back(u);
        }
        tri = m_found;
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
    mutable int m_found = -1;
};

class remesher {
public:
    remesher(const remesher_options& opts, const std::vector<double>& coords, const std::vector<int>& tris)
        : m_opts(opts),
          m_feature_threshold(std::cos(opts.feature_angle * pi / 180.0)),
          // never stricter than the feature test itself
          m_coplanar_threshold(std::cos(std::min(kCoplanarAngle, opts.feature_angle * pi / 180.0))),
          m_angle_flip_threshold(std::cos(kAngleFlipFraction * opts.feature_angle * pi / 180.0)),
          m_closest_point_search_radius(2.0 * opts.target_edge_length) {
        build_mesh(coords, tris);
        label_features();
        build_feature_lines();
    }

    void run() {
        for (int i = 0; i < m_opts.iterations; i++) {
            if (m_opts.progress)
                m_opts.progress(i + 1, m_opts.iterations);
            update_edges();
            if (m_opts.collapse_valence5_pairs)
                collapse_valence5_pairs();
            smooth();
            smooth();
            if (m_opts.flip_for_angles)
                flip_for_angles();
            // last, so the angle flips don't undo it within the iteration
            if (m_opts.balance_valence)
                balance_valence();
            // after balancing, which can leave a vertex with valence 3 or 4;
            // valence-3 removal goes last and repeats, since removing a
            // vertex of either kind can leave a neighbour with valence 3
            if (m_opts.remove_valence4)
                remove_valence4_vertices();
            if (m_opts.remove_valence3)
                for (int pass = 0; pass < 10 && remove_valence3_vertices() > 0; pass++) {
                }
        }
    }

    void get_mesh(std::vector<double>& coords, std::vector<int>& tris) const {
        m_mesh.get_mesh(coords, tris);
    }

private:
    // Sizing field; uniform for now.
    double target_size(const vec3d& /*pos*/) const {
        return m_opts.target_edge_length;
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

    // the input triangle vertex v lies on, or -1 if not known
    int home(const vertex* v) const {
        auto it = m_home.find(v->id());
        return it == m_home.end() ? -1 : it->second;
    }

    // Records the input triangle under v, just placed at its current
    // position (already on the input), starting from triangle near_tri,
    // which contains origin.
    void set_home(const vertex* v, int near_tri, const vec3d& origin) {
        if (!m_opts.tracked_projection || near_tri < 0)
            return;
        m_surface.closest(v->pos(), near_tri, origin);
        m_home[v->id()] = near_tri;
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

        m_proj.initialize(vtxpos, tris);
        m_surface.build(vtxpos, tris);
        for (int i = 0; i < nverts; i++) {
            const int t = m_surface.triangle_of_vertex(i);
            if (t >= 0)
                m_home[vtx[size_t(i)]->id()] = t;
        }

        // triangles that would make the mesh non-manifold are dropped
        for (size_t i = 0; i + 2 < tris.size(); i += 3)
            m_mesh.add_triangle(vtx[tris[i + 0]], vtx[tris[i + 1]], vtx[tris[i + 2]]);
    }

    // Marks boundary edges, and edges whose dihedral angle exceeds the
    // feature threshold, as features.
    void label_features() {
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
                vec3d n1 = t->normal();
                vec3d n2 = n->normal();
                n1.normalize();
                n2.normalize();
                if (n1.dot(n2) < m_feature_threshold)
                    m_mesh.mark_as_feature(a, b);
            }
        }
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
                    n1 = twin->normal();
                    n1.normalize();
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

    // Tangential smoothing: moves each non-feature vertex towards the
    // area-weighted average of the centroids of its adjacent triangles,
    // but only within its tangent plane, then projects it back onto the
    // input surface. Dropping the normal component keeps vertices from
    // being pulled off the surface (and the projection from having to
    // pull them back, which can snap them onto sharp creases).
    void smooth() {
        for (auto& kv : m_mesh.vertices()) {
            vertex* v = kv.second;
            if (v->is_feature()) {
                slide_along_feature(v);
                continue;
            }

            vec3d target(0.0, 0.0, 0.0);
            vec3d normal(0.0, 0.0, 0.0);
            double wgt = 0.0;
            for (triangle* t : v->triangles()) {
                const vec3d n = t->normal();  // length is twice the area
                const double w = n.length();
                target += w * (t->vtx(0)->pos() + t->vtx(1)->pos() + t->vtx(2)->pos()) / 3.0;
                normal += n;
                wgt += w;
            }
            // isolated vertices (e.g. unreferenced in the input) have
            // no neighbourhood to average over
            if (wgt <= 0.0)
                continue;
            target /= wgt;

            vec3d move = target - v->pos();
            const double nn = normal.length_squared();
            if (nn > 0.0)
                move -= normal * (normal.dot(move) / nn);

            // Projection can snap a vertex next to a crease onto the crease
            // itself, flattening triangles it shares with vertices already
            // there. move_is_safe rejects that; try shorter steps before
            // giving up on the move.
            for (double step = 1.0; step > 0.1; step *= 0.5) {
                bool same_side;
                int tri;
                const vec3d p = project(v->pos() + step * move, v, normal, same_side, tri);
                if (same_side && move_is_safe(v, p)) {
                    v->pos() = p;
                    if (tri >= 0)
                        m_home[v->id()] = tri;
                    break;
                }
            }
        }
    }

    // Moves a feature vertex towards the midpoint of its two feature
    // neighbours, along the feature line only, then snaps it back onto the
    // input's feature lines. This evens out the spacing along features
    // without changing their shape. Feature-features (line ends,
    // junctions and sharp bends) stay fixed, as does any vertex whose move would flip a triangle, create a
    // degenerate one, or land on another vertex.
    void slide_along_feature(vertex* v) {
        if (is_feature_feature(v))
            return;
        const std::vector<vertex*> n = feature_neighbours(v);
        if (n.size() != 2)
            return;

        vec3d tangent = n[1]->pos() - n[0]->pos();
        if (tangent.normalize() <= 0.0)
            return;
        const vec3d target = (n[0]->pos() + n[1]->pos()) * 0.5;
        const vec3d moved = v->pos() + tangent * tangent.dot(target - v->pos());

        // stay on the stretch of feature line between the two neighbours
        const double reach = 0.5 * std::min((n[0]->pos() - v->pos()).length(), (n[1]->pos() - v->pos()).length());
        // the faces beside the feature line here, from one of its edges
        const triangle* s0 = m_mesh.tri_for_edge(v, n[1]);
        const triangle* s1 = m_mesh.tri_for_edge(n[1], v);
        const vec3d r0 = s0 ? s0->normal() : vec3d(0.0, 0.0, 0.0);
        const vec3d r1 = s1 ? s1->normal() : vec3d(0.0, 0.0, 0.0);
        vec3d p;
        if (!m_feature_lines.closest(moved, reach, r0, r1, p))
            return;
        if (move_is_safe(v, p)) {
            const vec3d was = v->pos();
            v->pos() = p;
            set_home(v, home(v), was);
        }
    }

    // True if the triangle with normal n (|n| = twice its area) and these
    // corners has zero area up to rounding.
    static bool is_degenerate(const vec3d& n, const vec3d& a, const vec3d& b, const vec3d& c) {
        const double l2 = std::max({(b - a).length_squared(), (c - b).length_squared(), (a - c).length_squared()});
        return n.length() <= 1e-10 * l2;
    }

    // True if v can move to p without landing on another vertex, flipping
    // one of its triangles, or making its neighbourhood degenerate (worst
    // angle under 1 degree, and worse than before). A projected point can
    // land exactly on an input corner a neighbour already holds, or on a
    // crease next to vertices already on it.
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
        return !(new_min < kMinCollapseAngle && new_min < old_min);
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
                if (id0 < id1)
                    edge_list.push_back(edge(id0, id1));
            }
        }

        for (const edge& e : edge_list) {
            // earlier operations in this pass may have removed the
            // edge's vertices or triangles
            vertex* a = m_mesh.find_vertex(e.first);
            vertex* b = m_mesh.find_vertex(e.second);
            if (!a || !b)
                continue;
            triangle* t0 = m_mesh.tri_for_edge(a, b);
            triangle* t1 = m_mesh.tri_for_edge(b, a);
            if (!t0 || !t1)
                continue;

            if (try_flip(a, b, t0, t1))
                continue;

            const double len_sq = (a->pos() - b->pos()).length_squared();
            const double ts = target_size((a->pos() + b->pos()) / 2.0);

            if (len_sq > (2.0 * ts) * (2.0 * ts) && try_split(a, b, t0, t1))
                continue;

            if (len_sq < (0.5 * ts) * (0.5 * ts))
                try_collapse(a, b);
        }
    }

    // Flips edge (a,b) to (c,d) if the quad formed by its two triangles is
    // convex, the flip improves vertex valences (and, next to features, the
    // minimum angle) and it creates no fold or new feature edge. Returns
    // true if the edge was flipped.
    bool try_flip(vertex* a, vertex* b, triangle* t0, triangle* t1) {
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
        if (!should_flip || !flip_keeps_shape(a, b, c, d))
            return false;

        return update_mesh_guarded({t0, t1}, {a, d, c, b, c, d});
    }

    // Splits edge (a,b) at its midpoint, projected onto the input surface,
    // or for feature edges onto the input's feature lines. Returns true if
    // the edge was eligible for splitting.
    bool try_split(vertex* a, vertex* b, triangle* t0, triangle* t1) {
        const bool is_feature_edge = m_mesh.edge_is_feature(a, b);
        if (is_feature_edge && !m_opts.refine_features)
            return false;

        vertex* c = t0->other(a, b);
        vertex* d = t1->other(a, b);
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
            // lines, so put this one on a line now. Searching no farther than half the
            // edge keeps the point between a and b; if no feature line is
            // that close, keep the midpoint.
            vec3d on_line;
            const double len = (b->pos() - a->pos()).length();
            if (m_feature_lines.closest(mid, std::min(0.5 * len, 4.0 * m_opts.target_edge_length), t0->normal(),
                                        t1->normal(), on_line) &&
                !near_existing_vertex(on_line, a, b, 1e-3 * len))
                pos = on_line;
        }
        // Projection can put the new vertex in line with existing ones (e.g.
        // snap it onto a sharp crease), making a new triangle degenerate;
        // keep the plain midpoint then.
        if (split_min_angle(a, b, c, d, pos) < kMinCollapseAngle &&
            split_min_angle(a, b, c, d, mid) > split_min_angle(a, b, c, d, pos))
            pos = mid;
        // The midpoint of an edge that cuts across a gap in the input (e.g.
        // between two points on the rim of a hole) projects sideways onto
        // the rim, which can turn a new triangle over; fall back to the
        // midpoint, and don't split if that fails too.
        if (!split_keeps_orientation(a, b, c, d, t0, t1, pos)) {
            if (!split_keeps_orientation(a, b, c, d, t0, t1, mid))
                return false;
            pos = mid;
        }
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
                m_home[m->id()] = tri;
            else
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
            m_home[a->id()] = tri;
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
    void remove_valence4_vertices() {
        std::vector<int> ids;
        for (auto& kv : m_mesh.vertices())
            if (!kv.second->is_feature() && kv.second->valence() == 4)
                ids.push_back(kv.second->id());
        for (int id : ids)
            if (vertex* v = m_mesh.find_vertex(id))
                try_remove_valence4(v);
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

    // Flips nearly flat edges (dihedral below kAngleFlipFraction of the
    // feature angle, before and after) where that raises the smallest angle
    // of the two triangles, repeating until no flip helps (or a pass limit
    // is reached). A flip is skipped if it would fold the surface or push
    // any edge of the quad past the feature angle: flips may tidy the
    // triangulation but never create a crease.
    void flip_for_angles() {
        for (int pass = 0; pass < 10; pass++) {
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
            int flips = 0;
            for (const edge& e : edge_list) {
                vertex* a = m_mesh.find_vertex(e.first);
                vertex* b = m_mesh.find_vertex(e.second);
                if (a && b && try_angle_flip(a, b))
                    flips++;
            }
            if (flips == 0)
                break;
        }
    }

    // Flips edge (a,b), shared by (a,b,c) and (b,a,d), to (c,d) under the
    // conditions described at flip_for_angles().
    bool try_angle_flip(vertex* a, vertex* b) {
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

        // only nearly flat edges, and only to a nearly flat diagonal
        if (!within_flip_angle(triangle_normal(a->pos(), b->pos(), c->pos()),
                               triangle_normal(b->pos(), a->pos(), d->pos())) ||
            !within_flip_angle(triangle_normal(a->pos(), d->pos(), c->pos()),
                               triangle_normal(b->pos(), c->pos(), d->pos())))
            return false;

        const vec3d &pa = a->pos(), &pb = b->pos(), &pc = c->pos(), &pd = d->pos();
        const double before = std::min(min_triangle_angle(pa, pb, pc), min_triangle_angle(pb, pa, pd));
        const double after = std::min(min_triangle_angle(pa, pd, pc), min_triangle_angle(pb, pc, pd));
        if (!(after > before + kMinFlipGain))
            return false;

        if (!flip_keeps_shape(a, b, c, d))
            return false;
        return update_mesh_guarded({t0, t1}, {a, d, c, b, c, d});
    }

    // True if triangles with normals n0 and n1 meet at a dihedral angle
    // below kAngleFlipFraction of the feature angle.
    bool within_flip_angle(vec3d n0, vec3d n1) const {
        if (n0.normalize() <= 0.0 || n1.normalize() <= 0.0)
            return false;
        return n0.dot(n1) >= m_angle_flip_threshold;
    }

    // For flipping edge (a,b), shared by (a,b,c) and (b,a,d), to (c,d):
    // true if the new triangles (a,d,c) and (b,c,d) face the same way as
    // the old pair (no fold), and neither the new edge nor any edge of the
    // quad that is not already a feature would exceed the feature angle.
    bool flip_keeps_shape(vertex* a, vertex* b, vertex* c, vertex* d) const {
        const vec3d &pa = a->pos(), &pb = b->pos(), &pc = c->pos(), &pd = d->pos();
        const vec3d old_n = triangle_normal(pa, pb, pc) + triangle_normal(pb, pa, pd);
        vec3d m0 = triangle_normal(pa, pd, pc), m1 = triangle_normal(pb, pc, pd);
        if (m0.dot(old_n) <= 0.0 || m1.dot(old_n) <= 0.0)
            return false;
        if (m0.normalize() <= 0.0 || m1.normalize() <= 0.0)
            return false;
        if (m0.dot(m1) < m_feature_threshold)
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
            // triangles using both a and b disappear in the collapse
            if (t->has_vertex(a)) {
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
            // blocks collapses that clear slivers on curved CAD parts)
            if (newnrm.dot(curnrm) <= 0.0)
                return;
            new_min = std::min(new_min, min_triangle_angle(a->pos(), t1->pos(), t2->pos()));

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

        if (update_mesh_guarded(rmtri, addtrivtx)) {
            m_mesh.remove_vertex(b);
            if (loop >= 0)
                m_loop_size[size_t(loop)]--;
            // b's feature edges carry over to a, except where the new edge
            // lies in a (nearly) flat region: when b was a bend of a
            // feature line, the new edge can cut across a face instead
            for (auto& f : newfeatures) {
                if (!is_nearly_coplanar(f.first, f.second))
                    m_mesh.mark_as_feature(f.first, f.second);
            }
        }
    }

    remesher_options                          m_opts;
    double                                    m_feature_threshold;
    double                                    m_coplanar_threshold;
    double                                    m_angle_flip_threshold;  // cos of the dihedral limit
    double                                    m_closest_point_search_radius;
    geom::closest_point_on_mesh<double, vec3d> m_proj;
    input_surface                             m_surface;
    std::unordered_map<int, int>              m_home;  // vertex id -> input triangle (tracked projection)
    feature_lines                             m_feature_lines;
    std::unordered_set<int>                   m_feature_features;  // ids; see build_feature_lines()
    std::unordered_set<int>                   m_junctions;         // ids of input junctions
    std::unordered_map<int, int>              m_loop_of;           // vertex id -> feature loop
    std::vector<int>                          m_loop_size;         // vertices on each feature loop
    mesh                                      m_mesh;
};

}  // namespace

void remesh(const remesher_options& options,
            const std::vector<double>& coords, const std::vector<int>& tris,
            std::vector<double>& out_coords, std::vector<int>& out_tris) {
    if (!(options.target_edge_length > 0.0))
        throw std::invalid_argument("remesh: target_edge_length must be positive");
    if (options.iterations < 0)
        throw std::invalid_argument("remesh: iterations must be non-negative");
    if (options.min_loop_vertices < 0)
        throw std::invalid_argument("remesh: min_loop_vertices must be non-negative");
    if (coords.size() % 3 != 0 || tris.size() % 3 != 0)
        throw std::invalid_argument("remesh: coords and tris must have a multiple of 3 entries");

    std::vector<int> flipped;
    if (options.flip_planar_input) {
        flipped = tris;
        flip_planar_edges(coords, flipped);
    }
    remesher rm(options, coords, options.flip_planar_input ? flipped : tris);
    rm.run();

    out_coords.clear();
    out_tris.clear();
    rm.get_mesh(out_coords, out_tris);
}

}  // namespace trimesh
