#include "remesher.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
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

// Input feature vertices where the feature line turns by more than this
// (radians) are corners: they stay fixed instead of sliding along the line.
constexpr double kCornerAngle = 45.0 * pi / 180.0;

// Edges whose two triangles meet at a dihedral angle below this (radians)
// count as nearly coplanar: collapses never turn them into features.
constexpr double kCoplanarAngle = 10.0 * pi / 180.0;

// The input's feature edges (sharp creases and boundaries) as line
// segments, bucketed in a uniform grid for closest-point queries. New
// feature vertices are placed on these so features keep their original
// shape instead of drifting onto the neighbouring faces.
class feature_lines {
public:
    void build(std::vector<std::pair<vec3d, vec3d>> segments, double cell_size) {
        m_segments = std::move(segments);
        m_cell = cell_size;
        m_grid.clear();
        for (size_t i = 0; i < m_segments.size(); i++) {
            // record every cell the segment passes through by sampling it
            // at half-cell steps; queries also search one extra cell ring,
            // which covers segments that only clip a cell's corner
            const vec3d a = m_segments[i].first, ab = m_segments[i].second - a;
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

    // Closest point to p on any feature segment no farther than radius.
    // Returns false if there is none.
    bool closest(const vec3d& p, double radius, vec3d& out) const {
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
                        const vec3d q = closest_on_segment(m_segments[size_t(i)], p);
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
    static vec3d closest_on_segment(const std::pair<vec3d, vec3d>& s, const vec3d& p) {
        const vec3d ab = s.second - s.first;
        const double len2 = ab.length_squared();
        const double t = len2 > 0.0 ? std::clamp(ab.dot(p - s.first) / len2, 0.0, 1.0) : 0.0;
        return s.first + ab * t;
    }
    int coord(double v) const { return int(std::floor(v / m_cell)); }
    static std::uint64_t pack(int x, int y, int z) {
        const auto u = [](int v) { return std::uint64_t(std::uint32_t(v + (1 << 20)) & 0x1FFFFF); };
        return (u(x) << 42) | (u(y) << 21) | u(z);
    }
    std::uint64_t cell_key(const vec3d& p) const { return pack(coord(p[0]), coord(p[1]), coord(p[2])); }

    std::vector<std::pair<vec3d, vec3d>> m_segments;
    std::unordered_map<std::uint64_t, std::vector<int>> m_grid;
    double m_cell = 1.0;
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

    vec3d project(const vec3d& p) const {
        vec3d nrm;
        return m_proj(p, m_closest_point_search_radius, nrm);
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
        std::vector<std::pair<vec3d, vec3d>> segments;
        for (auto& kv : m_mesh.triangles()) {
            const triangle* t = kv.second;
            for (int i = 0; i < 3; i++) {
                const vertex* a = t->vtx(i);
                const vertex* b = t->vtx((i + 1) % 3);
                // each interior edge once; boundary edges have no twin
                if (m_mesh.edge_is_feature(a, b) && (a->id() < b->id() || !m_mesh.tri_for_edge(b, a)))
                    segments.emplace_back(a->pos(), b->pos());
            }
        }
        // cells about the size of the edges that get split, so a query
        // touches only a few of them
        m_feature_lines.build(std::move(segments), 2.0 * m_opts.target_edge_length);

        // Corners of the feature network stay fixed: ends and junctions of
        // feature lines (not exactly two feature edges), and sharp bends.
        for (auto& kv : m_mesh.vertices()) {
            const vertex* v = kv.second;
            if (!v->is_feature())
                continue;
            const std::vector<vertex*> n = feature_neighbours(v);
            bool corner = n.size() != 2;
            if (!corner) {
                vec3d in = v->pos() - n[0]->pos(), out = n[1]->pos() - v->pos();
                corner = in.normalize() <= 0.0 || out.normalize() <= 0.0 ||
                         std::acos(std::clamp(in.dot(out), -1.0, 1.0)) > kCornerAngle;
            }
            if (corner)
                m_corners.insert(v->id());
        }
    }

    // The vertices joined to v by feature edges.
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
                const vec3d p = project(v->pos() + step * move);
                if (move_is_safe(v, p)) {
                    v->pos() = p;
                    break;
                }
            }
        }
    }

    // Moves a feature vertex towards the midpoint of its two feature
    // neighbours, along the feature line only, then snaps it back onto the
    // input's feature lines. This evens out the spacing along features
    // without changing their shape. Corners, line ends and junctions stay
    // fixed, as does any vertex whose move would flip a triangle, create a
    // degenerate one, or land on another vertex.
    void slide_along_feature(vertex* v) {
        if (m_corners.count(v->id()))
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
        vec3d p;
        if (!m_feature_lines.closest(moved, reach, p))
            return;
        if (move_is_safe(v, p))
            v->pos() = p;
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
        for (const triangle* t : v->triangles()) {
            const vertex* b = t->next(v);
            const vertex* c = t->next(b);
            const vec3d cur = triangle_normal(v->pos(), b->pos(), c->pos());
            const vec3d next = triangle_normal(p, b->pos(), c->pos());
            // an already degenerate triangle has no reliable orientation
            if (!is_degenerate(cur, v->pos(), b->pos(), c->pos()) && next.dot(cur) <= 0.0)
                return false;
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
        if (!is_feature_edge) {
            pos = project(mid);
        } else {
            // Feature vertices never move once placed, so put them on the
            // original feature line now. Searching no farther than half the
            // edge keeps the point between a and b; if no feature line is
            // that close, keep the midpoint.
            vec3d on_line;
            const double len = (b->pos() - a->pos()).length();
            if (m_feature_lines.closest(mid, std::min(0.5 * len, 4.0 * m_opts.target_edge_length), on_line) &&
                !near_existing_vertex(on_line, a, b, 1e-3 * len))
                pos = on_line;
        }
        vertex* m = m_mesh.add_vertex(pos);
        // Projection can put the new vertex in line with existing ones (e.g.
        // snap it onto a sharp crease), making a new triangle degenerate;
        // keep the plain midpoint then.
        if (split_min_angle(a, b, c, d, m->pos()) < kMinCollapseAngle &&
            split_min_angle(a, b, c, d, mid) > split_min_angle(a, b, c, d, m->pos()))
            m->pos() = mid;

        if (update_mesh_guarded({t0, t1}, {a, m, c, a, d, m, b, m, d, b, c, m})) {
            if (is_feature_edge) {
                m_mesh.mark_as_feature(a, m);
                m_mesh.mark_as_feature(m, b);
            }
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

        const vec3d p = project((a->pos() + b->pos()) * 0.5);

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
        m_mesh.remove_vertex(b);
        return true;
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

    // Collapses edge (a,b) by merging b into a, unless that would flip a
    // triangle, create a degenerate one, or alter a feature.
    void try_collapse(vertex* a, vertex* b) {
        // b is the vertex that disappears. Don't let a corner of the feature
        // network be merged into an ordinary vertex, which would round the
        // corner off. Two corners closer than the collapse length are detail
        // below the target resolution, so one of them may go.
        if (m_corners.count(b->id()) && !m_corners.count(a->id()))
            std::swap(a, b);
        const bool is_feature_edge = m_mesh.edge_is_feature(a, b);
        if (is_feature_edge && !m_opts.coarsen_features)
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
        for (triangle* t : b->triangles()) {
            // triangles using both a and b disappear in the collapse
            if (t->has_vertex(a)) {
                rmtri.push_back(t);
                continue;
            }
            // the remaining triangles have b replaced by a; reject the
            // collapse if any of them would flip over
            vertex* t1 = t->next(b);
            vertex* t2 = t->next(t1);
            const vec3d curnrm = triangle_normal(b->pos(), t1->pos(), t2->pos());
            const vec3d newnrm = triangle_normal(a->pos(), t1->pos(), t2->pos());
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
            // b's feature edges carry over to a, except where the new edge
            // lies in a (nearly) flat region: when b was a corner of a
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
    feature_lines                             m_feature_lines;
    std::unordered_set<int>                   m_corners;  // ids of fixed feature vertices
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
