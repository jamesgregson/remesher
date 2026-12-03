#include "remesher.h"

#include <cmath>
#include <memory>
#include <stdexcept>
#include <utility>
#include <vector>

#include <closest_point_on_mesh.h>

#include "mesh.h"

namespace trimesh {

namespace {

// an undirected edge stored as a pair of vertex ids, which (unlike
// pointers) stay valid if a vertex is deleted while edges are processed
using edge = std::pair<int, int>;

class remesher {
public:
    remesher(const remesher_options& opts, const std::vector<double>& coords, const std::vector<int>& tris)
        : m_opts(opts),
          m_feature_threshold(std::cos(opts.feature_angle * pi / 180.0)),
          m_closest_point_search_radius(2.0 * opts.target_edge_length) {
        build_mesh(coords, tris);
        label_features();
    }

    void run() {
        for (int i = 0; i < m_opts.iterations; i++) {
            if (m_opts.progress)
                m_opts.progress(i + 1, m_opts.iterations);
            update_edges();
            smooth();
            smooth();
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

    // Moves each non-feature vertex to the area-weighted average of the
    // centroids of its adjacent triangles, then projects it back onto
    // the input surface.
    void smooth() {
        for (auto& kv : m_mesh.vertices()) {
            vertex* v = kv.second;
            if (v->is_feature())
                continue;

            vec3d vpos(0.0, 0.0, 0.0);
            double wgt = 0.0;
            for (triangle* t : v->triangles()) {
                const double w = t->normal().length();
                vpos += w * (t->vtx(0)->pos() + t->vtx(1)->pos() + t->vtx(2)->pos()) / 3.0;
                wgt += w;
            }
            // isolated vertices (e.g. unreferenced in the input) have
            // no neighbourhood to average over
            if (wgt <= 0.0)
                continue;
            vpos /= wgt;

            v->pos() = project(vpos);
        }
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
    // convex and the flip improves vertex valences (and, next to features,
    // the minimum angle). Returns true if the edge was a flip candidate.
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
        if (!should_flip)
            return false;

        update_mesh_guarded({t0, t1}, {a, d, c, b, c, d});
        return true;
    }

    // Splits edge (a,b) at its midpoint, projected onto the input surface.
    // Returns true if the edge was eligible for splitting.
    bool try_split(vertex* a, vertex* b, triangle* t0, triangle* t1) {
        const bool is_feature_edge = m_mesh.edge_is_feature(a, b);
        if (is_feature_edge && !m_opts.refine_features)
            return false;

        vertex* c = t0->other(a, b);
        vertex* d = t1->other(a, b);
        vertex* m = m_mesh.add_vertex((a->pos() + b->pos()) * 0.5);
        m->pos() = project(m->pos());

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

    // Collapses edge (a,b) by merging b into a, unless that would flip a
    // triangle or alter a feature.
    void try_collapse(vertex* a, vertex* b) {
        const bool is_feature_edge = m_mesh.edge_is_feature(a, b);
        if (is_feature_edge && !m_opts.coarsen_features)
            return;
        // moving b along a non-feature edge would distort b's features
        if (!is_feature_edge && b->is_feature())
            return;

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

            if (m_mesh.edge_is_feature(b, t1))
                newfeatures.emplace_back(a, t1);
            if (m_mesh.edge_is_feature(b, t2))
                newfeatures.emplace_back(a, t2);

            rmtri.push_back(t);
            addtrivtx.push_back(a);
            addtrivtx.push_back(t1);
            addtrivtx.push_back(t2);
        }

        if (update_mesh_guarded(rmtri, addtrivtx)) {
            m_mesh.remove_vertex(b);
            for (auto& f : newfeatures)
                m_mesh.mark_as_feature(f.first, f.second);
        }
    }

    remesher_options                          m_opts;
    double                                    m_feature_threshold;
    double                                    m_closest_point_search_radius;
    geom::closest_point_on_mesh<double, vec3d> m_proj;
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

    remesher rm(options, coords, tris);
    rm.run();

    out_coords.clear();
    out_tris.clear();
    rm.get_mesh(out_coords, out_tris);
}

}  // namespace trimesh
