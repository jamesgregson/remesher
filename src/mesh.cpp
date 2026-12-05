#include "mesh.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace trimesh {

vec3d triangle_angles(const vec3d& A, const vec3d& B, const vec3d& C) {
    const double a = (B - C).length();
    const double b = (A - C).length();
    const double c = (A - B).length();
    const double cosalpha = std::max(-1.0, std::min(1.0, (b * b + c * c - a * a) / (2.0 * b * c)));
    const double cosbeta  = std::max(-1.0, std::min(1.0, (a * a + c * c - b * b) / (2.0 * a * c)));
    const double cosgamma = std::max(-1.0, std::min(1.0, (a * a + b * b - c * c) / (2.0 * a * b)));
    const vec3d ret(std::acos(cosalpha), std::acos(cosbeta), std::acos(cosgamma));
    // degenerate (zero-length edge) triangles produce NaNs or angles
    // that do not sum to pi
    if (!(std::abs(ret[0] + ret[1] + ret[2] - pi) <= 1e-5)) {
        return vec3d(0, 0, 0);
    }
    return ret;
}

vertex* triangle::other(const vertex* a, const vertex* b) const {
    int cnt = 0;
    vertex* oth = nullptr;
    for (vertex* v : m_vtx) {
        if (v == a || v == b)
            cnt++;
        else
            oth = v;
    }
    return cnt == 2 ? oth : nullptr;
}

mesh::~mesh() {
    for (auto& kv : m_tris) delete kv.second;
    for (auto& kv : m_verts) delete kv.second;
}

vertex* mesh::add_vertex(const vec3d& pos) {
    vertex* v = new vertex(m_next_vertex_id++, pos);
    m_verts[v->id()] = v;
    return v;
}

void mesh::remove_vertex(vertex* v) {
    if (v->valence() != 0)
        throw std::logic_error("remove_vertex: vertex is still connected");
    m_verts.erase(v->id());
    delete v;
}

vertex* mesh::find_vertex(int id) const {
    auto it = m_verts.find(id);
    return it != m_verts.end() ? it->second : nullptr;
}

bool mesh::has_vertex(const vertex* v) const {
    return v && find_vertex(v->id()) == v;
}

triangle* mesh::add_triangle(vertex* a, vertex* b, vertex* c) {
    if (tri_for_edge(a, b) || tri_for_edge(b, c) || tri_for_edge(c, a))
        return nullptr;
    if (a == b || a == c || b == c)
        throw std::logic_error("add_triangle: triangle has duplicated vertices");
    if (!has_vertex(a) || !has_vertex(b) || !has_vertex(c))
        throw std::logic_error("add_triangle: triangle references unknown vertices");
    for (triangle* t : a->triangles()) {
        if (t->has_vertex(b) && t->has_vertex(c))
            throw std::logic_error("add_triangle: triangle would be duplicated");
    }

    triangle* t = new triangle(m_next_triangle_id++, a, b, c);
    m_tris[t->id()] = t;
    a->add_triangle(t);
    b->add_triangle(t);
    c->add_triangle(t);
    m_tri_for_edge[halfedge_key(a, b)] = t;
    m_tri_for_edge[halfedge_key(b, c)] = t;
    m_tri_for_edge[halfedge_key(c, a)] = t;
    if (!check_mesh_pointers(t))
        throw std::logic_error("add_triangle: mesh pointers incorrect");
    return t;
}

void mesh::remove_triangle(triangle* t) {
    vertex* a = t->vtx(0);
    vertex* b = t->vtx(1);
    vertex* c = t->vtx(2);

    m_tris.erase(t->id());
    a->remove_triangle(t);
    b->remove_triangle(t);
    c->remove_triangle(t);
    m_tri_for_edge.erase(halfedge_key(a, b));
    m_tri_for_edge.erase(halfedge_key(b, c));
    m_tri_for_edge.erase(halfedge_key(c, a));
    delete t;
}

bool mesh::has_triangle(const triangle* t) const {
    if (!t) return false;
    auto it = m_tris.find(t->id());
    return it != m_tris.end() && it->second == t;
}

triangle* mesh::tri_for_edge(const vertex* a, const vertex* b) const {
    auto it = m_tri_for_edge.find(halfedge_key(a, b));
    return it != m_tri_for_edge.end() ? it->second : nullptr;
}

void mesh::mark_as_feature(vertex* a, vertex* b) {
    a->set_feature(true);
    b->set_feature(true);
    m_features.insert(edge_key(a, b));
}

bool mesh::edge_is_feature(const vertex* a, const vertex* b) const {
    return m_features.count(edge_key(a, b)) != 0;
}

void mesh::get_mesh(std::vector<double>& coords, std::vector<int>& tris, std::vector<int>* features) const {
    const int base = static_cast<int>(coords.size() / 3);
    std::map<const vertex*, int> vid;
    std::map<int, int> index_of_id;
    for (auto& kv : m_verts) {
        const vertex* v = kv.second;
        const int next_id = base + static_cast<int>(vid.size());
        vid[v] = next_id;
        index_of_id[v->id()] = next_id;
        coords.push_back(v->pos()[0]);
        coords.push_back(v->pos()[1]);
        coords.push_back(v->pos()[2]);
    }
    for (auto& kv : m_tris) {
        const triangle* t = kv.second;
        for (int i = 0; i < 3; i++)
            tris.push_back(vid[t->vtx(i)]);
    }
    if (features) {
        for (const halfedge& e : m_features) {
            // the set keeps pairs whose edge has since been split or
            // collapsed away; only edges still in the mesh count
            if (!m_tri_for_edge.count(e) && !m_tri_for_edge.count(halfedge(e.second, e.first)))
                continue;
            auto a = index_of_id.find(e.first), b = index_of_id.find(e.second);
            if (a != index_of_id.end() && b != index_of_id.end()) {
                features->push_back(a->second);
                features->push_back(b->second);
            }
        }
    }
}

bool mesh::check_local_mesh(const vertex* v) const {
    if (!has_vertex(v))
        return false;
    for (triangle* t : v->triangles()) {
        if (!has_triangle(t) || !t->has_vertex(v))
            return false;
        for (int i = 0; i < 3; i++) {
            // the edge must map back to this triangle...
            if (tri_for_edge(t->vtx(i), t->vtx((i + 1) % 3)) != t)
                return false;
            // ...and have a neighbouring triangle across it
            if (!tri_for_edge(t->vtx((i + 1) % 3), t->vtx(i)))
                return false;
        }
    }
    return true;
}

bool mesh::check_mesh() const {
    for (auto& kv : m_verts) {
        if (!check_local_mesh(kv.second))
            return false;
    }
    return true;
}

bool mesh::check_mesh_pointers(const triangle* t) const {
    for (int i = 0; i < 3; i++) {
        if (tri_for_edge(t->vtx(i), t->vtx((i + 1) % 3)) != t)
            return false;
        if (!t->vtx(i)->has_triangle(const_cast<triangle*>(t)))
            return false;
    }
    return true;
}

bool mesh::is_closed_manifold() const {
    for (auto& kv : m_tris) {
        const triangle* t = kv.second;
        if (!check_mesh_pointers(t))
            return false;
        for (int i = 0; i < 3; i++) {
            if (!tri_for_edge(t->vtx((i + 1) % 3), t->vtx(i)))
                return false;
        }
    }
    return true;
}

}  // namespace trimesh
