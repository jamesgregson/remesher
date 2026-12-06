#ifndef TRIMESH_MESH_H
#define TRIMESH_MESH_H

#include <atomic>
#include <cstdint>
#include <functional>
#include <set>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include "remesher/vec3.h"

namespace trimesh {

constexpr double pi = 3.14159265358979323846;

using vec3d = geom::vec3<double>;

class vertex;
class triangle;

// Orders mesh elements by their creation id rather than by address,
// so that iteration order (and therefore the output) is the same
// from run to run.
struct by_id {
    template <typename T>
    bool operator()(const T* a, const T* b) const {
        return a->id() < b->id();
    }
};

// Interior angles (radians) of triangle ABC at A, B and C respectively.
// Returns all zeros for degenerate triangles.
vec3d triangle_angles(const vec3d& A, const vec3d& B, const vec3d& C);

inline double min_component(const vec3d& v) {
    return std::min(v[0], std::min(v[1], v[2]));
}

// Smallest interior angle (radians) of triangle ABC.
inline double min_triangle_angle(const vec3d& A, const vec3d& B, const vec3d& C) {
    return min_component(triangle_angles(A, B, C));
}

// Unnormalized normal of triangle ABC; its length is twice the area.
inline vec3d triangle_normal(const vec3d& A, const vec3d& B, const vec3d& C) {
    return (B - A).cross(C - A);
}

class vertex {
public:
    using triangle_set = std::set<triangle*, by_id>;

    vertex(int id, const vec3d& p) : m_id(id), m_pos(p) {}

    int id() const { return m_id; }

    vec3d& pos() { return m_pos; }
    const vec3d& pos() const { return m_pos; }

    bool is_feature() const { return m_is_feature; }
    void set_feature(bool f) { m_is_feature = f; }

    const triangle_set& triangles() const { return m_tris; }
    bool has_triangle(triangle* t) const { return m_tris.count(t) != 0; }
    int valence() const { return static_cast<int>(m_tris.size()); }

private:
    friend class mesh;
    void add_triangle(triangle* t) { m_tris.insert(t); }
    void remove_triangle(triangle* t) { m_tris.erase(t); }

    int          m_id;
    vec3d        m_pos;
    triangle_set m_tris;
    bool         m_is_feature = false;
    // ids of the vertices it shares a feature edge with (once marked, an
    // edge stays listed even if later split or collapsed away)
    std::vector<int> m_feature_nbrs;
};

class triangle {
public:
    triangle(int id, vertex* a, vertex* b, vertex* c) : m_id(id), m_vtx{a, b, c} {}

    int id() const { return m_id; }

    vertex* vtx(int i) const { return m_vtx[i]; }

    bool has_vertex(const vertex* v) const {
        return m_vtx[0] == v || m_vtx[1] == v || m_vtx[2] == v;
    }

    // The vertex following v in counter-clockwise order, or nullptr
    // if v is not part of this triangle.
    vertex* next(const vertex* v) const {
        if (m_vtx[0] == v) return m_vtx[1];
        if (m_vtx[1] == v) return m_vtx[2];
        if (m_vtx[2] == v) return m_vtx[0];
        return nullptr;
    }

    // The vertex opposite edge (a,b), or nullptr if (a,b) is not an
    // edge of this triangle.
    vertex* other(const vertex* a, const vertex* b) const;

    vec3d normal() const { return triangle_normal(m_vtx[0]->pos(), m_vtx[1]->pos(), m_vtx[2]->pos()); }
    vec3d angles() const { return triangle_angles(m_vtx[0]->pos(), m_vtx[1]->pos(), m_vtx[2]->pos()); }

private:
    friend class mesh;
    int     m_id;
    vertex* m_vtx[3];
};

// Elements by id, for ids that are handed out in increasing order and never
// reused: a vector indexed by id, so lookup is constant time and iteration
// visits ids in increasing order. Iterating yields (id, element) pairs, as
// a std::map would; removed ids are skipped.
template <class T>
class id_table {
public:
    using value_type = std::pair<int, T*>;

    class const_iterator {
    public:
        const_iterator(const std::vector<value_type>* v, size_t i) : m_v(v), m_i(i) { skip(); }
        const value_type& operator*() const { return (*m_v)[m_i]; }
        const value_type* operator->() const { return &(*m_v)[m_i]; }
        const_iterator& operator++() {
            m_i++;
            skip();
            return *this;
        }
        bool operator==(const const_iterator& o) const { return m_i == o.m_i; }
        bool operator!=(const const_iterator& o) const { return m_i != o.m_i; }

    private:
        void skip() {
            while (m_i < m_v->size() && !(*m_v)[m_i].second)
                m_i++;
        }
        const std::vector<value_type>* m_v;
        size_t m_i;
    };

    const_iterator begin() const { return const_iterator(&m_slots, 0); }
    const_iterator end() const { return const_iterator(&m_slots, m_slots.size()); }
    size_t size() const { return m_count; }
    bool empty() const { return m_count == 0; }

    T* find(int id) const {
        return id >= 0 && size_t(id) < m_slots.size() ? m_slots[size_t(id)].second : nullptr;
    }
    // Inserting below the reserved size (see reserve) never reallocates,
    // so threads may insert and erase distinct ids at once.
    void insert(int id, T* x) {
        if (size_t(id) >= m_slots.size())
            m_slots.resize(size_t(id) + 1, value_type(-1, nullptr));
        if (!m_slots[size_t(id)].second)
            m_count++;
        m_slots[size_t(id)] = value_type(id, x);
    }
    void erase(int id) {
        if (find(id)) {
            m_slots[size_t(id)].second = nullptr;
            m_count--;
        }
    }
    void reserve(size_t ids) {
        if (ids > m_slots.size())
            m_slots.resize(ids, value_type(-1, nullptr));
    }
    void clear() {
        m_slots.clear();
        m_count = 0;
    }

private:
    std::vector<value_type> m_slots;
    std::atomic<size_t> m_count{0};
};

// A manifold triangle mesh with adjacency, supporting local edits.
//
// Vertices and triangles are identified by a creation id that is never
// reused, so ids remain safe to hold across operations that delete
// elements (unlike pointers, whose addresses can be recycled).
class mesh {
public:
    using vertex_map   = id_table<vertex>;
    using triangle_map = id_table<triangle>;

    mesh() = default;
    ~mesh();

    // the mesh owns its vertices and triangles, so it cannot be copied
    mesh(const mesh&) = delete;
    mesh& operator=(const mesh&) = delete;

    const vertex_map&   vertices() const { return m_verts; }
    const triangle_map& triangles() const { return m_tris; }

    vertex* add_vertex(const vec3d& pos);

    // Removes an unconnected vertex; throws if triangles still use it.
    void remove_vertex(vertex* v);

    // The vertex with the given id, or nullptr if it has been removed.
    vertex* find_vertex(int id) const;

    bool has_vertex(const vertex* v) const;

    // Adds triangle (a,b,c). Returns nullptr, leaving the mesh unchanged,
    // if any of its directed edges is already in use (i.e. the triangle
    // would make the mesh non-manifold).
    triangle* add_triangle(vertex* a, vertex* b, vertex* c);

    void remove_triangle(triangle* t);

    bool has_triangle(const triangle* t) const;

    // The triangle containing directed edge a->b, or nullptr.
    triangle* tri_for_edge(const vertex* a, const vertex* b) const;

    void mark_as_feature(vertex* a, vertex* b);
    bool edge_is_feature(const vertex* a, const vertex* b) const;

    // Appends the mesh as flat xyz coordinates and 0-based triangle indices,
    // and, if features is given, its feature edges as pairs of indices into
    // coords (only those that are still edges of the mesh).
    void get_mesh(std::vector<double>& coords, std::vector<int>& tris, std::vector<int>* features = nullptr) const;

    // Ids for elements created on one thread while other threads change
    // other parts of the mesh: a range of vertex ids and one of triangle
    // ids, taken in advance (take_ids) so the ids are the same however the
    // threads are scheduled. While a thread has one set (use_ids), the
    // vertices and triangles it adds take their ids from it.
    struct id_block {
        int next_vertex = 0, end_vertex = 0;
        int next_triangle = 0, end_triangle = 0;
        int vertices_left() const { return end_vertex - next_vertex; }
        int triangles_left() const { return end_triangle - next_triangle; }
    };
    id_block take_ids(int vertices, int triangles);
    static void use_ids(id_block* block);
    int next_vertex_id() const { return m_next_vertex_id; }

    // Renumbers vertices and triangles 0, 1, 2, ... in their current id
    // order, closing the gaps left by removed elements and unused ids.
    // Orders by id are unchanged. old_to_new receives each old vertex id's
    // new id (-1 if none).
    void compact_ids(std::vector<int>& old_to_new);

    // Consistency checks, useful for debugging and tests.
    bool check_local_mesh(const vertex* v) const;
    bool check_mesh() const;
    bool check_mesh_pointers(const triangle* t) const;
    bool is_closed_manifold() const;

private:
    vertex_map   m_verts;
    triangle_map m_tris;
    int          m_next_vertex_id = 0;
    int          m_next_triangle_id = 0;


};

}  // namespace trimesh

#endif
