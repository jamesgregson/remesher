#include "remesher/merge_vertices.h"

#include <algorithm>
#include <array>
#include <cstdint>
#include <cstring>
#include <stdexcept>
#include <unordered_map>
#include <unordered_set>

namespace trimesh {

namespace {

struct point_key {
    std::array<std::uint64_t, 3> bits;
    bool operator==(const point_key& o) const { return bits == o.bits; }
};

struct point_hash {
    size_t operator()(const point_key& k) const {
        std::uint64_t h = 1469598103934665603ULL;
        for (std::uint64_t b : k.bits) h = (h ^ b) * 1099511628211ULL;
        return size_t(h ^ (h >> 32));
    }
};

struct triple_hash {
    size_t operator()(const std::array<int, 3>& t) const {
        std::uint64_t h = 1469598103934665603ULL;
        for (int v : t) h = (h ^ std::uint32_t(v)) * 1099511628211ULL;
        return size_t(h ^ (h >> 32));
    }
};

point_key key_of(const double* p) {
    point_key k;
    for (int i = 0; i < 3; i++) {
        const double x = p[i] + 0.0;  // -0.0 and 0.0 are the same point
        std::memcpy(&k.bits[size_t(i)], &x, sizeof x);
    }
    return k;
}

}  // namespace

int merge_coincident_vertices(std::vector<double>& coords, std::vector<int>& tris, std::vector<int>* old_to_new) {
    if (coords.size() % 3 != 0 || tris.size() % 3 != 0)
        throw std::invalid_argument("merge_coincident_vertices: coords and tris must have a multiple of 3 entries");
    const int nverts = int(coords.size() / 3);
    for (int id : tris)
        if (id < 0 || id >= nverts)
            throw std::invalid_argument("merge_coincident_vertices: triangle references a vertex index out of range");

    // each vertex -> the first vertex at its position
    std::vector<int> rep(static_cast<size_t>(nverts));
    std::unordered_map<point_key, int, point_hash> first;
    first.reserve(size_t(nverts));
    int merged = 0;
    for (int v = 0; v < nverts; v++) {
        const auto [it, inserted] = first.emplace(key_of(&coords[3 * size_t(v)]), v);
        rep[size_t(v)] = it->second;
        if (!inserted) merged++;
    }
    if (merged == 0) {
        if (old_to_new) {
            // unchanged: every vertex keeps its index
            old_to_new->resize(size_t(nverts));
            for (int v = 0; v < nverts; v++) (*old_to_new)[size_t(v)] = v;
        }
        return 0;
    }

    // remap triangles, dropping collapsed ones and repeats of a vertex set
    std::vector<int> out_tris;
    out_tris.reserve(tris.size());
    std::unordered_set<std::array<int, 3>, triple_hash> seen;  // sorted corners
    for (size_t i = 0; i + 2 < tris.size(); i += 3) {
        const std::array<int, 3> t = {rep[size_t(tris[i])], rep[size_t(tris[i + 1])], rep[size_t(tris[i + 2])]};
        if (t[0] == t[1] || t[1] == t[2] || t[0] == t[2]) continue;
        std::array<int, 3> s = t;
        std::sort(s.begin(), s.end());
        if (!seen.insert(s).second) continue;
        out_tris.insert(out_tris.end(), t.begin(), t.end());
    }

    // keep only referenced vertices, in their original order
    std::vector<int> new_id(static_cast<size_t>(nverts), -1);
    for (int id : out_tris) new_id[size_t(id)] = 0;
    std::vector<double> out_coords;
    int next = 0;
    for (int v = 0; v < nverts; v++) {
        if (new_id[size_t(v)] < 0) continue;
        new_id[size_t(v)] = next++;
        out_coords.insert(out_coords.end(), coords.begin() + 3 * v, coords.begin() + 3 * v + 3);
    }
    for (int& id : out_tris) id = new_id[size_t(id)];
    if (old_to_new) {
        old_to_new->resize(size_t(nverts));
        for (int v = 0; v < nverts; v++) (*old_to_new)[size_t(v)] = new_id[size_t(rep[size_t(v)])];
    }

    coords.swap(out_coords);
    tris.swap(out_tris);
    return merged;
}

}  // namespace trimesh
