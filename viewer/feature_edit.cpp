#include "feature_edit.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <map>
#include <unordered_map>

namespace viewer {

namespace {


struct position_hash {
    size_t operator()(const std::array<std::uint64_t, 3>& k) const {
        std::uint64_t h = 1469598103934665603ULL;
        for (std::uint64_t b : k) h = (h ^ b) * 1099511628211ULL;
        return size_t(h ^ (h >> 32));
    }
};

float point_segment_distance(float px, float py, float ax, float ay, float bx, float by) {
    const float dx = bx - ax, dy = by - ay;
    const float l2 = dx * dx + dy * dy;
    float t = l2 > 0.f ? ((px - ax) * dx + (py - ay) * dy) / l2 : 0.f;
    t = std::clamp(t, 0.f, 1.f);
    const float qx = ax + t * dx - px, qy = ay + t * dy - py;
    return std::sqrt(qx * qx + qy * qy);
}

}  // namespace

void feature_editor::build(const mesh_data& m, const double origin[3], bool merge) {
    mesh_ = &m;
    merge_ = merge;
    const int n = m.num_vertices();
    pos_.resize(m.coords.size());
    for (size_t i = 0; i < m.coords.size(); i++) pos_[i] = m.coords[i] - origin[i % 3];

    canon_.resize(size_t(n));
    if (merge) {
        // the first vertex at each exact position, as merge_coincident_vertices
        std::unordered_map<std::array<std::uint64_t, 3>, int, position_hash> first;
        for (int v = 0; v < n; v++) {
            std::array<std::uint64_t, 3> k;
            for (int c = 0; c < 3; c++) {
                const double x = m.coords[3 * size_t(v) + size_t(c)] + 0.0;  // -0 is 0
                std::memcpy(&k[size_t(c)], &x, sizeof x);
            }
            canon_[size_t(v)] = first.emplace(k, v).first->second;
        }
    } else {
        for (int v = 0; v < n; v++) canon_[size_t(v)] = v;
    }

    // edges, and which have one triangle (boundaries)
    tris_.clear();
    std::map<edge_key, int> uses;
    for (size_t t = 0; t + 2 < m.tris.size(); t += 3) {
        const int c[3] = {canon_[size_t(m.tris[t])], canon_[size_t(m.tris[t + 1])], canon_[size_t(m.tris[t + 2])]};
        if (c[0] == c[1] || c[1] == c[2] || c[0] == c[2]) continue;
        tris_.insert(tris_.end(), {c[0], c[1], c[2]});
        for (int k = 0; k < 3; k++) uses[make_edge_key(c[k], c[(k + 1) % 3])]++;
    }
    adj_.assign(size_t(n), {});
    boundary_.clear();
    for (const auto& [e, count] : uses) {
        if (count == 1) boundary_.insert(e);
        adj_[size_t(e.first)].push_back(e.second);
        adj_[size_t(e.second)].push_back(e.first);
    }
}

feature_editor::pick feature_editor::pick_at(float x, float y, const projector& project) const {
    pick out;
    if (!mesh_) return out;
    const size_t n = canon_.size();
    std::vector<float> sx(n), sy(n), depth(n);
    std::vector<char> ok(n, 0);
    for (size_t v = 0; v < n; v++)
        if (canon_[v] == int(v)) ok[v] = project(&pos_[3 * v], sx[v], sy[v], depth[v]) ? 1 : 0;

    // the frontmost triangle under the point
    int best = -1;
    float best_depth = std::numeric_limits<float>::infinity();
    for (size_t t = 0; t + 2 < tris_.size(); t += 3) {
        const int a = tris_[t], b = tris_[t + 1], c = tris_[t + 2];
        if (!ok[size_t(a)] || !ok[size_t(b)] || !ok[size_t(c)]) continue;
        const float d = (sx[b] - sx[a]) * (sy[c] - sy[a]) - (sx[c] - sx[a]) * (sy[b] - sy[a]);
        if (d == 0.f) continue;
        const float u = ((sx[b] - x) * (sy[c] - y) - (sx[c] - x) * (sy[b] - y)) / d;
        const float v = ((sx[c] - x) * (sy[a] - y) - (sx[a] - x) * (sy[c] - y)) / d;
        const float w = 1.f - u - v;
        if (u < 0.f || v < 0.f || w < 0.f) continue;
        const float z = u * depth[a] + v * depth[b] + w * depth[c];
        if (z < best_depth) {
            best_depth = z;
            best = int(t);
        }
    }
    if (best < 0) return out;
    out.hit = true;
    for (int k = 0; k < 3; k++) out.corners[k] = tris_[size_t(best) + size_t(k)];

    // the nearest corner, and the nearest edge at a corner
    for (int k = 0; k < 3; k++) {
        const int v = tris_[size_t(best) + size_t(k)];
        const float dv = std::hypot(sx[v] - x, sy[v] - y);
        if (dv < out.vertex_distance) {
            out.vertex_distance = dv;
            out.vertex = v;
        }
        for (int u : adj_[size_t(v)]) {
            if (!ok[size_t(u)]) continue;
            const float de = point_segment_distance(x, y, sx[v], sy[v], sx[u], sy[u]);
            if (de < out.edge_distance) {
                out.edge_distance = de;
                out.edge = make_edge_key(v, u);
            }
        }
    }
    return out;
}

}  // namespace viewer
