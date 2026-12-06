// Self-contained tests for the remesher library. Run via `ctest` or
// directly; exits non-zero if any check fails.

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

#include "remesher/mesh.h"
#include "remesher/merge_vertices.h"
#include "remesher/obj_io.h"
#include "remesher/planar_flip.h"
#include "remesher/remesher.h"

using namespace trimesh;

namespace {

int g_failures = 0;

#define CHECK(cond)                                                                     \
    do {                                                                                \
        if (!(cond)) {                                                                  \
            std::cerr << __FILE__ << ":" << __LINE__ << ": CHECK failed: " #cond "\n"; \
            g_failures++;                                                               \
        }                                                                               \
    } while (0)

template <typename E, typename F>
bool throws(F f) {
    try {
        f();
    } catch (const E&) {
        return true;
    } catch (...) {
        return false;
    }
    return false;
}

struct tri_mesh {
    std::vector<double> coords;
    std::vector<int> tris;
};

// Unit cube centred on the origin, two outward-facing triangles per side.
tri_mesh make_cube() {
    tri_mesh m;
    for (int i = 0; i < 8; i++) {
        m.coords.push_back((i & 1) - 0.5);
        m.coords.push_back(((i >> 1) & 1) - 0.5);
        m.coords.push_back(((i >> 2) & 1) - 0.5);
    }
    const int quads[6][4] = {{0, 2, 3, 1}, {4, 5, 7, 6}, {0, 1, 5, 4},
                             {2, 6, 7, 3}, {0, 4, 6, 2}, {1, 3, 7, 5}};
    for (auto& q : quads) {
        m.tris.insert(m.tris.end(), {q[0], q[1], q[2], q[0], q[2], q[3]});
    }
    return m;
}

tri_mesh run_remesh(const tri_mesh& in, const remesher_options& opts) {
    tri_mesh out;
    remesh(opts, in.coords, in.tris, out.coords, out.tris);
    return out;
}

// True if every triangle could be added to a mesh and every edge has
// a triangle on both sides.
bool is_closed_manifold(const tri_mesh& m) {
    mesh h;
    std::vector<vertex*> v;
    for (size_t i = 0; i < m.coords.size(); i += 3)
        v.push_back(h.add_vertex(vec3d(m.coords[i], m.coords[i + 1], m.coords[i + 2])));
    for (size_t i = 0; i < m.tris.size(); i += 3) {
        if (!h.add_triangle(v[m.tris[i]], v[m.tris[i + 1]], v[m.tris[i + 2]]))
            return false;
    }
    return h.is_closed_manifold();
}

double mean_edge_length(const tri_mesh& m) {
    double total = 0.0;
    for (size_t i = 0; i < m.tris.size(); i++) {
        const int a = m.tris[i];
        const int b = m.tris[i % 3 == 2 ? i - 2 : i + 1];
        double d2 = 0.0;
        for (int k = 0; k < 3; k++) {
            const double d = m.coords[3 * a + k] - m.coords[3 * b + k];
            d2 += d * d;
        }
        total += std::sqrt(d2);
    }
    return total / m.tris.size();
}

bool has_point(const tri_mesh& m, double x, double y, double z) {
    for (size_t i = 0; i < m.coords.size(); i += 3) {
        if (std::abs(m.coords[i] - x) < 1e-12 && std::abs(m.coords[i + 1] - y) < 1e-12 &&
            std::abs(m.coords[i + 2] - z) < 1e-12)
            return true;
    }
    return false;
}

std::string write_temp_file(const std::string& name, const std::string& contents) {
    const auto path = std::filesystem::temp_directory_path() / ("remesher_test_" + name);
    std::ofstream(path) << contents;
    return path.string();
}

void test_cube_preserves_features() {
    remesher_options opts;
    opts.target_edge_length = 0.1;
    opts.iterations = 5;
    const tri_mesh out = run_remesh(make_cube(), opts);

    CHECK(out.tris.size() / 3 > 200);
    CHECK(is_closed_manifold(out));

    // all eight corners survive
    for (int i = 0; i < 8; i++)
        CHECK(has_point(out, (i & 1) - 0.5, ((i >> 1) & 1) - 0.5, ((i >> 2) & 1) - 0.5));

    // every vertex stays on the cube's surface
    for (size_t i = 0; i < out.coords.size(); i += 3) {
        const double r = std::max({std::abs(out.coords[i]), std::abs(out.coords[i + 1]),
                                   std::abs(out.coords[i + 2])});
        CHECK(std::abs(r - 0.5) < 1e-9);
    }

    // edges end up between half and twice the target length on average
    const double mean = mean_edge_length(out);
    CHECK(mean > 0.5 * opts.target_edge_length && mean < 2.0 * opts.target_edge_length);
}

void test_sample_mesh_is_deterministic_and_manifold() {
    tri_mesh in;
    load_obj(std::string(MESH_DIR) + "/axis_end.obj", in.coords, in.tris);

    double lo = in.coords[0], hi = in.coords[0];
    for (size_t i = 0; i < in.coords.size(); i += 3) {
        lo = std::min(lo, in.coords[i]);
        hi = std::max(hi, in.coords[i]);
    }
    remesher_options opts;
    opts.target_edge_length = 0.02 * (hi - lo);
    opts.iterations = 3;

    const tri_mesh a = run_remesh(in, opts);
    const tri_mesh b = run_remesh(in, opts);
    CHECK(!a.tris.empty());
    CHECK(a.coords == b.coords);
    CHECK(a.tris == b.tris);
    CHECK(is_closed_manifold(in));
    CHECK(is_closed_manifold(a));
}

// Number of zero-area triangles (including ones with coincident vertices).
int count_degenerate(const tri_mesh& m) {
    int n = 0;
    for (size_t t = 0; t < m.tris.size(); t += 3) {
        vec3d p[3];
        for (int k = 0; k < 3; k++) {
            const int v = m.tris[t + k];
            p[k] = vec3d(m.coords[3 * v], m.coords[3 * v + 1], m.coords[3 * v + 2]);
        }
        const double longest = std::max({(p[1] - p[0]).length(), (p[2] - p[1]).length(), (p[0] - p[2]).length()});
        if (triangle_normal(p[0], p[1], p[2]).length() <= 1e-10 * longest * longest)
            n++;
    }
    return n;
}

// Both meshes used to come out with coincident vertices: a collapse along a
// straight feature line could leave three vertices in a row, making a flat
// triangle the remesher could never repair.
void test_no_degenerate_triangles() {
    for (const char* name : {"bunny", "gear2"}) {
        tri_mesh in;
        load_obj(std::string(MESH_DIR) + "/" + name + ".obj", in.coords, in.tris);
        double lo[3] = {in.coords[0], in.coords[1], in.coords[2]}, hi[3] = {lo[0], lo[1], lo[2]};
        for (size_t i = 0; i < in.coords.size(); i += 3)
            for (int k = 0; k < 3; k++) {
                lo[k] = std::min(lo[k], in.coords[i + k]);
                hi[k] = std::max(hi[k], in.coords[i + k]);
            }
        remesher_options opts;  // the command line tool's defaults
        opts.target_edge_length = 0.02 * std::max({hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]});
        const tri_mesh out = run_remesh(in, opts);
        const int degenerate = count_degenerate(out);
        if (degenerate)
            std::cerr << name << ": " << degenerate << " degenerate triangles\n";
        CHECK(degenerate == 0);
        CHECK(is_closed_manifold(out));
    }
}

void test_progress_callback() {
    remesher_options opts;
    opts.target_edge_length = 0.5;
    opts.iterations = 3;
    std::vector<int> seen;
    opts.progress = [&](int i, int n) {
        CHECK(n == 3);
        seen.push_back(i);
    };
    run_remesh(make_cube(), opts);
    CHECK((seen == std::vector<int>{1, 2, 3}));
}

void test_invalid_options() {
    const tri_mesh cube = make_cube();
    remesher_options opts;

    opts.target_edge_length = 0.0;
    CHECK(throws<std::invalid_argument>([&] { run_remesh(cube, opts); }));

    opts.target_edge_length = 0.1;
    opts.iterations = -1;
    CHECK(throws<std::invalid_argument>([&] { run_remesh(cube, opts); }));

    opts.iterations = 1;
    tri_mesh bad = cube;
    bad.tris[0] = 8;
    CHECK(throws<std::invalid_argument>([&] { run_remesh(bad, opts); }));
}

void test_obj_io() {
    std::vector<double> coords;
    std::vector<int> tris;

    // v/vt/vn faces, negative (relative) indices, comments and blank lines
    load_obj(write_temp_file("ok.obj",
                             "# comment\n\nv 0 0 0\nv 1 0 0\nv 0 1 0\nvn 0 0 1\n"
                             "f 1/1/1 2/2/1 3/3/1\nf -3 -1 -2\n"),
             coords, tris);
    CHECK(coords.size() == 9);
    CHECK((tris == std::vector<int>{0, 1, 2, 0, 2, 1}));

    // round trip is exact
    const std::vector<double> precise = {0.1, 1.0 / 3.0, 2.718281828459045, 0, 0, 0, 1, 1, 1};
    const std::vector<int> ptris = {0, 1, 2};
    const std::string path = std::filesystem::temp_directory_path() / "remesher_test_roundtrip.obj";
    save_obj(path, precise, ptris);
    coords.clear();
    tris.clear();
    load_obj(path, coords, tris);
    CHECK(coords == precise);
    CHECK(tris == ptris);

    auto load_fails = [](const std::string& name, const std::string& contents) {
        std::vector<double> c;
        std::vector<int> t;
        return throws<std::runtime_error>([&] { load_obj(write_temp_file(name, contents), c, t); });
    };
    CHECK(load_fails("empty.obj", ""));
    CHECK(load_fails("quad.obj", "v 0 0 0\nv 1 0 0\nv 1 1 0\nv 0 1 0\nf 1 2 3 4\n"));
    CHECK(load_fails("bad_index.obj", "v 0 0 0\nv 1 0 0\nf 1 2 3\n"));
    CHECK(load_fails("bad_vertex.obj", "v 0 0\nv 1 0 0\nv 0 1 0\nf 1 2 3\n"));
    CHECK(throws<std::runtime_error>([] {
        std::vector<double> c;
        std::vector<int> t;
        load_obj("/nonexistent/file.obj", c, t);
    }));
    CHECK(throws<std::runtime_error>([&] { save_obj("/nonexistent/dir/out.obj", precise, ptris); }));
}

// A thin diamond split along its long diagonal: both triangles have a ~3
// degree angle. Flipping to the short diagonal raises that to ~6 degrees,
// but only while the four points are coplanar.
void test_planar_flip() {
    std::vector<double> coords = {0, 0, 0, 4, 0, 0, 2, 0.1, 0, 2, -0.1, 0};
    std::vector<int> tris = {0, 1, 2, 1, 0, 3};
    CHECK(flip_planar_edges(coords, tris) == 1);
    CHECK((tris == std::vector<int>{2, 0, 3, 3, 1, 2}));  // orientation kept
    CHECK(flip_planar_edges(coords, tris) == 0);          // now optimal

    // lift one corner out of the plane: the flip would change the shape
    coords[11] = 0.05;
    tris = {0, 1, 2, 1, 0, 3};
    CHECK(flip_planar_edges(coords, tris) == 0);

    // a cube's face diagonals are already as good as the alternatives,
    // and its edges are not planar
    tri_mesh cube = make_cube();
    const std::vector<int> before = cube.tris;
    CHECK(flip_planar_edges(cube.coords, cube.tris) == 0);
    CHECK(cube.tris == before);

    std::vector<int> bad = {0, 1, 7};
    CHECK(throws<std::invalid_argument>([&] { flip_planar_edges(coords, bad); }));

    // as a remeshing step on a CAD part with slivers on its flat faces
    tri_mesh in;
    load_obj(std::string(MESH_DIR) + "/carriage.obj", in.coords, in.tris);
    remesher_options opts;
    opts.target_edge_length = 0.05 * 127.0;  // the suite setting
    opts.feature_angle = 30.0;
    opts.flip_planar_input = true;  // the defaults, spelled out
    opts.flip_for_angles = true;
    const tri_mesh out = run_remesh(in, opts);
    CHECK(count_degenerate(out) == 0);
    CHECK(is_closed_manifold(out));
}

// Number of edges joining two vertices that each have five triangles.
int count_valence5_pairs(const tri_mesh& m) {
    std::vector<int> valence(m.coords.size() / 3, 0);
    for (int v : m.tris)
        valence[v]++;
    int pairs = 0;
    for (size_t i = 0; i < m.tris.size(); i++) {
        const int a = m.tris[i];
        const int b = m.tris[i % 3 == 2 ? i - 2 : i + 1];
        if (a < b && valence[a] == 5 && valence[b] == 5)
            pairs++;  // each interior edge is seen once with a < b
    }
    return pairs;
}

void test_valence5_collapse() {
    tri_mesh in;
    load_obj(std::string(MESH_DIR) + "/bunny.obj", in.coords, in.tris);
    remesher_options opts;
    opts.target_edge_length = 3.0;  // about 2% of the bunny's size
    opts.feature_angle = 180.0;       // smooth: every vertex may take part
    opts.align_diagonals = false;     // its flips trade valence for alignment
    opts.collapse_valence5_pairs = false;
    const int before = count_valence5_pairs(run_remesh(in, opts));
    opts.collapse_valence5_pairs = true;
    const tri_mesh out = run_remesh(in, opts);
    const int after = count_valence5_pairs(out);
    std::cerr << "valence-5 pairs: " << before << " -> " << after << "\n";
    CHECK(after < before / 4);
    CHECK(count_degenerate(out) == 0);
    CHECK(is_closed_manifold(out));
}

// Number of edges joining a vertex of valence below 6 to one above 6.
int count_mixed_valence_edges(const tri_mesh& m) {
    std::vector<int> valence(m.coords.size() / 3, 0);
    for (int v : m.tris)
        valence[v]++;
    int edges = 0;
    for (size_t i = 0; i < m.tris.size(); i++) {
        const int a = m.tris[i];
        const int b = m.tris[i % 3 == 2 ? i - 2 : i + 1];
        if (a < b && std::min(valence[a], valence[b]) < 6 && std::max(valence[a], valence[b]) > 6)
            edges++;
    }
    return edges;
}

void test_balance_valence() {
    tri_mesh in;
    load_obj(std::string(MESH_DIR) + "/gear2.obj", in.coords, in.tris);
    double lo[3] = {in.coords[0], in.coords[1], in.coords[2]}, hi[3] = {lo[0], lo[1], lo[2]};
    for (size_t i = 0; i < in.coords.size(); i += 3)
        for (int k = 0; k < 3; k++) {
            lo[k] = std::min(lo[k], in.coords[i + k]);
            hi[k] = std::max(hi[k], in.coords[i + k]);
        }
    remesher_options opts;  // run_suite.py's gear2 case
    opts.target_edge_length = 0.02 * std::max({hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]});
    opts.feature_angle = 30.0;
    opts.balance_valence = false;
    const int before = count_mixed_valence_edges(run_remesh(in, opts));
    opts.balance_valence = true;
    const tri_mesh out = run_remesh(in, opts);
    const int after = count_mixed_valence_edges(out);
    std::cerr << "edges joining valence < 6 and > 6: " << before << " -> " << after << "\n";
    CHECK(after < before);
    CHECK(count_degenerate(out) == 0);
    CHECK(is_closed_manifold(out));
}

// On gear2 (run_suite.py's case) the triangles left with an angle under
// 20 degrees are next to feature lines; improve_feature_fans clears them by
// collapsing or removing the ordinary vertex beside the feature.
void test_improve_feature_fans() {
    tri_mesh in;
    load_obj(std::string(MESH_DIR) + "/gear2.obj", in.coords, in.tris);
    double lo[3] = {in.coords[0], in.coords[1], in.coords[2]}, hi[3] = {lo[0], lo[1], lo[2]};
    for (size_t i = 0; i < in.coords.size(); i += 3)
        for (int k = 0; k < 3; k++) {
            lo[k] = std::min(lo[k], in.coords[i + k]);
            hi[k] = std::max(hi[k], in.coords[i + k]);
        }
    remesher_options opts;
    opts.target_edge_length = 0.02 * std::max({hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]});
    opts.feature_angle = 30.0;
    const auto count_thin = [](const tri_mesh& m) {
        int n = 0;
        for (size_t t = 0; t + 2 < m.tris.size(); t += 3) {
            double smallest = 180.0;
            for (int k = 0; k < 3; k++) {
                const double* a = &m.coords[3 * size_t(m.tris[t + k])];
                const double* b = &m.coords[3 * size_t(m.tris[t + (k + 1) % 3])];
                const double* c = &m.coords[3 * size_t(m.tris[t + (k + 2) % 3])];
                double u[3], v[3];
                for (int d = 0; d < 3; d++) {
                    u[d] = b[d] - a[d];
                    v[d] = c[d] - a[d];
                }
                const double dot = u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
                const double len = std::sqrt((u[0] * u[0] + u[1] * u[1] + u[2] * u[2]) *
                                             (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]));
                smallest = std::min(smallest, std::acos(std::clamp(dot / len, -1.0, 1.0)) * 180.0 / 3.141592653589793);
            }
            n += smallest < 20.0 ? 1 : 0;
        }
        return n;
    };
    opts.improve_feature_fans = false;
    const int before = count_thin(run_remesh(in, opts));
    opts.improve_feature_fans = true;
    const tri_mesh out = run_remesh(in, opts);
    const int after = count_thin(out);
    std::cerr << "triangles under 20 degrees: " << before << " -> " << after << "\n";
    CHECK(after < before);
    CHECK(count_degenerate(out) == 0);
    CHECK(is_closed_manifold(out));
}

// Valence flips clear most valence-4 vertices; on camelhead (smooth, with an
// open boundary) a few survive them. Away from the boundary none is on a
// feature, so each should go unless both fillings would make a bad triangle.
void test_remove_valence4() {
    tri_mesh in;
    load_obj(std::string(MESH_DIR) + "/camelhead.obj", in.coords, in.tris);
    remesher_options opts;
    opts.target_edge_length = 0.02;  // 2% of the model's size
    opts.feature_angle = 180.0;
    opts.align_diagonals = false;  // its flips trade valence for alignment
    opts.flip_for_angles = false;  // leaves none for the removal pass to find
    const auto count_interior_valence4 = [](const tri_mesh& m) {
        std::vector<int> valence(m.coords.size() / 3, 0);
        std::map<std::pair<int, int>, int> edge_uses;
        for (size_t i = 0; i < m.tris.size(); i++) {
            valence[size_t(m.tris[i])]++;
            const int a = m.tris[i], b = m.tris[i % 3 == 2 ? i - 2 : i + 1];
            edge_uses[{std::min(a, b), std::max(a, b)}]++;
        }
        std::vector<bool> boundary(valence.size(), false);
        for (const auto& [e, uses] : edge_uses)
            if (uses == 1)
                boundary[size_t(e.first)] = boundary[size_t(e.second)] = true;
        int count = 0;
        for (size_t v = 0; v < valence.size(); v++)
            count += !boundary[v] && valence[v] == 4;
        return count;
    };
    opts.remove_valence4 = false;
    const int before = count_interior_valence4(run_remesh(in, opts));
    opts.remove_valence4 = true;
    const tri_mesh out = run_remesh(in, opts);
    const int after = count_interior_valence4(out);
    std::cerr << "interior valence-4 vertices: " << before << " -> " << after << "\n";
    CHECK(before > 0);
    CHECK(after == 0);
    CHECK(count_degenerate(out) == 0);
}

// select_features() followed by remesh() with the selection gives what
// remesh() gives, and edits to the selected features are used as given:
// on the cube, whose 12 edges are selected, removing them all leaves no
// feature edges in the output.
void test_feature_selection() {
    const tri_mesh cube = make_cube();
    remesher_options opts;
    opts.target_edge_length = 0.1;
    opts.iterations = 5;
    tri_mesh direct;
    std::vector<int> direct_features;
    remesh(opts, cube.coords, cube.tris, direct.coords, direct.tris, direct_features);

    feature_selection selection;
    select_features(opts, cube.coords, cube.tris, selection);
    CHECK(selection.features.size() == 2 * 12);
    tri_mesh staged;
    std::vector<int> staged_features;
    remesh(opts, cube.coords, cube.tris, selection, staged.coords, staged.tris, staged_features);
    CHECK(staged.coords == direct.coords);
    CHECK(staged.tris == direct.tris);
    CHECK(staged_features == direct_features);

    selection.features.clear();
    tri_mesh smooth;
    std::vector<int> smooth_features;
    remesh(opts, cube.coords, cube.tris, selection, smooth.coords, smooth.tris, smooth_features);
    CHECK(smooth_features.empty());
    CHECK(is_closed_manifold(smooth));
}

// Multithreading changes only the time, not the result: camelhead (large
// enough for the parallel paths) comes out the same with it on and off.
void test_multithreading() {
    tri_mesh in;
    load_obj(std::string(MESH_DIR) + "/camelhead.obj", in.coords, in.tris);
    remesher_options opts;
    opts.target_edge_length = 0.005;
    opts.iterations = 3;
    const tri_mesh one = run_remesh(in, opts);
    opts.multithreading = true;
    const tri_mesh many = run_remesh(in, opts);
    CHECK(one.coords == many.coords);
    CHECK(one.tris == many.tris);
}

// camelhead has one open boundary of 56 edges about 0.02 long. At a target
// of 0.05 the boundary is kept as it is with remesh_boundaries off; on,
// its edges are collapsed towards the target, and each boundary vertex
// still has exactly two boundary edges (no pinched vertices).
void test_remesh_boundaries() {
    tri_mesh in;
    load_obj(std::string(MESH_DIR) + "/camelhead.obj", in.coords, in.tris);
    const auto boundary_stats = [](const tri_mesh& m, double& mean) {
        std::map<std::pair<int, int>, int> uses;
        for (size_t i = 0; i < m.tris.size(); i++) {
            const int a = m.tris[i], b = m.tris[i % 3 == 2 ? i - 2 : i + 1];
            uses[{std::min(a, b), std::max(a, b)}]++;
        }
        std::map<int, int> degree;
        int edges = 0;
        double total = 0.0;
        for (const auto& [e, n] : uses) {
            if (n > 2)
                return -1;
            if (n != 1)
                continue;
            edges++;
            degree[e.first]++;
            degree[e.second]++;
            double d2 = 0.0;
            for (int k = 0; k < 3; k++) {
                const double d = m.coords[3 * size_t(e.first) + size_t(k)] - m.coords[3 * size_t(e.second) + size_t(k)];
                d2 += d * d;
            }
            total += std::sqrt(d2);
        }
        for (const auto& [v, d] : degree)
            if (d != 2)
                return -1;
        mean = edges ? total / edges : 0.0;
        return edges;
    };
    remesher_options opts;
    opts.target_edge_length = 0.05;
    opts.remesh_boundaries = false;
    double mean_off = 0.0, mean_on = 0.0;
    const int off = boundary_stats(run_remesh(in, opts), mean_off);
    opts.remesh_boundaries = true;
    const tri_mesh out = run_remesh(in, opts);
    const int on = boundary_stats(out, mean_on);
    std::cerr << "boundary edges: " << off << " (mean " << mean_off << ") -> " << on << " (mean " << mean_on << ")\n";
    CHECK(off == 56);
    CHECK(on > 0 && on < off);
    CHECK(mean_on > 0.8 * 0.05 * 0.8);
    CHECK(count_degenerate(out) == 0);
}

// A capped cylinder (radius 1, height 2, 32 segments): its two rims are
// feature loops. At a target edge length of 2 they would shrink to about
// three vertices; min_loop_vertices keeps at least that many on each.
void test_min_loop_vertices() {
    tri_mesh cyl;
    const int segs = 32;
    for (int ring = 0; ring < 2; ring++)
        for (int i = 0; i < segs; i++) {
            const double a = 2.0 * pi * i / segs;
            cyl.coords.insert(cyl.coords.end(), {std::cos(a), std::sin(a), ring == 0 ? -1.0 : 1.0});
        }
    const int bottom = 2 * segs, top = bottom + 1;
    cyl.coords.insert(cyl.coords.end(), {0, 0, -1, 0, 0, 1});
    for (int i = 0; i < segs; i++) {
        const int j = (i + 1) % segs;
        cyl.tris.insert(cyl.tris.end(), {i, j, segs + j, i, segs + j, segs + i});  // side
        cyl.tris.insert(cyl.tris.end(), {bottom, j, i});                          // bottom cap
        cyl.tris.insert(cyl.tris.end(), {top, segs + i, segs + j});               // top cap
    }
    const auto fewest_on_a_rim = [](const tri_mesh& m) {
        int n[2] = {0, 0};
        std::vector<bool> used(m.coords.size() / 3, false);
        for (int v : m.tris)
            used[size_t(v)] = true;
        for (size_t v = 0; v < used.size(); v++) {
            const double x = m.coords[3 * v], y = m.coords[3 * v + 1], z = m.coords[3 * v + 2];
            // on a rim: in a cap's plane, on the input's 32-gon (vertices
            // slide along its edges, so not necessarily on the circle)
            if (used[v] && std::hypot(x, y) > 0.99 && std::abs(std::abs(z) - 1.0) < 1e-9)
                n[z > 0]++;
        }
        return std::min(n[0], n[1]);
    };
    remesher_options opts;
    opts.target_edge_length = 2.0;
    opts.min_loop_vertices = 0;
    const int unlimited = fewest_on_a_rim(run_remesh(cyl, opts));
    opts.min_loop_vertices = 8;
    const tri_mesh out = run_remesh(cyl, opts);
    const int limited = fewest_on_a_rim(out);
    std::cerr << "vertices on the smaller rim: " << unlimited << " (no limit), " << limited << " (limit 8)\n";
    CHECK(unlimited < 8);
    CHECK(limited >= 8);
    CHECK(is_closed_manifold(out));

    opts.min_loop_vertices = -1;
    CHECK(throws<std::invalid_argument>([&] { run_remesh(cyl, opts); }));
}

// The cube with every face given its own four vertices, as if each face
// had been exported separately: 24 vertices, no shared edges.
tri_mesh make_split_cube() {
    const tri_mesh cube = make_cube();
    tri_mesh m;
    for (size_t i = 0; i < cube.tris.size(); i += 6) {
        const int base = int(m.coords.size() / 3);
        const int corners[4] = {cube.tris[i], cube.tris[i + 1], cube.tris[i + 2], cube.tris[i + 5]};
        for (int c : corners)
            m.coords.insert(m.coords.end(), cube.coords.begin() + 3 * c, cube.coords.begin() + 3 * c + 3);
        m.tris.insert(m.tris.end(), {base, base + 1, base + 2, base, base + 2, base + 3});
    }
    return m;
}

void test_merge_vertices() {
    tri_mesh m = make_split_cube();
    CHECK(!is_closed_manifold(m));
    CHECK(merge_coincident_vertices(m.coords, m.tris) == 16);
    CHECK(m.coords.size() == 8 * 3);
    CHECK(m.tris.size() == 12 * 3);
    CHECK(is_closed_manifold(m));
    CHECK(merge_coincident_vertices(m.coords, m.tris) == 0);  // nothing left to merge

    // a triangle that loses a corner, and a repeat in the other orientation,
    // are dropped; -0.0 and 0.0 are the same point
    std::vector<double> coords = {0, 0, 0, 1, 0, 0, 0, 1, 0, -0.0, 0, 0, 5, 5, 5};
    std::vector<int> tris = {0, 1, 2, 3, 1, 0, 2, 1, 3};
    CHECK(merge_coincident_vertices(coords, tris) == 1);
    CHECK((tris == std::vector<int>{0, 1, 2}));
    CHECK(coords.size() == 3 * 3);  // the copy and the unused vertex are gone

    std::vector<int> bad = {0, 1, 7};
    CHECK(throws<std::invalid_argument>([&] { merge_coincident_vertices(coords, bad); }));

    // as a remeshing step: the separately exported faces become one solid
    remesher_options opts;
    opts.target_edge_length = 0.2;
    opts.merge_vertices = false;
    CHECK(!is_closed_manifold(run_remesh(make_split_cube(), opts)));
    opts.merge_vertices = true;
    const tri_mesh out = run_remesh(make_split_cube(), opts);
    CHECK(is_closed_manifold(out));
    CHECK(has_point(out, 0.5, 0.5, 0.5));  // corners are kept
}

// Edges along a cylinder's axis bend the surface least; edges across it bend
// it most. On a finely triangulated cylinder with random diagonals,
// aligning diagonals with the curvature should leave far fewer sharply bent
// edges than leaving them as the valence and angle passes put them.
void test_align_diagonals() {
    const int around = 64, along = 96;
    const double length = 6.0;
    tri_mesh cyl;
    for (int j = 0; j <= along; j++)
        for (int i = 0; i < around; i++) {
            const double a = 2.0 * pi * i / around;
            cyl.coords.insert(cyl.coords.end(), {std::cos(a), std::sin(a), -0.5 * length + length * j / along});
        }
    const auto id = [&](int i, int j) { return j * around + i % around; };
    unsigned seed = 1;
    for (int j = 0; j < along; j++)
        for (int i = 0; i < around; i++) {
            const int a = id(i, j), b = id(i + 1, j), c = id(i + 1, j + 1), d = id(i, j + 1);
            seed = seed * 1103515245u + 12345u;
            if ((seed >> 16) & 1)
                cyl.tris.insert(cyl.tris.end(), {a, b, c, a, c, d});
            else
                cyl.tris.insert(cyl.tris.end(), {a, b, d, b, c, d});
        }
    const int bottom = int(cyl.coords.size() / 3), top = bottom + 1;
    cyl.coords.insert(cyl.coords.end(), {0, 0, -0.5 * length, 0, 0, 0.5 * length});
    for (int i = 0; i < around; i++) {
        cyl.tris.insert(cyl.tris.end(), {bottom, id(i + 1, 0), id(i, 0)});
        cyl.tris.insert(cyl.tris.end(), {top, id(i, along), id(i + 1, along)});
    }
    // non-feature edges whose triangles meet at more than 15 degrees
    const auto sharp_bends = [](const tri_mesh& m) {
        std::map<std::pair<int, int>, int> tri_of;
        for (size_t t = 0; t < m.tris.size() / 3; t++)
            for (int k = 0; k < 3; k++)
                tri_of[{m.tris[3 * t + k], m.tris[3 * t + (k + 1) % 3]}] = int(t);
        const auto normal = [&](int t) {
            const auto p = [&](int k) {
                const int v = m.tris[3 * size_t(t) + size_t(k)];
                return vec3d(m.coords[3 * size_t(v)], m.coords[3 * size_t(v) + 1], m.coords[3 * size_t(v) + 2]);
            };
            vec3d n = (p(1) - p(0)).cross(p(2) - p(0));
            n.normalize();
            return n;
        };
        int count = 0;
        for (const auto& [e, t] : tri_of) {
            auto twin = tri_of.find({e.second, e.first});
            if (e.first > e.second || twin == tri_of.end())
                continue;
            const double c = normal(t).dot(normal(twin->second));
            count += c < std::cos(15.0 * pi / 180.0) && c > std::cos(45.0 * pi / 180.0);
        }
        return count;
    };
    remesher_options opts;
    opts.target_edge_length = 0.36;
    opts.feature_angle = 45.0;
    opts.align_diagonals = false;
    const int before = sharp_bends(run_remesh(cyl, opts));
    opts.align_diagonals = true;
    const tri_mesh out = run_remesh(cyl, opts);
    const int after = sharp_bends(out);
    std::cerr << "edges bent 15-45 degrees: " << before << " -> " << after << "\n";
    CHECK(after < before / 2);
    CHECK(count_degenerate(out) == 0);
    CHECK(is_closed_manifold(out));

    opts.align_min_angle = 61.0;
    CHECK(throws<std::invalid_argument>([&] { run_remesh(cyl, opts); }));
}

// The feature edges reported for the input and the output are the
// remesher's own: on a cube, its 12 edges and nothing across a face.
void test_feature_edges() {
    const tri_mesh cube = make_cube();
    remesher_options opts;
    opts.target_edge_length = 0.2;
    const std::vector<double>& coords = cube.coords;
    std::vector<int> features;
    find_feature_edges(opts, cube.coords, cube.tris, features);
    CHECK(features.size() == 12 * 2);
    // every reported edge runs along a cube edge: two coordinates at +-0.5
    const auto on_cube_edge = [](const std::vector<double>& c, int a, int b) {
        int fixed = 0;
        for (int k = 0; k < 3; k++)
            fixed += std::abs(std::abs(c[3 * size_t(a) + size_t(k)]) - 0.5) < 1e-9 &&
                     std::abs(c[3 * size_t(a) + size_t(k)] - c[3 * size_t(b) + size_t(k)]) < 1e-9;
        return fixed >= 2;
    };
    for (size_t i = 0; i + 1 < features.size(); i += 2)
        CHECK(on_cube_edge(coords, features[i], features[i + 1]));

    tri_mesh out;
    remesh(opts, cube.coords, cube.tris, out.coords, out.tris, features);
    double total = 0.0;
    bool all_on_edges = true;
    for (size_t i = 0; i + 1 < features.size(); i += 2) {
        all_on_edges &= on_cube_edge(out.coords, features[i], features[i + 1]);
        double d2 = 0.0;
        for (int k = 0; k < 3; k++) {
            const double d = out.coords[3 * size_t(features[i]) + size_t(k)] - out.coords[3 * size_t(features[i + 1]) + size_t(k)];
            d2 += d * d;
        }
        total += std::sqrt(d2);
    }
    CHECK(all_on_edges);
    CHECK(std::abs(total - 12.0) < 1e-9);  // the 12 unit edges, each covered exactly once
}

// A flat n x n grid of unit squares in z = 0, each split along the same
// diagonal; vertex (i, j) has index j * (n + 1) + i.
tri_mesh make_grid(int n, double spacing) {
    tri_mesh m;
    for (int j = 0; j <= n; j++)
        for (int i = 0; i <= n; i++)
            m.coords.insert(m.coords.end(), {i * spacing, j * spacing, 0.0});
    for (int j = 0; j < n; j++)
        for (int i = 0; i < n; i++) {
            const int a = j * (n + 1) + i, b = a + 1, c = a + n + 2, d = a + n + 1;
            m.tris.insert(m.tris.end(), {a, b, c, a, c, d});
        }
    return m;
}

size_t count_features(const remesher_options& opts, const tri_mesh& m) {
    std::vector<int> features;
    find_feature_edges(opts, m.coords, m.tris, features);
    return features.size() / 2;
}

// Creases the output cannot resolve are filtered out of the input's features:
// a fold made by a sliver's bad normal (feature_strip_width), and a tiny
// bump's cluster of short creases (min_feature_length). Real features stay.
void test_thin_features() {
    const size_t boundary = 4 * 6;

    // A sliver on a flat grid: vertex (3, 3) moved to within 0.001 of the
    // edge from (2, 2) to (3, 2) and lifted by 0.001, so triangle
    // (2,2)-(3,2)-(3,3) tilts by about 45 degrees.
    tri_mesh sliver = make_grid(6, 1.0);
    const size_t v = 3 * 7 + 3;
    sliver.coords[3 * v + 0] = 2.5;
    sliver.coords[3 * v + 1] = 2.001;
    sliver.coords[3 * v + 2] = 0.001;
    remesher_options opts;
    opts.target_edge_length = 1.0;
    opts.feature_angle = 30.0;
    opts.min_feature_length = 0.0;
    opts.feature_strip_width = 0.0;
    opts.remove_feature_caps = false;
    // Its three edges are creases, but a low-quality triangle (smallest
    // angle under 20 degrees) never gets all three automatically: one goes.
    CHECK(count_features(opts, sliver) == boundary + 2);
    // the two left form a line the strip filter drops
    opts.feature_strip_width = 0.3;
    CHECK(count_features(opts, sliver) <= boundary + 2);
    // the user may add all three
    opts.feature_strip_width = 0.0;
    opts.added_features = {int(v), 2 * 7 + 2, int(v), 2 * 7 + 3, 2 * 7 + 2, 2 * 7 + 3};
    CHECK(count_features(opts, sliver) == boundary + 3);
    opts.added_features.clear();
    // and remove them
    opts.removed_features = {int(v), 2 * 7 + 2, int(v), 2 * 7 + 3, 2 * 7 + 2, 2 * 7 + 3};
    CHECK(count_features(opts, sliver) == boundary);
    opts.removed_features.clear();
    // the sliver is also a cap (smallest angle under 1 degree, largest over
    // 150), but features are selected on the input as given: cap removal
    // is part of remeshing and changes nothing here
    opts.feature_strip_width = 0.0;
    opts.remove_feature_caps = true;
    CHECK(count_features(opts, sliver) == boundary + 2);
    opts.remove_feature_caps = false;

    // A bump: one vertex of a fine grid lifted, creasing the triangles
    // around it, a cluster of short creases containing loops. Loops are
    // never dropped by min_feature_length.
    tri_mesh bump = make_grid(20, 0.1);
    bump.coords[3 * (10 * 21 + 10) + 2] = 0.05;
    opts.feature_angle = 20.0;
    opts.feature_strip_width = 0.0;
    const size_t bump_boundary = 4 * 20;
    const size_t bump_features = count_features(opts, bump);
    CHECK(bump_features > bump_boundary);
    opts.min_feature_length = 1.0;
    CHECK(count_features(opts, bump) == bump_features);

    // the cube keeps its 12 edges with both filters on
    opts = remesher_options();
    opts.target_edge_length = 0.2;
    CHECK(count_features(opts, make_cube()) == 12);
}

// Feature edits: added edges are features whatever their angle (and
// survive the planar flips and the filters), removed ones never are.
void test_feature_edits() {
    // a line across the middle of a flat grid
    const tri_mesh grid = make_grid(6, 1.0);
    remesher_options opts;
    opts.target_edge_length = 1.0;
    for (int i = 0; i < 6; i++)
        opts.added_features.insert(opts.added_features.end(), {3 * 7 + i, 3 * 7 + i + 1});
    CHECK(count_features(opts, grid) == 4 * 6 + 6);
    // a single short edge would be filtered as a spur, but not when added
    opts.added_features = {3 * 7 + 3, 3 * 7 + 4};
    CHECK(count_features(opts, grid) == 4 * 6 + 1);
    // not an edge of the mesh: ignored
    opts.added_features = {0, 48};
    CHECK(count_features(opts, grid) == 4 * 6);

    // removing one of the cube's edges
    const tri_mesh cube = make_cube();
    opts = remesher_options();
    opts.target_edge_length = 0.2;
    std::vector<int> features;
    find_feature_edges(opts, cube.coords, cube.tris, features);
    opts.removed_features = {features[0], features[1]};
    CHECK(count_features(opts, cube) == 11);
    tri_mesh out;
    std::vector<int> out_features;
    remesh(opts, cube.coords, cube.tris, out.coords, out.tris, out_features);
    double total = 0.0;
    for (size_t i = 0; i + 1 < out_features.size(); i += 2) {
        double d2 = 0.0;
        for (int k = 0; k < 3; k++) {
            const double d = out.coords[3 * size_t(out_features[i]) + size_t(k)] -
                             out.coords[3 * size_t(out_features[i + 1]) + size_t(k)];
            d2 += d * d;
        }
        total += std::sqrt(d2);
    }
    CHECK(total < 11.5);  // at most 11 unit edges kept

    // indices refer to the input even when vertices are merged: a cube
    // with every corner repeated once (duplicates appended, unused)
    tri_mesh dup = cube;
    dup.coords.insert(dup.coords.end(), cube.coords.begin(), cube.coords.end());
    opts.merge_vertices = true;
    CHECK(count_features(opts, dup) == 11);

    opts.removed_features = {0};
    CHECK(throws<std::invalid_argument>([&] { count_features(opts, cube); }));
}

}  // namespace

int main() {
    const struct {
        const char* name;
        void (*fn)();
    } tests[] = {
        {"cube_preserves_features", test_cube_preserves_features},
        {"sample_mesh_is_deterministic_and_manifold", test_sample_mesh_is_deterministic_and_manifold},
        {"no_degenerate_triangles", test_no_degenerate_triangles},
        {"progress_callback", test_progress_callback},
        {"invalid_options", test_invalid_options},
        {"obj_io", test_obj_io},
        {"planar_flip", test_planar_flip},
        {"valence5_collapse", test_valence5_collapse},
        {"balance_valence", test_balance_valence},
        {"remove_valence4", test_remove_valence4},
        {"improve_feature_fans", test_improve_feature_fans},
        {"remesh_boundaries", test_remesh_boundaries},
        {"feature_selection", test_feature_selection},
        {"multithreading", test_multithreading},
        {"min_loop_vertices", test_min_loop_vertices},
        {"merge_vertices", test_merge_vertices},
        {"align_diagonals", test_align_diagonals},
        {"feature_edges", test_feature_edges},
        {"thin_features", test_thin_features},
        {"feature_edits", test_feature_edits},
    };
    for (auto& t : tests) {
        const int before = g_failures;
        try {
            t.fn();
        } catch (const std::exception& e) {
            std::cerr << "unexpected exception: " << e.what() << "\n";
            g_failures++;
        }
        std::cout << (g_failures == before ? "PASS " : "FAIL ") << t.name << "\n";
    }
    return g_failures == 0 ? 0 : 1;
}
