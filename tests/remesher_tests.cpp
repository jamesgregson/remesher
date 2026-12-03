// Self-contained tests for the remesher library. Run via `ctest` or
// directly; exits non-zero if any check fails.

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include "mesh.h"
#include "obj_io.h"
#include "planar_flip.h"
#include "remesher.h"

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
    load_obj(std::string(MESH_DIR) + "/lever_arm.obj", in.coords, in.tris);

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
