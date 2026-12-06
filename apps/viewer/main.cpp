// viewer/main.cpp - interactive front end for the remesher, built with slikui.
//
// Load a mesh, adjust the remeshing parameters and see the result update
// live, side by side with the input. Remeshing runs on a worker thread so
// the UI stays responsive; a newer request cancels an older one.
//
// Usage: remesher_viewer [mesh.obj] [--up x|y|z] [--smooth] [--snapshot out.ppm [--focus-next]]
//   --snapshot renders one frame once the first remesh finishes, writes it
//   as a PPM image and exits (handy for docs and smoke tests). With
//   --focus-next the camera first moves to the first degenerate triangle.

#include "slikui.hpp"  // also brings in system OpenGL and, with GLFW available, the window wrapper

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <functional>
#include <map>
#include <set>
#include <cstdio>
#include <filesystem>
#include <memory>
#include <string>
#include <thread>
#include <utility>
#include <vector>

#include "mesh_data.h"
#include "remesher/obj_io.h"
#include "remesher/remesher.h"
#include "feature_edit.h"
#include "render.h"

#ifndef REMESHER_MESH_DIR
#define REMESHER_MESH_DIR "meshes"
#endif

namespace fs = std::filesystem;
using namespace viewer;

namespace {

// ===========================================================================
// Background remeshing
// ===========================================================================

struct remesh_result {
    mesh_data mesh;
    std::vector<int> features;  // the remesher's feature edges, index pairs
    double seconds = 0;
    std::string error;
    bool cancelled = false;
};

// Runs one remesh on its own thread. Cancellation is cooperative: the
// progress callback throws at the start of the next iteration.
class remesh_job {
public:
    remesh_job(std::shared_ptr<const mesh_data> input, std::shared_ptr<const trimesh::feature_selection> selection,
               trimesh::remesher_options opts) {
        thread_ = std::thread([this, input = std::move(input), selection = std::move(selection), opts]() mutable {
            run(*input, *selection, std::move(opts));
        });
    }
    ~remesh_job() {
        cancel();
        if (thread_.joinable()) thread_.join();
    }
    remesh_job(const remesh_job&) = delete;
    remesh_job& operator=(const remesh_job&) = delete;

    void cancel() { cancel_ = true; }
    bool finished() const { return finished_.load(std::memory_order_acquire); }
    int iteration() const { return iteration_; }
    int total() const { return total_; }

    // only valid once finished()
    remesh_result take_result() {
        thread_.join();
        return std::move(result_);
    }

private:
    struct cancelled {};

    void run(const mesh_data& in, const trimesh::feature_selection& selection, trimesh::remesher_options opts) {
        opts.progress = [this](int i, int n) {
            if (cancel_) throw cancelled{};
            total_ = n;
            iteration_ = i;
        };
        const auto t0 = std::chrono::steady_clock::now();
        try {
            trimesh::remesh(opts, in.coords, in.tris, selection, result_.mesh.coords, result_.mesh.tris,
                            result_.features);
        } catch (const cancelled&) {
            result_.cancelled = true;
        } catch (const std::exception& e) {
            result_.error = e.what();
        }
        result_.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        finished_.store(true, std::memory_order_release);
    }

    std::atomic<bool> cancel_{false}, finished_{false};
    std::atomic<int> iteration_{0}, total_{0};
    remesh_result result_;
    std::thread thread_;  // last: the thread starts once everything else exists
};

// ===========================================================================
// Application state
// ===========================================================================

enum class view_mode { input, output, compare };

struct params {
    float size = 0.02f;  // target edge length as a fraction of the bounding box
    float feature_angle = 45.f;
    int iterations = 10;
    bool detect_features = true;
    bool curvature_refinement = false;
    bool multithreading = true;
    float curvature_angle = 22.5f;  // degrees, with curvature_refinement
    float max_refinement = 5.f;  // target edge / shortest edge
    int min_loop_vertices = 8;
    float feature_strip_width = 0.3f;  // fraction of the target edge length
    float min_feature_length = 1.0f;   // fraction of the target edge length
    bool refine_features = true;
    bool coarsen_features = true;
    bool remesh_boundaries = true;
    bool presplit = false;
    bool merge_vertices = true;
    bool flip_zero_area = true;
    bool align_diagonals = true;
    float align_min_angle = 30.f;
    bool flip_planar_input = true;
    bool remove_feature_caps = true;
    bool flip_for_angles = true;
    bool collapse_valence5_pairs = true;
    bool balance_valence = true;
    bool remove_valence4 = true;
    bool tracked_projection = true;
    bool remove_valence3 = true;
    bool improve_feature_fans = true;
    bool protect_feature_ends = true;
};

// What is drawn over one view's mesh.
struct view_overlays {
    bool features = true;
    bool boundaries = true;
    bool degeneracy[kDegeneracyKinds] = {true, true, true, true};
    bool valence[2] = {false, false};  // below 6, above 6
    bool back_faces_only = false;      // cull front faces to see inside
};

// The settings feature selection (trimesh::select_features) depends on: its
// criteria, and the edge length scale its filters are measured in.
struct selection_settings {
    float feature_angle = 0, strip_width = 0, min_feature_length = 0;
    bool merge = false, flip_zero_area = false;  // input preparation
    bool detect_features = false;
    float size = 0, curvature_angle = 0, max_refinement = 0;
    bool operator==(const selection_settings&) const = default;
};

// The features selected on the loaded mesh and the settings used.
struct selection_run {
    std::shared_ptr<const trimesh::feature_selection> selection;
    selection_settings with;
};

struct app_state {
    // input: the mesh as loaded, which the input view shows; features are
    // selected and edited on its edges
    std::string input_path;
    std::shared_ptr<const mesh_data> source;  // as loaded
    // as prepared (merged, zero-area triangles flipped away, as the
    // settings say), in the loaded mesh's vertex indices: what the input
    // view shows and features are selected and edited on
    std::shared_ptr<const mesh_data> input;
    std::shared_ptr<const selection_run> selected;
    // the features remeshing uses: those selected, with the hand edits made
    // since (canonical vertex pairs of the loaded mesh)
    std::set<edge_key> features;
    bounds box;
    quality_stats input_quality;
    gpu_mesh input_gpu;

    // latest result
    mesh_data output;
    edge_list output_features;  // as the remesher left them
    quality_stats output_quality;
    double output_seconds = 0;
    gpu_mesh output_gpu;

    // overlays drawn on each view, set from its pop-over: 0 input, 1 remeshed
    // The input starts with zero-area caps, thin caps and needles hidden.
    view_overlays overlays[2] = {{true, true, {true, false, false, false}}, {}};

    // hand edits to the input's features, as canonical vertex pairs of the
    // loaded mesh (see feature_editor): passed to every preparation as
    // added_features and removed_features, so they outlast any settings
    // change; only loading another mesh clears them
    std::set<edge_key> added_features, removed_features;
    struct edit_state {
        std::set<edge_key> added, removed, features;
        std::shared_ptr<const selection_run> selected;
    };
    std::vector<edit_state> edit_history;  // for Undo
    bool last_click_edited = false;  // the last click in the input view made an edit
    // the edges a click where the pointer is would change, highlighted
    edge_list highlighted;
    bool highlight_adds = false;  // they would become features
    feature_editor editor;

    // controls
    params p;
    view_mode mode = view_mode::compare;
    bool wireframe = true;
    bool smooth_shading = false;
    bool auto_remesh = true;
    bool show_quality = true;  // the quality overlay in the view (toggled from either layers pop-over)
    camera cam;

    // work in flight
    std::unique_ptr<remesh_job> job;
    std::vector<std::unique_ptr<remesh_job>> cancelled_jobs;  // finishing their current iteration
    bool dirty = false;  // parameters changed since the last remesh started
    double dirty_since = 0;
    bool features_dirty = false;
    bool ui_dirty = true;
    bool confirm_open = false;  // a dialog asking before discarding the edits is up

    // degenerate triangle highlighting
    float thin_angle = 20.f;  // degrees; smaller minimum angles count as caps/needles
    degeneracy_report input_degeneracies, output_degeneracies;
    bool degeneracies_dirty = false;  // also covers the valence highlights
    valence_report input_valence, output_valence;
    int focus_index = -1;  // position in the list stepped through by Previous/Next
};

const char* const kValenceNames[2] = {"Valence below 6", "Valence above 6"};
const char* const kDegeneracyNames[kDegeneracyKinds] = {"Coincident vertices", "Zero-area caps", "Thin caps",
                                                         "Needles"};
// Hover text explaining a degeneracy kind; thin_angle is the current
// threshold in degrees. Line breaks keep the tooltip narrow.
std::string degeneracy_tip(degeneracy kind, float thin_angle) {
    char angle[32];
    std::snprintf(angle, sizeof angle, "%.1f", thin_angle);
    switch (kind) {
    case degeneracy::coincident:
        return "Two of the triangle's corners are at exactly the same position,\n"
               "so one edge has zero length and the triangle has no area.";
    case degeneracy::zero_area:
        return "The three corners are distinct but lie on one straight line,\n"
               "so the triangle has no area: angles of 0, 0 and 180 degrees.";
    case degeneracy::cap:
        return std::string("Nearly flattened: the smallest angle is below ") + angle +
               " degrees and one angle\n"
               "is over 150 degrees, so one corner lies almost on the opposite edge.";
    case degeneracy::needle:
        return std::string("Long and thin: the smallest angle is below ") + angle +
               " degrees and no angle is\n"
               "near 180, so one edge is much shorter than the other two.";
    }
    return {};
}

std::string with_commas(long long n) {
    std::string s = std::to_string(n < 0 ? -n : n);
    for (int i = int(s.size()) - 3; i > 0; i -= 3) s.insert(size_t(i), ",");
    return n < 0 ? "-" + s : s;
}

std::string format(const char* fmt, double v) {
    char buf[64];
    std::snprintf(buf, sizeof buf, fmt, v);
    return buf;
}

trimesh::remesher_options make_options(const app_state& st) {
    trimesh::remesher_options o;
    o.target_edge_length = st.p.size * st.box.longest_side;
    o.feature_angle = st.p.feature_angle;
    o.iterations = st.p.iterations;
    o.curvature_angle = st.p.curvature_refinement ? st.p.curvature_angle : 0.f;
    o.detect_features = st.p.detect_features;
    o.multithreading = st.p.multithreading;
    o.max_refinement = st.p.max_refinement;
    o.min_loop_vertices = st.p.min_loop_vertices;
    o.feature_strip_width = st.p.feature_strip_width;
    o.min_feature_length = st.p.min_feature_length;
    o.refine_features = st.p.refine_features;
    o.coarsen_features = st.p.coarsen_features;
    o.remesh_boundaries = st.p.remesh_boundaries;
    o.presplit = st.p.presplit;
    o.merge_vertices = st.p.merge_vertices;
    o.flip_zero_area = st.p.flip_zero_area;
    o.align_diagonals = st.p.align_diagonals;
    o.align_min_angle = st.p.align_min_angle;
    o.flip_planar_input = st.p.flip_planar_input;
    o.remove_feature_caps = st.p.remove_feature_caps;
    o.flip_for_angles = st.p.flip_for_angles;
    o.collapse_valence5_pairs = st.p.collapse_valence5_pairs;
    o.balance_valence = st.p.balance_valence;
    o.remove_valence4 = st.p.remove_valence4;
    o.tracked_projection = st.p.tracked_projection;
    o.remove_valence3 = st.p.remove_valence3;
    o.improve_feature_fans = st.p.improve_feature_fans;
    o.protect_feature_ends = st.p.protect_feature_ends;
    return o;
}

selection_settings current_selection_settings(const app_state& st) {
    selection_settings s;
    s.feature_angle = st.p.feature_angle;
    s.strip_width = st.p.feature_strip_width;
    s.min_feature_length = st.p.min_feature_length;
    s.merge = st.p.merge_vertices;
    s.flip_zero_area = st.p.flip_zero_area;
    s.detect_features = st.p.detect_features;
    s.size = st.p.size;
    // as remeshing uses them
    s.curvature_angle = st.p.curvature_refinement ? st.p.curvature_angle : 0.f;
    s.max_refinement = st.p.curvature_refinement ? st.p.max_refinement : 0.f;
    return s;
}

int edit_count(const app_state& st) { return int(st.added_features.size() + st.removed_features.size()); }

// Prepares the loaded mesh as the settings say (merging, zero-area flips)
// for the input view. Returns an error message, if any.
std::string prepare_now(app_state& st) {
    if (!st.source) return {};
    auto m = std::make_shared<mesh_data>();
    m->coords = st.source->coords;
    try {
        trimesh::prepare_input(make_options(st), st.source->coords, st.source->tris, m->tris);
    } catch (const std::exception& e) {
        return std::string("Preparing the input failed: ") + e.what();
    }
    st.input = std::move(m);
    st.input_quality = compute_quality(*st.input);
    st.input_gpu.set_surface(*st.input, st.box.center);
    st.input_gpu.set_highlight(*st.input, {}, st.box.center);
    st.highlighted.clear();
    st.degeneracies_dirty = true;
    st.focus_index = -1;
    st.features_dirty = true;
    st.ui_dirty = true;
    return {};
}

// Selects the features on the loaded mesh with the current settings, with
// the hand edits applied. Returns an error message, if any.
std::string select_now(app_state& st) {
    if (!st.input) return {};
    trimesh::remesher_options o = make_options(st);
    for (const edge_key& e : st.added_features) o.added_features.insert(o.added_features.end(), {e.first, e.second});
    for (const edge_key& e : st.removed_features)
        o.removed_features.insert(o.removed_features.end(), {e.first, e.second});
    auto sel = std::make_shared<trimesh::feature_selection>();
    try {
        trimesh::select_features(o, st.source->coords, st.source->tris, *sel);
    } catch (const std::exception& e) {
        return std::string("Selecting features failed: ") + e.what();
    }
    st.features.clear();
    for (size_t i = 0; i + 1 < sel->features.size(); i += 2)
        st.features.insert(make_edge_key(sel->features[i], sel->features[i + 1]));
    auto run = std::make_shared<selection_run>();
    run->selection = std::move(sel);
    run->with = current_selection_settings(st);
    st.selected = std::move(run);
    st.features_dirty = true;
    st.dirty = true;
    st.dirty_since = -1e9;  // remesh straight away
    st.ui_dirty = true;
    return {};
}

void start_remesh(app_state& st) {
    if (!st.input || !st.selected) return;
    if (st.job) {
        st.job->cancel();
        st.cancelled_jobs.push_back(std::move(st.job));
    }
    // the selection with the features as edited since
    auto sel = std::make_shared<trimesh::feature_selection>(*st.selected->selection);
    sel->features.clear();
    for (const edge_key& e : st.features) sel->features.insert(sel->features.end(), {e.first, e.second});
    sel->added.clear();
    for (const edge_key& e : st.added_features) sel->added.insert(sel->added.end(), {e.first, e.second});
    st.job = std::make_unique<remesh_job>(st.source, std::move(sel), make_options(st));
    st.dirty = false;
    st.ui_dirty = true;
}

void cancel_remesh(app_state& st) {
    if (!st.job) return;
    st.job->cancel();
    st.cancelled_jobs.push_back(std::move(st.job));
    st.ui_dirty = true;
}

void mark_dirty(app_state& st, double now) {
    st.dirty = true;
    st.dirty_since = now;
    st.ui_dirty = true;
}

// Makes edge e of the loaded mesh (canonical vertices) a feature (add =
// true) or not, in the features remeshing uses, and records the edit so a
// later selection applies it again.
void set_feature(app_state& st, const edge_key& e, bool add) {
    (add ? st.removed_features : st.added_features).erase(e);
    (add ? st.added_features : st.removed_features).insert(e);
    if (add)
        st.features.insert(e);
    else
        st.features.erase(e);
}

void push_undo(app_state& st) {
    st.edit_history.push_back({st.added_features, st.removed_features, st.features, st.selected});
}

// What a click at pos in the input's view (rectangle pane) would change. A
// plain click toggles the edge nearest to it (within kEdgeReach): a feature
// edge stops being one, any other edge becomes one. A shift-click removes
// the feature edges of the triangle under it (boundary edges stay).
struct edit_target {
    std::vector<std::pair<edge_key, bool>> changes;  // edge, becomes a feature
    std::string message;                             // why nothing changes, if worth saying
};

edit_target find_edit(app_state& st, slikui::Vec2 pos, slikui::Rect pane, bool shift) {
    edit_target out;
    if (!st.input || pane.w <= 0 || pane.h <= 0) return out;
    if (!st.editor.built_for(st.input.get(), st.p.merge_vertices))
        st.editor.build(*st.input, st.box.center, st.p.merge_vertices);
    const mat4 view = st.cam.view(), proj = st.cam.projection(pane.w / pane.h);
    auto project = [&](const double p[3], float& x, float& y, float& depth) {
        float e[4], c[4];
        for (int r = 0; r < 4; r++)
            e[r] = view.m[r] * float(p[0]) + view.m[4 + r] * float(p[1]) + view.m[8 + r] * float(p[2]) + view.m[12 + r];
        for (int r = 0; r < 4; r++)
            c[r] = proj.m[r] * e[0] + proj.m[4 + r] * e[1] + proj.m[8 + r] * e[2] + proj.m[12 + r] * e[3];
        if (c[3] <= 1e-9f) return false;
        x = pane.x + (c[0] / c[3] * 0.5f + 0.5f) * pane.w;
        y = pane.y + (0.5f - c[1] / c[3] * 0.5f) * pane.h;
        depth = -e[2];
        return true;
    };
    const feature_editor::pick hit = st.editor.pick_at(pos.x, pos.y, project);
    constexpr float kEdgeReach = 10.f;  // points
    if (!hit.hit) return out;
    if (shift) {
        bool boundary = false;
        for (int k = 0; k < 3; k++) {
            const edge_key e = make_edge_key(hit.corners[k], hit.corners[(k + 1) % 3]);
            if (!st.features.count(e)) continue;
            if (st.editor.is_boundary(e))
                boundary = true;
            else
                out.changes.emplace_back(e, false);
        }
        if (out.changes.empty() && boundary) out.message = "Boundary edges are always features";
    } else {
        if (hit.edge_distance > kEdgeReach) return out;
        if (st.editor.is_boundary(hit.edge))
            out.message = "Boundary edges are always features";
        else
            out.changes.emplace_back(hit.edge, st.features.count(hit.edge) == 0);
    }
    return out;
}

// A click at pos in the input's view: makes the edit find_edit() finds.
// Returns a message to show, if any.
std::string edit_click(app_state& st, slikui::Vec2 pos, slikui::Rect pane, bool shift) {
    const edit_target target = find_edit(st, pos, pane, shift);
    if (target.changes.empty()) return target.message;
    push_undo(st);
    for (const auto& [e, add] : target.changes) set_feature(st, e, add);
    st.features_dirty = true;
    st.ui_dirty = true;
    return {};
}

// Loads a mesh, replacing the current input and clearing the hand edits.
// Returns an error message, or an empty string on success.
std::string load_mesh(app_state& st, const std::string& path) {
    auto m = std::make_shared<mesh_data>();
    try {
        trimesh::load_obj(path, m->coords, m->tris);
    } catch (const std::exception& e) {
        return e.what();
    }
    cancel_remesh(st);
    st.input_path = path;
    st.source = m;
    st.box = compute_bounds(*m);
    if (const std::string err = prepare_now(st); !err.empty()) return err;
    st.output = mesh_data{};
    st.output_gpu.release();
    st.cam.frame(float(st.box.radius));
    st.added_features.clear();
    st.removed_features.clear();
    st.edit_history.clear();
    st.features.clear();
    return select_now(st);
}

// Collects a finished job, if any. Returns an error message to show, if any.
std::string poll_jobs(app_state& st) {
    std::erase_if(st.cancelled_jobs, [](const std::unique_ptr<remesh_job>& j) { return j->finished(); });
    if (!st.job || !st.job->finished()) return {};
    remesh_result r = st.job->take_result();
    st.job.reset();
    st.ui_dirty = true;
    if (r.cancelled) return {};
    if (!r.error.empty()) return "Remeshing failed: " + r.error;
    st.output = std::move(r.mesh);
    st.output_features.clear();
    for (size_t i = 0; i + 1 < r.features.size(); i += 2) st.output_features.emplace_back(r.features[i], r.features[i + 1]);
    st.output_seconds = r.seconds;
    st.output_quality = compute_quality(st.output);
    st.show_quality = true;  // each finished remesh shows the quality overlay again
    st.output_gpu.set_surface(st.output, st.box.center);
    st.degeneracies_dirty = true;
    st.features_dirty = true;
    return {};
}

// The feature lines drawn: on the input, the features remeshing uses
// (selected, with the hand edits), all edges of the loaded mesh; on the
// output, the feature edges the remesher preserved in the last result.
void refresh_features(app_state& st) {
    if (!st.features_dirty) return;
    st.features_dirty = false;
    if (st.input) {
        if (!st.editor.built_for(st.input.get(), st.p.merge_vertices))
            st.editor.build(*st.input, st.box.center, st.p.merge_vertices);
        edge_list creases, boundaries;
        for (const edge_key& e : st.features) (st.editor.is_boundary(e) ? boundaries : creases).push_back(e);
        st.input_gpu.set_features(*st.input, creases, boundaries, st.box.center);
    }
    if (!st.output.empty()) {
        std::map<edge_key, int> uses;
        for (size_t t = 0; t + 2 < st.output.tris.size(); t += 3)
            for (int k = 0; k < 3; k++) uses[make_edge_key(st.output.tris[t + k], st.output.tris[t + (k + 1) % 3])]++;
        edge_list creases, boundaries;
        for (const auto& [a, b] : st.output_features) {
            const auto it = uses.find(make_edge_key(a, b));
            (it != uses.end() && it->second == 1 ? boundaries : creases).emplace_back(a, b);
        }
        st.output_gpu.set_features(st.output, creases, boundaries, st.box.center);
    }
}

void refresh_degeneracies(app_state& st) {
    if (!st.degeneracies_dirty) return;
    st.degeneracies_dirty = false;
    st.input_degeneracies = st.input ? find_degeneracies(*st.input, st.thin_angle) : degeneracy_report{};
    st.output_degeneracies = find_degeneracies(st.output, st.thin_angle);
    if (st.input) st.input_gpu.set_degeneracies(*st.input, st.input_degeneracies, st.box.center);
    if (!st.output.empty()) st.output_gpu.set_degeneracies(st.output, st.output_degeneracies, st.box.center);
    st.input_valence = st.input ? find_irregular_vertices(*st.input) : valence_report{};
    st.output_valence = find_irregular_vertices(st.output);
    if (st.input) st.input_gpu.set_valence(*st.input, st.input_valence, st.box.center);
    if (!st.output.empty()) st.output_gpu.set_valence(st.output, st.output_valence, st.box.center);
    st.ui_dirty = true;
    st.ui_dirty = true;
}

// The mesh that Previous/Next step through: the input when only the input
// is shown, otherwise the result (falling back to the input before there is
// one).
bool navigating_input(const app_state& st) {
    return st.mode == view_mode::input || st.output.empty();
}

// The degenerate triangles of the visible kinds in that mesh, in kind order.
std::vector<int> degenerate_list(const app_state& st) {
    const degeneracy_report& r = navigating_input(st) ? st.input_degeneracies : st.output_degeneracies;
    std::vector<int> out;
    for (int k = 0; k < kDegeneracyKinds; k++)
        if (st.overlays[navigating_input(st) ? 0 : 1].degeneracy[k]) out.insert(out.end(), r.tris[k].begin(), r.tris[k].end());
    return out;
}

// Moves the camera to the next (step = 1) or previous (-1) degenerate
// triangle, close enough to see it against its neighbours.
void focus_degeneracy(app_state& st, int step) {
    const std::vector<int> list = degenerate_list(st);
    if (list.empty()) {
        st.focus_index = -1;
        return;
    }
    const int n = int(list.size());
    st.focus_index = st.focus_index < 0 ? (step > 0 ? 0 : n - 1) : ((st.focus_index + step) % n + n) % n;
    const mesh_data& m = navigating_input(st) ? *st.input : st.output;
    const int t = list[size_t(st.focus_index)];
    float centre[3] = {0, 0, 0};
    for (int c = 0; c < 3; c++)
        for (int k = 0; k < 3; k++)
            centre[k] += float((m.coords[3 * m.tris[3 * t + c] + k] - st.box.center[k]) / 3.0);
    st.cam.focus(centre, float(6.0 * st.p.size * st.box.longest_side));
    st.ui_dirty = true;
}

std::vector<std::string> sample_meshes() {
    std::vector<std::string> names;
    std::error_code ec;
    for (const auto& e : fs::directory_iterator(REMESHER_MESH_DIR, ec)) {
        if (e.path().extension() == ".obj") names.push_back(e.path().stem().string());
    }
    std::sort(names.begin(), names.end());
    return names;
}

bool write_ppm(const std::string& path, int w, int h) {
    std::vector<unsigned char> px(size_t(w) * size_t(h) * 3);
    glPixelStorei(GL_PACK_ALIGNMENT, 1);
    glReadPixels(0, 0, w, h, GL_RGB, GL_UNSIGNED_BYTE, px.data());
    FILE* f = std::fopen(path.c_str(), "wb");
    if (!f) return false;
    std::fprintf(f, "P6\n%d %d\n255\n", w, h);
    for (int y = h - 1; y >= 0; y--) std::fwrite(&px[size_t(y) * size_t(w) * 3], 1, size_t(w) * 3, f);
    return std::fclose(f) == 0;
}

// ===========================================================================
// UI
// ===========================================================================

// The root widget: owns the 3D view area, handles rotate/pan/zoom, and docks
// the control panel on the right and the overlays inside the view.
class viewport : public slikui::Widget {
public:
    app_state* st = nullptr;
    slikui::Widget* panel = nullptr;
    slikui::Widget* hint = nullptr;
    slikui::Widget* caption_left = nullptr;
    slikui::Widget* caption_right = nullptr;
    slikui::Widget* quality = nullptr;  // quality stats and histogram, bottom right
    // buttons opening each view's overlay pop-over: 0 input, 1 remeshed
    slikui::Widget* overlay_button[2] = {};
    // a left click (press and release without dragging) on the input's
    // view: the point and that view's rectangle
    std::function<void(slikui::Vec2, slikui::Rect, bool)> on_input_click;  // point, pane, shift held
    std::function<void()> on_double_click;
    slikui::Rect scene;  // the 3D area, in logical pixels

    slikui::Size measure(const slikui::Constraints& c) override { return c.clamp({960.f, 640.f}); }

    void arrange(const slikui::Rect& area) override {
        bounds = area;
        const float margin = 12.f;
        float panel_w = 0;
        if (panel) {
            const slikui::Size s = panel->measure(slikui::Constraints::loose({slikui::kInfinite, area.h}));
            panel_w = s.w;
            panel->arrange({area.right() - panel_w, area.y, panel_w, area.h});
        }
        scene = {area.x, area.y, std::max(0.f, area.w - panel_w), area.h};

        const slikui::Rect inner = scene.inset(margin);
        if (hint) {
            const slikui::Size s = hint->measure(slikui::Constraints::loose({inner.w, inner.h}));
            hint->arrange({inner.x, inner.bottom() - s.h, s.w, s.h});
        }
        const bool split = st && st->mode == view_mode::compare;
        const float top = inner.y;
        if (quality) {
            quality->visible = st && st->show_quality;
            const float hint_h = hint ? hint->bounds.h + 8.f : 0.f;
            const slikui::Size s = quality->measure(slikui::Constraints::loose({inner.w, inner.h - hint_h}));
            quality->arrange({inner.right() - s.w, inner.bottom() - hint_h - s.h, s.w, s.h});
        }
        if (caption_left) {
            const slikui::Size s = caption_left->measure(slikui::Constraints::loose({inner.w, inner.h}));
            caption_left->arrange({inner.x, top, s.w, s.h});
        }
        if (caption_right) {
            caption_right->visible = split;
            const slikui::Size s = caption_right->measure(slikui::Constraints::loose({inner.w, inner.h}));
            caption_right->arrange({scene.x + scene.w * 0.5f + margin, top, s.w, s.h});
        }
        // each view's overlay button in its top right corner
        for (int v = 0; v < 2; v++) {
            slikui::Widget* b = overlay_button[v];
            if (!b || !st) continue;
            b->visible = split || (st->mode == view_mode::input) == (v == 0);
            const slikui::Size s = b->measure(slikui::Constraints::loose({inner.w, inner.h}));
            const float right = split && v == 0 ? scene.x + scene.w * 0.5f - margin : inner.right();
            b->arrange({right - s.w, top, s.w, s.h});
        }
    }

    bool on_event(const slikui::Event& e) override {
        using T = slikui::Event::Type;
        switch (e.type) {
        case T::MousePress:
            if (!st || !scene.contains(e.pos) || drag_button_ >= 0) return false;
            if (e.button == slikui::MouseLeft && e.clicks == 2) {
                if (on_double_click) on_double_click();
                // double click: fit the mesh to its pane, keeping the orientation
                const mesh_data* m = st->input ? st->input.get() : &st->output;
                const float w = st->mode == view_mode::compare ? scene.w * 0.5f : scene.w;
                if (scene.h > 0) st->cam.fit(m->coords, st->box.center, w / scene.h);
                return true;
            }
            drag_button_ = e.button;
            press_pos_ = e.pos;
            moved_ = false;
            // right: zoom; middle or shift: pan; otherwise rotate
            drag_ = e.button == slikui::MouseRight                          ? drag_mode::zoom
                    : e.button == slikui::MouseMiddle || e.shift() ? drag_mode::pan
                                                                     : drag_mode::rotate;
            if (drag_ == drag_mode::rotate) {
                // the arcball fills the pane under the press (the left or
                // right half in compare mode)
                slikui::Rect pane = scene;
                if (st->mode == view_mode::compare) {
                    pane.w *= 0.5f;
                    if (e.pos.x >= pane.right()) pane.x += pane.w;
                }
                ball_cx_ = pane.x + pane.w * 0.5f;
                ball_cy_ = pane.y + pane.h * 0.5f;
                st->cam.begin_rotate(e.pos.x - ball_cx_, ball_cy_ - e.pos.y, 0.5f * std::min(pane.w, pane.h));
            }
            ctx->capture_mouse(this);
            return true;
        case T::MouseMove:
            if (drag_button_ < 0) {
                hover_pos = e.pos;
                hovering = st && st->mode != view_mode::output && input_pane().contains(e.pos);
                return false;
            }
            hovering = false;
            if (std::hypot(e.pos.x - press_pos_.x, e.pos.y - press_pos_.y) > kClickSlop) moved_ = true;
            if (drag_ == drag_mode::pan)
                st->cam.pan(e.delta.x, e.delta.y, st->mode == view_mode::compare ? scene.w * 0.5f : scene.w,
                            scene.h);
            else if (drag_ == drag_mode::zoom)
                st->cam.zoom(-e.delta.y / kPixelsPerZoomTick);  // drag up to zoom in
            else
                st->cam.rotate_to(e.pos.x - ball_cx_, ball_cy_ - e.pos.y);
            return true;
        case T::MouseRelease:
            if (e.button != drag_button_) return false;
            drag_button_ = -1;
            ctx->release_mouse(this);
            if (!moved_ && e.button == slikui::MouseLeft && on_input_click && st && st->mode != view_mode::output) {
                slikui::Rect pane = scene;
                if (st->mode == view_mode::compare) pane.w *= 0.5f;
                if (pane.contains(press_pos_)) on_input_click(press_pos_, pane, e.shift());
            }
            hover_pos = e.pos;
            hovering = st && st->mode != view_mode::output && input_pane().contains(e.pos);
            return true;
        case T::MouseLeave:
            hovering = false;
            return false;
        case T::Scroll:
            if (!st || !scene.contains(e.pos)) return false;
            st->cam.zoom(e.scroll.y);
            return true;
        default:
            return false;
        }
    }

    const char* widget_type() const override { return "RemesherViewport"; }

    // the input's view: the left half in compare mode
    slikui::Rect input_pane() const {
        slikui::Rect pane = scene;
        if (st && st->mode == view_mode::compare) pane.w *= 0.5f;
        return pane;
    }
    // where the pointer is over the input's view, when not dragging
    bool hovering = false;
    slikui::Vec2 hover_pos;

private:
    enum class drag_mode { rotate, pan, zoom };
    // vertical drag distance equivalent to one scroll-wheel step
    static constexpr float kPixelsPerZoomTick = 20.f;
    // a press and release closer than this (points) is a click, not a drag
    static constexpr float kClickSlop = 4.f;
    slikui::Vec2 press_pos_;
    bool moved_ = false;

    int drag_button_ = -1;
    drag_mode drag_ = drag_mode::rotate;
    float ball_cx_ = 0, ball_cy_ = 0;  // arcball centre for the current drag
};

// A small filled square showing a highlight colour.
class color_chip : public slikui::Widget {
public:
    explicit color_chip(const float* rgb)
        : color_(std::uint8_t(rgb[0] * 255), std::uint8_t(rgb[1] * 255), std::uint8_t(rgb[2] * 255)) {}
    slikui::Size measure(const slikui::Constraints& c) override { return c.clamp({12.f, 12.f}); }
    bool stretch_cross() const override { return false; }
    void paint(const slikui::PaintEnv& env) const override { env.list.rect(bounds, color_, 3.f); }
    const char* widget_type() const override { return "ColorChip"; }

private:
    slikui::Color color_;
};

// The quality overlay is drawn at 75% of the panel's sizes; slikui's Table
// and Plot have fixed row heights and fonts, so it uses these instead.
constexpr float kQualityScale = 0.75f;

// A label of fixed width (text aligned within it), for table columns.
class cell_label : public slikui::Label {
public:
    cell_label(std::string text, float width) : slikui::Label(std::move(text)), width_(width) {}
    slikui::Size measure(const slikui::Constraints& c) override {
        const slikui::Size s = Label::measure(slikui::Constraints::loose({width_, slikui::kInfinite}));
        return c.clamp({width_, s.h});
    }
    bool stretch_cross() const override { return false; }
    const char* widget_type() const override { return "CellLabel"; }

private:
    float width_;
};

// Histogram of the smallest angle per triangle, 0 to 60 degrees: bars for
// the remeshed mesh, a line for the input (both % of triangles per bin).
class angle_histogram : public slikui::Widget {
public:
    std::vector<float> bars, line;
    float ymax = 10.f;
    slikui::Color bar_color, line_color;

    slikui::Size measure(const slikui::Constraints& c) override {
        return c.clamp({288.f * kQualityScale, 90.f * kQualityScale});
    }
    bool stretch_cross() const override { return true; }  // as wide as the table
    void paint(const slikui::PaintEnv& env) const override {
        env.list.rect(bounds, slikui::Color(255, 255, 255, 14), 3.f);
        const float x0 = bounds.x + 3, x1 = bounds.right() - 3, y0 = bounds.y + 3, y1 = bounds.bottom() - 3;
        for (int k = 1; k < 3; k++) {
            const float y = y1 - (y1 - y0) * k / 3.f;
            env.list.line({x0, y}, {x1, y}, slikui::Color(255, 255, 255, 20), 1.f);
        }
        const float n = float(quality_stats::kBins);
        auto X = [&](float b) { return x0 + (x1 - x0) * b / n; };
        auto Y = [&](float v) { return y1 - (y1 - y0) * std::min(v / ymax, 1.f); };
        for (size_t b = 0; b < bars.size(); b++) {
            const float top = Y(bars[b]);
            if (y1 - top < 0.5f) continue;
            env.list.rect({X(float(b)) + 1, top, X(float(b) + 1) - X(float(b)) - 2, y1 - top}, bar_color, 1.f);
        }
        std::vector<slikui::Vec2> pts;
        for (size_t b = 0; b < line.size(); b++) pts.push_back({X(float(b) + 0.5f), Y(line[b])});
        if (pts.size() > 1) env.list.polyline(pts.data(), pts.size(), line_color, 1.2f);
    }
    const char* widget_type() const override { return "AngleHistogram"; }
};

// A small X that calls on_click when pressed.
class close_button : public slikui::Widget {
public:
    std::function<void()> on_click;
    slikui::Size measure(const slikui::Constraints& c) override { return c.clamp({12.f, 12.f}); }
    bool stretch_cross() const override { return false; }
    bool on_event(const slikui::Event& e) override {
        using T = slikui::Event::Type;
        if (e.type == T::MouseMove) {
            hover_ = bounds.contains(e.pos);
            return false;
        }
        if (e.type == T::MousePress && e.button == slikui::MouseLeft && bounds.contains(e.pos)) {
            if (on_click) on_click();
            return true;
        }
        return false;
    }
    void paint(const slikui::PaintEnv& env) const override {
        const slikui::Color c(255, 255, 255, hover_ ? 255 : 170);
        const slikui::Rect r = bounds.inset(2.5f);
        env.list.line({r.x, r.y}, {r.right(), r.bottom()}, c, 1.5f);
        env.list.line({r.right(), r.y}, {r.x, r.bottom()}, c, 1.5f);
    }
    const char* widget_type() const override { return "CloseButton"; }

private:
    bool hover_ = false;
};

// A colour square of fixed size, or an empty space of that size, so rows
// with and without one line up.
class swatch : public slikui::Widget {
public:
    swatch(const float* rgb, float side) : side_(side) {
        if (rgb) color_ = slikui::Color(std::uint8_t(rgb[0] * 255), std::uint8_t(rgb[1] * 255), std::uint8_t(rgb[2] * 255));
    }
    slikui::Size measure(const slikui::Constraints& c) override { return c.clamp({side_, side_}); }
    bool stretch_cross() const override { return false; }
    void paint(const slikui::PaintEnv& env) const override {
        if (color_.a) env.list.rect(bounds, color_, 2.f);
    }
    const char* widget_type() const override { return "Swatch"; }

private:
    float side_;
    slikui::Color color_ = slikui::Color::transparent();
};

// A small button: a label on a rounded background that calls on_click.
class text_button : public cell_label {
public:
    std::function<void()> on_click;
    using cell_label::cell_label;
    bool on_event(const slikui::Event& e) override {
        using T = slikui::Event::Type;
        if (e.type == T::MouseMove) {
            hover_ = bounds.contains(e.pos);
            return false;
        }
        if (e.type == T::MousePress && e.button == slikui::MouseLeft && bounds.contains(e.pos)) {
            if (on_click) on_click();
            return true;
        }
        return false;
    }
    void paint(const slikui::PaintEnv& env) const override {
        env.list.rect(bounds.inset(-2.f), slikui::Color(255, 255, 255, hover_ ? 50 : 26), 3.f);
        cell_label::paint(env);
    }
    const char* widget_type() const override { return "TextButton"; }

private:
    bool hover_ = false;
};

// Rows of the quality overlay's table: 4 statistics, the degeneracy kinds,
// then the two irregular valence kinds.
constexpr int kQualityStatRows = 4;
constexpr int kQualityRows = kQualityStatRows + kDegeneracyKinds + 2;
const char* const kValenceTips[2] = {
    "Interior vertices with fewer than 6 edges. In a regular\n"
    "triangle grid every vertex has 6; fewer means the\n"
    "triangles around it are stretched open. Boundary\n"
    "vertices are not counted.",
    "Interior vertices with more than 6 edges. In a regular\n"
    "triangle grid every vertex has 6; more means the\n"
    "triangles around it are squeezed together. Boundary\n"
    "vertices are not counted."};

slikui::Panel& add_overlay(slikui::Widget& parent, const std::string& text, slikui::Label** label) {
    auto& p = parent.add<slikui::Panel>();
    p.set_padding(slikui::Padding::sym(10, 5));
    p.set_background(slikui::Color(0, 0, 0, 130));
    p.set_radius(7);
    auto& l = p.add<slikui::Label>(text);
    l.set_color(slikui::Color(255, 255, 255, 200));
    if (label) *label = &l;
    return p;
}

// Opens the pop-over of overlay toggles for one view (0 input, 1 remeshed)
// under its button. Counts are those of that view's mesh when opened.
void open_overlay_popover(slikui::Context& ctx, app_state& st, int v, slikui::Widget& anchor) {
    auto panel = std::make_unique<slikui::Panel>();
    panel->set_padding(slikui::Padding::sym(12, 10));
    panel->set_gap(8);
    panel->set_background(ctx.theme().surface);
    panel->set_border(ctx.theme().border);
    panel->set_radius(ctx.theme().radius);
    view_overlays& o = st.overlays[v];
    const bool have = v == 0 ? bool(st.input) : !st.output.empty();
    const degeneracy_report& degen = v == 0 ? st.input_degeneracies : st.output_degeneracies;
    const valence_report& valence = v == 0 ? st.input_valence : st.output_valence;
    auto count = [&](int n) { return have ? with_commas(n) : std::string("-"); };
    auto changed = [&st] {
        st.focus_index = -1;
        st.ui_dirty = true;
    };

    panel->add<slikui::Label>(v == 0 ? "Show on the input" : "Show on the remeshed mesh")
        .set_color(ctx.theme().text_dim);
    {
        auto& row = panel->add<slikui::Row>();
        row.set_gap(8);
        row.set_cross(slikui::CrossMode::Center);
        row.add<color_chip>(feature_color());
        row.add<slikui::Checkbox>("Feature edges", o.features).on_change([&o, changed](bool b) {
            o.features = b;
            changed();
        });
    }
    {
        auto& row = panel->add<slikui::Row>();
        row.set_gap(8);
        row.set_cross(slikui::CrossMode::Center);
        row.add<color_chip>(boundary_color());
        row.add<slikui::Checkbox>("Boundary edges", o.boundaries).on_change([&o, changed](bool b) {
            o.boundaries = b;
            changed();
        });
    }
    for (int k = 0; k < kDegeneracyKinds; k++) {
        auto& row = panel->add<slikui::Row>();
        row.set_gap(8);
        row.set_cross(slikui::CrossMode::Center);
        row.add<color_chip>(degeneracy_color(degeneracy(k)));
        row.add<slikui::Checkbox>(kDegeneracyNames[k], o.degeneracy[k]).on_change([&o, k, changed](bool b) {
            o.degeneracy[k] = b;
            changed();
        });
        row.add<slikui::Label>(count(degen.count(degeneracy(k)))).set_color(ctx.theme().text_dim);
        row.set_tooltip(degeneracy_tip(degeneracy(k), st.thin_angle));
        for (auto& child : row.children) child->set_tooltip(degeneracy_tip(degeneracy(k), st.thin_angle));
    }
    for (int k = 0; k < 2; k++) {
        auto& row = panel->add<slikui::Row>();
        row.set_gap(8);
        row.set_cross(slikui::CrossMode::Center);
        row.add<color_chip>(valence_color(k == 1));
        row.add<slikui::Checkbox>(kValenceNames[k], o.valence[k]).on_change([&o, k, changed](bool b) {
            o.valence[k] = b;
            changed();
        });
        row.add<slikui::Label>(count(int((k == 0 ? valence.low : valence.high).size())))
            .set_color(ctx.theme().text_dim);
    }
    panel->add<slikui::Checkbox>("Back faces only (see inside)", o.back_faces_only)
        .on_change([&o, changed](bool b) {
            o.back_faces_only = b;
            changed();
        });
    panel->add<slikui::Label>("Both views").set_color(ctx.theme().text_dim);
    panel->add<slikui::Checkbox>("Wireframe", st.wireframe).on_change([&st](bool b) { st.wireframe = b; });
    panel->add<slikui::Checkbox>("Smooth shading", st.smooth_shading)
        .on_change([&st](bool b) { st.smooth_shading = b; })
        .set_tooltip("Interpolate normals across the surface. Feature edges\n"
                     "(set by the feature angle) and boundaries stay sharp.");
    panel->add<slikui::Checkbox>("Quality stats", st.show_quality)
        .on_change([&st, changed](bool b) {
            st.show_quality = b;
            changed();
        });
    ctx.push_popup(std::move(panel), anchor, slikui::PopupDir::Below);
}

// Widgets whose contents change as the app runs.
struct ui_refs {
    slikui::Label* file = nullptr;
    slikui::Label* size_abs = nullptr;
    slikui::Button* remesh = nullptr;
    slikui::ProgressBar* progress = nullptr;
    slikui::Label* status = nullptr;
    slikui::Label* stats[kQualityRows][3] = {};  // quality overlay: name, input, remeshed
    slikui::Row* stat_rows[kQualityRows] = {};
    angle_histogram* histogram = nullptr;
    slikui::Label* caption_left = nullptr;
    slikui::Label* caption_right = nullptr;
    slikui::Button* save = nullptr;
    slikui::Label* degeneracy_focus = nullptr;
    // feature selection settings
    slikui::Slider *feature_angle = nullptr, *strip_width = nullptr, *min_feature_length = nullptr;
    slikui::Checkbox* merge = nullptr;
};

void update_ui(app_state& st, ui_refs& ui) {
    const bool running = st.job != nullptr;
    const bool have_output = !st.output.empty();

    ui.file->set_text(st.input_path.empty() ? "no mesh loaded" : fs::path(st.input_path).filename().string());
    ui.size_abs->set_text("= " + format("%.4g", st.p.size * st.box.longest_side) + " model units");
    ui.remesh->set_text(running ? "Cancel" : "Remesh");
    ui.remesh->set_variant(running ? slikui::Button::Variant::Default : slikui::Button::Variant::Primary);
    ui.save->enabled = have_output;

    for (int k = 0; k < kDegeneracyKinds; k++) {
        // the tip shows wherever the pointer is on the row: slikui uses the
        // innermost hovered widget's tooltip, so set it on every part
        const std::string tip = degeneracy_tip(degeneracy(k), st.thin_angle);
        slikui::Row* row = ui.stat_rows[kQualityStatRows + k];
        row->set_tooltip(tip);
        for (auto& child : row->children) child->set_tooltip(tip);
    }
    {
        const int n = int(degenerate_list(st).size());
        const char* which = navigating_input(st) ? "input" : "remeshed";
        if (n == 0)
            ui.degeneracy_focus->set_text(std::string("none shown in the ") + which + " mesh");
        else if (st.focus_index < 0 || st.focus_index >= n)
            ui.degeneracy_focus->set_text(with_commas(n) + " in the " + which + " mesh");
        else
            ui.degeneracy_focus->set_text(with_commas(st.focus_index + 1) + " of " + with_commas(n) + " (" + which + ")");
    }



    if (running) {
        const int i = st.job->iteration(), n = st.job->total();
        ui.progress->set_value(n > 0 ? float(i - 1) / float(n) : 0.f);
        ui.status->set_text(n > 0 ? "Iteration " + std::to_string(i) + " of " + std::to_string(n)
                                  : "Preparing...");
    } else {
        ui.progress->set_value(have_output ? 1.f : 0.f);
        if (have_output && st.dirty && !st.auto_remesh)
            ui.status->set_text("Parameters changed - press Remesh");
        else if (have_output)
            ui.status->set_text("Done in " + format("%.2f", st.output_seconds) + " s");
        else
            ui.status->set_text("");
    }

    auto tri_count = [](const mesh_data& m) { return with_commas(m.num_triangles()) + " triangles"; };
    const std::string in_caption = st.input ? "Input  |  " + tri_count(*st.input) : "Input";
    const std::string out_caption = have_output ? "Remeshed  |  " + tri_count(st.output) : "Remeshed  |  working...";
    switch (st.mode) {
    case view_mode::input: ui.caption_left->set_text(in_caption); break;
    case view_mode::output: ui.caption_left->set_text(out_caption); break;
    case view_mode::compare:
        ui.caption_left->set_text(in_caption);
        ui.caption_right->set_text(out_caption);
        break;
    }

    // statistics table: input vs remeshed
    const quality_stats& qi = st.input_quality;
    const quality_stats& qo = st.output_quality;
    auto out = [&](const std::string& s) { return have_output ? s : std::string("-"); };
    const int ni = st.input ? st.input->num_triangles() : 0;
    const int vi = st.input ? st.input->num_vertices() : 0;
    auto degen_row = [&](degeneracy d) -> std::vector<std::string> {
        return {kDegeneracyNames[int(d)], st.input ? with_commas(st.input_degeneracies.count(d)) : std::string("-"),
                out(with_commas(st.output_degeneracies.count(d)))};
    };
    auto valence_row = [&](bool high) -> std::vector<std::string> {
        auto count = [high](const valence_report& r) { return with_commas(int((high ? r.high : r.low).size())); };
        return {kValenceNames[high], st.input ? count(st.input_valence) : std::string("-"), out(count(st.output_valence))};
    };
    const std::vector<std::vector<std::string>> rows = {
        {"Triangles", with_commas(ni), out(with_commas(st.output.num_triangles()))},
        {"Vertices", with_commas(vi), out(with_commas(st.output.num_vertices()))},
        {"Min angle", format("%.1f deg", qi.worst_min_angle), out(format("%.1f deg", qo.worst_min_angle))},
        {"Angles < 30", format("%.1f%%", 100 * qi.frac_below_30), out(format("%.1f%%", 100 * qo.frac_below_30))},
        degen_row(degeneracy::coincident),
        degen_row(degeneracy::zero_area),
        degen_row(degeneracy::cap),
        degen_row(degeneracy::needle),
        valence_row(false),
        valence_row(true),
    };
    for (int r = 0; r < kQualityRows; r++)
        for (int c = 0; c < 3; c++) ui.stats[r][c]->set_text(rows[size_t(r)][size_t(c)]);

    // histogram of each triangle's smallest angle: bars for the result,
    // a line for the input
    auto series = [](const quality_stats& q) {
        std::vector<float> v;
        for (double h : q.min_angle_histogram) v.push_back(float(100 * h));
        return v;
    };
    float ymax = 10.f;
    for (double h : qi.min_angle_histogram) ymax = std::max(ymax, float(100 * h));
    if (have_output)
        for (double h : qo.min_angle_histogram) ymax = std::max(ymax, float(100 * h));
    ui.histogram->bars = have_output ? series(qo) : std::vector<float>{};
    ui.histogram->line = st.input ? series(qi) : std::vector<float>{};
    ui.histogram->ymax = ymax * 1.1f;
}

// What the Reset button runs after setting the parameters back to their
// defaults: each puts one widget back in step with the value it edits,
// firing its on_change so whatever depends on it (enabled sliders, a new
// remesh) follows.
std::vector<std::function<void()>>& widget_resets() {
    static std::vector<std::function<void()>> resets;
    return resets;
}

// A slider editing value (float or int).
template <class T>
slikui::Slider& add_param_slider(slikui::Container& col, const char* label, float min, float max, T& value,
                                 const char* fmt, std::function<void(float)> on_change) {
    auto& s = col.add<slikui::Slider>(min, max);
    s.set_label(label);
    s.set_format(fmt);
    s.set_value(float(value), false);
    s.on_change(std::move(on_change));
    widget_resets().push_back([&s, &value] { s.set_value(float(value), true); });
    return s;
}

// A checkbox editing value.
slikui::Checkbox& add_param_checkbox(slikui::Container& col, const char* label, bool& value) {
    auto& c = col.add<slikui::Checkbox>(label, value);
    widget_resets().push_back([&c, &value] { c.set_checked(value, true); });
    return c;
}

struct cli_args {
    std::string mesh;
    std::string snapshot;
    int up_axis = 2;
    bool focus_next = false;
    bool smooth = false;
};

cli_args parse_args(int argc, char** argv) {
    cli_args a;
    for (int i = 1; i < argc; i++) {
        const std::string arg = argv[i];
        if (arg == "--snapshot" && i + 1 < argc)
            a.snapshot = argv[++i];
        else if (arg == "--smooth")
            a.smooth = true;
        else if (arg == "--focus-next")
            a.focus_next = true;
        else if (arg == "--up" && i + 1 < argc)
            a.up_axis = std::clamp(argv[++i][0] - 'x', 0, 2);
        else
            a.mesh = arg;
    }
    if (a.mesh.empty()) a.mesh = std::string(REMESHER_MESH_DIR) + "/bunny.obj";
    return a;
}

}  // namespace

int main(int argc, char** argv) {
    const cli_args args = parse_args(argc, argv);

    slikui::glfw::GlfwWindow win(1440, 900, "remesher");
    win.set_min_size(900, 560);
    if (!win.ok()) return 1;

    slikui::opengl::OpenglSink sink;
    if (!sink.init()) return 1;
    renderer gfx;
    if (!gfx.init()) return 1;

    slikui::Context ctx(sink);
    const std::string font = slikui::find_system_font();
    if (font.empty() || !ctx.load_font_file(font))
        ctx.load_font_memory(slikui::text::default_font_data(), slikui::text::default_font_size());

    app_state st;
    st.cam.up_axis = args.up_axis;
    st.smooth_shading = args.smooth;
    ui_refs ui;
    double now = 0;

    auto toast = [&](const std::string& msg) {
        ctx.push_toast(std::make_unique<slikui::Toast>(msg), 4.0);
    };
    // Asks before discarding the hand edits to the input's features: runs
    // on_ok if the user agrees, on_cancel otherwise (also on Escape or the
    // close button).
    auto confirm_discard = [&](const std::string& title, const std::string& message, const std::string& ok,
                               std::function<void()> on_ok, std::function<void()> on_cancel) {
        st.confirm_open = true;
        auto box = std::make_unique<slikui::MessageBox>(title, message);
        box->set_modal(true);
        auto agreed = std::make_shared<bool>(false);
        box->add_button(ok, [agreed] { *agreed = true; }).set_variant(slikui::Button::Variant::Primary);
        box->add_button("Cancel", nullptr);
        box->on_close([&st, agreed, on_ok = std::move(on_ok), on_cancel = std::move(on_cancel)] {
            st.confirm_open = false;
            if (*agreed) {
                if (on_ok) on_ok();
            } else if (on_cancel) {
                on_cancel();
            }
        });
        ctx.open_dialog(std::move(box));
    };
    auto edits_text = [&] {
        const int n = edit_count(st);
        return n == 1 ? std::string("your 1 feature edit") : "your " + with_commas(n) + " feature edits";
    };
    auto open_mesh = [&](const std::string& path) {
        auto load = [&st, &toast, path] {
            const std::string err = load_mesh(st, path);
            if (!err.empty()) toast(err);
        };
        if (edit_count(st) == 0) {
            load();
            return;
        }
        confirm_discard("Open another mesh?",
                        "Opening " + fs::path(path).filename().string() + " discards " + edits_text() + ".",
                        "Discard edits and open", load, nullptr);
    };

    auto& root = ctx.set_root<viewport>();
    root.st = &st;

    // ----- control panel -----
    auto& panel = root.add<slikui::Panel>();
    root.panel = &panel;
    panel.set_padding(14).set_gap(10);
    panel.set_background(slikui::Color::from_hex(0x15171C));
    panel.set_border(slikui::Color(255, 255, 255, 22));
    panel.draw_border_ = true;

    auto& scroll = panel.add<slikui::ScrollArea>();
    scroll.hint_w_ = 330.f;
    scroll.hint_h_ = 1e5f;  // fill the panel's height
    scroll.content().set_gap(10);
    scroll.add<slikui::Label>("remesher").set_font_size(20).set_bold();
    scroll.add<slikui::Label>("Feature-preserving isotropic remeshing").set_color(ctx.theme().text_dim);

    // which mesh the view shows
    {
        auto& seg = scroll.add<slikui::Segmented>();
        seg.set_items({"Input", "Remeshed", "Compare"});
        seg.set_fill(true);
        seg.set_selected(long(st.mode));
        seg.on_select([&](size_t i) {
            st.mode = view_mode(i);
            st.focus_index = -1;
            st.ui_dirty = true;
        });
    }

    // Mesh: the loaded file's name, then the buttons to open another
    auto& sec_mesh = scroll.add<slikui::Column>();
    sec_mesh.set_gap(8);
    ui.file = &sec_mesh.add<slikui::Label>("");
    const std::vector<std::string> samples = sample_meshes();
    auto& file_row = sec_mesh.add<slikui::Row>();
    file_row.set_gap(8);
    file_row.add<slikui::Button>("Open...").on_click([&] {
        auto fb = std::make_unique<slikui::FileBrowser>(slikui::FileBrowser::Mode::Open, "Open mesh");
        fb->set_filters({"*.obj"});
        fb->set_path(st.input_path.empty() ? std::string(REMESHER_MESH_DIR)
                                           : fs::path(st.input_path).parent_path().string());
        fb->on_pick([&](const std::string& path) { open_mesh(path); });
        ctx.open_dialog(std::move(fb));
    });
    // The sample meshes, in a dialog with a scrolling list (a Dropdown's
    // popup does not scroll, so samples past the bottom of the window were
    // unreachable). One click opens the sample.
    file_row.add<slikui::Button>("Examples...").on_click([&] {
        auto dlg = std::make_unique<slikui::Dialog>("Example meshes");
        dlg->set_modal(true);
        slikui::Dialog* d = dlg.get();
        auto& list_scroll = dlg->content().add<slikui::ScrollArea>();
        list_scroll.hint_w_ = 320.f;
        list_scroll.hint_h_ = 480.f;
        auto& list = list_scroll.add<slikui::ListView>();
        list.set_items(samples).set_single_click_activate(true);
        const std::string current = fs::path(st.input_path).stem().string();
        for (size_t i = 0; i < samples.size(); i++)
            if (samples[i] == current) list.set_selected(long(i));
        list.on_activate([&, d](size_t i) {
            const std::string path = std::string(REMESHER_MESH_DIR) + "/" + samples[i] + ".obj";
            d->request_close();
            open_mesh(path);
        });
        ctx.open_dialog(std::move(dlg));
    });

    auto& acc = scroll.add<slikui::Accordion>();
    acc.set_gap(6);
    acc.set_exclusive(false);


    // Feature selection, on the loaded mesh's edges. Changing these
    // selects the features again; the hand edits are applied again.
    auto& sec_select = acc.add_section("Feature selection", true);
    sec_select.set_gap(8);
    // the tabs and pages sit in a column of their own: the section shows or
    // hides its direct children itself
    auto& sec_select_body = sec_select.add<slikui::Column>();
    sec_select_body.set_gap(8);
    auto& sec_select_tabs = sec_select_body.add<slikui::Tabs>();
    auto& basic_select = sec_select_body.add<slikui::Column>();
    auto& adv_select = sec_select_body.add<slikui::Column>();
    basic_select.set_gap(8);
    adv_select.set_gap(8);
    adv_select.visible = false;
    sec_select_tabs.set_tabs({"Basic", "Advanced"})
        .set_selected(0)
        .on_change([&basic_select, &adv_select](size_t i) {
            basic_select.visible = i == 0;
            adv_select.visible = i == 1;
        });
    auto& detect = add_param_checkbox(basic_select, "Select features", st.p.detect_features);
    detect.set_tooltip("Select creases from the angles between triangles, as set\n"
                       "below. Off: only boundary edges and edges you add are\n"
                       "features.");
    ui.feature_angle = &add_param_slider(basic_select, "Feature angle", 0.f, 180.f, st.p.feature_angle, "%.0f deg",
                                         [&](float v) { st.p.feature_angle = v; });
    ui.feature_angle->set_step(1.f);
    ui.merge = &add_param_checkbox(adv_select, "Merge coincident vertices", st.p.merge_vertices);
    ui.merge->on_change([&](bool v) { st.p.merge_vertices = v; });
    ui.merge->set_tooltip("Merge input vertices at exactly the same position,\n"
                          "joining patches exported separately so their seams\n"
                          "are not treated as boundaries.");
    add_param_checkbox(adv_select, "Flip zero-area triangles", st.p.flip_zero_area)
        .on_change([&](bool v) { st.p.flip_zero_area = v; })
        .set_tooltip("Before features are selected, remove triangles with zero\n"
                     "area whose third corner lies inside an edge, by flipping\n"
                     "that edge against the triangle across it. The surface does\n"
                     "not change and creases along the edge are kept.");
    ui.strip_width = &add_param_slider(adv_select, "Thin feature strip width", 0.f, 1.f, st.p.feature_strip_width,
                                       "%.2f", [&](float v) { st.p.feature_strip_width = v; });
    ui.strip_width->set_tooltip("Input triangles with a height below this fraction of the\n"
                                "edge length are thin (needles, slivers, caps). Creases\n"
                                "beside them are measured across them: folds made by a bad\n"
                                "triangle are dropped, and a crease split over a sliver\n"
                                "keeps one line. 0: off.");
    ui.min_feature_length = &add_param_slider(adv_select, "Min crease length", 0.f, 4.f, st.p.min_feature_length,
                                              "%.2f", [&](float v) { st.p.min_feature_length = v; });
    ui.min_feature_length->set_tooltip("Dangling crease lines shorter than this many edge\n"
                                       "lengths are dropped. Loops and boundaries are never\n"
                                       "dropped (remove a loop by hand). 0: off.");
    auto enable_selection = [&ui](bool on) {
        for (slikui::Widget* w : {static_cast<slikui::Widget*>(ui.feature_angle), static_cast<slikui::Widget*>(ui.strip_width),
                                  static_cast<slikui::Widget*>(ui.min_feature_length)})
            w->enabled = on;
    };
    enable_selection(st.p.detect_features);
    detect.on_change([&st, enable_selection](bool v) {
        st.p.detect_features = v;
        enable_selection(v);
    });

    // Parameters
    auto& sec_params = acc.add_section("Remeshing", true);
    sec_params.set_gap(8);
    // the tabs and pages sit in a column of their own: the section shows or
    // hides its direct children itself
    auto& sec_params_body = sec_params.add<slikui::Column>();
    sec_params_body.set_gap(8);
    auto& sec_params_tabs = sec_params_body.add<slikui::Tabs>();
    auto& basic_params = sec_params_body.add<slikui::Column>();
    auto& adv_params = sec_params_body.add<slikui::Column>();
    basic_params.set_gap(8);
    adv_params.set_gap(8);
    adv_params.visible = false;
    sec_params_tabs.set_tabs({"Basic", "Advanced"})
        .set_selected(0)
        .on_change([&basic_params, &adv_params](size_t i) {
            basic_params.visible = i == 0;
            adv_params.visible = i == 1;
        });
    add_param_slider(basic_params, "Edge length (fraction of size)", 0.004f, 0.1f, st.p.size, "%.3f",
                     [&](float v) {
                         st.p.size = v;
                         mark_dirty(st, now);
                     })
        .set_log_scale(true);
    ui.size_abs = &basic_params.add<slikui::Label>("");
    ui.size_abs->set_color(ctx.theme().text_dim);
    auto& refine = add_param_checkbox(basic_params, "Curvature refinement", st.p.curvature_refinement);
    refine.set_tooltip("Shorten edges where the surface curves, as set below.\n"
                       "Off: uniform edge length.");
    auto& curvature_slider = add_param_slider(basic_params, "Curvature angle", 0.f, 45.f, st.p.curvature_angle, "%.1f deg",
                     [&](float v) {
                         st.p.curvature_angle = v;
                         mark_dirty(st, now);
                     });
    curvature_slider.set_step(0.5f)
        .set_tooltip("Shorten edges where the surface curves, so its normal\n"
                     "turns by at most about this angle along one edge (down to\n"
                     "the edge length / max refinement). Input facets larger than\n"
                     "the edge length are flat, so they are not refined.\n"
                     "0: uniform edge length.");
    add_param_checkbox(basic_params, "Remesh boundary edges", st.p.remesh_boundaries)
        .on_change([&](bool v) {
            st.p.remesh_boundaries = v;
            mark_dirty(st, now);
        })
        .set_tooltip("Split and collapse boundary edges as feature edges\n"
                     "(following Split and Collapse feature edges, under\n"
                     "Advanced). Off: boundaries are kept as they are.");
    add_param_slider(adv_params, "Iterations", 1.f, 40.f, st.p.iterations, "%.0f", [&](float v) {
        st.p.iterations = int(v + 0.5f);
        mark_dirty(st, now);
    }).set_step(1.f);
    auto& refinement_slider = add_param_slider(adv_params, "Max refinement (target / shortest)", 1.f, 50.f,
                                               st.p.max_refinement, "%.1fx", [&](float v) {
                                                   st.p.max_refinement = v;
                                                   mark_dirty(st, now);
                                               });
    refinement_slider.set_log_scale(true).set_tooltip(
        "Curvature refinement never makes edges shorter than the\n"
        "target edge length divided by this. 1: no refinement.");
    curvature_slider.enabled = refinement_slider.enabled = st.p.curvature_refinement;
    refine.on_change([&, sliders = std::array<slikui::Widget*, 2>{&curvature_slider, &refinement_slider}](bool v) {
        st.p.curvature_refinement = v;
        for (slikui::Widget* w : sliders) w->enabled = v;
        mark_dirty(st, now);
    });
    add_param_slider(adv_params, "Min vertices per feature loop", 0.f, 32.f, st.p.min_loop_vertices, "%.0f",
                     [&](float v) {
                         st.p.min_loop_vertices = int(v + 0.5f);
                         mark_dirty(st, now);
                     })
        .set_step(1.f)
        .set_tooltip("Closed feature or boundary lines, like the rim of a hole,\n"
                     "are never coarsened below this many vertices. 0: no limit.");
    add_param_checkbox(adv_params, "Split feature edges", st.p.refine_features).on_change([&](bool v) {
        st.p.refine_features = v;
        mark_dirty(st, now);
    });
    add_param_checkbox(adv_params, "Collapse feature edges", st.p.coarsen_features).on_change([&](bool v) {
        st.p.coarsen_features = v;
        mark_dirty(st, now);
    });
    add_param_checkbox(adv_params, "Align diagonals with curvature", st.p.align_diagonals)
        .on_change([&](bool v) {
            st.p.align_diagonals = v;
            mark_dirty(st, now);
        })
        .set_tooltip("Flip diagonals to run along the direction in which the\n"
                     "input curves least (e.g. along a fillet, not across it),\n"
                     "so they don't dent the surface. Uses the input's\n"
                     "curvature tensor; no effect where curvature is the\n"
                     "same in every direction.");
    add_param_slider(adv_params, "Alignment min angle", 0.f, 60.f, st.p.align_min_angle, "%.0f deg",
                     [&](float v) {
                         st.p.align_min_angle = v;
                         mark_dirty(st, now);
                     })
        .set_step(1.f)
        .set_tooltip("Flips that align diagonals may not create a triangle\n"
                     "angle below this (unless one was already there).\n"
                     "Lower aligns more, with thinner triangles.");
    add_param_checkbox(adv_params, "Flip planar input edges", st.p.flip_planar_input)
        .on_change([&](bool v) {
            st.p.flip_planar_input = v;
            mark_dirty(st, now);
        })
        .set_tooltip("Before remeshing, flip edges between flat input triangles\n"
                     "where that raises the smallest angle. Feature edges are\n"
                     "never flipped.");
    add_param_checkbox(adv_params, "Remove input caps on features", st.p.remove_feature_caps)
        .on_change([&](bool v) {
            st.p.remove_feature_caps = v;
            mark_dirty(st, now);
        })
        .set_tooltip("Before remeshing, remove input triangles with a smallest\n"
                     "angle under 1 degree and a largest over 150 that touch a\n"
                     "feature edge. Each apex is inserted into the opposite edge\n"
                     "and moved by at most 1% of the edge length; a feature on\n"
                     "that edge carries over to both halves.");
    add_param_checkbox(adv_params, "Split long input edges first", st.p.presplit)
        .on_change([&](bool v) {
            st.p.presplit = v;
            mark_dirty(st, now);
        })
        .set_tooltip("Before the first iteration, split every edge longer than\n"
                     "4/3 of the edge length (with flips), so smoothing never\n"
                     "acts next to triangles much larger than the edge length.");
    add_param_checkbox(adv_params, "Flip edges for angles", st.p.flip_for_angles)
        .on_change([&](bool v) {
            st.p.flip_for_angles = v;
            mark_dirty(st, now);
        })
        .set_tooltip("After each iteration, flip non-feature edges where that\n"
                     "raises the smallest angle of the two triangles, unless\n"
                     "the flip would create a new feature edge.");
    add_param_checkbox(adv_params, "Merge valence-5 pairs", st.p.collapse_valence5_pairs)
        .on_change([&](bool v) {
            st.p.collapse_valence5_pairs = v;
            mark_dirty(st, now);
        })
        .set_tooltip("Each iteration, collapse edges joining two valence-5\n"
                     "vertices into one valence-6 vertex, unless a triangle\n"
                     "would invert or get an angle under 10 degrees.");
    add_param_checkbox(adv_params, "Balance valence", st.p.balance_valence)
        .on_change([&](bool v) {
            st.p.balance_valence = v;
            mark_dirty(st, now);
        })
        .set_tooltip("Each iteration, where a vertex with fewer than 6 edges\n"
                     "meets one with more, flip an edge to move one across,\n"
                     "keeping every angle at 10 degrees or more.");
    add_param_checkbox(adv_params, "Remove valence-3 vertices", st.p.remove_valence3)
        .on_change([&](bool v) {
            st.p.remove_valence3 = v;
            mark_dirty(st, now);
        })
        .set_tooltip("Each iteration, remove every vertex with 3 edges that is\n"
                     "not on a feature, replacing its three triangles with one.");
    add_param_checkbox(adv_params, "Remove valence-4 vertices", st.p.remove_valence4)
        .on_change([&](bool v) {
            st.p.remove_valence4 = v;
            mark_dirty(st, now);
        })
        .set_tooltip("Each iteration, remove vertices with 4 edges that are\n"
                     "not on a feature, if the gap can be filled with two\n"
                     "triangles whose angles are all 10 degrees or more.");
    add_param_checkbox(adv_params, "Improve triangles at features", st.p.improve_feature_fans)
        .on_change([&](bool v) {
            st.p.improve_feature_fans = v;
            mark_dirty(st, now);
        })
        .set_tooltip("Each iteration, where a vertex next to a feature line has\n"
                     "a triangle on that edge with an angle under 20 degrees,\n"
                     "keep whichever is best by smallest angle: its triangles\n"
                     "as they are, collapsing it onto the feature vertex, or\n"
                     "removing it and re-triangulating the hole.");
    add_param_checkbox(adv_params, "Protect feature line ends", st.p.protect_feature_ends)
        .on_change([&](bool v) {
            st.p.protect_feature_ends = v;
            mark_dirty(st, now);
        })
        .set_tooltip("Within one edge length of where a feature line ends,\n"
                     "refuse splits that would fold the surface past the\n"
                     "feature angle.");
    add_param_checkbox(adv_params, "Walk input surface", st.p.tracked_projection)
        .on_change([&](bool v) {
            st.p.tracked_projection = v;
            mark_dirty(st, now);
        })
        .set_tooltip("Project vertices by walking the input surface from the\n"
                     "triangle each one is on, instead of taking the nearest\n"
                     "point anywhere. Keeps vertices on their own side of thin walls.");
    add_param_checkbox(adv_params, "Multi-threading", st.p.multithreading)
        .on_change([&](bool v) {
            st.p.multithreading = v;
            mark_dirty(st, now);
        })
        .set_tooltip("Run the remeshing's parallel parts on 5 threads. The\n"
                     "result is the same either way; only the time changes.");
    auto& run_row = sec_params.add<slikui::Row>();
    run_row.set_gap(8);
    run_row.add<slikui::Checkbox>("Update automatically", st.auto_remesh).on_change([&](bool v) {
        st.auto_remesh = v;
        st.ui_dirty = true;
    });
    run_row.add<slikui::Spacer>();
    run_row.add<slikui::Button>("Reset")
        .on_click([&] {
            st.p = params{};
            for (auto& reset : widget_resets()) reset();
            mark_dirty(st, now);
        })
        .set_tooltip("Set every feature selection and remeshing parameter back\n"
                     "to its default. Your feature edits are kept.");
    ui.remesh = &run_row.add<slikui::Button>("Remesh");
    ui.remesh->set_variant(slikui::Button::Variant::Primary);
    ui.remesh->on_click([&] {
        if (st.job)
            cancel_remesh(st);
        else
            start_remesh(st);
    });
    ui.progress = &sec_params.add<slikui::ProgressBar>();
    ui.status = &sec_params.add<slikui::Label>("");
    ui.status->set_color(ctx.theme().text_dim);

    ui.save = &scroll.add<slikui::Button>("Save remeshed mesh...");
    ui.save->on_click([&] {
        if (st.output.empty()) return;
        auto fb = std::make_unique<slikui::FileBrowser>(slikui::FileBrowser::Mode::Save, "Save remeshed mesh");
        fb->set_filters({"*.obj"});
        fb->set_path(fs::current_path().string());
        fb->name_field().set_text(fs::path(st.input_path).stem().string() + "_remesh.obj");
        fb->on_pick([&](const std::string& path) {
            try {
                trimesh::save_obj(path, st.output.coords, st.output.tris);
                toast("Saved " + fs::path(path).filename().string());
            } catch (const std::exception& e) {
                toast(e.what());
            }
        });
        ctx.open_dialog(std::move(fb));
    });

    // ----- overlays inside the 3D view -----
    root.caption_left = &add_overlay(root, "", &ui.caption_left);
    root.caption_right = &add_overlay(root, "", &ui.caption_right);
    for (int v = 0; v < 2; v++) {
        auto& b = root.add<slikui::IconButton>(slikui::Icon::Layers);
        b.set_tooltip(v == 0 ? "What to show on the input" : "What to show on the remeshed mesh");
        b.on_click([&ctx, &st, &b, v] { open_overlay_popover(ctx, st, v, b); });
        root.overlay_button[v] = &b;
    }
    auto undo_edit = [&] {
        if (st.edit_history.empty()) return;
        app_state::edit_state& last = st.edit_history.back();
        st.added_features = std::move(last.added);
        st.removed_features = std::move(last.removed);
        st.features = std::move(last.features);
        st.selected = std::move(last.selected);  // selected again below if the settings changed since
        st.edit_history.pop_back();
        st.features_dirty = true;
        mark_dirty(st, now);
    };
    root.on_input_click = [&](slikui::Vec2 pos, slikui::Rect pane, bool shift) {
        const size_t edits = st.edit_history.size();
        const std::string msg = edit_click(st, pos, pane, shift);
        if (!msg.empty()) toast(msg);
        st.last_click_edited = st.edit_history.size() != edits;
        if (st.last_click_edited) mark_dirty(st, now);
    };
    // a double click fits the view; its first click's edit is undone
    root.on_double_click = [&] {
        if (st.last_click_edited) undo_edit();
        st.last_click_edited = false;
    };
    for (unsigned mod : {unsigned(slikui::ModCtrl), unsigned(slikui::ModSuper)})
        ctx.add_shortcut(slikui::Key::Z, mod, undo_edit);
    // quality stats and histogram, in the view's bottom right corner
    {
        const float k = kQualityScale;
        const float body = 15.f * k, small = 12.f * k;
        auto& q = root.add<slikui::Panel>();
        root.quality = &q;
        q.set_padding(slikui::Padding::sym(10 * k, 8 * k));
        q.set_gap(4 * k);
        q.set_background(slikui::Color(0, 0, 0, 150));
        q.set_radius(7 * k);
        const slikui::Color dim(255, 255, 255, 160);
        auto& head = q.add<slikui::Row>();
        head.set_cross(slikui::CrossMode::Center);
        head.add<slikui::Label>("Quality").set_font_size(body).set_bold();
        head.add<slikui::Spacer>();
        auto& close = head.add<close_button>();
        close.set_tooltip("Hide (show again from the layers button)");
        close.on_click = [&st] {
            st.show_quality = false;
            st.ui_dirty = true;
        };
        const float widths[3] = {150 * k, 84 * k, 92 * k};
        const float chip = 12 * k;
        auto& cols = q.add<slikui::Row>();
        cols.set_gap(6 * k);
        cols.add<swatch>(nullptr, chip);
        const char* titles[3] = {"", "Input", "Remeshed"};
        for (int c = 0; c < 3; c++)
            cols.add<cell_label>(titles[c], widths[c])
                .set_font_size(small)
                .set_color(dim)
                .set_align(c ? slikui::TextAlign::Right : slikui::TextAlign::Left);
        for (int r = 0; r < kQualityRows; r++) {
            auto& row = q.add<slikui::Row>();
            ui.stat_rows[r] = &row;
            row.set_gap(6 * k);
            row.set_cross(slikui::CrossMode::Center);
            const int d = r - kQualityStatRows;  // degeneracy kind, then valence
            row.add<swatch>(d < 0 ? nullptr
                            : d < kDegeneracyKinds ? degeneracy_color(degeneracy(d))
                                                   : valence_color(d == kDegeneracyKinds + 1),
                            chip);
            for (int c = 0; c < 3; c++) {
                auto& l = row.add<cell_label>("", widths[c]);
                l.set_font_size(body).set_align(c ? slikui::TextAlign::Right : slikui::TextAlign::Left);
                ui.stats[r][c] = &l;
            }
            if (d >= kDegeneracyKinds) {
                const char* tip = kValenceTips[d - kDegeneracyKinds];
                row.set_tooltip(tip);
                for (auto& child : row.children) child->set_tooltip(tip);
            }
        }
        // the thin threshold and stepping through the highlighted triangles
        auto& thin = q.add<slikui::Row>();
        thin.set_gap(6 * k);
        thin.set_cross(slikui::CrossMode::Center);
        thin.add<cell_label>("Thin below", 70 * k).set_font_size(small).set_color(dim);
        auto& thin_slider = thin.add<slikui::Slider>(0.1f, 30.f);
        thin_slider.set_log_scale(true);
        thin_slider.set_value(st.thin_angle, false);
        auto& thin_value = thin.add<cell_label>(format("%.1f deg", st.thin_angle), 56 * k);
        thin_value.set_font_size(small).set_align(slikui::TextAlign::Right);
        thin_slider.on_change([&st, &thin_value](float v) {
            st.thin_angle = v;
            st.degeneracies_dirty = true;
            st.focus_index = -1;
            thin_value.set_text(format("%.1f deg", v));
        });
        thin_slider.set_tooltip("Triangles whose smallest angle is below this count as\n"
                                "thin caps or needles.");
        auto& nav = q.add<slikui::Row>();
        nav.set_gap(8 * k);
        nav.set_cross(slikui::CrossMode::Center);
        auto& prev = nav.add<text_button>("Previous", 64 * k);
        prev.set_font_size(small).set_align(slikui::TextAlign::Center);
        prev.on_click = [&st] { focus_degeneracy(st, -1); };
        auto& next = nav.add<text_button>("Next", 48 * k);
        next.set_font_size(small).set_align(slikui::TextAlign::Center);
        next.on_click = [&st] { focus_degeneracy(st, 1); };
        ui.degeneracy_focus = &nav.add<slikui::Label>("");
        ui.degeneracy_focus->set_font_size(small).set_color(dim);
        q.add<slikui::Label>("Smallest angle per triangle (% of triangles)").set_font_size(small).set_color(dim);
        ui.histogram = &q.add<angle_histogram>();
        ui.histogram->bar_color = slikui::Color::from_hex(0xFF9A2E);
        ui.histogram->line_color = slikui::Color::from_hex(0x8FB2E8);
        auto& legend = q.add<slikui::Row>();
        legend.set_gap(14 * k);
        legend.add<slikui::Label>("bars: remeshed").set_font_size(small).set_color(slikui::Color::from_hex(0xFF9A2E));
        legend.add<slikui::Label>("line: input").set_font_size(small).set_color(slikui::Color::from_hex(0x8FB2E8));
        legend.add<slikui::Label>("0 to 60 deg").set_font_size(small).set_color(dim);
    }
    root.hint = &add_overlay(root, "drag: rotate  |  right-drag or scroll: zoom  |  middle-drag or shift-drag: pan  |  double-click: fit  |  input: click toggles an edge, shift-click clears a triangle  |  Ctrl/Cmd+Z: undo", nullptr);

    // Ctrl+R / Cmd+R remeshes now
    for (unsigned mod : {unsigned(slikui::ModCtrl), unsigned(slikui::ModSuper)}) {
        ctx.add_shortcut(slikui::Key::R, mod, [&] { start_remesh(st); });
    }

    open_mesh(args.mesh);

    // ----- frame loop -----
    auto last = std::chrono::steady_clock::now();
    bool snapshot_pending = !args.snapshot.empty();
    while (!win.should_close()) {
        win.dispatch(ctx);
        ctx.set_frame_size(win.point_size());
        ctx.theme().scale = win.ui_scale();
        sink.set_scale(win.ui_scale());

        const auto t = std::chrono::steady_clock::now();
        const double dt = std::chrono::duration<double>(t - last).count();
        last = t;
        now += dt;

        // Select the features again when the selection settings changed,
        // once no slider is being dragged. The hand edits are applied again.
        const bool mouse_down = glfwGetMouseButton(win.handle(), GLFW_MOUSE_BUTTON_LEFT) == GLFW_PRESS;
        if (st.selected && !mouse_down && !(current_selection_settings(st) == st.selected->with)) {
            const selection_settings& was = st.selected->with;
            if (was.merge != st.p.merge_vertices || was.flip_zero_area != st.p.flip_zero_area)
                if (const std::string perr = prepare_now(st); !perr.empty()) toast(perr);
            const std::string serr = select_now(st);
            if (!serr.empty()) toast(serr);
        }

        // remesh shortly after the last parameter change, so dragging a
        // slider doesn't restart the work on every step
        if (st.auto_remesh && st.dirty && now - st.dirty_since > 0.3) start_remesh(st);
        const std::string err = poll_jobs(st);
        if (!err.empty()) toast(err);
        refresh_features(st);
        refresh_degeneracies(st);
        if (st.ui_dirty || st.job) {
            update_ui(st, ui);
            st.ui_dirty = false;
        }

        ctx.tick(slikui::Time{now, slikui::clamp_dt(dt)});

        // ----- 3D scene, then the UI on top -----
        int fw = 0, fh = 0;
        glfwGetFramebufferSize(win.handle(), &fw, &fh);
        const slikui::Vec2 pts = win.point_size();
        const float scale = pts.x > 0 ? float(fw) / pts.x : 1.f;
        glViewport(0, 0, fw, fh);
        glClearColor(0.05f, 0.055f, 0.065f, 1.f);
        glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);

        const int sx = int(root.scene.x * scale), sw = int(root.scene.w * scale);
        const int sh = int(root.scene.h * scale), sy = fh - int((root.scene.y + root.scene.h) * scale);
        draw_style styles[2];  // input, remeshed
        styles[0].color[0] = 0.60f, styles[0].color[1] = 0.67f, styles[0].color[2] = 0.78f;
        styles[1].color[0] = 0.86f, styles[1].color[1] = 0.80f, styles[1].color[2] = 0.70f;
        for (int v = 0; v < 2; v++) {
            draw_style* s = &styles[v];
            const view_overlays& o = st.overlays[v];
            s->wireframe = st.wireframe;
            s->smooth = st.smooth_shading;
            s->features = o.features;
            s->boundaries = o.boundaries;
            s->feature_width = 3.f * scale;
            s->feature_outline = 1.f * scale;
            for (int k = 0; k < kDegeneracyKinds; k++) s->degeneracies[k] = o.degeneracy[k];
            s->marker_size = 10.f * scale;
            s->valence_low = o.valence[0];
            s->valence_high = o.valence[1];
            s->valence_marker_size = 7.f * scale;
            s->back_faces_only = o.back_faces_only;
        }
        // on the input, what a click where the pointer is would change:
        // green for edges that would become features, red for those that
        // would stop being features
        {
            edge_list hl;
            bool adds = false;
            if (root.hovering && st.input && !st.confirm_open) {
                const bool shift = glfwGetKey(win.handle(), GLFW_KEY_LEFT_SHIFT) == GLFW_PRESS ||
                                   glfwGetKey(win.handle(), GLFW_KEY_RIGHT_SHIFT) == GLFW_PRESS;
                for (const auto& [e, add] : find_edit(st, root.hover_pos, root.input_pane(), shift).changes) {
                    hl.push_back(e);
                    adds = add;
                }
            }
            if (hl != st.highlighted && st.input) {
                st.input_gpu.set_highlight(*st.input, hl, st.box.center);
                st.highlighted = std::move(hl);
            }
            st.highlight_adds = adds;
            styles[0].highlight = !st.highlighted.empty();
            const float add_rgb[3] = {0.30f, 1.00f, 0.35f}, remove_rgb[3] = {1.00f, 0.22f, 0.30f};
            std::copy_n(adds ? add_rgb : remove_rgb, 3, styles[0].highlight_color);
        }
        const draw_style &in_style = styles[0], &out_style = styles[1];
        switch (st.mode) {
        case view_mode::input: gfx.draw(st.input_gpu, st.cam, sx, sy, sw, sh, in_style); break;
        case view_mode::output: gfx.draw(st.output_gpu, st.cam, sx, sy, sw, sh, out_style); break;
        case view_mode::compare: {
            const int gap = std::max(1, int(scale));
            const int half = (sw - gap) / 2;
            gfx.draw(st.input_gpu, st.cam, sx, sy, half, sh, in_style);
            gfx.draw(st.output_gpu, st.cam, sx + half + gap, sy, sw - half - gap, sh, out_style);
            break;
        }
        }
        glViewport(0, 0, fw, fh);

        ctx.render(false);  // no background fill: the scene shows through

        if (snapshot_pending && args.focus_next && st.focus_index < 0 && !st.job && !st.dirty && !st.output.empty() &&
            !degenerate_list(st).empty()) {
            focus_degeneracy(st, 1);
            continue;  // render once more with the new camera
        }
        if (snapshot_pending && !st.job && !st.dirty && !st.output.empty()) {
            const bool ok = write_ppm(args.snapshot, fw, fh);
            std::printf("%s %s\n", ok ? "wrote" : "could not write", args.snapshot.c_str());
            return ok ? 0 : 1;
        }
        win.swap();
    }
    return 0;
}
