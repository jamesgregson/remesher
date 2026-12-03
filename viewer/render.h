// OpenGL 3.3 rendering for the viewer: an arcball camera, and flat-shaded
// meshes with optional wireframe and feature-edge overlays.
#ifndef VIEWER_RENDER_H
#define VIEWER_RENDER_H

#include "gl.h"
#include "mesh_data.h"

namespace viewer {

struct mat4 {
    float m[16] = {1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1};  // column-major
};

struct quat {
    float w = 1, x = 0, y = 0, z = 0;
};

// Looks at a target point from a given distance, with its orientation held
// as a quaternion and changed by arcball rotation. The model is first
// rotated so its chosen up axis maps to world +Y; the default orientation
// looks at it from slightly above. Meshes are drawn relative to their
// bounding box centre, so the default target is the origin.
struct camera {
    float target[3] = {0, 0, 0};  // world space
    quat rot = default_rotation();  // world -> camera
    float distance = 3.f;
    float scene_radius = 1.f;
    int up_axis = 2;  // the model axis (0 = X, 1 = Y, 2 = Z) shown pointing up
    // field of view across the narrower side of the viewport, radians
    static constexpr float kFov = 0.70f;

    // fit a scene of the given bounding radius in view, from the default
    // direction
    void frame(float radius);

    // Arcball (Shoemake): a drag turns the view by the rotation carrying
    // the sphere point under the press position to the one under the
    // current position. x, y are relative to the centre of the view
    // (y up) and radius is the sphere's radius, all in the same units.
    // The result depends only on the two positions, not the path between
    // them; outside the sphere a drag rolls about the viewing axis.
    void begin_rotate(float x, float y, float radius);
    void rotate_to(float x, float y);

    // dx, dy and the viewport size in the same units (e.g. points)
    void pan(float dx, float dy, float viewport_w, float viewport_h);
    void zoom(float ticks);
    // centre the view on a point given in model coordinates (relative to
    // the mesh centre), at the given distance
    void focus(const float model_point[3], float new_distance);

    // model -> camera (includes the up-axis rotation)
    mat4 view() const;
    mat4 projection(float aspect) const;

private:
    static quat default_rotation();
    mat4 world_view() const;
    static float fov_y(float aspect);

    // arcball drag state
    quat drag_start_rot_;
    float drag_start_[3] = {0, 0, 1};
    float drag_radius_ = 1.f;
};

// GPU buffers for one mesh. Move-only; frees its buffers when destroyed.
class gpu_mesh {
public:
    gpu_mesh() = default;
    ~gpu_mesh() { release(); }
    gpu_mesh(gpu_mesh&& o) noexcept { *this = static_cast<gpu_mesh&&>(o); }
    gpu_mesh& operator=(gpu_mesh&& o) noexcept;
    gpu_mesh(const gpu_mesh&) = delete;
    gpu_mesh& operator=(const gpu_mesh&) = delete;

    // Uploads the triangles (flat shaded) and their edges. Positions are
    // stored relative to origin to keep float precision near the model.
    void set_surface(const mesh_data& m, const double origin[3]);
    void set_features(const mesh_data& m, const edge_list& features, const double origin[3]);
    // outlines and centre markers for each kind of degenerate triangle
    void set_degeneracies(const mesh_data& m, const degeneracy_report& report, const double origin[3]);
    // markers on vertices with valence below 6 and above 6
    void set_valence(const mesh_data& m, const valence_report& report, const double origin[3]);
    bool empty() const { return tri_.count == 0; }
    void release();

private:
    friend class renderer;
    struct buffer {
        GLuint vao = 0, vbo = 0;
        int count = 0;  // vertices
    };
    static void upload(buffer& b, const float* data, size_t floats, int components_per_vertex[], int attribs);
    static void free(buffer& b);

    buffer tri_;   // position + normal per vertex
    buffer wire_;  // GL_LINES positions
    buffer feat_;  // GL_LINES positions
    buffer degen_lines_[kDegeneracyKinds];    // GL_LINES positions
    buffer degen_markers_[kDegeneracyKinds];  // GL_POINTS positions
    buffer valence_[2];                        // GL_POINTS positions: below 6, above 6
};

// Highlight colour (RGB, 0-1) for each degeneracy kind.
const float* degeneracy_color(degeneracy kind);

// Highlight colour (RGB, 0-1) for vertices with valence below 6 (high =
// false) or above 6 (high = true).
const float* valence_color(bool high);

struct draw_style {
    float color[3] = {0.75f, 0.78f, 0.82f};
    bool wireframe = true;
    bool features = true;
    bool degeneracies[kDegeneracyKinds] = {};
    float marker_size = 10.f;  // pixels
    bool valence_low = false, valence_high = false;
    float valence_marker_size = 7.f;  // pixels
};

class renderer {
public:
    renderer() = default;
    ~renderer();
    renderer(const renderer&) = delete;
    renderer& operator=(const renderer&) = delete;

    bool init();

    // Draws into the given framebuffer rectangle (pixels, origin bottom-left),
    // including the background. Leaves depth test, blending and scissor off.
    void draw(const gpu_mesh& mesh, const camera& cam, int x, int y, int w, int h, const draw_style& style);

private:
    void draw_background(int x, int y, int w, int h);

    GLuint surface_prog_ = 0, line_prog_ = 0, bg_prog_ = 0, marker_prog_ = 0;
    GLuint bg_vao_ = 0;
    struct {
        GLint proj, view, color;
    } su_{}, lu_{};
    struct {
        GLint proj, view, color, size;
    } mu_{};
};

}  // namespace viewer

#endif
