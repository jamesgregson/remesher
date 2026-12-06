#include "render.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace viewer {

namespace {

// --------------------------------------------------------------------------
// Matrix helpers
// --------------------------------------------------------------------------

mat4 multiply(const mat4& a, const mat4& b) {
    mat4 r;
    for (int c = 0; c < 4; c++)
        for (int row = 0; row < 4; row++) {
            float s = 0;
            for (int k = 0; k < 4; k++) s += a.m[k * 4 + row] * b.m[c * 4 + k];
            r.m[c * 4 + row] = s;
        }
    return r;
}

mat4 perspective(float fov_y, float aspect, float zn, float zf) {
    const float f = 1.f / std::tan(fov_y * 0.5f);
    mat4 r;
    std::fill(r.m, r.m + 16, 0.f);
    r.m[0] = f / aspect;
    r.m[5] = f;
    r.m[10] = (zf + zn) / (zn - zf);
    r.m[11] = -1.f;
    r.m[14] = 2.f * zf * zn / (zn - zf);
    return r;
}

// --------------------------------------------------------------------------
// Shaders
// --------------------------------------------------------------------------

const char* kSurfaceVs = R"(
#version 330 core
layout(location=0) in vec3 a_pos;
layout(location=1) in vec3 a_normal;
uniform mat4 u_proj, u_view;
out vec3 v_normal;
out vec3 v_pos;
void main() {
    vec4 p = u_view * vec4(a_pos, 1.0);
    v_pos = p.xyz;
    v_normal = mat3(u_view) * a_normal;
    gl_Position = u_proj * p;
}
)";

// Two lights fixed to the camera. Back faces are tinted red so holes and
// inverted triangles stand out.
const char* kSurfaceFs = R"(
#version 330 core
in vec3 v_normal;
in vec3 v_pos;
uniform vec4 u_color;
out vec4 frag;
void main() {
    vec3 N = normalize(v_normal);
    vec3 base = u_color.rgb;
    if (!gl_FrontFacing) { N = -N; base = vec3(0.70, 0.22, 0.20); }
    vec3 V = normalize(-v_pos);
    vec3 key = normalize(vec3(-0.45, 0.65, 0.65));
    vec3 fill = normalize(vec3(0.6, -0.25, 0.5));
    float diffuse = 0.78 * max(dot(N, key), 0.0) + 0.28 * max(dot(N, fill), 0.0);
    float spec = pow(max(dot(N, normalize(key + V)), 0.0), 40.0) * 0.18;
    frag = vec4(base * (0.20 + diffuse) + vec3(spec), 1.0);
}
)";

// Lines and markers carry the normals of the (up to two) triangles they lie
// on. v_front is 1 when both face the camera; with u_back_only set, those
// are discarded, so only what lies on visible back faces is drawn. Zero
// normals (no triangle, or a zero-area one) never count as facing it.
const char* kLineVs = R"(
#version 330 core
layout(location=0) in vec3 a_pos;
layout(location=1) in vec3 a_n0;
layout(location=2) in vec3 a_n1;
uniform mat4 u_proj, u_view;
out float v_front;
void main() {
    vec4 e = u_view * vec4(a_pos, 1.0);
    bool f0 = dot(mat3(u_view) * a_n0, -e.xyz) > 0.0, f1 = dot(mat3(u_view) * a_n1, -e.xyz) > 0.0;
    v_front = f0 && f1 ? 1.0 : 0.0;
    gl_Position = u_proj * e;
}
)";

const char* kLineFs = R"(
#version 330 core
uniform vec4 u_color;
uniform int u_back_only;
in float v_front;
out vec4 frag;
void main() {
    if (u_back_only != 0 && v_front > 0.5) discard;
    frag = u_color;
}
)";

// Lines of a given width in pixels, as screen-space quads (core profile
// OpenGL ignores glLineWidth above 1). Each segment is two triangles; every
// corner knows its own endpoint, the other one, and which side it is on.
// Ends are extended by half the width so consecutive segments overlap at
// joins. The quad is pulled towards the eye by about its own width in
// world units, so a thick line on a crease is not half buried in the
// faces beside it.
const char* kThickLineVs = R"(
#version 330 core
layout(location=0) in vec3 a_pos;
layout(location=1) in vec3 a_other;
layout(location=2) in float a_side;
layout(location=3) in vec3 a_n0;
layout(location=4) in vec3 a_n1;
uniform mat4 u_proj, u_view;
uniform vec2 u_viewport;  // pixels
uniform float u_width;    // pixels
out float v_front;
void main() {
    vec4 e = u_view * vec4(a_pos, 1.0);
    bool f0 = dot(mat3(u_view) * a_n0, -e.xyz) > 0.0, f1 = dot(mat3(u_view) * a_n1, -e.xyz) > 0.0;
    v_front = f0 && f1 ? 1.0 : 0.0;
    // the world size of one pixel at this depth
    float pixel = 2.0 * max(-e.z, 0.0) / (u_proj[1][1] * u_viewport.y);
    e.xyz -= normalize(e.xyz) * pixel * u_width;
    vec4 p = u_proj * e;
    vec4 q = u_proj * u_view * vec4(a_other, 1.0);
    vec2 half_vp = 0.5 * u_viewport;
    vec2 d = q.xy / q.w * half_vp - p.xy / p.w * half_vp;
    float len = length(d);
    d = len > 1e-6 ? d / len : vec2(1.0, 0.0);
    vec2 n = vec2(-d.y, d.x);
    vec2 offset = (n * a_side - d) * (0.5 * u_width);
    p.xy += offset / half_vp * p.w;
    gl_Position = p;
}
)";

// round markers with a dark rim, sized in pixels
const char* kMarkerVs = R"(
#version 330 core
layout(location=0) in vec3 a_pos;
layout(location=1) in vec3 a_n0;
layout(location=2) in vec3 a_n1;
uniform mat4 u_proj, u_view;
uniform float u_size;
out float v_front;
void main() {
    vec4 e = u_view * vec4(a_pos, 1.0);
    bool f0 = dot(mat3(u_view) * a_n0, -e.xyz) > 0.0, f1 = dot(mat3(u_view) * a_n1, -e.xyz) > 0.0;
    v_front = f0 && f1 ? 1.0 : 0.0;
    gl_Position = u_proj * e;
    gl_PointSize = u_size;
}
)";

const char* kMarkerFs = R"(
#version 330 core
uniform vec4 u_color;
uniform int u_back_only;
in float v_front;
out vec4 frag;
void main() {
    if (u_back_only != 0 && v_front > 0.5) discard;
    float r = length(gl_PointCoord - vec2(0.5)) * 2.0;
    if (r > 1.0) discard;
    vec3 rgb = r > 0.7 ? vec3(0.05) : u_color.rgb;
    frag = vec4(rgb, u_color.a);
}
)";

// vertical gradient from a single fullscreen triangle
const char* kBackgroundVs = R"(
#version 330 core
out float v_t;
void main() {
    vec2 p = vec2(float((gl_VertexID << 1) & 2), float(gl_VertexID & 2));
    v_t = p.y;
    gl_Position = vec4(p * 2.0 - 1.0, 0.0, 1.0);
}
)";

const char* kBackgroundFs = R"(
#version 330 core
in float v_t;
out vec4 frag;
void main() {
    vec3 bottom = vec3(0.075, 0.082, 0.098);
    vec3 top = vec3(0.20, 0.22, 0.26);
    frag = vec4(mix(bottom, top, clamp(v_t, 0.0, 1.0)), 1.0);
}
)";

GLuint compile(GLenum type, const char* src) {
    GLuint s = glCreateShader(type);
    glShaderSource(s, 1, &src, nullptr);
    glCompileShader(s);
    GLint ok = GL_FALSE;
    glGetShaderiv(s, GL_COMPILE_STATUS, &ok);
    if (!ok) {
        char log[1024];
        glGetShaderInfoLog(s, sizeof log, nullptr, log);
        std::fprintf(stderr, "shader error: %s\n", log);
        glDeleteShader(s);
        return 0;
    }
    return s;
}

GLuint build_program(const char* vs_src, const char* fs_src) {
    const GLuint vs = compile(GL_VERTEX_SHADER, vs_src);
    const GLuint fs = compile(GL_FRAGMENT_SHADER, fs_src);
    if (!vs || !fs) return 0;
    const GLuint p = glCreateProgram();
    glAttachShader(p, vs);
    glAttachShader(p, fs);
    glLinkProgram(p);
    glDeleteShader(vs);
    glDeleteShader(fs);
    GLint ok = GL_FALSE;
    glGetProgramiv(p, GL_LINK_STATUS, &ok);
    if (!ok) {
        char log[1024];
        glGetProgramInfoLog(p, sizeof log, nullptr, log);
        std::fprintf(stderr, "program error: %s\n", log);
        glDeleteProgram(p);
        return 0;
    }
    return p;
}

void push_point(std::vector<float>& out, const mesh_data& m, int v, const double origin[3]) {
    for (int k = 0; k < 3; k++) out.push_back(float(m.coords[3 * v + k] - origin[k]));
}

// unit normal of triangle t; zero if it has no area
std::array<float, 3> triangle_normal(const mesh_data& m, int t) {
    const double* p[3];
    for (int c = 0; c < 3; c++) p[c] = &m.coords[3 * size_t(m.tris[3 * size_t(t) + size_t(c)])];
    const double u[3] = {p[1][0] - p[0][0], p[1][1] - p[0][1], p[1][2] - p[0][2]};
    const double w[3] = {p[2][0] - p[0][0], p[2][1] - p[0][1], p[2][2] - p[0][2]};
    const double n[3] = {u[1] * w[2] - u[2] * w[1], u[2] * w[0] - u[0] * w[2], u[0] * w[1] - u[1] * w[0]};
    const double l = std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
    if (!(l > 0)) return {0.f, 0.f, 0.f};
    return {float(n[0] / l), float(n[1] / l), float(n[2] / l)};
}

// The normals of the first two triangles at each edge (the same one twice
// at a boundary edge), keyed by vertex pair, smaller first.
using edge_normals = std::unordered_map<std::uint64_t, std::array<std::array<float, 3>, 2>>;
std::uint64_t pair_key(int a, int b) {
    if (a > b) std::swap(a, b);
    return (std::uint64_t(std::uint32_t(a)) << 32) | std::uint32_t(b);
}
edge_normals find_edge_normals(const mesh_data& m) {
    edge_normals out;
    std::unordered_map<std::uint64_t, int> seen;
    for (int t = 0; t < m.num_triangles(); t++) {
        const std::array<float, 3> n = triangle_normal(m, t);
        for (int c = 0; c < 3; c++) {
            const std::uint64_t k = pair_key(m.tris[3 * size_t(t) + size_t(c)], m.tris[3 * size_t(t) + size_t((c + 1) % 3)]);
            const int count = seen[k]++;
            if (count == 0) out[k] = {n, n};
            else if (count == 1) out[k][1] = n;
        }
    }
    return out;
}

std::array<std::array<float, 3>, 2> normals_of(const edge_normals& normals, int a, int b) {
    const auto it = normals.find(pair_key(a, b));
    if (it == normals.end()) return {};
    return it->second;
}

// six corners (two triangles) per edge for kThickLineVs: position, the
// other endpoint, side, the two face normals
std::vector<float> thick_line_vertices(const mesh_data& m, const edge_list& edges, const edge_normals& normals,
                                       const double origin[3]) {
    std::vector<float> v;
    v.reserve(edges.size() * 6 * 13);
    for (auto& e : edges) {
        const auto n = normals_of(normals, e.first, e.second);
        float a[3], b[3];
        for (int k = 0; k < 3; k++) {
            a[k] = float(m.coords[3 * size_t(e.first) + size_t(k)] - origin[k]);
            b[k] = float(m.coords[3 * size_t(e.second) + size_t(k)] - origin[k]);
        }
        // the other endpoint's perpendicular points the opposite way, so its
        // side +1 lies beside this end's side -1
        auto corner = [&](const float* p, const float* q, float side) {
            v.insert(v.end(), {p[0], p[1], p[2], q[0], q[1], q[2], side, n[0][0], n[0][1], n[0][2], n[1][0],
                               n[1][1], n[1][2]});
        };
        corner(a, b, 1.f), corner(a, b, -1.f), corner(b, a, 1.f);
        corner(a, b, 1.f), corner(b, a, 1.f), corner(b, a, -1.f);
    }
    return v;
}

// a point followed by two normals
void push_point(std::vector<float>& out, const mesh_data& m, int v, const std::array<std::array<float, 3>, 2>& n,
                const double origin[3]) {
    push_point(out, m, v, origin);
    out.insert(out.end(), {n[0][0], n[0][1], n[0][2], n[1][0], n[1][1], n[1][2]});
}

// GL_LINES: position and the two face normals per end
std::vector<float> line_vertices(const mesh_data& m, const edge_list& edges, const edge_normals& normals,
                                 const double origin[3]) {
    std::vector<float> v;
    v.reserve(edges.size() * 18);
    for (auto& e : edges) {
        const auto n = normals_of(normals, e.first, e.second);
        push_point(v, m, e.first, n, origin);
        push_point(v, m, e.second, n, origin);
    }
    return v;
}

}  // namespace

// --------------------------------------------------------------------------
// camera
// --------------------------------------------------------------------------

namespace {

quat multiply(const quat& a, const quat& b) {
    return {a.w * b.w - a.x * b.x - a.y * b.y - a.z * b.z, a.w * b.x + a.x * b.w + a.y * b.z - a.z * b.y,
            a.w * b.y - a.x * b.z + a.y * b.w + a.z * b.x, a.w * b.z + a.x * b.y - a.y * b.x + a.z * b.w};
}

quat normalized(quat q) {
    const float l = std::sqrt(q.w * q.w + q.x * q.x + q.y * q.y + q.z * q.z);
    if (l <= 0.f) return {};
    return {q.w / l, q.x / l, q.y / l, q.z / l};
}

quat axis_angle(float ax, float ay, float az, float angle) {
    const float s = std::sin(angle * 0.5f);
    return {std::cos(angle * 0.5f), ax * s, ay * s, az * s};
}

// Point on the arcball's unit sphere under (x, y): the front hemisphere
// inside the radius, the silhouette circle (z = 0) outside it.
void sphere_point(float x, float y, float radius, float out[3]) {
    x /= radius;
    y /= radius;
    const float d2 = x * x + y * y;
    if (d2 <= 1.f) {
        out[0] = x, out[1] = y, out[2] = std::sqrt(1.f - d2);
    } else {
        const float d = std::sqrt(d2);
        out[0] = x / d, out[1] = y / d, out[2] = 0.f;
    }
}

}  // namespace

// a view from 20 degrees above and 40 degrees round from the front
quat camera::default_rotation() {
    return multiply(axis_angle(1, 0, 0, 0.35f), axis_angle(0, 1, 0, -0.7f));
}

void camera::frame(float radius) {
    scene_radius = std::max(radius, 1e-6f);
    target[0] = target[1] = target[2] = 0.f;
    rot = default_rotation();
    distance = scene_radius / std::sin(kFov * 0.5f) * 1.05f;
}

// widen the vertical field of view in tall viewports so kFov always
// covers the narrower side
float camera::fov_y(float aspect) {
    return aspect >= 1.f ? kFov : 2.f * std::atan(std::tan(kFov * 0.5f) / aspect);
}

void camera::begin_rotate(float x, float y, float radius) {
    drag_radius_ = std::max(radius, 1.f);
    drag_start_rot_ = rot;
    sphere_point(x, y, drag_radius_, drag_start_);
}

void camera::rotate_to(float x, float y) {
    float p[3];
    sphere_point(x, y, drag_radius_, p);
    const float* p0 = drag_start_;
    // shortest rotation taking p0 to p1, in camera space, so the grabbed
    // point follows the cursor
    const float axis[3] = {p0[1] * p[2] - p0[2] * p[1], p0[2] * p[0] - p0[0] * p[2], p0[0] * p[1] - p0[1] * p[0]};
    const float s = std::sqrt(axis[0] * axis[0] + axis[1] * axis[1] + axis[2] * axis[2]);
    const float c = p0[0] * p[0] + p0[1] * p[1] + p0[2] * p[2];
    if (s <= 1e-7f) {
        rot = drag_start_rot_;
        return;
    }
    const quat drag = axis_angle(axis[0] / s, axis[1] / s, axis[2] / s, std::atan2(s, c));
    rot = normalized(multiply(drag, drag_start_rot_));
}

void camera::pan(float dx, float dy, float viewport_w, float viewport_h) {
    const mat4 v = world_view();
    // rows of the view rotation are the camera's right and up axes
    const float right[3] = {v.m[0], v.m[4], v.m[8]};
    const float up[3] = {v.m[1], v.m[5], v.m[9]};
    const float h = std::max(viewport_h, 1.f);
    const float scale = 2.f * distance * std::tan(fov_y(viewport_w / h) * 0.5f) / h;
    for (int k = 0; k < 3; k++) target[k] += (-dx * right[k] + dy * up[k]) * scale;
}

// the model -> world rotation applied by view(): the model's up axis maps
// to world +Y
static void model_to_world(int up_axis, const float in[3], float out[3]) {
    if (up_axis == 2) {  // (x, y, z) -> (x, z, -y)
        out[0] = in[0], out[1] = in[2], out[2] = -in[1];
    } else if (up_axis == 0) {  // (x, y, z) -> (-y, x, z)
        out[0] = -in[1], out[1] = in[0], out[2] = in[2];
    } else {
        out[0] = in[0], out[1] = in[1], out[2] = in[2];
    }
}

void camera::focus(const float model_point[3], float new_distance) {
    model_to_world(up_axis, model_point, target);
    distance = std::clamp(new_distance, scene_radius * 0.002f, scene_radius * 40.f);
}

void camera::fit(const std::vector<double>& coords, const double origin[3], float aspect) {
    if (coords.size() < 3 || !(aspect > 0.f)) return;
    // the orientation alone: model -> rotated frame, and world -> rotated frame
    camera c = *this;
    c.target[0] = c.target[1] = c.target[2] = 0.f;
    c.distance = 0.f;
    const mat4 mv = c.view();

    // The camera stays on the line through the mesh centre (the pivot that
    // rotation turns about), so the mesh stays centred and doesn't swing
    // across the view when rotated afterwards; only the distance changes.
    // A point (x, y, z) in the rotated frame is in view of a camera at
    // (0, 0, cz) looking down -z when |x| <= tx (cz - z), and the same for
    // y, so cz must be at least z + |x| / tx and z + |y| / ty.
    constexpr float kMargin = 0.95f;  // fraction of the view the mesh fills
    const double ty = std::tan(fov_y(aspect) * 0.5) * kMargin, tx = ty * aspect;
    double cz = 0.0;
    for (size_t i = 0; i + 2 < coords.size(); i += 3) {
        const double p[3] = {coords[i] - origin[0], coords[i + 1] - origin[1], coords[i + 2] - origin[2]};
        double q[3];
        for (int r = 0; r < 3; r++) q[r] = mv.m[r] * p[0] + mv.m[4 + r] * p[1] + mv.m[8 + r] * p[2];
        cz = std::max(cz, q[2] + std::max(std::abs(q[0]) / tx, std::abs(q[1]) / ty));
    }
    target[0] = target[1] = target[2] = 0.f;
    distance = std::clamp(float(cz), scene_radius * 0.002f, scene_radius * 40.f);
}

void camera::zoom(float ticks) {
    distance = std::clamp(distance * std::pow(0.88f, ticks), scene_radius * 0.002f, scene_radius * 40.f);
}

// T(0, 0, -distance) * R(rot) * T(-target)
mat4 camera::world_view() const {
    const quat& q = rot;
    const float xx = q.x * q.x, yy = q.y * q.y, zz = q.z * q.z;
    const float xy = q.x * q.y, xz = q.x * q.z, yz = q.y * q.z;
    const float wx = q.w * q.x, wy = q.w * q.y, wz = q.w * q.z;
    const float r[3][3] = {{1 - 2 * (yy + zz), 2 * (xy - wz), 2 * (xz + wy)},
                           {2 * (xy + wz), 1 - 2 * (xx + zz), 2 * (yz - wx)},
                           {2 * (xz - wy), 2 * (yz + wx), 1 - 2 * (xx + yy)}};  // r[row][col]
    mat4 m;
    for (int row = 0; row < 3; row++) {
        for (int col = 0; col < 3; col++) m.m[col * 4 + row] = r[row][col];
        m.m[12 + row] = -(r[row][0] * target[0] + r[row][1] * target[1] + r[row][2] * target[2]);
    }
    m.m[14] -= distance;
    return m;
}

mat4 camera::view() const {
    // rotation taking the model's up axis to world +Y (column-major)
    mat4 r;
    if (up_axis == 2) {  // (x, y, z) -> (x, z, -y)
        r.m[5] = 0.f, r.m[6] = -1.f;
        r.m[9] = 1.f, r.m[10] = 0.f;
    } else if (up_axis == 0) {  // (x, y, z) -> (-y, x, z)
        r.m[0] = 0.f, r.m[1] = 1.f;
        r.m[4] = -1.f, r.m[5] = 0.f;
    }
    return multiply(world_view(), r);
}

mat4 camera::projection(float aspect) const {
    const float zn = std::max(distance - 2.f * scene_radius, distance * 0.01f);
    const float zf = distance + 2.f * scene_radius;
    return perspective(fov_y(aspect), aspect, zn, zf);
}

// --------------------------------------------------------------------------
// gpu_mesh
// --------------------------------------------------------------------------

gpu_mesh& gpu_mesh::operator=(gpu_mesh&& o) noexcept {
    if (this != &o) {
        release();
        tri_ = o.tri_;
        tri_smooth_ = o.tri_smooth_;
        wire_ = o.wire_;
        feat_ = o.feat_;
        bnd_ = o.bnd_;
        hl_ = o.hl_;
        o.tri_ = o.tri_smooth_ = o.wire_ = o.feat_ = o.bnd_ = o.hl_ = buffer{};
        for (int k = 0; k < kDegeneracyKinds; k++) {
            degen_lines_[k] = o.degen_lines_[k];
            degen_markers_[k] = o.degen_markers_[k];
            o.degen_lines_[k] = o.degen_markers_[k] = buffer{};
        }
        for (int k = 0; k < 2; k++) {
            valence_[k] = o.valence_[k];
            o.valence_[k] = buffer{};
        }
    }
    return *this;
}

void gpu_mesh::upload(buffer& b, const float* data, size_t floats, int components[], int attribs) {
    free(b);
    int stride = 0;
    for (int i = 0; i < attribs; i++) stride += components[i];
    if (floats == 0) return;
    glGenVertexArrays(1, &b.vao);
    glBindVertexArray(b.vao);
    glGenBuffers(1, &b.vbo);
    glBindBuffer(GL_ARRAY_BUFFER, b.vbo);
    glBufferData(GL_ARRAY_BUFFER, GLsizeiptr(floats * sizeof(float)), data, GL_STATIC_DRAW);
    size_t offset = 0;
    for (int i = 0; i < attribs; i++) {
        glEnableVertexAttribArray(GLuint(i));
        glVertexAttribPointer(GLuint(i), components[i], GL_FLOAT, GL_FALSE, GLsizei(stride * sizeof(float)),
                              reinterpret_cast<const void*>(offset * sizeof(float)));
        offset += size_t(components[i]);
    }
    glBindVertexArray(0);
    b.count = int(floats / size_t(stride));
}

void gpu_mesh::free(buffer& b) {
    if (b.vbo) glDeleteBuffers(1, &b.vbo);
    if (b.vao) glDeleteVertexArrays(1, &b.vao);
    b = buffer{};
}

void gpu_mesh::release() {
    free(tri_);
    free(tri_smooth_);
    free(wire_);
    free(feat_);
    free(bnd_);
    free(hl_);
    for (int k = 0; k < kDegeneracyKinds; k++) {
        free(degen_lines_[k]);
        free(degen_markers_[k]);
    }
    for (buffer& b : valence_) free(b);
}

namespace {

std::uint64_t edge_key(int a, int b) {
    if (a > b) std::swap(a, b);
    return (std::uint64_t(std::uint32_t(a)) << 32) | std::uint32_t(b);
}

// Position + normal per triangle corner, with normals smoothed within each
// fan of triangles around a vertex that is not cut by a feature, boundary or
// non-manifold edge. Face normals are weighted by the corner angle, so the
// result does not depend on how a flat region is triangulated.
std::vector<float> smooth_vertices(const mesh_data& m, const edge_list& features, const double origin[3]) {
    const int nt = m.num_triangles();
    std::unordered_set<std::uint64_t> sharp;
    for (const auto& [a, b] : features) sharp.insert(edge_key(a, b));
    std::unordered_map<std::uint64_t, std::vector<int>> edge_tris;
    for (int t = 0; t < nt; t++)
        for (int c = 0; c < 3; c++) edge_tris[edge_key(m.tris[3 * t + c], m.tris[3 * t + (c + 1) % 3])].push_back(t);

    // corners 3t+c; union corners at the same vertex across smooth edges
    std::vector<int> parent(size_t(3 * nt));
    for (size_t i = 0; i < parent.size(); i++) parent[i] = int(i);
    auto find = [&](int x) {
        while (parent[size_t(x)] != x) x = parent[size_t(x)] = parent[size_t(parent[size_t(x)])];
        return x;
    };
    auto corner = [&](int t, int v) {
        for (int c = 0; c < 3; c++)
            if (m.tris[3 * t + c] == v) return 3 * t + c;
        return -1;
    };
    for (const auto& [key, ts] : edge_tris) {
        if (ts.size() != 2 || sharp.count(key)) continue;
        const int a = int(key >> 32), b = int(key & 0xffffffffu);
        for (int v : {a, b}) {
            const int c0 = corner(ts[0], v), c1 = corner(ts[1], v);
            if (c0 >= 0 && c1 >= 0) parent[size_t(find(c0))] = find(c1);
        }
    }

    // angle-weighted face normals summed per group
    std::vector<double> face_n(size_t(9 * nt));  // weighted normal per corner
    std::vector<double> group_n(size_t(9 * nt), 0.0);
    for (int t = 0; t < nt; t++) {
        const double* p[3];
        for (int c = 0; c < 3; c++) p[c] = &m.coords[3 * size_t(m.tris[3 * t + c])];
        const double e1[3] = {p[1][0] - p[0][0], p[1][1] - p[0][1], p[1][2] - p[0][2]};
        const double e2[3] = {p[2][0] - p[0][0], p[2][1] - p[0][1], p[2][2] - p[0][2]};
        double n[3] = {e1[1] * e2[2] - e1[2] * e2[1], e1[2] * e2[0] - e1[0] * e2[2], e1[0] * e2[1] - e1[1] * e2[0]};
        const double l = std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
        if (l > 0)
            for (double& x : n) x /= l;
        for (int c = 0; c < 3; c++) {
            const double* o = p[c];
            const double* q = p[(c + 1) % 3];
            const double* r = p[(c + 2) % 3];
            const double u[3] = {q[0] - o[0], q[1] - o[1], q[2] - o[2]};
            const double w[3] = {r[0] - o[0], r[1] - o[1], r[2] - o[2]};
            const double cr[3] = {u[1] * w[2] - u[2] * w[1], u[2] * w[0] - u[0] * w[2], u[0] * w[1] - u[1] * w[0]};
            const double angle = std::atan2(std::sqrt(cr[0] * cr[0] + cr[1] * cr[1] + cr[2] * cr[2]),
                                            u[0] * w[0] + u[1] * w[1] + u[2] * w[2]);
            const int k = 3 * t + c, g = find(k);
            for (int i = 0; i < 3; i++) {
                face_n[size_t(3 * k + i)] = n[i];
                group_n[size_t(3 * g + i)] += angle * n[i];
            }
        }
    }

    std::vector<float> v;
    v.reserve(size_t(18 * nt));
    for (int k = 0; k < 3 * nt; k++) {
        const double* p = &m.coords[3 * size_t(m.tris[size_t(k)])];
        const double* g = &group_n[size_t(3 * find(k))];
        const double l = std::sqrt(g[0] * g[0] + g[1] * g[1] + g[2] * g[2]);
        // a group whose normals cancel falls back to the face normal
        const double* n = l > 0 ? g : &face_n[size_t(3 * k)];
        const double s = l > 0 ? 1.0 / l : 1.0;
        v.insert(v.end(), {float(p[0] - origin[0]), float(p[1] - origin[1]), float(p[2] - origin[2]), float(n[0] * s),
                           float(n[1] * s), float(n[2] * s)});
    }
    return v;
}

}  // namespace

void gpu_mesh::set_surface(const mesh_data& m, const double origin[3]) {
    // three unshared vertices per triangle so each face gets its own normal
    std::vector<float> v;
    v.reserve(m.tris.size() * 6);
    for (int t = 0; t < m.num_triangles(); t++) {
        double p[3][3];
        for (int c = 0; c < 3; c++)
            for (int k = 0; k < 3; k++) p[c][k] = m.coords[3 * m.tris[3 * t + c] + k] - origin[k];
        const double e1[3] = {p[1][0] - p[0][0], p[1][1] - p[0][1], p[1][2] - p[0][2]};
        const double e2[3] = {p[2][0] - p[0][0], p[2][1] - p[0][1], p[2][2] - p[0][2]};
        double n[3] = {e1[1] * e2[2] - e1[2] * e2[1], e1[2] * e2[0] - e1[0] * e2[2], e1[0] * e2[1] - e1[1] * e2[0]};
        const double l = std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
        if (l > 0)
            for (double& c : n) c /= l;
        for (int c = 0; c < 3; c++)
            v.insert(v.end(), {float(p[c][0]), float(p[c][1]), float(p[c][2]), float(n[0]), float(n[1]), float(n[2])});
    }
    int tri_components[] = {3, 3};
    upload(tri_, v.data(), v.size(), tri_components, 2);

    const std::vector<float> w = line_vertices(m, unique_edges(m), find_edge_normals(m), origin);
    int line_components[] = {3, 3, 3};
    upload(wire_, w.data(), w.size(), line_components, 3);
}

void gpu_mesh::set_features(const mesh_data& m, const edge_list& creases, const edge_list& boundaries,
                            const double origin[3]) {
    const edge_normals normals = find_edge_normals(m);
    int thick_components[] = {3, 3, 1, 3, 3};
    const std::vector<float> f = thick_line_vertices(m, creases, normals, origin);
    upload(feat_, f.data(), f.size(), thick_components, 5);
    const std::vector<float> b = thick_line_vertices(m, boundaries, normals, origin);
    upload(bnd_, b.data(), b.size(), thick_components, 5);
    edge_list features = creases;
    features.insert(features.end(), boundaries.begin(), boundaries.end());
    const std::vector<float> s = smooth_vertices(m, features, origin);
    int tri_components[] = {3, 3};
    upload(tri_smooth_, s.data(), s.size(), tri_components, 2);
}

void gpu_mesh::set_highlight(const mesh_data& m, const edge_list& edges, const double origin[3]) {
    int thick_components[] = {3, 3, 1, 3, 3};
    const std::vector<float> v = thick_line_vertices(m, edges, edge_normals{}, origin);
    upload(hl_, v.data(), v.size(), thick_components, 5);
}

void gpu_mesh::set_degeneracies(const mesh_data& m, const degeneracy_report& report, const double origin[3]) {
    int components[] = {3, 3, 3};
    for (int k = 0; k < kDegeneracyKinds; k++) {
        std::vector<float> lines, markers;
        for (int t : report.tris[k]) {
            const std::array<float, 3> fn = triangle_normal(m, t);
            const std::array<std::array<float, 3>, 2> n = {fn, fn};
            double centre[3] = {0, 0, 0};
            for (int c = 0; c < 3; c++) {
                push_point(lines, m, m.tris[3 * t + c], n, origin);
                push_point(lines, m, m.tris[3 * t + (c + 1) % 3], n, origin);
                for (int i = 0; i < 3; i++) centre[i] += m.coords[3 * m.tris[3 * t + c] + i] / 3.0;
            }
            for (int i = 0; i < 3; i++) markers.push_back(float(centre[i] - origin[i]));
            markers.insert(markers.end(), {fn[0], fn[1], fn[2], fn[0], fn[1], fn[2]});
        }
        upload(degen_lines_[k], lines.data(), lines.size(), components, 3);
        upload(degen_markers_[k], markers.data(), markers.size(), components, 3);
    }
}

void gpu_mesh::set_valence(const mesh_data& m, const valence_report& report, const double origin[3]) {
    int components[] = {3};
    const std::vector<int>* lists[2] = {&report.low, &report.high};
    for (int k = 0; k < 2; k++) {
        std::vector<float> points;
        points.reserve(lists[k]->size() * 3);
        for (int v : *lists[k]) push_point(points, m, v, origin);
        upload(valence_[k], points.data(), points.size(), components, 1);
    }
}

const float* boundary_color() {
    static const float color[3] = {0.95f, 0.95f, 0.95f};  // white
    return color;
}

const float* feature_color() {
    static const float color[3] = {1.0f, 0.62f, 0.10f};  // orange
    return color;
}

const float* valence_color(bool high) {
    static const float colors[2][3] = {
        {0.30f, 0.90f, 0.40f},  // below 6: green
        {0.65f, 0.45f, 1.00f},  // above 6: violet
    };
    return colors[high ? 1 : 0];
}

const float* degeneracy_color(degeneracy kind) {
    static const float colors[kDegeneracyKinds][3] = {
        {1.00f, 0.25f, 0.85f},  // coincident: magenta
        {1.00f, 0.22f, 0.22f},  // zero area: red
        {1.00f, 0.90f, 0.20f},  // cap: yellow
        {0.25f, 0.85f, 1.00f},  // needle: cyan
    };
    return colors[int(kind)];
}

// --------------------------------------------------------------------------
// renderer
// --------------------------------------------------------------------------

renderer::~renderer() {
    if (surface_prog_) glDeleteProgram(surface_prog_);
    if (line_prog_) glDeleteProgram(line_prog_);
    if (thick_prog_) glDeleteProgram(thick_prog_);
    if (bg_prog_) glDeleteProgram(bg_prog_);
    if (marker_prog_) glDeleteProgram(marker_prog_);
    if (bg_vao_) glDeleteVertexArrays(1, &bg_vao_);
}

bool renderer::init() {
    surface_prog_ = build_program(kSurfaceVs, kSurfaceFs);
    line_prog_ = build_program(kLineVs, kLineFs);
    thick_prog_ = build_program(kThickLineVs, kLineFs);
    bg_prog_ = build_program(kBackgroundVs, kBackgroundFs);
    marker_prog_ = build_program(kMarkerVs, kMarkerFs);
    if (!surface_prog_ || !line_prog_ || !thick_prog_ || !bg_prog_ || !marker_prog_) return false;
    tu_ = {glGetUniformLocation(thick_prog_, "u_proj"), glGetUniformLocation(thick_prog_, "u_view"),
           glGetUniformLocation(thick_prog_, "u_color"), glGetUniformLocation(thick_prog_, "u_viewport"),
           glGetUniformLocation(thick_prog_, "u_width"), glGetUniformLocation(thick_prog_, "u_back_only")};
    mu_ = {glGetUniformLocation(marker_prog_, "u_proj"), glGetUniformLocation(marker_prog_, "u_view"),
           glGetUniformLocation(marker_prog_, "u_color"), glGetUniformLocation(marker_prog_, "u_size"),
           glGetUniformLocation(marker_prog_, "u_back_only")};
    su_ = {glGetUniformLocation(surface_prog_, "u_proj"), glGetUniformLocation(surface_prog_, "u_view"),
           glGetUniformLocation(surface_prog_, "u_color"), -1};
    lu_ = {glGetUniformLocation(line_prog_, "u_proj"), glGetUniformLocation(line_prog_, "u_view"),
           glGetUniformLocation(line_prog_, "u_color"), glGetUniformLocation(line_prog_, "u_back_only")};
    glGenVertexArrays(1, &bg_vao_);  // empty: the background reads only gl_VertexID
    return true;
}

void renderer::draw_background(int x, int y, int w, int h) {
    glViewport(x, y, w, h);
    glDisable(GL_DEPTH_TEST);
    glUseProgram(bg_prog_);
    glBindVertexArray(bg_vao_);
    glDrawArrays(GL_TRIANGLES, 0, 3);
}

void renderer::draw(const gpu_mesh& mesh, const camera& cam, int x, int y, int w, int h, const draw_style& style) {
    if (w <= 0 || h <= 0) return;
    glEnable(GL_SCISSOR_TEST);
    glScissor(x, y, w, h);
    glDisable(GL_BLEND);
    glDisable(GL_CULL_FACE);
    draw_background(x, y, w, h);

    glDepthMask(GL_TRUE);
    glClear(GL_DEPTH_BUFFER_BIT);  // scissored: only this rectangle

    if (!mesh.empty()) {
        const mat4 proj = cam.projection(float(w) / float(h));
        const mat4 view = cam.view();

        // surface, pushed back slightly so its edges draw on top of it
        glEnable(GL_DEPTH_TEST);
        glDepthFunc(GL_LEQUAL);
        glEnable(GL_POLYGON_OFFSET_FILL);
        glPolygonOffset(1.f, 1.f);
        if (style.back_faces_only) {
            glEnable(GL_CULL_FACE);
            glCullFace(GL_FRONT);
        }
        glUseProgram(surface_prog_);
        glUniformMatrix4fv(su_.proj, 1, GL_FALSE, proj.m);
        glUniformMatrix4fv(su_.view, 1, GL_FALSE, view.m);
        glUniform4f(su_.color, style.color[0], style.color[1], style.color[2], 1.f);
        const gpu_mesh::buffer& surface = style.smooth && mesh.tri_smooth_.count ? mesh.tri_smooth_ : mesh.tri_;
        glBindVertexArray(surface.vao);
        glDrawArrays(GL_TRIANGLES, 0, surface.count);
        glDisable(GL_POLYGON_OFFSET_FILL);
        glDisable(GL_CULL_FACE);

        const int back_only = style.back_faces_only ? 1 : 0;
        glUseProgram(line_prog_);
        glUniformMatrix4fv(lu_.proj, 1, GL_FALSE, proj.m);
        glUniformMatrix4fv(lu_.view, 1, GL_FALSE, view.m);
        glUniform1i(lu_.back_only, back_only);
        glEnable(GL_BLEND);
        glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);
        glDepthMask(GL_FALSE);
        if (style.wireframe && mesh.wire_.count) {
            glUniform4f(lu_.color, 0.06f, 0.07f, 0.09f, 0.55f);
            glBindVertexArray(mesh.wire_.vao);
            glDrawArrays(GL_LINES, 0, mesh.wire_.count);
        }
        // creases and boundary edges: a dark outline, then the line
        // itself, so it reads against the surface and the wireframe
        const struct {
            bool on;
            const gpu_mesh::buffer& buf;
            const float* rgb;
        } thick[2] = {{style.features, mesh.feat_, feature_color()}, {style.boundaries, mesh.bnd_, boundary_color()}};
        for (const auto& line : thick) {
            if (!line.on || !line.buf.count) continue;
            glUseProgram(thick_prog_);
            glUniformMatrix4fv(tu_.proj, 1, GL_FALSE, proj.m);
            glUniformMatrix4fv(tu_.view, 1, GL_FALSE, view.m);
            glUniform2f(tu_.viewport, float(w), float(h));
            glUniform1i(tu_.back_only, back_only);
            glBindVertexArray(line.buf.vao);
            glUniform4f(tu_.color, 0.06f, 0.04f, 0.02f, 0.85f);
            glUniform1f(tu_.width, style.feature_width + 2.f * style.feature_outline);
            glDrawArrays(GL_TRIANGLES, 0, line.buf.count);
            glUniform4f(tu_.color, line.rgb[0], line.rgb[1], line.rgb[2], 1.f);
            glUniform1f(tu_.width, style.feature_width);
            glDrawArrays(GL_TRIANGLES, 0, line.buf.count);
        }
        // the edit a click would make, over everything
        if (style.highlight && mesh.hl_.count) {
            glDisable(GL_DEPTH_TEST);
            glUseProgram(thick_prog_);
            glUniformMatrix4fv(tu_.proj, 1, GL_FALSE, proj.m);
            glUniformMatrix4fv(tu_.view, 1, GL_FALSE, view.m);
            glUniform2f(tu_.viewport, float(w), float(h));
            glUniform1i(tu_.back_only, 0);
            glBindVertexArray(mesh.hl_.vao);
            glUniform4f(tu_.color, style.highlight_color[0], style.highlight_color[1], style.highlight_color[2], 1.f);
            glUniform1f(tu_.width, style.feature_width);
            glDrawArrays(GL_TRIANGLES, 0, mesh.hl_.count);
            glEnable(GL_DEPTH_TEST);
        }
        glUseProgram(line_prog_);

        // degenerate triangles: outlines, then markers at their centres.
        // Markers behind the surface are drawn dimmed so hidden problems
        // can still be found.
        for (int k = 0; k < kDegeneracyKinds; k++) {
            if (!style.degeneracies[k] || !mesh.degen_lines_[k].count) continue;
            const float* c = degeneracy_color(degeneracy(k));
            glUniform4f(lu_.color, c[0], c[1], c[2], 1.f);
            glBindVertexArray(mesh.degen_lines_[k].vao);
            glDrawArrays(GL_LINES, 0, mesh.degen_lines_[k].count);
        }
        glEnable(GL_PROGRAM_POINT_SIZE);
        glUseProgram(marker_prog_);
        glUniformMatrix4fv(mu_.proj, 1, GL_FALSE, proj.m);
        glUniformMatrix4fv(mu_.view, 1, GL_FALSE, view.m);
        glUniform1f(mu_.size, style.marker_size);
        glUniform1i(mu_.back_only, back_only);
        for (int pass = 0; pass < 2; pass++) {
            glDepthFunc(pass == 0 ? GL_GREATER : GL_LEQUAL);
            for (int k = 0; k < kDegeneracyKinds; k++) {
                if (!style.degeneracies[k] || !mesh.degen_markers_[k].count) continue;
                const float* c = degeneracy_color(degeneracy(k));
                glUniform4f(mu_.color, c[0], c[1], c[2], pass == 0 ? 0.35f : 1.f);
                glBindVertexArray(mesh.degen_markers_[k].vao);
                glDrawArrays(GL_POINTS, 0, mesh.degen_markers_[k].count);
            }
        }
        glDepthFunc(GL_LEQUAL);

        // irregular vertices: visible ones only, since a mesh can have
        // thousands and dimmed hidden ones would bury the view
        glUniform1f(mu_.size, style.valence_marker_size);
        const bool show_valence[2] = {style.valence_low, style.valence_high};
        for (int k = 0; k < 2; k++) {
            if (!show_valence[k] || !mesh.valence_[k].count) continue;
            const float* c = valence_color(k == 1);
            glUniform4f(mu_.color, c[0], c[1], c[2], 1.f);
            glBindVertexArray(mesh.valence_[k].vao);
            glDrawArrays(GL_POINTS, 0, mesh.valence_[k].count);
        }
        glDisable(GL_PROGRAM_POINT_SIZE);
        glDepthMask(GL_TRUE);
    }

    glBindVertexArray(0);
    glDisable(GL_DEPTH_TEST);
    glDisable(GL_BLEND);
    glDisable(GL_SCISSOR_TEST);
}

}  // namespace viewer
