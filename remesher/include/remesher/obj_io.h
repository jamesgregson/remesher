#ifndef TRIMESH_OBJ_IO_H
#define TRIMESH_OBJ_IO_H

#include <string>
#include <vector>

namespace trimesh {

// Reads the vertices and triangles of a Wavefront OBJ file as flat xyz
// coordinates and 0-based triangle indices. Texture/normal indices are
// ignored. Throws std::runtime_error if the file cannot be read, is not
// a triangle mesh, or references vertices that do not exist.
void load_obj(const std::string& filename, std::vector<double>& coords, std::vector<int>& tris);

// Writes flat xyz coordinates and 0-based triangle indices as an OBJ file.
// Throws std::runtime_error if the file cannot be written.
void save_obj(const std::string& filename, const std::vector<double>& coords, const std::vector<int>& tris);

}  // namespace trimesh

#endif
