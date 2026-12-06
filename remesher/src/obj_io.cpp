#include "remesher/obj_io.h"

#include <algorithm>
#include <fstream>
#include <limits>
#include <sstream>
#include <stdexcept>

namespace trimesh {

namespace {

std::runtime_error parse_error(const std::string& filename, int line_number, const std::string& msg) {
    return std::runtime_error(filename + ":" + std::to_string(line_number) + ": " + msg);
}

}  // namespace

void load_obj(const std::string& filename, std::vector<double>& coords, std::vector<int>& tris) {
    std::ifstream in(filename);
    if (!in.is_open())
        throw std::runtime_error("could not open input file " + filename);

    std::string line;
    int line_number = 0;
    while (std::getline(in, line)) {
        line_number++;
        std::istringstream iss(line);
        std::string token;
        if (!(iss >> token))
            continue;

        if (token == "v") {
            double x, y, z;
            if (!(iss >> x >> y >> z))
                throw parse_error(filename, line_number, "malformed vertex");
            coords.push_back(x);
            coords.push_back(y);
            coords.push_back(z);
        } else if (token == "f") {
            std::vector<std::string> corners;
            for (std::string c; iss >> c;)
                corners.push_back(c);
            if (corners.size() != 3)
                throw parse_error(filename, line_number,
                                  "face has " + std::to_string(corners.size()) +
                                      " vertices, only triangle meshes are supported");

            const int nverts = static_cast<int>(coords.size() / 3);
            for (std::string& c : corners) {
                // keep only the vertex index from v/vt/vn
                std::replace(c.begin(), c.end(), '/', ' ');
                std::istringstream cs(c);
                int id = 0;
                if (!(cs >> id) || id == 0)
                    throw parse_error(filename, line_number, "malformed face");
                // OBJ indices are 1-based; negative indices are relative
                // to the most recently defined vertex
                id = id > 0 ? id - 1 : nverts + id;
                if (id < 0 || id >= nverts)
                    throw parse_error(filename, line_number, "face references a vertex that does not exist");
                tris.push_back(id);
            }
        }
    }

    if (coords.empty() || tris.empty())
        throw std::runtime_error(filename + " contains no triangles");
}

void save_obj(const std::string& filename, const std::vector<double>& coords, const std::vector<int>& tris) {
    std::ofstream out(filename);
    if (!out.is_open())
        throw std::runtime_error("could not open output file " + filename);
    // enough digits for coordinates to round-trip exactly
    out.precision(std::numeric_limits<double>::max_digits10);
    for (size_t i = 0; i + 2 < coords.size(); i += 3)
        out << "v " << coords[i + 0] << " " << coords[i + 1] << " " << coords[i + 2] << "\n";
    for (size_t i = 0; i + 2 < tris.size(); i += 3)
        out << "f " << tris[i + 0] + 1 << " " << tris[i + 1] + 1 << " " << tris[i + 2] + 1 << "\n";
    out.close();
    if (out.fail())
        throw std::runtime_error("error while writing output file " + filename);
}

}  // namespace trimesh
