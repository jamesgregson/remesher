#include <algorithm>
#include <exception>
#include <fstream>  // needed by command_line_options.h, which does not include it
#include <iostream>
#include <string>
#include <vector>

#include <command_line_options.h>

#include "remesher/obj_io.h"
#include "remesher/remesher.h"

namespace {

// Length of the longest side of the axis-aligned bounding box of coords.
double bounding_box_size(const std::vector<double>& coords) {
    double lo[3] = {coords[0], coords[1], coords[2]};
    double hi[3] = {coords[0], coords[1], coords[2]};
    for (size_t i = 0; i + 2 < coords.size(); i += 3) {
        for (int k = 0; k < 3; k++) {
            lo[k] = std::min(lo[k], coords[i + k]);
            hi[k] = std::max(hi[k], coords[i + k]);
        }
    }
    return std::max(hi[0] - lo[0], std::max(hi[1] - lo[1], hi[2] - lo[2]));
}

}  // namespace

int main(int argc, const char** argv) {
    // the option parser writes strings into fixed-size buffers
    char input_arg[4096] = {0};
    char output_arg[4096] = {0};
    double relative_size = 0.02;
    trimesh::remesher_options opts;

    utilities::command_line_options clopts;
    clopts.add_required_parameter("-input",  ARGUMENT_STRING, input_arg,  1, "input file in .obj format");
    clopts.add_required_parameter("-output", ARGUMENT_STRING, output_arg, 1, "output file in .obj format");
    clopts.add_optional_parameter("-size",   ARGUMENT_DOUBLE, &relative_size,      1, "edge length as fraction of bounding box longest side");
    clopts.add_optional_parameter("-feat",   ARGUMENT_DOUBLE, &opts.feature_angle, 1, "feature threshold, degrees");
    clopts.add_optional_parameter("-iters",  ARGUMENT_INT,    &opts.iterations,    1, "number of remeshing iterations to perform");
    clopts.add_optional_parameter("-curv",   ARGUMENT_DOUBLE, &opts.curvature_angle, 1, "shorten edges where the surface curves so its normal turns at most this many degrees per edge (0: uniform)");
    clopts.add_optional_parameter("-maxrefine", ARGUMENT_DOUBLE, &opts.max_refinement, 1, "curvature refinement never makes edges shorter than the target edge length divided by this");
    clopts.add_optional_parameter("-stripwidth", ARGUMENT_DOUBLE, &opts.feature_strip_width, 1, "creases on input triangles thinner than this fraction of the target edge length are judged across them (0: off)");
    clopts.add_optional_parameter("-minfeature", ARGUMENT_DOUBLE, &opts.min_feature_length, 1, "drop dangling crease lines shorter than this fraction of the target edge length; loops are never dropped (0: off)");
    clopts.add_optional_parameter("-minloop", ARGUMENT_INT,   &opts.min_loop_vertices, 1, "never coarsen a closed feature or boundary loop below this many vertices (0: no limit)");
    bool no_align = false;
    clopts.add_optional_parameter("-noalign",    ARGUMENT_FLAG, &no_align, 0, "don't flip diagonals to follow the input's curvature");
    clopts.add_optional_parameter("-alignangle", ARGUMENT_DOUBLE, &opts.align_min_angle, 1, "flips that align diagonals with the curvature may not create angles below this (degrees)");
    bool no_merge = false;
    clopts.add_optional_parameter("-nomerge",    ARGUMENT_FLAG, &no_merge, 0, "don't merge input vertices with exactly the same coordinates before remeshing");
    bool no_input_flip = false, no_angle_flip = false, no_valence_collapse = false, no_balance = false, no_valence4 = false, untracked = false, no_valence3 = false, no_feature_fans = false, no_end_protection = false;
    clopts.add_optional_parameter("-noflip",     ARGUMENT_FLAG, &no_input_flip, 0, "don't flip edges between coplanar input triangles before remeshing");
    bool multithreading = false;
    clopts.add_optional_parameter("-mt",         ARGUMENT_FLAG, &multithreading, 0, "run the parallel parts on 5 threads");
    bool no_features = false;
    clopts.add_optional_parameter("-nofeatures", ARGUMENT_FLAG, &no_features, 0, "don't select creases from dihedral angles: only boundaries are features");
    bool no_caps = false;
    bool keep_boundaries = false;
    bool presplit = false;
    clopts.add_optional_parameter("-presplit",   ARGUMENT_FLAG, &presplit, 0, "split long input edges before the first iteration");
    clopts.add_optional_parameter("-keepboundaries", ARGUMENT_FLAG, &keep_boundaries, 0, "don't split or collapse boundary edges");
    clopts.add_optional_parameter("-nocaps",     ARGUMENT_FLAG, &no_caps, 0, "don't remove input caps (smallest angle < 1 deg, largest > 150) on the crease network before remeshing");
    clopts.add_optional_parameter("-noangleflip", ARGUMENT_FLAG, &no_angle_flip, 0, "don't flip non-feature edges to improve angles after each iteration");
    clopts.add_optional_parameter("-novalence", ARGUMENT_FLAG, &no_valence_collapse, 0, "don't collapse edges between two valence-5 vertices");
    clopts.add_optional_parameter("-nobalance", ARGUMENT_FLAG, &no_balance, 0, "don't flip edges to move valence from vertices above 6 to vertices below 6");
    clopts.add_optional_parameter("-novalence4", ARGUMENT_FLAG, &no_valence4, 0, "don't remove valence-4 vertices");
    clopts.add_optional_parameter("-novalence3", ARGUMENT_FLAG, &no_valence3, 0, "don't remove valence-3 vertices");
    clopts.add_optional_parameter("-noendprotect", ARGUMENT_FLAG, &no_end_protection, 0, "don't guard splits near the ends of feature lines against folding the surface");
    clopts.add_optional_parameter("-nofeaturefans", ARGUMENT_FLAG, &no_feature_fans, 0, "don't collapse or remove vertices next to features to improve thin triangles there");
    clopts.add_optional_parameter("-untracked", ARGUMENT_FLAG, &untracked, 0, "project onto the nearest input point anywhere instead of walking the input surface from each vertex's own triangle");
    if (!clopts.parse(argc, argv))
        return 1;
    opts.merge_vertices = !no_merge;
    opts.align_diagonals = !no_align;
    opts.flip_planar_input = !no_input_flip;
    opts.remove_feature_caps = !no_caps;
    opts.detect_features = !no_features;
    opts.multithreading = multithreading;
    opts.remesh_boundaries = !keep_boundaries;
    opts.presplit = presplit;
    opts.flip_for_angles = !no_angle_flip;
    opts.collapse_valence5_pairs = !no_valence_collapse;
    opts.balance_valence = !no_balance;
    opts.remove_valence4 = !no_valence4;
    opts.remove_valence3 = !no_valence3;
    opts.improve_feature_fans = !no_feature_fans;
    opts.protect_feature_ends = !no_end_protection;
    opts.tracked_projection = !untracked;

    const std::string input_file = input_arg;
    const std::string output_file = output_arg;

    try {
        std::vector<double> coords, out_coords;
        std::vector<int> tris, out_tris;
        trimesh::load_obj(input_file, coords, tris);

        opts.target_edge_length = relative_size * bounding_box_size(coords);
        opts.progress = [](int i, int n) {
            std::cout << "iteration [" << i << "/" << n << "]" << std::endl;
        };
        trimesh::remesh(opts, coords, tris, out_coords, out_tris);

        trimesh::save_obj(output_file, out_coords, out_tris);
    } catch (const std::exception& e) {
        std::cerr << "error: " << e.what() << std::endl;
        return 2;
    }
    return 0;
}
