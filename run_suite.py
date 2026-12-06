#!/usr/bin/env python3
"""Remesh the sample meshes in meshes/ into output/.

Usage:
    python3 run_suite.py              # run every case
    python3 run_suite.py bunny gear2  # run only the named cases
    python3 run_suite.py --list       # list the available cases
"""

import argparse
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
REMESHER = ROOT / "bin" / "remesher"
MESH_DIR = ROOT / "meshes"
OUTPUT_DIR = ROOT / "output"

# name: (edge length as a fraction of the bounding box, feature angle in degrees, iterations)
CASES = {
    "9x1_ratio_plate":         (0.03,  30.0, 10),
    "anchor":                  (0.02,  30.0, 10),
    "anti_backlash_nut":       (0.02,  30.0, 20),
    "arm":                     (0.01, 180.0, 10),
    "armadillo":               (0.01, 180.0, 10),
    "axis_end":                (0.02,  30.0, 20),
    "ball_screw_base":         (0.02,  30.0, 10),
    "bearing_plate_608":       (0.05,  30.0, 10),
    "beetle":                  (0.02,  30.0, 10),
    "bunny":                   (0.01, 180.0, 20),
    "camelhead":               (0.02, 180.0, 10),
    "cap_thing":               (0.02,  30.0, 20),
    "carriage":                (0.05,  30.0, 10),
    "chain_fixed":             (0.03,  30.0, 20),
    "cheburashka":             (0.01, 180.0, 10),
    "cheese":                  (0.02,  30.0, 10),
    "core_xy_axis_end":        (0.02,  45.0, 10),
    "couplingdown":            (0.02,  30.0, 10),
    "cruel":                   (0.02,  45.0, 10),
    "delta_arm2":              (0.015, 30.0, 20),
    "delta_arm_base":          (0.05,  30.0, 10),
    "delta_arm_end_effector":  (0.02,  30.0, 20),
    "delta_robot_linear_axis": (0.05,  30.0, 10),
    "dino":                    (0.01, 180.0, 10),
    "dragknob":                (0.02,  30.0, 10),
    "elephant":                (0.01, 180.0, 10),
    "extruder_gear_10t":       (0.02,  30.0, 10),
    "fan_grille":              (0.02,  30.0, 10),
    "fandisk":                 (0.02,  30.0, 10),
    "femur":                   (0.01, 180.0, 10),
    "fennec_fox":              (0.01, 180.0, 10),
    "fertility":               (0.015, 180.0, 10),
    "flywheel_cap":            (0.02,  30.0, 10),
    "gear2":                   (0.02,  30.0, 10),
    "gree":                    (0.01, 180.0, 10),
    "gripper_gear":            (0.02,  30.0, 10),
    "hand":                    (0.01, 180.0, 10),
    "harddrive":               (0.02,  45.0, 10),
    "homer":                   (0.01, 180.0, 10),
    "hub":                     (0.02,  45.0, 10),
    "joint":                   (0.02,  30.0, 10),
    "knight":                  (0.01, 180.0, 10),
    "lever_arm":               (0.01,  30.0, 20),
    "max_planck":              (0.015, 180.0, 10),
    "mk7_lever_drive":         (0.02,  30.0, 10),
    "mk7_tension_nut":         (0.02,  30.0, 10),
    "motor_cage":              (0.02,  30.0, 10),
    "octopus":                 (0.01, 180.0, 10),
    "part":                    (0.02,  30.0, 10),
    "pegasus":                 (0.01, 180.0, 10),
    "phone_mount":             (0.02,  30.0, 40),
    "pinion":                  (0.02,  30.0, 10),
    "quadruped_hip":           (0.02,  30.0, 10),
    "rabbit":                  (0.01, 180.0, 10),
    "robot_base":              (0.02,  30.0, 10),
    "rocker_arm":              (0.02,  30.0, 10),
    "rotor":                   (0.02,  30.0, 10),
    "screwdriver":             (0.02,  30.0, 10),
    "shaft_support_8mm":       (0.05,  30.0, 10),
    "speaker_face":            (0.02,  30.0, 10),
    "spool":                   (0.02,  30.0, 10),
    "spool_cone":              (0.02,  30.0, 10),
    "spot":                    (0.01, 180.0, 10),
    "steering_center":         (0.02,  30.0, 10),
    "teapot":                  (0.02,  45.0, 10),
    "turbine":                 (0.02,  30.0, 10),
    "two_headed_bunny":        (0.01, 180.0, 10),
    "u_joint_link":            (0.02,  80.0, 20),
    "venus":                   (0.01, 180.0, 10),
    "wankel_housing":          (0.02,  30.0, 10),
    "webcam_housing":          (0.02,  45.0, 10),
}


def remesh(name, size, feat, iters):
    cmd = [
        str(REMESHER),
        "-input", str(MESH_DIR / f"{name}.obj"),
        "-output", str(OUTPUT_DIR / f"{name}_remesh.obj"),
        "-size", str(size),
        "-feat", str(feat),
        "-iters", str(iters),
    ]
    print(" ".join(cmd), flush=True)
    return subprocess.run(cmd).returncode == 0


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("cases", nargs="*", help="cases to run (default: all)")
    parser.add_argument("--list", action="store_true", help="list the available cases and exit")
    args = parser.parse_args()

    if args.list:
        print("\n".join(CASES))
        return 0

    unknown = [c for c in args.cases if c not in CASES]
    if unknown:
        parser.error(f"unknown case(s): {', '.join(unknown)} (see --list)")
    if not REMESHER.exists():
        parser.error(f"{REMESHER} not found; build the project first")

    OUTPUT_DIR.mkdir(exist_ok=True)
    failed = [name for name in (args.cases or CASES) if not remesh(name, *CASES[name])]
    if failed:
        print(f"failed: {', '.join(failed)}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
