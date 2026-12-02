#!/usr/bin/env python3
"""RevMesh M5 P4 parameter sweep generator (TP-15 / DEVELOPMENT.md §7.2 F6).

Sweep 10 F2-variant ogive shapes (cone angle x length) at the 10^5 tier to
prove linearity of the RevMesh throughput (R^2 > 0.99 target). Each shape
varies the nose-cone end radius r_nose and the cone length z_cone, keeping
the cylindrical body at r=1 out to z=5.

Shapes (index 0-9): r_nose in {0.4, 0.5, 0.6, 0.7, 0.8}, z_cone in
{0.5, 1.0, 1.5, 2.0, 2.5} — 10 combos (5x2, not 5x5, to keep runtime
bounded; the linearity test needs >=8 points per §7.4 P4).

Output:
  bench/cases/sweep_<idx>.json + .cli

Usage: python3 bench/gen_sweep.py
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
CASES = os.path.join(HERE, "cases")

TIER = {"nTheta": 64, "nRadial": 32, "hTarget": 0.25, "hSurface": 0.05}

# 10 shape variants: (r_nose, z_cone)
SHAPES = [
    (0.4, 0.5), (0.4, 1.5), (0.4, 2.5),
    (0.5, 1.0), (0.5, 2.0),
    (0.6, 0.5), (0.6, 1.0), (0.6, 1.5),
    (0.7, 1.0),
    (0.8, 2.0),
]


def cli_args(r_nose, z_cone):
    args = [
        "profile.enabled=1",
        f"profile.hSurface={TIER['hSurface']}",
        f"profile.hTarget={TIER['hTarget']}",
        "geometry.rOut=20.0",
        f"resolution.nTheta={TIER['nTheta']}",
        f"resolution.nRadial={TIER['nRadial']}",
        f"profile.line={r_nose},0.0,1.0,{z_cone}",
        f"profile.line=1.0,{z_cone},1.0,5.0",
    ]
    return " ".join(args)


def main():
    os.makedirs(CASES, exist_ok=True)
    for idx, (r_nose, z_cone) in enumerate(SHAPES):
        cd = {
            "sweepIndex": idx,
            "rNose": r_nose,
            "zCone": z_cone,
            "tier": "1e5",
            "resolution": TIER,
            "cli": cli_args(r_nose, z_cone),
        }
        base = os.path.join(CASES, f"sweep_{idx}")
        with open(base + ".json", "w") as fh:
            json.dump(cd, fh, indent=2)
        with open(base + ".cli", "w") as fh:
            fh.write(cd["cli"] + "\n")
    print(f"wrote {len(SHAPES)} sweep case files to {CASES}/")
    return 0


if __name__ == "__main__":
    sys.exit(main())
