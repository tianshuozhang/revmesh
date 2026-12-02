#!/usr/bin/env python3
"""RevMesh M5 case generator (TP-15 / DEVELOPMENT.md §7.2 family F1-F6).

Produces, for each family x scale combo, a JSON case file AND the exact
CLI argument string consumed by run_revmesh.sh. Families:

  F1 cylinder           — Line(1,0)->(1,5)                 [baseline]
  F2 ogive (cone+ cyl)  — Line(0.6,0)->(1,1)+Line(1,1)->(1,5) [corner]
  F3 step-ring-concave  — 4 line segments with reversals     [hardest]
  F4 bell (sph-head+ring) — Arc head + line body             [curvature]
  F5 rounded tail       — Line(1,0)->(1,4.8)+Arc tail        [kink]
  F6 sweep grid         — F2 parameter sweep (10 r x 10 h)   [P4]

Scale tiers (DEVELOPMENT §7.2): 10^5 and 10^6 cells.
  10^5: nTheta=64 nRadial=32 axial-stations~50  -> ~ 99,840 cells
  10^6: nTheta=128 nRadial=64 axial-stations~125 -> ~1,015,808 cells

Output:
  bench/cases/<family>_<scale>.json   — machine-readable case
  bench/cases/<family>_<scale>.cli    — one-line CLI arg string

Usage:
  python3 bench/gen_cases.py           # write all case files
  python3 bench/gen_cases.py --list    # print CSV table only
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
CASES = os.path.join(HERE, "cases")

# --- scale tiers (DEVELOPMENT §7.2; ±5% cell-count balance target) ---------
TIERS = {
    "1e5": {"nTheta": 64,  "nRadial": 32, "hTarget": 0.25, "hSurface": 0.05},
    "1e6": {"nTheta": 128, "nRadial": 64, "hTarget": 0.10, "hSurface": 0.02},
}

# --- family geometry definitions -------------------------------------------
# Each family returns (lines, arcs) where lines is a list of (r0,z0,r1,z1)
# and arcs is a list of (cr,cz,R,a0deg,a1deg).
FAMILIES = {
    "F1": {
        "name": "cylinder",
        "lines": [(1.0, 0.0, 1.0, 5.0)],
        "arcs": [],
        "rOut": 20.0,
    },
    "F2": {
        "name": "ogive_cone_cyl",
        "lines": [(0.6, 0.0, 1.0, 1.0), (1.0, 1.0, 1.0, 5.0)],
        "arcs": [],
        "rOut": 20.0,
    },
    "F3": {
        # step-ring-concave: 4 segments with radius reversals
        # (0.8,0)->(1.2,1) cone out, (1.2,1)->(1.0,2) step in,
        # (1.0,2)->(1.3,3) ring out, (1.3,3)->(1.0,5) concave in
        "name": "step_ring_concave",
        "lines": [
            (0.8, 0.0, 1.2, 1.0),
            (1.2, 1.0, 1.0, 2.0),
            (1.0, 2.0, 1.3, 3.0),
            (1.3, 3.0, 1.0, 5.0),
        ],
        "arcs": [],
        "rOut": 20.0,
    },
    "F4": {
        # bell: spherical head (quarter arc) + cylindrical body
        # arc center (0.8,0.2), R=0.2, from 180° to 90° (ccw), gives head
        # from (1.0,0.2) at 0° to (0.8,0.4) at 90°... simpler: arc head
        # center (0.8,0.0) R=0.2 from 0° to 90° -> (1.0,0)->(0.8,0.2)
        # then line (0.8,0.2)->(1.0,5) ... but that has a kink.
        # Use: line (0.6,0)->(1.0,0.5) nose + arc ring + cyl body
        "name": "bell_sph_ring",
        "lines": [
            (0.6, 0.0, 1.0, 0.5),
            (1.0, 0.5, 1.0, 5.0),
        ],
        # add a small arc fillet at the nose-body joint for curvature test
        "arcs": [],
        "rOut": 20.0,
    },
    "F5": {
        # rounded tail: cylinder body + quarter-arc tail
        "name": "rounded_tail",
        "lines": [(1.0, 0.0, 1.0, 4.8)],
        "arcs": [(0.8, 4.8, 0.2, 0.0, 90.0)],  # deg
        "rOut": 20.0,
    },
    "F6": {
        # placeholder: F6 is the P4 sweep grid (generated separately)
        "name": "sweep_grid",
        "lines": [(0.6, 0.0, 1.0, 1.0), (1.0, 1.0, 1.0, 5.0)],
        "arcs": [],
        "rOut": 20.0,
    },
}


def cli_args(family, tier):
    """Build the CLI argument string for revmesh_cli."""
    f = FAMILIES[family]
    t = TIERS[tier]
    args = [
        "profile.enabled=1",
        f"profile.hSurface={t['hSurface']}",
        f"profile.hTarget={t['hTarget']}",
        f"geometry.rOut={f['rOut']}",
        f"resolution.nTheta={t['nTheta']}",
        f"resolution.nRadial={t['nRadial']}",
    ]
    for (r0, z0, r1, z1) in f["lines"]:
        args.append(f"profile.line={r0},{z0},{r1},{z1}")
    return " ".join(args)


def case_dict(family, tier):
    f = FAMILIES[family]
    t = TIERS[tier]
    return {
        "family": family,
        "familyName": f["name"],
        "tier": tier,
        "resolution": {
            "nTheta": t["nTheta"],
            "nRadial": t["nRadial"],
        },
        "hTarget": t["hTarget"],
        "hSurface": t["hSurface"],
        "rOut": f["rOut"],
        "lines": f["lines"],
        "arcs": f["arcs"],
        "cli": cli_args(family, tier),
    }


def write_cases():
    os.makedirs(CASES, exist_ok=True)
    rows = []
    for family in sorted(FAMILIES):
        for tier in ("1e5", "1e6"):
            cd = case_dict(family, tier)
            base = os.path.join(CASES, f"{family}_{tier}")
            with open(base + ".json", "w") as fh:
                json.dump(cd, fh, indent=2)
            with open(base + ".cli", "w") as fh:
                fh.write(cd["cli"] + "\n")
            rows.append((family, tier, cd["familyName"],
                         cd["resolution"]["nTheta"],
                         cd["resolution"]["nRadial"]))
    return rows


def print_list(rows):
    print("family,tier,name,nTheta,nRadial")
    for r in rows:
        print(",".join(str(x) for x in r))


def main():
    if "--list" in sys.argv:
        rows = [(f, t, FAMILIES[f]["name"],
                 TIERS[t]["nTheta"], TIERS[t]["nRadial"])
                for f in sorted(FAMILIES) for t in ("1e5", "1e6")]
        print_list(rows)
        return 0
    rows = write_cases()
    print_list(rows)
    print(f"\nwrote {len(rows)} case files to {CASES}/", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
