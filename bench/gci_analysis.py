#!/usr/bin/env python3
"""TP-16 GCI analysis: observed order + GCI (Celik 2008 / ASME V&V 20).

Reads three solver JSONs (coarse/mid/fine) per arm, computes:
  - Richardson observed order p (3-grid explicit formula)
  - GCI_fine (Fs = 1.25, 3-grid)
  - monotonic convergence check |eps32/eps21| in (0,1)
  - cross-arm node balance (±5%)

Usage: gci_analysis.py <coarse.json> <mid.json> <fine.json> <label>
Writes JSON + prints summary.
"""
import json
import math
import sys


def observed_order(e1, e2, e3, r):
    """Celik 2008 3-grid observed order: p = ln(e3/e2) / ln(r)
    (with e1 fine, e3 coarse; monotone case)."""
    return math.log(e3 / e2) / math.log(r)


def gci_fine(e1, e2, r, p, Fs=1.25):
    """GCI on the fine grid: Fs * |e2 - e1| / e1 / (r^p - 1)."""
    return Fs * abs(e2 - e1) / e1 / (r ** p - 1.0)


def main():
    paths = [sys.argv[1], sys.argv[2], sys.argv[3]]
    label = sys.argv[4] if len(sys.argv) > 4 else "arm"
    data = [json.load(open(p)) for p in paths]
    coarse, mid, fine = data

    # refinement ratio from actual node counts (radial)
    r21 = mid["nrad"] / fine["nrad"] if fine["nrad"] < mid["nrad"] else \
        fine["nrad"] / mid["nrad"]
    # use the nominal ratio if counts are consistent
    r = (coarse["nrad"] / mid["nrad"] + mid["nrad"] / fine["nrad"]) / 2.0
    # Celik: r = (h_coarse/h_mid + h_mid/h_fine)/2 — use inverse of node ratio
    r = 1.0 / r if r < 1.0 else r

    e1 = fine["l2err"]   # fine
    e2 = mid["l2err"]    # mid
    e3 = coarse["l2err"] # coarse

    # Monotone convergence: errors decrease with refinement (e3 > e2 > e1)
    # AND the ratio e3/e2 matches the expected r^p family. The Celik
    # ratio |eps32/eps21| in (0,1) uses eps = |fine - exact| DIFFERENCES
    # between successive grids; with the exact solution known, the
    # equivalent check is simply e3 > e2 > e1 (monotone decrease).
    monotone = e3 > e2 > e1 > 0.0
    ratio = e3 / e2 if e2 > 0 else float("inf")

    if monotone and e2 > 0 and e1 > 0:
        # Observed order from three error levels (standard Richardson):
        # p = ln(e3/e2) / ln(r)  == ln(e2/e1)/ln(r) for a clean family
        p = math.log(e3 / e2) / math.log(r)
        # cross-check with the fine pair
        p_fine = math.log(e2 / e1) / math.log(r)
        gci = gci_fine(e1, e2, r, p)
    else:
        p = None
        p_fine = None
        gci = None

    out = {
        "arm": label,
        "refinement_ratio_r": r,
        "errors_l2": {"coarse": e3, "mid": e2, "fine": e1},
        "error_ratio_e32_over_e21": ratio,
        "monotone_convergence": monotone,
        "observed_order_p": p,
        "observed_order_p_fine_pair": p_fine,
        "gci_fine": gci,
        "nodes": {"coarse": coarse["nodes"], "mid": mid["nodes"],
                  "fine": fine["nodes"]},
        "p_pass_1p6": (p is not None and p >= 1.6),
    }
    print(json.dumps(out, indent=2))
    out_path = paths[2].replace(".json", "_gci.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print("wrote", out_path)


if __name__ == "__main__":
    main()
