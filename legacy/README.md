# Legacy coursework prototype

The original Python coursework scripts this project started from
(repo commit `aed968b`). Kept for provenance only — the entire project
was rewritten contract-first in C++20 (see `docs/`); nothing here is
used by the library.

- `main.py` — Tkinter GUI entry (six parameters: 3 radii, 3 heights)
- `compute.py` — assembles the body from primitives
- `round_table.py` / `cirque.py` / `Concave_cone.py` / `ball.py` /
  `hhhex.py` / `cube.py` — primitive mesh builders and topology
- `combine.py` — mesh merge with O(n²) node dedup
- `write.py` — Fluent ASCII `.msh` writer (the hex-format precedent
  that the C++ `msh_writer` verified and inherited)
