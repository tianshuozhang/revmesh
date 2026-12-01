# Golden Test Baselines (TP-9 / M2 exit)

Fixed-input -> quantized-text hash baselines for the golden tests
(`tests/test_golden.cpp`, DEVELOPMENT.md §4.6.9).

## Hash protocol (frozen with the test)

- every scalar is quantized to 6 decimals: `llround(v * 1e6)` (round-half
  away from zero; int64 kills the -0.0 text ambiguity);
- the quantized integers are rendered as `%lld` text and fed to **FNV-1a
  64** in a fixed field order, each field delimited by `;`;
- block coordinates are fed per node in the frozen Block flat order
  (i outer, k fastest — API_CONTRACTS §3.2): x, y, z of node n, then `;`,
  for n = 0..nodeCount-1;
- **no raw byte dumps** (§4.6.9 cross-platform rule: host x86 compile
  checks vs NCS aarch64 golden runs).

Covered per family (F1 / F2 / F5):
1. `layout`  — block2d `rNodes` + `zStations`;
2. `block`   — swept Block x/y/z per node;
3. `quality` — QualityReport key metrics (cellCount, failedCellCount,
   jacobianMin, skewnessMax, orthogonalityMin, totalVolume,
   firstLayerThicknessMin/Median, volumeSmoothnessMax).

## Fixed input (small tier)

`nTheta=16, nRadial=8, nAxial=8` (nAxial recorded only — SweepStage
derives the axial node count from the block2d station table), plus the
fixed profile/far-field/spacing Config in `makeGoldenConfig` in
tests/test_golden.cpp.

## Baseline generation (NCS)

Baselines MUST be generated on NCS (aarch64, gcc 10.3.1) — host x86
hashes are not accepted (§4.6.9):

```bash
# on NCS, from ~/work/revmesh after sync + build:
./build-test/test_golden --print-hashes
# (or the debug/pedantic build dir of the day)
```

Paste the three `layout=`/`block=`/`quality=` hex values per family into
the `kExpectedLayout` / `kExpectedBlock` / `kExpectedQuality` tables in
tests/test_golden.cpp, re-sync, rebuild, and run ctest
(`revmesh_golden_test`).

Generation run of record (this file's baselines):

- command: `./build-test/test_golden --print-hashes`
- machine: NCS aarch64, gcc 10.3.1
- git commit at generation: <filled on the NCS baseline run>
- values: <filled on the NCS baseline run — see below>

Determinism: the test itself re-runs every case twice and requires
identical hashes before comparing against the baselines (DoD ①).
