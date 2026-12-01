# gmsh install attempt on NCS (2026-12-01) — FAILED, network-blocked

Goal: conda-forge linux-aarch64 gmsh as B1 comparison mesher.

## Network probe results (all from NCS itself, real outputs)

| Target | Result |
|---|---|
| https://conda.anaconda.org/conda-forge/linux-aarch64/repodata.json | connect timeout (104.19.144.37:443 Connection timed out), http_code=000 |
| https://mirrors.tuna.tsinghua.edu.cn/anaconda/cloud/conda-forge/linux-aarch64/repodata.json | timeout (IPv4 forced: 000, 4.0s), host resolves to 101.6.15.130 but TCP blocked |
| https://mirrors.ustc.edu.cn/anaconda/... | same, timeout |
| https://www.baidu.com | http_code=000 (general internet blocked) |
| https://micro.mamba.pm (micromamba bootstrap) | http_code=000 |
| http://mirrors.tools.huawei.com/pypi/simple/ (internal mirror) | reachable (429 rate-limit on root, 200 on package pages) |

DNS resolves external names but TCP egress is firewalled; only *.tools.huawei.com (HTTP) works.
The internal mirror redirects /anaconda/ to a login wall (login.huawei.com, 302) — no conda channel exists internally.

## conda-forge reachability conclusion
Unreachable. Neither official conda.anaconda.org nor TUNA/USTC mirrors nor any internal
anaconda mirror is network-reachable from NCS. micromamba bootstrap itself is unreachable.

## package availability conclusion
- Internal pypi mirror has gmsh up to 4.15.2 but ONLY win_amd64 / macosx (x86_64+arm64) /
  manylinux_2_24_x86_64 wheels — NO linux aarch64 wheel, confirmed by full wheel listing.
-  -> 'No matching distribution found' (no compatible platform tag).
- dnf/yum (hce repo) has no gmsh RPM.
-  / conda tooling: not present.

## Where it got stuck
Step 2 of the plan (micromamba bootstrap): every download source for micromamba/miniforge
and every conda channel is network-unreachable, and no internal conda mirror exists.
No install was performed; nothing was modified outside this file.

## Viable future routes (in order of practicality)
1. Windows host has internet? -> download micromamba aarch64 tarball + conda-forge gmsh
   .conda packages there, then tar-over-ssh / rsync to NCS, create env from local channel:
   
2. Self-build gmsh from source (needs source tarball smuggled in same way; gmsh SDK C++ build
   on aarch64 works with system gcc 10.3.1) — gives gmsh binary, no python wheel needed for
   CLI benchmark.
