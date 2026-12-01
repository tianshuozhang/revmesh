# B1 替代对照臂：NCS 开源网格生成器探测记录

日期：2026-12-01
环境：NCS kc2-head（Huawei Cloud EulerOS 2.0, aarch64, 160 核），
Python 3.9.9，pip 21.3.1，
内网镜像 `http://mirrors.tools.huawei.com/pypi/simple/`（pip config 已配），
外网不可达。已有：numpy 1.26.4、scipy 1.10.1、meshio 5.3.5。

## 候选可用性矩阵（真实探测输出）

| 候选 | 镜像有包 | 安装 | import | 生成网格 | 结论 |
|---|---|---|---|---|---|
| gmsh | 无（无 aarch64 wheel） | — | — | — | 不可用（此前已确认，见 notes_gmsh_install.md） |
| meshzoo | 无 | — | — | — | 不可用 |
| pygalmesh 0.10.7 | 有（sdist，源码编译） | **失败**：`src/domain.hpp:4:10: fatal error: Eigen/Dense: No such file or directory`，g++ 退出码 1 | — | — | 不可用（缺 Eigen 头文件，系统无 eigen-devel） |
| meshpy 2022.1.3 | 有 | 成功（连带装 pytools 2024.1.14、gmsh-interop 2024.1） | OK | **部分**：`meshpy.triangle`（2D CDT）完全可用；`meshpy.tet`（TetGen）**段错误**（exit 139，单位立方体也崩，与 scipy 导入顺序无关） | **选定（2D 路径）** |
| scipy.spatial.Delaunay（已有 scipy 1.10.1） | 已装 | — | OK | OK（3D Delaunay 凸域四面体化） | **选定（保底臂）** |

meshpy.tet 段错误最小复现（供后续追查）：

```python
import meshpy.tet
mi = meshpy.tet.MeshInfo()
mi.set_points([(0,0,0),(1,0,0),(1,1,0),(0,1,0),(0,0,1),(1,0,1),(1,1,1),(0,1,1)])
mi.set_facets([(0,2,3,1),(4,5,7,6),(0,1,5,4),(2,6,7,3),(0,4,6,2),(1,3,7,5)])
tet = meshpy.tet.build(mi)   # -> Segmentation fault (exit 139)
```

推测与 aarch64 上 TetGen C 扩展的编译/ABI 有关（pip 21.3.1 用 setup.py install
本地编译）。meshpy.triangle 同源编译方式却正常，问题面收窄到 tet 模块本身。

## 选定结果

1. **主臂 meshpy（Triangle 2D 路径）**：圆盘约束 Delaunay 三角化
   （refinement 控制尺寸）→ 轴向堆叠 NZ 层 → 每三棱柱切 3 个四面体。
   边界贴合（侧壁/端面都由 CDT 边界直接拉伸，无凸包越界问题）。
2. **保底臂 scipy.spatial.Delaunay**：结构化点云 3D Delaunay。
   注意：凸包四面体化对圆柱这种非凸域会在侧壁锯齿近似
   （本 demo 用圆盘内点云，凸包≈圆柱，可接受但记录口径差异）。

## 装包清单（pip install --user，均为内网镜像）

- meshpy 2022.1.3（+ 依赖 pytools 2024.1.14、gmsh-interop 2024.1）
- 其余未新增：numpy 1.26.4 / scipy 1.10.1 / meshio 5.3.5 系统已有

## 口径差异（B1 对照协议声明，P3 对照点）

两臂均为**四面体**网格：hexa 占比 = 0%（RevMesh 为 100%）。这正是
P3 声明的对照点——替代臂证明"同几何可生成、可写 .msh、meshio 可读"，
结构化优势（hexa 占比、正交性、层间距指标）由 RevMesh 独占。
quality_eval.py 按 hex 单元评分，对 tet 臂 hex 单元数为 0，指标不适用
（不是 bug，是对照口径本身）。

## Demo 脚本与对账输出

脚本：`bench/alt_mesmer_demo.py`（注意：文件名沿用了既有拼写，与任务
描述的 alt_mesher_demo.py 差一个字母——内容即任务要求的 demo）。
运行：`python3 alt_mesher_demo.py results/alt_demo`

真实输出（NCS，exit 0）：

```
domain: solid cylinder R=0.5 H=1 (RevMesh F1-like track)
[arm A] meshpy (Triangle 2D CDT + prism split)
  2D CDT: 320 nodes, 593 tris
  3D: 1920 nodes, 8895 tets
  wrote meshpy_cyl.msh -> read back: 1920 nodes, {'tetra': 8895} cells
[arm B] scipy.spatial.Delaunay (convex Delaunay, fallback)
  generated: 390 nodes, 1984 tets
  wrote scipy_cyl.msh -> read back: 390 nodes, {'tetra': 1984} cells
done. tet arms: hexa-share = 0% (declared P3 contrast point)
```

meshio 读回对账：两臂节点数/单元数与生成侧完全一致（1920/8895、
390/1984），.msh 写读闭环成立。产物：
`bench/results/alt_demo/meshpy_cyl.msh`、`bench/results/alt_demo/scipy_cyl.msh`。
