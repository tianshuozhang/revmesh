# RevMesh 实现计划（IMPLEMENTATION_PLAN）

> 版本：v1.0
> 日期：2026-11-30
> 依据：DEVELOPMENT.md v0.5（§4 架构、§8 里程碑）与 SPEC_ALGORITHMS.md v1.0
> 用途：**文件级任务包分解**——每个任务包（Task Package, TP）是派给
> 一个子 agent 的最小完整交付单元。TP 完成即对应一次可验收交付。
> 调度协议见 AGENT_WORKFLOW.md。

---

## TP 总目录与依赖图

```
TP-0 (环境) ──▶ TP-1 (L0:math+profile) ──▶ TP-2 (L0:block+topology) ──▶ TP-4 (最小管线+CLI壳)
                                   └──────▶ TP-3 (L0:quality)
TP-4 ──▶ TP-5 (io: .msh)  ──▶ TP-6 (集成: F1 圆柱 10⁶ + 读入验证 + B1 对照) = M1 退出
TP-6 ──▶ TP-7 (block2d: 拐点检测+径向分布) ──▶ TP-8 (sweep 泛化 + 周期闭合) = M2 核心
TP-8 ──▶ TP-9 (金测体系+界面共形检查) = M2 退出
TP-9 ──▶ TP-10 (光滑: 多色GS 串行) ──▶ TP-11 (OpenMP + 多级初值) = M3 内核
TP-11 ──▶ TP-12 (Python 绑定) ──▶ TP-13 (性能调优 NUMA/向量化) = M3 退出
TP-13 ──▶ TP-14 (双曲推进 2D) = M4 ──▶ TP-15 (benchmark 全矩阵+中立评估器) = M5
TP-15 ──▶ TP-16 (GCI 求解级) = M6
```

---

## M1：骨架与最小管线

### TP-0 环境与工程脚手架

| 项 | 内容 |
|---|---|
| 文件 | `CMakeLists.txt`（4 层 target + tests + bench exe）、`CMakePresets.json`（4 档 §4.6.1）、`.clang-format`（LLVM 基准）、`.clang-tidy`（§4.6.8 子集）、`.gitignore`、`scripts/sync.sh`、`scripts/build.sh`（在 NCS 上跑）、`tests/` 目录骨架 |
| 依赖文档 | §4.6.1、§4.6.2、§4.6.8；AGENT_WORKFLOW.md |
| DoD（机械验收） | ① NCS 上 `build.sh` 编译空库全绿（4 target 存在）；② `clang-format --dry-run` 零 diff；③ 一个空测试可执行且通过；④ sync.sh 主机→NCS 往返成功 |
| 规模 | ~10 文件，<300 行 |

### TP-1 L0: math 与 profile 模块

| 项 | 内容 |
|---|---|
| 文件 | `core/math/nearly_equal.hpp`、`core/math/kahan.hpp`、`core/profile/segment.hpp`（Line/Arc 多态）、`core/profile/profile.hpp`、`core/profile/corner.hpp`、对应 `tests/test_math_*.cpp`、`tests/test_profile_*.cpp` |
| 规格 | SPEC S1（点求值/拐点判据 15°/弧长细分）+ S7（容差三级） |
| DoD | ① Line/Arc 求值误差 <1e-12 相对（对解析构造）；② 圆弧 profile 的解析体积（S1.3 GL16）对解析值 <1e-12；③ 拐点检测对构造的 30°/10° 拐角分别报/不报；④ clang-tidy 零告警 |
| 规模 | ~8 文件 |

### TP-2 L0: Block 与 Topology

| 项 | 内容 |
|---|---|
| 文件 | `core/block/block.hpp`（(I,J,K)+SoA 坐标）、`core/block/index.hpp`（int32_t 索引、周期取模索引访问）、`core/topology/topology.hpp`（块间界面表：共享面/索引对齐）、`core/topology/periodic.hpp` |
| 规格 | DEVELOPMENT §3.2（SoA、取模周期）；API_CONTRACTS 冻结对象 |
| DoD | ① 3D 块索引 round-trip 测试（写读回逐点相等，Kahan 域）；② 周期访问 k=-1 ≡ k=N_θ-1；③ 界面表构造+对齐校验单测（构造两块共享面后对齐表非空且索引一致）；④ 无堆分配在访问路径（用 -fstack-usage 或评审检查） |
| 规模 | ~6 文件 |

### TP-3 L0: quality 度量模块

| 项 | 内容 |
|---|---|
| 文件 | `core/quality/metrics.hpp/.cpp`（S5 六项度量）、`core/quality/reduce.hpp`（串行确定性归约）+ `tests/test_quality_*.cpp` |
| 规格 | SPEC S5（公式精确版 + 棱编号约定冻结进 API_CONTRACTS） |
| DoD | ① 单位立方体网格：min-J=1、skew=0、ortho=1、体积=1（解析解断言，§4.6.9）；② 楔形构造网格体积对解析闭式 <1e-12 相对；③ 六项全部对至少一个解析构造验证 |
| 规模 | ~5 文件 |

### TP-4 L2: 最小管线（手写圆柱拓扑）

| 项 | 内容 |
|---|---|
| 文件 | `core/orchestration/config.hpp`（Config schema，S7 默认值）、`core/orchestration/status.hpp`（错误码集中定义）、`core/orchestration/pipeline.hpp`（虚接口 PipelineStage）、`apps/cli/main.cpp`（壳，先只接 Config→生成） |
| 规格 | DEVELOPMENT §4.2（StageInput/Output、普通虚接口）+ S2.1 M1 手写版（圆柱解析节点） |
| DoD | ① F1 圆柱 Config → BlockSet 构造（10⁶ 单元 <10s 串行先不管性能）；② 质量度量跑通出报告（单位立方体测试网格）；③ Status 全路径覆盖（坏 Config 返回错误码非 crash） |
| 规模 | ~8 文件 |

### TP-5 L1/L0: io writers

| 项 | 内容 |
|---|---|
| 文件 | `core/io/writer.hpp`（registry）、`core/io/msh_writer.hpp/.cpp`、`core/io/vtu_writer.hpp/.cpp`（CGNS 后置 M2） |
| 规格 | SPEC S6.1/.2（格式逐行规范） |
| DoD | ① .msh 被 OpenFOAM `fluentMeshToFoam` 读入无错（NCS 或本地装 OpenFOAM；无则 meshio 读入无错为退档验收）；② meshio 能读回 .msh 与 .vtu 且节点/单元数对账；③ 周期对在 Config 中显式声明 |
| 规模 | ~5 文件 |

### TP-6 M1 集成与首轮 B1 对照

| 项 | 内容 |
|---|---|
| 文件 | `bench/run_f1.sh`、`bench/quality_eval.py`（中立评估器 v0：读 .msh 报六项指标）、`docs/API_CONTRACTS.md`（**只冻 L0**：block/topology/quality/io 数据结构与棱编号约定） |
| DoD（=M1 退出标准） | ① F1 10⁶ 单元端到端生成成功；② .msh 外部工具读入成功；③ quality_eval.py 报六项质量（立方测试网格指标=解析值）；④ Gmsh（B1，版本锁入 bench/env.json）同几何跑通一次，产出时间/质量 CSV 各一行——**不比胜负，只建轨道** |
| 规模 | ~4 文件 |

---

## M2：自动分块与扫掠泛化

### TP-7 block2d stage：拐点检测 + 径向分布

| 项 | 内容 |
|---|---|
| 文件 | `core/stages/block2d.hpp/.cpp`、`core/stages/radial.hpp`（geometric stretching，S2.2 闭式牛顿解 g） |
| 规格 | SPEC S2.1–S2.3 |
| DoD | ① 径向分布单测：给定 h₁/H/N_j，序列首层=h₁ ±1e-6 且末值=H；② 拐点 z 对齐：F2 锥-柱 case 的 i 层节点面恰在拐点 z（断言存在 |z_i - z_corner| < 1e-12）；③ profile→截面块对 F1/F2/F5 三构造金测 |
| 规模 | ~4 文件 |

### TP-8 sweep stage：泛化回转体

| 项 | 内容 |
|---|---|
| 文件 | `core/stages/sweep.hpp/.cpp`（S2.4 扫掠，任意 profile） |
| DoD | ① F1–F5 全族（gen_cases.py 已入库的部分）各 10⁵ 单元生成成功；② 六面体=100%（TP-3 度量口径）；③ 体积正确性：单元体积和 vs S1.3 解析体积 <1e-6 相对 |
| 规模 | ~3 文件 |

### TP-9 M2 退出：金测体系 + 界面共形

| 项 | 内容 |
|---|---|
| 文件 | `tests/golden/`（定点哈希基准，§4.6.9）、`tests/conformity.cpp`（界面共形检查：共享面节点一一对应） |
| DoD | ① 全族金测入 CI 且通过；② 界面共形检查全绿；③ **stage 契约第一部分冻结**（block2d/sweep 的 StageInput/Output 语义写入 API_CONTRACTS.md 第二部分） |
| 规模 | ~6 文件 |

---

## M3：椭圆光滑与性能

### TP-10 光滑串行版

| 项 | 内容 |
|---|--- |
| 文件 | `core/stages/smooth.hpp/.cpp`（S3.1–S3.3：TTM 离散 + 多色 GS 串行） |
| DoD | ① 收敛性：F1 10⁵ 单元 max\|Δx\| 单调下降（迭代历史入库）；② 光滑后 min-J 不降（≥光滑前）；③ 收敛阈值/迭代数从 Config 读取（S3.2） |

### TP-11 光滑并行版

| 项 | 内容 |
|---|---|
| 文件 | `core/stages/smooth_omp.cpp`（同头文件的 OpenMP 实现）、`core/math/multicolor.hpp`（着色器） |
| DoD | ① 32 线程下结果与串行**逐位一致或量化后一致**（确定性归约，§4.6.3.7）；② TSAN 全测试矩阵零报告；③ 10⁶ 单元光滑 walltime 记录（为 M3 目标积累数据） |

### TP-12 Python 绑定（pybind11）

| 项 | 内容 |
|---|---|
| 文件 | `bindings/python/revmesh_py.cpp`、`python/revmesh/__init__.py` |
| API | Profile 构造（Line/Arc 列表）、generate(Config dict)、Mesh.write_fluent/write_vtu、Mesh.quality() |
| DoD | ① 100 次 API 调用循环无内存增长（ASan 泄漏检查）；② 与 C++ CLI 同 Config 输出量化后一致的网格 |

### TP-13 M3 退出：性能调优

| 项 | 内容 |
|---|---|
| 文件 | `bench/micro_smooth.cpp`、NUMA 绑定脚本 |
| DoD（=M3 退出） | ① 扫掠+光滑内核基准 10⁷ <60s（NCS 实测）；② 强扩展 64 核效率 ≥0.6（1/8/32/64 核，中位数）；③ 数据入 bench/results/ |

---

## M4：双曲推进

### TP-14 双曲推进 stage（2D 截面版）

| 项 | 内容 |
|---|---|
| 文件 | `core/stages/march.hpp/.cpp`（S4 全节：弧长步长、体积光顺滤波、退化防护、MARCH_FALLBACK Status） |
| DoD | ① F1–F5 含外流域全通过（六面体=100%、体积正确）；② 退化防护：构造大曲率 case 触发 fallback 且管线 DAG 路径走到光滑分支（§9 编排语义）；③ march 契约冻结（API_CONTRACTS 第三部分）；④ 端到端 10⁷ <60s（从 M3 移来的 M4 退出标准） |

---

## M5：全面 benchmark

### TP-15 benchmark 全矩阵

| 项 | 内容 |
|---|---|
| 文件 | `bench/gen_cases.py`（6 族全量）、`bench/run_revmesh.sh`、`bench/run_gmsh.sh`（含参数 sweep 与脚本模板成本计时）、`bench/protocol.md`、`bench/env.json`、`apps/cli` 批量模式 |
| DoD（=M5 退出） | ① 全矩阵 ≥5 次重复跑完、CSV+MD 汇总入库；② P4 吞吐比、P1 三档、P2 中立评估器结论、P3 全部产出；③ 公平性规则 1–7 全部在 protocol.md 留痕 |

---

## M6：求解级验证（GCI）

### TP-16 GCI 求解级

| 项 | 内容 |
|---|---|
| 文件 | `bench/run_solver_gci.sh`（含求解器锁定清单）、`bench/gci_analysis.py`（配平检查、单调性检验、p/GCI 计算）、`bench/validation.md` |
| DoD（=M6 退出） | ① F1/F2 三套网格 GCI 流程跑完，观测阶数 ≥ 理论 80%；② GCI 两臂对比报告（含跨臂配平验证）；③ validation 分线留档 |

---

## 与文档的强制对应（每个 TP 的 PR 必须引用）

| TP | 引用 DEVELOPMENT 小节 | 引用 SPEC 小节 |
|---|---|---|
| TP-0 | §4.6.1/§4.6.2/§4.6.8 | — |
| TP-1..TP-3 | §4.1（L0 边界）、§4.6.3 | S1、S5、S7 |
| TP-4..TP-6 | §4.2/§4.3、§8 M1 | S2.1 |
| TP-7..TP-9 | §8 M2、§9 界面共形 | S2 |
| TP-10..TP-13 | §3.2、§8 M3 | S3 |
| TP-14 | §8 M4、§9 fallback | S4 |
| TP-15 | §6、§7 | — |
| TP-16 | §7.5 | — |
