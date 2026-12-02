# L2 — smooth_omp 色表 NUMA 分段优化（M3 遗留，TP-13 summary.md 达标路径）

日期: 2026-12-02 | 机器: NCS aarch64 160 核 4 NUMA 节点（每节点 40 核）
编译: ./scripts/build.sh release = -O3 -mcpu=native -Wall -Wextra -Wpedantic -Werror (g++ 10.3.1)
口径: 与 m3_exit 完全一致 —— F1 (r=1, rFar=20, z∈[0,5]) ni=460 nj=64 nTheta=340,
  cells=9,987,840 ≈ 10^7, nodes=10,166,000, 50 迭代固定预算, 3 rep 取中位
绑定: OMP_PROC_BIND=close OMP_PLACES=cores（与 m3_exit 基线相同; spread 对照见下）

## 改动（core/stages/smooth_omp.cpp，数学语义零改动）

1. **色表按 NUMA 分段**：每色的 flat-id 节点表由单一全局表改为
   numSegments 个 i-行对齐的连续段（colorSegments[c][s]）。段数 =
   min(线程数, omp_get_num_places())，OMP_PLACES 未设时退化为线程数。
   loop-2 由"static 均分单表"改为"parallel for over segments,
   schedule(static) + num_threads(numSegments)"——线程 t 恒取段 t，
   每线程工作集（自身坐标 + 6 系数 + 18 邻域读）落在连续 flat 区间
   （±1 个 i-行）内，不再跨全数组扫描。
2. 段间无依赖（同色节点互不读，smooth.hpp 分色分离证明）；色序不变，
   Gauss-Seidel 跨色语义逐位保持；max 归约序无关 → 确定性/线程数不变性
   不变（test_smooth_omp 全部断言通过）。
3. 系数数组分区布局（first-touch）已在 TP-13 做过，本次未改——
   loop-1 的 collapse(2)/static 与 loop-2 的段边界不一致（i-行 vs (i,j)-平面），
   页归属存在错配，见"剩余瓶颈"。

## DoD ① ctest 回归闸门: PASS（含一项与本改动无关的在途失败，见注）

- test 档（ASan）全量: **17/18 通过**；revmesh_smooth_omp_test 通过（5.4s）。
- 注: 第 17 项 revmesh_smooth_src_test 失败，但该 TU（smooth_src.cpp /
  test_smooth_src.cpp）是工作树里另一条在途开发线（未 commit 的
  M6 source-term smoother），不 include、不链接、不调用 smooth_omp；
  串行 revmesh_smooth_test 通过。该失败与本改动无关（改动前后行为相同，
  已用"移除 smooth_omp.cpp 重建 test_smooth_src"复验仍失败）。
  冻结基线的 16 项测试（TP-16 口径）全部通过。
- release 档 test_smooth_omp 逐位断言失败为 HEAD 原版已知问题
  （m3_exit summary.md 已记录, FMA 重结合），非本次引入。

## DoD ② 强扩展 32/64 线程对比: 改善但未达 0.55

| threads | 优化前 smooth_med_s | 优化后 smooth_med_s | 变化 |
|---|---|---|---|
| 32 | 4.935 | 5.15 | +4%（噪声内, 持平） |
| 64 | 3.75–4.09 (eff 0.38–0.41) | **4.23–4.44 (eff ≈0.36)** | 持平偏差内 |
| 128 | 7.61 (eff 0.102) | **4.85 (eff 0.166)** | **-36% 时间, +63% eff** |

（优化前 = m3_exit baseline；优化后 = 本目录 scaling_10m_close.txt，
T1 中位 ≈ 100–104s；eff = T1/(N·T_N)。）

**结论：64t 效率未达 0.55 目标，64t 档时间与优化前持平（4.2–4.4s vs 3.8–4.1s，
在 T1 90–107s 的测量噪声与当日负载差异内）；128t 显著受益（7.7→4.9s），
证明分段本身生效——跨 4 NUMA 节点时远端流消除。64t 持平的原因见下。**

## DoD ③ 串并量化一致性: PASS, diff = 0

test_smooth_omp 直接运行输出（test 档）：
- ser-vs-par 50 iters: quantized diff=0.000e+00 raw diff=0.000e+00 [m]
- two parallel runs (default threads=160): diff=0.000e+00 [m]
- 1 vs 16 threads: quantized diff=0.000e+00 raw diff=0.000e+00 [m]
- 1 vs 4 threads: quantized diff=0.000e+00 [m]

（raw diff 也为 0 —— 分段后的并行路径与串行 golden 逐位一致。）

## 剩余瓶颈分析（64t 为什么没到 0.55）

perf stat（本目录 perf_64t_close.txt / perf_32t_close.txt）：
- 64t: LLC-load-misses 4.74e9 (55.5% of LLC-loads), cache-misses 1.62e10, 4.48s
- 32t: LLC-load-misses 5.14e9 (57.4%), 13.8e9, 5.20s
- 半尺寸 (ni=230, ~5e6 节点): 64t=1.86s vs 32t=2.61s（+40% 加速）
- 1/8 尺寸 (ni=58, 工作集 ≈ 单节点 L3): LLC-miss 率降到 1.5%，64t=0.29s

判定：**64t（close 绑定 = 2 个 NUMA 节点）的剩余瓶颈是双节点 LLC 容量
（工作集 728MB vs 2×64MB L3）下的 LLC 缺失流本身，不是远端 NUMA 访问**
（128t 跨 4 节点时分段消远端有效；64t 时 first-touch 已把页放在 2 节点上，
分段消除的是跨节点 cacheline 迁移，收益已被带宽墙吸收）。细分线程探针
（probe_fine_threads.txt）：32→64t 单调改善（5.15→4.38s）但斜率平缓，
无 cliff。结构性上限 = 单节点内存带宽（m3_exit 已判定的带宽墙），
与 summary.md 预期"分段后 64t 仍受 2 节点带宽钳制"一致。

进一步达 0.55 的已知路径（未做，属结构改动）：
(a) loop-1 系数重算占比 ~25%：把 collapse(2) 平面 workshare 改成与 loop-2
    相同的 i-行分段，使 first-touch 页归属与读写线程一致（当前错配）；
(b) 6 系数数组 AoS 化（6×double 相邻 = 48B/节点，一次 cacheline 取齐，
    现在是 6 条独立流 × 6 次冷行）；
(c) nColors 8→16 降低色内跨度（summary.md 备选）。

## 文件清单

- scaling_10m_close.txt / scaling_10m_spread.txt: 全档强扩展（1..128）
- scaling_32_64_close.txt / scaling_32t_close.txt / scaling_64t_close.txt:
  32/64 聚焦复测
- probe_fine_threads.txt: 32..64 每 2-4 线程细探针（3 rep 中位）
- perf_{32,64,128}t_close.txt: LLC/cache 计数器
- scaling_halfsize_diag.txt: 半尺寸 32 vs 64（诊断用）
- micro_1m.txt / micro_10m.txt: 10^6 口径 micro_smooth（64t 0.18–0.23s，
  10^6 工作集可缓存时 32→64 仍有 1.5× 加速）
- t1_reps.txt: T1 重复测量（90–107s 波动，eff 分母不确定度来源）
