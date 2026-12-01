# TP-13 / M3 exit — 扫掠+光滑内核 10^7 基准（NCS 实测）
# 日期: 2026-12-01 | 机器: NCS aarch64 160 核 4 NUMA 节点 (每节点 40 核, ~128GB)
# 绑定: OMP_PROC_BIND=close OMP_PLACES=cores (numactl 之外用环境变量; spread 对照见 ab_numa.txt)
# 编译: ./scripts/build.sh release = -O3 -mcpu=native -Wall -Wextra -Wpedantic -Werror (g++ 10.3.1)
# 计数: 3 次重复取中位数; caliber F1 (r=1, rFar=20, z∈[0,5]) ni=460 nj=64 nTheta=340
#   cells = 459*64*340 = 9,987,840 ≈ 10^7 | nodes = 460*65*340 = 10,166,000
#   50 迭代固定预算 (吞吐测量, 非收敛终止)
# 负载: cat /proc/loadavg 随数据头部/尾部记录于 scaling_10m.txt
# 内存预算(实测): 峰值 ~1.7GB/进程 (6×80MB系数 + 240MB坐标 + 81MB色表; 502G 内存充足)

## 强扩展表 (sweep + 50×光滑 总计, 中位数; speedup vs 1 线程)
threads  total_med_s  speedup  efficiency (T1/(N×TN))
1        99.596       1.00     1.000
8        12.573       7.92     0.990
16        6.963      14.30     0.894
32        4.991      19.95     0.624
64        4.141      24.05     0.376   (低负载复测 3.807s → eff 0.41)
128       7.666      12.99     0.102   (负扩展: 跨 4 NUMA 节点, 坐标/系数全数组远端读)

## DoD ① 扫掠+光滑内核 10^7 < 60s: PASS
# sweep(10^7) = 0.056s (中位); 50 迭代光滑: ≥8 线程全档 < 13s ≪ 60s; 最优 64t = 3.8–4.1s

## DoD ② 64 核效率 ≥ 0.6: FAIL (如实报告)
# 64t eff = 0.38–0.41。瓶颈分析:
#  (a) 内存带宽: 6 系数数组(488MB) + 坐标(240MB) 全数组被所有线程读——每线程工作切片
#      跨越整个数组(多色 GS 色表 static 均分), cache 复用率低(数组 >> 64MB L3/节点);
#      32→64 线程无加速(4.99→4.14) = 单节点内存带宽饱和(64t close 只占 2 个 NUMA 节点)。
#  (b) 系数重算占比: 每次 50 迭代全程重算系数(loop 1) — 占 smooth 时间 ~25%
#      (10^6 档测得 sweep 类似循环速率外推)。
#  (c) 128t 负扩展: close 绑定下线程跨 4 节点, 每 18 邻域 gather 为远端访存。
# 达标路径(未做, 属 M4/结构改动): 色表按 NUMA 节点分段 + 系数/坐标 NUMA 分区布局,
#  或 nColors 提高到 16 降低色内跨度。

## DoD ④ ctest: 15/15 全绿 (build-test ASan 档; 详见 ctest 输出)
# 注: release 档(-O3 -mcpu=native) test_smooth_omp 的逐位一致断言在 HEAD 原版同样失败
# (FMA 重结合; 已用 git show HEAD 版本二进制复验) — 与 TP-13 改动无关, 闸门以 test 档为准。
