# RevMesh 子 Agent 调度协议（AGENT_WORKFLOW）

> 版本：v1.0
> 日期：2026-11-30
> 适用：主 agent（调度者）与各开发子 agent。本文定义任务包（TP）
> 的领取、执行、验收、交接全流程。TP 定义见 IMPLEMENTATION_PLAN.md。

---

## 1. 角色与总流程

```
主 agent（调度）
  │ 1. 按 IMPLEMENTATION_PLAN 依赖图选 TP
  │ 2. 组装任务包（§2 格式）派给子 agent
  ▼
开发子 agent（一次一个 TP 或无依赖的并行 TP 组）
  │ 3. 读指定文档小节（不读全仓库）
  │ 4. 写代码 + 测试
  │ 5. NCS 上编译/测试/bench（§4）
  ▼
主 agent 验收（§5 DoD 逐条机械检查）
  │ 6. 通过 → git commit（TP 编号入 message）→ 下一个 TP
  │    失败 → 带验收报告打回（最多 2 轮，仍失败升级用户）
  ▼
里程碑退出（M1/M2/M3/M4/M5/M6）→ 汇总报告给用户
```

## 2. 任务包格式（派单 prompt 的固定骨架）

```
任务：TP-<n>（名称）
必读（按序，只读这些，避免上下文污染）：
  - docs/DEVELOPMENT.md 的 §<x>（架构/规范相关段）
  - docs/SPEC_ALGORITHMS.md 的 S<y>（算法规格）
  - docs/IMPLEMENTATION_PLAN.md 的 TP-<n> 行（DoD）
产出文件：见 IMPLEMENTATION_PLAN TP-<n> 的文件列（不多写、不少写）
硬约束：
  - 编码规范 §4.6 全部生效（语言子集/命名/数值纪律/循环禁分配…）
  - 依赖方向 §4.1：不得反向/跨层 include
  - 禁止修改本 TP 文件列之外的任何文件（要改文档先停下报告）
验收（DoD 逐条，见 TP-<n>）：完成后逐条自检并输出自检报告
NCS 操作：按 §4 在 NCS 编译+测试，贴关键输出
```

## 3. 并行规则

- 依赖图上**无前驱的 TP** 可并行（如 TP-1/TP-2/TP-3 互不依赖）；
- 并行 TP 各自在**独立文件集**上工作（IMPLEMENTATION_PLAN 已保证
  文件列不重叠——重叠即设计错误，须先改 PLAN）；
- 同一 TP 任意时刻只有一个 agent；
- 主 agent 在并行 TP 全部验收后再启动其共同后继。

## 4. NCS 操作规程（每个 TP 必须执行）

```bash
# 1) 同步（主机编辑完成后）
rsync -avz --exclude '.git' --exclude 'build' --exclude 'bench/results' \
  ./ NCS:~/work/revmesh/
# 2) 编译（4 档全过才算过）
ssh NCS "cd ~/work/revmesh && ./scripts/build.sh debug &&
        ./scripts/build.sh tsan && ./scripts/build.sh release &&
        ./scripts/build.sh pedantic"
# 3) 测试（含新写测试）
ssh NCS "cd ~/work/revmesh && ./scripts/build.sh test"
# 4) 结果回传（仅该 TP 产物与测试输出）
rsync -avz NCS:~/work/revmesh/build/test_logs/ ./build/test_logs/
```

## 5. 验收协议（主 agent 执行）

1. DoD **逐条**核对，不接受"大概完成了"；
2. 抽查 2 处代码段对 §4.6 规范（浮点比较/循环分配/命名）；
3. 检查文件列边界（不得夹带未申报文件）；
4. 测试输出真实（NCS 日志回传，不采信 agent 口头"全绿"）；
5. 通过后 commit：message = `TP-<n>: <名称>（docs/<小节>）`；
   验收报告归档 `docs/reviews/TP-<n>.md`（一行式：DoD 各条 ✅/❌+日志路径）。

## 6. 人工卡点（保留给用户的最小干预集）

| 卡点 | 时机 | 用户做什么 |
|---|---|---|
| K1 | M1 退出（TP-6 完成后） | 看 B1 首轮对照轨道 + API_CONTRACTS L0 冻结稿，确认后开 M2 |
| K2 | M2 退出（契约冻结一） | 确认 stage 契约 block2d/sweep |
| K3 | M4 退出（契约冻结二） | 确认 march 契约 + fallback 编排 |
| K4 | M5 退出 | 审阅 P1–P4 结论与对外表述 |
| K5 | 随时 | 升级仲裁：子 agent 两轮验收失败、或需修改 DEVELOPMENT/SPEC/PLAN 三文档本身 |

其余时间主 agent 自主推进（auto mode），仅汇报。

## 7. 上下文交接规则（agent 间）

- 子 agent **不读**前序 agent 的对话，只读：三文档 + 代码现状 +
  `docs/reviews/TP-*.md` 验收记录（这就是全部"机构记忆"）；
- 规格缺陷处理：实现中发现 SPEC/PLAN 与现实冲突（例如公式错误、
  DoD 不可机械验收），**停下并报告主 agent**，由主 agent 修订文档
  （版本号+变更记录）后重派——禁止子 agent 静默改文档；
- 文档修订一律走主 agent，保持三文档为唯一事实源。

## 8. 版本与仓库纪律

- 主分支 main；每个 TP 一个 commit（TP 内不做多 commit 碎片）；
- 三文档版本演进：DEVELOPMENT vX.Y / SPEC vX / PLAN vX，
  变更记录随 commit；
- NCS 上的 build/ 与 bench/results/ 不入 git（.gitignore 已在 TP-0）；
- 破坏性操作（删除分支/强推/清数据）任何 agent 不得执行，
  需用户明示。

## 9. 汇报模板（主 agent 每完成一个 TP 向用户报告）

```
TP-<n> ✅/❌ <名称>
- DoD: <x>/<y> 条通过（未过条目与原因）
- NCS 实测: <编译4档/测试/关键计时一行>
- commit: <hash>
- 下一步: TP-<n+1>（预计 <规模>）
```
