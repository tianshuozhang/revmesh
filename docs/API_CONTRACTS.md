# RevMesh API 契约（API_CONTRACTS）

> 版本：v1.2（**stage 契约第二批冻结**：march，M4 / TP-14 追补；
> 变更记录见文末附录）
> 日期：2026-12-02
> 依据：DEVELOPMENT.md v0.6 §4.3（冻结时序：M4 退出冻 march——
> 本批为 M4 退出后的正式补冻）、SPEC_ALGORITHMS.md S4.1–S4.3/S7、
> core/stages/march.{hpp,cpp} 现状（TP-14 交付物，M4 集成验收全绿）
> 效力：本文档 L0 部分（v1.0）、第 8 章 stage 契约第一批（v1.1）与
> 第 9 章 stage 契约第二批（v1.2）一经
> 冻结即为对应公开接口的**唯一契约**；此后任何冻结接口变更必须走 RFC
> （文档修订：版本号+变更记录先行，DEVELOPMENT.md §4.3）。签名以本
> 文件抄录为准，与头文件不一致时以先修订本文件、再改代码的顺序闭环。

---

## 0. 冻结范围声明

**本次冻结（v1.2，M4 退出 / TP-14 追补）：第 9 章 stage 契约第二批**
——march（含 Status 镜像枚举与 kMarchFallback 的 DAG 触发语义、
归一化 Jacobian 口径、2D 推进+周向结构继承的域特化、kOk 后置条件）。

**此前冻结（v1.1，M2 / TP-9）：第 8 章 stage 契约第一批**——
block2d / sweep（含 Status 镜像枚举、r_s(z) 插值与 chord 体积口径、
L2 SweepStage 的 Config 字段映射）。

**此前冻结（v1.0，M1 / TP-6）：L0 全部六个模块**——math / profile /
block / topology / quality / io（数据结构与棱/角/面编号约定）。

**无剩余占位**：L0 + 两批 stage 契约均已冻结。

依据 DEVELOPMENT.md §4.3：M1 不冻 stage 契约，此时各 stage 尚无
真实实现，冻结将是制度化猜测；M2/M4 退出时契约有实现校准后再冻。
本次冻结的 march 契约已有 TP-14 真实实现校准（M4 集成验收：
双曲外流域推进全绿、归一化 Jacobian 口径经集成验收确认）。

---

## 1. L0 math（core/math/）

### 1.1 nearly_equal.hpp — 浮点比较（§4.6.3.1 三级容差）

```cpp
namespace revmesh::math {
constexpr double kAbsTolPerScale = 1e-12;  // [dimensionless per unit scale]
constexpr double kRelTol         = 1e-9;    // [dimensionless]

constexpr bool nearlyEqual(double a, double b, double tol);
// |a-b| <= tol (绝对档) OR |a-b| <= kRelTol*max(|a|,|b|) (相对档)。

constexpr bool nearlyEqualScaled(double a, double b, double scale);
// |a-b| <= kAbsTolPerScale*scale OR |a-b| <= kRelTol*max(|a|,|b|)。
// scale = 域特征长度 [m]，默认由调用方显式传入。
}
```
语义：静态两级容差（abs/rel）；第三级 converge_tol 来自运行时
Config，**不在 L0 定义**（L0 不得依赖 Config）。替代一切手写
`fabs(a-b) < eps` 与裸 `==`。

### 1.2 kahan.hpp — 补偿求和（§4.6.3.2）

```cpp
namespace revmesh::math {
template <floating_point_scalar FloatT> class KahanSum {
  constexpr KahanSum& add(FloatT x);   // O(1)，无分配
  constexpr FloatT value() const;       // 固定项序下确定性
  constexpr void reset();
};
}
```
语义：Kahan 补偿求和累加器，串行确定性归约路径（金测金标准，
§4.6.3.7）。

### 1.3 quadrature.hpp — Gauss-Legendre 16 点积分（S1.3）

```cpp
namespace revmesh::math {
constexpr std::size_t kGaussLegendrePoints = 16;
inline constexpr std::array<double, 16> kGaussLegendreNodes;   // [-1,1]
inline constexpr std::array<double, 16> kGaussLegendreWeights;
template <typename Func>
double gaussLegendreIntegral(Func f, double a, double b);
// 对光滑被积函数相对精度 1e-12；a>b 时带符号换元。
}
```
语义：节点/权重表 constexpr 生成（Newton 迭代 Legendre 根），
无转录风险；作为正确性标尺的解析体积积分核心。

---

## 2. L0 profile（core/profile/）

### 2.1 segment.hpp — 段表示（S1.1）

```cpp
namespace revmesh::profile {
struct PointRZ { double r = 0.0; double z = 0.0; };   // [m][m]，r-z 半平面

class ProfileSegment {   // Line | Arc 多态（§4.3：段类型 M1 直写多态）
public:
  virtual ~ProfileSegment() = default;
  virtual PointRZ eval(double t) const = 0;       // t∈[0,1] 段内参数
  virtual PointRZ start() const = 0;               // == eval(0)
  virtual PointRZ end() const = 0;                 // == eval(1)
  virtual double arc_length() const = 0;           // [m] 闭式
  virtual PointRZ tangent(double t) const = 0;     // 单位切向 (dr,dz)
};

class LineSegment final : public ProfileSegment {
public:
  LineSegment(PointRZ p0, PointRZ p1);
};
class ArcSegment final : public ProfileSegment {
public:
  ArcSegment(PointRZ center, double radius, double a0, double a1);
  // r = c_r + R cos(a), z = c_z + R sin(a)；a∈[rad]；|a1-a0| ∈ (0, 2π)
  double radius() const; PointRZ center() const;
  double a0() const; double a1() const; double sweep() const; // [rad]
};

// 自由函数分发（S1.1 记法）：
PointRZ eval(const ProfileSegment& seg, double t);
double arc_length(const ProfileSegment& seg);
PointRZ tangent(const ProfileSegment& seg, double t);
}
```

### 2.2 profile.hpp — 段链、离散化、拐点检测（S1.1）

```cpp
namespace revmesh::profile {
constexpr double kCornerThresholdRad = 15°（π/12，[rad]，S7 角点判据）；

class Profile {
public:
  explicit Profile(std::vector<LineSegment> lines,
                   std::vector<ArcSegment> arcs, double scale = 1.0);
  // 校验：非空、链上 r>0（t=0,.25,.5,.75,1 采样）、端点串联
  // （nearlyEqualScaled）；失败清空（empty() 可观测——Status 管道在 L2）。
  bool empty() const;               // 真谓词
  std::size_t size() const;
  const ProfileSegment& segment(std::size_t i) const;
  std::vector<PointRZ> refine(double h_target) const;
  // n_s = ceil(len/h_target)；输出精确预分配（循环内无增长）。
  std::vector<std::size_t> corners() const;
  // 拐点：相邻段连接处切向夹角 > kCornerThresholdRad → 后段下标；
  // acos 入参 clamp [-1,1]。
  double scale() const;             // [m] 域特征长度
};
}
```

### 2.3 volume.hpp — 解析体积（S1.3，正确性标尺 B4）

```cpp
namespace revmesh::profile {
constexpr double kPi = 3.14159265358979323846;

inline double line_segment_volume(const LineSegment& seg);
// 闭式圆台：V = π·|Δz|/3·(r0² + r0·r1 + r1²)。
inline double arc_segment_volume(const ArcSegment& seg);
// GL16 参数式：V = π·∫₀¹ r²(t)·(dz/dt)dt（非单调 z 精确）。
inline double profile_volume(const Profile& profile);
// Kahan 累加（§4.6.3.2），确定性项序。
}
```

---

## 3. L0 block（core/block/）

### 3.1 index.hpp — (I,J,K) 索引与周期取模（§3.2）

```cpp
namespace revmesh::block {
struct Ijk {          // 索引类型固定 int32_t（§4.6.3.4）
  int32_t i = 0; int32_t j = 0; int32_t k = 0;   // 无量纲
  constexpr Ijk() = default;
  constexpr Ijk(int32_t, int32_t, int32_t) noexcept;
  friend constexpr bool operator==(const Ijk&, const Ijk&) noexcept;
  friend constexpr bool operator!=(const Ijk&, const Ijk&) noexcept;
};
struct NodePoint { double x = 0.0; double y = 0.0; double z = 0.0; }; // [m]
struct IjkHash { std::size_t operator()(const Ijk&) const noexcept; };

class IndexGrid {
public:
  constexpr IndexGrid(int32_t ni, int32_t nj, int32_t nk,
                      bool perI, bool perJ, bool perK) noexcept;
  constexpr int32_t extent(int dim) const noexcept;      // 0=I 1=J 2=K
  constexpr bool periodic(int dim) const noexcept;
  static constexpr int32_t wrap(int32_t idx, int32_t n, bool isPeriodic) noexcept;
  // 周期维：((idx % n)+n)%n；非周期维：clamp [0, n-1]。
  constexpr Ijk wrapIndex(int32_t i, int32_t j, int32_t k) const noexcept;
  constexpr int64_t flat(int32_t i, int32_t j, int32_t k) const noexcept;
  // **Block 存储契约（冻结）**：wrap 后
  //   flat = i*nj*nk + j*nk + k   （i 最外，k 最快）
  //   返回 int64_t（10⁸ 节点网格可超 int32，§1.1）。
  constexpr int64_t nodeCount() const noexcept;   // ni*nj*nk
  constexpr int32_t cellExtent(int dim) const noexcept;
  // 周期维 = n（闭合无重复节点），非周期维 = n-1。
  constexpr int64_t cellCount() const noexcept;
};
}
```

### 3.2 block.hpp — 结构化六面体块（SoA，§3.2/§4.6.3.3）

```cpp
namespace revmesh::block {
class Block {   // 非多态：数据结构，非管线 stage
public:
  Block(int32_t ni, int32_t nj, int32_t nk,
        bool perI, bool perJ, bool perK);
  // 构造时一次性分配 nodeCount() 大小的 x_/y_/z_（§4.6.3.5 循环内禁分配）。
  constexpr const IndexGrid& grid() const noexcept;
  constexpr int64_t nodeCount() const noexcept;
  constexpr int64_t cellCount() const noexcept;
  void setNode(int32_t i, int32_t j, int32_t k,
               double px, double py, double pz) noexcept;   // [m][m][m]
  NodePoint node(int32_t i, int32_t j, int32_t k) const noexcept;
  // flat id 经 grid().flat()（含周期 wrap）。
  const std::vector<double>& coordsX() const noexcept;  // [m] SoA
  const std::vector<double>& coordsY() const noexcept;
  const std::vector<double>& coordsZ() const noexcept;
  // 存储顺序：idx(i,j,k) = i*nj*nk + j*nk + k（k 最快）。
};
}
```

**Block flat 与 quality/io flat 的关系（冻结声明）**：
Block 内部存储 k 最快（i 最外）；quality（S5 存储）与 io
（MeshView）契约均为 i 最快（k 最外）。两套布局**均为冻结约定**，
L2 适配层（quality_stage 的 BlockAdapter、orchestration 的
MeshViewData）负责一次性 O(n) 置换，**不得**为统一布局修改任何
一方的冻结约定。

---

## 4. L0 topology（core/topology/）

### 4.1 状态码枚举（冻结）

```cpp
namespace revmesh::topology {
enum class Status {
  kOk = 0,
  kInvalidArgument,   // 畸形输入（坏 id/extents）
  kInterfaceNotFound,
  kBlockNotFound,
  kNonConformal,      // 界面节点数不匹配
  kNotAligned,        // 界面索引映射非一一对应
};
}
```

### 4.2 topology.hpp — 块间界面表（§9 界面共形）

```cpp
namespace revmesh::topology {
enum class Face : std::uint8_t {
  kIMin=0, kIMax, kJMin, kJMax, kKMin, kKMax,
};
struct FaceExtent { int32_t a; int32_t b; };  // 面的两个切向节点数
FaceExtent faceExtent(const block::IndexGrid&, Face) noexcept;

int64_t faceFlat(const block::IndexGrid&, Face, int32_t a, int32_t b) noexcept;
// 面 (face, a, b) 上的 flat 节点 id（a/b 为切向索引）。

struct InterfaceFace {
  int32_t blockA = -1; int32_t blockB = -1;   // 拥有方/邻居方块 id
  Face faceA = Face::kIMin; Face faceB = Face::kIMin;
  std::vector<int64_t> flatA;  // A 侧 flat 节点 id，(a,b) 行主序
  std::vector<int64_t> flatB;  // B 侧，与 flatA 逐元素对齐
  bool complete() const noexcept;       // 真谓词
  std::size_t pairCount() const noexcept;
};

class Topology {
public:
  void registerBlock(int32_t blockId);
  void addInterface(const InterfaceFace&);
  std::size_t interfaceCount() const noexcept;
  const std::vector<InterfaceFace>& interfaces() const noexcept;
  bool hasBlock(int32_t blockId) const noexcept;   // 真谓词
  Status validate(const std::vector<block::IndexGrid>& grids) const;
  // M1 同尺寸共形校验：块存在、切向节点数相等、flatA/flatB 等长。
};
}
```

### 4.3 periodic.hpp — 显式周期声明

```cpp
namespace revmesh::topology {
struct PeriodicPair {
  int32_t block = -1; Face face = Face::kKMin;
  int32_t dualBlock = -1; Face dualFace = Face::kKMax;
  // 自闭合周向周期：dualBlock == block；周期闭合不需要 InterfaceFace
  // （§3.2 无重复节点合并问题）。
  bool complete() const noexcept;    // 真谓词
  bool selfClosed() const noexcept;  // 真谓词
};

class PeriodicTopology {
public:
  void addPeriodicPair(const PeriodicPair&);
  std::size_t size() const noexcept;
  const std::vector<PeriodicPair>& pairs() const noexcept;
  Status validate(const std::vector<block::IndexGrid>& grids) const;
  // 自闭合对必须耦合 kMin↔kMax 且该块 K 维周期。
};
}
```

### 4.4 blockset.hpp — 管线通货（§4.2）

```cpp
namespace revmesh::topology {
class BlockSet {
public:
  int32_t addBlock(block::Block&& b);   // 返回分配 id（== index）
  std::size_t blockCount() const noexcept;
  Topology& topology() noexcept;
  const Topology& topology() const noexcept;
  const block::Block& block(int32_t id) const noexcept;
  block::Block& block(int32_t id) noexcept;
  int64_t nodeGlobalId(int32_t blockId, int64_t localNode) const noexcept;
  int64_t cellGlobalId(int32_t blockId, int64_t localCell) const noexcept;
  // M1 方案：块序前缀和（每块独占区间）。共享边界节点当前按两侧
  // 各计一次（TODO(M2)：界面节点 dedup 表）。
  int64_t totalNodeCount() const noexcept;
  int64_t totalCellCount() const noexcept;
  std::vector<block::IndexGrid> grids() const;
  Status validate() const;
};
}
```

---

## 5. L0 quality（core/quality/）

### 5.1 edge_numbering.hpp — 棱/角/面编号约定（**规范正文，冻结**）

**⚠ 跨引用注意（两种角点序并存，勿混淆）**：本表（bit 序）是
**度量/内部计算的约定序**；而 **.msh/.vtu 输出的 writer 角点序是
VTK/Fluent 序**——两者恰在角点 2/3 与 6/7 互换（VTK 序：
2=(1,1,0)、3=(0,1,0)、6=(1,1,1)、7=(0,1,1)，见 msh_writer 实现）。
读回 RevMesh 输出做外部质量评估时须做 VTK→bit 置换
（bench/quality_eval.py 的 VTK_TO_BIT 映射即为此）。本差异是
writer 输出序 vs 度量约定序的固有并存，**不是 bug**；后续任何
新 writer 必须在实现处声明所用序并写入本条。

**角点局部坐标（唯一真理源）**：角点 n ∈ [0,7]：
```
xi = n & 1；eta = (n >> 1) & 1；zeta = (n >> 2) & 1
```
即 bit0 = 局部 xi（i 向）、bit1 = 局部 eta（j 向）、bit2 = 局部
zeta（k 向）。参考立方体 [0,1]³：

| 角点 n | (xi, eta, zeta) |
|---|---|
| 0 | (0,0,0) |
| 1 | (1,0,0) |
| 2 | (0,1,0) |
| 3 | (1,1,0) |
| 4 | (0,0,1) |
| 5 | (1,0,1) |
| 6 | (0,1,1) |
| 7 | (1,1,1) |

**棱表 kEdges[l] = {端点 A, 端点 B}**（l = 0..11；先 i 向 4 条、
再 j 向 4 条、再 k 向 4 条；棱无向——skewness 用；Jacobian 棱向
量方向由 kCornerI/J/K 表决定）：

| 组 | 棱号 l | 端点对 |
|---|---|---|
| i 向（局部 xi 变化） | 0 | {0,1} |
| | 1 | {2,3} |
| | 2 | {4,5} |
| | 3 | {6,7} |
| j 向（局部 eta 变化） | 4 | {0,2} |
| | 5 | {1,3} |
| | 6 | {4,6} |
| | 7 | {5,7} |
| k 向（局部 zeta 变化） | 8 | {0,4} |
| | 9 | {1,5} |
| | 10 | {2,6} |
| | 11 | {3,7} |

**角点翻转表**（Jacobian 三棱出自角 c，指向 +局部轴方向）：

| 表 | 语义 | 值 |
|---|---|---|
| kCornerI[8] | 翻转 xi 到达的角 | {1,0,3,2,5,4,7,6} |
| kCornerJ[8] | 翻转 eta 到达的角 | {2,3,0,1,6,7,4,5} |
| kCornerK[8] | 翻转 zeta 到达的角 | {4,5,6,7,0,1,2,3} |

**面表 kFaces[f][4]**（f = 0..5；顺序 {i=0, i=1, j=0, j=1, k=0,
k=1}；节点四元组按右手定则给出参考立方体上的外法向；散度定理
体积中每个面四边形三角化 (n0,n1,n2)+(n0,n2,n3)，该编号使三角化
外向一致——单位立方体验证 V=1）：

| 面 f | 语义 | 节点四元组 |
|---|---|---|
| 0 | i=0 面（外向 -i） | {0,4,6,2} |
| 1 | i=1 面（外向 +i） | {1,3,7,5} |
| 2 | j=0 面（外向 -j） | {0,1,5,4} |
| 3 | j=1 面（外向 +j） | {2,6,7,3} |
| 4 | k=0 面（外向 -k） | {0,2,3,1} |
| 5 | k=1 面（外向 +k） | {4,5,7,6} |

常量：`kCornerCount=8; kEdgeCount=12; kFaceCount=6`（int32_t，
无量纲）。

### 5.2 quality 存储契约（冻结）

批式入口（reduce.hpp）的 SoA 节点网格存储：
```
节点 (i,j,k)（ni × nj × nk）→ flat = i + ni*(j + nj*k)   （i 最快）
```
与 Block 契约（i 最外 / k 最快）互为转置；适配层负责置换
（见 §3.2 关系声明）。

**kPeriodic 语义（冻结）**：k 维周期时 k=0 与 k=nk-1 节点平面
物理重合；k 向**单元数为 nk**（含 wrap 单元，cell k=nk-1 跨节点
nk-1 → 0）；k 向角点取模 nk。非周期时 k 向单元数 = nk-1。

### 5.3 metrics.hpp — 单元级六项度量（S5）

```cpp
namespace revmesh::quality {
inline constexpr double kHalfPi = 1.57079632679489661923;  // [rad]
inline constexpr double kMinMeanJacobian = 1e-300;  // 无量纲退化保护
inline constexpr double kMinSqNorm = 1e-300;         // [L²]
inline constexpr double kMinVolume = 0.0;            // [L³]
inline constexpr double kDegenerateRatio = 1e300;    // 无量纲哨兵

double jacobianMin(const double x[8], const double y[8], const double z[8]);
// min_l |J_l|/mean_l(|J_l|)；J_l = det[a_i,a_j,a_k]（角点 l 的三条
// +局部向棱，edge_numbering 约定）。退化（mean ≤ 保护限）报 0。
double skewnessMax(const double x[8], const double y[8], const double z[8]);
// 24 个角点内角 θ 的 max |θ-π/2|/(π/2) ∈ [0,1]（Fluent 等价）；
// 零长棱报 1（最差，不静默）。
double cellVolume(const double x[8], const double y[8], const double z[8]);
// 2×2×2 Gauss（8 点）对三线性 det(J) 精确闭式；带符号，负 = 反转单元。
void cellCenter(const double x[8], const double y[8], const double z[8],
                double out[3]);
void faceNormal(const double x[8], const double y[8], const double z[8],
                int32_t faceIndex, double out[3]);
// 面索引 [0,5] 按 kFaces 顺序；翘曲四边形面积加权法向；零面积报零向量。
double faceOrthogonality(const double x[8], const double y[8],
                         const double z[8], int32_t faceIndex,
                         const double neighborCenter[3]);
// 面外法向与连线的 cos ∈ [-1,1]；中心重合/退化面报 0。
struct FirstLayerStats { double min; double median; };   // [L]
FirstLayerStats firstLayerThickness(const double* x0, const double* y0,
    const double* z0, const double* x1, const double* y1, const double* z1,
    int32_t nodeCount);
// 两节点列 j / j+1 的逐对距离统计（min/median）。
double volumeSmoothness(double volumeA, double volumeB);
// max(A/B, B/A) ≥ 1；非正体积报哨兵 kDegenerateRatio。
}
```
所有入口：8 节点坐标按 §5.1 角点顺序；acos 入参 clamp [-1,1]；
除法分母护栏；无浮点裸 ==/!=。

### 5.4 report.hpp — 报告数据结构（§4.4 无静默降级载体）

```cpp
namespace revmesh::quality {
enum class CellFlag : uint32_t {
  kNone = 0, kInvertedVolume = 1<<0, kBadJacobian = 1<<1,
  kBadSkewness = 1<<2, kBadOrthogonality = 1<<3,
};
struct QualityReport {
  int32_t cellCount = 0;           // 总单元数
  int32_t failedCellCount = 0;     // 触发阈值旗标单元数
  double jacobianMin = 0.0;        // min 归一化角点 Jacobian
  double skewnessMax = 0.0;        // ∈ [0,1]
  double orthogonalityMin = 0.0;   // ∈ [-1,1]
  double totalVolume = 0.0;        // [L³] Kahan
  double firstLayerThicknessMin = 0.0;     // [L]
  double firstLayerThicknessMedian = 0.0;  // [L]
  double volumeSmoothnessMax = 1.0;
  double thresholdJacobian = 0.1;        // Knupp 条件数准则
  double thresholdSkewness = 0.5;         // Fluent 可接受限
  double thresholdOrthogonality = 0.15;   // Fluent 硬限 0.05 的 3×
  bool allPassed() const;   // 真谓词：failedCellCount==0 && cellCount>0
};
}
```

### 5.5 reduce.hpp — 确定性串行归约 + 批式入口

```cpp
namespace revmesh::quality {
QualityReport qualityReport(const double* x, const double* y, const double* z,
                             int32_t nx, int32_t ny, int32_t nz,
                             const int32_t* neighborLink,
                             bool kPeriodic = false);
// 存储：§5.2 契约（i 最快）；neighborLink：可选 cellCount 项的
// i+ 面邻居 flat 单元索引（-1 = 无；null = 只用网格内邻接）。
// firstLayer = j=0→j=1 列对；volumeSmoothness = 全部面邻接对
// （i/j/k 网格内 + 可选外部链）。
// 归约：单元索引序 + Kahan——串行金参考（§4.6.3.7）；OpenMP 版
// （M3+）必须复现这些串行金值。

template <typename BlockLikeT>
concept BlockLike = requires(const BlockLikeT b) {
  { b.nodeCount() } -> std::same_as<int32_t>;
  { b.x() } -> std::convertible_to<const double*>;
  { b.y() } -> std::convertible_to<const double*>;
  { b.z() } -> std::convertible_to<const double*>;
  { b.nx() } -> std::same_as<int32_t>;
  { b.ny() } -> std::same_as<int32_t>;
  { b.nz() } -> std::same_as<int32_t>;
  // 可选 kPeriodic() -> bool（存在则启用周期语义）
};

template <BlockLike BlockLikeT>
QualityReport qualityReport(const BlockLikeT& block,
                            const int32_t* neighborLink = nullptr);
}
```

---

## 6. L0 io（core/io/）

### 6.1 writer.hpp — Writer 接口 + registry + MeshView 契约（**冻结**）

**MeshView 数据契约（冻结）**：
```cpp
namespace revmesh::io {
struct MeshView {
  const double* x = nullptr;  // [m] SoA 节点 X，nodeCount 项
  const double* y = nullptr;
  const double* z = nullptr;
  int32_t ni = 0;             // i（轴向）节点数
  int32_t nj = 0;             // j（径向）节点数
  int32_t nk = 0;             // k（周向）节点数
  bool kPeriodic = false;     // k=nk-1 平面 wrap 到 k=0

  constexpr int64_t nodeCount() const noexcept;   // ni*nj*nk
  constexpr int32_t cellExtentK() const noexcept; // 周期=nk，否则 nk-1
  constexpr int64_t cellCount() const noexcept;   // (ni-1)(nj-1)·cellExtentK
  constexpr bool valid() const noexcept;          // 指针非空且 extents 合法
};
}
```
**存储布局（冻结）**：节点 (i,j,k) → flat = i + ni·j + (ni·nj)·k
（i 最快；k 为周向维）。**单元角点 c（0..7）**：xi = c&1，
eta = (c>>1)&1，zeta = (c>>2)&1（VTK/Fluent 六面体面扫掠序）→
节点 (i+xi, j+eta, k+zeta)，kPeriodic 时 k+1 平面按 nk 取模
（wrap 单元跨节点 nk-1 → 0；k 向单元数周期时 = nk）。

**ZoneType / ZoneConfig / WriterStats（冻结）**：
```cpp
enum class ZoneType : std::uint8_t {
  kInterior = 0, kInlet, kOutlet, kWall, kFarField,
};
struct ZoneConfig {
  ZoneType iMinFace = ZoneType::kWall;
  ZoneType iMaxFace = ZoneType::kFarField;
  ZoneType jMinFace = ZoneType::kWall;
  ZoneType jMaxFace = ZoneType::kFarField;
  ZoneType kMinFace = ZoneType::kWall;   // 仅开放网格
  ZoneType kMaxFace = ZoneType::kWall;   // 仅开放网格
};
struct WriterStats {
  int64_t nodeCount = 0; int64_t cellCount = 0;
  int64_t faceCount = 0;      // 仅 msh
  int64_t boundaryFaceCount = 0;
};
// 逻辑六面中哪个面是什么边界类型由调用方 ZoneConfig 指派（S6.1）；
// kPeriodic 时 k 面不是边界（wrap 为 interior），kMin/kMax 被忽略。
```

**io::Status（冻结）**：
```cpp
enum class Status {
  kOk = 0, kCannotOpen, kWriteFailed, kInvalidMeshView,
};
inline const char* statusName(Status) noexcept;
```

**Writer 接口与 registry（冻结）**：
```cpp
class Writer {
public:
  virtual ~Writer() = default;
  virtual Status write(const char* path, const MeshView& mesh,
                       const ZoneConfig& zones, WriterStats* stats) = 0;
  virtual const char* name() const noexcept = 0;
};
// 纯函数式 writer（§4.1 规则 4）；普通虚接口（§4.2 无 CRTP）。

bool registerMshWriterImpl();   // 每 TU 内建注册钩子（静态库链接拉入）
bool registerVtuWriterImpl();

class WriterRegistry {
public:
  using Factory = std::function<std::unique_ptr<Writer>()>;
  static void registerWriter(const char* format, Factory factory);
  static std::unique_ptr<Writer> createWriter(const char* format);
  static bool hasWriter(const char* format);
};
// registry 名称："msh"、"vtu"（M1 两实现即 registry，§4.3）。
```

### 6.2 具体 writer（冻结）

```cpp
class MshWriter final : public Writer { /* registry 名 "msh" */
  Status write(const char* path, const MeshView&,
               const ZoneConfig&, WriterStats*) override;
  const char* name() const noexcept override;
};
class VtuWriter final : public Writer { /* registry 名 "vtu" */
  Status write(const char* path, const MeshView&,
               const ZoneConfig&, WriterStats*) override;
  const char* name() const noexcept override;
};
```
- **MshWriter**（S6.1）：Fluent ASCII；节点 1-based；面行
  `4 n1 n2 n3 n4 cL cR`（边界面 cR=0）；hex zone 元素类型 4；
  周期 wrap 面为 interior（不发伪边界 zone）；浮点 %.17g 往返精度；
  流式分块 fwrite。
- **VtuWriter**（S6.2）：VTK XML UnstructuredGrid、ASCII inline、
  HEXAHEDRON 单元；M1 不输出边界 zone 标记（CellData 随 M2 到）。

---

## 7. 状态码枚举总表（含 L2 orchestration::Status）

| 枚举 | 层 | 值 |
|---|---|---|
| `topology::Status` | L0 | kOk, kInvalidArgument, kInterfaceNotFound, kBlockNotFound, kNonConformal, kNotAligned |
| `io::Status` | L0 | kOk, kCannotOpen, kWriteFailed, kInvalidMeshView |
| `orchestration::Status` | L2 | kOk, kInvalidConfig, kGenerationFailed, kQualityNotChecked, kQualityFailed, kStageError |

（L2 orchestration::Status 本表抄录仅为对照便利；L2 契约不在本次
冻结范围，M2 起 L2 API 冻结时另行正式化。）

---

## 8. Stage 契约第一部分（block2d / sweep）——**v1.1 冻结（M2 / TP-9）**

**冻结声明（DEVELOPMENT.md §4.3）**：block2d 与 sweep 两 stage 契约自本
TP（TP-9 / M2 退出）起冻结；此后任何签名或语义变更必须走 RFC（文档
修订：版本号 + 变更记录先行）。契约自
`core/stages/block2d.hpp` / `core/stages/sweep.hpp` 现状提炼，签名以本
文件抄录为准。march 契约（第 9 章）已于 v1.2（M4 退出 / TP-14 追补）
冻结。

L1 stage 契约的通用形态（两 stage 一致，冻结）：

- L1 stage 只 include L0 头（§4.1 规则 2）；L1 stage 之间互不 include，
  stage 间数据以**纯数据结构**（plain struct，无 L2 依赖）经 L2 接线传递；
- Status 为**镜像枚举**（`Block2dResult::Status` /
  `SweepResult::Status`：`kOk / kInvalidArgument /
  kGeometryUnsupported`）——L1 不得 include L2 头，L2 wrapper
  （SweepStage）负责把它们映射到 `orchestration::Status`
  （kGeometryUnsupported→kGenerationFailed；其余非 kOk→kInvalidConfig）；
- 函数式入口 `block2dLayout` / `sweepBlock` 与 `runBlock2d` / `runSweep`
  （inline 别名）并存；**永不抛异常**（§4.6.2）。

### 8.1 block2d（core/stages/block2d.hpp，S2.1–S2.3）

```cpp
namespace revmesh::stages {
struct Block2dInput {
  explicit Block2dInput(profile::Profile prof);
  profile::Profile profile;   // 内边界（回转体表面）
  double rFar = 20.0;         // 远场半径 [m]（S2.1）
  double h1 = 1e-4;           // 近壁首层径向厚 [m]（S2.2）
  std::size_t nRadial = 32;   // 径向区间数 N_j（S7）
  double hTarget = 0.25;      // 轴向站位间距目标 [m]（S1.1）
};

struct Block2dResult {
  enum class Status { kOk = 0, kInvalidArgument, kGeometryUnsupported };
  std::vector<double> rNodes;      // 径向节点 r_j：r_0 = profile 最大半径，
                                   // r_{N_j} = rFar（精确）。[m]
  std::vector<double> zStations;   // 轴向站位：严格递增，端点 = profile
                                  // z 域端点；拐点 z 强制对齐（S2.3）。[m]
  std::vector<double> cornerZ;     // 被强制并入的拐点 z（无拐点为空）。[m]
  double growthRate = 1.0;         // 径向分布解得的增长率（均匀支 = 1）。无量纲
  bool radialUniform = false;     // h1*N_j >= H 时退化均匀支。
  Status status = Status::kInvalidArgument;
};

Block2dResult block2dLayout(const Block2dInput& in);
inline Block2dResult runBlock2d(const Block2dInput& in);
}
```

语义（从现状提炼，冻结）：
- **kOk 后置条件**：`rNodes.size() == nRadial + 1` 且严格递增、back()
  == rFar **精确**；`zStations` 严格递增且端点为 profile z 域端点；
  每个 profile 拐点 z 在 `zStations` 中出现（容差 1e-12·scale，S2.3）。
- **refine 插值口径**：轴向站位表的 z 映射经 `Profile::refine()`
  采样折线完成（L0 无 (segment,t) 反查 API——无 RTTI 类型分派的
  设计选择，§4.6.2）；站位 = 均匀 hTarget 网格 + 强制插入的拐点 z
  （`kMinStationGap = 1e-9` [m] 容差去重）。拐点 z 取
  `profile.segment(c).start().z`（corners() 返回后段下标 c）。
- **kGeometryUnsupported**：profile z 路径非单调（站位表不可定义），
  或后置校验失败（输出清空）。**kInvalidArgument**：空 profile、
  rFar ≤ 0 / ≤ rMax、h1 ≤ 0、nRadial < 1、hTarget ≤ 0。
- 径向分布由 `math::radialDistribution(h1, H, N_j)`（S2.2 闭式牛顿）
  求解；`radialUniform` 置位时 rNodes 为均匀支。

### 8.2 sweep（core/stages/sweep.hpp，S2.4）

```cpp
namespace revmesh::stages {
struct SweepInput {
  explicit SweepInput(profile::Profile prof);
  profile::Profile profile;
  std::vector<double> rNodes;   // 来自 block2d 布局的绝对半径（仅形状用）
  std::vector<double> zStations;// 严格递增（S2.3 拐点对齐站位表）。[m]
  double rFar = 20.0;           // [m]
  int32_t nTheta = 64;         // 周向节点数 = 周期 K 维节点数。无量纲
  double hSurface = 0.01;      // 表面采样间距（r_s(z) 插值折线）。[m]
};

struct SweepResult {
  enum class Status { kOk = 0, kInvalidArgument, kGeometryUnsupported };
  Status status = Status::kInvalidArgument;
  block::Block block{1, 1, 1, false, false, true};  // 非 kOk = 1³ 哨兵
};

SweepResult sweepBlock(const SweepInput& in);
inline SweepResult runSweep(const SweepInput& in);
}
```

节点公式（S2.4，冻结）：
```
P(i,j,k) = ( r(i,j)·cos(θ_k), r(i,j)·sin(θ_k), z_i )
θ_k = 2π·k / nTheta；   r(i,j) = r_s(z_i) + (rFar − r_s(z_i))·s_j
s_j = (rNodes[j] − rNodes[0]) / (rNodes.back() − rNodes[0])
```
- **r_s(z) 插值精度口径**：L0 `Profile` 无 z→r 闭式反查（refine 折线
  摩擦点），sweep 以 `hSurface` 采样折线 + z 索引**线性插值**求
  r_s(z)。直线段 profile（F1/F2）**精确**；圆弧 O(hSurface²)——调用方
  按精度目标选 hSurface（体积正确性 <1e-6 的主导项，TP-8 DoD ③）。
  采样折线按 z 排序并去重（联合点重样，容差 1e-12·scale）。
- **chord 体积口径**：周向 θ 线性、单元三线性，故网格体积 = 
  chordFactor·(π·rFar²·Z − V_polyline)，chordFactor =
  nTheta·sin(2π/nTheta)/(2π) = 1 − dθ²/6 + O(dθ⁴)——θ 弦亏是
  **几何离散项**，正确性断言先除以它再对 1e-6（tests/test_sweep.cpp
  ACCURACY NOTE 为规范推导）。
- **kOk 后置条件**：block extents = (zStations.size(),
  rNodes.size(), nTheta) 且 K 周期；cellCount ==
  (ni−1)·(nj−1)·nTheta（周期维 k 单元数 = nk，含 wrap 单元，与
  API §5.2 kPeriodic 语义一致）；j = nj−1 节点**精确**落在
  r = rFar 柱面（s_{nj−1} = 1.0 显式赋值——rNodes.back() 是否
  等于 rFar 不作前提，归一化仅取形状）；节点填充循环零分配（§4.6.3.5）。
- **kInvalidArgument**：空 profile、hSurface ≤ 0、rFar ≤ 0、
  nTheta < 3、rNodes/zStations 不足 2 项或非严格递增（rNodes 还须
  back() > front()）。
- s_j 归一化仅用 rNodes **形状**：rNodes[0] 无须等于各站位表面半径——
  sweep 在每个站位以 r_s(z_i) 重新锚定内边界。

### 8.3 L2 接线模式（SweepStage，core/orchestration/sweep_stage.hpp）

Config 字段到两 stage 输入的映射（冻结）：

| Config 字段 | 去向 |
|---|---|
| `geometry.profile.lines/arcs` | Block2dInput.profile 与 SweepInput.profile（各自构造） |
| `geometry.profile.scale`（0 哨兵） | Profile scale；0 = 取 rOut 派生 |
| `geometry.rOut` | rFar（两处一致） |
| `geometry.profile.h1` | Block2dInput.h1 |
| `geometry.profile.hTarget` | Block2dInput.hTarget |
| `geometry.profile.hSurface` | SweepInput.hSurface |
| `resolution.nRadial` | Block2dInput.nRadial |
| `resolution.nTheta` | SweepInput.nTheta |
| `resolution.nAxial` | **不用**——轴向节点数由 block2d 站位表决定（hTarget + z 域 + 拐点强制对齐） |

Block2dResult → SweepInput 为**纯字段拷贝**（rNodes/zStations/rFar），
L2 是 stage 间数据契约的指定落点（§4.1 规则 2）。Status 映射：
`profile.enabled == false` 时 SweepStage 返回 kStageError（管线组装
错误，非用户数据错误——显式，无静默降级）；镜像枚举到
orchestration::Status 的映射见本章开头。成功后 BlockSet 持一块
K 周期 block，`metrics.nodeCount/cellCount` 为该 block 计数；
`layout()` 暴露最近一次成功的 block2d 结果（测试/遥测用）。

## 9. Stage 契约第二部分（march）——**v1.2 冻结（M4 退出 / TP-14 追补）**

**冻结声明（DEVELOPMENT.md §4.3）**：march stage 契约自本版
（v1.2 / M4 退出后的正式补冻）起冻结；此后任何签名或语义变更必须走
RFC（文档修订：版本号 + 变更记录先行，DEVELOPMENT.md §4.3）。契约自
`core/stages/march.hpp` / `core/stages/march.cpp` 现状提炼，签名以本
文件抄录为准；与头文件不一致时以先修订本文件、再改代码的顺序闭环。

通用形态与第 8 章一致：只 include L0 头（block/math，§4.1 规则 2）；
stage 间数据以纯数据结构经 L2 接线传递；Status 为**镜像枚举**
（`MarchResult::Status`）——L1 不 include L2 头，L2 wrapper 负责
映射到 `orchestration::Status`（kMarchFallback→kGenerationFailed；
kInvalidArgument→kInvalidConfig）；**永不抛异常**（§4.6.2）。

### 9.1 march（core/stages/march.hpp，S4.1–S4.3）

```cpp
namespace revmesh::stages {
struct MarchInput {
  // 表面节点坐标，Block flat 布局（i*nj*nk + j*nk + k，k 最快）。
  // 仅使用 j=0 平面（物面）：调用方传入完整 block 的坐标数组，
  // stage 读取全部 (i, 0, k) 节点。[m] SoA 数组，长度 ni*nj*nk
  //（nj 为源 block 的径向维）。
  const double* surfX = nullptr;
  const double* surfY = nullptr;
  const double* surfZ = nullptr;
  int32_t ni = 0;   // 源 block 网格数（i = 轴向）
  int32_t nj = 0;   // 仅需 nj>=1（只提取 j=0 平面）
  int32_t nk = 0;   // 周向（周期）
  double h1 = 1e-4;          // 首层步长 [m]（S7 默认 1e-4，调用方按 Config 设置）
  double growthRate = 1.2;   // 增长率 [无量纲]（S7 默认 1.2）
  int32_t nLayers = 32;      // 推进层数 = 输出 block 的 nj [无量纲]
  double smoothEps = 0.2;    // 体积平滑系数 ε（S4.1，pyHyp 默认 0.2）[无量纲]
  double jacobianThreshold = 0.05;  // Jacobian 退化阈值（S4.2）[无量纲]
  double maxStepCap = 0.0;   // 步长上限 [m]；0 = 自动（0.5×局部表面间距）
};

struct MarchResult {
  enum class Status {
    kOk = 0,
    kInvalidArgument,
    kMarchFallback,   // S4.2：3 次重试后 Jacobian 仍退化（§9 DAG 触发）
  };

  Status status = Status::kInvalidArgument;
  block::Block block{1, 1, 1, false, false, true};  // kInvalidArgument = 1³ 哨兵；
                                                    // kMarchFallback = 实际 block（见下）
  int32_t stepsCompleted = 0;   // 成功完成的层数（fallback 时可 < nLayers）
};

MarchResult marchBlock(const MarchInput& in);
}
```

语义（从现状提炼，冻结）：

- **域特化（S4.3，2D 推进 + 周向结构继承）**：推进在 (r, z) 子午
  半平面内进行——每个 (i, k) 表面列沿外法向独立推进，周向下标 k 由
  结构继承携带（θ 不变，节点保持源平面的 cosθ/sinθ 分量比例）。
  "3D 双曲系统"由此降维为 2D——这是保证全六面体网格的域特化设计。
  表面 (r, z) 折线取自 j=0 平面 k=0 列（θ=0 → y=0，r = √(x²+y²)）。
- **推进算法（S4.1–S4.2）**：步 s 的步长 ds = h1·g^s，上限
  min(ds, 0.5×局部表面最小间距)；maxStepCap > 0 时再取
  min(ds, maxStepCap)。新层节点沿 2D 表面外法向（中心差分切向
  旋转 -90°，保证 nr ≥ 0；退化切向时法向取径向向外单位向量）推进。
  随后施加显式梯形体积平滑滤波（沿 i 向，仅内点，边界固定）：
  x_i += ε·(x_{i+1} − 2x_i + x_{i−1})。
- **归一化 Jacobian 口径（TP-14 集成验收关键设计决策，冻结）**：
  层间单元的退化判据是**归一化 min/mean 比**——对层 s..s+1 的新生
  单元逐个取角点 0 的三棱 |det|（bit 序角点编号，§5.1 约定；k 向
  周期 wrap：k+1 按 nk 取模），返回 min/mean。理由（march.cpp
  实现注释）：原始 det 随单元体积缩放，固定阈值 0.05 会误杀
  小而形状良好的单元；归一化比在均匀层为 1.0、退化单元 →0。
  这与 L0 `quality::jacobianMin`（§5.3，min_l|J_l|/mean_l|J_l|）
  同口径（角点取法为 0 号角点子集，非 8 角点全扫——推进内联校验的
  计算量取舍，最终质量仍由 L0 quality stage 全量把关）。
  min_J < jacobianThreshold → 步长减半重试，≤3 次。
- **kMarchFallback 的 §9 DAG 触发语义（冻结）**：3 次重试后仍
  min_J < 阈值 → Status = kMarchFallback，stepsCompleted = 已完成
  层数 s，剩余层（j = s+1..nj−1）以最后良好层复制填充（不残留
  垃圾数据——§4.4 无静默降级：fallback 是显式可观测状态，调用方
  据此触发管线 DAG 分支，如改用 sweep 生成该块或报错终止；
  L2 映射 kMarchFallback→orchestration::kGenerationFailed）。
  复制填充层仅保证数据确定性，**不**视为有效推进层。
- **kInvalidArgument**：surfX/Y/Z 任一为空、ni < 2、nk < 3、
  h1 ≤ 0、growthRate ≤ 0、nLayers < 1（nj ≥ 1 不单独校验——
  只读 j=0 平面）。结果为 1³ 哨兵 block。
- **kOk 后置条件**：block extents = (ni, nLayers+1, nk) 且 K 周期；
  j = 0 平面**逐节点精确**等于源 block j=0 平面（表面复制，坐标
  位级一致）；j = 1..nLayers 为逐层推进结果；stepsCompleted ==
  nLayers；cellCount == (ni−1)·nLayers·nk（周期维 k 单元数 = nk，
  含 wrap 单元，与 API §5.2 kPeriodic 语义一致）；每步 min_J ≥
  jacobianThreshold；节点填充循环零分配（一次性构造 Block，
  §4.6.3.5）。

---

## 附录：变更记录

### v1.2（2026-12-02，M4 退出 / TP-14 追补：march 冻结）

| # | 变更 | 来源 |
|---|---|---|
| 1 | 第 9 章 stage 契约第二批冻结：march（MarchInput/MarchResult 签名与语义、kMarchFallback 的 §9 DAG 触发语义、归一化 Jacobian min/mean 口径、2D 推进+周向结构继承域特化、kOk 后置条件） | DEVELOPMENT §4.3（M4 退出冻 march——本批为正式补冻）/ §9 M4 |
| 2 | 占位声明移除：L0 + 两批 stage 契约全部冻结，无剩余占位章节 | — |
| 3 | 文档头版本升 v1.2；冻结范围声明（§0）同步；§8 冻结声明的 march 待冻字样更新 | — |

### v1.1（2026-12-01，TP-9 / M2 退出）

| # | 变更 | 来源 |
|---|---|---|
| 1 | 第 8 章 stage 契约第一批冻结：block2d（Block2dInput/Block2dResult/Status 语义、refine 插值口径）与 sweep（SweepInput/SweepResult、r_s(z) 线性插值精度口径、chord 体积口径） | DEVELOPMENT §4.3（M2 退出冻第一批）/ §8 M2 |
| 2 | L2 接线模式说明：SweepStage 的 Config 字段映射表（nAxial 显式不用） | IMPLEMENTATION_PLAN TP-9 DoD ③ |
| 3 | 冻结声明与 march 占位保留（第 9 章仍待 M4 / TP-14 冻结） | DEVELOPMENT §4.3 |
| 4 | 文档头版本升 v1.1；冻结范围声明（§0）同步 | — |

### v1.0（2026-12-01，TP-6 / M1 退出）

| # | 变更 | 来源 |
|---|---|---|
| 1 | 首版：L0 六模块契约冻结（math/profile/block/topology/quality/io），棱/角/面编号约定抄录为规范正文，quality/io 存储契约与两布局关系声明，stage 契约 M2/M4 占位 | TP-6 / DEVELOPMENT §4.3 |
