// RevMesh L0/quality — single-cell quality metrics (SPEC_ALGORITHMS.md S5).
//
// API-contract note (file-boundary constraint): these functions are pure and
// take raw node coordinates (8 nodes, corner order from edge_numbering.hpp).
// They deliberately do NOT include core/block (TP-2, in parallel development)
// — the Block adapter layer is written in a later TP. Batch entry points live
// in reduce.hpp (pointer+sizes, or a BlockLike template concept).
//
// Numerical discipline (DEVELOPMENT.md §4.6.3): acos inputs clamped to
// [-1,1]; every division guarded; no floating-point ==/!=; constants carry
// unit annotations. The local comparison helpers used by tests live in the
// test file; a shared nearly_equal will be unified into core/math
// (core/math/nearly_equal.hpp is TP-1, in flight — not referenced here).
#pragma once

#include <cstdint>

#include "core/quality/edge_numbering.hpp"
#include "core/quality/report.hpp"

namespace revmesh {
namespace quality {

/// Half of pi, [rad], dimensionless constant for angle normalization.
inline constexpr double kHalfPi = 1.57079632679489661923; // [rad]
/// Mean-Jacobian magnitude below which a cell is treated as degenerate
/// (dimensionless; guard for the normalization division).
inline constexpr double kMinMeanJacobian = 1e-300; // dimensionless
/// Squared-length guard for edge vectors, [L^2] in user length units.
inline constexpr double kMinSqNorm = 1e-300; // [L^2]
/// Volume guard, [L^3] in user length units (non-positive => degenerate).
inline constexpr double kMinVolume = 0.0; // [L^3]
/// Sentinel ratio returned by volumeSmoothness for degenerate inputs
/// (dimensionless).
inline constexpr double kDegenerateRatio = 1e300; // dimensionless

/// \brief Normalized minimum corner Jacobian (SPEC S5).
/// \param x node x-coordinates, 8 entries [L], corner order of
/// edge_numbering.hpp
/// \param y node y-coordinates, 8 entries [L]
/// \param z node z-coordinates, 8 entries [L]
/// \returns min_l J_l / mean_l(J_l), dimensionless; 1 = perfect cube
/// \note J_l = det[a_i, a_j, a_k] where a_i/a_j/a_k are the three cell
/// edges passing through corner l, each oriented in the +local axis
/// direction (the trilinear Jacobian columns at that corner) — see
/// edge_numbering.hpp for the frozen convention.
/// \note If |mean J| <= kMinMeanJacobian the cell is degenerate and 0 is
/// reported (worst score, no silent pass-through).
double jacobianMin(const double x[8], const double y[8], const double z[8]);

/// \brief Maximum equiangular skewness, Fluent-equivalent (SPEC S5).
/// \param x node x-coordinates, 8 entries [L]
/// \param y node y-coordinates, 8 entries [L]
/// \param z node z-coordinates, 8 entries [L]
/// \returns max over the 24 face-corner interior angles theta of
/// |theta - pi/2| / (pi/2), dimensionless, in [0, 1]; 0 = perfect
/// \note Angles are computed between the three edges emanating from each
/// corner; acos inputs are clamped to [-1,1] (§4.6.3). A zero-length edge
/// contributes the worst deviation 1 (degenerate cell, no silent pass).
double skewnessMax(const double x[8], const double y[8], const double z[8]);

/// \brief Cell volume via the exact closed form for a trilinear hexahedron
/// (SPEC S5, "8-point Gauss" option).
/// \param x node x-coordinates, 8 entries [L]
/// \param y node y-coordinates, 8 entries [L]
/// \param z node z-coordinates, 8 entries [L]
/// \returns signed volume, [L^3]; negative means an inverted cell
/// \note det(J) of the trilinear map is degree <= 2 per local variable, so
/// a 2x2x2 Gauss-Legendre product rule (8 points) integrates it exactly —
/// this is the closed-form, no approximation beyond floating-point rounding.
double cellVolume(const double x[8], const double y[8], const double z[8]);

/// \brief Arithmetic center of the 8 nodes.
/// \param x node x-coordinates, 8 entries [L]
/// \param y node y-coordinates, 8 entries [L]
/// \param z node z-coordinates, 8 entries [L]
/// \param out output center coordinates, 3 entries [L]
void cellCenter(const double x[8], const double y[8], const double z[8],
               double out[3]);

/// \brief Outward unit normal of one face.
/// \param x node x-coordinates, 8 entries [L]
/// \param y node y-coordinates, 8 entries [L]
/// \param z node z-coordinates, 8 entries [L]
/// \param faceIndex face in [0, 5], ordering of kFaces (i0, i1, j0, j1, k0, k1)
/// \param out unit outward normal, 3 entries, dimensionless direction
/// \note Area-weighted normal of the (generally warped) quad; zero-area
/// faces produce a zero vector (caller-guarded).
void faceNormal(const double x[8], const double y[8], const double z[8],
               int32_t faceIndex, double out[3]);

/// \brief Face orthogonality against one neighbor (SPEC S5).
/// \param x node x-coordinates, 8 entries [L]
/// \param y node y-coordinates, 8 entries [L]
/// \param z node z-coordinates, 8 entries [L]
/// \param faceIndex face in [0, 5] whose outward normal is used
/// \param neighborCenter center of the adjacent cell, 3 entries [L]
/// \returns cos of the angle between the outward face normal and the
/// connector (neighbor center - own center), dimensionless, clamped to
/// [-1, 1]; 1 = perfectly orthogonal
/// \note Coincident centers (connector norm <= kMinSqNorm) report 0
/// (undefined, not silently perfect).
double faceOrthogonality(const double x[8], const double y[8],
                         const double z[8], int32_t faceIndex,
                         const double neighborCenter[3]);

/// Min/median first-layer statistics, [L] user length units.
struct FirstLayerStats {
  double min;    ///< smallest node-to-node distance, [L]
  double median; ///< median node-to-node distance, [L]
};

/// \brief First-layer thickness between two node columns j and j+1 (SPEC S5).
/// \param x0,y0,z0 coordinates of column j nodes [L], count entries each
/// \param x1,y1,z1 coordinates of column j+1 nodes [L], same count
/// \param nodeCount number of node pairs, dimensionless
/// \returns FirstLayerStats over the per-node pair distances
/// \pre nodeCount >= 1; all pointers valid for nodeCount entries
/// \note Single-cell metrics cannot express this — it is a separate
/// column-level API by design (batch layer composes it).
/// \note Allocates one scratch buffer per call (O(1) calls per report; the
/// per-cell hot loops remain allocation-free).
FirstLayerStats firstLayerThickness(const double* x0, const double* y0,
                                    const double* z0, const double* x1,
                                    const double* y1, const double* z1,
                                    int32_t nodeCount);

/// \brief Two-cell volume smoothness (SPEC S5).
/// \param volumeA volume of cell A, [L^3]
/// \param volumeB volume of cell B, [L^3]
/// \returns max(volumeA/volumeB, volumeB/volumeA), dimensionless, >= 1
/// \pre volumeA > 0 and volumeB > 0
/// \note Non-positive input reports the kDegenerateRatio sentinel instead
/// of a division by zero (§4.6.3 denominator guard).
double volumeSmoothness(double volumeA, double volumeB);

/// \brief Batch quality report over an SoA hexahedral node grid
/// (raw-array core of reduce.hpp's qualityReport; defined in metrics.cpp
/// to keep the TP-3 file list fixed). Storage contract and parameters are
/// documented on the wrapper in core/quality/reduce.hpp.
/// \param x node x-coordinates [L], nx*ny*nz entries, i-major then j then k
/// \param y node y-coordinates [L]
/// \param z node z-coordinates [L]
/// \param nx node count along i (local xi), dimensionless, >= 2
/// \param ny node count along j (local eta), dimensionless, >= 2
/// \param nz node count along k (local zeta), dimensionless, >= 2
/// \param neighborLink optional array of cellCount entries: flat neighbor
/// cell index across each cell's i+ face (-1 = none); may be null
/// \returns QualityReport with deterministic serial-reduced aggregates
/// \pre x, y, z valid for nx*ny*nz entries
QualityReport qualityReport(const double* x, const double* y,
                           const double* z, int32_t nx, int32_t ny,
                           int32_t nz, const int32_t* neighborLink);

} // namespace quality
} // namespace revmesh
