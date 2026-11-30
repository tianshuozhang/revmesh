// RevMesh L0/quality — frozen edge / corner / face numbering convention.
//
// This table is the numbering convention to be frozen in docs/API_CONTRACTS.md
// (TP-6). All quality metrics operate on these indices; any change here is an
// RFC-level contract change (DEVELOPMENT.md §4.3).
//
// Corner local coordinates (the single source of truth for this module):
//   corner n in [0,7]:  xi = n & 1, eta = (n >> 1) & 1, zeta = (n >> 2) & 1
// i.e. corner bit 0 = local xi (i-direction), bit 1 = local eta (j-direction),
// bit 2 = local zeta (k-direction). Reference cube [0,1]^3:
//   0=(0,0,0) 1=(1,0,0) 2=(0,1,0) 3=(1,1,0)
//   4=(0,0,1) 5=(1,0,1) 6=(0,1,1) 7=(1,1,1)
#pragma once

#include <cstdint>

namespace revmesh {
namespace quality {

/// Number of hexahedron corners (dimensionless).
inline constexpr int32_t kCornerCount = 8;
/// Number of hexahedron edges (dimensionless).
inline constexpr int32_t kEdgeCount = 12;
/// Number of hexahedron faces (dimensionless).
inline constexpr int32_t kFaceCount = 6;

/// \brief Edge table, SPEC S5: first 4 edges i-direction, then 4 j-direction,
/// then 4 k-direction. Edge l = {kEdges[l][0], kEdges[l][1]}.
/// \note Edges are undirected for the skewness metric; direction is implied by
/// the lower-index node for Jacobian edge vectors (see kCornerI/J/K).
inline constexpr int32_t kEdges[kEdgeCount][2] = {
    // i-direction (local xi varies, 4 edges)
    {0, 1}, {2, 3}, {4, 5}, {6, 7},
    // j-direction (local eta varies, 4 edges)
    {0, 2}, {1, 3}, {4, 6}, {5, 7},
    // k-direction (local zeta varies, 4 edges)
    {0, 4}, {1, 5}, {2, 6}, {3, 7},
};

/// \brief For corner c, the corner reached by flipping local xi (i-direction
/// Jacobian edge emanates c -> kCornerI[c]). Dimensionless indices.
inline constexpr int32_t kCornerI[kCornerCount] = {1, 0, 3, 2, 5, 4, 7, 6};
/// \brief For corner c, the corner reached by flipping local eta.
inline constexpr int32_t kCornerJ[kCornerCount] = {2, 3, 0, 1, 6, 7, 4, 5};
/// \brief For corner c, the corner reached by flipping local zeta.
inline constexpr int32_t kCornerK[kCornerCount] = {4, 5, 6, 7, 0, 1, 2, 3};

/// \brief Face table: 6 faces, outward-oriented node quadruples
/// (right-hand rule gives the outward normal on the reference cube).
/// Face order: {i=0, i=1, j=0, j=1, k=0, k=1}.
/// \note For the divergence-theorem volume each quad is triangulated as
/// (n0,n1,n2) + (n0,n2,n3) — the numbering below is chosen so that this
/// triangulation is outward-consistent (verified on the unit cube: V=1).
inline constexpr int32_t kFaces[kFaceCount][4] = {
    {0, 4, 6, 2}, // i=0 face (outward -i)
    {1, 3, 7, 5}, // i=1 face (outward +i)
    {0, 1, 5, 4}, // j=0 face (outward -j)
    {2, 6, 7, 3}, // j=1 face (outward +j)
    {0, 2, 3, 1}, // k=0 face (outward -k)
    {4, 5, 7, 6}, // k=1 face (outward +k)
};

/// \brief SoA node-grid index convention used by the batch layer
/// (reduce.hpp): node (i,j,k) of an ni x nj x nk node grid is stored at
/// flat index i + ni * j + (ni * nj) * k. Dimensionless.
/// \note This is the storage contract quality assumes for raw-pointer batch
/// entry points; the BlockLike adapter (later TP, integration) is responsible
/// for presenting Block storage in this layout.

} // namespace quality
} // namespace revmesh
