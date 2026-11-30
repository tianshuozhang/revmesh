// TP-1 dummy TU: core/math and core/profile are header-only for now; this
// translation unit only pulls the headers in for self-contained compilation
// checks (DEVELOPMENT.md §4.6.6) and keeps the kernel library non-empty.
#include "core/math/kahan.hpp"
#include "core/math/nearly_equal.hpp"
#include "core/math/quadrature.hpp"
#include "core/profile/profile.hpp"
#include "core/profile/segment.hpp"
#include "core/profile/volume.hpp"

namespace revmesh::profile {
// Intentionally empty; header-only module compile check TU.
} // namespace revmesh::profile
