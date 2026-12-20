// CamClip 1.1. SPDX-License-Identifier: MIT
//
// Internal to ramp3 and its tests: the united bounds of a path cut.

#ifndef CAMCLIP_SRC_RAMP3_BOUNDS3_H
#define CAMCLIP_SRC_RAMP3_BOUNDS3_H

#include "camclip/layered_solid.h"

namespace camclip {
namespace detail3 {

// For the tests (per thread): where cutPathBounded leaves the unions of the inner and of the outer
// bounds of its moves; null (the default): nowhere.
struct PathBoundsForTest {
    LayeredSolid inner, outer;
};
void setPathBoundsForTest(PathBoundsForTest* sink) noexcept;

} // namespace detail3
} // namespace camclip

#endif
