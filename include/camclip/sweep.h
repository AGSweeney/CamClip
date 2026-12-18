// CamClip v1. SPDX-License-Identifier: MIT
#pragma once
#include "region.h"

namespace camclip {

// All points covered by shape while its origin moves along path, without rotating: the
// Minkowski sum of the shape and the path. A one-point path gives the translated shape. Every
// result boundary point is within 4 eps of the exact sweep (G3). An empty shape or path gives an
// empty region (Ok); the safe result of a Fallback is the path's box grown by the shape's radius
// about its origin plus 4 eps, with round corners.
Region sweep(const Region& shape, const Path& path,
             const Options& opt = Options(), Report* report = nullptr);

} // namespace camclip
