// CamClip v1. SPDX-License-Identifier: MIT
//
// Inside the search for the largest inscribed circle (disk.cpp), for its tests.
#pragma once

#include "camclip/region.h"

namespace camclip {
namespace experimental {

// The upper bound of the clearance over one cell: the box with this centre and these half sides, in the
// component with this outer contour. Only the mean of majorants (bound 2 of disk.cpp), without the Lipschitz
// bound; infinite where the weights were not found.
double cellMeanBound(const Region& region, int outer, Point centre, double hx, double hy);

} // namespace experimental
} // namespace camclip
