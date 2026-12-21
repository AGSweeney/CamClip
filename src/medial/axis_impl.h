// CamClip v1. SPDX-License-Identifier: MIT
//
// Inside the medial axis: for events.cpp and the tests.
#ifndef CAMCLIP_MEDIAL_AXIS_IMPL_H
#define CAMCLIP_MEDIAL_AXIS_IMPL_H

#include "camclip/experimental/medial.h"

namespace camclip {
namespace experimental {

// medialAxis, with every site looked at in every evaluation when indexed is false. The results are the same.
MedialResult medialAxisBy(const Region& region, bool indexed);

// The contact on MedialEdge::a where the clearance is `radius`, between a0 and a1, over which it only falls (falling)
// or only grows.
double placeOfRadius(const Region& region, const MedialComponent& component, int edge, double a0, double a1, double radius,
                     bool falling);

} // namespace experimental
} // namespace camclip

#endif
