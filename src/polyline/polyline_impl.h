// CamClip v1. SPDX-License-Identifier: MIT
//
// Shared by fitArcs, simplify and tidy:
// the acceptance tests that decide whether a vertex is within a tolerance of a chord or an arc,
// with the rounding of the test on the safe side, so that an accepted replacement is within the
// caller's tolerance of the exact input, not only of the computed one.
#pragma once

#include <cmath>

#include "camclip/types.h"
#include "geom/arcmath.h"

namespace camclip {
namespace detail {

// Whether the exact distance from v to the segment [a, b] is at most tol. The distance is
// formed in the frame of a (every product of the size of the span, not of the coordinates):
// for a vertex beside the segment |cross(b - a, v - a)| / |b - a|, past an end the distance to
// that end. Each of the at most four roundings of v - a, b - a and the products errs by at most
// 2^-53 of |v - a| |b - a|, so the computed distance errs by under 2^-48 (|v - a| + |b - a|);
// that bound is added before the comparison. tol = 0 is decided exactly: v on the segment.
// a == b: the distance to the point a.
bool withinSegment(Point a, Point b, Point v, double tol);

// The computed distance from v to [a, b] (the value withinSegment compares, without its
// margin), for choosing the vertex at which a span is split.
double segmentDistance(Point a, Point b, Point v);

// The margin of withinSegment for the vertex v: what it adds to the computed distance.
double segmentMargin(Point a, Point b, Point v);

} // namespace detail
} // namespace camclip
