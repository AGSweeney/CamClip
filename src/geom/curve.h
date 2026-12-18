// CamClip v1. SPDX-License-Identifier: MIT
//
// Supporting curves in the curvature form: an anchor a, the unit tangent
// t there, and the signed curvature k (0 for a line, +1/r counter-clockwise, -1/r clockwise).
// The type itself is part of the arrangement contract (arr/arrangement.h).
//
// With n the left normal of t and d = p - a,
//
//     f = k |d|^2 / 2 - d.n          sd(p) = 2 f / (1 + sqrt(1 + 2 k f))
//
// is the signed distance of p from the whole line or circle, positive on the right of its
// direction. 1 + 2 k f is (|p - centre| / r)^2. Every quantity is of the size of the work,
// whatever the radius. All positions along a curve are arc lengths from the anchor, positive
// in the direction of the curve.
#pragma once

#include <cstdint>

#include "arr/arrangement.h"
#include "geom/arcmath.h"

namespace camclip {
namespace detail {

// The curve of the segment from a to b with the given bulge: anchor a, no base, no source.
// a and b differ. Made without trigonometric functions.
Curve makeCurve(Point a, Point b, double bulge);
// A line through a with the unit tangent t.
Curve makeLine(Point a, Point unitTangent);

// Signed distance from the curve's own geometry (a, t, k); base and off are not looked at.
double sd(const Curve& curve, Point p);
// Signed distance of curve id in the table: sd of its base minus its offset if it has a base
// (4.2: concentric by definition), its own geometry otherwise.
double sd(const Curve* curves, std::int32_t id, Point p);

// The unit gradient of sd at p: the direction in which sd grows fastest. False (and (0, 0))
// at the centre of a circle, where every direction is one.
bool   sdGradient(const Curve& curve, Point p, Point& gradient);
// The nearest point of the whole line or circle. At the centre of a circle: the anchor.
Point  projectOn(const Curve& curve, Point p);
// Arc length from the anchor to the projection of p, in (-pi r, pi r] for a circle.
double paramOf(const Curve& curve, Point p);
// The point at arc length s from the anchor, and the unit tangent there.
Point  pointAtParam(const Curve& curve, double s, Point* tangent = nullptr);

// The curve at the signed distance D to the right of base (sd_base = D on it): the same
// tangent, the anchor moved by D, curvature k / (1 + k D), the same centre. base and off of
// the result are set to baseId and D. False if the offset passes the centre of the base
// (1 + k D <= 0): there is no such curve.
bool   offsetCurve(const Curve& base, std::int32_t baseId, double D, Curve& out);

} // namespace detail
} // namespace camclip
