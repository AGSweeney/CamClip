// CamClip v1. SPDX-License-Identifier: MIT
//
// Distances between primitives in closed form: a point and a segment,
// two segments. A segment is a line or an arc of any sweep under a full turn (Seg in
// arcmath.h). No tolerance is used: the results are the distances of the stored geometry, to
// rounding. A point against a segment and a line against an arc are worked from the curvature
// form and are exact to the last places of the coordinates, whatever the radius; two arcs are
// compared through their centres while the larger radius is at most 2^12 times the size of
// the pair (exact to the last places of that radius), and in the curvature form along the
// arc of the smaller radius above that (exact to the last places of the pair).
// Two segments are taken in a fixed order (so that A, B and B, A give the same bits)
// and compared in the frame of the pair (moved to one of their ends), so the gap is exact to
// the size of the work wherever the drawing sits; an arc over half a turn is split into its
// halves at an apex placed from its stored ends, not from its moved ends;
// sizes beyond the doubles (a chord or a radius above DBL_MAX between finite
// coordinates) are scaled by a power of two first.
#pragma once

#include "geom/arcmath.h"

namespace camclip {
namespace detail {

struct Closest {
    Point  p;              // the nearest point of the segment
    double dist = 0.0;     // its distance from the query point
    double t = 0.0;        // its position, 0 .. 1 along the segment by arc length
};

// The nearest point of the segment from a to b. Among equally near points (the centre of an
// arc) the one with the smallest t is returned.
Closest closestOnSeg(Point a, Point b, double bulge, Point p);
inline Closest closestOnSeg(const Seg& s, Point p) { return closestOnSeg(s.a, s.b, s.bulge, p); }
double  distPointSeg(Point a, Point b, double bulge, Point p);

// The smallest distance between a point of A and a point of B; 0 if they cross or touch. It
// is the smallest of: an end of one against the other, and the pairs of interior points whose
// connecting line is normal to both (for a line and an arc: on the normal of the line through
// the centre; for two arcs: on the line of the two centres).
double  distSegSeg(const Seg& A, const Seg& B);

} // namespace detail
} // namespace camclip
