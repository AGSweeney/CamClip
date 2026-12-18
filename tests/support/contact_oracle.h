// CamClip v1. SPDX-License-Identifier: MIT
//
// All-pairs contacts by direct formulas in long double, for the tests of the
// contact kernel. It shares no code with the kernel: the curves are taken from the segment definition
// (end points and bulge, section 3.1) and worked from the centre, the rules as
// the kernel header states them are written out again here, and no tolerance other than the
// eps of the case is used.
//
// Every decision of the rules compares a quantity with a threshold. Where the exact quantity
// is within delta of its threshold, the kernel, which works in doubles, may decide the other
// way without being wrong; such a case is marked uncertain and is not compared for its
// structure (its residuals still are).
#pragma once

#include <cstdint>

#include "camclip/types.h"

namespace camclip {
namespace test {

using RealL = long double;

struct RefCurve {
    bool  arc = false;
    RealL ax = 0, ay = 0;     // the start of the segment: parameter 0
    RealL ux = 0, uy = 0;     // lines: unit direction
    RealL cx = 0, cy = 0, r = 0;
    int   dir = 1;            // arcs: +1 counter-clockwise, -1 clockwise
    RealL a0 = 0;             // arcs: angle of the start about the centre
};

// The supporting curve of the segment from a to b with the given bulge (a != b).
RefCurve refCurveOf(Point a, Point b, double bulge);

// Signed distance, positive on the right of the direction of the curve.
RealL refSd(const RefCurve& cv, RealL x, RealL y);
// Arc length from the start to the projection of (x, y), in (-pi r, pi r] for an arc.
RealL refParam(const RefCurve& cv, RealL x, RealL y);
void  refPointAt(const RefCurve& cv, RealL s, RealL& x, RealL& y);
// Unit tangent at the projection of (x, y), in the direction of the curve.
void  refTangent(const RefCurve& cv, RealL x, RealL y, RealL& tx, RealL& ty);
// Length of the curve's part of the segment from a to b with this bulge.
RealL refSegLength(Point a, Point b, double bulge);

struct RefPiece {
    RefCurve cv;
    Point    p0, p1;          // end points as the kernel gets them
    RealL    s0 = 0, s1 = 0;  // their parameters
    int      v0 = -1, v1 = -1;
    int      id = 0;
};

enum class RefKind : std::uint8_t { End, Cross, Touch };

struct RefContact {
    RealL   x = 0, y = 0;
    RealL   tA = 0, tB = 0;
    RealL   gap = 0;          // touches: distance of the curves at the touch
    RealL   cond = 0;         // touches: 1 + r / D (two circles, r the smaller radius, D the
                              // distance of the centres), 1 (a line and a circle)
    RefKind kind = RefKind::End;
    int     endA = -1, endB = -1;
};

struct RefOverlap {
    RealL tA0 = 0, tA1 = 0, tB0 = 0, tB1 = 0;
};

struct RefContacts {
    int        count = 0;
    RefContact c[8];
    int        overlaps = 0;
    RefOverlap o[4];
    bool       certain = true;    // no decision within delta of its threshold
    const char* why = nullptr;    // the first decision that was not certain
};

// The largest distance from the curve b of the part [t0, t1] (either order) of the piece's
// curve, exact: at an end or where the normal of the piece's curve passes through b's centre
// (or is parallel to b's normal).
RealL refStretchDist(const RefPiece& A, const RefCurve& b, RealL t0, RealL t1);
// The parameter of the projection onto the piece's curve, limited to [s0, s1].
RealL refParamOnPiece(const RefPiece& P, RealL x, RealL y);

// The pair in the order given: A is the piece the kernel takes first (the smaller id).
RefContacts refContacts(const RefPiece& A, const RefPiece& B, double eps, double delta);

} // namespace test
} // namespace camclip
