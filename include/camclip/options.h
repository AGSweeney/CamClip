// CamClip v1. SPDX-License-Identifier: MIT
#pragma once
#include "types.h"

namespace camclip {

enum class Status {
    Ok,            // every internal check passed
    Repaired,      // the result holds its guarantees; a doubtful face or a rejected edge was
                   // moved to the safe side, or a later attempt was needed (see Report)
    Fallback,      // the result is the documented safe substitute
    InvalidInput   // non-finite coordinate, open path where a closed one is needed, ...
};

struct Report {
    Status status = Status::Ok;
    double eps = 0.0;              // tolerance used
    double bias = 0.0;             // offsets: amount added to |delta| (4 eps, or 0)
    int    attempt = 0;            // 0..3, the fixed order of attempts; 0 on every tested corpus
    double maxWeld = 0.0;          // largest distance a point was displaced by welding
    int    chordedArcs = 0;        // input arcs above the radius cap, replaced by chords
    int    chordEdges = 0;         // sub-edges treated as straight (section 4.5)
    int    fanTies = 0;            // fan comparisons decided by the tie rule (section 5.5)
    int    kernelResiduals = 0;    // contact points that failed the residual check
    int    droppedSlivers = 0;     // loops with |area| <= eps * length
    int    bypassedContours = 0;   // booleans: contours that took the fast path
    int    doubtfulFaces = 0;      // offsets: faces treated as covered on conflicting evidence
    int    rejectedEdges = 0;      // offsets: result edges that failed the distance check
};

struct Options {
    double eps = 0.0;              // 0: automatic. In [2^-250, 2^250]: honoured down to
                                   // minTolerance(). Anything else is outside the domain.
};

// ---- The input domain (types.h states it for the data).
//
// CamClip works on input inside a stated domain, and every guarantee (G1 to G16) is proven
// and checked inside it:
//
//   every input coordinate (a vertex, a query point, a level) is finite with |x| <= 2^250;
//   every bulge is finite;
//   every path, and every region, with an extent has a box (arc extremes included) whose half
//     diagonal M is in [2^-250, 2^250]; a path of one point, or of none, has no extent;
//   a caller's Options::eps is 0 (automatic) or in [2^-250, 2^250], and so is the tol of nest;
//   a distance given to a query (the tol of locate and Locator::locate, the dist of
//     Locator::anyCloser, the radius of Locator::pathsWithin) is in [0, 2^250];
//   the cutoff of Locator::nearest is in [-2^250, 2^250] (negative: no cutoff), and the
//     chordTol of flatten is in [-2^250, 2^250] (not positive: the arcs become their chords);
//   the distances of the operations are finite with |value| <= 2^250, and the work grown by
//     them stays inside the domain: the delta of offset and offsetSide, the first and step of
//     offsetRings (and every ring's first + k step), the t of isThickerThan and erodedArea
//     (t / 2), the halfWidth of offsetOpen (also >= 0); OffsetOptions::miterLimit is finite
//     and >= 1 (offset, offsetRings, offsetOpen; offsetSide does not use it);
//   the tolerances of the polyline functions: the tol of
//     fitArcs and of both simplify, and the minLength and minSagitta of tidy, are distances in
//     [0, 2^250] (0 is exact);
//   a number compared with what a function measures (the arcLength of pointAt and splitAt,
//     the t of rotateStart, the maxSweep of splitArcs, the minArea of dropSmall and overlaps,
//     the minLength of levelIntervalsX/Y) is finite: lengths and areas of work inside the
//     domain reach past 2^250, and every finite value has its meaning (clamped, or keeping or
//     dropping all);
//   the edges of the window of boundsInWindow may be infinite (a half-plane), not NaN.
//   NaN and the infinities are outside, for every one of these numbers (except the window).
//
// The domain bounds the box of the work, not the lengths inside it: a segment, a gap or the
// thickness of a loop may be as small as a double allows (a loop 1e-30 by 1e-300, of box
// half diagonal 5e-31, is inside). The formulas work in frames of the size of what they form,
// so that no such length is lost on the way, and inside the domain every
// guarantee holds as stated, including exact power-of-two scaling (G14) for every scale that
// keeps the input inside, and work far from the origin under the floor of the tolerance at the
// coordinates, with this one allowance for a number that is itself below
// the normal doubles:
//
//   an area (area(), Contour::area, Region::area) is the exact sum of its terms rounded once
//   to a double: the polygon part exactly, every arc term rounded at its own size. A loop's
//   area A can be below 2^-1022, where the doubles are multiples of 2^-1074, or below 2^-1075,
//   where it rounds to 0. G11 for an area is therefore
//
//       |area - A| <= 1e-13 (|A| + S) + 2^-1075,   S the sum of the sizes of the arc terms,
//
//   which for a loop of segments is the correct rounding of A (error at most half a unit in
//   its last place, 2^-1075 below 2^-1022). G14 scales an area exactly wherever it and the
//   scaled area are normal doubles; below, each is A rounded at its own scale. The orientation
//   (isCounterClockwise, isConvex, orientedCounterClockwise, outer loop or hole in a Region,
//   the order of nest) is the sign of the exact sum at every scale, also where the area is 0.
//   Region::area is one such sum over the terms of all its loops, rounded once (not the sum of
//   the rounded Contour::area values, which loses the digits of an outer loop and a hole that
//   nearly cancel): G11 holds for it with A the exact area of the region and S the sizes of
//   the arc terms of all its loops.
//   A distance (locate, nearest, distance) is within the rounding of G10 of the exact one,
//   under eps / 16 of the box: locate with a tol below that is exact where the distance is
//   (a point and lines on the axes), and elsewhere may say OnBoundary for a point whose
//   distance to the boundary is within that rounding, such as one inside a loop thinner than
//   it. Its winding answer is exact; it never says Inside or Outside for
//   the wrong side.
//
// Input outside the domain is refused by every public entry point that computes from
// coordinates: a function whose result carries a status (Region::status(), Report::status)
// gives Status::InvalidInput; every function gives the result it gives for empty input (an
// empty path, region, list or box; area and length 0; false; a Nearest with path -1 and an
// infinite distance; Outside; winding number 0). It never hangs, never returns NaN and never
// returns a wrong result. A transform (transformed, translated) whose result would leave the
// domain is refused the same way, and so is dropSmall when what it keeps would. A part of a
// path or region (splitAt, rotateStart, a clip piece, Region::subtree) can be smaller than
// the floor of the domain; it is exact, and is refused when it enters a function. Builders of a path
// (moveTo, lineTo, bulgeTo, arcTo, close) and the shapes circle, rect and polyline only store
// what they are given (at most one sum per coordinate); the path is checked when it enters a
// function. arcOf looks at one segment and checks that segment only (no lower bound: a
// segment of a path inside the domain may be as small as it likes).
// tolerance() and minTolerance() are the rule itself and are defined for every finite box.
//
// inDomain() is that one decision, for the caller to make first where a refusal would
// otherwise look like an empty answer.
inline constexpr int    kDomainExponent = 250;
inline constexpr double kDomainLimit = 0x1p+250;   // largest coordinate, largest M and eps
inline constexpr double kDomainFloor = 0x1p-250;   // smallest M of a path or region with an
                                                   // extent, smallest caller eps
class Region;
bool inDomain(Point p);
bool inDomain(const Path& path);
bool inDomain(const Paths& paths);                 // every path on its own
bool inDomain(const Region& region);
bool inDomain(const Options& opt);

// The tolerance rule. For work inside bounds let
// M be half its diagonal rounded up to a power of two and X its largest coordinate size,
// max(|xmin|, |xmax|, |ymin|, |ymax|), with ulp(X) = 2^(ilogb(X) - 52) the spacing of doubles
// there. Then
//
//   tolerance(bounds)    = max(M 2^-32, 32 ulp(X), 2^-1018)
//   minTolerance(bounds) = max(M 2^-36, 32 ulp(X), 2^-1022)
//
// both powers of two, 0 for an empty box, a box of one point and a box that is not finite.
// 32 ulp(X) is the smallest power of two at which a point computed anywhere in the box with
// at most two roundings per coordinate at the size of the coordinates (error up to
// sqrt(2) ulp(X)) stays inside the eps / 16 that the guarantees allow for the floating-point
// evaluation of a point. The term decides the tolerance only when X >= 2^16 M and the floor
// only when X >= 2^12 M: work far from the origin, where the doubles hold no finer position
// and an eps under it could not be met by a returned point. Closer to the origin
// eps = M 2^-32 and does not depend on where the work sits. Scaling the work by a power of two
// scales both terms exactly. Every eps formed from a box, automatic or a floor, follows this
// rule. X covers every point the operation computes: for an offset by delta or a sweep by a
// shape of radius r, whose results leave the input box, X is that of the input box grown by
// |delta| or r on every side, as M grows by them. A point beyond the X of the input box
// may lie in the next binade, where one rounding errs twice as much.
double tolerance(const Box& bounds);          // the automatic eps for work inside bounds
double minTolerance(const Box& bounds);       // the smallest eps that is honoured

} // namespace camclip
