// CamClip v1. SPDX-License-Identifier: MIT
//
// Clipper2 2.0.1 as a test oracle on flattened geometry. This header
// names no Clipper2 type, so a test can use the oracle without its headers; the differential
// tests in tests/diff may also include <clipper2/clipper.h> themselves. Nothing outside
// tests/diff and this file pair is linked with Clipper2.
//
// A ring is a polygon without a repeated closing point. precision is the number of decimals
// Clipper2 keeps; its grid g is c2Grid(precision).
#pragma once

#include <vector>

#include "camclip/types.h"

namespace camclip {
namespace test {

using Ring  = std::vector<Point>;
using Rings = std::vector<Ring>;

enum class C2Op   { Union, Intersection, Difference, Xor };
enum class C2Fill { NonZero, EvenOdd, Positive, Negative };
enum class C2Join { Round, Miter, Square, Bevel };
enum class C2End  { Polygon, Joined, Butt, Square, Round };

const char* c2Version();
// An upper bound of the grid spacing at the given precision: 10^-precision. The boolean
// engine scales by a power of two not below 10^precision, offsets scale by 10^precision.
double c2Grid(int precision);

Rings c2Boolean(C2Op op, const Rings& subject, const Rings& clip, C2Fill fill, int precision);
Rings c2Union(const Rings& subject, C2Fill fill, int precision);

// The result of a boolean as a tree, in pre-order. depth 0 is an outer ring.
struct C2Node {
    Ring ring;
    int  parent = -1;
    int  depth = 0;
};
std::vector<C2Node> c2Tree(C2Op op, const Rings& subject, const Rings& clip, C2Fill fill,
                           int precision);

// Open paths against a closed clip region: the parts inside (Intersection) or outside
// (Difference) the clip.
Rings c2ClipOpen(C2Op op, const Rings& openSubject, const Rings& clip, C2Fill fill,
                 int precision);

// arcTolerance is in user units (2.0.1 scales it itself).
Rings c2Inflate(const Rings& paths, double delta, C2Join join, C2End end, double miterLimit,
                int precision, double arcTolerance);

Rings c2MinkowskiSum(const Ring& pattern, const Ring& path, bool pathIsClosed, int precision);

double c2Area(const Ring& ring);            // signed, counter-clockwise positive
double c2Area(const Rings& rings);
double c2Perimeter(const Rings& rings);     // closed rings
// -1 outside, 0 on the ring, +1 inside.
int    c2PointInRing(Point p, const Ring& ring);
// Even-odd over all rings; 0 if p is on one of them.
int    c2PointInRings(Point p, const Rings& rings);

} // namespace test
} // namespace camclip
