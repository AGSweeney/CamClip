// CamClip v1. SPDX-License-Identifier: MIT
//
// Reference answers that share no code with the library: written
// directly from the definitions, in long double, with no tolerance and no spatial index.
// This header gives the measures and the two point queries; the all-pairs contacts, the
// brute-force checks of R1 to R4 and offsetReference are in the oracles of the tests that
// verify against them.
#pragma once

#include <cstddef>

#include "camclip/types.h"
#include "real.h"

namespace camclip {
namespace test {

// Centre and radius of segment seg of the path if it is an arc; false for a line.
bool refArc(const Path& path, std::size_t seg, long double& cx, long double& cy,
            long double& radius, long double& startAngle, long double& sweep);

// The point of segment seg at the fraction t (0 .. 1) of its arc length.
Point refPointOn(const Path& path, std::size_t seg, double t);
std::size_t refSegmentCount(const Path& path);

long double refArea(const Path& closedPath);        // signed, exact with arcs
long double refArea(const Paths& closedPaths);      // the sum
long double refLength(const Path& path);

// Winding number of the closed paths about p by ray casting towards +x. p must not lie on a
// path. Open paths are ignored.
int refWinding(const Paths& paths, Point p);
int refWinding(const Path& path, Point p);

// Distance from p to the nearest point of any segment of the paths, by trying all of them.
long double refDistance(const Paths& paths, Point p);
long double refDistance(const Path& path, Point p);

// The same in Real (real.h): long double on x87, a double-double where long
// double is a double, so that a reference keeps 64 bits or more on every platform. The forms
// above are these rounded to long double.
bool refArcR(const Path& path, std::size_t seg, Real& cx, Real& cy, Real& radius, Real& startAngle, Real& sweep);
Real refAreaR(const Path& closedPath);
Real refAreaR(const Paths& closedPaths);
Real refLengthR(const Path& path);
Real refDistanceR(const Paths& paths, Point p);
Real refDistanceR(const Path& path, Point p);

} // namespace test
} // namespace camclip
