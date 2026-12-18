// CamClip v1. SPDX-License-Identifier: MIT
#pragma once
#include "types.h"

namespace camclip {

// Signed: the exact area rounded once to a double (a loop of segments: correctly rounded, also
// below 2^-1022). G11: |area - A| <= 1e-13 (|A| + S) + 2^-1075, S the sum of the sizes of the
// arc terms; see options.h for areas below the doubles.
double area(const Path& closedPath);
double length(const Path& path);
Box    bounds(const Path& path);              // exact, arc extremes included
Box    bounds(const Paths& paths);
// The orientation is the sign of the exact area (the exact polygon part and the rounded arc
// terms), also where area() rounds to 0: a loop 1e-30 by 1e-300 is counter-clockwise or not at
// every scale.
bool   isCounterClockwise(const Path& closedPath);
Path   orientedCounterClockwise(const Path& closedPath);   // reversed if its area is negative
bool   isCircle(const Path& closedPath, Point* centre = nullptr, double* radius = nullptr);
bool   isConvex(const Path& closedPath);

Point  pointAt(const Path& path, double arcLength, Point* tangent = nullptr);
std::size_t longestSegment(const Path& path, bool preferLines = true);
Path   rotateStart(const Path& closedPath, std::size_t seg, double t = 0.0);  // new start on seg
// Two open paths meeting at arcLength; for a closed path the first is empty and the second is
// the path opened there.
std::vector<Path> splitAt(const Path& path, double arcLength);

} // namespace camclip
