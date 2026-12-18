// CamClip v1. SPDX-License-Identifier: MIT
//
// The inside of openoffset.h: the source of an open
// offset as loops of the round offset (offset/offset_impl.h). An open path is walked there and back (its
// left side on the way out, a cap about its last point, its right side on the way back, a cap
// about its first point), a closed path (a band) is walked both ways, and a point is a loop of
// one segment of no length (a disc). The source then has winding number 0 everywhere, every
// clear face of the arrangement is outside it, and the round offset of 6.3 applies unchanged
// with the expected winding number 0 of a grow.
#pragma once

#include <vector>

#include "camclip/openoffset.h"
#include "offset/offset_impl.h"

namespace camclip {
namespace detail {

// The input of an open offset after the input rules at the operation's eps.
struct OpenInput {
    Paths              open;         // open paths with at least one segment
    Paths              bands;        // closed paths
    std::vector<Point> points;       // paths that are one point (or shrink to one)
    std::vector<Tag>   pointTags;
    int                chordedArcs = 0;
};

// The box of every vertex and segment of the paths (empty if there is no vertex).
Box openBounds(const Paths& paths);
// The eps of an open offset at distance w: that of the box of the paths grown by w (options.h),
// the caller's honoured down to the floor of that box.
double openEps(const Box& bounds, double w, const Options& opt);
// The input rules at eps, path by path; a path whose segments all go (a point, or points
// within eps / 2 of each other) is its first point. False if a path is refused.
bool normaliseOpen(const Paths& paths, double eps, OpenInput& in);
// The source loops: each open path there and back (capEnd on the last segment of each way), each
// band both ways, each point a loop of one segment of no length (capEnd set).
void buildOpenSource(const OpenInput& in, OffsetSource& src);

} // namespace detail
} // namespace camclip
