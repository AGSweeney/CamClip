// CamClip v1. SPDX-License-Identifier: MIT
//
// The reference implementation of clipOpen on the arrangement.
// It exists for the tests, which require it and the direct
// clipOpen of clip.cpp to agree (P20, arrangement half). It is the one file of the clip module
// that includes arr/.
//
// For each path on its own (in the frame and with the eps of clipFrame(region box, path), as the
// direct clip): the region's loops go into channel 0 with role Boundary, every segment of the
// path as an open path of its own into channel 1 with role Open (dw = 0), so that the
// owners of every edge name their source segment. After noding, the faces and the labels by
// propagation (with C2 to C4), each segment's walk (K11: from the owner of its start point to the
// owner of its end point, passing a vertex more than once where it makes a detour) is taken as
// the Euler trail of its records; an edge of the walk is
//
//   Boundary  if the region's boundary rides on it too (it has an owner in channel 0);
//   Inside    else if its face (the same on both sides: dw = 0 in channel 0) has winding != 0;
//   Outside   else.
//
// The position of a vertex of the walk along its segment is the fraction of arc length of the
// point of the segment nearest to it (on an arc: on the ray from its centre; taken monotone along
// the walk, 0 at the start and 1 at the end). After the moves the walk lies within 4 eps of its
// segment (K10), and a face label is the winding only 4 eps from the region (K9), so the side of
// a part is the winding at the points of the segment farther than 8 eps from the region's
// boundary, not 4 eps as for the direct clip (G3). Consecutive parts of one side are joined across a vertex of the path and across a vertex
// of the arrangement that no region edge reaches; at a vertex the region's boundary reaches they
// are joined only if both are Boundary (the rule of the direct clip). A segment whose walk
// is empty (it lies in one vertex's cell) adds its length to the part before it (or after it).
#pragma once

#include <vector>

#include "camclip/clip.h"

namespace camclip {
namespace detail {

struct ClipRefStats {
    long paths = 0;            // paths clipped
    long failures = 0;         // a noding that was not Ok, or labels whose checks failed: the
                               // path then has no piece (never on the tests' corpus)
    long brokenWalks = 0;      // a segment whose records are not one walk between two vertices
                               // (an Euler trail of them all; never: K11)
    long emptyWalks = 0;       // segments that ride on no edge
    long edgesRead = 0;
};

std::vector<ClipPiece> clipOpenRef(const Paths& paths, const Region& region,
                                   const Options& opt = Options(), ClipRefStats* stats = nullptr);

} // namespace detail
} // namespace camclip
