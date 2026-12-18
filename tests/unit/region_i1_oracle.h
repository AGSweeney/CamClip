// CamClip v1. SPDX-License-Identifier: MIT
//
// The exact I1 oracle of a region, on the segments and
// common points of noding_oracle.h (rationals and Q(sqrt r1, ...) with exact signs; no code of
// the kernel). Nothing has a margin and nothing is left undecided:
//
//   - no loop passes a stored point twice (a loop is simple at its vertices);
//   - every pair of output segments (lines and arcs of at most half a turn, from their stored
//     doubles) meets only at a point that is a stored end of both: a common point of their
//     curves that lies on both segments and is not an end the two segments store alike fails
//     (a crossing, a touch inside a segment, or a touch at the end of one segment only);
//   - two segments on one curve share no stretch: no end of one lies strictly inside the
//     other, and they are not the same segment (the same ends on the same side).
//
// Within a loop the vertices are distinct, so a stored end shared by two segments of one loop
// is the vertex between them. Loops of different contours may touch only at stored points of
// both (I1: "isolated shared vertices").
#pragma once

#include <algorithm>
#include <cstdint>
#include <utility>
#include <vector>

#include "camclip/region.h"
#include "noding_oracle.h"

namespace i1oracle {

using camclip::Point;

struct Result {
    long pairs = 0;        // pairs of segments whose boxes meet, decided exactly
    long bad = 0;          // pairs that meet other than at a stored end of both, or share a stretch
    long repeated = 0;     // loops that pass a stored point twice
    // The first bad pairs, for a report: (contour, vertex) of each segment.
    std::vector<std::pair<std::pair<int, int>, std::pair<int, int>>> first;
};

inline bool samePt(Point a, Point b) { return a.x == b.x && a.y == b.y; }

// Whether X (on both curves) is a stored end of both s and t, the same stored point.
inline bool atSharedEnd(const noracle::OSeg& s, const noracle::OSeg& t, const noracle::OP& X)
{
    for (const Point e : {s.a, s.b})
        if ((samePt(e, t.a) || samePt(e, t.b)) && noracle::equalOP(X, noracle::op(e)))
            return true;
    return false;
}

// Whether s and t, on one curve, share a stretch.
inline bool shareStretch(const noracle::OSeg& s, const noracle::OSeg& t)
{
    using noracle::onSeg;
    using noracle::op;
    if (onSeg(s, op(t.a), true) || onSeg(s, op(t.b), true) || onSeg(t, op(s.a), true) || onSeg(t, op(s.b), true))
        return true;
    const bool sameDir = samePt(s.a, t.a) && samePt(s.b, t.b);
    const bool reverse = samePt(s.a, t.b) && samePt(s.b, t.a);
    if (!sameDir && !reverse)
        return false;
    if (!s.circle)
        return true;                       // one line, the same two ends
    // One circle, the same two ends: the same arc when it lies on the same side of the chord.
    return sameDir ? (s.bulge > 0.0) == (t.bulge > 0.0) : (s.bulge > 0.0) != (t.bulge > 0.0);
}

inline void check(const camclip::Region& R, Result& out)
{
    std::vector<noracle::OSeg> segs;
    std::vector<std::pair<int, int>> where;
    for (const camclip::Contour& C : R.contours()) {
        const std::size_t n = C.path.v.size();
        std::vector<Point> pts;
        for (std::size_t i = 0; i < n; ++i) {
            const auto& v = C.path.v[i];
            pts.push_back(v.p);
            // eps 0: the box of an arc of at most half a turn is its chord's box grown by its
            // sagitta (with the oracle's relative margin); a line's box is its chord's.
            segs.push_back(noracle::oseg(v.p, C.path.v[(i + 1) % n].p, v.bulge, 0.0));
            where.emplace_back(static_cast<int>(&C - R.contours().data()), static_cast<int>(i));
        }
        std::sort(pts.begin(), pts.end(), [](Point a, Point b) { return a.x < b.x || (a.x == b.x && a.y < b.y); });
        for (std::size_t i = 1; i < pts.size(); ++i)
            if (samePt(pts[i - 1], pts[i])) {
                ++out.repeated;
                break;
            }
    }
    std::vector<noracle::OP> X;
    for (const auto& pr : noracle::candidatePairs(segs)) {
        const noracle::OSeg& s = segs[static_cast<std::size_t>(pr.first)];
        const noracle::OSeg& t = segs[static_cast<std::size_t>(pr.second)];
        if (!noracle::boxesMeet(s, t))
            continue;
        ++out.pairs;
        auto fail = [&]() {
            ++out.bad;
            if (out.first.size() < 16)
                out.first.emplace_back(where[static_cast<std::size_t>(pr.first)], where[static_cast<std::size_t>(pr.second)]);
        };
        const int m = noracle::oMeet(s, t, X);
        if (m < 0) {
            if (shareStretch(s, t))
                fail();
            continue;
        }
        for (const noracle::OP& p : X)
            if (noracle::onSeg(s, p) && noracle::onSeg(t, p) && !atSharedEnd(s, t, p)) {
                fail();
                break;
            }
    }
}

} // namespace i1oracle
