// CamClip v1. SPDX-License-Identifier: MIT
//
// Inside the query module: the segment table and box tree a Locator
// keeps, and the two decisions every point query is built from.
//
// Distance. A point is within tol of a segment when distPointSeg (geom/primdist.h) is at
// most tol. Every query that looks for segments near a point first takes the segments whose
// box meets nearBox(p, tol). Segment boxes are widened by 2^-40 of their coordinates, far
// more than the rounding of a distance, and nearBox is wider than tol by more than the
// rounding of p +/- tol, so the filter never drops a segment that the exact comparison would
// keep. The plain functions and the Locator therefore give the same answer bit for bit.
//
// Winding. The winding number is counted on the ray from p straight up (+y), the ray the
// column query of the box tree serves. A segment contributes only if its box spans p.x. The
// count is made in the frame turned a quarter clockwise, (x, y) -> (y, -x), in which the ray
// points along +x; the turn swaps and negates coordinates and is exact. In that frame a line
// from a to b is crossed under a half-open rule on its stored coordinates, with p moved by an
// infinitesimal (delta, epsilon), epsilon much smaller than delta: an end at the height of p
// counts as below it, and a crossing exactly at p counts as to its left. Every tie is thereby
// decided by one symbolic perturbation, the same for all segments, so segments that share a
// vertex agree, and the orientation of three points is decided exactly (an expansion of exact
// products). The count is exact for every p that is not on the boundary.
//
// An arc of at most half a turn from a to b is its chord plus the lens between the chord and
// the arc: its contribution is that of the chord, plus sign(bulge) if p is in the lens. The
// lens is the part of the disc on the bulge side of the chord, and it lies within the slab
// between the normals of the chord at a and at b. Inside that slab the nearest point of the
// circle to any point on the bulge side is on the arc, so for p farther than tol from the arc
// the disc test (the sign of sd, geom/curve.h) is decided with |sd| > tol, far above its
// rounding. The bulge side uses the same perturbed orientation as the chord, so a p on the
// chord is counted once. An arc over half a turn is counted as its chord plus the region
// between chord and arc (the triangle of its ends and middle and the lenses of its halves),
// decided in the frame of its first end so that the middle is not rounded to the coordinates,
// and the lens of each half is tested from its own end of the arc.
//
// Scale. The orientation is exact for all finite doubles (an expansion where the products are
// safe, integers otherwise), and every other test is made in units of the arc, so the count
// is exact at every scale and wherever the loops sit.
#pragma once

#include <cstdint>
#include <vector>

#include "camclip/query.h"
#include "geom/arcmath.h"
#include "index/boxtree.h"

namespace camclip {
namespace detail {

struct QuerySeg {
    Point        a, b;
    double       bulge = 0.0;
    std::int32_t path = 0;         // contour or path index
    std::int32_t seg = 0;          // segment index in it
    bool         closed = false;   // of a closed path: counted in winding numbers
};

// The segments of the paths in order (path, then segment), appended to out. A path of one
// vertex gives one segment of no length (its point), so that its distance is that of the
// point; it never contributes to a winding number.
void collectSegments(const Path& path, std::int32_t pathIndex, std::vector<QuerySeg>& out);
void collectSegments(const Paths& paths, std::vector<QuerySeg>& out);

// The box of a segment for the tree: its exact bounds (arc extremes included) widened by
// 2^-40 of its largest coordinate, so that the segment lies inside it after every rounding.
Box queryBox(const QuerySeg& s);

// The box around p that holds the box of every segment within tol of p.
Box nearBox(Point p, double tol);

// The sign of the orientation of (a, b, p): > 0 if p is to the left of a -> b. Exact for all
// finite coordinates, subnormals included.
int orientExact(Point a, Point b, Point p);

// The contribution of one segment to the winding number about p, on the ray from p to +y.
// box is queryBox(s); a segment whose box does not span p.x contributes 0.
int windingOf(const QuerySeg& s, const Box& box, Point p);

// The nearest point of the segment, its distance and its parameter by arc length.
Nearest nearestOn(const QuerySeg& s, Point p);
double  distanceTo(const QuerySeg& s, Point p);

// Segments, their boxes (queryBox) and a box tree over them; item i is seg[i].
struct SegTable {
    std::vector<QuerySeg> seg;
    std::vector<Box>      box;
    BoxTree               tree;
    void build(const Paths& paths);
};

// The smallest gap between a segment of path and a segment of the table (distSegSeg of the
// two, path segment first), the same value as the minimum over all pairs; infinite if either
// has no segment.
double gapToPath(const SegTable& table, const Path& path);

// The most pairs of groups the relation cache of the last nest() on this thread held at once
// (nest.cpp). For the tests.
std::size_t nestCachePeak();

} // namespace detail

struct Locator::Impl {
    detail::SegTable table;
    bool             isRegion = false;
    bool             refused = false;  // made from input outside the domain
    Region           region;       // the region form: the region given
    Paths            paths;        // the loops of the region, or the paths given
};

} // namespace camclip
