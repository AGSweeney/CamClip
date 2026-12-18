// CamClip v1. SPDX-License-Identifier: MIT
//
// Path operations shared inside the library: the input normalisation
// (the input rules) with its counters, and the canonical form of a region loop.
#pragma once

#include <cstdint>
#include <vector>

#include "camclip/options.h"
#include "camclip/query.h"
#include "camclip/region.h"
#include "camclip/types.h"

namespace camclip {
namespace detail {

// The largest arc radius kept as an arc: eps * 2^44. For eps above 2^979
// (a box near the whole finite plane) the cap is beyond the doubles and this is +inf: every
// finite radius is then rightly under it, but a radius that overflows is not decided by a
// comparison with it. aboveRadiusCap decides every arc.
inline double radiusCap(double eps) { return eps * 17592186044416.0; }

// Whether the arc from a to b with this bulge has a radius above radiusCap(eps), and if so
// into how many chords (ends on the arc, sagitta at most tol) it goes. Where the radius and the
// cap are doubles this is arcRadius(a, b, bulge) > radiusCap(eps) and insideChordCount of that
// radius, bit for bit. Where the radius is beyond the doubles, the ends are scaled by 2^-s
// (exact) until it is not, and it is compared with eps 2^(44 - s) and chorded at tol 2^-s:
// both the comparison and the count depend on ratios only.
bool aboveRadiusCap(Point a, Point b, double bulge, double eps, double tol, std::size_t& chords);

// The input rules of 3.2 at the given eps (eps <= 0: the automatic value for the box of the
// path; an eps under the floor minTolerance() of that box is raised to the floor, 4.1), in
// this order:
//
//   a coordinate, or the bulge of a segment, that is not finite: InvalidInput, out empty;
//   an arc over half a turn becomes two equal arcs;
//   a segment whose chord is eps / 2 or less is removed: its end is welded to its start,
//     and on a closed path the last vertex is welded to the first (this also drops a repeated
//     closing point);
//   an arc with a sagitta below eps becomes a line;
//   an arc with a radius above radiusCap(eps) becomes chords with their ends on the arc and
//     a sagitta of at most eps / 2, all with the tag of the arc; *chordedArcs counts them;
//   a closed path with fewer than 2 segments, or an open path with none, becomes empty.
//
// epsUsed receives the eps that was applied.
Status normalizePath(const Path& in, double eps, Path& out, int* chordedArcs = nullptr,
                     double* epsUsed = nullptr);
// The same, with the two intermediate vertex lists in the caller's vectors (cleared first), so
// that a warm caller allocates nothing.
Status normalizePath(const Path& in, double eps, Path& out, int* chordedArcs, double* epsUsed,
                     std::vector<camclip::Vertex>& scratchSplit, std::vector<camclip::Vertex>& scratchKept);

// The vertices of a closed path turned so that vertex first becomes vertex 0. Nothing is
// computed: points, bulges and tags are moved.
Path rotatedToVertex(const Path& closedPath, std::size_t first);

// A closed loop in the form a Region stores (3.4): it starts at its lexicographically
// smallest vertex; a full circle given as two half arcs with equal tags is split at its
// leftmost and rightmost points and starts at the leftmost, unless splitCircle is false.
// splitCircle is false for a circle that another loop of the region touches at one of its two
// vertices (circlesTouchingOthers): the split would remove the touching point from the circle
// and run its new halves through rounded points, so that the loops could cross next to it (I1).
// Such a circle keeps its two vertices and starts at the smaller.
Path canonicalLoop(const Path& closedPath, bool splitCircle = true);

// Whether canonicalLoop(closedPath, true) splits the loop again: two half arcs of equal bulge
// +-1 and equal tags whose vertices are not at one height.
bool isUnsplitCircle(const Path& closedPath);

// touching[i] = 1 where loops[i] is such a circle (isUnsplitCircle) and one of its two vertices
// is a vertex of another loop of the set, the same doubles; else 0. O(V log C) for V vertices in
// all and C such circles.
void circlesTouchingOthers(const Path* const* loops, std::size_t count, std::vector<std::uint8_t>& touching);

bool sameTag(const Tag& a, const Tag& b);

// reversed() and transformed() without the domain check of the public forms (options.h), for
// the library's own paths (the loops of a region, which finish() checks as a whole).
Path reversedPath(const Path& path);
Path transformedPath(const Path& path, const Transform& t);

// nest() without the domain check of the public form (query/nest.cpp),
// for the library's own loops: the output loops of an operation, whose eps follows the rule of
// 4.1 (down to 2^-282 and below for work inside the domain) and each of which may be smaller
// than the floor of the domain. tol > 0 is raised to minTolerance of the loops' box; 0 is the
// automatic eps. Every vector of the result has one entry per loop.
Nesting nestLoops(const Paths& closedPaths, double tol);

// locate(contour, p, tol) without the domain check of the public form (query/locate.cpp),
// for a loop of a region inside the domain, which on its own may be smaller than the
// floor of the domain. tol in [0, 2^250] and p finite.
Location locateLoop(const Path& loop, Point p, double tol);

// The sign of (half the diagonal of bounds) - 2^j, decided exactly (options.cpp). bounds is
// finite and has an extent.
int compareHalfDiagonal(const Box& bounds, int j);

// The domain of the loops of a region (options.h): every vertex and bulge, and the box of all
// of them together (the stored boxes, or boxes measured here). A loop on its own may be smaller
// than the floor of the domain.
bool contoursInDomain(const std::vector<Contour>& contours, bool boundsStored);

// The domain of one segment, for the accessors that look at one segment of a path (arcOf):
// coordinates within 2^250, a finite bulge, and the box of the segment within a half diagonal
// of 2^250. No lower bound: a segment of a path in the domain can be as small as it likes
// O(1).
bool segmentInDomain(Point a, Point b, double bulge);

// The scalar arguments of the queries (options.h). A distance (the tol of
// locate and Locator::locate, the dist of anyCloser, the radius of pathsWithin) is in
// [0, 2^250]; the cutoff of Locator::nearest is in [-2^250, 2^250], a negative one meaning no
// cutoff; the chord tolerance of flatten is in [-2^250, 2^250], one that is not positive
// asking for the chords. NaN and the infinities are outside.
bool distanceInDomain(double d);
bool signedScalarInDomain(double s);

} // namespace detail
} // namespace camclip
