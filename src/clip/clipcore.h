// CamClip v1. SPDX-License-Identifier: MIT
//
// Inside the clip module: open paths against a region, without an
// arrangement. Shared by clip.cpp (clipOpen and its two selections), relate.cpp (sides and
// the predicates), level.cpp (level intervals) and window.cpp (boundsInWindow).
//
// The direct method, for one path:
//
//   1. Each segment of the path is taken in the local frame of the operation (4.1) as one
//      or more kernel pieces: an arc over half a turn as its two halves (split at its apex,
//      formed from the stored ends before they are moved into the frame), an arc above
//      the radius cap (4.1) as chords with a sagitta of at most eps / 2. The region segments
//      whose boxes meet the box of the segment, grown by 2 eps, are found in the box tree of
//      the region and taken to pieces in the same way.
//   2. contacts() (4.4) of every pair of pieces within reach of each other (their boxes within
//      2 eps; a region segment of many pieces keeps a box tree of them for the path)
//      gives cut positions along the segment: crossings, touches, end contacts and the ends
//      of overlaps. Positions are fractions of the arc length of the source segment.
//   3. A cut within eps / 2 (along the path) of a vertex of the path is moved to that
//      vertex; cuts within eps / 2 of one another are one cut.
//   4. Each stretch between consecutive cuts and vertices is classified: Boundary if its
//      middle lies in an overlap; otherwise by the winding number at the first of its middle
//      and its dyadic points (down to 1/64 of the stretch) that is farther than eps from the
//      boundary (locate with tol = eps, exact there, G10). A stretch without such a point
//      lies within eps of the boundary wherever it was sampled. A run of such stretches of
//      total length at most 4 eps stands for one meeting point with the boundary (the path
//      passes a vertex of the region, or two contacts of one meeting were found on different
//      region segments): it is given to its neighbours and the cut is put at the break of the
//      run nearest its middle. A longer run is Boundary.
//   5. Consecutive stretches of the same side are joined at a vertex of the path. At a cut
//      they are joined only if both are Boundary: a path that meets the boundary at a point
//      and stays on one side is cut there (6.8).
//
// A long stretch (more than 4 eps) without a witness among its samples is given to the cover
// test before it is taken as one that lies along the boundary: the parts of it within 2 eps
// of each nearby region segment are bounded by the points where it meets that segment's
// offset lines or circles, end circles and end normals, and the middle of every part not
// within 2 eps of any segment is located (exact there, G10); the first such point decides.
// Only a stretch wholly within 2 eps of the boundary stays without a witness.
//
// The segments are taken in order, and the stretches are classified as soon as no later
// segment can change them, so that sides() and the predicates stop when their answer is known.
//
// A closed path is clipped as the open path from its first vertex round to it again; its
// pieces are never joined across that vertex, so that every piece has s0 < s1 inside
// [0, length].
#pragma once

#include <cstddef>
#include <vector>

#include "arr/arrangement.h"
#include "camclip/clip.h"
#include "camclip/query.h"
#include "query/locator_impl.h"

namespace camclip {
namespace detail {

// The tolerance and the local frame of one clip operation (4.1): the joint box of the region
// and of the paths, eps from Options (automatic for 0, raised to the floor otherwise) and the
// centre of that box. clipOpen takes one frame per path (the region and that path), so that
// the pieces of a path do not depend on the other paths of the call.
struct ClipFrame {
    double eps = 0.0;
    Point  origin;
};
ClipFrame clipFrame(const Box& regionBox, const Paths& paths, const Options& opt);
ClipFrame clipFrame(const Box& regionBox, const Path& path, const Options& opt);

// The kernel pieces of the segment from a to b (stored coordinates) in the local frame of origin o, as clip takes
// them: an arc over half a turn split at its apex, an arc above the radius cap as chords with their ends on it, a
// segment beyond 2^1021 in halves. Each piece has its curve, its ends, its length and the fractions [fa, fb] of the
// source segment that it covers (by arc length). For the sketch tools (camclip/experimental/sketch.h).
struct SegmentPiece {
    Curve  cv;
    Point  p0, p1;
    double len = 0.0;
    double fa = 0.0, fb = 1.0;
};
void segmentPieces(Point a, Point b, double bulge, Point o, double eps, std::vector<SegmentPiece>& out);

// The location of p against the region whose loops are the closed paths of table: OnBoundary
// within tol of a segment, else Inside for winding number 1 (3.4, I3). The same decisions as
// Locator::locate, bit for bit.
Location locateIn(const SegTable& table, Point p, double tol);

// A piece of a path from position (seg0, f0) to (seg1, f1): f is the fraction of the arc
// length of that segment, s the arc length along the whole path.
struct ClipSpan {
    std::size_t seg0 = 0, seg1 = 0;
    double      f0 = 0.0, f1 = 0.0;
    double      s0 = 0.0, s1 = 0.0;
    Side        side = Side::Outside;
};

// What the classification found, for the counters of the tests.
struct ClipStats {
    long contactCalls = 0;
    long residualFailures = 0;
    long absorbedRuns = 0;      // runs of witnessless stretches given to their neighbours
    long boundaryRuns = 0;      // runs of witnessless stretches longer than 4 eps (Boundary)
    long coverWitnesses = 0;    // stretches decided by the cover test of step 4
    long segmentsTaken = 0;     // path segments whose contacts were looked for
    long overlapRecords = 0;    // overlap records found
    long overlapVisits = 0;     // overlap records looked at by the classification (at most one
                                // visit per record over the whole path)
    long stretches = 0;         // stretches classified
    long regionPieces = 0;      // kernel pieces formed from region segments
    long coverPieces = 0;       // path pieces looked at by the cover test
    long coverPairs = 0;        // pairs of pieces whose cover breaks were formed
    // The work bounds of C4.23: every count of the clip of a path is bounded by the
    // pieces it is made of, so the clip ends on every input.
    long pathPieces = 0;        // kernel pieces of the path segments (step 1)
    long coverParts = 0;        // parts of stretches (one per segment met) in the cover test
    long coverBreaks = 0;       // breaks formed by the cover test, over all parts
    long coverBreaksMost = 0;   // most breaks of one part
    // regionPieces counts a piece every time it is formed, and a region segment of at most
    // kIndexed pieces is formed again on every request; these count what the input holds.
    long regionEntries = 0;     // requests for the pieces of one region segment
    long regionSegments = 0;    // distinct region segments requested
    long regionDistinct = 0;    // their pieces, each segment counted once
    long regionPiecesMost = 0;  // most pieces of one region segment
};

// The cover test of step 4 for the stretch [sa, sb] of the path (cum and len: the arc length
// at each vertex and of each segment): the location (locate with tol = eps) of a point of the
// stretch farther than delta from every segment of the table, OnBoundary if there is none,
// that is, if every point of the stretch is within delta of the boundary.
Location farWitness(const SegTable& table, const Path& path, const ClipFrame& frame,
                    const std::vector<double>& cum, const std::vector<double>& len, double sa,
                    double sb, double delta);

// The pieces of one path in order. None for a path with a coordinate or bulge that is not
// finite, an arc over half a turn whose apex is beyond the doubles, a length beyond the
// doubles, or without a segment of positive length. regionEmpty: everything is
// Outside.
void clipSpans(const SegTable& table, bool regionEmpty, const Path& path,
               const ClipFrame& frame, std::vector<ClipSpan>& out, ClipStats* stats = nullptr);

// The kinds of piece clipSpans would give for the path, found segment by segment: the answer
// stops as soon as every kind in stopWhen (kKind* bits) is known, and is then a part of the
// whole answer that holds those kinds; stopWhen = 0 gives the whole answer.
enum : unsigned { kKindInside = 1u, kKindOutside = 2u, kKindBoundary = 4u };
PathSides pathKinds(const SegTable& table, bool regionEmpty, const Path& path,
                    const ClipFrame& frame, unsigned stopWhen, ClipStats* stats = nullptr);

// pointOnSeg, except for a subnormal bulge, where the arc is its chord to far below the last
// place of the coordinates and the point of the chord at f is taken.
Point clipPointOnSeg(Point a, Point b, double bulge, double f);

// The point of the path at fraction f of segment seg: the stored vertex for f = 0 and f = 1.
Point pathPointAt(const Path& path, std::size_t seg, double f);

// The geometry of a span: the source vertices it contains with their points, bulges and tags
// unchanged, partial segments with the bulge of their part of the arc, taken from the stored
// points of the part and the radius of the source where that is well conditioned. A
// part of an arc over half a turn is stored as its two halves, split at the point of the
// source at its middle fraction, with the tag of the segment. Segments of no length
// are left out.
Path spanPath(const Path& path, const ClipSpan& span);

// clipOpen and sides on a prebuilt segment table of the region (Locator or a table made for
// one call); regionBox is the bounds of the region.
std::vector<ClipPiece> clipWithTable(const SegTable& table, bool regionEmpty, const Box& regionBox,
                                     const Paths& paths, const Options& opt);
PathSides sidesWithTable(const SegTable& table, bool regionEmpty, const Box& regionBox,
                         const Path& path, const Options& opt,
                         unsigned stopWhen = kKindInside | kKindOutside | kKindBoundary);

} // namespace detail
} // namespace camclip
