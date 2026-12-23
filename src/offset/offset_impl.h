// CamClip v1. SPDX-License-Identifier: MIT
//
// The inside of offset: the source set with its box tree, the raw curve of step 1 with the
// reductions of step 2, the arrangement of step 3, the votes of step 4, the selection of step 5
// and the distance check C8 of step 6.
//
// The method. For a grow by d, call a point clear if it is outside the region and farther than d
// from it, covered otherwise (for a shrink exchange inside and outside). The raw curve is the
// offset of every source segment at d with a join arc at every vertex convex towards the offset
// side. Four facts make the faces of its arrangement the answer:
//   1. The border between clear and covered lies on the raw curve: a point at distance exactly d
//      has its nearest source point inside a segment or at a convex vertex, so it is on that
//      segment's offset or that vertex's join. So every face of an arrangement that holds the raw
//      curve is all clear or all covered.
//   2. The near side of a raw piece is covered.
//   3. The far side of a raw piece is clear exactly where the piece is valid, that is, where no
//      other part of the source is closer than d. Validity along a piece changes only where
//      another raw piece meets it (fact 1), which is a vertex.
//   4. In a clear face the winding number of the raw curve equals that of the source, provided
//      every part of the curve stays within d of the source: the curve can then be shrunk onto
//      the source without crossing a clear point.
// So a face is covered if any of its edges says so (fact 2 for free, fact 3 by one distance
// query) and clear if all its edges agree; fact 4 is an independent second opinion (C7).
//
// The steps. 1: the raw curve (rawcurve.cpp). 2: its reductions, the trims at concave vertices
// and covered runs replaced by chords, each removing only covered ground. 3: the raw curve
// noded as one channel. 4: every edge votes for its two sides (facts 2 and 3; an edge whose
// middle is within d - eps of the source covers both). 5: the clear faces with the expected
// winding number are selected (C6, C7). 6: every boundary edge of the selection is measured
// against the source (C8), and the region is extracted with the attempts of the driver.
//
// The second pass. Without safeSide the offset is made at bias 0; where C8 rejects an edge there
// (a pinch drawn up to the move radius, 4 eps, inside the covered ground) the offset is made
// again at bias eps and that result is taken where it is clean, so the result keeps G6 on both
// sides.
//
// Conventions. Every loop of a region runs with the region on its left (outer loops
// counter-clockwise, holes clockwise). side = +1 offsets to the right of that direction (a grow),
// side = -1 to the left (a shrink). The raw curve runs in the direction of its source, so the
// source of every OffsetPiece lies on its left for a grow and on its right for a shrink.
//
// Raw elements carry their index in the tag of the raw path (Tag::path), so that the owners of
// an arrangement edge name the element they come from; extraction copies the winning owner's tag
// to the result, and the tags are mapped back to the source's afterwards (kind Offset or Join).
#pragma once

#include <cstdint>
#include <vector>

#include "camclip/offset.h"
#include "geom/arcmath.h"
#include "index/boxtree.h"

namespace camclip {
namespace detail {

// A source segment prepared for the many questions "is this point closer than limit to it" of steps
// 4 and 6 (quickCloser): for a line its start, unit direction and length, for an arc of at most half
// a turn its centre, radius and the directions of its ends from the centre.
struct QuickSeg {
    enum Kind : std::uint8_t { None, Line, Arc };
    Point  a, b;                 // the ends
    Point  c;                    // Line: the unit direction; Arc: the centre
    Point  u, v;                 // Arc: from the centre to the end at which the arc, taken
                                 // counter-clockwise, starts and to the one at which it ends
    double size = 0.0;           // Line: the length; Arc: the radius
    double reach = 0.0;          // Arc: the radius and the largest coordinate of the centre, added
    Kind   kind = None;
};
QuickSeg quickSeg(const Seg& s);
// 1: distPointSeg(s, p) < limit; -1: it is not; 0: too close to tell from the prepared values (or a
// segment or a limit they do not serve). An answer other than 0 is that of distPointSeg.
int quickCloser(const QuickSeg& q, Point p, double limit);

// Every segment of the source region, with a box tree over their boxes (for the votes of step 4:
// one tree, shared by all rings of a ladder).
struct OffsetSource {
    std::vector<Seg>          seg;
    std::vector<Box>          box;
    std::vector<QuickSeg>     quick;
    std::vector<Tag>          tag;
    std::vector<std::int32_t> loopFirst;   // per contour: its first segment; one more at the end
    BoxTree                   tree;
    Box                       bounds;      // of the region
    // Open sources (openoffset): the loops are the open paths
    // walked there and back and the bands walked both ways, so the winding number of the source
    // is 0 everywhere (a clear point is outside it). A loop of one segment of no length is a point
    // (a one-point path): its raw curve is the circle of radius d about it.
    bool                      open = false;
    // Open sources: per segment, 1 where the vertex that ends it is the end of an open path (a
    // join there is a cap, tag kind Cap) or where the segment is a point. Empty for a region.
    std::vector<std::uint8_t> capEnd;
};

void buildOffsetSource(const Region& region, OffsetSource& src);

// The distance from p to the nearest source segment is below limit.
bool sourceCloser(const OffsetSource& src, Point p, double limit, std::int32_t hint);
// The exact smallest distance from the segment s to the source segments whose boxes come within
// reach of it; +inf if none does (OffsetCheck::Exact).
double sourceDistance(const OffsetSource& src, const Seg& s, double reach);
// Whether sourceDistance(src, s, reach) < limit, decided without the smallest distance: the same
// candidates (the source segments whose boxes meet the box of s grown by reach) and the same
// distance of each, stopping at the first that is below limit; the segment hint is tried first
// when it is a candidate (hint < 0: none). The answer is that of the comparison, bit for bit: the
// smallest of the distances is below limit exactly when one of them is.
bool sourceSegCloser(const OffsetSource& src, const Seg& s, double reach, double limit, std::int32_t hint);

enum RawKind : std::uint8_t {
    RawOffset = 0,       // the offset of a source segment          (OffsetPiece, kind Offset)
    RawJoin = 1,         // a round join about a source vertex      (OffsetPiece, kind Join)
    RawConnector = 2     // a chord through covered ground          (Connector)
};

struct RawElem {
    RawKind      kind = RawOffset;
    std::int32_t item = -1;      // the source segment (OffsetSource::seg) it is the offset of;
                                 // for a join the segment that ends at its vertex
};

// Counts of step 1 and step 2.
struct RawStats {
    int offsetLines = 0;
    int offsetArcs = 0;
    int joins = 0;
    int trims = 0;               // concave vertices ended at the meeting point of their pieces
    int arcTrims = 0;            //   of them: a line and an arc
    int flatCorners = 0;         // convex vertices of a tiny turn: the pieces meet, no join
    int cuspJoins = 0;           // joins at cusps (turn within 2^-20 of half a turn)
    int stackPops = 0;           // lines that vanished between two trims (stack trim)
    int vertexChords = 0;        // concave vertices given a connector chord
    int invertedArcs = 0;        // arcs whose offset passes the centre: a connector chord
    int detours = 0;             // covered runs replaced by a detour over the source
    int detourPieces = 0;        //   the raw elements they replaced
    int detourNew = 0;           //   the elements of the detours
    long long coverQueries = 0;  //   nearest-segment queries of the coverage tests
    int runChords = 0;           // covered runs replaced by one chord (step 2)
    int runPieces = 0;           //   the raw elements they replaced
    long long runQueries = 0;    //   the queries that tried
    int pieces = 0;              // raw elements put into the arrangement
};

struct RawCurve {
    Paths                loops;  // closed; Tag::path is the element index, Tag::kind its kind
    std::vector<RawElem> elem;
    std::vector<std::int32_t> loopFirst;   // per loop: its first element; one more at the end
    RawStats             stats;
};

// Steps 1 and 2 for every loop of the source (OffsetSource::loopFirst) at distance
// d on the given side. eps is the eps of the operation (the run reduction proves coverage to
// d - eps).
void buildRawCurve(const OffsetSource& src, double d, int side, double eps, bool reduceRuns, RawCurve& raw);
// The coverage test of the run reduction: whether every point of
// part (a line, or an arc of at most a quarter turn) is proved within lim of the source segment s.
// May answer false for a part that is within; never true for one that is not.
bool partWithin(const Seg& s, const Seg& part, double lim);
// Whether raw elements j and k are one element or neighbours in one loop of the raw curve, or
// are separated in it (either way round) by at most kNeighbourGap elements whose drawings are
// together at most gapLimit long.
constexpr std::int32_t kNeighbourGap = 4;
bool rawNeighbours(const RawCurve& raw, std::int32_t j, std::int32_t k, double gapLimit);

// What one offset did, for the reports of the tests and of bench (per thread).
struct OffsetStats {
    RawStats  raw;
    int       edges = 0;             // live edges of the arrangement
    int       cycles = 0;
    long long voteQueries = 0;       // anyCloser queries of step 4
    long long checkQueries = 0;      // queries (Samples) or segment pairs (Exact) of step 6
    int       clearFaces = 0;
    int       coveredFaces = 0;
    int       doubtfulFaces = 0;
    int       rejectedEdges = 0;
    int       sliverFaces = 0;           // clear faces that failed C8 left out as slivers
    long long outputMeasures = 0;        // output segments measured for pending edges of C8
    int       emptyGrows = 0;            // attempts whose grow came out empty (failed)
    int       chains = 0;                // chains noded as chords (votes.cpp, planChains)
    int       chainElements = 0;         //   the inner elements they stand for
    bool      chainsKept = false;        // the result is the attempt with chords
    double    chainSeconds = 0.0;        // planChains, inside seconds[0]
    int       attempt = 0;
    double    seconds[4] = {0, 0, 0, 0};   // raw curve, noding + faces + labels, votes + check,
                                           // extraction
};
const OffsetStats& lastOffsetStats();

// The round offset at distance d = |delta| + bias of a region whose source set is built
// (steps 1 to 6). eps is the operation's; the report is filled (status, eps, bias, attempt,
// counters). A Fallback has the safe result in place. safeSide names the band of
// G6 that C8 keeps: [|delta|, |delta| + 6 eps], else [|delta| - 3 eps, |delta| + 3 eps] (bias 0,
// or eps for the second pass).
Region roundOffset(const Region& region, const OffsetSource& src, double delta, double eps,
                   double bias, bool safeSide, OffsetCheck check, Report& rep);

// The eps of an offset of region by delta (options.h: the box of the region grown
// by |delta| on every side), the caller's eps honoured down to the floor of that box.
double offsetEps(const Region& region, double delta, const Options& opt);

// Miter and square corners added to a round result: one corner polygon per vertex
// of the source loops convex towards the side of delta (caps of open sources excepted), united
// with a grown result and subtracted from a shrunk one (joins.cpp).
Region cornerJoins(const Region& round, const OffsetSource& src, double delta, double d,
                   const OffsetOptions& opt, Report& rep);

// For gate P19 and the tests only (per thread): the next `count` attempts of an offset fail as if
// C2 had fired (count < 0: off).
void setOffsetCheckFailForTest(int count);
// For the tests only (per thread): the clean stretches of the raw curve noded as chords
// (votes.cpp) on (default) or off. The result does not change.
void setOffsetChainsForTest(bool on);
// For the tests only (per thread): the run reduction of step 2 on (default) or off. Off, the
// raw curve keeps every piece; the result does not change.
void setOffsetRunReductionForTest(bool on);
// For the tests only (per thread): while on, every part that the whole-part
// cover query of the run reduction finds uncovered is also tested by the halving it replaces,
// and the counts below are kept (reset by turning the check on).
struct CoverPreQueryCounts {
    long long eligible = 0;        // parts the whole-part query was made for
    long long decided = 0;         //   of them found uncovered by it
    long long leaves = 0;          //   the leaves the halving gave those
    long long disagreements = 0;   //   decided parts with a leaf the halving found covered
};
void setCoverPreQueryCheckForTest(bool on);
CoverPreQueryCounts coverPreQueryCountsForTest();

} // namespace detail
} // namespace camclip
