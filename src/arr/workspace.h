// CamClip v1. SPDX-License-Identifier: MIT
//
// The memory of the arrangement kernel. An operation takes the
// workspace of its thread, clears it (the vectors keep their capacity, so after warm-up an
// operation allocates only its result) and, at its end, calls endCall(), which releases the
// memory if the workspace holds more than 64 MB.
//
// Besides the Arrangement itself the workspace holds what noding works with
// (the steps of noding): the normalised input, the input points and segments, the
// struts, the curve classes and their pieces, P*, the weld grid, the candidate pairs, the near
// lists, the walks and the ranks. Later steps and the tests read these; only noding writes them.
#pragma once

#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

#include "arr/arrangement.h"
#include "arr/exact.h"
#include "camclip/types.h"
#include "index/boxtree.h"

namespace camclip {
namespace detail {

// Counters of one noding run. eps, maxWeld, chordedArcs and collapsedPaths go to the Report of
// the operation (addToReport); the rest are the counters of Theorem 13 and sizes.
struct NodingStats {
    double eps = 0.0;
    double maxWeld = 0.0;             // largest displacement of an input point by welding
    int    chordedArcs = 0;           // input arcs above the radius cap, made chords (3.2)
    int    collapsedPaths = 0;        // input paths with segments of which none kept a sub-edge,
                                      // or none survived normalisation: a feature below eps (to
                                      // Report::droppedSlivers)
    int    windingOverflow = 0;       // edges whose dw left the range of int16 (the operation
                                      // then fails with InvalidInput)
    std::int32_t pieces = 0;
    std::int32_t vertices = 0;
    std::int32_t liveEdges = 0;
    long long visits = 0;
    // The construction (steps 1 to 6).
    std::int32_t xSegments = 0;       // input segments and struts
    std::int32_t xClasses = 0;
    std::int32_t xPieces = 0;
    long long xPairs = 0;             // candidate pairs of pieces
    long long xCrossings = 0;         // common points of two pieces of different classes
    long long xTouches = 0;           // new vertices at touch points of near-tangent pieces
    long long xStar = 0;              // points of P*
    int    strutPoints = 0;           // struts of rule S-a
    int    strutEnds = 0;             // S-b to a segment end
    int    strutCrossings = 0;        // S-b crossing struts
    int    strutFailures = 0;         // crossing struts whose exact check failed (a kernel
                                      // error, never; counted in kernelErrors too,
                                      // so the run fails)
    long long strutCandidates = 0;    // (point, segment) pairs tested for S-b
    // Steps 7 to 11 and 14.
    std::int64_t maxWeight = 0;       // the largest j_v
    int    weightedVertices = 0;      // vertices with j_v > 0
    long long weightPairs = 0;        // pairs (X, u) of Lemma W tested
    long long cellPairs = 0;          // (piece, vertex) pairs whose cell was intersected exactly
    long long fastPieces = 0;         // pieces whose walk the fast path of cells.cpp gave
    long long fastVertexRuns = 0;     // (piece, vertex) pairs whose runs fastVertexRun gave
    long long groupOrders = 0;        // orders of neighbouring breakpoints the grouping of
                                      // cells.cpp asked for
    long long groupMemoHits = 0;      // of them: taken from its sort's answers instead of X7
    long long keyOrders = 0;          // orders of runs (and of Lemma D's check) decided by the
                                      // vertices' coordinates, more than 2 rho apart (cells.cpp)
    long long runOrders = 0;          // all such orders (the sort's comparisons and the checks)
    long long arcBisectorTwoRoots[2] = {0, 0};   // signs of a bisector on an arc's interval
                                      // whose ends are both its roots (cells.cpp), decided by
                                      // u.x - v.x ([0]) or, when that is 0, u.y - v.y ([1])
    long long xRuns = 0;              // runs of pieces inside cells, before W2
    long long xVisits = 0;            // visits after W2
    int    w2Joins = 0;               // visits joined by W2
    int    walkDefects = 0;           // a walk that does not start at the owner of the piece's
                                      // start, end at that of its end, or whose runs overlap
                                      // (Lemma D: never; counted for gate G3)
    int    subEdges = 0;              // sub-edges made (step 10)
    int    removedEdges = 0;          // removed by the clean-up (step 14)
    // The moves (moves.cpp).
    int    m1Owners = 0;              // input segments taken in phase M1
    int    m1Skipped = 0;             // of them: no walk (every piece in one cell), or T_o empty
    int    m1Moved = 0;               // moved onto a walk of lower keys inside T_o
    int    m1Removed = 0;             // of the moved: a closed walk, moved onto the empty walk
    int    m1Same = 0;                // of the moved: onto the edges and directions it rode on
                                      // (a move that changes nothing, not made)
    int    m1NoWalk = 0;              // H_o held no walk from v_s to v_e
    int    m2Edges = 0;               // edges searched in phase M2
    int    m2Moved = 0;               // edges whose owners moved onto a walk of lower keys
    int    m2Chains = 0;              // of the edges searched: chains of two edges or more
                                      // (moves.cpp chainOf)
    int    m2ChainMoved = 0;          // of the moved: chains of two edges or more
    long long moveInsideTests = 0;    // X10 tests of an edge against an owner's region
    long long moveFastAccepts = 0;    // of the edge-region questions: answered by the bound of
                                      // a line edge against a line region (moves.cpp), no X10
    long long moveBoxRejects = 0;     // edges rejected by the box of the region (a proof)
    long long moveEdgesSeen = 0;      // edges looked at by the searches
    int    moveDefects = 0;           // an owner's walk that is not one chain from v_s to v_e, or
                                      // an edge outside the region of one of its own owners
                                      // (Theorem 9: never; counted, the move is not made), or a
                                      // closed walk that is not empty (never; counted, the
                                      // move onto the empty walk is made)
    int    maxMoveWalk = 0;           // the longest walk an owner or an edge moved onto
    // The checks of Theorem 10, made by moves.cpp only while the test switch
    // setNodingMoveCheckForTest is on (gate G6), by brute force over every edge.
    long long m1Checked = 0;          // owners whose search was checked
    long long m1CheckDiffs = 0;       // a search that found a walk where the brute force found
                                      // none, or none where it found one, or another bottleneck,
                                      // or a longer walk, or an edge outside H_o: 0
    long long m2ChainChecked = 0;     // chains of two edges or more whose search was checked at
                                      // their turn
    long long m2ChainCheckDiffs = 0;  // of them: an answer that differs from the brute force, as
                                      // m1CheckDiffs: 0
    long long m2Checked = 0;          // edges checked after M2
    long long m2CheckViolations = 0;  // live edges with a non-strut owner whose H_e still holds a
                                      // walk between their ends: 0
    // Kernel errors: a predicate of arr/exact.h that met a point that does
    // not exist or a value that is not finite (xKernelErrors), or a rounded crossing or cut point
    // that is not finite. Never inside the domain (Theorem 14 (a), (b)); node and
    // construct() fail with Status::InvalidInput when it is not 0.
    long long kernelErrors = 0;
    // The rotation (computeRotation).
    long long fanComparisons = 0;     // X8 comparisons made to sort the fans
    int    fanTies = 0;               // two ends of one fan on one ray (K5: never)
};

// The hash grid of the weld: cells of 2 eps (eps / 2 before, which
// made a query of radius eps look at 25 cells, almost all empty). near() lists the vertices
// within a radius of a point, in doubles, with a margin; every decision on the vertices it lists
// is exact (weld.cpp, cells.cpp), and the radii asked are far above what the decisions need.
class WeldGrid {
public:
    void reset(double cell, std::size_t expected);
    void clear();
    void insert(const std::vector<Vertex>& vertex, std::int32_t id);
    // Appends to out every vertex other than `self` whose distance from p is at most `radius`
    // (a multiple of the cell, at most a few), and maybe a few a little farther: the test is
    // in units of the cell, in doubles.
    void near(const std::vector<Vertex>& vertex, Point p, double radius, std::int32_t self,
              std::vector<std::int32_t>& out) const;
    // A vertex whose point is p (== on both coordinates), -1 if none: one cell.
    std::int32_t at(const std::vector<Vertex>& vertex, Point p) const;
    std::size_t bytes() const;
    void release();

private:
    struct Slot {
        std::int64_t cx = 0, cy = 0;
        std::int32_t head = -1;       // -1: empty
    };
    std::int64_t cellOf(double v) const;
    std::size_t  slotOf(std::int64_t cx, std::int64_t cy) const;
    std::int32_t headOf(std::int64_t cx, std::int64_t cy) const;
    void         grow();

    bool         occupied(std::size_t i) const { return (m_bits[i >> 6] >> (i & 63)) & 1u; }
    void         rebuildBits();

    double                    m_cell = 0.0;
    double                    m_inv = 0.0;
    std::vector<Slot>         m_slot;
    // One bit per slot, set when the slot holds a cell: a lookup of an empty cell, the
    // common case of a query, stops at its home slot's bit, which stays in the cache, without
    // reading the table.
    std::vector<std::uint64_t> m_bits;
    std::vector<Slot>         m_spare;  // the other table of grow(), kept with its capacity
    std::vector<std::int32_t> m_next;  // per vertex: next vertex in its cell
    std::size_t               m_used = 0;
};

// ---- The construction (steps 1 to 6). Everything is exact
// (arr/exact.h).

// A segment of the construction: a segment of a normalised input path, or a strut.
// Its exact curve is XCurve::segment(a, b, bulge) (a != b), in the local frame.
struct XSeg {
    Point        a, b;
    double       bulge = 0.0;
    std::int32_t path = -1;           // the input path; -1 for a strut
    std::int32_t seg = -1;            // the segment of the normalised path; for a strut, its
                                      // index in Workspace::xstrut
    std::int32_t pa = -1, pb = -1;    // the input points of the ends (Workspace::xpoint), -1
                                      // for the far end of a crossing strut
    std::int32_t va = -1, vb = -1;    // the vertices of the ends
    std::int32_t cls = -1;            // its curve class
    std::uint8_t channel = 0;
    Role         role = Boundary;
    Tag          tag;
    Box          box;                 // holds the segment
};

// An input point: a distinct point of the normalised input, in the local frame,
// in the order of its first row.
struct XInputPoint {
    Point        p;
    std::int32_t row = -1;            // its first row of Arrangement::original
    std::int32_t vertex = -1;
};

// The strut rules a strut comes from.
enum StrutRule : std::uint8_t {
    StrutPoints = 0,                  // S-a: two input points within delta_M = 3/2 eps
    StrutEnd = 1,                     // S-b: a point to the end of a segment whose foot is within eps of it
    StrutCross = 2                    // S-b: the crossing strut, from a point across a segment
};

struct XStrut {
    std::uint8_t rule = StrutPoints;
    std::int32_t from = -1;           // the input point p it starts from (Workspace::xpoint)
    std::int32_t to = -1;             // the input point it ends at; -1 for StrutCross
    std::int32_t target = -1;         // S-b: the input segment (Workspace::xseg); -1 for S-a
    Point        p, q;                // its ends: p, and the other input point or E
    std::int32_t seg = -1;            // its XSeg
};

// A curve class (graft G-c): the segments whose exact curves are equal and that
// overlap, chained. Its curve is that of its first segment. Its pieces are
// Workspace::xpiece[firstPiece .. firstPiece + pieces).
struct XClass {
    XCurve       curve;
    std::int32_t firstPiece = 0, pieces = 0;
    std::int32_t firstSeg = 0, segs = 0;    // its segments: Workspace::xclassSeg[firstSeg ..)
};

// A piece: the part of its class's curve from x.s to x.e between two consecutive
// cut points (owner-interval ends and x-extremes strictly inside the union of the owner
// intervals), covered by at least one owner. On a line it runs in increasing x (increasing y on
// a vertical line); on a circle it runs counter-clockwise inside one half (x.half).
struct XPieceRec {
    XPiece       x;
    std::int32_t cls = -1;
    std::int32_t v0 = -1, v1 = -1;    // the vertices of x.s and x.e
    std::int32_t endSeg[2] = {-1, -1};  // 2 seg + end of the segment end each end is, -1 for an
                                        // x-extreme
    std::int32_t firstOwner = 0, owners = 0;   // Workspace::xowner[firstOwner ..)
    Box          box;                 // holds the piece
};

// An owner of a piece: a segment that runs over it, in this direction along it (+1: from x.s to
// x.e).
struct XOwnerRef {
    std::int32_t seg = -1;
    std::int8_t  dir = 1;
};

// A point of P*. A piece end: piece a, end `index` (0: x.s, 1: x.e), b = -1.
// A crossing: common point `index` of the curves of pieces a < b (XPoint::meet of their curves,
// in that order), on both. vertex: the vertex its correctly rounded double was welded to.
struct XStar {
    std::int32_t a = -1, b = -1;
    std::int8_t  index = 0;
    std::int32_t vertex = -1;
};

// A visit of a piece to a vertex (joined by W2 in step 9): the maximal part
// of the piece from `in` to `out` (in the piece's order, both references to conditions of the
// cell of `vertex`, XBreak in arrangement.h) whose open intervals between breakpoints lie in the
// cell.
struct XVisit {
    std::int32_t piece = -1, vertex = -1;
    XBreak       in, out;
};

// The scratch of the moves (moves.cpp), kept with its capacity.
struct XMoveScratch {
    std::vector<std::int32_t> adjStart, adj;          // per vertex: its edges, ascending
    std::vector<std::int32_t> segEdgeStart, segEdge;  // per segment: the edges of its walk
    std::vector<std::int8_t>  segEdgeDir;             // its direction along each
    std::vector<std::int32_t> order;                  // the order of a phase
    std::vector<std::int32_t> vStamp, vBest, vPar, vDist, queue;   // per vertex, per search
    std::vector<std::int32_t> eStamp;                 // per edge: the search that tested it
    std::vector<std::int8_t>  eInside;                // and its answer
    std::vector<std::pair<std::int32_t, std::int32_t>> heap;
    std::vector<std::int32_t> path;                   // the walk found, edges from s to t
    std::vector<std::int8_t>  pathDir;                // +1: run from its v0 to its v1
    std::vector<std::int32_t> recs, segs;             // owners of the edge M2 moves
    std::vector<std::int8_t>  dirs;
    std::vector<std::int32_t> chain, chainExt;        // the chain of an edge in M2
    std::vector<std::int8_t>  chainDir, chainExtDir;
    std::vector<std::pair<std::int32_t, int>> recWant, recHave;   // owner records compared
    std::vector<XCurve>       regions;                // the segments of T_e
    std::vector<Box>          regionBoxes;
    std::vector<std::int32_t> regionIds;              // and their point-set ids (segRegion)
    std::vector<std::int32_t> segRegion;              // per segment: the least segment with the
                                                      // same N(S, R) (same points, either way)
    std::vector<std::int32_t> cacheTag;               // per edge, two slots: a region id tested
    std::vector<std::int8_t>  cacheVal;               // and whether the edge lies inside it
    // The primitives of the drawings of the edges tested (edgePrims), made once per edge: the
    // drawings do not change during the moves. primAt[e]: the first in prims, -1 if not
    // made yet; primN[e]: how many.
    std::vector<std::int32_t> primAt;
    std::vector<std::int8_t>  primN;
    std::vector<XPrim>        prims;

    void clear();
    std::size_t bytes() const;
    void release();
};

// Chains of input segments of an offset that went into noding as one chord each
// (offset/votes.cpp). The chord of chain c carries Tag::path firstTag + c; the chain's own
// segments are seg[first[c] .. first[c + 1]), in the direction of the chord, each as a vertex: its
// start (original coordinates), its bulge as normalisation leaves it, and its tag. The chain ends
// at the chord's end. Extraction writes them in place of the chord, as the runs on their own
// edges would be written.
struct ChordChains {
    std::int32_t firstTag = 0;
    std::vector<std::int32_t> first;
    std::vector<camclip::Vertex> seg;
    // The chain whose chord carries tag, -1 if none.
    std::int32_t chainOf(const Tag& tag) const
    {
        const std::int32_t c = tag.path - firstTag;
        return c >= 0 && static_cast<std::size_t>(c) + 1 < first.size() ? c : -1;
    }
};

struct Workspace {
    Arrangement arr;

    // Input after normalisation, one entry per input path of the call.
    std::vector<Path>         normalized;
    std::vector<Path>         pathPool;     // cleared paths kept with their capacity
    std::vector<camclip::Vertex> normSplit, normKept;   // scratch of normalizePath
    std::vector<std::uint8_t> inputChannel;
    std::vector<Role>         inputRole;
    // Vertex id of every vertex of every normalised path: pathVertex[firstPathVertex[i] + j], the
    // vertex its input point was welded to (the original rows, G15).
    std::vector<std::int32_t> firstPathVertex;
    std::vector<std::int32_t> pathVertex;
    WeldGrid                  grid;
    WeldGrid                  nearGrid;     // the near lists of computeWeights (cell 3/2 eps)
    std::vector<std::int32_t> nearList;     // scratch of the weld and the near lists
    std::vector<Point>        scratchP;

    // The construction (steps 1 to 6). xseg holds the input
    // segments first (xinputSegs of them), then the struts.
    std::vector<XInputPoint>  xpoint;
    std::vector<std::int32_t> xpointOfRow;  // per row of Arrangement::original: its input point
    std::vector<XSeg>         xseg;
    std::int32_t              xinputSegs = 0;
    std::vector<XStrut>       xstrut;
    std::vector<XClass>       xclass;
    std::vector<std::int32_t> xclassSeg;    // the segments of each class, in index order
    std::vector<XPieceRec>    xpiece;
    std::vector<XOwnerRef>    xowner;
    std::vector<XStar>        xstar;
    std::vector<std::pair<std::int32_t, std::int32_t>> xpairs;   // candidate pairs of pieces
    std::vector<Box>          xbox;         // scratch: boxes for xtree
    BoxTree                   xtree;
    std::vector<std::int32_t> xscratchA, xscratchB, xscratchC;
    std::vector<std::pair<std::int32_t, std::int32_t>> xscratchPairs;
    // Per segment the least segment with the same three doubles either way round ((a, b, bulge)
    // or (b, a, -bulge)): made by buildClasses, used by moveOwners as its region ids.
    std::vector<std::int32_t> xcopyOf;
    // Scratch of sortPairs.
    std::vector<std::int32_t> xpairCount;
    std::vector<std::pair<std::int32_t, std::int32_t>> xpairSorted;
    // Steps 7 to 11 and 14. The weight index of vertex v is
    // arr.vertex[v].j. xnear: per vertex, the vertices within 3/2 eps of it in increasing order
    // (xnear[xnearStart[v] .. xnearStart[v + 1])), a superset of those whose power bisector can
    // bound its cell. xstarAt: the entries of P* grouped by the vertex they were welded to
    // (xstarAt[xstarStart[v] .. xstarStart[v + 1])). xvisit: the walks, piece by piece
    // (xvisit[xwalkStart[p] .. xwalkStart[p + 1]), W2 applied). xrank: per segment of xseg, the
    // rank of an input segment (the order (channel, path, segment)) or the key of a
    // strut.
    std::vector<std::int32_t> xnearStart, xnear;
    std::vector<std::int32_t> xstarStart, xstarAt;
    std::vector<XVisit>       xvisit;
    std::vector<std::int32_t> xwalkStart;
    std::vector<std::int32_t> xrank;
    std::vector<XVisit>       xruns;        // scratch: the runs of one piece
    std::vector<Box>          xvbox;        // scratch: vertex boxes for xvtree
    BoxTree                   xvtree;
    std::vector<std::int32_t> fanScratch;   // scratch of computeRotation
    std::vector<XRay> fanRay;               // computeRotation: the ray of each edge end (by id)
    // The moves (moves.cpp). xownerSeg: per record of arr.owner, its
    // segment of xseg (records are appended by moves; a record taken off an edge stays in the table,
    // unlinked). xmove: per segment of xseg, what phase M1 did with it (MoveResult, noding.h).
    std::vector<std::int32_t> xownerSeg;
    std::vector<std::int8_t>  xmove;
    XMoveScratch              xmv;

    NodingStats stats;

    // Set by the offset while it extracts a result noded with chords (ChordChains); else null.
    const ChordChains* chords = nullptr;

    // Empties everything and keeps the capacity.
    void clear();
    // The memory held, from the capacities.
    std::size_t bytes() const;
    // Gives the memory back.
    void release();
};

// The workspace of the calling thread.
Workspace& threadWorkspace();

// Sorts pairs (a, b) with 0 <= a < count increasingly, by a, then b: the order std::sort gives
// them, made by counting a. The scratch is ws.xpairCount and
// ws.xpairSorted; v must be neither.
void sortPairs(Workspace& ws, std::vector<std::pair<std::int32_t, std::int32_t>>& v, std::size_t count);

inline constexpr std::size_t workspaceLimit = static_cast<std::size_t>(64) << 20;

// The end of an operation: a workspace above limit bytes is released.
// Returns true if it was.
bool endCall(Workspace& ws, std::size_t limit = workspaceLimit);

} // namespace detail
} // namespace camclip
