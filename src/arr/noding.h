// CamClip v1. SPDX-License-Identifier: MIT
//
// Noding: from input paths to an arrangement whose live edges have exact drawings that are
// planar by construction. The manual's chapter "How CamClip Works: The Arrangement" gives the
// method, its steps 1 to 15 and the proofs cited here; this header is its contract for the labels
// and the extraction. Implemented by normalize.cpp, pieces.cpp, struts.cpp, weld.cpp,
// noding.cpp, cells.cpp, merge.cpp, moves.cpp, drawing.cpp, rotation.cpp and exact.cpp.
//
// Input inside the domain of options.h only: a path outside it is refused
// with Status::InvalidInput and an empty arrangement. Input whose points are all one point gets
// the eps of the box of the domain's smallest extent about that point, never 0.
//
// node() runs steps 1 to 15 once, the moves (steps 12 and 13) included: no round, no repair, and no Status::Fallback.
//
// ---- What node() hands over. Lengths in units of eps = Workspace::stats.eps, in
// the local frame (Arrangement::origin subtracted); rho = 11/16.
//
//   Vertices (Arrangement::vertex): doubles; each with its class, its original row (or -1) and
//     its weight index j (its power at X is |X - v|^2 - j eps^2 2^-96). Its cell C(v) is the set
//     of points within rho of v of which v is the owner (least power; ties to the smaller index).
//   Live edges (Arrangement::edge without EdgeRemoved): v0 != v1, the curve class and the piece,
//     the two joints as exact references (Edge::b at v0, Edge::a at v1; edgeJoint gives the exact
//     point, edgeJointApprox a rounded one for output only), the owners with their directions
//     along v0 -> v1, dw per channel (crossing the edge from its right to its left adds dw) and
//     its key (the least rank of its non-strut owners and the least key of its strut owners).
//   The drawing of an edge (edgePrims): the spoke [v0, b], the part of its piece from b to a
//     (empty when b = a), the spoke [a, v1]; exact objects of arr/exact.h (XPrim).
//   The rotation system (computeRotation, on demand): at every vertex the counter-clockwise
//     order of its edge ends, by X8 on the joints.
//   Predicates: X8 (fans) and X9 (ray sums) of arr/exact.h, on the primitives of edgePrims.
//   Status: Ok or InvalidInput only. InvalidInput: input outside the domain, refused options, a
//     dw beyond int16, a kernel error (NodingStats::kernelErrors: a predicate that met
//     a point that does not exist or a value that is not finite, which inside the domain never
//     happens, Theorem 14), or a move defect (NodingStats::moveDefects: a step of the moves
//     whose premise Theorems 9 and 10 prove, not met; never). Never a silent answer from a failed predicate or a broken premise.
//
// ---- What holds after node() returns Ok (the labels may rely on it unchecked).
//
//   K1  (planar) two live edges' drawings meet only at a common end vertex, and there only their
//       spokes meet, only at the vertex. Every drawing is a simple path. (Theorem 1.)
//   K2  (shape) a drawing is the spoke [v0, b], a part of one exact curve from b to a, and the
//       spoke [a, v1]; v0 != v1. (Steps 9, 10.)
//   K3  (monotone primitives) each spoke is a segment; each curve part is strictly monotone in x
//       or a vertical segment (it lies in one piece). The drawing as a whole need not be
//       monotone, and [v0.x, v1.x] is not its x-range.
//   K4  (joints) at a joint the spoke and the curve part leave in different directions.
//       (Lemma F.)
//   K5  (fans) the spokes at a vertex lie on pairwise different rays from it: X8 never returns 0
//       for two different edge ends (NodingStats::fanTies is 0). (Theorems 1, 3.)
//   K6  (separation) every vertex is at least 1/4 - 2^-48 from every drawing that does not end
//       at it. (Lemma A, Theorem 12.)
//   K7  (balance) at every vertex, dw summed over the live edge ends, signed by direction (+ at
//       v1, - at v0), is zero in each channel. (Step 10; the clean-up removes only edges with
//       dw 0.)
//   K8  lenses and multi-edges are allowed: two live edges may share both vertices; there are
//       no loops (v0 = v1).
//   K9  (labels) for every point q on no drawing that is farther than 4 from every input segment,
//       the winding number of the live edges (weighted by dw) about q is, in each channel, the
//       winding number of the input paths about q (Open paths and struts count 0). (Theorem 8
//       gives it beyond 3 rho = 33/16 before the moves; Theorem 9 keeps it beyond R = 4 after
//       them: every move takes its owners from a walk to a walk inside T_o = N(S_o, 4) of each,
//       and a closed curve inside T_o winds about no point outside it, Lemma N.)
//   K10 (distances, Theorem 12) a vertex is within 0.523 of every point of P* that it owns (every
//       input point, cut point, strut end and crossing of two pieces); an end vertex of an edge
//       is within rho of its joint, which lies on the edge's piece; a drawing lies within rho of
//       its piece; any two vertices are more than 1/2 apart (R1, exact); an input point moves by
//       welding at most 1/2 (Report::maxWeld); every edge an owner o rides on lies in
//       T_o = N(S_o, 4) (X10 on every primitive of its drawing), or is an edge of o's own walk
//       (which lies in N(S_o, rho)).
//   K11 (merge; Theorems 9 to 11) the
//       owners of an edge are the segments (and struts) that ride on it, each with its direction
//       along v0 -> v1 (Workspace::xownerSeg gives each record's segment); every input segment
//       rides on one walk from the owner of its start point to the owner of its end point (the
//       empty walk when the two are one vertex), so K7 holds. What phases M1 and M2 leave
//       (Theorem 10), exactly:
//       (M1) every input segment o whose walk is not empty and whose T_o is usable (a line, or an
//            arc of at most half a turn: Lemma N) either moved (Workspace::xmove MoveMoved or
//            MoveRemoved) onto a walk of edges inside T_o with keys below the rank of o, or
//            at its turn the edges inside T_o with keys below its rank held no walk from v_s to
//            v_e (MoveNoWalk);
//       (M2) for every live edge e with an owner other than a strut, the edges other than e that
//            lie inside T_o for every such owner o and have a key below key(e) hold no walk
//            between the ends of e;
//       (M2c) at the turn of every edge e of M2 that did not move, those edges held no walk
//            between the ends of the chain of e (the longest walk through e whose inner
//            vertices carry no other edge with an owner and whose edges all carry the records of
//            e; a chain that moves leaves all its edges with no owner).
//       (T11) (Theorem 11) let o be an input
//            segment with a usable T_o and Pi a chain of consecutive segments of one input path,
//            each of rank below o's, with every point of S_o within delta_M = 3/2 of Pi, the part
//            of Pi between the points nearest to the ends of S_o within 3/2 of S_o, the ends of
//            S_o within 3/2 of Pi (Q1, Q2), and no segment of Pi moved in M1 (Q3). v_s and v_e are
//            the owners of the end points of S_o (not the vertices they are welded into: a later
//            vertex can own a welded point). Then (a) if o's walk is not
//            empty (v_s != v_e), o moved in M1; if it is empty (v_s = v_e, which Q1 to Q3 do not
//            exclude: a copy segment shorter than 1/2 can have both end points owned by one
//            vertex), o rides on no edge before or after the moves and M1 skipped it
//            (MoveSkipped), so (b) to (d) hold with nothing to say; (b) o rides only on edges
//            inside T_o with keys below its rank; (c) every edge of o's walk before the moves that
//            carried o and no other record is removed; (d) an edge of that walk that carried o
//            and struts only is removed unless a later move put a segment on it again: any move
//            whose region holds the edge and whose key limit is above the struts' key (o itself,
//            when its walk of M1 runs over it; a segment of higher rank whose walk of M1 runs over
//            it; or the owners of an edge of M2).
//            No hypothesis on angles, widths or crossings is needed for (a) to (d), and nothing
//            more is proven in any class.
//       What K11 does NOT say: that near-coincident copies behave as one edge, or that the faces
//       between them lie near the copy's corners. That is false inside the class of (T11): at an
//       acute corner of an inward offset by d the source corner lies d / sin(theta / 2) from the
//       offset corner, and the offset never rides on an edge at the source corner's vertex once
//       that exceeds 4.523 (Proposition 11b), so a thin face between them reaches about
//       that far, without bound as theta -> 0. Not proven either, and measured: in a short
//       feature narrower than 3 eps a copy segment can move onto the opposite wall (a lower key
//       inside T_o) that is not a Pi of it, and ride along the whole feature without its Pi; at
//       a copy's corner a face can stay between strut walks; where an input crosses itself or a
//       third path, the copy of one crossing segment can ride on the walk of the other, near a
//       corner of the copy in every run measured. Outside the class of (T11) (copies farther
//       apart than 3/2, chains of copies, stretches that part without an input point, small arcs
//       over half a turn) nothing is claimed either; G6 measures copies of copies and copies at 2
//       to 3 eps and reports the faces they leave.
//       What the labels may assume, then, and nothing more: thin faces may exist anywhere, between
//       copies too, and need no special case; each is an ordinary face of the planar map (K1 to
//       K8), traced and labelled like any other, and its label (the winding number of the live
//       edges weighted by dw, Theorem 4) is the input's winding number at every point of it that
//       is farther than 4 from every input segment (K9). Nothing is promised about the size,
//       shape or place of a face; extraction drops the result loops that are slivers (G12).
//   K12 (determinism and scale) the output is a function of the input doubles and the options
//       alone (tree or all pairs, a fresh or a used workspace give the same result), and scaling
//       the input (and a caller's eps) by 2^k inside the domain scales every vertex exactly and
//       leaves every index, weight, joint, key and owner unchanged. (Theorem 14; the orientations
//       of the square group are not such a symmetry: the cuts at x-extremes and the tie rules
//       depend on the axes.)
//
// Removed edges stay in the table with EdgeRemoved set: the clean-up (step 14) removes an edge
// whose dw is zero in every channel and whose owners are all Boundary or Strut (an edge left
// with no owner by the moves among them).
#pragma once

#include <cstddef>
#include <cstdint>

#include "arr/exact.h"
#include "arr/longdouble.h"
#include "arr/workspace.h"
#include "camclip/options.h"
#include "camclip/types.h"

namespace camclip {
namespace detail {

// One input path of the call.
struct NodingPath {
    const Path*  path = nullptr;
    std::uint8_t channel = 0;         // operand index, 0 or 1
    Role         role = Boundary;
    bool         loopOfRegion = false; // a loop of a region the caller found inside the domain as a
                                       // whole (inDomain(Region)): on its own it may be smaller
                                       // than the floor of the domain, so the per-path domain
                                       // check of prepareInput is not made
};

// The eps of a run is (eps > 0 ? eps : the automatic eps of the joint box) times epsScale,
// raised to the floor of the joint box if below it. An eps that is negative or not
// finite, an epsScale that is not a power of two (a finite positive number whose mantissa is 1),
// and a product beyond DBL_MAX are refused with Status::InvalidInput. A caller's eps is honoured
// as given: scaling the input and the caller's eps by
// one power of two scales the result exactly (G14).
struct NodingOptions {
    double eps = 0.0;                 // 0: automatic for the joint box; negative: refused
    double epsScale = 1.0;            // a power of two, else refused. Attempt 2 of the driver
                                      // passes the eps attempt 0 used (NodingStats::eps) and 16
    std::int32_t allPairsBelow = 48;  // fewer pieces: all pairs instead of the tree (5.3)
};

// The whole of noding into ws (cleared first), step by step: construct() (steps 1 to 6), the
// weights (step 7, computeWeights), the cells and the walks (steps 8 and 9, computeCellVisits),
// the sub-edges (steps 10 and 11, buildSubEdges), the moves (steps 12 and 13, moveOwners) and
// the clean-up (step 14, cleanUpEdges). One pass; it returns Status::Ok, or Status::InvalidInput
// (and an empty arrangement, with NodingStats::eps, windingOverflow, kernelErrors and moveDefects
// kept) for input outside the domain (options.h), for the options refused above, for a dw beyond
// int16, for a kernel error and for a move defect. K1 to
// K12 above hold after it.
Status node(const NodingPath* paths, std::size_t count, const NodingOptions& options,
            Workspace& ws);

// The counters that belong to Report: eps, maxWeld, chordedArcs, and the input paths
// that vanished under eps (collapsedPaths, added to droppedSlivers: a path all of whose points
// lie in one cell is a feature below eps).
void addToReport(const NodingStats& stats, Report& report);

// drawing.cpp. The exact primitives of the drawing of edge e in order from v0 to v1 (K2): the
// spoke [v0, b] (XPrim::spoke(v0, b)), the curve part from b to a (XPrim::part, left out when
// b = a) and the spoke [a, v1] (XPrim::spoke(v1, a)). Returns their number, 2 or 3.
int edgePrims(const Workspace& ws, std::int32_t e, XPrim out[3]);
// The joint of edge e at its end `end` (0: b, at v0; 1: a, at v1), exact.
XPoint edgeJoint(const Workspace& ws, std::int32_t e, int end);
// The joint rounded to doubles (X2): for output and reports only, never for a decision.
Point edgeJointApprox(const Workspace& ws, std::int32_t e, int end);

// rotation.cpp. The rotation system: Arrangement::fanStart and fan (arrangement.h), the ends of
// the live edges at every vertex in counter-clockwise order of their spokes from the direction
// (1, 0), by X8 on their joints. Counts NodingStats::fanComparisons and fanTies (0 by K5).
void computeRotation(Workspace& ws);

// ---- The steps, in the order node() runs them. Exposed for the tests and for callers that
// put constructed curves into the arrangement (offsets, sweeps) between them.

// normalize.cpp. Step 1: checks the input, computes the joint box, eps, the origin, normalises
// every path and records the original points.
Status prepareInput(const NodingPath* paths, std::size_t count, const NodingOptions& options,
                    Workspace& ws);

// ---- The construction (steps 1 to 6): the first part of
// node(). Every decision is exact (arr/exact.h). What holds after construct() returns Status::Ok:
//
//   R1   any two vertices are more than 1/2 apart, in the local frame, exactly (X3).
//   C1   (classes) two segments of Workspace::xseg whose exact curves are equal and whose
//        point sets have more than a point in common are in one class; the segments of a class
//        have one exact curve. Two segments with one curve in different classes meet at most
//        in common ends.
//   C2   (pieces) the pieces of a class are cut at every end of a segment of the class and at
//        the x-extremes of its circle strictly inside their union; each is a vertical segment,
//        a segment strictly monotone in x, or an arc inside one half of its circle. Every
//        segment is the union of the pieces it owns, which follow each other along it.
//   C3   (struts) the struts of rules S-a and S-b are all made, once each; a
//        crossing strut [p, E] crosses the curve of its target segment exactly once, on the
//        segment within eps / 16 of the foot f of p, with |E - f| <= 1/4. A crossing strut
//        whose exact check fails is a kernel error: counted (NodingStats::strutFailures and
//        kernelErrors), and the run fails.
//   P1   P* (Workspace::xstar) holds every piece end and every common point of two pieces of
//        different classes; each was rounded correctly (X2) and welded at 1/2, so each lies
//        within 1/2 + 1/45 of its vertex.
//
// Vertices are welded in the order of the steps: the input points (class 0, in the order of
// their first row), the x-extremes that cut a class (class 1), the far ends of crossing struts
// (class 3), the crossings (class 2, in the order of the candidate pairs). Status::InvalidInput
// as node() for input outside the domain or refused options, and for a kernel error (a
// crossing or a crossing strut that a failed predicate would drop; NodingStats::kernelErrors).
Status construct(const NodingPath* paths, std::size_t count, const NodingOptions& options,
                 Workspace& ws);

// weld.cpp. Step 2: the vertex for point p, exactly: the nearest vertex within
// eps / 2 (X3; nearest by the exact power comparison, ties: smaller x, then y), else p becomes a
// new vertex of class cls with the original row orig (and weight index 0).
std::int32_t weldExact(Workspace& ws, Point p, std::uint8_t cls, std::int32_t orig, bool* created);

// pieces.cpp. Step 2: the distinct input points (Workspace::xpoint) welded in the
// order of their first row, and the input segments (Workspace::xseg).
void weldInputPoints(Workspace& ws);
// pieces.cpp. Step 3 over every segment of Workspace::xseg (input segments and
// struts): curve classes, pieces and their owners; the x-extremes that cut a class are rounded
// (X2) and welded (class 1). The far ends of crossing struts must be welded after this (class 3),
// then resolvePieceEnds() gives every piece its end vertices and P* its piece ends.
void buildClasses(Workspace& ws);
void resolvePieceEnds(Workspace& ws);
// The box that holds the segment (a, b, bulge), |bulge| <= 1, grown by margin.
Box xSegmentBox(Point a, Point b, double bulge, double margin);
// The exact point of a P* entry.
// Whether the pieces P and Q lie on lines (Segment curves with bulge 0) and have a common end
// that is a double point (in at): then two such lines that are not one meet exactly there.
bool xSharedLineEnd(const XPiece& P, const XPiece& Q, Point& at);
// Whether one of the pieces P and Q lies on a line and the other on a circle (Segment curves),
// they have a common end at that is a double point and a stored end of both segments, and they
// leave it at an angle of more than half the sweep of the arc piece (the proof is in pieces.cpp), or
// in clearly opposite directions (the cosine of the angle between the direction of the
// line piece away from at and the tangent of the arc piece away from at below -1/2, in doubles
// whose error is far below that margin). Then at is their only common point: the line meets the circle at at and at most at one more point q = at + tau w (w the
// direction of the line piece away from at); q is on the line piece only if tau > 0, and on the
// arc piece (at most half a turn from at) only if (q - at).t >= 0, t the arc's tangent away from
// at, which for tau > 0 needs w.t >= 0.
bool xSharedEndApart(const XPiece& P, const XPiece& Q, Point& at);
// For the tests only (per thread): the bound by the arc's sweep on (default) or off. Off, only clearly
// opposite directions are used; no result depends on it.
void setSharedEndCornerBoundForTest(bool enabled);
// Two arc pieces with a common stored end that leave it apart and so meet only there (pieces.cpp):
// the angle between their directions away from it exceeds the sum of their half sweeps, or of the
// smaller bounds by the second common point of their circles (tangent circles: any sweeps).
bool xSharedEndArcsApart(const XPiece& P, const XPiece& Q, Point& at);
// For the tests only (per thread): the bound by the second common point on (default) or off. Off,
// only the half sweeps are used; no result depends on it (where it decides, the exact path finds
// the same).
void setSharedEndMeetBoundForTest(bool enabled);
// The end X of a piece in long double, within err of the exact point: a double point (err 0) or
// an x-extreme of a segment's circle (from its centre and radius, within 4 circleSlack). False
// for any other point.
bool xEndApprox(const XPoint& X, Ld& x, Ld& y, Ld& err);
// The circle of the segment (a, b, bulge), bulge != 0, in long double: its centre (cx, cy) and
// radius r each within err of the exact ones (circleSlack). False where not finite.
bool xCircleApprox(Point a, Point b, double bulge, Ld& cx, Ld& cy, Ld& r, Ld& err);
// The same for two whole segments (a1, b1, bulge1) and (a2, b2, bulge2), |bulge| <= 1: true if
// they have a stored end in common, leave it apart as above, and so meet only there.
bool xSegmentsMeetOnlyAtSharedEnd(Point a1, Point b1, double bulge1, Point a2, Point b2, double bulge2);
XPoint xStarPoint(const Workspace& ws, const XStar& s);

// struts.cpp. Step 4: the struts of rules S-a and S-b, appended to
// Workspace::xseg; weldStrutEnds welds the far ends of the crossing struts (class 3).
void buildStruts(Workspace& ws);
void weldStrutEnds(Workspace& ws);

// noding.cpp. Steps 5 and 6: the candidate pairs of pieces, and the exact crossing
// pass: every common point of two pieces of different classes joins P*, rounded correctly and
// welded (class 2).
void crossingPass(Workspace& ws, std::int32_t allPairsBelow);

// ---- Steps 7 to 11 and 14. Lengths in eps; rho = 11/16;
// q = eps^2 2^-96 the weight quantum; pi_v(X) = |X - v|^2 - j_v q.
//
// cells.cpp, step 7. The weights: for each vertex v in index order, j_v (Vertex::j) is the
// least integer >= 0 such that pi_v(X) = pi_u(X) for no point X of P* within rho of v and no
// earlier vertex u within rho of X (X4, exact). After it (Lemma W, Lemma C):
//   W   j_v <= 14 |P* cap D(v, rho)| (at most 14 vertices lie within rho of a point, by R1, and
//       each pair (X, u) forbids one value), so every weight is below eps^2 2^-48;
//   C   every point X of P* lies in the interior of the cell of exactly one vertex o(X), the
//       vertex of least power (strictly), in the closure of no other cell, and |X - o(X)| <
//       0.523: the nearest vertex has power at most (1/2 + 1/45)^2 (P1), a vertex beyond rho
//       has more than rho^2 - 2^-48, and the vertices within rho differ in power at X.
// The cell of v is C(v) = {p : |p - v| <= rho, pi_v(p) < pi_u(p) for u < v, pi_v(p) <= pi_u(p)
// for u > v}: the points within rho of v that v owns (least power, ties to the smaller index).
void computeWeights(Workspace& ws);
// For gate G4w only: computeWeights leaves every j_v at 0 while this is false (the mutation
// check of the gate). Per thread; true by default.
void setNodingWeightsForTest(bool enabled);
// For the tests only (per thread): the fast paths of noding on (default) or off: the walks of
// a piece whose ends lie in two cells (fastLineVisits, fastArcVisits) and the runs of a line
// piece in the cell of a vertex with no near vertex within 2 rho (fastVertexRun). Off, every
// walk and every (piece, vertex) pair takes the general path; no result depends on it.
void setNodingFastPathsForTest(bool enabled);
bool nodingFastPaths();
// For the tests only (per thread): the shortcuts of the cell walks on (default) or off: the
// sort's answers of X7 kept for the grouping of breakpoints, the piece's direction found once
// per piece, the orders of runs of vertices more than 2 rho apart on the key axis taken from
// the vertices, and the comparisons with rho of an x-extreme of P* in computeWeights decided in
// long double (X5) where clear of rho by more than their error. Off, every order is a decision
// of X7 and every such comparison one of X5 as written; no result depends on it.
void setCellShortcutsForTest(bool enabled);
// The index (XPoint::meet) of the root of the circle of the disc D(v, rho) that an arc piece on
// the circle (c, R) leaves by ahead of q (dirSign +1) or enters by behind it (dirSign -1), q
// within rho of v: (qx, qy) within qErr of q, (chx, chy) the chord e - s of the piece within chErr.
// False where the margins of the decision do not exceed the errors (cells.cpp gives the proof).
bool xArcRootIndex(Ld qx, Ld qy, Ld qErr, Ld chx, Ld chy, Ld chErr, Point c, double R, Point v, int dirSign,
                   std::int8_t& index);

// cells.cpp, steps 8 and 9. For every piece and every vertex within rho of it (boxes, then a
// distance in long double with a margin far above its error), the exact breakpoints of the piece
// against the disc of C(v) and the power bisectors of v with the vertices within 3/2 (X6), in
// order along the piece (X7); the sign of every condition on every open interval between them
// (cells.cpp); the maximal runs inside C(v) are its visits. Per piece the
// visits are ordered along it and consecutive visits of one vertex joined (W2): the walk
// (Workspace::xvisit, xwalkStart). After it (proven; checked and counted in
// NodingStats::walkDefects, 0 by the proof):
//   D   the visits of a piece are disjoint and ordered along it; the first starts at the piece's
//       start and is a visit of its owner o(s), the last ends at its end and is one of o(e).
void computeCellVisits(Workspace& ws);
// The exact point of a breakpoint of piece `piece` against the cell of `vertex`.
XPoint xBreakPoint(const Workspace& ws, std::int32_t piece, std::int32_t vertex, const XBreak& b);
// The condition curve of a breakpoint (Disc or Bisector), for XBreakDisc and XBreakBisector.
XCurve xCellCondition(const Workspace& ws, std::int32_t vertex, const XBreak& b);

// merge.cpp, steps 10, 11 and 14. buildSubEdges: an edge for every two consecutive visits of a
// walk (Arrangement::edge and its owners): v0 the earlier visit's vertex, v1 the later's (v0 !=
// v1 by W2), b the exit of the visit of v0, a the entry of the visit of v1; every owner of the
// piece rides on it with its direction along the piece; dw[c] is the sum of the directions of
// its owners in channel c whose role is neither Open nor Strut; its key is the least rank of its non-strut owners and
// the least key of its strut owners. Step 11
// (exact duplicates) merges nothing: the pieces of a class are disjoint but for their ends, so
// two sub-edges of one class lie on one piece, where the visits are disjoint, or have curve parts
// on different pieces, which share no point (a curve part holds no point of P*, Lemma E); a class carries all the segments of its curve that overlap, so two sub-edges of
// different classes are never duplicates. False if a dw leaves the range
// of int16.
bool buildSubEdges(Workspace& ws);
// Step 14: an edge whose dw is zero in every channel and whose owners are all Boundary or Strut
// is removed (EdgeRemoved). Edges with an owner of role Open, OffsetPiece or Connector stay.
void cleanUpEdges(Workspace& ws);

// ---- moves.cpp, steps 12 and 13. Lengths in eps;
// R = 4; T_o = N(S_o, R) for an input segment S_o, decided by X10 on every primitive of a drawing.
//
// moveOwners: phase M1 (every input segment o in increasing rank, once: from its walk, a chain from
// v_s to v_e, onto the walk of edges inside T_o with keys below its rank whose largest key is
// least, then with fewest edges, then with the least sequence of edge indices; a closed walk onto
// the empty walk), then phase M2 (every edge with a non-strut owner in decreasing key and index,
// once: all its owners, from the chain of the edge (K11 (M2c); the edge alone when its ends are
// not inner vertices of a chain), onto such a walk between the chain's ends inside the T_o of all
// its non-strut owners, of keys below its key). A move takes owner records
// off edges and puts records on others (Workspace::xownerSeg grows); it adds and changes no
// drawing. After it K1 to K12 hold with K11 (Theorems 9 and 10). False if a dw leaves int16
// NodingStats::moveDefects counts a step whose premise a theorem proves and which was
// not met (never); node() then fails with Status::InvalidInput.
enum MoveResult : std::int8_t {
    MoveNone = 0,       // not an input segment (a strut), or the moves are off
    MoveSkipped = 1,    // its walk is empty (every piece inside one cell), or T_o is not usable
    MoveNoWalk = 2,     // at its turn H_o held no walk from v_s to v_e
    MoveMoved = 3,      // moved onto a walk of H_o
    MoveRemoved = 4     // its walk was closed (v_s = v_e): moved onto the empty walk (never
                        // met: Lemma C and the normalisation exclude it; a moveDefect)
};
bool moveOwners(Workspace& ws);
// Whether the drawing of edge e lies in T_o for the segment seg of Workspace::xseg (X10 on every
// primitive, R = 4).
bool edgeInRegion(const Workspace& ws, std::int32_t e, std::int32_t seg);
// For the tests only (per thread). setNodingMovesForTest(false): node() makes no move (the
// arrangement of steps 1 to 11 and 14; gate G3 checks it). setNodingMoveCheckForTest(true):
// moveOwners checks every search of M1 at its turn and the post-condition of M2 at its end against
// a brute force over every edge (NodingStats::m1CheckDiffs, m2CheckViolations; gate G6).
void setNodingMovesForTest(bool enabled);
void setNodingMoveCheckForTest(bool enabled);
// For the regression of the move defects only (per thread, once): which = 1 takes the walk of the
// next owner of M1 with a walk as not a chain, which = 2 the chain of the next edge of M2 as not
// inside its region; each is then counted in NodingStats::moveDefects, and node() fails with
// Status::InvalidInput. 0 turns it off.
void setNodingMoveDefectForTest(int which);
// Whether a test switch that changes the arrangement is on: the weights or the moves off, or a
// move defect to come (setNodingWeightsForTest, setNodingMovesForTest, setNodingMoveDefectForTest).
bool nodingTestHooksOn();
bool nodingMoveHooksOn();

} // namespace detail
} // namespace camclip
