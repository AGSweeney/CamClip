// CamClip v1. SPDX-License-Identifier: MIT
//
// The topology half of the arrangement kernel: the rotation system from the exact joints, the
// faces traced from it, the labels by propagation with the ray sums of Theorem 4, the second
// labeller, the checks C2 to C5, the extraction of a Region and the driver with its fixed order
// of attempts. The manual's chapter "How CamClip Works: The Arrangement" gives the method.
//
// Everything here works on what node() hands over (arr/noding.h, K1 to K12) and decides nothing
// from rounded geometry: fans by X8 on the exact joints, ray sums by X7 and X9 on the exact
// primitives of the drawings (edgePrims), labels by integer arithmetic on dw. It adds and moves
// no vertex and no edge; extraction drops whole result loops by G12 only and
// rounds only what it outputs.
//
// ---- Darts and faces. Live edge e has two darts: 2e (from v0 to v1, its left side is the
// edge's SideLeft) and 2e + 1 (from v1 to v0, its left side is SideRight). A dart has one face
// on its left. Arrangement::fan holds at vertex v the edge ends 2e + end in counter-clockwise
// order; the end 2e + end at v is also the dart that leaves v along e. The boundary cycle of a
// dart d is traced by the rule "next edge clockwise at the head":
//
//     next(d) = fan[cw(pos(d ^ 1))]       (d ^ 1 is the end of d's edge at its head)
//
// The wedge at v between the fan entries i and i + 1 (counter-clockwise) is the face on the
// left of the dart fan[i] (Theorem 3: the rotation is that of the plane embedding).
//
// ---- Labels (Theorem 4). A label is the winding number, per
// channel, of the live edges weighted by dw about the points of a face (crossing an edge from
// its right to its left adds dw). The ray sum at a double point y, over a set of primitives
// none of which passes through y, is
//
//     sum over primitives p that are not vertical, with x0(p) <= y.x < x1(p) (half-open,
//     exact) and p below y at y.x (X9), of +dw(e) if p runs left to right along e, else -dw(e),
//
// the winding number at y of the weighted cycle (Theorem 4). At a vertex v the sum over every
// primitive except the spokes at v is the label of the wedge at v that holds the direction just
// counter-clockwise of straight down (the curve parts and far spokes of the edges at
// v are counted; they keep 1/4 away from v but can pass below it).
#pragma once

#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

#include "arr/noding.h"
#include "camclip/region.h"
#include "index/boxtree.h"

namespace camclip {
namespace detail {

// ---- rotation.cpp: the order of the edge ends at a vertex.

// The sign of coordinate `axis` (0: x, 1: y) of A minus that of B, exactly (X7).
int xCoordSign(const XPoint& A, const XPoint& B, int axis);

// The half-open vertical ray test of Theorem 4 for a primitive of a drawing at the
// double point y. The primitive is run in its stored order (a spoke from v to b, a part from s to
// e), or the other way if reversed. Returns 0 if the primitive is vertical or y.x is outside
// [x0, x1); else its direction in x along the run (+1 left to right, -1), and *side is +1 if it
// passes below y at y.x, -1 above, 2 through y (X9). *side is 0 when the result is 0.
int primRayCross(const XPrim& p, bool reversed, Point y, int* side);
// The same with the doubles nearest to the x of the two stored ends (h0, h1; NaN: not known).
// The answer is that of primRayCross; the hints only spare exact comparisons (rounding to nearest
// is monotone, so different roundings order their values strictly).
int primRayCrossHint(const XPrim& p, bool reversed, Point y, double h0, double h1, int* side);

// A point on the ray of the spoke of edge end id (2e + end) from its vertex: the joint, or for a
// line piece whose end the vertex is, the piece's other end (a double on the same ray).
XPoint fanDirectionPoint(const Workspace& ws, std::int32_t id);

// The fan entry (an index into Arrangement::fan) at which the wedge of v that holds the direction
// just counter-clockwise of (0, -1) begins: the last entry whose joint direction is at or before
// (0, -1) counter-clockwise from (1, 0) (X8 against the direction), cyclically. -1 for a vertex
// with no live edge. computeRotation must have run.
std::int32_t downWedgeEntry(const Workspace& ws, std::int32_t v);

// ---- label.cpp.

struct TopologyStats {
    std::int32_t cycles = 0;           // boundary cycles of all components
    std::int32_t components = 0;       // connected components of the live edges
    long long    raySums = 0;          // ray sums taken
    long long    rayPrimitives = 0;    // primitives tested by them
    long long    rayOn = 0;            // a ray sum point on a primitive it counts (never: K6)
    int          c2 = 0;               // C2: an edge whose two sides disagree with its dw
    int          c3 = 0;               // C3: a component whose reference differs up and down
    int          c4 = 0;               // C4: a component with V - E + F != 2
    int          c5 = 0;               // C5: a result loop whose depth parity and area sign differ
    int          c5Trace = 0;          //   of them: a trace that did not close
    int          c5Depth = 0;          //   a loop whose depth parity and orientation differ
    int          c5Crossing = 0;       //   a loop that nest finds crossing another
    int          c5Duplicate = 0;      //   a loop that nest finds equal to another
    long long    secondChecked = 0;    // vertices compared by the second labeller
    long long    secondDiffs = 0;      // of them: a label that differs (P8, G5: 0)
    int          outputSplits = 0;     // output edges split by the exact output check
    int          outputChecks = 0;     // output arcs checked exactly (X10, R = 3/2)
    int          outputLineArcs = 0;   // parts of arc runs output as a line (at most eps / 4 long)
    int          maxSplitDepth = 0;
    int          splitCapHits = 0;     // parts made a line at depth 48 while longer (never: Lemma O)
    int          reversedRuns = 0;     // arc runs whose rounded joints came in reverse order: a
                                       // chord (item 2)
    long long    strutReferences = 0;  // boundary darts whose piece has struts as its only owners:
                                       // their reference is a strut (item 1)
    long long    partChecks = 0;       // setOutputCheckAllForTest: output parts checked against
                                       // their reference curve (lines too, G7)
    long long    partFailures = 0;     //   of them: not within 3/2 eps of it (G7: 0)
    int          droppedSlivers = 0;   // result loops dropped by G12
    int          keptSlivers = 0;      // loops with |area| <= eps * length kept because a kept loop
                                       // lies inside them (G12)
    int          touchingCircles = 0;  // full circles left split where another loop touches them
                                       // (not at their leftmost and rightmost points)
    int          i1Rounds = 0;         // rounds of the output's exact I1 check that found a pair
                                       // meeting other than at a common stored end
    int          i1Repairs = 0;        // output segments cut with a chord at such an end
    int          i1Unrepaired = 0;     // checks left failing (C5, c5Crossing)
    int          i1Unmerged = 0;       // merged line runs written again through their inner
                                       // vertices by that repair
    int          i1SpikeChords = 0;    // spikes of that repair whose two chords at v were chosen
                                       // together, other than the least ks
    int          i1SpikeTips = 0;      // spikes of that repair whose tip, a sliver, was cut off
                                       // where no pair of chords at v served
    int          i1CuspChords = 0;     // arcs of a fan at a common stored end (all the output
                                       // segments there) whose chord was chosen other than the
                                       // least k (internal tangency)
    int          i1CuspJoins = 0;      // two loops joined at such a vertex where no pair of chords
                                       // served, so that the next round cuts the horn's tip
    int          outputWelds = 0;      // output vertices moved because a written chord was
                                       // eps / 2 or less, exactly
    double       maxPartDistance = 0.0;   // setOutputCheckAllForTest: the largest distance of an
                                          // output part from its reference curve, in eps, sampled
                                          // at 17 points a part (G7 measured; the exact check is
                                          // partFailures)
    int          cutLoops = 0;         // loops cut at a vertex they pass twice
    int          mergedEdges = 0;      // output segments that are runs of two edges or more
    int          wholeSegments = 0;    // output segments that are a whole input segment (G15)
    int          attempt = 0;          // the attempt of the driver that gave the result
    int          checkFailures = 0;    // attempts that failed C2 to C5
    int          i1LoopSplits = 0;     // output loops cut at a written point they passed twice after
                                       // the repair of I1 joined two loops there
    int          i1FamilyCuts = 0;     // spike tips cut at one common arc length by the family cut,
                                       // where the repair of I1 left a pair meeting badly
    int          i1WedgeCuts = 0;      // wedge tips (of the region or of its complement) cut by the
                                       // wedge cut, where the family cut found none
    int          i1Pins = 0;           // output arcs pinned to their references where they met a
                                       // segment badly with no common stored end
};

// The faces and labels of one arrangement, per thread (kept with its capacity).
struct Topology {
    std::vector<std::int32_t> fanPos;      // per edge end 2e + end: its index in Arrangement::fan
    std::vector<std::int32_t> next;        // per dart: the next dart of its cycle
    std::vector<std::int32_t> cycleOf;     // per dart: its cycle
    std::vector<std::int32_t> cycleDart;   // per cycle: its first dart
    std::vector<std::int32_t> cycleComp;   // per cycle: its component
    std::vector<std::int32_t> vertexComp;  // per vertex: its component, -1 if it has no live edge
    std::vector<std::int32_t> edgeComp;    // per edge: its component, -1 if removed
    std::vector<std::int32_t> compVertex;  // per component: its least vertex in (x, y) order
    std::vector<std::int32_t> compCount;   // per component: vertices, edges, cycles (3 each)
    std::vector<std::int32_t> label;       // per cycle: 2 channels
    std::vector<std::uint8_t> labelled;    // per cycle
    std::vector<std::int32_t> queue;
    std::vector<Box>          edgeBox;     // per edge: a box that holds its drawing
    std::vector<double>       jointX;      // per edge end 2e + end: x of its joint, rounded (X2)
    std::vector<std::uint8_t> partNonEmpty;   // per edge: 0 not known yet, 1 its curve part is
                                              // empty (b = a), 2 not (edgeInfo)
    BoxTree                   tree;        // over edgeBox (all edges; removed ones never counted)
    std::vector<std::int32_t> column;      // scratch of a ray sum
    std::vector<std::int32_t> uf;          // scratch union-find
    TopologyStats stats;

    void clear();
    std::size_t bytes() const;
    void release();
};

Topology& threadTopology();

// The boundary cycles and the components of the live edges:
// computeRotation, then the tracing, the union-find over the edges and the check C4 per
// component (V - E + cycles = 2; Theorem 3 proves it). Returns false if C4 fired.
bool buildFaces(Workspace& ws, Topology& t);

// edgePrims (arr/noding.h) with the emptiness of the curve part taken from partNonEmpty: the same
// primitives. buildFaces must have run.
int topoPrims(const Workspace& ws, Topology& t, std::int32_t e, XPrim out[3]);
// Fills jointX and partNonEmpty of edge e if not done yet.
void edgeInfo(const Workspace& ws, Topology& t, std::int32_t e);

// The ray sum at the double point y over every primitive of the live edges except the spokes at
// vertex skipVertex (-1: none): the winding number of the drawings about y per channel (Theorem 4)
// when y is on no counted primitive. Returns false if a counted primitive passes through y.
bool raySum(const Workspace& ws, Topology& t, Point y, std::int32_t skipVertex, long long winding[2]);

// The primary labeller: per component K, the label of the wedge of
// its least vertex v_K that holds the direction down is the ray sum at v_K over every primitive
// but the spokes at v_K; the other cycles of K by propagation over its edges. C2: every edge's
// sides differ by its dw. C3: the ray sum at v_K over the other components is the same taken
// down and up. Returns false if C2 or C3 fired.
bool labelPropagate(Workspace& ws, Topology& t);

// The second labeller (attempt 1 of the driver): every vertex labels the
// wedge that holds the direction down by its own ray sum (every primitive but its spokes); the
// cycles that hold no such wedge by propagation; C2 over every edge and every vertex. Returns
// false if C2 fired.
bool labelRaySums(Workspace& ws, Topology& t);

// The comparison of the two labellers (CAMCLIP_PARANOID and the gate): the ray sum of every
// vertex against the label the primary labeller gave its down wedge. Returns the number of
// vertices whose labels differ (also in secondDiffs; 0 by Theorem 4).
long long checkSecondLabeller(Workspace& ws, Topology& t);

// Labels as the arrangement stores them (Arrangement::face per edge side, Arrangement::wind per
// face, here a face is a cycle; a label beyond int16 is clamped there, the int32 labels of
// Topology are the ones used).
void storeFaces(Workspace& ws, const Topology& t);

// ---- extract.cpp: the region of the selected faces.

// Which faces a result keeps: select(w, ctx) for the label w[0], w[1] of a face. A region is
// bounded, so select must be false for the label (0, 0) of the unbounded face (else C5 fires: its
// boundary comes out as holes at depth 0).
using FaceSelect = bool (*)(const std::int32_t* w, const void* ctx);

// The region of the selected faces: boundary edges, loops traced and cut where they
// pass a vertex twice, output segments (merged runs on one curve with one winning tag, at most an
// input segment each), geometry out (original rows and input bulges bit for bit where whole, the
// apex rule elsewhere) with the exact output check and its split, slivers dropped
// (G12), the tree by nest, C5. Returns false if C5 fired (out is then empty).
// Many extractions on one topology, each of a few faces (the faces of a sketch): the selection per
// cycle (sel, 1 for the selected cycles) and the darts whose cycle is selected, in increasing order,
// in place of select. The work of a call is then of its darts, not of the arrangement; the result is
// the same as with select. prepareExtractSubsets(ws) must run once after the topology is built.
struct ExtractSubset {
    const std::uint8_t*  sel;
    const std::int32_t*  darts;
    std::size_t          count;
};
void prepareExtractSubsets(const Workspace& ws);
// For the tests only (per thread): sketchFaces extracts each face by a selection over the whole
// arrangement, as before the subsets; the faces are the same bit for bit.
void setSketchWholeExtractionForTest(bool on);
// Whether a test switch of extraction or of the driver that changes what is checked or recorded is on
// (setOutputCheckAllForTest, setStrutPartsForTest, setI1FailuresForTest, setTopologyCheckFailForTest).
bool extractTestHooksOn();
bool topologyTestHooksOn();
bool extractRegion(Workspace& ws, Topology& t, FaceSelect select, const void* ctx, Status status,
                   Region& out, const ExtractSubset* subset = nullptr);

// ---- driver.cpp.

// The attempts of a region operation: noding at eps (attempt 0, propagation; 1,
// ray sums) and at 16 eps (attempts 2 and 3). The result of the first attempt whose checks C2 to
// C5 pass; Status::Repaired if that is not attempt 0; else Status::Fallback and an empty region
// (the safe result of makeRegion and of booleans on loose paths). InvalidInput from node() gives
// an empty region with Status::InvalidInput, unless node() failed by a kernel error or a move
// defect: that noding's attempts fail and the next noding is tried. The report receives eps, attempt, maxWeld,
// chordedArcs, fanTies, droppedSlivers.
Region runRegionOperation(const NodingPath* paths, std::size_t count, double eps, FaceSelect select,
                          const void* ctx, Report* report);

// Whether two segments of stored ends (|bulge| <= 1) have a common point other than a shared stored
// end, decided exactly: the test that every output loop passes (I1). And a box that holds such a
// segment for certain.
bool storedSegmentsMeetBadly(Point a, Point b, double bulge, Point c, Point d, double bulge2, double eps);
Box  storedSegmentBox(Point a, Point b, double bulge);
// For the tests only (per thread): the answers of that test without exact arithmetic (segments with the same two
// ends, segments clearly apart) on (default) or off. The answer does not change.
void setMeetShortcutsForTest(bool on);

// For gate P19 and the tests only (per thread): the checks of the next `count` attempts fail as
// if C2 had fired (count < 0: off).
void setTopologyCheckFailForTest(int count);
// For the tests only (per thread): run the second labeller's comparison after every labelling
// (CAMCLIP_PARANOID builds always do).
void setSecondLabellerCheckForTest(bool on);
// For the tests only (per thread): extraction checks every output part, lines and whole
// segments too, exactly against its reference curve in the local frame (G7; partChecks,
// partFailures). Without it only the arcs of the apex rule are checked (the others are within
// 3/2 eps by Lemma O).
void setOutputCheckAllForTest(bool on);
// For the tests only (per thread; nullptr: off): extraction appends to *sink the ends (output
// coordinates, in the direction of the output) of every output segment drawn on a piece that
// struts alone own (RefSeg::strut), so that a test can tell those segments apart.
void setStrutPartsForTest(std::vector<std::pair<Point, Point>>* sink);
// For the tests only (per thread; nullptr: off): extraction appends to *sink every pair of
// output segments that its exact I1 check finds meeting other than at a common stored end and
// cannot repair, as the two segments' vertices and bulges (a, b, bulge, a, b, bulge).
struct I1Pair {
    Point  a0, b0;
    double bulge0;
    Point  a1, b1;
    double bulge1;
};
void setI1FailuresForTest(std::vector<I1Pair>* sink);
// For the tests only: the tip cut of a spike, once chosen, is refused where the
// loop is written, so that the path taken if that call ever failed is run.
void setSpikeTipRefusedForTest(bool on);
// For the tests only: the family cut is not tried; an extraction whose repair of I1
// leaves a pair meeting badly then fires C5.
void setFamilyCutRefusedForTest(bool on);
// For the tests only: the pin is not tried; a pair meeting badly with no common stored
// end then fails the repair of I1 (the family and wedge cuts follow).
void setPinRefusedForTest(bool on);
// For the tests only: the wedge cut does not get the trouble points of the steps before
// it (as if their failed pairs had touched none of the vertices it must cut); it then serves the
// vertices of its own data alone.
void setWedgeTroubleDroppedForTest(bool on);
// For the tests only: the loops of the repair (the first step of the extraction) are
// refused as if C5 had failed on them, though they pass I1; the family cut and the wedge cut
// follow, and must give a region that holds every guarantee.
void setRepairC5RefusedForTest(bool on);
// For the tests only: the cut of output loops at a written point that one loop passes
// twice, as the extraction applies it once the exact I1 check of the output passes; returns the
// number of cuts.
int splitAtRepeatedPointsForTest(Paths& loops);
// For the tests only (P27, G14): gives back the memory of this thread's workspace, topology and
// extraction scratch, so that the next operation starts from fresh allocations.
void releaseThreadWorkspacesForTest();
// The statistics of the last operation of this thread.
const TopologyStats& lastTopologyStats();

} // namespace detail
} // namespace camclip
