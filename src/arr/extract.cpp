// CamClip v1. SPDX-License-Identifier: MIT
//
// Reading a result (Lemma O):
// the boundary darts of the selected faces, the loops traced on the exact
// rotation and cut where they pass a vertex twice, the output segments (runs merged on one input
// segment), their geometry with the exact output check and its split, the slivers (G12),
// the exact I1 check of the output with its repair at common stored ends
// the form of a full circle, the tree and C5. Nothing here decides the topology
// from rounded geometry: the loops come from the rotation and the labels; rounding happens only
// in what is written out, and the I1 check decides on what is written, exactly.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

#include "arr/topology.h"
#include "camclip/query.h"
#include "core/pathops.h"
#include "core/exactsign.h"
#include "core/region_access.h"
#include "geom/arcmath.h"

#include "core/threadstate.h"

namespace camclip {
namespace detail {

namespace {

constexpr double Pi = 3.14159265358979323846;

bool live(const Edge& e) { return (e.flags & EdgeRemoved) == 0; }

// The winning owner of an edge: its owner record of least rank that is not a
// strut; -1 if it has none.
std::int32_t winningOwner(const Workspace& ws, const Edge& E)
{
    std::int32_t best = -1, bestRank = INT32_MAX;
    for (std::int32_t o = E.owner; o >= 0; o = ws.arr.owner[static_cast<std::size_t>(o)].next) {
        const Owner& O = ws.arr.owner[static_cast<std::size_t>(o)];
        if (O.role == Strut)
            continue;
        const std::int32_t r = ws.xrank[static_cast<std::size_t>(ws.xownerSeg[static_cast<std::size_t>(o)])];
        if (best < 0 || r < bestRank) {
            best = o;
            bestRank = r;
        }
    }
    return best;
}

// The reference segment of an edge (item 3, item 1): among the segments that own its
// piece (the piece lies on each of them), the one of least rank that is not a strut, with its
// direction along the piece; if every owner of the piece is a strut, the strut of least rank.
// Every piece has an owner (a piece is a part of a segment), so seg >= 0. A piece owned by
// struts alone can carry an edge with Boundary owner records and dw != 0: the moves M1 and M2 put
// owners on edges of any piece inside T_o. Its curve is the strut's line, which is
// the curve of the edge's own piece that the output is checked against.
struct RefSeg {
    std::int32_t seg = -1;
    int          dir = 1;      // +1: the segment runs along the piece (and the edge) from v0 to v1
    bool         strut = false;
};

RefSeg referenceSeg(const Workspace& ws, const Edge& E)
{
    RefSeg r, rs;
    const XPieceRec& P = ws.xpiece[static_cast<std::size_t>(E.piece)];
    std::int32_t bestRank = INT32_MAX, bestStrut = INT32_MAX;
    for (std::int32_t k = 0; k < P.owners; ++k) {
        const XOwnerRef& o = ws.xowner[static_cast<std::size_t>(P.firstOwner + k)];
        const std::int32_t rk = ws.xrank[static_cast<std::size_t>(o.seg)];
        if (ws.xseg[static_cast<std::size_t>(o.seg)].role == Strut) {
            if (rs.seg < 0 || rk < bestStrut || (rk == bestStrut && o.seg < rs.seg)) {
                rs.seg = o.seg;
                rs.dir = o.dir;
                rs.strut = true;
                bestStrut = rk;
            }
            continue;
        }
        if (r.seg < 0 || rk < bestRank || (rk == bestRank && o.seg < r.seg)) {
            r.seg = o.seg;
            r.dir = o.dir;
            bestRank = rk;
        }
    }
    return r.seg >= 0 ? r : rs;
}

// One boundary dart as an output step.
struct Step {
    std::int32_t dart;
    std::int32_t from, to;     // vertices
    std::int32_t win;          // winning owner record
    RefSeg       ref;
    bool         forward;      // the dart runs along its reference segment
    bool         shared;       // more than one Boundary or OffsetPiece owner
};

// What the extraction knows of an output segment, one per output vertex in the order of its
// loop: its start in the local frame, its reference segment, and the direction of its
// curve part about the reference's centre (+1 counter-clockwise, -1 clockwise; 0 for a line,
// which the repair of the output's I1 does not change).
struct OutMeta {
    Point        local;
    std::int32_t seg = -1;
    int          dir = 0;
    // whether the vertex is an input point (written with its original coordinates), and,
    // for a line that is a run of two edges or more, its inner vertices: ExtractScratch::inner
    // [innerFirst, innerFirst + innerCount), in order along the output segment.
    std::uint8_t input = 0;
    std::int32_t innerFirst = 0, innerCount = 0;
    // the first dart of the run that starts at this vertex, where this is the run's first
    // output segment, and the last dart of the run, where this is its last (else -1): which
    // boundary dart at a vertex the segment leaves or arrives along (the wedge cut).
    std::int32_t dartFirst = -1, dartLast = -1;
};

// An inner vertex of a merged line run: its local point and its written point.
struct InnerVertex {
    Point        local, out;
    std::uint8_t input = 0;
};

struct ExtractScratch {
    std::vector<std::uint8_t> sel;
    std::vector<std::int32_t> vpos;
    std::vector<std::int32_t> stack;
    std::vector<std::uint8_t> done;
    std::vector<std::int32_t> passes;   // per vertex: boundary darts leaving it
    std::vector<Step>         steps;
    Paths                     loops;
    std::vector<std::vector<OutMeta>> meta;   // per loop, per vertex
    std::vector<InnerVertex>  inner;       // the inner vertices of merged line runs
    std::vector<Point>        weldPts;     // scratch of weldShortChords
    std::vector<std::int32_t> weldId, weldUf;
    std::vector<std::uint8_t> weldInput;
    std::vector<std::int32_t> loopDarts;   // the darts of the traced loops, one after the other
    std::vector<std::size_t>  loopStart;   // loop k: loopDarts[loopStart[k] .. loopStart[k + 1])
    std::vector<int>          sign;
    BoxTree                   outTree;     // the output segments' boxes
    std::vector<Box>          outBoxes;
    std::vector<Point>        trouble;     // the written ends of the segments of every pair that
                                           // repairOutputI1 found meeting badly
    std::vector<std::int32_t> succOver;    // per dart: the successor the trace takes instead of
                                           // the rotation's (the wedge cut); -1 none
    std::vector<std::int32_t> vdart;       // per vertex: a dart leaving it, -1 none
};

bool& checkAllFlag()
{
    thread_local bool on = false;
    return on;
}

std::vector<std::pair<Point, Point>>*& strutPartsSink()
{
    thread_local std::vector<std::pair<Point, Point>>* sink = nullptr;
    return sink;
}

bool& spikeTipRefusedFlag()
{
    thread_local bool on = false;
    return on;
}

bool& familyCutRefusedFlag()
{
    thread_local bool on = false;
    return on;
}

bool& pinRefusedFlag()
{
    thread_local bool on = false;
    return on;
}

bool& wedgeTroubleDroppedFlag()
{
    thread_local bool on = false;
    return on;
}

bool& repairC5RefusedFlag()
{
    thread_local bool on = false;
    return on;
}

std::vector<I1Pair>*& i1FailureSink()
{
    thread_local std::vector<I1Pair>* sink = nullptr;
    return sink;
}

ExtractScratch& scratch()
{
    return perThread<ExtractScratch>();
}

Point outputPoint(const Arrangement& arr, std::int32_t v)
{
    const detail::Vertex& V = arr.vertex[static_cast<std::size_t>(v)];
    if (V.orig >= 0)
        return arr.original[static_cast<std::size_t>(V.orig)];
    return Point{V.p.x + arr.origin.x, V.p.y + arr.origin.y};
}

// ---- The chord rule of 3.2 on what is written.
//
// R1 keeps the vertices more than eps / 2 apart in the local frame, exactly; the output is
// written in the caller's frame, where an input point has its original coordinates and every
// other point is its local image plus the origin, rounded (up to 0.044 eps from where it was).
// So two vertices just over eps / 2 apart in the frame can be written eps / 2 apart or less,
// which the strict form of 3.2 forbids. Whether a written chord is eps / 2 or less is decided
// exactly, on the written doubles, by chordAtMostHalfEps (core/exactsign.h).

camclip::Vertex outVertex(Point p, double bulge, const Tag& tag)
{
    camclip::Vertex v;
    v.p = p;
    v.bulge = bulge;
    v.tag = tag;
    return v;
}

double angleOf(Point c, Point p) { return std::atan2(p.y - c.y, p.x - c.x); }

// The sweep from angle a0 to a1 in the direction s (+1 counter-clockwise), in [0, 2 pi).
double sweepBetween(double a0, double a1, int s)
{
    double d = s > 0 ? a1 - a0 : a0 - a1;
    while (d < 0.0)
        d += 2.0 * Pi;
    while (d >= 2.0 * Pi)
        d -= 2.0 * Pi;
    return d;
}

// The sweep of a run's curve part (item 2). The run goes along the reference arc S (sweep
// thetaS <= pi, |bulge| <= 1) in the direction s from its first joint to its last; both joints
// lie on S (the run's pieces lie on S), so the true sweep phi is in [0, thetaS]. measured is the
// sweep between the rounded joints, phi up to rounding: a value nearer to 2 pi than to thetaS is
// a phi near 0 whose rounded ends came out in the reverse order (a sub-edge whose
// vertex order contradicts its curve is a chord), anything else is at most thetaS. Never more
// than half a turn, so no split point leaves S.
double runSweep(double measured, double thetaS)
{
    if (measured > 0.5 * (thetaS + 2.0 * Pi))
        return 0.0;
    return std::min(measured, thetaS);
}

struct ArcOut {
    const Workspace* ws;
    Topology* t;
    const XSeg* seg;           // the reference segment, local frame
    std::int32_t segIndex;     // its index in Workspace::xseg
    XCurve S;                  // its curve
    Point c;                   // its centre and radius, local frame (doubles: for output only)
    double r;
    int s;                     // the direction of the run about c: +1 counter-clockwise
    double eps;
    Tag tag;
    Path* out;
    std::vector<OutMeta>* meta;   // one entry per vertex written
    bool checkAll;             // the tests: lines are checked too (setOutputCheckAllForTest)
};

// The distance from q to the segment from a to b with this bulge (|bulge| <= 1), in doubles: for
// the measured worst of G7 only (the tests), never for a decision.
double distanceToSegment(Point q, Point a, Point b, double bulge)
{
    const double ends = std::min(dist(q, a), dist(q, b));
    if (bulge == 0.0) {
        const Point d = sub(b, a);
        const double l2 = norm2(d);
        if (!(l2 > 0.0))
            return ends;
        const double u = dot(sub(q, a), d) / l2;
        if (u <= 0.0 || u >= 1.0)
            return ends;
        return std::fabs(cross(d, sub(q, a))) / std::sqrt(l2);
    }
    Point c;
    double r = 0.0;
    arcCentre(a, b, bulge, c, r);
    const double rq = dist(q, c);
    if (!(rq > 0.0))
        return r;
    // The point of the circle nearest q lies on the arc when it is on the arc's side of the chord
    // (an arc of at most half a turn bulges to the right of a -> b for bulge > 0).
    const Point p = add(c, mul(sub(q, c), r / rq));
    const double side = cross(sub(b, a), sub(p, a)) * (bulge > 0.0 ? 1.0 : -1.0);
    return side <= 0.0 ? std::fabs(rq - r) : ends;
}

// The largest distance of the part from p0 to p1 (this bulge) from the reference segment, at 17
// points along it, in eps, into TopologyStats::maxPartDistance.
void measurePart(Topology& t, const XSeg& S, Point p0, Point p1, double bulge, double eps)
{
    double worst = 0.0;
    for (int k = 0; k <= 16; ++k)
        worst = std::max(worst, distanceToSegment(pointOnSeg(p0, p1, bulge, k / 16.0), S.a, S.b, S.bulge));
    t.stats.maxPartDistance = std::max(t.stats.maxPartDistance, worst / eps);
}

// For the tests (setOutputCheckAllForTest): the output part from p0 to p1 with this bulge,
// checked exactly against the reference curve S in the local frame (X10, R = 3/2 eps), and its
// distance from S measured.
void checkPart(Topology& t, const XSeg& S, Point p0, Point p1, double bulge, double eps)
{
    ++t.stats.partChecks;
    if (!xInside(XPrim::arcOf(XCurve::segment(p0, p1, bulge)), XCurve::segment(S.a, S.b, S.bulge), XLen{3, -1}, eps))
        ++t.stats.partFailures;
    measurePart(t, S, p0, p1, bulge, eps);
}

// The bulge of the arc from p0 to p1 through the point m of the curve (the apex rule
// step 7): 2 h / c with h the signed height of m over the chord, positive for a counter-clockwise
// arc; clamped to [-1, 1].
double apexBulge(Point p0, Point p1, Point m)
{
    const Point d = sub(p1, p0);
    const double c2 = norm2(d);
    if (!(c2 > 0.0))
        return 0.0;
    const double b = -2.0 * cross(d, sub(m, p0)) / c2;
    return std::max(-1.0, std::min(1.0, b));
}

// Writes the part of the run from local point p0 to p1, whose curve part starts at angle a0 and
// sweeps `sweep` (0 <= sweep <= thetaS <= pi) in the direction A.s, as checked output segments
// The output rule: the apex arc if it lies in N(S, 3/2) exactly (X10), else two halves split at
// the curve point of the middle angle; a part whose curve part is at most 1/4 long is a line
// (Lemma O). p0 is written as a vertex here; p1 is the next part's. The sweep is carried down,
// not measured again from the ends: the halves of a part lie on S, at most half a turn, and the
// depth is at most log2(r sweep / (eps / 4)) + 1 <= 48 (a piece is shorter than 2^46 eps).
void emitArc(ArcOut& A, Point p0, double a0, Point p1, double sweep, int depth)
{
    A.t->stats.maxSplitDepth = std::max(A.t->stats.maxSplitDepth, depth);
    const Point o = A.ws->arr.origin;
    if (A.r * sweep <= A.eps / 4.0 || depth >= 48) {
        if (depth >= 48 && A.r * sweep > A.eps / 4.0)
            ++A.t->stats.splitCapHits;      // never: Lemma O
        A.out->v.push_back(outVertex(Point{p0.x + o.x, p0.y + o.y}, 0.0, A.tag));
        A.meta->push_back(OutMeta{p0, A.segIndex, 0});
        ++A.t->stats.outputLineArcs;
        if (A.checkAll)
            checkPart(*A.t, *A.seg, p0, p1, 0.0, A.eps);
        return;
    }
    const double half = sweep / 2.0;
    const double am = a0 + A.s * half;
    const Point m{A.c.x + A.r * std::cos(am), A.c.y + A.r * std::sin(am)};
    const double bulge = apexBulge(p0, p1, m);
    ++A.t->stats.outputChecks;
    if (xInside(XPrim::arcOf(XCurve::segment(p0, p1, bulge)), A.S, XLen{3, -1}, A.eps)) {
        A.out->v.push_back(outVertex(Point{p0.x + o.x, p0.y + o.y}, bulge, A.tag));
        A.meta->push_back(OutMeta{p0, A.segIndex, A.s});
        if (A.checkAll) {
            ++A.t->stats.partChecks;        // checked above
            measurePart(*A.t, *A.seg, p0, p1, bulge, A.eps);
        }
        return;
    }
    ++A.t->stats.outputSplits;
    emitArc(A, p0, a0, m, half, depth + 1);
    emitArc(A, m, am, p1, half, depth + 1);
}

// ---- I1 of the output.
//
// The drawings of the arrangement meet only at common vertices (K1), but the output is not the
// drawing: an arc is drawn again through its rounded ends (the apex rule), and a whole input
// segment is written bit for bit. Where two output segments leave a vertex v nearly tangent to
// each other (a cusp of a hole between kissing circles; two circles through one stored point,
// whose centres are not on one line with it to the last bit, so that they cross again within
// an ulp of v), the new tangents at v differ from the true ones by up to rho / L and by the
// rounding, and the two segments can cross next to v. Nothing in the output rule prevents it.
//
// So the output loops are checked exactly, every pair of segments whose boxes meet: they may
// have in common only a stored end of both (on one curve: no stretch). A pair that fails and
// meets at a stored end v of both is repaired at v: each of the two that is an arc on an arc
// reference S is cut at the point m of S nearest to v such that the chord from v to m lies in
// N(S, 3/2) (the first of the points at 1/2, 1/4, ... of its sweep from v; Lemma O: one is
// found by the time the part is eps / 4 long), and written as that chord and the rest of the
// arc (the apex rule and the check of 4.12). The chord leaves v into the side of the tangent at
// which its own circle curves, at the angle (sweep from v) / 2, which is far above the
// difference of the tangents, so the two chords and the arcs beyond them no longer meet. The
// loops are checked again (at most 6 rounds); a pair that still fails, or one that meets
// elsewhere than at a common stored end, fails the attempt as C5 (c5Crossing). That argument
// needs the chords to turn apart; where two consecutive arcs of a loop leave v curving to the
// same side (a spike), the two chords are chosen together (below).

struct OutSeg {
    Point        a, b;
    double       bulge;
    std::size_t  loop, index;
};

bool onOutSeg(const OutSeg& s, const XPoint& X, bool strict)
{
    if (s.bulge == 0.0) {
        // X on the line: on the segment where it is in the closed disc on the diameter a b.
        const int e = xConditionSign(XCurve::segment(s.a, s.b, 1.0), X);
        return strict ? e < 0 : e <= 0;
    }
    // X on the circle: on the arc (at most half a turn) where it is on the arc's side of the
    // chord, which for bulge > 0 is the right of a -> b.
    const int side = xConditionSign(XCurve::segment(s.a, s.b, 0.0), X) * (s.bulge > 0.0 ? 1 : -1);
    return strict ? side < 0 : side <= 0;
}

bool atSharedEnd(const OutSeg& s, const OutSeg& t, const XPoint& X, double eps)
{
    for (const Point e : {s.a, s.b})
        if ((same(e, t.a) || same(e, t.b)) && xDistanceCompare(X, XPoint::at(e), XLen{0, 0}, eps) == 0)
            return true;
    return false;
}

// Two segments on one curve share a stretch.
bool shareStretch(const OutSeg& s, const OutSeg& t)
{
    if (onOutSeg(s, XPoint::at(t.a), true) || onOutSeg(s, XPoint::at(t.b), true) || onOutSeg(t, XPoint::at(s.a), true) ||
        onOutSeg(t, XPoint::at(s.b), true))
        return true;
    const bool sameDir = same(s.a, t.a) && same(s.b, t.b), reverse = same(s.a, t.b) && same(s.b, t.a);
    if (!sameDir && !reverse)
        return false;
    if (s.bulge == 0.0)
        return true;
    return sameDir ? (s.bulge > 0.0) == (t.bulge > 0.0) : (s.bulge > 0.0) != (t.bulge > 0.0);
}

thread_local bool t_meetShortcutsOn = true;

// The centre and radius of an arc of at most half a turn, the directions from the centre to its ends
// in counter-clockwise order, and the size its errors are measured by. A line has r = 0.
struct ArcFrame {
    Point  c, u, v;
    double r = 0.0, size = 0.0;
};

ArcFrame arcFrame(const OutSeg& s)
{
    ArcFrame f;
    f.size = std::max({std::fabs(s.a.x), std::fabs(s.a.y), std::fabs(s.b.x), std::fabs(s.b.y)});
    if (s.bulge != 0.0) {
        arcCentre(s.a, s.b, s.bulge, f.c, f.r);
        f.u = sub(s.bulge > 0.0 ? s.a : s.b, f.c);
        f.v = sub(s.bulge > 0.0 ? s.b : s.a, f.c);
        f.size += f.r + std::max(std::fabs(f.c.x), std::fabs(f.c.y));
    }
    return f;
}

// The largest value of dot(x - o, n) over the segment: at an end, or where n points from the centre into
// the arc at the point of the circle in that direction.
double farthestAlong(const OutSeg& s, const ArcFrame& f, Point o, Point n, double length)
{
    double most = std::fmax(dot(sub(s.a, o), n), dot(sub(s.b, o), n));
    if (f.r > 0.0 && cross(f.u, n) >= 0.0 && cross(n, f.v) >= 0.0)
        most = std::fmax(most, dot(sub(f.c, o), n) + f.r * length);
    return most;
}

// Whether two segments (lines, arcs of at most half a turn) are proved to have no common point: their
// circles do not meet, or a line across the way from an end of one to the nearest end of the other
// separates them, as it does two pieces of an outline with a short piece between them. Worked in
// doubles: the centres, radii and products err by a few 2^-52 of the sizes (arcFrame), a direction
// n next to the end of an arc gives the same value to that error on either side of the choice
// in farthestAlong, and the margin is 2^-44 of them. False says nothing.
bool clearlyApart(const OutSeg& s, const OutSeg& t)
{
    if (!(std::fabs(s.bulge) <= 1.0) || !(std::fabs(t.bulge) <= 1.0))
        return false;
    const ArcFrame f = arcFrame(s), g = arcFrame(t);
    const double size = f.size + g.size, margin = 0x1p-44 * size;
    if (!(size >= 0x1p-400) || !(size <= 0x1p+400))
        return false;
    if (f.r > 0.0 && g.r > 0.0) {
        const double d = dist(f.c, g.c);
        if (d > f.r + g.r + margin || d < std::fabs(f.r - g.r) - margin)
            return true;
    }
    Point p = s.a, q = t.a;
    double best = norm2(sub(t.a, s.a));
    for (const Point a : {s.a, s.b})
        for (const Point b : {t.a, t.b}) {
            const double d2 = norm2(sub(b, a));
            if (d2 < best) {
                best = d2;
                p = a;
                q = b;
            }
        }
    const Point n = sub(q, p);
    const double length = norm(n);
    if (!(length > 0.0))
        return false;
    // s lies below the value most along n, t above -least.
    const double most = farthestAlong(s, f, p, n, length), least = farthestAlong(t, g, p, pt(-n.x, -n.y), length);
    return -least - most > margin * length;
}

// Whether the two segments have a common point other than a stored end of both, or share a
// stretch. Exact.
bool meetBadly(const OutSeg& s, const OutSeg& t, double eps)
{
    if (t_meetShortcutsOn) {
        const bool along = same(s.a, t.a) && same(s.b, t.b), against = same(s.a, t.b) && same(s.b, t.a);
        if (along || against) {
            // Two segments with the same two ends are one segment where the bulge is the same, taken in one
            // direction. If not, their circles (or lines) differ, and meet at the two ends only, or are
            // one circle, of which the two are the parts on either side of the chord.
            if (std::fabs(s.bulge) <= 1.0 && std::fabs(t.bulge) <= 1.0 && !same(s.a, s.b))
                return s.bulge == (along ? t.bulge : -t.bulge);
        } else if (!same(s.a, t.a) && !same(s.a, t.b) && !same(s.b, t.a) && !same(s.b, t.b) && clearlyApart(s, t)) {
            return false;
        }
    }
    const XCurve cs = XCurve::segment(s.a, s.b, s.bulge), ct = XCurve::segment(t.a, t.b, t.bulge);
    if (s.bulge == 0.0 && t.bulge == 0.0) {
        // Two lines with a common end meet only there unless they lie on one line.
        const Point* other = same(s.a, t.a) || same(s.b, t.a) ? &t.b : (same(s.a, t.b) || same(s.b, t.b) ? &t.a : nullptr);
        if (other && xConditionSign(cs, XPoint::at(*other)) != 0)
            return false;
    }
    // A line and an arc that leave a common stored end apart meet only there.
    if (xSegmentsMeetOnlyAtSharedEnd(s.a, s.b, s.bulge, t.a, t.b, t.bulge))
        return false;
    XPoint m[2];
    const int n = xCurvesMeet(cs, ct, m);
    if (n < 0)
        return shareStretch(s, t);
    for (int k = 0; k < n; ++k)
        if (onOutSeg(s, m[k], false) && onOutSeg(t, m[k], false) && !atSharedEnd(s, t, m[k], eps))
            return true;
    return false;
}

// A box that holds the segment for certain: its chord's box grown by its sagitta |bulge| c / 2
// (an arc of at most half a turn lies within it of its chord, between the perpendiculars at its
// ends), and by 2^-48 of its largest coordinate for the rounding of the sagitta.
Box outSegBox(const OutSeg& s)
{
    Box b;
    b.xmin = std::min(s.a.x, s.b.x);
    b.xmax = std::max(s.a.x, s.b.x);
    b.ymin = std::min(s.a.y, s.b.y);
    b.ymax = std::max(s.a.y, s.b.y);
    const double big = std::max({std::fabs(b.xmin), std::fabs(b.xmax), std::fabs(b.ymin), std::fabs(b.ymax)});
    const double g = std::fabs(s.bulge) * 0.5 * dist(s.a, s.b) * (1.0 + 0x1p-40) + big * 0x1p-48 + 0x1p-1022;
    b.xmin -= g;
    b.xmax += g;
    b.ymin -= g;
    b.ymax += g;
    return b;
}

// The pairs of output segments that meet badly: (segment, segment) as indices into segs.
void findBadPairs(const std::vector<OutSeg>& segs, double eps, BoxTree& tree, std::vector<Box>& boxes,
                  std::vector<std::pair<std::int32_t, std::int32_t>>& bad)
{
    bad.clear();
    if (segs.size() < 2)
        return;
    boxes.resize(segs.size());
    for (std::size_t i = 0; i < segs.size(); ++i)
        boxes[i] = outSegBox(segs[i]);
    tree.build(boxes);
    tree.selfJoin(0.0, [&](std::int32_t a, std::int32_t b) {
        if (meetBadly(segs[static_cast<std::size_t>(a)], segs[static_cast<std::size_t>(b)], eps))
            bad.emplace_back(a, b);
        return true;
    });
}

// The end of segment s that is a stored end of t too: 0 its start, 1 its end, -1 none.
int sharedEndOf(const OutSeg& s, const OutSeg& t)
{
    if (same(s.a, t.a) || same(s.a, t.b))
        return 0;
    if (same(s.b, t.a) || same(s.b, t.b))
        return 1;
    return -1;
}

// Writes output segment j of loop P (meta M) again into Q (meta N) with a chord at its start
// (cut & 1) and at its end (cut & 2), as described above. False if it cannot be cut so (no
// chord found longer than eps / 2 with a rest of positive sweep): then it is copied as it was.
// kStart and kEnd, where not 0, fix the chord at that end to the point at sweep / 2^k (it must
// still be longer than eps / 2 and lie in N(S, 3/2)); 0 takes the least such k.
bool rewriteWithChords(Workspace& ws, Topology& t, const Path& P, const std::vector<OutMeta>& M, std::size_t j, int cut,
                       bool checkAll, Path& Q, std::vector<OutMeta>& N, int kStart = 0, int kEnd = 0)
{
    const std::size_t n = P.v.size();
    const OutMeta& mu = M[j];
    const Point lu = mu.local, lw = M[(j + 1) % n].local;
    const double eps = ws.arr.eps;
    const Point o = ws.arr.origin;
    if (mu.seg < 0 || mu.dir == 0 || P.v[j].bulge == 0.0)
        return false;
    const XSeg& S = ws.xseg[static_cast<std::size_t>(mu.seg)];
    if (S.bulge == 0.0)
        return false;
    ArcOut A;
    A.ws = &ws;
    A.t = &t;
    A.seg = &S;
    A.segIndex = mu.seg;
    A.S = XCurve::segment(S.a, S.b, S.bulge);
    arcCentre(S.a, S.b, S.bulge, A.c, A.r);
    A.s = mu.dir;
    A.eps = eps;
    A.tag = P.v[j].tag;
    A.checkAll = checkAll;
    const double thetaS = 4.0 * std::atan(std::fabs(S.bulge));
    const double au = angleOf(A.c, lu), aw = angleOf(A.c, lw);
    const double sweep = runSweep(sweepBetween(au, aw, A.s), thetaS);
    if (!(sweep > 0.0))
        return false;
    auto pointAt = [&A](double angle) { return Point{A.c.x + A.r * std::cos(angle), A.c.y + A.r * std::sin(angle)}; };
    auto global = [&o](Point p) { return Point{p.x + o.x, p.y + o.y}; };
    // The longest chord from the end at `from` (angle a0, the arc's direction away from it
    // given by dirAway) that lies in N(S, 3/2): t = sweep / 2^k for the least k.
    // The chords are judged on the points written: the stored ends, and the cut points
    // placed in the caller's frame.
    const Point written0 = P.v[j].p, written1 = P.v[(j + 1) % n].p;
    auto chordFrom = [&](Point from, Point writtenFrom, double a0, int dirAway, int kOnly, double& tOut, Point& mOut) {
        for (int k = kOnly > 0 ? kOnly : 1; k <= (kOnly > 0 ? kOnly : 60); ++k) {
            const double tk = std::ldexp(sweep, -k);
            const Point m = pointAt(a0 + dirAway * tk);
            if (chordAtMostHalfEps(writtenFrom, global(m), eps))
                return false;
            if (xInside(XPrim::arcOf(XCurve::segment(from, m, 0.0)), A.S, XLen{3, -1}, eps)) {
                tOut = tk;
                mOut = m;
                return true;
            }
        }
        return false;
    };
    double t1 = 0.0, t2 = 0.0;
    Point m1 = lu, m2 = lw;
    if ((cut & 1) && !chordFrom(lu, written0, au, A.s, kStart, t1, m1))
        return false;
    if ((cut & 2) && !chordFrom(lw, written1, aw, -A.s, kEnd, t2, m2))
        return false;
    const double mid = sweep - t1 - t2;
    if (!(mid > 0.0) || chordAtMostHalfEps((cut & 1) ? global(m1) : written0, (cut & 2) ? global(m2) : written1, eps))
        return false;
    Path R;
    std::vector<OutMeta> RM;
    A.out = &R;
    A.meta = &RM;
    if (cut & 1) {
        R.v.push_back(outVertex(P.v[j].p, 0.0, A.tag));
        RM.push_back(OutMeta{lu, mu.seg, 0});
        if (checkAll)
            checkPart(t, S, lu, m1, 0.0, eps);
    }
    const std::size_t at = R.v.size();
    emitArc(A, m1, au + A.s * t1, m2, mid, 0);
    if (!(cut & 1))
        R.v[at].p = P.v[j].p;             // the start keeps its stored point
    if (cut & 2) {
        R.v.push_back(outVertex(global(m2), 0.0, A.tag));
        RM.push_back(OutMeta{m2, mu.seg, 0});
        if (checkAll)
            checkPart(t, S, m2, lw, 0.0, eps);
    }
    Q.v.insert(Q.v.end(), R.v.begin(), R.v.end());
    N.insert(N.end(), RM.begin(), RM.end());
    return true;
}

// ---- The pin.
//
// An output arc u and a segment w meet badly with no common stored end: an end e of w lies within
// the deviation of u's written arc from its reference (the rounding of u's ends moves the whole
// written arc, by up to the rounding of the nearer end), and the written arc passes e on the
// other side than the reference does. u is pinned to its reference there: written again as arcs
// from its start to the point of the reference at the angle of e about the reference's centre,
// and on from that point (emitArc, each piece in N(S, 3/2) exactly). Near the pin the written
// arc is within the rounding of the pin point (a unit of the last place) of the reference, so it
// passes e on the reference's side wherever the reference passes e by more than that. The pins
// of one arc: the offsets of sweep from its start, in pinsFor.
struct Pin {
    std::size_t loop, index;
    double      at;      // the sweep from the start of the output arc to the pin
};

// The data of output arc j of loop P on its reference (as rewriteWithChords); false if j is not
// an arc on an arc reference.
bool outputArcOf(Workspace& ws, Topology& t, const Path& P, const std::vector<OutMeta>& M, std::size_t j, bool checkAll, ArcOut& A,
                 double& au, double& sweep)
{
    const std::size_t n = P.v.size();
    const OutMeta& mu = M[j];
    if (n < 2 || mu.seg < 0 || mu.dir == 0 || mu.innerCount != 0 || P.v[j].bulge == 0.0)
        return false;
    const XSeg& S = ws.xseg[static_cast<std::size_t>(mu.seg)];
    if (S.bulge == 0.0)
        return false;
    A.ws = &ws;
    A.t = &t;
    A.seg = &S;
    A.segIndex = mu.seg;
    A.S = XCurve::segment(S.a, S.b, S.bulge);
    arcCentre(S.a, S.b, S.bulge, A.c, A.r);
    A.s = mu.dir;
    A.eps = ws.arr.eps;
    A.tag = P.v[j].tag;
    A.checkAll = checkAll;
    A.out = nullptr;
    A.meta = nullptr;
    au = angleOf(A.c, mu.local);
    sweep = runSweep(sweepBetween(au, angleOf(A.c, M[(j + 1) % n].local), A.s), 4.0 * std::atan(std::fabs(S.bulge)));
    return sweep > 0.0 && std::isfinite(A.r);
}

// The pins of output arc u (segment index of loop u.loop) at the ends of w that lie within 2 eps
// of u's reference, at a point of it more than eps (arc length) from u's ends and from each other.
// Appended to pins; false if no end of w is pinned on u (now or by another pair).
bool pinsFor(Workspace& ws, Topology& t, const Paths& loops, const std::vector<std::vector<OutMeta>>& meta, const OutSeg& u, const OutSeg& w,
             std::vector<Pin>& pins)
{
    if (u.bulge == 0.0)
        return false;
    const Path& P = loops[u.loop];
    ArcOut A;
    double au = 0.0, sweep = 0.0;
    if (!outputArcOf(ws, t, P, meta[u.loop], u.index, false, A, au, sweep))
        return false;
    const double eps = ws.arr.eps;
    const Point o = ws.arr.origin;
    bool any = false;
    for (const Point e : {w.a, w.b}) {
        const Point el{e.x - o.x, e.y - o.y};
        const double at = sweepBetween(au, angleOf(A.c, el), A.s);
        if (!(A.r * at > eps) || !(A.r * (sweep - at) > eps))
            continue;
        const double ap = au + A.s * at;
        const Point x{A.c.x + A.r * std::cos(ap), A.c.y + A.r * std::sin(ap)};
        if (!(dist(x, el) <= 2.0 * eps))
            continue;
        bool near = false;
        for (const Pin& q : pins)
            near = near || (q.loop == u.loop && q.index == u.index && std::fabs(q.at - at) * A.r <= eps);
        any = true;                     // pinned there, now or by another pair
        if (near)
            continue;
        pins.push_back(Pin{u.loop, u.index, at});
    }
    return any;
}

// Output arc j written again through its pins (sweeps from its start, ascending, each more than
// eps of arc length from the ends and from each other): the start keeps its stored point; the
// pins are points of the reference, written rounded. False (nothing written) if a chord between
// consecutive written points would be eps / 2 or shorter.
bool rewriteWithPins(Workspace& ws, Topology& t, const Path& P, const std::vector<OutMeta>& M, std::size_t j, const std::vector<double>& at,
                     bool checkAll, Path& Q, std::vector<OutMeta>& N)
{
    ArcOut A;
    double au = 0.0, sweep = 0.0;
    if (at.empty() || !outputArcOf(ws, t, P, M, j, checkAll, A, au, sweep))
        return false;
    const std::size_t n = P.v.size();
    const double eps = ws.arr.eps;
    const Point o = ws.arr.origin;
    auto pointAt = [&A](double angle) { return Point{A.c.x + A.r * std::cos(angle), A.c.y + A.r * std::sin(angle)}; };
    Point prevW = P.v[j].p;
    for (const double s1 : at) {
        const Point m = pointAt(au + A.s * s1);
        const Point g{m.x + o.x, m.y + o.y};
        if (!(s1 > 0.0 && s1 < sweep) || chordAtMostHalfEps(prevW, g, eps))
            return false;
        prevW = g;
    }
    if (chordAtMostHalfEps(prevW, P.v[(j + 1) % n].p, eps))
        return false;
    Path R;
    std::vector<OutMeta> RM;
    A.out = &R;
    A.meta = &RM;
    Point from = M[j].local;
    double prev = 0.0;
    for (const double s1 : at) {
        const Point m = pointAt(au + A.s * s1);
        emitArc(A, from, au + A.s * prev, m, s1 - prev, 0);
        from = m;
        prev = s1;
    }
    emitArc(A, from, au + A.s * prev, M[(j + 1) % n].local, sweep - prev, 0);
    R.v[0].p = P.v[j].p;                       // the start keeps its stored point
    RM[0].input = M[j].input;
    RM[0].dartFirst = M[j].dartFirst;
    RM.back().dartLast = M[j].dartLast;
    Q.v.insert(Q.v.end(), R.v.begin(), R.v.end());
    N.insert(N.end(), RM.begin(), RM.end());
    return true;
}

// The steps of the tip cut of a spike: the cut at step/kTipSteps of the shorter side.
constexpr int kTipSteps = 32;

// The tip cut of a spike. Output segments jIn and jOut = jIn + 1 of loop P are two arcs,
// jIn arriving at the stored vertex v and jOut leaving it, on two reference arcs A and B that
// stay within 3/2 eps of each other near v: the loop runs out to v along A and back along B, and
// the two written arcs (each through rounded ends) cross again at X, far from v, where no chord
// at v reaches. Both are written again without their tip: A from its start to the point p of A
// at arc length L before v, the line from p to the point q of B at arc length L after v
// (reference B, in N(B, 3/2) exactly), and B from q on, with L = step/kTipSteps of the shorter
// of the two. The tip removed is a sliver: its side on A, from p to v, lies in N(B, 3/2) and its
// side on B, from v to q, in N(A, 3/2), exactly (X10 on the apex arcs of those sides), so no
// point of it is more than 3/2 eps from the region's other side, as G12 drops a sliver loop.
// Where p and q are eps / 2 apart or less (the chord rule), B is written from p. Writes the
// replacement of both segments into Q (meta N); false if this step gives none.
bool rewriteSpikeTip(Workspace& ws, Topology& t, const Path& P, const std::vector<OutMeta>& M, std::size_t jIn, int step, bool checkAll,
                     Path& Q, std::vector<OutMeta>& N, double lenAbs = 0.0, bool* wentWhole = nullptr)
{
    const std::size_t n = P.v.size(), jOut = (jIn + 1) % n;
    const OutMeta& ma = M[jIn];
    const OutMeta& mb = M[jOut];
    if (ma.seg < 0 || mb.seg < 0 || ma.dir == 0 || mb.dir == 0 || P.v[jIn].bulge == 0.0 || P.v[jOut].bulge == 0.0)
        return false;
    const XSeg& SA = ws.xseg[static_cast<std::size_t>(ma.seg)];
    const XSeg& SB = ws.xseg[static_cast<std::size_t>(mb.seg)];
    if (SA.bulge == 0.0 || SB.bulge == 0.0)
        return false;
    const double eps = ws.arr.eps;
    const Point o = ws.arr.origin;
    const Point lu = ma.local, lv = mb.local, lw = M[(jOut + 1) % n].local;
    auto init = [&](ArcOut& R, const XSeg& S, std::int32_t segIndex, int dir, const Tag& tag) {
        R.ws = &ws;
        R.t = &t;
        R.seg = &S;
        R.segIndex = segIndex;
        R.S = XCurve::segment(S.a, S.b, S.bulge);
        arcCentre(S.a, S.b, S.bulge, R.c, R.r);
        R.s = dir;
        R.eps = eps;
        R.tag = tag;
        R.checkAll = checkAll;
    };
    ArcOut A, B;
    init(A, SA, ma.seg, ma.dir, P.v[jIn].tag);
    init(B, SB, mb.seg, mb.dir, P.v[jOut].tag);
    const double au = angleOf(A.c, lu), avA = angleOf(A.c, lv), avB = angleOf(B.c, lv), aw = angleOf(B.c, lw);
    const double sweepA = runSweep(sweepBetween(au, avA, A.s), 4.0 * std::atan(std::fabs(SA.bulge)));
    const double sweepB = runSweep(sweepBetween(avB, aw, B.s), 4.0 * std::atan(std::fabs(SB.bulge)));
    if (!(sweepA > 0.0) || !(sweepB > 0.0))
        return false;
    // At the last step the shorter side goes whole: p is then u (A's start) or q is w (B's end).
    // With lenAbs > 0 (the family cut) the tip is cut at that arc length from v, or the
    // shorter side goes whole where it is not longer.
    const double shorter = std::min(A.r * sweepA, B.r * sweepB);
    const bool whole = lenAbs > 0.0 ? lenAbs >= shorter : step == kTipSteps;
    const bool wholeA = whole && A.r * sweepA <= B.r * sweepB;
    const bool wholeB = whole && !wholeA;
    const double len = lenAbs > 0.0 ? std::min(lenAbs, shorter) : shorter * step / kTipSteps;
    if (wentWhole)
        *wentWhole = whole;
    const double tA = wholeA ? sweepA : len / A.r, tB = wholeB ? sweepB : len / B.r;
    if (!(tA > 0.0 && (wholeA || tA < sweepA)) || !(tB > 0.0 && (wholeB || tB < sweepB)))
        return false;
    auto pointOn = [](const ArcOut& R, double a) { return Point{R.c.x + R.r * std::cos(a), R.c.y + R.r * std::sin(a)}; };
    auto global = [&o](Point x) { return Point{x.x + o.x, x.y + o.y}; };
    const double aP = avA - A.s * tA, aQ = avB + B.s * tB;
    const Point p = wholeA ? lu : pointOn(A, aP), q = wholeB ? lw : pointOn(B, aQ);
    // The tip is a sliver: each of its sides within 3/2 eps of the other side's reference.
    const Point pm = pointOn(A, avA - A.s * tA / 2.0), qm = pointOn(B, avB + B.s * tB / 2.0);
    if (!xInside(XPrim::arcOf(XCurve::segment(p, lv, apexBulge(p, lv, pm))), B.S, XLen{3, -1}, eps) ||
        !xInside(XPrim::arcOf(XCurve::segment(lv, q, apexBulge(lv, q, qm))), A.S, XLen{3, -1}, eps))
        return false;
    // The join: the line from p to q in N(B, 3/2) (so p is too).
    if (!xInside(XPrim::arcOf(XCurve::segment(p, q, 0.0)), B.S, XLen{3, -1}, eps))
        return false;
    const Point written0 = P.v[jIn].p, written1 = P.v[(jOut + 1) % n].p;
    const Point gp = wholeA ? written0 : global(p), gq = wholeB ? written1 : global(q);
    const bool join = chordAtMostHalfEps(gp, gq, eps);
    if (join && (wholeA || wholeB))
        return false;
    if ((!wholeA && chordAtMostHalfEps(written0, gp, eps)) || (!wholeB && chordAtMostHalfEps(join ? gp : gq, written1, eps)))
        return false;
    Path R;
    std::vector<OutMeta> RM;
    A.out = &R;
    A.meta = &RM;
    B.out = &R;
    B.meta = &RM;
    if (!wholeA) {
        emitArc(A, lu, au, p, sweepA - tA, 0);
        R.v[0].p = written0;              // the start keeps its stored point
        RM[0].input = ma.input;
    }
    if (!join) {
        R.v.push_back(outVertex(gp, 0.0, B.tag));
        RM.push_back(OutMeta{p, mb.seg, 0});
        if (wholeA)
            RM.back().input = ma.input;
        if (checkAll)
            checkPart(t, SB, p, q, 0.0, eps);
    }
    if (!wholeB)
        emitArc(B, join ? p : q, aQ, lw, sweepB - tB, 0);
    Q.v.insert(Q.v.end(), R.v.begin(), R.v.end());
    N.insert(N.end(), RM.begin(), RM.end());
    return true;
}

// ---- The wedge cut.
//
// One side of a wedge at a stored vertex v: an output segment arriving at v (the wedge's first
// side) or leaving it (its second), an arc on an arc reference or a line on a line reference.
struct WedgeSide {
    const Path*                 P = nullptr;
    const std::vector<OutMeta>* M = nullptr;
    std::size_t                 j = 0;
};

// The data of a side for the cut at arc length L from v.
struct SideGeom {
    const XSeg* S = nullptr;
    bool        arc = false;
    ArcOut      A;                 // arcs: centre, radius, direction (as rewriteSpikeTip)
    Point       far;               // the local point of its end away from v
    Point       written;           // the written point of that end
    double      length = 0.0;      // its length (rounded: for the choice of L only)
    double      aV = 0.0, aFar = 0.0, sweep = 0.0;   // arcs: the angles at v and at the far end, the sweep
};

bool sideGeom(Workspace& ws, Topology& t, const WedgeSide& w, bool arriving, Point lv, bool checkAll, SideGeom& g)
{
    const Path& P = *w.P;
    const std::vector<OutMeta>& M = *w.M;
    const std::size_t n = P.v.size();
    if (n < 2)
        return false;
    const OutMeta& m = M[w.j];
    if (m.seg < 0 || m.innerCount != 0)
        return false;
    const XSeg& S = ws.xseg[static_cast<std::size_t>(m.seg)];
    g.S = &S;
    const double bulge = P.v[w.j].bulge;
    const std::size_t jn = (w.j + 1) % n;
    g.far = arriving ? m.local : M[jn].local;
    g.written = arriving ? P.v[w.j].p : P.v[jn].p;
    if (!same(arriving ? M[jn].local : m.local, lv))
        return false;                               // not a side at v
    if (bulge == 0.0) {
        if (S.bulge != 0.0 || m.dir != 0)
            return false;
        g.arc = false;
        g.length = dist(lv, g.far);
        return g.length > 0.0;
    }
    if (S.bulge == 0.0 || m.dir == 0)
        return false;
    g.arc = true;
    ArcOut& A = g.A;
    A.ws = &ws;
    A.t = &t;
    A.seg = &S;
    A.segIndex = m.seg;
    A.S = XCurve::segment(S.a, S.b, S.bulge);
    arcCentre(S.a, S.b, S.bulge, A.c, A.r);
    A.s = m.dir;
    A.eps = ws.arr.eps;
    A.tag = P.v[w.j].tag;
    A.checkAll = checkAll;
    A.out = nullptr;
    A.meta = nullptr;
    g.aV = angleOf(A.c, lv);
    g.aFar = angleOf(A.c, g.far);
    const double thetaS = 4.0 * std::atan(std::fabs(S.bulge));
    g.sweep = runSweep(arriving ? sweepBetween(g.aFar, g.aV, A.s) : sweepBetween(g.aV, g.aFar, A.s), thetaS);
    g.length = A.r * g.sweep;
    return g.sweep > 0.0;
}

// The point of a side at arc length L from v (local frame), and for arcs its angle.
Point sidePoint(const SideGeom& g, bool arriving, Point lv, double L, double& angle)
{
    if (g.arc) {
        const double tA = L / g.A.r;
        angle = arriving ? g.aV - g.A.s * tA : g.aV + g.A.s * tA;
        return Point{g.A.c.x + g.A.r * std::cos(angle), g.A.c.y + g.A.r * std::sin(angle)};
    }
    angle = 0.0;
    const double f = L / g.length;
    return Point{lv.x + (g.far.x - lv.x) * f, lv.y + (g.far.y - lv.y) * f};
}

// The piece of a side from v to its point at arc length L, as a segment of the local frame (the
// apex arc through the curve point at L / 2 for arcs).
XCurve sidePiece(const SideGeom& g, bool arriving, Point lv, double L, Point p)
{
    if (!g.arc)
        return arriving ? XCurve::segment(p, lv, 0.0) : XCurve::segment(lv, p, 0.0);
    double am = 0.0;
    const Point m = sidePoint(g, arriving, lv, L / 2.0, am);
    return arriving ? XCurve::segment(p, lv, apexBulge(p, lv, m)) : XCurve::segment(lv, p, apexBulge(lv, p, m));
}

// The cut of the tip of the wedge at v between side a (arriving at v) and side b (leaving it) at
// arc length L from v: a written from its far end to its point p at L, the line from p to the
// point q of b at L, and b from q to its far end (b from p where p and q are eps / 2 apart or
// less: the chord rule). Accepted only where the tip is a sliver, decided exactly (X10): the
// piece of a from p to v within 3/2 eps of b's reference, the piece of b from v to q within 3/2 eps
// of a's, and the line p q within 3/2 eps of b's (it is written on b's reference). Writes the
// replacement of the two segments into Q (meta N); false if the cut at L is refused. Sides may
// be arcs or lines, in one loop or in two.
bool wedgeTip(Workspace& ws, Topology& t, const WedgeSide& a, const WedgeSide& b, double L, bool checkAll, Path& Q, std::vector<OutMeta>& N)
{
    const double eps = ws.arr.eps;
    const Point o = ws.arr.origin;
    const Point lv = (*b.M)[b.j].local;
    SideGeom ga, gb;
    if (!sideGeom(ws, t, a, true, lv, checkAll, ga) || !sideGeom(ws, t, b, false, lv, checkAll, gb))
        return false;
    // Both sides go on beyond L by more than eps (so the rests are not points).
    if (!(L > 0.0) || !(L + eps < ga.length) || !(L + eps < gb.length))
        return false;
    double angP = 0.0, angQ = 0.0;
    const Point p = sidePoint(ga, true, lv, L, angP), q = sidePoint(gb, false, lv, L, angQ);
    const XCurve SA = XCurve::segment(ga.S->a, ga.S->b, ga.S->bulge), SB = XCurve::segment(gb.S->a, gb.S->b, gb.S->bulge);
    // The tip is a sliver. (The rests: an arc's is written by emitArc, checked exactly; a line's
    // runs from its far end to p, a point of the drawing between v and that end, both within rho
    // of the line, so within rho of it too: N(S, rho) is convex.)
    if (!xInside(XPrim::arcOf(sidePiece(ga, true, lv, L, p)), SB, XLen{3, -1}, eps) ||
        !xInside(XPrim::arcOf(sidePiece(gb, false, lv, L, q)), SA, XLen{3, -1}, eps))
        return false;
    if (!xInside(XPrim::arcOf(XCurve::segment(p, q, 0.0)), SB, XLen{3, -1}, eps))
        return false;
    const Point gp{p.x + o.x, p.y + o.y}, gq{q.x + o.x, q.y + o.y};
    const bool join = chordAtMostHalfEps(gp, gq, eps);
    if (chordAtMostHalfEps(ga.written, gp, eps) || chordAtMostHalfEps(join ? gp : gq, gb.written, eps))
        return false;
    const OutMeta& ma = (*a.M)[a.j];
    const OutMeta& mb = (*b.M)[b.j];
    const Tag tagA = a.P->v[a.j].tag, tagB = b.P->v[b.j].tag;
    Path R;
    std::vector<OutMeta> RM;
    if (ga.arc) {
        ga.A.out = &R;
        ga.A.meta = &RM;
        emitArc(ga.A, ga.far, ga.aFar, p, ga.sweep - L / ga.A.r, 0);
        R.v[0].p = ga.written;                     // the start keeps its stored point
    } else {
        R.v.push_back(outVertex(ga.written, 0.0, tagA));
        RM.push_back(OutMeta{ga.far, ma.seg, 0});
        if (checkAll)
            checkPart(t, *ga.S, ga.far, p, 0.0, eps);
    }
    RM[0].input = ma.input;
    if (!join) {
        R.v.push_back(outVertex(gp, 0.0, tagB));
        RM.push_back(OutMeta{p, mb.seg, 0});
        if (checkAll)
            checkPart(t, *gb.S, p, q, 0.0, eps);
    }
    const Point from = join ? p : q;
    if (gb.arc) {
        gb.A.out = &R;
        gb.A.meta = &RM;
        const std::size_t at = R.v.size();
        emitArc(gb.A, from, angQ, gb.far, gb.sweep - L / gb.A.r, 0);
        if (join)
            R.v[at].p = gp;
    } else {
        R.v.push_back(outVertex(join ? gp : gq, 0.0, tagB));
        RM.push_back(OutMeta{from, mb.seg, 0});
        if (checkAll)
            checkPart(t, *gb.S, from, gb.far, 0.0, eps);
    }
    Q.v.insert(Q.v.end(), R.v.begin(), R.v.end());
    N.insert(N.end(), RM.begin(), RM.end());
    return true;
}

// The step of L in the wedge cut: 2^(1/4), so that the window of L where the sides are more than
// eps / 2 apart and the tip is still a sliver (a factor of about sqrt(3) for sides that part
// quadratically) holds at least one step.
constexpr double kWedgeStep = 1.189207115002721;

// Whether the points of the two sides at arc length L from v are written more than eps / 2
// apart (the chord rule, exactly): the cut is then a line, and the rests leave its two ends.
bool wedgeApart(Workspace& ws, Topology& t, const WedgeSide& a, const WedgeSide& b, double L)
{
    const Point o = ws.arr.origin;
    const Point lv = (*b.M)[b.j].local;
    SideGeom ga, gb;
    if (!sideGeom(ws, t, a, true, lv, false, ga) || !sideGeom(ws, t, b, false, lv, false, gb))
        return false;
    double angle = 0.0;
    const Point p = sidePoint(ga, true, lv, L, angle), q = sidePoint(gb, false, lv, L, angle);
    return !chordAtMostHalfEps(Point{p.x + o.x, p.y + o.y}, Point{q.x + o.x, q.y + o.y}, ws.arr.eps);
}

// G12, in place on the loops and their output data: a loop with |area| <=
// eps * length is dropped unless a loop that is kept lies inside it. It then encloses that loop,
// whose own |area| is above eps times its length, and dropping it alone would leave the loops
// inside it without the loop that bounds them (a hole at depth 0: C5 on every attempt). Judged
// from the innermost loops out, on the tree of all the loops, only when some loop is a sliver.
// A loop of fewer than two vertices is dropped.
void dropSlivers(Paths& loops, std::vector<std::vector<OutMeta>>& meta, double eps, Topology& t)
{
    const std::size_t n = loops.size();
    std::vector<std::uint8_t> sliver(n, 0), keep(n, 1);
    bool anySliver = false;
    for (std::size_t k = 0; k < n; ++k) {
        const Path& P = loops[k];
        if (P.v.size() < 2) {
            keep[k] = 0;
            continue;
        }
        sliver[k] = std::fabs(pathArea(P)) <= eps * pathLength(P) ? 1 : 0;
        anySliver = anySliver || sliver[k];
    }
    if (anySliver) {
        // The tree of the loops of two vertices or more (nest takes them as they are).
        Paths cand;
        std::vector<std::size_t> from;
        for (std::size_t k = 0; k < n; ++k)
            if (keep[k]) {
                cand.push_back(loops[k]);
                from.push_back(k);
            }
        const Nesting T = nestLoops(cand, eps);   // not the public nest: eps may be below 2^-250
        std::vector<std::size_t> order(cand.size());
        for (std::size_t k = 0; k < order.size(); ++k)
            order[k] = k;
        std::stable_sort(order.begin(), order.end(), [&T](std::size_t a, std::size_t b) { return T.depth[a] > T.depth[b]; });
        std::vector<std::uint8_t> keptInside(cand.size(), 0);
        for (const std::size_t c : order) {
            const std::size_t k = from[c];
            keep[k] = (!sliver[k] || keptInside[c]) ? 1 : 0;
            if (sliver[k] && keptInside[c])
                ++t.stats.keptSlivers;
            if (keep[k] && T.parent[c] >= 0)
                keptInside[static_cast<std::size_t>(T.parent[c])] = 1;
        }
    }
    std::size_t w = 0;
    for (std::size_t k = 0; k < n; ++k) {
        if (!keep[k]) {
            ++t.stats.droppedSlivers;
            continue;
        }
        if (w != k) {
            loops[w] = std::move(loops[k]);
            meta[w] = std::move(meta[k]);
        }
        ++w;
    }
    loops.resize(w);
    meta.resize(w);
}

// The chord rule on the written loops (the rule above): every written chord of eps / 2 or
// less (exactly) has its two ends made one point, as 3.2 does on input ("chord shorter than
// eps / 2: segment removed, its neighbours joined at the welded vertex"). The ends are welded
// across all loops at once (a point two loops share stays one point): the points joined by such
// chords form classes, each class becomes its input point if it has one (G15; the least in
// (x, y) order if it has several), else its least point in (x, y) order, and the segments that
// became a point are removed, the vertex before taking the bulge, tag and data of the segment
// after. Each class is within eps / 2 of each of its chords' ends, so a vertex moves by at most
// a few eps / 2 (a class is a chain of vertices more than eps / 2 - 0.09 eps apart in the
// frame, R1); G3 and I1 are checked after it (repairOutputI1). Returns the vertices
// moved; at most 8 rounds (a moved vertex can make a new short chord).
int weldShortChords(ExtractScratch& X, double eps)
{
    int moved = 0;
    Paths& loops = X.loops;
    for (int round = 0; round < 8; ++round) {
        bool any = false;
        for (const Path& P : loops) {
            const std::size_t n = P.v.size();
            for (std::size_t j = 0; n >= 2 && j < n && !any; ++j)
                any = chordAtMostHalfEps(P.v[j].p, P.v[(j + 1) % n].p, eps);
            if (any)
                break;
        }
        if (!any)
            break;
        // The distinct points, their classes (union-find) and whether a class holds an input point.
        std::vector<Point>& pts = X.weldPts;
        pts.clear();
        for (const Path& P : loops)
            for (const camclip::Vertex& v : P.v)
                pts.push_back(v.p);
        std::sort(pts.begin(), pts.end(), lexLess);
        pts.erase(std::unique(pts.begin(), pts.end(), same), pts.end());
        auto idOf = [&pts](Point p) {
            return static_cast<std::int32_t>(std::lower_bound(pts.begin(), pts.end(), p, lexLess) - pts.begin());
        };
        std::vector<std::int32_t>& uf = X.weldUf;
        uf.resize(pts.size());
        for (std::size_t k = 0; k < uf.size(); ++k)
            uf[k] = static_cast<std::int32_t>(k);
        auto root = [&uf](std::int32_t a) {
            while (uf[static_cast<std::size_t>(a)] != a) {
                uf[static_cast<std::size_t>(a)] = uf[static_cast<std::size_t>(uf[static_cast<std::size_t>(a)])];
                a = uf[static_cast<std::size_t>(a)];
            }
            return a;
        };
        std::vector<std::uint8_t>& input = X.weldInput;
        input.assign(pts.size(), 0);
        for (std::size_t li = 0; li < loops.size(); ++li) {
            const Path& P = loops[li];
            const std::size_t n = P.v.size();
            for (std::size_t j = 0; j < n; ++j) {
                if (X.meta[li][j].input)
                    input[static_cast<std::size_t>(idOf(P.v[j].p))] = 1;
                if (n >= 2 && chordAtMostHalfEps(P.v[j].p, P.v[(j + 1) % n].p, eps)) {
                    const std::int32_t a = root(idOf(P.v[j].p)), b = root(idOf(P.v[(j + 1) % n].p));
                    if (a != b)
                        uf[static_cast<std::size_t>(std::max(a, b))] = std::min(a, b);
                }
            }
        }
        // The point of each class: its least input point, else its least point (pts is sorted,
        // so the first member met is the least).
        std::vector<std::int32_t>& rep = X.weldId;
        rep.assign(pts.size(), -1);
        for (std::size_t k = 0; k < pts.size(); ++k) {
            const std::size_t r = static_cast<std::size_t>(root(static_cast<std::int32_t>(k)));
            if (rep[r] < 0 || (input[k] && !input[static_cast<std::size_t>(rep[r])]))
                rep[r] = static_cast<std::int32_t>(k);
        }
        for (std::size_t li = 0; li < loops.size(); ++li) {
            Path& P = loops[li];
            std::vector<OutMeta>& M = X.meta[li];
            const std::size_t n = P.v.size();
            Path Q;
            Q.closed = P.closed;
            std::vector<OutMeta> N;
            for (std::size_t j = 0; j < n; ++j) {
                const std::size_t r = static_cast<std::size_t>(rep[static_cast<std::size_t>(root(idOf(P.v[j].p)))]);
                camclip::Vertex v = P.v[j];
                OutMeta m = M[j];
                if (!same(v.p, pts[r])) {
                    v.p = pts[r];
                    m.input = input[r];
                    ++moved;
                }
                if (!Q.v.empty() && same(Q.v.back().p, v.p)) {
                    // The segment from the vertex before to this one is a point: removed.
                    const Point keep = Q.v.back().p;
                    const std::uint8_t keepInput = static_cast<std::uint8_t>(N.back().input | m.input);
                    Q.v.back() = v;
                    Q.v.back().p = keep;
                    N.back() = m;
                    N.back().input = keepInput;
                    continue;
                }
                Q.v.push_back(v);
                N.push_back(m);
            }
            while (Q.v.size() > 1 && same(Q.v.back().p, Q.v.front().p)) {
                Q.v.pop_back();                     // the closing segment is a point
                N.pop_back();
            }
            P = std::move(Q);
            M = std::move(N);
        }
    }
    return moved;
}

// A loop that passes one written point twice is cut there into two loops, as the trace
// cuts a loop at a vertex it passes twice (I1). Joins of offsets make such loops: a
// loop a arriving at v and a loop b leaving it become one that passes v twice, and where the next
// round parts the two arcs at v by chords instead of cutting the tip off, v stays
// in it twice. The cut keeps every segment, in its direction and in its order from each copy of
// the point to the next: the boundary, and so the region and the exact I1 check of every pair of
// segments, is the same; only the loops are two. Returns the number of cuts.
int splitAtRepeatedPoints(Paths& loops, std::vector<std::vector<OutMeta>>& meta)
{
    int cuts = 0;
    std::vector<std::size_t> idx;
    for (std::size_t li = 0; li < loops.size(); ++li) {
        for (;;) {
            const std::size_t n = loops[li].v.size();
            idx.resize(n);
            for (std::size_t k = 0; k < n; ++k)
                idx[k] = k;
            const Path& P = loops[li];
            std::sort(idx.begin(), idx.end(), [&P](std::size_t a, std::size_t b) {
                const Point pa = P.v[a].p, pb = P.v[b].p;
                if (pa.x != pb.x)
                    return pa.x < pb.x;
                if (pa.y != pb.y)
                    return pa.y < pb.y;
                return a < b;
            });
            std::size_t i = n, j = n;
            for (std::size_t k = 0; k + 1 < n; ++k)
                if (same(P.v[idx[k]].p, P.v[idx[k + 1]].p)) {
                    i = std::min(idx[k], idx[k + 1]);
                    j = std::max(idx[k], idx[k + 1]);
                    break;
                }
            if (i == n)
                break;
            Path B;
            B.closed = P.closed;
            std::vector<OutMeta> MB;
            for (std::size_t k = j; k < n + i; ++k) {
                B.v.push_back(P.v[k % n]);
                MB.push_back(meta[li][k % n]);
            }
            Path A;
            A.closed = P.closed;
            std::vector<OutMeta> MA;
            for (std::size_t k = i; k < j; ++k) {
                A.v.push_back(P.v[k]);
                MA.push_back(meta[li][k]);
            }
            loops[li] = std::move(A);
            meta[li] = std::move(MA);
            loops.push_back(std::move(B));
            meta.push_back(std::move(MB));
            ++cuts;
        }
    }
    return cuts;
}

// The largest k tried for the chords of a spike: a chord of sweep / 2^k; by k = 30 every
// chord of an arc in the domain is eps / 2 or shorter long before.
constexpr int kSpikeMaxK = 30;

// The exact I1 check of the output loops and the repair at common stored ends. False if a pair
// still meets badly: C5.
bool repairOutputI1(Workspace& ws, Topology& t, ExtractScratch& X, bool checkAll)
{
    Paths& loops = X.loops;
    std::vector<std::vector<OutMeta>>& meta = X.meta;
    const double eps = ws.arr.eps;
    std::vector<OutSeg> segs;
    std::vector<std::pair<std::int32_t, std::int32_t>> bad;
    std::vector<std::vector<int>> cut(loops.size());
    std::vector<std::vector<std::array<int, 2>>> force(loops.size());   // forced k at start, end
    std::vector<std::vector<int>> tip(loops.size());   // per arriving arc: the step of a tip cut
    struct Splice {
        std::size_t a, ja, b, jb;      // loop a arriving at v with segment ja, loop b leaving it with jb
    };
    std::vector<Splice> splices;       // the joins of a round
    std::vector<Pin> pins;             // the pins of a round
    // Where a round pins arcs and the repair still fails, the trouble points are those of
    // the first round that pinned, as when that round failed before the pins.
    std::size_t troubleAtPin = SIZE_MAX;
    auto failed = [&]() {
        ++t.stats.i1Unrepaired;
        if (troubleAtPin != SIZE_MAX && X.trouble.size() > troubleAtPin)
            X.trouble.resize(troubleAtPin);
        return false;
    };
    // An output segment written for a chord (ChordChains) is an inner element of its chain, which
    // meets no other output segment but its neighbours at their common ends (offset/votes.cpp, the
    // chains: nothing else within 8 eps, neighbours apart from their joint): it is not paired.
    auto ofChain = [&ws](const OutMeta& m) {
        return ws.chords && m.seg >= 0 && ws.chords->chainOf(ws.xseg[static_cast<std::size_t>(m.seg)].tag) >= 0;
    };
    for (int round = 0; round < 6; ++round) {
        segs.clear();
        for (std::size_t li = 0; li < loops.size(); ++li) {
            const Path& P = loops[li];
            const std::size_t n = P.v.size();
            for (std::size_t j = 0; j < n; ++j)
                if (!ofChain(meta[li][j]))
                    segs.push_back(OutSeg{P.v[j].p, P.v[(j + 1) % n].p, P.v[j].bulge, li, j});
        }
        findBadPairs(segs, eps, X.outTree, X.outBoxes, bad);
        if (bad.empty()) {
            t.stats.i1LoopSplits += splitAtRepeatedPoints(loops, meta);
            return true;
        }
        ++t.stats.i1Rounds;
        for (const auto& pr : bad)
            for (const std::int32_t k : {pr.first, pr.second}) {
                X.trouble.push_back(segs[static_cast<std::size_t>(k)].a);
                X.trouble.push_back(segs[static_cast<std::size_t>(k)].b);
            }
        auto report = [&]() {
            if (std::vector<I1Pair>* sink = i1FailureSink())
                for (const auto& pr : bad) {
                    const OutSeg& s0 = segs[static_cast<std::size_t>(pr.first)];
                    const OutSeg& s1 = segs[static_cast<std::size_t>(pr.second)];
                    sink->push_back(I1Pair{s0.a, s0.b, s0.bulge, s1.a, s1.b, s1.bulge});
                }
        };
        for (std::size_t li = 0; li < loops.size(); ++li)
            cut[li].assign(loops[li].v.size(), 0);
        bool any = false;
        pins.clear();
        for (const auto& pr : bad) {
            const OutSeg& s = segs[static_cast<std::size_t>(pr.first)];
            const OutSeg& u = segs[static_cast<std::size_t>(pr.second)];
            // A line that is a run of two edges or more is written again through its inner
            // vertices: merged, it leaves them out, and two runs between the same two
            // vertices through different inner vertices (two input lines that meet twice within
            // eps, both snapped through the same vertices) become one stretch written twice.
            bool unmerge = false;
            for (const OutSeg* q : {&s, &u})
                if (q->bulge == 0.0 && meta[q->loop][q->index].innerCount > 0) {
                    cut[q->loop][q->index] |= 4;
                    unmerge = true;
                }
            if (unmerge) {
                any = true;
                continue;
            }
            const int es = sharedEndOf(s, u), eu = sharedEndOf(u, s);
            if (es < 0 || eu < 0) {
                // They meet away from every common stored end: the arcs are pinned to their
                // references at the other's ends near them, else C5.
                const bool pinS = !pinRefusedFlag() && pinsFor(ws, t, loops, meta, s, u, pins);
                const bool pinU = !pinRefusedFlag() && pinsFor(ws, t, loops, meta, u, s, pins);
                if (!pinS && !pinU) {
                    report();
                    return failed();
                }
                continue;
            }
            // The two segments and their common stored ends, a named array (no reference into a
            // temporary list: GCC 15 -Wdangling-reference).
            const OutSeg* const pairSeg[2] = {&s, &u};
            const int pairEnd[2] = {es, eu};
            for (int h = 0; h < 2; ++h) {
                const OutSeg& q = *pairSeg[h];
                const std::vector<OutMeta>& qm = meta[q.loop];
                if (q.bulge != 0.0 && qm[q.index].dir != 0 && qm[q.index].seg >= 0) {
                    cut[q.loop][q.index] |= pairEnd[h] == 0 ? 1 : 2;
                    any = true;
                }
            }
        }
        if (!pins.empty()) {
            // The round writes the pins only; the next finds the pairs again.
            if (troubleAtPin == SIZE_MAX)
                troubleAtPin = X.trouble.size();
            std::sort(pins.begin(), pins.end(), [](const Pin& a, const Pin& b) {
                return a.loop != b.loop ? a.loop < b.loop : a.index != b.index ? a.index < b.index : a.at < b.at;
            });
            std::vector<double> at;
            bool wrote = false;
            for (std::size_t li = 0; li < loops.size(); ++li) {
                const Path& P = loops[li];
                const std::vector<OutMeta>& M = meta[li];
                auto it = std::lower_bound(pins.begin(), pins.end(), li, [](const Pin& a, std::size_t l) { return a.loop < l; });
                if (it == pins.end() || it->loop != li)
                    continue;
                Path Q;
                Q.closed = P.closed;
                std::vector<OutMeta> N;
                for (std::size_t j = 0; j < P.v.size(); ++j) {
                    at.clear();
                    for (; it != pins.end() && it->loop == li && it->index == j; ++it)
                        at.push_back(it->at);
                    if (!at.empty() && rewriteWithPins(ws, t, P, M, j, at, checkAll, Q, N)) {
                        ++t.stats.i1Pins;
                        wrote = true;
                        continue;
                    }
                    Q.v.push_back(P.v[j]);
                    N.push_back(M[j]);
                }
                loops[li] = std::move(Q);
                meta[li] = std::move(N);
            }
            if (!wrote) {
                report();
                return failed();
            }
            continue;
        }
        if (!any) {
            report();                        // no arc to cut: two lines, or lines on struts
            return failed();
        }
        // A spike: the pair is two arcs of one loop, one arriving at v and the next leaving
        // it, both cut at v. Where both arcs leave v nearly tangent and curve to the same side,
        // the loop turns back at v and its two sides cross again at X near v. The cut removes
        // that crossing only if both chords reach beyond X and leave v in the order of the arcs
        // beyond X: the chord of the arc that curves more must turn more, by more than the
        // difference of the tangents. The least k at each end (the longest chord in N(S, 3/2))
        // need not do so: a chord of half the sweep of a large arc then crosses the rest of the
        // smaller arc. So the two chords are chosen together: the pairs (k at v of the arriving
        // arc, k at v of the leaving one) in the order of their sum, the least ks first (the
        // choice above, kept wherever it works), the first whose four or more new segments meet
        // nowhere but at their common stored ends (meetBadly, exact). If none does, the least ks
        // are kept and the next round finds the pair (C5).
        for (std::size_t li = 0; li < loops.size(); ++li)
            force[li].assign(loops[li].v.size(), std::array<int, 2>{{0, 0}});
        for (std::size_t li = 0; li < loops.size(); ++li)
            tip[li].assign(loops[li].v.size(), 0);
        for (const auto& pr : bad) {
            const OutSeg& s = segs[static_cast<std::size_t>(pr.first)];
            const OutSeg& u = segs[static_cast<std::size_t>(pr.second)];
            if (s.loop != u.loop || s.bulge == 0.0 || u.bulge == 0.0)
                continue;
            const std::size_t li = s.loop, n = loops[li].v.size();
            if (n < 3)
                continue;
            std::size_t jIn, jOut;
            if ((s.index + 1) % n == u.index && sharedEndOf(s, u) == 1 && sharedEndOf(u, s) == 0) {
                jIn = s.index;
                jOut = u.index;
            } else if ((u.index + 1) % n == s.index && sharedEndOf(u, s) == 1 && sharedEndOf(s, u) == 0) {
                jIn = u.index;
                jOut = s.index;
            } else {
                continue;
            }
            if (!(cut[li][jIn] & 2) || !(cut[li][jOut] & 1) || (cut[li][jIn] & 4) || (cut[li][jOut] & 4))
                continue;
            {
                // More than the two arcs of the spike at v: the fan below chooses for all of them
                // with the tip cut where the two find no chords.
                const Point v = loops[li].v[jOut].p;
                int at = 0;
                Box vb;
                vb.xmin = vb.xmax = v.x;
                vb.ymin = vb.ymax = v.y;
                X.outTree.overlaps(vb, [&](std::int32_t i) {
                    const OutSeg& q = segs[static_cast<std::size_t>(i)];
                    if (same(q.a, v) != same(q.b, v))
                        ++at;
                    return true;
                });
                if (at > 2)
                    continue;
            }
            const Path& P = loops[li];
            const std::vector<OutMeta>& M = meta[li];
            const TopologyStats saved = t.stats;
            // 1: the new segments meet only at common stored ends; 0: they meet elsewhere; -1:
            // the ks give no chord (too short, or not in N(S, 3/2)).
            auto trial = [&](int kIn, int kOut) {
                Path Q;
                Q.closed = false;
                std::vector<OutMeta> NQ;
                if (!rewriteWithChords(ws, t, P, M, jIn, cut[li][jIn], false, Q, NQ, force[li][jIn][0], kIn) ||
                    !rewriteWithChords(ws, t, P, M, jOut, cut[li][jOut], false, Q, NQ, kOut, force[li][jOut][1]))
                    return -1;
                std::vector<OutSeg> ns;
                for (std::size_t i = 0; i < Q.v.size(); ++i)
                    ns.push_back(OutSeg{Q.v[i].p, i + 1 < Q.v.size() ? Q.v[i + 1].p : P.v[(jOut + 1) % n].p, Q.v[i].bulge, li, i});
                for (std::size_t a = 0; a < ns.size(); ++a)
                    for (std::size_t b = a + 1; b < ns.size(); ++b)
                        if (meetBadly(ns[a], ns[b], eps))
                            return 0;
                return 1;
            };
            bool found = false, first = true, moved = false;
            for (int sum = 2; sum <= 2 * kSpikeMaxK && !found; ++sum)
                for (int kIn = std::max(1, sum - kSpikeMaxK); kIn <= std::min(kSpikeMaxK, sum - 1) && !found; ++kIn) {
                    const int kOut = sum - kIn;
                    const int r = trial(kIn, kOut);
                    if (r < 0)
                        continue;
                    if (r > 0) {
                        found = true;
                        moved = !first;
                        force[li][jIn][1] = kIn;
                        force[li][jOut][0] = kOut;
                    }
                    first = false;
                }
            // where no pair of chords at v serves, the tip of the spike, a sliver, is cut
            // off (rewriteSpikeTip): the least step whose new segments meet nowhere but at their
            // common ends. One tip per arc.
            const std::size_t jPrev = (jIn + n - 1) % n;
            if (!found && cut[li][jIn] == 2 && cut[li][jOut] == 1 && tip[li][jOut] == 0 && tip[li][jPrev] == 0)
                for (int step = 1; step <= kTipSteps; ++step) {
                    Path Q;
                    Q.closed = false;
                    std::vector<OutMeta> NQ;
                    if (!rewriteSpikeTip(ws, t, P, M, jIn, step, false, Q, NQ))
                        continue;
                    std::vector<OutSeg> ns;
                    for (std::size_t i = 0; i < Q.v.size(); ++i)
                        ns.push_back(OutSeg{Q.v[i].p, i + 1 < Q.v.size() ? Q.v[i + 1].p : P.v[(jOut + 1) % n].p, Q.v[i].bulge, li, i});
                    bool clean = true;
                    for (std::size_t a = 0; a < ns.size() && clean; ++a)
                        for (std::size_t b = a + 1; b < ns.size() && clean; ++b)
                            clean = !meetBadly(ns[a], ns[b], eps);
                    if (clean) {
                        tip[li][jIn] = step;
                        break;
                    }
                }
            t.stats = saved;
            if (moved)
                ++t.stats.i1SpikeChords;
        }
        // A fan (chose the chords of two arcs at a time): the output segments with a
        // common stored end v, where a failing pair has v as a common stored end and an arc is cut
        // there. Where three or more arcs leave v nearly tangent and curve to the same side (circles
        // nested and all tangent at v), the chords of every pair must be ordered alike: with v at
        // the origin, the tangent along x and the centres above it, the chord of an arc of radius
        // r_j at sweep t_j, y = x t_j / 2, meets an arc of radius r_i < r_j again at x = r_i t_j,
        // so the arc that curves more must be cut beyond it, t_i > t_j, and then the two chords meet
        // only at v and each arc beyond its chord stays on its side of the other's chord (the arc
        // of r_j below the chord of r_i up to x = r_j t_i, beyond the end r_i t_i of that chord).
        // Chosen a pair at a time, the chord of one pair crossed an arc of a third that had not
        // failed yet, or was cut by the least k alone in a later round, and the rest of an arc then
        // crossed another's chord with no common stored end (C5 at every attempt). So the chords
        // at v are chosen for the whole fan: the arcs in the order of their reference radius, the
        // least first (the arc that curves most takes the longest chord, which is what the others
        // need), each with the least k whose new segments meet badly with none of the fan's
        // segments placed before it (meetBadly, exact); an arc that no failing pair cut at v is
        // first tried as it is. Where an arc finds no k and what blocks it is an arc placed uncut,
        // that arc is cut too and the fan is placed again. Lines, merged runs, chords fixed by a
        // spike (above: a spike whose v has no other segment) and arcs not to be cut are placed as
        // they are, first; the two arcs of a spike at a v with other segments are arcs of the fan
        // like any other (chosen alone, the spike's chords blocked a third arc for every k). If
        // an arc still finds no k, its partner is the arc that blocked one of its chords, of the
        // other end (arriving where it leaves), of the radius nearest to its own (the arc next to
        // it across the horn): if the two are one loop turning back at v, the tip of that spike is
        // cut off where it is a sliver; if they are two loops, the loops are joined at v
        // (below). Else it keeps the least k and the next round finds the pair (C5, as
        // before). Every choice is exact and decides only among outputs that the exact I1 check
        // accepts, so it cannot make a region wrong. A fan with a spike tip chosen at v is left to
        // the tip.
        {
            std::vector<Point> fanAt;
            for (const auto& pr : bad) {
                const OutSeg& s = segs[static_cast<std::size_t>(pr.first)];
                const OutSeg& u = segs[static_cast<std::size_t>(pr.second)];
                const int es = sharedEndOf(s, u), eu = sharedEndOf(u, s);
                if (es < 0 || eu < 0)
                    continue;
                const bool cutS = s.bulge != 0.0 && (cut[s.loop][s.index] & (es == 0 ? 1 : 2)) != 0;
                const bool cutU = u.bulge != 0.0 && (cut[u.loop][u.index] & (eu == 0 ? 1 : 2)) != 0;
                if (!cutS && !cutU)
                    continue;
                const Point v = es == 0 ? s.a : s.b;
                bool seen = false;
                for (const Point w : fanAt)
                    seen = seen || same(w, v);
                if (!seen)
                    fanAt.push_back(v);
            }
            struct Member {
                std::int32_t si;       // index into segs
                int          end;      // 0: v is its start, 1: its end
                bool         candidate;
                double       r;        // the radius of its reference arc
            };
            std::vector<Member> fan;
            std::vector<OutSeg> placed, ns;
            std::vector<std::size_t> placedBy;
            for (const Point v : fanAt) {
                fan.clear();
                bool tipHere = false;
                Box vb;
                vb.xmin = vb.xmax = v.x;
                vb.ymin = vb.ymax = v.y;
                X.outTree.overlaps(vb, [&](std::int32_t i) {
                    const OutSeg& q = segs[static_cast<std::size_t>(i)];
                    const bool atA = same(q.a, v), atB = same(q.b, v);
                    if (atA == atB)
                        return true;
                    const std::size_t nq = loops[q.loop].v.size();
                    if (tip[q.loop][q.index] != 0 || tip[q.loop][(q.index + nq - 1) % nq] != 0)
                        tipHere = true;
                    const int end = atA ? 0 : 1;
                    const OutMeta& mm = meta[q.loop][q.index];
                    bool candidate = q.bulge != 0.0 && mm.dir != 0 && mm.seg >= 0 && (cut[q.loop][q.index] & 4) == 0 &&
                                     force[q.loop][q.index][static_cast<std::size_t>(end)] == 0;
                    double r = 0.0;
                    if (candidate) {
                        const XSeg& S = ws.xseg[static_cast<std::size_t>(mm.seg)];
                        if (S.bulge == 0.0) {
                            candidate = false;
                        } else {
                            Point c;
                            arcCentre(S.a, S.b, S.bulge, c, r);
                        }
                    }
                    fan.push_back(Member{i, end, candidate, r});
                    return true;
                });
                if (tipHere || fan.size() < 2)
                    continue;
                std::stable_sort(fan.begin(), fan.end(), [](const Member& a, const Member& b) {
                    if (a.candidate != b.candidate)
                        return !a.candidate;  // the fixed ones first
                    return a.candidate && a.r < b.r;
                });
                const std::size_t nf = fan.size();
                const TopologyStats saved = t.stats;
                auto bitOf = [](int end) { return end == 0 ? 1 : 2; };
                // The new segments of member m: k > 0 the chord at v fixed to k, k == 0 not cut at
                // v, k < 0 as the round would write it now (its cut bits and forced ks). False if
                // that k gives no chord.
                auto segsOf = [&](const Member& m, int k, std::vector<OutSeg>& out) {
                    const OutSeg& q = segs[static_cast<std::size_t>(m.si)];
                    int c = cut[q.loop][q.index];
                    std::array<int, 2> f = force[q.loop][q.index];
                    if (k > 0) {
                        c |= bitOf(m.end);
                        f[static_cast<std::size_t>(m.end)] = k;
                    } else if (k == 0) {
                        c &= ~bitOf(m.end);
                    }
                    if ((c & 4) == 0 && (c & 3) != 0) {
                        Path Q;
                        Q.closed = false;
                        std::vector<OutMeta> NQ;
                        if (rewriteWithChords(ws, t, loops[q.loop], meta[q.loop], q.index, c & 3, false, Q, NQ, f[0], f[1])) {
                            for (std::size_t i = 0; i < Q.v.size(); ++i)
                                out.push_back(OutSeg{Q.v[i].p, i + 1 < Q.v.size() ? Q.v[i + 1].p : q.b, Q.v[i].bulge, q.loop, i});
                            return true;
                        }
                        if (k > 0)
                            return false;
                    }
                    out.push_back(q);                 // written as it is
                    return true;
                };
                // The first placed segment that the new segments meet badly (or themselves: nf);
                // -1 if none.
                auto blocker = [&](const std::vector<OutSeg>& cand) -> std::ptrdiff_t {
                    for (std::size_t a = 0; a < cand.size(); ++a)
                        for (std::size_t b = a + 1; b < cand.size(); ++b)
                            if (meetBadly(cand[a], cand[b], eps))
                                return static_cast<std::ptrdiff_t>(nf);
                    for (std::size_t a = 0; a < cand.size(); ++a) {
                        const Box ba = outSegBox(cand[a]);
                        for (std::size_t p = 0; p < placed.size(); ++p)
                            if (BoxTree::meet(ba, outSegBox(placed[p])) && meetBadly(cand[a], placed[p], eps))
                                return static_cast<std::ptrdiff_t>(placedBy[p]);
                    }
                    return -1;
                };
                std::vector<std::uint8_t> mustCut(nf, 0);
                for (std::size_t m = 0; m < nf; ++m) {
                    const OutSeg& q = segs[static_cast<std::size_t>(fan[m].si)];
                    mustCut[m] = fan[m].candidate && (cut[q.loop][q.index] & bitOf(fan[m].end)) != 0 ? 1 : 0;
                }
                std::vector<int> chosen(nf, -1), least(nf, 0);
                std::vector<std::ptrdiff_t> failedBy(nf, -1);
                std::vector<std::vector<std::size_t>> blockers(nf);
                for (std::size_t pass = 0; pass <= nf; ++pass) {
                    placed.clear();
                    placedBy.clear();
                    std::fill(chosen.begin(), chosen.end(), -1);
                    std::fill(least.begin(), least.end(), 0);
                    std::fill(failedBy.begin(), failedBy.end(), -1);
                    for (auto& bl : blockers)
                        bl.clear();
                    bool again = false;
                    for (std::size_t m = 0; m < nf && !again; ++m) {
                        const Member& mb = fan[m];
                        ns.clear();
                        if (!mb.candidate) {
                            segsOf(mb, -1, ns);
                        } else {
                            bool done = false;
                            if (!mustCut[m]) {
                                segsOf(mb, 0, ns);
                                if (blocker(ns) < 0) {
                                    chosen[m] = 0;
                                    done = true;
                                }
                            }
                            for (int k = 1; k <= kSpikeMaxK && !done; ++k) {
                                ns.clear();
                                if (!segsOf(mb, k, ns))
                                    continue;
                                if (least[m] == 0)
                                    least[m] = k;
                                const std::ptrdiff_t b = blocker(ns);
                                if (b < 0) {
                                    chosen[m] = k;
                                    done = true;
                                    break;
                                }
                                if (failedBy[m] < 0)
                                    failedBy[m] = b;          // what blocks its longest chord
                                if (static_cast<std::size_t>(b) < nf &&
                                    std::find(blockers[m].begin(), blockers[m].end(), static_cast<std::size_t>(b)) == blockers[m].end())
                                    blockers[m].push_back(static_cast<std::size_t>(b));
                                // An arc placed uncut that blocks a chord is cut too, and the fan
                                // placed again: a chord at v of an arc that curves less always
                                // crosses an arc that curves more on the same side, left whole
                                // (the chord y = x t_j / 2 is above y = x^2 / (2 r_i) up to
                                // x = r_i t_j, short of its end r_j t_j).
                                if (static_cast<std::size_t>(b) < nf && fan[static_cast<std::size_t>(b)].candidate &&
                                    chosen[static_cast<std::size_t>(b)] == 0) {
                                    mustCut[static_cast<std::size_t>(b)] = 1;
                                    again = true;
                                    break;
                                }
                            }
                            if (again)
                                break;
                            if (!done) {
                                ns.clear();
                                segsOf(mb, mustCut[m] ? -1 : 0, ns);
                            }
                        }
                        for (const OutSeg& q : ns) {
                            placed.push_back(q);
                            placedBy.push_back(m);
                        }
                    }
                    if (!again)
                        break;
                }
                t.stats = saved;
                for (std::size_t m = 0; m < nf; ++m) {
                    const Member& mb = fan[m];
                    if (!mb.candidate)
                        continue;
                    const OutSeg& q = segs[static_cast<std::size_t>(mb.si)];
                    const int bit = bitOf(mb.end);
                    if (chosen[m] > 0) {
                        cut[q.loop][q.index] |= bit;
                        force[q.loop][q.index][static_cast<std::size_t>(mb.end)] = chosen[m];
                        if (chosen[m] != least[m])
                            ++t.stats.i1CuspChords;
                    }
                }
                // The arcs that found no k, after every chosen chord is set (a join or a tip below
                // clears the chords of its partner, whatever its place in the fan).
                for (std::size_t m = 0; m < nf; ++m) {
                    const Member& mb = fan[m];
                    if (!mb.candidate)
                        continue;
                    const OutSeg& q = segs[static_cast<std::size_t>(mb.si)];
                    const int bit = bitOf(mb.end);
                    if (chosen[m] >= 0 || !mustCut[m])
                        continue;                     // not cut at v
                    // No k serves: where the arc blocking it is of another loop, one of
                    // the two arriving at v and the other leaving it, the two loops are joined at v
                    // (below): the boundary is traced through the same segments in the same
                    // directions, now with the two arcs consecutive, a spike, so that the next
                    // round can cut its tip off where it is a sliver. Else it keeps the
                    // least k.
                    // The partner: of the arcs that blocked one of its chords, one arriving where
                    // it leaves (or leaving where it arrives), the one of radius nearest to its own
                    // (placed last before it): the arc next to it across the horn.
                    std::size_t b = nf;
                    for (const std::size_t c : blockers[m])
                        if (fan[c].candidate && fan[c].end != mb.end && (b == nf || fan[c].r >= fan[b].r))
                            b = c;
                    if (b == nf)
                        continue;
                    const Member& ob = fan[b];
                    const OutSeg& o = segs[static_cast<std::size_t>(ob.si)];
                    const bool qIn = mb.end == 1;
                    if (o.loop == q.loop) {
                        // The two are one loop turning back at v (a spike the fan made: no
                        // failing pair named it): its tip is cut off where it is a sliver,
                        // the least step whose new segments meet nowhere but at their common ends.
                        const std::size_t li = q.loop, n = loops[li].v.size();
                        const std::size_t jIn = qIn ? q.index : o.index, jOut = qIn ? o.index : q.index;
                        if ((jIn + 1) % n != jOut || n < 3 || (cut[li][jIn] & 5) != 0 || (cut[li][jOut] & 6) != 0 || tip[li][jIn] != 0 ||
                            tip[li][(jIn + n - 1) % n] != 0 || tip[li][jOut] != 0)
                            continue;
                        const TopologyStats keep = t.stats;
                        for (int step = 1; step <= kTipSteps; ++step) {
                            Path Q;
                            Q.closed = false;
                            std::vector<OutMeta> NQ;
                            if (!rewriteSpikeTip(ws, t, loops[li], meta[li], jIn, step, false, Q, NQ))
                                continue;
                            std::vector<OutSeg> ts;
                            for (std::size_t i = 0; i < Q.v.size(); ++i)
                                ts.push_back(OutSeg{Q.v[i].p, i + 1 < Q.v.size() ? Q.v[i + 1].p : loops[li].v[(jOut + 1) % n].p, Q.v[i].bulge, li, i});
                            bool clean = true;
                            for (std::size_t a = 0; a < ts.size() && clean; ++a)
                                for (std::size_t c = a + 1; c < ts.size() && clean; ++c)
                                    clean = !meetBadly(ts[a], ts[c], eps);
                            if (clean) {
                                tip[li][jIn] = step;
                                cut[li][jIn] = 2;
                                cut[li][jOut] = 1;
                                force[li][jIn][1] = 0;
                                force[li][jOut][0] = 0;
                                break;
                            }
                        }
                        t.stats = keep;
                        continue;
                    }
                    splices.push_back(Splice{qIn ? q.loop : o.loop, qIn ? q.index : o.index, qIn ? o.loop : q.loop, qIn ? o.index : q.index});
                    cut[q.loop][q.index] &= ~bit;     // written as they are this round
                    cut[o.loop][o.index] &= ~bitOf(ob.end);
                    force[q.loop][q.index][static_cast<std::size_t>(mb.end)] = 0;
                    force[o.loop][o.index][static_cast<std::size_t>(ob.end)] = 0;
                }
            }
        }
        // The joins of two loops at a common stored vertex v: loop a, whose segment ja
        // arrives at v, and loop b, whose segment jb leaves v, become one loop: a up to ja, b
        // from jb round to v, then the rest of a. Every segment and its data move with it; b is
        // removed. A loop joins once a round, and not where ja or the segment of b before jb
        // closes a tip already chosen (their successors change).
        if (!splices.empty()) {
            std::vector<std::uint8_t> used(loops.size(), 0), gone(loops.size(), 0);
            for (const Splice& sp : splices) {
                if (used[sp.a] || used[sp.b])
                    continue;
                const std::size_t na = loops[sp.a].v.size(), nb = loops[sp.b].v.size();
                if (tip[sp.a][sp.ja] != 0 || tip[sp.b][(sp.jb + nb - 1) % nb] != 0)
                    continue;
                used[sp.a] = used[sp.b] = 1;
                gone[sp.b] = 1;
                auto join = [&](auto& va, auto& vb) {
                    auto out = va;
                    out.clear();
                    for (std::size_t j = 0; j <= sp.ja; ++j)
                        out.push_back(va[j]);
                    for (std::size_t k = 0; k < nb; ++k)
                        out.push_back(vb[(sp.jb + k) % nb]);
                    for (std::size_t j = sp.ja + 1; j < na; ++j)
                        out.push_back(va[j]);
                    va = std::move(out);
                };
                join(loops[sp.a].v, loops[sp.b].v);
                join(meta[sp.a], meta[sp.b]);
                join(cut[sp.a], cut[sp.b]);
                join(force[sp.a], force[sp.b]);
                join(tip[sp.a], tip[sp.b]);
                ++t.stats.i1CuspJoins;
            }
            std::size_t w = 0;
            for (std::size_t li = 0; li < loops.size(); ++li) {
                if (gone[li])
                    continue;
                if (w != li) {
                    loops[w] = std::move(loops[li]);
                    meta[w] = std::move(meta[li]);
                    cut[w] = std::move(cut[li]);
                    force[w] = std::move(force[li]);
                    tip[w] = std::move(tip[li]);
                }
                ++w;
            }
            loops.resize(w);
            meta.resize(w);
            cut.resize(w);
            force.resize(w);
            tip.resize(w);
            splices.clear();
        }
        for (std::size_t li = 0; li < loops.size(); ++li) {
            const Path& P = loops[li];
            const std::vector<OutMeta>& M = meta[li];
            const std::size_t n = P.v.size();
            bool touched = false;
            for (const int c : cut[li])
                touched = touched || c != 0;
            if (!touched)
                continue;
            // The arcs that leave a cut tip: written with the arc arriving there.
            std::vector<std::uint8_t> tipOut(n, 0);
            for (std::size_t j = 0; j < n; ++j)
                if (tip[li][j] > 0)
                    tipOut[(j + 1) % n] = 1;
            Path Q;
            Q.closed = P.closed;
            std::vector<OutMeta> N;
            // One segment written by itself: again through its inner vertices, with its chords,
            // or as it was.
            auto writeOne = [&](std::size_t j) {
                if (cut[li][j] & 4) {
                    OutMeta m = M[j];
                    m.innerCount = 0;
                    Q.v.push_back(P.v[j]);
                    N.push_back(m);
                    for (std::int32_t k = 0; k < M[j].innerCount; ++k) {
                        const InnerVertex& iv = X.inner[static_cast<std::size_t>(M[j].innerFirst + k)];
                        Q.v.push_back(outVertex(iv.out, 0.0, P.v[j].tag));
                        OutMeta mk{iv.local, M[j].seg, 0};
                        mk.input = iv.input;
                        N.push_back(mk);
                    }
                    ++t.stats.i1Unmerged;
                    return;
                }
                if (cut[li][j] != 0 && rewriteWithChords(ws, t, P, M, j, cut[li][j], checkAll, Q, N, force[li][j][0], force[li][j][1])) {
                    ++t.stats.i1Repairs;
                    return;
                }
                Q.v.push_back(P.v[j]);
                N.push_back(M[j]);
            };
            for (std::size_t j = 0; j < n; ++j) {
                if (tip[li][j] > 0) {
                    if (!spikeTipRefusedFlag() && rewriteSpikeTip(ws, t, P, M, j, tip[li][j], checkAll, Q, N)) {
                        ++t.stats.i1SpikeTips;
                        continue;
                    }
                    // The call repeats the trial above on the same data (only the checks of
                    // checkAll are counted besides), so it does not fail. Should it, no segment
                    // is lost: j is written by itself, and so is the one that leaves the tip,
                    // here if this loop passed it already (a closed loop may start at any of its
                    // vertices), else in its turn.
                    writeOne(j);
                    const std::size_t jOut = (j + 1) % n;
                    tipOut[jOut] = 0;
                    if (jOut < j)
                        writeOne(jOut);
                    continue;
                }
                if (tipOut[j])
                    continue;
                writeOne(j);
            }
            loops[li] = std::move(Q);
            meta[li] = std::move(N);
        }
    }
    return failed();
}

// ---- The family cut.
//
// Where the repair above leaves a pair meeting badly, the output is written again from the whole
// boundary cycles of the selected faces (build(false): not cut where they pass a vertex twice),
// so that at a vertex w passed twice the two sides of each wedge of the region at w follow each
// other in one loop. The candidates are the spikes of those loops at a vertex that a failing pair
// touched (two arcs, one arriving at w and the next leaving it). For L = 2 eps, 4 eps, ... until
// the shorter side of every candidate goes whole: the candidates whose tip at arc length L from
// w is a sliver (rewriteSpikeTip with lenAbs = L: each side of the tip within 3/2 eps of the
// other side's reference, exactly) are taken, in the order of the loop and none sharing a
// segment with one taken, and their tips cut off at L. The loops are then cut where they still
// pass a written point twice, and the slivers, the I1 check and its repair run as for any loop; the
// least L whose output passes the exact I1 check is taken. Returns false (the state of the failed
// repair restored in the stats) if no L serves.
template <class Build, class Finish>
bool familyCut(Workspace& ws, Topology& t, ExtractScratch& X, double eps, const TopologyStats& atEntry, Build build, Finish finish)
{
    std::vector<Point> trouble = X.trouble;
    std::sort(trouble.begin(), trouble.end(), lexLess);
    trouble.erase(std::unique(trouble.begin(), trouble.end(), same), trouble.end());
    const TopologyStats failed = t.stats;
    auto fail = [&]() {
        t.stats = failed;
        return false;
    };
    if (trouble.empty())
        return fail();
    t.stats = atEntry;
    if (!build())
        return fail();
    t.stats.outputWelds += weldShortChords(X, eps);
    const Paths base = X.loops;
    const std::vector<std::vector<OutMeta>> baseMeta = X.meta;
    auto inTrouble = [&trouble](Point p) {
        const auto it = std::lower_bound(trouble.begin(), trouble.end(), p, lexLess);
        return it != trouble.end() && same(*it, p);
    };
    auto isArc = [&](std::size_t li, std::size_t j) {
        const OutMeta& m = baseMeta[li][j];
        return base[li].v[j].bulge != 0.0 && m.seg >= 0 && m.dir != 0 && m.innerCount == 0 &&
               ws.xseg[static_cast<std::size_t>(m.seg)].bulge != 0.0;
    };
    // The spikes: per loop, the arriving arcs jIn of the pairs of arcs that meet at a vertex that
    // a failing pair touched. Which of them are cut is chosen for each L (below).
    std::vector<std::vector<std::uint8_t>> spikeAt(base.size());
    double longest = 0.0;
    bool any = false;
    for (std::size_t li = 0; li < base.size(); ++li) {
        const Path& P = base[li];
        const std::size_t n = P.v.size();
        spikeAt[li].assign(n, 0);
        if (n < 3)
            continue;
        for (std::size_t j = 0; j < n; ++j) {
            const std::size_t jOut = (j + 1) % n;
            if (!inTrouble(P.v[jOut].p) || !isArc(li, j) || !isArc(li, jOut))
                continue;
            spikeAt[li][j] = 1;
            any = true;
            for (const std::size_t k : {j, jOut}) {
                const Point a = P.v[k].p, b = P.v[(k + 1) % n].p;
                longest = std::max(longest, dist(a, b) * (1.0 + std::fabs(P.v[k].bulge)));   // above the arc's length
            }
        }
    }
    if (!any)
        return fail();
    const TopologyStats before = t.stats;
    std::vector<std::uint8_t> ok, chosen;
    for (double L = 2.0 * eps; L <= 4.0 * longest; L *= 2.0) {
        X.loops = base;
        X.meta = baseMeta;
        int cuts = 0;
        bool allWhole = true;
        for (std::size_t li = 0; li < base.size(); ++li) {
            const Path& P = base[li];
            const std::vector<OutMeta>& M = baseMeta[li];
            const std::size_t n = P.v.size();
            // The candidates whose tip can be cut at L (a sliver there, rewriteSpikeTip), then
            // those taken: in the order of the loop, none sharing a segment with one taken.
            ok.assign(n, 0);
            chosen.assign(n, 0);
            for (std::size_t j = 0; j < n; ++j) {
                if (!spikeAt[li][j])
                    continue;
                Path Q;
                std::vector<OutMeta> N;
                bool whole = false;
                ok[j] = rewriteSpikeTip(ws, t, P, M, j, 0, false, Q, N, L, &whole) ? 1 : 0;
                allWhole = allWhole && whole;
            }
            std::size_t first = n;
            for (std::size_t j = 0; j < n; ++j) {
                const std::size_t jPrev = (j + n - 1) % n, jOut = (j + 1) % n;
                if (ok[j] && !chosen[jPrev] && !(jOut == first)) {
                    chosen[j] = 1;
                    if (first == n)
                        first = j;
                    ++j;                              // jOut is taken by this spike
                }
            }
            if (first == n)
                continue;
            Path Q;
            Q.closed = P.closed;
            std::vector<OutMeta> N;
            for (std::size_t k = 0; k < n; ++k) {
                const std::size_t j = (first + k) % n;
                if (chosen[j] && rewriteSpikeTip(ws, t, P, M, j, 0, checkAllFlag(), Q, N, L)) {
                    ++cuts;
                    ++k;                              // the arc leaving the tip is written too
                    continue;
                }
                Q.v.push_back(P.v[j]);
                N.push_back(M[j]);
            }
            X.loops[li] = std::move(Q);
            X.meta[li] = std::move(N);
        }
        if (cuts > 0) {
            t.stats.i1LoopSplits += splitAtRepeatedPoints(X.loops, X.meta);
            X.trouble.clear();
            if (finish()) {
                t.stats.i1FamilyCuts += cuts;
                return true;
            }
            t.stats = before;
        }
        if (allWhole)
            break;
    }
    return fail();
}

// ---- The wedge cut.
//
// At a vertex w the boundary darts alternate around w (in the order of the rotation): arriving,
// leaving, arriving, leaving, ...; between an arriving dart and the next leaving one lies a wedge
// of the region, between a leaving one and the next arriving one a wedge of its complement. Where
// curves are tangent at w with nearly equal curvature, a wedge of either kind can stay thinner
// than the rounding of its written sides far from w, so that they cross there. The tip of such a
// wedge, out to the arc length L where it is still a sliver, is cut off: the arriving side is
// written up to its point p at L, then the line p q to the point q of the leaving side at L, then
// the leaving side on from q (wedgeTip; every point of the tip is within 3/2 eps of the other
// side, decided exactly, so G3 holds as where G12 drops a sliver). Cutting a wedge of the region
// removes its tip; cutting one of the complement fills its tip, and the two wedges of the region
// beside it become one at w. The wedges are cut the thinnest first (a dendrogram of the horn):
// the pair of adjacent darts whose sides cross (meetBadly, exact) and lie closest at a common arc
// length is cut at the least L = 2^k eps whose new segments meet neither each other nor the sides
// of the darts next to the pair, and at most the least L of the cuts made between the two
// (nested tips: the outer one shorter); the two darts then leave the order around w, and their
// neighbours become adjacent. The trace then pairs every arriving dart at w with the leaving dart
// of its cut, or, for the darts not cut, with the next leaving dart in the order that is left
// (which keeps the alternation), and the whole cycles are traced with those successors. Every
// choice is exact and decides only among outputs that the exact I1 check of the whole output
// accepts. False (the stats of the failed repair restored) if no cut serves.
//
// The L of a cut: of L = 2 eps 2^(i/4), the least at which the points of the two sides
// are written more than eps / 2 apart (wedgeApart, exactly), the tip is still a sliver (wedgeTip),
// the new segments pass, and, where cuts were made between the two, below the least of them. A
// cut where the sides are still closer than the rounding of their rests would leave the rests of
// nearly coincident sides from almost one point, to cross again far from it; beyond a point where
// the sides are apart they stay apart (two circles tangent at v on one side: the distance from
// the point of the smaller at angle theta to the larger, r_B - sqrt(r_A^2 + d^2 + 2 r_A d cos
// theta) with d = r_B - r_A, grows with theta up to the antipode), and the rests are written from
// points of their references, rounded, so within a few units of the last place of them.
template <class IsBoundary, class Build, class Finish>
bool wedgeCut(Workspace& ws, Topology& t, ExtractScratch& X, double eps, const TopologyStats& atEntry, IsBoundary isBoundary, Build build,
              Finish finish)
{
    const Arrangement& arr = ws.arr;
    std::vector<Point> trouble = X.trouble;
    if (wedgeTroubleDroppedFlag())
        trouble.clear();
    const TopologyStats failed = t.stats;
    auto fail = [&]() {
        t.stats = failed;
        X.succOver.clear();
        return false;
    };
    t.stats = atEntry;
    X.succOver.clear();
    if (!build())
        return fail();
    t.stats.outputWelds += weldShortChords(X, eps);
    const Paths base = X.loops;
    const std::vector<std::vector<OutMeta>> baseMeta = X.meta;
    // The trouble points of the cut's own data: the ends of the runs of every pair of
    // output segments of the unrepaired output that meet badly, besides those of the failed steps
    // before it. So the vertices the cut serves do not depend on what those steps did.
    {
        std::vector<OutSeg> segs;
        for (std::size_t li = 0; li < base.size(); ++li) {
            const std::size_t n = base[li].v.size();
            for (std::size_t j = 0; j < n; ++j)
                segs.push_back(OutSeg{base[li].v[j].p, base[li].v[(j + 1) % n].p, base[li].v[j].bulge, li, j});
        }
        std::vector<std::pair<std::int32_t, std::int32_t>> bad;
        findBadPairs(segs, eps, X.outTree, X.outBoxes, bad);
        for (const auto& pr : bad)
            for (const std::int32_t k : {pr.first, pr.second}) {
                const OutSeg& s = segs[static_cast<std::size_t>(k)];
                const Path& P = base[s.loop];
                const std::vector<OutMeta>& M = baseMeta[s.loop];
                const std::size_t n = P.v.size();
                trouble.push_back(s.a);
                trouble.push_back(s.b);
                // The run's first vertex (its first output segment carries the dart) and its last.
                std::size_t j = s.index;
                for (std::size_t g = 0; g < n && M[j].dartFirst < 0; ++g)
                    j = (j + n - 1) % n;
                trouble.push_back(P.v[j].p);
                j = s.index;
                for (std::size_t g = 0; g < n && M[j].dartLast < 0; ++g)
                    j = (j + 1) % n;
                trouble.push_back(P.v[(j + 1) % n].p);
            }
    }
    std::sort(trouble.begin(), trouble.end(), lexLess);
    trouble.erase(std::unique(trouble.begin(), trouble.end(), same), trouble.end());
    if (trouble.empty())
        return fail();
    auto inTrouble = [&trouble](Point p) {
        const auto it = std::lower_bound(trouble.begin(), trouble.end(), p, lexLess);
        return it != trouble.end() && same(*it, p);
    };
    const std::size_t ne = arr.edge.size(), nv = arr.vertex.size();
    X.vdart.assign(nv, -1);
    for (std::size_t e = 0; e < ne; ++e) {
        if (!live(arr.edge[e]))
            continue;
        for (int s = 0; s < 2; ++s) {
            const std::size_t tail = static_cast<std::size_t>(s == 0 ? arr.edge[e].v0 : arr.edge[e].v1);
            if (X.vdart[tail] < 0)
                X.vdart[tail] = static_cast<std::int32_t>(2 * e) + s;
        }
    }
    std::vector<std::int32_t> W;
    for (std::size_t v = 0; v < nv; ++v)
        if (X.passes[v] > 0 && X.vdart[v] >= 0 && inTrouble(outputPoint(arr, static_cast<std::int32_t>(v))))
            W.push_back(static_cast<std::int32_t>(v));
    if (W.empty())
        return fail();
    // The output segment arriving along each dart (its run's last) and leaving along each (first).
    std::vector<std::int64_t> arriving(2 * ne, -1), leaving(2 * ne, -1);
    for (std::size_t li = 0; li < base.size(); ++li)
        for (std::size_t j = 0; j < baseMeta[li].size(); ++j) {
            const OutMeta& m = baseMeta[li][j];
            const std::int64_t at = static_cast<std::int64_t>(li) << 32 | static_cast<std::int64_t>(j);
            if (m.dartLast >= 0)
                arriving[static_cast<std::size_t>(m.dartLast)] = at;
            if (m.dartFirst >= 0)
                leaving[static_cast<std::size_t>(m.dartFirst)] = at;
        }
    auto sideOf = [&](std::int64_t at) {
        WedgeSide s;
        s.P = &base[static_cast<std::size_t>(at >> 32)];
        s.M = &baseMeta[static_cast<std::size_t>(at >> 32)];
        s.j = static_cast<std::size_t>(at & 0xffffffff);
        return s;
    };
    auto segOf = [&](const WedgeSide& s) {
        const std::size_t n = s.P->v.size();
        return OutSeg{s.P->v[s.j].p, s.P->v[(s.j + 1) % n].p, s.P->v[s.j].bulge, 0, s.j};
    };
    struct Entry {
        std::int32_t dart;     // arriving: the dart into w; leaving: the dart out of w
        bool         in;
        std::int64_t seg;
    };
    struct Cut {
        std::int32_t in, out;
        double       L;
    };
    std::vector<Cut> cuts;
    std::vector<std::pair<std::int32_t, std::int32_t>> pairing;
    std::vector<Entry> seq;
    std::vector<OutSeg> ns;
    const TopologyStats keep = t.stats;
    for (const std::int32_t w : W) {
        seq.clear();
        const std::int32_t e0 = X.vdart[static_cast<std::size_t>(w)];
        std::int32_t e = e0;
        std::size_t guard = 0;
        do {
            if (isBoundary(e))
                seq.push_back(Entry{e, false, leaving[static_cast<std::size_t>(e)]});
            else if (isBoundary(e ^ 1))
                seq.push_back(Entry{e ^ 1, true, arriving[static_cast<std::size_t>(e ^ 1)]});
            e = t.next[static_cast<std::size_t>(e ^ 1)];
        } while (e != e0 && ++guard <= 2 * ne);
        const std::size_t n = seq.size();
        if (e != e0 || n < 2 || n % 2 != 0)
            continue;
        std::size_t start = 0;
        while (start < n && !seq[start].in)
            ++start;
        std::rotate(seq.begin(), seq.begin() + static_cast<std::ptrdiff_t>(start), seq.end());
        bool alternate = true;
        for (std::size_t k = 0; k < n; ++k)
            alternate = alternate && seq[k].in == (k % 2 == 0);
        if (!alternate)
            continue;
        std::vector<std::size_t> nxt(n), prv(n);
        for (std::size_t k = 0; k < n; ++k) {
            nxt[k] = (k + 1) % n;
            prv[k] = (k + n - 1) % n;
        }
        // The darts whose sides meet another side at w badly: a cluster of crossing curves. A pair
        // of adjacent darts is cut where its sides cross, or where both are in such a cluster (two
        // nearly coincident curves that do not cross each other but are both crossed by a third:
        // the thinnest wedge of the cluster is cut first).
        std::vector<std::uint8_t> involved(n, 0);
        for (std::size_t x = 0; x < n; ++x)
            for (std::size_t y = x + 1; y < n; ++y)
                if (seq[x].seg >= 0 && seq[y].seg >= 0 && meetBadly(segOf(sideOf(seq[x].seg)), segOf(sideOf(seq[y].seg)), eps))
                    involved[x] = involved[y] = 1;
        std::vector<std::uint8_t> alive(n, 1), refused(n, 0);
        std::vector<double> innerMin(n, HUGE_VAL);   // per adjacency (k, nxt[k]): the least L cut between
        std::size_t left = n;
        std::size_t cutsHere = 0;
        for (;;) {
            // The adjacent pair to cut: sides crossing, the closest at a common arc length.
            std::size_t best = n;
            double bestKey = HUGE_VAL;
            for (std::size_t k = 0; k < n; ++k) {
                if (!alive[k] || refused[k] || left < 2 || (left == 2 && !seq[k].in))
                    continue;
                const std::size_t k2 = nxt[k];
                const Entry& ei = seq[k].in ? seq[k] : seq[k2];
                const Entry& eo = seq[k].in ? seq[k2] : seq[k];
                if (ei.seg < 0 || eo.seg < 0) {
                    refused[k] = 1;
                    continue;
                }
                const WedgeSide a = sideOf(ei.seg), b = sideOf(eo.seg);
                const Point lv = (*b.M)[b.j].local;
                SideGeom ga, gb;
                if (!sideGeom(ws, t, a, true, lv, false, ga) || !sideGeom(ws, t, b, false, lv, false, gb) ||
                    !((involved[k] && involved[k2]) || meetBadly(segOf(a), segOf(b), eps))) {
                    refused[k] = 1;
                    continue;
                }
                const double l = std::min(ga.length, gb.length) / 4.0;
                double angle = 0.0;
                const double gap = dist(sidePoint(ga, true, lv, l, angle), sidePoint(gb, false, lv, l, angle));
                const double key = gap / (l * l);
                if (best == n || key < bestKey) {
                    best = k;
                    bestKey = key;
                }
            }
            if (best == n)
                break;
            const std::size_t k = best, k2 = nxt[k];
            const Entry& ei = seq[k].in ? seq[k] : seq[k2];
            const Entry& eo = seq[k].in ? seq[k2] : seq[k];
            const WedgeSide a = sideOf(ei.seg), b = sideOf(eo.seg);
            const OutSeg sb = segOf(b);
            // The sides of the darts next to the pair, which become adjacent to each other.
            std::vector<OutSeg> nb;
            for (const std::size_t m : {prv[k], nxt[k2]})
                if (alive[m] && m != k && m != k2 && seq[m].seg >= 0)
                    nb.push_back(segOf(sideOf(seq[m].seg)));
            const double limit = innerMin[k];
            double found = 0.0;
            for (double L = 2.0 * eps; L < limit && std::isfinite(L); L *= kWedgeStep) {
                Path Q;
                Q.closed = false;
                std::vector<OutMeta> NQ;
                if (!wedgeApart(ws, t, a, b, L) || !wedgeTip(ws, t, a, b, L, false, Q, NQ)) {
                    SideGeom ga, gb;
                    const Point lv = (*b.M)[b.j].local;
                    if (!sideGeom(ws, t, a, true, lv, false, ga) || !sideGeom(ws, t, b, false, lv, false, gb) ||
                        !(L + eps < std::min(ga.length, gb.length)))
                        break;                       // no longer L can serve
                    continue;
                }
                ns.clear();
                for (std::size_t i = 0; i < Q.v.size(); ++i)
                    ns.push_back(OutSeg{Q.v[i].p, i + 1 < Q.v.size() ? Q.v[i + 1].p : sb.b, Q.v[i].bulge, 0, i});
                bool clean = true;
                for (std::size_t x = 0; x < ns.size() && clean; ++x) {
                    for (std::size_t y = x + 1; y < ns.size() && clean; ++y)
                        clean = !meetBadly(ns[x], ns[y], eps);
                    for (std::size_t y = 0; y < nb.size() && clean; ++y)
                        clean = !meetBadly(ns[x], nb[y], eps);
                }
                if (clean) {
                    found = L;
                    break;
                }
            }
            if (!(found > 0.0)) {
                refused[k] = 1;
                continue;
            }
            cuts.push_back(Cut{ei.dart, eo.dart, found});
            ++cutsHere;
            alive[k] = alive[k2] = 0;
            left -= 2;
            if (left == 0)
                break;
            const std::size_t p = prv[k], q = nxt[k2];
            nxt[p] = q;
            prv[q] = p;
            innerMin[p] = std::min({innerMin[p], innerMin[k], innerMin[k2], found});
            refused[p] = 0;
        }
        if (cutsHere == 0)
            continue;
        for (std::size_t k = 0; k < n; ++k)
            if (alive[k] && seq[k].in)
                pairing.emplace_back(seq[k].dart, seq[nxt[k]].dart);
    }
    t.stats = keep;
    if (cuts.empty())
        return fail();
    // The trace with the pairs of the cuts and the pairing of the rest.
    X.succOver.assign(2 * ne, -1);
    for (const Cut& c : cuts)
        X.succOver[static_cast<std::size_t>(c.in)] = c.out;
    for (const auto& pr : pairing)
        X.succOver[static_cast<std::size_t>(pr.first)] = pr.second;
    t.stats = atEntry;
    if (!build())
        return fail();
    X.succOver.clear();
    t.stats.outputWelds += weldShortChords(X, eps);
    std::vector<double> cutAt(2 * ne, 0.0);
    std::vector<std::int32_t> cutOut(2 * ne, -1);
    for (const Cut& c : cuts) {
        cutAt[static_cast<std::size_t>(c.in)] = c.L;
        cutOut[static_cast<std::size_t>(c.in)] = c.out;
    }
    int written = 0;
    for (std::size_t li = 0; li < X.loops.size(); ++li) {
        const Path P = X.loops[li];
        const std::vector<OutMeta> M = X.meta[li];
        const std::size_t n = P.v.size();
        if (n < 3)
            continue;
        std::vector<std::uint8_t> tipAt(n, 0);
        std::size_t first = n;
        for (std::size_t j = 0; j < n; ++j) {
            const std::size_t jn = (j + 1) % n, jp = (j + n - 1) % n;
            const std::int32_t d = M[j].dartLast;
            if (d < 0 || cutOut[static_cast<std::size_t>(d)] < 0 || M[jn].dartFirst != cutOut[static_cast<std::size_t>(d)])
                continue;
            if (tipAt[jp] || jn == first)
                continue;                             // a segment in two tips: the second is left
            tipAt[j] = 1;
            if (first == n)
                first = j;
            ++j;
        }
        if (first == n)
            continue;
        Path Q;
        Q.closed = P.closed;
        std::vector<OutMeta> N;
        for (std::size_t k = 0; k < n; ++k) {
            const std::size_t j = (first + k) % n;
            if (tipAt[j]) {
                WedgeSide a, b;
                a.P = b.P = &P;
                a.M = b.M = &M;
                a.j = j;
                b.j = (j + 1) % n;
                if (wedgeTip(ws, t, a, b, cutAt[static_cast<std::size_t>(M[j].dartLast)], checkAllFlag(), Q, N)) {
                    ++written;
                    ++k;                              // the side leaving the tip is written too
                    continue;
                }
            }
            Q.v.push_back(P.v[j]);
            N.push_back(M[j]);
        }
        X.loops[li] = std::move(Q);
        X.meta[li] = std::move(N);
    }
    if (written == 0)
        return fail();
    t.stats.i1LoopSplits += splitAtRepeatedPoints(X.loops, X.meta);
    X.trouble.clear();
    if (!finish())
        return fail();
    t.stats.i1WedgeCuts += written;
    return true;
}

} // namespace

void prepareExtractSubsets(const Workspace& ws)
{
    ExtractScratch& X = scratch();
    X.passes.assign(ws.arr.vertex.size(), 0);
    X.vpos.assign(ws.arr.vertex.size(), -1);
    X.done.assign(2 * ws.arr.edge.size(), 0);
}

bool extractRegion(Workspace& ws, Topology& t, FaceSelect select, const void* ctx, Status status, Region& out,
                   const ExtractSubset* subset)
{
    // C5 of this call only: the counters of t add up over the calls on one topology,
    // so that the failure of one selection fails no later selection on the same topology.
    const int c5AtEntry = t.stats.c5;
    const Arrangement& arr = ws.arr;
    ExtractScratch& X = scratch();
    const std::size_t nc = t.cycleDart.size(), ne = arr.edge.size(), nv = arr.vertex.size();
    const double eps = arr.eps;
    // With a subset, the selection and the candidate darts come from the caller, and the scratch per vertex and per
    // dart is clean on entry (prepareExtractSubsets) and left clean: only the entries of the darts are touched.
    const std::uint8_t* sel = nullptr;
    if (subset) {
        sel = subset->sel;
    } else {
        X.sel.assign(nc, 0);
        for (std::size_t c = 0; c < nc; ++c)
            X.sel[c] = select(&t.label[2 * c], ctx) ? 1 : 0;
        sel = X.sel.data();
    }
    auto isBoundary = [&](std::int32_t d) {
        return sel[static_cast<std::size_t>(t.cycleOf[static_cast<std::size_t>(d)])] &&
               !sel[static_cast<std::size_t>(t.cycleOf[static_cast<std::size_t>(d ^ 1)])];
    };
    auto tailOf = [&arr](std::int32_t d) {
        const Edge& E = arr.edge[static_cast<std::size_t>(d / 2)];
        return static_cast<std::size_t>((d & 1) == 0 ? E.v0 : E.v1);
    };
    struct CleanUp {
        const ExtractSubset* subset;
        ExtractScratch& X;
        decltype(tailOf)& tail;
        ~CleanUp()
        {
            if (!subset)
                return;
            for (std::size_t i = 0; i < subset->count; ++i) {
                const std::int32_t d = subset->darts[i];
                X.done[static_cast<std::size_t>(d)] = 0;
                X.passes[tail(d)] = 0;
                X.vpos[tail(d)] = -1;
            }
        }
    } cleanUp{subset, X, tailOf};
    // The boundary darts and how many leave each vertex.
    if (subset) {
        for (std::size_t i = 0; i < subset->count; ++i) {
            const std::int32_t d = subset->darts[i];
            if (live(arr.edge[static_cast<std::size_t>(d / 2)]) && isBoundary(d))
                ++X.passes[tailOf(d)];
        }
    } else {
        X.passes.assign(nv, 0);
        X.done.assign(2 * ne, 0);
        for (std::size_t e = 0; e < ne; ++e) {
            if (!live(arr.edge[e]))
                continue;
            for (int s = 0; s < 2; ++s) {
                const std::int32_t d = static_cast<std::int32_t>(2 * e) + s;
                if (isBoundary(d))
                    ++X.passes[static_cast<std::size_t>(s == 0 ? arr.edge[e].v0 : arr.edge[e].v1)];
            }
        }
    }
    // The successor of a boundary dart: rotate clockwise at the head from the
    // dart's own end, crossing every edge with the selected face on both sides.
    X.succOver.clear();
    auto succ = [&](std::int32_t d) {
        if (!X.succOver.empty() && X.succOver[static_cast<std::size_t>(d)] >= 0)
            return X.succOver[static_cast<std::size_t>(d)];   // the wedge cut's pairing
        std::int32_t c = t.next[static_cast<std::size_t>(d)];
        std::size_t guard = 0;
        while (!isBoundary(c) && ++guard <= 2 * ne)
            c = t.next[static_cast<std::size_t>(c ^ 1)];
        return c;
    };
    auto isInput = [&arr](std::int32_t v) {
        return static_cast<std::uint8_t>(arr.vertex[static_cast<std::size_t>(v)].orig >= 0 ? 1 : 0);
    };
    const bool checkAll = checkAllFlag();
    std::vector<std::pair<Point, Point>>* const strutParts = strutPartsSink();
    // The loops and their output segments. With cutRepeats (always, but for the family cut)
    // a loop is cut where it passes a vertex twice; without, each loop
    // is a whole boundary cycle of the selected faces, so that at a vertex passed twice the two
    // sides of each wedge of the region there follow each other. False: a trace did not close.
    auto build = [&](bool cutRepeats) -> bool {
    X.loops.clear();
    X.meta.clear();
    X.inner.clear();
    if (subset) {
        for (std::size_t i = 0; i < subset->count; ++i)
            X.done[static_cast<std::size_t>(subset->darts[i])] = 0;
    } else {
        X.vpos.assign(nv, -1);
        X.done.assign(2 * ne, 0);
    }
    X.loopDarts.clear();
    X.loopStart.assign(1, 0);
    const std::size_t candidates = subset ? subset->count : 2 * ne;
    for (std::size_t i0 = 0; i0 < candidates; ++i0) {
        const std::size_t d0 = subset ? static_cast<std::size_t>(subset->darts[i0]) : i0;
        const std::int32_t start = static_cast<std::int32_t>(d0);
        if (X.done[d0] || !live(arr.edge[d0 / 2]) || !isBoundary(start))
            continue;
        X.stack.clear();
        std::int32_t d = start;
        std::size_t guard = 0;
        if (!cutRepeats) {
            while (!X.done[static_cast<std::size_t>(d)] && ++guard <= 2 * ne + 1) {
                X.done[static_cast<std::size_t>(d)] = 1;
                X.stack.push_back(d);
                d = succ(d);
            }
            if (d != start) {
                ++t.stats.c5;
                ++t.stats.c5Trace;
                return false;
            }
            X.loopDarts.insert(X.loopDarts.end(), X.stack.begin(), X.stack.end());
            X.loopStart.push_back(X.loopDarts.size());
            continue;
        }
        while (!X.done[static_cast<std::size_t>(d)] && ++guard <= 2 * ne + 1) {
            X.done[static_cast<std::size_t>(d)] = 1;
            const Edge& E = arr.edge[static_cast<std::size_t>(d / 2)];
            const std::int32_t tail = (d & 1) == 0 ? E.v0 : E.v1, head = (d & 1) == 0 ? E.v1 : E.v0;
            X.vpos[static_cast<std::size_t>(tail)] = static_cast<std::int32_t>(X.stack.size());
            X.stack.push_back(d);
            const std::int32_t p = X.vpos[static_cast<std::size_t>(head)];
            if (p >= 0) {
                // A loop closes at head: cut it off the stack (I1).
                if (p > 0)
                    ++t.stats.cutLoops;
                X.loopDarts.insert(X.loopDarts.end(), X.stack.begin() + p, X.stack.end());
                X.loopStart.push_back(X.loopDarts.size());
                for (std::size_t i = static_cast<std::size_t>(p); i < X.stack.size(); ++i) {
                    const Edge& F = arr.edge[static_cast<std::size_t>(X.stack[i] / 2)];
                    X.vpos[static_cast<std::size_t>((X.stack[i] & 1) == 0 ? F.v0 : F.v1)] = -1;
                }
                X.stack.resize(static_cast<std::size_t>(p));
            }
            d = succ(d);
        }
        for (const std::int32_t s : X.stack) {   // never: the trace ends where it began
            const Edge& F = arr.edge[static_cast<std::size_t>(s / 2)];
            X.vpos[static_cast<std::size_t>((s & 1) == 0 ? F.v0 : F.v1)] = -1;
        }
        if (!X.stack.empty()) {
            ++t.stats.c5;
            ++t.stats.c5Trace;
            return false;
        }
    }

    // Output segments and geometry.
    for (std::size_t li = 0; li + 1 < X.loopStart.size(); ++li) {
        X.steps.clear();
        for (std::size_t j = X.loopStart[li]; j < X.loopStart[li + 1]; ++j) {
            const std::int32_t d = X.loopDarts[j];
            const Edge& E = arr.edge[static_cast<std::size_t>(d / 2)];
            Step s;
            s.dart = d;
            s.from = (d & 1) == 0 ? E.v0 : E.v1;
            s.to = (d & 1) == 0 ? E.v1 : E.v0;
            s.win = winningOwner(ws, E);
            s.ref = referenceSeg(ws, E);
            if (s.ref.strut)
                ++t.stats.strutReferences;
            s.forward = (s.ref.dir > 0) == ((d & 1) == 0);
            int boundaryOwners = 0;
            for (std::int32_t o = E.owner; o >= 0; o = arr.owner[static_cast<std::size_t>(o)].next) {
                const Role r = arr.owner[static_cast<std::size_t>(o)].role;
                if (r == Boundary || r == OffsetPiece)
                    ++boundaryOwners;
            }
            s.shared = boundaryOwners > 1;
            X.steps.push_back(s);
        }
        const std::size_t n = X.steps.size();
        // Whether step i + 1 continues the run of step i (item 3).
        auto joins = [&](std::size_t i) {
            const Step& a = X.steps[i];
            const Step& b = X.steps[(i + 1) % n];
            if (a.ref.seg != b.ref.seg || a.forward != b.forward)
                return false;
            if (arr.edge[static_cast<std::size_t>(a.dart / 2)].curve != arr.edge[static_cast<std::size_t>(b.dart / 2)].curve)
                return false;
            if (a.win < 0 || b.win < 0 ||
                ws.xownerSeg[static_cast<std::size_t>(a.win)] != ws.xownerSeg[static_cast<std::size_t>(b.win)])
                return false;
            return X.passes[static_cast<std::size_t>(a.to)] == 1;
        };
        std::size_t first = 0;
        while (first < n && joins((first + n - 1) % n))
            ++first;
        if (first == n)
            first = 0;                                  // one run all round: cannot happen (S <= half a turn)
        Path P;
        std::vector<OutMeta> M;
        P.closed = true;
        std::size_t i = 0;
        while (i < n) {
            const std::size_t a = (first + i) % n;
            std::size_t len = 1;
            while (i + len < n && joins((first + i + len - 1) % n))
                ++len;
            const Step& s0 = X.steps[a];
            const Step& s1 = X.steps[(first + i + len - 1) % n];
            bool shared = false;
            for (std::size_t k = 0; k < len; ++k)
                shared = shared || X.steps[(first + i + k) % n].shared;
            Tag tag = s0.win >= 0 ? arr.owner[static_cast<std::size_t>(s0.win)].tag : Tag();
            if (shared)
                tag.flags = static_cast<std::uint8_t>(tag.flags | Tag::Shared);
            if (len > 1)
                ++t.stats.mergedEdges;
            const XSeg& S = ws.xseg[static_cast<std::size_t>(s0.ref.seg)];
            const Point p0 = arr.vertex[static_cast<std::size_t>(s0.from)].p;
            const Point p1 = arr.vertex[static_cast<std::size_t>(s1.to)].p;
            const std::int32_t sa = s0.forward ? S.va : S.vb, sb = s0.forward ? S.vb : S.va;
            const Point qa = s0.forward ? S.a : S.b, qb = s0.forward ? S.b : S.a;
            if (s0.ref.strut && strutParts)
                strutParts->emplace_back(outputPoint(arr, s0.from), outputPoint(arr, s1.to));
            const std::int32_t chain = ws.chords ? ws.chords->chainOf(S.tag) : -1;
            if (chain >= 0) {
                // A chord that stands for a chain of input segments (ChordChains): the chain's
                // own segments, each whole between its own points, as the run of each would be
                // written (a line: its start; an arc: its start and its own bulge, G15).
                const ChordChains& K = *ws.chords;
                const std::int32_t c0 = K.first[static_cast<std::size_t>(chain)];
                const std::int32_t c1 = K.first[static_cast<std::size_t>(chain) + 1];
                for (std::int32_t q = 0; q < c1 - c0; ++q) {
                    const camclip::Vertex& g = K.seg[static_cast<std::size_t>(s0.forward ? c0 + q : c1 - 1 - q)];
                    const Point at = q == 0 ? outputPoint(arr, s0.from)
                                            : (s0.forward ? g.p : K.seg[static_cast<std::size_t>(c1 - q)].p);
                    const double bulge = s0.forward ? g.bulge : -g.bulge;
                    P.v.push_back(outVertex(at, bulge, g.tag));
                    M.push_back(OutMeta{q == 0 ? p0 : sub(at, arr.origin), s0.ref.seg,
                                        bulge == 0.0 ? 0 : (bulge > 0.0 ? 1 : -1)});
                    M.back().input = 1;
                    M.back().dartFirst = s0.dart;
                    M.back().dartLast = s1.dart;
                }
            } else if (S.bulge == 0.0) {
                // A line on a line: within rho of S by Lemma O (its ends are; N(S, rho) is convex).
                P.v.push_back(outVertex(outputPoint(arr, s0.from), 0.0, tag));
                M.push_back(OutMeta{p0, s0.ref.seg, 0});
                M.back().input = isInput(s0.from);
                M.back().dartFirst = s0.dart;
                M.back().dartLast = s1.dart;
                if (len > 1) {
                    // The inner vertices of the run, for the repair of I1.
                    M.back().innerFirst = static_cast<std::int32_t>(X.inner.size());
                    M.back().innerCount = static_cast<std::int32_t>(len - 1);
                    for (std::size_t k = 1; k < len; ++k) {
                        const std::int32_t v = X.steps[(first + i + k) % n].from;
                        X.inner.push_back(InnerVertex{arr.vertex[static_cast<std::size_t>(v)].p, outputPoint(arr, v), isInput(v)});
                    }
                }
                if (checkAll)
                    checkPart(t, S, p0, p1, 0.0, eps);
            } else if (s0.from == sa && s1.to == sb && same(p0, qa) && same(p1, qb)) {
                // The whole input segment between its own points: its bulge bit for bit (G15).
                P.v.push_back(outVertex(outputPoint(arr, s0.from), s0.forward ? S.bulge : -S.bulge, tag));
                M.push_back(OutMeta{p0, s0.ref.seg, (S.bulge > 0.0) == s0.forward ? 1 : -1});
                M.back().input = isInput(s0.from);
                M.back().dartFirst = s0.dart;
                M.back().dartLast = s1.dart;
                ++t.stats.wholeSegments;
                if (checkAll)
                    checkPart(t, S, p0, p1, s0.forward ? S.bulge : -S.bulge, eps);
            } else {
                ArcOut A;
                A.ws = &ws;
                A.t = &t;
                A.seg = &S;
                A.segIndex = s0.ref.seg;
                A.meta = &M;
                A.S = XCurve::segment(S.a, S.b, S.bulge);
                arcCentre(S.a, S.b, S.bulge, A.c, A.r);
                A.s = (S.bulge > 0.0) == s0.forward ? 1 : -1;
                A.eps = eps;
                A.tag = tag;
                A.out = &P;
                A.checkAll = checkAll;
                // The run's curve part goes from the joint of its first dart at s0.from to the
                // joint of its last dart at s1.to (rounded: for output only); its sweep is taken
                // between them, not between the vertices, which may lie off the curve by rho.
                const Point j0 = edgeJointApprox(ws, s0.dart / 2, s0.dart & 1);
                const Point j1 = edgeJointApprox(ws, s1.dart / 2, 1 - (s1.dart & 1));
                const double a0 = angleOf(A.c, j0);
                const double thetaS = 4.0 * std::atan(std::fabs(S.bulge));
                const double measured = sweepBetween(a0, angleOf(A.c, j1), A.s);
                const double sweep = runSweep(measured, thetaS);
                if (sweep == 0.0 && measured > 0.0)
                    ++t.stats.reversedRuns;
                const std::size_t at = P.v.size();
                emitArc(A, p0, a0, p1, sweep, 0);
                // The first vertex of the run carries the original coordinates where it has them.
                P.v[at].p = outputPoint(arr, s0.from);
                M[at].input = isInput(s0.from);
                M[at].dartFirst = s0.dart;
                M.back().dartLast = s1.dart;
            }
            i += len;
        }
        // The output points of vertices with an original row replace their local images: the
        // vertices written by emitArc after the first are split points (no row).
        X.loops.push_back(std::move(P));
        X.meta.push_back(std::move(M));
    }
    return true;
    };

    // Slivers (G12), then I1 of the output, exactly, with the repair at common
    // stored ends: a sliver dropped is not checked (a loop of two lines there and back is
    // one, and no repair could part it). A repair moves a loop by a chord's sagitta at most, so
    // a loop it turned into a sliver is judged again.
    // The chord rule on the written points first, so that I1 is checked on what is kept;
    // and again after a repair, whose chords and unmerged runs are written points too (checked
    // again then). False: a pair of output segments still meets badly.
    auto finish = [&](bool weldFirst) -> bool {
        if (weldFirst)
            t.stats.outputWelds += weldShortChords(X, eps);
        const int repairsBefore = t.stats.i1Repairs + t.stats.i1Unmerged + t.stats.i1LoopSplits;
        dropSlivers(X.loops, X.meta, eps, t);
        if (!repairOutputI1(ws, t, X, checkAll))
            return false;
        if (t.stats.i1Repairs + t.stats.i1Unmerged + t.stats.i1LoopSplits != repairsBefore) {
            const int moved = weldShortChords(X, eps);
            t.stats.outputWelds += moved;
            if (moved > 0 && !repairOutputI1(ws, t, X, checkAll))
                return false;
            dropSlivers(X.loops, X.meta, eps, t);
        }
        return true;
    };
    X.trouble.clear();
    const TopologyStats atEntry = t.stats;
    if (!build(true)) {
        out = Region();
        return false;
    }
    // The loops of a step that passed I1, through the form of 3.4, the tree and C5; false (C5
    // counted) where C5 refuses them.
    auto accept = [&]() -> bool {
    Paths& kept = X.loops;
    std::vector<int>& sign = X.sign;
    sign.clear();
    for (const Path& P : kept)
        sign.push_back(pathOrientation(P) > 0 ? 1 : -1);
    if (kept.empty()) {
        out = RegionAccess::adopt(std::vector<Contour>(), eps, status);
        return true;
    }
    // The form of 3.4 before the tree and C5: a full circle that no other kept loop
    // touches at its vertices is split at its leftmost and rightmost points here, so that C5
    // judges the loops as they are stored; one that another loop touches keeps its vertices
    // (canonicalLoop). RegionAccess::assemble finds the same circles touching and splits none.
    {
        std::vector<const Path*> ptrs(kept.size());
        for (std::size_t k = 0; k < kept.size(); ++k)
            ptrs[k] = &kept[k];
        std::vector<std::uint8_t> touching;
        circlesTouchingOthers(ptrs.data(), ptrs.size(), touching);
        for (std::size_t k = 0; k < kept.size(); ++k) {
            if (!isUnsplitCircle(kept[k]))
                continue;
            if (touching[k]) {
                ++t.stats.touchingCircles;
                continue;
            }
            kept[k] = canonicalLoop(kept[k], true);
        }
    }
    // The tree, and C5: an outer loop (counter-clockwise, the selected faces on its left) is at an
    // even depth, a hole at an odd one.
    const Nesting N = nestLoops(kept, eps);   // not the public nest: eps may be below 2^-250
    for (std::size_t k = 0; k < kept.size(); ++k) {
        const bool even = N.depth[k] % 2 == 0;
        if ((sign[k] > 0) != even)
            ++t.stats.c5Depth;
        if (N.crossing[k])
            ++t.stats.c5Crossing;
        if (N.duplicateOf[k] >= 0)
            ++t.stats.c5Duplicate;
        if ((sign[k] > 0) != even || N.crossing[k] || N.duplicateOf[k] >= 0)
            ++t.stats.c5;
    }
    if (t.stats.c5 > c5AtEntry)
        return false;
    out = RegionAccess::assemble(kept, N.parent, eps, status);
    return true;
    };
    // The repair, then where it leaves a pair meeting badly, or its loops fail C5: the family cut,
    // then the wedge cut. Each step is taken only if its whole output passes the
    // exact checks; a step refused leaves the next one the data it would have had alone (each cut
    // builds the loops again from the topology).
    if (finish(true)) {
        if (repairC5RefusedFlag()) {
            ++t.stats.c5;                     // the test hook: as if C5 refused the repair's loops
            ++t.stats.c5Depth;
        } else if (accept()) {
            return true;
        }
    }
    if (!familyCutRefusedFlag()) {
        const std::vector<Point> trouble0 = X.trouble;
        if (familyCut(ws, t, X, eps, atEntry, [&]() { return build(false); }, [&]() { return finish(false); }) && accept())
            return true;
        X.trouble = trouble0;
        if (wedgeCut(ws, t, X, eps, atEntry, isBoundary, [&]() { return build(false); }, [&]() { return finish(false); }) && accept())
            return true;
    }
    if (t.stats.c5 <= c5AtEntry) {
        ++t.stats.c5;
        ++t.stats.c5Crossing;
    }
    out = Region();
    return false;
}

void setOutputCheckAllForTest(bool on) { checkAllFlag() = on; }

bool extractTestHooksOn() { return checkAllFlag() || strutPartsSink() != nullptr || i1FailureSink() != nullptr; }

void setStrutPartsForTest(std::vector<std::pair<Point, Point>>* sink) { strutPartsSink() = sink; }

void setI1FailuresForTest(std::vector<I1Pair>* sink) { i1FailureSink() = sink; }

void setSpikeTipRefusedForTest(bool on) { spikeTipRefusedFlag() = on; }

void setFamilyCutRefusedForTest(bool on) { familyCutRefusedFlag() = on; }

void setPinRefusedForTest(bool on) { pinRefusedFlag() = on; }

void setWedgeTroubleDroppedForTest(bool on) { wedgeTroubleDroppedFlag() = on; }

void setRepairC5RefusedForTest(bool on) { repairC5RefusedFlag() = on; }

int splitAtRepeatedPointsForTest(Paths& loops)
{
    std::vector<std::vector<OutMeta>> meta(loops.size());
    for (std::size_t k = 0; k < loops.size(); ++k)
        meta[k].resize(loops[k].v.size());
    return splitAtRepeatedPoints(loops, meta);
}

void releaseThreadWorkspacesForTest()
{
    threadWorkspace().release();
    threadTopology().release();
    scratch() = ExtractScratch();
}

bool storedSegmentsMeetBadly(Point a, Point b, double bulge, Point c, Point d, double bulge2, double eps)
{
    return meetBadly(OutSeg{a, b, bulge, 0, 0}, OutSeg{c, d, bulge2, 0, 0}, eps);
}

void setMeetShortcutsForTest(bool on) { t_meetShortcutsOn = on; }

Box storedSegmentBox(Point a, Point b, double bulge) { return outSegBox(OutSeg{a, b, bulge, 0, 0}); }

} // namespace detail
} // namespace camclip
