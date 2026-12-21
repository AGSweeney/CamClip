// CamClip v1. SPDX-License-Identifier: MIT
//
// node (noding.h): the steps of noding in one pass, and its
// steps 5 and 6 (the candidate pairs and the exact crossing pass). The other steps are in
// normalize.cpp (1), pieces.cpp (2, 3), struts.cpp (4), cells.cpp (7 to 9) and merge.cpp (10, 11,
// 14). There is no round, no repair and no Status::Fallback (Theorem 13).

#include <algorithm>
#include <cmath>

#include "arr/noding.h"
#include "geom/arcmath.h"
#include "geom/curve.h"

namespace camclip {
namespace detail {

// ---- The construction: steps 1 to 6.
//
// The crossing pass (step 6, graft G-b). For every candidate pair of pieces of different classes
// (boxes grown by eps that meet; every box holds its piece, so two pieces with a common point are
// a pair), the exact common points of the two curves (X1) that lie on both pieces (X7) join P*.
// Each is rounded correctly to a double (X2: within ulp / 2 per coordinate, so within
// eta = 1/45 by the floor of eps) and welded at 1/2 (class 2). Two pieces of one class meet only
// at common ends, and two of different classes on one curve (xCurvesMeet -1) only at common ends
// of their segments (pieces.cpp): those are piece ends, already in P*. The pairs are taken in
// sorted order, whether from the tree or from all pairs, so the vertices do not depend on how
// the pairs were found.

namespace {

// ---- Touch points ("the kernel's touch points may still be
// welded as extra vertices"; 4.5 row "tangent curves: one vertex").
//
// Two curves that are tangent in the input are, once rounded, tangent only by chance: their
// exact curves cross twice close together, or miss each other by a gap far below eps. In the
// second case no common point exists, the pieces get no common vertex, and their drawings run
// side by side a gap apart, which K1 allows. But the output of an edge is not its drawing: an
// arc part is written again through its rounded ends (the apex rule), which moves
// it by about the rounding of the coordinates, and so two output arcs a gap below that apart can
// cross with no common end. No repair at output can part them (the repair cuts chords only at a common
// stored end), and every attempt of 4.6 meets the same gap: three mutually tangent circles came
// back as Fallback.
//
// So near-tangent pieces get a common vertex, as crossing ones do. For every candidate pair of
// pieces of different classes whose curves have no common point (xCurvesMeet 0), at least one
// of them a circle: X is the point of the circle C nearest to (side +1) or farthest from (side
// -1) a double point p chosen near the place where the two curves come closest (the other
// circle's centre, or the foot of C's centre on the other line; the choice of p only proposes X,
// it decides nothing). The candidate is taken exactly when
//
//   (a) X lies on the closed piece of C (X7),
//   (b) T, X rounded correctly (X2, within eta = 1/45 of X), is within 3/16 of the point Y of the
//       other curve nearest to T, and Y lies on the other closed piece (X5, X7),
//
// and T is then welded at 1/2 like a crossing (class 2). If T is a new vertex, every other
// vertex is more than 1/2 from it (R1), so every point within 3/16 of T is nearer to T than to
// any other vertex by (5/16)^2 - (3/16)^2 = 1/16 in power, far above any weight difference
// (Lemma W: below 2^-48), and inside its disc rho: X and Y are interior points of C(T), and both
// pieces visit T. If T is welded into a vertex u already present (within 1/2 of it), both pieces
// pass within 1/2 + 3/16 + 1/45 of u and visit it where they pass within 1/4 (Lemma A); where
// they do not, nothing is added (R1 forbids a second vertex there), and the exact check of the
// output still decides I1. Their outputs then share T as a stored end, and the
// near-tangency next to T is the case the output repair handles (two arcs leaving a common vertex nearly
// tangent). Theorem 1 holds for any vertex set with R1 and P1, so planarity, the
// walks and every later step are unchanged; the vertex is only one more vertex, and T is not a
// point of P* (the weights of step 7 need not avoid it). Every decision on the candidate is
// exact; the proposal p is formed by double operations that treat x and y alike (sums of
// products, a hypot), so it moves with the input under the scalings by 2^k and the quarter turns
// and mirrors of G14, and so does T.
//
// It runs inside the crossing pass, on the pairs whose curves have no common point (the meets of
// a pair of classes are computed once there), after that pair's crossings.
void touchCandidate(Workspace& ws, const XPieceRec& P0, const XPieceRec& Q0)
{
    const double eps = ws.stats.eps;
    if (!P0.x.curve.circle() && !Q0.x.curve.circle())
        return;
    // C: the circle (the first circle of the pair); D: the other curve.
    const bool pCircle = P0.x.curve.circle();
    const XPieceRec& C = pCircle ? P0 : Q0;
    const XPieceRec& D = pCircle ? Q0 : P0;
    Point cc, dc;
    double cr = 0.0, dr = 0.0;
    arcCentre(C.x.curve.a, C.x.curve.b, C.x.curve.bulge, cc, cr);
    // The place of closest approach, in doubles (a proposal only), and the gap there.
    Point p;
    int side = 1;
    double gap;
    if (D.x.curve.circle()) {
        arcCentre(D.x.curve.a, D.x.curve.b, D.x.curve.bulge, dc, dr);
        const double d = std::hypot(dc.x - cc.x, dc.y - cc.y);
        const double outer = std::fabs(d - (cr + dr)), inner = std::fabs(d - std::fabs(cr - dr));
        gap = std::min(outer, inner);
        p = dc;
        // Inside each other with C the smaller: the point of C farthest from D's centre.
        side = (inner < outer && cr < dr) ? -1 : 1;
    } else {
        const Point a = D.x.curve.a, b = D.x.curve.b;
        const double dx = b.x - a.x, dy = b.y - a.y, l2 = dx * dx + dy * dy;
        const double t = ((cc.x - a.x) * dx + (cc.y - a.y) * dy) / l2;
        p = pt(a.x + t * dx, a.y + t * dy);
        gap = std::fabs(std::hypot(p.x - cc.x, p.y - cc.y) - cr);
    }
    // A generous filter (the doubles err far below eps here): the exact test below admits gaps
    // under 3/16 + 1/45 only.
    if (!(gap <= eps) || !finite(p) || (p.x == cc.x && p.y == cc.y))
        return;
    const XPoint X = XPoint::foot(C.x.curve, p, side);
    if (!xOnPiece(C.x, X))
        return;
    const Point T = xRoundPoint(X, eps);
    if (!finite(T))
        return;
    if (D.x.curve.circle() && T.x == dc.x && T.y == dc.y)
        return;                               // never: T is within 1/45 of a circle of radius > eps
    const XPoint Y = XPoint::foot(D.x.curve, T, 1);
    if (!xOnPiece(D.x, Y) || xDistanceCompare(XPoint::at(T), Y, XLen{3, -4}, eps) >= 0)
        return;
    bool created = false;
    weldExact(ws, T, VertexComputed, -1, &created);
    if (created)
        ++ws.stats.xTouches;
}

} // namespace


void crossingPass(Workspace& ws, std::int32_t allPairsBelow)
{
    const double eps = ws.stats.eps;
    const std::size_t n = ws.xpiece.size();
    ws.xpairs.clear();
    if (n == 0)
        return;
    ws.xbox.resize(n);
    for (std::size_t i = 0; i < n; ++i)
        ws.xbox[i] = ws.xpiece[i].box;
    if (static_cast<std::int64_t>(n) < static_cast<std::int64_t>(allPairsBelow)) {
        for (std::size_t i = 0; i < n; ++i) {
            const Box bi = BoxTree::grown(ws.xbox[i], eps);
            for (std::size_t j = i + 1; j < n; ++j)
                if (BoxTree::meet(bi, BoxTree::grown(ws.xbox[j], eps)))
                    ws.xpairs.emplace_back(static_cast<std::int32_t>(i), static_cast<std::int32_t>(j));
        }
    } else {
        ws.xtree.build(ws.xbox);
        ws.xtree.selfJoin(eps, [&ws](std::int32_t a, std::int32_t b) {
            ws.xpairs.emplace_back(std::min(a, b), std::max(a, b));
        });
        sortPairs(ws, ws.xpairs, n);
    }
    ws.stats.xPairs = static_cast<long long>(ws.xpairs.size());

    const XKernel K = xKernelOfThread();      // this thread's kernel, found once
    const bool fast = nodingFastPaths();      // read once (a thread_local)
    // The meets of two classes' curves, kept while consecutive pairs are of the same two classes.
    std::int32_t lastA = -1, lastB = -1;
    int lastN = 0;
    XPoint X[2];
    for (const auto& pr : ws.xpairs) {
        const XPieceRec& P = ws.xpiece[static_cast<std::size_t>(pr.first)];
        const XPieceRec& Q = ws.xpiece[static_cast<std::size_t>(pr.second)];
        if (P.cls == Q.cls)
            continue;
        // A line piece and an arc piece that leave a common stored end apart: that end is their
        // only common point (xSharedEndApart); it lies on both closed
        // pieces and X2 rounds it to itself (+0.0 below eps 2^-600). The general path below gives
        // the same point once, under the index of its root; the meets of the pair of classes are
        // not needed (the cache is left as it is).
        Point apart;
        if (fast && (xSharedEndApart(P.x, Q.x, apart) || xSharedEndArcsApart(P.x, Q.x, apart))) {
            if (!xKernelShortcut(K, XFamily::X1) || !xKernelShortcut(K, XFamily::X7) ||
                !xKernelShortcut(K, XFamily::X2))
                continue;
            const double tiny = std::ldexp(eps, -600);
            const Point r = pt(std::fabs(apart.x) < tiny ? 0.0 : apart.x, std::fabs(apart.y) < tiny ? 0.0 : apart.y);
            XStar s;
            s.a = pr.first;
            s.b = pr.second;
            s.index = 0;
            s.vertex = weldExact(ws, r, VertexComputed, -1, nullptr);
            ws.xstar.push_back(s);
            ++ws.stats.xCrossings;
            continue;
        }
        if (P.cls != lastA || Q.cls != lastB) {
            lastA = P.cls;
            lastB = Q.cls;
            lastN = xCurvesMeet(P.x.curve, Q.x.curve, X);
        }
        // Two lines that meet in one point, and two pieces of them with a common end that is a
        // double point: the meet is that point (both lines pass through it, a piece's ends lie
        // on its curve), it lies on both closed pieces, and X2 rounds it to itself (+0.0 for a
        // magnitude below eps 2^-600). Decided without the kernel; the
        // same answers as the general path below.
        Point common;
        const bool shared = lastN == 1 && xSharedLineEnd(P.x, Q.x, common);
        for (int k = 0; k < lastN; ++k) {
            Point r;
            if (shared) {
                // The decisions this replaces (on both pieces, X7; the rounding, X2), counted and
                // injectable as theirs.
                if (!xKernelShortcut(K, XFamily::X7) || !xKernelShortcut(K, XFamily::X2))
                    continue;
                const double tiny = std::ldexp(eps, -600);
                r = pt(std::fabs(common.x) < tiny ? 0.0 : common.x, std::fabs(common.y) < tiny ? 0.0 : common.y);
            } else {
                // A meet shown to be a common stored end u of both curves is that double point: the tests on the
                // pieces take it as such (the filters decide them, an end of a piece by its description), and
                // it rounds to itself (+0.0 below eps 2^-600; the decision of X2 it replaces counted as its).
                Point u;
                if (fast && xMeetIsEnd(P.x.curve, Q.x.curve, X, lastN, k, u)) {
                    const XPoint U = XPoint::at(u);
                    if (!xOnPiece(P.x, U) || !xOnPiece(Q.x, U) || !xKernelShortcut(K, XFamily::X2))
                        continue;
                    const double tiny = std::ldexp(eps, -600);
                    r = pt(std::fabs(u.x) < tiny ? 0.0 : u.x, std::fabs(u.y) < tiny ? 0.0 : u.y);
                } else {
                    if (!xOnPiece(P.x, X[k]) || !xOnPiece(Q.x, X[k]))
                        continue;
                    r = xRoundPoint(X[k], eps);
                }
            }
            if (!finite(r)) {
                // Never inside the domain (Theorem 14 (b)): a kernel error, counted, and
                // node() fails; the point is not welded.
                ++ws.stats.kernelErrors;
                continue;
            }
            XStar s;
            s.a = pr.first;
            s.b = pr.second;
            s.index = static_cast<std::int8_t>(k);
            s.vertex = weldExact(ws, r, VertexComputed, -1, nullptr);
            ws.xstar.push_back(s);
            ++ws.stats.xCrossings;
        }
        if (lastN == 0)
            touchCandidate(ws, P, Q);         // near-tangent pieces
    }
    ws.stats.xStar = static_cast<long long>(ws.xstar.size());
}

namespace {

Status constructSteps(const NodingPath* paths, std::size_t count, const NodingOptions& options,
                      Workspace& ws);

// A failed run: an empty arrangement that keeps eps and the counters of the failure.
Status failRun(Workspace& ws)
{
    const double eps = ws.stats.eps;
    const int overflow = ws.stats.windingOverflow;
    const long long errors = ws.stats.kernelErrors;
    const int defects = ws.stats.moveDefects;
    ws.clear();
    ws.stats.eps = eps;
    ws.arr.eps = eps;
    ws.stats.windingOverflow = overflow;
    ws.stats.kernelErrors = errors;
    ws.stats.moveDefects = defects;
    return Status::InvalidInput;
}

} // namespace

Status construct(const NodingPath* paths, std::size_t count, const NodingOptions& options,
                 Workspace& ws)
{
    const long long errors0 = xKernelErrors();
    const Status st0 = constructSteps(paths, count, options, ws);
    if (st0 != Status::Ok)
        return st0;
    ws.stats.kernelErrors += xKernelErrors() - errors0;
    return ws.stats.kernelErrors > 0 ? failRun(ws) : Status::Ok;
}

namespace {

// Steps 1 to 6 without the check of the kernel errors (construct() and node() make it).
Status constructSteps(const NodingPath* paths, std::size_t count, const NodingOptions& options,
                      Workspace& ws)
{
    ws.clear();
    const Status st = prepareInput(paths, count, options, ws);
    if (st != Status::Ok) {
        const double eps = ws.stats.eps;
        ws.clear();
        ws.stats.eps = eps;
        ws.arr.eps = eps;
        return st;
    }
    weldInputPoints(ws);            // step 2 (class 0)
    buildStruts(ws);                // step 4: the struts' segments, before the classes of step 3
    buildClasses(ws);               // step 3 over input segments and struts (class 1)
    weldStrutEnds(ws);              // step 4 (class 3)
    resolvePieceEnds(ws);
    crossingPass(ws, options.allPairsBelow);   // steps 5 and 6 (class 2)
    ws.stats.vertices = static_cast<std::int32_t>(ws.arr.vertex.size());
    return Status::Ok;
}

} // namespace

// steps 1 to 15: one pass, no round, no repair.
Status node(const NodingPath* paths, std::size_t count, const NodingOptions& options,
            Workspace& ws)
{
    const long long errors0 = xKernelErrors();
    // A kernel error (a point that does not exist, a value that is not finite) is never an
    // answer about the input: the run fails. It is read after every step,
    // so that no step works on the result of a step that met one: such a result need not
    // have the structure the next step relies on (walks in order, chains, balanced dw).
    auto kernelFailed = [&ws, errors0]() {
        if (ws.stats.kernelErrors == 0 && xKernelErrors() == errors0)
            return false;
        ws.stats.kernelErrors += xKernelErrors() - errors0;
        return true;
    };
    const Status st = constructSteps(paths, count, options, ws);   // steps 1 to 6 (clears ws)
    if (st != Status::Ok)
        return st;
    if (kernelFailed())
        return failRun(ws);
    computeWeights(ws);             // step 7
    if (kernelFailed())
        return failRun(ws);
    computeCellVisits(ws);          // steps 8 and 9
    if (kernelFailed())
        return failRun(ws);
    // Steps 10 and 11, then the moves (steps 12 and 13): a winding delta beyond int16 (design
    // 5.1) fails, it does not saturate.
    const bool built = buildSubEdges(ws);
    if (kernelFailed() || !built)
        return failRun(ws);
    // A move defect (NodingStats::moveDefects) is a step of the moves whose premise a theorem
    // proves (an owner's walk that is not a chain, a closed walk that is not empty, an edge outside
    // the region of its own owners; Theorems 9 and 10): never met. Its handling keeps the
    // labels, but K11 need not hold after it, so the run fails as for a kernel error, never an Ok
    // with a broken contract.
    const bool moved = moveOwners(ws);
    if (kernelFailed() || !moved || ws.stats.moveDefects > 0)
        return failRun(ws);
    cleanUpEdges(ws);               // step 14
    if (kernelFailed())
        return failRun(ws);
    ws.stats.vertices = static_cast<std::int32_t>(ws.arr.vertex.size());
    ws.stats.pieces = ws.stats.xPieces;
    ws.stats.visits = ws.stats.xVisits;
    return Status::Ok;
}

void addToReport(const NodingStats& stats, Report& report)
{
    report.eps = stats.eps;
    if (stats.maxWeld > report.maxWeld)
        report.maxWeld = stats.maxWeld;
    report.chordedArcs += stats.chordedArcs;
    report.droppedSlivers += stats.collapsedPaths;
}

} // namespace detail
} // namespace camclip
