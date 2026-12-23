// CamClip v1. SPDX-License-Identifier: MIT
//
// Steps 7 to 9 of noding: the weights, the
// exact cells and the walks.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

#include "arr/longdouble.h"
#include "arr/noding.h"
#include "geom/arcmath.h"
#include "geom/curve.h"

#include "core/threadstate.h"

namespace camclip {
namespace detail {

// =============================================================================================
// steps 7 to 9:
// the weights, the exact cells and the walks. Lengths in eps.
//
// The cell of v is C(v) = D(v, rho) cut by the conditions pi_v <= pi_u (closed for u > v, open
// for u < v). Only the vertices u within 3/2 of v can bound it: a point p of D(v, rho) with
// pi_u(p) <= pi_v(p) has |p - u|^2 <= rho^2 + 2^-48, so |u - v| < rho + rho + 2^-40 < 3/2.
// Including more vertices than needed changes nothing (each condition is a true condition of
// C(v)), so the near lists are taken in doubles with a radius above that bound: the grid's error
// is far below the gap.
//
// The visits of a piece P to v. The breakpoints are the ends s, e of P and the roots on the closed
// piece of every condition (xPieceMeets; a condition that holds on the whole curve, -1, is
// "identical": the disc whose circle is P's, which holds there, or a bisector on P's line, which
// holds there iff u > v). Sorted along P (X7) and grouped where equal, they cut P into open
// intervals, on none of which a condition has a root. The sign of a condition f on the interval
// (A, B) is therefore its sign at A if A is not a root of f, else at B if B is not one, else (A
// and B are both roots of f, and f has no root between them):
//   - P on a line: f is the disc (a bisector with two roots on a line is identical): its value
//     along the line is a quadratic with positive leading coefficient, negative between its
//     roots;
//   - P on a circle and f the disc of v: on the circle, |X - v|^2 is least at the point N of the
//     circle nearest to v (XPoint::foot; v is not the centre, or f would have no root or be
//     identical) and greatest at the farthest; with two roots, f < 0 exactly on the arc between
//     them that holds N. So f < 0 on (A, B) iff N lies on P strictly between A and B;
//   - P on a circle and f the bisector of v and u: f(X) = 2 X.(u - v) + const. P runs
//     counter-clockwise inside one half, so the arc from A to B (at most half a turn) lies right
//     of the chord A -> B, where f has the sign of (u - v).perp_right(B - A), perp_right(d) =
//     (d.y, -d.x). A and B lie on the line f = 0, so B - A = lambda (-(u - v).y, (u - v).x) and
//     that sign is the sign of lambda: sign(B.y - A.y) sign(u.x - v.x) if u.x != v.x, else
//     -sign(B.x - A.x) sign(u.y - v.y). Coordinates of two exact points are compared exactly (X7
//     on an axis).
// An interval lies in C(v) iff every condition that is not identical is negative on it (no
// condition is 0 inside an interval; an identical one that fails empties the cell's part of P).
// Its maximal runs, merged over a breakpoint between two inside intervals, are the visits; a
// run of positive length starts and ends at breakpoints, which are kept as references (XBreak).
// Two runs separated by one point outside C(v) would be joined by W2 anyway.

namespace {

const XLen kRhoLen{11, -4};
thread_local bool t_weightsOn = true;
thread_local bool t_fastOn = true;
thread_local bool t_cellShortcutsOn = true;

std::int64_t weightOf(const Workspace& ws, std::int32_t v)
{
    return ws.arr.vertex[static_cast<std::size_t>(v)].j;
}

// The sign of the coordinate `axis` of A minus that of B, exactly (X7 on an axis).
int coordSign(const XPoint& A, const XPoint& B, int axis)
{
    XPiece h;
    h.curve = XCurve::segment(pt(0.0, 0.0), axis == 0 ? pt(1.0, 0.0) : pt(0.0, 1.0), 0.0);
    h.half = 0;
    h.s = XPoint::at(pt(0.0, 0.0));
    h.e = XPoint::at(axis == 0 ? pt(1.0, 0.0) : pt(0.0, 1.0));
    return xComparePosition(h, A, B);
}

// Whether v may lie within rho of the piece: false only if it surely does not (the piece's box,
// which holds it, and the distance to its whole curve in long double, with a margin of eps / 8
// far above the error of either, or the bound 32 (2^(1-p)) (T + r + eps) of the long double error
// where that is larger, T the sum of the magnitudes of the coordinates of a, b and v and r the
// radius). A chord or an eps under kLdSquareSafe (only for a long double
// of 53 digits, eps or a chord under 2^-456) may lose bits to underflow: maybe.
bool pieceMaybeNear(const XPieceRec& P, Point v, double eps)
{
    const double reach = (11.0 / 16.0 + 0.125) * eps;
    if (v.x < P.box.xmin - reach || v.x > P.box.xmax + reach || v.y < P.box.ymin - reach || v.y > P.box.ymax + reach)
        return false;
    const XCurve& C = P.x.curve;
    const Ld dx = static_cast<Ld>(C.b.x) - C.a.x, dy = static_cast<Ld>(C.b.y) - C.a.y;
    const Ld len = std::sqrt(dx * dx + dy * dy);
    if (!(len >= kLdSquareSafe) || !(static_cast<Ld>(eps) >= kLdSquareSafe))
        return true;
    Ld dist, r = Ld(0.0);
    if (C.bulge == 0.0) {
        dist = std::fabs(dx * (static_cast<Ld>(v.y) - C.a.y) - dy * (static_cast<Ld>(v.x) - C.a.x)) / len;
    } else {
        const Ld be = C.bulge;
        const Ld k = (Ld(1.0) - be * be) / (Ld(4.0) * be);
        const Ld cx = Ld(0.5) * (static_cast<Ld>(C.a.x) + C.b.x) - k * dy;
        const Ld cy = Ld(0.5) * (static_cast<Ld>(C.a.y) + C.b.y) + k * dx;
        r = len * (Ld(1.0) + be * be) / (Ld(4.0) * std::fabs(be));
        const Ld ux = static_cast<Ld>(v.x) - cx, uy = static_cast<Ld>(v.y) - cy;
        dist = std::fabs(std::sqrt(ux * ux + uy * uy) - r);
    }
    const Ld T = std::fabs(static_cast<Ld>(C.a.x)) + std::fabs(static_cast<Ld>(C.a.y)) +
                          std::fabs(static_cast<Ld>(C.b.x)) + std::fabs(static_cast<Ld>(C.b.y)) +
                          std::fabs(static_cast<Ld>(v.x)) + std::fabs(static_cast<Ld>(v.y));
    const Ld extra = Ld(32.0) * kLdEps * (T + r + eps) - Ld(0.125) * eps;
    return !(dist > static_cast<Ld>(reach) + (extra > Ld(0.0) ? extra : Ld(0.0)));
}

struct CellCond {
    XCurve curve;
    XBreak ref;
    bool   identical = false;
};

struct BreakPt {
    XPoint       x;
    XBreak       ref;
    std::int32_t cond = -1;           // the condition it is a root of; -1 for an end of the piece
    std::int32_t seq = 0;             // its place in the list before sorting (ties keep it)
};

// The scratch of one (piece, vertex) pair, kept with its capacity per thread.
struct CellScratch {
    std::vector<CellCond>     cond;
    std::vector<BreakPt>      bp;
    std::vector<std::int32_t> group;   // per group: the index of its first breakpoint in bp
    std::vector<std::uint8_t> rootAt;  // per group and condition: 1 if a root of it is there
    std::vector<std::uint8_t> inside;  // per interval
    // The answers of X7 the sort found, by the breakpoints' places before sorting (seq): memo[i *
    // nb + j] is the order of breakpoint i against breakpoint j, kUnknownOrder where not known.
    std::vector<std::int8_t>  memo;
};

const std::int8_t kUnknownOrder = 2;

CellScratch& cellScratch()
{
    return perThread<CellScratch>();
}

// The sign of condition k on the open interval between groups g and g + 1 (see the head).
int condSignOn(const Workspace& ws, const XPieceRec& P, std::int32_t v, const CellScratch& cs, std::size_t k,
               std::size_t g, bool* defect, long long* twoRoots)
{
    const std::size_t nc = cs.cond.size();
    const CellCond& c = cs.cond[k];
    const XPoint& A = cs.bp[static_cast<std::size_t>(cs.group[g])].x;
    const XPoint& B = cs.bp[static_cast<std::size_t>(cs.group[g + 1])].x;
    if (!cs.rootAt[g * nc + k]) {
        const int s = xConditionSign(c.curve, A);
        if (s != 0)
            return s;
    }
    if (!cs.rootAt[(g + 1) * nc + k]) {
        const int s = xConditionSign(c.curve, B);
        if (s != 0)
            return s;
    }
    const Point vp = ws.arr.vertex[static_cast<std::size_t>(v)].p;
    if (!P.x.curve.circle()) {
        if (c.ref.kind == XBreakDisc)
            return -1;
        *defect = true;                // a bisector with two roots on a line is identical
        return 1;
    }
    if (c.ref.kind == XBreakDisc) {
        const XPoint N = XPoint::foot(P.x.curve, vp, 1);
        const bool between = xOnPiece(P.x, N) && xComparePosition(P.x, N, A) > 0 && xComparePosition(P.x, N, B) < 0;
        return between ? -1 : 1;
    }
    const Point up = ws.arr.vertex[static_cast<std::size_t>(c.ref.u)].p;
    if (up.x != vp.x) {
        ++twoRoots[0];
        const int dy = coordSign(B, A, 1);
        return dy * (up.x > vp.x ? 1 : -1);
    }
    ++twoRoots[1];
    const int dx = coordSign(B, A, 0);
    return -dx * (up.y > vp.y ? 1 : -1);
}

// The runs of piece p inside C(v), appended to out. dir: the piece's direction on its key
// coordinate (xComparePosition), or 0 if not known; shortcuts: whether the answers of the sort
// are kept for the grouping (the same answers, taken again).
void cellRuns(Workspace& ws, std::int32_t p, std::int32_t v, std::vector<XVisit>& out, int dir, bool shortcuts)
{
    const XPieceRec& P = ws.xpiece[static_cast<std::size_t>(p)];
    const double eps = ws.stats.eps;
    const Point vp = ws.arr.vertex[static_cast<std::size_t>(v)].p;
    CellScratch& cs = cellScratch();
    ++ws.stats.cellPairs;

    // The conditions, the disc first.
    cs.cond.clear();
    {
        CellCond d;
        d.curve = XCurve::disc(vp, kRhoLen, eps);
        d.ref.kind = XBreakDisc;
        cs.cond.push_back(d);
    }
    const std::int32_t n0 = ws.xnearStart[static_cast<std::size_t>(v)], n1 = ws.xnearStart[static_cast<std::size_t>(v) + 1];
    const std::int64_t jv = weightOf(ws, v);
    for (std::int32_t i = n0; i < n1; ++i) {
        const std::int32_t u = ws.xnear[static_cast<std::size_t>(i)];
        CellCond b;
        b.curve = XCurve::bisector(vp, jv, ws.arr.vertex[static_cast<std::size_t>(u)].p, weightOf(ws, u), eps);
        b.ref.kind = XBreakBisector;
        b.ref.u = u;
        cs.cond.push_back(b);
    }

    // The breakpoints: the ends, then the roots of each condition.
    cs.bp.clear();
    {
        BreakPt s, e;
        s.x = P.x.s;
        s.ref.kind = XBreakStart;
        e.x = P.x.e;
        e.ref.kind = XBreakEnd;
        cs.bp.push_back(s);
        cs.bp.push_back(e);
    }
    for (std::size_t k = 0; k < cs.cond.size(); ++k) {
        CellCond& c = cs.cond[k];
        XPoint r[2];
        const int n = xPieceMeets(P.x, c.curve, r);
        if (n < 0) {
            c.identical = true;
            const bool holds = c.ref.kind == XBreakDisc || c.ref.u > v;
            if (!holds)
                return;                  // the open condition fails on the whole piece
            continue;
        }
        if (k == 0 && n == 0 && xConditionSign(c.curve, P.x.s) > 0)
            return;                      // the piece does not meet the disc
        for (int i = 0; i < n; ++i) {
            BreakPt b;
            b.x = r[i];
            b.ref = c.ref;
            b.ref.index = r[i].index;
            b.cond = static_cast<std::int32_t>(k);
            cs.bp.push_back(b);
        }
    }
    // In order along the piece; equal points keep the order in which they were found (a sort
    // with that order as the tie-break, which allocates nothing, unlike std::stable_sort). X7
    // decides, so the sort is xSort: a failed decision must not take it out of the range.
    // The grouping below asks X7 again about neighbours of the sorted order, which the sort has
    // mostly compared already: its answers are kept (by seq, both ways round) and a pair it did
    // not compare is decided by X7. The same function of the same points, so the same answer.
    const std::size_t nb = cs.bp.size();
    for (std::size_t i = 0; i < nb; ++i)
        cs.bp[i].seq = static_cast<std::int32_t>(i);
    if (shortcuts) {
        cs.memo.assign(nb * nb, kUnknownOrder);
        std::int8_t* memo = cs.memo.data();
        xSort(cs.bp.begin(), cs.bp.end(), [&P, dir, memo, nb](const BreakPt& a, const BreakPt& b) {
            const int c = xComparePosition(P.x, a.x, b.x, dir);
            memo[static_cast<std::size_t>(a.seq) * nb + static_cast<std::size_t>(b.seq)] = static_cast<std::int8_t>(c);
            memo[static_cast<std::size_t>(b.seq) * nb + static_cast<std::size_t>(a.seq)] = static_cast<std::int8_t>(-c);
            return c != 0 ? c < 0 : a.seq < b.seq;
        });
    } else {
        xSort(cs.bp.begin(), cs.bp.end(), [&P](const BreakPt& a, const BreakPt& b) {
            const int c = xComparePosition(P.x, a.x, b.x);
            return c != 0 ? c < 0 : a.seq < b.seq;
        });
    }
    auto order = [&](std::size_t i, std::size_t j) {
        ++ws.stats.groupOrders;
        if (shortcuts) {
            const std::int8_t m = cs.memo[static_cast<std::size_t>(cs.bp[i].seq) * nb + static_cast<std::size_t>(cs.bp[j].seq)];
            if (m != kUnknownOrder) {
                ++ws.stats.groupMemoHits;
                return static_cast<int>(m);
            }
            return xComparePosition(P.x, cs.bp[i].x, cs.bp[j].x, dir);
        }
        return xComparePosition(P.x, cs.bp[i].x, cs.bp[j].x);
    };
    const std::size_t nc = cs.cond.size();
    cs.group.clear();
    cs.rootAt.clear();
    for (std::size_t i = 0; i < cs.bp.size(); ++i) {
        if (i == 0 || order(i - 1, i) != 0) {
            cs.group.push_back(static_cast<std::int32_t>(i));
            cs.rootAt.resize(cs.rootAt.size() + nc, 0);
        }
        if (cs.bp[i].cond >= 0)
            cs.rootAt[(cs.group.size() - 1) * nc + static_cast<std::size_t>(cs.bp[i].cond)] = 1;
    }
    const std::size_t ng = cs.group.size();
    if (ng < 2)
        return;                          // (a piece has two distinct ends)
    cs.inside.assign(ng - 1, 0);
    bool defect = false;
    for (std::size_t g = 0; g + 1 < ng; ++g) {
        bool in = true;
        for (std::size_t k = 0; k < nc && in; ++k) {
            if (cs.cond[k].identical)
                continue;
            if (condSignOn(ws, P, v, cs, k, g, &defect, ws.stats.arcBisectorTwoRoots) > 0)
                in = false;
        }
        cs.inside[g] = in ? 1 : 0;
    }
    if (defect)
        ++ws.stats.walkDefects;
    for (std::size_t g = 0; g + 1 < ng;) {
        if (!cs.inside[g]) {
            ++g;
            continue;
        }
        std::size_t h = g;
        while (h + 1 < ng - 1 && cs.inside[h + 1])
            ++h;
        XVisit r;
        r.piece = p;
        r.vertex = v;
        r.in = cs.bp[static_cast<std::size_t>(cs.group[g])].ref;
        r.out = cs.bp[static_cast<std::size_t>(cs.group[h + 1])].ref;
        out.push_back(r);
        ++ws.stats.xRuns;
        g = h + 1;
    }
}

// The distance tests of the fast paths below, shared: rho = 11/16 eps in long double, and the
// squared distances against rho^2 and (2 rho)^2 with relative margins far above their error (see
// fastLineVisits). A point known within err of its long double approximation is inside the disc
// if its approximation is nearer than rho - err, outside if farther than rho + err (the square
// root errs by 2^-p of itself, within the margin).
struct RhoTests {
    Ld rho, lo, hi, four;
    bool ok;                           // false: rho under kLdSquareSafe, squares could underflow
    explicit RhoTests(double eps)
    {
        rho = Ld(11.0) / Ld(16.0) * static_cast<Ld>(eps);
        ok = rho >= kLdSquareSafe;
        const Ld r2 = rho * rho;
        lo = r2 * (Ld(1.0) - Ld(0x1p-30));
        hi = r2 * (Ld(1.0) + Ld(0x1p-30));
        four = Ld(4.0) * r2 * (Ld(1.0) + Ld(0x1p-20));
    }
    static Ld d2(Ld ax, Ld ay, Point b)
    {
        const Ld dx = ax - b.x, dy = ay - b.y;
        return dx * dx + dy * dy;
    }
    static Ld d2(Point a, Point b) { return d2(static_cast<Ld>(a.x), static_cast<Ld>(a.y), b); }
    bool inside(Ld d, Ld err) const
    {
        if (err == Ld(0.0))
            return d < lo;
        const Ld t = std::sqrt(d) + err;
        return t * t < lo;
    }
    bool outside(Ld d, Ld err) const
    {
        if (err == Ld(0.0))
            return d > hi;
        const Ld t = std::sqrt(d) - err;
        return t > Ld(0.0) && t * t > hi;
    }
    // Every vertex in the near list of v farther than 2 rho from it (Lemma A's condition).
    bool nearClear(const Workspace& ws, std::int32_t v) const
    {
        const Point vp = ws.arr.vertex[static_cast<std::size_t>(v)].p;
        for (std::int32_t i = ws.xnearStart[static_cast<std::size_t>(v)]; i < ws.xnearStart[static_cast<std::size_t>(v) + 1]; ++i)
            if (!(d2(ws.arr.vertex[static_cast<std::size_t>(ws.xnear[static_cast<std::size_t>(i)])].p, vp) > four))
                return false;
        return true;
    }
};

bool unitLd(Ld x, Ld y, Ld& ux, Ld& uy)
{
    const Ld l = std::sqrt(x * x + y * y);
    if (!(l > Ld(0.0)) || !std::isfinite(static_cast<double>(l)))
        return false;
    ux = x / l;
    uy = y / l;
    return true;
}

bool fastArcVisits(Workspace& ws, XKernel K, std::size_t p, const std::vector<std::int32_t>& cand)
{
    const XPieceRec& P = ws.xpiece[p];
    const RhoTests T(ws.stats.eps);
    if (!T.ok)
        return false;
    // The ends: doubles, or x-extremes known within eS, eE (xEndApprox). Each distance test below
    // takes the error into account (RhoTests).
    Ld sx, sy, eS, ex, ey, eE;
    if (!xEndApprox(P.x.s, sx, sy, eS) || !xEndApprox(P.x.e, ex, ey, eE))
        return false;
    const XCurve& C = P.x.curve;
    Point cc;
    double R = 0.0;
    arcCentre(C.a, C.b, C.bulge, cc, R);
    if (!finite(cc) || !std::isfinite(R) || !(static_cast<Ld>(R) > Ld(4.0) * T.rho * (Ld(1.0) + Ld(0x1p-20))))
        return false;
    std::int32_t va = -1, vb = -1;
    for (const std::int32_t v : cand) {
        const Point vp = ws.arr.vertex[static_cast<std::size_t>(v)].p;
        const Ld ds = RhoTests::d2(sx, sy, vp), de = RhoTests::d2(ex, ey, vp);
        if (T.inside(ds, eS) && T.outside(de, eE) && va < 0)
            va = v;
        else if (T.inside(de, eE) && T.outside(ds, eS) && vb < 0)
            vb = v;
        else
            return false;
    }
    if (va < 0 || vb < 0)
        return false;
    {
        const Ld dx = ex - sx, dy = ey - sy;
        const Ld t = std::sqrt(dx * dx + dy * dy) - eS - eE;
        if (!(t > Ld(0.0)) || !(t * t > Ld(4.0) * T.four))
            return false;
    }
    if (!T.nearClear(ws, va) || !T.nearClear(ws, vb))
        return false;
    std::int8_t exitIndex = 0, entryIndex = 0;
    if (!xArcRootIndex(sx, sy, eS, ex - sx, ey - sy, eS + eE, cc, R, ws.arr.vertex[static_cast<std::size_t>(va)].p, 1, exitIndex) ||
        !xArcRootIndex(ex, ey, eE, ex - sx, ey - sy, eS + eE, cc, R, ws.arr.vertex[static_cast<std::size_t>(vb)].p, -1, entryIndex))
        return false;
    if (!xKernelShortcut(K, XFamily::X6) || !xKernelShortcut(K, XFamily::X7))
        return false;
    XVisit r0, r1;
    r0.piece = r1.piece = static_cast<std::int32_t>(p);
    r0.vertex = va;
    r0.in.kind = XBreakStart;
    r0.out.kind = XBreakDisc;
    r0.out.index = exitIndex;
    r1.vertex = vb;
    r1.in.kind = XBreakDisc;
    r1.in.index = entryIndex;
    r1.out.kind = XBreakEnd;
    ws.xvisit.push_back(r0);
    ws.xvisit.push_back(r1);
    ws.stats.cellPairs += 2;
    ws.stats.xRuns += 2;
    ++ws.stats.fastPieces;
    return true;
}

// ---- A fast path for the common piece: a line piece with double ends s
// and e whose candidate vertices are exactly one vertex a with s strictly inside D(a, rho) and e
// strictly outside, and one vertex b with e strictly inside D(b, rho) and s strictly outside, the
// two farther apart along the piece than 2 rho, and every vertex u in the near list of a or b
// farther than 2 rho from it. What cellRuns and the sort below then compute is known without the
// kernel:
//   - the bisector conditions of a are negative on the whole closed disc D(a, rho) (Lemma A:
//     pi_u - pi_a >= |u - a| (|u - a| - 2 rho) - W > 0 there), so none is identical, none has a
//     root in it, and no bisector root ends an inside interval;
//   - the line through s meets the circle of D(a, rho) in two points on either side of s; e is
//     outside, so exactly the one beyond s along the piece is on the closed piece, and C(a)
//     holds the piece from s to it: one run (Start, Disc root);
//   - likewise one run of b (Disc root, End);
//   - the roots lie rho from a and from b along the line, so with |e - s| > 2 rho the run of a
//     ends before that of b starts: the sort keeps (a, b), Lemma D's check passes, W2 joins
//     nothing (a != b).
// The meets of a line with a circle are numbered along the curve's direction a -> b (XPoint::meet,
// lineCircle): the root farther along the piece is index 1 when the piece runs with its curve.
// Every comparison here is in long double with a relative margin of 2^-30, far above its error
// (a difference of two doubles is one rounding, 2^-p of itself, p = 64 on x87 and 53 where long
// double is a double: a squared distance is within 4 2^-p (1 + 2^-p) of itself, rho^2 within
// 3 2^-p, so 2^-30 > 2^-40 covers both and the rounding of the margin itself);
// a case it cannot decide takes the general path, and so does an eps whose rho is under
// kLdSquareSafe (for a 53-bit long double, eps under about 2^-456), where a square may lose bits
// to underflow.
//
// The same for an arc piece, with two more conditions: the radius R of its
// circle is above 4 rho, and |e - s| > 4 rho. Its ends may also be x-extremes of its circle
// (the cuts of a class at its leftmost and rightmost points), known in long double within a
// bound (xEndApprox) that every test of an end takes into account. Then the circle meets the circle of D(a, rho) in
// two points on either side of s along it (s is strictly inside); the arc of the circle inside
// D(a, rho) that holds s spans less than half a turn (R > rho), so the other root lies more than
// half a turn ahead of s along the piece's direction and the piece (at most half a turn from s)
// meets the circle of D(a, rho) once, where it leaves; likewise at e for b. Each root is within
// chord 2 rho of s (of e); the chord from s grows with the position along an arc of at most half a
// turn, so with |e - s| > 4 rho the run of a ends before that of b starts. The meets of two
// circles are numbered along their radical axis directed to the right of the line from the
// piece's centre c to the disc's centre a (XPoint::meet), which is perpendicular to a - c: the
// root the piece leaves by is the one ahead along its tangent t at s, index 1 where t points along
// that direction (t . perp >= 0 with a margin: the directions are within about rho / R of being
// parallel), and at e the root it enters by is behind it (xArcRootIndex, whose margins also hold
// the errors of approximate ends).
bool fastLineVisits(Workspace& ws, XKernel K, std::size_t p, const std::vector<std::int32_t>& cand)
{
    const XPieceRec& P = ws.xpiece[p];
    if (P.x.curve.kind != XCurve::Kind::Segment || cand.size() != 2)
        return false;
    if (P.x.curve.bulge != 0.0)
        return fastArcVisits(ws, K, p, cand);
    if (P.x.s.kind != XPoint::Kind::Double || P.x.e.kind != XPoint::Kind::Double)
        return false;
    const RhoTests T(ws.stats.eps);
    if (!T.ok)
        return false;
    const Point S = P.x.s.p, E = P.x.e.p;
    std::int32_t va = -1, vb = -1;
    for (const std::int32_t v : cand) {
        const Point vp = ws.arr.vertex[static_cast<std::size_t>(v)].p;
        const Ld ds = RhoTests::d2(S, vp), de = RhoTests::d2(E, vp);
        if (ds < T.lo && de > T.hi && va < 0)
            va = v;
        else if (de < T.lo && ds > T.hi && vb < 0)
            vb = v;
        else
            return false;
    }
    if (va < 0 || vb < 0)
        return false;
    // |e - s| > 2 rho, and the far bisectors.
    if (!(RhoTests::d2(S, E) > T.four) || !T.nearClear(ws, va) || !T.nearClear(ws, vb))
        return false;
    // The piece's direction against its curve's: the vectors are parallel, so the dot product is
    // +-|e - s| |b - a|, far from 0.
    const XCurve& C = P.x.curve;
    const Ld dot = (static_cast<Ld>(E.x) - S.x) * (static_cast<Ld>(C.b.x) - C.a.x) +
                            (static_cast<Ld>(E.y) - S.y) * (static_cast<Ld>(C.b.y) - C.a.y);
    if (dot == Ld(0.0) || !std::isfinite(static_cast<double>(dot)))
        return false;
    // The decisions this replaces (the meets with the discs, X6; their order along the piece,
    // X7), counted and injectable as theirs; an injected error leaves the piece to the general
    // path, and node() fails on the error counted.
    if (!xKernelShortcut(K, XFamily::X6) || !xKernelShortcut(K, XFamily::X7))
        return false;
    const std::int8_t exitIndex = dot > Ld(0.0) ? 1 : 0, entryIndex = dot > Ld(0.0) ? 0 : 1;
    XVisit r0, r1;
    r0.piece = r1.piece = static_cast<std::int32_t>(p);
    r0.vertex = va;
    r0.in.kind = XBreakStart;
    r0.out.kind = XBreakDisc;
    r0.out.index = exitIndex;
    r1.vertex = vb;
    r1.in.kind = XBreakDisc;
    r1.in.index = entryIndex;
    r1.out.kind = XBreakEnd;
    ws.xvisit.push_back(r0);
    ws.xvisit.push_back(r1);
    ws.stats.cellPairs += 2;
    ws.stats.xRuns += 2;
    ++ws.stats.fastPieces;
    return true;
}

// The sign of |X - y| - rho (X5), X a point of P* and y a vertex. An x-extreme of an arc
// (xEndApprox: within err of its long double approximation) is compared without the stages
// where the distance in long double, within err and 2^-p of itself, is clear of rho by the
// relative margin 2^-30 (as fastLineVisits); its exact x has the square root of the radius in it,
// which the filters rarely decide next to the vertex it was welded to. Else the kernel.
int rhoCompare(XKernel K, const XPoint& X, Point y, double eps, bool shortcuts)
{
    Ld x0, y0, err;
    if (shortcuts && X.kind == XPoint::Kind::Extreme && xEndApprox(X, x0, y0, err)) {
        const RhoTests T(eps);
        const Ld rho = T.rho;
        if (T.ok) {
            const Ld dx = x0 - y.x, dy = y0 - y.y;
            const Ld d = std::sqrt(dx * dx + dy * dy);
            const int s = d + err < rho * (Ld(1.0) - Ld(0x1p-30)) ? -1 : (d - err > rho * (Ld(1.0) + Ld(0x1p-30)) ? 1 : 0);
            if (s != 0 && xKernelShortcut(K, XFamily::X5))
                return s;
        }
    }
    return xDistanceCompare(K, X, XPoint::at(y), kRhoLen, eps);
}

// The scratch of the ordering of one piece's runs, kept with its capacity per thread.
struct VisitScratch {
    std::vector<XPoint>       in, out;   // per run: the exact points where it begins and ends
    std::vector<double>       key;       // per run: its vertex's coordinate on the piece's key axis
    std::vector<std::int32_t> ord;       // the runs' indices, sorted along the piece
    std::vector<XVisit>       sorted;
};

VisitScratch& visitScratch()
{
    return perThread<VisitScratch>();
}

// The direction of piece P on its key coordinate (xComparePosition): the sign of that coordinate
// at e minus that at s, exactly (two doubles compared; an arc piece runs counter-clockwise inside
// one half of its circle, so towards -x on the upper half and +x on the lower; else X7); 0 if not
// decided.
int pieceDirection(const XPiece& P)
{
    const int axis = xPieceAxis(P);
    if (P.s.kind == XPoint::Kind::Double && P.e.kind == XPoint::Kind::Double) {
        const double s = axis == 0 ? P.s.p.x : P.s.p.y, e = axis == 0 ? P.e.p.x : P.e.p.y;
        return e > s ? 1 : (e < s ? -1 : 0);
    }
    if (P.curve.circle() && P.half != 0)
        return -P.half;
    return xPieceDirection(P);
}

// ---- A fast path for one (piece, vertex) pair: a line piece with double ends s and e, and a
// vertex v whose near vertices are all farther than 2 rho from it. By Lemma A (as in
// fastLineVisits) every bisector condition of v is negative on the closed disc D(v, rho): none is
// identical, none has a root in it, so the runs of the piece in C(v) are its part in D(v, rho),
// which on a line is one interval (or nothing). With the ends strictly inside or outside the disc
// (long double, the relative margin 2^-30 of fastLineVisits):
//   s and e inside                        one run (Start, End);
//   s inside, e outside                   one run (Start, the disc's root it leaves by);
//   s outside, e inside                   one run (the root it enters by, End);
//   s and e outside, the line farther than rho from v (with that margin)          no run;
//   s and e outside, the line nearer than rho and the foot of v strictly between them: both
//     roots lie on the piece (an end outside the disc is farther than the half chord from the
//     foot), one run between them; the foot beyond an end: both roots beyond it, no run.
// The meets of a line and a circle are numbered along the line's direction a -> b (lineCircle):
// the root first along the piece is index 0 where the piece runs with its curve. The distance from
// v to the line and the foot's side are taken with explicit bounds on their long double error
// (each a few units 2^-p of |v - s| + |e - s|), and decided only where the margins exceed them.
// Any other case takes cellRuns.
// ---- The same for an arc piece and a vertex v whose near vertices are all farther than 2 rho
// from it, the circle (c, R) of the piece with R > 4 rho, and ends that are doubles or x-extremes
// known within eS, eE (xEndApprox), as in fastArcVisits. Only the disc condition can bound the
// runs (Lemma A). The circle meets the closed disc D(v, rho) in one arc of the circle (the points
// where cos of the angle from the direction of v is at least a constant) of less than half a turn
// (an arc of more than half a turn holds two points 2 R apart, and the disc no two points more
// than 2 rho < 2 R apart), and the piece spans at most half a turn, so their common part is one
// arc or nothing:
//   s and e inside                        one run (Start, End);
//   s inside, e outside                   one run (Start, the root it leaves by, xArcRootIndex at s);
//   s outside, e inside                   one run (the root it enters by, at e, End);
//   s and e outside                       the common part holds no end, so it is the whole arc of the
//     circle in the disc or nothing: nothing where the circle is farther than rho from v,
//     | |v - c| - R | > rho; else, where it is nearer, the whole arc exactly when N, the point of the
//     circle nearest to v (its middle), lies on the piece: one run between the two roots, entered
//     behind N and left ahead of it (xArcRootIndex at N, which is within rho of v).
// The piece lies in the closed half `half` of its circle and is x-monotone there, so N lies on it
// where it is strictly in that half and strictly between the ends in x, and off it where it is
// strictly beyond an end in x or strictly in the other half. With the centre and radius within S
// (xCircleApprox), |v - c| is within 2 S of its exact value (S is 2^13 units of roundoff of the
// circle's size: the rounding of the distance is far below it), the gap within 4 S, and N within
// 8 S: S for the centre, S for the radius, and the turn of the direction from c, S / |v - c| with
// |v - c| > R - rho > 3 R / 4, times R, plus the rounding. Every test takes those errors and the
// ends' (and the relative margin 2^-30 on rho, as above); anything else takes cellRuns.
bool fastArcVertexRun(Workspace& ws, XKernel K, std::int32_t p, std::int32_t v, std::vector<XVisit>& out)
{
    const XPieceRec& P = ws.xpiece[static_cast<std::size_t>(p)];
    const XCurve& C = P.x.curve;
    if (C.kind != XCurve::Kind::Segment || C.bulge == 0.0 || (P.x.half != 1 && P.x.half != -1))
        return false;
    const RhoTests T(ws.stats.eps);
    if (!T.ok || !T.nearClear(ws, v))
        return false;
    Ld sx, sy, eS, ex, ey, eE;
    if (!xEndApprox(P.x.s, sx, sy, eS) || !xEndApprox(P.x.e, ex, ey, eE))
        return false;
    Ld cx, cy, R, S;
    if (!xCircleApprox(C.a, C.b, C.bulge, cx, cy, R, S))
        return false;
    const Ld rho = T.rho;
    if (!(R - S > Ld(4.0) * rho * (Ld(1.0) + Ld(0x1p-20))))
        return false;
    Point cc;
    double Rd = 0.0;
    arcCentre(C.a, C.b, C.bulge, cc, Rd);
    if (!finite(cc) || !std::isfinite(Rd))
        return false;
    const Point V = ws.arr.vertex[static_cast<std::size_t>(v)].p;
    const Ld ds = RhoTests::d2(sx, sy, V), de = RhoTests::d2(ex, ey, V);
    const bool sIn = T.inside(ds, eS), sOut = T.outside(ds, eS), eIn = T.inside(de, eE), eOut = T.outside(de, eE);
    if (!(sIn || sOut) || !(eIn || eOut))
        return false;
    const Ld chx = ex - sx, chy = ey - sy, chErr = eS + eE;
    XVisit r;
    r.piece = p;
    r.vertex = v;
    bool run = true;
    if (sIn && eIn) {
        r.in.kind = XBreakStart;
        r.out.kind = XBreakEnd;
    } else if (sIn) {
        r.in.kind = XBreakStart;
        r.out.kind = XBreakDisc;
        if (!xArcRootIndex(sx, sy, eS, chx, chy, chErr, cc, Rd, V, 1, r.out.index))
            return false;
    } else if (eIn) {
        r.in.kind = XBreakDisc;
        r.out.kind = XBreakEnd;
        if (!xArcRootIndex(ex, ey, eE, chx, chy, chErr, cc, Rd, V, -1, r.in.index))
            return false;
    } else {
        const Ld wx = static_cast<Ld>(V.x) - cx, wy = static_cast<Ld>(V.y) - cy;
        const Ld dv = std::sqrt(wx * wx + wy * wy);
        if (!(dv > Ld(0.0)) || !std::isfinite(static_cast<double>(dv)))
            return false;
        const Ld gap = std::fabs(dv - R), eg = Ld(4.0) * S;
        if (gap - eg > rho * (Ld(1.0) + Ld(0x1p-30))) {
            run = false;
        } else if (gap + eg < rho * (Ld(1.0) - Ld(0x1p-30))) {
            const Ld nx = cx + R * wx / dv, ny = cy + R * wy / dv, eN = Ld(8.0) * S;
            const Ld mx = eN + std::max(eS, eE), my = eN + S;
            const Ld lo = std::min(sx, ex), hi = std::max(sx, ex);
            const Ld side = (ny - cy) * static_cast<Ld>(P.x.half);
            if (side > my && nx > lo + mx && nx < hi - mx) {
                r.in.kind = XBreakDisc;
                r.out.kind = XBreakDisc;
                if (!xArcRootIndex(nx, ny, eN, chx, chy, chErr, cc, Rd, V, -1, r.in.index) ||
                    !xArcRootIndex(nx, ny, eN, chx, chy, chErr, cc, Rd, V, 1, r.out.index))
                    return false;
            } else if (side < -my || nx < lo - mx || nx > hi + mx) {
                run = false;
            } else {
                return false;
            }
        } else {
            return false;
        }
    }
    if (!xKernelShortcut(K, XFamily::X6) || !xKernelShortcut(K, XFamily::X7))
        return false;
    ++ws.stats.cellPairs;
    ++ws.stats.fastVertexRuns;
    if (run) {
        out.push_back(r);
        ++ws.stats.xRuns;
    }
    return true;
}

bool fastVertexRun(Workspace& ws, XKernel K, std::int32_t p, std::int32_t v, std::vector<XVisit>& out)
{
    const XPieceRec& P = ws.xpiece[static_cast<std::size_t>(p)];
    const XCurve& C = P.x.curve;
    if (C.kind == XCurve::Kind::Segment && C.bulge != 0.0)
        return fastArcVertexRun(ws, K, p, v, out);
    if (C.kind != XCurve::Kind::Segment || C.bulge != 0.0 || P.x.s.kind != XPoint::Kind::Double || P.x.e.kind != XPoint::Kind::Double)
        return false;
    const RhoTests T(ws.stats.eps);
    if (!T.ok || !T.nearClear(ws, v))
        return false;
    const Ld rho = T.rho;
    const Point S = P.x.s.p, E = P.x.e.p, V = ws.arr.vertex[static_cast<std::size_t>(v)].p;
    const Ld ds = RhoTests::d2(S, V), de = RhoTests::d2(E, V);
    const bool sIn = ds < T.lo, sOut = ds > T.hi, eIn = de < T.lo, eOut = de > T.hi;
    if (!(sIn || sOut) || !(eIn || eOut))
        return false;
    const Ld ux = static_cast<Ld>(E.x) - S.x, uy = static_cast<Ld>(E.y) - S.y;
    const Ld dot = ux * (static_cast<Ld>(C.b.x) - C.a.x) + uy * (static_cast<Ld>(C.b.y) - C.a.y);
    if (dot == Ld(0.0) || !std::isfinite(static_cast<double>(dot)))
        return false;
    const bool fwd = dot > Ld(0.0);
    XVisit r;
    r.piece = p;
    r.vertex = v;
    bool run = true;
    if (sIn && eIn) {
        r.in.kind = XBreakStart;
        r.out.kind = XBreakEnd;
    } else if (sIn) {
        r.in.kind = XBreakStart;
        r.out.kind = XBreakDisc;
        r.out.index = fwd ? 1 : 0;
    } else if (eIn) {
        r.in.kind = XBreakDisc;
        r.in.index = fwd ? 0 : 1;
        r.out.kind = XBreakEnd;
    } else {
        // Both ends outside. The distance from v to the line: |cross(u, v - s)| / |u|, within
        // 8 (2^-p) (|v - s| + rho) of itself (each difference and product one rounding of
        // 2^-p relative, the cross product's cancellation bounded by |u| |v - s|).
        const Ld L = std::sqrt(ux * ux + uy * uy);
        const Ld wx = static_cast<Ld>(V.x) - S.x, wy = static_cast<Ld>(V.y) - S.y;
        const Ld W = std::sqrt(wx * wx + wy * wy);
        if (!(L > Ld(0.0)) || !std::isfinite(static_cast<double>(L)) || !std::isfinite(static_cast<double>(W)))
            return false;
        const Ld dist = std::fabs(ux * wy - uy * wx) / L;
        const Ld errD = Ld(8.0) * kLdEps * (W + rho);
        if (dist - errD > rho * (Ld(1.0) + Ld(0x1p-30))) {
            run = false;
        } else if (dist + errD < rho * (Ld(1.0) - Ld(0x1p-30))) {
            // The foot's side of s and of e: (v - s).u and (v - e).u, each within 2^-40 (|v - s| +
            // |u|) |u| of itself (far above 4 (2^-p) of that).
            const Ld a = wx * ux + wy * uy;
            const Ld b = (static_cast<Ld>(V.x) - E.x) * ux + (static_cast<Ld>(V.y) - E.y) * uy;
            const Ld m = Ld(0x1p-40) * (W + L) * L;
            if (a > m && b < -m) {
                r.in.kind = XBreakDisc;
                r.in.index = fwd ? 0 : 1;
                r.out.kind = XBreakDisc;
                r.out.index = fwd ? 1 : 0;
            } else if (a < -m || b > m) {
                run = false;
            } else {
                return false;
            }
        } else {
            return false;
        }
    }
    // The decisions this replaces (the meets with the disc, X6; their order, X7), counted and
    // injectable as theirs; an injected error leaves the pair to cellRuns.
    if (!xKernelShortcut(K, XFamily::X6) || !xKernelShortcut(K, XFamily::X7))
        return false;
    ++ws.stats.cellPairs;
    ++ws.stats.fastVertexRuns;
    if (run) {
        out.push_back(r);
        ++ws.stats.xRuns;
    }
    return true;
}

} // namespace

// The tangent of the piece at a point q of its circle (centre c, radius R), pointing from s towards
// e: perp(q - c), oriented by the chord e - s. The piece is x-monotone, so it spans at most half a
// turn, and its forward tangent at s and at e makes an angle of at most a quarter turn with the
// chord: o = t . chord is >= 0 for the forward tangent, and decides its orientation where o is
// clear of 0. The index of the root ahead of q (dirSign +1) or behind it (-1) is then the sign of
// t . perp(v - c) (the radical axis, to the right of c -> v), which is within rho / R < 1/4 of
// +-1 (q within rho of v, R > 4 rho).
//
// q and the chord are known only approximately: |q~ - q| <= qErr, and each end of the chord within
// its error, |chord~ - chord| <= chErr. A point within qErr of a point of a circle of radius R
// turns the direction from c by at most asin(qErr / R) <= 2 qErr / R (qErr < R / 2), and the unit
// tangent moves by at most that angle; the chord's direction turns by at most 2 chErr / |chord~|
// (chErr < |chord~| / 2). A dot product of unit vectors moves by at most the sum of their turns,
// so o is decided where |o~| exceeds 2^-10 plus both turns, and the index where |t~| exceeds 1/2
// plus the tangent's turn. The margins 2^-10 and 1/2 hold the rounding of long double and the
// error of the double centre c (node() works in a local frame, where it is about 2^-21 R or less).
// With double ends both errors are 0 and the margins are the plain 2^-10 and 1/2.
bool xArcRootIndex(Ld qx, Ld qy, Ld qErr, Ld chx, Ld chy, Ld chErr, Point c, double R, Point v, int dirSign, std::int8_t& index)
{
    const Ld r = static_cast<Ld>(R);
    if (!(r > Ld(0.0)) || !(qErr >= Ld(0.0)) || !(chErr >= Ld(0.0)) || !(Ld(2.0) * qErr < r))
        return false;
    const Ld chLen = std::sqrt(chx * chx + chy * chy);
    if (!(Ld(2.0) * chErr < chLen))
        return false;
    Ld ux, uy, tx, ty, px, py;
    if (!unitLd(chx, chy, ux, uy) || !unitLd(-(qy - c.y), qx - c.x, tx, ty))
        return false;
    const Ld turnT = qErr == Ld(0.0) ? Ld(0.0) : Ld(2.0) * qErr / r * (Ld(1.0) + Ld(0x1p-20));
    const Ld turnC = chErr == Ld(0.0) ? Ld(0.0) : Ld(2.0) * chErr / chLen * (Ld(1.0) + Ld(0x1p-20));
    const Ld o = tx * ux + ty * uy;
    if (!(std::fabs(o) > Ld(0x1p-10) + turnT + turnC))
        return false;
    if (o < Ld(0.0)) {
        tx = -tx;
        ty = -ty;
    }
    if (!unitLd(static_cast<Ld>(v.y) - c.y, -(static_cast<Ld>(v.x) - c.x), px, py))
        return false;
    const Ld t = dirSign * (tx * px + ty * py);
    if (!(std::fabs(t) > Ld(0.5) + turnT))
        return false;
    index = t > Ld(0.0) ? 1 : 0;
    return true;
}

void setNodingWeightsForTest(bool enabled) { t_weightsOn = enabled; }
void setNodingFastPathsForTest(bool enabled) { t_fastOn = enabled; }
bool nodingFastPaths() { return t_fastOn; }
bool nodingTestHooksOn() { return !t_weightsOn || nodingMoveHooksOn(); }
void setCellShortcutsForTest(bool enabled) { t_cellShortcutsOn = enabled; }

// The vertices by their discs, grown far beyond the error of a double box: ws.xvbox.
static void vertexBoxes(Workspace& ws)
{
    const double g = (11.0 / 16.0 + 0.25) * ws.stats.eps;
    const std::size_t nv = ws.arr.vertex.size();
    ws.xvbox.resize(nv);
    for (std::size_t v = 0; v < nv; ++v) {
        const Point p = ws.arr.vertex[v].p;
        Box b;
        b.xmin = p.x - g;
        b.xmax = p.x + g;
        b.ymin = p.y - g;
        b.ymax = p.y + g;
        ws.xvbox[v] = b;
    }
}

XCurve xCellCondition(const Workspace& ws, std::int32_t vertex, const XBreak& b)
{
    const Point vp = ws.arr.vertex[static_cast<std::size_t>(vertex)].p;
    if (b.kind == XBreakDisc)
        return XCurve::disc(vp, kRhoLen, ws.stats.eps);
    return XCurve::bisector(vp, weightOf(ws, vertex), ws.arr.vertex[static_cast<std::size_t>(b.u)].p, weightOf(ws, b.u),
                            ws.stats.eps);
}

XPoint xBreakPoint(const Workspace& ws, std::int32_t piece, std::int32_t vertex, const XBreak& b)
{
    const XPieceRec& P = ws.xpiece[static_cast<std::size_t>(piece)];
    if (b.kind == XBreakStart)
        return P.x.s;
    if (b.kind == XBreakEnd)
        return P.x.e;
    return XPoint::meet(P.x.curve, xCellCondition(ws, vertex, b), b.index);
}

void computeWeights(Workspace& ws)
{
    const double eps = ws.stats.eps;
    const std::size_t nv = ws.arr.vertex.size();

    // The near lists (radius 3/2, see the head of this part).
    ws.xnearStart.assign(nv + 1, 0);
    ws.xnear.clear();
    // The pairs of vertices within 3/2 eps by the test of a grid of cell 3/2 eps (WeldGrid::near,
    // the plain form: in cell units, |w - p|^2 <= r^2 with r = 1 + 2^-8, symmetric in
    // p and w), among the pairs whose boxes of computeCellVisits meet (one walk of their tree,
    // built here and kept for computeCellVisits). The boxes are squares of
    // half-side 15/16 eps, so every pair within 1.87 eps is among them; the lists are the same up
    // to vertices within the rounding of the test of 3/2 eps, which no condition needs (above).
    vertexBoxes(ws);
    ws.xvtree.build(ws.xvbox);
    {
        const double cell = 1.5 * eps;
        const double r = (1.5 * eps + std::ldexp(cell, -8)) / cell;
        std::vector<std::pair<std::int32_t, std::int32_t>>& pairs = ws.xscratchPairs;
        pairs.clear();
        const std::vector<Vertex>& vx = ws.arr.vertex;
        ws.xvtree.selfJoin(0.0, [&](std::int32_t a, std::int32_t b) {
            const Point p = vx[static_cast<std::size_t>(a)].p, w = vx[static_cast<std::size_t>(b)].p;
            const double ux = (w.x - p.x) / cell, uy = (w.y - p.y) / cell;
            if (ux * ux + uy * uy <= r * r) {
                pairs.emplace_back(a, b);
                pairs.emplace_back(b, a);
            }
        });
        sortPairs(ws, pairs, nv);
        ws.xnear.resize(pairs.size());
        for (std::size_t k = 0; k < pairs.size(); ++k) {
            ws.xnear[k] = pairs[k].second;
            ++ws.xnearStart[static_cast<std::size_t>(pairs[k].first) + 1];
        }
        for (std::size_t v = 0; v < nv; ++v)
            ws.xnearStart[v + 1] += ws.xnearStart[v];
    }
    // P* by the vertex each entry was welded to.
    ws.xstarStart.assign(nv + 1, 0);
    for (const XStar& s : ws.xstar)
        ++ws.xstarStart[static_cast<std::size_t>(s.vertex) + 1];
    for (std::size_t v = 0; v < nv; ++v)
        ws.xstarStart[v + 1] += ws.xstarStart[v];
    ws.xstarAt.resize(ws.xstar.size());
    {
        std::vector<std::int32_t>& fill = ws.xscratchA;
        fill.assign(ws.xstarStart.begin(), ws.xstarStart.end() - 1);
        for (std::size_t i = 0; i < ws.xstar.size(); ++i)
            ws.xstarAt[static_cast<std::size_t>(fill[static_cast<std::size_t>(ws.xstar[i].vertex)]++)] = static_cast<std::int32_t>(i);
    }

    for (Vertex& w : ws.arr.vertex)
        w.j = 0;
    if (!t_weightsOn)
        return;
    // Lemma W. For v in index order: the pairs (X, u) with X in P* within rho of v and u < v
    // within rho of X. A point of P* lies within 1/2 + 1/45 of the vertex it was welded to (P1),
    // so that vertex is within rho + 0.523 < 3/2 of v: in the near list of v, or v itself. A
    // vertex u within rho of X is within 2 rho < 3/2 of v: in the near list.
    std::vector<std::pair<std::int32_t, std::int32_t>>& pairs = ws.xscratchPairs;
    const XKernel K = xKernelOfThread();      // this thread's kernel, found once
    const bool shortcuts = t_cellShortcutsOn; // read once (a thread_local)
    for (std::size_t v = 0; v < nv; ++v) {
        pairs.clear();
        const std::int32_t n0 = ws.xnearStart[v], n1 = ws.xnearStart[v + 1];
        for (std::int32_t t = n0 - 1; t < n1; ++t) {
            const std::size_t w = t < n0 ? v : static_cast<std::size_t>(ws.xnear[static_cast<std::size_t>(t)]);
            for (std::int32_t i = ws.xstarStart[w]; i < ws.xstarStart[w + 1]; ++i) {
                const std::int32_t si = ws.xstarAt[static_cast<std::size_t>(i)];
                const XPoint X = xStarPoint(ws, ws.xstar[static_cast<std::size_t>(si)]);
                if (rhoCompare(K, X, ws.arr.vertex[v].p, eps, shortcuts) > 0)
                    continue;
                for (std::int32_t k = n0; k < n1; ++k) {
                    const std::int32_t u = ws.xnear[static_cast<std::size_t>(k)];
                    if (u >= static_cast<std::int32_t>(v))
                        break;                       // the list is increasing
                    if (rhoCompare(K, X, ws.arr.vertex[static_cast<std::size_t>(u)].p, eps, shortcuts) <= 0)
                        pairs.emplace_back(si, u);
                }
            }
        }
        ws.stats.weightPairs += static_cast<long long>(pairs.size());
        // Each pair forbids at most one value of j (Lemma W: pi_v(X) - pi_u(X) is affine in j_v
        // with slope -q != 0), so some j in 0 .. |pairs| has no tie and the loop ends there. A
        // longer loop can only come from a wrong sign of the kernel (a defect, never): it is
        // counted as a kernel error, so the run fails, instead of running on.
        const std::int64_t jMax = static_cast<std::int64_t>(pairs.size());
        std::int64_t j = 0;
        for (;;) {
            bool tie = false;
            for (const auto& pr : pairs) {
                const XPoint X = xStarPoint(ws, ws.xstar[static_cast<std::size_t>(pr.first)]);
                const Point up = ws.arr.vertex[static_cast<std::size_t>(pr.second)].p;
                if (xConditionSign(XCurve::bisector(ws.arr.vertex[v].p, j, up, ws.arr.vertex[static_cast<std::size_t>(pr.second)].j, eps), X) == 0) {
                    tie = true;
                    break;
                }
            }
            if (!tie)
                break;
            if (j >= jMax) {
                ++ws.stats.kernelErrors;
                break;
            }
            ++j;
        }
        ws.arr.vertex[v].j = j;
        if (j > 0) {
            ++ws.stats.weightedVertices;
            ws.stats.maxWeight = std::max(ws.stats.maxWeight, j);
        }
    }
}

void computeCellVisits(Workspace& ws)
{
    const double eps = ws.stats.eps;
    const std::size_t nv = ws.arr.vertex.size(), np = ws.xpiece.size();
    ws.xvisit.clear();
    ws.xwalkStart.assign(np + 1, 0);
    if (nv == 0 || np == 0)
        return;
    vertexBoxes(ws);
    if (!ws.xvtree.holds(ws.xvbox))
        ws.xvtree.build(ws.xvbox);      // else the tree of computeWeights
    const XKernel K = xKernelOfThread();      // this thread's kernel, found once
    const bool fastOn = t_fastOn;             // read once (a thread_local)
    const bool shortcuts = t_cellShortcutsOn; // likewise
    // The separation of two vertices' coordinates that orders the points of their runs: 2 rho,
    // with a relative margin of 2^-30 (rho in long double as in fastLineVisits; not where it
    // could have lost bits to underflow).
    const Ld rhoLd = Ld(11.0) / Ld(16.0) * static_cast<Ld>(eps);
    const bool keysOn = rhoLd >= kLdSquareSafe && std::isfinite(static_cast<double>(rhoLd));
    const Ld keyGap = Ld(2.0) * rhoLd * (Ld(1.0) + Ld(0x1p-30));
    // The vertices whose box meets each piece's box: what xvtree.overlaps(P.box) finds for every
    // piece, by one walk of the tree of the pieces (the crossing pass's, kept when its boxes are
    // these) and xvtree, taken by piece, then vertex.
    ws.xbox.resize(np);
    for (std::size_t p = 0; p < np; ++p)
        ws.xbox[p] = ws.xpiece[p].box;
    if (!ws.xtree.holds(ws.xbox))
        ws.xtree.build(ws.xbox);        // else the tree of crossingPass
    std::vector<std::pair<std::int32_t, std::int32_t>>& near = ws.xscratchPairs;
    near.clear();
    ws.xtree.join(ws.xvtree, 0.0, [&near](std::int32_t p, std::int32_t v) { near.emplace_back(p, v); });
    sortPairs(ws, near, np);
    std::size_t nextNear = 0;
    std::vector<std::int32_t>& cand = ws.xscratchB;
    std::vector<XVisit>& runs = ws.xruns;
    for (std::size_t p = 0; p < np; ++p) {
        const XPieceRec& P = ws.xpiece[p];
        const std::int32_t pi = static_cast<std::int32_t>(p);
        cand.clear();
        for (; nextNear < near.size() && near[nextNear].first == pi; ++nextNear)
            cand.push_back(near[nextNear].second);
        runs.clear();
        {
            std::size_t k = 0;
            for (const std::int32_t v : cand)
                if (pieceMaybeNear(P, ws.arr.vertex[static_cast<std::size_t>(v)].p, eps))
                    cand[k++] = v;
            cand.resize(k);
        }
        if (fastOn && fastLineVisits(ws, K, p, cand)) {
            ws.xwalkStart[p + 1] = static_cast<std::int32_t>(ws.xvisit.size());
            continue;
        }
        const int dir = shortcuts ? pieceDirection(P.x) : 0;
        for (const std::int32_t v : cand)
            if (!fastOn || !fastVertexRun(ws, K, pi, v, runs))
                cellRuns(ws, pi, v, runs, dir, shortcuts);
        bool ok = !runs.empty();
        if (shortcuts && dir != 0 && keysOn) {
            // The same order and the same checks as below, each X7 of two points of runs of
            // vertices whose coordinates on the key axis are more than 2 rho apart answered by
            // those coordinates: a point of a run of v lies in C(v), inside the closed disc
            // D(v, rho), so its coordinate is within rho of v's, and the points' coordinates
            // differ in the sign of the vertices'. Along the piece that is the order times dir.
            // fl(ka - kb) in long double is within 2^-53 of itself, and the margin 2^-30 of the
            // bound is far above that and the rounding of the bound. Each such answer is the exact
            // one, so the comparator is the same function and the sorted order the same.
            const int axis = xPieceAxis(P.x);
            VisitScratch& vs = visitScratch();
            const std::size_t n = runs.size();
            vs.in.resize(n);
            vs.out.resize(n);
            vs.key.resize(n);
            vs.ord.resize(n);
            for (std::size_t i = 0; i < n; ++i) {
                vs.in[i] = xBreakPoint(ws, pi, runs[i].vertex, runs[i].in);
                vs.out[i] = xBreakPoint(ws, pi, runs[i].vertex, runs[i].out);
                const Point vp = ws.arr.vertex[static_cast<std::size_t>(runs[i].vertex)].p;
                vs.key[i] = axis == 0 ? vp.x : vp.y;
                vs.ord[i] = static_cast<std::int32_t>(i);
            }
            // The order of a point of run a against one of run b along the piece: -1, 1, or 0 if
            // the vertices are not far enough apart (or an injected error fired: X7 decides).
            auto byKeys = [&](std::size_t a, std::size_t b) {
                ++ws.stats.runOrders;
                const Ld d = static_cast<Ld>(vs.key[a]) - static_cast<Ld>(vs.key[b]);
                const int k = d > keyGap ? 1 : (d < -keyGap ? -1 : 0);
                if (k == 0 || !xKernelShortcut(K, XFamily::X7))
                    return 0;
                ++ws.stats.keyOrders;
                return dir < 0 ? -k : k;
            };
            xSort(vs.ord.begin(), vs.ord.end(), [&](std::int32_t ia, std::int32_t ib) {
                const std::size_t a = static_cast<std::size_t>(ia), b = static_cast<std::size_t>(ib);
                int c = byKeys(a, b);
                if (c == 0)
                    c = xComparePosition(P.x, vs.in[a], vs.in[b], dir);
                return c != 0 ? c < 0 : runs[a].vertex < runs[b].vertex;
            });
            if (ok) {
                const std::size_t f = static_cast<std::size_t>(vs.ord.front()), l = static_cast<std::size_t>(vs.ord.back());
                ok = xComparePosition(P.x, vs.in[f], P.x.s, dir) == 0 && xComparePosition(P.x, vs.out[l], P.x.e, dir) == 0;
                for (std::size_t i = 0; ok && i + 1 < n; ++i) {
                    const std::size_t a = static_cast<std::size_t>(vs.ord[i]), b = static_cast<std::size_t>(vs.ord[i + 1]);
                    int c = byKeys(a, b);
                    if (c == 0)
                        c = xComparePosition(P.x, vs.out[a], vs.in[b], dir);
                    ok = c <= 0;
                }
            }
            vs.sorted.resize(n);
            for (std::size_t i = 0; i < n; ++i)
                vs.sorted[i] = runs[static_cast<std::size_t>(vs.ord[i])];
            runs.swap(vs.sorted);
        } else {
            // In order along the piece (runs of different cells are disjoint, so their entries
            // differ); by xSort, as X7 decides.
            xSort(runs.begin(), runs.end(), [&ws, &P](const XVisit& a, const XVisit& b) {
                const int c = xComparePosition(P.x, xBreakPoint(ws, a.piece, a.vertex, a.in), xBreakPoint(ws, b.piece, b.vertex, b.in));
                return c != 0 ? c < 0 : a.vertex < b.vertex;
            });
            // Lemma D, checked: the first run starts at s, the last ends at e, and they follow each
            // other without overlap.
            if (ok) {
                ok = xComparePosition(P.x, xBreakPoint(ws, pi, runs.front().vertex, runs.front().in), P.x.s) == 0 &&
                     xComparePosition(P.x, xBreakPoint(ws, pi, runs.back().vertex, runs.back().out), P.x.e) == 0;
                for (std::size_t i = 0; ok && i + 1 < runs.size(); ++i)
                    ok = xComparePosition(P.x, xBreakPoint(ws, pi, runs[i].vertex, runs[i].out),
                                          xBreakPoint(ws, pi, runs[i + 1].vertex, runs[i + 1].in)) <= 0;
            }
        }
        if (!ok)
            ++ws.stats.walkDefects;
        // W2: consecutive runs of one vertex are one visit.
        for (const XVisit& r : runs) {
            if (ws.xvisit.size() > static_cast<std::size_t>(ws.xwalkStart[p]) && ws.xvisit.back().vertex == r.vertex) {
                ws.xvisit.back().out = r.out;
                ++ws.stats.w2Joins;
                continue;
            }
            ws.xvisit.push_back(r);
        }
        ws.xwalkStart[p + 1] = static_cast<std::int32_t>(ws.xvisit.size());
    }
    ws.stats.xVisits = static_cast<long long>(ws.xvisit.size());
}

} // namespace detail
} // namespace camclip
