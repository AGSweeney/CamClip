// CamClip v1. SPDX-License-Identifier: MIT
//
// Gates G3 and G4w of the noding method: the weights, the exact cells, the walks and the
// sub-edges of node
// (arr/noding.h, steps 7 to 11 and 14), on the corpus of the noding gates
// (noding_corpus.h, as t_construct runs it), and the forced ties of the weights. node() runs here
// without the moves of steps 12 and 13 (setNodingMovesForTest(false)): the
// owners checked by N3.6 are those of the pieces, as steps 10 and 11 make them; gate G6
// (t_moves) checks what the moves do with them.
//
// The oracle is the exact one of gates G1 and G2 (noding_oracle.h on namespace xo of
// planarity_oracle.h: rationals and Q(sqrt r1, ..., sqrt rk) with exact signs); it shares no code
// with the kernel. It reads the normalised input, the struts (checked against their rules, N3.1c),
// the vertices and the weights j_v from node(), and decides everything else itself: powers
// pi_v(X) = |X - v|^2 - j_v eps^2 2^-96,
// cells, the common points of curves (its own formulas), the walk of a piece by brute force. The
// code's exact references (joints, visit ends) are turned into points by the oracle's formulas.
// Lengths in eps; rho = 11/16.
//
//   N3.1   (Lemma C) every point of P* by the oracle (input points, strut ends, x-extremes inside
//          arcs, common points of two segments of different curves): the vertex of least power
//          is unique (strictly), within rho (so the point is interior to its cell and in the
//          closure of no other); its distance from that owner, in eps   <= 0.523
//          (P* from the oracle's input segments and points and the struts [p, q] of node())
//   N3.1b  points of P* (oracle) not strictly inside exactly one cell   0
//   N3.1c  the struts by brute force (rules S-a and S-b, noding_oracle.h, as t_construct N2.7)
//          against node()'s, their ends against the input points, every crossing strut crossing
//          its target once with its ends strictly on both sides; the code's input segments the
//          oracle's: differences                                          0
//   N3.2   the same for every entry of the code's P* (Workspace::xstar)   <= 0.523, and 0
//   N3.3   (Lemma D, the walks) on a sample of pieces (all under 60, else 60 spread over the case;
//          12 on the large cases; all on the cases of N3.3c): the oracle's walk by brute force over
//          every vertex within 1 eps of the piece's curve (exactly) and 5/4 eps of its box (every
//          breakpoint of every disc and every bisector of two of them, the owner of a point inside
//          every interval between them, runs, W2) against the code's: vertices and the exact
//          points where each visit begins and ends: differences   0
//   N3.3c  arcs across the bisector of two vertices twice inside D(v, rho) (1,024 cases): signs of
//          a bisector on an interval of an arc whose ends are both its roots, decided by the rule
//          of cells.cpp (NodingStats::arcBisectorTwoRoots), per branch (u.x != v.x; u.x = v.x)  >= 1
//   N3.3b  walks the code itself found inconsistent (NodingStats::walkDefects: a walk that does
//          not start at the piece's start or end at its end, overlapping runs, a bisector with
//          two roots on a line)                                       0
//   N3.4   (Lemma W) every weighted vertex: j_v / (14 |P* cap D(v, rho)|), P* the oracle's
//          distinct points                                           <= 1
//   N3.5   (K7) dw out of balance at a vertex, in a channel           0
//   N3.6   sub-edges and clean-up: an edge with v0 = v1, an edge whose owners are not its piece's
//          or whose dw is not the sum of the directions of its owners that are neither Open nor
//          Strut, an edge removed or kept against the rule of step 14   0
//   N3.7   the tree and all pairs, a second run in a used workspace, and the
//          input scaled by 2^k inside the domain give the same vertices (scaled, bit for bit),
//          weights, walks, edges and joints: differences                 0
//   N3.8   (G4w) forced ties: the configuration of judge-proof/bisector_tie.py and 1,000
//          variants on the eps/8 grid (two lines through two input points Z, Y, 1/2 < |Z - Y| < 1,
//          crossing at a point X of their perpendicular bisector within 1/2 of both, a third line
//          through X in half of them, each case in orientation index % 8). A case is a tie case if,
//          with every weight 0, the oracle finds X on the bisector of its two vertices of least
//          power (both within rho); a variant that is not is drawn again (counted, up to 64 draws).
//          In every tie case some j_v > 0, and the exact planarity oracle
//          (every pair of primitives of two live edges, all pairs, no boxes) finds no common point
//          other than a common end vertex, and no shared joint: meetings   0
//   N3.8b  cases of G4w (the base configuration in 8 orientations and the 1,000 variants) that are
//          not tie cases                                              0
//   N3.9   (G4w, mutation) the same cases with the weights disabled (setNodingWeightsForTest):
//          tie cases in which the oracle finds no meeting and no shared joint   0
//   N3.10  (K1 ahead of gate G4) the exact planarity oracle on every case of the corpus run here
//          with fewer than 1,500 primitives, candidate pairs from boxes rounded outwards far beyond
//          the error of the oracle's approximations: meetings and shared joints   0
//
// Arguments: [seed] [random cases per seed] [short | long | all]. The seed is not used (the
// seeds of the corpus are fixed); short leaves out the large catalogue cases, runs the catalogue
// in orientations 0 and 1 only with the oracle checks (N3.1 to N3.4, N3.10) on orientation 0
// only and not on the pencils of 100 lines, and the named F8 cases in orientation 0 only (the other
// orientations run in t_cells_long, so that the default suite stays well under its timeout under
// load), long runs only the large cases, all runs everything (the gate,
// t_cells_long: every orientation, the oracle checks N3.1 to N3.4 and N3.10 on all). The large
// cases check a sample of 12 walks each. Every random case is checked with the oracle in every mode.
// A fourth argument part/parts runs one part of the work (the gate t_cells_long runs as
// t_cells_long and t_cells_long_1 to _7, eight parts that together are the whole of "all").
// T_CELLS_TRACE set in the environment prints the time of every case and check.

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include "arr/noding.h"
#include "arr/workspace.h"
#include "check.h"
#include "noding_corpus.h"
#include "drawing_oracle.h"
#include "noding_oracle.h"
#include "planarity_oracle.h"

using namespace camclip;
using namespace camclip::detail;
using corpus::Case;
using xo::QS;
using xo::Rat;
using camclip::test::genOpen;
using camclip::test::orient8;

namespace {

using namespace noracle;

struct Ctx {
    std::string label;
    const Workspace* ws = nullptr;
    double eps = 0.0;
    Rat eps2, q;            // eps^2, eps^2 2^-96
    QS rho2;                // (11/16 eps)^2
    VertexGrid grid;
};

QS powerOf(const Ctx& c, const OP& X, std::int32_t v)
{
    const Point p = c.ws->arr.vertex[static_cast<std::size_t>(v)].p;
    return sq(X.x - qd(p.x)) + sq(X.y - qd(p.y)) - qr(ri(c.ws->arr.vertex[static_cast<std::size_t>(v)].j) * c.q);
}

QS dist2(const OP& X, Point p) { return sq(X.x - qd(p.x)) + sq(X.y - qd(p.y)); }

void noteFail(const Ctx& c, const std::string& what) { CHECK_MSG(false, c.label + ": " + what); }

// The owner of X among the vertices of cands: the least power, ties to the smaller index. unique:
// no other candidate has that power.
struct Owner {
    std::int32_t o = -1;
    bool unique = true;
};

Owner ownerAmong(const Ctx& c, const OP& X, const std::vector<std::int32_t>& cands)
{
    Owner r;
    QS best;
    for (const std::int32_t v : cands) {
        const QS pv = powerOf(c, X, v);
        if (r.o < 0) {
            r.o = v;
            best = pv;
            continue;
        }
        const int s = sg(pv - best);
        if (s < 0 || (s == 0 && v < r.o)) {
            r.unique = s != 0;
            if (s == 0)
                r.unique = false;
            r.o = v;
            best = pv;
        } else if (s == 0) {
            r.unique = false;
        }
    }
    return r;
}

// The vertices within about eps of X (the 3 x 3 cells of eps about it: every vertex within eps).
std::vector<std::int32_t> nearVertices(const Ctx& c, const OP& X)
{
    std::vector<std::pair<long double, std::int32_t>> near;
    c.grid.near(ax(X), ay(X), near);
    std::vector<std::int32_t> out;
    for (const auto& n : near)
        out.push_back(n.second);
    std::sort(out.begin(), out.end());
    return out;
}

// N3.1, N3.2: X strictly inside exactly one cell, owner within 0.523.
const Rat& bound0523()
{
    static const Rat b = ri(523) / ri(1000);
    return b;
}

bool checkCell(const Ctx& c, const OP& X, const char* id, const char* idb, const char* what)
{
    const std::vector<std::int32_t> cands = nearVertices(c, X);
    const Owner o = ownerAmong(c, X, cands);
    bool ok = o.o >= 0 && o.unique;
    double d = 1e9;
    if (o.o >= 0) {
        const Point p = c.ws->arr.vertex[static_cast<std::size_t>(o.o)].p;
        const QS d2 = dist2(X, p);
        const long double dx = (ax(X) - p.x) / c.eps, dy = (ay(X) - p.y) / c.eps;
        d = static_cast<double>(std::sqrt(dx * dx + dy * dy));
        if (sg(d2 - c.rho2) >= 0)
            ok = false;                                   // not interior to the disc of its owner
        const bool within = sg(d2 - qr(bound0523() * bound0523() * c.eps2)) <= 0;
        GUARANTEE(id, within ? std::min(d, 0.523) : std::max(d, 0.5231), 0.523);
        if (!within)
            noteFail(c, std::string(id) + ": " + what + " beyond 0.523 eps from its owner");
    }
    GUARANTEE(idb, ok ? 0.0 : 1.0, 0.0);
    if (!ok) {
        char buf[240];
        std::snprintf(buf, sizeof buf, "%s: %s at (%.17g, %.17g) not strictly inside one cell (owner %d, unique %d, %.6g eps)", idb,
                      what, static_cast<double>(ax(X)), static_cast<double>(ay(X)), o.o, o.unique ? 1 : 0, d);
        noteFail(c, buf);
    }
    return ok;
}

// A rational strictly between A < B.
bool ratBetween(const QS& A, const QS& B, double eps, Rat& out)
{
    const long double a = xo::approx(A), b = xo::approx(B);
    const double m = static_cast<double>(0.5L * a + 0.5L * b);
    if (std::isfinite(m)) {
        const Rat M = ro(m);
        if (sg(qr(M) - A) > 0 && sg(B - qr(M)) > 0) {
            out = M;
            return true;
        }
    }
    double step = static_cast<double>(std::max(std::fabs(a), std::fabs(b))) * 0x1p-40 + eps * 0x1p-60;
    Rat lo, hi;
    bool okLo = false, okHi = false;
    for (int i = 0; i < 200 && !(okLo && okHi); ++i, step *= 256.0) {
        if (!okLo) {
            lo = ro(static_cast<double>(a) - step);
            okLo = sg(qr(lo) - A) <= 0;
        }
        if (!okHi) {
            hi = ro(static_cast<double>(b) + step);
            okHi = sg(qr(hi) - B) >= 0;
        }
    }
    if (!okLo || !okHi)
        return false;
    for (int i = 0; i < 5000; ++i) {
        Rat mid = (lo + hi) * ro(0.5);
        xo::reduce(mid);
        if (sg(qr(mid) - A) <= 0)
            lo = mid;
        else if (sg(qr(mid) - B) >= 0)
            hi = mid;
        else {
            out = mid;
            return true;
        }
    }
    return false;
}

// A point of the piece strictly between A and B (in the piece's order, A before B).
bool pointBetween(const OPiece& P, const OP& A, const OP& B, double eps, OP& Y)
{
    const QS& ca = coordOf(A, P.axis);
    const QS& cb = coordOf(B, P.axis);
    Rat t;
    if (!(P.dir > 0 ? ratBetween(ca, cb, eps, t) : ratBetween(cb, ca, eps, t)))
        return false;
    if (P.c.circle) {
        Rat h2 = P.c.r2 - (t - P.c.Cx) * (t - P.c.Cx);
        xo::reduce(h2);
        if (sg(h2) <= 0)
            return false;
        const QS h = xo::qsRoot(h2);
        Y = OP{qr(t), P.half > 0 ? qr(P.c.Cy) + h : qr(P.c.Cy) - h};
        return true;
    }
    if (P.axis == 1) {
        Y = OP{qr(P.c.Px), qr(t)};
        return true;
    }
    Rat y = P.c.Py + (t - P.c.Px) * P.c.Ty / P.c.Tx;
    xo::reduce(y);
    Y = OP{qr(t), qr(y)};
    return true;
}

// A superset of the vertices within rho + 1/5 of the piece (a vertex farther than that has power
// above rho^2 at every point of the piece, so it neither owns a point of a cell nor beats a vertex
// within rho there): every vertex within 1 eps of the piece's curve, exactly, whose distance from
// a box that holds the piece is at most 5/4 eps. The box is taken in long doubles and widened by
// 2^-55 of its largest coordinate (and radius) beyond the 5/4 eps, far above its rounding error,
// so that it holds every point within 1 eps of the piece; the distance from the curve is decided
// in rationals: on a line through Q with direction T, (T x (p - Q))^2 <= eps^2 |T|^2; on a
// circle (C, r), |sqrt(d2) - r| <= eps with d2 = |p - C|^2, that is L = d2 + r^2 - eps^2 <= 0 or
// L^2 <= 4 d2 r^2.
std::vector<std::int32_t> pieceCandidates(const Ctx& c, const OPiece& P)
{
    const double eps = c.eps;
    const Rat R2 = ro(eps) * ro(eps);
    long double x0 = std::min(ax(P.s), ax(P.e)), x1 = std::max(ax(P.s), ax(P.e));
    long double y0 = std::min(ay(P.s), ay(P.e)), y1 = std::max(ay(P.s), ay(P.e));
    long double cx = 0, cy = 0, r = 0;
    if (P.c.circle) {
        cx = xo::approx(P.c.Cx);
        cy = xo::approx(P.c.Cy);
        r = std::sqrt(xo::approx(P.c.r2));
        if (cx >= x0 && cx <= x1) {
            if (P.half > 0)
                y1 = std::max(y1, cy + r);
            else
                y0 = std::min(y0, cy - r);
        }
    }
    const long double big = std::max(std::max(std::fabs(x0), std::fabs(x1)), std::max(std::fabs(y0), std::fabs(y1)));
    const long double reach = 1.25L * eps + std::ldexp(big + r, -55);
    std::vector<std::int32_t> out;
    const auto& vx = c.ws->arr.vertex;
    for (std::size_t v = 0; v < vx.size(); ++v) {
        const long double px = vx[v].p.x, py = vx[v].p.y;
        if (px < x0 - reach || px > x1 + reach || py < y0 - reach || py > y1 + reach)
            continue;
        const Rat ex = ro(vx[v].p.x), ey = ro(vx[v].p.y);
        bool near;
        if (P.c.circle) {
            const Rat d2 = (ex - P.c.Cx) * (ex - P.c.Cx) + (ey - P.c.Cy) * (ey - P.c.Cy);
            const Rat L = d2 + P.c.r2 - R2;
            near = sg(L) <= 0 || sg(L * L - ri(4) * d2 * P.c.r2) <= 0;
        } else {
            const Rat cr = P.c.Tx * (ey - P.c.Py) - P.c.Ty * (ex - P.c.Px);
            near = sg(cr * cr - R2 * (P.c.Tx * P.c.Tx + P.c.Ty * P.c.Ty)) <= 0;
        }
        if (near)
            out.push_back(static_cast<std::int32_t>(v));
    }
    return out;
}

struct ORun {
    std::int32_t v = -1;
    std::size_t gin = 0, gout = 0;
};

// N3.3: the walk of piece p by brute force, against the code's. Returns the differences.
long checkWalk(const Ctx& c, std::int32_t p)
{
    const Workspace& ws = *c.ws;
    const double eps = c.eps;
    OPiece P;
    if (!makeOPiece(ws.xpiece[static_cast<std::size_t>(p)], eps, P))
        return 1;
    const std::vector<std::int32_t> cand = pieceCandidates(c, P);
    std::vector<OP> bp{P.s, P.e};
    std::vector<OP> pts;
    auto addRoots = [&](const XCurve& cond) {
        const int n = oMeet(P.c, ocOf(cond, eps), pts);
        if (n <= 0)
            return;
        for (const OP& X : pts)
            if (onOPiece(P, X))
                bp.push_back(X);
    };
    const XLen rho{11, -4};
    for (const std::int32_t v : cand) {
        const Point vp = ws.arr.vertex[static_cast<std::size_t>(v)].p;
        addRoots(XCurve::disc(vp, rho, eps));
        for (const std::int32_t u : cand) {
            if (u <= v)
                continue;
            const Point up = ws.arr.vertex[static_cast<std::size_t>(u)].p;
            const long double dx = (static_cast<long double>(up.x) - vp.x) / eps, dy = (static_cast<long double>(up.y) - vp.y) / eps;
            if (dx * dx + dy * dy > 1.6L * 1.6L)
                continue;
            addRoots(XCurve::bisector(vp, ws.arr.vertex[static_cast<std::size_t>(v)].j, up, ws.arr.vertex[static_cast<std::size_t>(u)].j, eps));
        }
    }
    std::sort(bp.begin(), bp.end(), [&P](const OP& a, const OP& b) { return posCmp(P, a, b) < 0; });
    std::vector<OP> g;
    for (const OP& X : bp)
        if (g.empty() || posCmp(P, g.back(), X) != 0)
            g.push_back(X);
    // The owner in its cell of a point inside every interval.
    std::vector<std::int32_t> label(g.size() > 0 ? g.size() - 1 : 0, -1);
    for (std::size_t i = 0; i + 1 < g.size(); ++i) {
        OP Y;
        if (!pointBetween(P, g[i], g[i + 1], eps, Y))
            return 1;
        const Owner o = ownerAmong(c, Y, cand);
        if (o.o >= 0 && sg(dist2(Y, ws.arr.vertex[static_cast<std::size_t>(o.o)].p) - c.rho2) <= 0)
            label[i] = o.o;
    }
    std::vector<ORun> runs;
    for (std::size_t i = 0; i < label.size();) {
        if (label[i] < 0) {
            ++i;
            continue;
        }
        std::size_t k = i;
        while (k + 1 < label.size() && label[k + 1] == label[i])
            ++k;
        if (!runs.empty() && runs.back().v == label[i])
            runs.back().gout = k + 1;                    // W2
        else
            runs.push_back(ORun{label[i], i, k + 1});
        i = k + 1;
    }
    // The code's walk.
    const std::int32_t w0 = ws.xwalkStart[static_cast<std::size_t>(p)], w1 = ws.xwalkStart[static_cast<std::size_t>(p) + 1];
    long diff = 0;
    if (static_cast<std::size_t>(w1 - w0) != runs.size())
        return 1 + static_cast<long>(runs.size());
    for (std::size_t i = 0; i < runs.size(); ++i) {
        const XVisit& V = ws.xvisit[static_cast<std::size_t>(w0) + i];
        if (V.vertex != runs[i].v) {
            ++diff;
            continue;
        }
        OP in, out;
        if (!oPointX(xBreakPoint(ws, p, V.vertex, V.in), eps, in) || !oPointX(xBreakPoint(ws, p, V.vertex, V.out), eps, out)) {
            ++diff;
            continue;
        }
        if (!equalOP(in, g[runs[i].gin]) || !equalOP(out, g[runs[i].gout]))
            ++diff;
    }
    return diff;
}

bool g_trace = false;
double since(std::chrono::steady_clock::time_point t) { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t).count(); }

// ---- The checks of one run of node().

struct Totals {
    long cases = 0, walksChecked = 0, planarityCases = 0;
    long long vertices = 0, edges = 0, live = 0, visits = 0, weighted = 0, starPoints = 0, primPairs = 0;
    long long maxWeight = 0;
    long long twoRoots[2] = {0, 0};     // NodingStats::arcBisectorTwoRoots
    double seconds = 0.0, oracleSeconds = 0.0;
};
Totals g_totals;

// oracle false: only the checks that need no oracle (N3.3b, N3.5, N3.6).
void checkRun(const Workspace& ws, const std::string& label, bool planarityToo, bool oracle = true, std::size_t walkSample = 60)
{
    Ctx c;
    c.label = label;
    c.ws = &ws;
    c.eps = ws.stats.eps;
    c.eps2 = ro(c.eps) * ro(c.eps);
    c.q = c.eps2 * pow2r(-96);
    c.rho2 = qr(ri(121) / ri(256) * c.eps2);
    c.grid.build(ws.arr.vertex, c.eps);
    const double eps = c.eps;

    const auto tsec = std::chrono::steady_clock::now();
    std::vector<OP> star;
    // ---- N3.1: P* by the oracle.
    if (oracle) {
        std::vector<Point> pts;
        std::vector<XSeg> inSegs;
        oracleInput(ws, pts, inSegs);
        // The segments: the oracle's input segments, then the struts [p, q] of ws, checked here
        // against the rules (N3.1c); E, the far end of a crossing strut, is a double the code
        // chooses, so it is read from ws and checked, not recomputed.
        std::vector<OSeg> seg;
        for (const XSeg& s : inSegs)
            seg.push_back(oseg(s.a, s.b, s.bulge, eps));
        {
            long bad = strutRuleDifferences(ws, eps, pts, seg) + strutEndDefects(ws, eps, pts, seg);
            // The targets of crossing struts are indices of the code's input segments: those must
            // be the oracle's, in order.
            if (static_cast<std::size_t>(ws.xinputSegs) != inSegs.size() || ws.xseg.size() < inSegs.size()) {
                bad += 1 + static_cast<long>(inSegs.size());
            } else {
                for (std::size_t i = 0; i < inSegs.size(); ++i) {
                    const XSeg& a = inSegs[i];
                    const XSeg& b = ws.xseg[i];
                    if (a.a.x != b.a.x || a.a.y != b.a.y || a.b.x != b.b.x || a.b.y != b.b.y || a.bulge != b.bulge)
                        ++bad;
                }
            }
            GUARANTEE("N3.1c struts: differences from the rules S-a and S-b, ends wrong (oracle)", static_cast<double>(bad), 0.0);
            if (bad)
                noteFail(c, "N3.1c struts differ from the rules or their ends are wrong: " + std::to_string(bad));
        }
        for (const XStrut& t : ws.xstrut)
            seg.push_back(oseg(t.p, t.q, 0.0, eps));
        auto add = [&](const OP& X, const char* what) {
            star.push_back(X);
            checkCell(c, X, "N3.1 a point of P* (oracle): its owner's distance, eps", "N3.1b points of P* (oracle) not strictly inside one cell",
                      what);
        };
        for (const Point& p : pts)
            add(op(p), "input point");
        for (const XStrut& t : ws.xstrut)
            add(op(t.q), "strut end");
        for (const OSeg& s : seg) {
            if (!s.circle)
                continue;
            const QS r = xo::qsRoot(s.r2);
            for (int side = -1; side <= 1; side += 2) {
                const OP X{side < 0 ? qr(s.Cx) - r : qr(s.Cx) + r, qr(s.Cy)};
                if (onSeg(s, X, true))
                    add(X, "x-extreme");
            }
        }
        {
            std::vector<OP> mp;
            for (const auto& pr : candidatePairs(seg)) {
                const OSeg& A = seg[static_cast<std::size_t>(pr.first)];
                const OSeg& B = seg[static_cast<std::size_t>(pr.second)];
                if (!boxesMeet(A, B))
                    continue;
                if (oMeet(A, B, mp) < 0)
                    continue;
                for (const OP& X : mp)
                    if (onSeg(A, X) && onSeg(B, X))
                        add(X, "common point");
            }
        }
        g_totals.starPoints += static_cast<long long>(star.size());

        if (g_trace) std::printf("TRACE   before %s %.3f s\n", "N3.2", since(tsec));
        // ---- N3.2: the code's P*.
        for (const XStar& s : ws.xstar) {
            OP X;
            if (!oPoint(xStarPoint(ws, s), eps, X)) {
                noteFail(c, "N3.2 an entry of P* the oracle cannot read");
                continue;
            }
            checkCell(c, X, "N3.2 an entry of P* (code): its owner's distance, eps", "N3.2b entries of P* (code) not strictly inside one cell",
                      "an entry of P*");
        }
    }

    if (g_trace) std::printf("TRACE   before %s %.3f s\n", "N3.3", since(tsec));
    // ---- N3.3: walks.
    {
        const std::size_t np = ws.xpiece.size();
        const std::size_t step = np <= walkSample ? 1 : (np + walkSample - 1) / walkSample;
        long diff = 0;
        for (std::size_t p = 0; oracle && p < np; p += step) {
            const long d = checkWalk(c, static_cast<std::int32_t>(p));
            ++g_totals.walksChecked;
            if (d) {
                diff += d;
                noteFail(c, "N3.3 the walk of piece " + std::to_string(p) + " differs from the oracle's");
            }
        }
        GUARANTEE("N3.3 walks against the oracle's by brute force: differences", static_cast<double>(diff), 0.0);
        GUARANTEE("N3.3b walks the code found inconsistent (walkDefects)", static_cast<double>(ws.stats.walkDefects), 0.0);
        if (ws.stats.walkDefects)
            noteFail(c, "N3.3b walkDefects " + std::to_string(ws.stats.walkDefects));
    }

    if (g_trace) std::printf("TRACE   before %s %.3f s\n", "N3.4", since(tsec));
    // ---- N3.4: Lemma W.
    if (oracle) {
        std::map<std::pair<long long, long long>, std::vector<std::size_t>> cell;
        auto key = [eps](long double x) { return static_cast<long long>(std::floor(x / eps)); };
        for (std::size_t i = 0; i < star.size(); ++i)
            cell[{key(ax(star[i])), key(ay(star[i]))}].push_back(i);
        for (std::size_t v = 0; v < ws.arr.vertex.size(); ++v) {
            const std::int64_t j = ws.arr.vertex[v].j;
            if (j == 0)
                continue;
            const Point p = ws.arr.vertex[v].p;
            std::vector<OP> in;
            for (long long i = key(p.x) - 1; i <= key(p.x) + 1; ++i)
                for (long long k = key(p.y) - 1; k <= key(p.y) + 1; ++k) {
                    const auto it = cell.find({i, k});
                    if (it == cell.end())
                        continue;
                    for (const std::size_t s : it->second) {
                        if (sg(dist2(star[s], p) - c.rho2) > 0)
                            continue;
                        bool dup = false;
                        for (const OP& o : in)
                            if (equalOP(o, star[s])) {
                                dup = true;
                                break;
                            }
                        if (!dup)
                            in.push_back(star[s]);
                    }
                }
            const double ratio = in.empty() ? 1e9 : static_cast<double>(j) / (14.0 * static_cast<double>(in.size()));
            GUARANTEE("N3.4 Lemma W: j_v / (14 |P* cap D(v, rho)|)", ratio, 1.0);
            if (ratio > 1.0)
                noteFail(c, "N3.4 j_v above 14 |P* cap D(v, rho)| at vertex " + std::to_string(v));
        }
    }

    // ---- N3.5: K7; N3.6: the edges.
    {
        const std::size_t nv = ws.arr.vertex.size();
        std::vector<long> bal(2 * nv, 0);
        long bad6 = 0;
        for (std::size_t e = 0; e < ws.arr.edge.size(); ++e) {
            const Edge& E = ws.arr.edge[e];
            const Edge& X = E;
            if (E.v0 == E.v1)
                ++bad6;
            const XPieceRec& P = ws.xpiece[static_cast<std::size_t>(X.piece)];
            int sum[2] = {0, 0};
            bool onlyBS = true;
            std::int32_t k = 0;
            for (std::int32_t o = E.owner; o >= 0; o = ws.arr.owner[static_cast<std::size_t>(o)].next, ++k) {
                const detail::Owner& w = ws.arr.owner[static_cast<std::size_t>(o)];
                if (k >= P.owners) {
                    ++bad6;
                    break;
                }
                const XOwnerRef& r = ws.xowner[static_cast<std::size_t>(P.firstOwner + k)];
                const XSeg& S = ws.xseg[static_cast<std::size_t>(r.seg)];
                if (w.dir != r.dir || w.role != S.role || w.channel != S.channel)
                    ++bad6;
                if (w.role != Open && w.role != Strut)
                    sum[w.channel] += w.dir;
                if (w.role != Boundary && w.role != Strut)
                    onlyBS = false;
            }
            if (k != P.owners)
                ++bad6;
            if (sum[0] != E.dw[0] || sum[1] != E.dw[1])
                ++bad6;
            const bool shouldGo = sum[0] == 0 && sum[1] == 0 && onlyBS;
            if (shouldGo != ((E.flags & EdgeRemoved) != 0))
                ++bad6;
            if (E.flags & EdgeRemoved)
                continue;
            for (int ch = 0; ch < 2; ++ch) {
                bal[2 * static_cast<std::size_t>(E.v0) + static_cast<std::size_t>(ch)] -= E.dw[ch];
                bal[2 * static_cast<std::size_t>(E.v1) + static_cast<std::size_t>(ch)] += E.dw[ch];
            }
        }
        long bad5 = 0;
        for (const long b : bal)
            if (b != 0)
                ++bad5;
        GUARANTEE("N3.5 K7: dw out of balance at a vertex, per channel", static_cast<double>(bad5), 0.0);
        if (bad5)
            noteFail(c, "N3.5 dw out of balance at " + std::to_string(bad5));
        GUARANTEE("N3.6 edges: v0 = v1, owners or dw wrong, clean-up against its rule", static_cast<double>(bad6), 0.0);
        if (bad6)
            noteFail(c, "N3.6 edges wrong: " + std::to_string(bad6));
    }

    if (g_trace) std::printf("TRACE   before %s %.3f s\n", "N3.10", since(tsec));
    // ---- N3.10: planarity ahead of G4.
    if (oracle && planarityToo) {
        const auto t0 = std::chrono::steady_clock::now();
        const PlanarityResult r = planarity(ws, false, 1500);
        if (r.built) {
            ++g_totals.planarityCases;
            g_totals.primPairs += r.pairs;
            GUARANTEE("N3.10 K1 (ahead of G4): meetings and shared joints of live edges", static_cast<double>(r.meetings + r.sharedJoints),
                      0.0);
            if (r.meetings + r.sharedJoints)
                noteFail(c, "N3.10 drawings meet: " + std::to_string(r.meetings) + " meetings, " + std::to_string(r.sharedJoints) +
                                " shared joints");
        }
        g_totals.oracleSeconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    }
}

// ---- N3.7: two runs, the second of the input scaled by 2^k.

bool sameBreak(const XBreak& a, const XBreak& b) { return a.kind == b.kind && a.index == b.index && a.u == b.u; }

long differences(const Workspace& a, const Workspace& b, int k)
{
    long d = 0;
    if (a.arr.vertex.size() != b.arr.vertex.size() || a.xvisit.size() != b.xvisit.size() || a.arr.edge.size() != b.arr.edge.size())
        return 1000000;
    for (std::size_t i = 0; i < a.arr.vertex.size(); ++i) {
        const detail::Vertex& u = a.arr.vertex[i];
        const detail::Vertex& v = b.arr.vertex[i];
        if (std::ldexp(u.p.x, k) != v.p.x || std::ldexp(u.p.y, k) != v.p.y || u.cls != v.cls || u.orig != v.orig || u.j != v.j)
            ++d;
    }
    for (std::size_t i = 0; i < a.xvisit.size(); ++i) {
        const XVisit& p = a.xvisit[i];
        const XVisit& q = b.xvisit[i];
        if (p.piece != q.piece || p.vertex != q.vertex || !sameBreak(p.in, q.in) || !sameBreak(p.out, q.out))
            ++d;
    }
    for (std::size_t i = 0; i < a.arr.edge.size(); ++i) {
        const Edge& p = a.arr.edge[i];
        const Edge& q = b.arr.edge[i];
        const Edge& x = p;
        const Edge& y = q;
        if (p.v0 != q.v0 || p.v1 != q.v1 || p.dw[0] != q.dw[0] || p.dw[1] != q.dw[1] || p.flags != q.flags || x.piece != y.piece ||
            !sameBreak(x.b, y.b) || !sameBreak(x.a, y.a) || x.key != y.key)
            ++d;
    }
    return d;
}

Status runCase(const Case& c, Workspace& ws, std::int32_t allPairsBelow = 48)
{
    const std::vector<camclip::detail::NodingPath> in = corpus::inputsOf(c);
    NodingOptions opt;
    opt.allPairsBelow = allPairsBelow;
    opt.eps = c.eps;
    return node(in.data(), in.size(), opt, ws);
}

void runOne(const Case& c, const std::string& label, bool compare, bool oracle = true, std::size_t walkSample = 60)
{
    static Workspace ws, other;
    const auto t0 = std::chrono::steady_clock::now();
    const Status st = runCase(c, ws);
    g_totals.seconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    if (!corpus::caseInDomain(c)) {
        CHECK_MSG(st == Status::InvalidInput, label + ": outside the domain, not refused");
        return;
    }
    if (!CHECK_MSG(st == Status::Ok, label + ": node() not Ok"))
        return;
    ++g_totals.cases;
    g_totals.vertices += static_cast<long long>(ws.arr.vertex.size());
    g_totals.edges += ws.stats.subEdges;
    g_totals.live += ws.stats.liveEdges;
    g_totals.visits += ws.stats.xVisits;
    g_totals.weighted += ws.stats.weightedVertices;
    g_totals.maxWeight = std::max<long long>(g_totals.maxWeight, ws.stats.maxWeight);
    g_totals.twoRoots[0] += ws.stats.arcBisectorTwoRoots[0];
    g_totals.twoRoots[1] += ws.stats.arcBisectorTwoRoots[1];
    try {
        const auto tc = std::chrono::steady_clock::now();
        checkRun(ws, label, true, oracle, walkSample);
        if (g_trace) {
            std::printf("TRACE %s: node %.3f s, checks %.3f s, %zu vertices, %zu pieces, %d edges\n", label.c_str(),
                        std::chrono::duration<double>(tc - t0).count(), since(tc), ws.arr.vertex.size(), ws.xpiece.size(),
                        ws.stats.subEdges);
            std::fflush(stdout);
        }
    } catch (const std::exception& e) {
        CHECK_MSG(false, label + ": oracle exception: " + e.what());
    }
    if (!compare)
        return;
    runCase(c, other, 1 << 30);
    long d = differences(ws, other, 0);
    runCase(c, other, 0);
    d += differences(ws, other, 0);
    GUARANTEE("N3.7 tree, all pairs, second run, scaled by 2^k: differences", static_cast<double>(d), 0.0);
    if (d)
        CHECK_MSG(false, label + ": N3.7 the tree, all pairs or a second run differ");
    const int scales[] = {-250, -200, -60, 60, 200, 250};
    for (const int k : scales) {
        const Case s = corpus::transformedCase(c, 0, k);
        if (!corpus::caseInDomain(s))
            continue;
        if (!CHECK_MSG(runCase(s, other) == Status::Ok, label + ": scaled, not Ok"))
            continue;
        const long e = differences(ws, other, k);
        GUARANTEE("N3.7 tree, all pairs, second run, scaled by 2^k: differences", static_cast<double>(e), 0.0);
        if (e)
            CHECK_MSG(false, label + ": N3.7 scaled by 2^" + std::to_string(k) + " differs: " + std::to_string(e));
    }
}

bool largeCase(const std::string& name)
{
    return name.rfind("pencil 1000", 0) == 0 || name.rfind("closed pencil 1000", 0) == 0 || name == "1000 diagonal lines" ||
           name == "tangent circle family 50" || name == "concentric circle family 100";
}

// ---- N3.8, N3.9: the forced ties of gate G4w.

struct TieCase {
    Case c;
    Point X;     // the crossing on the bisector
};

Point P(double x, double y)
{
    Point p;
    p.x = x;
    p.y = y;
    return p;
}

// The configuration of bisector_tie.py: Z = (0, 0), Y = (5/8, 0), the lines y = x from Z and
// x + y = 5/8 from Y, crossing at X = (5/16, 5/16) with |X - Z| = |X - Y|.
TieCase baseTie()
{
    TieCase t;
    t.c.name = "bisector tie";
    t.c.eps = 1.0;
    t.c.open0.push_back(genOpen({P(0, 0), P(2.5, 2.5)}));
    t.c.open0.push_back(genOpen({P(0.625, 0), P(-1.875, 2.5)}));
    t.X = P(0.3125, 0.3125);
    return t;
}

// A variant on the eps/8 grid (eps = 1): Z and Y with 1/2 < |Z - Y| < 1, X = (Z + Y)/2 + t perp(Y - Z)
// with t a nonzero multiple of 1/16 (t = 0 puts Z, X and Y on one line: one class, no crossing) and
// |X - Z| <= 1/2, the lines from Z and from Y through X to 8 times as far, and in half the cases a
// third line through X.
TieCase variantTie(corpus::Rng& rng, long index)
{
    TieCase t;
    for (;;) {
        const double zx = static_cast<double>(rng.range(-32, 32)) / 8.0, zy = static_cast<double>(rng.range(-32, 32)) / 8.0;
        const double dx = static_cast<double>(rng.range(-8, 8)) / 8.0, dy = static_cast<double>(rng.range(-8, 8)) / 8.0;
        const double d2 = dx * dx + dy * dy;
        if (!(d2 > 0.25 && d2 < 1.0))
            continue;
        const int tk = static_cast<int>(rng.range(-8, 8));
        const double tt = tk / 16.0;
        if (tk == 0 || !(d2 / 4.0 + tt * tt * d2 <= 0.25))
            continue;
        const Point Z = P(zx, zy), Y = P(zx + dx, zy + dy);
        const Point X = P(zx + dx / 2.0 - tt * dy, zy + dy / 2.0 + tt * dx);
        t.c.name = "tie variant " + std::to_string(index);
        t.c.eps = 1.0;
        t.c.open0.push_back(genOpen({Z, P(Z.x + 8.0 * (X.x - Z.x), Z.y + 8.0 * (X.y - Z.y))}));
        t.c.open0.push_back(genOpen({Y, P(Y.x + 8.0 * (X.x - Y.x), Y.y + 8.0 * (X.y - Y.y))}));
        if (index % 2 == 1) {
            double wx = 0, wy = 0;
            while (wx == 0 && wy == 0) {
                wx = static_cast<double>(rng.range(-4, 4));
                wy = static_cast<double>(rng.range(-4, 4));
            }
            const double L = std::sqrt(wx * wx + wy * wy);
            const double k = std::ldexp(1.0, static_cast<int>(std::ceil(std::log2(4.0 / L))));
            t.c.open0.push_back(genOpen({P(X.x - k * wx, X.y - k * wy), P(X.x + k * wx, X.y + k * wy)}));
        }
        t.X = X;
        return t;
    }
}

struct TieTotals {
    long cases = 0, ties = 0, tiesWeighted = 0, meetingsOn = 0, missedOff = 0, detectedOff = 0, redrawn = 0;
    long long pairs = 0;
};
TieTotals g_tie;

// Whether, with every weight 0, X lies on the bisector of its two vertices of least power, both
// within rho (the forced tie), in the arrangement of ws.
bool isTie(const Workspace& ws, Point X)
{
    Ctx c;
    c.ws = &ws;
    c.eps = ws.stats.eps;
    c.eps2 = ro(c.eps) * ro(c.eps);
    c.q = c.eps2 * pow2r(-96);
    c.rho2 = qr(ri(121) / ri(256) * c.eps2);
    c.grid.build(ws.arr.vertex, c.eps);
    // X in the local frame (the origin is subtracted exactly: the configuration is on a dyadic
    // grid far above the origin's last bit; checked).
    const Point Xl = P(X.x - ws.arr.origin.x, X.y - ws.arr.origin.y);
    if (sg(ro(Xl.x) + ro(ws.arr.origin.x) - ro(X.x)) != 0 || sg(ro(Xl.y) + ro(ws.arr.origin.y) - ro(X.y)) != 0)
        return false;
    const OP Xo = op(Xl);
    const std::vector<std::int32_t> cands = nearVertices(c, Xo);
    QS best;
    int count = 0;
    bool first = true;
    for (const std::int32_t v : cands) {
        const QS d = dist2(Xo, ws.arr.vertex[static_cast<std::size_t>(v)].p);
        if (first) {
            best = d;
            count = 1;
            first = false;
            continue;
        }
        const int s = sg(d - best);
        if (s < 0) {
            best = d;
            count = 1;
        } else if (s == 0) {
            ++count;
        }
    }
    return count >= 2 && sg(best - c.rho2) < 0;
}

void runTie(const TieCase& t0, int orient, const std::string& label)
{
    const auto tt = std::chrono::steady_clock::now();
    static Workspace on, off;
    TieCase t = t0;
    t.c = corpus::transformedCase(t0.c, orient, 0);
    t.X = orient8(t0.X, orient);
    const std::vector<camclip::detail::NodingPath> in = corpus::inputsOf(t.c);
    NodingOptions opt;
    opt.eps = t.c.eps;
    setNodingWeightsForTest(false);
    const Status s0 = node(in.data(), in.size(), opt, off);
    setNodingWeightsForTest(true);
    const Status s1 = node(in.data(), in.size(), opt, on);
    if (!CHECK_MSG(s0 == Status::Ok && s1 == Status::Ok, label + ": node() not Ok"))
        return;
    ++g_tie.cases;
    // The G3 checks on the weighted run as well.
    try {
        checkRun(on, label, false);
    } catch (const std::exception& e) {
        CHECK_MSG(false, label + ": oracle exception: " + e.what());
    }
    if (g_trace) {
        std::printf("TRACE %s: checkRun %.3f s\n", label.c_str(), since(tt));
        std::fflush(stdout);
    }
    const bool tie = isTie(off, t.X);
    GUARANTEE("N3.8b G4w cases that are not tie cases", tie ? 0.0 : 1.0, 0.0);
    if (!tie) {
        CHECK_MSG(false, label + ": N3.8b not a tie case");
        return;
    }
    ++g_tie.ties;
    const bool weighted = on.stats.weightedVertices > 0;
    if (weighted)
        ++g_tie.tiesWeighted;
    GUARANTEE("N3.8 G4w tie cases without a weight j_v > 0", weighted ? 0.0 : 1.0, 0.0);
    if (!weighted)
        CHECK_MSG(false, label + ": N3.8 a tie case without a weight");
    const PlanarityResult r = planarity(on, true, 1L << 30);
    g_tie.pairs += r.pairs;
    if (!CHECK_MSG(r.built, label + ": N3.8 the oracle cannot read the drawings"))
        return;
    g_tie.meetingsOn += r.meetings + r.sharedJoints;
    GUARANTEE("N3.8 G4w tie cases: meetings and shared joints with the weights", static_cast<double>(r.meetings + r.sharedJoints), 0.0);
    if (r.meetings + r.sharedJoints)
        CHECK_MSG(false, label + ": N3.8 drawings meet with the weights: " + std::to_string(r.meetings) + " meetings, " +
                             std::to_string(r.sharedJoints) + " shared joints");
    if (g_trace) {
        std::printf("TRACE %s: planarity on %.3f s, %ld prims %ld pairs\n", label.c_str(), since(tt), r.prims, r.pairs);
        std::fflush(stdout);
    }
    const PlanarityResult m = planarity(off, true, 1L << 30);
    const bool detected = m.built && (m.meetings + m.sharedJoints) > 0;
    if (detected)
        ++g_tie.detectedOff;
    else
        ++g_tie.missedOff;
    GUARANTEE("N3.9 G4w mutation: tie cases without a meeting when the weights are disabled", detected ? 0.0 : 1.0, 0.0);
    if (!detected)
        CHECK_MSG(false, label + ": N3.9 the mutation (weights disabled) is not seen");
}

// Whether variant t is a tie case in orientation orient (node() with the weights disabled).
bool tieCase(const TieCase& t0, int orient)
{
    static Workspace off;
    const Case c = corpus::transformedCase(t0.c, orient, 0);
    const std::vector<camclip::detail::NodingPath> in = corpus::inputsOf(c);
    NodingOptions opt;
    opt.eps = c.eps;
    setNodingWeightsForTest(false);
    const Status st = node(in.data(), in.size(), opt, off);
    setNodingWeightsForTest(true);
    return st == Status::Ok && isTie(off, orient8(t0.X, orient));
}

// ---- N3.3 on arcs across a bisector twice.

Path segment2(Point a, Point b)
{
    Path p;
    p.closed = false;
    camclip::Vertex u, w;
    u.p = a;
    w.p = b;
    p.v.push_back(u);
    p.v.push_back(w);
    return p;
}

// Two vertices v = (0, vy) and u = (ux, uy) (the ends of two vertical segments going away from
// each other) and a circle of radius 1 to 9/8 eps below them whose upper half crosses the power
// bisector of v and u twice inside D(v, rho): an interval of the arc whose two ends are the two
// roots of that bisector, whose sign there only the rule of the head of cells.cpp decides
// (u.x != v.x, and u.x = v.x when ux = 0), in all 8 orientations, every walk against the oracle's.
// N3.3c: such decisions made, per branch of the rule (>= 1 each: the cases reach the rule).
void bisectorTwice()
{
    const long long before[2] = {g_totals.twoRoots[0], g_totals.twoRoots[1]};
    for (const double ux : {0.0, 0.0625, -0.125, -0.25})
        for (const double vy : {-0.25, -0.1875})
            for (const double uy : {0.5, 0.4375})
                for (const double cx : {0.0, 0.125})
                    for (const double cy : {-0.75, -0.6875})
                        for (const double rad : {1.0, 1.0625}) {
                            Case c;
                            c.eps = 1.0;
                            c.open1.push_back(segment2(P(0, vy), P(0, -3)));
                            c.open1.push_back(segment2(P(ux, uy), P(ux, 3)));
                            c.ch0.push_back(camclip::test::genCircle(P(cx, cy), rad));
                            for (int o = 0; o < 8; ++o) {
                                char label[160];
                                std::snprintf(label, sizeof label, "arc across a bisector twice: u (%g, %g), v (0, %g), circle (%g, %g) r %g, orientation %d",
                                              ux, uy, vy, cx, cy, rad, o);
                                runOne(corpus::transformedCase(c, o, 0), label, false, true, 1u << 20);
                            }
                        }
    for (int b = 0; b < 2; ++b)
        GUARANTEE_AT_LEAST(b == 0 ? "N3.3c arcs across a bisector twice: signs decided by u.x - v.x"
                                  : "N3.3c arcs across a bisector twice: signs decided by u.y - v.y (u.x = v.x)",
                           static_cast<double>(g_totals.twoRoots[b] - before[b]), 1.0);
    std::printf("arcs across a bisector twice: 1024 cases, signs by the two-root rule %lld (u.x != v.x), %lld (u.x = v.x)\n",
                g_totals.twoRoots[0] - before[0], g_totals.twoRoots[1] - before[1]);
}

} // namespace

int main(int argc, char** argv)
{
    const camclip::test::Args args = camclip::test::parseArgs(argc, argv, 5, 200);
    enum class Mode { All, Short, Long } mode = Mode::All;
    if (argc > 3)
        mode = std::strcmp(argv[3], "short") == 0 ? Mode::Short : (std::strcmp(argv[3], "long") == 0 ? Mode::Long : Mode::All);
    // [part/parts]: the work items of the run (the tie cases, the catalogue cases, the named and the
    // random cases, numbered in the order below) split by index, item i in part i % parts; the
    // parts together are the whole run, every case drawn as without the split (t_cells_long
    // in parts, as t_moves_long and t_label_long).
    long part = 0, parts = 1;
    if (argc > 4 && std::sscanf(argv[4], "%ld/%ld", &part, &parts) != 2) {
        part = 0;
        parts = 1;
    }
    if (parts < 1 || part < 0 || part >= parts) {
        part = 0;
        parts = 1;
    }
    long item = -1;
    auto mine = [&]() { return ++item % parts == part; };
    const auto t0 = std::chrono::steady_clock::now();
    g_trace = std::getenv("T_CELLS_TRACE") != nullptr;
    // Gate G3 is about steps 7 to 11 and 14: no moves (gate G6, t_moves, checks them).
    camclip::detail::setNodingMovesForTest(false);

    // G4w first: the base configuration in every orientation, then the variants.
    if (mode != Mode::Long) {
        const TieCase base = baseTie();
        for (int o = 0; o < 8; ++o)
            if (mine())
                runTie(base, o, "bisector tie, orientation " + std::to_string(o));
        corpus::Rng rng(20261201);
        // Each variant is drawn until it is a tie case in its orientation (a draw can miss: another
        // vertex nearer to X than Z and Y, say); at most 64 draws, then N3.8b fails.
        for (long i = 0; i < 1000; ++i) {
            const int o = static_cast<int>(i % 8);
            TieCase t = variantTie(rng, i);
            for (int k = 1; k < 64 && !tieCase(t, o); ++k) {
                ++g_tie.redrawn;
                t = variantTie(rng, i);
            }
            if (mine())
                runTie(t, o, t.c.name + ", orientation " + std::to_string(o));
        }
        std::printf("G4w: %ld cases, %ld tie cases (%ld with a weight), %ld draws redrawn (not ties), meetings with weights %ld, "
                    "mutation seen in %ld, missed in %ld; %lld primitive pairs\n",
                    g_tie.cases, g_tie.ties, g_tie.tiesWeighted, g_tie.redrawn, g_tie.meetingsOn, g_tie.detectedOff, g_tie.missedOff,
                    g_tie.pairs);
    }

    std::printf("  G4w: %.1f s\n", std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
    if (mode != Mode::Long && mine())
        bisectorTwice();
    std::printf("  N3.3c: %.1f s\n", std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());

    // The catalogue: every orientation; the large cases in orientations 0 and 1.
    const std::vector<Case> cat = corpus::catalogue(mode != Mode::Short);
    for (const Case& c0 : cat) {
        const bool large = largeCase(c0.name);
        const bool pencil100 = c0.name.find("pencil 100 ") != std::string::npos;
        if ((mode == Mode::Short && large) || (mode == Mode::Long && !large))
            continue;
        if (!mine())
            continue;
        const auto tc = std::chrono::steady_clock::now();
        for (int o = 0; o < (large || mode == Mode::Short ? 2 : 8); ++o) {
            const Case c = corpus::transformedCase(c0, o, 0);
            // The oracle on every orientation in the gate (All), on orientation 0 in the default
            // suite but for the pencils of 100 lines (20 s a run; in t_cells_long); the large
            // cases with a sample of 12 walks.
            runOne(c, c0.name + ", orientation " + std::to_string(o), o == 0 && !large,
                   mode != Mode::Short || (o == 0 && !pencil100), large ? 12 : 60);
        }
        if (large)
            std::printf("  %s: %.1f s\n", c0.name.c_str(), std::chrono::duration<double>(std::chrono::steady_clock::now() - tc).count());
    }

    std::printf("  the catalogue: %.1f s\n", std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
    if (mode != Mode::Long) {
        const std::pair<std::uint64_t, long> named[] = {{31337, 29278}, {77, 429518}, {123, 50658}, {77, 40748}};
        for (const auto& nm : named) {
            const Case base = corpus::randomCase(nm.first, nm.second);
            for (int o = 0; o < (mode == Mode::Short ? 1 : 8); ++o) {
                if (!mine())
                    continue;
                char label[96];
                std::snprintf(label, sizeof label, "F8 seed %llu #%ld, orientation %d", static_cast<unsigned long long>(nm.first), nm.second, o);
                runOne(corpus::transformedCase(base, o, 0), label, o == 0);
            }
        }
        std::printf("  the named F8 cases: %.1f s\n", std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
        const std::uint64_t seeds[] = {5, 2027, 31337, 77, 123};
        for (const std::uint64_t seed : seeds) {
            for (long i = 0; i < args.count; ++i) {
                if (!mine())
                    continue;
                const Case base = corpus::randomCase(seed, i);
                char label[96];
                std::snprintf(label, sizeof label, "seed %llu #%ld (%s), orientation %ld", static_cast<unsigned long long>(seed), i,
                              base.name.c_str(), i % 8);
                runOne(corpus::transformedCase(base, static_cast<int>(i % 8), 0), label, i % 16 == 0);
            }
        }
    }

    std::printf("cases %ld: vertices %lld, sub-edges %lld, live %lld, visits %lld, weighted vertices %lld (largest j %lld), "
                "oracle P* points %lld, walks checked %ld, planarity on %ld cases (%lld primitive pairs); node() %.2f s, "
                "planarity oracle %.1f s, all %.1f s\n",
                g_totals.cases, g_totals.vertices, g_totals.edges, g_totals.live, g_totals.visits, g_totals.weighted, g_totals.maxWeight,
                g_totals.starPoints, g_totals.walksChecked, g_totals.planarityCases, g_totals.primPairs, g_totals.seconds,
                g_totals.oracleSeconds, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
    const XFamilyStats* st = xKernelStats();
    for (int f = 0; f < static_cast<int>(XFamily::Count); ++f) {
        const long long all = st[f].stage0 + st[f].stage1 + st[f].exact;
        if (all > 0)
            std::printf("  X%d: %lld decisions, stage 0 %.1f %%, stage 1 %.1f %%, exact %.2f %%\n", f + 1, all,
                        100.0 * static_cast<double>(st[f].stage0) / static_cast<double>(all),
                        100.0 * static_cast<double>(st[f].stage1) / static_cast<double>(all),
                        100.0 * static_cast<double>(st[f].exact) / static_cast<double>(all));
    }
    return camclip::test::finish();
}
