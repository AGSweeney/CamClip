// CamClip v1. SPDX-License-Identifier: MIT
//
// Gate G2 of the noding method:
// the curve classes, the struts and the exact crossing pass of construct (arr/noding.h),
// on the corpus of the noding gates (noding_corpus.h: the catalogue in every orientation,
// the random sets F0 to F9 of seeds 5, 2027, 31337, 77 and 123, the verifier's F8 cases in every
// orientation; the 1,000-line pencils, the fifty tangent circles and the hundred concentric
// circles in the mode "long").
//
// The oracle is the exact one of gate G1 (planarity_oracle.h, namespace xo: rationals and
// Q(sqrt r1, ..., sqrt rk) with exact signs); it shares no code with the kernel. It takes the
// segments from the normalised input (the struts from construct(), whose rules it checks
// separately), and finds their common points itself: two lines met by Cramer's rule, a line and
// a circle along the line, two circles from c1 + a d +- h perp(d). Pairs of segments come from
// boxes that hold them (the chord's box grown by the sagitta and by eps, in long double, far
// above its error), or all pairs under 400 segments: no pair that meets is skipped.
//
//   N2.1   P1: every point of P* by the oracle (every input point, every strut
//          end, every x-extreme inside an arc, every common point of two segments of different
//          curves on both), its distance from the nearest vertex, in eps (decided exactly
//          against the bound)                                       <= 1/2 + 1/45
//   N2.2   every entry of the code's P* (Workspace::xstar) from the vertex it was welded to, in
//          eps (exact)                                               <= 1/2 + 1/45
//   N2.3   R1: two vertices, their smallest distance in eps (exact: > 1/2)   >= 1/2
//   N2.4   classes: a segment whose exact curve is not its class's, and two segments of one
//          curve in different classes that share more than an end   0
//   N2.5   pieces: an input segment of construct() that is not the normalised input's, a piece
//          end off its half or off an owner, a segment that is not the chain of the pieces it
//          owns from its start to its end                            0
//   N2.6   crossing struts (S-b): the strut and the curve of its target not meeting exactly once,
//          or not on the target, or its ends not on opposite sides    0
//   N2.6b  the exact construction check of a crossing strut failed (NodingStats::strutFailures)  0
//   N2.6c  a crossing strut [p, E]: |E - p| - dist(p, S), in eps     <= 1/4
//   N2.7   struts: the rules S-a and S-b by brute force against the struts made (pairs of input
//          points, and (point, segment) for crossing struts): differences   0
//   N2.8   determinism and scale: the tree and all pairs, a second run in a used
//          workspace, and the input scaled by 2^k inside the domain give the same vertices
//          (scaled, bit for bit), classes, pieces, struts and P*: differences   0
//
// Arguments: [seed] [random cases per seed] [short | long]. The seed is not used (the seeds of
// the corpus are fixed); short leaves out the large catalogue cases, long runs only them.

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <exception>
#include <iterator>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include "arr/noding.h"
#include "arr/workspace.h"
#include "check.h"
#include "noding_corpus.h"
#include "noding_oracle.h"
#include "planarity_oracle.h"

using namespace camclip;
using namespace camclip::detail;
using corpus::Case;
using xo::QS;
using xo::Rat;

namespace {

using namespace noracle;

// ---- The checks of one construction.

const long double kP1 = 0.5L + 1.0L / 45.0L;      // 1/2 + 1/45 = 47/90

struct Ctx {
    std::string label;
    const Workspace* ws = nullptr;
    double eps = 0.0;
    Rat eps2;               // eps^2
    VertexGrid grid;
    long failuresP1 = 0;
};

// |X - v| <= 47/90 eps, exactly.
bool withinP1(const Ctx& c, const OP& X, std::int32_t v)
{
    const Point p = c.ws->arr.vertex[static_cast<std::size_t>(v)].p;
    const Rat bound = ri(47 * 47) / ri(90 * 90) * c.eps2;
    return sg(sq(X.x - qd(p.x)) + sq(X.y - qd(p.y)) - qr(bound)) <= 0;
}

void noteFail(const Ctx& c, const std::string& what)
{
    CHECK_MSG(false, c.label + ": " + what);
}

// N2.1: the point within 47/90 of some vertex.
void checkP1(Ctx& c, const OP& X, const char* what)
{
    std::vector<std::pair<long double, std::int32_t>> near;
    c.grid.near(ax(X), ay(X), near);
    bool ok = false;
    for (const auto& n : near) {
        if (n.first > kP1 + 1e-6L)
            break;
        if (withinP1(c, X, n.second)) {
            ok = true;
            break;
        }
    }
    const double d = near.empty() ? 1e9 : static_cast<double>(near.front().first);
    GUARANTEE("N2.1 a point of P* (oracle) from its nearest vertex, eps", ok ? std::min(d, 47.0 / 90.0) : std::max(d, 0.6), 47.0 / 90.0);
    if (!ok) {
        ++c.failuresP1;
        char buf[200];
        std::snprintf(buf, sizeof buf, "N2.1 %s at (%.17g, %.17g) is %.6Lg eps from every vertex", what,
                      static_cast<double>(ax(X)), static_cast<double>(ay(X)), near.empty() ? 1e9L : near.front().first);
        noteFail(c, buf);
    }
}


// N2.7: the struts by brute force (noding_oracle.h).
void checkStrutRules(Ctx& c, const std::vector<Point>& pts, const std::vector<OSeg>& in)
{
    const long diff = strutRuleDifferences(*c.ws, c.eps, pts, in);
    // The input segments of the code are the oracle's, in order (their indices are the targets).
    GUARANTEE("N2.7 struts: differences from the rules S-a and S-b by brute force", static_cast<double>(diff), 0.0);
    if (diff != 0)
        noteFail(c, "N2.7 struts differ from the rules: " + std::to_string(diff));
}

void checkConstruction(const Workspace& ws, const std::string& label)
{
    Ctx c;
    c.label = label;
    c.ws = &ws;
    c.eps = ws.stats.eps;
    c.eps2 = ro(c.eps) * ro(c.eps);
    c.grid.build(ws.arr.vertex, c.eps);
    const double eps = c.eps;

    // ---- The input as the oracle reads it; N2.5 (a): construct()'s input segments are these.
    std::vector<Point> pts;
    std::vector<XSeg> inSegs;
    oracleInput(ws, pts, inSegs);
    {
        long bad = 0;
        if (static_cast<std::size_t>(ws.xinputSegs) != inSegs.size()) {
            bad = 1 + static_cast<long>(inSegs.size());
        } else {
            for (std::size_t i = 0; i < inSegs.size(); ++i) {
                const XSeg& a = inSegs[i];
                const XSeg& b = ws.xseg[i];
                if (a.a.x != b.a.x || a.a.y != b.a.y || a.b.x != b.b.x || a.b.y != b.b.y || a.bulge != b.bulge ||
                    a.path != b.path || a.seg != b.seg)
                    ++bad;
            }
        }
        GUARANTEE("N2.5 pieces: input segments, ends off half or owner, broken chains", static_cast<double>(bad), 0.0);
        if (bad)
            noteFail(c, "N2.5 the input segments of construct() are not the normalised input's");
    }

    // All segments: the input's, then the struts (from the code; N2.6, N2.7 check them).
    std::vector<OSeg> seg;
    for (const XSeg& s : ws.xseg)
        seg.push_back(oseg(s.a, s.b, s.bulge, eps));
    std::vector<OSeg> inOnly(seg.begin(), seg.begin() + static_cast<std::ptrdiff_t>(std::min<std::size_t>(seg.size(), static_cast<std::size_t>(ws.xinputSegs))));

    // ---- N2.3: R1.
    {
        double least = 1e9;
        long bad = 0;
        std::vector<std::pair<long double, std::int32_t>> near;
        for (std::size_t i = 0; i < ws.arr.vertex.size(); ++i) {
            const Point p = ws.arr.vertex[i].p;
            c.grid.near(p.x, p.y, near);
            for (const auto& n : near) {
                if (n.second == static_cast<std::int32_t>(i))
                    continue;
                least = std::min(least, static_cast<double>(n.first));
                if (n.first < 0.6L) {
                    const Point q = ws.arr.vertex[static_cast<std::size_t>(n.second)].p;
                    const Rat dx = ro(p.x) - ro(q.x), dy = ro(p.y) - ro(q.y);
                    if (sg(dx * dx + dy * dy - c.eps2 / ri(4)) <= 0)
                        ++bad;
                }
            }
        }
        GUARANTEE_AT_LEAST("N2.3 R1: two vertices, their distance in eps (exact: > 1/2)", bad ? 0.0 : std::max(least, 0.5000001), 0.5);
        if (bad)
            noteFail(c, "N2.3 two vertices within eps / 2");
    }

    // ---- N2.1: P* by the oracle.
    for (const Point& p : pts)
        checkP1(c, op(p), "input point");
    for (const XStrut& t : ws.xstrut)
        checkP1(c, op(t.q), "strut end");
    for (const OSeg& s : seg) {
        if (!s.circle)
            continue;
        const QS r = xo::qsRoot(s.r2);
        for (int side = -1; side <= 1; side += 2) {
            const OP X{side < 0 ? qr(s.Cx) - r : qr(s.Cx) + r, qr(s.Cy)};
            if (onSeg(s, X, true))
                checkP1(c, X, "x-extreme");
        }
    }
    const auto pairs = candidatePairs(seg);
    std::vector<OP> mp;
    long sameCurveSplit = 0;
    for (const auto& pr : pairs) {
        const OSeg& A = seg[static_cast<std::size_t>(pr.first)];
        const OSeg& B = seg[static_cast<std::size_t>(pr.second)];
        if (!boxesMeet(A, B))
            continue;
        const int n = oMeet(A, B, mp);
        if (n < 0) {
            // N2.4 (b): one curve in two classes: they may share ends only.
            const XSeg& sa = ws.xseg[static_cast<std::size_t>(pr.first)];
            const XSeg& sb = ws.xseg[static_cast<std::size_t>(pr.second)];
            if (sa.cls != sb.cls) {
                // More than an end in common: an end of one strictly inside the other, or the same
                // two ends and the same point set (for two arcs: the same way round the circle).
                const bool sameEnds = (A.a.x == B.a.x && A.a.y == B.a.y && A.b.x == B.b.x && A.b.y == B.b.y) ||
                                      (A.a.x == B.b.x && A.a.y == B.b.y && A.b.x == B.a.x && A.b.y == B.a.y);
                bool overlap = onSeg(A, op(B.a), true) || onSeg(A, op(B.b), true) || onSeg(B, op(A.a), true) ||
                               onSeg(B, op(A.b), true);
                if (!overlap && sameEnds) {
                    const bool sameDir = A.a.x == B.a.x && A.a.y == B.a.y;
                    overlap = !A.circle || (sameDir ? (A.bulge > 0) == (B.bulge > 0) : (A.bulge > 0) != (B.bulge > 0));
                }
                if (overlap)
                    ++sameCurveSplit;
            }
            continue;
        }
        for (const OP& X : mp)
            if (onSeg(A, X) && onSeg(B, X))
                checkP1(c, X, "common point");
    }

    // ---- N2.2: the code's P*.
    for (const XStar& s : ws.xstar) {
        OP X;
        const XPoint xp = xStarPoint(ws, s);
        double d = 1e9;
        bool ok = oPoint(xp, eps, X) && s.vertex >= 0;
        if (ok) {
            const Point v = ws.arr.vertex[static_cast<std::size_t>(s.vertex)].p;
            const long double dx = (ax(X) - v.x) / eps, dy = (ay(X) - v.y) / eps;
            d = static_cast<double>(std::sqrt(dx * dx + dy * dy));
            ok = withinP1(c, X, s.vertex);
        }
        GUARANTEE("N2.2 an entry of P* (code) from its vertex, eps", ok ? std::min(d, 47.0 / 90.0) : std::max(d, 0.6), 47.0 / 90.0);
        if (!ok)
            noteFail(c, "N2.2 an entry of P* is not within 47/90 eps of its vertex");
    }

    // ---- N2.4 (a): every segment has its class's curve.
    long classBad = sameCurveSplit;
    for (const XClass& k : ws.xclass) {
        const OSeg K = oseg(k.curve.a, k.curve.b, k.curve.bulge, eps);
        for (std::int32_t i = 0; i < k.segs; ++i) {
            const std::int32_t si = ws.xclassSeg[static_cast<std::size_t>(k.firstSeg + i)];
            if (!sameCurveO(K, seg[static_cast<std::size_t>(si)]))
                ++classBad;
        }
    }
    GUARANTEE("N2.4 classes: wrong curve, or one curve split with an overlap", static_cast<double>(classBad), 0.0);
    if (classBad)
        noteFail(c, "N2.4 classes wrong: " + std::to_string(classBad));

    // ---- N2.5 (b), (c): pieces.
    {
        long bad = 0;
        std::vector<std::vector<std::pair<std::int32_t, std::int8_t>>> owned(ws.xseg.size());
        std::vector<OP> ps(ws.xpiece.size()), pe(ws.xpiece.size());
        for (std::size_t p = 0; p < ws.xpiece.size(); ++p) {
            const XPieceRec& P = ws.xpiece[p];
            if (!oPoint(P.x.s, eps, ps[p]) || !oPoint(P.x.e, eps, pe[p])) {
                ++bad;
                continue;
            }
            const OSeg K = oseg(P.x.curve.a, P.x.curve.b, P.x.curve.bulge, eps);
            if (K.circle) {
                if (P.x.half == 0 || sg(ps[p].y - qr(K.Cy)) * P.x.half < 0 || sg(pe[p].y - qr(K.Cy)) * P.x.half < 0)
                    ++bad;
            } else if (P.x.half != 0) {
                ++bad;
            }
            if (equalOP(ps[p], pe[p]))
                ++bad;
            for (std::int32_t o = 0; o < P.owners; ++o) {
                const XOwnerRef& r = ws.xowner[static_cast<std::size_t>(P.firstOwner + o)];
                const OSeg& S = seg[static_cast<std::size_t>(r.seg)];
                if (!onSeg(S, ps[p]) || !onSeg(S, pe[p]))
                    ++bad;
                owned[static_cast<std::size_t>(r.seg)].emplace_back(static_cast<std::int32_t>(p), r.dir);
            }
        }
        // Every segment: the chain of its pieces from a to b, in the direction of each.
        for (std::size_t s = 0; s < ws.xseg.size() && bad == 0; ++s) {
            auto& list = owned[s];
            OP cur = op(ws.xseg[s].a);
            const OP end = op(ws.xseg[s].b);
            std::vector<bool> used(list.size(), false);
            std::size_t done = 0;
            while (done < list.size()) {
                bool found = false;
                for (std::size_t k = 0; k < list.size() && !found; ++k) {
                    if (used[k])
                        continue;
                    const std::size_t p = static_cast<std::size_t>(list[k].first);
                    const OP& from = list[k].second > 0 ? ps[p] : pe[p];
                    const OP& to = list[k].second > 0 ? pe[p] : ps[p];
                    if (equalOP(from, cur)) {
                        used[k] = true;
                        cur = to;
                        found = true;
                    }
                }
                if (!found)
                    break;
                ++done;
            }
            if (done != list.size() || list.empty() || !equalOP(cur, end))
                ++bad;
        }
        GUARANTEE("N2.5 pieces: input segments, ends off half or owner, broken chains", static_cast<double>(bad), 0.0);
        if (bad)
            noteFail(c, "N2.5 pieces wrong: " + std::to_string(bad));
    }

    // ---- N2.6: crossing struts.
    {
        long bad = 0;
        for (const XStrut& t : ws.xstrut) {
            if (t.rule != StrutCross)
                continue;
            const OSeg T = oseg(t.p, t.q, 0.0, eps);
            const OSeg& S = seg[static_cast<std::size_t>(t.target)];
            const int n = oMeet(T, S, mp);
            int on = 0;
            const OP* X = nullptr;
            for (const OP& m : mp)
                if (onSeg(T, m)) {
                    ++on;
                    X = &m;
                }
            if (n < 0 || on != 1 || !onSeg(S, *X))
                ++bad;
            auto side = [&S](Point p) {
                const OP P = op(p);
                if (S.circle)
                    return sg(sq(P.x - qr(S.Cx)) + sq(P.y - qr(S.Cy)) - qr(S.r2));
                return sg(qr(S.Tx) * (P.y - qr(S.Py)) - qr(S.Ty) * (P.x - qr(S.Px)));
            };
            const int s1 = side(t.p), s2 = side(t.q);
            if (s1 == 0 || s1 != -s2)
                ++bad;
            // |E - p| - dist(p, S), in eps.
            const long double px = t.p.x, py = t.p.y;
            long double dist;
            if (S.circle) {
                const long double cx = xo::approx(S.Cx), cy = xo::approx(S.Cy), r = std::sqrt(xo::approx(S.r2));
                dist = std::fabs(std::sqrt((px - cx) * (px - cx) + (py - cy) * (py - cy)) - r);
            } else {
                const long double tx = static_cast<long double>(S.b.x) - S.a.x, ty = static_cast<long double>(S.b.y) - S.a.y;
                dist = std::fabs(tx * (py - S.a.y) - ty * (px - S.a.x)) / std::sqrt(tx * tx + ty * ty);
            }
            const long double len = std::sqrt((t.q.x - px) * (t.q.x - px) + (t.q.y - py) * (t.q.y - py));
            GUARANTEE("N2.6c a crossing strut: |E - p| - dist(p, S), eps", static_cast<double>((len - dist) / eps), 0.25);
        }
        GUARANTEE("N2.6 crossing struts: not crossing their target once, on it", static_cast<double>(bad), 0.0);
        if (bad)
            noteFail(c, "N2.6 crossing struts wrong: " + std::to_string(bad));
        GUARANTEE("N2.6b the exact check of a crossing strut failed", static_cast<double>(ws.stats.strutFailures), 0.0);
    }

    // ---- N2.7: the strut rules.
    checkStrutRules(c, pts, inOnly);
}

// ---- N2.8: two constructions, the second of the input scaled by 2^k.

long differences(const Workspace& a, const Workspace& b, int k)
{
    long d = 0;
    if (a.arr.vertex.size() != b.arr.vertex.size())
        return 1000000;
    for (std::size_t i = 0; i < a.arr.vertex.size(); ++i) {
        const detail::Vertex& u = a.arr.vertex[i];
        const detail::Vertex& v = b.arr.vertex[i];
        if (std::ldexp(u.p.x, k) != v.p.x || std::ldexp(u.p.y, k) != v.p.y || u.cls != v.cls || u.orig != v.orig)
            ++d;
    }
    if (a.xclass.size() != b.xclass.size() || a.xpiece.size() != b.xpiece.size() || a.xstrut.size() != b.xstrut.size() ||
        a.xstar.size() != b.xstar.size() || a.xseg.size() != b.xseg.size())
        return d + 1000;
    for (std::size_t i = 0; i < a.xpiece.size(); ++i) {
        const XPieceRec& p = a.xpiece[i];
        const XPieceRec& q = b.xpiece[i];
        if (p.cls != q.cls || p.v0 != q.v0 || p.v1 != q.v1 || p.owners != q.owners || p.x.half != q.x.half)
            ++d;
    }
    for (std::size_t i = 0; i < a.xstar.size(); ++i) {
        const XStar& p = a.xstar[i];
        const XStar& q = b.xstar[i];
        if (p.a != q.a || p.b != q.b || p.index != q.index || p.vertex != q.vertex)
            ++d;
    }
    for (std::size_t i = 0; i < a.xstrut.size(); ++i) {
        const XStrut& p = a.xstrut[i];
        const XStrut& q = b.xstrut[i];
        if (p.rule != q.rule || p.from != q.from || p.to != q.to || p.target != q.target ||
            std::ldexp(p.q.x, k) != q.q.x || std::ldexp(p.q.y, k) != q.q.y)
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
    return construct(in.data(), in.size(), opt, ws);
}

struct Totals {
    long cases = 0;
    long long vertices = 0, crossings = 0, struts[3] = {0, 0, 0}, pieces = 0, classes = 0, star = 0;
    double seconds = 0.0;
};
Totals g_totals;

// One case: construct, check, and the comparisons of N2.8 where asked.
void runOne(const Case& c, const std::string& label, bool compare)
{
    static Workspace ws, other;
    const auto t0 = std::chrono::steady_clock::now();
    const Status st = runCase(c, ws);
    g_totals.seconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    if (!corpus::caseInDomain(c)) {
        CHECK_MSG(st == Status::InvalidInput, label + ": outside the domain, not refused");
        return;
    }
    if (!CHECK_MSG(st == Status::Ok, label + ": construct() not Ok"))
        return;
    ++g_totals.cases;
    g_totals.vertices += static_cast<long long>(ws.arr.vertex.size());
    g_totals.crossings += ws.stats.xCrossings;
    g_totals.struts[0] += ws.stats.strutPoints;
    g_totals.struts[1] += ws.stats.strutEnds;
    g_totals.struts[2] += ws.stats.strutCrossings;
    g_totals.pieces += ws.stats.xPieces;
    g_totals.classes += ws.stats.xClasses;
    g_totals.star += ws.stats.xStar;
    try {
        checkConstruction(ws, label);
    } catch (const std::exception& e) {
        CHECK_MSG(false, label + ": oracle exception: " + e.what());
    }
    if (!compare)
        return;
    // The tree against all pairs, and a second run in a used workspace.
    runCase(c, other, 1 << 30);
    long d = differences(ws, other, 0);
    runCase(c, other, 0);
    d += differences(ws, other, 0);
    GUARANTEE("N2.8 tree, all pairs, second run, scaled by 2^k: differences", static_cast<double>(d), 0.0);
    if (d)
        CHECK_MSG(false, label + ": N2.8 the tree, all pairs or a second run differ");
    const int scales[] = {-250, -200, -60, 60, 200, 250};
    for (const int k : scales) {
        const Case s = corpus::transformedCase(c, 0, k);
        if (!corpus::caseInDomain(s))
            continue;
        if (!CHECK_MSG(runCase(s, other) == Status::Ok, label + ": scaled, not Ok"))
            continue;
        const long e = differences(ws, other, k);
        GUARANTEE("N2.8 tree, all pairs, second run, scaled by 2^k: differences", static_cast<double>(e), 0.0);
        if (e)
            CHECK_MSG(false, label + ": N2.8 scaled by 2^" + std::to_string(k) + " differs: " + std::to_string(e));
    }
}

bool largeCase(const std::string& name)
{
    return name.rfind("pencil 1000", 0) == 0 || name.rfind("closed pencil 1000", 0) == 0 ||
           name == "1000 diagonal lines" || name == "tangent circle family 50" || name == "concentric circle family 100";
}

} // namespace

int main(int argc, char** argv)
{
    const camclip::test::Args args = camclip::test::parseArgs(argc, argv, 5, 200);
    enum class Mode { All, Short, Long } mode = Mode::All;
    if (argc > 3)
        mode = std::strcmp(argv[3], "short") == 0 ? Mode::Short : (std::strcmp(argv[3], "long") == 0 ? Mode::Long : Mode::All);
    // [part/parts]: the work items of the run (the catalogue cases, the named F8 cases, the random
    // cases, numbered in the order below) split by index, item i in part i % parts; the parts
    // together are the whole run, every case drawn and checked as without the split
    // (t_construct_long in eight parts, as t_cells_long).
    long part = 0, parts = 1;
    if (argc > 4 && (std::sscanf(argv[4], "%ld/%ld", &part, &parts) != 2 || parts < 1 || part < 0 || part >= parts)) {
        std::printf("usage: %s seed count [all|short|long] [part/parts (0 <= part < parts)]\n", argv[0]);
        return 2;
    }
    if (parts > 1)
        std::printf("part %ld of %ld\n", part, parts);
    long item = -1;
    auto mine = [&]() { return ++item % parts == part; };
    const auto t0 = std::chrono::steady_clock::now();

    // The catalogue: every orientation; the large cases in orientations 0 and 1.
    const std::vector<Case> cat = corpus::catalogue(mode != Mode::Short);
    for (const Case& c0 : cat) {
        const bool large = largeCase(c0.name);
        if ((mode == Mode::Short && large) || (mode == Mode::Long && !large))
            continue;
        if (!mine())
            continue;
        const auto tc = std::chrono::steady_clock::now();
        for (int o = 0; o < (large ? 2 : 8); ++o) {
            const Case c = corpus::transformedCase(c0, o, 0);
            runOne(c, c0.name + ", orientation " + std::to_string(o), o == 0 && !large);
        }
        if (large)
            std::printf("  %s: %.1f s\n", c0.name.c_str(), std::chrono::duration<double>(std::chrono::steady_clock::now() - tc).count());
    }

    if (mode != Mode::Long) {
        // The verifier's F8 cases in every orientation (where the method falls
        // back, and the arc copies 7e-10 eps apart).
        const std::pair<std::uint64_t, long> named[] = {{31337, 29278}, {77, 429518}, {123, 50658}, {77, 40748}};
        for (const auto& nm : named) {
            if (!mine())
                continue;
            const Case base = corpus::randomCase(nm.first, nm.second);
            for (int o = 0; o < 8; ++o) {
                char label[96];
                std::snprintf(label, sizeof label, "F8 seed %llu #%ld, orientation %d", static_cast<unsigned long long>(nm.first), nm.second, o);
                runOne(corpus::transformedCase(base, o, 0), label, o == 0);
            }
        }
        // The random sets, each case in orientation index % 8.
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

    std::printf("cases %ld: vertices %lld, classes %lld, pieces %lld, crossings %lld, P* %lld, struts S-a %lld, "
                "S-b end %lld, S-b crossing %lld; construct() %.2f s, all %.1f s\n",
                g_totals.cases, g_totals.vertices, g_totals.classes, g_totals.pieces, g_totals.crossings, g_totals.star,
                g_totals.struts[0], g_totals.struts[1], g_totals.struts[2], g_totals.seconds,
                std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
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
