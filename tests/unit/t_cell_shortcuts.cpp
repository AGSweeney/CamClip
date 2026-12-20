// CamClip v1. SPDX-License-Identifier: MIT
//
// The fast paths of noding (setNodingFastPathsForTest: the walks of a piece whose two ends lie
// in two cells, the ends of an arc piece also at its circle's x-extremes), the shortcuts of the
// cell walks (cells.cpp, setCellShortcutsForTest), the bound by the
// second common point of two arcs with a common end (pieces.cpp, setSharedEndMeetBoundForTest),
// the bound by the sweep of an arc at its corner with a line (setSharedEndCornerBoundForTest)
// and the identities of X7 (exact.cpp, setKernelIdentityShortcutsForTest): every order the first
// and the last take without the stages of X7 is the order X7 gives, and every pair the second
// finds apart has no other common point, so node() must give the same arrangement with
// them on and off, bit for bit. Each case runs node() (its moves on, as the library runs
// it) twice in two workspaces, shortcuts on and off, and compares
//
//   S1  the status, the kernel errors and the walk defects of both runs       differences 0
//   S2  the vertices (points, classes, origins, weights j_v), the walks (every visit's piece,
//       vertex and the references of its ends), the sub-edges (ends, curve, piece, owner list
//       head, dw, flags, references and key), the owners (every field of the tag, the list
//       links, channel, direction, role) and the rotation system, field by field
//                                                                             differences 0
//
// node() works in a frame local to its input, so the translated cases change eps relative to
// the coordinates but not the size of the local coordinates the fast paths compute with. The
// errors of approximate ends are checked directly instead:
//
//   S3  xArcRootIndex on random x-monotone arcs (sweeps up to half a turn, many near it) whose
//       ends are moved by up to their stated error (to a quarter of the radius, the most the
//       conditions of fastArcVisits allow) in the worst directions: every index it gives is
//       the index of the exact geometry                                       wrong answers 0
//
// The shortcuts must also fire: the orders by key, the grouping from the sort, fastVertexRun
// and the fast path of two cells each answer at least once over the corpus.
//
// on the corpus of the noding gates (noding_corpus.h: the catalogue without its large cases in
// orientation 0 (every orientation in the long test), the random families F0 to F9 of the five seeds) and four families of
// its own, each also translated by 2^k, k in 20 .. 40, along a random direction:
//   soup     random open paths of lines, of arcs and of both, crossing freely;
//   rings    circles about nearly one centre with radii r + k eps / 8 (|k| <= 16) and lines
//            across them (nearly concentric arcs, as the sweep of an insert makes);
//   pencil   lines through nearly one point;
//   chains   offsets of one random open path by multiples of eps (long parallel runs).
// It also reports the pieces the fast path of two cells walked and the (piece, vertex) pairs
// fastVertexRun gave, the orders of runs the vertices' coordinates gave (NodingStats::keyOrders over
// runOrders), the orders of breakpoints the grouping took from the sort (groupMemoHits over
// groupOrders), and the decisions of X7 through the stages with the shortcuts on and off.
//
// Arguments: [seed] [cases per family and seed] [part/parts]. The default suite runs 12 cases
// of each family and seed; t_cell_shortcuts_long (label long, configuration Long) runs 1,500 in
// ten parts.

#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <utility>
#include <vector>

#include "arr/noding.h"
#include "arr/workspace.h"
#include "check.h"
#include "noding_corpus.h"

using namespace camclip;
using namespace camclip::detail;
using corpus::Case;
using namespace camclip::test;

namespace {

struct Totals {
    long cases = 0, refused = 0;
    long long runOrders = 0, keyOrders = 0, groupOrders = 0, groupMemoHits = 0;
    long long x7On = 0, x7Off = 0, x7ShortcutOn = 0;
    long long cellPairs = 0, fastVertexRuns = 0, fastPieces = 0, pieces = 0;
} g_tot;

bool sameBreak(const XBreak& a, const XBreak& b) { return a.kind == b.kind && a.index == b.index && a.u == b.u; }

long differences(const Workspace& a, const Workspace& b)
{
    if (a.arr.vertex.size() != b.arr.vertex.size() || a.xvisit.size() != b.xvisit.size() || a.arr.edge.size() != b.arr.edge.size() ||
        a.xwalkStart != b.xwalkStart)
        return 1000000;
    long d = 0;
    for (std::size_t i = 0; i < a.arr.vertex.size(); ++i) {
        const detail::Vertex& u = a.arr.vertex[i];
        const detail::Vertex& v = b.arr.vertex[i];
        if (u.p.x != v.p.x || u.p.y != v.p.y || u.cls != v.cls || u.orig != v.orig || u.j != v.j)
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
        if (p.v0 != q.v0 || p.v1 != q.v1 || p.dw[0] != q.dw[0] || p.dw[1] != q.dw[1] || p.flags != q.flags || p.piece != q.piece ||
            !sameBreak(p.b, q.b) || !sameBreak(p.a, q.a) || p.key != q.key || p.curve != q.curve || p.owner != q.owner)
            ++d;
    }
    // The owner lists, which carry the tags to the output, and the rotation system.
    if (a.arr.owner.size() != b.arr.owner.size())
        return d + 1000000;
    for (std::size_t i = 0; i < a.arr.owner.size(); ++i) {
        const Owner& p = a.arr.owner[i];
        const Owner& q = b.arr.owner[i];
        if (p.tag.path != q.tag.path || p.tag.seg != q.tag.seg || p.tag.user != q.tag.user || p.tag.kind != q.tag.kind ||
            p.tag.flags != q.tag.flags || p.next != q.next || p.channel != q.channel || p.dir != q.dir || p.role != q.role ||
            p.nearAbove != q.nearAbove)
            ++d;
    }
    if (a.arr.fanStart != b.arr.fanStart || a.arr.fan != b.arr.fan)
        ++d;
    return d;
}

long long x7Decisions()
{
    const XFamilyStats& s = xKernelStats()[static_cast<int>(XFamily::X7)];
    return s.stage0 + s.stage1 + s.exact;
}

void runOne(const Case& c, const std::string& label)
{
    static Workspace on, off;
    const std::vector<NodingPath> in = corpus::inputsOf(c);
    NodingOptions opt;
    opt.eps = c.eps;
    const long long e0 = xKernelErrors();

    setCellShortcutsForTest(true);
    setSharedEndMeetBoundForTest(true);
    setSharedEndCornerBoundForTest(true);
    setKernelIdentityShortcutsForTest(true);
    setNodingFastPathsForTest(true);
    long long x0 = x7Decisions();
    const Status sOn = node(in.data(), in.size(), opt, on);
    const long long x7On = x7Decisions() - x0;
    const long long e1 = xKernelErrors();

    setCellShortcutsForTest(false);
    setSharedEndMeetBoundForTest(false);
    setSharedEndCornerBoundForTest(false);
    setKernelIdentityShortcutsForTest(false);
    setNodingFastPathsForTest(false);
    x0 = x7Decisions();
    const Status sOff = node(in.data(), in.size(), opt, off);
    const long long x7Off = x7Decisions() - x0;
    const long long e2 = xKernelErrors();
    setCellShortcutsForTest(true);
    setSharedEndMeetBoundForTest(true);
    setSharedEndCornerBoundForTest(true);
    setKernelIdentityShortcutsForTest(true);
    setNodingFastPathsForTest(true);

    if (!corpus::caseInDomain(c)) {
        ++g_tot.refused;
        CHECK_MSG(sOn == sOff, label + ": outside the domain, statuses differ");
        return;
    }
    ++g_tot.cases;
    long s1 = 0;
    if (sOn != sOff || (e1 - e0) != (e2 - e1) || on.stats.kernelErrors != off.stats.kernelErrors ||
        on.stats.walkDefects != off.stats.walkDefects)
        ++s1;
    GUARANTEE("S1 status, kernel errors, walk defects: differences", static_cast<double>(s1), 0.0);
    if (s1)
        CHECK_MSG(false, label + ": S1 status " + std::to_string(static_cast<int>(sOn)) + " / " + std::to_string(static_cast<int>(sOff)) +
                             ", walk defects " + std::to_string(on.stats.walkDefects) + " / " + std::to_string(off.stats.walkDefects));
    CHECK_MSG(sOn == Status::Ok, label + ": node() not Ok");
    const long d = differences(on, off);
    GUARANTEE("S2 vertices, walks, sub-edges: differences", static_cast<double>(d), 0.0);
    if (d)
        CHECK_MSG(false, label + ": S2 the arrangements differ: " + std::to_string(d));
    g_tot.runOrders += on.stats.runOrders;
    g_tot.keyOrders += on.stats.keyOrders;
    g_tot.groupOrders += on.stats.groupOrders;
    g_tot.groupMemoHits += on.stats.groupMemoHits;
    g_tot.x7On += x7On;
    g_tot.x7Off += x7Off;
    g_tot.x7ShortcutOn += on.stats.keyOrders;
    g_tot.cellPairs += on.stats.cellPairs;
    g_tot.fastVertexRuns += on.stats.fastVertexRuns;
    g_tot.fastPieces += on.stats.fastPieces;
    g_tot.pieces += static_cast<long long>(on.xpiece.size());
}

Path openPath(const std::vector<Point>& pts, const std::vector<double>& bulges)
{
    Path p;
    for (std::size_t i = 0; i < pts.size(); ++i) {
        camclip::Vertex v;
        v.p = pts[i];
        v.bulge = i < bulges.size() ? bulges[i] : 0.0;
        p.v.push_back(v);
    }
    p.closed = false;
    return corpus::withTags(p, 0);
}

Box box10()
{
    Box b;
    b.xmin = -10;
    b.ymin = -10;
    b.xmax = 10;
    b.ymax = 10;
    return b;
}

// The families of this test; index picks the family's variant, rng its numbers.
Case soupCase(Rng& rng, long index)
{
    Case c;
    c.name = "soup";
    const double arcs[] = {0.0, 1.0, 0.5};
    const double pa = arcs[index % 3];
    const int n = rng.range(2, 6);
    for (int i = 0; i < n; ++i) {
        Path p = randomOpenPath(rng, rng.range(2, 12), box10(), pa, 0.9);
        (rng.coin() ? c.open0 : c.open1).push_back(corpus::withTags(p, i));
    }
    return c;
}

Case ringsCase(Rng& rng, long)
{
    Case c;
    c.name = "rings";
    const double e = tolerance(box10());
    const Point o = corpus::pt(rng.uniform(-1, 1), rng.uniform(-1, 1));
    const double r = rng.uniform(0.5, 6.0);
    const int n = rng.range(2, 6);
    for (int i = 0; i < n; ++i) {
        const Point ci = corpus::pt(o.x + rng.range(-8, 8) * e / 8, o.y + rng.range(-8, 8) * e / 8);
        const double ri = r + rng.range(-16, 16) * e / 8 + (rng.coin(0.3) ? rng.uniform(0.0, 2.0) : 0.0);
        Path p = genCircle(ci, ri);
        if (rng.coin())
            p = reversedCopy(p);
        (rng.coin() ? c.ch0 : c.ch1).push_back(corpus::withTags(p, i));
    }
    // Arcs of the same circles, open, as the sides of a swept insert.
    const int m = rng.range(0, 3);
    for (int i = 0; i < m; ++i) {
        const double a0 = rng.uniform(0.0, 6.28), sw = rng.uniform(0.2, 3.0);
        const double ri = r + rng.range(-16, 16) * e / 8;
        const Point p0 = corpus::pt(o.x + ri * std::cos(a0), o.y + ri * std::sin(a0));
        const Point p1 = corpus::pt(o.x + ri * std::cos(a0 + sw), o.y + ri * std::sin(a0 + sw));
        c.open0.push_back(openPath({p0, p1}, {bulgeOfSweep(sw)}));
    }
    const int lines = rng.range(0, 3);
    for (int i = 0; i < lines; ++i) {
        const double a = rng.uniform(0.0, 3.14);
        const double d = rng.uniform(-r, r);
        const Point m0 = corpus::pt(o.x + d * std::cos(a + 1.5707963), o.y + d * std::sin(a + 1.5707963));
        c.open1.push_back(openPath({corpus::pt(m0.x - 9 * std::cos(a), m0.y - 9 * std::sin(a)),
                                    corpus::pt(m0.x + 9 * std::cos(a), m0.y + 9 * std::sin(a))},
                                   {}));
    }
    return c;
}

Case pencilCase(Rng& rng, long)
{
    Case c;
    c.name = "pencil";
    const double e = tolerance(box10());
    const int n = rng.range(3, 12);
    const Point o = corpus::pt(rng.uniform(-1, 1), rng.uniform(-1, 1));
    for (int i = 0; i < n; ++i) {
        const double a = rng.uniform(0.0, 3.14159);
        const Point m0 = corpus::pt(o.x + rng.range(-12, 12) * e / 8, o.y + rng.range(-12, 12) * e / 8);
        const double h = rng.uniform(1.0, 9.0);
        (i % 2 ? c.open0 : c.open1)
            .push_back(openPath({corpus::pt(m0.x - h * std::cos(a), m0.y - h * std::sin(a)),
                                 corpus::pt(m0.x + h * std::cos(a), m0.y + h * std::sin(a))},
                                {rng.coin(0.3) ? rng.uniform(-0.3, 0.3) : 0.0}));
    }
    return c;
}

Case chainsCase(Rng& rng, long)
{
    Case c;
    c.name = "chains";
    const double e = tolerance(box10());
    const Path base = randomOpenPath(rng, rng.range(3, 10), box10(), 0.4, 0.6);
    const int n = rng.range(2, 5);
    for (int i = 0; i < n; ++i) {
        Path p = shifted(base, rng.range(-24, 24) * e / 8, rng.range(-24, 24) * e / 8);
        if (rng.coin())
            p = reversedCopy(p);
        (rng.coin() ? c.open0 : c.open1).push_back(corpus::withTags(p, i));
    }
    return c;
}

Case translatedCase(const Case& c, Rng& rng)
{
    const int k = rng.range(20, 40);
    const double a = rng.uniform(0.0, 6.2831853);
    const double dx = std::ldexp(std::cos(a), k), dy = std::ldexp(std::sin(a), k);
    Case t = c;
    t.name = c.name + " translated by 2^" + std::to_string(k);
    auto tr = [&](Paths& ps) {
        for (Path& p : ps)
            p = shifted(p, dx, dy);
    };
    tr(t.ch0);
    tr(t.ch1);
    tr(t.open0);
    tr(t.open1);
    t.eps = 0.0;
    return t;
}

// S3. Arcs on the circle (c, R) between angles a and b of one half (x-monotone: within the
// upper half, or the lower half by symmetry). For an end q and a vertex v within R / 4 of it, the
// exact index is the sign of dirSign t . perp(v - c), t the forward tangent at q. The helper sees
// q and the chord moved by up to their errors and must give that index or decline.
void rootIndexCheck(std::uint64_t seed, long n)
{
    Rng rng(seed * 104729 + 17);
    long wrong = 0, decided = 0, tried = 0;
    const Ld pi = Ld(3.14159265358979323846264338327950288L);
    for (long i = 0; i < n; ++i) {
        const Ld R = static_cast<Ld>(rng.uniform(1.0, 10.0));
        const Point c = corpus::pt(rng.uniform(-5, 5), rng.uniform(-5, 5));
        const bool lower = rng.coin();
        // Sweeps near half a turn, where the forward tangent is nearly perpendicular to the chord.
        Ld a, b;
        if (rng.coin(0.7)) {
            a = static_cast<Ld>(rng.uniform(0.0, 0.3));
            b = pi - static_cast<Ld>(rng.uniform(0.0, 0.3));
        } else {
            a = static_cast<Ld>(rng.uniform(0.0, 3.14159));
            b = static_cast<Ld>(rng.uniform(0.0, 3.14159));
        }
        if (rng.coin())
            std::swap(a, b);
        if (a == b)
            continue;
        const Ld sgn = lower ? Ld(-1.0) : Ld(1.0);
        const Ld sx = c.x + R * std::cos(a), sy = c.y + sgn * R * std::sin(a);
        const Ld ex = c.x + R * std::cos(b), ey = c.y + sgn * R * std::sin(b);
        // The forward tangent: the angle grows from a to b where b > a (counter-clockwise on the
        // upper half, clockwise on the lower half, which is the mirror image).
        const Ld turn = b > a ? Ld(1.0) : Ld(-1.0);
        auto tangent = [&](Ld ang, Ld& tx, Ld& ty) {
            tx = -std::sin(ang) * turn;
            ty = sgn * std::cos(ang) * turn;
        };
        const Ld eS = static_cast<Ld>(rng.uniform(0.0, 0.25)) * R * (rng.coin(0.2) ? Ld(0.0) : Ld(1.0));
        const Ld eE = static_cast<Ld>(rng.uniform(0.0, 0.25)) * R * (rng.coin(0.2) ? Ld(0.0) : Ld(1.0));
        // The approximations: each end moved by its error along +-its tangent, or in a random direction.
        auto moved = [&](Ld qx, Ld qy, Ld ang, Ld err, Ld& mx, Ld& my) {
            Ld tx, ty;
            tangent(ang, tx, ty);
            Ld dx = tx, dy = ty;
            if (rng.coin(0.3)) {
                const Ld w = static_cast<Ld>(rng.uniform(0.0, 6.2831853));
                dx = std::cos(w);
                dy = std::sin(w);
            } else if (rng.coin()) {
                dx = -dx;
                dy = -dy;
            }
            const Ld f = static_cast<Ld>(rng.uniform(0.5, 1.0)) * err * (Ld(1.0) - Ld(0x1p-20));
            mx = qx + f * dx;
            my = qy + f * dy;
        };
        Ld sxa, sya, exa, eya;
        moved(sx, sy, a, eS, sxa, sya);
        moved(ex, ey, b, eE, exa, eya);
        for (int end = 0; end < 2; ++end) {
            const Ld qx = end == 0 ? sx : ex, qy = end == 0 ? sy : ey;
            const Ld w = static_cast<Ld>(rng.uniform(0.0, 6.2831853)), dv = static_cast<Ld>(rng.uniform(0.0, 0.24)) * R;
            const Point v = corpus::pt(static_cast<double>(qx + dv * std::cos(w)), static_cast<double>(qy + dv * std::sin(w)));
            const int dirSign = end == 0 ? 1 : -1;
            Ld tx, ty;
            tangent(end == 0 ? a : b, tx, ty);
            Ld px = static_cast<Ld>(v.y) - c.y, py = -(static_cast<Ld>(v.x) - c.x);
            const Ld pl = std::sqrt(px * px + py * py);
            const Ld tTrue = dirSign * (tx * px + ty * py) / pl;
            if (std::fabs(tTrue) < Ld(1e-6))
                continue;
            ++tried;
            std::int8_t index = -1;
            if (!xArcRootIndex(end == 0 ? sxa : exa, end == 0 ? sya : eya, end == 0 ? eS : eE, exa - sxa, eya - sya, eS + eE, c,
                               static_cast<double>(R), v, dirSign, index))
                continue;
            ++decided;
            if (index != (tTrue > Ld(0.0) ? 1 : 0))
                ++wrong;
        }
    }
    GUARANTEE("S3 xArcRootIndex with ends within their error: wrong answers", static_cast<double>(wrong), 0.0);
    CHECK_MSG(wrong == 0, "S3: xArcRootIndex gave " + std::to_string(wrong) + " wrong indices of " + std::to_string(decided));
    CHECK_MSG(decided > tried / 4, "S3: xArcRootIndex decided too few cases");
    std::printf("S3 xArcRootIndex: %ld decided of %ld, %ld wrong\n", decided, tried, wrong);
}

} // namespace

int main(int argc, char** argv)
{
    const camclip::test::Args args = camclip::test::parseArgs(argc, argv, 5, 12);
    long part = 0, parts = 1;
    if (argc > 3 && std::sscanf(argv[3], "%ld/%ld", &part, &parts) != 2) {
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
    if (part == 0)
        rootIndexCheck(args.seed, 20000 * (args.count >= 100 ? 10 : 1));

    // The catalogue of the noding gates without its large cases: orientation 0, every orientation
    // with 100 cases or more a family.
    for (const Case& c0 : corpus::catalogue(false)) {
        if (!mine())
            continue;
        for (int o = 0; o < (args.count >= 100 ? 8 : 1); ++o)
            runOne(corpus::transformedCase(c0, o, 0), c0.name + ", orientation " + std::to_string(o));
    }
    const double tCat = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();

    // The random families F0 to F9 of the noding gates.
    const std::uint64_t seeds[] = {5, 2027, 31337, 77, 123};
    for (const std::uint64_t seed : seeds) {
        for (long i = 0; i < args.count; ++i) {
            if (!mine())
                continue;
            const Case base = corpus::randomCase(seed + args.seed - 5, i);
            char label[96];
            std::snprintf(label, sizeof label, "seed %llu #%ld (%s), orientation %ld", static_cast<unsigned long long>(seed), i,
                          base.name.c_str(), i % 8);
            runOne(corpus::transformedCase(base, static_cast<int>(i % 8), 0), label);
        }
    }
    const double tRandom = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();

    // The families of this test, each also translated far from the origin.
    using Maker = Case (*)(Rng&, long);
    const Maker makers[] = {soupCase, ringsCase, pencilCase, chainsCase};
    for (int f = 0; f < 4; ++f) {
        for (const std::uint64_t seed : seeds) {
            for (long i = 0; i < args.count; ++i) {
                if (!mine())
                    continue;
                Rng rng = Rng(seed * 7919 + args.seed + static_cast<std::uint64_t>(f)).fork(static_cast<std::uint64_t>(i));
                const Case c = corpus::transformedCase(makers[f](rng, i), static_cast<int>(i % 8), 0);
                char label[96];
                std::snprintf(label, sizeof label, "%s seed %llu #%ld", c.name.c_str(), static_cast<unsigned long long>(seed), i);
                runOne(c, label);
                runOne(translatedCase(c, rng), std::string(label) + ", translated");
            }
        }
    }

    std::printf("cases %ld (%ld outside the domain); catalogue %.1f s, random %.1f s, all %.1f s\n", g_tot.cases, g_tot.refused, tCat,
                tRandom - tCat, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
    std::printf("orders of runs by the vertices' coordinates: %lld of %lld (%.1f %%)\n", g_tot.keyOrders, g_tot.runOrders,
                g_tot.runOrders ? 100.0 * static_cast<double>(g_tot.keyOrders) / static_cast<double>(g_tot.runOrders) : 0.0);
    std::printf("orders of the grouping taken from the sort: %lld of %lld (%.1f %%); X7 for the grouping %lld\n", g_tot.groupMemoHits,
                g_tot.groupOrders,
                g_tot.groupOrders ? 100.0 * static_cast<double>(g_tot.groupMemoHits) / static_cast<double>(g_tot.groupOrders) : 0.0,
                g_tot.groupOrders - g_tot.groupMemoHits);
    std::printf("pieces walked by the fast path of two cells: %lld of %lld; (piece, vertex) pairs given by fastVertexRun: %lld of "
                "%lld (%.1f %%)\n",
                g_tot.fastPieces, g_tot.pieces, g_tot.fastVertexRuns, g_tot.cellPairs,
                g_tot.cellPairs ? 100.0 * static_cast<double>(g_tot.fastVertexRuns) / static_cast<double>(g_tot.cellPairs) : 0.0);
    std::printf("X7 decisions through the stages: shortcuts on %lld (+ %lld by the coordinates), off %lld (%.2fx)\n",
                g_tot.x7On - g_tot.x7ShortcutOn, g_tot.x7ShortcutOn, g_tot.x7Off,
                g_tot.x7On > g_tot.x7ShortcutOn ? static_cast<double>(g_tot.x7Off) / static_cast<double>(g_tot.x7On - g_tot.x7ShortcutOn)
                                                 : 0.0);
    // Every shortcut answered somewhere in the corpus (a shortcut that stopped firing would
    // leave the comparison above with nothing to compare).
    CHECK_MSG(g_tot.keyOrders > 0, "no order of runs was taken from the vertices' coordinates");
    CHECK_MSG(g_tot.groupMemoHits > 0, "no order of the grouping was taken from the sort");
    CHECK_MSG(g_tot.fastVertexRuns > 0, "fastVertexRun gave no (piece, vertex) pair");
    CHECK_MSG(g_tot.fastPieces > 0, "the fast path of two cells walked no piece");
    return camclip::test::finish();
}
