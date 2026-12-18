// CamClip v1. SPDX-License-Identifier: MIT
//
// Properties of makeRegion.
//
//   P4  structure of every result (P4 and the invariants I1 to I6):
//       - G1 every loop closed, at least two vertices;
//       - I1, exactly (region_i1_oracle.h, on the exact numbers of the noding oracles, no margin):
//         no loop passes a stored point twice, every pair of output segments meets only at a
//         stored end of both, and two segments on one curve share no stretch;
//       - |bulge| <= 1, and no segment whose chord is at or under eps / 2;
//       - I2 loops at even depth counter-clockwise (area > 0), at odd depth clockwise;
//       - the tree: a loop's parent is one level up, and loop C lies inside loop D (a vertex of C
//         off D has winding number != 0 about D) exactly when D is an ancestor of C;
//       - order: the start vertex of every loop is its least vertex in (x, y); contours in
//         depth-first pre-order; siblings in increasing order of their start vertex;
//       - G12: no loop with |area| <= eps * length unless a loop lies inside it.
//       P4 runs on the random corpus, on the loops that touch (kissing circles,
//       tangent circles inside, ratio 1e6, three kissing circles, a plate with a touching hole,
//       holes touching their outer loop at a vertex and along a side, squares touching at a
//       vertex) in the eight orientations and three fill rules, with the results moved by an
//       exact quarter turn and a mirror (transformed() again); on 300 pairs of circles through a
//       common stored point in random directions (the point stays a vertex of both); and
//       on an outer loop that is a sliver as a whole with a hole in its bulb (Ok at attempt 0,
//       both loops kept; the strip alone dropped).
//   P7  pass-through (G15): a simple loop of lines and arcs comes out with the same vertices
//       and bulges, bit for bit, up to the start vertex and the direction; several such loops
//       with disjoint boxes, each unchanged; and a loop of which only one segment is cut (a
//       small square across the middle of one segment): every other segment of it, and every
//       side of the square that lies outside the loop and crosses nothing, comes out with its
//       input points and bulge bit for bit.
//   P27 determinism (G14): the same call twice on the warm workspace and once on a fresh one
//       (the thread's workspaces given back first) gives the same bytes.
//   G14 scaling by 2^k, k in {-250, -200, ..., 250} and {-40, -1, 7, 40}, wherever
//       the scaled input is in the domain, scales the result exactly (bit for
//       bit); translating by an amount that is exact on the input (a multiple of 2^-20 on
//       inputs on the grid 2^-20) translates the result: the same structure, every point within
//       the rounding of the translation (one ulp of the translated coordinate; the worst is
//       reported in ulps), and every bulge within a stated tolerance of 1e-9 that is not derived
//       (the local frame is centred on the box of the input, whose arc extremes are off the grid,
//       so the two calls' local coordinates differ by their rounding; the worst difference and
//       the number of bulges not equal bit for bit are reported).
//   G1 kernel: no kernel error over the run.
//
// Arguments: seed, cases.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>

#include "arr/exact.h"
#include "arr/topology.h"
#include "camclip/boolean.h"
#include "camclip/measure.h"
#include "check.h"
#include "gen.h"
#include "oracle.h"
#include "../unit/region_i1_oracle.h"

using namespace camclip;
using namespace camclip::test;

namespace {

bool sameBits(double a, double b) { return std::memcmp(&a, &b, sizeof a) == 0; }

bool sameRegion(const Region& a, const Region& b)
{
    if (a.size() != b.size() || a.status() != b.status() || !sameBits(a.tolerance(), b.tolerance()))
        return false;
    for (std::size_t i = 0; i < a.size(); ++i) {
        const Path& pa = a[i].path;
        const Path& pb = b[i].path;
        if (pa.v.size() != pb.v.size() || a[i].parent != b[i].parent || a[i].depth != b[i].depth)
            return false;
        for (std::size_t j = 0; j < pa.v.size(); ++j)
            if (!sameBits(pa.v[j].p.x, pb.v[j].p.x) || !sameBits(pa.v[j].p.y, pb.v[j].p.y) ||
                !sameBits(pa.v[j].bulge, pb.v[j].bulge))
                return false;
    }
    return true;
}

// Whether q is p with another start vertex, bit for bit.
bool sameLoop(const Path& p, const Path& q)
{
    const std::size_t n = p.v.size();
    if (q.v.size() != n)
        return false;
    for (std::size_t s = 0; s < n; ++s) {
        bool ok = true;
        for (std::size_t j = 0; ok && j < n; ++j) {
            const auto& a = p.v[j];
            const auto& b = q.v[(j + s) % n];
            ok = a.p.x == b.p.x && a.p.y == b.p.y && a.bulge == b.bulge;
        }
        if (ok)
            return true;
    }
    return false;
}

bool lexLess(Point a, Point b) { return a.x < b.x || (a.x == b.x && a.y < b.y); }
bool samePoint(Point a, Point b) { return a.x == b.x && a.y == b.y; }

using L = long double;

// ---- P4.

struct P4Counts {
    long closed = 0, simple = 0, repeated = 0, bulge = 0, shortSeg = 0, orient = 0, tree = 0, start = 0, order = 0, g12 = 0;
    long pairs = 0, slivers = 0;
};

void checkStructure(const Region& R, double eps, P4Counts& c)
{
    const std::size_t n = R.size();
    for (std::size_t i = 0; i < n; ++i) {
        const Contour& C = R[i];
        const Path& P = C.path;
        if (!P.closed || P.v.size() < 2)
            ++c.closed;
        for (std::size_t j = 0; j < P.v.size(); ++j) {
            const auto& v = P.v[j];
            if (!(std::fabs(v.bulge) <= 1.0))
                ++c.bulge;
            const Point q = P.v[(j + 1) % P.v.size()].p;
            const L dx = static_cast<L>(q.x) - v.p.x, dy = static_cast<L>(q.y) - v.p.y;
            if (!(dx * dx + dy * dy > static_cast<L>(eps) * eps / 4))
                ++c.shortSeg;
            if (j > 0 && !lexLess(P.v[0].p, v.p))
                ++c.start;
        }
        const long double A = refArea(P), Lg = refLength(P);
        if ((C.depth % 2 == 0) != (A > 0))
            ++c.orient;
        // G12: a loop with |area| <= eps * length only where a kept loop lies
        // inside it (it has a child).
        if (!(std::fabs(A) > static_cast<long double>(eps) * Lg)) {
            ++c.slivers;
            if (R.children(static_cast<int>(i)).empty())
                ++c.g12;
        }
        // The tree: parent one level up, and inside exactly the ancestors.
        if (C.parent >= 0) {
            if (C.parent >= static_cast<int>(i) || R[static_cast<std::size_t>(C.parent)].depth + 1 != C.depth)
                ++c.tree;
        } else if (C.depth != 0)
            ++c.tree;
        for (std::size_t k = 0; k < n; ++k) {
            if (k == i)
                continue;
            const Path& D = R[k].path;
            // A vertex of C off D (loops touch at shared vertices only).
            int w = 0;
            bool found = false;
            for (const auto& v : P.v)
                if (refDistance(D, v.p) > 0) {
                    w = refWinding(D, v.p);
                    found = true;
                    break;
                }
            if (!found)
                continue;                           // every vertex of C on D: I1 fails elsewhere
            bool ancestor = false;
            for (int a = C.parent; a >= 0; a = R[static_cast<std::size_t>(a)].parent)
                if (static_cast<std::size_t>(a) == k)
                    ancestor = true;
            if ((w != 0) != ancestor)
                ++c.tree;
        }
    }
    // Order: depth-first pre-order (the parent of contour i is i - 1 or an ancestor of i - 1),
    // siblings by start vertex.
    for (std::size_t i = 1; i < n; ++i) {
        const int p = R[i].parent;
        bool ok = false;
        for (int a = static_cast<int>(i) - 1; a >= -1; a = a >= 0 ? R[static_cast<std::size_t>(a)].parent : -2) {
            if (a == p) {
                ok = true;
                break;
            }
            if (a < 0)
                break;
        }
        if (!ok)
            ++c.order;
        for (std::size_t k = i; k-- > 0;)
            if (R[k].parent == p) {
                if (lexLess(R[i].path.v[0].p, R[k].path.v[0].p))   // ties: loops touching at their start
                    ++c.order;
                break;
            }
    }
    i1oracle::Result s;
    i1oracle::check(R, s);
    c.simple += s.bad;
    c.repeated += s.repeated;
    c.pairs += s.pairs;
}

// ---- P7 helpers.

// Whether the output holds the segment from a to b with this bulge, bit for bit (as a vertex a
// with that bulge followed by b), in either direction (b to a with -bulge).
bool holdsSegment(const Region& R, Point a, Point b, double bulge)
{
    for (const Contour& C : R.contours()) {
        const std::size_t n = C.path.v.size();
        for (std::size_t i = 0; i < n; ++i) {
            const auto& v = C.path.v[i];
            const Point q = C.path.v[(i + 1) % n].p;
            if (samePoint(v.p, a) && samePoint(q, b) && sameBits(v.bulge, bulge))
                return true;
            if (samePoint(v.p, b) && samePoint(q, a) && sameBits(v.bulge, -bulge))
                return true;
        }
    }
    return false;
}

Path onlySegment(const Path& p, std::size_t i)
{
    Path s;
    s.closed = false;
    s.v.push_back(p.v[i]);
    camclip::Vertex e = p.v[(i + 1) % p.v.size()];
    e.bulge = 0.0;
    s.v.push_back(e);
    return s;
}

Paths onGrid(const Paths& ps)
{
    Paths out = ps;
    for (Path& p : out)
        for (auto& v : p.v) {
            v.p.x = std::ldexp(std::round(std::ldexp(v.p.x, 20)), -20);
            v.p.y = std::ldexp(std::round(std::ldexp(v.p.y, 20)), -20);
        }
    return out;
}

// A fresh workspace: the thread's workspace, topology and extraction scratch given back, so that
// the call starts from new allocations. Not a new thread: on the MinGW g++ 13
// of the gate, thread_local destructors run after emutls has freed their storage (open).
Region onFreshWorkspace(const Paths& in, FillRule rule)
{
    detail::releaseThreadWorkspacesForTest();
    return makeRegion(in, rule);
}

} // namespace

int main(int argc, char** argv)
{
    const Args args = parseArgs(argc, argv, 6, 300);
    const long long kernelErrors0 = detail::xKernelErrors();
    Rng rng(args.seed);
    long passThrough = 0, disjointLoops = 0, cutCases = 0, untouched = 0, scaled = 0, translatedN = 0, outOfDomain = 0;
    P4Counts c4;
    long p27 = 0, g14scale = 0, g14trans = 0, g14bulges = 0;
    double g14worstUlps = 0.0, g14worstBulge = 0.0;
    for (long k = 0; k < args.count; ++k) {
        Paths in;
        const int kind = static_cast<int>(k % 4);
        if (kind == 0)
            in.push_back(randomStarLoop(rng, 5 + rng.range(0, 20), Point{0, 0}, 2.0, 6.0, 0.4));
        else if (kind == 1)
            in.push_back(randomCrossingLoop(rng, 6 + rng.range(0, 30), Box{0, 0, 10, 10}, 0.3));
        else if (kind == 2) {
            in.push_back(randomStarLoop(rng, 5 + rng.range(0, 20), Point{0, 0}, 2.0, 6.0, 0.4));
            in.push_back(reversedCopy(randomStarLoop(rng, 5 + rng.range(0, 10), Point{0, 0}, 0.3, 1.5, 0.4)));
        } else {
            in = randomLoopWithHoles(rng, 6 + rng.range(0, 20), Point{5, 5}, 2.0, 5.0, 0.4, 4);
            if (rng.coin())
                in.push_back(randomCrossingLoop(rng, 5 + rng.range(0, 10), Box{0, 0, 10, 10}, 0.3));
        }
        const bool reversed = kind == 0 && rng.uniform() < 0.5;
        if (reversed)
            in[0] = reversedCopy(in[0]);
        const FillRule rule = static_cast<FillRule>(rng.range(0, 3));
        Report rep;
        const Region R = makeRegion(in, rule, Options(), &rep);
        const double eps = rep.eps;
        CHECK_MSG(rep.status == Status::Ok, "case " + std::to_string(k) + ": status");

        // P27: warm twice, and on a fresh workspace.
        const Region R2 = makeRegion(in, rule);
        const Region R3 = onFreshWorkspace(in, rule);
        const bool same = sameRegion(R, R2) && sameRegion(R, R3);
        if (!same)
            ++p27;
        CHECK_MSG(same, "case " + std::to_string(k) + ": the calls differ (warm, warm, fresh)");

        // P4.
        P4Counts before = c4;
        checkStructure(R, eps, c4);
        const bool p4ok = c4.closed == before.closed && c4.simple == before.simple && c4.repeated == before.repeated &&
                          c4.bulge == before.bulge &&
                          c4.shortSeg == before.shortSeg && c4.orient == before.orient && c4.tree == before.tree &&
                          c4.start == before.start && c4.order == before.order && c4.g12 == before.g12;
        CHECK_MSG(p4ok, "case " + std::to_string(k) + ": structure");
        if (!p4ok)
            for (std::size_t i = 0; i < R.size(); ++i)
                std::printf("  contour %zu: parent %d depth %d, %zu vertices, start (%.17g, %.17g), area %.6g\n", i, R[i].parent,
                            R[i].depth, R[i].path.v.size(), R[i].path.v[0].p.x, R[i].path.v[0].p.y, area(R[i].path));

        // G14: scaling.
        // Every scale: 2^k for k = -250, -200, ..., 250 where the scaled input is in the domain
        // (from about 2^-218 the eps falls below 2^-250, the floor of the domain), and -1 and 7.
        for (const int e : {-250, -200, -150, -100, -50, -40, -1, 7, 40, 50, 100, 150, 200, 250}) {
            const Paths s = scalePow2(in, e);
            if (!inDomain(s)) {
                ++outOfDomain;
                continue;
            }
            // The eps of R scaled: the caller's eps where it is inside the domain of a caller's
            // eps, else the automatic eps, which is that same eps (R's eps is automatic, and the
            // rule of the automatic eps scales exactly).
            Options o;
            o.eps = std::ldexp(eps, e);
            if (!inDomain(o))
                o.eps = 0.0;
            const Region Rs = makeRegion(s, rule, o);
            ++scaled;
            bool ok = Rs.size() == R.size() && Rs.status() == R.status();
            for (std::size_t i = 0; ok && i < R.size(); ++i) {
                const Path& p = R[i].path;
                const Path& q = Rs[i].path;
                ok = p.v.size() == q.v.size() && R[i].parent == Rs[i].parent && R[i].depth == Rs[i].depth;
                for (std::size_t j = 0; ok && j < p.v.size(); ++j)
                    ok = sameBits(std::ldexp(p.v[j].p.x, e), q.v[j].p.x) && sameBits(std::ldexp(p.v[j].p.y, e), q.v[j].p.y) &&
                         sameBits(p.v[j].bulge, q.v[j].bulge);
            }
            if (!ok)
                ++g14scale;
            CHECK_MSG(ok, "case " + std::to_string(k) + ": scaling by 2^" + std::to_string(e) + " is not exact");
        }
        // G14: translation, on the input moved onto the grid 2^-20 (so that the translation by
        // a multiple of 2^-20 below 2^30 is exact on it).
        {
            const Paths gin = onGrid(in);
            Options o;
            o.eps = eps;
            const Region Rg = makeRegion(gin, rule, o);
            const double tx = 1024.0 + std::ldexp(static_cast<double>(rng.range(0, 1 << 20)), -20);
            const double ty = -700.0 - std::ldexp(static_cast<double>(rng.range(0, 1 << 20)), -20);
            Paths moved;
            for (const Path& p : gin)
                moved.push_back(translated(p, tx, ty));
            const Region Rt = makeRegion(moved, rule, o);
            ++translatedN;
            bool ok = Rt.size() == Rg.size() && Rt.status() == Rg.status();
            for (std::size_t i = 0; ok && i < Rg.size(); ++i) {
                const Path& p = Rg[i].path;
                const Path& q = Rt[i].path;
                ok = p.v.size() == q.v.size() && Rg[i].parent == Rt[i].parent && Rg[i].depth == Rt[i].depth;
                for (std::size_t j = 0; ok && j < p.v.size(); ++j) {
                    const double ex = p.v[j].p.x + tx, ey = p.v[j].p.y + ty;   // rounded once
                    const double ux = std::nextafter(std::fabs(ex), INFINITY) - std::fabs(ex);
                    const double uy = std::nextafter(std::fabs(ey), INFINITY) - std::fabs(ey);
                    const double ex_ = std::fabs(q.v[j].p.x - ex) / ux, ey_ = std::fabs(q.v[j].p.y - ey) / uy;
                    g14worstUlps = std::max({g14worstUlps, ex_, ey_});
                    // Bulges: a tolerance stated, not derived. The local frame of the
                    // arrangement is centred on the box, whose arc extremes are not on the grid, so
                    // the local coordinates of the two calls differ by their rounding and an apex
                    // bulge by a few units of 1e-15; 1e-9 is far above what is measured (reported).
                    const double db = std::fabs(q.v[j].bulge - p.v[j].bulge);
                    g14worstBulge = std::max(g14worstBulge, db);
                    if (!sameBits(q.v[j].bulge, p.v[j].bulge))
                        ++g14bulges;
                    ok = ex_ <= 1.0 && ey_ <= 1.0 && db <= 1e-9;
                }
            }
            if (!ok)
                ++g14trans;
            CHECK_MSG(ok, "case " + std::to_string(k) + ": translating the input does not translate the result");
        }

        // P7: a star loop alone (simple; NonZero, EvenOdd keep it, Positive keeps it when it is
        // counter-clockwise, Negative when it is clockwise).
        if (kind == 0) {
            const bool keeps = rule == FillRule::NonZero || rule == FillRule::EvenOdd || (rule == FillRule::Positive) != reversed;
            if (!keeps) {
                CHECK(R.empty());
                continue;
            }
            const Path want = reversed ? reversedCopy(in[0]) : in[0];
            const bool ok = R.size() == 1 && sameLoop(want, R[0].path);
            ++passThrough;
            CHECK_MSG(ok, "case " + std::to_string(k) + ": a simple loop does not pass through unchanged");
            GUARANTEE("P7 G15 simple loops changed by makeRegion", ok ? 0.0 : 1.0, 0.0);
        }
    }

    // P7: operands with disjoint boxes (star loops in a row, each in its own box).
    for (long k = 0; k < args.count / 3; ++k) {
        Paths in;
        const int m = 2 + rng.range(0, 3);
        for (int i = 0; i < m; ++i) {
            Path p = translated(randomStarLoop(rng, 5 + rng.range(0, 15), Point{0, 0}, 1.0, 3.0, 0.5), 7.0 * i, rng.uniform(-2, 2));
            if (rng.coin())
                p = reversedCopy(p);
            in.push_back(p);
        }
        const Region R = makeRegion(in, FillRule::NonZero);
        bool ok = R.size() == in.size();
        for (const Path& p : in) {
            bool found = false;
            for (std::size_t i = 0; !found && i < R.size(); ++i)
                found = sameLoop(p, R[i].path) || sameLoop(reversedCopy(p), R[i].path);
            ok = ok && found;
        }
        disjointLoops += static_cast<long>(in.size());
        CHECK_MSG(ok, "P7 disjoint case " + std::to_string(k) + ": a loop does not pass through unchanged");
        GUARANTEE("P7 G15 operands with disjoint boxes changed", ok ? 0.0 : 1.0, 0.0);
    }

    // P7: one segment cut. A counter-clockwise star loop and a small counter-clockwise square
    // across the middle of one of its segments; NonZero (their union).
    for (long k = 0; k < args.count / 3; ++k) {
        const Path A = randomStarLoop(rng, 6 + rng.range(0, 14), Point{0, 0}, 2.0, 6.0, 0.4);
        const std::size_t n = A.v.size(), j = static_cast<std::size_t>(rng.range(0, static_cast<int>(n) - 1));
        const Point a = A.v[j].p, b = A.v[(j + 1) % n].p;
        const Point mid = refPointOn(A, j, 0.5);
        const double len = std::hypot(b.x - a.x, b.y - a.y), s = std::min(0.15, 0.1 * len);
        if (!(s > 1e-3))
            continue;
        const Path B = genRect(mid.x - s, mid.y - s, mid.x + s, mid.y + s);
        // Only segment j may come near the square.
        bool alone = true;
        for (std::size_t i = 0; alone && i < n; ++i)
            if (i != j && refDistance(onlySegment(A, i), mid) < 4 * s)
                alone = false;
        if (!alone)
            continue;
        ++cutCases;
        const Region R = makeRegion(Paths{A, B}, FillRule::NonZero);
        long bad = 0;
        for (std::size_t i = 0; i < n; ++i) {
            if (i == j)
                continue;
            ++untouched;
            if (!holdsSegment(R, A.v[i].p, A.v[(i + 1) % n].p, A.v[i].bulge))
                ++bad;
        }
        for (std::size_t i = 0; i < 4; ++i) {
            const Point p = B.v[i].p, q = B.v[(i + 1) % 4].p;
            const Point m{(p.x + q.x) / 2, (p.y + q.y) / 2};
            const Path side = onlySegment(B, i);
            // Outside A, and farther from A than its own length: it crosses nothing.
            if (refWinding(A, p) != 0 || refWinding(A, q) != 0 || refWinding(A, m) != 0 || refDistance(A, m) < s / 2 ||
                refDistance(A, p) < s / 8 || refDistance(A, q) < s / 8)
                continue;
            (void)side;
            ++untouched;
            if (!holdsSegment(R, p, q, 0.0))
                ++bad;
        }
        CHECK_MSG(bad == 0, "P7 cut case " + std::to_string(k) + ": an untouched segment changed");
        GUARANTEE("P7 G15 untouched segments of a loop with one segment cut, changed", static_cast<double>(bad), 0.0);
    }

    // P4 on the loops that touch: every case in the eight orientations, Ok at
    // attempt 0, every P4 check with the exact I1 oracle; the result moved by an exact quarter
    // turn and by a mirror (transformed() puts the loops into the form again) keeps I1.
    long touchCases = 0, touchNotOk = 0, touchTransformBad = 0;
    {
        Box b8;
        b8.xmin = b8.ymin = -8;
        b8.xmax = b8.ymax = 8;
        const double eps8 = tolerance(b8);
        struct T {
            const char* name;
            Paths in;
        };
        std::vector<T> touch = {
            {"kissing circles 1 3", genKissingCircles(Point{0, 0}, 1, 3)},
            {"kissing circles 2 3", genKissingCircles(Point{0, 0}, 2, 3)},
            {"tangent circles inside", genTangentCircles(4, Point{0, 0}, 1, 2)},
            {"tangent circles ratio 1e6", genTangentCircles(7, Point{-4, 0}, 1e-6 * 8, 10)},
            {"three kissing circles", genThreeKissingCircles(1, 2, 1.5)},
            {"plate with touching hole", genPlateWithTouchingHole(5, 2)},
            {"circle and a tangent circle outside 1e3 1e-3", {genCircle(Point{0, 0}, 1e3), genCircle(Point{1e3 + 1e-3, 0}, 1e-3)}},
            {"square with a hole touching it at a vertex",
             {genRect(0, 0, 4, 4), genPolygon({Point{2, 0}, Point{1, 2}, Point{3, 2}})}},
            {"square with a round hole touching its side",
             {genRect(0, 0, 4, 4), reversedCopy(genCircle(Point{2, 1}, 1))}},
            {"touching squares, vertex", genTouchingSquares(2, 2)},
            {"circle with a hole circle touching at its top", {genCircle(Point{0, 0}, 3), reversedCopy(genCircle(Point{0, 2}, 1))}},
        };
        (void)eps8;
        for (const T& t : touch)
            for (int o = 0; o < 8; ++o)
                for (const FillRule rule : {FillRule::NonZero, FillRule::EvenOdd, FillRule::Positive}) {
                    const Paths in = orient8(t.in, o);
                    Report rep;
                    const Region R = makeRegion(in, rule, Options(), &rep);
                    ++touchCases;
                    const std::string name = std::string(t.name) + " orientation " + std::to_string(o) + " rule " +
                                             std::to_string(static_cast<int>(rule));
                    const bool ok = rep.status == Status::Ok && rep.attempt == 0;
                    if (!ok)
                        ++touchNotOk;
                    CHECK_MSG(ok, name + ": not Ok at attempt 0");
                    P4Counts before = c4;
                    checkStructure(R, rep.eps, c4);
                    const bool p4ok = c4.closed == before.closed && c4.simple == before.simple && c4.repeated == before.repeated &&
                                      c4.bulge == before.bulge && c4.shortSeg == before.shortSeg && c4.orient == before.orient &&
                                      c4.tree == before.tree && c4.start == before.start && c4.order == before.order &&
                                      c4.g12 == before.g12;
                    CHECK_MSG(p4ok, name + ": structure");
                    Transform quarter;
                    quarter.a = 0.0;
                    quarter.b = 1.0;
                    for (const Transform& tr : {quarter, Transform::mirrorX()}) {
                        const Region M = transformed(R, tr);
                        i1oracle::Result s;
                        i1oracle::check(M, s);
                        const bool tok = s.bad == 0 && s.repeated == 0 && M.size() == R.size();
                        if (!tok)
                            ++touchTransformBad;
                        CHECK_MSG(tok, name + ": the region moved by an exact transform breaks I1");
                    }
                }
    }

    // Closed pencils (open item): n lines through about one point, at
    // gaps of 0.1 to 3 eps, run in turn in both directions as one closed polygon, at random centres
    // and orientations, as the verifier's probes made them (pc_pencil: Rng(777), n in [10, 60],
    // four fill rules; and Rng(3), n in [20, 60], NonZero). The hard ones: two straight output
    // lines that could cross with no common end (#1 of the first, n = 38, EvenOdd), and two runs
    // that could be written over one stretch both ways (#124 of the second, n = 55). Every result
    // Ok at attempt 0 with the exact I1 oracle.
    long pencilCases = 0, pencilNotOk = 0;
    {
        const double e = tolerance(Box{-7, -7, 7, 7});
        for (int set = 0; set < 2; ++set) {
            Rng pr(set == 0 ? 777 : 3);
            const int count = set == 0 ? 60 : 125, nmin = set == 0 ? 10 : 20;
            for (int i = 0; i < count; ++i) {
                const int n = pr.range(nmin, 60);
                const double gap = pr.uniform(0.1, 3.0) * e;
                const Point c{pr.uniform(-1, 1) * 1e-3, pr.uniform(-1, 1) * 1e-3};
                const Paths ls = genPencil(n, c, 7, gap);
                std::vector<Point> pts;
                for (std::size_t k = 0; k < ls.size(); ++k) {
                    const Point a = ls[k].v.front().p, b = ls[k].v.back().p;
                    pts.push_back(k % 2 == 0 ? a : b);
                    pts.push_back(k % 2 == 0 ? b : a);
                }
                const int o = pr.range(0, 7);
                const Paths in = orient8(Paths{genPolygon(pts)}, o);
                for (const FillRule rule : {FillRule::NonZero, FillRule::EvenOdd, FillRule::Positive, FillRule::Negative}) {
                    if (set == 1 && rule != FillRule::NonZero)
                        continue;
                    Report rep;
                    const Region R = makeRegion(in, rule, Options(), &rep);
                    ++pencilCases;
                    const std::string name = "closed pencil set " + std::to_string(set) + " #" + std::to_string(i) + " n " +
                                             std::to_string(n) + " rule " + std::to_string(static_cast<int>(rule));
                    const bool ok = rep.status == Status::Ok && rep.attempt == 0;
                    if (!ok)
                        ++pencilNotOk;
                    CHECK_MSG(ok, name + ": not Ok at attempt 0");
                    i1oracle::Result s;
                    i1oracle::check(R, s);
                    CHECK_MSG(s.bad == 0 && s.repeated == 0, name + ": I1 (exact oracle)");
                    if (s.bad != 0 || s.repeated != 0)
                        ++pencilNotOk;
                }
            }
        }
    }

    // Two circles given as two half arcs through a common stored point T, in a random direction
    // (the verifier's q6_kiss). A circle split at its leftmost and rightmost points would lose T
    // as a vertex, and the loops could cross 4 eps from T; T must stay a vertex of both loops,
    // and P4 (with the exact I1 oracle) holds.
    long kissCases = 0, kissNoT = 0, kissNotOk = 0;
    {
        Rng kr(5);
        for (int i = 0; i < 300; ++i) {
            const Point T{kr.uniform(-3, 3), kr.uniform(-3, 3)};
            const double a = kr.uniform(0, 6.283185307179586), r1 = kr.uniform(0.1, 3), r2 = kr.uniform(0.1, 3);
            const Point u{std::cos(a), std::sin(a)};
            auto circ = [&](double r, double s) {
                Path p;
                p.closed = true;
                camclip::Vertex v;
                v.p = T;
                v.bulge = 1.0;
                p.v.push_back(v);
                v.p = Point{T.x + s * 2 * r * u.x, T.y + s * 2 * r * u.y};
                p.v.push_back(v);
                return p;
            };
            const Paths in{circ(r1, -1), circ(r2, 1)};
            Report rep;
            const Region R = makeRegion(in, FillRule::NonZero, Options(), &rep);
            ++kissCases;
            if (rep.status != Status::Ok || rep.attempt != 0)
                ++kissNotOk;
            long withT = 0;
            for (const Contour& C : R.contours())
                for (const auto& v : C.path.v)
                    if (samePoint(v.p, T))
                        ++withT;
            if (withT != 2)
                ++kissNoT;
            CHECK_MSG(withT == 2, "kissing circles " + std::to_string(i) + ": T is not a vertex of both loops");
            P4Counts before = c4;
            checkStructure(R, rep.eps, c4);
            CHECK_MSG(c4.simple == before.simple && c4.repeated == before.repeated && c4.tree == before.tree &&
                          c4.orient == before.orient && c4.g12 == before.g12,
                      "kissing circles " + std::to_string(i) + ": structure");
        }
    }

    // An outer loop that is a sliver as a whole (a strip 1.9 eps wide
    // and 20000 eps long) with a square bulb of 40 x 40 eps and a hole of 20 x 20 eps in it (the
    // verifier's q1_sliver_hole). The outer loop holds a kept loop, so it stays (dropped alone it
    // would leave the hole at depth 0): Ok at attempt 0, two loops, the bulb's points in.
    long sliverBad = 0;
    for (const double wf : {1.9, 1.95}) {
        const double eps = 1e-3, w = wf * eps, Ls = 20000 * eps, Rb = 20 * eps, h = 10 * eps;
        const Path outer = genPolygon({Point{0, 0}, Point{Ls, 0}, Point{Ls, -Rb}, Point{Ls + 2 * Rb, -Rb}, Point{Ls + 2 * Rb, Rb},
                                       Point{Ls, Rb}, Point{Ls, w}, Point{0, w}});
        const Path hole = genPolygon({Point{Ls + Rb - h, -h}, Point{Ls + Rb - h, h}, Point{Ls + Rb + h, h}, Point{Ls + Rb + h, -h}});
        for (const FillRule rule : {FillRule::NonZero, FillRule::EvenOdd, FillRule::Positive}) {
            Options o;
            o.eps = eps;
            Report rep;
            const Region R = makeRegion(Paths{outer, hole}, rule, o, &rep);
            const Point inBulb{Ls + Rb / 4, Rb * 0.75}, inHole{Ls + Rb, 0.0};
            const bool ok = rep.status == Status::Ok && rep.attempt == 0 && R.size() == 2 && R[1].parent == 0 &&
                            refWinding(R.paths(), inBulb) != 0 && refWinding(R.paths(), inHole) == 0;
            if (!ok)
                ++sliverBad;
            CHECK_MSG(ok, "sliver outer loop with a hole, width " + std::to_string(wf) + " eps: status " +
                              std::to_string(static_cast<int>(rep.status)) + " attempt " + std::to_string(rep.attempt) + ", " +
                              std::to_string(R.size()) + " loops");
            P4Counts before = c4;
            checkStructure(R, rep.eps, c4);
            CHECK_MSG(c4.simple == before.simple && c4.tree == before.tree && c4.orient == before.orient && c4.g12 == before.g12,
                      "sliver outer loop with a hole: structure");
        }
        // The strip alone is a sliver and goes (G12): nothing inside it is kept.
        Options o;
        o.eps = eps;
        Report rep;
        const Path strip = genPolygon({Point{0, 0}, Point{Ls, 0}, Point{Ls, w}, Point{0, w}});
        const Region S = makeRegion(Paths{strip}, FillRule::NonZero, o, &rep);
        const bool gone = rep.status == Status::Ok && rep.attempt == 0 && S.empty() && rep.droppedSlivers == 1;
        if (!gone)
            ++sliverBad;
        CHECK_MSG(gone, "a strip " + std::to_string(wf) + " eps wide is not dropped as a sliver");
    }
    std::printf("touching cases %ld (not Ok at attempt 0: %ld, transforms breaking I1: %ld); kissing circles through a stored "
                "point %ld (T missing %ld, not Ok at attempt 0 %ld); sliver regressions wrong %ld\n",
                touchCases, touchNotOk, touchTransformBad, kissCases, kissNoT, kissNotOk, sliverBad);
    GUARANTEE("P4 touching catalogue in 8 orientations: results not Ok at attempt 0", static_cast<double>(touchNotOk), 0.0);
    std::printf("closed pencils: %ld makeRegion calls\n", pencilCases);
    GUARANTEE("P4 closed pencils: results not Ok at attempt 0 or breaking I1", static_cast<double>(pencilNotOk), 0.0);
    GUARANTEE("P4 touching catalogue: exact quarter turn or mirror of a result breaking I1", static_cast<double>(touchTransformBad), 0.0);
    GUARANTEE("P4 kissing circles through a stored point T: T not a vertex of both loops", static_cast<double>(kissNoT), 0.0);
    GUARANTEE("P4 kissing circles through a stored point T: not Ok at attempt 0", static_cast<double>(kissNotOk), 0.0);
    GUARANTEE("G12 sliver regressions (outer sliver with a kept hole; strip alone) wrong", static_cast<double>(sliverBad), 0.0);

    GUARANTEE("P4 G1 loops not closed or under two vertices", static_cast<double>(c4.closed), 0.0);
    GUARANTEE("P4 I1 loops that pass a stored point twice (exact)", static_cast<double>(c4.repeated), 0.0);
    GUARANTEE("P4 I1 output segments that cross or share a stretch (all-pairs oracle)", static_cast<double>(c4.simple), 0.0);
    GUARANTEE("P4 bulges beyond 1", static_cast<double>(c4.bulge), 0.0);
    GUARANTEE("P4 segments whose chord is at or under eps / 2", static_cast<double>(c4.shortSeg), 0.0);
    GUARANTEE("P4 I2 loops with the orientation of the other parity", static_cast<double>(c4.orient), 0.0);
    GUARANTEE("P4 tree: parents not one level up, or containment not the ancestors", static_cast<double>(c4.tree), 0.0);
    GUARANTEE("P4 3.4 start vertices not the least in (x, y)", static_cast<double>(c4.start), 0.0);
    GUARANTEE("P4 3.4 contours not in pre-order with siblings by start", static_cast<double>(c4.order), 0.0);
    GUARANTEE("P4 G12 loops with |area| <= eps * length and no loop inside them", static_cast<double>(c4.g12), 0.0);
    GUARANTEE("P27 G14 results that differ (warm twice, and fresh workspace)", static_cast<double>(p27), 0.0);
    GUARANTEE("G14 results not scaled exactly by 2^k", static_cast<double>(g14scale), 0.0);
    std::printf("G14 scaling: %ld scaled results, %ld scalings left out (the scaled input outside the domain)\n", scaled, outOfDomain);
    GUARANTEE("G14 results not translated with the input (to the rounding)", static_cast<double>(g14trans), 0.0);
    const long long kernelErrors = detail::xKernelErrors() - kernelErrors0;
    GUARANTEE("G1 kernel errors over the run", static_cast<double>(kernelErrors), 0.0);
    GUARANTEE("G14 translation: largest bulge difference (a stated tolerance of 1e-9, not derived)", g14worstBulge, 1e-9);
    std::printf("G14 translation: %ld output bulges not equal bit for bit (within the tolerance, reported)\n", g14bulges);
    GUARANTEE("G14 translation: largest point error, in ulps of the translated coordinate", g14worstUlps, 1.0);
    std::printf("%ld cases, %ld simple loops passed through; %ld loops with disjoint boxes; %ld cases with one segment cut, "
                "%ld untouched segments; %ld scaled and %ld translated results; I1 pairs of segments decided exactly %ld; loops "
                "with |area| <= eps * length kept because a kept loop lies inside them %ld\n",
                args.count, passThrough, disjointLoops, cutCases, untouched, scaled, translatedN, c4.pairs, c4.slivers - c4.g12);
    return finish();
}
