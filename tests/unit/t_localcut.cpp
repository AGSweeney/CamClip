// CamClip v1. SPDX-License-Identifier: MIT
//
// The local difference (src/boolean/localcut.h): the loops of the subject that the clip does not
// come near stay out of the arrangement.
//
//   L1  fixed cases: a plate of 40 slots cut once more (the loops that stay out counted, each bit
//       for bit in the result); a cut that closes a C-shaped hole round another hole (that hole
//       ends in an island); nested loops to depth 4 with the cut at every depth; a cut in a hole, a
//       cut that covers holes, a cut that covers the subject; a hole 0 to 100 eps from the cut and
//       from a hole that the cut meets.
//   L2  random subjects (plates on a grid with holes, islands, holes in islands, holes that touch
//       at a vertex, outlines of many segments) under chains of random cuts (stadiums, discs,
//       rings, two pieces, polygons), at scales 2^-10 to 2^10 and away from the origin. Every
//       difference is made with and without the local path: Ok at attempt 0, the structure (P4)
//       of the local result and, every fourth cut, its membership (G3), the same number of loops, and the xor area
//       of the two within 8 eps times the perimeters.
//   L3  a failed check (attempt 2 or 3) gives a result with no loop that stayed out; a subject
//       that is a Fallback, or has another eps, gives the result of the whole difference.
//   L4  the difference in a window (src/boolean/windowcut.h): long outlines (bars with a profile of
//       lines and arcs, combs, spirals of a band, walls 0 to 100 eps apart, with and without holes)
//       under chains of cuts, compared as in L2, and the vertices of the two results with each other.
//
// Arguments: seed, count (random subjects).

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

#include "arr/topology.h"
#include "boolean/fastpath.h"
#include "boolean/localcut.h"
#include "boolean/windowcut.h"
#include "boolean_oracle.h"
#include "camclip/boolean.h"
#include "check.h"
#include "core/region_access.h"
#include "gen.h"
#include "oracle.h"

using namespace camclip;
using namespace camclip::test;
using namespace boolcheck;

namespace {

P4Counts g4;
G3Stats g3s;
long g_cuts = 0, g_local = 0, g_kept = 0, g_window = 0, g_same = 0;
long g_reason[32] = {0};
long g_compared = 0, g_unlike = 0;         // results of the same loop sizes, and not
double g_far = 0.0;                        // the farthest two vertices of the same place, in eps

// The vertices of the two results set against each other, loop by loop.
void compareVertices(const Region& R, const Region& W, double eps)
{
    bool like = R.size() == W.size();
    for (std::size_t i = 0; like && i < R.size(); ++i)
        like = R[i].path.v.size() == W[i].path.v.size() && R[i].parent == W[i].parent;
    ++(like ? g_compared : g_unlike);
    if (!like)
        return;
    for (std::size_t i = 0; i < R.size(); ++i) {
        // The start of a loop, its smallest vertex, can differ where two are alike but for the last
        // bits: from the vertex nearest to the start.
        const std::vector<camclip::Vertex>&a = R[i].path.v, &b = W[i].path.v;
        std::size_t k = 0;
        for (std::size_t j = 1; j < b.size(); ++j)
            if (std::hypot(b[j].p.x - a[0].p.x, b[j].p.y - a[0].p.y) < std::hypot(b[k].p.x - a[0].p.x, b[k].p.y - a[0].p.y))
                k = j;
        for (std::size_t j = 0; j < a.size(); ++j) {
            const Point q = b[(j + k) % b.size()].p;
            g_far = std::max(g_far, std::hypot(a[j].p.x - q.x, a[j].p.y - q.y) / eps);
        }
    }
}

bool clean(const Report& r) { return r.status == Status::Ok && r.attempt == 0 && r.fanTies == 0; }

Region region(const Paths& loops)
{
    Report rep;
    Region R = makeRegion(loops, FillRule::EvenOdd, Options(), &rep);
    CHECK_MSG(clean(rep), "operand not Ok at attempt 0");
    return R;
}

Region whole(const Region& A, const Region& B, const Options& opt = Options(), Report* rep = nullptr)
{
    detail::setLocalCutForTest(false);
    detail::setWindowCutForTest(false);
    const Region R = subtract(A, B, opt, rep);
    detail::setLocalCutForTest(true);
    detail::setWindowCutForTest(true);
    return R;
}

int holesOf(const Region& R)
{
    int n = 0;
    for (const Contour& c : R.contours())
        n += c.isHole() ? 1 : 0;
    return n;
}

// One difference both ways. Returns the local result; *local: whether the local path made it.
Region cut(const Region& A, const Region& B, const std::string& what, Rng& rng, int points, Report* out = nullptr,
           bool* local = nullptr, const Options& opt = Options())
{
    const detail::LocalCutCounts before = detail::localCutCounts();
    const detail::WindowCutCounts w0 = detail::windowCutCounts();
    Report rep, rw;
    const Region R = subtract(A, B, opt, &rep);
    const detail::LocalCutCounts after = detail::localCutCounts();
    const Region W = whole(A, B, opt, &rw);
    ++g_cuts;
    const detail::WindowCutCounts w1 = detail::windowCutCounts();
    if (w1.refused > w0.refused)
        ++g_reason[w1.reason];
    g_window += w1.made - w0.made;
    const bool made = after.made > before.made || w1.made > w0.made;
    if (made) {
        ++g_local;
        g_kept += rep.bypassedContours;
    }
    CHECK_MSG(after.refused == before.refused, what + ": the local result was refused");
    CHECK_MSG(clean(rep) && clean(rw), what + ": not Ok at attempt 0");
    CHECK_MSG(rep.eps == rw.eps && R.tolerance() == W.tolerance(), what + ": eps");
    const P4Counts p4 = g4;
    checkStructure(R, rep.eps, g4);
    CHECK_MSG(g4.faults() == p4.faults(), what + ": structure (P4)");
    g_same += sameLoops(R, W) ? 1 : 0;
    // What the window takes over without measuring it again is what a full finish gives.
    Region full = R;
    RegionAccess::finish(full);
    bool asFinished = sameLoops(R, full);
    for (std::size_t i = 0; asFinished && i < R.size(); ++i)
        asFinished = R[i].area == full[i].area && R[i].parent == full[i].parent && R[i].depth == full[i].depth &&
                     R[i].bounds.xmin == full[i].bounds.xmin && R[i].bounds.xmax == full[i].bounds.xmax &&
                     R[i].bounds.ymin == full[i].bounds.ymin && R[i].bounds.ymax == full[i].bounds.ymax;
    CHECK_MSG(asFinished, what + ": not as a full finish leaves it");
    compareVertices(R, W, rep.eps);
    // As many holes too: a piece that hangs by points alone is an outer loop, not one with a hole.
    CHECK_MSG(holesOf(R) == holesOf(W), what + ": holes");
    CHECK_MSG(R.size() == W.size(), what + ": " + std::to_string(R.size()) + " loops, the whole difference " + std::to_string(W.size()));
    Report rx;
    Options ox;
    ox.eps = rep.eps;
    const Region X = exclusiveOr(R, W, ox, &rx);
    GUARANTEE("L xor area of the local and the whole difference / (8 eps perimeter)",
              X.area() / (8.0 * rep.eps * (perimeter(R) + perimeter(W)) + 1e-300), 1.0);
    const Paths a = A.paths(), b = B.paths();
    std::string fault;
    if (points > 0)
        g3(a, b, R, rep.eps, rng, points, RegionOp{&a, &b, BoolOp::Difference}, g3s, &fault);
    CHECK_MSG(fault.empty(), what + ": " + fault);
    if (out)
        *out = rep;
    if (local)
        *local = made;
    return R;
}

Path stadium(Point a, Point b, double r)
{
    const double dx = b.x - a.x, dy = b.y - a.y, d = std::hypot(dx, dy);
    const double nx = -dy / d * r, ny = dx / d * r;
    Path p;
    p.closed = true;
    auto add = [&](double x, double y, double bulge) {
        camclip::Vertex v;
        v.p = Point{x, y};
        v.bulge = bulge;
        p.v.push_back(v);
    };
    add(a.x - nx, a.y - ny, 0.0);
    add(b.x - nx, b.y - ny, 1.0);
    add(b.x + nx, b.y + ny, 0.0);
    add(a.x + nx, a.y + ny, 1.0);
    return p;
}

// A polygon of n vertices round a rectangle, in and out by d.
Path rough(double x0, double y0, double x1, double y1, int n, double d, Rng& rng)
{
    std::vector<Point> v;
    for (int side = 0; side < 4; ++side)
        for (int i = 0; i < n; ++i) {
            const double t = static_cast<double>(i) / n, w = i == 0 ? 0.0 : rng.uniform(0.0, d);
            switch (side) {
            case 0: v.push_back(Point{x0 + t * (x1 - x0), y0 + w}); break;
            case 1: v.push_back(Point{x1 - w, y0 + t * (y1 - y0)}); break;
            case 2: v.push_back(Point{x1 - t * (x1 - x0), y1 - w}); break;
            default: v.push_back(Point{x0 + w, y1 - t * (y1 - y0)}); break;
            }
        }
    return genPolygon(v);
}

Path placed(Path p, int e, double ox, double oy)
{
    const double s = std::ldexp(1.0, e);
    for (camclip::Vertex& v : p.v)
        v.p = Point{s * (v.p.x + ox), s * (v.p.y + oy)};
    return p;
}

Paths placed(Paths ps, int e, double ox, double oy)
{
    for (Path& p : ps)
        p = placed(p, e, ox, oy);
    return ps;
}

bool holdsLoop(const Region& R, const Contour& c)
{
    for (const Contour& d : R.contours()) {
        bool same = d.path.v.size() == c.path.v.size();
        for (std::size_t j = 0; same && j < c.path.v.size(); ++j)
            same = sameBitsD(c.path.v[j].p.x, d.path.v[j].p.x) && sameBitsD(c.path.v[j].p.y, d.path.v[j].p.y) &&
                   sameBitsD(c.path.v[j].bulge, d.path.v[j].bulge);
        if (same)
            return true;
    }
    return false;
}

void fixed(Rng& rng)
{
    // 40 slots and the plate, one slot more: the plate and the slots stay out.
    {
        Paths p{genRect(0, 0, 24, 86)};
        for (int k = 0; k < 40; ++k)
            p.push_back(stadium(Point{2, 2.0 + 2.0 * k}, Point{22, 2.0 + 2.0 * k}, 0.5));
        const Region A = region(p);
        Report rep;
        bool local = false;
        const Region R = cut(A, region(Paths{stadium(Point{2, 82}, Point{22, 82}, 0.5)}), "40 slots", rng, 200, &rep, &local);
        CHECK_MSG(local && rep.bypassedContours == 41, "40 slots: bypassed " + std::to_string(rep.bypassedContours));
        CHECK(R.size() == 42 && R[0].parent == -1);
        bool all = true;
        for (const Contour& c : A.contours())
            all = all && holdsLoop(R, c);
        CHECK_MSG(all, "40 slots: every loop that stayed out bit for bit (G15)");
        // Along slot 20, over its edge: slot 20 enters, the other 39 and the plate stay out.
        cut(A, region(Paths{stadium(Point{5, 42.2}, Point{15, 42.2}, 0.5)}), "over slot 20", rng, 200, &rep, &local);
        CHECK_MSG(local && rep.bypassedContours == 40, "over slot 20: bypassed " + std::to_string(rep.bypassedContours));
        // Over the edge of the plate: the plate and nothing else enters.
        cut(A, region(Paths{stadium(Point{-1, 41}, Point{1, 41}, 0.3)}), "over the edge", rng, 200, &rep, &local);
        CHECK_MSG(local && rep.bypassedContours == 40, "over the edge: bypassed " + std::to_string(rep.bypassedContours));
        // Over everything, and beside everything.
        CHECK(cut(A, region(Paths{genRect(-1, -1, 25, 87)}), "over all", rng, 200).empty());
        CHECK(sameLoops(cut(A, region(Paths{genRect(30, 0, 31, 1)}), "beside", rng, 200), A));
        // Inside slot 10: nothing is removed.
        cut(A, region(Paths{genCircle(Point{10, 22}, 0.2)}), "in a slot", rng, 200, &rep, &local);
        CHECK(local && rep.bypassedContours == 41);
    }
    // A C-shaped hole with holes in its mouth's room, closed by the cut: they end in an island.
    {
        Paths p{genRect(0, 0, 30, 30)};
        p.push_back(genPolygon({Point{5, 5}, Point{20, 5}, Point{20, 7}, Point{7, 7}, Point{7, 18}, Point{20, 18}, Point{20, 20}, Point{5, 20}}));
        for (int i = 0; i < 4; ++i)
            p.push_back(genCircle(Point{10.0 + 2.0 * i, 12}, 0.5));
        for (int i = 0; i < 4; ++i)
            p.push_back(genCircle(Point{4.0 + 6.0 * i, 26}, 0.5));
        const Region A = region(p);
        Report rep;
        bool local = false;
        const Region R = cut(A, region(Paths{genRect(19, 4, 21, 21)}), "closing a C", rng, 400, &rep, &local);
        int islands = 0, inner = 0;
        for (const Contour& c : R.contours()) {
            islands += c.depth == 2 ? 1 : 0;
            inner += c.depth == 3 ? 1 : 0;
        }
        CHECK_MSG(local && rep.bypassedContours == 9 && islands == 1 && inner == 4,
                  "closing a C: bypassed " + std::to_string(rep.bypassedContours) + " islands " + std::to_string(islands) + " in it " +
                      std::to_string(inner));
    }
    // Rings to depth 4, small holes or islands beside each, the cut at every depth.
    {
        Paths p;
        for (int d = 0; d < 5; ++d)
            p.push_back(genRect(6 * d, 6 * d, 100 - 6 * d, 100 - 6 * d));
        for (int d = 0; d < 5; ++d)
            for (int i = 0; i < 6; ++i)
                p.push_back(genCircle(Point{40.0 + 4.0 * i, 6.0 * d + 3.0}, 1.0));
        const Region A = region(p);
        for (int d = -1; d < 5; ++d)
            for (double w : {1.0, 14.0}) {
                bool local = false;
                cut(A, region(Paths{genRect(20 + 6.0 * d, 70 - w, 20 + 6.0 * d + 0.5 * w, 70)}),
                    "nested " + std::to_string(d) + " width " + std::to_string(w), rng, 300, nullptr, &local);
                cut(A, region(Paths{genCircle(Point{6.0 * d + 3.0, 50}, 0.25 * w)}),
                    "nested disc " + std::to_string(d) + " width " + std::to_string(w), rng, 300);
            }
    }
    // A hole at 0 to 100 eps from the cut, and from a hole that the cut meets; the edge of the
    // plate as near. The result is the whole difference's at every distance.
    for (double k : {0.0, 0.25, 0.5, 1.0, 2.0, 4.0, 7.9, 8.1, 16.0, 31.0, 33.0, 64.0, 100.0})
        for (int form = 0; form < 3; ++form) {
            const double eps = std::ldexp(1.0, -26);           // of a box of half diagonal 64
            const double g = k * eps;
            Paths p{genRect(0, 0, 80, 80)};
            for (int i = 0; i < 6; ++i)
                p.push_back(genCircle(Point{10.0 + 10.0 * i, 70}, 2.0));
            Path c = genRect(30, 30, 40, 40);
            if (form == 0)
                p.push_back(genRect(40 + g, 32, 45, 38));
            else if (form == 1) {
                p.push_back(genRect(38, 32, 50, 38));
                if (k >= 8.0)
                    p.push_back(genRect(50 + g, 30, 55, 40));
            } else
                c = genRect(g, 30, 10, 40);
            const Region A = region(p);
            CHECK(A.tolerance() == eps);
            detail::setLocalCutForTest(true);
            const Region B = region(Paths{c});
            Report rep, rw;
            const Region R = subtract(A, B, Options(), &rep);
            const Region W = whole(A, B, Options(), &rw);
            const std::string what = "near " + std::to_string(k) + " eps form " + std::to_string(form);
            CHECK_MSG(rep.status == rw.status && rep.status == Status::Ok && R.size() == W.size(), what);
            checkStructure(R, rep.eps, g4);
            const Paths a = A.paths(), b = B.paths();
            std::string fault;
            g3(a, b, R, rep.eps, rng, 200, RegionOp{&a, &b, BoolOp::Difference}, g3s, &fault);
            CHECK_MSG(fault.empty(), what + ": " + fault);
        }
    CHECK_MSG(g4.faults() == 0, "L1: structure (P4)");
}

// ---- L2.

void feature(Paths& p, double x, double y, Rng& rng)
{
    // In the cell [x, x + 10]^2.
    const double cx = x + 5, cy = y + 5;
    switch (rng.range(0, 8)) {
    case 0: p.push_back(genCircle(Point{cx, cy}, rng.uniform(0.5, 4.5))); break;
    case 1: p.push_back(genRoundedRect(Point{cx, cy}, rng.uniform(2, 4.5), rng.uniform(2, 4.5), rng.uniform(0.2, 1.5))); break;
    case 2: p.push_back(stadium(Point{x + 2, y + rng.uniform(2, 8)}, Point{x + 8, y + rng.uniform(2, 8)}, rng.uniform(0.2, 1.5))); break;
    case 3:                                                                     // an island in a hole
        p.push_back(genRect(x + 1, y + 1, x + 9, y + 9));
        p.push_back(genCircle(Point{cx, cy}, rng.uniform(1, 3.5)));
        break;
    case 4:                                                                     // a hole in the island
        p.push_back(genCircle(Point{cx, cy}, 4.5));
        p.push_back(genRoundedRect(Point{cx, cy}, 2.5, 2.5, 0.5));
        p.push_back(genCircle(Point{cx, cy}, 1.0));
        break;
    case 5:                                                                     // touching at a vertex
        p.push_back(genRect(x + 1, y + 1, cx, cy));
        p.push_back(genRect(cx, cy, x + 9, y + 9));
        break;
    case 6: p.push_back(rough(x + 1, y + 1, x + 9, y + 9, rng.range(2, 6), 1.0, rng)); break;
    case 7:                                                                     // a C with a hole in it
        p.push_back(genPolygon({Point{x + 1, y + 1}, Point{x + 8, y + 1}, Point{x + 8, y + 2}, Point{x + 2, y + 2}, Point{x + 2, y + 8},
                                Point{x + 8, y + 8}, Point{x + 8, y + 9}, Point{x + 1, y + 9}}));
        p.push_back(genCircle(Point{cx, cy}, 1.0));
        break;
    default: break;
    }
}

Paths randomCut(double w, double h, Rng& rng)
{
    const Point c{rng.uniform(-3, w + 3), rng.uniform(-3, h + 3)};
    const double size = rng.coin(0.8) ? rng.uniform(0.3, 6.0) : rng.uniform(6.0, 25.0);
    const double th = rng.uniform(0.0, 6.2831853), r = rng.uniform(0.1, 2.0);
    switch (rng.range(0, 7)) {
    case 0: return Paths{genCircle(c, 0.5 * size)};
    case 1: return Paths{genCircle(c, 0.5 * size + 0.5), genCircle(c, 0.5 * size)};                       // a ring
    case 2: return Paths{genRect(c.x, c.y, c.x + size, c.y + r)};
    case 3: {                                                                   // on the lines of the grid
        const double x = 10.0 * std::floor(c.x / 10.0) + 1.0, y = 10.0 * std::floor(c.y / 10.0) + 1.0;
        return Paths{genRect(x, y, x + 8.0, y + rng.range(1, 8))};
    }
    case 4: return Paths{genCircle(c, 0.4 * r + 0.1), genRect(c.x + size, c.y, c.x + size + r, c.y + r)};   // two pieces
    default: return Paths{stadium(c, Point{c.x + size * std::cos(th), c.y + size * std::sin(th)}, r)};
    }
}

void randomSubjects(Rng& root, int count)
{
    for (int k = 0; k < count; ++k) {
        Rng rng = root.fork(static_cast<std::uint64_t>(k));
        const int nx = rng.range(2, 6), ny = rng.range(1, 5);
        const double w = 10.0 * nx, h = 10.0 * ny;
        Paths p;
        if (rng.coin())
            p.push_back(genRect(-1, -1, w + 1, h + 1));
        else
            p.push_back(rough(-2, -2, w + 2, h + 2, rng.range(1, 20), 1.9, rng));
        for (int i = 0; i < nx; ++i)
            for (int j = 0; j < ny; ++j)
                feature(p, 10.0 * i, 10.0 * j, rng);
        if (rng.coin(0.3))                                                      // a second plate
            p.push_back(genRect(w + 5, 0, w + 15, h));
        const int e = rng.range(-10, 10);
        const bool far = rng.coin(0.2);
        const double ox = far ? 1048576.0 : 0.0, oy = far ? -524288.0 : 0.0;
        Region A = region(placed(p, e, ox, oy));
        Options opt;
        if (rng.coin(0.2))
            opt.eps = 4.0 * A.tolerance();
        const int cuts = 6;
        for (int i = 0; i < cuts && !A.empty(); ++i) {
            const Region B = region(placed(randomCut(w, h, rng), e, ox, oy));
            A = cut(A, B, "subject " + std::to_string(k) + " cut " + std::to_string(i), rng, (i + k) % 4 == 0 ? 40 : 0, nullptr, nullptr, opt);
        }
    }
}

// ---- L4.

Path loopOfPoints(const std::vector<Point>& v, const std::vector<double>& h)
{
    Path p;
    p.closed = true;
    for (std::size_t i = 0; i < v.size(); ++i) {
        camclip::Vertex x;
        x.p = v[i];
        x.bulge = h[i];
        p.v.push_back(x);
    }
    return p;
}

// A bar of length L whose top is a profile of n steps.
Path profileBar(double L, int n, Rng& rng)
{
    std::vector<Point> v{Point{0, 0}, Point{L, 0}};
    std::vector<double> h{0.0, 0.0};
    double y = rng.uniform(8, 12);
    const bool grid = rng.coin();
    for (int i = 0; i <= n; ++i) {
        const double x = L * (1.0 - static_cast<double>(i) / n);
        switch (rng.range(0, 3)) {
        case 0: break;                                                          // level
        case 1: y = std::max(4.0, std::min(16.0, y + rng.uniform(-1, 1))); break;
        default: y = std::max(4.0, std::min(16.0, y + 0.25 * rng.range(-2, 2))); break;
        }
        const double w = grid ? std::round(4.0 * y) / 4.0 : y;
        v.push_back(Point{x, w});
        h.push_back(rng.coin(0.4) ? rng.uniform(-0.3, 0.3) : 0.0);
        if (rng.coin(0.2) && i < n) {                                           // a step straight up or down
            y = std::max(4.0, std::min(16.0, y + rng.uniform(0.5, 2)));
            h.back() = 0.0;
            v.push_back(Point{x, y});
            h.push_back(0.0);
        }
    }
    h.back() = 0.0;
    return loopOfPoints(v, h);
}

// A comb of n teeth, the gaps g wide.
Path comb(int n, double g, double height, bool round)
{
    std::vector<Point> v{Point{0, -2}, Point{2.0 * n, -2}};
    std::vector<double> h{0.0, 0.0};
    for (int i = n - 1; i >= 0; --i) {
        v.push_back(Point{2.0 * i + 2.0 - (i == n - 1 ? 0.0 : g), height});
        h.push_back(round ? 0.6 : 0.0);
        v.push_back(Point{2.0 * i, height});
        h.push_back(0.0);
        if (i > 0) {
            v.push_back(Point{2.0 * i, 0});
            h.push_back(0.0);
            v.push_back(Point{2.0 * i - g, 0});
            h.push_back(0.0);
        }
    }
    return loopOfPoints(v, h);
}

// A band wound `turns` times, of segments of 15 degrees.
Path spiral(double turns, double width, double pitch)
{
    std::vector<Point> in, v;
    const int n = static_cast<int>(24 * turns);
    for (int i = 0; i <= n; ++i) {
        const double t = i * 3.141592653589793 / 12.0, q = 4.0 + pitch * i / 24.0;
        v.push_back(Point{(q + width) * std::cos(t), (q + width) * std::sin(t)});
        in.push_back(Point{q * std::cos(t), q * std::sin(t)});
    }
    v.insert(v.end(), in.rbegin(), in.rend());
    return loopOfPoints(v, std::vector<double>(v.size(), 0.0));
}

// Cuts that random outlines seldom make.
void windowCases(Rng& rng)
{
    // An arc of the outline through a corner of the window, past the clip: two ports of one segment.
    for (int k = 0; k < 4; ++k) {
        std::vector<Point> v{Point{28.2, -11.85}, Point{-11.8, 28.15}};
        std::vector<double> h{0.1, 0.0};
        for (int i = 0; i <= 40; ++i)
            v.push_back(Point{-30.0 - (i % 2), 28.15 - 58.0 * i / 40.0});
        v.push_back(Point{28.2, -30});
        h.resize(v.size(), 0.0);
        const int e = 7 * k - 10;
        const Region A = region(placed(Paths{loopOfPoints(v, h)}, e, 0, 0));
        const long made = detail::windowCutCounts().made;
        const Region R = cut(A, region(placed(Paths{genRect(0, 0, 10, 10)}, e, 0, 0)), "arc through a corner", rng, 200);
        CHECK_MSG(detail::windowCutCounts().made == made + 1, "arc through a corner: not in a window");
        CHECK_MSG(R.size() == 2, "arc through a corner: loops");
    }
    // A slot opens a hole that touches a second one, which touches the outline far from the slot:
    // the plate is in two pieces. Without the second hole it is in one, and the window serves.
    for (int two = 0; two < 2; ++two) {
        std::vector<Point> v{Point{0, 0}, Point{20, 0}, Point{40, 0.5}};
        for (int i = 0; i <= 60; ++i)
            v.push_back(Point{40.0 - 40.0 * i / 60.0, 20.0 + (i % 2)});
        Paths p{loopOfPoints(v, std::vector<double>(v.size(), 0.0)),
                loopOfPoints({Point{20, 8}, Point{23, 12}, Point{17, 12}}, {0, 0, 0})};
        if (two)
            p.push_back(loopOfPoints({Point{20, 0}, Point{22, 4}, Point{20, 8}, Point{18, 4}}, {0, 0, 0, 0}));
        const long made = detail::windowCutCounts().made;
        const Region R = cut(region(p), region(Paths{genRect(19, 11, 21, 25)}), "slot into touching holes", rng, 200);
        CHECK_MSG(R.size() == (two ? 2u : 1u) && holesOf(R) == 0, "slot into touching holes: pieces");
        CHECK_MSG(two || detail::windowCutCounts().made == made + 1, "slot into a hole: not in a window");
    }
}

// A slot that ends at a corner of a hole: the boundary passes that point twice, once from each side
// of the window, and is cut there into the outline and the hole.
void slotToCorner(Rng& rng)
{
    std::vector<Point> v{Point{0, 0}, Point{60, 0}};
    for (int i = 0; i <= 60; ++i)
        v.push_back(Point{60.0 - i, 40.0 + (i % 2)});
    const Region A = region(Paths{loopOfPoints(v, std::vector<double>(v.size(), 0.0)),
                                  loopOfPoints({Point{30, 8}, Point{33, 12}, Point{50, 12}, Point{50, 35}, Point{10, 35}, Point{10, 12}, Point{27, 12}},
                                               std::vector<double>(7, 0.0))});
    const long made = detail::windowCutCounts().made;
    const Region R = cut(A, region(Paths{genRect(28, -1, 32, 8)}), "slot to a corner", rng, 200);
    CHECK_MSG(detail::windowCutCounts().made == made + 1, "slot to a corner: not in a window");
    CHECK_MSG(R.size() == 2 && holesOf(R) == 1, "slot to a corner: loops");
}

// The steps by themselves: with no clip the region comes back as it was, and a result inside the
// window that crosses a segment of the subject there is refused.
void windowSteps()
{
    std::vector<Point> v{Point{0, 0}, Point{60, 0}};
    v.push_back(Point{60, 10});
    for (int i = 0; i <= 60; ++i)
        v.push_back(Point{20.0 - i / 3.0, 10.0 + (i % 2)});
    const Region A = region(Paths{loopOfPoints(v, std::vector<double>(v.size(), 0.0))});
    const double eps = A.tolerance();
    detail::WindowCut plan;
    CHECK_MSG(detail::planWindowCut(A, Box{38, 4, 42, 14}, eps, plan), "steps: no window");
    Region inside = region(plan.paths), out;
    CHECK_MSG(detail::assembleWindowCut(inside, A, plan, eps, out) && sameLoops(out, A), "steps: not as it was");
    Region bad = region(Paths{plan.paths[0]});
    Contour c = bad.contours()[0];
    c.path = loopOfPoints({Point{40, 9.9}, Point{40.1, 10.1}, Point{40.2, 9.9}}, {0, 0, 0});
    c.bounds = Box{40, 9.9, 40.2, 10.1};
    c.area = -0.02;
    c.parent = 0;
    c.depth = 1;
    RegionAccess::contours(bad).push_back(c);
    CHECK_MSG(!detail::assembleWindowCut(bad, A, plan, eps, out) && detail::windowCutCounts().reason == 16,
              "steps: a hole across the outline was not refused");
}

void longOutlines(Rng& root, int count)
{
    const long made0 = detail::windowCutCounts().made;
    const long cuts0 = g_cuts;
    for (int k = 0; k < count; ++k) {
        Rng rng = root.fork(0x40000000u + static_cast<std::uint64_t>(k));
        Paths p;
        double w = 0, x0 = 0, y0 = 0, h = 0;
        switch (k % 4) {
        case 0: {
            w = rng.uniform(40, 120), h = 16;
            p.push_back(profileBar(w, rng.range(40, 250), rng));
            for (int i = rng.range(0, 8); i > 0; --i)
                p.push_back(genCircle(Point{5.0 + (w - 10.0) * i / 9.0, 2.0}, rng.uniform(0.3, 1.5)));
            break;
        }
        case 1: {
            const double gaps[8] = {1.0, 0.5, 0.01, 1e-5, 2e-6, 4e-7, 1e-7, 3e-8};
            const int n = rng.range(10, 40);
            w = 2.0 * n, h = 10;
            p.push_back(comb(n, gaps[rng.range(0, 7)], h, rng.coin()));
            break;
        }
        case 2:
            p.push_back(spiral(rng.uniform(1.5, 5), rng.uniform(0.2, 0.9), 1.0));
            x0 = y0 = -9, w = h = 18;
            break;
        default:
            w = 60, h = 40;
            p.push_back(rough(0, 0, w, h, rng.range(15, 60), 2.0, rng));
            p.push_back(rough(5, 5, 28, 35, rng.range(8, 40), 2.0, rng));
            p.push_back(rough(8, 8, 25, 32, rng.range(8, 40), 1.0, rng));
            p.push_back(rough(32, 5, 55, 35, rng.range(8, 40), 2.0, rng));
            break;
        }
        const int e = rng.range(-10, 10);
        const bool far = rng.coin(0.2);
        const double ox = far ? 4096.0 : 0.0, oy = far ? -2048.0 : 0.0;
        Report made;
        Region A = makeRegion(placed(p, e, ox, oy), FillRule::EvenOdd, Options(), &made);
        if (made.status != Status::Ok || made.attempt != 0)
            continue;
        for (int i = 0; i < 8 && !A.empty(); ++i) {
            Paths q;
            if (rng.coin(0.4)) {                                                // along an edge of it
                const Contour& c = A[static_cast<std::size_t>(rng.range(0, static_cast<int>(A.size()) - 1))];
                const std::size_t j = static_cast<std::size_t>(rng.range(0, static_cast<int>(c.path.v.size()) - 1));
                const Point a = c.path.v[j].p, b = c.path.v[(j + 1) % c.path.v.size()].p;
                const double s = std::ldexp(1.0, -e), d = rng.uniform(0.1, 2.0);
                const double X0 = std::min(a.x, b.x) * s - ox, X1 = std::max(a.x, b.x) * s - ox, Y = a.y * s - oy;
                q = Paths{genRect(X0 - (rng.coin() ? 0.0 : d), Y - d, X1 + 0.01 + (rng.coin() ? 0.0 : d), Y)};
            } else {
                q = randomCut(w, h, rng);
                for (Path& z : q)
                    for (camclip::Vertex& t : z.v)
                        t.p = Point{t.p.x + x0, t.p.y + y0};
            }
            Report rb;
            const Region B = makeRegion(placed(q, e, ox, oy), FillRule::EvenOdd, Options(), &rb);
            if (rb.status != Status::Ok || B.empty())
                continue;
            A = cut(A, B, "outline " + std::to_string(k) + " cut " + std::to_string(i), rng, (i + k) % 4 == 0 ? 40 : 0);
        }
    }
    const long made = detail::windowCutCounts().made - made0, cuts = g_cuts - cuts0;
    std::printf("t_localcut: L4 %ld differences, %ld in a window\n", cuts, made);
    CHECK_MSG(count < 10 || 2 * made > cuts, "L4: too few differences in a window");
}

// ---- L3.

void refusals(Rng& rng)
{
    Paths p{genRect(0, 0, 60, 20)};
    for (int i = 0; i < 10; ++i)
        p.push_back(genCircle(Point{5.0 + 5.0 * i, 10}, 1.5));
    const Region A = region(p);
    const Region B = region(Paths{stadium(Point{10, 10}, Point{16, 12}, 1.0)});
    for (int fails : {1, 2, 3}) {
        detail::setTopologyCheckFailForTest(fails);
        Report rep;
        const Region R = subtract(A, B, Options(), &rep);
        detail::setTopologyCheckFailForTest(-1);
        CHECK_MSG(rep.attempt < 2 || rep.bypassedContours == 0, "L3: a result of attempt 2 or 3 with loops that stayed out");
        CHECK(rep.status == Status::Ok || rep.status == Status::Repaired);
        checkStructure(R, rep.eps, g4);
        const Paths a = A.paths(), b = B.paths();
        std::string fault;
        g3(a, b, R, rep.eps, rng, 400, RegionOp{&a, &b, BoolOp::Difference}, g3s, &fault);
        CHECK_MSG(fault.empty(), "L3: " + fault);
    }
    detail::setTopologyCheckFailForTest(100);
    Report rep;
    const Region F = subtract(A, B, Options(), &rep);
    detail::setTopologyCheckFailForTest(-1);
    CHECK_MSG(rep.status == Status::Fallback && sameLoops(F, A), "L3: the Fallback is the subject");
    const long before = detail::localCutCounts().made;
    Report rf;
    const Region R = subtract(F, B, Options(), &rf);
    CHECK_MSG(detail::localCutCounts().made == before && rf.bypassedContours == 0, "L3: a subject that is a Fallback enters whole");
    CHECK(sameLoops(R, whole(A, B)));
    // The same loops at a far larger eps of the caller.
    Options opt;
    opt.eps = 1e-3;
    cut(A, B, "L3 eps 1e-3", rng, 400, nullptr, nullptr, opt);
    // Loops that do not hold the rules at that eps enter: a hole that is a sliver there, and one
    // with a segment that is too short there.
    Paths q = p;
    q.push_back(genRect(56, 2, 57, 2 + 3e-4));
    q.push_back(genPolygon({Point{56, 14}, Point{58, 14}, Point{58, 16}, Point{56, 16}, Point{56, 14.0002}}));
    Report rt;
    const Region T = cut(region(q), B, "L3 loops finer than the eps", rng, 400, &rt, nullptr, opt);
    CHECK_MSG(rt.bypassedContours > 0 && T.size() == R.size() + 1, "L3: the sliver is dropped, the other hole kept");
    // Such a loop inside a far island: the island enters with it (rule (a)). Such a loop in the
    // notch of the L-shaped island that holds the cut, outside it: the island enters (rule (b)).
    Paths u{genRect(0, 0, 60, 20), genRect(2, 2, 28, 18), genRect(4, 4, 26, 16), genRect(32, 2, 58, 18), genRect(34, 4, 56, 16)},
        ub{genRect(0, 0, 60, 20), genPolygon({Point{2, 2}, Point{58, 2}, Point{58, 7}, Point{12, 7}, Point{12, 18}, Point{2, 18}}),
           genPolygon({Point{3, 3}, Point{57, 3}, Point{57, 6}, Point{11, 6}, Point{11, 17}, Point{3, 17}})};
    for (int i = 0; i < 4; ++i)
        for (Paths* w : {&u, &ub})
            w->push_back(genCircle(Point{w == &u ? 37.0 + 4.0 * i : 5.0 + 2.0 * i, w == &u ? 13.0 : 4.5}, 0.5));
    Paths ua = u;
    ua.push_back(genPolygon({Point{10, 8}, Point{12, 8}, Point{12, 10}, Point{10, 10}, Point{10, 8.0002}}));
    ub.push_back(genPolygon({Point{29, 9}, Point{31, 9}, Point{31, 11}, Point{29, 11}, Point{29, 9.0002}}));
    const Region C = region(Paths{genRect(40, 4, 44, 5)});
    cut(region(ua), region(Paths{genRect(29.5, 6, 30.5, 8)}), "L3 rule (a)", rng, 400, nullptr, nullptr, opt);
    cut(region(ub), C, "L3 rule (b)", rng, 400, nullptr, nullptr, opt);
    CHECK_MSG(g4.faults() == 0, "L3: structure (P4)");
}

} // namespace

int main(int argc, char** argv)
{
    const std::uint64_t seed = argc > 1 ? std::strtoull(argv[1], nullptr, 10) : 20261219u;
    const int count = argc > 2 ? std::atoi(argv[2]) : 12;
    // The local cut and the window are what is measured here: differences whose operands are apart
    // (fastpath.h, separated operands; t_separated) are made with them too.
    detail::setSeparatedForTest(false);
    Rng rng(seed);
    fixed(rng);
    refusals(rng);
    randomSubjects(rng, count);
    windowCases(rng);
    slotToCorner(rng);
    windowSteps();
    longOutlines(rng, count / 4);
    std::printf("t_localcut: seed %llu, %ld differences, %ld local, %ld loops that stayed out, %ld refused\n",
                static_cast<unsigned long long>(seed), g_cuts, g_local, g_kept, detail::localCutCounts().refused);
    std::printf("t_localcut: %ld in a window; %ld of %ld bit for bit the whole difference; refused by check", g_window, g_same, g_cuts);
    for (int i = 0; i < 32; ++i)
        if (g_reason[i])
            std::printf(" %d: %ld", i, g_reason[i]);
    std::printf("\n");
    std::printf("t_localcut: %ld results of the same loops and sizes, their vertices at most %.3g eps apart; %ld of other sizes\n",
                g_compared, g_far, g_unlike);
    // A refused window costs the time of two differences.
    CHECK_MSG(50 * detail::windowCutCounts().refused <= g_window + 50, "t_localcut: too many windows refused");
    CHECK_MSG(count < 10 || g_local * 2 > g_cuts, "t_localcut: too few local differences");
    return camclip::test::finish();
}
