// CamClip v1. SPDX-License-Identifier: MIT
//
// The arrangement half of P20:
// clipOpen on the arrangement (clip/clip_ref.cpp) against the direct clipOpen of
// clip.cpp, and boundsInWindow against the bounds of intersect(region, makeRegion(rect)).
//
// Corpus: regions from makeRegion of star loops with holes and arcs, and of crossing loops; open
// paths of lines and arcs at random, paths through region vertices, paths that run along region
// segments (copies of a stretch of a loop, bit for bit, extended outwards), and closed paths; in
// the 8 orientations for part of the corpus.
//
//   P20.8  the reference's pieces partition each path by arc length: s0 = 0, s0 < s1,
//          contiguous bit for bit, s1 = length (to 1e-12 relative); and each piece's ends are
//          the points of the path at its s0 and s1 (pointAt), within eps / 16 (the error the numeric
//          model allows a computed point; the worst is reported). Whether the sides alternate where
//          pieces are joined is not checked: P20.9 compares the side at every piece's middle.
//   P20.9  agreement: at 64 points along every path and at the middle of every piece of either
//          implementation, the direct side equals the ray-cast winding of the region's loops
//          wherever the point is farther than 4 eps from the region's boundary (G3 of clipOpen),
//          the reference's wherever it is farther than 8 eps (the walk of a
//          segment lies in N(S, 4 eps) after the moves, and a face label is the winding only
//          4 eps from the input), so the two agree beyond 8 eps. The measured worst cases are
//          the largest distance from the boundary of a point where the direct side, the
//          reference side, or the two differ.
//   P20.10 Boundary where the path runs along the boundary: at the middle of every copied region
//          segment longer than eps both implementations say Boundary (a shorter one is no
//          overlap of the kernel, 4.4, and is counted only).
//   P20.11 boundsInWindow(region, window) against bounds(intersect(region, makeRegion(window)))
//          on random windows and on windows through region vertices: the
//          box of the intersection lies inside boundsInWindow grown by 4 eps on every side (G3;
//          boundsInWindow is exact); where it is smaller by more than 4 eps (or empty), what it
//          left out lies within 4 eps of the boundaries, which G3 allows: at 64 points of
//          boundsInWindow, every point of R and the window farther than 4 eps from both
//          boundaries is inside the intersection. The other direction:
//          boundsInWindow lies inside the exact box of the closed R n W (written from the
//          definition in long double: vertices, crossings with the window's sides and arc
//          extremes inside the window, and the window's corners in R) grown by 4 eps.
//   The reference reports no failed noding, no broken walk (counted, GUARANTEE 0).
//
// Every fourth case is also run far from the origin: the region and the paths made the same way
// and translated by (1.37, -0.71) 2^40 times their size, where the coordinates are on a grid of
// eps / 32 (the walks there pass vertices twice, which the reference follows).
//
// Arguments: seed, cases.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "camclip/boolean.h"
#include "camclip/clip.h"
#include "camclip/measure.h"
#include "camclip/query.h"
#include "check.h"
#include "clip/clip_ref.h"
#include "clip/clipcore.h"
#include "gen.h"
#include "oracle.h"

using namespace camclip;
using namespace camclip::test;

namespace {

struct Totals {
    long paths = 0, pieces = 0, refPieces = 0, samples = 0, beyond = 0, beyondRef = 0, disagree = 0, wrongSide = 0,
         wrongRef = 0, nearDisagree = 0, farPaths = 0;
    long alongChecks = 0, alongShort = 0, alongBad = 0, windows = 0, windowsEmpty = 0, windowsShallow = 0, windowBad = 0, deepMissed = 0, windowsExact = 0;
    double worstDisagree = 0.0, worstWindow = 0.0, worstWindowIn = 0.0, worstWindowOver = 0.0, worstDirectWrong = 0.0, worstRefWrong = 0.0;
} g;

// The bounds of P20.9, in eps.
constexpr double kDirectBound = 4.0;
constexpr double kRefBound = 8.0;

detail::ClipRefStats refStats;

int sideAt(const std::vector<ClipPiece>& ps, int source, double s)
{
    const ClipPiece* last = nullptr;
    for (const ClipPiece& p : ps)
        if (p.source == source) {
            if (p.s0 <= s && s <= p.s1)
                return static_cast<int>(p.side);
            last = &p;
        }
    // The path's end: its length summed in another order can differ in the last place (P20.8
    // allows 1e-12 relative).
    if (last && s > last->s1 && s - last->s1 <= 1e-12 * s)
        return static_cast<int>(last->side);
    return -1;
}

Path randomOpen(Rng& rng, const Box& box)
{
    return randomOpenPath(rng, 2 + rng.range(0, 8), box, 0.3);
}

// A stretch of loop L of the region from vertex i, k segments, bit for bit, with a line out from
// each end.
Path along(const Path& L, std::size_t i, std::size_t k, double out, Rng& rng)
{
    Path p;
    p.closed = false;
    const std::size_t n = L.v.size();
    const Point a = L.v[i % n].p;
    camclip::Vertex v0;
    v0.p = Point{a.x + rng.uniform(-out, out), a.y + rng.uniform(-out, out)};
    p.v.push_back(v0);
    for (std::size_t j = 0; j <= k; ++j) {
        camclip::Vertex v = L.v[(i + j) % n];
        if (j == k)
            v.bulge = 0.0;
        p.v.push_back(v);
    }
    camclip::Vertex v1;
    const Point b = p.v.back().p;
    v1.p = Point{b.x + rng.uniform(-out, out), b.y + rng.uniform(-out, out)};
    p.v.push_back(v1);
    return p;
}

void compare(const Region& R, const Paths& paths, const std::vector<std::pair<int, std::pair<double, double>>>& alongSegs,
             const std::string& what)
{
    const std::vector<ClipPiece> direct = clipOpen(paths, R);
    const std::vector<ClipPiece> ref = detail::clipOpenRef(paths, R, Options(), &refStats);
    g.pieces += static_cast<long>(direct.size());
    g.refPieces += static_cast<long>(ref.size());
    const Paths loops = R.paths();
    for (std::size_t i = 0; i < paths.size(); ++i) {
        const Path& P = paths[i];
        const double L = length(P);
        if (!(L > 0))
            continue;
        ++g.paths;
        const double eps = detail::clipFrame(R.bounds(), P, Options()).eps;
        // P20.8.
        std::vector<const ClipPiece*> mine;
        for (const ClipPiece& p : ref)
            if (p.source == static_cast<int>(i))
                mine.push_back(&p);
        bool part = !mine.empty() && mine.front()->s0 == 0.0 && std::fabs(mine.back()->s1 - L) <= 1e-12 * L;
        for (std::size_t k = 0; part && k + 1 < mine.size(); ++k)
            part = mine[k]->s1 == mine[k + 1]->s0 && mine[k]->s0 < mine[k]->s1;
        CHECK_MSG(part, what + " path " + std::to_string(i) + ": the reference's pieces do not partition it");
        GUARANTEE("P20.8 reference pieces not partitioning their path", part ? 0.0 : 1.0, 0.0);
        for (const ClipPiece* p : mine) {
            if (p->path.v.empty())
                continue;
            const Point e0 = p->path.v.front().p, e1 = p->path.v.back().p;
            const Point q0 = pointAt(P, p->s0), q1 = pointAt(P, p->s1);
            const double d = std::max(std::hypot(e0.x - q0.x, e0.y - q0.y), std::hypot(e1.x - q1.x, e1.y - q1.y)) / eps;
            GUARANTEE("P20.8 a reference piece's end from the path's point at its arc length [eps]", d, 1.0 / 16.0);
        }
        // P20.9.
        std::vector<double> at;
        for (int k = 0; k <= 64; ++k)
            at.push_back(L * k / 64.0);
        for (const std::vector<ClipPiece>* ps : {&direct, &ref})
            for (const ClipPiece& p : *ps)
                if (p.source == static_cast<int>(i))
                    at.push_back(0.5 * (p.s0 + p.s1));
        for (double s : at) {
            const Point q = pointAt(P, s);
            const int a = sideAt(direct, static_cast<int>(i), s), b = sideAt(ref, static_cast<int>(i), s);
            const double d = loops.empty() ? INFINITY : static_cast<double>(refDistance(loops, q)) / eps;
            ++g.samples;
            const double dd = std::isfinite(d) ? d : 1e300;
            if (d > kDirectBound) {
                ++g.beyond;
                const int want = !loops.empty() && refWinding(loops, q) != 0 ? static_cast<int>(Side::Inside)
                                                                                : static_cast<int>(Side::Outside);
                if (a != want)
                    g.worstDirectWrong = std::max(g.worstDirectWrong, dd);
                if (b != want)
                    g.worstRefWrong = std::max(g.worstRefWrong, dd);
                if (d > kRefBound)
                    ++g.beyondRef;
                if (a != want || (b != want && d > kRefBound)) {
                    if (a != want)
                        ++g.wrongSide;
                    else
                        ++g.wrongRef;
                    char buf[200];
                    std::snprintf(buf, sizeof buf, " path %zu at s = %.17g (%.3g eps from the boundary): direct %d, reference %d, winding %d",
                                  i, s, d, a, b, want);
                    CHECK_MSG(false, what + buf);
                }
            }
            if (a != b) {
                ++g.disagree;
                if (d <= kDirectBound)
                    ++g.nearDisagree;
                g.worstDisagree = std::max(g.worstDisagree, dd);
            }
        }
    }
    // P20.10.
    for (const auto& as : alongSegs) {
        const int i = as.first;
        const double s = 0.5 * (as.second.first + as.second.second);
        const int a = sideAt(direct, i, s), b = sideAt(ref, i, s);
        // A copied segment of eps or less is not an overlap of the kernel (4.4 step 2: two known
        // points more than eps apart bound an overlap) but a meeting point, which the direct clip
        // gives to its neighbours (6.8 step 4); G3 sets no side there.
        const double e = detail::clipFrame(R.bounds(), paths[static_cast<std::size_t>(i)], Options()).eps;
        if (!(as.second.second - as.second.first > e)) {
            ++g.alongShort;
            continue;
        }
        ++g.alongChecks;
        const bool ok = a == static_cast<int>(Side::Boundary) && b == static_cast<int>(Side::Boundary);
        if (!ok) {
            ++g.alongBad;
            CHECK_MSG(false, what + " path " + std::to_string(i) + ": a copied region segment is not Boundary (direct " +
                                 std::to_string(a) + ", reference " + std::to_string(b) + ")");
        }
    }
}

// A translation of the case (0 at the origin): every point of the region's input, of the paths
// and of the windows is moved by it, rounded as any translation is.
struct Place {
    double ox = 0.0, oy = 0.0;
    Path   path(const Path& p) const { return ox == 0.0 && oy == 0.0 ? p : shifted(p, ox, oy); }
    Paths  paths(const Paths& ps) const
    {
        Paths out;
        for (const Path& p : ps)
            out.push_back(path(p));
        return out;
    }
};

Region randomRegion(Rng& rng, int kind)
{
    Paths in;
    if (kind == 0)
        in = randomLoopWithHoles(rng, 6 + rng.range(0, 20), Point{5, 5}, 2.0, 5.0, 0.4, 4);
    else if (kind == 1)
        in.push_back(randomCrossingLoop(rng, 6 + rng.range(0, 20), Box{0, 0, 10, 10}, 0.3));
    else
        in = genPlateWithSquareHole(4.0, 2.0);
    const Region R = makeRegion(in, kind == 1 ? FillRule::EvenOdd : FillRule::NonZero);
    CHECK(R.status() == Status::Ok);
    return R;
}

// The exact box of the closed set R n W (R closed, W the closed window), in long double, written
// from the definition: the box of a compact set is that of its boundary, and the boundary of
// R n W lies in (boundary of R n W) u (boundary of W n R). The extremes of the first are the
// vertices of R inside W, the crossings of R's segments (lines and arcs) with the four lines of
// W's sides inside W, and the axis extremes of R's arcs inside W; those of the second are W's
// corners in R and the same crossings. boundsInWindow is the box of the regularised R n W, a
// subset of the closed one, so it lies inside this box up to its cut points.
struct ExactBox {
    long double x0 = INFINITY, y0 = INFINITY, x1 = -INFINITY, y1 = -INFINITY;
    bool empty() const { return !(x0 <= x1); }
    void add(long double x, long double y)
    {
        x0 = std::min(x0, x);
        y0 = std::min(y0, y);
        x1 = std::max(x1, x);
        y1 = std::max(y1, y);
    }
};

ExactBox exactClosedBox(const Paths& loops, const Box& w)
{
    using L = long double;
    const L pi = 3.141592653589793238462643383279502884L;
    ExactBox ex;
    auto inW = [&](L x, L y) { return x >= w.xmin && x <= w.xmax && y >= w.ymin && y <= w.ymax; };
    auto addIn = [&](L x, L y) {
        if (inW(x, y))
            ex.add(x, y);
    };
    for (const Path& p : loops) {
        const std::size_t n = p.v.size();
        for (std::size_t i = 0; i < n; ++i) {
            const Point a = p.v[i].p, b = p.v[(i + 1) % n].p;
            addIn(a.x, a.y);
            L cx = 0, cy = 0, r = 0, a0 = 0, sweep = 0;
            if (!refArc(p, i, cx, cy, r, a0, sweep)) {
                for (double X : {w.xmin, w.xmax})
                    if (a.x != b.x && (static_cast<L>(a.x) - X) * (static_cast<L>(b.x) - X) <= 0) {
                        const L s = (static_cast<L>(X) - a.x) / (static_cast<L>(b.x) - a.x);
                        addIn(X, a.y + s * (static_cast<L>(b.y) - a.y));
                    }
                for (double Y : {w.ymin, w.ymax})
                    if (a.y != b.y && (static_cast<L>(a.y) - Y) * (static_cast<L>(b.y) - Y) <= 0) {
                        const L s = (static_cast<L>(Y) - a.y) / (static_cast<L>(b.y) - a.y);
                        addIn(a.x + s * (static_cast<L>(b.x) - a.x), Y);
                    }
                continue;
            }
            // A point of the circle at angle phi is on the arc if it lies within the sweep.
            auto onArc = [&](L phi) {
                L d = sweep > 0 ? phi - a0 : a0 - phi;
                d = std::fmod(d, 2 * pi);
                if (d < 0)
                    d += 2 * pi;
                return d <= std::fabs(sweep);
            };
            auto addAt = [&](L x, L y) {
                if (onArc(std::atan2(y - cy, x - cx)))
                    addIn(x, y);
            };
            addAt(cx + r, cy);
            addAt(cx - r, cy);
            addAt(cx, cy + r);
            addAt(cx, cy - r);
            for (double X : {w.xmin, w.xmax}) {
                const L dx = X - cx;
                if (std::fabs(dx) <= r) {
                    const L dy = std::sqrt(r * r - dx * dx);
                    addAt(X, cy + dy);
                    addAt(X, cy - dy);
                }
            }
            for (double Y : {w.ymin, w.ymax}) {
                const L dy = Y - cy;
                if (std::fabs(dy) <= r) {
                    const L dx = std::sqrt(r * r - dy * dy);
                    addAt(cx + dx, Y);
                    addAt(cx - dx, Y);
                }
            }
        }
    }
    for (double X : {w.xmin, w.xmax})
        for (double Y : {w.ymin, w.ymax}) {
            const Point c{X, Y};
            if (!loops.empty() && (refDistance(loops, c) == 0 || refWinding(loops, c) != 0))
                ex.add(X, Y);
        }
    return ex;
}

void windows(const Region& R, Rng& rng, const std::string& what, const Place& place)
{
    std::vector<Box> ws;
    for (int k = 0; k < 6; ++k) {
        const double x0 = rng.uniform(-1, 11) + place.ox, x1 = rng.uniform(-1, 11) + place.ox;
        const double y0 = rng.uniform(-1, 11) + place.oy, y1 = rng.uniform(-1, 11) + place.oy;
        ws.push_back(Box{std::min(x0, x1), std::min(y0, y1), std::max(x0, x1), std::max(y0, y1)});
    }
    // Through region vertices.
    for (const Contour& c : R.contours()) {
        if (c.path.v.size() < 2)
            continue;
        const Point a = c.path.v[static_cast<std::size_t>(rng.range(0, static_cast<int>(c.path.v.size()) - 1))].p;
        ws.push_back(Box{a.x, a.y - 1.0, a.x + 3.0, a.y + 2.0});
        break;
    }
    for (const Box& w : ws) {
        if (!(w.xmax > w.xmin && w.ymax > w.ymin))
            continue;
        ++g.windows;
        const Box got = boundsInWindow(R, w);
        Report rep;
        const Region I = intersect(R, makeRegion(genRect(w.xmin, w.ymin, w.xmax, w.ymax)), Options(), &rep);
        CHECK_MSG(rep.status == Status::Ok && rep.attempt == 0, what + ": intersect not Ok");
        const Box want = I.bounds();
        const double e = rep.eps;
        // Outside: every point of the intersection lies within 4 eps of R and of the window (G3),
        // so its box lies inside boundsInWindow grown by 4 eps, exactly.
        double out = 0.0;
        if (!want.empty())
            out = got.empty() ? INFINITY
                              : std::max(std::max(got.xmin - want.xmin, want.xmax - got.xmax),
                                         std::max(got.ymin - want.ymin, want.ymax - got.ymax)) / e;
        // Inside: G3 keeps every point of R and the window that is farther
        // than 4 eps from both boundaries; a part of R and the window that lies within 4 eps of
        // them (a window corner over a thin stretch of R, a window under 8 eps wide, a sliver of
        // G12) may be dropped, and boundsInWindow (exact) still counts it. So the box may be
        // smaller on a side only if no such deep point lies beyond it: sampled, 64 points of
        // boundsInWindow, each deep point of R and the window must be inside the intersection.
        double in = 0.0;
        if (!got.empty())
            in = want.empty() ? INFINITY
                              : std::max(std::max(want.xmin - got.xmin, got.xmax - want.xmax),
                                         std::max(want.ymin - got.ymin, got.ymax - want.ymax)) / e;
        long deepMissed = 0;
        if (in > 4.0) {
            ++g.windowsShallow;
            const Paths loops = R.paths();
            for (int k = 0; k < 64; ++k) {
                const Point q{rng.uniform(got.xmin, got.xmax), rng.uniform(got.ymin, got.ymax)};
                if (!(q.x > w.xmin && q.x < w.xmax && q.y > w.ymin && q.y < w.ymax) || refWinding(loops, q) == 0)
                    continue;
                const double dw = std::min(std::min(q.x - w.xmin, w.xmax - q.x), std::min(q.y - w.ymin, w.ymax - q.y));
                const double d = std::min(static_cast<double>(refDistance(loops, q)), dw) / e;
                if (d > 4.0 && locate(I, q, 0.0) != Location::Inside)
                    ++deepMissed;
            }
        } else if (std::isfinite(in)) {
            g.worstWindowIn = std::max(g.worstWindowIn, in);
        }
        // Over: boundsInWindow reaches no farther than the exact box of the closed R n W (it is
        // that of the regularised R n W, a subset), checked against the box of exactClosedBox;
        // measured in eps, bound 4 eps (11.3: equal to bounds(intersect), which G3 places within
        // 4 eps). Without it a boundsInWindow larger than the intersection by more than 4 eps
        // passed the two checks above.
        double over = 0.0;
        if (!got.empty()) {
            const ExactBox ex = exactClosedBox(R.paths(), w);
            if (ex.empty())
                over = INFINITY;
            else
                over = static_cast<double>(std::max(std::max(ex.x0 - got.xmin, got.xmax - ex.x1), std::max(ex.y0 - got.ymin, got.ymax - ex.y1)) / e);
            over = std::max(over, 0.0);
        }
        ++g.windowsExact;
        g.worstWindowOver = std::max(g.worstWindowOver, over);
        if (want.empty() || got.empty())
            ++g.windowsEmpty;
        g.worstWindow = std::max(g.worstWindow, out);
        g.deepMissed += deepMissed;
        if (over > 4.0) {
            ++g.windowBad;
            char buf[512];
            std::snprintf(buf, sizeof buf, ": window %.17g %.17g %.17g %.17g: boundsInWindow %.17g %.17g %.17g %.17g beyond the exact box of R n W by %.3g eps",
                          w.xmin, w.ymin, w.xmax, w.ymax, got.xmin, got.ymin, got.xmax, got.ymax, over);
            CHECK_MSG(false, what + buf);
        }
        if (out > 4.0 || deepMissed > 0) {
            ++g.windowBad;
            char buf[512];
            std::snprintf(buf, sizeof buf, ": window %.17g %.17g %.17g %.17g: boundsInWindow %.17g %.17g %.17g %.17g, intersect %.17g %.17g %.17g %.17g, out %.3g eps, deep points missed %ld",
                          w.xmin, w.ymin, w.xmax, w.ymax, got.xmin, got.ymin, got.xmax, got.ymax, want.xmin, want.ymin, want.xmax,
                          want.ymax, out, deepMissed);
            CHECK_MSG(false, what + buf);
        }
    }
}

// One case: a region of `kind` in orientation o, its paths and windows, all moved by `place`.
void runCase(Rng& rng, int kind, int o, const Place& place, const std::string& what)
{
    Region R0 = randomRegion(rng, kind);
    const Region R = makeRegion(place.paths(orient8(R0.paths(), o)));   // the region in orientation o
    CHECK(R.status() == Status::Ok);
    Paths paths;
    std::vector<std::pair<int, std::pair<double, double>>> alongSegs;
    const Box box{-1, -1, 11, 11};
    for (int j = 0; j < 4; ++j)
        paths.push_back(place.path(orient8(randomOpen(rng, box), o)));
    // Through region vertices.
    {
        std::vector<Point> pts;
        for (const Contour& c : R.contours())
            for (const auto& v : c.path.v)
                if (rng.uniform() < 0.3)
                    pts.push_back(v.p);
        if (pts.size() >= 2) {
            if (pts.size() > 6)
                pts.resize(6);
            paths.push_back(genOpen(pts));
        }
    }
    // Along region segments, bit for bit.
    for (const Contour& c : R.contours()) {
        if (c.path.v.size() < 3 || !rng.coin(0.7))
            continue;
        const std::size_t i = static_cast<std::size_t>(rng.range(0, static_cast<int>(c.path.v.size()) - 1));
        const std::size_t m = static_cast<std::size_t>(rng.range(1, std::min(3, static_cast<int>(c.path.v.size()) - 1)));
        const Path p = along(c.path, i, m, 1.0, rng);
        const int idx = static_cast<int>(paths.size());
        // The copied segments are 1 .. m of p; their arc-length intervals.
        double s = 0.0;
        for (std::size_t q = 0; q + 1 < p.v.size(); ++q) {
            Path one;
            one.closed = false;
            one.v.push_back(p.v[q]);
            camclip::Vertex e = p.v[q + 1];
            e.bulge = 0.0;
            one.v.push_back(e);
            const double l = length(one);
            if (q >= 1 && q <= m)
                alongSegs.push_back({idx, {s, s + l}});
            s += l;
        }
        paths.push_back(p);
    }
    // A closed path.
    {
        Path c = randomCrossingLoop(rng, 4 + rng.range(0, 4), box, 0.3);
        paths.push_back(place.path(orient8(c, o)));
    }
    compare(R, paths, alongSegs, what);
    windows(R, rng, what, place);
}

} // namespace

int main(int argc, char** argv)
{
    const Args args = parseArgs(argc, argv, 7, 120);
    Rng rng(args.seed);
    // Far from the origin: 2^40 sizes (the size of the corpus is 10).
    Place far;
    far.ox = std::ldexp(10.0, 40) * 1.37;
    far.oy = -std::ldexp(10.0, 40) * 0.71;
    const Rng farBase(args.seed + 0x5EEDull);   // the far cases: one generator each, from case k
    for (long k = 0; k < args.count; ++k) {
        const int kind = static_cast<int>(k % 3);
        const int o = static_cast<int>(k % 8);
        Rng farRng = farBase.fork(static_cast<std::uint64_t>(k));
        runCase(rng, kind, o, Place(), "case " + std::to_string(k));
        if (k % 4 == 3) {
            const long before = g.paths;
            runCase(farRng, kind, o, far, "far case " + std::to_string(k));
            g.farPaths += g.paths - before;
        }
    }
    std::printf("P20 (arrangement half): %ld paths, %ld direct pieces, %ld reference pieces; %ld samples, %ld beyond 4 eps of the boundary\n",
                g.paths, g.pieces, g.refPieces, g.samples, g.beyond);
    std::printf("P20.9: %ld samples where the two disagree, within 4 eps of the boundary: %ld; %ld samples beyond 8 eps; %ld paths far from the origin\n",
                g.disagree, g.nearDisagree, g.beyondRef, g.farPaths);
    std::printf("P20.10: %ld copied region segments longer than eps (%ld not); P20.11: %ld windows, %ld empty, %ld whose intersection is smaller by more than 4 eps\n"
                "        (no deep point of R and the window outside it; elsewhere the largest such difference %.3g eps)\n",
                g.alongChecks, g.alongShort, g.windows, g.windowsEmpty, g.windowsShallow, g.worstWindowIn);
    std::printf("reference: %ld paths, %ld edges read, %ld empty walks\n", refStats.paths, refStats.edgesRead, refStats.emptyWalks);
    GUARANTEE("P20.9 direct: samples beyond 4 eps with a side other than the winding's", static_cast<double>(g.wrongSide), 0.0);
    GUARANTEE("P20.9 reference: samples beyond 8 eps with a side other than the winding's", static_cast<double>(g.wrongRef), 0.0);
    GUARANTEE("P20.9 direct: boundary distance of a side other than the winding's [eps]", g.worstDirectWrong, kDirectBound);
    GUARANTEE("P20.9 reference: boundary distance of a side other than the winding's [eps]", g.worstRefWrong, kRefBound);
    GUARANTEE("P20.9 boundary distance where direct and reference disagree [eps]", g.worstDisagree, kRefBound);
    GUARANTEE("P20.10 copied region segments not Boundary in both", static_cast<double>(g.alongBad), 0.0);
    GUARANTEE("P20.11 bounds(intersect) outside boundsInWindow [eps]", g.worstWindow, 4.0);
    std::printf("P20.11: boundsInWindow against the exact box of the closed R n W on %ld windows\n", g.windowsExact);
    GUARANTEE("P20.11 boundsInWindow beyond the exact box of the closed R n W [eps]", g.worstWindowOver, 4.0);
    GUARANTEE("P20.11 points of R and the window farther than 4 eps from both, outside the intersection",
              static_cast<double>(g.deepMissed), 0.0);
    GUARANTEE("P20.11 windows that disagree", static_cast<double>(g.windowBad), 0.0);
    GUARANTEE("P20 reference: failed nodings or labels", static_cast<double>(refStats.failures), 0.0);
    GUARANTEE("P20 reference: broken walks", static_cast<double>(refStats.brokenWalks), 0.0);
    return finish();
}
