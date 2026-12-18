// CamClip v1. SPDX-License-Identifier: MIT

#include "workload.h"

#include <algorithm>
#include <cmath>

#include "camclip/options.h"
#include "gen.h"

namespace camclip {
namespace test {
namespace workload {

namespace {

const double kPi = 3.14159265358979323846;

Point pt(double x, double y)
{
    Point p;
    p.x = x;
    p.y = y;
    return p;
}

Vertex vx(Point p, double bulge = 0.0)
{
    Vertex v;
    v.p = p;
    v.bulge = bulge;
    return v;
}

// An open path of exactly `target` segments, built segment by segment.
struct Builder {
    Path p;
    int  target;
    explicit Builder(int t) : target(t) { p.closed = false; }
    int  segments() const { return p.v.empty() ? 0 : static_cast<int>(p.v.size()) - 1; }
    bool full() const { return segments() >= target; }
    bool empty() const { return p.v.empty(); }
    Point last() const { return p.v.back().p; }
    // Start at q, or join q by a line from the current point.
    void reach(Point q)
    {
        if (p.v.empty())
            p.v.push_back(vx(q));
        else if (!(last().x == q.x && last().y == q.y))
            to(q, 0.0);
    }
    void to(Point end, double bulge)
    {
        if (full())
            return;
        p.v.back().bulge = bulge;
        p.v.push_back(vx(end));
    }
};

// The angle at a between the rays to b and to c, in [0, pi].
double angleAt(Point a, Point b, Point c)
{
    const double ux = b.x - a.x, uy = b.y - a.y, wx = c.x - a.x, wy = c.y - a.y;
    return std::atan2(std::fabs(ux * wy - uy * wx), ux * wx + uy * wy);
}

// The largest end-tangent deviation of an arc on chord ab that keeps it in the wedge of its two
// ends about centre (the rule of gen.cpp randomStarLoop: the arc lies in the triangle of its
// chord and end tangents).
double wedgeLimit(Point a, Point b, Point centre, bool outward)
{
    const double atA = angleAt(a, centre, b), atB = angleAt(b, centre, a);
    const double limit = outward ? std::min(kPi - atA, kPi - atB) : std::min(atA, atB);
    return 0.9 * std::min(limit, 0.5 * kPi);
}

} // namespace

// ---- Tools.

Path roundTool(double r) { return genCircle(pt(0.0, 0.0), r); }

Path polygonTool(double side, double rn, int chords)
{
    const double a = 80.0 * kPi / 180.0;
    const double c = std::cos(0.5 * a), s = std::sin(0.5 * a);
    const Point corner[4] = {pt(0.0, 0.0), pt(side * c, -side * s), pt(2.0 * side * c, 0.0), pt(side * c, side * s)};
    // The nose centre of corner 0 is on the bisector (+x), rn / sin(a / 2) from it: the origin.
    const double shift = rn / s;
    Path p;
    p.closed = true;
    for (int i = 0; i < 4; ++i) {
        const Point b = corner[i];
        const Point q = pt(b.x - shift, b.y);
        if (i % 2 == 1) {   // the obtuse corners stay sharp
            p.v.push_back(vx(q));
            continue;
        }
        const Point pa = corner[(i + 3) % 4], pc = corner[(i + 1) % 4];
        const double ux = b.x - pa.x, uy = b.y - pa.y, ul = std::hypot(ux, uy);
        const double wx = pc.x - b.x, wy = pc.y - b.y;
        const double turn = std::atan2(ux * wy - uy * wx, ux * wx + uy * wy);   // > 0: counter-clockwise
        const double d = rn * std::tan(0.5 * turn);
        const Point t0 = pt(q.x - d * ux / ul, q.y - d * uy / ul);
        const Point ctr = pt(t0.x - rn * uy / ul, t0.y + rn * ux / ul);
        const double a0 = std::atan2(t0.y - ctr.y, t0.x - ctr.x);
        for (int k = 0; k <= chords; ++k) {
            const double ang = a0 + turn * static_cast<double>(k) / static_cast<double>(chords);
            p.v.push_back(vx(pt(ctr.x + rn * std::cos(ang), ctr.y + rn * std::sin(ang))));
        }
    }
    return p;
}

// ---- Single moves.

Path lineMove(double length, double direction)
{
    Path p;
    p.closed = false;
    p.v.push_back(vx(pt(0.0, 0.0)));
    p.v.push_back(vx(pt(length * std::cos(direction), length * std::sin(direction))));
    return p;
}

Path arcMove(double radius, double sweep, double start)
{
    Path p;
    p.closed = false;
    p.v.push_back(vx(pt(radius * std::cos(start), radius * std::sin(start)), std::tan(0.25 * sweep)));
    p.v.push_back(vx(pt(radius * std::cos(start + sweep), radius * std::sin(start + sweep))));
    return p;
}

// ---- Toolpaths.

const char* patternName(Pattern p)
{
    switch (p) {
    case Pattern::ContourParallel: return "contour";
    case Pattern::Zigzag: return "zigzag";
    default: return "trochoidal";
    }
}

namespace {

void contourParallel(Builder& b, Rng& rng)
{
    const double q = std::sqrt(2.0) - 1.0;   // tan(pi / 8): a quarter turn
    while (!b.full()) {
        const double hx = rng.uniform(30.0, 70.0), hy = rng.uniform(20.0, 50.0);
        const double cx = rng.uniform(-(115.0 - hx), 115.0 - hx), cy = rng.uniform(-(75.0 - hy), 75.0 - hy);
        const double rc = rng.uniform(2.0, 8.0), step = rng.uniform(1.5, 3.0);
        for (int k = 0; !b.full(); ++k) {
            const double ax = hx - k * step, ay = hy - k * step;
            const double r = std::max(0.5, rc - k * step);
            if (std::min(ax, ay) - r < 1.0)
                break;
            b.reach(pt(cx - ax + r, cy - ay));
            b.to(pt(cx + ax - r, cy - ay), 0.0);
            b.to(pt(cx + ax, cy - ay + r), q);
            b.to(pt(cx + ax, cy + ay - r), 0.0);
            b.to(pt(cx + ax - r, cy + ay), q);
            b.to(pt(cx - ax + r, cy + ay), 0.0);
            b.to(pt(cx - ax, cy + ay - r), q);
            b.to(pt(cx - ax, cy - ay + r), 0.0);
            b.to(pt(cx - ax + r, cy - ay), q);
        }
    }
}

void zigzag(Builder& b, Rng& rng)
{
    while (!b.full()) {
        const double x0 = rng.uniform(-110.0, -40.0), y0 = rng.uniform(-75.0, -20.0);
        const double len = rng.uniform(40.0, 100.0), pitch = rng.uniform(1.5, 3.0);
        const int rows = std::min(rng.range(10, 40), static_cast<int>((75.0 - y0) / pitch));
        double from = x0;
        for (int r = 0; r < rows && !b.full(); ++r) {
            const double y = y0 + r * pitch;
            const double end = r % 2 == 0 ? x0 + len + 6.0 * std::sin(0.37 * r) : x0 + 3.0 * std::sin(0.29 * r);
            b.reach(pt(from, y));
            b.to(pt(end, y), 0.0);
            if (r + 1 < rows)
                b.to(pt(end, y + pitch), r % 2 == 0 ? 1.0 : -1.0);   // a half turn up
            from = end;
        }
    }
}

void trochoidal(Builder& b, Rng& rng)
{
    while (!b.full()) {
        const double x0 = rng.uniform(-110.0, -60.0), y = rng.uniform(-70.0, 60.0);
        const double len = rng.uniform(80.0, 160.0), radius = rng.uniform(2.0, 5.0), step = rng.uniform(0.5, 1.5);
        for (double x = x0; x < x0 + len && !b.full(); x += 1.5 * step) {
            b.reach(pt(x, y - radius));
            b.to(pt(x, y + radius), 1.0);              // forward half of the loop
            b.to(pt(x + step, y - radius), 1.0);       // back half, advanced by step
            b.to(pt(x + 1.5 * step, y - radius), 0.0); // a short link
        }
    }
}

} // namespace

Path toolpath(Pattern pattern, int moves, std::uint64_t seed)
{
    Rng rng(seed);
    Builder b(std::max(1, moves));
    switch (pattern) {
    case Pattern::ContourParallel: contourParallel(b, rng); break;
    case Pattern::Zigzag: zigzag(b, rng); break;
    default: trochoidal(b, rng); break;
    }
    b.p.v.back().bulge = 0.0;
    return b.p;
}

Paths movesOf(const Path& path)
{
    Paths out;
    for (std::size_t i = 0; i + 1 < path.v.size(); ++i) {
        Path m;
        m.closed = false;
        m.v.push_back(vx(path.v[i].p, path.v[i].bulge));
        m.v.push_back(vx(path.v[i + 1].p));
        out.push_back(m);
    }
    return out;
}

// ---- Regions that follow a sweep.

Path stock(int segments)
{
    const int teeth = std::max(2, segments - 3);
    Path p;
    p.closed = true;
    p.v.push_back(vx(pt(-125.0, -85.0)));
    for (int i = 0; i < teeth; ++i) {
        const double x = 125.0 - 0.3 * (i % 2);
        const double y = -85.0 + 170.0 * static_cast<double>(i) / static_cast<double>(teeth - 1);
        p.v.push_back(vx(pt(x, y), i % 3 == 0 && i + 1 < teeth ? 0.05 : 0.0));
    }
    p.v.push_back(vx(pt(-125.0, 85.0)));
    return p;
}

Paths part(std::uint64_t seed)
{
    Rng rng(seed);
    return randomLoopWithHoles(rng, 40, pt(0.0, 0.0), 50.0, 70.0, 0.5, 4);
}

// ---- The drawing stand-in.

Paths denseDrawing(std::uint64_t seed, int n)
{
    Rng rng(seed);
    const Point o = pt(0.0, 0.0);
    Path outline;
    outline.closed = true;
    outline.v.reserve(static_cast<std::size_t>(n));
    for (int i = 0; i < n; ++i) {
        const double a = 2.0 * kPi * static_cast<double>(i) / static_cast<double>(n);
        const double r = 100.0 + 8.0 * std::sin(7.0 * a) + 3.0 * std::sin(23.0 * a) + rng.uniform(-0.005, 0.005);
        outline.v.push_back(vx(pt(r * std::cos(a), r * std::sin(a))));
    }
    for (int i = 0; i < n; ++i) {
        const bool arc = rng.coin(0.5);
        const bool outward = rng.coin();
        const double u = rng.uniform(0.05, 1.0);
        if (!arc)
            continue;
        const Point a = outline.v[static_cast<std::size_t>(i)].p;
        const Point b = outline.v[static_cast<std::size_t>((i + 1) % n)].p;
        const double bulge = std::tan(0.5 * u * std::min(wedgeLimit(a, b, o, outward), 0.3));
        outline.v[static_cast<std::size_t>(i)].bulge = outward ? bulge : -bulge;
    }
    Paths out = {outline};
    for (int i = -5; i <= 5; ++i)
        for (int j = -5; j <= 5; ++j) {
            const Point c = pt(14.0 * i + rng.uniform(-1.0, 1.0), 14.0 * j + rng.uniform(-1.0, 1.0));
            if (std::hypot(c.x, c.y) > 72.0)
                continue;
            Path h;
            switch (rng.range(0, 3)) {
            case 0: h = genCircle(c, rng.uniform(1.5, 4.0)); break;
            case 1: h = genSlot(c, rng.uniform(2.0, 6.0), rng.uniform(2.0, 4.0)); break;
            case 2: {
                const double hx = rng.uniform(2.0, 4.5), hy = rng.uniform(2.0, 4.5);
                h = genRoundedRect(c, hx, hy, rng.uniform(0.3, 1.5));
                break;
            }
            default: h = randomStarLoop(rng, 10, c, 2.0, 4.5, 0.6); break;
            }
            out.push_back(reversedCopy(h));
        }
    return out;
}

Path polygonPart(std::uint64_t seed, int n)
{
    Rng rng(seed);
    return randomStarLoop(rng, n, pt(0.0, 0.0), 30.0, 60.0, 0.0);
}

Paths pocket()
{
    Paths loops = {genRoundedRect(pt(0.0, 0.0), 40.0, 25.0, 6.0)};
    loops.push_back(reversedCopy(genCircle(pt(-20.0, 5.0), 6.0)));
    loops.push_back(reversedCopy(genSlot(pt(10.0, -8.0), 12.0, 6.0)));
    loops.push_back(reversedCopy(genRoundedRect(pt(22.0, 10.0), 6.0, 5.0, 1.5)));
    return loops;
}

// ---- The closed pencil.

Path closedPencil(int n, double gap)
{
    const Paths lines = genPencil(n, pt(0.0, 0.0), 7.0, gap);
    Path p;
    p.closed = true;
    for (std::size_t i = 0; i < lines.size(); ++i) {
        const Point a = lines[i].v.front().p, b = lines[i].v.back().p;
        p.v.push_back(vx(i % 2 == 0 ? a : b));
        p.v.push_back(vx(i % 2 == 0 ? b : a));
    }
    return p;
}

double pencilGap()
{
    Box b;
    b.xmin = -7.0;
    b.ymin = -7.0;
    b.xmax = 7.0;
    b.ymax = 7.0;
    return tolerance(b);
}

} // namespace workload
} // namespace test
} // namespace camclip
