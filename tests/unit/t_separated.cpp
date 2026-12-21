// CamClip v1. SPDX-License-Identifier: MIT
//
// t_separated: booleans of operands that no segment of another comes near (fastpath.h,
// separated operands). Each result is compared with the one made without the fast path:
//
//   S1  random regions with holes and a copy of each shrunk into it (inside the material, in a
//       hole, or across both; also a mirrored one), the four operations, both orders; lines
//       with bulge +0.0 in both results (a loop turned into a hole would give -0.0);
//   S2  bands of two offsets (subtract) and the union of the bands of several parts;
//   S3  a square and a smaller square inside it at gaps of 2 to 40 eps: the fast path declines
//       below 8 eps, and every result is the same as without it;
//   S4  discs that touch (their union two loops through one point) inside a plate: the same
//       results as without the fast path (one pinched hole in the plate).
//
// Usage: t_separated [seed] [count]
#include <cmath>
#include <cstring>
#include <cstdio>
#include <string>
#include <vector>

#include "boolean/fastpath.h"
#include "camclip/boolean.h"
#include "camclip/offset.h"
#include "check.h"
#include "gen.h"

using namespace camclip;
using namespace camclip::test;

namespace {

Point pt(double x, double y) { return Point{x, y}; }

bool sameBits(double x, double y) { return std::memcmp(&x, &y, sizeof x) == 0; }

// The two regions are the same contours, bit for bit (status, eps, paths with their tags, nesting).
bool identical(const Region& a, const Region& b)
{
    if (a.status() != b.status() || a.size() != b.size() || !sameBits(a.tolerance(), b.tolerance()))
        return false;
    for (std::size_t i = 0; i < a.size(); ++i) {
        const Contour &x = a[i], &y = b[i];
        if (x.parent != y.parent || x.path.v.size() != y.path.v.size())
            return false;
        for (std::size_t k = 0; k < x.path.v.size(); ++k) {
            const Vertex &u = x.path.v[k], &w = y.path.v[k];
            if (!sameBits(u.p.x, w.p.x) || !sameBits(u.p.y, w.p.y) || !sameBits(u.bulge, w.bulge) || u.tag.path != w.tag.path || u.tag.seg != w.tag.seg ||
                u.tag.user != w.tag.user || u.tag.kind != w.tag.kind || u.tag.flags != w.tag.flags)
                return false;
        }
    }
    return true;
}

long g_fast = 0, g_cases = 0, g_same = 0;

// One operation both ways: the same contours, bit for bit (the arrangement gives back the input
// loops as they are when nothing meets them, and the order of 3.4 is the same).
template <class Op> void compare(const Op& op, const std::string& what)
{
    detail::setSeparatedForTest(true);
    const long before = detail::separatedCount();
    const Region fast = op();
    const bool used = detail::separatedCount() > before;
    detail::setSeparatedForTest(false);
    const Region slow = op();
    detail::setSeparatedForTest(true);
    setContext(what);
    ++g_cases;
    g_fast += used ? 1 : 0;
    CHECK(fast.status() == slow.status());
    const double scale = std::fmax(1.0, std::fabs(slow.area()));
    CHECK(std::fabs(fast.area() - slow.area()) <= 1e-12 * scale);
    CHECK(subtract(fast, slow).area() <= 1e-9 * scale);
    CHECK(subtract(slow, fast).area() <= 1e-9 * scale);
    // Lines come out of the arrangement with bulge +0.0; the fast path writes them so too.
    long negative = 0;
    for (const Region* r : {&fast, &slow})
        for (const Contour& k : r->contours())
            for (const Vertex& v : k.path.v)
                negative += (v.bulge == 0.0 && std::signbit(v.bulge)) ? 1 : 0;
    CHECK(negative == 0);
    const bool same = identical(fast, slow);
    CHECK(same);
    g_same += same ? 1 : 0;
    setContext("");
}

void each(const Region& a, const Region& b, const std::string& what)
{
    compare([&] { return unite(a, b); }, what + " unite");
    compare([&] { return intersect(a, b); }, what + " intersect");
    compare([&] { return subtract(a, b); }, what + " a - b");
    compare([&] { return subtract(b, a); }, what + " b - a");
    compare([&] { return exclusiveOr(a, b); }, what + " xor");
}

void shrunkCopies(Rng& rng, long count)
{
    for (long i = 0; i < count; ++i) {
        const Point c = pt(rng.uniform(-50, 50), rng.uniform(-50, 50));
        const Region a = makeRegion(randomLoopWithHoles(rng, rng.range(3, 20), c, 5.0, 30.0, 0.6, 3), FillRule::NonZero);
        const double f = rng.uniform(0.05, 0.9);
        const Point about = pt(c.x + rng.uniform(-3, 3), c.y + rng.uniform(-3, 3));
        const Region b = transformed(a, Transform::scale(f, about));
        each(a, b, "S1 case " + std::to_string(i));
        // A mirrored copy inside it (its loops the other way round in the drawing).
        const Region m = transformed(transformed(a, Transform::mirrorX()), Transform::translate(0.0, 2.0 * c.y));
        const Region mb = transformed(m, Transform::scale(rng.uniform(0.05, 0.5), about));
        each(a, mb, "S1 mirrored case " + std::to_string(i));
        const Region d = transformed(a, Transform::translate(rng.uniform(-80, 80), rng.uniform(-80, 80)));
        each(a, d, "S1 moved case " + std::to_string(i));
    }
}

void bands(Rng& rng, long count)
{
    for (long i = 0; i < count; ++i) {
        std::vector<Region> parts, ring;
        const int n = rng.range(1, 6);
        for (int k = 0; k < n; ++k) {
            const Point c = pt(70.0 * k + rng.uniform(-5, 5), rng.uniform(-5, 5));
            Paths p;
            switch (rng.range(0, 2)) {
            case 0: p = {genRoundedRect(c, rng.uniform(10, 25), rng.uniform(10, 20), 3), reversedCopy(genCircle(pt(c.x, c.y), 3))}; break;
            case 1: p = {genCircle(c, rng.uniform(8, 22))}; break;
            default: p = {genSlot(c, rng.uniform(10, 30), rng.uniform(4, 12))}; break;
            }
            parts.push_back(makeRegion(p, FillRule::NonZero));
        }
        const double R = rng.uniform(0.5, 4), w = rng.uniform(0.2, 3);
        for (const Region& part : parts) {
            const Region outer = offset(part, R + w), inner = offset(part, R);
            compare([&] { return subtract(outer, inner); }, "S2 band case " + std::to_string(i));
            ring.push_back(subtract(outer, inner));
        }
        compare([&] { return unite(ring); }, "S2 union case " + std::to_string(i));
    }
}

void nearGaps()
{
    long declined = 0, made = 0;
    for (const double side : {1.0, 37.0, 1000.0}) {
        const Region outer = makeRegion(genPolygon({pt(0, 0), pt(side, 0), pt(side, side), pt(0, side)}), FillRule::NonZero);
        const double eps = outer.tolerance();
        for (const double k : {2.0, 4.0, 7.0, 7.9, 8.1, 9.0, 12.0, 40.0}) {
            const double g = k * eps;
            const Region inner = makeRegion(genPolygon({pt(g, g), pt(side - g, g), pt(side - g, side - g), pt(g, side - g)}), FillRule::NonZero);
            const long before = detail::separatedCount();
            (void)subtract(outer, inner);
            const bool used = detail::separatedCount() > before;
            (k < 8.0 ? declined : made) += (used == (k > 8.5)) ? 1 : 0;
            if (k < 8.0)
                CHECK(!used);
            each(outer, inner, "S3 side " + std::to_string(side) + " gap " + std::to_string(k) + " eps");
        }
    }
    std::printf("S3: %ld gaps under 8 eps declined, %ld above taken as expected\n", declined, made);
}

// The discs of centres (-ra, 0) and (rb, 0), radii ra and rb (touching at the origin), turned by a,
// moved by t and scaled by 2^k: their union, and a plate (the square of half side 6, turned too)
// with them as holes.
Path turnedScaled(const Path& p, double a, Point t, int k)
{
    Path q = p;
    const double c = std::cos(a), s = std::sin(a);
    for (Vertex& v : q.v) {
        const double x = v.p.x, y = v.p.y;
        v.p = pt(std::ldexp(c * x - s * y + t.x, k), std::ldexp(s * x + c * y + t.y, k));
    }
    return q;
}

void touchingCase(double ra, double rb, double a, Point t, int k, const std::string& what)
{
    const Region discs = unite(makeRegion(turnedScaled(genCircle(pt(-ra, 0), ra), a, t, k), FillRule::NonZero),
                               makeRegion(turnedScaled(genCircle(pt(rb, 0), rb), a, t, k), FillRule::NonZero));
    const Region plate = makeRegion(turnedScaled(genRect(-6, -6, 6, 6), a, t, k), FillRule::NonZero);
    each(plate, discs, what + " inside");
    const Region holed = subtract(plate, discs);
    each(holed, makeRegion(turnedScaled(genRect(4.5, 4.5, 5.5, 5.5), a, t, k), FillRule::NonZero), what + " pinched hole");
}

void touching(Rng& rng, long count)
{
    // Two cases of t_offset (O17a), then random ones.
    touchingCase(1.3088818047548787, 0.92388137510715129, 2.9105611539558729, pt(4.4316859233152144, -0.14104918649436371), -2, "S4 case a");
    touchingCase(1.2730938781878645, 1.350087550970096, 0.020138845648002623, pt(-4.3279231876965376, -1.5333885340196609), 0, "S4 case b");
    for (long i = 0; i < count; ++i)
        touchingCase(rng.uniform(0.5, 2.5), rng.uniform(0.5, 2.5), rng.uniform(0, 6.3), pt(rng.uniform(-5, 5), rng.uniform(-5, 5)),
                     rng.range(-3, 3), "S4 case " + std::to_string(i));
}

} // namespace

int main(int argc, char** argv)
{
    const Args args = parseArgs(argc, argv, 20261221, 60);
    Rng rng(args.seed);
    shrunkCopies(rng, args.count);
    bands(rng, args.count);
    nearGaps();
    touching(rng, args.count / 4 + 1);
    std::printf("%ld operations, %ld made by the fast path, %ld with the same contours bit for bit\n", g_cases, g_fast, g_same);
    CHECK(g_fast > g_cases / 4);
    return finish();
}
