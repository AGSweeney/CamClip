// CamClip v1. SPDX-License-Identifier: MIT
//
// EXPERIMENTAL: the largest inscribed circle (camclip/experimental/medial.h).
//
//   MD1 closed forms: the exact largest radius lies between the two radii, and their gap is within
//       the tolerance, at 0.5 % and at 1e-7 of the size
//   MD2 the lower radius is at most the distance of the centre from the boundary, and the centre is
//       inside, by the reference functions of the tests (not by the library)
//   MD3 no sampled point of the region has a clearance above the upper radius
//   MD4 contacts: the point rebuilt from the contour, segment and parameter is the contact, at the
//       stated distance; the nearest boundary point is among them
//   MD5 offsets: an inward offset just under the lower radius leaves something, one just over the
//       upper radius nothing (a cross-check, not a proof; a Fallback counts for nothing)
//   MD6 moves, turns, reflections, scales by powers of two (bit for bit), split walls and arcs, the
//       order and the start of the loops, repeated calls (bit for bit)
//   MD7 the outcomes without a disk are distinct, and give none
//   MD9 cells: no point of a random cell has a clearance above the cell's bound by weighted means, at random
//       points and at the corners; cells of every shape, small ones about the centres of the arcs too
//   MD8 the letters of tests/data/letters against the radius in their files, and a line of them
//
// Time budget: the default run under 1 minute on the slowest host.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <string>
#include <vector>

#include "camclip/camclip.h"
#include "camclip/experimental/medial.h"
#include "ccl.h"
#include "check.h"
#include "gen.h"
#include "medial/disk_impl.h"
#include "oracle.h"

using namespace camclip;
using namespace camclip::test;
using namespace camclip::experimental;

namespace {

int g_maxCells = 0;

double sizeOf(const Region& r)
{
    const Box b = r.bounds();
    return std::max(b.xmax - b.xmin, b.ymax - b.ymin);
}

double allowance(const Region& r) { return tolerance(r.bounds()) / 16.0; }

DiskResult solve(const Region& r, double tol)
{
    MedialOptions o;
    o.radiusTol = tol;
    const DiskResult d = largestInscribedCircle(r, o);
    if (!CHECK(d.status == Status::Ok && d.found && d.reason == MedialReason::None)) {
        std::printf("  status %d, %s, cells %d\n", static_cast<int>(d.status), reasonText(d.reason), d.cells);
        return d;
    }
    g_maxCells = std::max(g_maxCells, d.cells);
    const double gap = d.radiusUpper - d.radius;
    GUARANTEE("MD1.gap", gap / (tol > 0.0 ? tol : 0.005 * d.radiusUpper), 1.0);
    const Paths loops = r.paths();
    const double real = static_cast<double>(refDistance(loops, d.centre));
    GUARANTEE("MD2.lower", d.radius - real, 0.0);
    CHECK(refWinding(loops, d.centre) == 1);
    double nearest = HUGE_VAL;
    for (const Contact& c : d.contacts) {
        CHECK(c.contour >= 0 && c.contour < static_cast<int>(r.size()));
        const Path& p = r[static_cast<std::size_t>(c.contour)].path;
        CHECK(c.seg >= 0 && c.seg < static_cast<int>(p.segmentCount()));
        const Point q = refPointOn(p, static_cast<std::size_t>(c.seg), c.t);
        GUARANTEE("MD4.point", std::hypot(q.x - c.point.x, q.y - c.point.y) / allowance(r), 4.0);
        GUARANTEE("MD4.distance",
                  std::fabs(std::hypot(q.x - d.centre.x, q.y - d.centre.y) - c.distance) / allowance(r), 4.0);
        CHECK(c.distance <= d.radiusUpper + allowance(r));
        nearest = std::min(nearest, c.distance);
    }
    CHECK(!d.contacts.empty());
    GUARANTEE("MD4.nearest", std::fabs(nearest - real) / allowance(r), 1.0);
    return d;
}

// Both tolerances against the exact radius.
void exactly(const char* name, const Region& r, double exact, int component = -1, std::size_t contacts = 0)
{
    setContext(name);
    for (const double tol : {0.0, 1e-7 * sizeOf(r)}) {
        const DiskResult d = solve(r, tol);
        const double e = 4.0 * allowance(r);
        GUARANTEE("MD1.below", (d.radius - exact) / e, 1.0);
        GUARANTEE("MD1.above", (exact - d.radiusUpper) / e, 1.0);
        if (component >= 0)
            CHECK(d.component == component);
        if (tol > 0.0 && contacts > 0)
            CHECK_MSG(d.contacts.size() == contacts, std::to_string(d.contacts.size()));
        std::printf("DISK %-22s tol %-8.2g radius %.9g upper %.9g exact %.9g cells %d queries %d contacts %zu\n", name,
                    tol, d.radius, d.radiusUpper, exact, d.cells, d.queries, d.contacts.size());
    }
}

Path box(double x0, double y0, double x1, double y1) { return rect(x0, y0, x1, y1); }

Path hole(Path p) { return reversed(p); }

Region chambers()
{
    return makeRegion(Paths{box(0, 0, 40, 40), box(70, 0, 110, 40), box(39, 16, 71, 24)}, FillRule::NonZero);
}

// An arc of a band: centre radius rc, width w, round ends, over the angle sweep.
Region curvedSlot(double rc, double w, double sweep)
{
    const double ro = rc + 0.5 * w, ri = rc - 0.5 * w, c = std::cos(sweep), s = std::sin(sweep);
    Path p;
    p.moveTo({ro, 0}).bulgeTo({ro * c, ro * s}, std::tan(sweep / 4)).bulgeTo({ri * c, ri * s}, 1.0);
    p.bulgeTo({ri, 0}, -std::tan(sweep / 4)).bulgeTo({ro, 0}, 1.0).close();
    return makeRegion(p);
}

void tClosedForms()
{
    exactly("square", makeRegion(box(0, 0, 20, 20)), 10, 0, 4);
    exactly("rectangle", makeRegion(box(0, 0, 100, 20)), 10);
    exactly("triangle", makeRegion(polyline({{0, 0}, {6, 0}, {0, 8}}, true)), 2, 0, 3);
    exactly("disk", makeRegion(circle({0, 0}, 25)), 25, 0, 2);
    exactly("annulus", makeRegion(Paths{circle({0, 0}, 20), hole(circle({0, 0}, 10))}), 5);
    exactly("capsule", makeRegion(genSlot({3, 4}, 70, 10)), 5);
    exactly("long slot", makeRegion(box(0, 0, 100000, 4)), 2);
    exactly("turned slot", transformed(makeRegion(box(0, 0, 400, 4)), Transform::rotate(0.5)), 2);
    exactly("chambers", chambers(), 20);
    exactly("eccentric hole", makeRegion(Paths{circle({0, 0}, 20), hole(circle({8, 0}, 5))}), 11.5);
    exactly("two disks", makeRegion(Paths{circle({0, 0}, 8), circle({40, 3}, 12)}), 12, 1);
    exactly("island in annulus", makeRegion(Paths{circle({0, 0}, 30), hole(circle({0, 0}, 20)), circle({0, 0}, 8)}), 8, 2);
    exactly("curved slot", curvedSlot(50, 16, 72 * std::acos(-1.0) / 180), 8);
    exactly("two lobes", makeRegion(Paths{circle({-30, 0}, 33), circle({30, 0}, 33)}), 33);
    exactly("thin ring", makeRegion(Paths{circle({0, 0}, 1000), hole(circle({0, 0}, 999))}), 0.5);
    exactly("rounded rectangle", makeRegion(roundedRect({5, 5}, 40, 12, 6, 0.3)), 12);
    // seven upright and five level grooves, 4 wide: a crossing of two grooves holds a circle through
    // the four corners of the lands
    Paths grid;
    for (int i = 0; i < 7; ++i)
        grid.push_back(box(20.0 * i - 2, -2, 20.0 * i + 2, 82));
    for (int i = 0; i < 5; ++i)
        grid.push_back(box(-2, 20.0 * i - 2, 122, 20.0 * i + 2));
    const Region g = makeRegion(grid);
    CHECK(g.size() == 25);
    exactly("groove grid", g, 2 * std::sqrt(2.0));
    setContext("empty");
    const DiskResult none = largestInscribedCircle(Region());
    CHECK(none.status == Status::Ok && !none.found && none.component == -1 && none.contacts.empty());
}

bool sameBits(const DiskResult& a, const DiskResult& b)
{
    return a.status == b.status && a.component == b.component && a.centre.x == b.centre.x && a.centre.y == b.centre.y &&
           a.radius == b.radius && a.radiusUpper == b.radiusUpper && a.cells == b.cells && a.queries == b.queries &&
           a.contacts.size() == b.contacts.size();
}

// The radius ranges of two encodings of one region overlap.
void agree(const DiskResult& a, const DiskResult& b, double scale, double slack)
{
    CHECK(a.radius * scale <= b.radiusUpper + slack && b.radius <= a.radiusUpper * scale + slack);
}

Path splitWalls(const Path& p, int n)
{
    Path q;
    q.closed = true;
    for (std::size_t i = 0; i < p.segmentCount(); ++i) {
        const double b = p.v[i].bulge;
        for (int k = 0; k < n; ++k) {
            Vertex v;
            v.p = k == 0 ? p.v[i].p : refPointOn(p, i, static_cast<double>(k) / n);
            v.bulge = b == 0.0 ? 0.0 : std::tan(std::atan(b) / n);
            q.v.push_back(v);
        }
    }
    return q;
}

void invariants(const Region& r, const DiskResult& d)
{
    const double tol = 1e-6 * sizeOf(r);
    CHECK(sameBits(solve(r, 0.0), d));
    const DiskResult fine = solve(r, tol);
    for (const int e : {-30, 17}) {
        const Region s = transformed(r, Transform::scale(std::ldexp(1.0, e)));
        const DiskResult x = solve(s, std::ldexp(tol, e));
        CHECK(x.radius == std::ldexp(fine.radius, e) && x.radiusUpper == std::ldexp(fine.radiusUpper, e));
        CHECK(x.centre.x == std::ldexp(fine.centre.x, e) && x.centre.y == std::ldexp(fine.centre.y, e));
    }
    const double slack = 8.0 * allowance(r);
    agree(fine, solve(transformed(r, Transform::rotate(0.7, {3, 1})), tol), 1.0, slack);
    agree(fine, solve(transformed(r, Transform::mirrorX()), tol), 1.0, slack);
    const Region far = translated(r, 1e6 * sizeOf(r), -3e5 * sizeOf(r));
    agree(fine, solve(far, tol), 1.0, 8.0 * allowance(far));
    Paths other;
    for (const Contour& c : r.contours())
        other.insert(other.begin(), rotatedStart(splitWalls(c.path, 5), 2));
    const Region split = makeRegion(other);
    agree(fine, solve(split, tol), 1.0, 8.0 * std::max(split.tolerance(), allowance(r)));
}

void tInvariants()
{
    const Region shapes[] = {chambers(), makeRegion(Paths{circle({0, 0}, 20), hole(circle({8, 0}, 5))}),
                             curvedSlot(50, 16, 1.2), makeRegion(circle({1, 2}, 7))};
    for (const Region& r : shapes) {
        setContext("invariants " + std::to_string(r.segmentCount()));
        invariants(r, solve(r, 0.0));
    }
}

void tRandom(std::uint64_t seed, long count)
{
    Rng base(seed);
    long offsets = 0, offsetFallbacks = 0, empties = 0;
    for (long i = 0; i < count; ++i) {
        Rng rng = base.fork(static_cast<std::uint64_t>(i));
        setContext("random seed " + std::to_string(seed) + " case " + std::to_string(i));
        const double arcs = i % 3 == 0 ? 0.0 : 0.6;
        const Region r = makeRegion(randomLoopWithHoles(rng, rng.range(3, 60), {rng.uniform(-50, 50), 7}, 5, 40, arcs, 4));
        if (r.empty()) {
            ++empties;
            continue;
        }
        const DiskResult d = solve(r, i % 2 == 0 ? 0.0 : 1e-7 * sizeOf(r));
        const Box b = r.bounds();
        const Paths loops = r.paths();
        double deepest = 0.0;
        for (int k = 0; k < 400; ++k) {
            // half of the samples near the centre that was found
            const double w = k % 2 == 0 ? 1.0 : 0.05;
            const Point p = k % 2 == 0 ? Point{rng.uniform(b.xmin, b.xmax), rng.uniform(b.ymin, b.ymax)}
                                       : Point{d.centre.x + rng.uniform(-w, w), d.centre.y + rng.uniform(-w, w)};
            if (refWinding(loops, p) == 1)
                deepest = std::max(deepest, static_cast<double>(refDistance(loops, p)));
        }
        GUARANTEE("MD3", deepest - d.radiusUpper, 0.0);
        for (const bool over : {false, true}) {
            Report rep;
            const double margin = 64.0 * r.tolerance();
            const Region in = offset(r, over ? -(d.radiusUpper + margin) : -(d.radius - margin), OffsetOptions(), &rep);
            if (rep.status == Status::Fallback || rep.status == Status::InvalidInput) {
                ++offsetFallbacks;
                continue;
            }
            ++offsets;
            CHECK(in.empty() == over);
        }
        if (i % 10 == 0)
            invariants(r, solve(r, 0.0));
    }
    std::printf("RANDOM cases %ld empty %ld offsets %ld offset fallbacks %ld\n", count, empties, offsets, offsetFallbacks);
    CHECK(empties * 10 < count && offsetFallbacks * 10 < count);
}

void tCells(std::uint64_t seed, long count)
{
    Rng base(seed);
    long cells = 0, sharp = 0;
    for (long i = 0; i < count; ++i) {
        Rng rng = base.fork(static_cast<std::uint64_t>(i));
        setContext("cells seed " + std::to_string(seed) + " case " + std::to_string(i));
        const Region r = makeRegion(randomLoopWithHoles(rng, rng.range(3, 24), {0, 0}, 5, 40, i % 3 == 0 ? 0.0 : 0.7, 3));
        if (r.empty())
            continue;
        std::vector<Point> centres;
        for (const Contour& c : r.contours())
            for (std::size_t k = 0; k < c.path.segmentCount(); ++k) {
                ArcInfo a;
                if (arcOf(c.path, k, a))
                    centres.push_back(a.centre);
            }
        const Box b = r.bounds();
        for (const int outer : r.outerContours()) {
            const Paths loops = r.component(outer).paths();
            for (int n = 0; n < 24; ++n) {
                const double size = sizeOf(r) * std::pow(10.0, rng.uniform(-3.0, -0.3));
                const double hx = size, hy = size * std::pow(10.0, rng.uniform(-1.0, 1.0));
                Point c{rng.uniform(b.xmin, b.xmax), rng.uniform(b.ymin, b.ymax)};
                if (n % 4 == 0 && !centres.empty()) {
                    c = centres[static_cast<std::size_t>(rng.range(0, static_cast<int>(centres.size()) - 1))];
                    c.x += rng.uniform(-hx, hx);
                    c.y += rng.uniform(-hy, hy);
                }
                const double bound = cellMeanBound(r, outer, c, hx, hy);
                double most = 0.0;
                for (int k = 0; k < 24; ++k) {
                    const double u = k < 4 ? (k % 2 == 0 ? -1.0 : 1.0) : rng.uniform(-1.0, 1.0);
                    const double v = k < 4 ? (k < 2 ? -1.0 : 1.0) : rng.uniform(-1.0, 1.0);
                    const Point p{c.x + u * hx, c.y + v * hy};
                    if (refWinding(loops, p) == 1)
                        most = std::max(most, static_cast<double>(refDistance(loops, p)));
                }
                ++cells;
                sharp += most > 0.0 && bound < 1.01 * most ? 1 : 0;
                GUARANTEE("MD9", most - bound, 0.0);
            }
        }
    }
    std::printf("CELLBOUNDS %ld, within 1 %% of a sampled clearance %ld\n", cells, sharp);
    CHECK(sharp * 50 > cells);
}

void tOutcomes()
{
    setContext("outcomes");
    const Region r = chambers();
    const auto expect = [](const DiskResult& d, Status s, MedialReason why) {
        CHECK_MSG(d.status == s && d.reason == why, reasonText(d.reason));
        CHECK(!d.found && d.contacts.empty() && d.radius == 0.0 && d.radiusUpper == 0.0 && d.component == -1);
    };
    MedialOptions o;
    for (const double bad : {-1.0, std::nan(""), HUGE_VAL}) {
        o.radiusTol = bad;
        expect(largestInscribedCircle(r, o), Status::InvalidInput, MedialReason::BadOption);
    }
    o = MedialOptions();
    o.maxCells = 0;
    expect(largestInscribedCircle(r, o), Status::InvalidInput, MedialReason::BadOption);
    o.maxCells = 2;
    const Region hard = makeRegion(Paths{circle({0, 0}, 20), hole(circle({8, 0}, 5))});
    expect(largestInscribedCircle(hard, o), Status::Fallback, MedialReason::WorkLimit);
    o = MedialOptions();
    o.radiusTol = 1e-14;
    expect(largestInscribedCircle(r, o), Status::Fallback, MedialReason::ToleranceFloor);
    Path bad = box(0, 0, 1, 1);
    bad.v[1].p.x = std::nan("");
    expect(largestInscribedCircle(makeRegion(bad)), Status::InvalidInput, MedialReason::Upstream);
}

void tLetters()
{
    const std::string dir = std::string(sourceDir()) + "/tests/data/letters/dejavu_";
    Paths line;
    double x = 0.0, widest = 0.0;
    int letters = 0;
    for (const char* code : {"036", "037", "038", "046", "056", "064", "066", "082", "083", "097", "103", "105", "109",
                             "111", "115", "123", "125"}) {
        setContext(std::string("letter ") + code);
        CclCase c;
        std::string error;
        if (!CHECK_MSG(readCclFile(dir + code + ".ccl", c, &error), error))
            continue;
        ++letters;
        double radius = 0.0;
        CHECK(c.expect.size() > 0);
        for (const auto& e : c.expect)
            if (e.first == "radius")
                CHECK(cclParseNumber(e.second, radius));
        const Region r = makeRegion(c.operand(0));
        const DiskResult d = solve(r, 1e-7);
        solve(r, 0.0);
        CHECK_NEAR(d.radius, radius, 1.1e-6);
        widest = std::max(widest, d.radius);
        const Box b = r.bounds();
        for (const Path& p : r.paths())
            line.push_back(translated(p, x - b.xmin, 0.0));
        x += b.xmax - b.xmin + 1.0;
    }
    CHECK(letters == 17);
    setContext("line of letters");
    const Region all = makeRegion(line);
    CHECK_NEAR(solve(all, 1e-7).radius, widest, 1e-6);
}

} // namespace

int main(int argc, char** argv)
{
    const Args args = parseArgs(argc, argv, 20261219, 300);
    tClosedForms();
    tInvariants();
    tOutcomes();
    tLetters();
    tRandom(args.seed, args.count);
    tCells(args.seed + 1, 2 * args.count);
    setContext("");
    std::printf("CELLS most %d\n", g_maxCells);
    return finish();
}
