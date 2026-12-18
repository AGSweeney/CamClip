// CamClip 1.1. SPDX-License-Identifier: MIT
//
// The release fixtures and the replay of plain numeric moves (docs/geometry3d.md section 5.5,
// V24, V25 and V28), with the moves and fixtures of examples/stock3d (moves3.h, fixtures3.h).
//
//   V24.1 concentric fixture: the volume after A and after both cuts against 3600 pi and
//         3525 pi, in both cut orders, within the tube bound of section 4.7 (rho = 9 m eps)
//   V24.2 its sections at Z -8, -5, -2 against 400 pi, 375 pi, 300 pi
//   V24.3 the two cut orders give the same solid: the volume of their exclusive or within the
//         sum of their bounds
//   V24.4 every boundary edge of every slab of every result is an arc, and every vertex and
//         arc middle lies within rho of one of the fixture's circles
//   V24.5 the separated-slab fixture made by a cut: sectionAt and materialAbove differ as
//         stated (sectionAt(1.5) empty, materialAbove(1.5) the footprint bit for bit)
//   V24.6 every cut of the fixtures has status Ok and no planar report other than Ok
//   V25.1 offset fixture (B about (8, 0)): volumes and sections against the lens formula
//   V25.2 a progressively refined grid of the offset section at Z -2 agrees with the closed
//         form within its own sampling bound 2 sqrt(2) h P + 2 pi h^2 C (a secondary check)
//   V25.3 arcs rebuilt from the position before, the end and the absolute XY centre: direction,
//         turns (P - 1 for planar ends that are not near; for near ends the sweep nearest P
//         whole turns, on either side of the start and on its ray) and Z change kept, the
//         radius mismatch reported, zero-length moves skipped, rapids never cutting
//   V25.4 refusals: no start position, near planar ends (equal, or apart by at most the
//         caller's mismatch limit) without a turn word, a rapid flagged as cutting (the
//         refusal carries no partial path), a negative turn word, a mismatch above the
//         caller's limit; a cutting plunge then a cutting helix refused by cutStock with the
//         helix's index and the stock unchanged; an unflagged move through the stock and a
//         flagged move above it remove nothing
//   V28.1 seeded random cuts (t28Rigid): the same local data in a random frame give the same
//         slabs bit for bit
//   V28.2 exact rigid motions of the data (quarter turns about z, integer translations in x, y
//         and z): the remaining volumes agree within the sum of their bounds
//   V28.3 subdivision (t28Subdivide): each cutting move split at t = 1/2, and the moves cut one
//         call at a time: the exclusive or with the whole batch within the bounds
//   V28.4 volume identity (t28Identity): V(stock) - V(cut) against V(stock intersect removals)
//   V28.5 monotonic removal (t28Monotone): after each move the solid holds no material that
//         was not there before, up to the bound
//   V28.6 arbitrary rigid motions (t28Rotate): the data rotated by a random angle and
//         translated by up to 1e4 in x and y (an integer up to 100 in z), every coordinate
//         rounded: the remaining volumes agree within the two tubes widened by 8 delta, delta
//         the displacement of a rounded rotated point
//
//   r_release3 [seed] [count]    seeds of the random sections: seed + 0 (t28Rigid),
//                                + 1 (t28Subdivide), + 2 (t28Identity), + 3 (t28Monotone),
//                                + 4 (t28Rotate)

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <map>
#include <string>
#include <vector>

#include "../../examples/stock3d/fixtures3.h"
#include "camclip/camclip3d.h"
#include "check.h"
#include "gen.h"

using namespace camclip;
using namespace stock3d;
using camclip::test::Rng;

namespace {

// ---- Worst cases with their reproducing input (as t_sweep3).

std::string g_case;
std::map<std::string, std::pair<double, std::string>> g_worst;

void setCase(const char* section, std::uint64_t seed, long c)
{
    char buf[160];
    std::snprintf(buf, sizeof buf, "%s seed %llu case %ld", section, static_cast<unsigned long long>(seed), c);
    g_case = buf;
    camclip::test::setContext(g_case);
}

bool GW(const char* id, double measured, double bound)
{
    const bool ok = GUARANTEE(id, measured, bound);
    double f = bound > 0.0 ? measured / bound : (measured == 0.0 ? 0.0 : HUGE_VAL);
    if (std::isnan(f))
        f = HUGE_VAL;
    auto it = g_worst.find(id);
    if (it == g_worst.end() || f > it->second.first)
        g_worst[id] = {f, g_case};
    return ok;
}

void printWorst()
{
    for (const auto& kv : g_worst)
        std::printf("WORST %s: %.3g of the bound at %s\n", kv.first.c_str(), kv.second.first, kv.second.second.c_str());
}

double volumeOf(const LayeredSolid& s)
{
    const Result3<double> v = volume(s);
    CHECK(v.hasValue());
    return v.hasValue() ? *v.value : 0.0;
}

double seconds(std::chrono::steady_clock::time_point t0)
{
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}

// Every planar report of a result Ok.
bool reportsOk(const Result3Info& r)
{
    for (const NestedReport& n : r.nested)
        if (n.report.status != Status::Ok)
            return false;
    return true;
}

bool sameSlabs(const LayeredSolid& a, const LayeredSolid& b)
{
    if (a.size() != b.size())
        return false;
    for (std::size_t i = 0; i < a.size(); ++i) {
        const Slab3& x = a.slabs()[i];
        const Slab3& y = b.slabs()[i];
        if (x.zLow != y.zLow || x.zHigh != y.zHigh || !equalRegions(x.region, y.region))
            return false;
    }
    return true;
}

// ---- V24 and V25: the fixtures.

struct FixtureRun {
    LayeredSolid solid;
    double rho = 0.0;       // 9 m eps over both cuts
    double afterA = 0.0;    // the volume after A (A first), else NaN
    bool ok = true;
    double ms = 0.0;
};

FixtureRun runFixture(bool offset, bool aFirst)
{
    FixtureRun out;
    out.afterA = std::nan("");
    const Result3<LayeredSolid> made = extrude(stockRegion(), kStockLow, kStockHigh);
    CHECK(made.hasValue());
    if (!made.hasValue()) {
        out.ok = false;
        return out;
    }
    out.solid = *made.value;
    double eps = 0.0;
    long m = 0;
    for (int k = 0; k < 2; ++k) {
        const Program p = (k == 0) == aFirst ? cutA() : cutB(offset);
        const CutRun run = runProgram(out.solid, p);
        out.ms += 1e3 * run.seconds;
        const bool good = run.replay.ok() && run.result.status == Status3::Ok && reportsOk(run.result);
        out.ok = out.ok && good;
        eps = std::max(eps, run.result.tolerance.length);
        for (const bool c : run.replay.cutting)
            m += c ? 1 : 0;
        if (k == 0 && aFirst)
            out.afterA = volumeOf(out.solid);
    }
    out.rho = 9.0 * static_cast<double>(m) * eps;
    return out;
}

// The distance of p from the nearest fixture circle.
double offCircles(Point p, const std::vector<Circle>& circles)
{
    double d = HUGE_VAL;
    for (const Circle& c : circles)
        d = std::min(d, std::fabs(std::hypot(p.x - c.x, p.y - c.y) - c.r));
    return d;
}

void boundaryOnCircles(const char* id, const LayeredSolid& s, bool offset, double rho, long& lines, long& arcs)
{
    const std::vector<Circle> circles = fixtureCircles(offset);
    for (const Slab3& slab : s.slabs())
        for (const Contour& c : slab.region.contours())
            for (std::size_t k = 0; k < c.path.segmentCount(); ++k) {
                GW(id, offCircles(c.path.start(k), circles), rho);
                ArcInfo a;
                if (!arcOf(c.path, k, a)) {
                    ++lines;
                    continue;
                }
                ++arcs;
                const double mid = a.startAngle + 0.5 * a.sweep;
                GW(id, offCircles(Point{a.centre.x + a.radius * std::cos(mid), a.centre.y + a.radius * std::sin(mid)},
                                  circles),
                   rho);
            }
}

void fixture(bool offset)
{
    const char* section = offset ? "t25Offset" : "t24Concentric";
    setCase(section, 0, 0);
    const Expected want = expected(offset);
    const char* idVol = offset ? "V25.1 offset fixture: volume against the closed form"
                               : "V24.1 concentric fixture: volume against the closed form";
    const char* idSec = offset ? "V25.1 offset fixture: sections at Z -8, -5, -2 against the closed forms"
                               : "V24.2 concentric fixture: sections at Z -8, -5, -2 against the closed forms";
    const char* idEdge = "V24.4 boundary vertices and arc middles on a fixture circle (within rho)";
    long wrong = 0;
    FixtureRun runs[2];
    for (int order = 0; order < 2; ++order) {
        setCase(section, 0, order);
        const bool aFirst = order == 0;
        FixtureRun& r = runs[order];
        r = runFixture(offset, aFirst);
        wrong += r.ok ? 0 : 1;
        const double v = volumeOf(r.solid);
        if (aFirst) {
            const double b = volumeBound(offset, true, false, r.rho, r.afterA);
            GW(idVol, std::fabs(r.afterA - want.afterA), b);
            std::printf("INFO %s %s first: after A %.17g (closed form %.17g, error %.3g, bound %.3g)\n", section,
                        aFirst ? "A" : "B", r.afterA, want.afterA, std::fabs(r.afterA - want.afterA), b);
        }
        const double vb = volumeBound(offset, true, true, r.rho, v);
        GW(idVol, std::fabs(v - want.afterBoth), vb);
        std::printf("INFO %s %s first: volume %.17g (closed form %.17g, error %.3g, bound %.3g, relative %.3g), %zu "
                    "slabs, %.2f ms\n",
                    section, aFirst ? "A" : "B", v, want.afterBoth, std::fabs(v - want.afterBoth), vb,
                    std::fabs(v - want.afterBoth) / want.afterBoth, r.solid.size(), r.ms);
        for (int k = 0; k < 3; ++k) {
            const double z = kSectionLevels[k];
            const Result3<Region> s = sectionAt(r.solid, z);
            CHECK(s.hasValue());
            if (!s.hasValue()) {
                ++wrong;
                continue;
            }
            long arcs = 0, lines = 0;
            for (const Contour& c : s.value->contours())
                for (std::size_t e = 0; e < c.path.segmentCount(); ++e)
                    (c.path.isArc(e) ? arcs : lines) += 1;
            const double a = s.value->area();
            const double ab = sectionBound(offset, true, true, z, r.rho);
            GW(idSec, std::fabs(a - want.sections[k]), ab);
            std::printf("INFO %s %s first: section at %g area %.17g (closed form %.17g, error %.3g, bound %.3g), %zu "
                        "contours, %ld arcs retained, %ld lines\n",
                        section, aFirst ? "A" : "B", z, a, want.sections[k], std::fabs(a - want.sections[k]), ab,
                        s.value->size(), arcs, lines);
        }
        long lines = 0, arcs = 0;
        boundaryOnCircles(idEdge, r.solid, offset, r.rho, lines, arcs);
        GW("V24.4 every boundary edge of every slab is an arc (lines)", static_cast<double>(lines), 0.0);
    }
    setCase(section, 0, 2);
    const Result3<LayeredSolid> x = exclusiveOr(runs[0].solid, runs[1].solid);
    CHECK(x.hasValue());
    if (x.hasValue()) {
        const double xb = volumeBound(offset, true, true, runs[0].rho + 4.0 * x.tolerance.length, 0.0) +
                          volumeBound(offset, true, true, runs[1].rho + 4.0 * x.tolerance.length, 0.0);
        const double xv = volumeOf(*x.value);
        GW("V24.3 the two cut orders: volume of the exclusive or", xv, xb);
        std::printf("INFO %s: exclusive or of the two orders %.3g (bound %.3g); levels equal %s\n", section, xv, xb,
                    sameSlabs(runs[0].solid, runs[1].solid) ? "and slabs equal bit for bit" : "not bit for bit");
    } else {
        ++wrong;
    }
    GW("V24.6 every fixture cut Ok, every planar report Ok (wrong)", static_cast<double>(wrong), 0.0);
}

// V25.2: a grid of cell centres over the offset section at Z -2 (A first), refined.
void gridCheck()
{
    setCase("t25Grid", 0, 0);
    const FixtureRun r = runFixture(true, true);
    const Result3<Region> s = sectionAt(r.solid, -2.0);
    CHECK(s.hasValue());
    if (!s.hasValue())
        return;
    const double want = expected(true).sections[2];
    // The exact boundary: the stock circle and the boundary of the union of the discs A and B
    // (at most the two circles); two components.
    const double P = 2.0 * kPi * (20.0 + 10.0 + 5.0);
    const double C = 2.0;
    const double lo = -20.5, hi = 20.5;
    for (int n = 64; n <= 1024; n *= 2) {
        setCase("t25Grid", 0, n);
        const double h = (hi - lo) / n;
        long inside = 0;
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j) {
                const Point p{lo + (i + 0.5) * h, lo + (j + 0.5) * h};
                inside += locate(*s.value, p, 0.0) == Location::Outside ? 0 : 1;
            }
        const double area = static_cast<double>(inside) * h * h;
        const double bound = 2.0 * std::sqrt(2.0) * h * P + 2.0 * kPi * h * h * C;
        GW("V25.2 refined grid of the offset section against the closed form (sampling bound)", std::fabs(area - want),
           bound);
        std::printf("INFO t25Grid: %d x %d cells of %.4g mm: area %.10g, closed form %.10g, error %.3g, sampling "
                    "bound %.3g, computed section error %.3g\n",
                    n, n, h, area, want, std::fabs(area - want), bound, std::fabs(s.value->area() - want));
    }
}

// V24.5: the separated-slab fixture made by a cut.
void separatedSlabs()
{
    setCase("t24Separated", 0, 0);
    long wrong = 0;
    const Region square = makeRegion(rect(-5, -5, 5, 5));
    LayeredSolid s = *extrude(square, 0.0, 3.0).value;
    const Result3<std::size_t> cut = removePrism(s, makeRegion(rect(-10, -10, 10, 10)), 1.0, 2.0);
    wrong += cut.hasValue() && *cut.value == 2 ? 0 : 1;
    const Result3<Region> at = sectionAt(s, 1.5);
    const Result3<Region> above = materialAbove(s, 1.5);
    const Result3<Region> atTop = sectionAt(s, 3.0);
    const Result3<Region> below = sectionBelow(s, 3.0);
    wrong += at.hasValue() && at.value->empty() ? 0 : 1;
    wrong += above.hasValue() && equalRegions(*above.value, square) ? 0 : 1;
    wrong += atTop.hasValue() && atTop.value->empty() ? 0 : 1;
    wrong += below.hasValue() && equalRegions(*below.value, square) ? 0 : 1;
    wrong += volumeOf(s) == 200.0 ? 0 : 1;
    GW("V24.5 separated slabs: sectionAt and materialAbove differ as stated (wrong)", static_cast<double>(wrong), 0.0);
}

// ---- V25.3 and V25.4: the replay.

void replayRules()
{
    setCase("t25Replay", 0, 0);
    long wrong = 0;
    auto expect = [&](bool ok, const char* what) {
        if (!ok) {
            ++wrong;
            std::printf("FAIL t25Replay: %s\n", what);
        }
    };
    const Frame3 frame;
    // Directions and turns of the fixtures' arcs.
    {
        const Replay a = replay(frame, true, cutA().start, cutA().moves, 1e-3);
        expect(a.ok() && a.path.size() == 5, "cut A replays into five segments");
        if (a.ok() && a.path.size() == 5) {
            const Segment3& s = a.path.segments()[2];
            const Result3<HelixForm3> f = helixForm(s);
            expect(s.kind() == SegmentKind3::Arc && s.turns() == 1 && f.hasValue() && f.value->sweep > 0 &&
                       std::fabs(f.value->sweep - 2 * kPi) < 1e-12 && f.value->radius == 4.0,
                   "a counter-clockwise full circle with P1: one turn, sweep 2 pi, radius 4");
            expect(a.cutting == std::vector<bool>{false, true, true, false, false}, "cut A's flags are its own");
            expect(a.rapids == std::vector<std::size_t>{0, 4}, "cut A's rapids are listed");
        }
        const Replay b = replay(frame, true, cutB(true).start, cutB(true).moves, 1e-3);
        expect(b.ok() && b.path.size() == 5, "cut B (offset) replays into five segments");
        if (b.ok() && b.path.size() == 5) {
            const Result3<HelixForm3> f = helixForm(b.path.segments()[2]);
            expect(b.path.segments()[2].turns() == 1 && f.hasValue() && f.value->sweep < 0 &&
                       std::fabs(f.value->sweep + 2 * kPi) < 1e-12,
                   "a clockwise full circle with P1: sweep -2 pi");
        }
    }
    // P for distinct planar ends: P - 1 extra turns; Z change kept as a helix.
    {
        const std::vector<Move> moves = {arc(false, 0, 4, 0, 0, 0, 2, true), arc(true, 4, 0, -1, 0, 0, 0, true),
                                         arc(false, 4, 0, -3, 0, 0, 1, false)};
        const Replay r = replay(frame, true, Point3{4, 0, 0}, moves, 1e-3);
        expect(r.ok() && r.path.size() == 3, "three arcs replay");
        if (r.ok() && r.path.size() == 3) {
            const Segment3& s0 = r.path.segments()[0];
            const Segment3& s1 = r.path.segments()[1];
            const Segment3& s2 = r.path.segments()[2];
            const Result3<HelixForm3> f0 = helixForm(s0), f1 = helixForm(s1), f2 = helixForm(s2);
            expect(s0.kind() == SegmentKind3::Arc && s0.turns() == 1 && f0.hasValue() &&
                       std::fabs(f0.value->sweep - 2.5 * kPi) < 1e-12,
                   "P2 with distinct ends: one extra turn, sweep 5 pi / 2");
            expect(s1.kind() == SegmentKind3::Helix && s1.turns() == 0 && f1.hasValue() && f1.value->rise == -1.0 &&
                       std::fabs(f1.value->sweep + 0.5 * kPi) < 1e-12,
                   "a clockwise arc with a Z change is a helix with its rise, sweep -pi / 2");
            expect(s2.kind() == SegmentKind3::Helix && s2.turns() == 1 && f2.hasValue() && f2.value->rise == -2.0,
                   "P1 with equal planar ends and a Z change: one turn of a helix");
            expect(r.cutting == std::vector<bool>{true, true, false}, "flags as given");
        }
    }
    // The radius mismatch: reported, and refused above the caller's limit.
    {
        const std::vector<Move> moves = {arc(false, 0, 4.001, 0, 0, 0, 0, true)};
        const Replay loose = replay(frame, true, Point3{4, 0, 0}, moves, 2e-3);
        expect(loose.ok() && std::fabs(loose.worstMismatch - (4.001 - 4.0)) <= 1e-15,
               "the mismatch is reported as | |end - centre| - |start - centre| |");
        const Replay tight = replay(frame, true, Point3{4, 0, 0}, moves, 5e-4);
        expect(tight.error == ReplayError::Mismatch && tight.move == 0, "a mismatch above the limit is refused");
    }
    // Zero-length moves are skipped and listed; rapids never cut.
    {
        const std::vector<Move> moves = {rapid(0, 0, 5), rapid(1, 0, 5), feed(1, 0, 5, true), feed(2, 0, 5, true)};
        const Replay r = replay(frame, true, Point3{0, 0, 5}, moves, 1e-3);
        expect(r.ok() && r.skipped == std::vector<std::size_t>{0, 2} && r.path.size() == 2 &&
                   r.cutting == std::vector<bool>{false, true} && r.source == std::vector<std::size_t>{1, 3},
               "zero-length moves skipped, the others kept with their move index");
    }
    // Near planar ends with P: the sweep nearest P whole turns, on either side of the start and
    // on its ray (an end off by a unit in the last place, or radially within the limit).
    {
        const double up = std::nextafter(4.0, 5.0);
        struct Near {
            bool cw;
            double x, y;
            int p;
            const char* what;
        };
        const Near cases[] = {
            {false, up, 0.0, 1, "P1, the end one ulp out on the start's ray, counter-clockwise: one turn"},
            {true, up, 0.0, 1, "P1, the end one ulp out on the start's ray, clockwise: one turn"},
            {false, 4.000001, 0.0, 2, "P2, the end 1e-6 out on the start's ray: two turns"},
            {false, 4.0, 1e-300, 1, "P1, the end just ahead of the start, counter-clockwise: one turn"},
            {true, 4.0, 1e-300, 1, "P1, the end just behind the start, clockwise: one turn"},
            {false, 4.0, -1e-300, 1, "P1, the end just behind the start, counter-clockwise: one turn"},
            {true, 4.0, -1e-300, 1, "P1, the end just ahead of the start, clockwise: one turn"},
            {false, 4.0, 1e-4, 3, "P3, the end 1e-4 ahead, counter-clockwise: three turns"},
            {false, 4.0, -1e-4, 3, "P3, the end 1e-4 behind, counter-clockwise: three turns"},
        };
        for (const Near& c : cases) {
            const Replay r = replay(frame, true, Point3{4, 0, -1}, {arc(c.cw, c.x, c.y, -1, 0, 0, c.p, true)}, 1e-3);
            bool good = r.ok() && r.path.size() == 1;
            if (good) {
                const Segment3& s = r.path.segments()[0];
                const Result3<HelixForm3> f = helixForm(s);
                good = s.kind() == SegmentKind3::Arc && f.hasValue() && (f.value->sweep < 0) == c.cw &&
                       std::fabs(std::fabs(f.value->sweep) - 2.0 * kPi * c.p) < 1e-3;
            }
            expect(good, c.what);
        }
    }
    GW("V25.3 arcs rebuilt with direction, turns and Z change; mismatch reported (wrong)", static_cast<double>(wrong),
       0.0);

    setCase("t25Refusals", 0, 0);
    wrong = 0;
    {
        const Replay r = replay(frame, false, Point3{}, cutA().moves, 1e-3);
        expect(r.error == ReplayError::NoStart, "no start position");
        const Replay t = replay(frame, true, Point3{4, 0, -4}, {arc(false, 4, 0, -4, 0, 0, 0, true)}, 1e-3);
        expect(t.error == ReplayError::MissingTurns && t.move == 0, "equal planar ends without P");
        const Replay t2 = replay(frame, true, Point3{4, 0, 0}, {arc(false, 4, 0, -4, 0, 0, 0, true)}, 1e-3);
        expect(t2.error == ReplayError::MissingTurns, "equal planar ends with a Z change and without P");
        // Near planar ends without P: refused whether or not the ends are equal bit for bit.
        const double up = std::nextafter(4.0, 5.0);
        const Replay n1 = replay(frame, true, Point3{4, 0, -1}, {arc(false, up, 0, -1, 0, 0, 0, true)}, 1e-3);
        expect(n1.error == ReplayError::MissingTurns && n1.move == 0,
               "the end one ulp out on the start's ray without P");
        const Replay n2 = replay(frame, true, Point3{4, 0, -1}, {arc(false, 4.000001, 0, -1, 0, 0, 0, true)}, 1e-3);
        expect(n2.error == ReplayError::MissingTurns, "the end 1e-6 out on the start's ray without P");
        const Replay n3 = replay(frame, true, Point3{4, 0, -1}, {arc(true, 4, 1e-300, -1, 0, 0, 0, true)}, 1e-3);
        expect(n3.error == ReplayError::MissingTurns, "the end just behind the start, clockwise, without P");
        const Replay n4 = replay(frame, true, Point3{4, 0, -1}, {arc(false, 4, 1e-300, -1, 0, 0, 0, true)}, 1e-3);
        expect(n4.error == ReplayError::MissingTurns, "the end just ahead of the start, counter-clockwise, without P");
        const Replay n5 = replay(frame, true, Point3{4, 0, 0}, {arc(false, 4, 1e-3, -2, 0, 0, 0, true)}, 1e-3);
        expect(n5.error == ReplayError::MissingTurns, "ends at the limit apart, with a Z change, without P");
        // Ends farther apart than the limit are not near: no turn word needed.
        const Replay far2 = replay(frame, true, Point3{4, 0, -1}, {arc(false, 4, 2e-3, -1, 0, 0, 0, true)}, 1e-3);
        expect(far2.ok() && far2.path.size() == 1 && helixForm(far2.path.segments()[0]).hasValue() &&
                   helixForm(far2.path.segments()[0]).value->sweep < 1e-3,
               "ends twice the limit apart without P: the short arc");
        const Replay rc = replay(frame, true, Point3{0, 0, 5},
                                 {rapid(1, 0, 5), feed(2, 0, 5, true), Move{MoveKind::Rapid, 0, 0, -3, 0, 0, 0, true}},
                                 1e-3);
        expect(rc.error == ReplayError::RapidCut && rc.move == 2, "a rapid flagged as cutting");
        expect(rc.path.size() == 0 && rc.cutting.empty() && rc.source.empty() && rc.rapids.empty() &&
                   rc.skipped.empty() && rc.worstMismatch == 0.0,
               "a refused replay carries no partial path, flags or lists");
        const Replay bt = replay(frame, true, Point3{4, 0, 0}, {arc(false, 0, 4, 0, 0, 0, -1, true)}, 1e-3);
        expect(bt.error == ReplayError::BadTurns, "a negative turn word");
        const Replay zr = replay(frame, true, Point3{4, 0, 0}, {arc(false, 0, 4, 0, 4, 0, 0, true)}, 1e-3);
        expect(zr.error == ReplayError::Refused && zr.status == Status3::InvalidInput && zr.reason == Reason3::ZeroRadius,
               "a centre at the start: refused by arc3 (ZeroRadius)");
    }
    {
        LayeredSolid stock = *extrude(stockRegion(), kStockLow, kStockHigh).value;
        const LayeredSolid before = stock;
        Program helix;
        helix.cutter = flatCutter(3.0, 20.0);
        helix.start = Point3{14, 0, 5};
        // The plunge before the helix cuts: a batch published move by move would keep it.
        helix.moves = {feed(14, 0, -1, true), arc(false, 14, 0, -2, 10, 0, 1, true)};
        const CutRun h = runProgram(stock, helix);
        expect(h.replay.ok() && h.result.status == Status3::Unsupported && h.result.reason == Reason3::NotConstantLevel &&
                   h.result.segment == 1 && h.result.operation == 1 && stock == before,
               "a cutting helix: Unsupported with its index, the stock unchanged");
        Program through;
        through.cutter = flatCutter(3.0, 20.0);
        through.start = Point3{-30, 0, -5};
        through.moves = {feed(30, 0, -5, false), feed(30, 30, -5, false)};
        const CutRun t = runProgram(stock, through);
        expect(t.result.status == Status3::Ok && stock == before, "unflagged moves through the stock remove nothing");
        Program above;
        above.cutter = flatCutter(3.0, 20.0);
        above.start = Point3{-30, 0, 0};
        above.moves = {feed(30, 0, 0, true)};
        const CutRun a = runProgram(stock, above);
        expect(a.result.status == Status3::Ok && stock == before,
               "a flagged move with its tip at the top of the stock removes nothing");
    }
    GW("V25.4 replay and cut refusals; unflagged moves remove nothing (wrong)", static_cast<double>(wrong), 0.0);
}

// ---- V28: seeded random invariants.

// A random case: a rectangle of stock, a cutter and a continuous path of one to three moves,
// every coordinate on a grid of 2^-6 (levels 2^-2), so that quarter turns and integer
// translations of the data are exact.
struct Case {
    double x0 = 0, y0 = 0, x1 = 0, y1 = 0, z0 = 0, z1 = 0;
    Cutter3 cutter;
    Point3 start;
    std::vector<Move> moves;
    // A stock rectangle given by its four corners in order (counter-clockwise), when the case
    // is rotated by an arbitrary angle; otherwise the rectangle above.
    bool quad = false;
    double qx[4] = {0, 0, 0, 0}, qy[4] = {0, 0, 0, 0};
};

double grid(Rng& rng, double lo, double hi, double step)
{
    const int n = static_cast<int>((hi - lo) / step);
    return lo + step * rng.range(0, n);
}

Case randomCase(Rng& rng)
{
    Case c;
    c.x0 = grid(rng, -12, 0, 1.0 / 64);
    c.y0 = grid(rng, -12, 0, 1.0 / 64);
    c.x1 = c.x0 + grid(rng, 3, 14, 1.0 / 64);
    c.y1 = c.y0 + grid(rng, 3, 14, 1.0 / 64);
    c.z0 = grid(rng, -6, 0, 0.25);
    c.z1 = c.z0 + grid(rng, 1, 5, 0.25);
    c.cutter = flatCutter(grid(rng, 0.25, 3, 1.0 / 16), grid(rng, 0.5, 6, 0.125));
    auto level = [&]() { return grid(rng, c.z0 - 1, c.z1 + 0.5, 0.25); };
    auto xy = [&]() { return grid(rng, -14, 14, 1.0 / 64); };
    c.start = Point3{xy(), xy(), level()};
    Point3 at = c.start;
    const int n = rng.range(1, 3);
    for (int k = 0; k < n; ++k) {
        const bool cut = k == 0 || rng.coin(0.85);
        const int kind = rng.range(0, 2);
        Move m;
        if (kind == 0) {   // a line at one level
            do {
                m = feed(xy(), xy(), at.z, cut);
            } while (m.x == at.x && m.y == at.y);
        } else if (kind == 1) {   // an arc about z
            double cx = 0, cy = 0;
            do {
                cx = xy();
                cy = xy();
            } while (std::hypot(at.x - cx, at.y - cy) < 0.5);
            // The end on the circle's ray at a random angle, rounded to the grid: the replay's
            // mismatch limit is that rounding.
            const double R = std::hypot(at.x - cx, at.y - cy);
            const double ang = rng.uniform(0, 2 * kPi);
            const double ex = std::round((cx + R * std::cos(ang)) * 64) / 64;
            const double ey = std::round((cy + R * std::sin(ang)) * 64) / 64;
            const bool same = ex == at.x && ey == at.y;
            int turns = same ? 1 : (rng.coin(0.2) ? 2 : 0);
            // Ends within the replay's limit of each other are near: the turn word is required.
            if (turns == 0 && std::hypot(ex - at.x, ey - at.y) <= 1.0 / 64)
                turns = 1;
            if (ex == cx && ey == cy)
                m = feed(at.x, at.y, level(), cut);
            else
                m = arc(rng.coin(), ex, ey, at.z, cx, cy, turns, cut);
        } else {   // a plunge or retract
            double z = level();
            while (z == at.z)
                z = level();
            m = feed(at.x, at.y, z, cut);
        }
        if (m.kind == MoveKind::Feed && m.x == at.x && m.y == at.y && m.z == at.z)
            continue;
        c.moves.push_back(m);
        at = Point3{m.x, m.y, m.z};
    }
    return c;
}

// The tube bound of a remaining volume of case c after its cutting moves (section 4.7): the
// stock's rectangle and every exact footprint boundary (a line: 2 L + 2 pi r; an arc of radius
// R and sweep phi: (R + r) phi + |R - r| phi + 2 pi r, two components; a plunge: 2 pi r), over
// the stock's thickness, G11 of the areas, and the rounding of V.
double caseBound(const Case& c, const Replay& rp, double rho, double V)
{
    const double r = c.cutter.radius;
    double P = 2.0 * ((c.x1 - c.x0) + (c.y1 - c.y0)), C = 1.0, A = (c.x1 - c.x0) * (c.y1 - c.y0);
    for (std::size_t k = 0; k < rp.path.size(); ++k) {
        if (!rp.cutting[k])
            continue;
        const Segment3& s = rp.path.segments()[k];
        if (s.kind() == SegmentKind3::Line) {
            const double L = std::hypot(s.end().x - s.start().x, s.end().y - s.start().y);
            P += 2.0 * L + 2.0 * kPi * r;
            C += 1.0;
            A += 2.0 * r * L + kPi * r * r;
        } else {
            const Result3<HelixForm3> f = helixForm(s);
            const double R = f.hasValue() ? f.value->radius : 0.0;
            const double phi = f.hasValue() ? std::min(std::fabs(f.value->sweep), 2.0 * kPi) : 2.0 * kPi;
            P += (R + r) * phi + std::fabs(R - r) * phi + 2.0 * kPi * r;
            C += 2.0;
            A += kPi * (R + r) * (R + r);
        }
    }
    // A little margin on the lengths for the rounding of R and phi above.
    P *= 1.0 + 1e-12;
    const double H = c.z1 - c.z0;
    return H * (2.0 * rho * P + kPi * rho * rho * C + 1e-13 * 2.0 * A) + 0x1p-52 * std::fabs(V);
}

LayeredSolid stockOf(const Case& c, const Frame3& f = Frame3())
{
    const Path outline = c.quad ? polyline({Point{c.qx[0], c.qy[0]}, Point{c.qx[1], c.qy[1]}, Point{c.qx[2], c.qy[2]},
                                            Point{c.qx[3], c.qy[3]}},
                                           true)
                                : rect(c.x0, c.y0, c.x1, c.y1);
    const Result3<LayeredSolid> s = extrude(makeRegion(outline), c.z0, c.z1, f);
    CHECK(s.hasValue());
    return s.hasValue() ? *s.value : LayeredSolid(f);
}

long cuttingCount(const Replay& rp)
{
    long m = 0;
    for (const bool b : rp.cutting)
        m += b ? 1 : 0;
    return m;
}

// The case transformed exactly: q quarter turns about z, then translated by (dx, dy, dz).
Case moved(const Case& c, int q, double dx, double dy, double dz)
{
    auto rot = [&](double& x, double& y) {
        for (int k = 0; k < q; ++k) {
            const double t = x;
            x = -y;
            y = t;
        }
        x += dx;
        y += dy;
    };
    Case m = c;
    double ax = c.x0, ay = c.y0, bx = c.x1, by = c.y1;
    rot(ax, ay);
    rot(bx, by);
    m.x0 = std::min(ax, bx);
    m.x1 = std::max(ax, bx);
    m.y0 = std::min(ay, by);
    m.y1 = std::max(ay, by);
    m.z0 = c.z0 + dz;
    m.z1 = c.z1 + dz;
    rot(m.start.x, m.start.y);
    m.start.z += dz;
    for (Move& mv : m.moves) {
        rot(mv.x, mv.y);
        rot(mv.i, mv.j);
        mv.z += dz;
    }
    return m;
}

struct Cut {
    LayeredSolid solid;
    Replay replay;
    double eps = 0.0;
    double rho = 0.0;
    bool ok = false;
};

Cut cutCase(const Case& c, const Frame3& f = Frame3(), double maxMismatch = 1.0 / 64)
{
    Cut out;
    out.solid = stockOf(c, f);
    Program p;
    p.cutter = c.cutter;
    p.start = c.start;
    p.moves = c.moves;
    const CutRun run = runProgram(out.solid, p, maxMismatch);
    out.replay = run.replay;
    out.ok = run.replay.ok() && run.result.hasValue();
    out.eps = run.result.tolerance.length;
    out.rho = 9.0 * static_cast<double>(cuttingCount(run.replay)) * out.eps;
    return out;
}

void t28Rigid(std::uint64_t seed, long count)
{
    long wrong = 0, cases = 0;
    for (long i = 0; i < count; ++i) {
        setCase("t28Rigid", seed, i);
        Rng rng = Rng(seed).fork(static_cast<std::uint64_t>(i));
        const Case c = randomCase(rng);
        const Cut a = cutCase(c);
        if (!a.ok) {
            ++wrong;
            continue;
        }
        ++cases;
        // The same local data in a random frame.
        const Result3<Frame3> f = makeFrame(Point3{rng.uniform(-1e3, 1e3), rng.uniform(-1e3, 1e3), rng.uniform(-1e3, 1e3)},
                                            Vector3{rng.uniform(-1, 1), rng.uniform(-1, 1), rng.uniform(0.1, 1)},
                                            Vector3{rng.uniform(-1, 1), rng.uniform(0.1, 1), rng.uniform(-1, 1)});
        if (f.hasValue()) {
            const Cut b = cutCase(c, *f.value);
            wrong += b.ok && sameSlabs(a.solid, b.solid) && b.solid.frame() == *f.value ? 0 : 1;
        }
        // An exact rigid motion of the data.
        const Case m = moved(c, rng.range(0, 3), rng.range(-40, 40), rng.range(-40, 40), rng.range(-20, 20));
        const Cut b = cutCase(m);
        if (!b.ok) {
            ++wrong;
            continue;
        }
        const double va = volumeOf(a.solid), vb = volumeOf(b.solid);
        GW("V28.2 exact rigid motions of the data: remaining volumes", std::fabs(va - vb),
           caseBound(c, a.replay, a.rho, va) + caseBound(m, b.replay, b.rho, vb));
    }
    GW("V28.1 the same local data in a random frame: slabs bit for bit (wrong)", static_cast<double>(wrong), 0.0);
    std::printf("INFO t28Rigid: %ld cases\n", cases);
}

// The case rotated by angle a about the origin and translated by (dx, dy) in the plane and dz
// along z, every coordinate rounded (dz an integer, so the levels stay exact). Returns the
// largest displacement of a rotated coordinate from the exact similarity it approximates.
Case rotated(const Case& c, double a, double dx, double dy, double dz, double& delta)
{
    const double ca = std::cos(a), sa = std::sin(a);
    double big = 0.0;
    auto rot = [&](double& x, double& y) {
        big = std::max(big, std::fabs(x) + std::fabs(y));
        const double t = ca * x - sa * y + dx;
        y = sa * x + ca * y + dy;
        x = t;
    };
    Case m = c;
    m.quad = true;
    const double cx[4] = {c.x0, c.x1, c.x1, c.x0}, cy[4] = {c.y0, c.y0, c.y1, c.y1};
    for (int k = 0; k < 4; ++k) {
        m.qx[k] = cx[k];
        m.qy[k] = cy[k];
        rot(m.qx[k], m.qy[k]);
    }
    m.z0 = c.z0 + dz;
    m.z1 = c.z1 + dz;
    rot(m.start.x, m.start.y);
    m.start.z += dz;
    for (Move& mv : m.moves) {
        rot(mv.x, mv.y);
        if (mv.kind == MoveKind::ArcCW || mv.kind == MoveKind::ArcCCW)
            rot(mv.i, mv.j);
        mv.z += dz;
    }
    // (cos a, sin a) rounded is a rotation scaled by k, |k - 1| <= 2^-52; each product and sum
    // rounds by at most 2^-53 of its size: per coordinate at most 3 2^-52 (|x| + |y|) + 2^-53
    // |x' |, so a point moves by less than delta below from the exact similarity.
    delta = 8.0 * 0x1p-52 * (big + std::fabs(dx) + std::fabs(dy));
    return m;
}

void t28Rotate(std::uint64_t seed, long count)
{
    long wrong = 0, cases = 0;
    for (long i = 0; i < count; ++i) {
        setCase("t28Rotate", seed, i);
        Rng rng = Rng(seed).fork(static_cast<std::uint64_t>(i));
        const Case c = randomCase(rng);
        const Cut a = cutCase(c);
        if (!a.ok) {
            ++wrong;
            continue;
        }
        double delta = 0.0;
        const Case m = rotated(c, rng.uniform(0, 2 * kPi), rng.uniform(-1e4, 1e4), rng.uniform(-1e4, 1e4),
                               rng.range(-100, 100), delta);
        // The replay's limit grows by the rounding of the rotated data, so that near ends stay
        // near (the decision of section 5.5 is the caller's, made on the exact data).
        const Cut b = cutCase(m, Frame3(), 1.0 / 64 + 4.0 * delta);
        if (!b.ok) {
            ++wrong;
            continue;
        }
        ++cases;
        // Each exact solid is within its own tube; the rotated data are within delta of an exact
        // similarity of the original (scale k, |k - 1| <= 2^-52). A line's footprint moves by at
        // most delta, the stock's edges by delta; an arc's centre by delta and its radius
        // |S - c| by 2 delta, so its bands by 3 delta, and the direction of its end by at most
        // 2 (2 delta) / |E - c|, which moves the end cap by 4 delta R / |E - c| <= 4.2 delta
        // (R >= 0.5, | |E - c| - R | <= 1/64 here): every boundary within 8 delta. The scale
        // changes the volume by at most 2^-50 V.
        const double va = volumeOf(a.solid), vb = volumeOf(b.solid);
        GW("V28.6 arbitrary rotations and translations of the data: remaining volumes", std::fabs(va - vb),
           caseBound(c, a.replay, a.rho + 8.0 * delta, va) + caseBound(m, b.replay, b.rho + 8.0 * delta, vb) +
               0x1p-50 * va);
    }
    GW("V28.6 rotated cases run (wrong)", static_cast<double>(wrong), 0.0);
    std::printf("INFO t28Rotate: %ld cases\n", cases);
}

void t28Subdivide(std::uint64_t seed, long count)
{
    long wrong = 0;
    for (long i = 0; i < count; ++i) {
        setCase("t28Subdivide", seed, i);
        Rng rng = Rng(seed).fork(static_cast<std::uint64_t>(i));
        const Case c = randomCase(rng);
        const Cut whole = cutCase(c);
        if (!whole.ok) {
            ++wrong;
            continue;
        }
        const double V = volumeOf(whole.solid);
        // Each cutting move split at t = 1/2.
        std::vector<Segment3> segs;
        std::vector<bool> flags;
        for (std::size_t k = 0; k < whole.replay.path.size(); ++k) {
            const Segment3& s = whole.replay.path.segments()[k];
            const Result3<std::pair<Segment3, Segment3>> p = whole.replay.cutting[k] ? split(s, 0.5)
                                                                                    : Result3<std::pair<Segment3, Segment3>>();
            if (p.hasValue()) {
                segs.push_back(p.value->first);
                segs.push_back(p.value->second);
                flags.push_back(true);
                flags.push_back(true);
            } else {
                segs.push_back(s);
                flags.push_back(whole.replay.cutting[k]);
            }
        }
        const Result3<Path3> path = makePath3(Frame3(), segs);
        LayeredSolid halves = stockOf(c);
        const Result3<std::size_t> rh = path.hasValue() ? cutStock(halves, *path.value, flags, c.cutter)
                                                        : Result3<std::size_t>();
        // The moves one call at a time.
        LayeredSolid oneByOne = stockOf(c);
        double epsOne = 0.0;
        bool okOne = true;
        for (std::size_t k = 0; k < whole.replay.path.size(); ++k) {
            if (!whole.replay.cutting[k])
                continue;
            const Result3<Path3> p1 = makePath3(Frame3(), {whole.replay.path.segments()[k]});
            if (!p1.hasValue()) {
                okOne = false;
                break;
            }
            const Result3<std::size_t> r1 = cutStock(oneByOne, *p1.value, {true}, c.cutter);
            okOne = okOne && r1.hasValue();
            epsOne = std::max(epsOne, r1.tolerance.length);
        }
        if (!rh.hasValue() || !okOne) {
            ++wrong;
            continue;
        }
        const double m = static_cast<double>(cuttingCount(whole.replay));
        // Split pieces: twice the moves, and the pieces' exact curves within E <= eps / 4 of
        // the original (V8), so the footprints move by at most eps more.
        const double rhoHalves = 9.0 * 2.0 * m * rh.tolerance.length + rh.tolerance.length;
        const double rhoOne = 9.0 * m * epsOne;
        const Result3<LayeredSolid> x1 = exclusiveOr(whole.solid, halves);
        const Result3<LayeredSolid> x2 = exclusiveOr(whole.solid, oneByOne);
        if (!x1.hasValue() || !x2.hasValue()) {
            ++wrong;
            continue;
        }
        const double b1 = caseBound(c, whole.replay, whole.rho + 4.0 * x1.tolerance.length, V) +
                          caseBound(c, whole.replay, rhoHalves + 4.0 * x1.tolerance.length, V);
        const double b2 = caseBound(c, whole.replay, whole.rho + 4.0 * x2.tolerance.length, V) +
                          caseBound(c, whole.replay, rhoOne + 4.0 * x2.tolerance.length, V);
        GW("V28.3 each cutting move split in two: exclusive or with the whole batch", volumeOf(*x1.value), b1);
        GW("V28.3 the moves cut one call at a time: exclusive or with the whole batch", volumeOf(*x2.value), b2);
    }
    GW("V28.3 subdivided batches run (wrong)", static_cast<double>(wrong), 0.0);
}

void t28Identity(std::uint64_t seed, long count)
{
    long wrong = 0;
    for (long i = 0; i < count; ++i) {
        setCase("t28Identity", seed, i);
        Rng rng = Rng(seed).fork(static_cast<std::uint64_t>(i));
        const Case c = randomCase(rng);
        const LayeredSolid stock = stockOf(c);
        const Cut cut = cutCase(c);
        if (!cut.ok) {
            ++wrong;
            continue;
        }
        // The union of the removal volumes of the cutting moves.
        LayeredSolid removed;
        double eps = cut.eps;
        bool ok = true;
        for (std::size_t k = 0; k < cut.replay.path.size() && ok; ++k) {
            if (!cut.replay.cutting[k])
                continue;
            const Result3<Removal3> r = removal(cut.replay.path.segments()[k], c.cutter);
            ok = r.hasValue();
            if (!ok)
                break;
            eps = std::max(eps, r.tolerance.length);
            const Result3<LayeredSolid> prism = extrude(r.value->footprint, r.value->low, r.value->high);
            ok = prism.hasValue();
            if (ok && !prism.value->empty()) {
                const Result3<std::size_t> u = applyBoolean(removed, BoolOp::Union, *prism.value);
                ok = u.hasValue();
                eps = std::max(eps, u.tolerance.length);
            }
        }
        const Result3<LayeredSolid> meet = ok ? intersect(stock, removed) : Result3<LayeredSolid>();
        if (!meet.hasValue()) {
            ++wrong;
            continue;
        }
        eps = std::max(eps, meet.tolerance.length);
        const double V0 = volumeOf(stock), V1 = volumeOf(cut.solid), Vr = volumeOf(*meet.value);
        const double m = static_cast<double>(cuttingCount(cut.replay));
        // The cut within 9 m eps; the removed part: m footprints (5 eps), m - 1 unions and one
        // intersection (4 eps each).
        const double b = caseBound(c, cut.replay, cut.rho, V1) + caseBound(c, cut.replay, 9.0 * m * eps, Vr) +
                         0x1p-52 * (V0 + V1 + Vr);
        GW("V28.4 V(stock) - V(cut) against V(stock intersect removals)", std::fabs(V0 - V1 - Vr), b);
    }
    GW("V28.4 identity cases run (wrong)", static_cast<double>(wrong), 0.0);
}

void t28Monotone(std::uint64_t seed, long count)
{
    long wrong = 0;
    for (long i = 0; i < count; ++i) {
        setCase("t28Monotone", seed, i);
        Rng rng = Rng(seed).fork(static_cast<std::uint64_t>(i));
        const Case c = randomCase(rng);
        const Replay rp = replay(Frame3(), true, c.start, c.moves, 1.0 / 64);
        if (!rp.ok()) {
            ++wrong;
            continue;
        }
        LayeredSolid s = stockOf(c);
        double rhoBefore = 0.0, eps = 0.0;
        long k = 0;
        for (std::size_t j = 0; j < rp.path.size(); ++j) {
            if (!rp.cutting[j])
                continue;
            const LayeredSolid before = s;
            const Result3<Path3> p1 = makePath3(Frame3(), {rp.path.segments()[j]});
            const Result3<std::size_t> r = p1.hasValue() ? cutStock(s, *p1.value, {true}, c.cutter)
                                                         : Result3<std::size_t>();
            if (!r.hasValue()) {
                ++wrong;
                break;
            }
            ++k;
            eps = std::max(eps, r.tolerance.length);
            const double rhoNow = 9.0 * static_cast<double>(k) * eps;
            const Result3<LayeredSolid> added = subtract(s, before);
            if (!added.hasValue()) {
                ++wrong;
                break;
            }
            const double va = volumeOf(*added.value);
            // after and before are each within their tube of the exact solids, after is a subset
            // of before exactly, and the difference adds its own 4 eps.
            GW("V28.5 material added by a cut (volume of after minus before)", va,
               caseBound(c, rp, rhoNow + rhoBefore + 4.0 * added.tolerance.length, 0.0));
            GW("V28.5 the volume never grows", std::max(0.0, volumeOf(s) - volumeOf(before)),
               caseBound(c, rp, rhoNow + rhoBefore, volumeOf(before)));
            rhoBefore = rhoNow;
        }
    }
    GW("V28.5 monotone cases run (wrong)", static_cast<double>(wrong), 0.0);
}

} // namespace

int main(int argc, char** argv)
{
    const camclip::test::Args args = camclip::test::parseArgs(argc, argv, 20261817, 40);
    const auto t0 = std::chrono::steady_clock::now();
    fixture(false);
    fixture(true);
    std::printf("INFO fixtures: %.2f s\n", seconds(t0));
    gridCheck();
    separatedSlabs();
    replayRules();
    const auto t1 = std::chrono::steady_clock::now();
    t28Rigid(args.seed, args.count);
    t28Subdivide(args.seed + 1, args.count);
    t28Identity(args.seed + 2, args.count);
    t28Monotone(args.seed + 3, args.count);
    t28Rotate(args.seed + 4, args.count);
    std::printf("INFO random sections: %.2f s\n", seconds(t1));
    camclip::test::setContext("");
    printWorst();
    return camclip::test::finish();
}
