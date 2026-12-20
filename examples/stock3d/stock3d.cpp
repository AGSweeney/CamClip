// CamClip 1.1. SPDX-License-Identifier: MIT
//
// Stock removal from plain numeric moves (docs/geometry3d.md section 5.5, V24 and V25). See
// README.md.
//
//   stock3d                 both fixtures, both cut orders, then the failure handling
//   stock3d concentric      the concentric fixture only
//   stock3d offset          the offset fixture only
//
// Exit status 0 when every volume and section is within its stated bound of the closed form
// and every refusal is the expected one.

#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <vector>

#include "fixtures3.h"
#include "camclip/experimental/ramp3.h"

using namespace camclip;
using namespace stock3d;

namespace {

int failures = 0;

void check(bool ok, const char* what)
{
    if (!ok) {
        std::printf("  FAILED: %s\n", what);
        ++failures;
    }
}

double volumeOf(const LayeredSolid& s)
{
    const Result3<double> v = volume(s);
    return v.hasValue() ? *v.value : std::nan("");
}

// Arcs and lines on the boundary of a region.
void countEdges(const Region& r, long& arcs, long& lines)
{
    arcs = lines = 0;
    for (const Contour& c : r.contours())
        for (std::size_t s = 0; s < c.path.segmentCount(); ++s)
            (c.path.isArc(s) ? arcs : lines) += 1;
}

void printRun(const CutRun& run)
{
    const Replay& rp = run.replay;
    if (!rp.ok()) {
        std::printf("    replay refused at move %zu: %s\n", rp.move, errorText(rp.error));
        return;
    }
    long cutting = 0;
    for (const bool c : rp.cutting)
        cutting += c ? 1 : 0;
    const Result3<std::size_t>& r = run.result;
    std::printf("    %zu segments (%ld cutting, %zu rapid, %zu skipped), mismatch %.3g; cutStock %s, %zu slabs,"
                " eps %.3g, %zu planar reports, repaired %s, %.2f ms\n",
                rp.path.size(), cutting, rp.rapids.size(), rp.skipped.size(), rp.worstMismatch, statusText(r.status),
                r.hasValue() ? *r.value : 0, r.tolerance.length, r.nested.size(),
                r.status == Status3::Repaired ? "yes" : "no", 1e3 * run.seconds);
}

// One fixture in one cut order; returns the solid after both cuts.
LayeredSolid runFixture(bool offset, bool aFirst, double& rhoOut)
{
    const Expected want = expected(offset);
    std::printf("\n%s fixture, cut %s first\n", offset ? "offset" : "concentric", aFirst ? "A" : "B");
    const Result3<LayeredSolid> made = extrude(stockRegion(), kStockLow, kStockHigh);
    check(made.hasValue(), "the stock is built");
    if (!made.hasValue())
        return LayeredSolid();
    LayeredSolid stock = *made.value;
    const Program first = aFirst ? cutA() : cutB(offset);
    const Program second = aFirst ? cutB(offset) : cutA();
    double eps = 0.0;
    long cuttingMoves = 0;
    double seconds = 0.0;
    for (int k = 0; k < 2; ++k) {
        const Program& p = k == 0 ? first : second;
        std::printf("  cut %s\n", p.name);
        const CutRun run = runProgram(stock, p);
        printRun(run);
        check(run.replay.ok() && run.result.status == Status3::Ok, "the cut is applied with status Ok");
        eps = std::fmax(eps, run.result.tolerance.length);
        for (const bool c : run.replay.cutting)
            cuttingMoves += c ? 1 : 0;
        seconds += run.seconds;
        if (k == 0 && aFirst) {
            const double v = volumeOf(stock);
            const double b = volumeBound(offset, true, false, 9.0 * static_cast<double>(cuttingMoves) * eps, v);
            std::printf("    volume after A %.13f, closed form 3600 pi %.13f, error %.3g, bound %.3g\n", v,
                        want.afterA, std::fabs(v - want.afterA), b);
            check(std::fabs(v - want.afterA) <= b, "the volume after A is within its bound");
        }
    }
    const double rho = 9.0 * static_cast<double>(cuttingMoves) * eps;
    rhoOut = rho;
    const double v = volumeOf(stock);
    const double vb = volumeBound(offset, true, true, rho, v);
    std::printf("  volume %.13f, closed form %.13f, error %.3g, bound %.3g; %zu slabs; %.2f ms\n", v, want.afterBoth,
                std::fabs(v - want.afterBoth), vb, stock.size(), 1e3 * seconds);
    check(std::fabs(v - want.afterBoth) <= vb, "the volume is within its bound");
    for (int k = 0; k < 3; ++k) {
        const double z = kSectionLevels[k];
        const Result3<Region> s = sectionAt(stock, z);
        check(s.hasValue(), "the section is given");
        if (!s.hasValue())
            continue;
        long arcs = 0, lines = 0;
        countEdges(*s.value, arcs, lines);
        const double a = s.value->area();
        const double ab = sectionBound(offset, true, true, z, rho);
        std::printf("  section at Z %g: area %.13f, closed form %.13f, error %.3g, bound %.3g; %zu contours, %ld arcs,"
                    " %ld lines\n",
                    z, a, want.sections[k], std::fabs(a - want.sections[k]), ab, s.value->size(), arcs, lines);
        check(std::fabs(a - want.sections[k]) <= ab, "the section is within its bound");
        check(lines == 0, "every edge of the section is an arc");
    }
    return stock;
}

void failureHandling()
{
    std::printf("\nfailure handling\n");
    const Region disc = stockRegion();
    LayeredSolid stock = *extrude(disc, kStockLow, kStockHigh).value;
    const LayeredSolid before = stock;
    const Frame3 frame = stock.frame();

    // No start position: the position before the first move is never assumed.
    const Replay noStart = replay(frame, false, Point3{}, cutA().moves, 1e-3);
    std::printf("  no start position: %s\n", errorText(noStart.error));
    check(noStart.error == ReplayError::NoStart, "a replay without a start position is refused");

    // A full circle without a turn word: equal planar ends never imply a turn.
    const std::vector<Move> circleNoP = {feed(4, 0, -4, true), arc(false, 4, 0, -4, 0, 0, 0, true)};
    const Replay noTurns = replay(frame, true, Point3{4, 0, 5}, circleNoP, 1e-3);
    std::printf("  full circle without P: %s (move %zu)\n", errorText(noTurns.error), noTurns.move);
    check(noTurns.error == ReplayError::MissingTurns && noTurns.move == 1, "a full circle needs its turn word");

    // An end within the mismatch limit of the start (here one unit in the last place out on the
    // start's ray) is as ambiguous as an equal one: no turn or a whole turn. P is required.
    const std::vector<Move> nearNoP = {feed(4, 0, -4, true), arc(false, std::nextafter(4.0, 5.0), 0, -4, 0, 0, 0, true)};
    const Replay nearTurns = replay(frame, true, Point3{4, 0, 5}, nearNoP, 1e-3);
    std::printf("  near ends without P: %s (move %zu)\n", errorText(nearTurns.error), nearTurns.move);
    check(nearTurns.error == ReplayError::MissingTurns && nearTurns.move == 1, "near ends need the turn word");

    // A rapid that says it cuts.
    const std::vector<Move> rapidCut = {Move{MoveKind::Rapid, 0, 0, -3, 0, 0, 0, true}};
    const Replay rc = replay(frame, true, Point3{0, 0, 5}, rapidCut, 1e-3);
    std::printf("  rapid flagged as cutting: %s\n", errorText(rc.error));
    check(rc.error == ReplayError::RapidCut, "a rapid never cuts");

    // A cutting plunge, then a helix that descends while cutting: the helix is kept as a helix
    // by the replay and refused by cutStock with its index; the batch is one transaction, so
    // the plunge before it removes nothing either and the stock is unchanged.
    const std::vector<Move> helix = {feed(14, 0, -1, true), arc(false, 14, 0, -2, 10, 0, 1, true)};
    Program ramp;
    ramp.name = "helix";
    ramp.cutter = flatCutter(3.0, 20.0);
    ramp.start = Point3{14, 0, 5};
    ramp.moves = helix;
    const CutRun hr = runProgram(stock, ramp);
    std::printf("  helix with rise, cutting: replay %s (segment 1 is a %s), cutStock %s (%s) at segment %lld\n",
                errorText(hr.replay.error),
                hr.replay.ok() && hr.replay.path.size() > 1 &&
                        hr.replay.path.segments()[1].kind() == SegmentKind3::Helix
                    ? "helix"
                    : "?",
                statusText(hr.result.status), reasonText(hr.result.reason),
                static_cast<long long>(hr.result.segment));
    check(hr.replay.ok() && hr.result.status == Status3::Unsupported && hr.result.reason == Reason3::NotConstantLevel &&
              hr.result.segment == 1,
          "a cutting helix is refused with its index");
    check(stock == before, "the refused batch, its cutting plunge included, leaves the stock unchanged");

    // A feed move through the stock that the program does not flag removes nothing.
    Program through;
    through.name = "through";
    through.cutter = flatCutter(3.0, 20.0);
    through.start = Point3{-30, 0, -5};
    through.moves = {feed(30, 0, -5, false)};
    const CutRun tr = runProgram(stock, through);
    std::printf("  unflagged feed through the stock: cutStock %s, volume change %.3g\n", statusText(tr.result.status),
                volumeOf(stock) - volumeOf(before));
    check(tr.result.status == Status3::Ok && stock == before, "a move not flagged as cutting removes nothing");
}

// EXPERIMENTAL (camclip/experimental/ramp3.h): programs that cutStock refuses, cut by their
// inner bounds. The stock keeps everything the exact cut would keep; the uncertain volume is the
// stock the outer bounds still cover.
void boundedRun(const char* name, const Program& p, const camclip::experimental::Tool3& tool, double exact)
{
    using namespace camclip::experimental;
    std::printf("\n%s (%s, radius %g)\n", name,
                tool.profile == CutterProfile3::FlatEnd ? "flat end" : tool.profile == CutterProfile3::BullNose ? "bull nose" : "ball",
                tool.radius);
    Path sq;
    sq.moveTo(Point{-40, -40});
    sq.lineTo(Point{40, -40});
    sq.lineTo(Point{40, 40});
    sq.lineTo(Point{-40, 40});
    sq.close();
    LayeredSolid stock = *extrude(makeRegion(sq), -20, 0).value;
    const LayeredSolid before = stock;
    const CutRun refused = runProgram(stock, p);
    std::printf("  cutStock: %s (%s) at segment %lld, stock unchanged: %s\n", statusText(refused.result.status),
                reasonText(refused.result.reason), static_cast<long long>(refused.result.segment),
                stock == before ? "yes" : "no");
    check(refused.result.status == Status3::Unsupported && stock == before, "cutStock refuses the program");
    for (double step : {0.2, 0.1}) {
        LayeredSolid s = before;
        RampOptions3 ro;
        ro.step = step;
        const auto t0 = std::chrono::steady_clock::now();
        const Result3<RampReport3> r = cutPathBounded(s, refused.replay.path, refused.replay.cutting, tool, ro);
        const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        if (!r.hasValue()) {
            std::printf("  step %g: %s (%s)\n", step, statusText(r.status), reasonText(r.reason));
            check(false, "the bounded cut is applied");
            continue;
        }
        const double removed = volumeOf(before) - volumeOf(s);
        const double tol = 1e-9 * volumeOf(before);
        std::printf("  step %g: removed %.4f, exact %.4f, uncertain %.4f; %zu stock slabs; %.2f s\n", step, removed,
                    exact, r.value->uncertainVolume, s.size(), sec);
        check(removed <= exact + tol && removed + r.value->uncertainVolume >= exact - tol,
              "removed <= exact <= removed + uncertain");
    }
}

void boundedCuts()
{
    using namespace camclip::experimental;
    const double pi = 3.14159265358979323846;
    std::printf("\nexperimental bounded cuts\n");
    // A helical bore: three turns of radius 5 from Z 1 to Z -8 with a flat end of radius 3, then
    // a full circle at Z -8. Exact removal: the band of radii 2 to 8 over the depth 8.
    Program bore;
    bore.name = "bore";
    bore.cutter = flatCutter(3.0, 20.0);
    bore.start = Point3{5, 0, 1};
    bore.moves = {arc(false, 5, 0, -8, 0, 0, 3, true), arc(false, 5, 0, -8, 0, 0, 1, true)};
    Tool3 flat;
    flat.radius = 3;
    flat.length = 20;
    boundedRun("helical bore", bore, flat, pi * (64 - 4) * 8);
    // A zig-zag ramp into a slot of length 30 at depth 6 with a bull nose (radius 3, corner 1),
    // then a level pass along it. Every ramp lies inside the slot, so the exact removal is the
    // slot: the tool's solid to depth 6 plus 30 times the section 2 (17 + pi / 4).
    Program slot;
    slot.name = "slot";
    slot.cutter = flatCutter(3.0, 20.0);
    slot.start = Point3{-15, 0, 1};
    slot.moves = {feed(15, 0, -2, true), feed(-15, 0, -5, true), feed(15, 0, -6, true), feed(-15, 0, -6, true)};
    Tool3 bull = flat;
    bull.profile = CutterProfile3::BullNose;
    bull.corner = 1;
    const double toolSolid = pi * (4 + pi + 2.0 / 3.0) + 45 * pi;
    boundedRun("ramped slot", slot, bull, toolSolid + 30 * 2 * (17 + pi / 4));
}

} // namespace

int main(int argc, char** argv)
{
    const char* which = argc > 1 ? argv[1] : "both";
    if (std::strcmp(which, "bounded") == 0) {
        std::printf("CamClip %s, release fixtures in mm\n", versionString());
        boundedCuts();
        std::printf("\n%s\n", failures == 0 ? "every check passed" : "FAILED");
        return failures == 0 ? 0 : 1;
    }
    const bool doConcentric = std::strcmp(which, "offset") != 0;
    const bool doOffset = std::strcmp(which, "concentric") != 0;
    std::printf("CamClip %s, release fixtures in mm\n", versionString());
    for (int f = 0; f < 2; ++f) {
        const bool offset = f == 1;
        if ((offset && !doOffset) || (!offset && !doConcentric))
            continue;
        double rhoAB = 0.0, rhoBA = 0.0;
        const LayeredSolid ab = runFixture(offset, true, rhoAB);
        const LayeredSolid ba = runFixture(offset, false, rhoBA);
        const Result3<LayeredSolid> x = exclusiveOr(ab, ba);
        const double xv = x.hasValue() ? volumeOf(*x.value) : std::nan("");
        // Each order is within its volume bound of the exact solid, so their exclusive or is
        // within the sum of the two, and its own planar operations add their tube (4 eps).
        const double xb = volumeBound(offset, true, true, rhoAB + 4.0 * x.tolerance.length, 0.0) +
                          volumeBound(offset, true, true, rhoBA + 4.0 * x.tolerance.length, 0.0);
        std::printf("\n  the two orders differ by a volume of %.3g (exclusive or), bound %.3g\n", xv, xb);
        check(x.hasValue() && xv <= xb,
              "the two orders give the same solid within the bound");
    }
    failureHandling();
    std::printf("\n%s\n", failures == 0 ? "every check passed" : "FAILED");
    return failures == 0 ? 0 : 1;
}
