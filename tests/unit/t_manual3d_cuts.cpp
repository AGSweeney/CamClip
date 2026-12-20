// CamClip 1.1. SPDX-License-Identifier: MIT
//
// The listings of the manual chapter docs/manual/chapters/ch17-3d-cuts.tex compile, run and
// print what the chapter shows.
//
// Every \begin{lstlisting} of the chapter is one of three kinds, set by a LaTeX comment on the
// line before it:
//
//   no marker                    a program or a fragment: its lines appear here, line for line
//                                (blank lines and indentation aside), in code this test compiles
//                                and runs;
//   % listing: header <file>     a signature block of include/<file>, line for line but for
//                                whole comment lines of the header;
//   % listing: output <id>       the printed output of program <id>, compared exactly.
//
// A worked example is a complete program. Here its main is renamed (#define main run) inside a
// namespace of its own; its headers are included at the top of this file first, so the
// #include lines inside the namespace change nothing.
//
//   t_manual3d_cuts           the checks
//   t_manual3d_cuts print     the output of every program, nothing checked

#include <camclip/camclip3d.h>
#include <camclip/experimental/ramp3.h>

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <functional>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#include "../../examples/stock3d/fixtures3.h"

#include "capture.h"
#include "check.h"
#include "gen.h"

// ---- Listing lst:ch17-removal: the removal volumes of a line and an arc.
namespace lst_ch17_removal {
#define main run
#include <camclip/camclip3d.h>
#include <cmath>
#include <cstdio>
using namespace camclip;

int main()
{
    const double pi = 3.14159265358979323846;
    Cutter3 cutter;                        // a flat end along +z
    cutter.radius = 3;
    cutter.length = 20;

    // A line of length 40 and a quarter arc of radius 20 about (0, 0), at Z = -2.
    Result3<Segment3> line = line3({0, 0, -2}, {40, 0, -2});
    Result3<Segment3> arc = arc3({20, 0, -2}, {0, 20, -2}, {0, 0, 0}, false);
    if (!line.hasValue() || !arc.hasValue())
        return 1;
    const Segment3 moves[2] = {*line.value, *arc.value};
    const char* names[2] = {"line", "arc"};
    // The closed forms pi r^2 + 2 r L and pi r^2 + pi R r, the length P of the exact
    // footprint boundary, and the discs S of its circles.
    const double exact[2] = {9 * pi + 240, 9 * pi + 60 * pi};
    const double P[2] = {80 + 6 * pi, 40 * pi / 2 + 6 * pi};
    const double S[2] = {9 * pi, 529 * pi + 9 * pi};

    for (int k = 0; k < 2; ++k) {
        Result3<Removal3> r = removal(moves[k], cutter);
        if (!r.hasValue()) {
            std::printf("%s refused: %s\n", names[k], reasonText(r.reason));
            return 1;
        }
        const double a = r.value->footprint.area();
        const double rho = 5 * r.tolerance.length;    // 4 eps (sweep), delta <= eps
        const double bound = 2 * rho * P[k] + pi * rho * rho + 1e-13 * (a + S[k]);
        std::printf("%s: area %.10g, levels [%g, %g), eps %.6g\n", names[k], a,
                    r.value->low, r.value->high, r.tolerance.length);
        std::printf("  closed form %.10g, within the bound %.3g: %s\n", exact[k],
                    bound, std::fabs(a - exact[k]) <= bound ? "yes" : "no");
    }
    return 0;
}
#undef main
} // namespace lst_ch17_removal

// ---- Listing lst:ch17-slot: a slot in the plate.
namespace lst_ch17_slot {
#define main run
#include <camclip/camclip3d.h>
#include <cstdio>
using namespace camclip;

int main()
{
    // The plate: 60 x 40 over Z [-20, 0).
    Path outline;
    outline.moveTo({0, 0}).lineTo({60, 0}).lineTo({60, 40}).lineTo({0, 40}).close();
    Result3<LayeredSolid> plate = extrude(makeRegion(outline), -20, 0);
    if (!plate.hasValue())
        return 1;
    LayeredSolid stock = *plate.value;

    // A plunge, a feed and a retract; the retract does not cut.
    const Point3 at[4] = {{10, 20, 5}, {10, 20, -5}, {50, 20, -5}, {50, 20, 5}};
    std::vector<Segment3> moves;
    for (int i = 0; i < 3; ++i) {
        Result3<Segment3> s = line3(at[i], at[i + 1]);
        if (!s.hasValue())
            return 1;
        moves.push_back(*s.value);
    }
    Result3<Path3> path = makePath3(stock.frame(), moves);
    if (!path.hasValue())
        return 1;
    const std::vector<bool> cutting = {true, true, false};
    Cutter3 cutter;
    cutter.radius = 3;
    cutter.length = 20;

    Result3<std::size_t> cut = cutStock(stock, *path.value, cutting, cutter);
    std::printf("cutStock %s: %s\n", statusText(cut.status), reasonText(cut.reason));
    if (!cut.hasValue())
        return 1;
    std::printf("%zu slabs, eps %.17g\n", *cut.value, cut.tolerance.length);
    for (const NestedReport& n : cut.nested)
        std::printf("  report: operation %lld, slab %lld\n", (long long)n.operation,
                    (long long)n.slab);
    for (const Slab3& s : stock.slabs())
        std::printf("slab [%g, %g): area %.10g, %zu contours\n", s.zLow, s.zHigh,
                    s.region.area(), s.region.size());
    Result3<double> v = volume(stock);
    if (!v.hasValue())
        return 1;
    std::printf("volume %.10g\n", *v.value);
    return 0;
}
#undef main
} // namespace lst_ch17_slot

// ---- Listing lst:ch17-refusals: refusals and the transaction.
namespace lst_ch17_refusals {
#define main run
#include <camclip/camclip3d.h>
#include <cstdio>
using namespace camclip;

void show(const char* what, const Result3Info& r)
{
    std::printf("%s: %s, %s, segment %lld\n", what, statusText(r.status),
                reasonText(r.reason), (long long)r.segment);
}

int main()
{
    Path outline;
    outline.moveTo({0, 0}).lineTo({60, 0}).lineTo({60, 40}).lineTo({0, 40}).close();
    LayeredSolid stock = *extrude(makeRegion(outline), -20, 0).value;
    Cutter3 cutter;
    cutter.radius = 3;
    cutter.length = 20;

    const Segment3 level = *line3({0, 0, -2}, {40, 0, -2}).value;
    show("ramp", removal(*line3({0, 0, -2}, {40, 0, -3}).value, cutter));
    Cutter3 ball = cutter;
    ball.profile = CutterProfile3::BallEnd;
    show("ball end", removal(level, ball));
    Cutter3 tilted = cutter;
    tilted.axis = Vector3{0, 1e-9, 1};
    show("tilted", removal(level, tilted));

    // The slot feed, then a ramp: both flagged, then the ramp not flagged.
    const std::vector<Segment3> moves = {*line3({10, 20, -5}, {50, 20, -5}).value,
                                         *line3({50, 20, -5}, {56, 20, -6}).value};
    const Path3 path = *makePath3(stock.frame(), moves).value;
    const LayeredSolid copy = stock;
    Result3<std::size_t> cut = cutStock(stock, path, {true, true}, cutter);
    show("batch", cut);
    std::printf("  operation %lld, stock == copy: %s\n", (long long)cut.operation,
                stock == copy ? "yes" : "no");
    cut = cutStock(stock, path, {true, false}, cutter);
    std::printf("ramp not flagged: %s, %zu slabs, volume %.10g\n",
                statusText(cut.status), stock.size(), *volume(stock).value);
    show("flags", cutStock(stock, path, {true}, cutter));
    return 0;
}
#undef main
} // namespace lst_ch17_refusals

// ---- Listing lst:ch17-small: a cutter below the tolerance.
namespace lst_ch17_small {
#define main run
#include <camclip/camclip3d.h>
#include <cstdio>
using namespace camclip;

int main()
{
    Path outline;
    outline.moveTo({0, 0}).lineTo({60, 0}).lineTo({60, 40}).lineTo({0, 40}).close();
    LayeredSolid stock = *extrude(makeRegion(outline), -20, 0).value;
    Cutter3 cutter;
    cutter.radius = 1e-8;                 // an engraving point beside a 60 mm plate
    cutter.length = 20;
    const Segment3 feed = *line3({10, 20, -1}, {50, 20, -1}).value;
    const Path3 path = *makePath3(stock.frame(), {feed}).value;

    Result3<std::size_t> cut = cutStock(stock, path, {true}, cutter);
    if (!cut.hasValue())
        return 1;
    std::printf("%s: %s\n", statusText(cut.status), reasonText(cut.reason));
    std::printf("eps %.17g, %zu slabs, volume %.10g\n", cut.tolerance.length,
                stock.size(), *volume(stock).value);
    if (cut.reason == Reason3::CutterBelowTolerance) {
        std::printf("advice: the radius %g is at most 2 eps = %g\n", cutter.radius,
                    2 * cut.tolerance.length);
        // The smallest tolerance the stock's box accepts, as a caller eps.
        Result3<double> fine = minTolerance3(Box3{0, 0, 0, 60, 40, 0});
        Options3 opt;
        opt.eps = *fine.value;
        cut = cutStock(stock, path, {true}, cutter, opt);
        if (!cut.hasValue())
            return 1;
        std::printf("with eps %.17g: %s, %s, %zu slabs\n", cut.tolerance.length,
                    statusText(cut.status), reasonText(cut.reason), stock.size());
    }
    return 0;
}
#undef main
} // namespace lst_ch17_small

// ---- Listing lst:ch17-replay: the cut A program replayed and cut.
namespace lst_ch17_replay {
#define main run
#include <camclip/camclip3d.h>
#include <cstdio>
#include "../../examples/stock3d/fixtures3.h"   // moves3.h and the fixtures
using namespace camclip;
using namespace stock3d;

int main()
{
    // The stock: a disc of radius 20 over Z [-10, 0).
    Result3<LayeredSolid> disc = extrude(stockRegion(), kStockLow, kStockHigh);
    if (!disc.hasValue())
        return 1;
    LayeredSolid stock = *disc.value;

    // Cut A: a rapid, a plunge, a full circle with P1, a retract and a rapid.
    const Program a = cutA();
    const Replay r = replay(stock.frame(), true, a.start, a.moves, 1e-3);
    if (!r.ok()) {
        std::printf("replay refused at move %zu: %s\n", r.move, errorText(r.error));
        return 1;
    }
    long cutting = 0;
    for (const bool c : r.cutting)
        cutting += c ? 1 : 0;
    std::printf("%zu segments (%ld cutting, %zu rapid, %zu skipped), mismatch %g\n",
                r.path.size(), cutting, r.rapids.size(), r.skipped.size(),
                r.worstMismatch);

    Result3<std::size_t> cut = cutStock(stock, r.path, r.cutting, a.cutter);
    if (!cut.hasValue()) {
        std::printf("cutStock %s: %s, move %lld\n", statusText(cut.status),
                    reasonText(cut.reason), (long long)cut.segment);
        return 1;
    }
    std::printf("cutStock %s, %zu slabs, eps %.3g, %zu planar reports\n",
                statusText(cut.status), *cut.value, cut.tolerance.length,
                cut.nested.size());
    const double v = *volume(stock).value;
    const double want = expected(false).afterA;   // 3600 pi
    const double rho = 9.0 * static_cast<double>(cutting) * cut.tolerance.length;
    const double bound = volumeBound(false, true, false, rho, v);
    std::printf("volume %.10g, closed form %.10g, within the bound %.3g: %s\n", v,
                want, bound, std::fabs(v - want) <= bound ? "yes" : "no");
    return 0;
}
#undef main
} // namespace lst_ch17_replay

// ---- Listing lst:ch17-replay-refusals: the refusals of a replay and of its cut.
namespace lst_ch17_replay_refusals {
#define main run
#include <camclip/camclip3d.h>
#include <cmath>
#include <cstdio>
#include "../../examples/stock3d/fixtures3.h"
using namespace camclip;
using namespace stock3d;

int main()
{
    LayeredSolid stock = *extrude(stockRegion(), kStockLow, kStockHigh).value;
    const LayeredSolid before = stock;
    const Frame3 frame = stock.frame();

    Replay r = replay(frame, false, Point3{}, cutA().moves, 1e-3);
    std::printf("no start position: %s\n", errorText(r.error));
    std::vector<Move> m = {feed(4, 0, -4, true), arc(false, 4, 0, -4, 0, 0, 0, true)};
    r = replay(frame, true, Point3{4, 0, 5}, m, 1e-3);
    std::printf("full circle without P: %s (move %zu)\n", errorText(r.error), r.move);
    m[1].x = std::nextafter(4.0, 5.0);            // one ulp out on the start's ray
    r = replay(frame, true, Point3{4, 0, 5}, m, 1e-3);
    std::printf("near ends without P: %s (move %zu)\n", errorText(r.error), r.move);
    m = {Move{MoveKind::Rapid, 0, 0, -3, 0, 0, 0, true}};
    r = replay(frame, true, Point3{0, 0, 5}, m, 1e-3);
    std::printf("rapid flagged as cutting: %s\n", errorText(r.error));

    // A cutting plunge, then a helix that descends 1 in one turn, flagged as cutting.
    Program helix;
    helix.cutter = flatCutter(3, 20);
    helix.start = Point3{14, 0, 5};
    helix.moves = {feed(14, 0, -1, true), arc(false, 14, 0, -2, 10, 0, 1, true)};
    CutRun run = runProgram(stock, helix);
    std::printf("helix with rise: replay %s, cutStock %s\n",
                errorText(run.replay.error), statusText(run.result.status));
    std::printf("  %s, segment %lld, stock unchanged: %s\n",
                reasonText(run.result.reason), (long long)run.result.segment,
                stock == before ? "yes" : "no");

    // A feed through the stock that the program does not flag.
    Program through;
    through.cutter = flatCutter(3, 20);
    through.start = Point3{-30, 0, -5};
    through.moves = {feed(30, 0, -5, false)};
    run = runProgram(stock, through);
    std::printf("unflagged feed: cutStock %s, stock unchanged: %s\n",
                statusText(run.result.status), stock == before ? "yes" : "no");
    return 0;
}
#undef main
} // namespace lst_ch17_replay_refusals

// ---- Listing lst:ch17-fixtures: the release fixtures in both orders.
namespace lst_ch17_fixtures {
#define main run
#include <camclip/camclip3d.h>
#include <cmath>
#include <cstdio>
#include "../../examples/stock3d/fixtures3.h"
using namespace camclip;
using namespace stock3d;

// The stock cut by A and B in the order given; rho is 9 m eps (V22).
bool cutBoth(bool offset, bool aFirst, LayeredSolid& stock, double& rho)
{
    stock = *extrude(stockRegion(), kStockLow, kStockHigh).value;
    double eps = 0, m = 0;
    for (int k = 0; k < 2; ++k) {
        const Program p = (k == 0) == aFirst ? cutA() : cutB(offset);
        const CutRun run = runProgram(stock, p);
        if (!run.replay.ok() || run.result.status != Status3::Ok)
            return false;
        eps = std::fmax(eps, run.result.tolerance.length);
        for (const bool c : run.replay.cutting)
            m += c ? 1 : 0;
    }
    rho = 9 * m * eps;
    return true;
}

// Prints the sections at Z = -8, -5 and -2 against their closed forms and bounds.
void sections(bool offset, const LayeredSolid& solid, double rho)
{
    for (int k = 0; k < 3; ++k) {
        const double z = kSectionLevels[k];
        const Region s = *sectionAt(solid, z).value;
        long arcs = 0, lines = 0;
        for (const Contour& c : s.contours())
            for (std::size_t i = 0; i < c.path.segmentCount(); ++i)
                (c.path.isArc(i) ? arcs : lines) += 1;
        const double b = sectionBound(offset, true, true, z, rho);
        const bool in = std::fabs(s.area() - expected(offset).sections[k]) <= b;
        std::printf("  Z %g: area %.10g, within bound: %s, %ld arcs, %ld lines\n",
                    z, s.area(), in ? "yes" : "no", arcs, lines);
    }
}

int main()
{
    for (const bool offset : {false, true}) {
        LayeredSolid solid[2];
        double rho[2];
        for (int o = 0; o < 2; ++o) {
            if (!cutBoth(offset, o == 0, solid[o], rho[o]))
                return 1;
            const double v = *volume(solid[o]).value;
            const double vb = volumeBound(offset, true, true, rho[o], v);
            const bool in = std::fabs(v - expected(offset).afterBoth) <= vb;
            std::printf("%s, %s first: volume %.10g, within bound: %s\n",
                        offset ? "offset" : "concentric", o == 0 ? "A" : "B", v,
                        in ? "yes" : "no");
            sections(offset, solid[o], rho[o]);
        }
        Result3<LayeredSolid> x = exclusiveOr(solid[0], solid[1]);
        const double e = 4 * x.tolerance.length;   // its own planar operations
        const double xb = volumeBound(offset, true, true, rho[0] + e, 0) +
                          volumeBound(offset, true, true, rho[1] + e, 0);
        const bool same = x.hasValue() && *volume(*x.value).value <= xb;
        std::printf("  exclusive or of the orders within bound: %s\n",
                    same ? "yes" : "no");
    }
    return 0;
}
#undef main
} // namespace lst_ch17_fixtures

// ---- Listing lst:ch17-bounded: a ramp with a ball-end tool (experimental).
namespace lst_ch17_bounded {
#define main run
#include <camclip/camclip3d.h>
#include <camclip/experimental/ramp3.h>
#include <cstdio>
#include <vector>
using namespace camclip;
namespace ex = camclip::experimental;

int main()
{
    // A block 60 x 40 x 20 with its top at Z 0, and a ball of radius 3.
    Path outline;
    outline.moveTo({0, 0}).lineTo({60, 0}).lineTo({60, 40}).lineTo({0, 40}).close();
    const LayeredSolid block = *extrude(makeRegion(outline), -20, 0).value;
    ex::Tool3 ball;
    ball.profile = CutterProfile3::BallEnd;
    ball.radius = 3;
    ball.length = 25;

    // A ramp from Z 0 down to Z -4, then a level move.
    const Segment3 ramp = *line3({10, 20, 0}, {30, 20, -4}).value;
    const Segment3 level = *line3({30, 20, -4}, {50, 20, -4}).value;
    const Path3 path = *makePath3(block.frame(), {ramp, level}).value;
    const std::vector<bool> cutting = {true, true};

    for (double step : {0.4, 0.2, 0.1}) {
        LayeredSolid stock = block;           // each step budget cuts a new block
        ex::RampOptions3 budget;
        budget.step = step;
        const Result3<ex::RampReport3> cut =
            ex::cutPathBounded(stock, path, cutting, ball, budget);
        if (!cut.hasValue()) {
            std::printf("%s: %s\n", statusText(cut.status), reasonText(cut.reason));
            return 1;
        }
        const double removed = *volume(block).value - *volume(stock).value;
        std::printf("step %.1f: %zu slabs, removed %.1f, uncertain %.1f\n", step,
                    cut.value->slabs, removed, cut.value->uncertainVolume);
    }
    return 0;
}
#undef main
} // namespace lst_ch17_bounded

using namespace camclip;

namespace {

// ---- The fragment of the removePrism section, run as it stands in the chapter.
void drillFragment()
{
    Path outline;
    outline.moveTo({0, 0}).lineTo({60, 0}).lineTo({60, 40}).lineTo({0, 40}).close();
    LayeredSolid plate = *extrude(makeRegion(outline), -20, 0).value;
    // Four holes of radius 3 through the plate, as one footprint.
    Paths holes;
    for (double x : {10.0, 20.0, 40.0, 50.0})
        holes.push_back(circle({x, 10}, 3));
    Result3<std::size_t> drilled = removePrism(plate, makeRegion(holes), -20, 0);
    // drilled: Ok, 1 slab; the volume is 48000 - 4 (9 pi) 20
    CHECK(drilled.status == Status3::Ok && drilled.hasValue() && *drilled.value == 1);
    const double pi = 3.14159265358979323846;
    const double v = *volume(plate).value;
    CHECK(std::fabs(v - (48000.0 - 4.0 * 9.0 * pi * 20.0)) <= 1e-6);
    CHECK(plate.slabs().front().region.size() == 5);
    // The refusals of removePrism named in the chapter.
    const LayeredSolid copy = plate;
    Result3<std::size_t> r = removePrism(plate, makeRegion(holes), 0, 0);
    CHECK(r.status == Status3::InvalidInput && r.reason == Reason3::BadParameter && plate == copy);
    r = removePrism(plate, makeRegion(holes), std::nan(""), 0);
    CHECK(r.status == Status3::InvalidInput && r.reason == Reason3::NonFinite && plate == copy);
    r = removePrism(plate, makeRegion(holes), -std::ldexp(1.0, 251), 0);
    CHECK(r.status == Status3::InvalidInput && r.reason == Reason3::OutsideDomain && plate == copy);
    r = removePrism(plate, Region(), -20, 0);
    CHECK(r.status == Status3::Ok && plate == copy);
}

// ---- Claims of the chapter that no listing prints.
void chapterClaims()
{
    Cutter3 c;
    c.radius = 3;
    c.length = 20;
    const Segment3 line = *line3({0, 0, -2}, {40, 0, -2}).value;
    // The order of the cutter checks: numbers first, then the profile, then the axis.
    Cutter3 bad = c;
    bad.profile = CutterProfile3::Drill;
    bad.radius = std::nan("");
    CHECK(removal(line, bad).reason == Reason3::NonFinite);
    bad.radius = -1;
    CHECK(removal(line, bad).reason == Reason3::BadParameter);
    bad.radius = std::ldexp(1.0, 251);
    CHECK(removal(line, bad).reason == Reason3::OutsideDomain);
    bad.radius = 3;
    bad.axis = Vector3{0, 0, 0};
    CHECK(removal(line, bad).reason == Reason3::ZeroVector);
    bad.axis = Vector3{0, 1e-9, 1};
    CHECK(removal(line, bad).reason == Reason3::UnsupportedProfile);
    bad.profile = CutterProfile3::FlatEnd;
    CHECK(removal(line, bad).reason == Reason3::TiltedAxis);
    bad.axis = Vector3{0, 0, 1e-300};
    CHECK(removal(line, bad).hasValue());
    bad.axis = Vector3{0, 0, -1};
    CHECK(removal(line, bad).reason == Reason3::TiltedAxis);
    for (CutterProfile3 p : {CutterProfile3::BallEnd, CutterProfile3::BullNose, CutterProfile3::Drill}) {
        Cutter3 q = c;
        q.profile = p;
        const Result3<Removal3> rq = removal(line, q);
        CHECK(rq.status == Status3::Unsupported && rq.reason == Reason3::UnsupportedProfile);
    }
    // A ramp one ulp deep is refused.
    const Segment3 ulpRamp = *line3({0, 0, -2}, {40, 0, std::nextafter(-2.0, -3.0)}).value;
    const Result3<Removal3> ur = removal(ulpRamp, c);
    CHECK(ur.status == Status3::Unsupported && ur.reason == Reason3::NotConstantLevel && ur.segment == 0);
    // A helix with rise and an arc about x are refused; an arc of two whole turns is accepted.
    const Segment3 helix = *arc3({10, 0, 0}, {10, 0, -2}, {0, 0, 0}, false, 1).value;
    CHECK(removal(helix, c).reason == Reason3::NotConstantLevel);
    const Segment3 aboutX = *arc3({0, 10, 0}, {0, 0, 10}, {0, 0, 0}, false, 0, Axis3::X).value;
    CHECK(removal(aboutX, c).reason == Reason3::NotConstantLevel);
    const Segment3 twoTurns = *arc3({10, 0, 0}, {10, 0, 0}, {0, 0, 0}, false, 2).value;
    const Result3<Removal3> tt = removal(twoTurns, c);
    CHECK(tt.hasValue() && tt.value->low == 0 && tt.value->high == 20);
    const double pi = 3.14159265358979323846;
    CHECK(tt.hasValue() && std::fabs(tt.value->footprint.area() - 4 * pi * 10 * 3) <= 1e-9);
    // A plunge: the disc over [lower tip, upper tip + length).
    const Result3<Removal3> pl = removal(*line3({5, 5, 5}, {5, 5, -5}).value, c);
    CHECK(pl.hasValue() && pl.value->low == -5 && pl.value->high == 25);
    CHECK(pl.hasValue() && std::fabs(pl.value->footprint.area() - 9 * pi) <= 1e-9);
    // A standing cutter.
    const Result3<Removal3> st = removal(Point3{5, 5, -1}, c);
    CHECK(st.hasValue() && st.value->low == -1 && st.value->high == 19);
    // The top is rounded upward: -0.1 + 20 rounds to nearest at 19.9, below the exact sum.
    const Result3<Removal3> up = removal(Point3{0, 0, -0.1}, c);
    CHECK(up.hasValue() && up.value->high == 19.900000000000002 && -0.1 + 20.0 == 19.9);
    // removal(tip) with a level outside the domain.
    CHECK(removal(Point3{0, 0, std::ldexp(1.0, 250)}, c).reason == Reason3::OutsideDomain);
    // A batch without cutting moves is Ok and leaves the stock as it is.
    Path outline;
    outline.moveTo({0, 0}).lineTo({60, 0}).lineTo({60, 40}).lineTo({0, 40}).close();
    LayeredSolid plate = *extrude(makeRegion(outline), -20, 0).value;
    const LayeredSolid copy = plate;
    const Path3 path = *makePath3(plate.frame(), {line}).value;
    const Result3<std::size_t> none = cutStock(plate, path, {false}, c);
    CHECK(none.status == Status3::Ok && none.nested.empty() && plate == copy);
}

// ---- The chapter and this file agree.

std::string readFile(const std::string& name)
{
    std::ifstream in(name, std::ios::binary);
    std::stringstream ss;
    ss << in.rdbuf();
    return ss.str();
}

std::vector<std::string> normalisedLines(const std::string& text)
{
    std::vector<std::string> out;
    std::istringstream in(text);
    std::string line;
    while (std::getline(in, line)) {
        const std::size_t a = line.find_first_not_of(" \t\r");
        if (a == std::string::npos)
            continue;
        const std::size_t b = line.find_last_not_of(" \t\r");
        out.push_back(line.substr(a, b - a + 1));
    }
    return out;
}

bool contains(const std::vector<std::string>& hay, const std::vector<std::string>& needle)
{
    if (needle.empty())
        return false;
    for (std::size_t i = 0; i + needle.size() <= hay.size(); ++i) {
        std::size_t j = 0;
        while (j < needle.size() && hay[i + j] == needle[j])
            ++j;
        if (j == needle.size())
            return true;
    }
    return false;
}

// A header excerpt of the manual is a signature block: its lines appear in the header in order,
// consecutively except for whole comment lines of the header between them, which the manual
// leaves to its text.
bool containsSignatures(const std::vector<std::string>& hay, const std::vector<std::string>& needle)
{
    if (needle.empty())
        return false;
    for (std::size_t i = 0; i < hay.size(); ++i) {
        if (hay[i] != needle[0])
            continue;
        std::size_t j = 1, k = i + 1;
        while (j < needle.size() && k < hay.size()) {
            if (hay[k] == needle[j]) {
                ++j;
                ++k;
            } else if (hay[k].compare(0, 2, "//") == 0) {
                ++k;
            } else {
                break;
            }
        }
        if (j == needle.size())
            return true;
    }
    return false;
}

enum class Kind { Program, Header, Output, Other };

struct Listing {
    Kind kind = Kind::Program;
    std::string id;                  // the header file or the program of an output
    std::vector<std::string> lines;  // normalised
    std::size_t texLine = 0;         // the line of \begin{lstlisting}, from 1
};

std::vector<Listing> parseListings(const std::string& tex)
{
    std::vector<std::string> raw;
    {
        std::istringstream in(tex);
        std::string line;
        while (std::getline(in, line)) {
            if (!line.empty() && line.back() == '\r')
                line.pop_back();
            raw.push_back(line);
        }
    }
    std::vector<Listing> out;
    const std::string begin = "\\begin{lstlisting}", end = "\\end{lstlisting}";
    const std::string header = "% listing: header ", output = "% listing: output ";
    for (std::size_t i = 0; i < raw.size(); ++i) {
        if (raw[i].compare(0, begin.size(), begin) != 0)
            continue;
        Listing l;
        l.texLine = i + 1;
        const std::string marker = i > 0 ? raw[i - 1] : std::string();
        const bool console = raw[i].find("language=console") != std::string::npos;
        const bool shell = raw[i].find("language=shell") != std::string::npos;
        if (marker.compare(0, header.size(), header) == 0) {
            l.kind = console || shell ? Kind::Other : Kind::Header;
            l.id = marker.substr(header.size());
        } else if (marker.compare(0, output.size(), output) == 0) {
            l.kind = console ? Kind::Output : Kind::Other;
            l.id = marker.substr(output.size());
        } else {
            l.kind = console || shell ? Kind::Other : Kind::Program;
        }
        while (!l.id.empty() && (l.id.back() == ' ' || l.id.back() == '\t'))
            l.id.pop_back();
        std::string body;
        std::size_t j = i + 1;
        for (; j < raw.size() && raw[j].find(end) == std::string::npos; ++j)
            body += raw[j] + "\n";
        l.lines = normalisedLines(body);
        out.push_back(l);
        i = j;
    }
    return out;
}

void checkChapter(const std::string& texFile, const std::string& selfFile,
                  const std::map<std::string, std::function<int()>>& programs, std::size_t wantPrograms,
                  std::size_t wantHeaders, std::size_t wantOutputs)
{
    const std::string root = test::sourceDir();
    const std::string tex = readFile(root + "/docs/manual/chapters/" + texFile);
    const std::string self = readFile(root + "/tests/unit/" + selfFile);
    CHECK_MSG(!tex.empty() && !self.empty(), "cannot read " + texFile + " or " + selfFile);
    const std::vector<std::string> mine = normalisedLines(self);

    // Every program once, its output captured.
    std::map<std::string, std::string> printed;
    std::map<std::string, int> returned;
    for (const auto& p : programs)
        printed[p.first] = test::captureStdout(p.second, returned[p.first]);
    for (const auto& r : returned)
        CHECK_MSG(r.second == 0, "program " + r.first + " returned " + std::to_string(r.second));

    std::size_t nProgram = 0, nHeader = 0, nOutput = 0;
    std::map<std::string, int> shown;
    for (const Listing& l : parseListings(tex)) {
        const std::string where = texFile + ":" + std::to_string(l.texLine);
        const std::string first = l.lines.empty() ? std::string() : l.lines.front();
        switch (l.kind) {
        case Kind::Program:
            ++nProgram;
            CHECK_MSG(contains(mine, l.lines), where + ": the listing is not in " + selfFile + ": " + first);
            break;
        case Kind::Header: {
            ++nHeader;
            const std::vector<std::string> h = normalisedLines(readFile(root + "/include/" + l.id));
            CHECK_MSG(!h.empty(), where + ": cannot read include/" + l.id);
            CHECK_MSG(containsSignatures(h, l.lines), where + ": the excerpt is not in include/" + l.id + ": " + first);
            break;
        }
        case Kind::Output: {
            ++nOutput;
            ++shown[l.id];
            const auto p = printed.find(l.id);
            CHECK_MSG(p != printed.end(), where + ": no program " + l.id);
            if (p == printed.end())
                break;
            const std::vector<std::string> got = normalisedLines(p->second);
            std::string diff;
            for (std::size_t k = 0; k < std::max(got.size(), l.lines.size()); ++k) {
                const std::string g = k < got.size() ? got[k] : "<none>";
                const std::string w = k < l.lines.size() ? l.lines[k] : "<none>";
                if (g != w) {
                    diff = "\n  printed: " + g + "\n  manual:  " + w;
                    break;
                }
            }
            CHECK_MSG(diff.empty(), where + ": the output of " + l.id + " differs" + diff);
            break;
        }
        case Kind::Other:
            CHECK_MSG(false, where + ": a listing of no kind this test knows (shell, or console without a marker)");
            break;
        }
    }
    for (const auto& p : programs)
        CHECK_MSG(shown[p.first] == 1, "the output of " + p.first + " is shown " + std::to_string(shown[p.first]) +
                                           " times in " + texFile);
    CHECK(nProgram == wantPrograms);
    CHECK(nHeader == wantHeaders);
    CHECK(nOutput == wantOutputs);
    std::printf("manual %s: %zu programs, %zu header excerpts, %zu outputs, each checked\n", texFile.c_str(), nProgram,
                nHeader, nOutput);
}

} // namespace

int main(int argc, char** argv)
{
    const std::map<std::string, std::function<int()>> programs = {
        {"removal", lst_ch17_removal::run},   {"slot", lst_ch17_slot::run},
        {"refusals", lst_ch17_refusals::run}, {"small", lst_ch17_small::run},
        {"replay", lst_ch17_replay::run},     {"replay-refusals", lst_ch17_replay_refusals::run},
        {"fixtures", lst_ch17_fixtures::run}, {"bounded", lst_ch17_bounded::run}};
    // "print": the output of every program, for writing the chapter.
    if (argc > 1 && std::string(argv[1]) == "print") {
        for (const auto& p : programs) {
            std::printf("=== %s\n", p.first.c_str());
            p.second();
        }
        return 0;
    }
    test::parseArgs(argc, argv, 1, 1);
    drillFragment();
    chapterClaims();
    // 8 worked examples and 1 fragment; the excerpts of sweep3.h, moves3.h and ramp3.h; 8 outputs.
    checkChapter("ch17-3d-cuts.tex", "t_manual3d_cuts.cpp", programs, 9, 8, 8);
    return test::finish();
}
