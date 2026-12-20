// CamClip 1.1. SPDX-License-Identifier: MIT
//
// bench_ramp3: the EXPERIMENTAL bounded cuts (camclip/experimental/ramp3.h, docs/geometry3d.md
// section 10) over decreasing step budgets: their time, memory, slab count and unresolved
// volume. Generated inputs only, so it runs the same on every host; it fails on a wrong result
// only (a failed call, or an unresolved volume that does not about halve with the step), never
// on time.
//
//   bench_ramp3            the full table (steps 0.4 to 0.05)
//   bench_ramp3 --quick    steps 0.8 and 0.4 (the default suite runs this as t_bench_ramp3)
//
// One line per family and step:
//
//   BENCHRAMP <family> step <s> time_ms <t> peak_mb <p> slabs <n> unresolved <u> width <w>
//
// time_ms is the wall time of rampBounds (the best of three for calls under 0.1 s), peak_mb the
// peak resident memory of the process so far.
//
// Families (tool radius 3, cutting length 20):
//   line-flat    a ramp of length 40 falling 8, flat end
//   line-ball    the same ramp, ball end
//   line-bull    the same ramp, bull nose (corner 1)
//   helix-flat   a helix of radius 5, three turns falling 9, flat end
//   helix-bull   the same helix, bull nose (corner 1)
//   helix-ball   the same helix, ball end
//   plunge-drill a plunge of depth 10 with a drill of point angle 118 degrees
//
// and, with the time of cutPathBounded and its uncertain volume (a step 12.5 times as large):
//
//   rings        three passes on rings of radius 390, 402 and 414 about one centre, each a ramp
//                down 50, a level arc and a ramp up, flat end of radius 25, in a block 60 high
//   level-bull   a level zigzag of 12 lines of length 60 at a step-over of 2, bull nose (corner 1),
//                1.5 deep (a step 1 times as large)
//   relief-ball  a raster of 8 rows of 60 short lines (1 long, rows 0.5 apart) over the wavy surface
//                z = -4 + 2 sin(0.2 x) cos(0.15 y), ball end (a step 1 times as large)
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <functional>
#include <vector>

#include "camclip/camclip3d.h"
#include "camclip/experimental/ramp3.h"

#if defined(_WIN32)
#ifndef NOMINMAX
#define NOMINMAX
#endif
#ifndef PSAPI_VERSION
#define PSAPI_VERSION 2
#endif
#include <windows.h>
#include <psapi.h>
#else
#include <sys/resource.h>
#endif

using namespace camclip;
using namespace camclip::experimental;

namespace {

int g_failures = 0;

double peakMb()
{
#if defined(_WIN32)
    PROCESS_MEMORY_COUNTERS pmc;
    if (GetProcessMemoryInfo(GetCurrentProcess(), &pmc, sizeof pmc))
        return static_cast<double>(pmc.PeakWorkingSetSize) / (1024.0 * 1024.0);
    return 0.0;
#else
    struct rusage ru;
    if (getrusage(RUSAGE_SELF, &ru) != 0)
        return 0.0;
#if defined(__APPLE__)
    return static_cast<double>(ru.ru_maxrss) / (1024.0 * 1024.0);   // bytes
#else
    return static_cast<double>(ru.ru_maxrss) / 1024.0;              // kilobytes
#endif
#endif
}

double timeMs(const std::function<void()>& f)
{
    auto once = [&]() {
        const auto t0 = std::chrono::steady_clock::now();
        f();
        return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    };
    double t = once();
    if (t < 100.0)
        for (int k = 0; k < 2; ++k)
            t = std::min(t, once());
    return t;
}

struct Family {
    const char* name;
    Segment3 move;
    Tool3 tool;
};

Tool3 tool(CutterProfile3 profile)
{
    Tool3 t;
    t.profile = profile;
    t.radius = 3;
    t.length = 20;
    if (profile == CutterProfile3::BullNose)
        t.corner = 1;
    if (profile == CutterProfile3::Drill)
        t.angle = 118.0 * 3.14159265358979323846 / 180.0;
    return t;
}

void run(const Family& f, const std::vector<double>& steps)
{
    double prev = 0.0;
    for (const double step : steps) {
        RampOptions3 ro;
        ro.step = step;
        RampReport3 rep;
        bool ok = true;
        const double ms = timeMs([&] {
            const Result3<std::vector<RampSlab3>> r = rampBounds(f.move, f.tool, ro, Options3(), Limits3(), &rep);
            ok = r.hasValue();
        });
        // The unresolved volume about halves with the step (a flat end along a line or helix
        // leaves none at the floor, so only its top band counts: it halves too).
        const bool halves = prev <= 0.0 || rep.unresolvedVolume <= 1e-9 * prev ||
                            (rep.unresolvedVolume < 0.75 * prev && rep.unresolvedVolume > 0.25 * prev);
        const bool good = ok && halves;
        if (!good)
            ++g_failures;
        std::printf("BENCHRAMP %-12s step %5.3f time_ms %10.3f peak_mb %8.1f slabs %6zu unresolved %10.4f width "
                    "%8.4f%s\n",
                    f.name, step, ms, peakMb(), rep.slabs, rep.unresolvedVolume, rep.width, good ? "" : "  FAILED");
        std::fflush(stdout);
        prev = rep.unresolvedVolume;
    }
}

// The bounded cut of a whole path out of a square block.
void runPath(const char* name, const std::vector<Segment3>& segs, const std::vector<bool>& cutting, const Tool3& t,
             double half, double depth, double factor, const std::vector<double>& steps)
{
    const Path3 path = *makePath3(Frame3(), segs).value;
    Path sq;
    sq.moveTo(Point{-half, -half});
    sq.lineTo(Point{half, -half});
    sq.lineTo(Point{half, half});
    sq.lineTo(Point{-half, half});
    sq.close();
    const LayeredSolid block = *extrude(makeRegion(sq), -depth, 0.0).value;
    double prev = 0.0;
    for (const double s : steps) {
        RampOptions3 ro;
        ro.step = factor * s;
        Result3<RampReport3> r;
        LayeredSolid stock;
        const double ms = timeMs([&] {
            stock = block;
            r = cutPathBounded(stock, path, cutting, t, ro);
        });
        const double u = r.hasValue() ? r.value->uncertainVolume : 0.0;
        const bool good = r.hasValue() && (prev <= 0.0 || (u < 0.75 * prev && u > 0.25 * prev));
        if (!good)
            ++g_failures;
        std::printf("BENCHRAMP %-12s step %5.3f time_ms %10.3f peak_mb %8.1f slabs %6zu unresolved %10.4f width "
                    "%8.4f%s\n",
                    name, ro.step, ms, peakMb(), stock.slabs().size(), u, r.hasValue() ? r.value->width : 0.0,
                    good ? "" : "  FAILED");
        std::fflush(stdout);
        prev = u;
    }
}

void runLevel(const std::vector<double>& steps)
{
    std::vector<Segment3> segs;
    Point3 p{-30, -12, -1.5};
    for (int i = 0; i < 12; ++i) {
        const Point3 q{-p.x, p.y, p.z}, n{-p.x, p.y + 2, p.z};
        segs.push_back(*line3(p, q).value);
        segs.push_back(*line3(q, n).value);
        p = n;
    }
    runPath("level-bull", segs, std::vector<bool>(segs.size(), true), tool(CutterProfile3::BullNose), 50, 10, 1.0, steps);
}

void runRelief(const std::vector<double>& steps)
{
    auto at = [](int row, int k) {
        const double x = -30.0 + (row % 2 ? 60 - k : k), y = -2.0 + 0.5 * row;
        return Point3{x, y, -4.0 + 2.0 * std::sin(0.2 * x) * std::cos(0.15 * y)};
    };
    std::vector<Segment3> segs;
    for (int row = 0; row < 8; ++row) {
        if (row > 0)
            segs.push_back(*line3(at(row - 1, 60), at(row, 0)).value);
        for (int k = 0; k < 60; ++k)
            segs.push_back(*line3(at(row, k), at(row, k + 1)).value);
    }
    runPath("relief-ball", segs, std::vector<bool>(segs.size(), true), tool(CutterProfile3::BallEnd), 50, 10, 1.0, steps);
}

// The rows of a finishing pass as arcs in vertical planes: six to a row, over a dome and through a dish in turn.
void runReliefArcs(const std::vector<double>& steps)
{
    std::vector<Segment3> segs;
    for (int row = 0; row < 8; ++row) {
        const double y = -2.0 + 0.5 * row;
        if (row > 0)
            segs.push_back(*line3(segs.back().end(), Point3{row % 2 ? 30.0 : -30.0, y, -4}).value);
        for (int k = 0; k < 6; ++k) {
            const int at = row % 2 ? 5 - k : k;
            const double x0 = -30.0 + 10 * at, bow = at % 2 ? -2.0 : 2.0, cz = -4.0 + (bow * bow - 25.0) / (2 * bow);
            const Point3 a{row % 2 ? x0 + 10 : x0, y, -4}, b{row % 2 ? x0 : x0 + 10, y, -4};
            const bool ccw = (bow > 0) == (row % 2 == 0);   // over the top towards +x
            segs.push_back(*arc3(a, b, Point3{x0 + 5, y, cz}, !ccw, 0, Axis3::Y).value);
        }
    }
    runPath("relief-arcs", segs, std::vector<bool>(segs.size(), true), tool(CutterProfile3::BallEnd), 50, 10, 1.0, steps);
}

void runRings(const std::vector<double>& steps)
{
    std::vector<Segment3> segs;
    std::vector<bool> cutting;
    const double angle[4] = {0.3, 0.6, 1.0, 1.3}, z[4] = {0.0, -50.0, -50.0, 0.0};
    for (int i = 0; i < 3; ++i) {
        const double r = 390.0 + 12.0 * i;
        const bool cw = i % 2 != 0;
        auto at = [&](int k) {
            const double a = angle[cw ? 3 - k : k];
            return Point3{r * std::cos(a), r * std::sin(a), z[k]};
        };
        Point3 p = at(0);
        if (!segs.empty()) {
            segs.push_back(*line3(segs.back().end(), p).value);
            cutting.push_back(false);
        }
        for (int k = 1; k < 4; ++k) {
            segs.push_back(*arc3(p, at(k), Point3{0, 0, 0}, cw, 0).value);
            cutting.push_back(true);
            p = segs.back().end();
        }
    }
    Tool3 t = tool(CutterProfile3::FlatEnd);
    t.radius = 25;
    t.length = 110;
    runPath("rings", segs, cutting, t, 500, 60, 12.5, steps);
}

} // namespace

int main(int argc, char** argv)
{
    const bool quick = argc > 1 && std::strcmp(argv[1], "--quick") == 0;
#if defined(__clang__)
    const char* compiler = "clang " __clang_version__;
#elif defined(__GNUC__)
    const char* compiler = "gcc " __VERSION__;
#elif defined(_MSC_VER)
    const char* compiler = "msvc";
#else
    const char* compiler = "?";
#endif
    std::printf("bench_ramp3: CamClip %s, %s, %s (experimental)\n", versionString(), compiler, quick ? "quick" : "full");
    const Segment3 ramp = *line3(Point3{-20, 0, -1}, Point3{20, 0, -9}).value;
    const Segment3 helix = *arc3(Point3{5, 0, 1}, Point3{5, 0, -8}, Point3{0, 0, 0}, false, 3).value;
    const Segment3 plunge = *line3(Point3{0, 0, 1}, Point3{0, 0, -9}).value;
    const Family families[] = {
        {"line-flat", ramp, tool(CutterProfile3::FlatEnd)},
        {"line-ball", ramp, tool(CutterProfile3::BallEnd)},
        {"line-bull", ramp, tool(CutterProfile3::BullNose)},
        {"helix-flat", helix, tool(CutterProfile3::FlatEnd)},
        {"helix-bull", helix, tool(CutterProfile3::BullNose)},
        {"helix-ball", helix, tool(CutterProfile3::BallEnd)},
        {"plunge-drill", plunge, tool(CutterProfile3::Drill)},
    };
    const std::vector<double> steps = quick ? std::vector<double>{0.8, 0.4} : std::vector<double>{0.4, 0.2, 0.1, 0.05};
    for (const Family& f : families)
        run(f, steps);
    runRings(steps);
    runLevel(steps);
    runRelief(steps);
    runReliefArcs(steps);
    std::printf("%s\n", g_failures == 0 ? "bench_ramp3: every result as expected" : "bench_ramp3: FAILED");
    return g_failures == 0 ? 0 : 1;
}
