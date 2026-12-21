// CamClip v1. SPDX-License-Identifier: MIT
//
// bench_medial: the EXPERIMENTAL medial axis (camclip/experimental/medial.h), and the largest inscribed circle against a
// search by inward offsets, at the two accuracies such searches are used with. It fails on a wrong result
// only (no disk, or two searches that disagree), never on time.
//
//   bench_medial [--quick] [--axis] [file.ccl ...]     the built-in shapes, or the regions of the files
//
// One line per region and accuracy:
//
//   BENCHMEDIAL <name> segs <n> tol <rel|abs> disk_ms <t> offsets_ms <t> cells <n> radius <r> gap <g> offsets_radius <r> bias <b>
//
// and one line per region for the axis:
//
//   BENCHAXIS <name> segs <n> components <n> failed <n> nodes <n> edges <n> axis_ms <t> sample_ms <t> samples <n> radius <r>
//
// sample_ms is the time to sample every edge to 0.005. --axis leaves the circle and the offsets out.
//
// Above 600 segments the offset searches are left out, and their columns are 0. The times are the medians of the repetitions (15; 1 with --quick). The offset searches halve the
// interval between 0 and half the size of the box: "rel" at most 16 times, until it is within 0.5 %
// of its upper end; "abs" at most 60 times, until it is within 1e-7. A failed offset ends the
// first and counts as empty in the second. The disk search is asked for 1e-7, or for a quarter of the
// tolerance of the region where that is larger (the arithmetic decides nothing finer). bias is the largest Report::bias of the search.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>

#include "camclip/camclip.h"
#include "camclip/experimental/medial.h"
#include "ccl.h"
#include "gen.h"

using namespace camclip;
using namespace camclip::experimental;

namespace {

// An inward offset by more than the largest radius takes tens of seconds at 2,000 segments.
constexpr std::size_t kMostForOffsets = 600;

int g_failures = 0;

struct Found {
    double radius = 0.0;
    double bias = 0.0;
    bool   failed = false;
};

Found byOffsets(const Region& r, bool relative)
{
    Found f;
    const Box b = r.bounds();
    const double w = b.xmax - b.xmin, h = b.ymax - b.ymin;
    double lo = 0.0, hi = 0.5 * (relative ? std::min(w, h) : std::max(w, h)) + 1e-6;
    for (int i = 0; i < (relative ? 16 : 60) && hi - lo > (relative ? 0.005 * hi : 1e-7); ++i) {
        const double m = 0.5 * (lo + hi);
        Report rep;
        const Region in = offset(r, -m, OffsetOptions(), &rep);
        f.bias = std::max(f.bias, rep.bias);
        const bool bad = rep.status == Status::Fallback || rep.status == Status::InvalidInput;
        f.failed = f.failed || bad;
        if (bad && relative)
            break;
        if (bad || in.empty())
            hi = m;
        else
            lo = m;
    }
    f.radius = lo;
    return f;
}

template <class F> double medianMs(int reps, F&& f)
{
    std::vector<double> t;
    for (int i = 0; i < reps; ++i) {
        const auto t0 = std::chrono::steady_clock::now();
        f();
        t.push_back(std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count());
    }
    std::sort(t.begin(), t.end());
    return t[t.size() / 2];
}

bool g_axisOnly = false;

void axisRow(const std::string& name, const Region& r, int reps)
{
    MedialResult m;
    const double axisMs = medianMs(reps, [&] { m = medialAxis(r); });
    std::size_t nodes = 0, edges = 0, samples = 0, failed = 0;
    double radius = 0.0;
    for (const MedialComponent& c : m.components) {
        failed += c.status == Status::Fallback ? 1 : 0;
        nodes += c.nodes.size();
        edges += c.edges.size();
        for (const MedialNode& n : c.nodes)
            radius = std::max(radius, n.radius);
        for (const MedialEdge& e : c.edges)
            for (const MedialExtremum& x : e.extrema)
                radius = std::max(radius, x.at.radius);
    }
    const double sampleMs = medianMs(reps, [&] {
        samples = 0;
        for (const MedialComponent& c : m.components)
            for (int i = 0; i < static_cast<int>(c.edges.size()); ++i)
                samples += sampleEdge(r, c, i, 0.005).size();
    });
    std::printf("BENCHAXIS %s segs %zu components %zu failed %zu nodes %zu edges %zu axis_ms %.4f sample_ms %.4f samples %zu "
                "radius %.9g\n",
                name.c_str(), r.segmentCount(), m.components.size(), failed, nodes, edges, axisMs, sampleMs, samples, radius);
    if (failed > 0) {
        std::printf("BENCHAXIS FAIL %s: %s\n", name.c_str(), reasonText(m.reason));
        ++g_failures;
    }
    std::fflush(stdout);
}

void row(const std::string& name, const Region& r, int reps)
{
    axisRow(name, r, reps);
    if (g_axisOnly)
        return;
    for (const bool relative : {true, false}) {
        MedialOptions o;
        o.radiusTol = relative ? 0.0 : std::max(1e-7, 0.25 * r.tolerance());
        DiskResult d;
        Found f;
        const double diskMs = medianMs(reps, [&] { d = largestInscribedCircle(r, o); });
        const bool compared = r.segmentCount() <= kMostForOffsets;
        double offsetMs = 0.0;
        if (compared)
            offsetMs = medianMs(relative ? reps : std::min(reps, 5), [&] { f = byOffsets(r, relative); });
        std::printf("BENCHMEDIAL %s segs %zu tol %s disk_ms %.4f offsets_ms %.4f cells %d radius %.9g gap %.3g "
                    "offsets_radius %.9g bias %.3g%s\n",
                    name.c_str(), r.segmentCount(), relative ? "rel" : "abs", diskMs, offsetMs, d.cells, d.radius,
                    d.radiusUpper - d.radius, f.radius, f.bias, f.failed ? " OFFSET-FAILED" : "");
        const double slack = 2.0 * o.radiusTol + 2e-7 + 64.0 * r.tolerance() + f.bias;
        if (!compared)
            std::printf("BENCHMEDIAL %s offsets not run above %zu segments\n", name.c_str(), kMostForOffsets);
        if (!d.found || (compared && !f.failed && (f.radius > d.radiusUpper + slack ||
                                       d.radius > f.radius + (relative ? 0.006 * d.radiusUpper : 0.0) + slack))) {
            std::printf("BENCHMEDIAL FAIL %s: %s\n", name.c_str(), reasonText(d.reason));
            ++g_failures;
        }
    }
    std::fflush(stdout);
}

} // namespace

int main(int argc, char** argv)
{
    bool quick = false;
    std::vector<std::string> files;
    for (int i = 1; i < argc; ++i) {
        if (std::strcmp(argv[i], "--quick") == 0)
            quick = true;
        else if (std::strcmp(argv[i], "--axis") == 0)
            g_axisOnly = true;
        else
            files.push_back(argv[i]);
    }
    const int reps = quick ? 1 : 15;
    for (const std::string& f : files) {
        test::CclCase c;
        std::string error;
        if (!test::readCclFile(f, c, &error)) {
            std::printf("BENCHMEDIAL FAIL %s: %s\n", f.c_str(), error.c_str());
            ++g_failures;
            continue;
        }
        const std::size_t cut = f.find_last_of("/\\");
        row(cut == std::string::npos ? f : f.substr(cut + 1), makeRegion(c.operand(0)), reps);
    }
    if (files.empty()) {
        row("square", makeRegion(rect(0, 0, 20, 20)), reps);
        row("slot-100x4", makeRegion(rect(0, 0, 100, 4)), reps);
        row("slot-10000x4", makeRegion(rect(0, 0, 10000, 4)), reps);
        row("slot-100x4-turned", transformed(makeRegion(rect(0, 0, 100, 4)), Transform::rotate(0.5)), reps);
        row("slot-1000x4-turned", transformed(makeRegion(rect(0, 0, 1000, 4)), Transform::rotate(0.5)), reps);
        row("disk", makeRegion(circle({0, 0}, 25)), reps);
        row("annulus", makeRegion(Paths{circle({0, 0}, 20), reversed(circle({0, 0}, 10))}), reps);
        test::Rng rng(7);
        for (const int n : {32, 128, 512, 2048}) {
            if (quick && n > 128)
                break;
            row("lines-" + std::to_string(n), makeRegion(test::randomStarLoop(rng, n, {0, 0}, 30, 60, 0.0)), reps);
            row("arcs-" + std::to_string(n), makeRegion(test::randomStarLoop(rng, n, {0, 0}, 30, 60, 0.6)), reps);
            Paths plate{rect(0, 0, 10.0 * n, 40)};       // n / 4 round holes in a row
            for (int k = 0; k < n / 4; ++k)
                plate.push_back(reversed(circle({20.0 + 40.0 * k, 20.0 + (k % 3)}, 8)));
            row("holes-" + std::to_string(n), makeRegion(plate), reps);
        }
    }
    return g_failures == 0 ? 0 : 1;
}
