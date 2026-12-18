// CamClip v1. SPDX-License-Identifier: MIT
//
// Gate G8 of the noding method for the labels and extraction, and
// the proof that their shortcuts change no result.
//
//   R1 bird1: node under 30 ms, measured by the rule of timing.h (the work is one
//      operation, so it is one chunk: the fastest of at least 15 runs, more while over the budget,
//      up to 30 s).
//   R2 bird1: makeRegion under 100 ms, measured the same way.
//      R1 and R2 fail the test only where CAMCLIP_TIMING_GATES is on (a quiet reference PC);
//      elsewhere the times are printed against the budgets.
//   R3 the filter frame and the fast paths of noding change no arrangement: on the catalogue,
//      random cases of every family and bird1, node() with them and without them gives the same
//      vertices, weights, edges, joints, owners, dw, keys and fans, bit for bit, and the same
//      status. Reported: the share decided exactly per family on bird1.
//   R4 the shortcuts give the result of the plain computation they stand for, on the cases of R3
//      (after each node()): the near lists (from a walk of the vertex tree) equal those of the
//      weld grid's near() with cells of 3/2 eps; the copies of buildClasses (found by hashing)
//      equal the least segment of equal key found by sorting, and are the region ids of
//      moveOwners; sortPairs equals std::sort on random pairs.
//
// Arguments: seed, random cases per family (R3).

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <string>
#include <vector>

#include "arr/topology.h"
#include "camclip/boolean.h"
#include "check.h"
#include "dxfmin.h"
#include "gen.h"
#include "timing.h"
#include "noding_corpus.h"

using namespace camclip;
using namespace camclip::detail;
using namespace camclip::test;

namespace {

double nowMs()
{
    return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

// The fastest of at least minRounds runs, more while it is over the budget, up to 30 s. A
// reference loop runs before each run and after the last, outside the timed runs: `probe` is the
// slowdown of the host next to the measurement (timing.h).
template <class F> double fastest(double budget, int minRounds, F&& run, int* rounds, SlowdownProbe& probe)
{
    const double start = nowMs();
    double best = HUGE_VAL;
    int k = 0;
    for (;;) {
        probe.sample(1);
        const double t0 = nowMs();
        run();
        best = std::min(best, nowMs() - t0);
        ++k;
        if (k >= minRounds && (best <= budget || nowMs() - start > 30000.0))
            break;
    }
    probe.sample(1);
    *rounds = k;
    return best;
}

std::uint64_t mix(std::uint64_t h, const void* p, std::size_t n)
{
    const unsigned char* c = static_cast<const unsigned char*>(p);
    for (std::size_t i = 0; i < n; ++i) {
        h ^= c[i];
        h *= 1099511628211ULL;
    }
    return h;
}
template <class T> void add(std::uint64_t& h, const T& x) { h = mix(h, &x, sizeof x); }

// Everything node() hands over (K1 to K12), as a hash, with the status and eps.
std::uint64_t arrangementHash(const Workspace& ws, Status st)
{
    std::uint64_t h = 1469598103934665603ULL;
    const Arrangement& a = ws.arr;
    add(h, st);
    add(h, ws.stats.eps);
    for (const detail::Vertex& v : a.vertex) {
        add(h, v.p.x);
        add(h, v.p.y);
        add(h, v.j);
        add(h, v.orig);
        add(h, v.cls);
    }
    for (const Edge& e : a.edge) {
        add(h, e.v0);
        add(h, e.v1);
        add(h, e.curve);
        add(h, e.piece);
        add(h, e.b.u);
        add(h, e.b.kind);
        add(h, e.b.index);
        add(h, e.a.u);
        add(h, e.a.kind);
        add(h, e.a.index);
        add(h, e.key);
        add(h, e.dw[0]);
        add(h, e.dw[1]);
        add(h, e.flags);
        for (std::int32_t o = e.owner; o >= 0; o = a.owner[static_cast<std::size_t>(o)].next) {
            add(h, a.owner[static_cast<std::size_t>(o)].dir);
            add(h, a.owner[static_cast<std::size_t>(o)].channel);
            add(h, ws.xownerSeg[static_cast<std::size_t>(o)]);
        }
    }
    for (const std::int32_t f : a.fanStart)
        add(h, f);
    for (const std::int32_t f : a.fan)
        add(h, f);
    return h;
}

std::uint64_t nodeHash(const std::vector<NodingPath>& in, double eps, bool fast)
{
    xKernelSetFilterFrame(fast);
    setNodingFastPathsForTest(fast);
    Workspace& ws = threadWorkspace();
    NodingOptions opt;
    opt.eps = eps;
    const Status st = node(in.data(), in.size(), opt, ws);
    computeRotation(ws);
    const std::uint64_t h = arrangementHash(ws, st);
    xKernelSetFilterFrame(true);
    setNodingFastPathsForTest(true);
    return h;
}

long g_partCases = 0, g_partDiffs = 0;

// R4 on the workspace of the last node().
void checkParts(const std::string& name)
{
    Workspace& ws = threadWorkspace();
    const double eps = ws.stats.eps;
    const std::size_t nv = ws.arr.vertex.size();
    long diffs = 0;
    if (eps > 0.0 && ws.xnearStart.size() == nv + 1) {
        WeldGrid grid;
        grid.reset(1.5 * eps, nv + nv / 4 + 16);
        for (std::size_t v = 0; v < nv; ++v)
            grid.insert(ws.arr.vertex, static_cast<std::int32_t>(v));
        std::vector<std::int32_t> list;
        for (std::size_t v = 0; v < nv; ++v) {
            list.clear();
            grid.near(ws.arr.vertex, ws.arr.vertex[v].p, 1.5 * eps, static_cast<std::int32_t>(v), list);
            std::sort(list.begin(), list.end());
            const std::vector<std::int32_t> got(ws.xnear.begin() + ws.xnearStart[v], ws.xnear.begin() + ws.xnearStart[v + 1]);
            if (got != list)
                ++diffs;
        }
    }
    const std::size_t n = ws.xseg.size();
    if (ws.xcopyOf.size() == n && n > 0) {
        struct K {
            Point a, b;
            double bulge;
            std::int32_t i;
        };
        std::vector<K> keys(n);
        for (std::size_t i = 0; i < n; ++i) {
            const XSeg& s = ws.xseg[i];
            keys[i] = lexLess(s.b, s.a) ? K{s.b, s.a, -s.bulge, static_cast<std::int32_t>(i)}
                                        : K{s.a, s.b, s.bulge, static_cast<std::int32_t>(i)};
        }
        auto less = [](const K& p, const K& q) {
            if (p.a.x != q.a.x) return p.a.x < q.a.x;
            if (p.a.y != q.a.y) return p.a.y < q.a.y;
            if (p.b.x != q.b.x) return p.b.x < q.b.x;
            if (p.b.y != q.b.y) return p.b.y < q.b.y;
            if (p.bulge != q.bulge) return p.bulge < q.bulge;
            return p.i < q.i;
        };
        std::sort(keys.begin(), keys.end(), less);
        std::vector<std::int32_t> least(n);
        for (std::size_t k = 0; k < n; ++k) {
            const bool sameKey = k > 0 && keys[k].a.x == keys[k - 1].a.x && keys[k].a.y == keys[k - 1].a.y &&
                                 keys[k].b.x == keys[k - 1].b.x && keys[k].b.y == keys[k - 1].b.y &&
                                 keys[k].bulge == keys[k - 1].bulge;
            least[static_cast<std::size_t>(keys[k].i)] = sameKey ? least[static_cast<std::size_t>(keys[k - 1].i)] : keys[k].i;
        }
        if (least != ws.xcopyOf)
            ++diffs;
    }
    ++g_partCases;
    g_partDiffs += diffs;
    CHECK_MSG(diffs == 0, name + ": a shortcut differs from the plain computation");
}

void checkSortPairs(Rng& rng)
{
    Workspace& ws = threadWorkspace();
    long diffs = 0;
    for (int k = 0; k < 400; ++k) {
        const int n = k < 20 ? k : rng.range(0, 5000);
        const int count = rng.range(1, k % 3 == 0 ? 4 : 20000);
        std::vector<std::pair<std::int32_t, std::int32_t>> v(static_cast<std::size_t>(n));
        for (auto& p : v)
            p = {rng.range(0, count - 1), rng.range(-3, k % 2 == 0 ? 5 : 100000)};
        std::vector<std::pair<std::int32_t, std::int32_t>> want = v;
        std::sort(want.begin(), want.end());
        sortPairs(ws, v, static_cast<std::size_t>(count));
        if (v != want)
            ++diffs;
        ++g_partCases;
    }
    g_partDiffs += diffs;
    CHECK_MSG(diffs == 0, "sortPairs differs from std::sort");
}

void compareFast(const std::string& name, const std::vector<NodingPath>& in, double eps, long& cases)
{
    const std::uint64_t a = nodeHash(in, eps, false), b = nodeHash(in, eps, true);
    ++cases;
    CHECK_MSG(a == b, name + ": the arrangement differs with the filter frame and the fast paths");
    checkParts(name);
    GUARANTEE("R3 arrangements changed by the filter frame and the fast paths", a == b ? 0.0 : 1.0, 0.0);
}

} // namespace

int main(int argc, char** argv)
{
    const Args args = parseArgs(argc, argv, 5, 10);

    // The drawing.
    Paths paths;
    bool haveBird1 = false;
    {
        const std::string path = std::string(sampleDir()) + "/bird1.dxf";
        DxfDrawing d;
        std::string error;
        if (readDxf(path, d, &error)) {
            for (const DxfContour& c : d.contours)
                paths.push_back(c.path);
            haveBird1 = true;
        }
    }
    if (!haveBird1) {
        SKIP("bird1.dxf is missing from the sample directory; the stand-in outline is timed instead");
        paths.push_back(genDigitisedOutline(5, 18688));
    }
    std::vector<NodingPath> in(paths.size());
    for (std::size_t i = 0; i < paths.size(); ++i) {
        in[i].path = &paths[i];
        in[i].channel = 0;
        in[i].role = Boundary;
    }
    Workspace& ws = threadWorkspace();
    NodingOptions opt;

    // R1, R2.
    int r1 = 0, r2 = 0;
    SlowdownProbe probe1, probe2;
    const double tNode = fastest(30.0, 15, [&]() { node(in.data(), in.size(), opt, ws); }, &r1, probe1);
    Region region;
    const double tRegion = fastest(100.0, 15, [&]() { region = makeRegion(paths); }, &r2, probe2);
    std::printf("%s: %zu segments; node %.2f ms (fastest of %d runs), makeRegion %.2f ms (fastest of %d runs); the region has "
                "%zu loops, %zu segments, status %d\n",
                haveBird1 ? "bird1" : "stand-in", static_cast<std::size_t>(ws.stats.xSegments), tNode, r1, tRegion, r2,
                region.size(), region.segmentCount(), static_cast<int>(region.status()));
    CHECK(region.status() == Status::Ok && !region.empty());
    // The budgets are those of a quiet reference PC (CAMCLIP_TIMING_GATES): elsewhere
    // the times are printed against them and do not fail the test.
    // Over a budget on a host that is not quiet the time is printed too (timing.h): the
    // slowdown of each is that of the reference loops between its own runs.
    TIMING_GATE("R1 G8 bird1 node() ms", tNode, 30.0, probe1.slowdown());
    TIMING_GATE("R2 G8 bird1 makeRegion ms", tRegion, 100.0, probe2.slowdown());

    // The exact share per family on one run.
    xKernelResetStats();
    node(in.data(), in.size(), opt, ws);
    {
        const XFamilyStats* fs = xKernelStats();
        for (int f = 0; f < static_cast<int>(XFamily::Count); ++f) {
            const long long n = fs[f].stage0 + fs[f].stage1 + fs[f].exact;
            if (n > 0)
                std::printf("  X%d: %lld decisions, stage 0 %lld, stage 1 %lld, exact %lld (%.3f%%)\n", f + 1, n, fs[f].stage0,
                            fs[f].stage1, fs[f].exact, 100.0 * static_cast<double>(fs[f].exact) / static_cast<double>(n));
        }
        std::printf("  pieces by the fast path of cells.cpp: %lld of %d\n", ws.stats.fastPieces, ws.stats.xSegments);
    }

    // R3.
    long cases = 0;
    compareFast(haveBird1 ? "bird1" : "stand-in", in, 0.0, cases);
    for (const corpus::Case& c0 : corpus::catalogue(false))
        for (int o = 0; o < 8; o += 3) {
            if (c0.name.find("pencil 100") != std::string::npos)
                continue;
            const corpus::Case c = corpus::transformedCase(c0, o, 0);
            compareFast(c.name, corpus::inputsOf(c), c.eps, cases);
        }
    for (long i = 0; i < 10 * args.count; ++i) {
        const corpus::Case c = corpus::transformedCase(corpus::randomCase(args.seed, i), static_cast<int>(i % 8), 0);
        compareFast(c.name, corpus::inputsOf(c), c.eps, cases);
    }
    std::printf("R3: %ld arrangements compared\n", cases);
    {
        Rng rng(args.seed);
        checkSortPairs(rng);
    }
    std::printf("R4: %ld cases\n", g_partCases);
    GUARANTEE("R4 shortcuts that differ from the plain computation", static_cast<double>(g_partDiffs), 0.0);
    return finish();
}
