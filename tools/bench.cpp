// CamClip v1. SPDX-License-Identifier: MIT
//
// bench: every timing target, measured and set against its target (speed is not a gate: a
// wrong result is).
//
// The offset workloads. For bird1, bird2 (from the sample directory) and the stand-in outline
// (gen.cpp), at 0.5, 3, 25 and 76 mm: makeRegion of the drawing's closed contours, its outside and
// its inside offset (OffsetCheck::Samples, the default), each timed by the rule of timing.h (the
// work cut into chunks, here the three operations; the measure is the sum over chunks of the
// fastest run of each), over at least `rounds` rounds and more until `seconds` have gone on the row
// (the method of the baseline: `bench 1 30`). Prints the counts and the time of each step (raw curve,
// noding with faces and labels, votes with the check, extraction) of the fastest run.
//
// The CAM workloads, each the fastest of its rounds:
//   W1  sweep of an 80 degree insert (8 segments) along one move, a line and a 90 degree arc (30 us)
//   W2  subtract(stock of 200 segments, swept) (150 us)
//   W3  intersectionArea(swept, part) (100 us)
//   W4  a back-plot frame: 8 cuts, each a sweep and a subtract from the running stock (2 ms)
//   W5  a pocket ladder: a rounded rectangle with 3 islands, up to 40 rings from the source (3 ms)
//   W6  poolOffsets on a sheet of 8 parts: per contour two offsets and a difference, one union (5 ms)
//   W7  the lead test: a Locator on the bird1 waste region (bird1 grown by 3 mm, indexed once), a
//       lead arc and a lead line tested with avoids() (20 us per lead)
//   W8  bird1 as a pocket: 33 rings at 1.5 mm, each from the source (1 s; risk 6)
// The summary at the end lists every target with the measured time.
//
// What fails: a wrong result, nothing else. For every offset workload: a
// status other than Ok, an attempt other than 0, a doubtful face or a rejected edge; makeRegion not
// Ok; two runs of one operation that do not give the same result bit for bit (G14); a result point
// outside [|delta|, |delta| + 6 eps] from the source (P9: G4 and G5 with safeSide, the default); G6
// as sets (offset_oracle.h g6Sets, with the climbed centres of holes, islands and pinches); an empty
// outside offset; makeRegion at an attempt other than 0; a drawing that cannot be read
// (bird1, bird2: without them their workloads are not run; a host without the sample
// directory runs `bench rounds seconds standin`, the stand-in only, and says so). For the CAM
// workloads: a status other than Ok or an attempt other than 0, a sweep or ring that is empty where
// it cannot be, a lead answer that differs from the plain function. The checks run outside the
// timed runs.
//
// The times are reported on every host and fail nothing. Where the timing gates are on
// (CAMCLIP_TIMING_GATES: the PC of the baseline) each offset total is set against the
// baseline and a total more than 25 % above it is printed as a regression to report.
//
// Usage: bench [rounds [seconds [standin | targets | targets-standin]]]   (defaults 15 and 0)
//   standin   the offset workloads on the stand-in only, then the CAM workloads (a host without
//             the sample drawings)
//   targets   the offset workloads at 3 mm only (the rows the targets name), then the CAM
//             workloads: a short run that
//             reports every target (CTest bench_targets, under a minute)
//   targets-standin   targets on a host without the sample drawings: the stand-in outline
//             (CTest bench_targets_standin, so that it is never taken for bench_targets)

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <string>
#include <vector>

#include "../tests/unit/offset_oracle.h"
#include "camclip/boolean.h"
#include "camclip/clip.h"
#include "camclip/offset.h"
#include "camclip/query.h"
#include "camclip/sweep.h"
#include "dxfmin.h"
#include "gen.h"
#include "offset/offset_impl.h"

using namespace camclip;
using namespace camclip::test;

namespace {

const double kPi = 3.14159265358979323846;

double nowMs()
{
    return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

struct Load {
    std::string name;
    Paths       paths;
    double      toMm = 1.0;
};

// The baseline (remeasured after the speed pass
// h3): makeRegion, outside, inside and total in ms, the reference PC, `bench 1 30` run
// alone on one performance core.
struct Baseline {
    const char* name;
    double      mm;
    double      ms[4];
};
const Baseline kBaseline[] = {
    {"bird1.dxf", 0.5, {41.2, 125.5, 156.1, 322.8}},   {"bird1.dxf", 3.0, {41.1, 148.9, 182.1, 372.1}},
    {"bird1.dxf", 25.0, {38.8, 142.6, 56.7, 238.1}},   {"bird1.dxf", 76.0, {38.0, 186.3, 23.4, 247.6}},
    {"bird2.dxf", 0.5, {35.5, 73.2, 79.2, 187.8}},     {"bird2.dxf", 3.0, {36.4, 73.4, 76.2, 186.0}},
    {"bird2.dxf", 25.0, {35.0, 49.7, 59.4, 144.1}},    {"bird2.dxf", 76.0, {35.0, 79.4, 12.5, 126.8}},
    {"stand-in", 0.5, {40.4, 2472.0, 2560.3, 5072.7}}, {"stand-in", 3.0, {42.6, 1832.6, 1891.4, 3766.5}},
    {"stand-in", 25.0, {40.9, 720.8, 437.2, 1199.0}},  {"stand-in", 76.0, {39.8, 452.9, 179.1, 671.7}},
};

const Baseline* baselineOf(const std::string& name, double mm)
{
    for (const Baseline& b : kBaseline)
        if (name == b.name && mm == b.mm)
            return &b;
    return nullptr;
}

bool samePaths(const Region& a, const Region& b)
{
    const Paths pa = a.paths(), pb = b.paths();
    if (pa.size() != pb.size())
        return false;
    for (std::size_t i = 0; i < pa.size(); ++i) {
        if (pa[i].v.size() != pb[i].v.size() || pa[i].closed != pb[i].closed)
            return false;
        for (std::size_t j = 0; j < pa[i].v.size(); ++j) {
            const Vertex &u = pa[i].v[j], &w = pb[i].v[j];
            if (!(u.p.x == w.p.x && u.p.y == w.p.y && u.bulge == w.bulge))
                return false;
        }
    }
    return true;
}

// The checks of one offset result; prints what fails and returns the number of faults.
int checkOffset(const char* side, const Region& R, const offsetcheck::SourceDistance& sd, const Region& out,
                const Report& rep, double delta, bool deterministic)
{
    int faults = 0;
    auto fault = [&](const std::string& what) {
        std::printf("    FAIL %s: %s\n", side, what.c_str());
        ++faults;
    };
    if (rep.status != Status::Ok)
        fault("status " + std::to_string(static_cast<int>(rep.status)) + ", not Ok");
    if (rep.attempt != 0)
        fault("attempt " + std::to_string(rep.attempt));
    if (rep.doubtfulFaces != 0)
        fault(std::to_string(rep.doubtfulFaces) + " doubtful faces");
    if (rep.rejectedEdges != 0)
        fault(std::to_string(rep.rejectedEdges) + " rejected edges");
    if (!deterministic)
        fault("two runs gave different results (G14)");
    if (delta > 0 && out.empty())
        fault("the outside offset is empty");
    offsetcheck::P9Stats p9;
    offsetcheck::p9(out, sd, delta, rep.eps, 0.0, 6.0, p9);
    if (p9.below + p9.above > 0)
        fault("P9: " + std::to_string(p9.below + p9.above) + " result points outside [0, 6] eps beyond |delta|");
    offsetcheck::G6Stats g6;
    offsetcheck::g6Sets(R, sd, out, delta, rep.eps, true, g6);
    if (g6.violations > 0) {
        char buf[160];
        std::snprintf(buf, sizeof buf, "G6 as sets: %ld points on the wrong side, worst %.3g eps beyond at (%.17g, %.17g)",
                      g6.violations, g6.worstExcess, g6.worstPoint.x, g6.worstPoint.y);
        fault(buf);
    }
    std::printf("    %s checks: P9 %ld points, (q - |delta|) / eps in [%.3f, %.3f] of [0, 6]; G6 as sets %ld points "
                "(%ld centres), %ld on the wrong side, %ld exempt as slivers%s\n",
                side, p9.points, p9.points ? p9.worstLo : 0.0, p9.points ? p9.worstHi : 0.0, g6.points, g6.centres,
                g6.violations, g6.slivers, faults ? "" : "; correct");
    return faults;
}

// ---- The summary of every target of section 10.

struct TargetRow {
    std::string what;
    double      measuredMs;
    double      targetMs;
    std::string note;
};
std::vector<TargetRow> g_targets;
int g_faults = 0;

void target(const std::string& what, double measuredMs, double targetMs, const std::string& note = std::string())
{
    g_targets.push_back(TargetRow{what, measuredMs, targetMs, note});
}

void fault(const std::string& what)
{
    std::printf("    FAIL %s\n", what.c_str());
    ++g_faults;
}

bool clean(const Report& rep) { return rep.status == Status::Ok && rep.attempt == 0; }

// The fastest of `rounds` rounds of `reps` calls, in microseconds a call.
double bestMicros(int rounds, int reps, const std::function<void()>& f)
{
    double best = HUGE_VAL;
    for (int round = 0; round < rounds; ++round) {
        const auto t0 = std::chrono::steady_clock::now();
        for (int i = 0; i < reps; ++i)
            f();
        best = std::min(best, std::chrono::duration<double, std::micro>(std::chrono::steady_clock::now() - t0).count() /
                                  reps);
    }
    return best;
}

// ---- The offset workloads: one row (a drawing at one distance).

void offsetRow(const Load& l, double mm, int minRounds, double rowMs, bool baselineHost, int& regressions)
{
    std::size_t segs = 0;
    for (const Path& p : l.paths)
        segs += p.v.size();
    const double t = mm / l.toMm;
    double best[3] = {HUGE_VAL, HUGE_VAL, HUGE_VAL};
    detail::OffsetStats st[2];
    double stBest[2] = {HUGE_VAL, HUGE_VAL};
    Region R, out, in, R0, out0, in0;
    Report rr, ro, ri;
    bool sameR = true, sameOut = true, sameIn = true;
    const double start = nowMs();
    int k = 0;
    for (;;) {
        double t0 = nowMs();
        R = makeRegion(l.paths, FillRule::NonZero, Options(), &rr);
        best[0] = std::min(best[0], nowMs() - t0);
        t0 = nowMs();
        out = offset(R, t, OffsetOptions(), &ro);
        double dt = nowMs() - t0;
        if (dt < stBest[0]) {
            stBest[0] = dt;
            st[0] = detail::lastOffsetStats();
        }
        best[1] = std::min(best[1], dt);
        t0 = nowMs();
        in = offset(R, -t, OffsetOptions(), &ri);
        dt = nowMs() - t0;
        if (dt < stBest[1]) {
            stBest[1] = dt;
            st[1] = detail::lastOffsetStats();
        }
        best[2] = std::min(best[2], dt);
        if (k == 0) {
            R0 = R;
            out0 = out;
            in0 = in;
        } else {
            sameR = sameR && samePaths(R, R0);
            sameOut = sameOut && samePaths(out, out0);
            sameIn = sameIn && samePaths(in, in0);
        }
        ++k;
        if (k >= minRounds && nowMs() - start >= rowMs)
            break;
    }
    const double sum = best[0] + best[1] + best[2];
    std::printf("%-9s %6zu segs %5.1f mm: makeRegion %7.2f  outside %8.2f  inside %8.2f  total %8.2f ms (%d rounds)\n",
                l.name.c_str(), segs, mm, best[0], best[1], best[2], sum, k);
    if (mm == 3.0 && l.name != "stand-in") {
        target(l.name + " makeRegion + outside + inside offset at 3 mm", sum, 150.0,
               sum <= 300.0 ? "requirement 300 ms met" : "requirement 300 ms not met");
        if (l.name == "bird1.dxf")
            target("bird1.dxf makeRegion (once per drawing)", best[0], 40.0, "the estimate");
    }
    const Baseline* b = baselineOf(l.name, mm);
    if (b) {
        const double ratio = sum / b->ms[3];
        std::printf("    baseline (reference PC): %.1f / %.1f / %.1f, total %.1f ms; this run %.0f %% "
                    "of it%s\n",
                    b->ms[0], b->ms[1], b->ms[2], b->ms[3], 100.0 * ratio,
                    !baselineHost ? " (another host: reported only)"
                    : ratio > 1.25 ? "  REGRESSION TO REPORT: more than 25 % above the baseline"
                                   : "");
        if (baselineHost && ratio > 1.25)
            ++regressions;
    }
    for (int s = 0; s < 2; ++s) {
        const detail::OffsetStats& S = st[s];
        const Report& rp = s == 0 ? ro : ri;
        const Region& res = s == 0 ? out : in;
        std::printf("    %s: status %d attempt %d; raw: %d lines, %d arcs, %d joins, %d trims, %d chords, %d inverted, %d "
                    "runs (%d pieces, %lld queries), %d pieces in; %d edges, %d cycles; %lld vote queries, %lld check "
                    "queries; doubtful %d rejected %d; result %zu loops %zu segments; steps %.2f / %.2f / %.2f / %.2f ms\n",
                    s == 0 ? "outside" : "inside ", static_cast<int>(rp.status), rp.attempt, S.raw.offsetLines,
                    S.raw.offsetArcs, S.raw.joins, S.raw.trims, S.raw.vertexChords, S.raw.invertedArcs, S.raw.runChords,
                    S.raw.runPieces, S.raw.runQueries, S.raw.pieces, S.edges, S.cycles, S.voteQueries, S.checkQueries,
                    rp.doubtfulFaces, rp.rejectedEdges, res.size(), res.segmentCount(), 1e3 * S.seconds[0],
                    1e3 * S.seconds[1], 1e3 * S.seconds[2], 1e3 * S.seconds[3]);
    }
    // The checks, outside the timed runs.
    if (rr.status != Status::Ok || rr.attempt != 0 || !sameR) {
        std::printf("    FAIL makeRegion: status %d, attempt %d%s\n", static_cast<int>(rr.status), rr.attempt,
                    sameR ? "" : ", two runs gave different results (G14)");
        ++g_faults;
    }
    const offsetcheck::SourceDistance sd(R.paths());
    g_faults += checkOffset("outside", R, sd, out, ro, t, sameOut);
    g_faults += checkOffset("inside ", R, sd, in, ri, -t, sameIn);
    std::fflush(stdout);
}

// ---- The CAM workloads (synthetic; the drawings for W7 and W8).

Point pt(double x, double y)
{
    Point p;
    p.x = x;
    p.y = y;
    return p;
}

Path loopOf(const std::vector<Point>& pts, const std::vector<double>& bulges, std::int32_t id)
{
    Path p;
    p.closed = true;
    for (std::size_t i = 0; i < pts.size(); ++i) {
        Vertex v;
        v.p = pts[i];
        v.bulge = i < bulges.size() ? bulges[i] : 0.0;
        p.v.push_back(v);
    }
    return stamped(p, id);
}

Path openOf(const std::vector<Point>& pts, const std::vector<double>& bulges)
{
    Path p = loopOf(pts, bulges, 0);
    p.closed = false;
    return p;
}

// A convex polygon (counter-clockwise) with every corner rounded by a tangent arc of radius rn.
Path roundedConvex(const std::vector<Point>& v, double rn, std::int32_t id)
{
    std::vector<Point> pts;
    std::vector<double> bu;
    const std::size_t n = v.size();
    for (std::size_t i = 0; i < n; ++i) {
        const Point a = v[(i + n - 1) % n], b = v[i], c = v[(i + 1) % n];
        const double ux = b.x - a.x, uy = b.y - a.y, ul = std::hypot(ux, uy);
        const double wx = c.x - b.x, wy = c.y - b.y, wl = std::hypot(wx, wy);
        const double turn = std::atan2(ux * wy - uy * wx, ux * wx + uy * wy);   // > 0 counter-clockwise
        const double d = rn * std::tan(turn / 2.0);                                // tangent length
        pts.push_back(pt(b.x - d * ux / ul, b.y - d * uy / ul));
        bu.push_back(std::tan(turn / 4.0));
        pts.push_back(pt(b.x + d * wx / wl, b.y + d * wy / wl));
        bu.push_back(0.0);
    }
    return loopOf(pts, bu, id);
}

// The same with every corner arc given as `chords` chords (vertices on the arc): the polygonal
// tool shape of an application that flattens its inserts (about 60 edges for chords = 14).
Path roundedConvexPolygon(const std::vector<Point>& v, double rn, int chords, std::int32_t id)
{
    std::vector<Point> pts;
    const std::size_t n = v.size();
    for (std::size_t i = 0; i < n; ++i) {
        const Point a = v[(i + n - 1) % n], b = v[i], c = v[(i + 1) % n];
        const double ux = b.x - a.x, uy = b.y - a.y, ul = std::hypot(ux, uy);
        const double wx = c.x - b.x, wy = c.y - b.y, wl = std::hypot(wx, wy);
        (void)wl;
        const double turn = std::atan2(ux * wy - uy * wx, ux * wx + uy * wy);
        const double d = rn * std::tan(turn / 2.0);
        // the centre: rn to the left of the incoming side, at its tangent point
        const Point t0 = pt(b.x - d * ux / ul, b.y - d * uy / ul);
        const Point ctr = pt(t0.x - rn * uy / ul, t0.y + rn * ux / ul);
        const double a0 = std::atan2(t0.y - ctr.y, t0.x - ctr.x);
        for (int k = 0; k <= chords; ++k) {
            const double ang = a0 + turn * k / chords;
            pts.push_back(pt(ctr.x + rn * std::cos(ang), ctr.y + rn * std::sin(ang)));
        }
    }
    return loopOf(pts, {}, id);
}

// A lathe insert: a rhombus of the given included angle, its corners rounded by rn, the nose
// centre of the cutting corner at the origin, pointing down and to the left (the body up and to
// the right, clear of the finished part below the nose, not inside the work). chords > 0: the corner arcs as that many
// chords each.
Path insertTool(double includedDeg, double side, double rn, int chords = 0)
{
    const double a = includedDeg * kPi / 180.0;
    std::vector<Point> v = {pt(0, 0), pt(side * std::cos(a / 2), -side * std::sin(a / 2)), pt(2 * side * std::cos(a / 2), 0),
                            pt(side * std::cos(a / 2), side * std::sin(a / 2))};
    const double cx = rn / std::sin(a / 2), rot = 45.0 * kPi / 180.0, c = std::cos(rot), s = std::sin(rot);
    for (Point& p : v) {
        const double x = p.x - cx, y = p.y;
        p = pt(x * c - y * s, x * s + y * c);
    }
    return chords > 0 ? roundedConvexPolygon(v, rn, chords, 100) : roundedConvex(v, rn, 100);
}

Region regionOf(const Paths& loops, const char* what)
{
    Report rep;
    const Region R = makeRegion(loops, FillRule::NonZero, Options(), &rep);
    if (!clean(rep))
        fault(std::string(what) + ": makeRegion not Ok at attempt 0");
    return R;
}

void sweepWorkloads(int rounds)
{
    // The insert as lines and arcs (8 segments) and as a polygon of about 60 edges.
    const Region tools[2] = {regionOf({insertTool(80.0, 6.35, 0.4)}, "the insert"),
                             regionOf({insertTool(80.0, 6.35, 0.4, 14)}, "the polygonal insert")};
    const Region& S = tools[0];
    // A stock of 200 segments: a bar turned by earlier passes (a staircase of small steps and arcs).
    std::vector<Point> pts = {pt(-5, 0), pt(60, 0), pt(60, 25)};
    std::vector<double> bu = {0, 0, 0};
    double x = 60, y = 25;
    for (int i = 0; i < 196; ++i) {
        x -= 0.32;
        y += (i % 2) ? 0.05 : -0.05;
        pts.push_back(pt(x, y));
        bu.push_back((i % 3) == 0 ? 0.05 : 0.0);
    }
    pts.push_back(pt(-5, y));
    bu.push_back(0);
    const Region stock = regionOf({loopOf(pts, bu, 1)}, "the stock");
    // The finished part inside the stock: a shaft of radius 21 up to x = 26, a 45 degree chamfer
    // and a shoulder of radius 24. The gouge test of W3 meets the part where it matters: the line
    // move plunges past the finished radius (a gouge: area > 0), the 90 degree arc move rounds
    // over the shaft with the nose 0.1 mm above it (boxes overlapping, area 0 or a sliver).
    // Before the moves ran above a part that ended at y = 12: the boxes
    // never met and W3 timed the box test alone.
    const Region part = regionOf({loopOf({pt(0, 0), pt(50, 0), pt(50, 24), pt(29, 24), pt(26, 21), pt(0, 21)}, {}, 2)},
                                 "the part");
    const Path line = openOf({pt(30, 26), pt(12, 20.5)}, {});
    const Path arc = openOf({pt(18, 21.5), pt(8, 21.5)}, {0.4142135623730951});
    std::printf("sweep workloads: an 80 degree insert of %zu segments and its polygon of %zu, a stock of %zu "
                "segments, a part of %zu\n",
                tools[0].segmentCount(), tools[1].segmentCount(), stock.segmentCount(), part.segmentCount());
    for (int m = 0; m < 4; ++m) {
        const Region& T = tools[m / 2];
        const Path& mv = m % 2 == 0 ? line : arc;
        const std::string name = std::string(m % 2 == 0 ? "line move" : "90 degree arc move") + ", " +
                                 std::to_string(T.segmentCount()) + "-segment insert";
        Region swept, cut;
        Report r1, r2, r3;
        double ia = 0;
        const double tSweep = bestMicros(rounds, 20, [&] { swept = sweep(T, mv, Options(), &r1); });
        const double tSub = bestMicros(rounds, 20, [&] { cut = subtract(stock, swept, Options(), &r2); });
        const double tIa = bestMicros(rounds, 20, [&] { ia = intersectionArea(swept, part, Options(), &r3); });
        std::printf("    %s: sweep %.1f us (%zu segments), subtract %.1f us (%zu segments), intersectionArea %.1f us "
                    "(area %.4g mm^2)\n",
                    name.c_str(), tSweep, swept.segmentCount(), tSub, cut.segmentCount(), tIa, ia);
        if (!clean(r1) || !clean(r2) || !clean(r3) || swept.empty() || !std::isfinite(ia))
            fault("" + name + ": a sweep workload not Ok at attempt 0, or an empty sweep");
        // W3 must time the gouge test, not the box test: the boxes meet, and the plunge gouges.
        const Box bs = swept.bounds(), bp = part.bounds();
        if (bs.xmax < bp.xmin || bp.xmax < bs.xmin || bs.ymax < bp.ymin || bp.ymax < bs.ymin || (m % 2 == 0 && !(ia > 0.0)))
            fault("" + name + ": the W3 workload is degenerate (the boxes of swept and part do not meet, or the "
                  "plunge does not gouge)");
        target("W1 sweep of an insert along one move (" + name + ")", 1e-3 * tSweep, 0.030);
        target("W2 subtract(stock, swept) (" + name + ")", 1e-3 * tSub, 0.150);
        target("W3 intersectionArea(swept, part) (" + name + ")", 1e-3 * tIa, 0.100);
    }
    int notClean = 0;
    const double tFrame = bestMicros(rounds, 1, [&] {
        Region st = stock;
        for (int c = 0; c < 8; ++c) {
            Report a, b;
            const Path mv = openOf({pt(55 - 6 * c, 26), pt(52 - 6 * c, 22)}, {});
            st = subtract(st, sweep(S, mv, Options(), &a), Options(), &b);
            notClean += !clean(a) || !clean(b);
        }
    });
    std::printf("    back-plot frame of 8 cuts: %.0f us\n", tFrame);
    if (notClean)
        fault("back-plot frame: an operation not Ok at attempt 0");
    target("W4 back-plot frame of 8 cuts (budget 8 ms)", 1e-3 * tFrame, 2.0);
}

void pocketWorkloads(int rounds)
{
    // W5: a rounded rectangle 80 x 50 with three islands, 31 segments; rings from 1.5 mm by 1 mm.
    Paths loops = {genRoundedRect(pt(0, 0), 40, 25, 6)};
    loops.push_back(reversedCopy(genCircle(pt(-20, 5), 6)));
    loops.push_back(reversedCopy(genSlot(pt(10, -8), 12, 6)));
    loops.push_back(reversedCopy(genRoundedRect(pt(22, 10), 6, 5, 1.5)));
    const Region pocket = regionOf(loops, "the pocket");
    std::vector<Region> rings;
    Report rep;
    const double tLadder = bestMicros(rounds, 1, [&] { rings = offsetRings(pocket, 1.5, 1.0, 40, OffsetOptions(), &rep); });
    std::printf("pocket ladder: %zu segments in, %zu rings, %.2f ms\n", pocket.segmentCount(), rings.size(),
                1e-3 * tLadder);
    if (!clean(rep) || rings.empty())
        fault("pocket ladder: not Ok at attempt 0, or no ring");
    target("W5 pocket ladder, 40 rings from the source (" + std::to_string(rings.size()) + " before empty)",
           1e-3 * tLadder, 3.0);

    // W6: poolOffsets on a sheet of 8 parts (a plate with holes, rounded rectangles, discs, slots).
    std::vector<Region> parts;
    for (int i = 0; i < 8; ++i) {
        const Point c = pt(60.0 * (i % 4), 70.0 * (i / 4));
        Paths p;
        switch (i % 4) {
        case 0:
            p = {genRoundedRect(c, 25, 20, 4), reversedCopy(genCircle(pt(c.x - 10, c.y), 4)),
                 reversedCopy(genCircle(pt(c.x + 10, c.y), 4))};
            break;
        case 1: p = {genCircle(c, 22), reversedCopy(genSlot(c, 14, 6))}; break;
        case 2: p = {genPolygon({pt(c.x - 24, c.y - 20), pt(c.x + 24, c.y - 20), pt(c.x + 10, c.y + 22), pt(c.x - 20, c.y + 18)})}; break;
        default: p = {genSlot(c, 30, 18)}; break;
        }
        parts.push_back(regionOf(p, "a part of the sheet"));
    }
    const double R = 3.0, w = 1.5;
    int notClean = 0;
    Region pool;
    const double tPool = bestMicros(rounds, 1, [&] {
        std::vector<Region> bands;
        for (const Region& part : parts) {
            Report a, b, c;
            const Region outer = offset(part, R + w, OffsetOptions(), &a);
            const Region inner = offset(part, R, OffsetOptions(), &b);
            bands.push_back(subtract(outer, inner, Options(), &c));
            notClean += !clean(a) || !clean(b) || !clean(c);
        }
        Report u;
        pool = unite(bands, Options(), &u);
        notClean += !clean(u);
    });
    std::size_t segs = 0;
    for (const Region& p : parts)
        segs += p.segmentCount();
    std::printf("poolOffsets: 8 parts, %zu segments, result %zu loops, %.2f ms\n", segs, pool.size(), 1e-3 * tPool);
    if (notClean || pool.empty())
        fault("poolOffsets: an operation not Ok at attempt 0, or an empty pool");
    target("W6 poolOffsets on a sheet of 8 parts", 1e-3 * tPool, 5.0);
}

void drawingWorkloads(const Load* bird1, int rounds)
{
    if (!bird1) {
        target("W7 lead test on the bird1 waste region (per lead)", -1.0, 0.020, "bird1 not on this host");
        target("W8 bird1 as a pocket, 33 rings at 1.5 mm", -1.0, 1000.0, "bird1 not on this host");
        return;
    }
    const double mm = 1.0 / bird1->toMm;
    const Region R = regionOf(bird1->paths, "bird1");
    // W7: the waste region: bird1 grown by 3 mm, indexed once.
    Report rep;
    const Region waste = offset(R, 3.0 * mm, OffsetOptions(), &rep);
    if (!clean(rep))
        fault("lead test: the waste region not Ok at attempt 0");
    const double tBuild = bestMicros(1, 1, [&] { Locator l(waste); });
    const Locator loc(waste);
    Rng rng(12);
    const Box b = waste.bounds();
    std::vector<Path> arcs, lines;
    for (int i = 0; i < 500; ++i) {
        const Point p = pt(rng.uniform(b.xmin, b.xmax), rng.uniform(b.ymin, b.ymax));
        const double a = rng.uniform(0.0, 2.0 * kPi), r = 2.0 * mm;
        arcs.push_back(openOf({p, pt(p.x + r * std::cos(a), p.y + r * std::sin(a))}, {0.4142135623730951}));
        lines.push_back(openOf({p, pt(p.x - 4.0 * mm * std::sin(a), p.y + 4.0 * mm * std::cos(a))}, {}));
    }
    int disagree = 0, clear = 0;
    const double tLeads = bestMicros(rounds, 1, [&] {
        clear = 0;
        for (std::size_t i = 0; i < arcs.size(); ++i)
            clear += loc.avoids(arcs[i]) && loc.avoids(lines[i]);
    });
    for (std::size_t i = 0; i < arcs.size(); i += 25)
        disagree += loc.avoids(arcs[i]) != avoids(arcs[i], waste) || loc.avoids(lines[i]) != avoids(lines[i], waste);
    if (disagree)
        fault("lead test: the Locator differs from avoids()");
    const double perLead = tLeads / static_cast<double>(arcs.size());
    std::printf("lead test: waste region %zu segments, Locator built in %.2f ms, %zu leads (%d clear) %.2f us a lead\n",
                waste.segmentCount(), 1e-3 * tBuild, arcs.size(), clear, perLead);
    target("W7 lead test on the bird1 waste region (per lead; " + std::to_string(waste.segmentCount()) +
               " segments indexed once)",
           1e-3 * perLead, 0.020);
    // W8: bird1 as a pocket, 33 rings at 1.5 mm.
    std::vector<Region> rings;
    Report rr;
    const double tRings = bestMicros(1, 1, [&] { rings = offsetRings(R, 1.5 * mm, 1.5 * mm, 33, OffsetOptions(), &rr); });
    std::printf("bird1 ladder: %zu rings, %.0f ms\n", rings.size(), 1e-3 * tRings);
    if (!clean(rr) || rings.empty())
        fault("bird1 ladder: not Ok at attempt 0, or no ring");
    target("W8 bird1 as a pocket, " + std::to_string(rings.size()) + " rings at 1.5 mm (risk 6)", 1e-3 * tRings,
           1000.0);
}

} // namespace

int main(int argc, char** argv)
{
    const int minRounds = std::max(1, argc > 1 ? std::atoi(argv[1]) : 15);
    const double rowMs = 1000.0 * (argc > 2 ? std::atof(argv[2]) : 0.0);
    const std::string mode = argc > 3 ? argv[3] : "";
    const bool standinOnly = mode == "standin" || mode == "targets-standin";
    const bool targetsOnly = mode == "targets" || mode == "targets-standin";
    std::vector<Load> loads;
    int regressions = 0;
    if (standinOnly)
        std::printf("bench: the stand-in only (no sample drawings on this host); bird1 and bird2 are not run "
                    "here\n");
    for (const char* file : {"bird1.dxf", "bird2.dxf"}) {
        if (standinOnly)
            break;
        const std::string path = std::string(sampleDir()) + "/" + file;
        DxfDrawing d;
        std::string error;
        if (!readDxf(path, d, &error)) {
            std::printf("    FAIL %s: not read (%s); an offset workload\n", file, error.c_str());
            ++g_faults;
            continue;
        }
        Load l;
        l.name = file;
        l.toMm = d.toMm;
        for (const DxfContour& c : d.contours)
            if (c.path.closed)
                l.paths.push_back(c.path);
        loads.push_back(l);
    }
    if (!targetsOnly || loads.empty()) {
        Load l;
        l.name = "stand-in";
        l.toMm = 1.0;
        l.paths.push_back(genDigitisedOutline(5, 18688));
        loads.push_back(l);
    }
    const bool baselineHost = timingGates();
    for (const Load& l : loads)
        for (double mm : {0.5, 3.0, 25.0, 76.0})
            if (!targetsOnly || mm == 3.0)
                offsetRow(l, mm, minRounds, rowMs, baselineHost, regressions);

    const int rounds = std::max(3, std::min(minRounds, 10));
    sweepWorkloads(rounds);
    pocketWorkloads(rounds);
    const Load* bird1 = nullptr;
    for (const Load& l : loads)
        if (l.name == "bird1.dxf")
            bird1 = &l;
    drawingWorkloads(bird1, rounds);

    std::printf("\nThe timing targets (Release, this host; speed is not a gate)\n");
    std::printf("%-100s %12s %12s  %s\n", "workload", "measured ms", "target ms", "");
    for (const TargetRow& t : g_targets) {
        if (t.measuredMs < 0) {
            std::printf("%-100s %12s %12.3f  not run: %s\n", t.what.c_str(), "-", t.targetMs, t.note.c_str());
            continue;
        }
        std::printf("%-100s %12.3f %12.3f  %s (%.1f times the target)%s%s\n", t.what.c_str(), t.measuredMs, t.targetMs,
                    t.measuredMs <= t.targetMs ? "met" : "not met", t.measuredMs / t.targetMs, t.note.empty() ? "" : "; ",
                    t.note.c_str());
    }
    std::printf("bench: %d wrong results; times reported%s", g_faults,
                baselineHost ? " against the offset baseline" : " only (not the host of the baseline)");
    if (baselineHost)
        std::printf(", %d more than 25 %% above it (a regression to report, not a failure)", regressions);
    std::printf("\n");
    return g_faults > 0 ? 1 : 0;
}
