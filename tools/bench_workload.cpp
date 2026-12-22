// CamClip v1. SPDX-License-Identifier: MIT
//
// bench_workload: the public benchmark workload (tests/support/workload.h), timed. Every input is
// generated from a seed; nothing is read from outside the repository, so that the table can be
// reproduced from a clean clone on any host.
//
// The workloads:
//   sweep move      a round tool (a disc of r 3, two half arcs) and a polygonal insert (16 lines)
//                   along one line move (2 and 50 mm) and one arc move (radius 5: 20 and 270
//                   degrees; radius 50: 5 and 180 degrees)
//   sweep path      the round tool along toolpaths of 10, 100 and 1,000 moves, the insert along
//                   10 and 100 (both along 10 to 10,000 with --full), contour-parallel, zigzag and
//                   trochoidal (lines and arcs)
//   stock-swept     subtract(stock, sweep of the round tool along a toolpath of 10, 100 and 1,000
//                   moves of each pattern; so are the next three)
//   unite moves     unite() of the sweeps of the single moves of a toolpath (to 100 moves; 1,000
//                   with --full)
//   intersectArea   intersectionArea(swept, part); overlaps(swept, part, 1 mm^2). The sweep of
//                   the trochoidal path of 10 moves does not reach the part: its two rows time
//                   the early exit for operands that do not meet (about 2 us), not a boolean
//   backplot        the stock cut by the sweep of each move in turn (sweep and subtract; 10 and
//                   100 moves)
//   drawing         a dense drawing of many small arcs (2,000 and 16,000 outline vertices and
//                   about 80 holes): makeRegion, and its outside and inside offsets at 3 mm
//   joins           the offsets at +-3 mm of the drawing (2,000) and of a polygon of 500 sharp
//                   corners with round, miter and square joins
//   ladder          offsetRings: a pocket with three islands (1.5 mm, then every 1 mm, up to 40
//                   rings) and the drawing (2,000; 1.5 mm, every 1.5 mm, up to 20 rings)
//   pencil          makeRegion of a closed pencil of n lines meeting within eps (50, 200; 1,000
//                   with --full)
//
// Each workload is run k times (--k, default 5; a run under 20 ms is repeated inside its timing
// until it lasts 20 ms, and the time of one call is reported; a workload stops after --max-seconds
// of runs, default 60, with at least one run). It prints one table: workload, size, runs, median and
// min in ms, segments in and out, status, and a digest of the result (FNV-1a of the bits of every
// output path or number, every field of every vertex's tag, and every field of every Report that
// one call of the workload received: two builds that give the same digest gave the same result,
// bit for bit, on the same host). Each row is also printed as one machine-readable line
//   BENCHCSV,<build>,<workload>,<size>,<runs>,<median ms>,<min ms>,<segs in>,<segs out>,<status>,<digest>
// and written to the file of --csv (with a header line). tools/bench_compare.py compares two
// builds from these lines.
//
// It never fails on time. It fails (exit 1) on a wrong result: a status other than Ok or
// Repaired, or an area check, each outside the timed runs:
//   - a sweep of the round tool along one move: the closed form (2 r L + pi r^2 along a line;
//     2 |theta| R r + pi r^2 along an arc of radius R > r whose end discs do not meet), and of the
//     convex insert along a line (A + L w, w its width across the move), within 8 eps times the
//     perimeter (the bound of the library's own tests, from G3: every boundary point within 4 eps);
//     along an arc: between the tool's area and that of the band of its circumradius;
//   - stock-swept: area(stock - W) = area(stock) - intersectionArea(stock, W) within 8 eps times the
//     two perimeters; unite moves: the area of the union of the sweeps of the moves equals that of
//     the sweep of the whole path (the Minkowski sum distributes over the union) within 8 eps times
//     the two perimeters; intersectArea: area(W) - area(W - part) within the same bound, and
//     overlaps() equal to intersectionArea > 1; backplot: the final stock against stock - W;
//   - the offsets: the outside larger than the region, the inside smaller and not empty; joins:
//     miter and square contain the round result when growing (area not smaller beyond the bound)
//     and lie inside it when shrinking; the ladder: every ring smaller than the one before it; the
//     pencil: a region that is not empty.
//
// Usage: bench_workload [--k N] [--max-seconds S] [--only a,b,...] [--moves n,...] [--quick] [--full]
//                       [--csv FILE]
//   --only   only the workloads whose name contains one of the given strings
//   --moves  the toolpath sizes of every workload that has them, instead of the defaults
//   --quick  a smoke run of a few seconds (k = 1, small sizes: toolpaths of 10 moves, a drawing of
//            300 vertices, the pencil of 50): the test t_workload
//   --full   the toolpaths of 10,000 moves (both tools), the insert along 1,000, unite moves of
//            1,000 and the closed pencil of 1,000 lines as well: many hours on one core
// The build is named by CAMCLIP_BENCH_BUILD at compile time ("current"; the reference build of an
// A/B run, bench_workload_ref, says "ref").

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <string>
#include <vector>

#include "camclip/boolean.h"
#include "camclip/measure.h"
#include "camclip/offset.h"
#include "camclip/sweep.h"
#include "camclip/version.h"
#include "workload.h"

#ifndef CAMCLIP_BENCH_BUILD
#define CAMCLIP_BENCH_BUILD "current"
#endif

using namespace camclip;
using namespace camclip::test;
namespace wl = camclip::test::workload;

namespace {

const double kPi = 3.14159265358979323846;

double nowMs()
{
    return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

// ---- Settings.

struct Settings {
    int         k = 5;
    double      maxSeconds = 60.0;
    bool        quick = false;
    bool        full = false;
    std::vector<std::string> only;
    std::vector<int> moves;
    std::string csv;
};
Settings g_set;

bool selected(const std::string& name)
{
    if (g_set.only.empty())
        return true;
    for (const std::string& s : g_set.only)
        if (name.find(s) != std::string::npos)
            return true;
    return false;
}

// ---- The digest of a result.

struct Digest {
    std::uint64_t h = 1469598103934665603ULL;
    void bytes(const void* p, std::size_t n)
    {
        const unsigned char* c = static_cast<const unsigned char*>(p);
        for (std::size_t i = 0; i < n; ++i) {
            h ^= c[i];
            h *= 1099511628211ULL;
        }
    }
    void num(double d)
    {
        std::uint64_t u;
        std::memcpy(&u, &d, sizeof u);
        bytes(&u, sizeof u);
    }
    void count(std::size_t n)
    {
        const std::uint64_t u = n;
        bytes(&u, sizeof u);
    }
    void paths(const Paths& ps)
    {
        count(ps.size());
        for (const Path& p : ps) {
            count(p.v.size());
            count(p.closed ? 1 : 0);
            for (const Vertex& v : p.v) {
                num(v.p.x);
                num(v.p.y);
                num(v.bulge);
                tag(v.tag);
            }
        }
    }
    void tag(const Tag& t)
    {
        integer(t.path);
        integer(t.seg);
        integer(t.user);
        integer(static_cast<std::int64_t>(t.kind));
        integer(t.flags);
        integer(t.reserved);
    }
    void integer(std::int64_t n) { bytes(&n, sizeof n); }
    void report(const Report& r)
    {
        integer(static_cast<std::int64_t>(r.status));
        num(r.eps);
        num(r.bias);
        integer(r.attempt);
        num(r.maxWeld);
        for (const int n : {r.chordedArcs, r.chordEdges, r.fanTies, r.kernelResiduals, r.droppedSlivers, r.bypassedContours,
                            r.doubtfulFaces, r.rejectedEdges})
            integer(n);
    }
    void region(const Region& r) { paths(r.paths()); }
};

// Every Report a workload receives (Worst::add), folded into its row's digest by emit().
Digest g_reports;

// ---- Status.

struct Worst {
    Status status = Status::Ok;
    int    attempt = 0;
    double eps = 0.0;
    void add(const Report& r)
    {
        g_reports.report(r);
        if (static_cast<int>(r.status) > static_cast<int>(status))
            status = r.status;
        attempt = std::max(attempt, r.attempt);
        eps = std::max(eps, r.eps);
    }
    bool good() const { return status == Status::Ok || status == Status::Repaired; }
    std::string text() const
    {
        static const char* names[] = {"Ok", "Repaired", "Fallback", "InvalidInput"};
        std::string s = names[static_cast<int>(status)];
        if (attempt > 0)
            s += "/a" + std::to_string(attempt);
        return s;
    }
};

// ---- Rows.

struct Row {
    std::string   name;
    long          size = 0;
    int           runs = 0;
    double        medianMs = 0.0, minMs = 0.0;
    std::size_t   segsIn = 0, segsOut = 0;
    std::string   status;
    std::uint64_t digest = 0;
    std::string   fault;
};
std::vector<Row> g_rows;
int g_faults = 0;
FILE* g_csv = nullptr;

std::string hex(std::uint64_t u)
{
    char b[20];
    std::snprintf(b, sizeof b, "%016llx", static_cast<unsigned long long>(u));
    return b;
}

void emit(Row& r)
{
    Digest d;
    d.integer(static_cast<std::int64_t>(r.digest));
    d.integer(static_cast<std::int64_t>(g_reports.h));
    r.digest = d.h;
    g_reports = Digest();
    char line[512];
    std::snprintf(line, sizeof line, "%s,%s,%ld,%d,%.6f,%.6f,%zu,%zu,%s,%s", CAMCLIP_BENCH_BUILD, r.name.c_str(),
                  r.size, r.runs, r.medianMs, r.minMs, r.segsIn, r.segsOut, r.status.c_str(), hex(r.digest).c_str());
    std::printf("BENCHCSV,%s\n", line);
    std::printf("%-44s %7ld %4d %12.4f %12.4f %8zu %8zu  %-9s %s%s%s\n", r.name.c_str(), r.size, r.runs, r.medianMs,
                r.minMs, r.segsIn, r.segsOut, r.status.c_str(), hex(r.digest).c_str(), r.fault.empty() ? "" : "  FAIL ",
                r.fault.c_str());
    std::fflush(stdout);
    if (g_csv) {
        std::fprintf(g_csv, "%s\n", line);
        std::fflush(g_csv);
    }
    if (!r.fault.empty())
        ++g_faults;
    g_rows.push_back(r);
}

// Times f: the median and the min of the runs (ms a call).
void timeIt(Row& row, const std::function<void()>& f)
{
    const int k = std::max(1, g_set.k);
    double t0 = nowMs();
    f();
    const double first = nowMs() - t0;
    // The Reports of one call: the number of timed calls depends on the time, the digest must not.
    const Digest reports = g_reports;
    std::vector<double> runs;
    double spent = first;
    int inner = 1;
    if (first >= 100.0)
        runs.push_back(first);   // a slow workload: the first run counts (no warm-up needed)
    else if (first < 20.0)
        inner = static_cast<int>(std::min(100000.0, std::ceil(20.0 / std::max(first, 1e-4))));
    while (static_cast<int>(runs.size()) < k && (runs.empty() || spent < 1000.0 * g_set.maxSeconds)) {
        t0 = nowMs();
        for (int i = 0; i < inner; ++i)
            f();
        const double dt = nowMs() - t0;
        spent += dt;
        runs.push_back(dt / inner);
    }
    g_reports = reports;
    std::sort(runs.begin(), runs.end());
    const std::size_t n = runs.size();
    row.runs = static_cast<int>(n);
    row.minMs = runs.front();
    row.medianMs = n % 2 ? runs[n / 2] : 0.5 * (runs[n / 2 - 1] + runs[n / 2]);
}

// ---- Measures for the checks.

double perimeter(const Region& r)
{
    double s = 0.0;
    for (const Path& p : r.paths())
        s += length(p);
    return s;
}

// |got - want| within 8 eps times the perimeter; returns "" or the fault.
std::string areaCheck(const char* what, double got, double want, double eps, double perim)
{
    const double bound = 8.0 * eps * perim;
    if (std::isfinite(got) && std::fabs(got - want) <= bound)
        return "";
    char b[256];
    std::snprintf(b, sizeof b, "%s: area %.17g, expected %.17g (bound %.3g)", what, got, want, bound);
    return b;
}

void addFault(Row& r, const std::string& f)
{
    if (f.empty())
        return;
    r.fault += (r.fault.empty() ? "" : "; ") + f;
}

Region regionOf(const Paths& loops)
{
    Report rep;
    const Region R = makeRegion(loops, FillRule::NonZero, Options(), &rep);
    if (!(rep.status == Status::Ok || rep.status == Status::Repaired)) {
        std::printf("FAIL: an input region is not Ok\n");
        ++g_faults;
    }
    return R;
}

std::size_t segsOf(const Paths& ps)
{
    std::size_t n = 0;
    for (const Path& p : ps)
        n += p.segmentCount();
    return n;
}

// ---- The tools.

struct Tool {
    const char* name;
    Region      shape;
    double      r;          // round: the radius; insert: the circumradius about the origin
    bool        round;
    Path        loop;
};

std::vector<Tool> tools()
{
    std::vector<Tool> t(2);
    t[0].name = "round";
    t[0].loop = wl::roundTool(3.0);
    t[0].r = 3.0;
    t[0].round = true;
    t[1].name = "insert";
    t[1].loop = wl::polygonTool(6.0, 0.4, 6);
    t[1].round = false;
    t[1].r = 0.0;
    for (const Vertex& v : t[1].loop.v)
        t[1].r = std::max(t[1].r, std::hypot(v.p.x, v.p.y));
    for (Tool& x : t)
        x.shape = regionOf({x.loop});
    return t;
}

// The width of a convex polygon across the direction (dx, dy) (unit).
double widthAcross(const Path& loop, double dx, double dy)
{
    double lo = HUGE_VAL, hi = -HUGE_VAL;
    for (const Vertex& v : loop.v) {
        const double s = -dy * v.p.x + dx * v.p.y;
        lo = std::min(lo, s);
        hi = std::max(hi, s);
    }
    return hi - lo;
}

// ---- Sweeps of one move.

void sweepMoves(const std::vector<Tool>& T)
{
    struct Move {
        const char* name;
        bool        arc;
        double      len, radius, sweep;
    };
    const Move moves[] = {{"line 2mm", false, 2.0, 0, 0},          {"line 50mm", false, 50.0, 0, 0},
                          {"arc R5 20deg", true, 0, 5.0, 20.0},    {"arc R5 270deg", true, 0, 5.0, 270.0},
                          {"arc R50 5deg", true, 0, 50.0, 5.0},    {"arc R50 180deg", true, 0, 50.0, 180.0}};
    for (const Tool& tool : T)
        for (const Move& m : moves) {
            Row row;
            row.name = std::string("sweep move ") + tool.name + " " + m.name;
            if (!selected(row.name))
                continue;
            const double theta = m.sweep * kPi / 180.0;
            const Path mv = m.arc ? wl::arcMove(m.radius, theta, 0.3) : wl::lineMove(m.len, 0.3);
            Region out;
            Report rep;
            timeIt(row, [&] { out = sweep(tool.shape, mv, Options(), &rep); });
            row.size = 1;
            row.segsIn = tool.shape.segmentCount() + 1;
            row.segsOut = out.segmentCount();
            Worst w;
            w.add(rep);
            row.status = w.text();
            if (!w.good())
                addFault(row, "status " + w.text());
            Digest d;
            d.region(out);
            row.digest = d.h;
            const double a = out.area(), P = perimeter(out);
            const double r = tool.r;
            if (!m.arc) {
                const double want = tool.round ? 2.0 * r * m.len + kPi * r * r
                                               : tool.shape.area() + m.len * widthAcross(tool.loop, std::cos(0.3), std::sin(0.3));
                addFault(row, areaCheck("closed form", a, want, rep.eps, P));
            } else if (tool.round) {
                addFault(row, areaCheck("closed form", a, 2.0 * theta * m.radius * r + kPi * r * r, rep.eps, P));
            } else {
                const double inner = std::max(0.0, m.radius - r);
                const double band = 0.5 * theta * ((m.radius + r) * (m.radius + r) - inner * inner) + kPi * r * r;
                const double tol = 8.0 * rep.eps * P;
                if (!(a >= tool.shape.area() - tol && a <= band + tol))
                    addFault(row, "area " + std::to_string(a) + " outside [tool area, band of the circumradius]");
            }
            emit(row);
        }
}

// ---- Sweeps of toolpaths, and what follows them.

// The toolpath sizes of a tool: --moves, or 10 (quick); 10 to 1,000 for the round tool and 10
// and 100 for the insert; 10 to 10,000 for both with --full.
std::vector<int> pathSizes(bool round)
{
    if (!g_set.moves.empty())
        return g_set.moves;
    if (g_set.quick)
        return {10};
    if (g_set.full)
        return {10, 100, 1000, 10000};
    if (round)
        return {10, 100, 1000};
    return {10, 100};
}

const wl::Pattern kPatterns[] = {wl::Pattern::ContourParallel, wl::Pattern::Zigzag, wl::Pattern::Trochoidal};

std::uint64_t seedOf(wl::Pattern p, int n) { return 1000u + 10u * static_cast<std::uint64_t>(p) + static_cast<std::uint64_t>(n); }

void sweepPaths(const std::vector<Tool>& T)
{
    for (const Tool& tool : T)
        for (wl::Pattern pat : kPatterns)
            for (int n : pathSizes(tool.round)) {
                Row row;
                row.name = std::string("sweep path ") + tool.name + " " + wl::patternName(pat);
                if (!selected(row.name))
                    continue;
                const Path path = wl::toolpath(pat, n, seedOf(pat, n));
                Region out;
                Report rep;
                timeIt(row, [&] { out = sweep(tool.shape, path, Options(), &rep); });
                row.size = n;
                row.segsIn = tool.shape.segmentCount() + path.segmentCount();
                row.segsOut = out.segmentCount();
                Worst w;
                w.add(rep);
                row.status = w.text();
                if (!w.good())
                    addFault(row, "status " + w.text());
                if (out.area() < tool.shape.area())
                    addFault(row, "swept area smaller than the tool");
                Digest d;
                d.region(out);
                row.digest = d.h;
                emit(row);
            }
}

void afterSweep(const Tool& round)
{
    const Region stockR = regionOf({wl::stock(200)});
    const Region partR = regionOf(wl::part(77));
    std::vector<int> sizes = g_set.quick ? std::vector<int>{10} : std::vector<int>{10, 100, 1000};
    if (!g_set.moves.empty())
        sizes = g_set.moves;
    for (wl::Pattern pat : kPatterns)
        for (int n : sizes) {
            const std::string tag = std::string(wl::patternName(pat));
            const Path path = wl::toolpath(pat, n, seedOf(pat, n));
            Report rw;
            const Region W = sweep(round.shape, path, Options(), &rw);
            const double pW = perimeter(W), pS = perimeter(stockR), pP = perimeter(partR);
            // stock - swept
            {
                Row row;
                row.name = "stock-swept " + tag;
                if (selected(row.name)) {
                    Region out;
                    Report rep;
                    timeIt(row, [&] { out = subtract(stockR, W, Options(), &rep); });
                    row.size = n;
                    row.segsIn = stockR.segmentCount() + W.segmentCount();
                    row.segsOut = out.segmentCount();
                    Worst w;
                    w.add(rep);
                    w.add(rw);
                    row.status = w.text();
                    if (!w.good())
                        addFault(row, "status " + w.text());
                    Report ri;
                    const double ia = intersectionArea(stockR, W, Options(), &ri);
                    w.add(ri);
                    addFault(row, areaCheck("stock - intersectionArea", out.area(), stockR.area() - ia, w.eps, pS + pW));
                    Digest d;
                    d.region(out);
                    row.digest = d.h;
                    emit(row);
                }
            }
            // unite the sweeps of the moves
            {
                Row row;
                row.name = "unite moves " + tag;
                if (selected(row.name) && (n <= 100 || g_set.full || !g_set.moves.empty())) {
                    std::vector<Region> parts;
                    Worst w;
                    for (const Path& m : wl::movesOf(path)) {
                        Report r;
                        parts.push_back(sweep(round.shape, m, Options(), &r));
                        w.add(r);
                    }
                    Region out;
                    Report rep;
                    timeIt(row, [&] { out = unite(parts, Options(), &rep); });
                    row.size = n;
                    for (const Region& p : parts)
                        row.segsIn += p.segmentCount();
                    row.segsOut = out.segmentCount();
                    w.add(rep);
                    w.add(rw);
                    row.status = w.text();
                    if (!w.good())
                        addFault(row, "status " + w.text());
                    addFault(row, areaCheck("against the sweep of the path", out.area(), W.area(), w.eps,
                                            perimeter(out) + pW));
                    Digest d;
                    d.region(out);
                    row.digest = d.h;
                    emit(row);
                }
            }
            // intersectionArea and overlaps
            {
                Row row;
                row.name = "intersectArea " + tag;
                Row row2;
                row2.name = "overlaps " + tag;
                if (selected(row.name) || selected(row2.name)) {
                    double ia = 0.0;
                    bool ov = false;
                    Report rep, rep2;
                    timeIt(row, [&] { ia = intersectionArea(W, partR, Options(), &rep); });
                    timeIt(row2, [&] { ov = overlaps(W, partR, 1.0, Options(), &rep2); });
                    Report rs;
                    const Region rest = subtract(W, partR, Options(), &rs);
                    for (Row* r : {&row, &row2}) {
                        r->size = n;
                        r->segsIn = W.segmentCount() + partR.segmentCount();
                        Worst w;
                        w.add(r == &row ? rep : rep2);
                        w.add(rw);
                        r->status = w.text();
                        if (!w.good())
                            addFault(*r, "status " + w.text());
                    }
                    Worst w;
                    w.add(rep);
                    w.add(rs);
                    addFault(row, areaCheck("area(W) - area(W - part)", ia, W.area() - rest.area(), w.eps, pW + pP));
                    if (ov != (ia > 1.0))
                        addFault(row2, "overlaps() differs from intersectionArea > 1");
                    Digest d;
                    d.num(ia);
                    row.digest = d.h;
                    Digest d2;
                    d2.count(ov ? 1 : 0);
                    row2.digest = d2.h;
                    if (selected(row.name))
                        emit(row);
                    if (selected(row2.name))
                        emit(row2);
                }
            }
            // backplot: the stock cut by each move in turn
            if (n <= 100) {
                Row row;
                row.name = "backplot " + tag;
                if (selected(row.name)) {
                    const Paths moves = wl::movesOf(path);
                    Region out;
                    Worst w;
                    timeIt(row, [&] {
                        Worst ww;
                        Region st = stockR;
                        for (const Path& m : moves) {
                            Report a, b;
                            st = subtract(st, sweep(round.shape, m, Options(), &a), Options(), &b);
                            ww.add(a);
                            ww.add(b);
                        }
                        out = st;
                        w = ww;
                    });
                    row.size = n;
                    row.segsIn = stockR.segmentCount() + static_cast<std::size_t>(n);
                    row.segsOut = out.segmentCount();
                    row.status = w.text();
                    if (!w.good())
                        addFault(row, "status " + w.text());
                    Report rr;
                    const Region ref = subtract(stockR, W, Options(), &rr);
                    w.add(rr);
                    // Each of the n cuts moves the boundary by at most its bound; the result is set
                    // against stock - W with the perimeters of every cut.
                    addFault(row, areaCheck("against stock - W", out.area(), ref.area(), w.eps,
                                            static_cast<double>(n) * (pS + pW) + perimeter(out)));
                    Digest d;
                    d.region(out);
                    row.digest = d.h;
                    emit(row);
                }
            }
        }
}

// ---- The drawing, the joins and the ladder.

void drawing()
{
    std::vector<int> sizes = g_set.quick ? std::vector<int>{500} : std::vector<int>{2000, 16000};
    for (int n : sizes) {
        const Paths loops = wl::denseDrawing(5, n);
        const std::string names[3] = {"drawing makeRegion", "drawing offset +3", "drawing offset -3"};
        if (!selected(names[0]) && !selected(names[1]) && !selected(names[2]))
            continue;
        Region R;
        Report rr;
        {
            Row row;
            row.name = names[0];
            timeIt(row, [&] { R = makeRegion(loops, FillRule::NonZero, Options(), &rr); });
            row.size = n;
            row.segsIn = segsOf(loops);
            row.segsOut = R.segmentCount();
            Worst w;
            w.add(rr);
            row.status = w.text();
            if (!w.good())
                addFault(row, "status " + w.text());
            if (R.size() != loops.size())
                addFault(row, "the region does not have one loop for each input loop");
            Digest d;
            d.region(R);
            row.digest = d.h;
            if (selected(row.name))
                emit(row);
        }
        for (int s = 0; s < 2; ++s) {
            Row row;
            row.name = names[1 + s];
            if (!selected(row.name))
                continue;
            const double delta = s == 0 ? 3.0 : -3.0;
            Region out;
            Report rep;
            timeIt(row, [&] { out = offset(R, delta, OffsetOptions(), &rep); });
            row.size = n;
            row.segsIn = R.segmentCount();
            row.segsOut = out.segmentCount();
            Worst w;
            w.add(rep);
            row.status = w.text();
            if (!w.good())
                addFault(row, "status " + w.text());
            if (out.empty() || (s == 0 ? !(out.area() > R.area()) : !(out.area() < R.area())))
                addFault(row, "the offset is empty, or its area is not on the side of delta");
            Digest d;
            d.region(out);
            row.digest = d.h;
            emit(row);
        }
    }
}

void joins()
{
    struct Input {
        const char* name;
        Paths       loops;
    };
    const Input inputs[] = {{"drawing", wl::denseDrawing(5, g_set.quick ? 300 : 2000)},
                            {"polygon", {wl::polygonPart(31, g_set.quick ? 100 : 500)}}};
    const JoinType types[3] = {JoinType::Round, JoinType::Miter, JoinType::Square};
    const char* typeNames[3] = {"round", "miter", "square"};
    for (const Input& in : inputs) {
        bool any = false;
        for (int s = 0; s < 2; ++s)
            for (int j = 0; j < 3; ++j)
                any = any || selected(std::string("joins ") + in.name + " " + typeNames[j] + (s == 0 ? " +3" : " -3"));
        if (!any)
            continue;
        const Region R = regionOf(in.loops);
        for (int s = 0; s < 2; ++s) {
            const double delta = s == 0 ? 3.0 : -3.0;
            double roundArea = 0.0, roundPerim = 0.0;
            for (int j = 0; j < 3; ++j) {
                Row row;
                row.name = std::string("joins ") + in.name + " " + typeNames[j] + (s == 0 ? " +3" : " -3");
                OffsetOptions oo;
                oo.join = types[j];
                Region out;
                Report rep;
                timeIt(row, [&] { out = offset(R, delta, oo, &rep); });
                row.size = static_cast<long>(R.segmentCount());
                row.segsIn = R.segmentCount();
                row.segsOut = out.segmentCount();
                Worst w;
                w.add(rep);
                row.status = w.text();
                if (!w.good())
                    addFault(row, "status " + w.text());
                if (out.empty())
                    addFault(row, "empty offset");
                const double a = out.area(), P = perimeter(out);
                if (j == 0) {
                    roundArea = a;
                    roundPerim = P;
                } else {
                    // Every corner contains the round one: growing, the result contains the round
                    // result; shrinking (the complement grown), it lies inside it.
                    const double tol = 8.0 * rep.eps * (P + roundPerim);
                    if (s == 0 ? a < roundArea - tol : a > roundArea + tol)
                        addFault(row, "area on the wrong side of the round join's");
                }
                Digest d;
                d.region(out);
                row.digest = d.h;
                if (selected(row.name))
                    emit(row);
            }
        }
    }
}

void ladder()
{
    struct Input {
        const char* name;
        Paths       loops;
        double      first, step;
        int         count;
    };
    std::vector<Input> inputs = {{"ladder pocket", wl::pocket(), 1.5, 1.0, 40}};
    inputs.push_back({"ladder drawing", wl::denseDrawing(5, g_set.quick ? 300 : 2000), 1.5, 1.5, g_set.quick ? 2 : 20});
    for (const Input& in : inputs) {
        Row row;
        row.name = in.name;
        if (!selected(row.name))
            continue;
        const Region R = regionOf(in.loops);
        std::vector<Region> rings;
        Report rep;
        timeIt(row, [&] { rings = offsetRings(R, in.first, in.step, in.count, OffsetOptions(), &rep); });
        row.size = static_cast<long>(rings.size());
        row.segsIn = R.segmentCount();
        Worst w;
        w.add(rep);
        row.status = w.text();
        if (!w.good())
            addFault(row, "status " + w.text());
        if (rings.empty())
            addFault(row, "no ring");
        Digest d;
        double prev = R.area();
        for (const Region& g : rings) {
            row.segsOut += g.segmentCount();
            d.region(g);
            if (!(g.area() < prev))
                addFault(row, "a ring not smaller than the one before it");
            prev = g.area();
        }
        row.digest = d.h;
        emit(row);
    }
}

void pencils()
{
    std::vector<int> sizes = g_set.quick ? std::vector<int>{50} : std::vector<int>{50, 200};
    if (g_set.full)
        sizes.push_back(1000);
    const double gap = wl::pencilGap();
    for (int n : sizes) {
        Row row;
        row.name = "pencil closed";
        if (!selected(row.name))
            continue;
        const Path p = wl::closedPencil(n, gap);
        Region out;
        Report rep;
        timeIt(row, [&] { out = makeRegion(Paths{p}, FillRule::NonZero, Options(), &rep); });
        row.size = n;
        row.segsIn = p.segmentCount();
        row.segsOut = out.segmentCount();
        Worst w;
        w.add(rep);
        row.status = w.text();
        if (!w.good())
            addFault(row, "status " + w.text());
        if (out.empty())
            addFault(row, "empty region");
        Digest d;
        d.region(out);
        row.digest = d.h;
        emit(row);
    }
}

std::vector<std::string> split(const std::string& s)
{
    std::vector<std::string> out;
    std::size_t a = 0;
    while (a <= s.size()) {
        const std::size_t b = s.find(',', a);
        const std::string part = s.substr(a, b == std::string::npos ? std::string::npos : b - a);
        if (!part.empty())
            out.push_back(part);
        if (b == std::string::npos)
            break;
        a = b + 1;
    }
    return out;
}

} // namespace

int main(int argc, char** argv)
{
    for (int i = 1; i < argc; ++i) {
        const std::string a = argv[i];
        const bool hasValue = i + 1 < argc;
        if (a == "--k" && hasValue)
            g_set.k = std::max(1, std::atoi(argv[++i]));
        else if (a == "--max-seconds" && hasValue)
            g_set.maxSeconds = std::atof(argv[++i]);
        else if (a == "--only" && hasValue)
            g_set.only = split(argv[++i]);
        else if (a == "--moves" && hasValue) {
            for (const std::string& m : split(argv[++i]))
                g_set.moves.push_back(std::max(1, std::atoi(m.c_str())));
        } else if (a == "--csv" && hasValue)
            g_set.csv = argv[++i];
        else if (a == "--quick")
            g_set.quick = true;
        else if (a == "--full")
            g_set.full = true;
        else {
            std::fprintf(stderr,
                         "usage: bench_workload [--k N] [--max-seconds S] [--only a,b,...] [--moves n,...] [--quick] "
                         "[--full] [--csv FILE]\n");
            return 2;
        }
    }
    if (g_set.quick)
        g_set.k = 1;
    if (!g_set.csv.empty()) {
        g_csv = std::fopen(g_set.csv.c_str(), "w");
        if (!g_csv) {
            std::fprintf(stderr, "bench_workload: cannot write %s\n", g_set.csv.c_str());
            return 2;
        }
        std::fprintf(g_csv, "build,workload,size,runs,median_ms,min_ms,segs_in,segs_out,status,digest\n");
    }
    std::printf("bench_workload: build %s, CamClip %s, k %d, at most %.0f s a workload%s%s\n", CAMCLIP_BENCH_BUILD,
                versionString(), g_set.k, g_set.maxSeconds, g_set.quick ? ", quick" : "",
                g_set.full ? ", full" : "");
    std::printf("%-44s %7s %4s %12s %12s %8s %8s  %-9s %s\n", "workload", "size", "runs", "median ms", "min ms",
                "segs in", "segs out", "status", "digest");
    const double t0 = nowMs();
    const std::vector<Tool> T = tools();
    sweepMoves(T);
    sweepPaths(T);
    afterSweep(T[0]);
    drawing();
    joins();
    ladder();
    pencils();
    std::printf("bench_workload: %zu workloads, %d wrong results, %.1f s\n", g_rows.size(), g_faults,
                1e-3 * (nowMs() - t0));
    if (g_csv)
        std::fclose(g_csv);
    return g_faults > 0 ? 1 : 0;
}
