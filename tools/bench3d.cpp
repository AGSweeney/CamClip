// CamClip 1.1. SPDX-License-Identifier: MIT
//
// bench3d: the 3D geometry over increasing segment, turn and slab counts (docs/geometry3d.md
// section 5.6). Generated inputs only, each with a closed form, so it runs the same on every
// host; it fails on a wrong result only (a status other than Ok, a count other than the closed
// one, an error above its bound), never on time.
//
//   bench3d            the full table
//   bench3d --quick    the smallest sizes of each family (the default suite runs this as
//                      t_bench3d)
//
// One line per family and size:
//
//   BENCH3D <family> <size> time_ms <t> peak_mb <p> slabs <s> reports <r> repaired <k>
//           fallback <f> error <e> bound <b>
//
// time_ms is the wall time of the measured call (the best of three for calls under 0.1 s),
// peak_mb the peak resident memory of the process so far (sizes run in increasing order, so it
// is the largest size's), reports the planar reports kept, repaired those with status Repaired,
// fallback the calls refused for a nested fallback, error the largest deviation from the closed
// form of the family and bound its stated bound (section 4.7 and V17; for counts both are 0).
//
// Families:
//   segments  cutStock of n separate slots (one cutting line each, joined by non-cutting
//             moves) in one batch; closed form n (pi r^2 + 2 r L) d
//   turns     a helix of k turns (radius 10, pitch 1): length, a split at a level, the 2k
//             crossings with a plane through its axis; removal() of a full circle of k turns
//             at one level (the band of one turn)
//   slabs     a terraced stock of n slabs on n distinct levels, built, cut by one slot through
//             every level, its volume, sections at every level and materialAbove of the bottom
//   repeated  one slot cut n times in one batch: the volume of one cut
//   levels    n slots at n distinct depths (a staircase), each cut in its own call: n distinct
//             levels made by cutting
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <functional>
#include <string>
#include <vector>

#include "camclip/camclip3d.h"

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

namespace {

const double kPi = 3.14159265358979323846;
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

// The time of f in milliseconds: once, and the best of three when once is under 0.1 s.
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

struct Row {
    double ms = 0.0;
    long slabs = 0, reports = 0, repaired = 0, fallback = 0;
    double error = 0.0, bound = 0.0;
    bool ok = true;
};

void count(Row& row, const Result3Info& r)
{
    row.reports += static_cast<long>(r.nested.size());
    for (const NestedReport& n : r.nested)
        row.repaired += n.report.status == Status::Repaired ? 1 : 0;
    row.fallback += r.reason == Reason3::NestedFallback ? 1 : 0;
    row.ok = row.ok && (r.status == Status3::Ok || r.status == Status3::Repaired);
}

void print(const char* family, long size, const Row& row)
{
    const bool good = row.ok && row.error <= row.bound;
    if (!good)
        ++g_failures;
    std::printf("BENCH3D %-9s %6ld time_ms %10.3f peak_mb %8.1f slabs %5ld reports %7ld repaired %ld fallback %ld "
                "error %.3g bound %.3g%s\n",
                family, size, row.ms, peakMb(), row.slabs, row.reports, row.repaired, row.fallback, row.error,
                row.bound, good ? "" : "  FAILED");
    std::fflush(stdout);
}

double volumeOf(const LayeredSolid& s)
{
    const Result3<double> v = volume(s);
    return v.hasValue() ? *v.value : std::nan("");
}

Cutter3 flat(double r, double h)
{
    Cutter3 c;
    c.radius = r;
    c.length = h;
    return c;
}

Segment3 line(Point3 a, Point3 b) { return *line3(a, b).value; }

// The tube bound of section 4.7 over a thickness t: 2 rho P + pi rho^2 C, plus G11 of the
// areas (with their arc terms) and the rounding of the volume.
double tube(double rho, double P, double C, double A, double t, double V)
{
    return t * (2.0 * rho * P + kPi * rho * rho * C + 2e-13 * A) + 0x1p-52 * std::fabs(V);
}

void segments(long n)
{
    const double r = 0.5, L = 20.0, d = 2.0;
    const double W = 24.0, H = 2.0 * static_cast<double>(n) + 2.0;
    const LayeredSolid stock0 = *extrude(makeRegion(rect(0, 0, W, H)), -5.0, 0.0).value;
    std::vector<Segment3> segs;
    std::vector<bool> flags;
    for (long k = 0; k < n; ++k) {
        const double y = 2.0 + 2.0 * static_cast<double>(k);
        segs.push_back(line({2, y, -d}, {2 + L, y, -d}));
        flags.push_back(true);
        if (k + 1 < n) {
            segs.push_back(line({2 + L, y, -d}, {2, y + 2.0, -d}));
            flags.push_back(false);
        }
    }
    const Path3 path = *makePath3(Frame3(), segs).value;
    Row row;
    LayeredSolid out;
    Result3<std::size_t> res;
    row.ms = timeMs([&]() {
        out = stock0;
        res = cutStock(out, path, flags, flat(r, 10.0));
    });
    count(row, res);
    row.slabs = static_cast<long>(out.size());
    const double nn = static_cast<double>(n);
    const double want = W * H * 5.0 - nn * (kPi * r * r + 2.0 * r * L) * d;
    const double V = volumeOf(out);
    row.error = std::fabs(V - want);
    row.bound = tube(9.0 * nn * res.tolerance.length, 2.0 * (W + H) + nn * (2.0 * L + 2.0 * kPi * r), 1.0 + nn, W * H,
                     5.0, V);
    print("segments", n, row);
}

void turns(long k)
{
    const double kk = static_cast<double>(k);
    Row row;
    Result3<Segment3> h;
    row.ms = timeMs([&]() { h = arc3({10, 0, 0}, {10, 0, -kk}, {0, 0, 0}, false, static_cast<std::int32_t>(k)); });
    count(row, h);
    if (!h.hasValue()) {
        row.ok = false;
        print("turns", k, row);
        return;
    }
    // Length against hypot(2 pi R k, k) (V7: 32 u L).
    Result3<double> len;
    row.ms += timeMs([&]() { len = length(*h.value); });
    const double wantLen = std::hypot(2.0 * kPi * 10.0 * kk, kk);
    row.error = len.hasValue() ? std::fabs(*len.value - wantLen) / wantLen : 1.0;
    row.bound = 32.0 * 0x1p-53 + 4.0 * 0x1p-53;   // V7 plus the rounding of the closed form
    // A split at a level and the crossings with the plane x = 0 through the axis.
    Result3<std::pair<Segment3, Segment3>> parts;
    row.ms += timeMs([&]() { parts = splitAtLevel(*h.value, -0.5 * kk - 0.25); });
    count(row, parts);
    Result3<std::vector<Contact3>> contacts;
    row.ms += timeMs([&]() { contacts = intersect(*h.value, Plane3{{0, 0, 0}, {1, 0, 0}}); });
    count(row, contacts);
    row.ok = row.ok && contacts.hasValue() && static_cast<long>(contacts.value->size()) == 2 * k;
    // removal() of a full circle with k - 1 extra turns at one level: the band of one turn.
    Result3<Removal3> rem;
    const Segment3 circleK = *arc3({10, 0, -1}, {10, 0, -1}, {0, 0, 0}, false, static_cast<std::int32_t>(k)).value;
    row.ms += timeMs([&]() { rem = removal(circleK, flat(2.0, 5.0)); });
    count(row, rem);
    if (rem.hasValue()) {
        const double a = rem.value->footprint.area();
        const double wantA = 4.0 * kPi * 10.0 * 2.0;
        const double rho = 5.0 * rem.tolerance.length;
        const double b = 2.0 * rho * (2.0 * kPi * 20.0) + kPi * rho * rho * 2.0 + 2e-13 * kPi * 144.0;
        row.ok = row.ok && std::fabs(a - wantA) <= b;
    }
    print("turns", k, row);
}

void slabs(long n)
{
    const double nn = static_cast<double>(n);
    std::vector<Slab3> in;
    double want = 0.0;
    for (long i = 0; i < n; ++i) {
        const double a = 50.0 - 40.0 * static_cast<double>(i) / nn;
        in.push_back(Slab3{static_cast<double>(i), static_cast<double>(i + 1), makeRegion(rect(-a, -a, a, a))});
        want += 4.0 * a * a;
    }
    Row row;
    Result3<LayeredSolid> built;
    row.ms = timeMs([&]() { built = makeLayeredSolid(Frame3(), in); });
    count(row, built);
    if (!built.hasValue()) {
        row.ok = false;
        print("slabs", n, row);
        return;
    }
    row.slabs = static_cast<long>(built.value->size());
    print("slabs", n, row);

    // One slot through every level.
    Row cut;
    LayeredSolid s;
    Result3<std::size_t> res;
    const Path3 slot = *makePath3(Frame3(), {line({-5, 0, 0}, {5, 0, 0})}).value;
    cut.ms = timeMs([&]() {
        s = *built.value;
        res = cutStock(s, slot, {true}, flat(1.0, nn + 1.0));
    });
    count(cut, res);
    cut.slabs = static_cast<long>(s.size());
    const double V = volumeOf(s);
    const double removed = nn * (kPi + 20.0);
    cut.error = std::fabs(V - (want - removed));
    cut.bound = tube(9.0 * res.tolerance.length, 8.0 * 50.0 + 20.0 + 2.0 * kPi, 2.0, 1e4, nn, V);
    print("slabs-cut", n, cut);

    Row vol;
    Result3<double> v;
    vol.ms = timeMs([&]() { v = volume(s); });
    count(vol, v);
    vol.slabs = static_cast<long>(s.size());
    print("slabs-vol", n, vol);

    Row sec;
    sec.ms = timeMs([&]() {
        for (long i = 0; i < n; ++i) {
            const Result3<Region> r = sectionAt(s, static_cast<double>(i) + 0.5);
            sec.ok = sec.ok && r.hasValue() && r.value->size() == 2;
        }
    });
    sec.slabs = static_cast<long>(s.size());
    print("slabs-sec", n, sec);

    Row above;
    Result3<Region> m;
    above.ms = timeMs([&]() { m = materialAbove(s, 0.0); });
    count(above, m);
    above.slabs = static_cast<long>(s.size());
    if (m.hasValue()) {
        // The union of the squares is the bottom one; the slot's hole lies under every square.
        const double rho = 4.0 * std::ceil(std::log(std::max(2.0, nn)) / std::log(16.0)) * m.tolerance.length;
        above.error = std::fabs(m.value->area() - (1e4 - (kPi + 20.0)));
        above.bound = 2.0 * rho * (400.0 + 20.0 + 2.0 * kPi) + kPi * rho * rho * 2.0 + 2e-13 * 1e4;
    }
    print("slabs-above", n, above);
}

void repeated(long n)
{
    const LayeredSolid stock0 = *extrude(makeRegion(rect(0, 0, 30, 30)), -5.0, 0.0).value;
    std::vector<Segment3> segs;
    for (long k = 0; k < n; ++k)
        segs.push_back(k % 2 == 0 ? line({10, 15, -2}, {20, 15, -2}) : line({20, 15, -2}, {10, 15, -2}));
    const Path3 path = *makePath3(Frame3(), segs).value;
    const std::vector<bool> flags(segs.size(), true);
    Row row;
    LayeredSolid out;
    Result3<std::size_t> res;
    row.ms = timeMs([&]() {
        out = stock0;
        res = cutStock(out, path, flags, flat(1.0, 10.0));
    });
    count(row, res);
    row.slabs = static_cast<long>(out.size());
    const double V = volumeOf(out);
    const double want = 4500.0 - 2.0 * (kPi + 20.0);
    row.error = std::fabs(V - want);
    row.bound = tube(9.0 * static_cast<double>(n) * res.tolerance.length, 120.0 + 20.0 + 2.0 * kPi,
                     1.0 + static_cast<double>(n), 900.0, 2.0, V);
    print("repeated", n, row);
}

void levels(long n)
{
    const double nn = static_cast<double>(n);
    const double r = 2.0, delta = 1.0 / 64.0;
    const double bottom = -delta * nn - 1.0;
    LayeredSolid s = *extrude(makeRegion(rect(0, 0, 100, 20)), bottom, 0.0).value;
    const double V0 = volumeOf(s);
    Row row;
    double eps = 0.0;
    double removed = 0.0;
    const auto t0 = std::chrono::steady_clock::now();
    for (long k = 1; k <= n; ++k) {
        const double z = -delta * static_cast<double>(k);
        const double L = 80.0 * static_cast<double>(n - k + 1) / nn;
        const Path3 p = *makePath3(Frame3(), {line({10, 10, z}, {10 + L, 10, z})}).value;
        const Result3<std::size_t> res = cutStock(s, p, {true}, flat(r, 1.0 + delta * nn));
        count(row, res);
        eps = std::max(eps, res.tolerance.length);
        removed += delta * (kPi * r * r + 2.0 * r * L);
    }
    row.ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    row.slabs = static_cast<long>(s.size());
    row.ok = row.ok && s.size() == static_cast<std::size_t>(n) + 1;
    const double V = volumeOf(s);
    row.error = std::fabs(V - (V0 - removed));
    row.bound = tube(9.0 * nn * eps, 240.0 + nn * (160.0 + 2.0 * kPi * r), 1.0 + nn, 2000.0,
                     delta * nn, V);
    print("levels", n, row);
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
#if defined(NDEBUG)
    const char* build = "release";
#else
    const char* build = "debug";
#endif
    std::printf("bench3d: CamClip %s, %s, %s build, %s\n", versionString(), compiler, build,
                quick ? "quick" : "full");
    const std::vector<long> seg = quick ? std::vector<long>{10, 50} : std::vector<long>{10, 30, 100, 300};
    const std::vector<long> trn = quick ? std::vector<long>{1, 100} : std::vector<long>{1, 10, 100, 1000, 10000};
    const std::vector<long> slb = quick ? std::vector<long>{10, 100} : std::vector<long>{10, 100, 1000, 4000};
    const std::vector<long> rep = quick ? std::vector<long>{10} : std::vector<long>{10, 100, 1000};
    const std::vector<long> lev = quick ? std::vector<long>{20} : std::vector<long>{10, 100, 300, 1000};
    for (const long n : seg)
        segments(n);
    for (const long k : trn)
        turns(k);
    for (const long n : slb)
        slabs(n);
    for (const long n : rep)
        repeated(n);
    for (const long n : lev)
        levels(n);
    std::printf("%s\n", g_failures == 0 ? "bench3d: every result within its bound" : "bench3d: FAILED");
    return g_failures == 0 ? 0 : 1;
}
