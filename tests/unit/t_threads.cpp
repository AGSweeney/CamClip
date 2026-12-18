// CamClip v1. SPDX-License-Identifier: MIT
//
// Threads that use the library and end (the functions are thread-safe, the
// workspace is per thread).
//
//   T1 every thread_local in src/ is a pointer or a scalar: no thread_local object with a
//      destructor (under MinGW's emulated TLS such an object corrupts the heap when its thread
//      ends). The per-thread state goes through perThread<T>() (core/threadstate.h).
//   T2 `count` threads, one after another, each running the work (makeRegion, offset inward and
//      outward, offsetOpen, intersect, unite, subtract, sweep, Locator queries) and ending: every
//      result equal, bit for bit, to that of the main thread before the threads; the main thread
//      runs the work again after them with the same results. Measured: the objects and the bytes
//      of operator new left by the ended threads (bound 0: an ended thread frees its state).
//   T3 8 threads at a time, each replaced by a new one as it ends, 500 in all (threads end while
//      others run): the same checks.
//   T4 the x87 precision: 100 threads, one after another, that set the x87
//      precision control to 53 bits (as a Windows thread made by CreateThread starts) before the
//      work: every result equal to the main thread's, the caller's precision control the same
//      after every call, and no decision of stage 1 of the kernel taken below 64 bits.
//   T5 (Windows) threads not made by the C library's pthreads: 100 made by CreateThread and 100 by
//      _beginthreadex, one after another, with the precision they start with: the results equal
//      to the main thread's, and their per-thread state freed when they end (the key's
//      destructor is run by winpthreads' TLS callback for such threads): 0 objects, 0 bytes left.
//   T6 the floating-point environment: the work on the main thread with
//      flush-to-zero and denormals-are-zero set (MXCSR on x86-64, FPCR.FZ on AArch64), with each
//      rounding mode other than to nearest, and with both: every result equal to the reference,
//      and the caller's environment the same after every call.
//   T0 the reference itself (the main thread): every region Ok; the area of the first region
//      against its closed form; the outward offset's vertices and arc middles at the distance
//      asked from the input, computed from the circles and the rectangle (G4: >= d, G5: <= d + 6
//      eps), so that a regression of the work on every thread alike is not missed.
//
// Arguments: seed (unused: the work is fixed), threads of T2 (default 200).

#include <algorithm>
#include <atomic>
#include <chrono>
#include <condition_variable>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cfenv>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <mutex>
#include <new>
#include <regex>
#include <string>
#include <thread>
#include <vector>

#if defined(_WIN32)
#include <process.h>
#include <windows.h>
#endif

#include "arr/exact.h"
#include "camclip/camclip.h"
#include "check.h"
#include "core/threadstate.h"
#include "gen.h"

using namespace camclip;
using namespace camclip::test;

// ---- The bytes of operator new still allocated (this program's own count).

namespace {

std::atomic<long long> g_liveBytes{0};

constexpr std::size_t kHeader = alignof(std::max_align_t) > sizeof(std::size_t) ? alignof(std::max_align_t)
                                                                                : sizeof(std::size_t);

void* countedNew(std::size_t n)
{
    void* raw = std::malloc(n + kHeader);
    if (raw == nullptr)
        throw std::bad_alloc();
    std::memcpy(raw, &n, sizeof n);
    g_liveBytes.fetch_add(static_cast<long long>(n), std::memory_order_relaxed);
    return static_cast<char*>(raw) + kHeader;
}

void countedDelete(void* p) noexcept
{
    if (p == nullptr)
        return;
    char* raw = static_cast<char*>(p) - kHeader;
    std::size_t n = 0;
    std::memcpy(&n, raw, sizeof n);
    g_liveBytes.fetch_sub(static_cast<long long>(n), std::memory_order_relaxed);
    std::free(raw);
}

} // namespace

void* operator new(std::size_t n) { return countedNew(n); }
void* operator new[](std::size_t n) { return countedNew(n); }
void* operator new(std::size_t n, const std::nothrow_t&) noexcept
{
    try {
        return countedNew(n);
    } catch (...) {
        return nullptr;
    }
}
void* operator new[](std::size_t n, const std::nothrow_t&) noexcept
{
    try {
        return countedNew(n);
    } catch (...) {
        return nullptr;
    }
}
void operator delete(void* p) noexcept { countedDelete(p); }
void operator delete[](void* p) noexcept { countedDelete(p); }
void operator delete(void* p, std::size_t) noexcept { countedDelete(p); }
void operator delete[](void* p, std::size_t) noexcept { countedDelete(p); }
void operator delete(void* p, const std::nothrow_t&) noexcept { countedDelete(p); }
void operator delete[](void* p, const std::nothrow_t&) noexcept { countedDelete(p); }

namespace {

// ---- T1

void testSourceRule()
{
    const std::filesystem::path src = std::filesystem::path(sourceDir()) / "src";
    if (sourceDir()[0] == '\0' || !std::filesystem::exists(src)) {
        SKIP("T1: the source tree is not known to this build");
        return;
    }
    // thread_local, then a scalar or a pointer type, then the name.
    const std::regex allowed(
        R"(^\s*(static\s+)?thread_local\s+(static\s+)?(const\s+)?(bool|int|long|long long|double|std::size_t|std::int32_t|std::int64_t|[A-Za-z_][A-Za-z0-9_:<>, ]*\*)\s*\w+\s*(=|;))");
    long declarations = 0, bad = 0;
    for (const auto& entry : std::filesystem::recursive_directory_iterator(src)) {
        const std::string ext = entry.path().extension().string();
        if (ext != ".cpp" && ext != ".h")
            continue;
        std::ifstream in(entry.path());
        std::string line;
        int lineNo = 0;
        while (std::getline(in, line)) {
            ++lineNo;
            const std::size_t at = line.find("thread_local");
            if (at == std::string::npos)
                continue;
            const std::size_t comment = line.find("//");
            if (comment != std::string::npos && comment < at)
                continue;
            ++declarations;
            const bool ok = std::regex_search(line, allowed);
            if (!ok)
                ++bad;
            CHECK_MSG(ok, entry.path().string() + ":" + std::to_string(lineNo) + ": " + line);
        }
    }
    std::printf("T1 thread_local declarations in src: %ld, objects with a destructor: %ld\n", declarations, bad);
    GUARANTEE("T1 thread_local objects", static_cast<double>(bad), 0.0);
    CHECK(declarations > 0);
}

// ---- The work, and its results as words compared bit for bit

using Words = std::vector<std::uint64_t>;

void put(Words& w, double d)
{
    std::uint64_t u = 0;
    std::memcpy(&u, &d, sizeof u);
    w.push_back(u);
}

void put(Words& w, long long v) { w.push_back(static_cast<std::uint64_t>(v)); }

void put(Words& w, const Path& p)
{
    put(w, static_cast<long long>(p.v.size()));
    put(w, static_cast<long long>(p.closed));
    for (const Vertex& v : p.v) {
        put(w, v.p.x);
        put(w, v.p.y);
        put(w, v.bulge);
        put(w, static_cast<long long>(v.tag.path));
        put(w, static_cast<long long>(v.tag.seg));
        put(w, static_cast<long long>(v.tag.kind));
    }
}

void put(Words& w, const Region& r)
{
    put(w, static_cast<long long>(r.status()));
    put(w, r.tolerance());
    put(w, static_cast<long long>(r.size()));
    for (const Contour& c : r.contours()) {
        put(w, static_cast<long long>(c.parent));
        put(w, static_cast<long long>(c.depth));
        put(w, c.area);
        put(w, c.path);
    }
}

constexpr int kVariants = 4;

// Variant k in 0..3 changes the distances, so that the threads do not all repeat one case. Every
// value computed here is a dyadic product or sum that is exact, so the inputs are the same in any
// rounding mode (T6).
Words work(int k)
{
    Words w;
    const double s = 1.0 + 0.25 * k;
    Report rep;
    const Region a = makeRegion(Paths{circle({0, 0}, 10), reversed(circle({3, 0}, 2)), circle({30, 0}, 5),
                                      rect(12, -4, 26, 4)},
                                FillRule::NonZero, Options(), &rep);
    put(w, a);
    const Region out = offset(a, 1.5 * s);
    const Region in = offset(a, -0.75 * s);
    put(w, out);
    put(w, in);
    const Region bar = makeRegion(rect(-5, -20, 40, 3 * s));
    put(w, intersect(out, bar));
    put(w, unite(in, bar));
    put(w, subtract(out, a));
    const Path open = polyline({{-12, 14}, {0, 18 + s}, {14, 12}, {28, 17}}, false);
    put(w, offsetOpen(open, 0.5 * s));
    put(w, sweep(makeRegion(circle({0, 0}, 0.8125 * s)), polyline({{0, 0}, {20, 5 * s}, {35, -3}}, false)));
    const Locator loc(out);
    for (int i = 0; i < 16; ++i) {
        const Point p{-15.0 + 3.125 * i, 0.75 * i - 4.0};
        const Nearest n = loc.nearest(p);
        put(w, n.point.x);
        put(w, n.point.y);
        put(w, n.distance);
        put(w, static_cast<long long>(n.path));
        put(w, static_cast<long long>(n.seg));
        put(w, static_cast<long long>(loc.locate(p, 1e-6)));
        put(w, static_cast<long long>(loc.anyCloser(p, 2.0)));
    }
    put(w, loc.distance(open));

    // More of the public functions that reach the long double stages of the kernel.
    const Nesting nests = nest(Paths{circle({0, 0}, 10), circle({3, 0}, 2), circle({1, 0}, 4 * s), rect(12, -4, 26, 4)});
    for (std::size_t i = 0; i < nests.parent.size(); ++i) {
        put(w, static_cast<long long>(nests.parent[i]));
        put(w, static_cast<long long>(nests.depth[i]));
        put(w, static_cast<long long>(nests.crossing[i]));
    }
    put(w, distance(open, circle({14, 5}, 2 * s)));
    for (const Path& piece : clipInside(Paths{open, polyline({{-20, -1}, {45, 1.5 * s}}, false)}, out))
        put(w, piece);
    const PathSides ps = sides(polyline({{-20, 0.3125 * s}, {45, -0.2}}, false), a);
    put(w, static_cast<long long>(ps.inside) * 4 + static_cast<long long>(ps.outside) * 2 +
               static_cast<long long>(ps.boundary));
    put(w, intersectionArea(out, bar));
    for (const Interval& iv : levelIntervalsY(out, 0.375 * s)) {
        put(w, iv.lo);
        put(w, iv.hi);
    }
    put(w, simplify(out, 0.015625 * s));
    const SideOffset side = offsetSide(open, 0.625 * s);
    put(w, static_cast<long long>(side.status));
    for (const Path& piece : side.pieces)
        put(w, piece);
    // Subnormal coordinates (2^-1060 scale): read as 0 under denormals-are-zero, where the call
    // found a valid empty input (status Ok, eps 2^-282) in place of its answer (T6).
    {
        const double t = 0x1p-1060;
        Report tiny;
        const Region r = makeRegion(Paths{circle({0, 0}, 10 * t), rect(5 * t, -3 * t, 19 * t, 3 * t * s)},
                                    FillRule::NonZero, Options(), &tiny);
        put(w, static_cast<long long>(tiny.status));
        put(w, tiny.eps);
        put(w, r);
    }
    return w;
}

// ---- T0: the reference against independent geometry

// The distance from p to the first region of work(): the disc of radius 10 about the origin with
// the open disc of radius 2 about (3, 0) taken out, the disc of radius 5 about (30, 0) and the
// rectangle [12, 26] x [-4, 4] (0 inside).
double distanceToA(Point p)
{
    const double r0 = std::hypot(p.x, p.y), rh = std::hypot(p.x - 3.0, p.y);
    double d0 = 0.0;
    if (r0 > 10.0)
        d0 = r0 - 10.0;
    else if (rh < 2.0)
        d0 = 2.0 - rh;
    const double d1 = std::max(0.0, std::hypot(p.x - 30.0, p.y) - 5.0);
    const double gx = std::max({12.0 - p.x, 0.0, p.x - 26.0}), gy = std::max({-4.0 - p.y, 0.0, p.y - 4.0});
    return std::min({d0, d1, std::hypot(gx, gy)});
}

void testReference()
{
    for (int k = 0; k < kVariants; ++k) {
        const double s = 1.0 + 0.25 * k;
        const Region a = makeRegion(Paths{circle({0, 0}, 10), reversed(circle({3, 0}, 2)), circle({30, 0}, 5),
                                          rect(12, -4, 26, 4)});
        const Region out = offset(a, 1.5 * s);
        const Region in = offset(a, -0.75 * s);
        const Region bar = makeRegion(rect(-5, -20, 40, 3 * s));
        const Path open = polyline({{-12, 14}, {0, 18 + s}, {14, 12}, {28, 17}}, false);
        const Region results[] = {a, out, in, bar, intersect(out, bar), unite(in, bar), subtract(out, a),
                                  offsetOpen(open, 0.5 * s),
                                  sweep(makeRegion(circle({0, 0}, 0.8125 * s)),
                                        polyline({{0, 0}, {20, 5 * s}, {35, -3}}, false))};
        for (const Region& r : results) {
            CHECK(r.status() == Status::Ok);
            CHECK(!r.empty());
        }
        CHECK(offsetSide(open, 0.625 * s).status == Status::Ok);

        // The area of a: 100 pi - 4 pi + 25 pi + 14 * 8 less the segment of height 1 of the disc of
        // radius 5 that the rectangle covers (25 acos(4/5) - 4 * 3). Bound: its perimeter (< 160)
        // times eps.
        const double pi = std::acos(-1.0);
        const double exact = 121.0 * pi + 112.0 - (25.0 * std::acos(0.8) - 12.0);
        GUARANTEE("T0 area of a, in eps x 160", std::fabs(a.area() - exact) / (160.0 * a.tolerance()), 1.0);

        // G4 and G5 of the outward offset at its vertices and arc middles.
        const double d = 1.5 * s, eps = out.tolerance(), slack = 1e-12;
        double lo = HUGE_VAL, hi = -HUGE_VAL;
        long points = 0;
        for (const Contour& c : out.contours()) {
            const std::size_t n = c.path.v.size();
            for (std::size_t i = 0; i < n; ++i) {
                const Vertex& v = c.path.v[i];
                const Point b = c.path.v[(i + 1) % n].p;
                const double dv = distanceToA(v.p);
                lo = std::min(lo, dv - d);
                hi = std::max(hi, dv - d);
                ++points;
                if (v.bulge != 0.0) {
                    // The middle of the arc: the chord's middle moved by the sagitta to the right
                    // of a -> b for a counter-clockwise arc (bulge > 0).
                    const Point mid{0.5 * (v.p.x + b.x) + 0.5 * v.bulge * (b.y - v.p.y),
                                    0.5 * (v.p.y + b.y) - 0.5 * v.bulge * (b.x - v.p.x)};
                    const double dm = distanceToA(mid);
                    lo = std::min(lo, dm - d);
                    hi = std::max(hi, dm - d);
                    ++points;
                }
            }
        }
        std::printf("T0 variant %d: area of a %.15g (closed form %.15g); offset %.3g: %ld points, distance - d "
                    "in [%.3g, %.3g] eps\n",
                    k, a.area(), exact, d, points, lo / eps, hi / eps);
        CHECK(points > 10);
        GUARANTEE_AT_LEAST("T0 G4 distance - d (+1e-12)", lo + slack, 0.0);
        GUARANTEE("T0 G5 distance - d, in eps", hi / eps, 6.0);
    }
}

struct Outcome {
    std::atomic<long> runs{0};
    std::atomic<long> mismatches{0};
};

void runAndCompare(int k, const std::vector<Words>& ref, Outcome& o)
{
    const Words w = work(k);
    ++o.runs;
    if (w != ref[static_cast<std::size_t>(k)])
        ++o.mismatches;
}

double nowMs()
{
    return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

// ---- T2

void testOneAfterAnother(long threads, const std::vector<Words>& ref, long baseObjects, long long baseBytes)
{
    Outcome o;
    const double t0 = nowMs();
    for (long i = 0; i < threads; ++i) {
        const int k = static_cast<int>(i % kVariants);
        std::thread t([k, &ref, &o] { runAndCompare(k, ref, o); });
        t.join();
    }
    const double ms = nowMs() - t0;
    const long objects = detail::liveThreadObjects() - baseObjects;
    const long long bytes = g_liveBytes.load() - baseBytes;
    std::printf("T2 %ld threads one after another in %.0f ms: %ld runs, %ld results differ; left by the ended "
                "threads: %ld objects, %lld bytes\n",
                threads, ms, o.runs.load(), o.mismatches.load(), objects, bytes);
    CHECK(o.runs.load() == threads);
    GUARANTEE("T2 results that differ", static_cast<double>(o.mismatches.load()), 0.0);
    GUARANTEE("T2 objects left by ended threads", static_cast<double>(objects), 0.0);
    GUARANTEE("T2 bytes left by ended threads", static_cast<double>(bytes), 0.0);

    // The main thread goes on with its own state.
    Outcome m;
    for (int k = 0; k < kVariants; ++k)
        runAndCompare(k, ref, m);
    GUARANTEE("T2 main thread after: results that differ", static_cast<double>(m.mismatches.load()), 0.0);
}

// ---- T3

void testOverlapping(int width, long total, const std::vector<Words>& ref, long baseObjects, long long baseBytes)
{
    Outcome o;
    long peakObjects = 0;
    const double t0 = nowMs();
    {   // the bookkeeping of the test is freed before the bytes are counted
        std::mutex mu;
        std::condition_variable cv;
        std::vector<int> finished;   // slots whose thread has ended its work
        std::vector<std::thread> slot(static_cast<std::size_t>(width));
        long started = 0;
        auto start = [&](int s) {
            const int k = static_cast<int>(started % kVariants);
            ++started;
            slot[static_cast<std::size_t>(s)] = std::thread([s, k, &ref, &o, &mu, &cv, &finished] {
                runAndCompare(k, ref, o);
                std::lock_guard<std::mutex> lock(mu);
                finished.push_back(s);
                cv.notify_one();
            });
        };
        for (int s = 0; s < width && started < total; ++s)
            start(s);
        long running = started;
        while (running > 0) {
            std::vector<int> done;
            {
                std::unique_lock<std::mutex> lock(mu);
                cv.wait(lock, [&] { return !finished.empty(); });
                done.swap(finished);
            }
            peakObjects = std::max(peakObjects, detail::liveThreadObjects() - baseObjects);
            for (int s : done) {
                slot[static_cast<std::size_t>(s)].join();   // ends while the others run
                --running;
                if (started < total) {
                    start(s);
                    ++running;
                }
            }
        }
    }
    const double ms = nowMs() - t0;
    const long objects = detail::liveThreadObjects() - baseObjects;
    const long long bytes = g_liveBytes.load() - baseBytes;
    std::printf("T3 %ld threads, %d at a time, in %.0f ms: %ld results differ; most objects of running threads "
                "seen %ld; left after all ended: %ld objects, %lld bytes\n",
                total, width, ms, o.mismatches.load(), peakObjects, objects, bytes);
    CHECK(o.runs.load() == total);
    GUARANTEE("T3 results that differ", static_cast<double>(o.mismatches.load()), 0.0);
    GUARANTEE("T3 objects left by ended threads", static_cast<double>(objects), 0.0);
    GUARANTEE("T3 bytes left by ended threads", static_cast<double>(bytes), 0.0);
    CHECK(peakObjects > 0);   // the threads did make state, and it was freed
}

// ---- T4: the x87 precision control at 53 bits

#if defined(__GNUC__) && (defined(__x86_64__) || defined(__i386__))
#define T_HAVE_X87 1
unsigned short readControlWord()
{
    unsigned short cw = 0;
    __asm__ __volatile__("fnstcw %0" : "=m"(cw) : : "memory");
    return cw;
}
void writeControlWord(unsigned short cw) { __asm__ __volatile__("fldcw %0" : : "m"(cw) : "memory"); }
[[maybe_unused]] int precisionOf(unsigned short cw) { return (cw >> 8) & 3; }   // 3: 64 bits, 2: 53 bits
#endif

[[maybe_unused]] long long stage1Decisions()
{
    long long n = 0;
    const detail::XFamilyStats* st = detail::xKernelStats();
    for (int f = 0; f < static_cast<int>(detail::XFamily::Count); ++f)
        n += st[f].stage1;
    return n;
}

void testLowPrecision(long threads, const std::vector<Words>& ref)
{
#if defined(T_HAVE_X87)
    Outcome o;
    std::atomic<long> changed{0};
    std::atomic<long long> low{0}, stage1{0};
    const double t0 = nowMs();
    for (long i = 0; i < threads; ++i) {
        const int k = static_cast<int>(i % kVariants);
        std::thread t([k, &ref, &o, &changed, &low, &stage1] {
            const unsigned short cw = static_cast<unsigned short>((readControlWord() & ~0x0300u) | 0x0200u);
            writeControlWord(cw);
            runAndCompare(k, ref, o);
            if (readControlWord() != cw)
                ++changed;
            low += detail::xKernelLowPrecision();
            stage1 += stage1Decisions();
        });
        t.join();
    }
    std::printf("T4 %ld threads at 53-bit x87 precision in %.0f ms: %ld results differ; control word changed "
                "for the caller %ld; stage 1 decisions %lld, stage 1 entries below 64 bits %lld\n",
                threads, nowMs() - t0, o.mismatches.load(), changed.load(), stage1.load(), low.load());
    CHECK(o.runs.load() == threads);
    GUARANTEE("T4 results that differ", static_cast<double>(o.mismatches.load()), 0.0);
    GUARANTEE("T4 caller control word changed", static_cast<double>(changed.load()), 0.0);
    GUARANTEE("T4 stage 1 below 64 bits", static_cast<double>(low.load()), 0.0);
    CHECK(stage1.load() > 0);   // stage 1 was reached, so the count means something
#else
    (void)threads;
    (void)ref;
    SKIP("T4: no x87 unit on this target");
#endif
}

// ---- T6: the floating-point environment

#if defined(__GNUC__) && (defined(__x86_64__) || (defined(__i386__) && defined(__SSE__)))
#define T_HAVE_FLUSH 1
unsigned long long readFlush()
{
    unsigned int csr = 0;
    __asm__ __volatile__("stmxcsr %0" : "=m"(csr) : : "memory");
    return csr & 0x8040u;                         // FTZ (bit 15) and DAZ (bit 6)
}
void writeFlush(bool on)
{
    unsigned int csr = 0;
    __asm__ __volatile__("stmxcsr %0" : "=m"(csr) : : "memory");
    csr = on ? (csr | 0x8040u) : (csr & ~0x8040u);
    __asm__ __volatile__("ldmxcsr %0" : : "m"(csr) : "memory");
}
#elif defined(__GNUC__) && defined(__aarch64__)
#define T_HAVE_FLUSH 1
unsigned long long readFlush()
{
    unsigned long long f = 0;
    __asm__ __volatile__("mrs %0, fpcr" : "=r"(f) : : "memory");
    return f & 0x1000000ull;                      // FZ (bit 24)
}
void writeFlush(bool on)
{
    unsigned long long f = 0;
    __asm__ __volatile__("mrs %0, fpcr" : "=r"(f) : : "memory");
    f = on ? (f | 0x1000000ull) : (f & ~0x1000000ull);
    __asm__ __volatile__("msr fpcr, %0" : : "r"(f) : "memory");
}
#endif

void testEnvironment(const std::vector<Words>& ref)
{
    struct Mode {
        const char* name;
        int round;
        bool flush;
    };
    std::vector<Mode> modes;
#if defined(T_HAVE_FLUSH)
    modes.push_back({"flush to zero", FE_TONEAREST, true});
#endif
#if defined(FE_UPWARD)
    modes.push_back({"upward", FE_UPWARD, false});
#endif
#if defined(FE_DOWNWARD)
    modes.push_back({"downward", FE_DOWNWARD, false});
#endif
#if defined(FE_TOWARDZERO)
    modes.push_back({"toward zero", FE_TOWARDZERO, false});
#endif
#if defined(T_HAVE_FLUSH) && defined(FE_UPWARD)
    modes.push_back({"upward, flush to zero", FE_UPWARD, true});
#endif
    long runs = 0, differ = 0, changed = 0, notSet = 0;
    for (const Mode& m : modes) {
        long modeDiffer = 0;
        for (int k = 0; k < kVariants; ++k) {
            if (std::fesetround(m.round) != 0) {
                ++notSet;
                continue;
            }
#if defined(T_HAVE_FLUSH)
            writeFlush(m.flush);
            const unsigned long long flushWas = readFlush();
            if (m.flush && flushWas == 0)
                ++notSet;
#endif
            const Words w = work(k);
            const bool roundKept = std::fegetround() == m.round;
#if defined(T_HAVE_FLUSH)
            const bool flushKept = readFlush() == flushWas;
            writeFlush(false);
#else
            const bool flushKept = true;
#endif
            std::fesetround(FE_TONEAREST);
            ++runs;
            if (w != ref[static_cast<std::size_t>(k)]) {
                ++differ;
                ++modeDiffer;
            }
            if (!roundKept || !flushKept)
                ++changed;
        }
        std::printf("T6 %s: %d variants, %ld results differ\n", m.name, kVariants, modeDiffer);
    }
    std::printf("T6 %zu environments, %ld runs: %ld results differ; caller environment changed %ld; not set %ld\n",
                modes.size(), runs, differ, changed, notSet);
    CHECK(runs > 0);
    CHECK(notSet == 0);
    GUARANTEE("T6 results that differ under another floating-point environment", static_cast<double>(differ), 0.0);
    GUARANTEE("T6 caller floating-point environment changed", static_cast<double>(changed), 0.0);
}

// ---- T5: threads made by CreateThread and _beginthreadex

#if defined(_WIN32)
struct NativeJob {
    int k = 0;
    const std::vector<Words>* ref = nullptr;
    Outcome* o = nullptr;
    int precision = -1;
};

void nativeBody(NativeJob& job)
{
#if defined(T_HAVE_X87)
    job.precision = precisionOf(readControlWord());
#endif
    runAndCompare(job.k, *job.ref, *job.o);
}

DWORD WINAPI createThreadMain(LPVOID p)
{
    nativeBody(*static_cast<NativeJob*>(p));
    return 0;
}

unsigned __stdcall beginThreadMain(void* p)
{
    nativeBody(*static_cast<NativeJob*>(p));
    return 0;
}
#endif

void testNativeThreads(long threads, const std::vector<Words>& ref, long baseObjects, long long baseBytes)
{
#if defined(_WIN32)
    for (int how = 0; how < 2; ++how) {
        if (how > 0)
            baseBytes = g_liveBytes.load();   // past the records of the checks of the first kind
        Outcome o;
        long started = 0, low = 0;
        const double t0 = nowMs();
        for (long i = 0; i < threads; ++i) {
            NativeJob job;
            job.k = static_cast<int>(i % kVariants);
            job.ref = &ref;
            job.o = &o;
            HANDLE h = nullptr;
            if (how == 0)
                h = CreateThread(nullptr, 0, createThreadMain, &job, 0, nullptr);
            else
                h = reinterpret_cast<HANDLE>(_beginthreadex(nullptr, 0, beginThreadMain, &job, 0, nullptr));
            if (h == nullptr)
                continue;
            ++started;
            WaitForSingleObject(h, INFINITE);
            CloseHandle(h);
            if (job.precision != 3)
                ++low;
        }
        const char* name = how == 0 ? "CreateThread" : "_beginthreadex";
        const long objects = detail::liveThreadObjects() - baseObjects;
        const long long bytes = g_liveBytes.load() - baseBytes;
        std::printf("T5 %ld threads of %s in %.0f ms: %ld started below 64-bit precision; %ld results differ; "
                    "left by the ended threads: %ld objects, %lld bytes\n",
                    threads, name, nowMs() - t0, low, o.mismatches.load(), objects, bytes);
        CHECK(started == threads);
        CHECK(o.runs.load() == threads);
        GUARANTEE("T5 results that differ", static_cast<double>(o.mismatches.load()), 0.0);
        GUARANTEE("T5 objects left by ended threads", static_cast<double>(objects), 0.0);
        GUARANTEE("T5 bytes left by ended threads", static_cast<double>(bytes), 0.0);
    }
#else
    (void)threads;
    (void)ref;
    (void)baseObjects;
    (void)baseBytes;
    SKIP("T5: CreateThread and _beginthreadex are Windows only");
#endif
}

} // namespace

int main(int argc, char** argv)
{
    const Args args = parseArgs(argc, argv, 5, 200);
    testSourceRule();
    testReference();

    // The reference: the main thread, twice (the second run on warm state must agree).
    std::vector<Words> ref;
    for (int k = 0; k < kVariants; ++k)
        ref.push_back(work(k));
    for (int k = 0; k < kVariants; ++k)
        CHECK(work(k) == ref[static_cast<std::size_t>(k)]);
    for (const Words& w : ref)
        CHECK(w.size() > 100);
    const long baseObjects = detail::liveThreadObjects();
    const long long baseBytes = g_liveBytes.load();
    std::printf("main thread: %ld per-thread objects, %lld bytes of operator new live\n", baseObjects, baseBytes);

    testOneAfterAnother(args.count, ref, baseObjects, baseBytes);
    testOverlapping(8, 500, ref, baseObjects, g_liveBytes.load());
    testLowPrecision(100, ref);
    testEnvironment(ref);
    testNativeThreads(100, ref, baseObjects, g_liveBytes.load());
    return finish();
}
