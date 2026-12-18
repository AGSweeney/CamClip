// CamClip v1. SPDX-License-Identifier: MIT
//
// Test harness. Header only.
//
//   CHECK(cond)                      counts a check; prints the expression when it fails
//   CHECK_MSG(cond, text)            the same with a message (a std::string or a C string)
//   CHECK_NEAR(a, b, tol)            |a - b| <= tol, and neither is NaN
//   GUARANTEE(id, measured, bound)   measured <= bound; records the worst case per id
//   GUARANTEE_AT_LEAST(id, measured, bound)   measured >= bound, for "never closer than"
//   SKIP(text)                       records that part of the test could not run, with why
//
// A test is
//
//   int main(int argc, char** argv) {
//       const camclip::test::Args args = camclip::test::parseArgs(argc, argv, seed, count);
//       ...
//       return camclip::test::finish();
//   }
//
// finish() prints one line per guarantee id (the bound, the worst case found, the fraction of
// the bound used, the number of cases), then "N checks, M failures", and returns non-zero if
// a check failed or if nothing was checked and nothing was skipped.
//
// The worst case of a guarantee is the case nearest its bound, for bounds and measurements
// of either sign (a margin "distance - |delta| >= 0" is tracked as well as "error <= eps"):
//
//   a violation is worse than any case that holds, and the larger violation is the worse;
//   with a bound that is not 0, the case that uses the larger fraction of its own bound
//   (bounds differ from case to case: they are multiples of eps); the fraction is
//   measured / bound, or bound / measured where that is the one that reaches 1 at the bound;
//   with a bound of 0 no fraction exists: a case exactly at the bound is the worst, then the
//   case with the smallest margin |measured - bound|;
//   equal fractions are decided by the smaller margin.
#pragma once

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <map>
#include <string>

namespace camclip {
namespace test {

struct Args {
    std::uint64_t seed = 1;
    long          count = 0;
};

struct GuaranteeRecord {
    bool   atLeast = false;      // false: measured <= bound. true: measured >= bound
    long   cases = 0;
    long   violations = 0;
    double worstMeasured = 0.0;  // of the worst case
    double worstBound = 0.0;
    double worstUsed = -1.0;     // fraction of the bound used by the worst case; 0 if bound == 0
    double worstKey = 0.0;       // the order of cases: see guaranteeKey()
    double worstMargin = 0.0;    // measured - bound ("at least") or bound - measured: < 0 violated
};

struct State {
    long checks = 0;
    long failures = 0;
    long skips = 0;
    long printed = 0;
    std::string context;   // printed with every failure when not empty (setContext)
    std::map<std::string, GuaranteeRecord> guarantees;
};

inline State& state()
{
    static State s;
    return s;
}

inline constexpr long maxPrintedFailures = 40;

inline void reportFailure(const char* file, int line, const std::string& what)
{
    State& s = state();
    ++s.failures;
    if (s.printed < maxPrintedFailures) {
        if (s.context.empty())
            std::printf("FAIL %s:%d: %s\n", file, line, what.c_str());
        else
            std::printf("FAIL %s:%d: %s [%s]\n", file, line, what.c_str(), s.context.c_str());
    } else if (s.printed == maxPrintedFailures) {
        std::printf("FAIL (further failures are counted, not printed)\n");
    }
    ++s.printed;
}

// The context of the checks that follow (a case of a random run, its parameters), printed with
// each failure; an empty text clears it.
inline void setContext(const std::string& text) { state().context = text; }

// The worst of measures kept for one GUARANTEE (at most a bound): the larger, and NaN once seen
// (std::max(w, NaN) returns w and would drop it).
inline double worseOf(double worst, double v)
{
    if (std::isnan(worst))
        return worst;
    return v <= worst ? worst : v;   // v NaN or larger: v
}

// An error in units of a tolerance e >= 0. For e = 0 (the tolerance of work without extent) the
// bound of the guarantee, a multiple of e, is 0: an exact result measures 0, any other inf (not
// 0 / 0 = NaN). A NaN error stays NaN (and fails its GUARANTEE).
inline double inUnits(double err, double e)
{
    if (e > 0.0 || std::isnan(err) || !(e == 0.0))
        return err / e;   // a NaN tolerance gives NaN
    return err == 0.0 ? 0.0 : std::numeric_limits<double>::infinity();
}

inline bool check(bool ok, const char* file, int line, const char* expr)
{
    ++state().checks;
    if (!ok)
        reportFailure(file, line, expr);
    return ok;
}

inline bool checkMsg(bool ok, const char* file, int line, const char* expr, const std::string& msg)
{
    ++state().checks;
    if (!ok)
        reportFailure(file, line, std::string(expr) + ": " + msg);
    return ok;
}

inline bool checkNear(double a, double b, double tol, const char* file, int line,
                      const char* ea, const char* eb, const char* et)
{
    ++state().checks;
    // Equal values are near at every tolerance, the infinities included (inf - inf is NaN);
    // false when a or b is NaN.
    const bool ok = a == b || std::fabs(a - b) <= tol;
    if (!ok) {
        char buf[512];
        std::snprintf(buf, sizeof buf, "%s = %.17g, %s = %.17g, difference %.3g, allowed %s = %.3g",
                      ea, a, eb, b, std::fabs(a - b), et, tol);
        reportFailure(file, line, buf);
    }
    return ok;
}

// Fraction of the bound used by a case that holds; infinite for a violation. It is 1 at the
// bound and falls as the case moves away from it, whatever the signs:
//
//   at most,  bound > 0:   measured / bound      (negative when measured < 0)
//   at most,  bound < 0:   bound / measured      (measured <= bound < 0)
//   at least, bound > 0:   bound / measured      (measured >= bound > 0)
//   at least, bound < 0:   measured / bound      (negative when measured > 0)
//
// With a bound of 0 there is no fraction and the result is 0; such cases are ordered by their
// margin (guaranteeKey()).
inline double fractionUsed(bool atLeast, double measured, double bound, bool ok)
{
    if (!ok)
        return std::numeric_limits<double>::infinity();
    if (bound == 0.0)
        return 0.0;
    const bool measuredOnTop = atLeast ? (bound < 0.0) : (bound > 0.0);
    const double used = measuredOnTop ? measured / bound : bound / measured;
    return std::isnan(used) ? 1.0 : used;       // infinite measured and bound: at the bound
}

// First key of the order of cases; the larger is the worse. Second key: the smaller margin.
inline double guaranteeKey(bool atLeast, double measured, double bound, bool ok)
{
    if (!ok)
        return std::numeric_limits<double>::infinity();
    if (bound == 0.0)
        return measured == 0.0 ? 1.0 : -std::numeric_limits<double>::infinity();
    return fractionUsed(atLeast, measured, bound, ok);
}

inline bool guarantee(const char* id, double measured, double bound, bool atLeast,
                      const char* file, int line)
{
    State& s = state();
    ++s.checks;
    GuaranteeRecord& g = s.guarantees[id];
    g.atLeast = atLeast;
    ++g.cases;
    const bool ok = atLeast ? (measured >= bound) : (measured <= bound);   // NaN fails
    const double key = guaranteeKey(atLeast, measured, bound, ok);
    double margin = atLeast ? measured - bound : bound - measured;
    if (std::isnan(margin))
        margin = ok ? 0.0 : -std::numeric_limits<double>::infinity();   // NaN: the worst there is
    if (g.cases == 1 || key > g.worstKey || (key == g.worstKey && margin < g.worstMargin)) {
        g.worstKey = key;
        g.worstMargin = margin;
        g.worstUsed = fractionUsed(atLeast, measured, bound, ok);
        g.worstMeasured = measured;
        g.worstBound = bound;
    }
    if (!ok) {
        ++g.violations;
        char buf[512];
        std::snprintf(buf, sizeof buf, "guarantee %s: measured %.17g, bound %s %.17g", id, measured,
                      atLeast ? ">=" : "<=", bound);
        reportFailure(file, line, buf);
    }
    return ok;
}

inline void skip(const char* file, int line, const std::string& why)
{
    ++state().skips;
    std::printf("SKIP %s:%d: %s\n", file, line, why.c_str());
}

// [seed] [count]: both optional, both decimal. A value that is not a number is an error.
inline Args parseArgs(int argc, char** argv, std::uint64_t defaultSeed, long defaultCount)
{
    Args a;
    a.seed = defaultSeed;
    a.count = defaultCount;
    if (argc > 1) {
        char* end = nullptr;
        a.seed = std::strtoull(argv[1], &end, 10);
        if (end == argv[1] || *end != '\0') {
            std::printf("usage: %s [seed] [count]\n", argv[0]);
            std::exit(2);
        }
    }
    if (argc > 2) {
        char* end = nullptr;
        a.count = std::strtol(argv[2], &end, 10);
        if (end == argv[2] || *end != '\0' || a.count < 0) {
            std::printf("usage: %s [seed] [count]\n", argv[0]);
            std::exit(2);
        }
    }
    std::printf("seed %llu, count %ld\n", static_cast<unsigned long long>(a.seed), a.count);
    return a;
}

inline void printGuarantees()
{
    const State& s = state();
    for (const auto& kv : s.guarantees) {
        const GuaranteeRecord& g = kv.second;
        char used[64];
        if (std::isinf(g.worstUsed))
            std::snprintf(used, sizeof used, "VIOLATED (%ld of %ld cases)", g.violations, g.cases);
        else if (g.worstBound == 0.0 && g.worstMeasured == 0.0)
            std::snprintf(used, sizeof used, g.atLeast ? "at the bound" : "exact");
        else if (g.worstBound == 0.0)
            std::snprintf(used, sizeof used, "margin %.6g", g.worstMargin);
        else
            std::snprintf(used, sizeof used, "%.4f of the bound", g.worstUsed);
        std::printf("GUARANTEE %-28s bound %s %.6g, worst %.6g, %s, %ld cases\n", kv.first.c_str(),
                    g.atLeast ? ">=" : "<=", g.worstBound, g.worstMeasured, used, g.cases);
    }
}

inline int finish()
{
    const State& s = state();
    printGuarantees();
    if (s.skips > 0)
        std::printf("%ld skipped\n", s.skips);
    std::printf("%ld checks, %ld failures\n", s.checks, s.failures);
    if (s.failures > 0)
        return 1;
    if (s.checks == 0 && s.skips == 0) {
        std::printf("FAIL nothing was checked\n");
        return 1;
    }
    return 0;
}

} // namespace test
} // namespace camclip

#define CHECK(cond) ::camclip::test::check(static_cast<bool>(cond), __FILE__, __LINE__, #cond)
#define CHECK_MSG(cond, msg) \
    ::camclip::test::checkMsg(static_cast<bool>(cond), __FILE__, __LINE__, #cond, (msg))
#define CHECK_NEAR(a, b, tol) \
    ::camclip::test::checkNear((a), (b), (tol), __FILE__, __LINE__, #a, #b, #tol)
#define GUARANTEE(id, measured, bound) \
    ::camclip::test::guarantee((id), (measured), (bound), false, __FILE__, __LINE__)
#define GUARANTEE_AT_LEAST(id, measured, bound) \
    ::camclip::test::guarantee((id), (measured), (bound), true, __FILE__, __LINE__)
#define SKIP(why) ::camclip::test::skip(__FILE__, __LINE__, (why))
