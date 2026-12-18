// CamClip v1. SPDX-License-Identifier: MIT
//
// The timing gates (G8 among them), one rule for all of them. Header only.
//
// A budget is a time of optimised code on the reference PC with nothing else running.
// Load (other processes, a lower clock, a slower core of the processor) only ever lengthens a
// time. So:
//
//   - a time within its budget shows that the code meets it, on any host and under any load: the
//     gate is decided (passed) wherever CAMCLIP_TIMING_GATES is on;
//   - a time over its budget fails the test wherever the host may be the quiet reference PC: the
//     fastest run of the reference loop next to the measurement (between its timed runs, never
//     inside one) took at most kQuietSlowdown times kReferenceMs, a bound that every core of that
//     PC meets with nothing else running, the efficiency cores included. Over its budget on a
//     host slower than that (a slower x86 host under load: every reference loop 4.4 times slower,
//     B3.8 at 283 ms of 200), the time cannot tell the code's cost from the load: it
//     is printed against the budget and a SKIP records that the gate was not decided.
//
// With CAMCLIP_TIMING_GATES off (the default; any host but the reference PC, and Debug and paranoid
// builds) every time is printed against its budget and a SKIP is recorded. The budget is never
// scaled. The reference loop does not enter the
// measured time (a burst of load on the reference must not lower a measure).
#pragma once

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>

#include "check.h"
#include "gen.h"

namespace camclip {
namespace test {

// The fastest time of referenceLoop() on the reference PC, nothing else running (t_boxtree 0 0
// calibrate): 4.8116 to 4.8271 ms in 5 calibrations of the copy in t_boxtree, 4.8139 to 4.8198
// ms in 5 of the one in gen.cpp.
constexpr double kReferenceMs = 4.81;
// A host whose fastest reference loop is slower than this many times kReferenceMs is not the
// quiet reference PC. The reference PC (an i9-14900T) has two kinds of core, and the scheduler
// runs a test on either: pinned to one core with nothing else running (start /affinity), the
// fastest of 7 loops reads 1.02 to 1.08 on every performance core tried and 2.514 to 2.554 on
// every efficiency core. A time over its budget there must fail on either core, so the bound
// is above the efficiency cores with a margin of 17 % for their noise.
// (A bound of 1.5 would leave a test on an efficiency core of the quiet PC undecided.)
constexpr double kQuietSlowdown = 3.0;

// One run of the reference loop (gen.cpp, referenceLoopMs: compiled once for every test), in ms.
inline double referenceLoop() { return referenceLoopMs(); }

// The fastest of `runs` reference loops over kReferenceMs: how many times slower than the quiet
// reference PC the host is now (at least that much slower in every run).
inline double hostSlowdown(int runs = 7)
{
    double best = HUGE_VAL;
    for (int i = 0; i < runs; ++i)
        best = std::min(best, referenceLoop());
    return best / kReferenceMs;
}

// The slowdown of the host next to a measurement: sample() between the timed runs of the
// measurement (before the first, between each two, after the last; never inside one), and
// slowdown() is the fastest of all the samples over kReferenceMs. The fastest is the reading most
// like the quiet PC, so a burst of load on some samples never takes the decision away.
struct SlowdownProbe {
    double best = HUGE_VAL;
    void sample(int runs = 2)
    {
        for (int i = 0; i < runs; ++i)
            best = std::min(best, referenceLoop());
    }
    double slowdown() const { return best / kReferenceMs; }
};

enum class TimingVerdict { Decide, GatesOff, Loaded };

// Whether a time decides its gate (the rule above). A NaN time decides (and fails); a NaN
// slowdown is not quiet.
inline TimingVerdict timingVerdict(bool gatesOn, double slowdown, double measured, double budget)
{
    if (!gatesOn)
        return TimingVerdict::GatesOff;
    if (!(measured > budget) || slowdown <= kQuietSlowdown)
        return TimingVerdict::Decide;
    return TimingVerdict::Loaded;
}

// One timing gate: GUARANTEE(id, measured, budget) when the verdict is Decide; otherwise the
// time is printed against the budget and a SKIP with the reason is recorded. `slowdown` is the
// host's slowdown measured next to the time (hostSlowdown(), or the fastest reference loop of
// the rounds of the measurement).
inline void timingGateAs(TimingVerdict v, const std::string& id, double measured, double budget, double slowdown,
                         const char* file, int line)
{
    if (v == TimingVerdict::Decide) {
        std::printf("%s: %.6g against %.6g, decided (slowdown of the host next to it %.2f)\n", id.c_str(), measured,
                    budget, slowdown);
        guarantee(id.c_str(), measured, budget, false, file, line);
        return;
    }
    std::printf("%s: %.6g against %.6g: %s (slowdown of the host %.2f; %s)\n", id.c_str(), measured, budget,
                measured <= budget ? "within" : "OVER", slowdown,
                v == TimingVerdict::GatesOff ? "timing gates off" : "host not quiet");
    skip(file, line,
         id + (v == TimingVerdict::GatesOff
                   ? std::string(": timing gate not decided, CAMCLIP_TIMING_GATES off (reported above)")
                   : ": over its budget on a host " + std::to_string(slowdown) +
                         " times slower than the quiet reference PC (over " + std::to_string(kQuietSlowdown) +
                         "): not decided (reported above)"));
}

inline void timingGate(const std::string& id, double measured, double budget, double slowdown, const char* file,
                       int line)
{
    timingGateAs(timingVerdict(timingGates(), slowdown, measured, budget), id, measured, budget, slowdown, file, line);
}

} // namespace test
} // namespace camclip

#define TIMING_GATE(id, measured, budget, slowdown) \
    ::camclip::test::timingGate((id), (measured), (budget), (slowdown), __FILE__, __LINE__)
