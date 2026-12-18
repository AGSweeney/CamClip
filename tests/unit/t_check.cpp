// CamClip v1. SPDX-License-Identifier: MIT
//
// The harness itself (tests/support/check.h). A harness that cannot fail would make
// every later gate worthless, so this test makes checks fail on purpose, verifies that each
// failure is counted and reported, then restores the counters and reports its own result.

#include <algorithm>
#include <cmath>
#include <limits>

#include "check.h"

using namespace camclip::test;

int main(int argc, char** argv)
{
    const Args args = parseArgs(argc, argv, 7, 3);
    CHECK(args.seed == 7 || argc > 1);
    CHECK(args.count == 3 || argc > 2);

    // ---- Part 1: checks that must fail. Run on a scratch state.
    const State saved = state();
    state() = State();
    std::printf("-- the FAIL lines up to the next marker are intended --\n");

    const bool r1 = CHECK(1 + 1 == 3);
    const bool r2 = CHECK(1 + 1 == 2);
    const bool r3 = CHECK_NEAR(1.0, 1.1, 0.05);
    const bool r4 = CHECK_NEAR(1.0, 1.04, 0.05);
    const bool r5 = CHECK_NEAR(std::numeric_limits<double>::quiet_NaN(), 1.0, 1e9);
    const bool r6 = CHECK_MSG(false, std::string("with a message"));
    const bool r7 = GUARANTEE("at most", 2.0, 1.0);
    const bool r8 = GUARANTEE("at most", 0.25, 1.0);
    const bool r9 = GUARANTEE("at most", 0.5, 1.0);
    const bool r10 = GUARANTEE_AT_LEAST("at least", 0.9, 1.0);
    const bool r11 = GUARANTEE_AT_LEAST("at least", 4.0, 1.0);
    const bool r12 = GUARANTEE("exact", 0.0, 0.0);
    const bool r13 = GUARANTEE("exact", 1e-300, 0.0);
    const bool r14 = GUARANTEE("nan", std::numeric_limits<double>::quiet_NaN(), 1.0);
    // Equal infinities are near at every tolerance (inf - inf is NaN); opposite ones are not.
    const double inf = std::numeric_limits<double>::infinity();
    const bool r15 = CHECK_NEAR(inf, inf, 0.0);
    const bool r16 = CHECK_NEAR(inf, -inf, 1e300);
    printGuarantees();
    const int failingExit = finish();

    State scratch = state();
    state() = State();
    const int emptyExit = finish();            // nothing checked, nothing skipped: a failure
    SKIP("an intended skip");
    const int skippedExit = finish();          // nothing checked but a skip was declared: passes
    // More failures than are printed: all are counted.
    state() = State();
    for (long i = 0; i < maxPrintedFailures + 25; ++i)
        CHECK(i < 0);
    const State flood = state();

    std::printf("-- end of the intended FAIL lines --\n");
    state() = saved;

    // ---- Part 2: what part 1 must have done.
    CHECK(!r1 && r2 && !r3 && r4 && !r5 && !r6);
    CHECK(!r7 && r8 && r9 && !r10 && r11 && r12 && !r13 && !r14);
    CHECK(r15 && !r16);
    CHECK(scratch.checks == 16);
    CHECK(scratch.failures == 9);
    CHECK(failingExit != 0);
    CHECK(emptyExit != 0);
    CHECK(skippedExit == 0);
    CHECK(flood.checks == maxPrintedFailures + 25 && flood.failures == maxPrintedFailures + 25);

    // The worst case is kept per guarantee, not the last case.
    const GuaranteeRecord& most = scratch.guarantees["at most"];
    CHECK(most.cases == 3 && most.violations == 1 && !most.atLeast);
    CHECK(most.worstMeasured == 2.0 && most.worstBound == 1.0 && std::isinf(most.worstUsed));
    const GuaranteeRecord& least = scratch.guarantees["at least"];
    CHECK(least.cases == 2 && least.violations == 1 && least.atLeast);
    CHECK(least.worstMeasured == 0.9);
    const GuaranteeRecord& exact = scratch.guarantees["exact"];
    CHECK(exact.cases == 2 && exact.violations == 1);
    CHECK(scratch.guarantees["nan"].violations == 1);

    // Without violations: the worst case is the one that uses most of the bound.
    state() = State();
    GUARANTEE("g", 0.25, 1.0);
    GUARANTEE("g", 3.0, 4.0);      // 0.75 of its bound: the worst
    GUARANTEE("g", 0.5, 1.0);
    GUARANTEE_AT_LEAST("h", 4.0, 1.0);
    GUARANTEE_AT_LEAST("h", 1.25, 1.0);   // 0.8 of the way down to its bound: the worst
    GUARANTEE_AT_LEAST("h", 2.0, 1.0);
    scratch = state();
    state() = saved;
    CHECK(scratch.failures == 0 && scratch.checks == 6);
    CHECK(scratch.guarantees["g"].worstMeasured == 3.0 && scratch.guarantees["g"].worstBound == 4.0);
    CHECK_NEAR(scratch.guarantees["g"].worstUsed, 0.75, 1e-15);
    CHECK(scratch.guarantees["h"].worstMeasured == 1.25);
    CHECK_NEAR(scratch.guarantees["h"].worstUsed, 0.8, 1e-15);
    CHECK(fractionUsed(false, 0.0, 0.0, true) == 0.0);
    CHECK(std::isinf(fractionUsed(false, 1.0, 0.0, false)));

    // Bounds and measurements of either sign: the worst case is still the one nearest the
    // bound, not the first one. A margin "distance - |delta| >= 0" is the natural form of a
    // guarantee like G4, and its fraction of the bound does not exist.
    state() = State();
    GUARANTEE_AT_LEAST("margin >= 0", 5.0, 0.0);
    GUARANTEE_AT_LEAST("margin >= 0", 1e-12, 0.0);
    GUARANTEE_AT_LEAST("margin >= 0", 3.0, 0.0);
    GUARANTEE_AT_LEAST("deficit >= -1", 8.0, -1.0);
    GUARANTEE_AT_LEAST("deficit >= -1", -0.999, -1.0);
    GUARANTEE_AT_LEAST("deficit >= -1", -0.5, -1.0);
    GUARANTEE("overshoot <= 0", -5.0, 0.0);
    GUARANTEE("overshoot <= 0", -1e-12, 0.0);
    GUARANTEE("overshoot <= 0", -2.0, 0.0);
    GUARANTEE("signed <= 1", -7.0, 1.0);
    GUARANTEE("signed <= 1", -0.5, 1.0);
    GUARANTEE("signed <= 1", -3.0, 1.0);
    GUARANTEE("below <= -2", -8.0, -2.0);
    GUARANTEE("below <= -2", -2.5, -2.0);
    GUARANTEE("below <= -2", -4.0, -2.0);
    GUARANTEE("exact then slack", -4.0, 0.0);
    GUARANTEE("exact then slack", 0.0, 0.0);       // at the bound: the worst
    GUARANTEE("exact then slack", -1e-300, 0.0);
    // Bounds that differ from case to case, one of them 0.
    GUARANTEE("mixed", 0.5, 1.0);
    GUARANTEE("mixed", -3.0, 0.0);
    GUARANTEE("mixed", 1.8, 2.0);                  // 0.9 of its bound: the worst
    GUARANTEE("mixed", -1e-9, 0.0);
    // Equal fractions: the smaller margin.
    GUARANTEE("tie", 5.0, 10.0);
    GUARANTEE("tie", 0.5, 1.0);
    printGuarantees();
    scratch = state();
    state() = State();
    std::printf("-- the FAIL lines up to the next marker are intended --\n");
    // Among violations the largest is kept, and NaN is worse than any number.
    GUARANTEE("violations", 1.5, 1.0);
    GUARANTEE("violations", 9.0, 1.0);
    GUARANTEE("violations", 2.0, 1.0);
    GUARANTEE("violations", 0.5, 1.0);
    GUARANTEE_AT_LEAST("violations below", -1.0, 0.0);
    GUARANTEE_AT_LEAST("violations below", -6.0, 0.0);
    GUARANTEE_AT_LEAST("violations below", 1.0, 0.0);
    GUARANTEE("nan last", 3.0, 1.0);
    GUARANTEE("nan last", std::numeric_limits<double>::quiet_NaN(), 1.0);
    GUARANTEE("nan last", 4.0, 1.0);
    std::printf("-- end of the intended FAIL lines --\n");
    State violated = state();
    state() = saved;
    CHECK(scratch.failures == 0 && scratch.checks == 24);
    CHECK(scratch.guarantees["margin >= 0"].worstMeasured == 1e-12);
    CHECK(scratch.guarantees["margin >= 0"].worstMargin == 1e-12);
    CHECK(scratch.guarantees["deficit >= -1"].worstMeasured == -0.999);
    CHECK_NEAR(scratch.guarantees["deficit >= -1"].worstUsed, 0.999, 1e-15);
    CHECK(scratch.guarantees["overshoot <= 0"].worstMeasured == -1e-12);
    CHECK(scratch.guarantees["signed <= 1"].worstMeasured == -0.5);
    CHECK(scratch.guarantees["signed <= 1"].worstUsed == -0.5);
    CHECK(scratch.guarantees["below <= -2"].worstMeasured == -2.5);
    CHECK_NEAR(scratch.guarantees["below <= -2"].worstUsed, 0.8, 1e-15);
    CHECK(scratch.guarantees["exact then slack"].worstMeasured == 0.0);
    CHECK(scratch.guarantees["exact then slack"].worstMargin == 0.0);
    CHECK(scratch.guarantees["mixed"].worstMeasured == 1.8 && scratch.guarantees["mixed"].worstBound == 2.0);
    CHECK(scratch.guarantees["tie"].worstMeasured == 0.5 && scratch.guarantees["tie"].worstBound == 1.0);
    CHECK(violated.failures == 8 && violated.checks == 10);
    CHECK(violated.guarantees["violations"].worstMeasured == 9.0);
    CHECK(violated.guarantees["violations"].violations == 3);
    CHECK(violated.guarantees["violations below"].worstMeasured == -6.0);
    CHECK(std::isnan(violated.guarantees["nan last"].worstMeasured));
    CHECK(fractionUsed(true, 0.0, 0.0, true) == 0.0);
    CHECK(fractionUsed(true, 4.0, -1.0, true) == -4.0 && fractionUsed(false, -4.0, -1.0, true) == 0.25);

    // The worst of the measures of a GUARANTEE keeps a NaN (std::max(w, NaN) is w: a NaN term
    // of Z22.2 passed), and an error in units of a tolerance of 0 is 0 when exact and inf
    // otherwise, not 0 / 0.
    {
        const double nan = std::numeric_limits<double>::quiet_NaN();
        long helperFaults = 0;
        helperFaults += std::max(0.5, nan) == 0.5 ? 0 : 1;   // the defect worseOf removes
        helperFaults += std::isnan(worseOf(0.5, nan)) ? 0 : 1;
        helperFaults += std::isnan(worseOf(worseOf(0.0, nan), 7.0)) ? 0 : 1;
        helperFaults += worseOf(0.5, 0.25) == 0.5 && worseOf(0.25, 0.5) == 0.5 && worseOf(0.0, inf) == inf ? 0 : 1;
        helperFaults += inUnits(0.0, 0.0) == 0.0 ? 0 : 1;
        helperFaults += inUnits(1e-300, 0.0) == inf ? 0 : 1;
        helperFaults += std::isnan(inUnits(nan, 0.0)) && std::isnan(inUnits(nan, 1.0)) && std::isnan(inUnits(0.0, nan)) ? 0 : 1;
        helperFaults += inUnits(1.0, 4.0) == 0.25 ? 0 : 1;
        GUARANTEE("harness: worseOf and inUnits faults (NaN kept, tolerance 0)", static_cast<double>(helperFaults), 0.0);
    }

    // A guarantee of this test, so that the report line is exercised once for real.
    GUARANTEE("harness: failures that went uncounted",
              static_cast<double>(14 - 6 - 8) + static_cast<double>(flood.checks - flood.failures),
              0.0);
    return finish();
}
