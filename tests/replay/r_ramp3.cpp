// CamClip 1.1. SPDX-License-Identifier: MIT
//
// EXPERIMENTAL: consumer fixtures for ramps, helices and curved cutters
// (camclip/experimental/ramp3.h), the evidence for the promotion gate of the experimental
// layer: bounded error against closed forms, resources (slabs, time) reported, and moves that
// the supported cutStock refuses.
//
//   X1 helical bore: a flat end and a bull nose down a helix of three turns, then a full circle
//      at the bottom: the exact removal is the band (or disc) of the final circle over the whole
//      depth; removed <= exact <= removed + uncertain
//   X2 zig-zag ramp entry: a bull nose ramping back and forth along a slot to its depth, then a
//      level pass: every ramp lies inside the final slot, so the exact removal is the slot
//   X3 ball-end slot entered by one ramp: as X2 with a ball
//   X4 the supported cutStock refuses each fixture (NotConstantLevel) and leaves the stock
//      unchanged; the experimental layer accepts it
//   X5 the budgets: halving the step about halves the uncertain volume of each fixture (the
//      stock the outer bounds cover that the cut keeps), which is at most the unresolved one
//
// Time budget: under 1 minute on the slowest host (about 6 s on a desktop x86-64).

#include <chrono>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "camclip/camclip3d.h"
#include "camclip/experimental/ramp3.h"
#include "check.h"

using namespace camclip;
using namespace camclip::experimental;

namespace {

const long double kPi = 3.141592653589793238462643383279502884L;

LayeredSolid block(double half, double zlo, double zhi)
{
    Path sq;
    sq.moveTo(Point{-half, -half});
    sq.lineTo(Point{half, -half});
    sq.lineTo(Point{half, half});
    sq.lineTo(Point{-half, half});
    sq.close();
    return *extrude(makeRegion(sq), zlo, zhi).value;
}

// The integral of rho(u) for u in [0, D] (D >= hc), from the closed forms.
long double rhoIntegral(const Tool3& t, long double D)
{
    const long double r = t.radius;
    switch (t.profile) {
    case CutterProfile3::FlatEnd:
        return r * D;
    case CutterProfile3::BallEnd:
        return kPi * r * r / 4 + r * (D - r);
    case CutterProfile3::BullNose: {
        const long double c = t.corner;
        return (r - c) * c + kPi * c * c / 4 + r * (D - c);
    }
    case CutterProfile3::Drill: {
        const long double hc = r / std::tan((long double)t.angle / 2);
        return r * hc / 2 + r * (D - hc);
    }
    }
    return 0;
}

// The volume of the tool's own solid up to height D above its tip (D >= hc).
long double toolVolume(const Tool3& t, long double D)
{
    const long double r = t.radius;
    switch (t.profile) {
    case CutterProfile3::FlatEnd:
        return kPi * r * r * D;
    case CutterProfile3::BallEnd:
        return 2 * kPi * r * r * r / 3 + kPi * r * r * (D - r);
    case CutterProfile3::BullNose: {
        const long double c = t.corner;
        return kPi * ((r - c) * (r - c) * c + kPi / 2 * (r - c) * c * c + 2 * c * c * c / 3) + kPi * r * r * (D - c);
    }
    case CutterProfile3::Drill: {
        const long double hc = r / std::tan((long double)t.angle / 2);
        return kPi * r * r * hc / 3 + kPi * r * r * (D - hc);
    }
    }
    return 0;
}

// A straight slot of length S at depth D below the top: the tool's solid at one end and the
// section 2 integral(rho) swept along S.
long double slotVolume(const Tool3& t, long double S, long double D)
{
    return toolVolume(t, D) + S * 2 * rhoIntegral(t, D);
}

// The cut of one fixture: the path through cutPathBounded on a block, against exact.
void runFixture(const char* name, const Path3& path, const std::vector<bool>& cutting, const Tool3& tool,
                long double exact)
{
    double prevUnresolved = 0.0;
    for (double step : {0.2, 0.1}) {
        camclip::test::setContext(std::string(name) + " step " + std::to_string(step));
        LayeredSolid s = block(40, -30, 0);
        const double v0 = *volume(s).value;
        RampOptions3 ro;
        ro.step = step;
        const auto t0 = std::chrono::steady_clock::now();
        const auto r = cutPathBounded(s, path, cutting, tool, ro);
        const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        if (!CHECK(r.hasValue()))
            return;
        const long double removed = v0 - *volume(s).value;
        const long double unres = r.value->uncertainVolume;
        const long double tol = 1e-9L * v0;
        CHECK_MSG(removed <= exact + tol, "removed above the exact removal");
        CHECK_MSG(removed + unres >= exact - tol, "removed + uncertain below the exact removal");
        CHECK(r.value->uncertainVolume <= r.value->unresolvedVolume + tol);
        if (prevUnresolved > 1e-6 * v0)
            CHECK_MSG(unres < 0.7 * prevUnresolved && unres > 0.3 * prevUnresolved,
                      "unresolved volume not about halved: " + std::to_string(double(unres / prevUnresolved)));
        prevUnresolved = double(unres);
        std::printf("%-22s step %-5g removed %10.4f exact %10.4f (missing %.3f%%) uncertain %9.4f  slabs %5zu  "
                    "stock slabs %4zu  %.2f s\n",
                    name, step, double(removed), double(exact), double(100 * (exact - removed) / exact),
                    double(unres), r.value->slabs, s.size(), sec);
        std::fflush(stdout);
    }
    // X4: the supported layer refuses the path; the stock is unchanged.
    camclip::test::setContext(std::string(name) + " cutStock");
    LayeredSolid s = block(40, -30, 0);
    const LayeredSolid before = s;
    Cutter3 c;
    c.radius = tool.radius;
    c.length = tool.length;
    const auto refused = cutStock(s, path, cutting, c);
    CHECK(!refused.hasValue() && refused.status == Status3::Unsupported && refused.reason == Reason3::NotConstantLevel);
    CHECK(s == before);
}

Tool3 flat(double r, double L)
{
    Tool3 t;
    t.radius = r;
    t.length = L;
    return t;
}

Tool3 bull(double r, double c, double L)
{
    Tool3 t = flat(r, L);
    t.profile = CutterProfile3::BullNose;
    t.corner = c;
    return t;
}

Tool3 ball(double r, double L)
{
    Tool3 t = flat(r, L);
    t.profile = CutterProfile3::BallEnd;
    t.corner = r;
    return t;
}

// X1: down a helix of radius R about the origin, three turns from z = 1 to -D, then a full
// circle at -D.
void helicalBore(const char* name, const Tool3& tool, double R, double D)
{
    std::vector<Segment3> segs;
    segs.push_back(*arc3(Point3{R, 0, 1}, Point3{R, 0, -D}, Point3{0, 0, 0}, false, 3).value);
    segs.push_back(*arc3(Point3{R, 0, -D}, Point3{R, 0, -D}, Point3{0, 0, 0}, false, 1).value);
    const Path3 path = *makePath3(Frame3(), segs).value;
    const long double r = tool.radius;
    // The final circle's removal: the revolved section of the tool about the axis at distance R.
    // For a flat end: the band (or disc) times D. For a bull nose with R >= r: Pappus on the
    // section 2 integral(rho) at the centroid... computed here by the revolved section.
    long double exact = 0;
    if (tool.profile == CutterProfile3::FlatEnd) {
        exact = R <= r ? kPi * (R + r) * (R + r) * D : kPi * ((R + r) * (R + r) - (R - r) * (R - r)) * D;
    } else {
        // R >= r: the revolved section {(x, u): |x - R| <= rho(u)}, by Pappus per height:
        // the area at height u is pi ((R + rho)^2 - (R - rho)^2) = 4 pi R rho(u).
        exact = 4 * kPi * R * rhoIntegral(tool, D);
    }
    runFixture(name, path, {true, true}, tool, exact);
}

// X2, X3: ramps back and forth along y = 0 between x = -A and x = A down to -D in n passes,
// then a level pass at -D back over the slot.
void rampedSlot(const char* name, const Tool3& tool, double A, double D, int passes)
{
    std::vector<Segment3> segs;
    double x = -A, z = 1;
    for (int i = 1; i <= passes; ++i) {
        const double nx = (i % 2) ? A : -A;
        const double nz = 1 - (D + 1) * i / passes;
        segs.push_back(*line3(Point3{x, 0, z}, Point3{nx, 0, nz}).value);
        x = nx;
        z = nz;
    }
    segs.push_back(*line3(Point3{x, 0, -D}, Point3{-x, 0, -D}).value);
    const Path3 path = *makePath3(Frame3(), segs).value;
    runFixture(name, path, std::vector<bool>(segs.size(), true), tool, slotVolume(tool, 2 * A, D));
}

} // namespace

int main(int argc, char** argv)
{
    (void)camclip::test::parseArgs(argc, argv, 1, 1);
    helicalBore("X1 bore, flat R < r", flat(3, 20), 2, 8);
    helicalBore("X1 bore, flat R > r", flat(3, 20), 5, 8);
    helicalBore("X1 bore, bull R > r", bull(3, 1, 20), 5, 8);
    rampedSlot("X2 ramped slot, bull", bull(3, 1, 20), 15, 6, 4);
    rampedSlot("X3 ramped slot, ball", ball(3, 20), 15, 6, 2);
    camclip::test::setContext("");
    return camclip::test::finish();
}
