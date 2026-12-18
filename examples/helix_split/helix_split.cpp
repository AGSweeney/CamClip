// CamClip 1.1. SPDX-License-Identifier: MIT
//
// A three-turn descending helix split at a level: both pieces measured, the original recovered
// from them without tessellation (docs/geometry3d.md V7, V8). See README.md.
//
//   helix_split [level]      the level along the axis, default -6
//
// Exit status 0 when every check passes.

#include <cmath>
#include <cstdio>
#include <cstdlib>

#include "camclip/camclip3d.h"

using namespace camclip;

namespace {

int failures = 0;

void check(bool ok, const char* what)
{
    std::printf("  %-58s %s\n", what, ok ? "ok" : "FAILED");
    if (!ok)
        ++failures;
}

void print(const char* name, Point3 p) { std::printf("  %-10s (%.17g, %.17g, %.17g)\n", name, p.x, p.y, p.z); }

} // namespace

int main(int argc, char** argv)
{
    const double pi = 3.14159265358979323846;
    const double level = argc > 1 ? std::strtod(argv[1], nullptr) : -6.0;

    // Radius 10 about +Z through the origin, from (10, 0, 0), three whole turns counter-clockwise
    // (sweep 6 pi), rise -12: the end is the start 12 lower, so the turns are given explicitly.
    const Result3<Segment3> helix = arc3(Point3{10, 0, 0}, Point3{10, 0, -12}, Point3{0, 0, 0}, false, 3);
    if (!helix.hasValue()) {
        std::printf("arc3: %s (%s)\n", statusText(helix.status), reasonText(helix.reason));
        return 1;
    }
    const Result3<HelixForm3> form = helixForm(*helix.value);
    const Result3<double> whole = length(*helix.value);
    std::printf("helix: radius %.17g, sweep %.17g (6 pi %.17g), rise %.17g, length %.17g\n", form.value->radius,
                form.value->sweep, 6 * pi, form.value->rise, *whole.value);
    std::printf("  tolerances: length %g, angle %g, parameter %g\n", whole.tolerance.length, whole.tolerance.angle,
                whole.tolerance.parameter);

    const Result3<std::pair<Segment3, Segment3>> parts = splitAtLevel(*helix.value, level);
    if (!parts.hasValue()) {
        std::printf("splitAtLevel(%g): %s (%s)\n", level, statusText(parts.status), reasonText(parts.reason));
        return 1;
    }
    const Segment3& a = parts.value->first;
    const Segment3& b = parts.value->second;
    const double eps = parts.tolerance.length;
    print("split at", a.end());
    const Result3<double> la = length(a), lb = length(b);
    std::printf("  pieces: %d + %d whole turns, lengths %.17g and %.17g\n", a.turns(), b.turns(), *la.value,
                *lb.value);

    std::printf("checks (length tolerance %g):\n", eps);
    check(a.end() == b.start(), "the pieces share the split point bit for bit");
    check(a.end().z == level, "the split point is at the level bit for bit");
    if (level == -6.0) {
        // The level half way down is half the sweep: 3 pi, opposite the start.
        const double off = distance(a.end(), Point3{-10, 0, -6});
        std::printf("  distance of the split point from (-10, 0, -6): %.3g\n", off);
        check(off <= eps / 4, "the split point is (-10, 0, -6) within epsL / 4");
        const double half = std::hypot(30 * pi, 6.0);
        std::printf("  hypot(30 pi, 6) = %.17g\n", half);
        check(std::fabs(*la.value - half) <= 32 * 0x1p-53 * half + eps / 4, "first piece: hypot(30 pi, 6)");
        check(std::fabs(*lb.value - half) <= 32 * 0x1p-53 * half + eps / 4, "second piece: hypot(30 pi, 6)");
    }
    check(std::fabs(*la.value + *lb.value - *whole.value) <= 64 * 0x1p-53 * *whole.value,
          "the two lengths add up to the whole");

    const Result3<Segment3> joined = join(a, b);
    check(joined.hasValue() && *joined.value == *helix.value, "join(pieces) is the original bit for bit");
    const Segment3 back = reversed(reversed(*helix.value));
    check(back == *helix.value, "reversed twice is the original bit for bit");

    std::printf("%s\n", failures == 0 ? "all checks passed" : "CHECKS FAILED");
    return failures == 0 ? 0 : 1;
}
