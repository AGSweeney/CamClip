// CamClip v1. SPDX-License-Identifier: MIT
//
// G16: a result with Status::Fallback is the safe substitute
// and holds G1, G2 and G12. The tests of P19 (B6, L8, O8, SW6) check that each
// substitute is the right one; this test checks the three guarantees on every substitute itself.
// The checks of the library are made to fail on purpose (the test hooks of the drivers), so that
// every operation with a Fallback returns one, on realistic input: a pocket with islands and
// arcs, a plate with a square hole, a lathe profile, a turning insert along a path with an arc.
//
//   G16.1 G1 on a Fallback result: loops not closed, with fewer than two vertices, or with a
//         coordinate or bulge that is not finite (consecutive segments share one stored point
//         by the representation, so a closed loop of finite vertices holds G1).
//   G16.2 G2 on a Fallback result: | |start - centre| - |end - centre| | of every arc (in long
//         double), in units of the bound of G2: 2 ulp of the
//         radius + 4 ulp of the largest coordinate (as t_path and openoffset_oracle.h).
//   G16.3 G12 on a Fallback result: the smallest |area| / (eps length) of a loop (bound: above 1).
//   G16.4 operations that did not give the Fallback the hooks force (the test would be empty).

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "arr/topology.h"
#include "camclip/camclip.h"
#include "check.h"
#include "gen.h"
#include "offset/offset_impl.h"
#include "oracle.h"

using namespace camclip;
using namespace camclip::test;

namespace {

Point P(double x, double y)
{
    Point p;
    p.x = x;
    p.y = y;
    return p;
}

struct Stats {
    long results = 0;
    long g1 = 0;
    double g2Ulp = 0.0;      // in units of the G2 bound
    double g12 = INFINITY;   // smallest |area| / (eps length)
    long loops = 0;
    long notFallback = 0;
};
Stats g_st;

double ulpOf(double x)
{
    const double a = std::fabs(x);
    return std::nextafter(a, INFINITY) - a;
}

void checkFallback(const char* what, const Region& R, const Report& rep)
{
    if (rep.status != Status::Fallback || R.status() != Status::Fallback) {
        ++g_st.notFallback;
        CHECK_MSG(false, std::string(what) + ": no Fallback");
        return;
    }
    ++g_st.results;
    const double eps = rep.eps;
    for (const Contour& c : R.contours()) {
        const Path& p = c.path;
        ++g_st.loops;
        bool finite = p.closed && p.v.size() >= 2;
        for (const Vertex& v : p.v)
            finite = finite && std::isfinite(v.p.x) && std::isfinite(v.p.y) && std::isfinite(v.bulge);
        if (!finite) {
            ++g_st.g1;
            std::printf("%s: a loop that breaks G1\n", what);
            continue;
        }
        for (std::size_t s = 0; s < p.segmentCount(); ++s) {
            ArcInfo a;
            if (!arcOf(p, s, a))
                continue;
            using L = long double;
            const L d0 = std::hypot(static_cast<L>(a.start.x) - a.centre.x, static_cast<L>(a.start.y) - a.centre.y);
            const L d1 = std::hypot(static_cast<L>(a.end.x) - a.centre.x, static_cast<L>(a.end.y) - a.centre.y);
            const double coord = std::max({std::fabs(a.start.x), std::fabs(a.start.y), std::fabs(a.end.x),
                                           std::fabs(a.end.y), std::fabs(a.centre.x), std::fabs(a.centre.y)});
            const double bound = 2.0 * ulpOf(a.radius) + 4.0 * ulpOf(coord);
            g_st.g2Ulp = std::max(g_st.g2Ulp, static_cast<double>(std::fabs(d0 - d1)) / bound);
        }
        const long double A = std::fabs(refArea(p)), L = refLength(p);
        g_st.g12 = std::min(g_st.g12, static_cast<double>(A / (static_cast<long double>(eps) * L)));
    }
}

Region regionOf(const Paths& loops)
{
    Report rep;
    const Region R = makeRegion(loops, FillRule::NonZero, Options(), &rep);
    CHECK(rep.status == Status::Ok && !R.empty());
    return R;
}

// A pocket: a rounded rectangle with three islands (a circle, a slot, a rounded rectangle).
Paths pocket(Point c, double s)
{
    Paths out;
    out.push_back(genRoundedRect(c, s, 0.7 * s, 0.2 * s));
    out.push_back(reversedCopy(genCircle(P(c.x - 0.55 * s, c.y), 0.15 * s)));
    out.push_back(reversedCopy(genSlot(P(c.x, c.y + 0.2 * s), 0.2 * s, 0.1 * s)));
    out.push_back(reversedCopy(genRoundedRect(P(c.x + 0.55 * s, c.y - 0.1 * s), 0.15 * s, 0.1 * s, 0.03 * s)));
    return out;
}

void topologyFallbacks()
{
    const Region A = regionOf(pocket(P(0, 0), 50.0));
    const Region B = regionOf(Paths{genCircle(P(30, 20), 25.0)});
    const Region C = regionOf(genPlateWithSquareHole(20, 5));
    for (BoolOp o : {BoolOp::Union, BoolOp::Intersection, BoolOp::Difference, BoolOp::Xor}) {
        detail::setTopologyCheckFailForTest(4);
        Report rep;
        const Region R = boolean(o, A, B, Options(), &rep);
        detail::setTopologyCheckFailForTest(-1);
        checkFallback("boolean", R, rep);
    }
    for (int fails : {4, 8}) {
        detail::setTopologyCheckFailForTest(fails);
        Report rep;
        const Region R = unite(std::vector<Region>{A, B, C}, Options(), &rep);
        detail::setTopologyCheckFailForTest(-1);
        checkFallback("unite(list)", R, rep);
    }
    {
        detail::setTopologyCheckFailForTest(4);
        Report rep;
        const Region R = makeRegion(pocket(P(5, 5), 0.8), FillRule::NonZero, Options(), &rep);
        detail::setTopologyCheckFailForTest(-1);
        checkFallback("makeRegion", R, rep);
    }
    {
        detail::setTopologyCheckFailForTest(4);
        Report rep;
        const Region R = boolean(BoolOp::Difference, A.paths(), B.paths(), FillRule::NonZero, Options(), &rep);
        detail::setTopologyCheckFailForTest(-1);
        checkFallback("boolean(paths)", R, rep);
    }
}

void offsetFallbacks()
{
    const Region A = regionOf(pocket(P(100, -40), 200.0));
    const Region C = regionOf(genPlateWithSquareHole(10, 2));
    for (const Region* R : {&A, &C})
        for (double d : {1.5, 12.0, -1.5}) {
            for (JoinType j : {JoinType::Round, JoinType::Miter, JoinType::Square}) {
                OffsetOptions o;
                o.join = j;
                o.check = OffsetCheck::Exact;
                detail::setOffsetCheckFailForTest(1000);
                Report rep;
                const Region O = offset(*R, d, o, &rep);
                detail::setOffsetCheckFailForTest(-1);
                checkFallback("offset", O, rep);
            }
        }
    Rng rng(1216);
    const Path profile = genLatheProfile(rng, 5, 1.0);
    Path zig = genOpen({P(0, 0), P(20, 8), P(40, -8), P(60, 8), P(10, 4)});
    zig.v[1].bulge = 0.4;
    for (const Paths& in : {Paths{profile}, Paths{zig}, Paths{profile, zig}})
        for (double hw : {0.5, 3.0}) {
            OffsetOptions o;
            o.check = OffsetCheck::Exact;
            detail::setOffsetCheckFailForTest(1000);
            Report rep;
            const Region O = offsetOpen(in, hw, o, &rep);
            detail::setOffsetCheckFailForTest(-1);
            checkFallback("offsetOpen", O, rep);
        }
}

void sweepFallbacks()
{
    // An 80 degree turning insert with nose radius 0.4 (a rhombus with rounded corners) and a disc.
    const double rn = 0.4, side = 6.0;
    const double h = 40.0 * 3.14159265358979323846 / 180.0;
    const Point tip[4] = {P(side * std::cos(h), 0), P(0, side * std::sin(h)), P(-side * std::cos(h), 0),
                          P(0, -side * std::sin(h))};
    const Region raw = regionOf(Paths{genPolygon({tip[0], tip[1], tip[2], tip[3]})});
    const Region insert = offset(offset(raw, -rn), rn);
    const Region disc = regionOf(Paths{genCircle(P(0, 0), 0.5)});
    Path path = genOpen({P(0, 0), P(10, -3), P(12, 4), P(30, 4)});
    path.v[1].bulge = 0.3;
    for (const Region* S : {&insert, &disc}) {
        detail::setTopologyCheckFailForTest(4);
        detail::setOffsetCheckFailForTest(4);
        Report rep;
        const Region W = sweep(*S, path, Options(), &rep);
        detail::setTopologyCheckFailForTest(-1);
        detail::setOffsetCheckFailForTest(-1);
        checkFallback("sweep", W, rep);
    }
}

} // namespace

int main()
{
    topologyFallbacks();
    offsetFallbacks();
    sweepFallbacks();
    std::printf("G16: %ld Fallback results, %ld loops\n", g_st.results, g_st.loops);
    GUARANTEE("G16.1 G1 on Fallback results: loops not closed or not finite", static_cast<double>(g_st.g1), 0.0);
    GUARANTEE("G16.2 G2 on Fallback results: arc end radii differ / (2 ulp r + 4 ulp xy)", g_st.g2Ulp, 1.0);
    if (g_st.loops > 0)
        GUARANTEE_AT_LEAST("G16.3 G12 on Fallback results: smallest |area| / (eps length)", g_st.g12, 1.0);
    GUARANTEE("G16.4 operations without the forced Fallback", static_cast<double>(g_st.notFallback), 0.0);
    return finish();
}
