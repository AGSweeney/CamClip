// CamClip v1. SPDX-License-Identifier: MIT
//
// Module core: path builders, the centre form (arcTo, arcOf), shapes, transforms,
// reversal, stamping, splitArcs and the input normalisation.
//
//   G2     both ends of an arc at the same distance from the centre arcOf reports, measured
//          in Real: for an arc about the origin against 2 units in the last place of
//          the radius (the bound of 9.3), and anywhere against 2 units of the radius plus 4
//          units of the largest coordinate
//   A1.x   arcTo / arcOf round trip of consistent arcs: bulge, radius, centre
//   A2.x   arcTo with an inconsistent centre: the bulge rule
//   A3.x   the 6-decimal encoding: built with arcTo, compared with the generator's rule
//   T1.x   transforms: measures scale, quarter turns and powers of two are exact
//   N1.x   normalized: what comes out is in the form 3.2 promises, and is the same shape

#include <cmath>
#include <limits>
#include <vector>

#include "camclip/measure.h"
#include "camclip/options.h"
#include "camclip/types.h"
#include "check.h"
#include "core/pathops.h"
#include "gen.h"
#include "oracle.h"

using namespace camclip;
using namespace camclip::test;

namespace {

const double kPi = 3.14159265358979323846;
const double kInf = std::numeric_limits<double>::infinity();

Point pt(double x, double y)
{
    Point p;
    p.x = x;
    p.y = y;
    return p;
}

double ulp(double x)
{
    x = fabs(x);
    return std::nextafter(x, kInf) - x;
}

double hyp(Point a, Point b)
{
    return hypot(a.x - b.x, a.y - b.y);
}

Real hypL(Point a, Point b)
{
    return hypot(static_cast<Real>(a.x) - b.x, static_cast<Real>(a.y) - b.y);
}

bool samePoint(Point a, Point b)
{
    return a.x == b.x && a.y == b.y;
}

bool sameTagValues(const Tag& a, const Tag& b)
{
    return a.path == b.path && a.seg == b.seg && a.user == b.user && a.kind == b.kind &&
           a.flags == b.flags;
}

double largestCoordinate(const ArcInfo& a)
{
    double s = 0.0;
    for (double x : {a.start.x, a.start.y, a.end.x, a.end.y, a.centre.x, a.centre.y})
        s = fmax(s, fabs(x));
    return s;
}

Tag tagOf(int path, int seg, int user)
{
    Tag t;
    t.path = path;
    t.seg = seg;
    t.user = user;
    return t;
}

// ------------------------------------------------------------------------------ builders

void builders()
{
    Path empty;
    CHECK(empty.empty() && empty.segmentCount() == 0);

    Path p;
    p.lineTo(pt(1, 2));                          // on an empty path: the start
    CHECK(p.v.size() == 1 && p.segmentCount() == 0 && !p.closed);
    p.lineTo(pt(4, 2), tagOf(7, 0, 11)).bulgeTo(pt(4, 6), 0.5, tagOf(7, 1, 12)).lineTo(pt(1, 2));
    CHECK(p.v.size() == 4 && p.segmentCount() == 3);
    CHECK(!p.isArc(0) && p.isArc(1) && !p.isArc(2));
    CHECK(samePoint(p.start(1), pt(4, 2)) && samePoint(p.end(1), pt(4, 6)));
    CHECK(p.tag(0).path == 7 && p.tag(0).user == 11 && p.tag(1).seg == 1 && p.tag(1).user == 12);
    CHECK(p.v[1].bulge == 0.5);
    p.close();                                   // the repeated closing point goes
    CHECK(p.closed && p.v.size() == 3 && p.segmentCount() == 3);
    CHECK(samePoint(p.end(2), pt(1, 2)) && samePoint(p.start(2), pt(4, 6)));
    CHECK(p.tag(2).path == -1);                  // the default tag of the last lineTo

    Path q;
    q.moveTo(pt(0, 0)).lineTo(pt(1, 0)).lineTo(pt(1, 1)).close();   // no repeated point
    CHECK(q.closed && q.v.size() == 3 && samePoint(q.end(2), pt(0, 0)));
    q.moveTo(pt(5, 5));                          // starts again
    CHECK(q.v.size() == 1 && !q.closed);

    // polyline, rect, circle.
    const Path poly = polyline({pt(0, 0), pt(2, 0), pt(2, 2), pt(0, 0)}, true);
    CHECK(poly.closed && poly.v.size() == 3);
    const Path open = polyline({pt(0, 0), pt(2, 0), pt(2, 2)}, false);
    CHECK(!open.closed && open.segmentCount() == 2);
    const Path r = rect(-1, -2, 3, 4);
    CHECK(r.closed && r.v.size() == 4 && samePoint(r.v[0].p, pt(-1, -2)));
    CHECK_NEAR(area(r), 24.0, 0.0);
    const Path c = circle(pt(2, -1), 3, tagOf(1, 2, 3));
    CHECK(c.closed && c.v.size() == 2 && samePoint(c.v[0].p, pt(-1, -1)) &&
          samePoint(c.v[1].p, pt(5, -1)));
    CHECK(c.v[0].bulge == 1.0 && c.v[1].bulge == 1.0 && c.tag(1).user == 3);
    CHECK_NEAR(area(c), kPi * 9.0, 1e-14);
    CHECK(circle(pt(0, 0), 0.0).empty() && circle(pt(0, 0), -1.0).empty());

    // stamped.
    const Path st = stamped(p, 42);
    for (std::size_t i = 0; i < st.v.size(); ++i)
        CHECK(st.v[i].tag.path == 42 && st.v[i].tag.seg == static_cast<int>(i) &&
              st.v[i].tag.user == p.v[i].tag.user && samePoint(st.v[i].p, p.v[i].p));

    // arcOf: false for a line and for a segment that does not exist.
    ArcInfo info;
    CHECK(!arcOf(p, 0, info) && arcOf(p, 1, info) && !arcOf(p, 3, info) && !arcOf(empty, 0, info));
}

// ----------------------------------------------------------------------------------- G2

void checkEquidistant(const Path& path, std::size_t seg, bool aboutOrigin)
{
    ArcInfo a;
    if (!arcOf(path, seg, a))
        return;
    const Real da = hypL(a.start, a.centre), db = hypL(a.end, a.centre);
    const double diff = static_cast<double>(fabs(da - db));
    const double coord = largestCoordinate(a);
    if (aboutOrigin)
        GUARANTEE("G2 about the origin [ulp r]", diff / ulp(a.radius), 2.0);
    GUARANTEE("G2 anywhere [2 ulp r + 4 ulp xy]", diff, 2.0 * ulp(a.radius) + 4.0 * ulp(coord));
    // The radius reported is that distance.
    GUARANTEE("G2 radius is the distance", static_cast<double>(fabs(da - a.radius)),
              4.0 * ulp(a.radius) + 4.0 * ulp(coord));
}

void equidistantEnds(Rng& rng, long count)
{
    for (long i = 0; i < count; ++i) {
        const double chord = std::exp(rng.uniform(-5.0, 5.0));
        const double ang = rng.uniform(0.0, 2.0 * kPi);
        double b = std::exp(rng.uniform(-14.0, 0.0));
        const int kind = rng.range(0, 9);
        if (kind == 0)
            b = 1.0;
        else if (kind == 1)
            b = 1.0 + rng.uniform(0.0, 20.0);    // over half a turn: input, not output
        if (rng.coin())
            b = -b;
        const int where = rng.range(0, 2);
        Point o = pt(0, 0);
        if (where == 1) {
            const double r = chord * (1.0 + b * b) / (4.0 * fabs(b));
            o = pt(rng.uniform(-r, r), rng.uniform(-r, r));
        } else if (where == 2) {
            const double m = chord * std::exp(rng.uniform(0.0, 8.0));
            o = pt(rng.uniform(-m, m), rng.uniform(-m, m));
        }
        Path p;
        p.moveTo(pt(o.x - 0.5 * chord * cos(ang), o.y - 0.5 * chord * sin(ang)));
        p.bulgeTo(pt(o.x + 0.5 * chord * cos(ang), o.y + 0.5 * chord * sin(ang)), b);
        checkEquidistant(p, 0, where == 0);
    }
}

// ----------------------------------------------------------------------- arcTo / arcOf

void arcRoundTrip(Rng& rng, long count)
{
    for (long i = 0; i < count; ++i) {
        const Point c = pt(rng.uniform(-100, 100), rng.uniform(-100, 100));
        const double r = std::exp(rng.uniform(-3.0, 6.0));
        const double a0 = rng.uniform(0.0, 2.0 * kPi);
        const double sweepAbs = rng.uniform(0.01, 2.0 * kPi - 0.01);
        const bool cw = rng.coin();
        const double a1 = cw ? a0 - sweepAbs : a0 + sweepAbs;
        const Point a = pt(c.x + r * cos(a0), c.y + r * sin(a0));
        const Point b = pt(c.x + r * cos(a1), c.y + r * sin(a1));
        double mismatch = -1.0;
        Path p;
        p.moveTo(a).arcTo(b, c, cw, tagOf(3, 4, 5), &mismatch);
        CHECK(p.v.size() == 2 && samePoint(p.v[0].p, a) && samePoint(p.v[1].p, b));
        CHECK(p.tag(0).user == 5);
        CHECK((p.v[0].bulge < 0.0) == cw);
        const double scale = fabs(c.x) + fabs(c.y) + r;
        GUARANTEE("A1.1 mismatch of a consistent arc [ulp]", mismatch / ulp(scale), 4.0);
        // The same rule written independently in the generator. The generator forms the
        // distance q of the centre from the chord as sqrt(r^2 - h^2) from a rounded r, which
        // is uncertain by ulp(r) r / q; the comparison allows it that.
        {
            const double hh = 0.5 * hyp(a, b);
            const double qq = sqrt(fabs((r - hh) * (r + hh)));
            const double ref = bulgeOfCentre(a, b, c, cw);
            const double lost = fmin(r / fmax(qq, 1e-300), 1.0 / sqrt(2.220446049250313e-16));
            GUARANTEE("A1.2 bulge against the generator [ulp, conditioned]",
                      fabs(p.v[0].bulge - ref) / (ulp(ref) * (1.0 + lost)), 4.0);
        }

        ArcInfo info;
        CHECK(arcOf(p, 0, info));
        CHECK(samePoint(info.start, a) && samePoint(info.end, b));
        // The ends are rounded to the grid of doubles, each by up to ulp(scale). The centre
        // of the circle of radius r through two points lies q = sqrt(r^2 - h^2) from their
        // chord, h half the chord: a change e of the ends or of the radius moves it by
        // e r / h across the bisector and by e r / q along it. That is the conditioning of
        // the question, not an error of the answer.
        const double h = 0.5 * hyp(a, b);
        const double q = sqrt(fabs((r - h) * (r + h)));
        const double grid = ulp(scale) * (r / h + r / fmax(q, ulp(scale)));
        GUARANTEE("A1.3 radius round trip", fabs(info.radius - r), 8.0 * (grid + ulp(r)));
        GUARANTEE("A1.4 centre round trip", hyp(info.centre, c), 16.0 * (grid + ulp(scale)));
        const double sweepRef = cw ? -sweepAbs : sweepAbs;
        GUARANTEE("A1.5 sweep round trip [rad]", fabs(info.sweep - sweepRef),
                  1e-9 + 64.0 * grid / r);
        // The start angle points from the centre to the start.
        const double sx = info.centre.x + info.radius * cos(info.startAngle);
        const double sy = info.centre.y + info.radius * sin(info.startAngle);
        GUARANTEE("A1.6 start angle", hypot(sx - a.x, sy - a.y), 8.0 * (ulp(scale) + ulp(r)));
        const double ea = info.startAngle + info.sweep;
        const double ex = info.centre.x + info.radius * cos(ea);
        const double ey = info.centre.y + info.radius * sin(ea);
        GUARANTEE("A1.7 start angle plus sweep is the end", hypot(ex - b.x, ey - b.y),
                  16.0 * (ulp(scale) + ulp(r)));
        checkEquidistant(p, 0, false);
    }
}

void arcToRule(Rng& rng, long count)
{
    for (long i = 0; i < count; ++i) {
        const Point a = pt(rng.uniform(-10, 10), rng.uniform(-10, 10));
        const Point b = pt(rng.uniform(-10, 10), rng.uniform(-10, 10));
        const Point c = pt(rng.uniform(-15, 15), rng.uniform(-15, 15));
        const bool cw = rng.coin();
        double mismatch = -1.0;
        Path p;
        p.moveTo(a).arcTo(b, c, cw, Tag(), &mismatch);
        const double ra = hyp(a, c), rb = hyp(b, c);
        const double h = 0.5 * hyp(a, b);
        CHECK(samePoint(p.v[0].p, a) && samePoint(p.v[1].p, b));        // the ends are kept
        // The reference is the exact difference, in Real, not this platform's hypot:
        // the library forms each radius as sqrt(dx^2 + dy^2), within 3 u of the truth (the
        // differences, the squares and sum, the root), and hypot is a different function.
        // Two radii and the final subtraction give 6.5 ulp of the larger radius, so 8.
        const Real exact = fabs(hypL(a, c) - hypL(b, c));
        GUARANTEE("A2.1 mismatch reported [ulp of the larger radius]",
                  static_cast<double>(fabs(static_cast<Real>(mismatch) - exact)) /
                      ulp(fmax(ra, rb)),
                  8.0);
        CHECK((p.v[0].bulge < 0.0) == cw);                              // direction from the caller
        ArcInfo info;
        CHECK(arcOf(p, 0, info));
        const double want = fmax(0.5 * (ra + rb), h);              // mean of the two distances
        GUARANTEE("A2.2 radius is the mean, relative", fabs(info.radius - want) / want, 1e-14);
        // The side of the chord is that of the given centre.
        const double sideGiven = (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x);
        const double sideOut = (b.x - a.x) * (info.centre.y - a.y) - (b.y - a.y) * (info.centre.x - a.x);
        if (fabs(sideGiven) > 1e-6 && want > h * (1.0 + 1e-9))
            CHECK(sideGiven * sideOut > 0.0);
        checkEquidistant(p, 0, false);
    }

    // The centre in the middle of the chord: a half turn exactly. (The mean of the two
    // distances cannot be less than half the chord except by rounding, and is then taken as
    // half the chord.)
    Path small;
    double mm = -1.0;
    small.moveTo(pt(0, 0)).arcTo(pt(10, 0), pt(5, 0), false, Tag(), &mm);
    CHECK(small.v[0].bulge == 1.0 && mm == 0.0);
    small.moveTo(pt(0, 0)).arcTo(pt(10, 0), pt(5, 0), true, Tag(), &mm);
    CHECK(small.v[0].bulge == -1.0);
    // A centre off the bisector: the mismatch is reported and the ends stay.
    small.moveTo(pt(0, 0)).arcTo(pt(10, 0), pt(4, 3), false, Tag(), &mm);
    CHECK_NEAR(mm, sqrt(45.0) - 5.0, 1e-15);

    // End equal to the current point: a full circle as two half arcs.
    for (int k = 0; k < 2; ++k) {
        const bool cw = k == 1;
        Path full;
        double m2 = -1.0;
        full.moveTo(pt(3, 1)).arcTo(pt(3, 1), pt(1, 1), cw, tagOf(1, 1, 9), &m2).close();
        CHECK(full.closed && full.v.size() == 2 && m2 == 0.0);
        CHECK(samePoint(full.v[0].p, pt(3, 1)) && samePoint(full.v[1].p, pt(-1, 1)));
        CHECK(full.v[0].bulge == (cw ? -1.0 : 1.0) && full.v[1].bulge == full.v[0].bulge);
        CHECK(full.tag(0).user == 9 && full.tag(1).user == 9);
        CHECK_NEAR(area(full), (cw ? -1.0 : 1.0) * kPi * 4.0, 1e-14);
        Point centre;
        double radius = 0.0;
        CHECK(isCircle(full, &centre, &radius) && samePoint(centre, pt(1, 1)) && radius == 2.0);
    }
    Path nothing;
    nothing.moveTo(pt(1, 1)).arcTo(pt(1, 1), pt(1, 1), false);
    CHECK(nothing.v.size() == 1);
}

// A 6-decimal block encoding: after it the two radii of an arc differ by
// about 1e-6. A path is taken to the centre form, rounded, and built again with arcTo.
void sixDecimals(Rng& rng, long count)
{
    double largestMismatch = 0.0;
    long arcs = 0;
    for (long i = 0; i < count; ++i) {
        const Point centre = pt(rng.uniform(-200, 200), rng.uniform(-200, 200));
        const Path exact = i % 9 == 0
                               ? genRoundedRect(centre, rng.uniform(2, 30), rng.uniform(2, 30),
                                                rng.uniform(0.1, 2.0))
                               : randomStarLoop(rng, rng.range(3, 24), centre, 5.0, 40.0, 0.7);
        const CentrePath rounded = roundedDecimals(toCentreForm(exact), 6);
        const Path ref = fromCentreForm(rounded);

        Path built;
        built.moveTo(rounded.start);
        double worst = 0.0;
        for (const CentreSeg& s : rounded.seg) {
            if (!s.arc) {
                built.lineTo(s.end);
                continue;
            }
            const Point from = built.v.back().p;
            double mismatch = -1.0;
            built.arcTo(s.end, s.centre, s.clockwise, Tag(), &mismatch);
            const double want = fabs(hyp(from, s.centre) - hyp(s.end, s.centre));
            CHECK_NEAR(mismatch, want, 1e-12);
            worst = fmax(worst, mismatch);
            ++arcs;
        }
        if (rounded.closed)
            built.close();
        largestMismatch = fmax(largestMismatch, worst);
        // Each coordinate moves by at most 5e-7, so each centre distance by at most
        // 2 * 5e-7 * sqrt(2) and their difference by twice that.
        GUARANTEE("A3.1 mismatch after 6 decimals", worst, 4.0 * 5e-7 * sqrt(2.0));

        CHECK(built.closed == ref.closed && built.v.size() == ref.v.size());
        if (built.v.size() != ref.v.size())
            continue;
        for (std::size_t k = 0; k < built.v.size(); ++k) {
            CHECK(samePoint(built.v[k].p, ref.v[k].p));                 // ends kept exactly
            const double rb = ref.v[k].bulge;
            if (rb == 0.0)
                CHECK(built.v[k].bulge == 0.0);
            else
                GUARANTEE("A3.2 bulge against the generator, relative",
                          fabs(built.v[k].bulge - rb) / fabs(rb), 1e-7);
            checkEquidistant(built, k, false);
            ArcInfo info;
            if (arcOf(built, k, info)) {
                // The radius is the mean of the two rounded centre distances.
                const CentreSeg& s = rounded.seg[k];
                const double mean = 0.5 * (hyp(info.start, s.centre) + hyp(info.end, s.centre));
                GUARANTEE("A3.3 radius is the mean, relative",
                          fabs(info.radius - mean) / mean, 1e-13);
            }
        }
        // The rebuilt shape is the original to the size of the rounding.
        GUARANTEE("A3.4 area after 6 decimals", fabs(area(built) - area(exact)),
                  4e-6 * length(exact));
    }
    CHECK(arcs > count);
    CHECK(largestMismatch > 1e-8);               // the encoding did disturb the radii
    std::printf("6-decimal encoding: %ld arcs, largest mismatch %.3g\n", arcs, largestMismatch);
}

// ---------------------------------------------------------------------------- transforms

Point applyRef(const Transform& t, Point p)
{
    const double y = t.mirror ? -p.y : p.y;
    return pt(t.a * p.x - t.b * y + t.tx, t.b * p.x + t.a * y + t.ty);
}

void transforms(Rng& rng, long count)
{
    // Fixed forms.
    const Point p0 = pt(3, 4);
    CHECK(samePoint(applyRef(Transform::translate(1, -2), p0), pt(4, 2)));
    CHECK(samePoint(applyRef(Transform::mirrorX(), p0), pt(3, -4)));
    CHECK(samePoint(applyRef(Transform::mirrorY(), p0), pt(-3, 4)));
    CHECK(samePoint(applyRef(Transform::swapXY(), p0), pt(4, 3)));
    CHECK(samePoint(applyRef(Transform::scale(2.0), p0), pt(6, 8)));
    CHECK(samePoint(applyRef(Transform::scale(2.0, pt(1, 1)), p0), pt(5, 7)));
    CHECK(samePoint(applyRef(Transform::rotate(kPi / 2), p0), pt(-4, 3)));
    CHECK(samePoint(applyRef(Transform::rotate(kPi), p0), pt(-3, -4)));
    CHECK(samePoint(applyRef(Transform::rotate(-kPi / 2), p0), pt(4, -3)));
    CHECK(samePoint(applyRef(Transform::rotate(kPi / 2, pt(1, 1)), p0), pt(-2, 3)));
    const Transform r30 = Transform::rotate(kPi / 6);
    CHECK_NEAR(r30.a, sqrt(3.0) / 2.0, 2.3e-16);
    CHECK_NEAR(r30.b, 0.5, 1e-16);

    for (long i = 0; i < count; ++i) {
        const Point centre = pt(rng.uniform(-50, 50), rng.uniform(-50, 50));
        Path path = randomStarLoop(rng, rng.range(3, 16), centre, 2.0, 20.0, 0.6);
        if (rng.coin())
            path = randomOpenPath(rng, rng.range(2, 12), Box{-30, -30, 30, 30}, 0.6);
        for (std::size_t k = 0; k < path.v.size(); ++k)
            path.v[k].tag = tagOf(1, static_cast<int>(k), 100 + static_cast<int>(k));
        const double a0 = area(path), l0 = length(path);

        // The points are those of the formula of the header; bulges keep their size.
        Transform t = Transform::rotate(rng.uniform(-4.0, 4.0), pt(rng.uniform(-9, 9), rng.uniform(-9, 9)));
        const double f = std::exp(rng.uniform(-2.0, 2.0));
        t.a *= f; t.b *= f; t.tx *= f; t.ty *= f;
        t.mirror = rng.coin();
        const Path q = transformed(path, t);
        CHECK(q.closed == path.closed && q.v.size() == path.v.size());
        bool same = true;
        for (std::size_t k = 0; k < q.v.size(); ++k) {
            same = same && samePoint(q.v[k].p, applyRef(t, path.v[k].p));
            same = same && q.v[k].bulge == (t.mirror ? -path.v[k].bulge : path.v[k].bulge);
            same = same && sameTagValues(q.v[k].tag, path.v[k].tag);
        }
        CHECK(same);
        GUARANTEE("T1.1 length scales, relative", fabs(length(q) - f * l0) / (f * l0), 1e-13);
        if (path.closed)
            GUARANTEE("T1.2 area scales, relative",
                      fabs(area(q) - (t.mirror ? -1.0 : 1.0) * f * f * a0) / (f * f * fabs(a0)),
                      1e-12);

        // Quarter turns and mirrors only swap and negate: equal to the generator bit for bit.
        const int k8 = rng.range(0, 7);
        Path o = path;
        if (k8 >= 4)
            o = transformed(o, Transform::mirrorX());
        o = transformed(o, Transform::rotate((k8 & 3) * (kPi / 2)));
        const Path want = orient8(path, k8);
        bool exact = true;
        for (std::size_t k = 0; k < o.v.size(); ++k)
            exact = exact && samePoint(o.v[k].p, want.v[k].p) && o.v[k].bulge == want.v[k].bulge;
        CHECK(exact);
        if (path.closed)
            CHECK_NEAR(area(o), k8 >= 4 ? -a0 : a0, 4.0 * ulp(a0));

        // A power of two scales exactly.
        const int e = rng.range(-10, 10);
        const Path s = transformed(path, Transform::scale(ldexp(1.0, e)));
        const Path sw = scalePow2(path, e);
        exact = true;
        for (std::size_t k = 0; k < s.v.size(); ++k)
            exact = exact && samePoint(s.v[k].p, sw.v[k].p);
        CHECK(exact);
        CHECK(length(s) == ldexp(l0, e));
        if (path.closed)
            CHECK(area(s) == ldexp(a0, 2 * e));

        // translated() is the plain sum.
        const double dx = rng.uniform(-1e3, 1e3), dy = rng.uniform(-1e3, 1e3);
        const Path tr = translated(path, dx, dy);
        exact = true;
        for (std::size_t k = 0; k < tr.v.size(); ++k)
            exact = exact && tr.v[k].p.x == path.v[k].p.x + dx && tr.v[k].p.y == path.v[k].p.y + dy &&
                    tr.v[k].bulge == path.v[k].bulge;
        CHECK(exact);

        // swapXY and mirrorY.
        const Path sx = transformed(path, Transform::swapXY());
        const Path my = transformed(path, Transform::mirrorY());
        exact = true;
        for (std::size_t k = 0; k < sx.v.size(); ++k) {
            exact = exact && sx.v[k].p.x == path.v[k].p.y && sx.v[k].p.y == path.v[k].p.x;
            exact = exact && my.v[k].p.x == -path.v[k].p.x && my.v[k].p.y == path.v[k].p.y;
            exact = exact && sx.v[k].bulge == -path.v[k].bulge && my.v[k].bulge == -path.v[k].bulge;
        }
        CHECK(exact);
    }
}

// ------------------------------------------------------------------------------ reversed

void reversal(Rng& rng, long count)
{
    for (long i = 0; i < count; ++i) {
        const bool closed = rng.coin();
        Path path = closed ? randomStarLoop(rng, rng.range(3, 14), pt(1, 2), 2.0, 9.0, 0.6)
                           : randomOpenPath(rng, rng.range(2, 12), Box{-9, -9, 9, 9}, 0.6);
        for (std::size_t k = 0; k < path.v.size(); ++k)
            path.v[k].tag = tagOf(2, static_cast<int>(k), 50 + static_cast<int>(k));
        const Path r = reversed(path);
        const std::size_t n = path.v.size();
        const std::size_t segs = path.segmentCount();
        CHECK(r.closed == path.closed && r.v.size() == n && r.segmentCount() == segs);
        if (closed)
            CHECK(samePoint(r.v[0].p, path.v[0].p));                    // the start stays
        // New segment j is old segment segs - 1 - j backwards, with its tag.
        bool ok = true;
        for (std::size_t j = 0; j < segs; ++j) {
            const std::size_t old = segs - 1 - j;
            ok = ok && samePoint(r.start(j), path.end(old)) && samePoint(r.end(j), path.start(old));
            ok = ok && r.v[j].bulge == -path.v[old].bulge;
            ok = ok && sameTagValues(r.tag(j), path.tag(old));
        }
        CHECK(ok);
        CHECK_NEAR(length(r), length(path), 2.0 * ulp(length(path)));
        if (closed)
            CHECK_NEAR(area(r), -area(path), 4.0 * ulp(area(path)));
        // Twice reversed is the path again.
        const Path rr = reversed(r);
        ok = true;
        for (std::size_t j = 0; j < n; ++j) {
            ok = ok && samePoint(rr.v[j].p, path.v[j].p);
            if (j < segs)
                ok = ok && rr.v[j].bulge == path.v[j].bulge && sameTagValues(rr.v[j].tag, path.v[j].tag);
        }
        CHECK(ok);
    }
}

// ---------------------------------------------------------------------------- splitArcs

void splitting(Rng& rng, long count)
{
    for (long i = 0; i < count; ++i) {
        Path path = rng.coin() ? randomStarLoop(rng, rng.range(3, 12), pt(-3, 5), 2.0, 9.0, 0.7)
                               : randomOpenPath(rng, rng.range(2, 10), Box{-9, -9, 9, 9}, 0.7, 3.0);
        for (std::size_t k = 0; k < path.v.size(); ++k)
            path.v[k].tag = tagOf(2, static_cast<int>(k), 0);
        const double maxSweep = std::exp(rng.uniform(std::log(0.05), std::log(4.0)));
        const Path s = splitArcs(path, maxSweep);
        CHECK(s.closed == path.closed);
        std::size_t at = 0;
        bool ok = true;
        for (std::size_t k = 0; k < path.segmentCount(); ++k) {
            const double sweep = 4.0 * atan(fabs(path.v[k].bulge));
            if (sweep <= maxSweep) {
                // Untouched: point and bulge bit for bit.
                ok = ok && at < s.v.size() && samePoint(s.v[at].p, path.v[k].p) &&
                     s.v[at].bulge == path.v[k].bulge;
                ++at;
                continue;
            }
            Real cx = 0, cy = 0, r = 0, a0 = 0, sw = 0;
            refArcR(path, k, cx, cy, r, a0, sw);
            const std::size_t parts = static_cast<std::size_t>(ceil(sweep / maxSweep));
            double total = 0.0;
            std::size_t used = 0;
            while (at < s.v.size() && s.v[at].tag.seg == static_cast<int>(k) && used < parts + 1) {
                const double part = 4.0 * atan(s.v[at].bulge);
                ok = ok && fabs(part) <= maxSweep;
                total += part;
                const Real d = hypot(s.v[at].p.x - cx, s.v[at].p.y - cy);
                GUARANTEE("S1.1 split points on the arc",
                          static_cast<double>(fabs(d - r)),
                          8.0 * ulp(static_cast<double>(r) + fabs(static_cast<double>(cx)) +
                                    fabs(static_cast<double>(cy))));
                ++at;
                ++used;
            }
            ok = ok && (used == parts || used == parts + 1);          // equal parts, the fewest
            GUARANTEE("S1.2 parts add up to the sweep [rad]",
                      fabs(total - 4.0 * atan(path.v[k].bulge)), 1e-14 * static_cast<double>(used));
        }
        if (!path.closed) {
            ok = ok && at + 1 == s.v.size() && samePoint(s.v[at].p, path.v.back().p);
        } else {
            ok = ok && at == s.v.size();
        }
        CHECK(ok);
        GUARANTEE("S1.3 length kept, relative", fabs(length(s) - length(path)) / length(path), 1e-14);
        if (path.closed)
            GUARANTEE("S1.4 area kept, relative", fabs(area(s) - area(path)) / fabs(area(path)),
                      1e-13);
    }
    const Path c = circle(pt(0, 0), 1.0);
    CHECK(splitArcs(c, kPi).v.size() == 2 && splitArcs(c, kPi / 2).v.size() == 4);
    CHECK(splitArcs(c, 0.0).v.size() == 2 && splitArcs(c, -1.0).v.size() == 2);
}

// --------------------------------------------------------------------------- normalized

Path open3(Point a, double bulge, Point b)
{
    Path p;
    p.moveTo(a).bulgeTo(b, bulge, tagOf(5, 6, 7));
    return p;
}

// What 3.2 promises of a normalised path at eps.
void checkNormalForm(const Path& n, double eps, const char* what)
{
    bool ok = true;
    const std::size_t segs = n.segmentCount();
    for (std::size_t k = 0; k < segs; ++k) {
        const Point a = n.start(k), b = n.end(k);
        const double c = hyp(a, b);
        const double bulge = n.v[k].bulge;
        ok = ok && isfinite(a.x) && isfinite(a.y) && isfinite(bulge);
        ok = ok && fabs(bulge) <= 1.0;
        ok = ok && c > 0.5 * eps;
        if (bulge != 0.0) {
            ok = ok && 0.5 * fabs(bulge) * c >= eps * (1.0 - 1e-15);          // sagitta
            ok = ok && c * (1.0 + bulge * bulge) / (4.0 * fabs(bulge)) <=
                           detail::radiusCap(eps) * (1.0 + 1e-15);
        }
    }
    if (!n.empty())
        ok = ok && (n.closed ? segs >= 2 : segs >= 1);
    CHECK_MSG(ok, what);
}

void normalizedRules()
{
    const double nan = std::numeric_limits<double>::quiet_NaN();
    // Not finite: empty, and the status says why.
    {
        Path bad = open3(pt(0, 0), 0.0, pt(1, nan));
        Path out;
        CHECK(normalized(bad).empty());
        CHECK(detail::normalizePath(bad, 0.0, out) == Status::InvalidInput && out.empty());
        bad = open3(pt(0, kInf), 0.0, pt(1, 1));
        CHECK(normalized(bad).empty());
        bad = open3(pt(0, 0), nan, pt(1, 1));
        CHECK(normalized(bad).empty());
        bad = open3(pt(0, 0), kInf, pt(1, 1));
        CHECK(normalized(bad).empty());
        // The bulge of the last vertex of an open path is not part of the path.
        Path fine = open3(pt(0, 0), 0.0, pt(1, 1));
        fine.v.back().bulge = nan;
        CHECK(normalized(fine).v.size() == 2 && normalized(fine).v.back().bulge == 0.0);
        CHECK(detail::normalizePath(fine, 0.0, out) == Status::Ok);
        CHECK(detail::normalizePath(Path(), 0.0, out) == Status::Ok && out.empty());
    }
    // An arc over half a turn: two equal arcs.
    {
        const Path big = open3(pt(0, 0), 3.0, pt(2, 0));
        const Path n = normalized(big);
        CHECK(n.v.size() == 3 && !n.closed);
        CHECK(samePoint(n.v[0].p, pt(0, 0)) && samePoint(n.v[2].p, pt(2, 0)));
        CHECK(n.v[0].bulge == n.v[1].bulge && n.v[0].bulge > 0.0 && n.v[0].bulge < 1.0);
        CHECK_NEAR(n.v[0].bulge, tan(atan(3.0) / 2.0), 1e-15);
        CHECK(n.tag(0).user == 7 && n.tag(1).user == 7);
        CHECK_NEAR(n.v[1].p.x, 1.0, 1e-15);
        CHECK_NEAR(n.v[1].p.y, -3.0, 1e-15);     // the apex: sagitta = bulge * half chord
        CHECK_NEAR(length(n), length(big), 1e-14);
    }
    // Chords of eps / 2 or less are removed; the earlier point stays.
    {
        const double eps = 1e-3;
        Path p;
        p.moveTo(pt(0, 0)).lineTo(pt(1, 0), tagOf(0, 0, 0)).lineTo(pt(1 + 4e-4, 0), tagOf(0, 1, 1));
        p.bulgeTo(pt(2, 1), 0.3, tagOf(0, 2, 2)).lineTo(pt(2, 1 + 5e-4), tagOf(0, 3, 3));
        const Path n = normalized(p, eps);
        CHECK(n.v.size() == 3);
        CHECK(samePoint(n.v[1].p, pt(1, 0)) && n.v[1].bulge == 0.3 && n.tag(1).user == 2);
        CHECK(samePoint(n.v[2].p, pt(2, 1)));    // 5e-4 is eps / 2: removed as well
        checkNormalForm(n, eps, "short chords");
        // Just above eps / 2 it stays.
        Path q;
        q.moveTo(pt(0, 0)).lineTo(pt(1, 0)).lineTo(pt(1 + 5.001e-4, 0));
        CHECK(normalized(q, eps).v.size() == 3);

        // A run of short steps is not dragged: every vertex is compared with the last kept.
        Path run;
        run.moveTo(pt(0, 0));
        for (int k = 1; k <= 100; ++k)
            run.lineTo(pt(k * 2e-4, 0));
        const Path rn = normalized(run, eps);
        CHECK(rn.v.size() >= 30 && rn.v.size() <= 34);
        bool spaced = true;
        for (std::size_t k = 0; k + 1 < rn.v.size(); ++k)
            spaced = spaced && hyp(rn.v[k].p, rn.v[k + 1].p) > 0.5 * eps &&
                     hyp(rn.v[k].p, rn.v[k + 1].p) < eps;
        CHECK(spaced && samePoint(rn.v[0].p, pt(0, 0)));
        checkNormalForm(rn, eps, "run of short steps");
    }
    // Closed paths: the repeated closing point, and a closing vertex within eps / 2.
    {
        Path sq;
        sq.closed = true;
        for (Point q : {pt(0, 0), pt(1, 0), pt(1, 1), pt(0, 1), pt(0, 0)}) {
            Vertex vx;
            vx.p = q;
            sq.v.push_back(vx);
        }
        const Path n = normalized(sq);
        CHECK(n.closed && n.v.size() == 4 && samePoint(n.v[3].p, pt(0, 1)));
        sq.v[4].p = pt(1e-5, 2e-4);
        const Path m = normalized(sq, 1e-3);
        CHECK(m.v.size() == 4 && samePoint(m.v[0].p, pt(0, 0)));
        CHECK(normalized(sq, 1e-5).v.size() == 5);
    }
    // An arc with a sagitta below eps becomes a line.
    {
        const double eps = 1e-3;
        // sagitta = |bulge| * chord / 2 = 5e-4 * 2 / 2 * ... : chord 2, bulge 9e-4 -> 9e-4.
        Path flat = open3(pt(0, 0), 9e-4, pt(2, 0));
        CHECK(normalized(flat, eps).v[0].bulge == 0.0);
        flat = open3(pt(0, 0), -1.1e-3, pt(2, 0));
        CHECK(normalized(flat, eps).v[0].bulge == -1.1e-3);
        CHECK(normalized(flat, eps).tag(0).user == 7);
    }
    // Dropped paths.
    {
        Path one;
        one.moveTo(pt(1, 1));
        CHECK(normalized(one).empty());
        Path two;
        two.moveTo(pt(1, 1)).lineTo(pt(1, 1)).lineTo(pt(1, 1));
        CHECK(normalized(two).empty());
        Path back;
        back.moveTo(pt(0, 0)).lineTo(pt(1, 0)).close();          // two segments: kept
        CHECK(normalized(back).v.size() == 2);
        Path loop;
        loop.moveTo(pt(0, 0)).lineTo(pt(1e-9, 0)).lineTo(pt(0, 1e-9)).close();
        CHECK(normalized(loop, 1e-6).empty());
        // An arc from a point to itself has no circle in the bulge form.
        Path self;
        self.moveTo(pt(0, 0)).lineTo(pt(1, 0)).bulgeTo(pt(1, 0), 5.0).lineTo(pt(2, 0));
        CHECK(normalized(self).v.size() == 3);
    }
}

// Arcs above the radius cap become chords (3.2, 4.2; catalogue of 11.4: radii at Rmax / 2,
// Rmax and 2 Rmax).
void radiusCapRule()
{
    const double eps = ldexp(1.0, -30);
    const double cap = detail::radiusCap(eps);                 // 2^14
    CHECK(cap == 16384.0);
    for (int k = 0; k < 4; ++k) {
        const double radius = cap * (k == 0 ? 0.5 : k == 1 ? 1.0 - 1e-12 : k == 2 ? 2.0 : 1000.0);
        const double chord = 1.5;
        const double half = 0.5 * chord;
        const double sagitta = half * half / (radius + sqrt((radius - half) * (radius + half)));
        Path arc;
        arc.moveTo(pt(0.25, -0.5)).bulgeTo(pt(0.25 + chord, -0.5), 2.0 * sagitta / chord, tagOf(4, 5, 6));
        arc.lineTo(pt(3, 3), tagOf(4, 6, 6));
        Path out;
        int chorded = -1;
        double used = 0.0;
        CHECK(detail::normalizePath(arc, eps, out, &chorded, &used) == Status::Ok && used == eps);
        if (sagitta < eps) {
            CHECK(chorded == 0 && out.v.size() == 3 && out.v[0].bulge == 0.0);     // flat: a line
            continue;
        }
        if (k < 2) {
            CHECK(chorded == 0 && out.v.size() == 3 && out.v[0].bulge == arc.v[0].bulge);
            continue;
        }
        CHECK(chorded == 1 && out.v.size() > 3);
        const std::size_t chords = out.v.size() - 2;
        // The count is that of the chord formula for a sagitta of eps / 2.
        const Real sweep = 4.0L * atan(static_cast<Real>(arc.v[0].bulge));
        // The radius of the stored arc, from its bulge.
        const Real bl = arc.v[0].bulge;
        const Real R = chord * (1.0L + bl * bl) / (4.0L * bl);
        const Real phi = 4.0L * asin(sqrt(static_cast<Real>(0.5 * eps) / (2.0L * R)));
        CHECK(chords == static_cast<std::size_t>(ceil(sweep / phi)));
        bool ok = samePoint(out.v[0].p, arc.v[0].p) && samePoint(out.v[chords].p, arc.v[1].p);
        for (std::size_t j = 0; j < chords; ++j) {
            ok = ok && out.v[j].bulge == 0.0 && out.v[j].tag.user == 6 && out.v[j].tag.seg == 5;
            // Sagitta of a chord of length c on a circle of radius R, without cancellation.
            const Real c = hypL(out.v[j].p, out.v[j + 1].p);
            const Real s = 0.25L * c * c / (R + sqrt((R - 0.5L * c) * (R + 0.5L * c)));
            GUARANTEE("N1.1 sagitta of the chords of a capped arc [eps / 2]",
                      static_cast<double>(s) / (0.5 * eps), 1.0);
            // The corner is on the arc: its height over the chord of the arc is that of the
            // circle at its position along the chord.
            const Real x = static_cast<Real>(out.v[j].p.x) - 0.25L - 0.5L * chord;
            const Real hl = 0.5L * chord;
            const Real want = (hl - x) * (hl + x) /
                                     (sqrt((R - x) * (R + x)) + sqrt((R - hl) * (R + hl)));
            GUARANTEE("N1.2 corners of a capped arc on the arc",
                      static_cast<double>(fabs((out.v[j].p.y + 0.5L) + want)), 1e-15);
        }
        CHECK(ok);
        CHECK(out.tag(chords).seg == 6);
        checkNormalForm(out, eps, "capped arc");
    }
}

void normalizedRandom(Rng& rng, long count)
{
    for (long i = 0; i < count; ++i) {
        const bool closed = rng.coin();
        Path path = closed ? randomCrossingLoop(rng, rng.range(2, 16), Box{-9, -9, 9, 9}, 0.6, 4.0)
                           : randomOpenPath(rng, rng.range(2, 16), Box{-9, -9, 9, 9}, 0.6, 4.0);
        // Some repeated points, short steps and flat arcs.
        for (std::size_t k = 1; k < path.v.size(); ++k) {
            const int what = rng.range(0, 11);
            if (what == 0)
                path.v[k].p = path.v[k - 1].p;
            else if (what == 1)
                path.v[k].p = pt(path.v[k - 1].p.x + rng.uniform(-1, 1) * 1e-9,
                                 path.v[k - 1].p.y + rng.uniform(-1, 1) * 1e-9);
            else if (what == 2)
                path.v[k].bulge = rng.uniform(-1, 1) * 1e-9;
        }
        const double eps = rng.coin() ? 0.0 : std::exp(rng.uniform(std::log(1e-10), std::log(1e-2)));
        Path n;
        double used = 0.0;
        CHECK(detail::normalizePath(path, eps, n, nullptr, &used) == Status::Ok);
        if (eps > 0.0)
            CHECK(used == fmax(eps, minTolerance(bounds(path))));     // 4.1: the floor
        else
            CHECK(used == tolerance(bounds(path)));
        const Path direct = normalized(path, eps);
        CHECK(direct.v.size() == n.v.size() && direct.closed == n.closed);
        checkNormalForm(n, used, "random path");
        if (n.empty())
            continue;
        // Normalising again at the same eps changes nothing, bit for bit.
        const Path again = normalized(n, used);
        bool same = again.v.size() == n.v.size() && again.closed == n.closed;
        for (std::size_t k = 0; same && k < n.v.size(); ++k)
            same = samePoint(again.v[k].p, n.v[k].p) &&
                   (k >= n.segmentCount() || again.v[k].bulge == n.v[k].bulge);
        CHECK(same);
        // The same shape: every vertex that is left is an input point or the middle of an
        // input arc over half a turn, and the measures moved by no more than the rules allow
        // (a weld of eps / 2 per vertex, a sagitta of eps per arc made a line).
        const double budget = 4.0 * used * (length(path) + static_cast<double>(path.v.size()) * 20.0);
        GUARANTEE("N1.3 length after normalising", fabs(length(n) - length(path)),
                  4.0 * used * static_cast<double>(path.v.size() + 1) + 1e-12);
        if (closed)
            GUARANTEE("N1.4 area after normalising", fabs(area(n) - area(path)), budget + 1e-11);
        if (!closed)
            CHECK(samePoint(n.v[0].p, path.v[0].p) &&
                  hyp(n.v.back().p, path.v.back().p) <= 0.5 * used);
    }
}

// ----------------------------------------------------------------------- roundedRect

void roundedRects(Rng& rng, long count)
{
    for (long i = 0; i < count; ++i) {
        const Point c = pt(rng.uniform(-50, 50), rng.uniform(-50, 50));
        const double hx = rng.uniform(0.5, 20.0), hy = rng.uniform(0.5, 20.0);
        const int kind = rng.range(0, 5);
        double r = rng.uniform(0.0, 1.0) * fmin(hx, hy);
        if (kind == 0) r = fmin(hx, hy);    // a stadium
        if (kind == 1) r = 0.0;                  // a rectangle
        const double rot = rng.coin() ? 0.0 : rng.uniform(-3.0, 3.0);
        const Path p = roundedRect(c, kind == 2 ? hy : hx, hy, kind == 2 ? hy : r, rot);
        const double x = kind == 2 ? hy : hx, rr = kind == 2 ? hy : r;
        const std::size_t want = rr == 0.0 ? 4 : 4 + (x > rr ? 2 : 0) + (hy > rr ? 2 : 0);
        CHECK(p.closed && p.v.size() == want);
        const double areaWant = 4.0 * x * hy - (4.0 - kPi) * rr * rr;
        const double lengthWant = 4.0 * (x + hy) - 8.0 * rr + 2.0 * kPi * rr;
        GUARANTEE("R1.1 rounded rectangle area, relative", fabs(area(p) - areaWant) / areaWant, 1e-13);
        GUARANTEE("R1.2 rounded rectangle length, relative", fabs(length(p) - lengthWant) / lengthWant,
                  1e-13);
        CHECK(isConvex(p));
        if (rot == 0.0) {
            const Box b = bounds(p);
            CHECK_NEAR(b.xmin, c.x - x, 1e-13);
            CHECK_NEAR(b.xmax, c.x + x, 1e-13);
            CHECK_NEAR(b.ymin, c.y - hy, 1e-13);
            CHECK_NEAR(b.ymax, c.y + hy, 1e-13);
            // The same shape as the generator's.
            const Path g = genRoundedRect(c, x, hy, rr);
            if (rr > 0.0) {
                CHECK(g.v.size() == p.v.size());
                CHECK_NEAR(area(p), static_cast<double>(refAreaR(g)), 1e-12 * areaWant);
            }
        }
        for (std::size_t k = 0; k < p.v.size(); ++k)
            checkEquidistant(p, k, false);
    }
    CHECK(roundedRect(pt(0, 0), 0.0, 1.0, 0.1).empty());
    CHECK(roundedRect(pt(0, 0), 2.0, 1.0, 5.0).v.size() == 6);      // radius limited to 1
    Point centre;
    double radius = 0.0;
    CHECK(isCircle(roundedRect(pt(3, 4), 2.0, 2.0, 2.0), &centre, &radius));
    CHECK_NEAR(centre.x, 3.0, 1e-15);
    CHECK_NEAR(centre.y, 4.0, 1e-15);
    CHECK_NEAR(radius, 2.0, 1e-15);
}

} // namespace

int main(int argc, char** argv)
{
    const Args args = parseArgs(argc, argv, 20261129, 20000);
    Rng rng(args.seed);
    builders();
    equidistantEnds(rng, 20 * args.count);
    arcRoundTrip(rng, args.count);
    arcToRule(rng, args.count);
    sixDecimals(rng, args.count / 10);
    transforms(rng, args.count / 10);
    reversal(rng, args.count / 10);
    splitting(rng, args.count / 10);
    normalizedRules();
    radiusCapRule();
    normalizedRandom(rng, args.count);
    roundedRects(rng, args.count / 4);
    return finish();
}
