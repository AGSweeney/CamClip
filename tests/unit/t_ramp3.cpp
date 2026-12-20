// CamClip 1.1. SPDX-License-Identifier: MIT
//
// EXPERIMENTAL: ramps, helices and curved cutters (camclip/experimental/ramp3.h).
//
//   R1 containment: every point a bounded cut removes from the stock is removed by the exact
//      cut (oracles independent of the library: an exact one for a flat end along a line, a
//      sampled one otherwise); points just inside each inner bound at the bottom and the top of
//      its slab likewise
//   R2 completeness: every point the exact cut removes lies in the outer bound of its slab, and
//      one the cut keeps lies outside the inner bound
//   R3 refinement: the reported width is at most the budget; halving the budget about halves
//      the unresolved volume (flat end along a ramp)
//   R4 direction and level: a move and its reverse give the same stock bit for bit; a level
//      move with a flat end is one slab; a plunge with a flat end is one slab [z0, top)
//   R5 budget exhaustion: a width needing more slabs than the cap is refused and the stock is
//      unchanged; a width the margins cannot meet is refused
//   R6 refusals: tilted axes, bad corner, angle and length
//   R7 tools against closed forms (radius against height and the tip convention): plunges of a
//      ball, a bull nose and a drill into a block, and a ball-end slot: removed volume within
//      [exact - unresolved, exact], the unresolved volume shrinking with the width
//   R8 the volume budget: met, or ResourceLimit with the stock unchanged
//   R10 the tool conventions against independent references (drill point lengths, the sphere
//       and torus of ball and bull nose, the tip at the bottom)
//   R11 the tip level and the top: at 2,000 levels z (400 in the default part) whose z + L rounds up, down or not at all, a
//       level line, a level arc and a plunge with a flat end are one slab with the levels of
//       cutStock and an inner bound of the full radius; above its curved band a plunging drill,
//       ball or bull nose has the full radius at every step
//   R9 a path as one transaction: every removed point is removed by some cutting move; a frame
//      mismatch leaves the stock unchanged
//   R12 moves that follow one another: the path removes only points that some move removes, and
//      every point the exact cut removes lies in its outer bounds; its removed and uncertain volume
//      together hold the volume removed with a step four times finer; width and step within their
//      budgets. With a flat end it removes every point that the same moves remove one call at a time
//      (its slabs are at least as fine); with another tool every point that slabs of the step must
//      reach. Random chains, passes of ramp, level arc and ramp on rings of one centre, and chains of
//      level moves and plunges; ends of moves that are no shared level
//   R14 arcs and helices about x or y: against the exact curve, the inner bound lies in the cut at
//      both ends of each slab and reaches the rim within 3 % of the radius, the outer one holds the rim;
//      the slabs cover the height of the cut, and the reported width holds
//   R13 chains of short line moves over a wavy surface with ball, bull nose and drill: the outline of
//      the inner bound lies in the exact section at the bottom of its slab (the least distance to
//      the cutter, convex along a line move), and points of the cutter's rim lie in the outer bound;
//      along a short chain the inner bound reaches the whole rim within 2 % of the radius
//
// Time budget: the default run (count 12) under 1 minute and a long part (count 40) under 5 minutes
// on the slowest host; on a desktop x86-64 about 25 s.

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <type_traits>
#include <limits>
#include <string>
#include <vector>

#include "camclip/camclip3d.h"
#include "camclip/experimental/ramp3.h"
#include "camclip/query.h"
#include "check.h"
#include "gen.h"
#include "ramp3/bounds3.h"

using namespace camclip;
using namespace camclip::experimental;
using camclip::test::Rng;

namespace {


// ---- The oracle: the exact removal volume, independent of the library.

// The tool's radius at height u above the tip, from the closed forms (not the library's).
// The numbers of the reference: long double where the processor has it. Where it is emulated
// (128 bits in software) double does: the margins of the checks, 1e-9, are far above its error.
using Real = std::conditional<(std::numeric_limits<long double>::digits > 64), double, long double>::type;
const Real kPi = static_cast<Real>(3.141592653589793238462643383279502884L);

struct Profile {
    CutterProfile3 kind = CutterProfile3::FlatEnd;
    Real r = 0, L = 0, c = 0, angle = 0;
    Real rho(Real u) const
    {
        if (u < 0 || u >= L)
            return -1;   // no material of the tool at this height
        switch (kind) {
        case CutterProfile3::FlatEnd:
            return r;
        case CutterProfile3::BallEnd:
            return u >= r ? r : std::sqrt(u * (2 * r - u));
        case CutterProfile3::BullNose:
            return u >= c ? r : (r - c) + std::sqrt(u * (2 * c - u));
        case CutterProfile3::Drill:
            return std::min(r, u * std::tan(angle / 2));
        }
        return -1;
    }
};

// A move given by its own numbers: a line S + t D, or a helix about (cx, cy) of radius R from
// angle a0 through angle sweep A, with z = sz + t dz.
struct Move {
    bool helix = false;
    Real sx = 0, sy = 0, sz = 0, dx = 0, dy = 0, dz = 0;
    Real cx = 0, cy = 0, R = 0, a0 = 0, A = 0;
    Real x(Real t) const { return helix ? cx + R * std::cos(a0 + t * A) : sx + t * dx; }
    Real y(Real t) const { return helix ? cy + R * std::sin(a0 + t * A) : sy + t * dy; }
    Real z(Real t) const { return sz + t * dz; }
    Real xySpeed() const { return helix ? R * std::fabs(A) : std::hypot(dx, dy); }
};

enum class Truth { Removed, Kept, Unsure };

// Flat end along a line: the parameters with the disc over q form an interval (a quadratic),
// those with the level qz in [z(t), z(t) + L) another; q is removed iff they meet in [0, 1].
// Within slack of a boundary the answer is Unsure.
Truth lineFlatTruth(const Move& m, Real r, Real L, Real qx, Real qy, Real qz,
                    Real slack)
{
    auto meets = [&](Real rr, Real zl, Real zh) {
        Real lo = 0, hi = 1;
        const Real ex = qx - m.sx, ey = qy - m.sy;
        const Real a = m.dx * m.dx + m.dy * m.dy;
        const Real b = -2 * (ex * m.dx + ey * m.dy);
        const Real c = ex * ex + ey * ey - rr * rr;
        if (a == 0) {
            if (c > 0)
                return false;
        } else {
            const Real disc = b * b - 4 * a * c;
            if (disc < 0)
                return false;
            const Real sq = std::sqrt(disc);
            lo = std::max(lo, (-b - sq) / (2 * a));
            hi = std::min(hi, (-b + sq) / (2 * a));
        }
        if (m.dz == 0) {
            if (!(m.sz <= qz - zl && m.sz > qz - L + zh))
                return false;
        } else if (m.dz > 0) {
            hi = std::min(hi, (qz - zl - m.sz) / m.dz);
            lo = std::max(lo, (qz - L + zh - m.sz) / m.dz);
        } else {
            lo = std::max(lo, (qz - zl - m.sz) / m.dz);
            hi = std::min(hi, (qz - L + zh - m.sz) / m.dz);
        }
        return lo <= hi;
    };
    if (meets(r - slack, slack, slack))
        return Truth::Removed;
    if (!meets(r + slack, -slack, -slack))
        return Truth::Kept;
    return Truth::Unsure;
}

// Any tool along any move: samples. A sample is a real cutter position, so a sample that covers
// q proves removal; q is kept for certain when no sample comes within the step of covering it
// (the radius is nondecreasing in the height, so rho(u + gz) bounds it over the step). Only the
// parameters whose tip level can reach qz are sampled, and for a line those whose centre can
// come within reach of q.
Truth sampledTruth(const Move& m, const Profile& p, Real qx, Real qy, Real qz, Real slack)
{
    Real t0 = 0, t1 = 1;
    const Real reach = p.r + Real(1e-6);
    if (m.dz != 0) {
        Real ta = (qz - p.L - reach - m.sz) / m.dz, tb = (qz + reach - m.sz) / m.dz;
        if (ta > tb)
            std::swap(ta, tb);
        t0 = std::max(t0, ta);
        t1 = std::min(t1, tb);
    }
    if (!m.helix) {
        const Real ex = qx - m.sx, ey = qy - m.sy;
        const Real a = m.dx * m.dx + m.dy * m.dy;
        if (a > 0) {
            const Real b = -2 * (ex * m.dx + ey * m.dy);
            const Real c = ex * ex + ey * ey - 4 * reach * reach;
            const Real disc = b * b - 4 * a * c;
            if (disc < 0)
                return Truth::Kept;
            const Real sq = std::sqrt(disc);
            t0 = std::max(t0, (-b - sq) / (2 * a));
            t1 = std::min(t1, (-b + sq) / (2 * a));
        }
    }
    if (t0 > t1)
        return Truth::Kept;
    const Real span = t1 - t0;
    const Real moveLen = std::max(m.xySpeed(), std::fabs(m.dz)) * span;
    const int n = static_cast<int>(std::min<Real>(400000, std::ceil(moveLen / (Real(0.0005) * p.r)) + 16));
    const Real dt = span / n;
    const Real gx = m.xySpeed() * dt / 2 + slack, gz = std::fabs(m.dz) * dt / 2 + slack;
    bool maybe = false;
    for (int i = 0; i <= n; ++i) {
        const Real t = t0 + i * dt;
        const Real ddx = qx - m.x(t), ddy = qy - m.y(t);
        const Real d = std::sqrt(ddx * ddx + ddy * ddy);
        const Real u = qz - m.z(t);
        const Real rs = p.rho(u - slack);
        if (u >= slack && u < p.L - slack && rs >= 0 && d <= rs - slack && d <= p.rho(u) - slack)
            return Truth::Removed;
        if (u + gz >= 0 && u - gz < p.L) {
            const Real rmax = p.rho(std::min(u + gz, std::nextafter(p.L, Real(0.0))));
            if (rmax >= 0 && d <= rmax + gx)
                maybe = true;
        }
    }
    return maybe ? Truth::Unsure : Truth::Kept;
}

// For a failure message: the sample nearest to covering q (d - rho(u + gz)), its u, and gx, gz.
std::string sampledWhy(const Move& m, const Profile& p, Real qx, Real qy, Real qz)
{
    const Real s = m.xySpeed();
    const int n = 400000;
    const Real dt = Real(1.0) / n;
    const Real gx = s * dt / 2, gz = std::fabs(m.dz) * dt / 2;
    Real best = Real(1e30), bu = 0, bt = 0;
    for (int i = 0; i <= n; ++i) {
        const Real t = i * dt;
        const Real ddx = qx - m.x(t), ddy = qy - m.y(t);
        const Real d = std::sqrt(ddx * ddx + ddy * ddy);
        const Real u = qz - m.z(t);
        if (u + gz < 0 || u - gz >= p.L)
            continue;
        const Real e = d - p.rho(std::min(u + gz, std::nextafter(p.L, Real(0.0))));
        if (e < best) {
            best = e;
            bu = u;
            bt = t;
        }
    }
    char buf[200];
    std::snprintf(buf, sizeof buf, " q (%.17g, %.17g, %.17g): best d - rho %.3g at u %.6g t %.9g, gx %.3g gz %.3g",
                  double(qx), double(qy), double(qz), double(best), double(bu), double(bt), double(gx), double(gz));
    return buf;
}

Truth truth(const Move& m, const Profile& p, Real qx, Real qy, Real qz, Real slack)
{
    if (!m.helix && p.kind == CutterProfile3::FlatEnd)
        return lineFlatTruth(m, p.r, p.L, qx, qy, qz, slack);
    return sampledTruth(m, p, qx, qy, qz, slack);
}

// ---- Fixtures.

LayeredSolid block(double half, double zlo, double zhi)
{
    Path sq;
    sq.moveTo(Point{-half, -half});
    sq.lineTo(Point{half, -half});
    sq.lineTo(Point{half, half});
    sq.lineTo(Point{-half, half});
    sq.close();
    const Region reg = makeRegion(sq);
    return *extrude(reg, zlo, zhi).value;
}

bool inStock(const LayeredSolid& s, double x, double y, double z)
{
    const Result3<Region> sec = sectionAt(s, z);
    if (!sec.hasValue() || sec.value->empty())
        return false;
    return locate(*sec.value, Point{x, y}, 0.0) == Location::Inside;
}

const RampSlab3* slabAt(const std::vector<RampSlab3>& slabs, double z)
{
    for (const RampSlab3& s : slabs)
        if (s.low <= z && z < s.high)
            return &s;
    return nullptr;
}

bool inRegion(const Region& r, double x, double y)
{
    return !r.empty() && locate(r, Point{x, y}, 0.0) != Location::Outside;
}

// The move of a segment.
Move moveOf(const Segment3& g)
{
    Move m;
    m.sz = g.start().z;
    m.dz = (Real)g.end().z - g.start().z;
    if (g.kind() == SegmentKind3::Line) {
        m.sx = g.start().x;
        m.sy = g.start().y;
        m.dx = (Real)g.end().x - g.start().x;
        m.dy = (Real)g.end().y - g.start().y;
    } else {
        const HelixForm3 f = *helixForm(g).value;
        m.helix = true;
        m.cx = f.origin.x;
        m.cy = f.origin.y;
        m.R = f.radius;
        m.a0 = std::atan2((Real)f.x.y, (Real)f.x.x);
        m.A = f.sweep * (f.n.z > 0 ? 1 : -1);
    }
    return m;
}

Profile profileOf(const Tool3& t)
{
    Profile p;
    p.kind = t.profile;
    p.r = t.radius;
    p.L = t.length;
    p.c = t.profile == CutterProfile3::BallEnd ? t.radius : t.corner;
    p.angle = t.angle;
    return p;
}

Tool3 randomTool(Rng& g, bool flatOnly)
{
    Tool3 t;
    t.radius = g.uniform(0.5, 4.0);
    const int kind = flatOnly ? 0 : g.range(0, 3);
    t.profile = kind == 0 ? CutterProfile3::FlatEnd
              : kind == 1 ? CutterProfile3::BallEnd
              : kind == 2 ? CutterProfile3::BullNose
                          : CutterProfile3::Drill;
    if (t.profile == CutterProfile3::BallEnd)
        t.corner = t.radius;
    if (t.profile == CutterProfile3::BullNose)
        t.corner = t.radius * g.uniform(0.1, 1.0);
    if (t.profile == CutterProfile3::Drill)
        t.angle = g.uniform(1.4, 2.6);
    t.length = toolCurvedHeight(t) + g.uniform(3.0, 18.0);
    return t;
}

// A random line ramp or helix with its segment.
struct Case {
    Move move;
    Segment3 seg;
    Tool3 tool;
    double width = 0.0;
    double step = 0.0;
};

bool makeCase(Rng& g, bool helix, bool flatOnly, Case& c)
{
    c.tool = randomTool(g, flatOnly);
    Move& m = c.move;
    m.helix = helix;
    m.sz = g.uniform(-16.0, 1.0);
    m.dz = g.coin(0.15) ? 0.0 : g.uniform(-8.0, 8.0);
    if (!helix) {
        m.sx = g.uniform(-20.0, 20.0);
        m.sy = g.uniform(-20.0, 20.0);
        const bool plunge = g.coin(0.08) && m.dz != 0;
        m.dx = plunge ? 0.0 : g.uniform(-25.0, 25.0);
        m.dy = plunge ? 0.0 : g.uniform(-25.0, 25.0);
        const Point3 s{double(m.sx), double(m.sy), double(m.sz)};
        const Point3 e{double(m.sx + m.dx), double(m.sy + m.dy), double(m.sz + m.dz)};
        m.dx = (Real)e.x - s.x;   // the stored numbers are the move
        m.dy = (Real)e.y - s.y;
        m.dz = (Real)e.z - s.z;
        const Result3<Segment3> seg = line3(s, e);
        if (!seg.hasValue())
            return false;
        c.seg = *seg.value;
    } else {
        m.cx = g.uniform(-10.0, 10.0);
        m.cy = g.uniform(-10.0, 10.0);
        m.R = g.uniform(1.0, 12.0);
        m.a0 = g.uniform(0.0, 6.283185307179586);
        const int turns = g.range(0, 2);
        const Real phi = g.uniform(0.3, 5.9);
        const bool cw = g.coin();
        m.A = (cw ? -1 : 1) * (2 * kPi * turns + phi);
        const Point3 s{double(m.cx + m.R * std::cos(m.a0)), double(m.cy + m.R * std::sin(m.a0)), double(m.sz)};
        const Point3 e{double(m.cx + m.R * std::cos(m.a0 + m.A)), double(m.cy + m.R * std::sin(m.a0 + m.A)),
                       double(m.sz + m.dz)};
        m.dz = (Real)e.z - s.z;
        const Result3<Segment3> seg = arc3(s, e, Point3{double(m.cx), double(m.cy), 0.0}, cw, turns);
        if (!seg.hasValue())
            return false;
        c.seg = *seg.value;
        // The oracle follows the stored segment: its centre, radius and sweep.
        const Result3<HelixForm3> f = helixForm(c.seg);
        if (!f.hasValue())
            return false;
        m.cx = f.value->origin.x;
        m.cy = f.value->origin.y;
        m.R = f.value->radius;
        m.a0 = std::atan2((Real)f.value->x.y, (Real)f.value->x.x);
        m.A = f.value->sweep * (f.value->n.z > 0 ? 1 : -1);
    }
    const Real scale = std::max<Real>(m.xySpeed(), c.tool.radius);
    c.width = double(scale / g.uniform(6.0, 30.0));
    if (c.tool.profile != CutterProfile3::FlatEnd) {
        c.width = 0.0;   // curved tools: a step budget (the width at a ball's bottom is costly)
        c.step = c.tool.radius / g.uniform(2.0, 6.0);
    }
    return true;
}

// ---- R1, R2: containment and completeness on random moves.

void tRandom(std::uint64_t seed, long count, bool helix, bool flatOnly)
{
    Rng g(seed);
    long removedChecked = 0, keptChecked = 0, unsure = 0, marginChecked = 0;
    const char* what = helix ? (flatOnly ? "helices, flat end" : "helices, any tool")
                             : (flatOnly ? "lines, flat end" : "lines, any tool");
    for (long i = 0; i < count; ++i) {
        Case c;
        if (!makeCase(g, helix, flatOnly, c)) {
            --i;
            continue;
        }
        camclip::test::setContext(std::string(what) + " case " + std::to_string(i) + " seed " + std::to_string(seed));
        RampOptions3 ro;
        ro.width = c.width;
        ro.step = c.step;
        RampReport3 rep;
        const auto bounds = rampBounds(c.seg, c.tool, ro, Options3(), Limits3(), &rep);
        if (!CHECK(bounds.hasValue()))
            continue;
        LayeredSolid stock = block(45.0, -20.0, 0.0);
        const LayeredSolid before = stock;
        const auto cut = cutRamp(stock, c.seg, c.tool, ro);
        if (!CHECK(cut.hasValue()))
            continue;
        CHECK(cut.value->slabs == rep.slabs);
        if (c.width > 0)
            CHECK_MSG(rep.width <= c.width, "width " + std::to_string(rep.width) + " budget " + std::to_string(c.width) +
                                                " step " + std::to_string(rep.step) + " slabs " + std::to_string(rep.slabs) +
                                                " rise " + std::to_string(double(c.move.dz)) + " s " +
                                                std::to_string(double(c.move.xySpeed())) + " L " +
                                                std::to_string(c.tool.length));
        if (c.step > 0)
            CHECK(rep.step <= c.step);
        const Profile p = profileOf(c.tool);
        const Real r = p.r, L = p.L;
        const Real slack = Real(1e-9);
        const int points = helix ? 60 : flatOnly ? 300 : 120;   // the helix oracle samples every turn
        for (int k = 0; k < points; ++k) {
            const Real t = g.uniform();
            const double qx = double(c.move.x(t) + g.uniform(-1.3, 1.3) * double(r));
            const double qy = double(c.move.y(t) + g.uniform(-1.3, 1.3) * double(r));
            const double qz = double(c.move.z(t) + g.uniform(-0.2, 1.2) * double(L));
            if (qz < -20.0 || qz >= 0.0 || std::fabs(qx) >= 45.0 || std::fabs(qy) >= 45.0)
                continue;
            const Truth tr = truth(c.move, p, qx, qy, qz, slack);
            const bool was = inStock(before, qx, qy, qz), now = inStock(stock, qx, qy, qz);
            if (!was)
                continue;
            const RampSlab3* sl = slabAt(*bounds.value, qz);
            if (!now) {
                CHECK_MSG(tr != Truth::Kept, "removed point the exact cut keeps");
                ++removedChecked;
            }
            if (tr == Truth::Removed) {
                CHECK_MSG(sl != nullptr && inRegion(sl->outer, qx, qy), "exactly removed point outside the outer bound");
                if (now)
                    CHECK_MSG(sl == nullptr || !inRegion(sl->inner, qx, qy) ||
                                  locate(sl->inner, Point{qx, qy}, 1e-9) == Location::OnBoundary,
                              "kept point inside the inner bound");
                ++keptChecked;
            }
            if (tr == Truth::Unsure)
                ++unsure;
        }
        // R1 at the margins: points just inside each inner bound, at the bottom of its slab and
        // just below its top (the levels where a missing tip-level margin would show).
        // A curved tool along a helix: at most about 60 vertices a case (its hulls have straight
        // edges, so many vertices).
        std::size_t verts = 0;
        for (const RampSlab3& sl : *bounds.value)
            for (const Contour& ct : sl.inner.contours())
                verts += ct.path.v.size();
        const int stride = flatOnly && !helix ? 1 : helix && !flatOnly ? std::max(7, static_cast<int>(verts / 60)) : 7;
        int vi = 0;
        for (const RampSlab3& sl : *bounds.value) {
            for (const Contour& ct : sl.inner.contours()) {
                for (const Vertex& v : ct.path.v) {
                    if (vi++ % stride != 0)
                        continue;
                    const double h = 1e-6 * (1.0 + std::fabs(v.p.x) + std::fabs(v.p.y));
                    for (int dir = 0; dir < 4; ++dir) {
                        const double qx = v.p.x + (dir == 0 ? h : dir == 1 ? -h : 0.0);
                        const double qy = v.p.y + (dir == 2 ? h : dir == 3 ? -h : 0.0);
                        if (locate(sl.inner, Point{qx, qy}, 0.0) != Location::Inside)
                            continue;
                        for (double qz : {sl.low, std::nextafter(sl.high, -HUGE_VAL)}) {
                            const bool kept = truth(c.move, p, qx, qy, qz, slack) == Truth::Kept;
                            CHECK_MSG(!kept, std::string("inner bound reaches past the exact cut") +
                                                 (kept ? sampledWhy(c.move, p, qx, qy, qz) : std::string()));
                            ++marginChecked;
                        }
                        break;
                    }
                }
            }
        }
    }
    camclip::test::setContext("");
    std::printf("%s: %ld removed points checked (R1), %ld at the margins, %ld exactly removed points checked "
                "(R2), %ld unsure\n",
                what, removedChecked, marginChecked, keptChecked, unsure);
    CHECK(removedChecked > count * 5);
}

// ---- R10: tool conventions against independent references. The tip is the lowest point on the
// axis; rho(u) is the radius at height u above it.

void tToolConventions()
{
    camclip::test::setContext("R10");
    // A drill's point length (tip to full diameter) is D / (2 tan(a / 2)): 0.300 D at 118
    // degrees, 0.207 D at 135, 0.5 D at 90 (the standard point-length table).
    const double deg = 3.14159265358979323846 / 180.0;
    struct Row { double angle, perDiameter; } table[] = {{118.0, 0.3004}, {135.0, 0.2071}, {90.0, 0.5}};
    for (const auto& e : table) {
        Tool3 d;
        d.profile = CutterProfile3::Drill;
        d.radius = 5;
        d.length = 30;
        d.angle = e.angle * deg;
        CHECK_NEAR(toolCurvedHeight(d) / 10.0, e.perDiameter, 1e-4);
        CHECK(toolRadiusAt(d, 0.0) == 0.0);
        // On the cone the radius grows by tan(a / 2) per unit height.
        CHECK_NEAR(toolRadiusAt(d, 1.0), std::tan(0.5 * e.angle * deg), 1e-12);
        CHECK(toolRadiusAt(d, toolCurvedHeight(d) + 0.5) == 5.0);
    }
    // A ball: the sphere of radius r about the axis point r above the tip, x^2 + (u - r)^2 = r^2.
    Tool3 b;
    b.profile = CutterProfile3::BallEnd;
    b.radius = 4;
    b.length = 20;
    CHECK(toolCurvedHeight(b) == 4.0);
    for (double u : {0.0, 0.25, 1.0, 2.0, 3.0, 3.999, 4.0, 7.0}) {
        const double x = u < 4.0 ? std::sqrt(16.0 - (u - 4.0) * (u - 4.0)) : 4.0;
        CHECK_NEAR(toolRadiusAt(b, u), x, 1e-12);
    }
    // A bull nose: a flat bottom of diameter D - 2c, then the torus of tube radius c whose
    // centre circle has radius r - c, c above the tip.
    Tool3 t;
    t.profile = CutterProfile3::BullNose;
    t.radius = 5;
    t.corner = 1.5;
    t.length = 20;
    CHECK(toolCurvedHeight(t) == 1.5);
    CHECK(toolRadiusAt(t, 0.0) == 3.5);
    for (double u : {0.1, 0.75, 1.4, 1.5, 6.0}) {
        const double x = u < 1.5 ? 3.5 + std::sqrt(2.25 - (u - 1.5) * (u - 1.5)) : 5.0;
        CHECK_NEAR(toolRadiusAt(t, u), x, 1e-12);
    }
    // A flat end cuts its full radius at the tip; outside [0, length) nothing.
    Tool3 f;
    f.radius = 3;
    f.length = 10;
    CHECK(toolRadiusAt(f, 0.0) == 3.0);
    CHECK(toolRadiusAt(f, -0.1) == 0.0 && toolRadiusAt(f, 10.0) == 0.0 && toolRadiusAt(b, 20.0) == 0.0);
    // A Cutter3 (the 1.1.0 cutter) maps to the same tool: tip at the bottom, the same radius.
    Cutter3 c;
    c.profile = CutterProfile3::BallEnd;
    c.radius = 4;
    c.length = 20;
    const Tool3 m = toolOf(c);
    CHECK(m.profile == CutterProfile3::BallEnd && m.radius == 4.0 && m.length == 20.0);
}

// ---- R3: refinement.

void tLevels(bool longPart)
{
    camclip::test::setContext("R11");
    const double r = 3, L = 20;
    Tool3 t;
    t.radius = r;
    t.length = L;
    Cutter3 c;
    c.radius = r;
    c.length = L;
    RampOptions3 ro;
    ro.step = 0.2;
    long up = 0;
    const int levels = longPart ? 2000 : 400;
    for (int k = 1; k <= levels; ++k) {
        const double z = -0.0127 * k;
        const double top = z + L, part = top - z;
        up += (z - (top - part)) + (L - part) < 0 ? 1 : 0;  // the exact rounding error of top (TwoSum)
        const bool some = k % 20 == 0;                      // arcs and plunges at every twentieth level
        const Segment3 moves[3] = {*line3({0, 0, z}, {20, 0, z}).value, *arc3({10, 0, z}, {0, 10, z}, {0, 0, z}, false, 0).value,
                                   *line3({1, 2, z + 4}, {1, 2, z}).value};
        for (int i = 0; i < (some ? 3 : 1); ++i) {
            const auto b = rampBounds(moves[i], t, ro);
            const auto e = removal(moves[i], c);
            CHECK(b.hasValue() && e.hasValue());
            if (!b.hasValue() || !e.hasValue())
                return;
            CHECK_MSG(b.value->size() == 1, "R11 slabs at k " + std::to_string(k) + " move " + std::to_string(i) + ": " +
                                                std::to_string(b.value->size()));
            const RampSlab3& s = b.value->front();
            CHECK_MSG(s.low == e.value->low && s.high == e.value->high, "R11 levels at k " + std::to_string(k));
            const double exact = e.value->footprint.area();
            CHECK_MSG(s.inner.area() > exact * (1 - 1e-6) && s.inner.area() <= exact && s.outer.area() >= exact &&
                          s.outer.area() < exact * (1 + 1e-6),
                      "R11 bounds at k " + std::to_string(k) + " move " + std::to_string(i));
        }
    }
    CHECK_MSG(up > levels / 20, "R11: too few levels whose top rounds up");
    // The report of a sloped move: the one slab between the bands is in neither, however the levels
    // round, so the width and the step stay within their budgets.
    long sloped = 0;
    const int slopes = longPart ? 200 : 80;
    for (int k = 1; k <= slopes; ++k) {
        const double z = -0.0127 * k;
        const double top = z + L, part = top - z;
        sloped += (z - (top - part)) + (L - part) < 0 ? 1 : 0;
        RampOptions3 rw;
        rw.width = 4;
        rw.step = 0.5;
        RampReport3 rep;
        const auto b = rampBounds(*line3({0, 0, z}, {20, 0, z + 2}).value, t, rw, Options3(), Limits3(), &rep);
        CHECK_MSG(b.hasValue() && rep.width <= rw.width && rep.step <= rw.step,
                  "R11 report at k " + std::to_string(k) + ": width " + std::to_string(rep.width) + " step " +
                      std::to_string(rep.step));
    }
    CHECK_MSG(sloped > slopes / 20, "R11: too few sloped moves whose top rounds up");
    // The full radius above the curved band, at any step and level.
    struct Row {
        CutterProfile3 profile;
        double radius, corner, angle;
    };
    const double deg = 3.14159265358979323846 / 180.0;
    for (const Row& w : {Row{CutterProfile3::Drill, 6.35, 0, 118 * deg}, Row{CutterProfile3::Drill, 2.1, 0, 90 * deg},
                         Row{CutterProfile3::Drill, 5, 0, 140 * deg}, Row{CutterProfile3::BallEnd, 3.175, 0, 0},
                         Row{CutterProfile3::BullNose, 6.35, 0.8, 0}})
        for (double step : {0.5, 0.2, 0.05})
            for (int k = 1; k <= (longPart ? 20 : 5); ++k) {
                Tool3 d;
                d.profile = w.profile;
                d.radius = w.radius;
                d.length = 40;
                d.corner = w.corner;
                if (w.profile == CutterProfile3::Drill)
                    d.angle = w.angle;
                ro.step = step;
                const double z = -0.317 * k;
                RampReport3 rep;
                const auto b = rampBounds(*line3({1, 2, z + 5}, {1, 2, z}).value, d, ro, Options3(), Limits3(), &rep);
                CHECK(b.hasValue() && !b.value->empty());
                if (!b.hasValue() || b.value->empty())
                    return;
                const RampSlab3& s = b.value->back();
                const double rho = std::sqrt(s.inner.area() / 3.14159265358979323846);
                CHECK_MSG(std::fabs(rho - (w.radius - rep.delta)) < 1e-12 * 40 && s.high - s.low > 30,
                          "R11 full radius: " + std::to_string(rho) + " of " + std::to_string(w.radius) + " at step " + std::to_string(step));
            }
}

void tRefine()
{
    camclip::test::setContext("R3");
    const Segment3 seg = *line3(Point3{-20, 0, -2}, Point3{20, 5, -10}).value;
    Cutter3 c;
    c.radius = 3;
    c.length = 12;
    double prev = 0;
    for (double w : {2.0, 1.0, 0.5, 0.25}) {
        RampOptions3 ro;
        ro.width = w;
        RampReport3 rep;
        const auto b = rampBounds(seg, c, ro, Options3(), Limits3(), &rep);
        if (!CHECK(b.hasValue()))
            return;
        CHECK(rep.width <= w);
        if (prev > 0) {
            const double ratio = rep.unresolvedVolume / prev;
            CHECK_MSG(ratio > 0.35 && ratio < 0.65, "unresolved volume ratio " + std::to_string(ratio));
        }
        prev = rep.unresolvedVolume;
        std::printf("R3 width %.3g: %zu slabs, width bound %.6g, unresolved volume %.6g\n", w, rep.slabs, rep.width,
                    rep.unresolvedVolume);
    }
}

// ---- R4: direction, level moves and plunges.

// The width budget of the curved tools: met by the report for every kind of move, and by slabs
// that are thinner than the curved part of the tool where the budget is below the radius.
void tCurvedWidth(bool longPart)
{
    camclip::test::setContext("R3 curved width");
    for (const CutterProfile3 kind : {CutterProfile3::BallEnd, CutterProfile3::BullNose, CutterProfile3::Drill})
        for (int i = 0; i < 12; i += longPart ? 1 : 12) {
            Tool3 t;
            t.profile = kind;
            t.radius = 1 + 0.2 * i;
            t.corner = kind == CutterProfile3::BallEnd ? t.radius : kind == CutterProfile3::BullNose ? 0.5 * t.radius : 0.0;
            t.angle = kind == CutterProfile3::Drill ? 2.0 : 0.0;
            t.length = 15;
            RampOptions3 ro;
            ro.width = t.radius * (kind == CutterProfile3::BullNose ? 0.4 : 0.8);
            const double z = -3.1 - 0.01 * i;
            for (const Segment3& m :
                 {*line3({0, 0, z}, {9, 1, z}).value, *line3({0, 0, z}, {9, 1, z + 3}).value, *line3({0, 0, z}, {0, 0, z + 3}).value,
                  *arc3({5, 0, z}, {0, 5, z}, {0, 0, 0}, false, 0).value, *arc3({5, 0, z}, {0, 5, z + 3}, {0, 0, 0}, false, 0).value}) {
                RampReport3 rep;
                const auto b = rampBounds(m, t, ro, Options3(), Limits3(), &rep);
                CHECK(b.hasValue());
                CHECK_MSG(rep.width <= ro.width, "width " + std::to_string(rep.width) + " budget " + std::to_string(ro.width));
                CHECK_MSG(rep.step < toolCurvedHeight(t), "step " + std::to_string(rep.step));
            }
        }
}

void tDirection()
{
    camclip::test::setContext("R4");
    Cutter3 c;
    c.radius = 2.5;
    c.length = 10;
    RampOptions3 ro;
    ro.width = 0.5;
    const Segment3 up = *line3(Point3{-10, -3, -9}, Point3{12, 4, -1}).value;
    LayeredSolid a = block(40, -20, 0), b = a;
    CHECK(cutRamp(a, up, c, ro).hasValue());
    CHECK(cutRamp(b, reversed(up), c, ro).hasValue());
    CHECK(a == b);
    const Segment3 hx = *arc3(Point3{5, 0, -2}, Point3{0, 5, -9}, Point3{0, 0, 0}, false, 1).value;
    LayeredSolid d = block(40, -20, 0), e = d;
    CHECK(cutRamp(d, hx, c, ro).hasValue());
    CHECK(cutRamp(e, reversed(hx), c, ro).hasValue());
    CHECK(d == e);
    Tool3 ball;
    ball.profile = CutterProfile3::BallEnd;
    ball.radius = ball.corner = 2;
    ball.length = 9;
    LayeredSolid f = block(40, -20, 0), h = f;
    RampOptions3 rs;
    rs.step = 0.25;
    CHECK(cutRamp(f, up, ball, rs).hasValue());
    CHECK(cutRamp(h, reversed(up), ball, rs).hasValue());
    CHECK(f == h);

    const Segment3 level = *line3(Point3{-10, 0, -5}, Point3{10, 0, -5}).value;
    RampReport3 rep;
    const auto lb = rampBounds(level, c, ro, Options3(), Limits3(), &rep);
    CHECK(lb.hasValue() && lb.value->size() == 1 && lb.value->front().low == -5 && lb.value->front().high == 5);
    const Segment3 plunge = *line3(Point3{1, 2, 0}, Point3{1, 2, -7}).value;
    const auto pb = rampBounds(plunge, c, ro);
    CHECK(pb.hasValue() && pb.value->size() == 1 && pb.value->front().low == -7 && pb.value->front().high == 10);
    if (pb.hasValue() && !pb.value->empty()) {
        const double area = pb.value->front().inner.area();
        CHECK(area > 0.999 * 3.14159265358979 * 2.5 * 2.5 && area < 3.14159265358979 * 2.5 * 2.5);
    }
}

// ---- R5, R6: budget exhaustion and refusals.

void tRefusals()
{
    camclip::test::setContext("R5");
    Cutter3 c;
    c.radius = 2;
    c.length = 10;
    const Segment3 seg = *line3(Point3{-10, 0, -1}, Point3{10, 0, -6}).value;
    LayeredSolid s = block(30, -20, 0);
    const LayeredSolid before = s;
    Limits3 lim;
    lim.slabs = 20;
    RampOptions3 ro;
    ro.width = 0.05;
    const auto r = cutRamp(s, seg, c, ro, Options3(), lim);
    CHECK(!r.hasValue() && r.status == Status3::ResourceLimit);
    CHECK(s == before);
    ro.width = 1e-12;
    const auto r2 = cutRamp(s, seg, c, ro);
    CHECK(!r2.hasValue() && r2.status == Status3::InvalidInput && r2.reason == Reason3::BadParameter);
    CHECK(s == before);

    camclip::test::setContext("R6");
    ro.width = 1;
    // The budgets of an arc about x, on a stock that stays as it is.
    const Segment3 ax = *arc3(Point3{0, 0, -5}, Point3{0, 5, -10}, Point3{0, 5, -5}, false, 0, Axis3::X).value;
    ro.width = 1e-12;
    const auto r3 = cutRamp(s, ax, c, ro);
    CHECK(!r3.hasValue() && r3.status == Status3::InvalidInput && r3.reason == Reason3::BadParameter);
    ro.width = 0.05;
    const auto r4 = cutRamp(s, ax, c, ro, Options3(), lim);
    CHECK(!r4.hasValue() && r4.status == Status3::ResourceLimit);
    CHECK(s == before);
    ro.width = 1;
    CHECK(rampBounds(ax, c, ro).hasValue());
    Cutter3 tilt = c;
    tilt.axis = Vector3{0, 1, 1};
    CHECK(rampBounds(seg, tilt, ro).reason == Reason3::TiltedAxis);
    Cutter3 bull = c;
    bull.profile = CutterProfile3::BullNose;   // a Cutter3 has no corner
    CHECK(rampBounds(seg, bull, ro).status == Status3::InvalidInput);
    Tool3 t = toolOf(c);
    t.profile = CutterProfile3::BullNose;
    t.corner = 3;   // above the radius
    CHECK(rampBounds(seg, t, ro).reason == Reason3::BadParameter);
    t.corner = 0;
    CHECK(rampBounds(seg, t, ro).reason == Reason3::BadParameter);
    t.profile = CutterProfile3::Drill;
    t.angle = 3.2;
    CHECK(rampBounds(seg, t, ro).reason == Reason3::BadParameter);
    t.angle = 0.1;   // a long point: hc = 2 / tan(0.05) = 40 > length
    CHECK(rampBounds(seg, t, ro).reason == Reason3::BadParameter);
    Cutter3 ballc = c;
    ballc.profile = CutterProfile3::BallEnd;
    CHECK(rampBounds(seg, ballc, ro).hasValue());
}

// ---- R7: tools against closed forms.

double volumeOf(const LayeredSolid& s) { return *volume(s).value; }

// The volume of the tip of a tool up to its curved height hc.
Real tipVolume(const Tool3& t)
{
    const Real r = t.radius;
    switch (t.profile) {
    case CutterProfile3::FlatEnd:
        return 0;
    case CutterProfile3::BallEnd:
        return 2 * kPi * r * r * r / 3;
    case CutterProfile3::BullNose: {
        const Real c = t.corner;
        return kPi * ((r - c) * (r - c) * c + kPi / 2 * (r - c) * c * c + 2 * c * c * c / 3);
    }
    case CutterProfile3::Drill: {
        const Real hc = r / std::tan((Real)t.angle / 2);
        return kPi * r * r * hc / 3;
    }
    }
    return 0;
}

void checkVolume(const char* what, const Tool3& tool, const Segment3& move, Real exact)
{
    double prevUnresolved = 0;
    for (double w : {0.4, 0.1, 0.025}) {
        camclip::test::setContext(std::string("R7 ") + what + " step " + std::to_string(w));
        LayeredSolid s = block(40, -20, 0);
        const double v0 = volumeOf(s);
        RampOptions3 ro;
        ro.step = w;
        const auto r = cutRamp(s, move, tool, ro);
        if (!CHECK(r.hasValue()))
            return;
        const Real removed = v0 - volumeOf(s);
        const Real unres = r.value->unresolvedVolume;
        const Real tol = Real(1e-9) * v0;
        CHECK_MSG(removed <= exact + tol, std::string(what) + ": removed " + std::to_string(double(removed)) +
                                              " above exact " + std::to_string(double(exact)));
        CHECK_MSG(removed + unres >= exact - tol, std::string(what) + ": removed " + std::to_string(double(removed)) +
                                                      " + unresolved " + std::to_string(double(unres)) +
                                                      " below exact " + std::to_string(double(exact)));
        if (prevUnresolved > 1e-6 * v0)
            CHECK_MSG(unres < 0.75 * prevUnresolved, std::string(what) + ": unresolved volume does not shrink");
        prevUnresolved = double(unres);
        std::printf("R7 %-10s step %-6g slabs %5zu  removed %.6f  exact %.6f  unresolved %.6f\n", what, w,
                    r.value->slabs, double(removed), double(exact), double(unres));
    }
}

void tClosedForms()
{
    // Plunges from above the stock's top to tip level -D (D = 6): exact removal = tip volume +
    // pi r^2 (D - hc).
    const double D = 6;
    const Segment3 plunge = *line3(Point3{3, -2, 2}, Point3{3, -2, -D}).value;
    Tool3 t;
    t.radius = 2.5;
    t.length = 15;
    t.profile = CutterProfile3::BallEnd;
    t.corner = t.radius;
    checkVolume("ball", t, plunge, tipVolume(t) + kPi * Real(6.25) * (D - Real(2.5)));
    t.profile = CutterProfile3::BullNose;
    t.corner = 1;
    checkVolume("bull", t, plunge, tipVolume(t) + kPi * Real(6.25) * (D - 1));
    t.profile = CutterProfile3::Drill;
    t.angle = 2.0594885173533086;   // 118 degrees
    const Real hc = Real(2.5) / std::tan(Real(1.0297442586766543));
    checkVolume("drill", t, plunge, tipVolume(t) + kPi * Real(6.25) * (D - hc));
    t.profile = CutterProfile3::FlatEnd;
    checkVolume("flat", t, plunge, kPi * Real(6.25) * D);
    // A ball-end slot at tip level -D of length S: the plunge volume at its start and the
    // extruded cross-section (half disc and rectangle) along it.
    const double S = 20;
    const Segment3 slot = *line3(Point3{-10, 1, -D}, Point3{10, 1, -D}).value;
    t.profile = CutterProfile3::BallEnd;
    t.corner = t.radius;
    const Real section = kPi * Real(6.25) / 2 + 2 * Real(2.5) * (D - Real(2.5));
    checkVolume("ball slot", t, slot, tipVolume(t) + kPi * Real(6.25) * (D - Real(2.5)) + S * section);
}

// ---- R8: the volume budget.

void tVolumeBudget()
{
    camclip::test::setContext("R8");
    const Segment3 seg = *line3(Point3{-15, 0, -1}, Point3{15, 3, -9}).value;
    Tool3 t;
    t.profile = CutterProfile3::BallEnd;
    t.radius = t.corner = 3;
    t.length = 14;
    RampOptions3 ro;
    ro.volume = 25;
    RampReport3 rep;
    const auto b = rampBounds(seg, t, ro, Options3(), Limits3(), &rep);
    CHECK(b.hasValue() && rep.unresolvedVolume <= 25);
    std::printf("R8 volume budget 25: %zu slabs, width %.4g, unresolved %.4g\n", rep.slabs, rep.width,
                rep.unresolvedVolume);
    LayeredSolid s = block(30, -20, 0);
    const LayeredSolid before = s;
    Limits3 lim;
    lim.slabs = 60;
    ro.volume = 0.01;
    const auto r = cutRamp(s, seg, t, ro, Options3(), lim);
    CHECK(!r.hasValue() && r.status == Status3::ResourceLimit);
    CHECK(s == before);
}

// ---- R9: a path as one transaction.

void tPath()
{
    camclip::test::setContext("R9");
    const Frame3 frame;
    std::vector<Segment3> segs;
    segs.push_back(*line3(Point3{-12, -8, 3}, Point3{-12, -8, -2}).value);     // plunge
    segs.push_back(*line3(Point3{-12, -8, -2}, Point3{6, -8, -7}).value);      // ramp
    segs.push_back(*line3(Point3{6, -8, -7}, Point3{6, 4, -7}).value);         // level
    segs.push_back(*arc3(Point3{6, 4, -7}, Point3{0, 10, -10}, Point3{0, 4, 0}, false, 1).value);   // helix
    segs.push_back(*line3(Point3{0, 10, -10}, Point3{0, 10, 3}).value);        // retract
    const Path3 path = *makePath3(frame, segs).value;
    std::vector<bool> cutting{true, true, true, true, false};
    Tool3 t;
    t.profile = CutterProfile3::BullNose;
    t.radius = 2;
    t.corner = 0.5;
    t.length = 12;
    RampOptions3 ro;
    ro.step = 0.4;
    LayeredSolid s = block(30, -20, 0);
    const LayeredSolid before = s;
    const auto r = cutPathBounded(s, path, cutting, t, ro);
    if (!CHECK(r.hasValue()))
        return;
    std::printf("R9 path: %zu slabs, width %.4g, unresolved %.4g\n", r.value->slabs, r.value->width,
                r.value->unresolvedVolume);
    // Every removed point is removed by one of the cutting moves.
    std::vector<Move> moves;
    for (std::size_t i = 0; i < 4; ++i) {
        moves.push_back(moveOf(segs[i]));
    }
    const Profile p = profileOf(t);
    Rng g(99);
    long removed = 0;
    for (int k = 0; k < 3000; ++k) {
        const double qx = g.uniform(-16, 10), qy = g.uniform(-12, 14), qz = g.uniform(-12, 0);
        if (!inStock(before, qx, qy, qz) || inStock(s, qx, qy, qz))
            continue;
        ++removed;
        bool any = false;
        for (const Move& m : moves)
            any = any || truth(m, p, qx, qy, qz, Real(1e-9)) != Truth::Kept;
        CHECK_MSG(any, "removed point no cutting move removes");
    }
    CHECK(removed > 50);
    // A frame mismatch leaves the stock unchanged.
    LayeredSolid other(*makeFrame(Point3{1, 0, 0}, Vector3{0, 0, 1}, Vector3{1, 0, 0}).value);
    CHECK(cutPathBounded(other, path, cutting, t, ro).reason == Reason3::FrameMismatch);
    std::vector<bool> shortFlags{true};
    LayeredSolid s2 = before;
    CHECK(cutPathBounded(s2, path, shortFlags, t, ro).reason == Reason3::BadParameter);
    CHECK(s2 == before);
    // The outer bounds: the same cut with them; everything removed lies in them, and so does all of
    // the uncertain volume; a failure leaves them alone.
    LayeredSolid outer = before;
    CHECK(!cutPathBounded(s2, path, shortFlags, t, ro, Options3(), Limits3(), &outer).hasValue());
    CHECK(outer == before);
    CHECK(cutPathBounded(s2, path, cutting, t, ro, Options3(), Limits3(), &outer).hasValue());
    CHECK(s2 == s);
    const auto gone = subtract(before, s), sure = subtract(before, outer);
    if (CHECK(gone.hasValue() && sure.hasValue())) {
        const auto outside = subtract(*gone.value, outer);
        CHECK(outside.hasValue() && *volume(*outside.value).value <= 1e-9 * *volume(before).value);
        const double left = *volume(s).value - *volume(*sure.value).value;
        CHECK(r.value->uncertainVolume > 0.0 &&
              std::fabs(left - r.value->uncertainVolume) <= 1e-9 * *volume(before).value);
    }
    LayeredSolid s3 = before;
    CHECK(cutPathBounded(s3, path, cutting, t, ro, Options3(), Limits3(), &s3).hasValue() && s3 == s);
}

// ---- R12: moves that follow one another.

// A chain of 3 to 10 moves within the block: lines, plunges and arcs, level or sloped.
std::vector<Segment3> randomChain(Rng& g)
{
    std::vector<Segment3> segs;
    const std::size_t n = static_cast<std::size_t>(g.range(3, 10));
    Point3 p{g.uniform(-15, 15), g.uniform(-15, 15), g.uniform(-9, 1)};
    while (segs.size() < n) {
        Point3 q = p;
        if (!g.coin(0.35))
            q.z = std::min(2.0, std::max(-14.0, p.z + g.uniform(-4, 4)));
        Result3<Segment3> seg;
        if (g.coin(0.12)) {
            if (q.z != p.z)
                seg = line3(p, q);
        } else if (g.coin()) {
            q.x = g.uniform(-20, 20);
            q.y = g.uniform(-20, 20);
            seg = line3(p, q);
        } else {
            const double R = g.uniform(1, 12), a = g.uniform(0, 6.283185307179586);
            const Point3 o{p.x - R * std::cos(a), p.y - R * std::sin(a), 0.0};
            const bool cw = g.coin();
            const int turns = g.coin(0.1) ? 1 : 0;
            const double b = a + (cw ? -1.0 : 1.0) * g.uniform(0.2, 5.8);
            q.x = o.x + R * std::cos(b);
            q.y = o.y + R * std::sin(b);
            if (std::fabs(o.x) + R < 24 && std::fabs(o.y) + R < 24)
                seg = arc3(p, q, o, cw, turns);
        }
        if (!seg.hasValue())
            continue;
        segs.push_back(*seg.value);
        p = seg.value->end();
    }
    return segs;
}

// A chain of 6 to 14 moves for a curved tool: level lines and arcs, now and then a plunge to
// another level.
std::vector<Segment3> levelChain(Rng& g)
{
    std::vector<Segment3> segs;
    const std::size_t n = static_cast<std::size_t>(g.range(6, 14));
    Point3 p{g.uniform(-15, 15), g.uniform(-15, 15), g.uniform(-9, 1)};
    while (segs.size() < n) {
        Point3 q = p;
        Result3<Segment3> seg;
        if (g.coin(0.15)) {
            q.z = g.uniform(-12, 1);
            seg = line3(p, q);
        } else if (g.coin(0.6)) {
            q.x = g.uniform(-20, 20);
            q.y = g.uniform(-20, 20);
            seg = line3(p, q);
        } else {
            const double R = g.uniform(1, 12), a = g.uniform(0, 6.283185307179586);
            const Point3 o{p.x - R * std::cos(a), p.y - R * std::sin(a), 0.0};
            const bool cw = g.coin();
            const double b = a + (cw ? -1.0 : 1.0) * g.uniform(0.2, 5.8);
            q.x = o.x + R * std::cos(b);
            q.y = o.y + R * std::sin(b);
            if (std::fabs(o.x) + R < 24 && std::fabs(o.y) + R < 24)
                seg = arc3(p, q, o, cw, 0);
        }
        if (!seg.hasValue())
            continue;
        segs.push_back(*seg.value);
        p = seg.value->end();
    }
    return segs;
}

// Passes on rings about one centre, back and forth: a ramp down, a level arc, a ramp up, and a
// line at the top level to the next ring.
std::vector<Segment3> ringPasses(double R, double stepOver, int passes, double depth)
{
    std::vector<Segment3> segs;
    const Point3 o{-2e-5, -2e-5, 0.0};
    const double angle[4] = {0.3, 0.6, 1.0, 1.3};
    auto at = [&](double r, double a, double z) { return Point3{o.x + r * std::cos(a), o.y + r * std::sin(a), z}; };
    for (int i = 0; i < passes; ++i) {
        const double r = R + i * stepOver;
        const bool cw = i % 2 != 0;
        const double z[4] = {0.0, -depth, -depth, 0.0};
        Point3 p = at(r, angle[cw ? 3 : 0], 0.0);
        if (!segs.empty()) {
            segs.push_back(*line3(segs.back().end(), p).value);
            p = segs.back().end();
        }
        for (int k = 1; k < 4; ++k) {
            segs.push_back(*arc3(p, at(r, angle[cw ? 3 - k : k], z[k]), o, cw, 0).value);
            p = segs.back().end();
        }
    }
    return segs;
}

long gReached = 0;   // points of the reach check

struct RunClock {   // R12_RATIO: the time of each chain
    std::chrono::steady_clock::time_point t0 = std::chrono::steady_clock::now();
    ~RunClock()
    {
        if (std::getenv("R12_RATIO"))
            std::printf("R12 chain %.2f s\n", std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
    }
};

void checkRun(const std::vector<Segment3>& segs, const Tool3& t, const RampOptions3& ro, const LayeredSolid& before,
              double half, Rng& g, int points)
{
    const RunClock clock;
    const Result3<Path3> path = makePath3(Frame3(), segs);
    if (!CHECK(path.hasValue()))
        return;
    LayeredSolid s = before;
    detail3::PathBoundsForTest bounds;
    detail3::setPathBoundsForTest(&bounds);
    const auto r = cutPathBounded(s, *path.value, std::vector<bool>(segs.size(), true), t, ro);
    detail3::setPathBoundsForTest(nullptr);
    if (!CHECK(r.hasValue()))
        return;
    if (ro.width > 0)
        CHECK_MSG(r.value->width <= ro.width, "width over by " + std::to_string((r.value->width / ro.width - 1) * 1e15) + "e-15");
    if (ro.step > 0)
        CHECK(r.value->step <= ro.step);
    // The same moves, one call each; and with finer steps.
    LayeredSolid alone = before, fine = before;
    RampOptions3 rf;
    rf.step = (ro.step > 0 ? ro.step : 1.0) / 4;
    for (const Segment3& m : segs)
        if (!CHECK(cutRamp(alone, m, t, ro).hasValue()) || !CHECK(cutRamp(fine, m, t, rf).hasValue()))
            return;
    const double vb = *volume(before).value, vs = *volume(s).value, vf = *volume(fine).value;
    const double tol = 1e-8 * vb;   // the margins of 16 eps about every outline
    if (t.profile == CutterProfile3::FlatEnd) {
        const double more = *volume(*subtract(s, alone).value).value;
        CHECK_MSG(more <= tol, "the path keeps " + std::to_string(more) + " that single cuts remove");
    }
    const double all = vb - vs + r.value->uncertainVolume;
    CHECK_MSG(all >= vb - vf - tol, "removed and uncertain " + std::to_string(all) + " of " + std::to_string(vb - vf));
    std::vector<Move> moves;
    for (const Segment3& m : segs)
        moves.push_back(moveOf(m));
    const Profile p = profileOf(t);
    // The floor of a level move with a flat bottom is a level of its slabs.
    if (t.profile == CutterProfile3::BullNose && t.corner < 0.9 * t.radius)
        for (const Move& m : moves)
            if (m.dz == 0)
                CHECK_MSG(!inStock(s, double(m.x(Real(0.5))), double(m.y(Real(0.5))), double(m.sz) + 1e-7), "stock at the floor of a level move");
    for (int k = 0; k < points; ++k) {
        const Move& m = moves[static_cast<std::size_t>(g.range(0, static_cast<int>(moves.size()) - 1))];
        const Real u = g.uniform();
        const double qx = double(m.x(u) + g.uniform(-1.1, 1.1) * p.r), qy = double(m.y(u) + g.uniform(-1.1, 1.1) * p.r);
        // Near the tip or near the top of the tool.
        const double qz = double(m.z(u) + (g.coin() ? g.uniform(-0.1, 0.3) : g.uniform(0.7, 1.1)) * p.L);
        if (std::fabs(qx) >= half || std::fabs(qy) >= half || !inStock(before, qx, qy, qz))
            continue;
        if (inStock(s, qx, qy, qz)) {
            if (!inStock(bounds.outer, qx, qy, qz))
                CHECK_MSG(truth(m, p, qx, qy, qz, Real(1e-9)) != Truth::Removed, "exactly removed point outside the outer bounds");
            continue;
        }
        bool any = truth(m, p, qx, qy, qz, Real(1e-9)) != Truth::Kept;   // the likely one first
        for (std::size_t i = 0; i < moves.size() && !any; ++i)
            any = truth(moves[i], p, qx, qy, qz, Real(1e-9)) != Truth::Kept;
        CHECK_MSG(any, "removed point that no move removes");
    }
    // What the inner bounds must reach with slabs at most h thick. A flat end of radius rho(u) lies
    // in the tool from u above its tip on. The slab around a point starts at most h below it, and the
    // tips of a slab are resolved to h: with its tip u + h higher, its top 2 h lower and its radius
    // smaller by the radius steps (one quantum, two sagittas of chords), all it removes is removed.
    if (t.profile != CutterProfile3::FlatEnd && ro.step > 0) {
        const double hc = toolCurvedHeight(t), h = ro.step, q = std::min(t.radius / 4, 0.5 * h * t.radius / hc);
        for (int k = 0; k < 4 * points; ++k) {
            const Move& m = moves[static_cast<std::size_t>(g.range(0, static_cast<int>(moves.size()) - 1))];
            const double u = hc * g.uniform(0.1, 1.0);
            Profile f;
            f.r = p.rho(u) - 3 * q - 0.02 * t.radius;
            f.L = t.length - u - 3 * h;
            if (f.r <= 0 || f.L <= 0)
                continue;
            const Real v = g.uniform();
            const double a = g.uniform(0, 6.283185307179586), d = double(f.r) * std::sqrt(g.uniform());
            const double qx = double(m.x(v)) + d * std::cos(a), qy = double(m.y(v)) + d * std::sin(a);
            const double qz = double(m.z(v)) + u + h + (g.coin(0.7) ? g.uniform(0, 0.5) * h : g.uniform() * double(f.L));
            if (std::fabs(qx) >= half || std::fabs(qy) >= half || !inStock(before, qx, qy, qz))
                continue;
            if (truth(m, f, qx, qy, qz - (u + h), Real(1e-9)) == Truth::Removed) {
                ++gReached;
                CHECK_MSG(!inStock(s, qx, qy, qz), "stock that slabs of the step must remove, at height " + std::to_string(u));
            }
        }
    }
}

// The ends of moves that are no shared level of the path (its levels start at its lowest tip): the
// outer bound reaches down to the lowest tip of a sloped move, the inner one to the floor of a
// level move.
void tSharedLevels()
{
    camclip::test::setContext("R12 shared levels");
    for (int i = 0; i < 8; ++i) {
        Tool3 t;
        t.profile = CutterProfile3::BullNose;
        t.radius = 3;
        t.corner = 1;
        t.length = 15;
        const double low = -3.37 - 0.071 * i, high = -2.11 - 0.053 * i;
        const std::vector<Segment3> segs{*line3({-10, 0, low}, {0, 0, high}).value, *line3({0, 0, high}, {8, 0, high}).value,
                                         *line3({8, 0, high}, {8, 0, -8}).value};
        RampOptions3 o;
        o.step = 0.5;
        LayeredSolid s = block(30, -20, 0);
        detail3::PathBoundsForTest bounds;
        detail3::setPathBoundsForTest(&bounds);
        const auto r = cutPathBounded(s, *makePath3(Frame3(), segs).value, std::vector<bool>(segs.size(), true), t, o);
        detail3::setPathBoundsForTest(nullptr);
        if (!CHECK(r.hasValue()))
            return;
        for (const double up : {1e-7, 0.01, 0.1}) {
            CHECK_MSG(inStock(bounds.outer, -10, 0, low + up), "the lowest tip of a sloped move is outside the outer bound");
            CHECK_MSG(!inStock(s, 3.5, 0, high + up), "stock at the floor of a level move");
            CHECK_MSG(inStock(s, 3.5, 0, high - up), "cut below the floor of a level move");
        }
    }
}

// Short line moves over a wavy surface: rows of a raster, a spiral, or a walk with sharp turns, moves
// back along the move before, level stretches and steep ones.
std::vector<Segment3> surfaceChain(Rng& g, std::size_t n, double radius)
{
    const double amp = g.uniform(0.5, 3.0), wave = g.uniform(0.15, 0.6), base = g.uniform(-9, -4), dir = g.uniform(0, 6.283185307179586);
    const double len = radius * g.uniform(0.1, 0.6);
    const int shape = g.range(0, 2);
    auto height = [&](double x, double y) { return base + amp * std::sin(wave * x) * std::cos(0.7 * wave * y); };
    std::vector<Point3> p;
    if (shape == 0) {   // rows
        const std::size_t row = 3 + n / 3;
        const double over = radius * g.uniform(0.1, 0.5);
        for (std::size_t i = 0; i <= n; ++i) {
            const std::size_t r = i / row, k = r % 2 ? row - 1 - i % row : i % row;
            const double u = len * double(k) - 5, v = over * double(r);
            p.push_back(Point3{u * std::cos(dir) - v * std::sin(dir), u * std::sin(dir) + v * std::cos(dir), 0});
        }
    } else if (shape == 1) {   // a spiral
        for (std::size_t i = 0; i <= n; ++i) {
            const double a = dir + 0.45 * double(i), R = radius * (0.3 + 0.08 * double(i));
            p.push_back(Point3{R * std::cos(a), R * std::sin(a), 0});
        }
    } else {
        double a = dir;
        Point3 q{g.uniform(-5, 5), g.uniform(-5, 5), 0};
        p.push_back(q);
        while (p.size() <= n) {
            a += g.coin(0.15) ? g.uniform(-3.1, 3.1) : g.uniform(-0.25, 0.25);
            if (p.size() > 1 && g.coin(0.08)) {   // back to the point before the last
                p.push_back(p[p.size() - 2]);
                continue;
            }
            q = p.back();
            q.x += len * std::cos(a);
            q.y += len * std::sin(a);
            if (std::hypot(q.x, q.y) > 15)
                a += 3.141592653589793;
            else
                p.push_back(q);
        }
    }
    for (Point3& q : p)
        q.z = height(q.x, q.y);
    for (std::size_t i = 1; i < p.size(); ++i) {
        if (p[i].x == p[i - 1].x && p[i].y == p[i - 1].y)
            p[i].x += len;
        if (g.coin(0.08))
            p[i].z = p[i - 1].z;   // level
        else if (g.coin(0.05))
            p[i].z = std::max(-14.0, std::min(1.0, p[i].z + g.uniform(-3, 3)));
    }
    std::vector<Segment3> segs;
    for (std::size_t i = 1; i < p.size(); ++i)
        segs.push_back(*line3(p[i - 1], p[i]).value);
    return segs;
}

// How far (qx, qy) at height z stays outside the cutter along a line move, at least: the distance to the
// tip's XY position less the radius at z. With a concave radius that is convex along the move.
// below: a gap that is already known; a move that stays farther away by its length alone is left out.
Real gapOf(const Move& m, const Profile& p, Real qx, Real qy, Real z, Real below)
{
    const Real len2 = m.dx * m.dx + m.dy * m.dy;
    const Real near = len2 > 0 ? std::max(Real(0), std::min(Real(1), ((qx - m.sx) * m.dx + (qy - m.sy) * m.dy) / len2)) : Real(0);
    if (std::hypot(m.x(near) - qx, m.y(near) - qy) - p.r >= below)
        return below;
    Real lo = 0, hi = 1;
    if (m.dz == 0) {
        if (m.sz > z || z >= m.sz + p.L)
            return Real(1e9);
    } else {   // the tips in (z - L, z]
        const Real a = (z - m.sz) / m.dz, b = (z - p.L - m.sz) / m.dz;
        lo = std::max(lo, std::min(a, b));
        hi = std::min(hi, std::max(a, b));
        if (lo > hi)
            return Real(1e9);
    }
    Profile whole = p;
    whole.L = Real(1e9);
    auto f = [&](Real t) { return std::hypot(m.x(t) - qx, m.y(t) - qy) - whole.rho(std::max(Real(0), z - m.z(t))); };
    // Golden section: every point but one is kept for the next step.
    const Real gold = Real(0.6180339887498949);
    Real u = hi - (hi - lo) * gold, v = lo + (hi - lo) * gold, fu = f(u), fv = f(v);
    Real least = std::min({f(lo), f(hi), fu, fv});
    for (int i = 0; i < 60 && least > 0; ++i) {   // a covered point needs no more
        if (fu <= fv) {
            hi = v;
            v = u;
            fv = fu;
            u = hi - (hi - lo) * gold;
            fu = f(u);
        } else {
            lo = u;
            u = v;
            fu = fv;
            v = lo + (hi - lo) * gold;
            fv = f(v);
        }
        least = std::min({least, fu, fv});
    }
    return least;
}

// R13: a chain of line moves against its exact section.
void checkChain(const std::vector<Segment3>& segs, const Tool3& t, const RampOptions3& ro, Rng& g, int points)
{
    LayeredSolid s = block(30, -20, 0);
    detail3::PathBoundsForTest bounds;
    detail3::setPathBoundsForTest(&bounds);
    const RunClock clock;
    const auto r = cutPathBounded(s, *makePath3(Frame3(), segs).value, std::vector<bool>(segs.size(), true), t, ro);
    detail3::setPathBoundsForTest(nullptr);
    if (std::getenv("R12_RATIO"))
        std::printf("R13 cut of %d moves, %d slabs: %.2f s\n", int(segs.size()), int(s.slabs().size()),
                    std::chrono::duration<double>(std::chrono::steady_clock::now() - clock.t0).count());
    if (!CHECK(r.hasValue()))
        return;
    if (ro.width > 0)
        CHECK(r.value->width <= ro.width);
    CHECK(ro.step == 0 || r.value->step <= ro.step);
    const Profile p = profileOf(t);
    std::vector<Move> moves;
    for (const Segment3& m : segs)
        moves.push_back(moveOf(m));
    // The outline of the inner bound lies in the section at the bottom of its slab.
    Real worst = -1;
    std::size_t last = 0;   // the move that covered the point before
    for (const Slab3& slab : bounds.inner.slabs())
        for (const Contour& c : slab.region.contours()) {
            const auto& v = c.path.v;
            for (std::size_t i = 0; i < v.size(); ++i) {
                const Point a = v[i].p, b = v[(i + 1) % v.size()].p;
                // The middle of an edge (of an arc, where a move was bounded alone).
                const double bulge = v[i].bulge;
                for (const Point& q : {a, Point{0.5 * (a.x + b.x + (b.y - a.y) * bulge), 0.5 * (a.y + b.y - (b.x - a.x) * bulge)}}) {
                    Real gap = Real(1e9);
                    for (std::size_t n = 0; n < moves.size() && gap > 0; ++n) {
                        const std::size_t k = (last + n) % moves.size();
                        const Real one = gapOf(moves[k], p, q.x, q.y, slab.zLow, gap);
                        if (one < gap) {
                            gap = one;
                            last = gap <= 0 ? k : last;
                        }
                    }
                    worst = std::max(worst, gap);
                }
            }
        }
    CHECK_MSG(worst <= Real(1e-9), "the inner bound stands out by " + std::to_string(double(worst) * 1e6) + "e-6");
    // Points of the rim of the cutter, near the top of a slab (where the outer bound is tight).
    for (int k = 0; k < points; ++k) {
        const Move& m = moves[static_cast<std::size_t>(g.range(0, static_cast<int>(moves.size()) - 1))];
        const Real u = g.coin(0.2) ? Real(g.coin()) : Real(g.uniform());
        double z = double(m.z(u)) + g.uniform(0, 1.2) * toolCurvedHeight(t);
        for (const Slab3& slab : bounds.outer.slabs())
            if (slab.zLow <= z && z < slab.zHigh && g.coin(0.8))
                z = slab.zHigh - 1e-11 * (1 + std::fabs(slab.zHigh));
        const Real rho = p.rho(z - m.z(u)) - Real(1e-10);
        if (rho <= 0 || z >= 0 || z <= -20)
            continue;
        // Across the path, where the outline is, or anywhere.
        const double side = std::atan2(double(m.dy), double(m.dx)) + (g.coin() ? 1 : -1) * 1.5707963267948966;
        const double a = g.coin(0.6) ? side + g.uniform(-0.3, 0.3) : g.uniform(0, 6.283185307179586);
        CHECK_MSG(inStock(bounds.outer, double(m.x(u) + rho * Real(std::cos(a))), double(m.y(u) + rho * Real(std::sin(a))), z),
                  "a point of the cutter's rim is outside the outer bound");
    }
}

// The whole rim of the cutter along a short chain against both bounds of every slab: at 41 positions
// of each move and in 72 directions, the ends of the chain and the steep radius near the tip with them.
void tChainRim()
{
    for (const CutterProfile3 kind : {CutterProfile3::BallEnd, CutterProfile3::BullNose, CutterProfile3::Drill})
        for (const bool back : {false, true}) {
            camclip::test::setContext("R13 rim, tool " + std::to_string(int(kind)) + (back ? " back" : ""));
            Tool3 t;
            t.profile = kind;
            t.radius = 3;
            t.corner = kind == CutterProfile3::BallEnd ? 3.0 : kind == CutterProfile3::BullNose ? 1.0 : 0.0;
            t.angle = kind == CutterProfile3::Drill ? 2.0 : 0.0;
            t.length = 15;
            std::vector<Point3> p{{-6, 0, -6}, {-2, 0, -4.5}, {2, 1, -5.8}, {5, -1, -4.1}, {5.5, 2, -6.3}};
            if (back)
                std::reverse(p.begin(), p.end());
            std::vector<Segment3> segs;
            for (std::size_t i = 1; i < p.size(); ++i)
                segs.push_back(*line3(p[i - 1], p[i]).value);
            RampOptions3 o;
            o.step = 0.4;
            LayeredSolid s = block(30, -20, 0);
            detail3::PathBoundsForTest bounds;
            detail3::setPathBoundsForTest(&bounds);
            const auto r = cutPathBounded(s, *makePath3(Frame3(), segs).value, std::vector<bool>(segs.size(), true), t, o);
            detail3::setPathBoundsForTest(nullptr);
            if (!CHECK(r.hasValue()))
                continue;
            const Profile f = profileOf(t);
            // The outer bound holds the rim at the top of each slab. The inner one reaches it at the
            // bottom, within 2 % of the radius (from a fifth of the curved height above the tip on,
            // where the hulls of discs lie that close to the round tool).
            for (const bool outer : {true, false}) {
                long seen = 0, outside = 0;
                for (const Slab3& slab : (outer ? bounds.outer : bounds.inner).slabs()) {
                    const double z = outer ? slab.zHigh - 1e-11 * (1 + std::fabs(slab.zHigh)) : slab.zLow;
                    const Locator where(slab.region);
                    for (const Segment3& g : segs) {
                        const Move m = moveOf(g);
                        for (int i = 0; i <= 40; ++i) {
                            const Real u = Real(i) / 40, h = z - m.z(u);
                            const Real rho = f.rho(h) - (outer ? Real(1e-10) : Real(0.02 * t.radius));
                            if (rho <= 0 || z >= 0 || (!outer && h < Real(0.2 * toolCurvedHeight(t))))
                                continue;
                            for (int k = 0; k < 72; ++k) {
                                const double a = k * (6.283185307179586 / 72);
                                ++seen;
                                if (where.locate(Point{double(m.x(u) + rho * Real(std::cos(a))), double(m.y(u) + rho * Real(std::sin(a)))}, 0.0) ==
                                    Location::Outside)
                                    ++outside;
                            }
                        }
                    }
                }
                CHECK(seen > 20000);
                CHECK_MSG(outside == 0, std::to_string(outside) + " of " + std::to_string(seen) + " points of the rim are outside the " +
                                            (outer ? "outer" : "inner") + " bound");
            }
        }
}

void tChains(std::uint64_t seed, long count, bool longPart)
{
    Rng g(seed);
    for (long i = 0; i < count; ++i) {
        camclip::test::setContext("R13 chain " + std::to_string(i) + " seed " + std::to_string(seed));
        Tool3 k = randomTool(g, true);
        while (k.profile == CutterProfile3::FlatEnd)
            k = randomTool(g, false);
        RampOptions3 o;
        o.step = toolCurvedHeight(k) / g.uniform(1.5, longPart ? 8.0 : 4.0);
        if (g.coin(0.3))
            o.width = k.radius * g.uniform(1.5, 4.0);
        const std::vector<Segment3> segs = surfaceChain(g, static_cast<std::size_t>(g.range(10, longPart ? 60 : 30)), k.radius);
        checkChain(segs, k, o, g, 3000);
        if (i % (longPart ? 4 : 8) == 0)
            checkRun(std::vector<Segment3>(segs.begin(), segs.begin() + (longPart ? 10 : 5)), k, o, block(30, -20, 0), 30, g, 80);
    }
}

// ---- R14: arcs and helices about x or y. The exact curve, from the plan form.
struct Tips {
    Real ox = 0, oy = 0, oz = 0, R = 0, A = 0, ux = 0, uy = 0, uz = 0, vx = 0, vy = 0, vz = 0, nx = 0, ny = 0, h = 0;
    bool line = false;
    explicit Tips(const Segment3& g)
    {
        ox = g.start().x;
        oy = g.start().y;
        oz = g.start().z;
        if (g.kind() == SegmentKind3::Line) {
            line = true;
            ux = Real(g.end().x) - ox;
            uy = Real(g.end().y) - oy;
            uz = Real(g.end().z) - oz;
            return;
        }
        const HelixForm3 f = *helixForm(g).value;
        ox = f.origin.x, oy = f.origin.y, oz = f.origin.z;
        R = f.radius, A = f.sweep, h = f.rise;
        ux = f.x.x, uy = f.x.y, uz = f.x.z;
        vx = f.y.x, vy = f.y.y, vz = f.y.z;
        nx = f.n.x, ny = f.n.y;
    }
    Real x(Real t) const { return line ? ox + t * ux : ox + R * (std::cos(A * t) * ux + std::sin(A * t) * vx) + h * t * nx; }
    Real y(Real t) const { return line ? oy + t * uy : oy + R * (std::cos(A * t) * uy + std::sin(A * t) * vy) + h * t * ny; }
    Real z(Real t) const { return line ? oz + t * uz : oz + R * (std::cos(A * t) * uz + std::sin(A * t) * vz); }
    // The parameters in [0, 1] at tip level q, and where the curve is highest and lowest.
    void at(Real q, std::vector<Real>& ts) const
    {
        if (line) {
            if (uz != 0)
                ts.push_back((q - oz) / uz);
            return;
        }
        const Real top = std::atan2(vz, uz), c = (q - oz) / R;
        auto angle = [&](Real a) {
            const Real lo = std::min(Real(0), A), hi = std::max(Real(0), A);
            for (a = top + a - 2 * kPi * std::ceil((top + a - lo) / (2 * kPi)); a <= hi; a += 2 * kPi)
                if (a >= lo)
                    ts.push_back(a / A);
        };
        angle(0);
        angle(kPi);
        if (std::fabs(c) < 1) {
            angle(std::acos(c));
            angle(-std::acos(c));
        }
    }
};

// How far (qx, qy, z) is from the cutter at the nearest tip (at most 0: it is cut).
Real gapOfTips(const Tips& m, const Profile& p, Real qx, Real qy, Real z, int n)
{
    std::vector<Real> ts{0, 1};
    m.at(z, ts);
    m.at(z - p.L, ts);
    ts.erase(std::remove_if(ts.begin(), ts.end(), [](Real t) { return t < 0 || t > 1; }), ts.end());
    std::sort(ts.begin(), ts.end());
    Real least = Real(1e9);
    const Real gold = Real(0.6180339887498949);
    for (std::size_t i = 0; i + 1 < ts.size() && least > 0; ++i) {
        const Real mid = m.z((ts[i] + ts[i + 1]) / 2);
        if (!(mid <= z && z < mid + p.L) || ts[i] == ts[i + 1])
            continue;   // none of these tips cuts at z
        Profile whole = p;
        whole.L = Real(1e9);
        auto f = [&](Real t) { return std::hypot(m.x(t) - qx, m.y(t) - qy) - whole.rho(std::max(Real(0), z - m.z(t))); };
        const Real step = (ts[i + 1] - ts[i]) / n;
        Real best = ts[i], fb = f(best);
        for (int k = 1; k <= n && fb > 0; ++k) {
            const Real ft = f(ts[i] + k * step);
            if (ft < fb) {
                fb = ft;
                best = ts[i] + k * step;
            }
        }
        Real lo = std::max(ts[i], best - step), hi = std::min(ts[i + 1], best + step);
        for (int k = 0; k < 50 && fb > 0; ++k) {
            const Real u = hi - (hi - lo) * gold, v = lo + (hi - lo) * gold, fu = f(u), fv = f(v);
            fb = std::min({fb, fu, fv});
            (fu <= fv ? hi : lo) = fu <= fv ? v : u;
        }
        least = std::min(least, fb);
    }
    return least;
}

// The bounds of moves against their exact cutter: the outline of each inner bound lies in the cut at
// both ends of its slab; each outer bound holds the rim at the top of its slab; each inner bound reaches
// the rim at the bottom of its slab within 3 % of the radius. own: how much thicker the slabs of one move
// may be than those given (the slabs of a path are cut at the levels of all its moves).
void checkTips(const std::vector<Segment3>& segs, const Tool3& t, const std::vector<RampSlab3>& slabs, double zlo, double zhi, int positions,
               double spacing = 0, double own = 0)
{
    const Profile p = profileOf(t);
    const double hc = toolCurvedHeight(t);
    std::vector<Tips> moves;
    for (const Segment3& g : segs)
        moves.emplace_back(g);
    Real worst = -1;
    std::size_t last = 0;
    long outside = 0, kept = 0, seenOuter = 0, seenInner = 0;
    for (const RampSlab3& slab : slabs) {
        const double below = std::max(slab.low, slab.high - 1e-11 * (1 + std::fabs(slab.high)));   // in the slab
        for (const Contour& c : slab.inner.contours()) {
            const auto& v = c.path.v;
            for (std::size_t i = 0; i < v.size(); ++i) {
                const Point a = v[i].p, b = v[(i + 1) % v.size()].p;
                const double bulge = v[i].bulge;
                std::vector<Point> at{a, Point{0.5 * (a.x + b.x + (b.y - a.y) * bulge), 0.5 * (a.y + b.y - (b.x - a.x) * bulge)}};
                const double parts = spacing > 0 && bulge == 0 ? std::ceil(std::hypot(b.x - a.x, b.y - a.y) / spacing) : 0;
                for (double k = 1; k < parts; ++k)
                    at.push_back(Point{a.x + k / parts * (b.x - a.x), a.y + k / parts * (b.y - a.y)});
                for (const Point& q : at)
                    for (const double z : {slab.low, below}) {
                        Real gap = Real(1e9);
                        for (std::size_t n = 0; n < moves.size() && gap > 0; ++n) {
                            const std::size_t k = (last + n) % moves.size();
                            gap = std::min(gap, gapOfTips(moves[k], p, q.x, q.y, z, 16));
                            last = gap <= 0 ? k : last;
                        }
                        // The distance may have several minima along an arc: look closer before it counts.
                        for (std::size_t n = 0; n < moves.size() && gap > 0; ++n)
                            gap = std::min(gap, gapOfTips(moves[n], p, q.x, q.y, z, 2000));
                        worst = std::max(worst, gap);
                    }
            }
        }
        const Locator in(slab.inner), out(slab.outer);
        for (const Tips& m : moves)
            for (int i = 0; i <= positions; ++i) {
                const Real u = Real(i) / positions;
                const Real high = p.rho(below - m.z(u)) - Real(1e-10);
                const Real low = p.rho(slab.low - m.z(u)) - Real(0.03 * t.radius);
                const bool cuts = slab.low - m.z(u) >= Real(std::max(0.2 * hc, 0.005 * t.radius) + own) && slab.high <= m.z(u) + p.L - Real(0.005 * t.radius + own);
                for (int k = 0; k < 36; ++k) {
                    const Real co = std::cos(Real(k) * kPi / 18), si = std::sin(Real(k) * kPi / 18);
                    if (high > 0 && below < zhi && below > zlo) {
                        ++seenOuter;
                        outside += out.locate(Point{double(m.x(u) + high * co), double(m.y(u) + high * si)}, 0.0) == Location::Outside;
                    }
                    if (low > 0 && cuts && slab.low >= zlo && slab.high <= zhi) {
                        ++seenInner;
                        kept += in.locate(Point{double(m.x(u) + low * co), double(m.y(u) + low * si)}, 0.0) == Location::Outside;
                    }
                }
            }
    }
    CHECK_MSG(worst <= Real(1e-9), "the inner bound stands out by " + std::to_string(double(worst) * 1e6) + "e-6");
    CHECK(seenOuter > 0);
    CHECK_MSG(outside == 0, std::to_string(outside) + " of " + std::to_string(seenOuter) + " points of the rim are outside the outer bound");
    CHECK_MSG(kept == 0, std::to_string(kept) + " of " + std::to_string(seenInner) + " points of the rim are not reached by the inner bound");
}

// The slabs of one move follow one another over its whole height, and outside the slabs where a part of
// the path begins at its lowest tip, or ends at its highest one, every corner of the outer bound is
// within the width of the inner one.
void checkHeightAndWidth(const Segment3& move, const Tool3& t, const std::vector<RampSlab3>& slabs, double width)
{
    const Tips m(move);
    const Box3 box = *bounds3(move).value;
    if (!CHECK(!slabs.empty()))
        return;
    const double tiny = 1e-9;
    CHECK(slabs.front().low <= box.zmin + tiny && slabs.back().high >= box.zmax + t.length - tiny);
    std::vector<Real> starts, ends;   // the levels of the local minima and maxima of the path
    std::vector<Real> ts{0, 1};
    m.at(0, ts);
    for (Real u : ts) {
        if (u < 0 || u > 1)
            continue;
        const Real z = m.z(u), d = Real(1e-5), before = u - d < 0 ? z : m.z(u - d), after = u + d > 1 ? z : m.z(u + d);
        if (before >= z && after >= z)
            starts.push_back(z);
        if (before <= z && after <= z)
            ends.push_back(z + t.length);
    }
    double worst = 0;
    for (std::size_t k = 0; k < slabs.size(); ++k) {
        const RampSlab3& q = slabs[k];
        CHECK(k == 0 || slabs[k - 1].high == q.low);
        const double near = 0.02 * t.radius;
        bool skip = q.inner.empty();
        for (Real z : starts)
            skip = skip || (q.low < z + near && q.high > z - near);
        for (Real z : ends)
            skip = skip || (q.low < z + near && q.high > z - near);
        if (skip)
            continue;
        const Locator in(q.inner);
        for (const Contour& c : q.outer.contours())
            for (const Vertex& v : c.path.v)
                if (in.locate(v.p, 0.0) == Location::Outside)
                    worst = std::max(worst, in.nearest(v.p).distance);
    }
    CHECK_MSG(worst <= width, "a corner of the outer bound is " + std::to_string(worst) + " off the inner one, width " + std::to_string(width));
}

Segment3 randomVertical(Rng& g, bool whole)
{
    const bool aboutX = g.coin();
    const double R = std::exp(g.uniform(std::log(0.5), std::log(25.0))), a = g.uniform(0, 6.283185307179586);
    const double turn = whole ? 0.0 : g.uniform(0.1, g.coin(0.7) ? std::min(6.0, 12.0 / R) : 6.0);
    const double b = a + turn, cu = g.uniform(-4, 4), cw = g.uniform(-4, 4), cz = g.uniform(-8, -2) - (g.coin() ? R : 0.0);
    const double along = g.coin(0.6) ? 0.0 : g.uniform(-6, 6);
    auto at = [&](double q, double w) {   // aboutX: (y, z) about x; else (x, z) about y
        const double s = cu + R * std::cos(q), z = cz + R * std::sin(q);
        return aboutX ? Point3{w, s, z} : Point3{s, w, z};
    };
    const Point3 c = aboutX ? Point3{cw, cu, cz} : Point3{cu, cw, cz};
    const Point3 from = at(a, cw), to = whole ? at(a, cw + along) : at(b, cw + along);
    return *arc3(from, to, c, g.coin(), whole ? 1 : 0, aboutX ? Axis3::X : Axis3::Y).value;
}

// A thin flat end over the top of a wide dome, with a slab level a little below the top: the chord over the
// top lies below that level while the curve rises above it.
void tVerticalTop()
{
    Tool3 t;
    t.radius = 0.5;
    t.length = 12;
    for (const double half : {4.0, 4.1, 4.2, 4.3})
        for (const double part : {0.2, 0.5, 0.8}) {
          for (const double far : {half, 0.83 * half}) {   // the chord over the top is level, or not
            camclip::test::setContext("R14 top " + std::to_string(half) + " " + std::to_string(part));
            const double R = 25;
            const Segment3 move = *arc3(Point3{-half, 0, std::sqrt(R * R - half * half)}, Point3{far, 0, std::sqrt(R * R - far * far)},
                                        Point3{0, 0, 0}, false, 0, Axis3::Y).value;
            const Box3 box = *bounds3(move).value;
            CHECK(std::fabs(box.zmax - R) < 1e-9);
            RampOptions3 o;
            o.step = (box.zmax - box.zmin - part * t.radius / 512) / 2;
            const auto r = rampBounds(move, t, o);
            if (CHECK(r.hasValue()))
                checkTips({move}, t, *r.value, -1e9, 1e9, 40, 0.04);
          }
        }
}

void tVertical(std::uint64_t seed, long count, bool longPart)
{
    tVerticalTop();
    Rng g(seed);
    for (long i = 0; i < count; ++i) {
        camclip::test::setContext("R14 arc " + std::to_string(i) + " seed " + std::to_string(seed));
        const Tool3 t = randomTool(g, i % 4 == 0);
        const Segment3 move = randomVertical(g, i % 7 == 3);
        const Box3 box = *bounds3(move).value;
        RampOptions3 o;
        o.step = std::max(t.radius, box.zmax - box.zmin) / g.uniform(3, longPart ? 20 : 8);
        if (g.coin(0.3))
            o.width = t.radius * g.uniform(1.5, 4.0);
        RampReport3 rep;
        const auto r = rampBounds(move, t, o, Options3(), Limits3(), &rep);
        if (!CHECK(r.hasValue()))
            continue;
        CHECK(rep.step <= o.step);
        CHECK(o.width == 0 || rep.width <= o.width);
        checkTips({move}, t, *r.value, -1e9, 1e9, 60);
        checkHeightAndWidth(move, t, *r.value, rep.width);
        if (i % 3 == 0) {   // the same point set
            const auto back = rampBounds(reversed(move), t, o);
            double in = 0, out = 0, in2 = 0, out2 = 0;
            if (CHECK(back.hasValue())) {
                for (const RampSlab3& q : *r.value)
                    in += q.inner.area() * (q.high - q.low), out += q.outer.area() * (q.high - q.low);
                for (const RampSlab3& q : *back.value)
                    in2 += q.inner.area() * (q.high - q.low), out2 += q.outer.area() * (q.high - q.low);
                CHECK_MSG(std::fabs(in - in2) <= 2e-3 * out && std::fabs(out - out2) <= 2e-3 * out, "the reversed arc has other bounds");
            }
        }
    }
    // Rows of arcs and lines, up and down over domes and dishes, in one call.
    for (long i = 0; i < std::max(2L, count / 6); ++i) {
        camclip::test::setContext("R14 rows " + std::to_string(i) + " seed " + std::to_string(seed));
        const Tool3 t = randomTool(g, i % 4 == 3);
        const bool alongX = g.coin();
        std::vector<Segment3> segs;
        const double over = t.radius * g.uniform(0.1, 0.5);
        auto put = [&](double s, double w, double z) { return alongX ? Point3{s, w, z} : Point3{w, s, z}; };
        const std::vector<double> ss{-9, -6, 0, 2, 7, 9}, bow{0, g.uniform(1, 3.2), 0, -g.uniform(0.5, 2.4), 0};
        for (int row = 0; row < 3; ++row) {
            const bool back = row % 2 != 0;
            const double w = over * row, z = -5;
            if (row > 0)
                segs.push_back(*line3(put(back ? 9 : -9, w - over, z), put(back ? 9 : -9, w, z)).value);
            for (std::size_t q = 0; q + 1 < ss.size(); ++q) {
                const std::size_t k = back ? ss.size() - 2 - q : q;
                const double s0 = ss[k], s1 = ss[k + 1];
                const Point3 a = put(back ? s1 : s0, w, z), b = put(back ? s0 : s1, w, z);
                if (bow[k] == 0) {
                    segs.push_back(*line3(a, b).value);
                    continue;
                }
                // Through the ends and the point bow above the middle; over the top for bow > 0.
                const double half = 0.5 * (s1 - s0), cz = z + (bow[k] * bow[k] - half * half) / (2 * bow[k]);
                const bool cw = ((bow[k] > 0) != back) == !alongX;   // x to the right has z down for +y towards the viewer
                segs.push_back(*arc3(a, b, put(0.5 * (s0 + s1), w, cz), cw, 0, alongX ? Axis3::Y : Axis3::X).value);
                const Box3 box = *bounds3(segs.back()).value;
                CHECK(bow[k] > 0 ? std::fabs(box.zmax - z - bow[k]) < 1e-9 : std::fabs(z + bow[k] - box.zmin) < 1e-9);
            }
        }
        RampOptions3 o;
        o.step = std::max(0.2, toolCurvedHeight(t) / g.uniform(2, longPart ? 8 : 4));
        LayeredSolid s = block(30, -20, 0);
        detail3::PathBoundsForTest bounds;
        detail3::setPathBoundsForTest(&bounds);
        const auto r = cutPathBounded(s, *makePath3(Frame3(), segs).value, std::vector<bool>(segs.size(), true), t, o);
        detail3::setPathBoundsForTest(nullptr);
        if (!CHECK(r.hasValue()))
            continue;
        CHECK(r.value->step <= o.step);
        // The levels of both unions: every slab of one with the regions of the other.
        std::vector<RampSlab3> slabs;
        std::vector<double> lv;
        for (const LayeredSolid* q : {&bounds.inner, &bounds.outer})
            for (const Slab3& k : q->slabs()) {
                lv.push_back(k.zLow);
                lv.push_back(k.zHigh);
            }
        std::sort(lv.begin(), lv.end());
        lv.erase(std::unique(lv.begin(), lv.end()), lv.end());
        for (std::size_t k = 0; k + 1 < lv.size(); ++k) {
            RampSlab3 q;
            q.low = lv[k];
            q.high = lv[k + 1];
            for (const Slab3& b : bounds.inner.slabs())
                if (b.zLow <= q.low && q.high <= b.zHigh)
                    q.inner = b.region;
            for (const Slab3& b : bounds.outer.slabs())
                if (b.zLow <= q.low && q.high <= b.zHigh)
                    q.outer = b.region;
            slabs.push_back(std::move(q));
        }
        checkTips(segs, t, slabs, -20, 0, 24, 0, o.step);
    }
}

void tRuns(std::uint64_t seed, long count, bool longPart)
{
    Rng g(seed);
    Tool3 t;
    t.radius = 25;
    t.length = 110;
    RampOptions3 ro;
    ro.step = longPart ? 8 : 16;
    camclip::test::setContext("R12 rings");
    checkRun(ringPasses(390, 12, 3, 50), t, ro, block(500, -60, 0), 500, g, 400);
    t.length = 30;   // the top of the tool cuts in the stock, too
    checkRun(ringPasses(390, 12, 2, 50), t, ro, block(500, -60, 0), 500, g, 400);
    t.length = 60;   // only the top of the tool cuts: the outer bounds of the top bands
    checkRun(ringPasses(390, 12, 2, 50), t, ro, block(500, 5, 70), 500, g, 400);
    for (long i = 0; i < count; ++i) {
        camclip::test::setContext("R12 chain " + std::to_string(i) + " seed " + std::to_string(seed));
        Tool3 k = randomTool(g, true);
        RampOptions3 o;
        o.step = g.uniform(0.4, 1.5);
        if (g.coin(0.3))
            o.width = g.uniform(3.0, 12.0);
        checkRun(randomChain(g), k, o, block(30, -20, 0), 30, g, 80);
    }
    for (long i = 0; i < (longPart ? 2 * count : 2); ++i) {
        camclip::test::setContext("R12 level chain " + std::to_string(i) + " seed " + std::to_string(seed));
        Tool3 k = randomTool(g, true);
        while (k.profile == CutterProfile3::FlatEnd)
            k = randomTool(g, false);
        RampOptions3 o;
        o.step = toolCurvedHeight(k) / g.uniform(1.5, longPart ? 6.0 : 3.0);
        if (g.coin(0.3))
            o.width = k.radius * g.uniform(0.8, 1.5);
        checkRun(levelChain(g), k, o, block(30, -20, 0), 30, g, 80);
    }
    for (long i = 0; i < (longPart ? count / 2 : 2); ++i) {
        camclip::test::setContext("R12 sloped chain " + std::to_string(i) + " seed " + std::to_string(seed));
        Tool3 k = randomTool(g, true);
        while (k.profile == CutterProfile3::FlatEnd)
            k = randomTool(g, false);
        RampOptions3 o;
        o.step = toolCurvedHeight(k) / g.uniform(1.5, 3.0);
        const std::vector<Segment3> segs = randomChain(g);
        if (g.coin(0.4)) {
            // A width that the flattest slope meets with slabs of about half the step.
            double flattest = 0;
            for (const Segment3& m : segs) {
                const Move v = moveOf(m);
                if (v.dz != 0)
                    flattest = std::max(flattest, double(v.xySpeed() / std::fabs(v.dz)));
            }
            o.width = 2 * k.radius + 0.5 * o.step * flattest;
        }
        checkRun(segs, k, o, block(30, -20, 0), 30, g, 80);
    }
}

} // namespace

template <class F>
void timed(const char* name, F f)
{
    const auto t0 = std::chrono::steady_clock::now();
    f();
    const double s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::printf("TIME %-28s %8.2f s\n", name, s);
    std::fflush(stdout);
}

int main(int argc, char** argv)
{
    const camclip::test::Args args = camclip::test::parseArgs(argc, argv, 20261218, 12);
    const bool longPart = args.count > 12;
    timed("R10 tool conventions", [] { tToolConventions(); });
    timed("R11 levels", [&] { tLevels(longPart); });
    timed("R3 refinement", [] { tRefine(); });
    timed("R3 curved width", [&] { tCurvedWidth(longPart); });
    timed("R4 direction", [] { tDirection(); });
    timed("R5 R6 refusals", [] { tRefusals(); });
    timed("R7 closed forms", [] { tClosedForms(); });
    timed("R8 volume budget", [] { tVolumeBudget(); });
    timed("R9 path", [] { tPath(); });
    timed("R12 shared levels", [] { tSharedLevels(); });
    timed("R12 runs", [&] { tRuns(args.seed + 4, std::max(1L, args.count / (longPart ? 3 : 6)), longPart); });
    timed("R13 rim", [] { tChainRim(); });
    timed("R13 chains", [&] { tChains(args.seed + 5, longPart ? args.count / 2 : 5, longPart); });
    timed("R14 vertical arcs", [&] { tVertical(args.seed + 6, longPart ? args.count : 8, longPart); });
    timed("R1 R2 lines, flat", [&] { tRandom(args.seed, args.count, false, true); });
    timed("R1 R2 helices, flat", [&] { tRandom(args.seed + 1, std::max(1L, args.count / 6), true, true); });
    timed("R1 R2 lines, any tool", [&] { tRandom(args.seed + 2, std::max(1L, args.count / 2), false, false); });
    timed("R1 R2 helices, any tool", [&] { tRandom(args.seed + 3, std::max(1L, args.count / 8), true, false); });
    camclip::test::setContext("");
    return camclip::test::finish();
}
