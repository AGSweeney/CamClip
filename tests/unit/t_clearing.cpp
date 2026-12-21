// CamClip v1. SPDX-License-Identifier: MIT
//
// EXPERIMENTAL: clearing with a limited engagement (camclip/experimental/clearing.h).
//
//   CL1 the moves: the first is the Entry, each starts at the very point where the one before ends, every path is open and
//       has an extent, the lengths add up
//   CL2 no move leaves the region of the tool centre: its distance to the pocket's boundary is at least the radius
//   CL3 the load, by a meter that knows only the positions of the paths: a cut that is not counted in `over` stays within the
//       limit, and the share of the length over it is small
//   CL4 links cut nothing, by the same meter
//   CL5 nothing is left: every point that the tool can reach is within the radius and the cusp of a position
//   CL6 a link that is called smooth has no corner, nor have the places where it leaves and arrives
//   CL7 powers of two scale the result bit for bit; a repeated call gives the same
//   CL8 the outcomes without a path
//   CL9 both directions: the same checks, and shorter links
//   CL10 random regions with holes
//   CL11 with proveEngagement: CL1 to CL6 on the fixed shapes
//   CL17 steps of a few 1e-8 between a line and an arc: every part has moves
//   CL16 notches the tool fits to a rounding error (horns of angle 0 in the region of the centre): every part has moves
//   CL14 with leads: a Lead reaches at most half the cusp into material not cut (by the meter, 72 points of the rim; bound
//        0.6 cusps), CL1 to CL6 as before
//   CL15 with leads: the same lengths and end as without
//   CL13 rest machining both ways with links of radius 0 and r / 8 (CL1 to CL6)
//   CL12 rest machining, with a region already cleared (the rest after a larger tool, an open side, random holes in the
//        stock, everything, nothing): CL1 to CL6 with the meter knowing the cleared region, the Entry on cleared ground
//        where it is a point, a part with nothing to cut without moves, and less cut than without it
//
// The meter: the rim outside all disks of the tool at the earlier positions, taken 0.01 radii and 0.05 rad apart. Between two
// positions a small part of the rim seems uncut, so it reads a little high, and less so with closer positions. With a
// region already cleared, the rim inside it is cut too (the rim circle clipped by the region).
//
// Six parts: "part 1/6" the fixed shapes, "part 2/6" the outcomes, the scales, the shapes with proveEngagement and the
// random regions, "part 3/6" rest machining, "part 4/6" links of a smaller radius and notches, "part 5/6" leads, "part 6/6"
// steps.
// Time budget: each part under 1 minute on the slowest host.

#include <algorithm>
#include <cmath>
#include <memory>
#include <cstdio>
#include <string>
#include <utility>
#include <vector>

#include "camclip/camclip.h"
#include "camclip/experimental/clearing.h"
#include "check.h"
#include "gen.h"

using namespace camclip;
using namespace camclip::test;
using namespace camclip::experimental;

namespace {

const double kPi = std::acos(-1.0);
const double kDeg = kPi / 180.0;

double far(Point a, Point b) { return std::hypot(a.x - b.x, a.y - b.y); }

// A position on a path and the heading there, every `step` at most, with the ends of every segment.
struct Place {
    Point  p;
    double heading;
};

std::vector<Place> walk(const Path& path, double step)
{
    std::vector<Place> out;
    for (std::size_t s = 0; s + 1 < path.v.size(); ++s) {
        const Point  a = path.v[s].p, b = path.v[s + 1].p;
        const double bulge = path.v[s].bulge;
        if (bulge == 0.0) {
            const int n = std::max(1, static_cast<int>(std::ceil(far(a, b) / step)));
            for (int i = 0; i <= n; ++i)
                out.push_back({{a.x + (b.x - a.x) * i / n, a.y + (b.y - a.y) * i / n}, std::atan2(b.y - a.y, b.x - a.x)});
            continue;
        }
        Point  c;
        double rho = 0.0;
        arcCentre(a, b, bulge, c, rho);
        const double sweep = sweepOfBulge(bulge), from = std::atan2(a.y - c.y, a.x - c.x);
        const int    n = std::max(1, static_cast<int>(std::ceil(std::max(rho * std::fabs(sweep) / step, std::fabs(sweep) / 0.05))));
        for (int i = 0; i <= n; ++i) {
            const double t = from + sweep * i / n;
            out.push_back({{c.x + rho * std::cos(t), c.y + rho * std::sin(t)}, t + (sweep > 0.0 ? 0.5 : -0.5) * kPi});
        }
        out[out.size() - static_cast<std::size_t>(n) - 1].p = a;
        out.back().p = b;
    }
    return out;
}

double lengthOf(const Path& path)
{
    double len = 0.0;
    for (std::size_t s = 0; s + 1 < path.v.size(); ++s) {
        const double d = far(path.v[s].p, path.v[s + 1].p), w = std::fabs(sweepOfBulge(path.v[s].bulge));
        len += w > 0.0 ? d * w / (2.0 * std::sin(0.5 * w)) : d;
    }
    return len;
}

class Meter {
public:
    // For positions within the box.
    Meter(double r, const Box& box, const Locator* cleared = nullptr)
        : m_cleared(cleared), m_r(r), m_size(0.2 * r), m_x(box.xmin), m_y(box.ymin), m_nx(static_cast<int>((box.xmax - box.xmin) / m_size) + 1),
          m_ny(static_cast<int>((box.ymax - box.ymin) / m_size) + 1), m_cells(static_cast<std::size_t>(m_nx) * static_cast<std::size_t>(m_ny))
    {
    }
    void put(Point p) { m_cells[index(column(p.x), row(p.y))].push_back(p); }
    // Whether an earlier position is within the distance.
    bool near(Point p, double d) const
    {
        bool found = false;
        each(p, d, [&](double, double) { return !found; }, [&](Point q) { found = found || far(p, q) <= d; });
        return found;
    }
    // The rim still open is kept as gaps. A position changes a gap only when it is within r of one of its ends, or when
    // its direction is within the gap.
    double at(Point p) const
    {
        struct Gap {
            double lo, hi;
            Point  mid, a, b;       // on the rim: the middle and the ends
            double cosHalf, cell2;
        };
        std::vector<Gap> gaps, next;
        const auto       gap = [&](double lo, double hi) {
            const double m = 0.5 * (lo + hi), reach = m_r * (1.0 + 2.0 * std::sin(std::min(0.25 * (hi - lo), 0.5 * kPi)));
            const auto   rim = [&](double t) { return Point{p.x + m_r * std::cos(t), p.y + m_r * std::sin(t)}; };
            return Gap{lo, hi, rim(m), rim(lo), rim(hi), std::cos(0.5 * (hi - lo)), (reach + 0.75 * m_size) * (reach + 0.75 * m_size)};
        };
        gaps.push_back(gap(0.0, kPi));
        gaps.push_back(gap(kPi, 2.0 * kPi));
        bool       here = false;
        const auto cells = [&](double x, double y) {               // a cell that no gap reaches is passed over
            for (const Gap& k : gaps)
                if ((x - k.mid.x) * (x - k.mid.x) + (y - k.mid.y) * (y - k.mid.y) < k.cell2)
                    return true;
            return false;
        };
        const auto position = [&](Point q) {
            bool touches = false;
            const double x = q.x - p.x, y = q.y - p.y, d2 = x * x + y * y, r2 = m_r * m_r * (1.0 - 1e-12);
            if (d2 >= 4.0 * m_r * m_r)
                return;
            const double d = std::sqrt(d2);
            const auto   covers = [&](Point e) { return (q.x - e.x) * (q.x - e.x) + (q.y - e.y) * (q.y - e.y) < r2; };
            for (const Gap& k : gaps)
                touches = touches || covers(k.a) || covers(k.b) ||
                          x * (k.mid.x - p.x) + y * (k.mid.y - p.y) >= d * m_r * (k.cosHalf - 1e-9);
            if (!touches)
                return;
            if (d < 1e-9 * m_r) {
                here = true;
                gaps.clear();
                return;
            }
            const double a = std::atan2(q.y - p.y, q.x - p.x), h = std::acos(d / (2.0 * m_r));
            for (const double turn : {0.0, 2.0 * kPi, 4.0 * kPi}) {
                const double lo = a - h + turn, hi = a + h + turn;
                next.clear();
                for (const Gap& k : gaps) {
                    if (hi <= k.lo || lo >= k.hi) {
                        next.push_back(k);
                        continue;
                    }
                    if (lo > k.lo)
                        next.push_back(gap(k.lo, lo));
                    if (hi < k.hi)
                        next.push_back(gap(hi, k.hi));
                }
                gaps.swap(next);
            }
        };
        each(p, 0.5 * m_r, cells, position);                        // the nearest first: they close the most
        each(p, 2.0 * m_r, cells, position);
        if (m_cleared && !here && !gaps.empty()) {
            const bool   inside = m_cleared->locate(p, 0.0) == Location::Inside;
            const double d = m_cleared->nearest(p).distance;
            if (inside && d > m_r)
                return 0.0;
            if (inside || d < m_r) {                                 // the rim circle starts leftmost, counter-clockwise
                for (const ClipPiece& c : m_cleared->clipOpen(Paths{circle(p, m_r)})) {
                    if (c.side != Side::Inside)
                        continue;
                    const double lo = kPi + c.s0 / m_r, hi = kPi + c.s1 / m_r;
                    for (const double turn : {-2.0 * kPi, 0.0, 2.0 * kPi}) {
                        next.clear();
                        for (const Gap& k : gaps) {
                            if (hi + turn <= k.lo || lo + turn >= k.hi) {
                                next.push_back(k);
                                continue;
                            }
                            if (lo + turn > k.lo)
                                next.push_back(gap(k.lo, lo + turn));
                            if (hi + turn < k.hi)
                                next.push_back(gap(hi + turn, k.hi));
                        }
                        gaps.swap(next);
                    }
                }
            }
        }
        double open = 0.0;
        for (const Gap& k : gaps)
            open += k.hi - k.lo;
        return here ? 0.0 : open;
    }

    // How far the tool at p reaches into material not cut yet: at 72 points q of its rim, the largest ball about q that no
    // earlier position and no cleared region covers, less the distance from q to the material.
    double reach(Point p, const Locator& solid) const
    {
        double most = 0.0;
        for (int j = 0; j < 72; ++j) {
            const double t = 2.0 * kPi * j / 72;
            const Point  q{p.x + m_r * std::cos(t), p.y + m_r * std::sin(t)};
            double       u = m_r;
            each(q, 2.0 * m_r, [](double, double) { return true; }, [&](Point k) { u = std::min(u, far(q, k) - m_r); });
            if (m_cleared) {
                if (m_cleared->locate(q, 0.0) == Location::Inside)
                    continue;
                u = std::min(u, m_cleared->nearest(q).distance);
            }
            if (u <= 0.0)
                continue;
            const double away = solid.locate(q, 0.0) == Location::Inside ? 0.0 : solid.nearest(q).distance;
            most = std::max(most, u - away);
        }
        return most;
    }

private:
    const Locator*                  m_cleared;
    double                          m_r, m_size, m_x, m_y;
    int                             m_nx, m_ny;
    std::vector<std::vector<Point>> m_cells;

    int         column(double x) const { return std::min(std::max(static_cast<int>((x - m_x) / m_size), 0), m_nx - 1); }
    int         row(double y) const { return std::min(std::max(static_cast<int>((y - m_y) / m_size), 0), m_ny - 1); }
    std::size_t index(int i, int j) const { return static_cast<std::size_t>(i) * static_cast<std::size_t>(m_ny) + static_cast<std::size_t>(j); }
    template <class C, class F>
    void each(Point p, double d, C cells, F f) const
    {
        const int j0 = row(p.y - d), j1 = row(p.y + d);
        for (int i = column(p.x - d); i <= column(p.x + d); ++i)
            for (int j = j0; j <= j1; ++j) {
                const std::vector<Point>& in = m_cells[index(i, j)];
                if (in.empty() || !cells(m_x + (i + 0.5) * m_size, m_y + (j + 0.5) * m_size))
                    continue;
                for (std::size_t k = 0; k < in.size(); k += 8)      // neighbours say nearly the same: a few first
                    f(in[k]);
                for (const Point q : in)
                    f(q);
            }
    }
};

struct Worst {
    double excess = 0.0, share = 0.0, link = 0.0, outside = 0.0, left = 0.0, corner = 0.0, reach = 0.0;
    long   moves = 0, over = 0, cornered = 0, links = 0, leads = 0;
} g;

double turnBetween(double a, double b) { return std::fabs(std::remainder(b - a, 2.0 * kPi)); }

// All the checks of one result. Returns the length of the links.
// With `cleared`, rest machining: the meter counts the region as cut, places in it or within the cusp of the walls need not be
// reached (CL5), a part may have no moves, and an Entry that is a point is on cleared ground: within r of it, no material.
double examine(const Region& pocket, const ClearingOptions& o, Rng& rng, bool room = true, const Region* cleared = nullptr,
               double* cutTotal = nullptr)
{
    const double         r = o.toolRadius;
    const ClearingResult res = cleared ? clearingPaths(pocket, o, *cleared) : clearingPaths(pocket, o);
    CHECK_MSG(res.status == Status::Ok || res.status == Status::Repaired, std::string("status: ") + reasonText(res.reason));
    const Locator wall(pocket);
    double        links = 0.0, cuts = 0.0, over = 0.0;
    const Box     b = pocket.bounds();
    std::unique_ptr<Locator> gone, material;
    const double  cusp = o.wallCusp > 0.0 ? o.wallCusp : 0.01 * r;
    if (cleared) {
        if (!cleared->empty())
            gone = std::make_unique<Locator>(*cleared);
        const Region m = cleared->empty() ? offset(pocket, -cusp) : subtract(offset(pocket, -cusp), *cleared);
        if (!m.empty())
            material = std::make_unique<Locator>(m);
    } else if (o.leads) {
        const Region m = offset(pocket, -cusp);
        if (!m.empty())
            material = std::make_unique<Locator>(m);
    }
    Meter all(r, b);
    for (const ClearingPart& part : res.parts) {
        CHECK(part.status == Status::Ok && (cleared || !part.moves.empty()));
        if (part.moves.empty())
            continue;
        CHECK(part.moves[0].kind == ClearMoveKind::Entry);
        if (cleared && part.moves[0].path.v.size() == 1 && material) {  // CL12: a point Entry touches no material
            const Point e = part.moves[0].path.v[0].p;
            CHECK(material->locate(e, 0.0) == Location::Outside && material->nearest(e).distance >= r * (1.0 - 1e-6));
        }
        Meter  m(r, b, gone.get());
        double cutLength = 0.0, linkLength = 0.0, lastHeading = 0.0;
        int    flagged = 0;
        for (std::size_t i = 0; i < part.moves.size(); ++i) {
            const ClearMove& mv = part.moves[i];
            ++g.moves;
            CHECK(!mv.path.closed && !mv.path.v.empty() && (mv.path.v.size() > 1 || i == 0));
            if (mv.path.v.empty())
                continue;
            if (i) {                                                    // CL1
                const Point e = part.moves[i - 1].path.v.back().p, s = mv.path.v[0].p;
                CHECK(mv.kind != ClearMoveKind::Entry && e.x == s.x && e.y == s.y);
            }
            const double len = lengthOf(mv.path);
            (mv.kind == ClearMoveKind::Link ? linkLength : cutLength) += len;
            if (mv.path.v.size() == 1) {
                m.put(mv.path.v[0].p);
                all.put(mv.path.v[0].p);
                continue;
            }
            const std::vector<Place> w = walk(mv.path, 0.01 * r);
            for (std::size_t k = 0; k < w.size(); k += 7) {             // CL2
                const bool in = wall.locate(w[k].p, 0.0) == Location::Inside;
                g.outside = std::max(g.outside, in ? (r - wall.nearest(w[k].p).distance) / r : 1.0);
            }
            if (mv.kind == ClearMoveKind::Lead) {                     // CL14
                CHECK(o.leads && i > 0);
                ++g.leads;
                if (material)
                    for (std::size_t k = 0; k < w.size(); k += 20)
                        g.reach = std::max(g.reach, m.reach(w[k].p, *material) / cusp);
                for (const Place& q : w) {
                    m.put(q.p);
                    all.put(q.p);
                }
                lastHeading = w.back().heading;
                continue;
            }
            if (mv.kind == ClearMoveKind::Link) {
                ++g.links;
                for (std::size_t k = 0; k < w.size(); k += 11) {        // CL4
                    const double e = m.at(w[k].p);
                    if (e > 2.5 * kDeg && e > g.link)
                        std::printf("  link, move %d of %d: %.2f deg at %.4f, %.4f, %.4f r from the wall [%s]\n", static_cast<int>(i),
                                    static_cast<int>(part.moves.size()), e / kDeg, w[k].p.x, w[k].p.y, wall.nearest(w[k].p).distance / r - 1.0,
                                    state().context.c_str());
                    g.link = std::max(g.link, e);
                }
                if (mv.smooth) {                                        // CL6
                    const ClearMove* before = i ? &part.moves[i - 1] : nullptr;   // after a plunge: any heading
                    double h = before && before->kind == ClearMoveKind::Entry && before->path.v.size() == 1 && !w.empty()
                                   ? w[0].heading
                                   : lastHeading;
                    for (std::size_t k = 0; k < w.size(); ++k) {
                        g.corner = std::max(g.corner, turnBetween(h, w[k].heading));
                        h = w[k].heading;
                    }
                    if (i + 1 < part.moves.size())
                        g.corner = std::max(g.corner, turnBetween(h, walk(part.moves[i + 1].path, r)[0].heading));
                } else {
                    ++g.cornered;
                }
            } else {
                const bool flag = mv.engagement > 1.02 * o.engagement;
                flagged += flag;
                for (std::size_t k = 0; k < w.size(); ++k) {            // CL3
                    if (i && k % 10 == 2) {
                        const double e = m.at(w[k].p);
                        if (!flag && e - o.engagement > g.excess) {
                            g.excess = e - o.engagement;
                            if (g.excess > 2.5 * kDeg)
                                std::printf("  move %d of %d: %.2f deg over at %.4f, %.4f (limit %.1f)\n", static_cast<int>(i),
                                            static_cast<int>(part.moves.size()), g.excess / kDeg, w[k].p.x, w[k].p.y, o.engagement / kDeg);
                        }
                        const double ds = len * 10.0 / static_cast<double>(w.size());
                        cuts += ds;
                        if (e > 1.1 * o.engagement + 1.2 * kDeg)
                            over += ds;
                    }
                    m.put(w[k].p);
                    all.put(w[k].p);
                }
            }
            lastHeading = w.back().heading;
        }
        g.over += flagged;
        if (cutTotal)
            *cutTotal += cutLength;
        CHECK(flagged == part.over);
        CHECK_NEAR(part.cutLength, cutLength, 1e-9 * (cutLength + r));
        CHECK_NEAR(part.linkLength, linkLength, 1e-9 * (linkLength + r));
        links += linkLength;
    }
    if (cuts > 0.0 && room)
        g.share = std::max(g.share, over / cuts);
    if (res.centres.empty()) {
        CHECK(res.parts.empty());
        return links;
    }
    const Locator centres(res.centres);                                 // CL5
    for (int i = 0; i < 4000; ++i) {
        const Point p{rng.uniform(b.xmin, b.xmax), rng.uniform(b.ymin, b.ymax)};
        if (centres.locate(p, 0.0) != Location::Inside && centres.nearest(p).distance > r * (1.0 - 1e-6))
            continue;
        if (cleared && ((gone && gone->locate(p, 0.0) == Location::Inside) || wall.nearest(p).distance <= cusp))
            continue;                                                   // no material there, or left to the walls' pass
        if (!all.near(p, r + cusp + 1e-3 * r)) {
            g.left = 1.0;
            std::printf("  left at %.4f, %.4f\n", p.x, p.y);
        }
    }
    return links;
}

struct Shape {
    const char* name;
    Paths       paths;
};

std::vector<Shape> shapes()
{
    const auto poly = [](std::vector<Point> p) { return genPolygon(p); };
    const auto hole = [](const Path& p) { return reversedCopy(p); };
    return {
        {"square", {genRect(0, 0, 60, 60)}},
        {"rounded", {genRoundedRect({50, 30}, 50, 30, 12)}},
        {"L", {poly({{0, 0}, {100, 0}, {100, 40}, {45, 40}, {45, 90}, {0, 90}})}},
        {"dumbbell", {poly({{0, 0}, {40, 0}, {40, 18}, {70, 18}, {70, 0}, {120, 0}, {120, 50}, {70, 50}, {70, 32}, {40, 32}, {40, 50}, {0, 50}})}},
        {"neck too narrow", {poly({{0, 0}, {40, 0}, {40, 22}, {60, 22}, {60, 0}, {100, 0}, {100, 50}, {60, 50}, {60, 30}, {40, 30}, {40, 50}, {0, 50}})}},
        {"circle", {genCircle({3, 4}, 27)}},
        {"slot", {genRect(0, 0, 90, 13)}},
        {"round slot", {genSlot({10, 0}, 60, 10.5)}},
        {"triangle", {poly({{0, 0}, {90, 0}, {10, 60}})}},
        {"ring", {genCircle({0, 0}, 45), hole(genCircle({0, 0}, 20))}},
        {"islands", {genRect(0, 0, 110, 70), hole(genCircle({30, 35}, 9)), hole(genRect(60, 20, 78, 40)), hole(genCircle({90, 52}, 5))}},
    };
}

void tShapes()
{
    Rng rng(20261220);
    for (const Shape& s : shapes()) {
        setContext(s.name);
        const Region pocket = makeRegion(s.paths);
        const bool   room = std::string(s.name) != "round slot";      // there the tool fills the slot: no step is short enough
        for (const double step : {1.0, 2.0}) {
            ClearingOptions o;
            o.toolRadius = 5.0;
            o.engagement = sideCutEngagement(5.0, step);
            const double one = examine(pocket, o, rng, room);
            o.bothDirections = true;
            const double two = examine(pocket, o, rng, room);
            CHECK_MSG(two <= one, "links in both directions are longer");
            std::printf("%-16s limit %.1f: links %.0f one way, %.0f both ways\n", s.name, o.engagement / kDeg, one, two);
        }
    }
    setContext("");
}

// With proveEngagement: the same checks. Each step is proved within the limit, so the meter reads only its own error above it.
void tProved()
{
    Rng rng(20261221);
    for (const Shape& s : shapes()) {
        setContext(std::string(s.name) + ", proved");
        const Region pocket = makeRegion(s.paths);
        const bool   room = std::string(s.name) != "round slot";
        for (const bool both : {false, true}) {
            ClearingOptions o;
            o.toolRadius = 5.0;
            o.engagement = sideCutEngagement(5.0, 2.0);
            o.bothDirections = both;
            o.proveEngagement = true;
            examine(pocket, o, rng, room);
        }
    }
    setContext("");
}

// CL12. Rest machining.
void tRest(Rng& rng)
{
    double full = 0.0, rest = 0.0;
    for (const Shape& s : shapes()) {
        const Region pocket = makeRegion(s.paths);
        const bool   room = std::string(s.name) != "round slot";
        ClearingOptions o;
        o.toolRadius = 5.0;
        o.engagement = sideCutEngagement(5.0, 2.0);
        // The rest after a tool three times as large: what it reaches.
        setContext(std::string(s.name) + ", after a larger tool");
        const Region big = offset(offset(pocket, -15.0), 15.0);
        double       one = 0.0, two = 0.0;
        examine(pocket, o, rng, room, nullptr, &one);
        examine(pocket, o, rng, room, &big, &two);
        full += one;
        rest += two;
        CHECK_MSG(two <= one, "rest machining cuts more than the whole");
        std::printf("%-16s cut %.0f, after a larger tool %.0f\n", s.name, one, two);
        o.bothDirections = true;
        examine(pocket, o, rng, room, &big);
        o.bothDirections = false;
        // An open side: the stock does not reach the right third of the box.
        setContext(std::string(s.name) + ", open side");
        const Box    b = pocket.bounds();
        const Region side = makeRegion(Paths{genRect(b.xmin + 0.66 * (b.xmax - b.xmin), b.ymin - 1.0, b.xmax + 1.0, b.ymax + 1.0)});
        examine(pocket, o, rng, room, &side);
        // Nothing left: no part has a move. Nothing cleared: the whole is cut.
        setContext(std::string(s.name) + ", all cleared");
        const Region all = offset(pocket, 1.0);
        const ClearingResult none = clearingPaths(pocket, o, all);
        CHECK(none.status == Status::Ok || none.status == Status::Repaired);
        for (const ClearingPart& part : none.parts)
            CHECK(part.moves.empty() && part.cutLength == 0.0 && part.linkLength == 0.0);
        CHECK(none.material.empty());
        setContext(std::string(s.name) + ", nothing cleared");
        const Region nothing;
        examine(pocket, o, rng, room, &nothing);
    }
    // Holes in the stock: random disks.
    for (int k = 0; k < 6; ++k) {
        setContext("random holes " + std::to_string(k));
        const Region pocket = makeRegion(Paths{genRoundedRect({50, 30}, 50, 30, 8)});
        std::vector<Region> holes;
        for (int i = 0; i < 4; ++i)
            holes.push_back(makeRegion(Paths{genCircle({rng.uniform(0.0, 100.0), rng.uniform(0.0, 60.0)}, rng.uniform(4.0, 18.0))}));
        const Region gone = unite(holes);
        ClearingOptions o;
        o.toolRadius = 3.0;
        o.engagement = sideCutEngagement(3.0, 1.0);
        o.bothDirections = k % 2 == 1;
        examine(pocket, o, rng, true, &gone);
    }
    std::printf("rest after a tool 3 times larger: %.0f of %.0f cut (%.1f %%)\n", rest, full, 100.0 * rest / full);
    setContext("");
}

// CL13. Links of a smaller radius, rest machining both ways after a tool three times as large: CL1 to CL6 with linkRadius 0
// and r / 8, and the link lengths.
// CL14, CL15. Leads, the fixed shapes in turn: full clearing one way, and the rest after a tool three times as large both
// ways; the same path as without them, and the lengths.
void tLeads(Rng& rng)
{
    double cut = 0.0, lead = 0.0;
    int    shape = 0;
    for (const Shape& s : shapes()) {
        const int k = 2 * (shape++ % 2);                              // the shapes in turn: full clearing, the rest
        const Region pocket = makeRegion(s.paths);
        const bool   room = std::string(s.name) != "round slot";
        const Region big = offset(offset(pocket, -15.0), 15.0);
        {
            ClearingOptions o;
            o.toolRadius = 5.0;
            o.engagement = sideCutEngagement(5.0, 2.0);
            o.bothDirections = k > 0;
            setContext(std::string(s.name) + (k == 0 ? ", leads" : ", leads, rest"));
            const Region*        cleared = k == 2 ? &big : nullptr;
            const ClearingResult plain = cleared ? clearingPaths(pocket, o, *cleared) : clearingPaths(pocket, o);
            o.leads = true;
            examine(pocket, o, rng, room, cleared);
            const ClearingResult with = cleared ? clearingPaths(pocket, o, *cleared) : clearingPaths(pocket, o);
            if (!CHECK(plain.parts.size() == with.parts.size()))
                continue;
            for (std::size_t i = 0; i < with.parts.size(); ++i) {         // CL15: the same path
                const ClearingPart &a = plain.parts[i], &b = with.parts[i];
                CHECK_NEAR(a.cutLength, b.cutLength, 1e-9 * (a.cutLength + 1.0));
                CHECK_NEAR(a.linkLength, b.linkLength, 1e-9 * (a.linkLength + 1.0));
                CHECK(a.moves.empty() == b.moves.empty() &&
                      (a.moves.empty() || (a.moves.back().path.v.back().p.x == b.moves.back().path.v.back().p.x &&
                                           a.moves.back().path.v.back().p.y == b.moves.back().path.v.back().p.y)));
                for (const ClearMove& mv : b.moves) {
                    const double len = lengthOf(mv.path);
                    if (mv.kind == ClearMoveKind::Lead)
                        lead += len;
                    if (mv.kind == ClearMoveKind::Lead || mv.kind == ClearMoveKind::Cut)
                        cut += len;
                }
            }
        }
    }
    std::printf("leads: %.0f of %.0f of the cut length (%.1f %%)\n", lead, cut, 100.0 * lead / cut);
    setContext("");
}

void tLinks(Rng& rng)
{
    double     cut = 0.0, links[3] = {0.0, 0.0, 0.0};   // both ways: link radius r / 2, r / 8, 0
    const auto lengths = [&](const Region& pocket, ClearingOptions o, const Region& cleared) {
        o.bothDirections = true;
        const double radii[3] = {-1.0, 0.125 * o.toolRadius, 0.0};
        for (int k = 0; k < 3; ++k) {
            o.linkRadius = radii[k];
            for (const ClearingPart& part : clearingPaths(pocket, o, cleared).parts) {
                cut += k ? 0.0 : part.cutLength;
                links[k] += part.linkLength;
            }
        }
    };
    for (const Shape& s : shapes()) {
        const Region pocket = makeRegion(s.paths);
        const bool   room = std::string(s.name) != "round slot";
        ClearingOptions o;
        o.toolRadius = 5.0;
        o.engagement = sideCutEngagement(5.0, 2.0);
        o.bothDirections = true;
        const Region big = offset(offset(pocket, -15.0), 15.0);
        for (const double radius : {0.0, 0.125 * o.toolRadius}) {
            setContext(std::string(s.name) + ", link radius " + std::to_string(radius));
            o.linkRadius = radius;
            examine(pocket, o, rng, room, &big);
        }
        o.linkRadius = -1.0;
        lengths(pocket, o, big);
    }
    std::printf("rest machining both ways: cut %.0f; links %.0f, with linkRadius r / 8 %.0f, 0 %.0f\n", cut, links[0], links[1],
                links[2]);
    setContext("");
}

bool sameMoves(const ClearingResult& a, const ClearingResult& b, double scale)
{
    if (a.parts.size() != b.parts.size())
        return false;
    for (std::size_t p = 0; p < a.parts.size(); ++p) {
        if (a.parts[p].moves.size() != b.parts[p].moves.size())
            return false;
        for (std::size_t i = 0; i < a.parts[p].moves.size(); ++i) {
            const ClearMove &x = a.parts[p].moves[i], &y = b.parts[p].moves[i];
            if (x.kind != y.kind || x.engagement != y.engagement || x.path.v.size() != y.path.v.size())
                return false;
            for (std::size_t k = 0; k < x.path.v.size(); ++k)
                if (x.path.v[k].p.x * scale != y.path.v[k].p.x || x.path.v[k].p.y * scale != y.path.v[k].p.y ||
                    x.path.v[k].bulge != y.path.v[k].bulge)
                    return false;
        }
    }
    return true;
}

void tScale()
{
    for (const Shape& s : shapes()) {
        setContext(s.name);
        ClearingOptions o;
        o.toolRadius = 5.0;
        o.engagement = sideCutEngagement(5.0, 2.0);
        const ClearingResult a = clearingPaths(makeRegion(s.paths), o);
        CHECK(sameMoves(a, clearingPaths(makeRegion(s.paths), o), 1.0));
        for (const int e : {-40, -3, 6, 60}) {
            ClearingOptions q = o;
            q.toolRadius = std::ldexp(5.0, e);
            CHECK_MSG(sameMoves(a, clearingPaths(makeRegion(scalePow2(s.paths, e)), q), std::ldexp(1.0, e)), "scale 2^" + std::to_string(e));
        }
    }
    setContext("");
}

void tOutcomes()
{
    const Region    square = makeRegion(genRect(0, 0, 60, 60));
    ClearingOptions good;
    good.toolRadius = 5.0;
    good.engagement = 0.7;
    const auto refused = [&](const Region& region, const ClearingOptions& o, Status s, ClearingReason why) {
        const ClearingResult r = clearingPaths(region, o);
        CHECK_MSG(r.status == s && r.reason == why, std::string("got ") + reasonText(r.reason));
        for (const ClearingPart& p : r.parts)
            CHECK(p.moves.empty());
    };
    const double nan = std::nan(""), inf = HUGE_VAL;
    for (const double bad : {0.0, -1.0, nan, inf}) {
        ClearingOptions o = good;
        o.toolRadius = bad;
        refused(square, o, Status::InvalidInput, ClearingReason::BadOption);
        o = good;
        o.engagement = bad;
        refused(square, o, Status::InvalidInput, ClearingReason::BadOption);
    }
    for (const double bad : {-1.0, nan, inf}) {
        ClearingOptions o = good;
        o.wallCusp = bad;
        refused(square, o, Status::InvalidInput, ClearingReason::BadOption);
    }
    ClearingOptions o = good;
    o.engagement = 2.2;
    refused(square, o, Status::InvalidInput, ClearingReason::BadOption);
    o = good;
    o.maxCuts = 0;
    refused(square, o, Status::InvalidInput, ClearingReason::BadOption);
    o = good;
    o.linkRadius = nan;
    refused(square, o, Status::InvalidInput, ClearingReason::BadOption);
    o = good;
    o.maxCuts = 5;
    refused(square, o, Status::Fallback, ClearingReason::WorkLimit);
    refused(makeRegion(genRect(0, 0, nan, 1)), good, Status::InvalidInput, ClearingReason::Upstream);
    o = good;
    o.toolRadius = 31.0;                              // does not fit: nothing to do
    const ClearingResult none = clearingPaths(square, o);
    CHECK(none.status == Status::Ok && none.parts.empty() && none.centres.empty());
    CHECK(clearingPaths(Region(), good).parts.empty());
    CHECK_NEAR(sideCutEngagement(5.0, 5.0), 0.5 * kPi, 1e-15);
    CHECK_NEAR(sideCutEngagement(5.0, 10.0), kPi, 1e-15);
    CHECK(sideCutEngagement(5.0, 0.0) == 0.0 && sideCutEngagement(0.0, 1.0) == 0.0);
}

// CL16. Notches the tool fits to a rounding error: a rectangle with a half circle 2^-22 wider than the tool cut into each end
// of its long sides, so that the region of the tool centre has horns of angle 0. Every part has its moves, CL1 to CL6.
void tHorns(Rng& rng)
{
    const double r = 2.0, b = 0.99999999999999989;
    for (const double xi : {30.0, 50.0, 82.0})
        for (const double h : {11.0, 13.0, 20.0}) {
            setContext("notches, " + std::to_string(xi) + " by " + std::to_string(h));
            const double xo = xi + 2.0 * r + std::ldexp(1.0, -22), y = 3.0;
            Path         p;
            p.moveTo({-xo, y}).bulgeTo({-xi, y}, b).lineTo({xi, y}).bulgeTo({xo, y}, b).lineTo({xo, y + h});
            p.bulgeTo({xi, y + h}, b).lineTo({-xi, y + h}).bulgeTo({-xo, y + h}, b).close();
            ClearingOptions o;
            o.toolRadius = r;
            o.engagement = sideCutEngagement(r, 1.2);
            o.bothDirections = true;
            examine(makeRegion(Paths{p}, FillRule::EvenOdd), o, rng);
        }
    setContext("");
}

// CL17. Steps of a few 1e-8 between a line and an arc: a pocket with a bottom of two arcs meeting at (0, 0), and on
// each side such a step between the flat and the arc, with the seeds whose region of the centre had no medial axis before
// the parts were tidied. Every part has its moves, CL1 to CL6.
Path jaw(Rng& gen)
{
    double v[24];
    for (double& x : v)
        x = gen.uniform() - 0.5;
    const double w = 21.0 + 4.0 * v[0], b = 0.3 + 0.1 * v[1], d = 14.0 + 2.0 * v[2], top = 28.0;
    const double a1 = 3e-8 * (v[3] + 0.5), s1 = 4e-8 * (v[4] + 0.5), a2 = 3e-8 * (v[5] + 0.5), s2 = 4e-8 * (v[6] + 0.5);
    const Point  p0{-27.0 + 0.1 * v[7], 24.0 + 0.4 * v[8]};
    Path         p;
    p.moveTo(p0).bulgeTo({-26.0 + 0.1 * v[9], 15.44 + 0.2 * v[10]}, 0.082 + 0.01 * v[11]);
    p.bulgeTo({-24.0 + 0.2 * v[12], d}, 1.0 / 3.0 + 0.02 * v[13]).lineTo({-w, d + a1 + s1}).lineTo({-w - 1e-10 * (v[14] + 0.5), d + a1});
    p.bulgeTo({0.0, 0.0}, b).bulgeTo({w, d + a2}, b).lineTo({w + 1e-10 * (v[15] + 0.5), d + a2 + s2}).lineTo({24.0 + 0.2 * v[16], d});
    p.bulgeTo({26.0 + 0.1 * v[17], 15.44 + 0.2 * v[18]}, 1.0 / 3.0 + 0.02 * v[19]).bulgeTo({27.0 + 0.1 * v[20], 24.0 + 0.4 * v[21]}, 0.082);
    p.bulgeTo({23.0 + 0.2 * v[22], top + 1e-7 * v[23]}, 0.4015).lineTo({-23.0, top}).bulgeTo(p0, 0.4015);
    p.v.pop_back();
    p.close();
    return p;
}

void tSteps(Rng& rng)
{
    for (const std::uint64_t seed : {11661u, 17873u, 25883u, 30750u, 30969u, 35117u, 36621u}) {
        setContext("steps, seed " + std::to_string(seed));
        Rng             gen(seed);
        ClearingOptions o;
        o.toolRadius = 2.0;
        o.engagement = sideCutEngagement(2.0, 1.2);
        examine(makeRegion(Paths{jaw(gen)}, FillRule::EvenOdd), o, rng);
    }
    setContext("");
}

void tRandom(std::uint64_t seed, long count)
{
    Rng base(seed);
    for (long i = 0; i < count; ++i) {
        Rng rng = base.fork(static_cast<std::uint64_t>(i));
        setContext("random " + std::to_string(i));
        const Region pocket = makeRegion(randomLoopWithHoles(rng, rng.range(5, 12), {0, 0}, 25, 60, 0.4, rng.range(0, 2)));
        if (pocket.empty() || pocket.status() != Status::Ok)
            continue;
        ClearingOptions o;
        o.toolRadius = rng.uniform(3.0, 8.0);
        o.engagement = rng.uniform(40.0, 100.0) * kDeg;
        o.bothDirections = rng.coin();
        examine(pocket, o, rng);
    }
    setContext("");
}

} // namespace

int main(int argc, char** argv)
{
    const Args args = parseArgs(argc, argv, 20261220, 40);
    int        part = 0;                              // 0: everything
    if (argc > 3 && std::string(argv[3]) == "part") {
        if (argc <= 4 || std::sscanf(argv[4], "%d/6", &part) != 1 || part < 1 || part > 6) {
            std::printf("usage: %s seed count part k/6 (1 <= k <= 6)\n", argv[0]);
            return 2;
        }
    }
    if (part == 0 || part == 1)
        tShapes();
    if (part == 0 || part == 2) {
        tOutcomes();
        tScale();
        tProved();
        tRandom(args.seed, args.count);
    }
    if (part == 0 || part == 3) {
        Rng rest(20261222);
        tRest(rest);
    }
    if (part == 0 || part == 4) {
        Rng links(20261224);
        tLinks(links);
        Rng horns(20261226);
        tHorns(horns);
    }
    if (part == 0 || part == 5) {
        Rng leads(20261225);
        tLeads(leads);
    }
    if (part == 0 || part == 6) {
        Rng steps(20261227);
        tSteps(steps);
    }
    std::printf("%ld moves, %ld links (%ld with a corner), %ld cuts over the limit\n", g.moves, g.links, g.cornered, g.over);
    GUARANTEE("CL2 tool past the wall, radii", g.outside, 1e-6);
    GUARANTEE("CL3 cuts not counted as over: meter above the limit, degrees", g.excess / kDeg, 2.5);
    GUARANTEE("CL3 share of the length over the limit by 10 %", g.share, 0.005);
    GUARANTEE("CL4 links: engagement by the meter, degrees", g.link / kDeg, 2.5);
    GUARANTEE("CL5 places left", g.left, 0.0);
    GUARANTEE("CL6 smooth links: turn between places 0.05 rad apart at most", g.corner, 0.055);
    if (g.leads)
        GUARANTEE("CL14 leads: reach into material not cut, cusps", g.reach, 0.6);
    return finish();
}
