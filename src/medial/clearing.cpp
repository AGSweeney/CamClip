// CamClip v1. SPDX-License-Identifier: MIT
//
// Clearing by arcs of the largest disks along the medial axis (camclip/experimental/clearing.h).
//
// What is cleared is kept as disks: when the tool centre has been all over the disk (c, rho), the stock is gone
// within rho + r of c. A position is free when it lies in one of the disks (c, rho), and a link is allowed where every
// point of it is free. At a position q the rim that still cuts is the rim outside all the disks (c, rho + r), on the half
// ahead of the heading: the tool has just left the other half. Both are unions of intervals in closed form.
//
// A new disk d is cut on the parts of its circle that are not free. What lies between those parts and the old
// disks is then within the tool's reach, because the engagement is limited to 2 pi / 3: a gap wider than the tool
// would engage half of the rim.
//
// With an input of what is already cleared (rest machining), that region enters twice. Disks along its own medial axis,
// inside it, join the cleared disks before the first cut (with rho = their radius - r, which can be below 0: then they
// shorten the rim but free no position). And every position along the axis is tested exactly against the material left,
// the pocket less the cleared region: where the disk (c, rho + r) touches none of it, the tool has nothing to do, and the
// disk is kept as cleared without a move.
#include "camclip/experimental/clearing.h"

#include <algorithm>
#include <cmath>
#include <memory>
#include <utility>

#include "camclip/boolean.h"
#include "camclip/experimental/medial.h"
#include "camclip/measure.h"
#include "camclip/offset.h"
#include "camclip/polyline.h"
#include "camclip/query.h"
#include "core/fpenv.h"
#include "geom/arcmath.h"

namespace camclip {
namespace experimental {

namespace {

using detail::add;
using detail::dist;
using detail::dot;
using detail::mul;
using detail::norm;
using detail::pt;
using detail::sub;

constexpr double kPi = 3.14159265358979323846;
constexpr double kTwoPi = 2.0 * kPi;

// In units of the tool radius.
constexpr double kAxisTol = 2e-5;      // of the sampled axis
constexpr double kShrink = 5e-5;       // of every disk: covers the axis tolerance and the free distance below
constexpr double kFree = 5e-6;         // a position this far outside a disk still counts as free
constexpr double kLeast = 0.02;        // the shortest step along the axis
constexpr double kOpen = 1e-6;         // of the radius: a part whose axis is not found is opened by this much, and again
constexpr double kLead = 0.1;          // how far a cut starts and ends inside what is free
constexpr double kAim = 0.999;         // with a proof the step search aims this share of the limit: it then rarely shortens a step
constexpr double kShorten = 0.9;       // a step not proved within the limit is shortened by this factor
constexpr double kOver = 1.02;         // a cut over this share of the limit is counted in ClearingPart::over
constexpr int    kDepth = 16;          // how often a part of a circle is halved to prove its bound

struct Disk {
    Point  c;
    double rho = 0.0;
};

// What is already cleared, for rest machining.
struct Rest {
    const Locator*    solid = nullptr;          // the material to trim the ends of cuts against; none: no trimming
    bool              on = false;
    const Locator*    material = nullptr;       // the material left; none: nothing left
    std::vector<Disk> disks;                    // inside the cleared region, as cleared disks of the tool centre
};

using Spans = std::vector<std::pair<double, double>>;

double wrap(double a)
{
    if (!(std::fabs(a) < kTwoPi))      // fmod is slow, and changes nothing below 2 pi
        a = std::fmod(a, kTwoPi);
    if (a < 0.0)
        a += kTwoPi;
    return a < kTwoPi ? a : 0.0;
}

double angleOf(Point d) { return std::atan2(d.y, d.x); }
Point  onCircle(Point c, double rho, double a) { return pt(c.x + rho * std::cos(a), c.y + rho * std::sin(a)); }
// The smaller and the larger of two finite numbers, inline (std::fmin and std::fmax are calls, for their NaN rules).
inline double lower(double a, double b) { return b < a ? b : a; }
inline double higher(double a, double b) { return b > a ? b : a; }
double acosOf(double x) { return std::acos(lower(1.0, higher(-1.0, x))); }

// The rim beyond the reach of the disk (o, rho), on one side of the outward direction, at the distance D from o.
double rimBeyond(double rho, double D, double r)
{
    const double R = rho + r;
    if (D <= rho)
        return 0.0;
    if (D >= R + r)
        return kPi;
    return acosOf((R * R - D * D - r * r) / (2.0 * D * r));
}

// The largest engagement of one turn of the spiral, from the circle rho to the circle rho + grow: a half circle about a centre
// moved by grow / 2, on which the heading leans outward and opens the rim by as much, and a half circle about o.
double turnLoad(double rho, double grow, double r)
{
    constexpr int kSteps = 64;
    const double  g = 0.5 * grow;
    double        most = rimBeyond(rho, rho + grow, r);
    for (int i = 1; i < kSteps; ++i) {
        const double a = kPi * i / kSteps, x = g - (rho + g) * std::cos(a), y = (rho + g) * std::sin(a);
        const double D = std::sqrt(x * x + y * y), lean = acosOf((D * D + (rho + g) * (rho + g) - g * g) / (2.0 * D * (rho + g)));
        const double open = rimBeyond(rho, D, r);
        if (open > 0.0)
            most = std::fmax(most, std::fmin(kPi, open + lean));
    }
    return most;
}

// A piece of a path: a line from a to b, or the arc from the angle `from` over `sweep` about c.
struct Piece {
    bool   arc = false;
    Point  a, b, c;
    double rho = 0.0, from = 0.0, sweep = 0.0;

    double length() const { return arc ? rho * std::fabs(sweep) : dist(a, b); }
};

Piece linePiece(Point a, Point b)
{
    Piece p;
    p.a = a;
    p.b = b;
    return p;
}

Piece arcPiece(Point c, double rho, double from, double sweep)
{
    Piece p;
    p.arc = true;
    p.c = c;
    p.rho = rho;
    p.from = from;
    p.sweep = sweep;
    p.a = onCircle(c, rho, from);
    p.b = onCircle(c, rho, from + sweep);
    return p;
}

void append(Path& path, const Piece& p)
{
    if (!p.arc) {
        path.lineTo(p.b);
        return;
    }
    const int n = std::max(1, static_cast<int>(std::ceil(std::fabs(p.sweep) / (1.01 * kPi))));
    for (int i = 1; i <= n; ++i)
        path.bulgeTo(i == n ? p.b : onCircle(p.c, p.rho, p.from + p.sweep * i / n), std::tan(p.sweep / n / 4.0));
}

class Planner {
public:
    Planner(const Region& centres, const MedialComponent& axis, const ClearingOptions& opt, const Rest& rest, ClearingPart& out)
        : m_region(centres), m_axis(axis), m_opt(opt), m_rest(rest), m_out(out), m_r(opt.toolRadius), m_limit(opt.engagement),
          m_cusp(opt.wallCusp > 0.0 ? opt.wallCusp : 0.01 * opt.toolRadius), m_aim(opt.proveEngagement ? kAim * m_limit : m_limit)
    {
    }

    void run();

private:
    const Region&          m_region;
    const MedialComponent& m_axis;
    const ClearingOptions& m_opt;
    const Rest&            m_rest;
    ClearingPart&          m_out;
    const double           m_r, m_limit, m_cusp, m_aim;

    std::vector<Disk> m_disks;
    std::vector<int>  m_up;            // the disk each was reached from
    std::vector<std::vector<Point>> m_way;   // where the two do not meet: the points of the axis between their centres
    std::vector<int>  m_every;         // 0, 1, 2, ...
    std::vector<int>  m_near;          // the disks that matter for the one being looked at
    mutable std::vector<std::pair<double, double>> m_arcs;   // rimAhead: per disk, the direction to it and the half width
    mutable int       m_cover = -1;    // reaches: the place in m_near of the disk that covered the last rim point
    mutable Spans     m_bound;         // scratch of boundOver
    int               m_here = 0;      // the disk the tool is at
    Point             m_at;            // the tool, and its heading
    double            m_heading = 0.0;
    int               m_cuts = 0;

    const Disk& disk(int i) const { return m_disks[static_cast<std::size_t>(i)]; }
    void        keep(const Disk& d, int up, std::vector<Point> way)
    {
        m_every.push_back(static_cast<int>(m_disks.size()));
        m_disks.push_back(d);
        m_up.push_back(up);
        m_way.push_back(std::move(way));
    }

    Spans  freeSpans(Point c, double rho, const std::vector<int>& from, bool& whole) const;
    Spans  openSpans(const Disk& d) const;
    double rimAhead(Point q, double heading) const { return rimAhead(q, heading, heading, false); }
    double rimAhead(Point q, double heading, double heading2, bool two) const;
    double load(const Disk& d, int from);
    double unproved(const Disk& d, double limit) const;
    double boundOver(const Disk& d, double lo, double hi, double heading) const;
    bool   isFree(const Piece& p, const std::vector<int>& from) const;
    bool   isClear(const Disk& d) const;
    bool   isClearLine(Point a, Point b) const;
    bool   reaches(Point p, double margin) const;
    Spans  reached(const Disk& d, const Spans& parts) const;
    bool   route(Point a, Point b, std::vector<Point>& via) const;
    bool   smoothLeg(Point a, double ha, Point b, double hb, std::vector<Piece>& best) const;

    void move(ClearMoveKind kind, const std::vector<Piece>& pieces, double engagement, bool smooth);
    void link(Point to, double heading, int target);
    void enter(const Disk& d);
    void cutInto(const Disk& prev, const Disk& d, const std::vector<Point>& between, int from, double engagement);
    void cutOpen(const Disk& d, int from, double engagement);
    void edge(int e, int node, std::vector<int>& nodeDisk);
};

// The parts of the circle (c, rho) that are free, merged, within 0 .. 2 pi.
Spans Planner::freeSpans(Point c, double rho, const std::vector<int>& from, bool& whole) const
{
    Spans iv;
    whole = false;
    for (const int i : from) {
        const Disk& k = disk(i);
        if (k.rho < 0.0)                          // a disk of the cleared region smaller than the tool: frees nothing
            continue;
        const double R = k.rho + kFree * m_r;
        const Point  w = sub(k.c, c);
        if (std::fabs(w.x) >= R + rho || std::fabs(w.y) >= R + rho)
            continue;
        const double d = norm(w);
        if (d + rho <= R) {
            whole = true;
            return {{0.0, kTwoPi}};
        }
        if (d >= R + rho || d + R <= rho)
            continue;
        const double h = acosOf((d * d + rho * rho - R * R) / (2.0 * d * rho));
        const double lo = wrap(angleOf(w) - h);
        double       hi = lo + 2.0 * h;
        if (hi > kTwoPi) {
            iv.push_back({0.0, hi - kTwoPi});
            hi = kTwoPi;
        }
        iv.push_back({lo, hi});
    }
    std::sort(iv.begin(), iv.end());
    Spans out;
    for (const auto& s : iv) {
        if (!out.empty() && s.first <= out.back().second)
            out.back().second = std::fmax(out.back().second, s.second);
        else
            out.push_back(s);
    }
    whole = out.size() == 1 && out[0].first <= 0.0 && out[0].second >= kTwoPi;
    return out;
}

// The parts of the circle of d that are still to be cut. A whole circle is one part of 2 pi.
Spans Planner::openSpans(const Disk& d) const
{
    bool        whole = false;
    const Spans f = freeSpans(d.c, d.rho, m_near, whole);
    if (whole)
        return {};
    if (f.empty())
        return {{0.0, kTwoPi}};
    Spans out;
    for (std::size_t i = 0; i < f.size(); ++i) {
        const double lo = f[i].second, hi = i + 1 < f.size() ? f[i + 1].first : f[0].first + kTwoPi;
        if (hi > lo + 1e-12)
            out.push_back({lo, hi});
    }
    return out;
}

// The part of the half of the rim ahead (heading) that no old disk covers; with two, the larger of that for heading and for
// heading2, each disk's direction and half width found once for both.
double Planner::rimAhead(Point q, double heading, double heading2, bool two) const
{
    m_arcs.clear();
    for (const int i : m_near) {
        const Disk&  k = disk(i);
        const double R = k.rho + m_r;
        const Point  w = sub(k.c, q);
        if (std::fabs(w.x) >= R + m_r || std::fabs(w.y) >= R + m_r)
            continue;
        const double D = norm(w);
        if (D + m_r <= R)
            return 0.0;
        if (D >= R + m_r)
            continue;
        m_arcs.push_back({angleOf(w), acosOf((D * D + m_r * m_r - R * R) / (2.0 * D * m_r))});
    }
    const auto openFor = [&](double head) {
        constexpr int             kMax = 64;
        std::pair<double, double> iv[kMax];
        int                       n = 0;
        const double              a0 = head - 0.5 * kPi;
        const auto                merge = [&]() {
            if (!n)
                return;
            std::sort(iv, iv + n);
            int m = 0;
            for (int i = 1; i < n; ++i) {
                if (iv[i].first <= iv[m].second)
                    iv[m].second = higher(iv[m].second, iv[i].second);
                else
                    iv[++m] = iv[i];
            }
            n = m + 1;
        };
        const auto put = [&](double lo, double hi) {
            if (hi <= lo)
                return;
            if (n == kMax)
                merge();
            if (n < kMax)                        // to leave one out can only add load
                iv[n++] = {lo, hi};
        };
        for (const auto& arc : m_arcs) {
            const double h = arc.second, mid = wrap(arc.first - a0);
            for (int z = -1; z <= 1; ++z)
                put(higher(0.0, mid - h + kTwoPi * z), lower(kPi, mid + h + kTwoPi * z));
        }
        merge();
        double open = kPi;
        for (int i = 0; i < n; ++i)
            open -= iv[i].second - iv[i].first;
        return higher(0.0, open);
    };
    const double m = openFor(heading);
    return two ? higher(m, openFor(heading2)) : m;
}

// The largest engagement on the parts of the circle of d that are still to be cut, for a tool that comes from the disk `from`:
// samples, and then closer around the largest.
double Planner::load(const Disk& d, int from)
{
    m_near.clear();
    for (const int i : m_every) {
        const Disk&  k = disk(i);
        const double far = d.rho + 2.0 * m_r + k.rho;
        if (std::fabs(k.c.x - d.c.x) < far && std::fabs(k.c.y - d.c.y) < far)
            m_near.push_back(i);
    }
    if (d.rho <= 0.0) {
        const Point w = sub(d.c, disk(from).c);
        return norm(w) > 0.0 ? rimAhead(d.c, angleOf(w)) : 0.0;
    }
    const auto at = [&](double a) {
        const Point q = onCircle(d.c, d.rho, a);
        return rimAhead(q, a + 0.5 * kPi, a - 0.5 * kPi, m_opt.bothDirections);
    };
    double most = 0.0;
    for (const auto& s : openSpans(d)) {
        const double len = s.second - s.first;
        const int    n = std::max(8, static_cast<int>(std::ceil(len * std::fmax(d.rho / (0.2 * m_r), 6.0))));
        double       step = len / n, best = -1.0, where = s.first;
        for (int i = 0; i <= n; ++i) {
            const double a = s.first + step * i, v = at(a);
            if (v > best) {
                best = v;
                where = a;
            }
        }
        for (int k = 0; k < 5; ++k) {
            step *= 0.5;
            const double mid = where;
            for (const double a : {mid - step, mid + step}) {
                if (a < s.first || a > s.second)
                    continue;
                const double v = at(a);
                if (v > best) {
                    best = v;
                    where = a;
                }
            }
        }
        most = std::fmax(most, best);
    }
    return most;
}

// An upper bound of the engagement at every point of the circle of d from the angle lo to hi, for the heading turned by
// `heading` from the outward normal (pi / 2: counter-clockwise, -pi / 2: clockwise). What none of the old disks covers at
// every point of the stretch bounds the engagement. For each disk that part of the rim is found two ways, and both count:
//  - first order: over the stretch the point moves at most rho (hi - lo) / 2 from its middle, so the distance D to the disk
//    and the direction to it vary within bounds, and the heading turns by (hi - lo) / 2 at most; the half width at the
//    largest D, less the turn of the middle, is covered throughout;
//  - second order: each edge of the covered interval, as a function of the angle, is within M (hi - lo)^2 / 8 of the line
//    through its values at the ends, where M bounds its second derivative over the stretch. This one tightens with the
//    square of the width, so that a stretch of nearly constant engagement near the limit is proved without fine pieces.
//    Near a tangency (the edge's derivative unbounded) only the first one counts.
// Uses m_near (load).
double Planner::boundOver(const Disk& d, double lo, double hi, double heading) const
{
    Spans&                    iv = m_bound;
    iv.clear();
    const double              mid = 0.5 * (lo + hi), half = 0.5 * (hi - lo), move = d.rho * half;
    const Point               q = onCircle(d.c, d.rho, mid);
    const double              a0 = mid + heading - 0.5 * kPi;      // the rim ahead runs from a0 to a0 + pi
    constexpr double          kMargin = 1e-9;
    for (const int i : m_near) {
        const Disk&  k = disk(i);
        const double R = k.rho + m_r;
        const Point  w = sub(k.c, q);
        const double D = norm(w);
        if (D + move + m_r <= R * (1.0 - kMargin))
            return 0.0;                                             // the whole rim is inside at every point
        if (D <= move * (1.0 + kMargin) + 1e-12 * m_r)
            continue;                                               // the direction is not bounded: claims nothing
        const double far = D + move;
        if (far >= R + m_r)
            continue;
        const double cover = acosOf((far * far + m_r * m_r - R * R) / (2.0 * far * m_r));
        const double turn = std::asin(std::fmin(1.0, move / D)) + half + kMargin;
        const double c = wrap(angleOf(w) - a0);
        const auto   claim = [&](double from, double to) {
            for (int z = -1; z <= 1; ++z) {
                const double x0 = std::fmax(0.0, from + kTwoPi * z), x1 = std::fmin(kPi, to + kTwoPi * z);
                if (x1 > x0)
                    iv.push_back({x0, x1});
            }
        };
        if (cover > turn)
            claim(c - (cover - turn), c + (cover - turn));
        // Second order. D'' and the second derivative of the direction are bounded by the speed rho and the curvature of the
        // circle; those of the half width by the chain rule through acos, which needs |x| below 1 over the whole range of D.
        const double nearD = D - move;
        if (nearD <= 0.05 * m_r || d.rho <= 0.0 || (hi - lo) * (1.0 + d.rho / nearD) >= 1.0)
            continue;                                               // the direction would turn too far to be read at the ends
        const double rr = m_r * m_r, RR = R * R;
        const auto   xOf = [&](double t) { return (t * t + rr - RR) / (2.0 * t * m_r); };
        const double xs = std::fmax(std::fabs(xOf(nearD)), std::fabs(xOf(far)));
        if (xs >= 1.0 - 1e-6)
            continue;
        const double sq = std::sqrt(1.0 - xs * xs), rho = d.rho;
        const double dD1 = rho, dD2 = rho * rho / nearD + rho;
        const double xD = (far * far + RR - rr) / (2.0 * nearD * nearD * m_r), xDD = (RR - rr) / (nearD * nearD * nearD * m_r);
        const double mCover = (xDD * dD1 * dD1 + xD * dD2) / sq + xs * xD * xD * dD1 * dD1 / (sq * sq * sq);
        const double mDir = 2.0 * rho * rho / (nearD * nearD) + rho / nearD;
        const double e = (mCover + mDir) * (hi - lo) * (hi - lo) / 8.0 + kMargin;
        if (e >= turn)
            continue;                                               // no tighter than the first order: skip its trigonometry
        double       loEdge = -1e300, hiEdge = 1e300;
        for (const double t : {lo, hi}) {
            const Point  we = sub(k.c, onCircle(d.c, d.rho, t));
            const double cov = acosOf(xOf(norm(we)));
            const double m = c + std::remainder((angleOf(we) - (t + heading - 0.5 * kPi)) - (angleOf(w) - a0), kTwoPi);
            loEdge = std::fmax(loEdge, m - cov);
            hiEdge = std::fmin(hiEdge, m + cov);
        }
        if (hiEdge - e > loEdge + e)
            claim(loEdge + e, hiEdge - e);
    }
    std::sort(iv.begin(), iv.end());
    double open = 0.0, at = 0.0;
    for (std::size_t i = 0; i < iv.size(); ++i) {
        if (iv[i].first > at)
            open += iv[i].first - at;
        at = std::fmax(at, iv[i].second);
    }
    return open + std::fmax(0.0, kPi - at);
}

// 0 where the engagement on the open parts of the circle of d is proved within `limit`: each part is halved until
// boundOver holds on every piece, up to kDepth times, so that the work goes where the engagement is near the limit. Else the bound of a piece where it does not hold, an upper bound of
// the engagement there. Uses m_near (load).
double Planner::unproved(const Disk& d, double limit) const
{
    if (d.rho <= 0.0)
        return 0.0;                                                 // one position: its engagement is computed exactly
    struct Piece2 {
        double lo, hi;
        int    depth;
    };
    std::vector<Piece2> todo;
    for (const auto& s : openSpans(d))
        todo.push_back({s.first, s.second, 0});
    while (!todo.empty()) {
        const Piece2 p = todo.back();
        todo.pop_back();
        double b = boundOver(d, p.lo, p.hi, 0.5 * kPi);
        if (m_opt.bothDirections)
            b = std::fmax(b, boundOver(d, p.lo, p.hi, -0.5 * kPi));
        if (b <= limit)
            continue;
        if (p.depth >= kDepth)
            return b;
        const double m = 0.5 * (p.lo + p.hi);
        todo.push_back({p.lo, m, p.depth + 1});
        todo.push_back({m, p.hi, p.depth + 1});
    }
    return 0.0;
}

// Whether every point of the piece is free, by the disks given.
bool Planner::isFree(const Piece& p, const std::vector<int>& from) const
{
    if (p.arc) {
        if (p.rho <= 0.0 || p.sweep == 0.0)
            return true;
        bool        whole = false;
        const Spans f = freeSpans(p.c, p.rho, from, whole);
        if (whole)
            return true;
        constexpr double kSlack = 1e-9;
        const double     lo = wrap(p.sweep > 0.0 ? p.from : p.from + p.sweep), hi = lo + std::fabs(p.sweep);
        const auto       holds = [&](double a, double b) {
            for (const auto& s : f)
                if (s.first <= a + kSlack && s.second >= b - kSlack)
                    return true;
            return b - a <= 2.0 * kSlack;
        };
        return hi <= kTwoPi ? holds(lo, hi) : holds(lo, kTwoPi) && holds(0.0, hi - kTwoPi);
    }
    const Point  d = sub(p.b, p.a);
    const double L = norm(d);
    if (L <= 0.0)
        return true;
    const Point u = mul(d, 1.0 / L);
    Spans       iv;
    for (const int i : from) {
        const Disk& k = disk(i);
        if (k.rho < 0.0)
            continue;
        const double R = k.rho + kFree * m_r;
        const Point  w = sub(k.c, p.a);
        const double t = dot(w, u), h = std::fabs(detail::cross(u, w));
        if (h >= R)
            continue;
        const double half = std::sqrt((R - h) * (R + h));
        if (t + half > 0.0 && t - half < L)
            iv.push_back({t - half, t + half});
    }
    std::sort(iv.begin(), iv.end());
    double at = 0.0;
    for (const auto& s : iv) {
        if (s.first > at)
            return false;
        at = std::fmax(at, s.second);
        if (at >= L)
            return true;
    }
    return false;
}

// With an input of what is cleared: no material within rho + r of the centre of d, so the tool has nothing to do anywhere
// in d. A margin of kFree r.
bool Planner::isClear(const Disk& d) const
{
    if (!m_rest.on)
        return false;
    if (!m_rest.material)
        return true;
    if (m_rest.material->locate(d.c, 0.0) != Location::Outside)
        return false;
    return m_rest.material->nearest(d.c).distance > d.rho + m_r * (1.0 + kFree);
}

// The tool at p reaches more than `margin` into material that is not cut yet: at points of its rim more than margin
// outside every disk the tool has swept (radius rho + r, the disks near the one being cut), within that distance of
// material. Around such a rim point q, all points within that distance are uncut.
bool Planner::reaches(Point p, double margin) const
{
    const int n = 72;
    for (int j = 0; j < n; ++j) {
        const Point q = onCircle(p, m_r, kTwoPi * j / n);
        double      depth = 1e300;
        // The disk that covered the last rim point is tried first: the answer, at most margin or the smallest depth, does
        // not depend on the order.
        if (m_cover >= 0 && static_cast<std::size_t>(m_cover) < m_near.size()) {
            const Disk& k = disk(m_near[static_cast<std::size_t>(m_cover)]);
            depth = dist(q, k.c) - (k.rho + m_r);
        }
        for (std::size_t x = 0; x < m_near.size() && depth > margin; ++x) {
            const Disk& k = disk(m_near[x]);
            depth = lower(depth, dist(q, k.c) - (k.rho + m_r));
            if (depth <= margin)
                m_cover = static_cast<int>(x);
        }
        if (depth <= margin)
            continue;
        if (m_rest.solid->locate(q, 0.0) != Location::Outside || m_rest.solid->nearest(q).distance < depth)
            return true;
    }
    return false;
}

// For each open part of the circle of d, where the tool first and last reaches material not cut yet, found by walking in
// from each end at samples cusp / 4 apart: a sample that reaches at most cusp / 4 into it leaves at most cusp / 2 between
// samples. Nothing reached: first > second.
Spans Planner::reached(const Disk& d, const Spans& parts) const
{
    Spans kept;
    for (const auto& part : parts) {
        const double span = part.second - part.first;
        const int    steps = std::max(1, static_cast<int>(std::ceil(span * d.rho / (0.25 * m_cusp))));
        const double da = span / steps;
        const auto   at = [&](int i) { return reaches(onCircle(d.c, d.rho, part.first + da * i), 0.25 * m_cusp); };
        int first = -1, last = -1;
        for (int i = 0; i <= steps && first < 0; ++i)
            if (at(i))
                first = i;
        if (first < 0) {
            kept.push_back({part.second, part.first});
            continue;
        }
        for (int i = steps; i >= first && last < 0; --i)
            if (at(i))
                last = i;
        kept.push_back({part.first + da * std::max(0, first - 1), part.first + da * std::min(steps, last + 1)});
    }
    return kept;
}

// The tool centre along the line from a to b touches no material.
bool Planner::isClearLine(Point a, Point b) const
{
    if (!m_rest.on)
        return false;
    if (!m_rest.material)
        return true;
    if (m_rest.material->locate(a, 0.0) != Location::Outside)
        return false;
    Path p;
    p.moveTo(a).lineTo(b);
    return m_rest.material->distance(p) > m_r * (1.0 + kFree);
}

// A way from a to b through free disks: a breadth-first search over the disks that meet, from one that holds a to one that
// holds b; via gets their centres. Every leg is free: a point to the centre of a disk that holds it, or between the centres
// of two disks that meet.
bool Planner::route(Point a, Point b, std::vector<Point>& via) const
{
    std::vector<int> ok;
    for (const int i : m_every)
        if (disk(i).rho >= 0.0)
            ok.push_back(i);
    const auto holds = [&](int i, Point p) { return dist(disk(i).c, p) <= disk(i).rho + kFree * m_r; };
    std::vector<int>  back(m_disks.size(), -2), queue;
    for (const int i : ok)
        if (holds(i, a)) {
            back[static_cast<std::size_t>(i)] = -1;
            queue.push_back(i);
        }
    for (std::size_t q = 0; q < queue.size(); ++q) {
        const int   i = queue[q];
        const Disk& k = disk(i);
        if (holds(i, b)) {
            via.clear();
            for (int j = i; j >= 0; j = back[static_cast<std::size_t>(j)])
                via.push_back(disk(j).c);
            std::reverse(via.begin(), via.end());
            return true;
        }
        for (const int j : ok)
            if (back[static_cast<std::size_t>(j)] == -2 && dist(k.c, disk(j).c) <= k.rho + disk(j).rho) {
                back[static_cast<std::size_t>(j)] = i;
                queue.push_back(j);
            }
    }
    return false;
}

// Arc, line, arc from a with the heading ha to b with the heading hb, through what is free, with the largest radius that fits.
bool Planner::smoothLeg(Point a, double ha, Point b, double hb, std::vector<Piece>& best) const
{
    const double straight = dist(a, b), cap = m_opt.linkRadius < 0.0 ? 0.5 * m_r : m_opt.linkRadius;
    if (!(cap > 0.0))
        return false;
    double radius = std::fmin(cap, std::fmax(0.5 * straight, m_r / 32.0));
    std::vector<int> from;                       // the disks that reach the box of all the curves below
    for (const int i : m_every) {
        const Disk&  k = disk(i);
        const double more = k.rho + 2.01 * radius + m_r * kFree;
        if (k.c.x > std::fmin(a.x, b.x) - more && k.c.x < std::fmax(a.x, b.x) + more &&
            k.c.y > std::fmin(a.y, b.y) - more && k.c.y < std::fmax(a.y, b.y) + more)
            from.push_back(i);
    }
    for (int k = 0; k < 6; ++k, radius *= 0.5) {
        double shortest = -1.0;
        for (int shape = 0; shape < 4; ++shape) {
            const double s = shape & 1 ? -1.0 : 1.0, e = shape & 2 ? -1.0 : 1.0;      // 1: counter-clockwise
            const Point  ca = onCircle(a, radius, ha + s * 0.5 * kPi), cb = onCircle(b, radius, hb + e * 0.5 * kPi);
            const Point  w = sub(cb, ca);
            const double D = norm(w);
            double       line = angleOf(w);
            if (s == e) {
                if (D < 1e-9 * radius)
                    line = ha;
            } else {
                if (D < 2.0 * radius)
                    continue;
                line += s * std::asin(std::fmin(1.0, 2.0 * radius / D));
            }
            const auto turn = [](double by, double sign) {
                const double t = sign > 0.0 ? wrap(by) : -wrap(-by);
                return std::fabs(t) > kTwoPi - 1e-9 ? 0.0 : t;
            };
            const double t0 = turn(line - ha, s), t1 = turn(hb - line, e);
            Piece        first = arcPiece(ca, radius, ha - s * 0.5 * kPi, t0);
            Piece        last = arcPiece(cb, radius, line - e * 0.5 * kPi, t1);
            first.a = a;
            last.b = b;
            if (t0 == 0.0)
                first.b = a;
            if (t1 == 0.0)
                last.a = b;
            const Piece  mid = linePiece(first.b, last.a);
            const double len = first.length() + mid.length() + last.length();
            if ((shortest >= 0.0 && len >= shortest) || len > 2.0 * straight + kTwoPi * radius)
                continue;
            if (!isFree(first, from) || !isFree(mid, from) || !isFree(last, from))
                continue;
            shortest = len;
            best.clear();
            for (const Piece& p : {first, mid, last})
                if (p.length() > 1e-12 * m_r)
                    best.push_back(p);
        }
        if (shortest >= 0.0)
            return true;
    }
    return false;
}

void Planner::move(ClearMoveKind kind, const std::vector<Piece>& pieces, double engagement, bool smooth)
{
    if (pieces.empty())
        return;
    ClearMove m;
    m.kind = kind;
    m.engagement = engagement;
    m.smooth = smooth;
    m.path.moveTo(m_out.moves.empty() ? pieces.front().a : m_at);
    double len = 0.0;
    for (const Piece& p : pieces) {
        append(m.path, p);
        len += p.length();
    }
    const Piece& e = pieces.back();
    m_at = e.b;
    m_heading = e.arc ? e.from + e.sweep + (e.sweep > 0.0 ? 0.5 : -0.5) * kPi : angleOf(sub(e.b, e.a));
    (kind == ClearMoveKind::Link ? m_out.linkLength : m_out.cutLength) += len;
    m_out.moves.push_back(std::move(m));
    if (kind == ClearMoveKind::Cut) {
        ++m_cuts;
        m_out.engagement = std::fmax(m_out.engagement, engagement);
        m_out.over += engagement > kOver * m_limit;
    }
}

// To a free point, arriving with the heading, near the disk `target`. Tangentially or straight where that is free, else along
// the centres of the disks between, pulled tight. The line between the centres of two disks that meet is free, and where they
// do not meet the tool has cut along the axis.
void Planner::link(Point to, double heading, int target)
{
    if (dist(m_at, to) <= 1e-12 * m_r)
        return;
    std::vector<Piece> way;
    if (smoothLeg(m_at, m_heading, to, heading, way)) {
        move(ClearMoveKind::Link, way, 0.0, true);
        return;
    }
    if (isFree(linePiece(m_at, to), m_every)) {
        move(ClearMoveKind::Link, {linePiece(m_at, to)}, 0.0, false);
        return;
    }
    std::vector<int> a, b;
    for (int i = m_here; i >= 0; i = m_up[static_cast<std::size_t>(i)])
        a.push_back(i);
    for (int i = target; i >= 0; i = m_up[static_cast<std::size_t>(i)])
        b.push_back(i);
    int common = 0;
    while (!a.empty() && !b.empty() && a.back() == b.back()) {
        common = a.back();
        a.pop_back();
        b.pop_back();
    }
    std::vector<Point> w{m_at};
    for (const int i : a) {
        w.push_back(disk(i).c);
        const std::vector<Point>& between = m_way[static_cast<std::size_t>(i)];
        w.insert(w.end(), between.rbegin(), between.rend());
    }
    w.push_back(disk(common).c);
    for (std::size_t i = b.size(); i-- > 0;) {
        const std::vector<Point>& between = m_way[static_cast<std::size_t>(b[i])];
        w.insert(w.end(), between.begin(), between.end());
        w.push_back(disk(b[i]).c);
    }
    w.push_back(to);
    std::vector<Point> tight{w[0]};
    for (std::size_t i = 0; i + 1 < w.size();) {
        std::size_t j = w.size() - 1;
        while (j > i + 1 && !isFree(linePiece(w[i], w[j]), m_every))
            --j;
        // With an input of what is cleared, the ends of a way need not lie near the disks it passes (a cut can start in a
        // part made free by the cleared region): a leg that is not free goes through the free disks instead.
        std::vector<Point> via;
        if (m_rest.on && j == i + 1 && !isFree(linePiece(w[i], w[j]), m_every) && route(w[i], w[j], via))
            for (const Point q : via)
                if (dist(tight.back(), q) > 1e-12 * m_r)
                    tight.push_back(q);
        if (dist(tight.back(), w[j]) > 1e-12 * m_r)
            tight.push_back(w[j]);
        i = j;
    }
    bool   smooth = true;
    double h = m_heading;
    for (std::size_t i = 0; i + 1 < tight.size(); ++i) {
        const double       next = i + 2 < tight.size() ? angleOf(sub(tight[i + 2], tight[i + 1])) : heading;
        std::vector<Piece> leg;
        if (smoothLeg(tight[i], h, tight[i + 1], next, leg)) {
            h = next;
        } else {
            leg = {linePiece(tight[i], tight[i + 1])};
            h = angleOf(sub(tight[i + 1], tight[i]));
            smooth = false;
        }
        way.insert(way.end(), leg.begin(), leg.end());
    }
    move(ClearMoveKind::Link, way, 0.0, smooth);
}

// The first disk: a circle, and a spiral of half circles that meet without a corner, two to a turn with the same growth, so
// that the circle is about the centre again after each turn.
void Planner::enter(const Disk& d)
{
    double rho = std::fmin(d.rho, 0.5 * m_r);
    if (rho <= 0.0) {
        ClearMove m;
        m.kind = ClearMoveKind::Entry;
        m.path.moveTo(d.c);
        m_at = d.c;
        m_out.moves.push_back(std::move(m));
        return;
    }
    move(ClearMoveKind::Entry, {arcPiece(d.c, rho, kPi, kTwoPi)}, 0.0, true);
    std::vector<Piece> way;
    double             most = 0.0;
    while (rho < d.rho) {
        double hi = std::fmin(2.0 * m_r, d.rho - rho);
        if (turnLoad(rho, hi, m_r) > m_limit) {
            double lo = 0.0;
            for (int i = 0; i < 40; ++i) {
                const double x = 0.5 * (lo + hi);
                (turnLoad(rho, x, m_r) > m_limit ? hi : lo) = x;
            }
            hi = lo;
        }
        const bool last = hi >= (d.rho - rho) * (1.0 - 1e-9);
        most = std::fmax(most, turnLoad(rho, hi, m_r));
        way.push_back(arcPiece(pt(d.c.x + 0.5 * hi, d.c.y), rho + 0.5 * hi, kPi, kPi));
        rho = last ? d.rho : rho + hi;
        way.push_back(arcPiece(d.c, rho, 0.0, kPi));
        if (way.size() / 2 > static_cast<std::size_t>(m_opt.maxCuts)) {
            m_cuts = m_opt.maxCuts + 1;
            return;
        }
    }
    if (!way.empty()) {
        way.push_back(arcPiece(d.c, d.rho, kPi, kPi));     // the last turn grew on its first half
        move(ClearMoveKind::Cut, way, most, true);
    }
}

// Cut the open parts of the circle of d, the nearest first. Each starts and ends a little inside the free gaps beside it, at
// most half way across each, so that the tool arrives and leaves on free ground.
void Planner::cutOpen(const Disk& d, int from, double engagement)
{
    Spans       parts = openSpans(d);
    const bool  split = m_opt.leads && m_rest.solid && d.rho > 0.0;
    Spans       touch = split ? reached(d, parts) : Spans(); // where each part reaches material not cut yet
    Spans       gaps(parts.size());                 // the free gap before and after each part
    const std::size_t n = parts.size();
    for (std::size_t i = 0; i < n; ++i) {
        const auto ahead = [&](double a, double b) { return n == 1 ? kTwoPi - (parts[i].second - parts[i].first) : wrap(b - a); };
        gaps[i].first = ahead(parts[(i + n - 1) % n].second, parts[i].first);
        gaps[i].second = ahead(parts[i].second, parts[(i + 1) % n].first);
    }
    while (!parts.empty()) {
        std::size_t k = 0;
        double      nearest = -1.0;
        bool        back = false;
        for (std::size_t i = 0; i < parts.size(); ++i) {
            const double a = dist(m_at, onCircle(d.c, d.rho, parts[i].first));
            const double b = dist(m_at, onCircle(d.c, d.rho, parts[i].second));
            if (nearest < 0.0 || a < nearest) {
                nearest = a;
                k = i;
                back = false;
            }
            if (m_opt.bothDirections && b < nearest) {
                nearest = b;
                k = i;
                back = true;
            }
        }
        auto       s = parts[k];
        const auto gap = gaps[k];
        const auto t = split ? touch[k] : s;
        parts.erase(parts.begin() + static_cast<std::ptrdiff_t>(k));
        gaps.erase(gaps.begin() + static_cast<std::ptrdiff_t>(k));
        if (split)
            touch.erase(touch.begin() + static_cast<std::ptrdiff_t>(k));
        if (s.second - s.first < kTwoPi - 1e-9) {
            const double lead = std::fmin(0.5, kLead * m_r / d.rho);
            s.first -= std::fmin(lead, 0.5 * gap.first);
            s.second += std::fmin(lead, 0.5 * gap.second);
        }
        const double sweep = s.second - s.first;
        const Piece  p = back ? arcPiece(d.c, d.rho, s.second, -sweep) : arcPiece(d.c, d.rho, s.first, sweep);
        link(p.a, p.from + (back ? -0.5 : 0.5) * kPi, from);
        if (!split) {
            move(ClearMoveKind::Cut, {p}, engagement, true);
        } else {                                    // head, cut, tail, in the direction of travel
            const double a = std::fmax(s.first, t.first), b = std::fmin(s.second, t.second);
            const auto   piece = [&](ClearMoveKind kind, double from0, double to0, double e) {
                if (to0 - from0 <= 1e-12)
                    return;
                move(kind, {back ? arcPiece(d.c, d.rho, to0, -(to0 - from0)) : arcPiece(d.c, d.rho, from0, to0 - from0)}, e, true);
            };
            if (!(a < b)) {
                piece(ClearMoveKind::Lead, s.first, s.second, 0.0);
            } else if (back) {
                piece(ClearMoveKind::Lead, b, s.second, 0.0);
                piece(ClearMoveKind::Cut, a, b, engagement);
                piece(ClearMoveKind::Lead, s.first, a, 0.0);
            } else {
                piece(ClearMoveKind::Lead, s.first, a, 0.0);
                piece(ClearMoveKind::Cut, a, b, engagement);
                piece(ClearMoveKind::Lead, b, s.second, 0.0);
            }
        }
        m_here = from;
    }
}

// A disk that does not meet the one before it: along the axis from the centre of that one, and around.
void Planner::cutInto(const Disk& prev, const Disk& d, const std::vector<Point>& between, int from, double engagement)
{
    link(prev.c, angleOf(sub(between.empty() ? d.c : between.front(), prev.c)), from);
    m_here = from;
    std::vector<Piece> way;
    Point              last = m_at;
    for (const Point p : between) {
        if (dist(p, d.c) <= d.rho)
            break;
        way.push_back(linePiece(last, p));
        last = p;
    }
    if (d.rho > 0.0) {
        const Piece around = arcPiece(d.c, d.rho, angleOf(sub(last, d.c)), kTwoPi);
        way.push_back(linePiece(last, around.a));
        way.push_back(around);
    } else {
        way.push_back(linePiece(last, d.c));
    }
    move(ClearMoveKind::Cut, way, engagement, true);
}

// Along one edge of the axis, from the node that is reached.
void Planner::edge(int e, int node, std::vector<int>& nodeDisk)
{
    const MedialEdge&         g = m_axis.edges[static_cast<std::size_t>(e)];
    std::vector<MedialSample> s = sampleEdge(m_region, m_axis, e, kAxisTol * m_r);
    if (s.size() < 2)
        return;
    if (g.from != node)
        std::reverse(s.begin(), s.end());
    std::vector<double> len(s.size(), 0.0);
    for (std::size_t i = 1; i < s.size(); ++i)
        len[i] = len[i - 1] + dist(s[i - 1].centre, s[i].centre);
    const double L = len.back();
    const auto   at = [&](double x) {
        std::size_t i = static_cast<std::size_t>(std::upper_bound(len.begin(), len.end(), x) - len.begin());
        if (i >= s.size())
            return s.back();
        i = std::max<std::size_t>(i, 1);
        const double d = len[i] - len[i - 1], f = d > 0.0 ? (x - len[i - 1]) / d : 1.0;
        const auto   mix = [&](Point a, Point b) { return add(a, mul(sub(b, a), f)); };
        MedialSample m;
        m.centre = mix(s[i - 1].centre, s[i].centre);
        m.radius = s[i - 1].radius + f * (s[i].radius - s[i - 1].radius);
        m.onA = mix(s[i - 1].onA, s[i].onA);
        m.onB = mix(s[i - 1].onB, s[i].onB);
        return m;
    };
    const auto diskOf = [&](const MedialSample& m) {
        Disk d;
        d.c = m.centre;
        d.rho = std::fmax(0.0, m.radius - kShrink * m_r);
        return d;
    };
    int          from = nodeDisk[static_cast<std::size_t>(node)];
    double       x = 0.0, guess = 0.1 * m_r;
    const double least = kLeast * m_r;
    // With an input of what is cleared: from x, along the samples while the tool has nothing to do, keeping disks as
    // cleared so that links can follow; each kept disk meets the one before it, or the line between their centres is
    // clear. Returns whether x moved.
    const auto passOver = [&]() {
        Disk last = diskOf(at(x));
        if (!m_rest.on || !isClear(last))
            return false;
        std::size_t i = static_cast<std::size_t>(std::upper_bound(len.begin(), len.end(), x) - len.begin());
        double      lastX = x;
        bool        moved = false, keptLast = true;
        for (; i < s.size(); ++i) {
            const Disk d = diskOf(s[i]);
            const bool meets = dist(last.c, d.c) <= last.rho + d.rho;
            if (!isClear(d) || (!meets && !isClearLine(last.c, d.c)))
                break;
            const Disk& k = disk(from);
            if (!keptLast && dist(k.c, d.c) > k.rho + d.rho) {       // d would not meet the last kept: keep the one before
                keep(last, from, {});
                from = static_cast<int>(m_disks.size()) - 1;
            }
            keptLast = false;
            if (dist(disk(from).c, d.c) > disk(from).rho + d.rho) {  // nor that one: keep d now, the line being clear
                keep(d, from, {});
                from = static_cast<int>(m_disks.size()) - 1;
                keptLast = true;
            }
            last = d;
            lastX = len[i];
            moved = true;
        }
        if (moved && !keptLast) {
            keep(last, from, {});
            from = static_cast<int>(m_disks.size()) - 1;
        }
        if (moved) {
            x = lastX;
            guess = 0.1 * m_r;
        }
        return moved;
    };
    while (x < L && m_cuts <= m_opt.maxCuts) {
        if (passOver())
            continue;
        const MedialSample a = at(x);
        const auto         fits = [&](double y) {
            const MedialSample b = at(y);
            // The cusp that two circles of these radii leave on a wall they touch at this distance.
            const double w = std::fmax(dist(a.onA, b.onA), dist(a.onB, b.onB));
            const double k = std::sqrt(a.radius + m_r) + std::sqrt(b.radius + m_r);
            const Disk   d = diskOf(b);
            return w * w <= 2.0 * k * k * m_cusp && dist(disk(from).c, d.c) <= disk(from).rho + d.rho && load(d, from) <= m_aim;
        };
        // The longest step that fits: grow from the last one, then halve the rest.
        double good = x, bad = -1.0, step = guess;
        for (int i = 0; i < 60 && good < L; ++i) {
            if (bad >= 0.0 && bad - good <= 0.01 * (good - x) + 1e-4 * m_r)
                break;
            const double y = std::fmin(L, bad < 0.0 ? x + step : 0.5 * (good + bad));
            if (fits(y)) {
                good = y;
                step *= 1.5;
            } else {
                bad = y;
            }
        }
        double y = good < x + least ? std::fmin(L, x + least) : good;
        // The step found keeps the sampled engagement within the limit; it is taken where that is also proved, else
        // shortened. A step of the least length that is not proved within the limit of `over` is counted there.
        bool proved = !m_opt.proveEngagement;
        while (!proved && y > x + least) {
            const Disk t = diskOf(at(y));
            load(t, from);
            proved = unproved(t, m_limit) == 0.0;
            if (proved)
                break;
            y = std::fmax(x + least, x + kShorten * (y - x));
        }
        guess = std::fmax(least, y - x);
        const Disk prev = disk(from), d = diskOf(at(y));
        if (m_rest.on && dist(prev.c, d.c) <= prev.rho + d.rho && isClear(d)) {   // nothing to cut there
            keep(d, from, {});
            from = static_cast<int>(m_disks.size()) - 1;
            x = y;
            continue;
        }
        double     engaged = load(d, from);            // leaves m_near for the cuts
        if (!proved && engaged <= kOver * m_limit)
            engaged = std::fmax(engaged, unproved(d, kOver * m_limit));
        std::vector<Point> between;
        if (d.rho <= 0.0 || dist(prev.c, d.c) > d.rho + prev.rho) {
            for (std::size_t i = 0; i < s.size(); ++i)
                if (len[i] > x && len[i] < y)
                    between.push_back(s[i].centre);
            cutInto(prev, d, between, from, engaged);
        } else {
            cutOpen(d, from, engaged);
        }
        keep(d, from, std::move(between));
        from = static_cast<int>(m_disks.size()) - 1;
        m_here = from;
        x = y;
    }
    int& end = nodeDisk[static_cast<std::size_t>(g.from == node ? g.to : g.from)];
    if (end < 0)
        end = from;
}

void Planner::run()
{
    const auto  radius = [&](int n) { return m_axis.nodes[static_cast<std::size_t>(n)].radius; };
    const auto  nodeDiskOf = [&](std::size_t n) {
        Disk d;
        d.c = m_axis.nodes[n].centre;
        d.rho = std::fmax(0.0, m_axis.nodes[n].radius - kShrink * m_r);
        return d;
    };
    // The widest place; with an input of what is cleared, the widest place where there is nothing to cut, if any.
    std::size_t root = 0;
    bool        clearRoot = false;
    for (std::size_t i = 0; i < m_axis.nodes.size(); ++i) {
        const bool clear = m_rest.on && isClear(nodeDiskOf(i));
        if (i == 0 || (clear && !clearRoot) || (clear == clearRoot && m_axis.nodes[i].radius > m_axis.nodes[root].radius)) {
            root = i;
            clearRoot = clear;
        }
    }
    const Disk first = nodeDiskOf(root);
    if (clearRoot) {
        ClearMove m;
        m.kind = ClearMoveKind::Entry;
        m.path.moveTo(first.c);
        m_at = first.c;
        m_out.moves.push_back(std::move(m));
    } else {
        enter(first);
    }
    keep(first, -1, {});
    for (const Disk& d : m_rest.disks)                     // up -1: never on the way of a link
        keep(d, -1, {});
    std::vector<int>  nodeDisk(m_axis.nodes.size(), -1);
    std::vector<char> done(m_axis.edges.size(), 0);
    nodeDisk[root] = 0;
    std::vector<std::pair<int, int>> todo;                 // a node that is reached and an edge there; the last is next
    const auto reach = [&](int node) {
        std::vector<std::pair<double, int>> k;
        for (const int e : m_axis.nodes[static_cast<std::size_t>(node)].edges) {
            const MedialEdge& g = m_axis.edges[static_cast<std::size_t>(e)];
            if (!done[static_cast<std::size_t>(e)])
                k.push_back({radius(g.from == node ? g.to : g.from), e});
        }
        std::sort(k.begin(), k.end());
        for (std::size_t i = k.size(); i-- > 0;)           // the narrowest end first
            todo.push_back({node, k[i].second});
    };
    reach(static_cast<int>(root));
    while (!todo.empty() && m_cuts <= m_opt.maxCuts) {
        const auto t = todo.back();
        todo.pop_back();
        if (done[static_cast<std::size_t>(t.second)])
            continue;
        done[static_cast<std::size_t>(t.second)] = 1;
        const MedialEdge& g = m_axis.edges[static_cast<std::size_t>(t.second)];
        const int         to = g.from == t.first ? g.to : g.from;
        const bool        seen = nodeDisk[static_cast<std::size_t>(to)] >= 0;
        edge(t.second, t.first, nodeDisk);
        if (!seen && nodeDisk[static_cast<std::size_t>(to)] >= 0)
            reach(to);
    }
    // An Entry on cleared ground: as near the first cut as the tool is clear of the material, along the first link.
    if (clearRoot && m_out.moves.size() >= 2 && m_out.moves[1].kind == ClearMoveKind::Link) {
        Path&        p = m_out.moves[1].path;
        const auto   clear = [&](Point q) { return isClear(Disk{q, 0.0}); };
        std::size_t  k = 0;                                // the last vertex where the tool is clear
        for (std::size_t i = p.v.size() - 1; i-- > 0;)
            if (clear(p.v[i].p)) {
                k = i;
                break;
            }
        Point at = p.v[k].p;
        if (k + 1 < p.v.size() && p.v[k].bulge == 0.0) {   // further along a line, by halving
            const Point a = p.v[k].p, b = p.v[k + 1].p;
            double      lo = 0.0, hi = 1.0;
            for (int i = 0; i < 30; ++i) {
                const double t = 0.5 * (lo + hi);
                (clear({a.x + t * (b.x - a.x), a.y + t * (b.y - a.y)}) ? lo : hi) = t;
            }
            at = {a.x + lo * (b.x - a.x), a.y + lo * (b.y - a.y)};
        }
        if (k > 0 || dist(at, p.v[0].p) > 0.0) {
            const double before = length(p);
            p.v.erase(p.v.begin(), p.v.begin() + static_cast<std::ptrdiff_t>(k));
            p.v[0].p = at;
            m_out.linkLength += length(p) - before;
            m_out.moves[0].path = Path();
            m_out.moves[0].path.moveTo(at);
        }
    }
    if (m_rest.on && m_cuts == 0) {                        // nothing to cut
        m_out.moves.clear();
        m_out.linkLength = 0.0;
    }
    if (m_cuts > m_opt.maxCuts) {
        ClearingPart none;
        none.outer = m_out.outer;
        none.status = Status::Fallback;
        none.reason = ClearingReason::WorkLimit;
        m_out = std::move(none);
    }
}

} // namespace

const char* reasonText(ClearingReason reason)
{
    switch (reason) {
    case ClearingReason::None: return "none";
    case ClearingReason::Upstream: return "the pocket or its offset came with a failure";
    case ClearingReason::OutsideDomain: return "outside the input domain";
    case ClearingReason::BadOption: return "an option outside its range";
    case ClearingReason::NoAxis: return "no medial axis";
    case ClearingReason::WorkLimit: return "more cuts than maxCuts";
    }
    return "unknown";
}

double sideCutEngagement(double toolRadius, double stepOver)
{
    if (!(toolRadius > 0.0) || !std::isfinite(toolRadius) || !(stepOver >= 0.0))
        return 0.0;
    return acosOf(1.0 - stepOver / toolRadius);
}

namespace {

ClearingResult clear(const Region& pocket, const ClearingOptions& opt, const Region* cleared)
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    ClearingResult                  out;
    const auto                      fail = [&](Status s, ClearingReason why) {
        out.status = s;
        out.reason = why;
        return out;
    };
    if (pocket.status() == Status::InvalidInput || pocket.status() == Status::Fallback)
        return fail(pocket.status(), ClearingReason::Upstream);
    if (!inDomain(pocket))
        return fail(Status::InvalidInput, ClearingReason::OutsideDomain);
    if (!(opt.toolRadius >= kDomainFloor && opt.toolRadius <= kDomainLimit) ||
        !(opt.engagement > 0.0 && opt.engagement <= 2.0 * kPi / 3.0 + 1e-12) ||
        !(opt.wallCusp >= 0.0 && std::isfinite(opt.wallCusp)) || opt.maxCuts < 1 || !std::isfinite(opt.linkRadius))
        return fail(Status::InvalidInput, ClearingReason::BadOption);
    out.centres = offset(pocket, -opt.toolRadius);
    if (out.centres.status() == Status::Fallback || out.centres.status() == Status::InvalidInput)
        return fail(out.centres.status(), ClearingReason::Upstream);
    if (pocket.status() == Status::Repaired || out.centres.status() == Status::Repaired) {
        out.status = Status::Repaired;
        out.reason = ClearingReason::Upstream;
    }
    Rest                     rest;
    std::unique_ptr<Locator> material;
    if (cleared) {
        if (cleared->status() == Status::InvalidInput || cleared->status() == Status::Fallback)
            return fail(cleared->status(), ClearingReason::Upstream);
        if (!inDomain(*cleared))
            return fail(Status::InvalidInput, ClearingReason::OutsideDomain);
        rest.on = true;
        const double cusp = opt.wallCusp > 0.0 ? opt.wallCusp : 0.01 * opt.toolRadius;
        const Region inner = offset(pocket, -cusp);
        out.material = cleared->empty() ? inner : subtract(inner, *cleared);
        const Region gone = cleared->empty() ? Region() : intersect(*cleared, pocket);
        for (const Region* r : {&inner, static_cast<const Region*>(&out.material), &gone})
            if (r->status() == Status::Fallback || r->status() == Status::InvalidInput)
                return fail(r->status(), ClearingReason::Upstream);
        if (!out.material.empty())
            material = std::make_unique<Locator>(out.material);
        rest.material = material.get();
        rest.solid = material.get();
        // Disks inside what is gone: along its medial axis, close enough that the gaps between them are small. Where its
        // axis is not found, none: the engagement then reads high there, which is safe.
        if (!gone.empty()) {
            const MedialResult ax = medialAxis(gone);
            for (const MedialComponent& c : ax.components) {
                if (c.status == Status::Fallback)
                    continue;
                for (int e = 0; e < static_cast<int>(c.edges.size()); ++e) {
                    Disk last;
                    bool any = false;
                    for (const MedialSample& m : sampleEdge(gone, c, e, kAxisTol * opt.toolRadius)) {
                        const double s = m.radius - kShrink * opt.toolRadius;
                        if (!(s > 0.0))
                            continue;
                        Disk d;
                        d.c = m.centre;
                        d.rho = s - opt.toolRadius;
                        if (any && dist(last.c, d.c) < 0.1 * std::fmin(last.rho, d.rho) + 0.1 * opt.toolRadius)
                            continue;
                        rest.disks.push_back(d);
                        last = d;
                        any = true;
                    }
                }
            }
        }
    }
    std::unique_ptr<Locator> solid;
    if (!cleared && opt.leads) {                           // the material is the pocket, less the band of the cusp
        const Region inner = offset(pocket, -(opt.wallCusp > 0.0 ? opt.wallCusp : 0.01 * opt.toolRadius));
        if (inner.status() == Status::Fallback || inner.status() == Status::InvalidInput)
            return fail(inner.status(), ClearingReason::Upstream);
        if (!inner.empty()) {
            solid = std::make_unique<Locator>(inner);
            rest.solid = solid.get();
        }
    }
    const MedialResult axis = medialAxis(out.centres);
    for (const MedialComponent& c : axis.components) {
        ClearingPart part;
        part.outer = c.outer;
        if (c.status == Status::Fallback || c.nodes.empty()) {
            // A part whose axis is not found: again with its loops tidied by kOpen r (segments shorter absorbed by their
            // neighbours, at most kOpen r away), then shrunk by 2 kOpen r and grown back by kOpen r, so that it stays
            // inside the part. The axis takes neither a horn of angle 0, where an arc of the wall meets a line with the
            // same tangent (a notch that the tool fits to a rounding error), which the opening rounds, nor some steps of
            // a few 1e-8 between a line and an arc, which the tidying absorbs. The tool then stops kOpen r (2 kOpen r)^(1/2)
            // short of a horn's tip at most, and 2 kOpen r short of the wall elsewhere, far within the cusp.
            part.status = Status::Fallback;
            part.reason = ClearingReason::NoAxis;
            const double d = kOpen * opt.toolRadius;
            Paths        tidied;
            for (const Path& q : out.centres.component(c.outer).paths())
                tidied.push_back(tidy(q, d, 0.0));
            const Region opened = offset(offset(makeRegion(tidied, FillRule::EvenOdd), -2.0 * d), d);
            if (opened.status() == Status::Ok && opened.outerContours().size() == 1) {
                const MedialResult again = medialAxis(opened);
                if (again.components.size() == 1 && again.components[0].status != Status::Fallback &&
                    !again.components[0].nodes.empty()) {
                    part.status = Status::Ok;
                    part.reason = ClearingReason::None;
                    Planner(opened, again.components[0], opt, rest, part).run();
                }
            }
        } else {
            Planner(out.centres, c, opt, rest, part).run();
        }
        if (part.status == Status::Fallback) {
            out.status = part.status;
            out.reason = part.reason;
        }
        out.parts.push_back(std::move(part));
    }
    return out;
}

} // namespace

ClearingResult clearingPaths(const Region& pocket, const ClearingOptions& opt) { return clear(pocket, opt, nullptr); }

ClearingResult clearingPaths(const Region& pocket, const ClearingOptions& opt, const Region& cleared)
{
    return clear(pocket, opt, &cleared);
}

} // namespace experimental
} // namespace camclip
