// CamClip v1. SPDX-License-Identifier: MIT
//
// Steps 1 and 2 of the offset (offset_impl.h): the raw curve of every loop of the
// source, offset by d on one side, with the trims at concave vertices of two lines and the
// connector chords at the other concave vertices and at arcs whose offset passes their centre;
// then the covered runs replaced by chords.
//
// Why each element keeps facts 1 to 4 (offset_impl.h):
//
//   offset piece: the offset of a source segment at d, same direction (an arc on the same
//     centre with the same bulge, a line moved by d along its normal);
//   join: the arc about a vertex convex towards the offset side from the end of the previous
//     piece to the start of the next, sweep equal to the turn (at most half a turn);
//   flat corner: where the turn of a convex vertex is so small that the join would be flat, the
//     pieces are drawn on to the point where they meet instead (flatCorner), at most eps / 16
//     farther than d from the source;
//   trim: at a concave vertex of two lines whose offset segments meet at X, both end at X: the
//     parts removed lie strictly inside the other segment's d-neighbourhood (a stadium, convex,
//     which the offset line leaves once, through X); trims are made greedily in loop order on
//     the pieces as already trimmed, and a line whose trims would cross is not trimmed again
//     (its next vertex gets a chord): the stack trim of 6.3 is not used;
//   connector at a concave vertex: the chord between two points at distance d from the vertex
//     lies inside the open disc of radius d about it, all covered;
//   connector for an arc with offset radius at or below eps: the chord between the offset ends
//     lies in the disc of radius d - r about the centre (radius at most 2 eps when the offset
//     radius is in (-eps, eps]), every point of which is within d of every point of the arc;
//   covered run to chord (step 2): one query proves the disc about the middle of the chord
//     covered; the disc holds the run and the chord.

#include <algorithm>
#include <cmath>

#include "offset/offset_impl.h"
#include "geom/primdist.h"

#include "core/threadstate.h"

namespace camclip {
namespace detail {

namespace {

struct RunState {
    bool reduce = true;
    bool checkPreQuery = false;          // setCoverPreQueryCheckForTest
    CoverPreQueryCounts preQuery;
};

RunState& runState()
{
    return perThread<RunState>();
}

// The normal of a unit tangent on the offset side: the right normal for side = +1.
Point sideNormal(Point t, int side)
{
    return side > 0 ? pt(t.y, -t.x) : pt(-t.y, t.x);
}

Tag elemTag(std::int32_t index, RawKind kind)
{
    Tag t;
    t.path = index;
    t.seg = 0;
    t.user = -1;
    t.kind = kind == RawOffset ? SegKind::Offset : kind == RawJoin ? SegKind::Join : SegKind::Generated;
    return t;
}

enum VertexRule : std::uint8_t { RuleJoin, RuleTrim, RuleChord };

// One element of a loop of the raw curve before it is written: from p (its start) with this
// bulge; its end is the start of the next.
struct Draft {
    Point        p;
    double       bulge = 0.0;
    RawKind      kind = RawOffset;
    std::int32_t item = -1;
    bool         inverted = false;   // the chord of an arc whose offset passes its centre
};

constexpr double kPi = 3.14159265358979323846;
// A vertex whose turn is this close to half a turn is a cusp: the sign of its computed
// turn is the rounding of the tangents, which err by far less.
constexpr double kCuspTurn = 0x1p-20;

// The angle from the direction a - c to p - c, in the direction of travel of an arc (ccw or not),
// in [0, 2 pi).
double arcAngle(Point c, Point a, Point p, bool ccw)
{
    const Point u = sub(a, c), w = sub(p, c);
    double t = std::atan2(cross(u, w), dot(u, w));
    if (!ccw)
        t = -t;
    return t < 0.0 ? t + 2.0 * kPi : t;
}

// Whether the arc part of the circle (c, rho) from a to b, sweep phi in its direction of travel
// (at most a quarter turn), lies within lim of the line segment s: its convex hull, the triangle of
// a, b and the meeting point of its end tangents, does, and the closed lim-neighbourhood of a line
// segment (a stadium) is convex.
bool arcPartNearLine(const Seg& s, Point c, double rho, Point a, Point b, double phi, bool ccw, double lim)
{
    if (!(phi >= 0.0) || phi > 0.5 * kPi)
        return false;
    const Point ra = sub(a, c);
    const double len = norm(ra);
    if (!(len > 0.0))
        return false;
    const Point ta = ccw ? perp(mul(ra, 1.0 / len)) : mul(perp(mul(ra, 1.0 / len)), -1.0);
    const Point T = add(a, mul(ta, rho * std::tan(0.5 * phi)));
    return distPointSeg(s.a, s.b, 0.0, a) <= lim && distPointSeg(s.a, s.b, 0.0, b) <= lim &&
           distPointSeg(s.a, s.b, 0.0, T) <= lim;
}

// Whether the line segment from p to q lies in the strip of the source arc s (centre c, offset
// radius rho): between the radii r and rho about c (to within tol) and inside the angular range of
// s. Every such point is within |r - rho| = d of the arc (its radial foot lies on it).
bool lineInArcStrip(const Seg& s, Point c, double rho, Point p, Point q, double tol)
{
    const double r = arcRadius(s.a, s.b, s.bulge);
    const double inner = std::fmin(r, rho) - tol, outer = std::fmax(r, rho) + tol;
    if (!(dist(p, c) <= outer) || !(dist(q, c) <= outer))
        return false;
    if (!(distPointSeg(p, q, 0.0, c) >= inner))
        return false;
    const bool ccw = s.bulge > 0.0;
    const double sweep = std::fabs(sweepOfBulge(s.bulge));
    const double tolAng = tol / r;
    auto inRange = [&](Point x, double& ang) {
        ang = arcAngle(c, s.a, x, ccw);
        if (ang > 2.0 * kPi - tolAng)
            ang -= 2.0 * kPi;
        return ang >= -tolAng && ang <= sweep + tolAng;
    };
    double ap = 0.0, aq = 0.0;
    // Both ends in the range and less than half a turn apart: the segment, which misses c (inner
    // > 0), sweeps the angles between them the short way, inside the range.
    return inRange(p, ap) && inRange(q, aq) && std::fabs(ap - aq) < kPi;
}

// The trim of a concave vertex between a line and an arc: X, the first
// crossing of the two offset pieces along the second, cuts both, where the parts removed lie in the
// closed d-neighbourhood of the other source segment (the arc's part in the stadium of the line,
// the line's part in the strip of the arc). Then the loop removed (the end of the first piece from
// X, the chord, the start of the second piece to X) lies in the stadium of the line segment,
// which is convex and within d of the source, so the winding number changes only inside covered
// ground (fact 4), and no point of the border is removed (fact 1): the line-line trim of design
// 6.3 step 1 with an arc on one side. The arc keeps at least the sweep of minSweep, so that the
// circle of its rounded ends and bulge stays within eps / 64 of its own.
bool lineArcTrim(const Seg& s1, const Seg& s2, bool firstIsLine, Point a0, Point a1, Point b0, Point b1, Point c,
                 double rho, double d, double eps, Point& X)
{
    // The line piece [lp, lq] and the arc piece [ap, aq] on the circle (c, rho).
    const Point lp = firstIsLine ? a0 : b0, lq = firstIsLine ? a1 : b1;
    const Point ap = firstIsLine ? b0 : a0, aq = firstIsLine ? b1 : a1;
    const Seg& arcSrc = firstIsLine ? s2 : s1;
    const Seg& lineSrc = firstIsLine ? s1 : s2;
    const bool ccw = arcSrc.bulge > 0.0;
    const Point dl = sub(lq, lp);
    const double len = norm(dl);
    if (!(len > 0.0) || same(ap, aq))
        return false;
    const Point u = mul(dl, 1.0 / len);
    const double h = std::fabs(cross(u, sub(c, lp)));
    const double w2 = (rho - h) * (rho + h);
    if (!(w2 >= 0.0))
        return false;
    const double w = std::sqrt(w2);
    const Point f = add(lp, mul(u, dot(sub(c, lp), u)));
    const double phiAll = arcAngle(c, ap, aq, ccw);
    // The first crossing along the second piece: the least arc angle when the arc is second, the
    // least line position when the line is.
    bool found = false;
    double bestKey = 0.0, bestPhi = 0.0, bestS = 0.0;
    for (int k = 0; k < 2; ++k) {
        const Point x = add(f, mul(u, k == 0 ? -w : w));
        const double sl = dot(sub(x, lp), u);
        double phi = arcAngle(c, ap, x, ccw);
        if (phi > 2.0 * kPi - 1e-12)
            phi = 0.0;
        if (!(sl >= 0.0 && sl <= len && phi <= phiAll))
            continue;
        const double key = firstIsLine ? phi : sl;
        if (!found || key < bestKey) {
            found = true;
            bestKey = key;
            bestPhi = phi;
            bestS = sl;
            X = x;
        }
    }
    if (!found)
        return false;
    // What each piece keeps, and the sweep the arc keeps.
    const double keepArc = firstIsLine ? phiAll - bestPhi : bestPhi;
    const double keepLine = firstIsLine ? bestS : len - bestS;
    const double mag = std::fmax(std::fmax(std::fabs(X.x), std::fabs(X.y)),
                                 std::fmax(std::fmax(std::fabs(ap.x), std::fabs(ap.y)), std::fmax(std::fabs(aq.x), std::fabs(aq.y))));
    const double minSweep = 64.0 * std::ldexp(mag, -52) / eps;
    if (!(keepArc >= minSweep) || !(keepLine > 0.0) || same(X, firstIsLine ? lp : lq) || same(X, firstIsLine ? aq : ap))
        return false;
    const double tol = eps / 64.0;
    if (firstIsLine) {
        // Removed: the line from X to its end lq, in the strip of the arc; the arc from its
        // start ap to X, in the stadium of the line.
        return lineInArcStrip(arcSrc, c, rho, X, lq, tol) &&
               arcPartNearLine(lineSrc, c, rho, ap, X, bestPhi, ccw, d + tol);
    }
    // Removed: the arc from X to its end aq, in the stadium of the line; the line from its start
    // lp to X, in the strip of the arc.
    return arcPartNearLine(lineSrc, c, rho, X, aq, phiAll - bestPhi, ccw, d + tol) &&
           lineInArcStrip(arcSrc, c, rho, lp, X, tol);
}

// ---- Detours of covered runs.
//
// Whether every point of the segment (a, b, bulge) of the raw curve lies within lim of the
// source segment s nearest to its middle. The hull of the part is a line's two ends, or an arc of
// at most a quarter turn's ends and the meeting point of its end tangents. If s is a line, its
// lim-neighbourhood is a stadium, convex, and the hull in it is enough. If s is an arc of radius
// rho, the neighbourhood is the annular sector between radii rho - lim and rho + lim plus the
// discs of radius lim about the two ends, and it is not convex: the part is
// in it if the hull is in one end disc (convex), or if the hull lies in the arc's wedge (convex
// for a sweep of at most a half turn), within rho + lim of the centre (a convex disc) and the part
// itself keeps at least rho - lim from the centre. Longer arcs are halved first; a part that
// fails is halved up to `depth` times. The distances err by a few units in the last place of the
// coordinates and of the radius, far below the margin eps that lim = d - eps leaves (
// eps >= 32 ulp of every coordinate of the work; a radius is at most eps 2^44, so its rounding is
// below eps 2^-8); a point on the edge of the wedge may be taken as outside, which only halves
// the part.
bool hullInStadium(const Seg& s, Point a, Point b, double bulge, double lim)
{
    Point h[3] = {a, b, a};
    int nh = 2;
    if (bulge != 0.0) {
        Point c;
        double r = 0.0;
        arcCentre(a, b, bulge, c, r);
        const double sweep = std::fabs(sweepOfBulge(bulge));
        h[2] = add(a, mul(tangentOnSeg(a, b, bulge, 0.0), r * std::tan(sweep / 2.0)));
        nh = 3;
    }
    for (int i = 0; i < nh; ++i)
        if (!(distPointSeg(s.a, s.b, s.bulge, h[i]) < lim))
            return false;
    if (s.bulge == 0.0)
        return true;
    for (const Point E : {s.a, s.b}) {
        bool inDisc = true;
        for (int i = 0; i < nh && inDisc; ++i)
            inDisc = dist(h[i], E) < lim;
        if (inDisc)
            return true;
    }
    if (!(std::fabs(s.bulge) <= 1.0))
        return false;
    Point c;
    double rho = 0.0;
    arcCentre(s.a, s.b, s.bulge, c, rho);
    const Point ea = sub(s.a, c), eb = sub(s.b, c);
    const double turn = s.bulge > 0.0 ? 1.0 : -1.0;
    for (int i = 0; i < nh; ++i) {
        const Point q = sub(h[i], c);
        if (!(turn * cross(ea, q) >= 0.0 && turn * cross(q, eb) >= 0.0) || !(dist(h[i], c) < rho + lim))
            return false;
    }
    return !(rho > lim) || distPointSeg(a, b, bulge, c) > rho - lim;
}

// The leaves of the coverage test of the part (a, b, bulge), which is the fraction [t0, t1] of
// its draft (by sweep for an arc, by length for a line), in order, each with whether it is
// covered.
//
// A leaf is covered when its hull lies in the stadium of some source segment (the stadium is
// convex and within lim of the source; which segment does not matter to the proof). The segment
// that covered the last leaf (hint, updated here) is tried first, then the one nearest to the
// leaf's middle: along a run the same segment usually covers many leaves, and a nearest query far
// from a dense source visits many of its segments.
void coverLeaves(const OffsetSource& src, Point a, Point b, double bulge, double t0, double t1, double lim,
                 int depth, std::vector<std::pair<double, double>>& leaves, std::vector<std::uint8_t>& cov,
                 long long& queries, std::int32_t& hint)
{
    const double tm = 0.5 * (t0 + t1);
    if (bulge != 0.0 && std::fabs(bulge) > 0.41421356237309503) {   // over a quarter turn
        const double hb = halfBulge(bulge);
        const Point m = arcApex(a, b, bulge);
        coverLeaves(src, a, m, hb, t0, tm, lim, depth, leaves, cov, queries, hint);
        coverLeaves(src, m, b, hb, tm, t1, lim, depth, leaves, cov, queries, hint);
        return;
    }
    const Point m = bulge == 0.0 ? mul(add(a, b), 0.5) : arcApex(a, b, bulge);
    if (hint >= 0 && static_cast<std::size_t>(hint) < src.seg.size() &&
        hullInStadium(src.seg[static_cast<std::size_t>(hint)], a, b, bulge, lim)) {
        leaves.emplace_back(t0, t1);
        cov.push_back(1);
        return;
    }
    ++queries;
    const BoxTree::Hit h = src.tree.nearest(m, lim, [&](std::int32_t k) {
        const Seg& s = src.seg[static_cast<std::size_t>(k)];
        return distPointSeg(s.a, s.b, s.bulge, m);
    });
    if (h.item >= 0 && hullInStadium(src.seg[static_cast<std::size_t>(h.item)], a, b, bulge, lim)) {
        hint = h.item;
        leaves.emplace_back(t0, t1);
        cov.push_back(1);
        return;
    }
    if (depth <= 0 || same(a, m) || same(m, b)) {
        leaves.emplace_back(t0, t1);
        cov.push_back(0);
        return;
    }
    const double hb = bulge == 0.0 ? 0.0 : halfBulge(bulge);
    coverLeaves(src, a, m, hb, t0, tm, lim, depth - 1, leaves, cov, queries, hint);
    coverLeaves(src, m, b, hb, tm, t1, lim, depth - 1, leaves, cov, queries, hint);
}

// The largest distance of the segment (a, b, bulge) from the line through x and y (y != x), a
// bound: the larger end distance plus the sagitta for an arc (the arc lies within its sagitta
// of its chord).
double lineDeviation(Point x, Point y, Point a, Point b, double bulge)
{
    const Point u = sub(y, x);
    const double len = std::hypot(u.x, u.y);
    const double da = std::fabs(cross(u, sub(a, x))) / len, db = std::fabs(cross(u, sub(b, x))) / len;
    double dev = std::max(da, db);
    if (bulge != 0.0)
        dev += arcSagitta(a, b, bulge);
    return dev;
}

// The subdivisions a part of the raw curve may get in the coverage test (2^6 parts).
constexpr int kCoverDepth = 6;
// The smallest d, in eps, at which covered runs get detours.
constexpr double kDetourMinEps = 1024.0;

// Replaces each maximal run of drafts that the coverage test proves covered, found from a
// connector, by the detour P -> f(P) -> (the source from f(P) to f(Q)) -> f(Q) -> Q, where P and
// Q are the ends of the run and f(P), f(Q) the source vertices its first and last elements start
// and end at; the stretch of source is shortened to chords where it stays within h of a chord,
// 2 h < d - eps. Why this keeps facts 1 and 4: no removed point is on
// the border (each is within d - eps of the source); every element e of the run, from A to B, and
// the source from f(A) to f(B) with the two segments A f(A) and B f(B) bound a cell that lies
// within d of the source (a strip, a sector or the triangle of a chord, and at a trim the kite of
// the two strips), so the run and the detour differ in winding number only on covered ground;
// the two segments and the chords lie within d of the source themselves (a chord with its
// stretch of source bounds a region within 2 h of it).
void detourCoveredRuns(const OffsetSource& src, std::int32_t first, std::size_t n, double d, double eps,
                       std::vector<Draft>& draft, RawStats& stats)
{
    const double lim = d - eps;
    if (!(lim > 0.0))
        return;
    RunState& rs = runState();
    std::vector<std::int8_t> cov;
    // The drafts are tested from each connector outwards (a connector lies in covered ground),
    // as far as they are covered, and the first draft that is not is tested too; drafts far
    // from every connector are not tested (they keep their place in the raw curve, which is
    // always correct). A line, a join or a vertex chord that is covered only in part is cut where
    // the coverage changes (at the halvings of the test), so that its covered parts can join a
    // run. A part of a line keeps the line's element (its cell with the two ends of the source
    // segment lies in the segment's strip); a part of a join or chord at v keeps v (its cell is a
    // sector or triangle in the disc of radius d about v). A part of an arc given by its rounded
    // ends and its bulge is on another circle, whose centre is off by the rounding over the
    // part's sweep (G7: p_offset_long found join parts 836 eps from their vertex), so a join is
    // cut only into parts of a sweep that keeps it within eps / 32. Offset arcs and the chords of
    // inverted arcs are not cut.
    {
        const std::size_t m0 = draft.size();
        // Per draft: -1 not tested, else the first of its leaves in leafAt (leafEnd the end).
        std::vector<std::int32_t> leafAt(m0, -1), leafEnd(m0, -1);
        std::vector<std::pair<double, double>> leaves;
        std::vector<std::uint8_t> leafCov;
        std::vector<std::int8_t> whole(m0, -1);   // 1 all covered, 0 not
        std::int32_t coverHint = -1;               // the segment that covered the last leaf
        auto evaluate = [&](std::size_t k) {
            if (leafAt[k] >= 0)
                return whole[k] == 1;
            const Draft& f = draft[k];
            const Point b = draft[(k + 1) % m0].p;
            const bool cuttable = f.kind != RawOffset || f.bulge == 0.0;
            leafAt[k] = static_cast<std::int32_t>(leaves.size());
            // One query for the whole part first. Every hull point of every
            // leaf lies within R of the part's middle m (a line: its half length; an arc of at most
            // a quarter turn: its hull, which holds the hulls of its halves), so a leaf can be
            // covered (its hull within lim of one source segment) only if a source segment comes
            // within lim + R of m. Where none does, every leaf is uncovered; the draft is then kept
            // as it is (no leaf covered: `any` is false), whatever its leaves, so one uncovered leaf
            // stands for them. The typical case: the connector of a few ulp at a tangent joint of a
            // chain of arcs, on the offset boundary itself (at d from the joint vertex), which the
            // halving would otherwise query 2^6 times.
            if (!f.inverted && (f.bulge == 0.0 || std::fabs(f.bulge) <= 0.41421356237309503)) {
                const Point m = f.bulge == 0.0 ? mul(add(f.p, b), 0.5) : arcApex(f.p, b, f.bulge);
                double R = std::max(dist(m, f.p), dist(m, b));
                if (f.bulge != 0.0) {
                    Point c;
                    double r = 0.0;
                    arcCentre(f.p, b, f.bulge, c, r);
                    const double sweep = std::fabs(sweepOfBulge(f.bulge));
                    const Point h = add(f.p, mul(tangentOnSeg(f.p, b, f.bulge, 0.0), r * std::tan(sweep / 2.0)));
                    R = std::max(R, dist(m, h));
                }
                // Only for a part far shorter than lim (the connectors above): a longer part is
                // usually covered in part, and the extra query would only add to the halving's.
                // The eps / 2 holds the roundings of the leaves' hull points and of the distances
                // (at most about 0.45 eps where eps is at its floor of 32 ulp).
                const double reach = lim + R * (1.0 + 1e-9) + 0.5 * eps;
                const bool eligible = R <= 0x1p-20 * lim && std::isfinite(reach);
                if (eligible && rs.checkPreQuery)
                    ++rs.preQuery.eligible;
                if (eligible && (++stats.coverQueries, true) &&
                    !src.tree.anyCloser(m, reach, -1, [&](std::int32_t q) {
                        const Seg& s = src.seg[static_cast<std::size_t>(q)];
                        return distPointSeg(s.a, s.b, s.bulge, m);
                    })) {
                    if (rs.checkPreQuery) {
                        // The halving this query replaces, on scratch lists: no leaf of it
                        // may be covered.
                        std::vector<std::pair<double, double>> checkLeaves;
                        std::vector<std::uint8_t> checkCov;
                        long long checkQueries = 0;
                        std::int32_t checkHint = coverHint;
                        coverLeaves(src, f.p, b, f.bulge, 0.0, 1.0, lim, cuttable ? kCoverDepth : 0, checkLeaves,
                                    checkCov, checkQueries, checkHint);
                        ++rs.preQuery.decided;
                        rs.preQuery.leaves += static_cast<long long>(checkCov.size());
                        bool anyCovered = false;
                        for (const std::uint8_t c : checkCov)
                            anyCovered = anyCovered || c != 0;
                        if (anyCovered)
                            ++rs.preQuery.disagreements;
                    }
                    leaves.emplace_back(0.0, 1.0);
                    leafCov.push_back(0);
                    leafEnd[k] = static_cast<std::int32_t>(leaves.size());
                    whole[k] = 0;
                    return false;
                }
            }
            if (!f.inverted)
                coverLeaves(src, f.p, b, f.bulge, 0.0, 1.0, lim, cuttable ? kCoverDepth : 0, leaves, leafCov,
                            stats.coverQueries, coverHint);
            leafEnd[k] = static_cast<std::int32_t>(leaves.size());
            bool all = leafEnd[k] > leafAt[k];
            for (std::int32_t j = leafAt[k]; j < leafEnd[k]; ++j)
                all = all && leafCov[static_cast<std::size_t>(j)];
            whole[k] = all ? 1 : 0;
            return all;
        };
        std::vector<std::uint8_t> walked(m0, 0);
        for (std::size_t c = 0; c < m0; ++c) {
            if (draft[c].kind != RawConnector || draft[c].inverted || walked[c])
                continue;
            walked[c] = 1;
            if (!evaluate(c))
                continue;
            for (int dir = -1; dir <= 1; dir += 2) {
                std::size_t k = c;
                for (std::size_t steps = 1; steps < m0; ++steps) {
                    k = dir < 0 ? (k + m0 - 1) % m0 : (k + 1) % m0;
                    const bool more = evaluate(k);
                    walked[k] = 1;
                    if (!more)
                        break;
                }
            }
        }
        std::vector<Draft> cut;
        std::vector<std::int8_t> cutCov;
        cut.reserve(m0);
        for (std::size_t k = 0; k < m0; ++k) {
            const Draft& f = draft[k];
            const Point b = draft[(k + 1) % m0].p;
            bool any = false;
            for (std::int32_t j = leafAt[k]; j >= 0 && j < leafEnd[k]; ++j)
                any = any || leafCov[static_cast<std::size_t>(j)];
            // A join is cut only where every part sweeps at least 64 u / eps, u the unit in the
            // last place of its coordinates: the centre of a part given by its rounded ends and
            // its bulge is then within about eps / 32 of v (the rounding over the part's sweep).
            bool cuttable = f.bulge == 0.0;
            if (f.kind == RawJoin && f.bulge != 0.0 && leafAt[k] >= 0 && any) {
                const double mag = std::max(std::max(std::fabs(f.p.x), std::fabs(f.p.y)),
                                            std::max(std::fabs(b.x), std::fabs(b.y)));
                const double minSweep = 64.0 * std::ldexp(mag, -52) / eps;
                const double sweep = std::fabs(sweepOfBulge(f.bulge));
                cuttable = true;
                std::size_t j = static_cast<std::size_t>(leafAt[k]);
                const std::size_t jEnd = static_cast<std::size_t>(leafEnd[k]);
                while (cuttable && j < jEnd) {
                    std::size_t e = j + 1;
                    while (e < jEnd && leafCov[e] == leafCov[j])
                        ++e;
                    cuttable = (leaves[e - 1].second - leaves[j].first) * sweep >= minSweep;
                    j = e;
                }
            }
            if (leafAt[k] < 0 || whole[k] == 1 || !any || !cuttable) {
                cut.push_back(f);
                cutCov.push_back(whole[k] == 1 ? 1 : 0);
                continue;
            }
            // Merge consecutive leaves of one status, then write the parts.
            std::size_t j = static_cast<std::size_t>(leafAt[k]);
            const std::size_t jEnd = static_cast<std::size_t>(leafEnd[k]);
            while (j < jEnd) {
                std::size_t e = j + 1;
                while (e < jEnd && leafCov[e] == leafCov[j])
                    ++e;
                const double t0 = leaves[j].first, t1 = leaves[e - 1].second;
                Draft g = f;
                g.p = t0 == 0.0 ? f.p : pointOnSeg(f.p, b, f.bulge, t0);
                g.bulge = f.bulge == 0.0 ? 0.0 : partBulge(f.bulge, t1 - t0);
                cut.push_back(g);
                cutCov.push_back(static_cast<std::int8_t>(leafCov[j]));
                j = e;
            }
        }
        // A part of no length (a cut point that rounds onto the next start) is left out; its
        // neighbour is then not put in a run (conservative).
        draft.clear();
        cov.clear();
        for (std::size_t k = 0; k < cut.size(); ++k) {
            if (!draft.empty() && same(draft.back().p, cut[k].p)) {
                draft.back() = cut[k];
                cov.back() = 0;
                continue;
            }
            draft.push_back(cut[k]);
            cov.push_back(cutCov[k]);
        }
        if (draft.size() > 1 && same(draft.back().p, draft.front().p)) {
            draft.pop_back();
            cov.pop_back();
            cov.back() = 0;
            cov.front() = 0;
        }
    }
    const std::size_t m = draft.size();
    if (m < 4)
        return;
    auto coveredAt = [&](std::size_t k) { return cov[k] == 1; };
    // The runs, as [start, start + len) cyclic, disjoint.
    std::vector<std::uint8_t> used(m, 0);
    std::vector<std::pair<std::size_t, std::size_t>> runs;
    for (std::size_t c = 0; c < m; ++c) {
        if (used[c] || !coveredAt(c))
            continue;
        std::size_t lo = c, len = 1;
        used[c] = 1;
        for (;;) {   // backwards
            const std::size_t k = (lo + m - 1) % m;
            if (len + 1 >= m || used[k] || !coveredAt(k))
                break;
            used[k] = 1;
            lo = k;
            ++len;
        }
        for (;;) {   // forwards
            const std::size_t k = (lo + len) % m;
            if (len + 1 >= m || used[k] || !coveredAt(k))
                break;
            used[k] = 1;
            ++len;
        }
        runs.emplace_back(lo, len);
    }
    if (runs.empty())
        return;
    // The feet: the source vertex (local index) where draft k starts and how many source
    // segments it advances.
    auto footStart = [&](const Draft& f) {
        const std::size_t li = static_cast<std::size_t>(f.item - first);
        return f.kind == RawOffset ? li : (li + 1) % n;
    };
    auto footEnd = [&](const Draft& f) {
        const std::size_t li = static_cast<std::size_t>(f.item - first);
        return (li + 1) % n;
    };
    auto vertexAt = [&](std::size_t li) { return src.seg[static_cast<std::size_t>(first) + li % n].a; };
    // A run whose cells do not chain (a line that vanished between two trims: no draft stands for
    // its segment) is cut where they break, into runs that chain, each detoured on its own.
    // Each part is a run of covered drafts whose cells chain, which is all
    // the proof of a detour asks; the parts meet at a draft end Q, where the detours go
    // f(end) -> Q -> f(start), both segments inside the cells of their own drafts. Before, the
    // whole run kept its drafts: at a deep inside offset of a dense outline (bird1 at 43.5 mm)
    // runs of 1,600 to 7,900 covered drafts each went into the arrangement.
    {
        std::vector<std::pair<std::size_t, std::size_t>> parts;
        parts.reserve(runs.size());
        for (const auto& r : runs) {
            std::size_t lo = r.first, len = 1;
            for (std::size_t j = 1; j < r.second; ++j) {
                const Draft& f = draft[(r.first + j) % m];
                const Draft& g = draft[(r.first + j - 1) % m];
                const bool samePiece = f.kind == RawOffset && g.kind == RawOffset && f.item == g.item;
                if (!samePiece && footEnd(g) != footStart(f)) {
                    parts.emplace_back(lo, len);
                    lo = (r.first + j) % m;
                    len = 1;
                    continue;
                }
                ++len;
            }
            parts.emplace_back(lo, len);
        }
        runs.swap(parts);
    }
    std::vector<Draft> out;
    std::vector<std::uint8_t> start(m, 0);
    std::vector<std::size_t> runOf(m, 0);
    for (std::size_t r = 0; r < runs.size(); ++r) {
        start[runs[r].first] = 1;
        runOf[runs[r].first] = r;
    }
    // Walk from a draft that is in no run, so that no run wraps past the end of the walk.
    std::size_t s0 = 0;
    while (s0 < m && used[s0])
        ++s0;
    if (s0 == m)
        return;
    std::vector<Draft> repl;
    std::size_t k = 0;
    while (k < m) {
        const std::size_t i = (s0 + k) % m;
        if (!start[i]) {
            out.push_back(draft[i]);
            ++k;
            continue;
        }
        const std::size_t len = runs[runOf[i]].second;
        const Draft& f0 = draft[i];
        // The source segments the run advances over, and whether its cells chain: element j
        // starts at foot footStart and ends at foot footEnd (the next source vertex for an offset
        // piece, v itself for a join or chord at v), and the next element must start at the foot
        // this one ends at. Two exceptions, both covered: the parts of one cut line (where they
        // meet at B the feet are the two ends a and b of the segment, and the triangle B a b lies
        // in its strip), counted as one segment. Where the chain breaks (a line that vanished
        // between two trims, whose segment no element of the run stands for) the run keeps its
        // drafts.
        std::size_t steps = 0;
        bool chained = true;
        for (std::size_t j = 0; j < len; ++j) {
            const Draft& f = draft[(i + j) % m];
            if (j > 0) {
                const Draft& g = draft[(i + j - 1) % m];
                const bool samePiece = f.kind == RawOffset && g.kind == RawOffset && f.item == g.item;
                if (samePiece)
                    continue;
                if (footEnd(g) != footStart(f))
                    chained = false;
            }
            if (f.kind == RawOffset)
                ++steps;
        }
        const std::size_t a0 = footStart(f0);
        repl.clear();
        if (steps < n) {
            const std::int32_t hint = f0.item;
            repl.push_back(Draft{f0.p, 0.0, RawConnector, hint, false});
            // The stretch of source from vertex a0, steps segments, in chords where they hold.
            std::size_t a = 0;
            while (a < steps) {
                std::size_t good = a + 1;
                auto chordHolds = [&](std::size_t b) {
                    const Point x = vertexAt(a0 + a), y = vertexAt(a0 + b);
                    if (same(x, y))
                        return false;
                    double h = 0.0;
                    for (std::size_t q = a; q < b; ++q) {
                        const Seg& s = src.seg[static_cast<std::size_t>(first) + (a0 + q) % n];
                        h = std::max(h, lineDeviation(x, y, s.a, s.b, s.bulge));
                    }
                    return 2.0 * h < lim;
                };
                std::size_t step = 2;
                while (a + step <= steps && chordHolds(a + step)) {
                    good = a + step;
                    step *= 2;
                }
                std::size_t lo = good, hi = std::min(a + step, steps + 1);
                while (hi - lo > 1) {
                    const std::size_t mid = lo + (hi - lo) / 2;
                    if (chordHolds(mid))
                        lo = mid;
                    else
                        hi = mid;
                }
                good = lo;
                const Seg& s = src.seg[static_cast<std::size_t>(first) + (a0 + a) % n];
                repl.push_back(Draft{s.a, good == a + 1 ? s.bulge : 0.0, RawConnector,
                                     first + static_cast<std::int32_t>((a0 + a) % n), false});
                a = good;
            }
            repl.push_back(Draft{vertexAt(a0 + steps), 0.0, RawConnector,
                                 first + static_cast<std::int32_t>((a0 + steps + n - 1) % n), false});
        }
        const Point q = draft[(i + len) % m].p;
        bool ok = chained && steps < n && repl.size() < len && !same(repl[0].p, repl[1].p) && !same(repl.back().p, q);
        for (std::size_t j = 1; ok && j < repl.size(); ++j)
            if (same(repl[j - 1].p, repl[j].p))
                ok = false;
        if (ok) {
            for (const Draft& f : repl)
                out.push_back(f);
            ++stats.detours;
            stats.detourPieces += static_cast<int>(len);
            stats.detourNew += static_cast<int>(repl.size());
        } else {
            for (std::size_t j = 0; j < len; ++j)
                out.push_back(draft[(i + j) % m]);
        }
        k += len;
    }
    draft.swap(out);
}

// The largest distance from m to the run of drafts first .. first + count - 1 (cyclic over n),
// the run ending at end: the largest distance from m to the ends and to the arc apexes, and for an
// arc the far point of its circle if it lies on the arc. An upper bound of the distance from m
// to every point of the run (a line's points are no farther than its ends; an arc's farthest
// point from m is an end or the point of its circle opposite m).
double runRadius(const std::vector<Draft>& d, std::size_t first, std::size_t count, Point end, Point m)
{
    const std::size_t n = d.size();
    double rad = 0.0;
    for (std::size_t k = 0; k < count; ++k) {
        const Draft& a = d[(first + k) % n];
        const Point b = k + 1 < count ? d[(first + k + 1) % n].p : end;
        rad = std::max(rad, dist(m, a.p));
        rad = std::max(rad, dist(m, b));
        if (a.bulge != 0.0) {
            Point c;
            double r = 0.0;
            arcCentre(a.p, b, a.bulge, c, r);
            // Every point of the arc is within |m - c| + r of m.
            rad = std::max(rad, std::min(dist(m, c) + r, dist(m, a.p) + segLength(a.p, b, a.bulge)));
        }
    }
    return rad;
}

} // namespace

void setOffsetRunReductionForTest(bool on) { runState().reduce = on; }

void setCoverPreQueryCheckForTest(bool on)
{
    RunState& rs = runState();
    rs.checkPreQuery = on;
    if (on)
        rs.preQuery = CoverPreQueryCounts();
}

CoverPreQueryCounts coverPreQueryCountsForTest() { return runState().preQuery; }

bool partWithin(const Seg& s, const Seg& part, double lim)
{
    return hullInStadium(s, part.a, part.b, part.bulge, lim);
}

bool rawNeighbours(const RawCurve& raw, std::int32_t j, std::int32_t k, double gapLimit)
{
    if (j == k)
        return true;
    if (j < 0 || k < 0)
        return false;
    // The loop of j: the last loopFirst at or below it.
    const auto it = std::upper_bound(raw.loopFirst.begin(), raw.loopFirst.end(), j);
    if (it == raw.loopFirst.begin() || it == raw.loopFirst.end())
        return false;
    const std::int32_t lo = *(it - 1), hi = *it;
    if (k < lo || k >= hi)
        return false;
    const std::int32_t n = hi - lo;
    const std::int32_t gap = ((k - j) % n + n) % n;
    if (gap == 1 || gap == n - 1)
        return true;
    // Elements between j and k (either way round the loop) whose drawings together are at most
    // gapLimit long: the drawing runs from j to k through a point, as between two neighbours
    // (a join of no length between two offset pieces).
    const std::vector<camclip::Vertex>& L = raw.loops[static_cast<std::size_t>(it - 1 - raw.loopFirst.begin())].v;
    auto lengthOf = [&](std::int32_t e) {
        const std::size_t i = static_cast<std::size_t>(e - lo);
        const camclip::Vertex& a = L[i];
        const Point b = L[(i + 1) % L.size()].p;
        return segLength(a.p, b, a.bulge);
    };
    for (const std::int32_t step : {1, -1}) {
        const std::int32_t between = step > 0 ? gap - 1 : n - gap - 1;
        if (between > kNeighbourGap)
            continue;
        double total = 0.0;
        std::int32_t e = j;
        for (std::int32_t m = 0; m < between && total <= gapLimit; ++m) {
            e = lo + ((e - lo + step) % n + n) % n;
            total += lengthOf(e);
        }
        if (total <= gapLimit)
            return true;
    }
    return false;
}

void buildOffsetSource(const Region& region, OffsetSource& src)
{
    src.seg.clear();
    src.box.clear();
    src.quick.clear();
    src.tag.clear();
    src.loopFirst.clear();
    src.open = false;
    src.capEnd.clear();
    for (const Contour& c : region.contours()) {
        src.loopFirst.push_back(static_cast<std::int32_t>(src.seg.size()));
        const std::size_t n = segCount(c.path);
        for (std::size_t i = 0; i < n; ++i) {
            const Seg s = segOf(c.path, i);
            src.seg.push_back(s);
            src.box.push_back(segBounds(s.a, s.b, s.bulge));
            src.quick.push_back(quickSeg(s));
            src.tag.push_back(c.path.v[i].tag);
        }
    }
    src.loopFirst.push_back(static_cast<std::int32_t>(src.seg.size()));
    if (src.box.empty())
        src.tree.clear();
    else
        src.tree.build(src.box);
    src.bounds = region.bounds();
}

QuickSeg quickSeg(const Seg& s)
{
    QuickSeg q;
    q.a = s.a;
    q.b = s.b;
    if (s.bulge == 0.0) {
        const Point d = sub(s.b, s.a);
        q.size = norm(d);
        if (q.size > 0.0 && std::isfinite(q.size)) {
            q.c = pt(d.x / q.size, d.y / q.size);
            q.kind = QuickSeg::Line;
        }
    } else if (std::fabs(s.bulge) <= 1.0) {
        arcCentre(s.a, s.b, s.bulge, q.c, q.size);
        q.u = sub(s.bulge > 0.0 ? s.a : s.b, q.c);
        q.v = sub(s.bulge > 0.0 ? s.b : s.a, q.c);
        q.reach = q.size + std::fmax(std::fabs(q.c.x), std::fabs(q.c.y));
        if (q.size > 0.0 && std::isfinite(q.reach))
            q.kind = QuickSeg::Arc;
    }
    return q;
}

// The distance is worked in doubles from the prepared values and compared with limit at a margin.
// The errors. A line: the unit direction and w = p - a err by a few units in the last place, so
// the squared distance errs by a few 2^-52 of |w|^2. An arc: the centre and the radius err by a few units
// in the last place of reach (arcCentre: of the radius, and the rounding of the centre's coordinates),
// p - c by one of |p|, so the distance from the circle errs by a few 2^-52 of reach + |p|. Whether the
// nearest point is inside the arc or an end may be decided wrongly only for a direction within such an
// error of an end's, where both distances agree to it. distPointSeg itself errs by a few units in the
// last place of the same sizes. The margins are 2^-44 of them, 256 units. Where the radius is
// large against limit the margin is too, and the answer is 0.
int quickCloser(const QuickSeg& q, Point p, double limit)
{
    constexpr double kMargin = 0x1p-44;
    if (q.kind == QuickSeg::None || !(limit >= 0x1p-400) || !(limit <= 0x1p+400))
        return 0;
    const auto compare = [](double value, double bound, double margin) {
        return value - bound > margin ? -1 : (bound - value > margin ? 1 : 0);   // 0 for a NaN
    };
    const double limit2 = limit * limit;
    if (q.kind == QuickSeg::Line) {
        const Point w = sub(p, q.a);
        const double along = dot(w, q.c), off = cross(q.c, w);
        const double past = along < 0.0 ? along : (along > q.size ? along - q.size : 0.0);
        return compare(past * past + off * off, limit2, kMargin * (norm2(w) + q.size * q.size + limit2));
    }
    const Point w = sub(p, q.c);
    // The arc is at most half a turn: its directions are those left of u and right of v.
    if (cross(q.u, w) >= 0.0 && cross(w, q.v) >= 0.0) {
        const double size = q.reach + std::fmax(std::fabs(p.x), std::fabs(p.y)) + limit;
        return compare(std::fabs(std::sqrt(norm2(w)) - q.size), limit, kMargin * size);
    }
    const double end2 = std::fmin(norm2(sub(p, q.a)), norm2(sub(p, q.b)));
    const double size = q.reach + std::fmax(std::fabs(p.x), std::fabs(p.y)) + limit;
    return compare(end2, limit2, kMargin * size * (std::sqrt(end2) + limit));
}

bool sourceCloser(const OffsetSource& src, Point p, double limit, std::int32_t hint)
{
    if (src.tree.empty())
        return false;
    return src.tree.anyCloser(p, limit, hint, [&](std::int32_t i) -> double {
        const int quick = quickCloser(src.quick[static_cast<std::size_t>(i)], p, limit);
        if (quick != 0)
            return quick > 0 ? 0.0 : INFINITY;      // only compared with limit
        const Seg& s = src.seg[static_cast<std::size_t>(i)];
        return distPointSeg(s.a, s.b, s.bulge, p);
    });
}

double sourceDistance(const OffsetSource& src, const Seg& s, double reach)
{
    double best = INFINITY;
    if (src.tree.empty())
        return best;
    const Box q = BoxTree::grown(segBounds(s.a, s.b, s.bulge), reach);
    src.tree.overlaps(q, [&](std::int32_t i) {
        const double g = distSegSeg(s, src.seg[static_cast<std::size_t>(i)]);
        if (g < best)
            best = g;
    });
    return best;
}

bool sourceSegCloser(const OffsetSource& src, const Seg& s, double reach, double limit, std::int32_t hint)
{
    if (src.tree.empty())
        return false;
    const Box q = BoxTree::grown(segBounds(s.a, s.b, s.bulge), reach);
    if (hint >= 0 && static_cast<std::size_t>(hint) < src.seg.size() &&
        BoxTree::meet(src.tree.box(hint), q) && distSegSeg(s, src.seg[static_cast<std::size_t>(hint)]) < limit)
        return true;
    // overlaps() returns false when the callback stopped it: a candidate below limit was found.
    return !src.tree.overlaps(q, [&](std::int32_t i) { return !(distSegSeg(s, src.seg[static_cast<std::size_t>(i)]) < limit); });
}

namespace {

// The stack trim. At a concave vertex i between two lines where the trim
// fails, the lines on `stack` (the chain of line-line trims that ends with segment i - 1, the
// pieces as trimmed so far in P0, P1) are popped from the top while the offset line of segment i
// meets the line below them before its current start, and the line q left on top is trimmed
// against segment i at their meeting point Y, if Y lies on the current piece of q and on that of
// i and
//   (a) the end of the current piece of q and the ends of every popped piece lie in the closed
//       d-neighbourhood of source segment i (the convex stadium of points within d of it), and
//   (b) the start of the piece of i lies in the closed d-neighbourhood of segment q.
// Then the loop that goes (from Y along q, over the popped pieces and the connector of vertex i,
// back along i to Y) has every vertex in the stadium of i, so it and everything it encloses lie in
// that convex set; its points at distance exactly d from segment i are on the offset line of i,
// between the start of i and Y, which (b) puts inside the stadium of q. With the vertices inside
// (not on the boundary) of the stadium, every removed point is covered and the winding number
// changes only on covered ground: facts 1 and 4, as for a greedy trim. The tests
// are made in floating point with a margin of eps / 8 on (a), the rounding of the trim points
// (a pencil of offset lines meets the line below within far less than eps of the stadium).
// Returns whether it trimmed; the popped segments are marked in `vanished`.
bool popTrim(const OffsetSource& src, std::int32_t first, std::size_t i, double d, double eps,
             std::vector<Point>& P0, std::vector<Point>& P1, const std::vector<Point>& tS,
             std::vector<std::size_t>& stack, std::vector<std::uint8_t>& vanished, RawStats& stats)
{
    constexpr std::size_t kMaxPops = 256;     // bounds the work of one vertex
    const std::size_t n = P0.size();
    if (stack.size() < 2 || stack.back() != (i + n - 1) % n)
        return false;
    const Seg& si = src.seg[static_cast<std::size_t>(first) + i];
    const Point ti = tS[i];
    const double li = dot(sub(P1[i], P0[i]), ti);
    std::size_t k = stack.size() - 1;         // stack[k ..] are popped
    for (std::size_t pops = 0; k >= 1 && pops < kMaxPops; ++pops) {
        const std::size_t q = stack[k - 1];
        const Point tq = tS[q];
        const double den = cross(tq, ti);
        if (!(std::fabs(den) > 0x1p-30))
            return false;
        const Point w = sub(P0[i], P0[q]);
        const double s = cross(w, ti) / den;
        const double lq = dot(sub(P1[q], P0[q]), tq);
        if (!(s <= lq))
            return false;
        if (s < 0.0) {
            --k;                              // q vanishes as well
            continue;
        }
        const Point Y = add(P0[q], mul(tq, s));
        const double u = dot(sub(Y, P0[i]), ti);
        if (!(u >= 0.0 && u <= li))
            return false;
        const double lim = d + 0.125 * eps;
        if (!(distPointSeg(si.a, si.b, 0.0, P1[q]) <= lim))
            return false;
        for (std::size_t j = k; j < stack.size(); ++j)
            if (!(distPointSeg(si.a, si.b, 0.0, P1[stack[j]]) <= lim))
                return false;
        const Seg& sq = src.seg[static_cast<std::size_t>(first) + q];
        if (!(distPointSeg(sq.a, sq.b, 0.0, P0[i]) <= lim))
            return false;
        for (std::size_t j = k; j < stack.size(); ++j) {
            vanished[stack[j]] = 1;
            ++stats.stackPops;
        }
        stack.resize(k);
        P1[q] = Y;
        P0[i] = Y;
        return true;
    }
    return false;
}

// Whether a convex vertex with this small a turn needs no join as far as one of its two pieces goes
// (a line, or an arc of offset radius rho): the pieces are drawn on to the point X where their
// tangents at the vertex meet, at distance d / cos(turn / 2) from it. X is d turn^2 / 8 outside
// the join, on the clear side, and e^2 / (2 rho) off the circle of an arc, e = d tan(turn / 2)
// being the length drawn on; both are at most kFlatCorner eps, half of the margin of popTrim.
// A join this flat would be output as a line (its sagitta is below eps), with a corner of half the
// turn at each end, and the next offset would give each of those a join: without this rule the pieces
// of a corner double with every offset of an offset. A join that the welding removes (at most
// eps / 2 long) is left to it, and so are arcs near half a turn.
constexpr double kFlatCorner = 0x1p-4;
bool flatCorner(double turn, double d, double eps, bool line, bool arc, double bulge, double rho)
{
    const double len = d * std::fabs(turn);
    if (!(len > 0.5 * eps) || !(len * std::fabs(turn) <= 8.0 * kFlatCorner * eps) || !(std::fabs(turn) < 0x1p-4))
        return false;
    if (line)
        return true;
    return arc && std::fabs(bulge) < 0.9 && len <= 0x1p-4 * rho && len * len <= 8.0 * kFlatCorner * eps * rho;
}

} // namespace

void buildRawCurve(const OffsetSource& src, double d, int side, double eps, bool reduceRuns, RawCurve& raw)
{
    raw.loops.clear();
    raw.elem.clear();
    raw.loopFirst.clear();
    raw.loopFirst.push_back(0);
    raw.stats = RawStats();
    const bool reduce = reduceRuns && runState().reduce;
    std::vector<Point> P0, P1, tS, tE;
    std::vector<double> bulge;
    std::vector<std::uint8_t> line, connector;
    std::vector<VertexRule> rule;
    std::vector<double> joinBulge;
    std::vector<Draft> draft;
    std::vector<std::uint8_t> arcPiece, trimmedArc;
    std::vector<Point> arcC;
    std::vector<double> arcRho;
    std::vector<std::uint8_t> vanished, lineTrim;
    std::vector<std::size_t> stack;
    const std::size_t loops = src.loopFirst.empty() ? 0 : src.loopFirst.size() - 1;
    for (std::size_t ci = 0; ci < loops; ++ci) {
        const std::int32_t first = src.loopFirst[ci];
        const std::size_t n = static_cast<std::size_t>(src.loopFirst[ci + 1] - first);
        if (n == 0)
            continue;
        if (n == 1 && same(src.seg[static_cast<std::size_t>(first)].a, src.seg[static_cast<std::size_t>(first)].b)) {
            // A point of an open source (a one-point path gives a disc): the circle of
            // radius d about it, two half-turn joins, counter-clockwise, so that the point lies on
            // the left of both (covered for a grow). Every point of it is at
            // d from the point to the rounding of its two ends.
            const Point c = src.seg[static_cast<std::size_t>(first)].a;
            Path loop;
            loop.closed = true;
            for (const Point p : {pt(c.x - d, c.y), pt(c.x + d, c.y)}) {
                const std::int32_t index = static_cast<std::int32_t>(raw.elem.size());
                RawElem e;
                e.kind = RawJoin;
                e.item = first;
                raw.elem.push_back(e);
                camclip::Vertex v;
                v.p = p;
                v.bulge = 1.0;
                v.tag = elemTag(index, RawJoin);
                loop.v.push_back(v);
            }
            ++raw.stats.joins;
            raw.stats.pieces += 2;
            raw.loops.push_back(std::move(loop));
            raw.loopFirst.push_back(static_cast<std::int32_t>(raw.elem.size()));
            continue;
        }
        P0.assign(n, Point());
        P1.assign(n, Point());
        tS.assign(n, Point());
        tE.assign(n, Point());
        bulge.assign(n, 0.0);
        line.assign(n, 0);
        connector.assign(n, 0);
        rule.assign(n, RuleChord);
        joinBulge.assign(n, 0.0);
        arcPiece.assign(n, 0);
        trimmedArc.assign(n, 0);
        arcC.assign(n, Point());
        arcRho.assign(n, 0.0);
        // Step 1, the pieces.
        for (std::size_t i = 0; i < n; ++i) {
            const Seg& s = src.seg[static_cast<std::size_t>(first) + i];
            tS[i] = tangentOnSeg(s.a, s.b, s.bulge, 0.0);
            tE[i] = tangentOnSeg(s.a, s.b, s.bulge, 1.0);
            P0[i] = add(s.a, mul(sideNormal(tS[i], side), d));
            P1[i] = add(s.b, mul(sideNormal(tE[i], side), d));
            if (s.bulge == 0.0) {
                line[i] = 1;
                ++raw.stats.offsetLines;
            } else {
                double r = 0.0;
                arcCentre(s.a, s.b, s.bulge, arcC[i], r);
                const double rho = s.bulge > 0.0 ? r + side * d : r - side * d;
                if (rho > eps) {
                    bulge[i] = s.bulge;
                    arcPiece[i] = std::fabs(s.bulge) <= 1.0 ? 1 : 0;   // trims: arcs of at most half a turn
                    arcRho[i] = rho;
                    ++raw.stats.offsetArcs;
                } else {
                    connector[i] = 1;
                    ++raw.stats.invertedArcs;
                }
            }
        }
        // Step 1, the vertices, in loop order (vertex i starts segment i). The trims are made on
        // the pieces as trimmed so far; vertex 0 first, so the end of the last piece is final
        // when vertex n - 1 is reached.
        //
        // The stack trim: `stack` holds the lines of the current chain of
        // line-line trims made in this pass, the last one the segment before vertex i. Where the
        // trim of vertex i fails because the two trims of the line before it cross, that line is
        // covered from end to end and goes (popTrim), and the line below it is trimmed against
        // segment i.
        vanished.assign(n, 0);
        lineTrim.assign(n, 0);
        stack.clear();
        for (std::size_t i = 0; i < n; ++i) {
            const std::size_t prev = (i + n - 1) % n;
            if (i > 0) {
                if (!lineTrim[prev])
                    stack.clear();
                if (line[prev])
                    stack.push_back(prev);
            }
            const Point t1 = tE[prev], t2 = tS[i];
            const double turn = std::atan2(cross(t1, t2), dot(t1, t2));
            // A vertex whose turn is within kCuspTurn of half a turn (a cusp: an arc tangent to a
            // line or to another arc where the boundary reverses) gets a join of the turn taken
            // towards the offset side, whatever the sign of the computed turn: at a cusp that sign
            // is the rounding of the tangents. The join is right at a convex cusp (the cap about
            // the tip), and at a concave one it differs from the chord only inside the disc of
            // radius d about the vertex, all covered.
            if (std::fabs(turn) > kPi - kCuspTurn) {
                const double t = side * turn > 0.0 ? turn : turn + side * 2.0 * kPi;
                rule[i] = RuleJoin;
                joinBulge[i] = std::tan(t / 4.0);
                ++raw.stats.joins;
                ++raw.stats.cuspJoins;
                continue;
            }
            if (side * turn > 0.0) {
                if (prev != i && flatCorner(turn, d, eps, line[prev] != 0, arcPiece[prev] != 0, bulge[prev], arcRho[prev]) &&
                    flatCorner(turn, d, eps, line[i] != 0, arcPiece[i] != 0, bulge[i], arcRho[i])) {
                    const Point n1 = sideNormal(t1, side), n2 = sideNormal(t2, side);
                    const Point v = src.seg[static_cast<std::size_t>(first) + i].a;
                    const Point X = add(v, mul(add(n1, n2), d / (1.0 + dot(n1, n2))));
                    P1[prev] = X;
                    P0[i] = X;
                    trimmedArc[prev] = trimmedArc[prev] || arcPiece[prev];
                    trimmedArc[i] = trimmedArc[i] || arcPiece[i];
                    rule[i] = RuleTrim;
                    ++raw.stats.flatCorners;
                    continue;
                }
                rule[i] = RuleJoin;
                joinBulge[i] = std::tan(turn / 4.0);
                ++raw.stats.joins;
                continue;
            }
            rule[i] = RuleChord;
            const Point v = src.seg[static_cast<std::size_t>(first) + i].a;
            if (line[prev] && line[i] && prev != i) {
                const Point n1 = sideNormal(t1, side), n2 = sideNormal(t2, side);
                const double den = 1.0 + dot(n1, n2);
                if (den > 0x1p-20) {
                    const Point X = add(v, mul(add(n1, n2), d / den));
                    const double s1 = dot(sub(X, P0[prev]), t1), l1 = dot(sub(P1[prev], P0[prev]), t1);
                    const double s2 = dot(sub(X, P0[i]), t2), l2 = dot(sub(P1[i], P0[i]), t2);
                    if (s1 >= 0.0 && s1 <= l1 && s2 >= 0.0 && s2 <= l2) {
                        P1[prev] = X;
                        P0[i] = X;
                        rule[i] = RuleTrim;
                        lineTrim[i] = 1;
                        ++raw.stats.trims;
                        continue;
                    }
                }
                if (popTrim(src, first, i, d, eps, P0, P1, tS, stack, vanished, raw.stats)) {
                    rule[i] = RuleTrim;
                    lineTrim[i] = 1;
                    ++raw.stats.trims;
                    continue;
                }
            } else if (prev != i && ((line[prev] && arcPiece[i]) || (arcPiece[prev] && line[i]))) {
                Point X;
                if (lineArcTrim(src.seg[static_cast<std::size_t>(first) + prev], src.seg[static_cast<std::size_t>(first) + i],
                                line[prev] != 0, P0[prev], P1[prev], P0[i], P1[i], arcC[line[prev] ? i : prev],
                                arcRho[line[prev] ? i : prev], d, eps, X)) {
                    P1[prev] = X;
                    P0[i] = X;
                    trimmedArc[line[prev] ? i : prev] = 1;
                    rule[i] = RuleTrim;
                    ++raw.stats.trims;
                    ++raw.stats.arcTrims;
                    continue;
                }
            }
            ++raw.stats.vertexChords;
        }
        // The drafts of the loop, in order.
        draft.clear();
        for (std::size_t i = 0; i < n; ++i) {
            const std::size_t prev = (i + n - 1) % n;
            const std::int32_t itemPrev = first + static_cast<std::int32_t>(prev);
            const std::int32_t item = first + static_cast<std::int32_t>(i);
            if (rule[i] == RuleJoin)
                draft.push_back(Draft{P1[prev], joinBulge[i], RawJoin, itemPrev});
            else if (rule[i] == RuleChord)
                draft.push_back(Draft{P1[prev], 0.0, RawConnector, itemPrev});
            if (vanished[i])
                continue;                       // covered from end to end (popTrim)
            // A trimmed arc: the part of its offset circle from its new start to its new end.
            const double b = trimmedArc[i] ? bulgeOfCentre(P0[i], P1[i], arcC[i], bulge[i] < 0.0) : bulge[i];
            draft.push_back(Draft{P0[i], b, connector[i] ? RawConnector : RawOffset, item, connector[i] != 0});
        }
        // Detours where the offset is far from the kernel's scale: a detour adds segments of length
        // about d between the raw curve and the source, which for d of a few eps would lie within
        // the welding and move radii of both.
        if (reduce && draft.size() > 3 && d > kDetourMinEps * eps)
            detourCoveredRuns(src, first, n, d, eps, draft, raw.stats);
        // Step 2: covered runs to chords. From each connector, the run of the following drafts is
        // grown by doubling while one query proves it covered, then bisected back; the proven
        // run (with the connector) becomes one connector chord.
        if (reduce && draft.size() > 3) {
            const std::size_t m = draft.size();
            std::vector<std::uint8_t> drop(m, 0);
            std::vector<std::uint8_t> chordStart(m, 0);
            auto covered = [&](std::size_t start, std::size_t count) {
                // The run start .. start + count - 1, cyclic; its chord from draft[start].p to the
                // start of the draft after it. The disc about a source point s of radius d - eps
                // is covered and convex: if it holds the run (and so the chord, whose ends are the
                // run's), it holds everything between them. s is the source point nearest
                // to the middle of the chord; the test of step 2 (a source point
                // within d - rad - eps of the middle) is the special case bounded by the triangle
                // inequality, so every run it proves is proven here too.
                const Point A = draft[start].p;
                const Point B = draft[(start + count) % m].p;
                const Point mid = mul(add(A, B), 0.5);
                ++raw.stats.runQueries;
                if (src.tree.empty())
                    return false;
                const BoxTree::Hit h = src.tree.nearest(mid, d, [&](std::int32_t k) {
                    const Seg& s = src.seg[static_cast<std::size_t>(k)];
                    return distPointSeg(s.a, s.b, s.bulge, mid);
                });
                if (h.item < 0)
                    return false;
                const Seg& ss = src.seg[static_cast<std::size_t>(h.item)];
                const Point s = closestOnSeg(ss.a, ss.b, ss.bulge, mid).p;
                const double rad = runRadius(draft, start, count, B, s);
                // The distances err by a few units in the last place of d, far below the margin
                // eps (eps >= 32 ulp of every coordinate of the work); closestOnSeg
                // puts s within the same rounding of the source segment.
                return rad < d - eps;
            };
            std::size_t i = 0;
            while (i < m) {
                if (draft[i].kind != RawConnector || drop[i]) {
                    ++i;
                    continue;
                }
                // Longest proven run from i: count drafts (count >= 2 makes a change).
                std::size_t good = 1, step = 2;
                const std::size_t cap = m - 1;   // never the whole loop
                while (step <= cap && covered(i, step)) {
                    good = step;
                    step *= 2;
                }
                if (step > cap && good < cap && covered(i, cap))
                    good = cap;
                else {
                    std::size_t lo = good, hi = std::min(step, cap + 1);
                    while (hi - lo > 1) {
                        const std::size_t mid = lo + (hi - lo) / 2;
                        if (covered(i, mid))
                            lo = mid;
                        else
                            hi = mid;
                    }
                    good = lo;
                }
                // Drafts that wrap past the end and were dropped or start another chord already
                // are not taken (the run stays inside one pass of the loop).
                std::size_t take = 1;
                while (take < good) {
                    const std::size_t k = (i + take) % m;
                    if (k <= i || drop[k] || chordStart[k])
                        break;
                    ++take;
                }
                if (take >= 2) {
                    chordStart[i] = 1;
                    for (std::size_t k = 1; k < take; ++k)
                        drop[(i + k) % m] = 1;
                    draft[i].bulge = 0.0;
                    ++raw.stats.runChords;
                    raw.stats.runPieces += static_cast<int>(take);
                }
                i += take;
            }
            std::size_t w = 0;
            for (std::size_t k = 0; k < m; ++k)
                if (!drop[k])
                    draft[w++] = draft[k];
            draft.resize(w);
        }
        if (draft.size() < 2)
            continue;
        Path loop;
        loop.closed = true;
        loop.v.reserve(draft.size());
        for (const Draft& f : draft) {
            const std::int32_t index = static_cast<std::int32_t>(raw.elem.size());
            RawElem e;
            e.kind = f.kind;
            e.item = f.item;
            raw.elem.push_back(e);
            camclip::Vertex v;
            v.p = f.p;
            v.bulge = f.bulge;
            v.tag = elemTag(index, f.kind);
            loop.v.push_back(v);
        }
        raw.stats.pieces += static_cast<int>(loop.v.size());
        raw.loops.push_back(std::move(loop));
        raw.loopFirst.push_back(static_cast<std::int32_t>(raw.elem.size()));
    }
}

} // namespace detail
} // namespace camclip
