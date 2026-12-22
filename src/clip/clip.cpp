// CamClip v1. SPDX-License-Identifier: MIT
//
// clipOpen, clipInside, clipOutside and Locator::clipOpen: the direct
// method of clip/clipcore.h.

#include <algorithm>
#include <cfloat>
#include <cmath>
#include <cstdint>
#include <memory>
#include <unordered_map>
#include <unordered_set>

#include "clip/clipcore.h"
#include "core/pathops.h"
#include "geom/arcmath.h"
#include "geom/chords.h"
#include "geom/curve.h"
#include "kernel/contacts.h"
#include "core/fpenv.h"

namespace camclip {
namespace detail {

namespace {

// Can the path be clipped: are its coordinates and bulges finite, the apex of every arc over
// half a turn a double, and its length finite? An arc over half a turn is taken as its two
// halves, which meet at its apex, and its sagitta |bulge| c / 2 can be beyond the doubles for
// a finite bulge and chord (bulge 1e300 on a chord of 1e9): such an arc has no halves, as in
// normalizePath, and the clip went on with an infinite apex and did not
// return. The pieces are placed by arc length along the path, so a path whose length is beyond
// the doubles has no positions for them. Such a path is refused as one with a coordinate that
// is not finite: it has no piece.
bool finitePath(const Path& path)
{
    const std::size_t n = path.v.size();
    const std::size_t count = segCount(path);
    for (std::size_t i = 0; i < n; ++i) {
        if (!finite(path.v[i].p))
            return false;
        if (i < count && !std::isfinite(path.v[i].bulge))
            return false;
    }
    double total = 0.0;
    for (std::size_t i = 0; i < count; ++i) {
        const Seg s = segOf(path, i);
        if (std::fabs(s.bulge) > 1.0 && !finite(arcApex(s.a, s.b, s.bulge)))
            return false;
        total += same(s.a, s.b) ? 0.0 : segLength(s.a, s.b, s.bulge);
    }
    return std::isfinite(total);
}

ClipFrame frameOfBox(const Box& box, const Options& opt)
{
    ClipFrame f;
    if (opt.eps > 0.0) {
        const double floor = minTolerance(box);
        f.eps = opt.eps < floor ? floor : opt.eps;
    } else {
        f.eps = tolerance(box);
    }
    if (!(f.eps > 0.0))
        f.eps = DBL_MIN;                 // a box of one point: nothing has a length
    if (!box.empty())
        f.origin = pt(0.5 * box.xmin + 0.5 * box.xmax, 0.5 * box.ymin + 0.5 * box.ymax);
    return f;
}

// One kernel piece of a segment, in the local frame: the part [fa, fb] of the source segment.
struct Sub {
    Curve  cv;
    Point  p0, p1;
    double bulge = 0.0;
    double len = 0.0;
    double fa = 0.0, fb = 1.0;
};

void emitSub(Point p, Point q, double bulge, double fa, double fb, std::vector<Sub>& out)
{
    if (same(p, q))
        return;
    Sub s;
    s.cv = makeCurve(p, q, bulge);
    s.p0 = p;
    s.p1 = q;
    s.bulge = bulge;
    s.len = segLength(p, q, bulge);
    s.fa = fa;
    s.fb = fb;
    if (s.len > 0.0)
        out.push_back(s);
}

void emitCapped(Point p, Point q, double bulge, double fa, double fb, double eps,
                std::vector<Sub>& out)
{
    if (bulge != 0.0 && !same(p, q)) {
        // Above the radius cap the kernel's formulas are outside their accuracy (4.2): the arc
        // is taken as chords with their ends on it, sagitta at most eps / 2. aboveRadiusCap
        // decides it and counts the chords also where the radius is beyond the doubles (a
        // subnormal bulge, or a tiny one on a long chord): there the radius and the cap are
        // compared, and the chords counted, on the ends scaled by a power of two, so that the
        // count is that of the ratios and stays finite. Here the
        // arc is at most half a turn, so it lies within the box of the operation and its chord
        // count is bounded by the ratio of that box to eps.
        //
        // A subnormal bulge is one chord: its sagitta |bulge| c / 2 is under c 2^-1023, and
        // c <= 2 M <= 2^37 eps (eps >= M 2^-36, the floor), so the sagitta is under 2^-985 eps.
        // aboveRadiusCap is not asked: it scales the tolerance by the same power of two as the
        // ends, which there underflows, and it counts 2^30 chords (reported to core).
        if (std::fabs(bulge) < DBL_MIN) {
            emitSub(p, q, 0.0, fa, fb, out);
            return;
        }
        std::size_t n = 0;
        if (aboveRadiusCap(p, q, bulge, eps, 0.5 * eps, n)) {
            Point prev = p;
            for (std::size_t j = 1; j <= n; ++j) {
                const double t = static_cast<double>(j) / static_cast<double>(n);
                const Point next = j == n ? q : clipPointOnSeg(p, q, bulge, t);
                const double t0 = static_cast<double>(j - 1) / static_cast<double>(n);
                emitSub(prev, next, 0.0, fa + (fb - fa) * t0, j == n ? fb : fa + (fb - fa) * t, out);
                prev = next;
            }
            return;
        }
    }
    emitSub(p, q, bulge, fa, fb, out);
}

// The kernel pieces of the segment from a to b (stored coordinates), in the local frame of
// origin o.
//
// An arc over half a turn is split at its apex, and the apex is formed from the stored ends,
// before they are moved into the local frame. Moved first, each end is rounded on its own (by
// up to u, half a unit in the last place of the local coordinates); for an arc near a full
// turn the chord c is small against the radius r, the rounding turns the chord by up to
// about u / c, and the apex, at |bulge| c / 2 ~ 2 r from the chord, moves by about 2 r u / c:
// for c = 15.6 eps and r = 1 that put cuts 12 eps off the source. From
// the stored ends the apex is right to a few units of their last place: where c is small
// the difference b - a of two close doubles is exact (Sterbenz), and the offset
// bulge (b - a) / 2 is then a product of two exact numbers. Each half spans at most half a
// turn between ends at least r sqrt 2 apart, so the rounding of its moved ends moves it by
// at most about u. An arc of at most half a turn lies within c / 2 of its chord, so there the
// rounding of its moved ends moves it by at most about u as well.
//
// A segment longer than 2^1021 (about 4.5e307) is taken as its two halves, split at its middle
// (the apex of an arc, the middle of a line, formed from the stored ends), until every part is
// at most that long. A region segment can be far longer: an edge of 1.8e308 of the square
// [-9e307, 9e307]^2, a half turn of radius 5e307 (normalizePath refuses only an arc over half
// a turn whose apex is not a double). The kernel needs its pieces within the doubles: a
// piece of infinite length gave no contact, and the curvature of an arc, 4 b / (c (1 + b^2)),
// is 0 where c (1 + b^2) overflows (a half turn of radius above DBL_MAX / 4), so the arc was
// taken as a line; either way the path was taken across the edge as if it were not there
// For a piece of at most half a turn c (1 + b^2) <= 2 c <= 2^1022, and
// the sum of two lengths or parameters of pieces is at most 2^1022: finite. Each half is half
// the length, and a segment of finite ends is under pi / 2 times 2^1025 long, so at most five
// halvings are needed; the depth is capped all the same. A segment whose coordinates are all
// under 2^1000 is under 2^1004 long and is not looked at (no arc tangent is spent on it).
void splitPieces(Point a, Point b, double bulge, double fa, double fb, Point o, double eps,
                 int depth, std::vector<Sub>& out)
{
    if (same(a, b))
        return;
    bool halve = std::fabs(bulge) > 1.0;
    if (!halve && depth < 16) {
        const double big = std::max(std::max(std::fabs(a.x), std::fabs(a.y)),
                                    std::max(std::fabs(b.x), std::fabs(b.y)));
        halve = big > 0x1p1000 && !(segLength(a, b, bulge) <= 0x1p1021);
    }
    if (halve) {
        const Point mid = bulge == 0.0 ? pt(0.5 * a.x + 0.5 * b.x, 0.5 * a.y + 0.5 * b.y)
                                       : arcApex(a, b, bulge);
        const double hb = bulge == 0.0 ? 0.0 : halfBulge(bulge);
        const double fm = 0.5 * fa + 0.5 * fb;
        splitPieces(a, mid, hb, fa, fm, o, eps, depth + 1, out);
        splitPieces(mid, b, hb, fm, fb, o, eps, depth + 1, out);
        return;
    }
    emitCapped(sub(a, o), sub(b, o), bulge, fa, fb, eps, out);
}

void subPieces(Point a, Point b, double bulge, Point o, double eps, std::vector<Sub>& out)
{
    out.clear();
    splitPieces(a, b, bulge, 0.0, 1.0, o, eps, 0, out);
}

// The fraction of the source segment at the fraction u of the piece s (clamped to [0, 1]).
double fractionAt(const Sub& s, double u)
{
    if (!(u > 0.0))
        u = 0.0;
    if (u > 1.0)
        u = 1.0;
    if (u == 0.0)
        return s.fa;
    if (u == 1.0)
        return s.fb;
    return s.fa + (s.fb - s.fa) * u;
}

// The fraction of the source segment at arc length t along the piece s.
double fractionOf(const Sub& s, double t)
{
    return fractionAt(s, t / s.len);
}

// The box of a kernel piece (local frame).
Box subBox(const Sub& s)
{
    if (s.bulge == 0.0)
        return Box{std::min(s.p0.x, s.p1.x), std::min(s.p0.y, s.p1.y), std::max(s.p0.x, s.p1.x),
                   std::max(s.p0.y, s.p1.y)};
    return segBounds(s.p0, s.p1, s.bulge);
}

// The box b grown by g and by 2^-40 of its largest coordinate (the rounding of the local
// coordinates, as for the box-tree query of a segment).
Box reachBox(const Box& b, double g)
{
    const double big = std::max(std::max(std::fabs(b.xmin), std::fabs(b.xmax)),
                                std::max(std::fabs(b.ymin), std::fabs(b.ymax)));
    return BoxTree::grown(b, g + 0x1p-40 * big);
}

// The kernel pieces of the region segments one path visits, in the local frame of its clip.
//
// A segment above the radius cap is many chords (up to the ratio of its box to eps), and a
// path that runs along it near the cap is too. Every chord of one paired with every chord of
// the other is n^2 kernel calls for one pair of segments (77 million, 5.5 s, at the floor of
// eps), and the pieces of a region segment formed again for each path
// segment that comes near it is m n for m such path segments. So a region segment of more
// than kIndexed pieces keeps its pieces and a box tree of their boxes for the whole path, and
// the pieces of a path piece A are only those whose boxes meet the box of A grown by the reach
// of the question: 2 eps for the kernel, whose every contact and overlap needs the two pieces
// within eps of each other (4.4), and delta + 2 eps for the cover test, whose breaks of a
// region piece farther than delta from A only split an interval. Two pieces whose boxes are
// farther apart than that have no points that near, so the pairs left out are pairs with
// nothing to report, and the cut positions, records and pieces are those of every pair. The
// pieces of a segment of at most kIndexed pieces are formed when asked and all taken, as
// before. The cost for a path segment of m pieces against a region segment of n is then
// O(n log n) once per path and O(m (log n + x)) for x pairs within reach (6.8).
class RegionPieces {
public:
    static constexpr std::size_t kIndexed = 8;

    RegionPieces(const SegTable& table, Point origin, double eps, ClipStats* stats)
        : m_table(table), m_origin(origin), m_eps(eps), m_stats(stats) {}

    struct Entry {
        std::vector<Sub> pieces;
        BoxTree          tree;
        bool             indexed = false;
    };

    // The pieces of region segment item. The reference holds until the next call.
    const Entry& entry(std::int32_t item)
    {
        if (m_stats)
            ++m_stats->regionEntries;
        const auto it = m_slot.find(item);
        if (it != m_slot.end())
            return *m_kept[it->second];
        const QuerySeg& r = m_table.seg[static_cast<std::size_t>(item)];
        subPieces(r.a, r.b, r.bulge, m_origin, m_eps, m_scratch.pieces);
        if (m_stats) {
            const long count = static_cast<long>(m_scratch.pieces.size());
            m_stats->regionPieces += count;
            if (m_seen.insert(item).second) {
                ++m_stats->regionSegments;
                m_stats->regionDistinct += count;
                m_stats->regionPiecesMost = std::max(m_stats->regionPiecesMost, count);
            }
        }
        if (m_scratch.pieces.size() <= kIndexed)
            return m_scratch;
        std::unique_ptr<Entry> kept(new Entry);
        kept->pieces.swap(m_scratch.pieces);
        std::vector<Box> boxes;
        boxes.reserve(kept->pieces.size());
        for (const Sub& s : kept->pieces)
            boxes.push_back(subBox(s));
        kept->tree.build(boxes);
        kept->indexed = true;
        m_slot.emplace(item, m_kept.size());
        m_kept.push_back(std::move(kept));
        return *m_kept.back();
    }

    // The pieces of e whose boxes come within reach of box (all of them for a segment of few
    // pieces), in order along the segment: f(const Sub&).
    template <class F> void near(const Entry& e, const Box& box, double reach, F&& f)
    {
        if (!e.indexed) {
            for (const Sub& B : e.pieces)
                f(B);
            return;
        }
        m_hits.clear();
        e.tree.overlaps(reachBox(box, reach), [&](std::int32_t j) { m_hits.push_back(j); });
        std::sort(m_hits.begin(), m_hits.end());
        for (const std::int32_t j : m_hits)
            f(e.pieces[static_cast<std::size_t>(j)]);
    }

private:
    const SegTable&                              m_table;
    Point                                        m_origin;
    double                                       m_eps;
    ClipStats*                                   m_stats;
    Entry                                        m_scratch;
    std::vector<std::unique_ptr<Entry>>          m_kept;     // stable references
    std::unordered_map<std::int32_t, std::size_t> m_slot;
    std::unordered_set<std::int32_t>             m_seen;     // for the counters only
    std::vector<std::int32_t>                    m_hits;
};

struct Brk {
    std::size_t seg = 0;
    double      f = 0.0;
    double      s = 0.0;
    bool        hard = false;
    bool        vertex = false;
    bool        alive = true;
};

struct Ovl {
    std::size_t seg = 0;
    double      fa = 0.0, fb = 0.0;
};

} // namespace

void segmentPieces(Point a, Point b, double bulge, Point o, double eps, std::vector<SegmentPiece>& out)
{
    std::vector<Sub> subs;
    subPieces(a, b, bulge, o, eps, subs);
    out.clear();
    for (const Sub& s : subs) {
        SegmentPiece p;
        p.cv = s.cv;
        p.p0 = s.p0;
        p.p1 = s.p1;
        p.len = s.len;
        p.fa = s.fa;
        p.fb = s.fb;
        out.push_back(p);
    }
}

ClipFrame clipFrame(const Box& regionBox, const Paths& paths, const Options& opt)
{
    Box box = regionBox;
    for (const Path& p : paths)
        if (!p.v.empty() && finitePath(p))
            extendBox(box, pathBounds(p));
    return frameOfBox(box, opt);
}

ClipFrame clipFrame(const Box& regionBox, const Path& path, const Options& opt)
{
    Box box = regionBox;
    if (!path.v.empty() && finitePath(path))
        extendBox(box, pathBounds(path));
    return frameOfBox(box, opt);
}

Location locateIn(const SegTable& t, Point p, double tol)
{
    const bool near = !t.tree.overlaps(nearBox(p, tol), [&](std::int32_t item) {
        return !(distanceTo(t.seg[static_cast<std::size_t>(item)], p) <= tol);
    });
    if (near)
        return Location::OnBoundary;
    int winding = 0;
    t.tree.column(p.x, [&](std::int32_t item) {
        const std::size_t i = static_cast<std::size_t>(item);
        if (t.seg[i].closed)
            winding += windingOf(t.seg[i], t.box[i], p);
    });
    return winding == 1 ? Location::Inside : Location::Outside;
}

Point clipPointOnSeg(Point a, Point b, double bulge, double f)
{
    // A subnormal bulge: the sagitta |bulge| c / 2 is under c 2^-1023 and the arc length
    // differs from the chord by a part of about bulge^2, so the point of the chord at the
    // fraction f is the point of the arc to far below the last place of every coordinate.
    // pointOnSeg works through the angle of the bulge, which underflows there (for the
    // smallest bulge it returned the start for every fraction).
    if (bulge != 0.0 && std::fabs(bulge) < DBL_MIN)
        return pt(a.x + f * (b.x - a.x), a.y + f * (b.y - a.y));
    return pointOnSeg(a, b, bulge, f);
}

Point pathPointAt(const Path& path, std::size_t seg, double f)
{
    const Seg s = segOf(path, seg);
    if (f <= 0.0)
        return s.a;
    if (f >= 1.0)
        return s.b;
    return clipPointOnSeg(s.a, s.b, s.bulge, f);
}

namespace {

// ---- The cover test of a stretch without a witness (step 4).
//
// The set of points within delta of a region piece B is, for a line, the band between its two
// offset lines over the range of B together with the discs of radius delta about its ends;
// for an arc of at most half a turn, the annulus between the circles of radius R -/+ delta
// inside the wedge of B (bounded by the lines from the centre through the ends) together with
// the same two discs. Its boundary lies on those lines and circles, so along a path piece A
// the distance from B crosses delta only where A meets one of them: between two consecutive
// such points every point of A is within delta of B or none is, and the middle decides. A
// point where A meets a line or circle outside the part that bounds the set only splits an
// interval in two.
//
// The meeting points are formed in a frame of size about 1. The ends
// of A and B (in the local frame of the operation) and delta are scaled by 2^-k, with
// k = ilogb(m) + 1 for m the largest of delta and the sizes of their coordinates, so that all
// of them lie in [-1, 1] and the largest is at least 1/2. A power of two is exact (a
// coordinate that becomes subnormal is rounded to the same subnormal for every power-of-two
// scale of the input), so at 2^j times the input every number formed here is the same, and
// the breaks are those at the input scaled by 2^j, bit for bit (G14). In this frame:
//
//   delta' = delta 2^-k is at least 2^-37: delta = 2 eps, and eps >= minTolerance(box) >=
//     M 2^-36 (frameOfBox raises every eps to that floor; options.h), M the half diagonal of
//     the box of the operation rounded up to a power of two. Every end of a piece lies in
//     that box, within M of its centre (the origin of the local frame; 2 M after the rounding
//     of the subtraction). So 2^k <= 2 m <= max(4 M, 2 delta), and delta' >= min(2^-37, 1/2).
//   a radius r' of A or B is at most 2^43: a kept arc has r <= radiusCap(eps) = eps 2^44 =
//     delta 2^43 (above the cap an arc is taken as chords, 4.1), and delta' < 1. A centre lies
//     within r' of an end: within 1 + 2^43 < 2^44 of the origin.
//
// No square of a length is formed. A line is a point and a unit direction (a vector divided by
// its norm; norm() scales where the sum of squares would leave the normal range). A line meets
// the circle about q of radius R at the foot of q plus and minus h = sqrt(R - w) sqrt(R + w),
// w the distance of q from the line. Two circles whose centres are d apart meet when
// |r1 - r2| <= d <= r1 + r2, at a = (s (r1 + r2) + d) / 2 from the first centre along the
// line of the centres, s = (r1 - r2) / d in [-1, 1], and h = sqrt(r1 - a) sqrt(r1 + a) off
// it. A line meets a line at the ratio of two cross products of unit vectors. Every product
// is then of a factor in [-1, 1], or of two square roots, with lengths of at most 2^45, and
// every quotient divides by a positive norm or distance: nothing overflows. What can
// underflow is a product below 2^-1022 in this frame, that is below 2^-1022 of the size of
// the work, against a rounding of every coordinate of 2^-53 of it; the square root of every
// positive length is normal (2^-1074 has the root 2^-537). Inside the input domain the points
// are mapped back by 2^k exactly: they lie within 2^46 of the origin and 2^k <= 2^252.

struct Meet2 {
    int   count = 0;
    Point p[2];
};

// v / |v| for a vector that is finite and not 0; the zero vector otherwise.
Point unitOf(Point v)
{
    const double n = norm(v);
    if (!(n > 0.0) || !std::isfinite(n))
        return Point();
    return pt(v.x / n, v.y / n);
}

// The line through p along the unit vector u against the circle about q of radius R.
Meet2 lineCircle(Point p, Point u, Point q, double R)
{
    Meet2 c;
    if (!(u.x != 0.0 || u.y != 0.0) || !(R > 0.0))
        return c;
    const double t0 = dot(sub(q, p), u);
    const Point foot = add(p, mul(u, t0));
    const double w = dist(foot, q);
    if (!(w <= R))
        return c;
    const double h = std::sqrt(R - w) * std::sqrt(R + w);
    c.count = 2;
    c.p[0] = add(p, mul(u, t0 - h));
    c.p[1] = add(p, mul(u, t0 + h));
    return c;
}

Meet2 circleCircle(Point c1, double r1, Point c2, double r2)
{
    Meet2 c;
    const Point v = sub(c2, c1);
    const double d = norm(v);
    if (!(d > 0.0) || !(r1 > 0.0) || !(r2 > 0.0))
        return c;
    if (!(std::fabs(r1 - r2) <= d) || !(d <= r1 + r2))
        return c;
    const double s = (r1 - r2) / d;
    const double a = 0.5 * (s * (r1 + r2) + d);
    if (!(r1 - a >= 0.0) || !(r1 + a >= 0.0))
        return c;
    const double h = std::sqrt(r1 - a) * std::sqrt(r1 + a);
    const Point e = pt(v.x / d, v.y / d);
    const Point m = add(c1, mul(e, a));
    c.count = 2;
    c.p[0] = add(m, mul(perp(e), h));
    c.p[1] = sub(m, mul(perp(e), h));
    return c;
}

// The fractions of the source segment at which the piece A meets the lines and circles that
// bound the set of points within delta of the piece B (both in the local frame), appended to
// out. The meeting points are formed in the frame of size about 1 described above.
void coverBreaks(const Sub& A, const Sub& B, double delta, std::vector<double>& out)
{
    double big = delta;
    for (const Point p : {A.p0, A.p1, B.p0, B.p1})
        big = std::max(big, std::max(std::fabs(p.x), std::fabs(p.y)));
    if (!(big > 0.0) || !(big < HUGE_VAL))
        return;
    const int k = std::ilogb(big) + 1;
    auto down = [k](Point p) { return pt(std::ldexp(p.x, -k), std::ldexp(p.y, -k)); };
    const Point a0 = down(A.p0), a1 = down(A.p1), b0 = down(B.p0), b1 = down(B.p1);
    const double dl = std::ldexp(delta, -k);

    const ContactPiece pa = pieceOfSegment(A.cv, A.p0, A.p1, A.len, INT32_MAX);
    Point ca;
    double ra = 0.0;
    if (A.bulge != 0.0)
        arcCentre(a0, a1, A.bulge, ca, ra);
    const Point da = sub(a1, a0);
    const Point ua = unitOf(da);
    const double la = norm(da);
    auto take = [&](Point x) {
        const Point y = pt(std::ldexp(x.x, k), std::ldexp(x.y, k));
        if (finite(y))
            out.push_back(fractionOf(A, paramOnPiece(pa, y)));
    };
    // The line through q along e (e of any length).
    auto withLine = [&](Point q, Point e) {
        const Point ue = unitOf(e);
        if (A.bulge == 0.0) {
            const double den = cross(ua, ue);
            if (den != 0.0 && la > 0.0) {
                const double t = cross(sub(q, a0), ue) / den;   // along A from a0
                if (t > 0.0 && t < la)
                    out.push_back(fractionAt(A, t / la));
            }
            return;
        }
        const Meet2 c = lineCircle(q, ue, ca, ra);
        for (int j = 0; j < c.count; ++j)
            take(c.p[j]);
    };
    auto withCircle = [&](Point q, double R) {
        const Meet2 c = A.bulge == 0.0 ? lineCircle(a0, ua, q, R) : circleCircle(ca, ra, q, R);
        for (int j = 0; j < c.count; ++j)
            take(c.p[j]);
    };
    withCircle(b0, dl);
    withCircle(b1, dl);
    if (B.bulge == 0.0) {
        const Point ub = unitOf(sub(b1, b0));
        if (ub.x == 0.0 && ub.y == 0.0)
            return;
        const Point nb = mul(perp(ub), dl);
        withLine(add(b0, nb), ub);
        withLine(sub(b0, nb), ub);
        return;
    }
    Point cb;
    double rb = 0.0;
    arcCentre(b0, b1, B.bulge, cb, rb);
    withCircle(cb, rb + dl);
    if (rb > dl)
        withCircle(cb, rb - dl);
    withLine(cb, sub(b0, cb));
    withLine(cb, sub(b1, cb));
}

// The cover test of step 4, with what it forms kept for the whole path.
//
// It runs once for every long stretch without a witness among its samples, and a path along a
// region arc above the radius cap at about eps from it can have thousands of them. Formed again
// for each one, the region pieces (8,807 chords for one capped arc, and their box tree), the
// pieces of the path segment and the region segments near the whole segment made the test
// O(stretches n log n): seconds for one path segment. So the region pieces are those of the
// clip (RegionPieces, formed once per path), the pieces of a path segment are kept while the
// stretches move through it, and a stretch looks only at what lies near its own part: the
// pieces of the path whose fractions meet the stretch (found by a binary search, as they are in
// order along the segment), and for each the region segments and pieces whose boxes come within
// reach of the box of the part of that piece the stretch covers. A region piece farther than
// delta from that part has no point of its delta set on it (its breaks would only split an
// interval), and a region segment farther than delta from a middle cannot cover it, so the
// breaks and the cover of every middle are those of the test on the whole segment. The cost of
// a stretch is then O((p + 1)(log n + x)) for the p pieces of the path it meets and x pairs
// within reach, and the stretches of a path meet each piece about once: O((m + k)(log n + x))
// over the path, as for the contacts (6.8).
class CoverTest {
public:
    CoverTest(const SegTable& table, const Path& path, const ClipFrame& frame,
              const std::vector<double>& cum, const std::vector<double>& len,
              RegionPieces& region, ClipStats* stats)
        : m_table(table), m_path(path), m_frame(frame), m_cum(cum), m_len(len),
          m_region(region), m_stats(stats) {}

    // farWitness of the stretch [sa, sb].
    Location run(double sa, double sb, double delta);

private:
    void takeSegment(std::size_t j)
    {
        if (j == m_seg)
            return;
        const Seg s = segOf(m_path, j);
        subPieces(s.a, s.b, s.bulge, m_frame.origin, m_frame.eps, m_mine);
        m_seg = j;
    }

    const SegTable&            m_table;
    const Path&                m_path;
    const ClipFrame&           m_frame;
    const std::vector<double>& m_cum;
    const std::vector<double>& m_len;
    RegionPieces&              m_region;
    ClipStats*                 m_stats;
    std::size_t                m_seg = SIZE_MAX;   // the segment whose pieces m_mine holds
    std::vector<Sub>           m_mine;
    std::vector<double>        m_brk;
    std::vector<std::int32_t>  m_items;            // the region segments near the stretch
    std::vector<std::int32_t>  m_hits;
};

Location CoverTest::run(double sa, double sb, double delta)
{
    const double eps = m_frame.eps;
    const Point o = m_frame.origin;
    const std::size_t n = m_len.size();
    // The first segment that ends after sa.
    std::size_t j = static_cast<std::size_t>(
        std::upper_bound(m_cum.begin() + 1, m_cum.end(), sa) - (m_cum.begin() + 1));
    for (; j < n && m_cum[j] < sb; ++j) {
        if (m_len[j] == 0.0 || !(m_cum[j + 1] > sa))
            continue;
        double fa = (sa - m_cum[j]) / m_len[j], fb = (sb - m_cum[j]) / m_len[j];
        fa = fa > 0.0 ? fa : 0.0;
        fb = fb < 1.0 ? fb : 1.0;
        if (!(fb > fa))
            continue;
        takeSegment(j);
        const bool arc = segOf(m_path, j).bulge != 0.0;
        m_brk.clear();
        m_brk.push_back(fa);
        m_brk.push_back(fb);
        m_items.clear();
        // The pieces are in order along the segment, their fractions increasing: the first
        // that ends after fa.
        std::size_t a = static_cast<std::size_t>(
            std::partition_point(m_mine.begin(), m_mine.end(), [&](const Sub& A) { return !(A.fb > fa); })
            - m_mine.begin());
        for (; a < m_mine.size() && m_mine[a].fa < fb; ++a) {
            const Sub& A = m_mine[a];
            if (m_stats)
                ++m_stats->coverPieces;
            m_brk.push_back(A.fa);
            m_brk.push_back(A.fb);
            // The box of the part of the source the stretch covers within A: the part spans at
            // most half a turn (the pieces of an arc do), so it lies within half its chord of
            // that chord; A is the source or a chord of it within eps / 2 of it.
            const double u = std::max(fa, A.fa), v = std::min(fb, A.fb);
            const Point p0 = pathPointAt(m_path, j, u), p1 = pathPointAt(m_path, j, v);
            Box part{std::min(p0.x, p1.x), std::min(p0.y, p1.y), std::max(p0.x, p1.x),
                     std::max(p0.y, p1.y)};
            part = BoxTree::grown(part, (arc ? 0.5 * dist(p0, p1) : 0.0) + eps);
            const double big = std::max(std::max(std::fabs(part.xmin), std::fabs(part.xmax)),
                                        std::max(std::fabs(part.ymin), std::fabs(part.ymax)));
            m_hits.clear();
            m_table.tree.overlaps(BoxTree::grown(part, 2.0 * delta + 0x1p-40 * big),
                                  [&](std::int32_t item) { m_hits.push_back(item); });
            const Box local{part.xmin - o.x, part.ymin - o.y, part.xmax - o.x, part.ymax - o.y};
            for (const std::int32_t item : m_hits) {
                m_items.push_back(item);
                const RegionPieces::Entry& e = m_region.entry(item);
                m_region.near(e, local, delta + 2.0 * eps, [&](const Sub& B) {
                    if (m_stats)
                        ++m_stats->coverPairs;
                    coverBreaks(A, B, delta, m_brk);
                });
            }
        }
        std::sort(m_items.begin(), m_items.end());
        m_items.erase(std::unique(m_items.begin(), m_items.end()), m_items.end());
        if (m_stats) {
            const long count = static_cast<long>(m_brk.size());
            ++m_stats->coverParts;
            m_stats->coverBreaks += count;
            m_stats->coverBreaksMost = std::max(m_stats->coverBreaksMost, count);
        }
        std::sort(m_brk.begin(), m_brk.end());
        for (std::size_t k = 0; k + 1 < m_brk.size(); ++k) {
            const double u = std::max(m_brk[k], fa), v = std::min(m_brk[k + 1], fb);
            if (!(v > u))
                continue;
            const Point x = pathPointAt(m_path, j, 0.5 * u + 0.5 * v);
            bool covered = false;
            for (const std::int32_t item : m_items)
                if (distanceTo(m_table.seg[static_cast<std::size_t>(item)], x) <= delta) {
                    covered = true;
                    break;
                }
            if (covered)
                continue;
            const Location loc = locateIn(m_table, x, eps);
            if (loc != Location::OnBoundary)
                return loc;
        }
    }
    return Location::OnBoundary;
}

} // namespace

Location farWitness(const SegTable& table, const Path& path, const ClipFrame& frame,
                    const std::vector<double>& cum, const std::vector<double>& len, double sa,
                    double sb, double delta)
{
    RegionPieces region(table, frame.origin, frame.eps, nullptr);
    CoverTest test(table, path, frame, cum, len, region, nullptr);
    return test.run(sa, sb, delta);
}

namespace {

// The direct method of clipcore.h for one path. The segments are taken in order; after each
// one the breaks that can no longer change are grouped and the stretches between them
// classified (steps 3 and 4), so that a caller that needs only some kinds of piece can stop
// as soon as they are known. A break of a later segment lies at or after the end of the
// current one (a cut within eps / 2 of a vertex is moved to it), so a group whose first break
// is more than eps / 2 before that end is complete, and the groups before it are those of the
// whole path. With out, the whole path is done and its pieces are made (steps 4 and 5).
PathSides clipCore(const SegTable& table, bool regionEmpty, const Path& path,
                   const ClipFrame& frame, std::vector<ClipSpan>* out, ClipStats* stats,
                   unsigned stopWhen)
{
    PathSides found;
    if (out)
        out->clear();
    const std::size_t n = segCount(path);
    if (n == 0 || !finitePath(path))
        return found;
    const double eps = frame.eps;
    const Point o = frame.origin;

    std::vector<double> len(n), cum(n + 1, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
        const Seg s = segOf(path, i);
        len[i] = same(s.a, s.b) ? 0.0 : segLength(s.a, s.b, s.bulge);
        cum[i + 1] = cum[i] + len[i];
    }
    const double total = cum[n];
    if (!(total > 0.0))
        return found;
    const double weld = 0.5 * eps;
    const bool tiny = total <= weld;     // a path no longer than eps / 2: its two ends only

    std::vector<Brk> pending;            // breaks not yet in a group
    std::vector<Ovl> ovl;
    std::vector<Brk> B;                  // the groups, in order
    std::vector<Side> side;              // the stretch from B[k] to B[k + 1]
    std::vector<char> witnessless;
    // The region pieces of the segments the path comes near, formed once for the path and
    // shared by the contacts (steps 1, 2) and the cover test (step 4).
    RegionPieces region(table, o, eps, stats);
    CoverTest cover(table, path, frame, cum, len, region, stats);
    pending.reserve(2 * n + 2);

    // ---- 3 (as the breaks come): a cut within eps / 2 of a vertex of its segment is moved to
    // it, and a vertex is stored as the start of its segment.
    auto pushBreak = [&](Brk b) {
        if (!b.vertex) {
            const std::size_t i = b.seg;
            if (b.s - cum[i] <= weld) {
                b.f = 0.0;
                b.s = cum[i];
                b.vertex = true;
            } else if (cum[i + 1] - b.s <= weld) {
                b.f = 1.0;
                b.s = cum[i + 1];
                b.vertex = true;
            }
        }
        if (b.vertex && b.f == 1.0 && b.seg + 1 < n) {
            b.seg += 1;
            b.f = 0.0;
        }
        pending.push_back(b);
    };
    auto pushVertex = [&](std::size_t j) {
        Brk b;
        b.seg = j < n ? j : n - 1;
        b.f = j < n ? 0.0 : 1.0;
        b.s = cum[j];
        b.vertex = true;
        pushBreak(b);
    };

    // ---- 3: groups of breaks within eps / 2 of the first of the group. The representative of
    // a group is the end of the path, else its start, else a vertex, else the middle element.
    // all: every pending break; otherwise the groups whose first break is before frontier.
    auto formGroups = [&](bool all, double frontier) {
        std::stable_sort(pending.begin(), pending.end(), [](const Brk& x, const Brk& y) {
            if (x.s != y.s)
                return x.s < y.s;
            if (x.vertex != y.vertex)
                return x.vertex;
            return x.seg < y.seg || (x.seg == y.seg && x.f < y.f);
        });
        if (tiny) {
            // A path no longer than eps / 2 has its two ends as its only breaks.
            if (!all || pending.empty())
                return;
            B.push_back(pending.front());
            B.push_back(pending.back());
            for (const Brk& b : pending) {
                if (b.s == 0.0 && b.vertex)
                    B.front() = b;
                if (b.s == total && b.vertex)
                    B.back() = b;
            }
            B.front().hard = B.back().hard = false;
            pending.clear();
            return;
        }
        std::size_t g = 0;
        while (g < pending.size() && (all || pending[g].s < frontier)) {
            std::size_t h = g + 1;
            while (h < pending.size() && pending[h].s - pending[g].s <= weld)
                ++h;
            std::size_t rep = g + (h - g - 1) / 2;
            int best = -1;
            bool hardCut = false;
            for (std::size_t k = g; k < h; ++k) {
                hardCut = hardCut || pending[k].hard;
                int rank = 0;
                if (pending[k].vertex && pending[k].s == total)
                    rank = 3;
                else if (pending[k].vertex && pending[k].s == 0.0)
                    rank = 2;
                else if (pending[k].vertex)
                    rank = 1;
                if (rank > best && rank > 0) {
                    best = rank;
                    rep = k;
                }
            }
            Brk b = pending[rep];
            b.hard = hardCut;
            B.push_back(b);
            g = h;
        }
        pending.erase(pending.begin(), pending.begin() + static_cast<std::ptrdiff_t>(g));
    };

    // ---- 4: classify the stretches between groups not yet classified.
    auto posOf = [&](double s, std::size_t& seg, double& f) {
        std::size_t j = static_cast<std::size_t>(
            std::upper_bound(cum.begin(), cum.end(), s) - cum.begin());
        j = j == 0 ? 0 : j - 1;
        if (j >= n)
            j = n - 1;
        while (j + 1 < n && len[j] == 0.0)
            ++j;
        seg = j;
        f = len[j] > 0.0 ? (s - cum[j]) / len[j] : 0.0;
        if (!(f > 0.0))
            f = 0.0;
        if (f > 1.0)
            f = 1.0;
    };
    // Is the position (seg, f) inside an overlap record? The records of a segment are complete
    // and sorted by their start (ovlSorted) before any stretch whose middle lies in that
    // segment is classified, and the middles come in increasing order along the path (the
    // stretches are classified in order, and posOf is monotone). So one index moves forward
    // through the records: those that start at or before the position are passed once, and
    // the largest end among the passed records of the position's segment decides, which is
    // "some record of the segment holds f". O(m + k) over the whole path for m stretches and
    // k records, after a sort of O(k log k) (6.8).
    std::size_t ovlNext = 0;        // the first record not yet passed
    std::size_t ovlSeg = 0;         // the segment of ovlEnd
    double ovlEnd = -1.0;           // the largest end among the passed records of ovlSeg
    std::size_t ovlSorted = 0;      // the records before this one are sorted by segment and start
    auto sortOverlaps = [&]() {
        std::sort(ovl.begin() + static_cast<std::ptrdiff_t>(ovlSorted), ovl.end(),
                  [](const Ovl& x, const Ovl& y) {
                      return x.seg < y.seg || (x.seg == y.seg && (x.fa < y.fa || (x.fa == y.fa && x.fb < y.fb)));
                  });
        ovlSorted = ovl.size();
    };
    double ovlLast = -1.0;          // the position of the previous question, in ovlSeg
    auto overlapAt = [&](std::size_t seg, double f) {
        if (seg < ovlSeg || (seg == ovlSeg && f < ovlLast)) {
            // Cannot happen (the questions come in order); answered by a scan, so that the
            // answer never depends on the order.
            for (std::size_t r = 0; r < ovl.size(); ++r) {
                if (stats)
                    ++stats->overlapVisits;
                if (ovl[r].seg == seg && ovl[r].fa <= f && f <= ovl[r].fb)
                    return true;
            }
            return false;
        }
        ovlLast = f;
        if (seg != ovlSeg) {
            ovlSeg = seg;
            ovlEnd = -1.0;
        }
        while (ovlNext < ovlSorted
               && (ovl[ovlNext].seg < seg || (ovl[ovlNext].seg == seg && ovl[ovlNext].fa <= f))) {
            if (ovl[ovlNext].seg == seg && ovl[ovlNext].fb > ovlEnd)
                ovlEnd = ovl[ovlNext].fb;
            ++ovlNext;
            if (stats)
                ++stats->overlapVisits;
        }
        return ovlEnd >= f;
    };
    auto classify = [&]() {
        for (std::size_t k = side.size(); k + 1 < B.size(); ++k) {
            side.push_back(Side::Outside);
            if (stats)
                ++stats->stretches;
            witnessless.push_back(0);
            if (regionEmpty)
                continue;
            const double sa = B[k].s, sb = B[k + 1].s;
            const double length = sb - sa;
            std::size_t mseg = 0;
            double mf = 0.0;
            posOf(sa + 0.5 * length, mseg, mf);
            if (overlapAt(mseg, mf)) {
                side[k] = Side::Boundary;
                continue;
            }
            bool found = false;
            const int maxLevel = length > 4.0 * eps ? 6 : 1;
            for (int level = 1; level <= maxLevel && !found; ++level) {
                const int den = 1 << level;
                for (int num = 1; num < den && !found; num += 2) {
                    std::size_t seg = 0;
                    double f = 0.0;
                    posOf(sa + length * (static_cast<double>(num) / static_cast<double>(den)), seg, f);
                    const Location loc = locateIn(table, pathPointAt(path, seg, f), eps);
                    if (loc != Location::OnBoundary) {
                        side[k] = loc == Location::Inside ? Side::Inside : Side::Outside;
                        found = true;
                    }
                }
            }
            if (!found && length > 4.0 * eps) {
                // No sample decides. The stretch does not cross the boundary, so any point of
                // it farther than eps from the boundary decides, but the samples need not find
                // one: a path can run at about eps from the boundary (nearer by locate, farther
                // by the kernel) and leave it between two samples. The cover test finds a
                // point farther than 2 eps if there is one.
                const Location loc = cover.run(sa, sb, 2.0 * eps);
                if (loc != Location::OnBoundary) {
                    side[k] = loc == Location::Inside ? Side::Inside : Side::Outside;
                    found = true;
                    if (stats)
                        ++stats->coverWitnesses;
                }
            }
            if (!found) {
                witnessless[k] = 1;
                side[k] = Side::Boundary;
            }
        }
    };

    // The kinds of piece the classified stretches give, as step 4 will settle them: the side of
    // every stretch with a witness or an overlap, and Boundary for a run of witnessless
    // stretches longer than 4 eps or making up the whole path. A shorter run takes the sides
    // of its neighbours, which are counted already.
    std::size_t scan = 0, runStart = 0;
    bool runOpen = false;
    auto scanKinds = [&](bool complete) {
        for (; scan < side.size(); ++scan) {
            if (witnessless[scan]) {
                if (!runOpen) {
                    runOpen = true;
                    runStart = scan;
                }
                if (B[scan + 1].s - B[runStart].s > 4.0 * eps)
                    found.boundary = true;
                continue;
            }
            runOpen = false;
            if (side[scan] == Side::Inside)
                found.inside = true;
            else if (side[scan] == Side::Outside)
                found.outside = true;
            else
                found.boundary = true;
        }
        if (complete && runOpen && runStart == 0)
            found.boundary = true;
    };
    auto known = [&]() {
        unsigned have = 0;
        have |= found.inside ? kKindInside : 0u;
        have |= found.outside ? kKindOutside : 0u;
        have |= found.boundary ? kKindBoundary : 0u;
        return stopWhen != 0 && (have & stopWhen) == stopWhen;
    };

    // ---- 1, 2: cut positions from the kernel, segment by segment.
    pushVertex(0);
    std::vector<Sub> mine;
    std::vector<Box> mineBoxes;
    for (std::size_t i = 0; i < n; ++i) {
        if (stats)
            ++stats->segmentsTaken;
        if (!regionEmpty && len[i] != 0.0) {
            const Seg s = segOf(path, i);
            subPieces(s.a, s.b, s.bulge, o, eps, mine);
            if (stats)
                stats->pathPieces += static_cast<long>(mine.size());
            mineBoxes.clear();
            for (const Sub& A : mine)
                mineBoxes.push_back(subBox(A));
            if (!mine.empty()) {
                Box q = segBounds(s.a, s.b, s.bulge);
                const double big = std::max(std::max(std::fabs(q.xmin), std::fabs(q.xmax)),
                                            std::max(std::fabs(q.ymin), std::fabs(q.ymax)));
                q = BoxTree::grown(q, 2.0 * eps + 0x1p-40 * big);
                auto addCut = [&](double f, bool hardCut) {
                    Brk b;
                    b.seg = i;
                    b.f = f;
                    b.s = f >= 1.0 ? cum[i + 1] : cum[i] + f * len[i];
                    b.hard = hardCut;
                    pushBreak(b);
                };
                table.tree.overlaps(q, [&](std::int32_t item) {
                    const QuerySeg& r = table.seg[static_cast<std::size_t>(item)];
                    if (!r.closed)
                        return;
                    const RegionPieces::Entry& e = region.entry(item);
                    for (std::size_t a = 0; a < mine.size(); ++a) {
                        const Sub& A = mine[a];
                        const ContactPiece pa = pieceOfSegment(A.cv, A.p0, A.p1, A.len, INT32_MAX);
                        region.near(e, mineBoxes[a], 2.0 * eps, [&](const Sub& Bp) {
                            const ContactPiece pb = pieceOfSegment(Bp.cv, Bp.p0, Bp.p1, Bp.len, item);
                            const ContactResult cr = contacts(pa, pb, eps);
                            if (stats) {
                                ++stats->contactCalls;
                                stats->residualFailures += cr.residualFailures;
                            }
                            for (int k = 0; k < cr.count; ++k)
                                addCut(fractionOf(A, cr.c[k].tA), true);
                            for (int k = 0; k < cr.overlaps; ++k) {
                                Ovl ov;
                                ov.seg = i;
                                ov.fa = fractionOf(A, cr.o[k].tA0);
                                ov.fb = fractionOf(A, cr.o[k].tA1);
                                if (ov.fb < ov.fa)
                                    std::swap(ov.fa, ov.fb);
                                ovl.push_back(ov);
                                if (stats)
                                    ++stats->overlapRecords;
                                addCut(ov.fa, true);
                                addCut(ov.fb, true);
                            }
                        });
                    }
                });
            }
        }
        sortOverlaps();                  // the records of segment i are complete
        pushVertex(i + 1);
        if (out == nullptr && stopWhen != 0 && !tiny && i + 1 < n) {
            formGroups(false, cum[i + 1] - weld);
            classify();
            scanKinds(false);
            if (known())
                return found;
        }
    }
    formGroups(true, 0.0);
    if (B.size() < 2 || B.front().s != 0.0 || B.back().s != total)
        return PathSides();          // cannot happen: the ends are vertex breaks of their own
    classify();
    if (out == nullptr) {
        scanKinds(true);
        return found;
    }
    const std::size_t K = B.size() - 1;

    // Runs of witnessless stretches.
    for (std::size_t p = 0; p < K;) {
        if (!witnessless[p]) {
            ++p;
            continue;
        }
        std::size_t q = p;
        while (q + 1 < K && witnessless[q + 1])
            ++q;
        const double runLength = B[q + 1].s - B[p].s;
        if (runLength > 4.0 * eps || (p == 0 && q + 1 == K)) {
            if (stats)
                ++stats->boundaryRuns;
        } else {
            if (stats)
                ++stats->absorbedRuns;
            if (p == 0) {
                for (std::size_t k = p; k <= q; ++k)
                    side[k] = side[q + 1];
                for (std::size_t k = p + 1; k <= q + 1; ++k)
                    B[k].alive = false;
            } else if (q + 1 == K) {
                for (std::size_t k = p; k <= q; ++k)
                    side[k] = side[p - 1];
                for (std::size_t k = p; k <= q; ++k)
                    B[k].alive = false;
            } else {
                const double mid = 0.5 * (B[p].s + B[q + 1].s);
                std::size_t c = p;
                for (std::size_t k = p + 1; k <= q + 1; ++k)
                    if (std::fabs(B[k].s - mid) < std::fabs(B[c].s - mid))
                        c = k;
                for (std::size_t k = p; k <= q; ++k)
                    side[k] = k < c ? side[p - 1] : side[q + 1];
                for (std::size_t k = p; k <= q + 1; ++k)
                    if (k != c)
                        B[k].alive = false;
                B[c].hard = true;
            }
        }
        p = q + 1;
    }

    // ---- 5: join.
    std::size_t start = 0;
    for (std::size_t k = 1; k <= K; ++k) {
        bool cut = k == K;
        if (!cut && B[k].alive) {
            const bool sameSide = side[k - 1] == side[k];
            cut = !sameSide || (B[k].hard && side[k] != Side::Boundary);
        } else if (!cut && side[k - 1] != side[k]) {
            cut = true;              // cannot happen: a removed break joins equal sides
        }
        if (!cut)
            continue;
        ClipSpan sp;
        sp.seg0 = B[start].seg;
        sp.f0 = B[start].f;
        sp.s0 = B[start].s;
        sp.seg1 = B[k].seg;
        sp.f1 = B[k].f;
        sp.s1 = B[k].s;
        sp.side = side[start];
        // The end of a span is stored as the end of its segment, not the start of the next.
        if (sp.f1 == 0.0 && sp.seg1 > sp.seg0) {
            sp.seg1 -= 1;
            sp.f1 = 1.0;
        }
        if (sp.f0 == 1.0 && sp.seg0 + 1 < n && sp.seg0 < sp.seg1) {
            sp.seg0 += 1;
            sp.f0 = 0.0;
        }
        if (sp.side == Side::Inside)
            found.inside = true;
        else if (sp.side == Side::Outside)
            found.outside = true;
        else
            found.boundary = true;
        out->push_back(sp);
        start = k;
    }
    return found;
}

} // namespace

void clipSpans(const SegTable& table, bool regionEmpty, const Path& path,
               const ClipFrame& frame, std::vector<ClipSpan>& out, ClipStats* stats)
{
    clipCore(table, regionEmpty, path, frame, &out, stats, 0u);
}

PathSides pathKinds(const SegTable& table, bool regionEmpty, const Path& path,
                    const ClipFrame& frame, unsigned stopWhen, ClipStats* stats)
{
    return clipCore(table, regionEmpty, path, frame, nullptr, stats, stopWhen);
}

namespace {

// The bulge of the part from..to of the arc s, the fraction frac of its arc length, with from
// and to the stored points of the part (the ends of s or points placed on it by pathPointAt).
// A placed point is on the circle of s to its last place but not at the exact fraction (near
// a full turn sin of the angle is near 0), so a bulge from the fraction
// alone need not fit the chord the part actually has. Where it is well conditioned the bulge
// is taken from that chord c and the radius r of s, so that the part lies on the circle of s:
// with x = c / (2 r) = sin(sigma / 2), sigma the sweep of the part,
//
//   sigma under a quarter turn       tan(sigma / 4) = x / (1 + sqrt(1 - x^2))
//   sigma over three quarters        tan(sigma / 4) = (1 + sqrt(1 - x^2)) / x
//
// (in the second the gap 2 pi - sigma has sin(gap / 2) = x). Between them asin is the
// ill-conditioned one and the fraction gives the bulge to its last places (partBulge). A
// radius beyond the doubles (a subnormal bulge) also takes the fraction: the part of
// such an arc is a line to far below the doubles of its coordinates.
double arcPartBulge(const Seg& s, Point from, Point to, double frac)
{
    const double part = partBulge(s.bulge, frac);
    const double sigma = frac * std::fabs(sweepOfBulge(s.bulge));
    const bool small = sigma < 1.5707963267948966;
    const bool nearFull = sigma > 4.71238898038469;
    if (!small && !nearFull)
        return part;
    const double r = arcRadius(s.a, s.b, s.bulge);
    if (!std::isfinite(r))
        return part;
    const double x = 0.5 * (dist(from, to) / r);
    if (!(x > 0.0) || !(x < 1.0))
        return part;
    const double w = 1.0 + std::sqrt((1.0 - x) * (1.0 + x));
    const double b = small ? x / w : w / x;
    return s.bulge > 0.0 ? b : -b;
}

} // namespace

Path spanPath(const Path& path, const ClipSpan& span)
{
    Path out;
    out.closed = false;
    const std::size_t n = segCount(path);
    for (std::size_t j = span.seg0; j <= span.seg1 && j < n; ++j) {
        const Seg s = segOf(path, j);
        const double fa = j == span.seg0 ? span.f0 : 0.0;
        const double fb = j == span.seg1 ? span.f1 : 1.0;
        if (same(s.a, s.b) || !(fb > fa))
            continue;
        camclip::Vertex vx = path.v[j];
        if (fa > 0.0)
            vx.p = pathPointAt(path, j, fa);
        if ((fa == 0.0 && fb == 1.0) || vx.bulge == 0.0) {
            out.v.push_back(vx);
            continue;
        }
        // A part of an arc. Its end is stored by the next vertex (or the last point below) as
        // pathPointAt of the same position, bit for bit.
        const Point to = fb < 1.0 ? pathPointAt(path, j, fb) : s.b;
        const double frac = fb - fa;
        if (frac * std::fabs(sweepOfBulge(s.bulge)) > 3.141592653589793) {
            // A part over half a turn is stored as its two halves, split at the point of the
            // source arc at the middle fraction. One arc between two stored points a small
            // chord c apart cannot follow its circle: the rounding u of a placed end turns the
            // circle of the part by u / c and moves its far side by up to 2 r u / c, however
            // the bulge is chosen; for a part near a full turn that is many eps. Each
            // half spans at most half a turn between points at least r sqrt 2 apart, so the
            // same rounding moves it by at most about u.
            const double fm = 0.5 * fa + 0.5 * fb;
            const Point mid = pathPointAt(path, j, fm);
            if (fm > fa && fm < fb && !same(vx.p, mid) && !same(mid, to)) {
                vx.bulge = arcPartBulge(s, vx.p, mid, fm - fa);
                out.v.push_back(vx);
                camclip::Vertex second = path.v[j];
                second.p = mid;
                second.bulge = arcPartBulge(s, mid, to, fb - fm);
                out.v.push_back(second);
                continue;
            }
        }
        vx.bulge = arcPartBulge(s, vx.p, to, frac);
        out.v.push_back(vx);
    }
    if (out.v.empty())
        return out;
    camclip::Vertex last;
    last.p = pathPointAt(path, span.seg1, span.f1);
    last.tag = path.v[span.seg1].tag;
    out.v.push_back(last);
    return out;
}

std::vector<ClipPiece> clipWithTable(const SegTable& table, bool regionEmpty, const Box& regionBox,
                                     const Paths& paths, const Options& opt)
{
    // Each path is clipped in the frame of its own box joined with the region's, so that its
    // pieces do not depend on the other paths of the call: they are those of clipOpen of the
    // path alone, and sides() of the path reports their kinds exactly.
    std::vector<ClipPiece> out;
    std::vector<ClipSpan> spans;
    for (std::size_t i = 0; i < paths.size(); ++i) {
        if (!inDomain(paths[i])) continue;       // outside the input domain: no piece (options.h)
        const ClipFrame frame = clipFrame(regionBox, paths[i], opt);
        clipSpans(table, regionEmpty, paths[i], frame, spans);
        for (const ClipSpan& sp : spans) {
            ClipPiece piece;
            piece.path = spanPath(paths[i], sp);
            piece.side = sp.side;
            piece.source = static_cast<int>(i);
            piece.s0 = sp.s0;
            piece.s1 = sp.s1;
            out.push_back(std::move(piece));
        }
    }
    return out;
}

PathSides sidesWithTable(const SegTable& table, bool regionEmpty, const Box& regionBox,
                         const Path& path, const Options& opt, unsigned stopWhen)
{
    const ClipFrame frame = clipFrame(regionBox, path, opt);
    return pathKinds(table, regionEmpty, path, frame, stopWhen);
}

} // namespace detail

std::vector<ClipPiece> clipOpen(const Paths& paths, const Region& region, const Options& opt)
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    if (!inDomain(region) || !inDomain(opt)) return std::vector<ClipPiece>();
    detail::SegTable table;
    const Paths loops = region.paths();
    table.build(loops);
    return detail::clipWithTable(table, region.empty(), region.bounds(), paths, opt);
}

Paths clipInside(const Paths& paths, const Region& region, const Options& opt)
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    Paths out;
    for (ClipPiece& p : clipOpen(paths, region, opt))
        if (p.side != Side::Outside)
            out.push_back(std::move(p.path));
    return out;
}

Paths clipOutside(const Paths& paths, const Region& region, const Options& opt)
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    Paths out;
    for (ClipPiece& p : clipOpen(paths, region, opt))
        if (p.side == Side::Outside)
            out.push_back(std::move(p.path));
    return out;
}

std::vector<ClipPiece> Locator::clipOpen(const Paths& paths) const
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    if (m_impl == nullptr || !m_impl->isRegion || m_impl->refused)
        return std::vector<ClipPiece>();
    return detail::clipWithTable(m_impl->table, m_impl->region.empty(), m_impl->region.bounds(),
                                 paths, Options());
}

} // namespace camclip
