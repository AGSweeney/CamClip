// CamClip v1. SPDX-License-Identifier: MIT
//
// Trim and extend of the strokes of a sketch (camclip/experimental/sketch.h). Both find where strokes meet with the
// contact kernel (kernel/contacts.h) on the pieces that clip takes (segmentPieces: arcs of at most half a turn, arcs
// above the radius cap as chords, in the local frame of clipFrame), so that a cut or a new end is a point of that
// kernel: within eps / 8 of both curves at a crossing, an end point itself at an end contact, and the ends of an
// overlap.
//
// Positions along a stroke are arc lengths from its start, as pointAt and splitAt take them: the arc length of the
// segments before, plus the fraction of the segment that the piece covers there times the segment's length.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

#include "camclip/experimental/sketch.h"
#include "camclip/measure.h"
#include "camclip/query.h"
#include "clip/clipcore.h"
#include "core/fpenv.h"
#include "geom/arcmath.h"
#include "geom/curve.h"
#include "kernel/contacts.h"

namespace camclip {
namespace experimental {
namespace {

constexpr double kTwoPi = 6.283185307179586476925286766559;

struct Piece {
    detail::SegmentPiece sp;
    std::size_t  path = 0, seg = 0;
    std::int32_t v0 = -1, v1 = -1;
    Box          box;               // of its segment, stored coordinates, grown by eps
};

std::size_t segCount(const Path& p) { return p.v.size() < 2 ? 0 : (p.closed ? p.v.size() : p.v.size() - 1); }

Path segmentPath(const Path& p, std::size_t k)
{
    Path s;
    s.v.push_back(p.v[k]);
    Vertex e = p.v[(k + 1) % p.v.size()];
    e.bulge = 0.0;
    s.v.push_back(e);
    return s;
}

Box grown(Box b, double d)
{
    b.xmin -= d;
    b.ymin -= d;
    b.xmax += d;
    b.ymax += d;
    return b;
}

bool meet(const Box& a, const Box& b)
{
    return a.xmin <= b.xmax && b.xmin <= a.xmax && a.ymin <= b.ymax && b.ymin <= a.ymax;
}

// Every piece of every stroke, with vertex ids that make the shared ends of consecutive segments known to the kernel.
struct Pieces {
    double eps = 0.0;
    Point  origin;
    std::vector<Piece> all;
    std::vector<std::vector<double>> start;   // per path: the arc length at the start of each segment, and the total
    std::int32_t nextId = 0;
};

void buildPieces(const Paths& sketch, const SketchOptions& opt, Pieces& P)
{
    Options o;
    o.eps = opt.eps;
    const detail::ClipFrame f = detail::clipFrame(Box(), sketch, o);
    P.eps = f.eps;
    P.origin = f.origin;
    std::vector<std::int32_t> base(sketch.size() + 1, 0);
    for (std::size_t i = 0; i < sketch.size(); ++i)
        base[i + 1] = base[i] + static_cast<std::int32_t>(sketch[i].v.size());
    P.nextId = base[sketch.size()];
    P.start.assign(sketch.size(), {});
    std::vector<detail::SegmentPiece> sp;
    for (std::size_t i = 0; i < sketch.size(); ++i) {
        const Path& p = sketch[i];
        const std::size_t n = segCount(p);
        double at = 0.0;
        P.start[i].push_back(0.0);
        for (std::size_t k = 0; k < n; ++k) {
            const Path s = segmentPath(p, k);
            at += length(s);
            P.start[i].push_back(at);
            const Point a = p.v[k].p, b = p.v[(k + 1) % p.v.size()].p;
            detail::segmentPieces(a, b, p.v[k].bulge, P.origin, P.eps, sp);
            const Box box = grown(bounds(s), 2 * P.eps);
            for (std::size_t j = 0; j < sp.size(); ++j) {
                Piece q;
                q.sp = sp[j];
                q.path = i;
                q.seg = k;
                q.v0 = j == 0 ? base[i] + static_cast<std::int32_t>(k) : P.nextId - 1;
                q.v1 = j + 1 == sp.size() ? base[i] + static_cast<std::int32_t>((k + 1) % p.v.size()) : P.nextId++;
                q.box = box;
                P.all.push_back(q);
            }
        }
    }
}

detail::ContactPiece contactPiece(const Piece& q, std::int32_t id)
{
    detail::ContactPiece c;
    c.curves = &q.sp.cv;
    c.curve = 0;
    c.p0 = q.sp.p0;
    c.p1 = q.sp.p1;
    c.s0 = 0.0;
    c.s1 = q.sp.len;
    c.v0 = q.v0;
    c.v1 = q.v1;
    c.id = id;
    return c;
}

// The arc length along its stroke of the parameter t of piece q.
double along(const Pieces& P, const Piece& q, double t)
{
    double u = q.sp.len > 0.0 ? t / q.sp.len : 0.0;
    u = std::min(1.0, std::max(0.0, u));
    const double frac = u == 0.0 ? q.sp.fa : u == 1.0 ? q.sp.fb : q.sp.fa + (q.sp.fb - q.sp.fa) * u;
    const std::vector<double>& st = P.start[q.path];
    return st[q.seg] + frac * (st[q.seg + 1] - st[q.seg]);
}

// Where the stroke i is cut: every contact of its pieces with the pieces of the other strokes and with its own pieces of
// other segments (the shared ends of consecutive segments excluded), as arc lengths, in order, those within eps merged.
std::vector<double> cutsOf(const Pieces& P, std::size_t i)
{
    std::vector<double> cuts;
    for (std::size_t a = 0; a < P.all.size(); ++a) {
        const Piece& A = P.all[a];
        if (A.path != i)
            continue;
        const detail::ContactPiece ca = contactPiece(A, static_cast<std::int32_t>(a));
        for (std::size_t b = 0; b < P.all.size(); ++b) {
            const Piece& B = P.all[b];
            if ((B.path == i && B.seg == A.seg) || !meet(A.box, B.box))
                continue;
            const detail::ContactResult r = detail::contacts(ca, contactPiece(B, static_cast<std::int32_t>(b)), P.eps);
            for (int k = 0; k < r.count; ++k)
                cuts.push_back(along(P, A, r.c[k].tA));
            for (int k = 0; k < r.overlaps; ++k) {
                cuts.push_back(along(P, A, r.o[k].tA0));
                cuts.push_back(along(P, A, r.o[k].tA1));
            }
        }
    }
    std::sort(cuts.begin(), cuts.end());
    std::vector<double> merged;
    for (const double c : cuts)
        if (merged.empty() || c - merged.back() > P.eps)
            merged.push_back(c);
    return merged;
}

bool finitePoint(Point p) { return std::isfinite(p.x) && std::isfinite(p.y); }

// The part of the open path from arc length s0 to s1 (0 <= s0 < s1 <= its length).
Path partOf(const Path& p, double s0, double s1)
{
    Path q = p;
    if (s1 < length(q)) {
        const std::vector<Path> two = splitAt(q, s1);
        q = two[0];
    }
    if (s0 > 0.0) {
        const std::vector<Path> two = splitAt(q, s0);
        q = two[1];
    }
    return q;
}

// How far (an angle up to phi) the circle of centre c and radius r turns from b, in the direction dir (+1 counter-
// clockwise), before it first leaves the box: beyond that it meets nothing of the sketch until it comes back in, and an
// arc is not grown round the outside of the drawing. The circle crosses each side of the box at most twice; between
// two crossings it is inside or outside throughout, decided at the middle.
double turnInBox(Point c, double r, Point b, double dir, double phi, const Box& box)
{
    const double a0 = std::atan2(b.y - c.y, b.x - c.x);
    std::vector<double> t{0.0, phi};
    auto add = [&](double alpha) {
        double th = dir * (alpha - a0);
        th = std::fmod(th, kTwoPi);
        if (th < 0.0)
            th += kTwoPi;
        if (th > 0.0 && th < phi)
            t.push_back(th);
    };
    for (const double x : {box.xmin, box.xmax}) {
        const double v = (x - c.x) / r;
        if (v > -1.0 && v < 1.0) {
            add(std::acos(v));
            add(-std::acos(v));
        }
    }
    for (const double y : {box.ymin, box.ymax}) {
        const double v = (y - c.y) / r;
        if (v > -1.0 && v < 1.0) {
            add(std::asin(v));
            add(kTwoPi / 2 - std::asin(v));
        }
    }
    std::sort(t.begin(), t.end());
    for (std::size_t k = 0; k + 1 < t.size(); ++k) {
        const double m = a0 + dir * 0.5 * (t[k] + t[k + 1]);
        const Point p{c.x + r * std::cos(m), c.y + r * std::sin(m)};
        if (!(p.x >= box.xmin && p.x <= box.xmax && p.y >= box.ymin && p.y <= box.ymax))
            return t[k];
    }
    return phi;
}

} // namespace

SketchEdit trimStroke(const Paths& sketch, Point pick, const SketchOptions& opt)
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    SketchEdit out;
    out.sketch = sketch;
    if (!finitePoint(pick) || !(opt.eps == 0.0 || (opt.eps >= std::ldexp(1.0, -250) && opt.eps <= std::ldexp(1.0, 250)))) {
        out.status = Status::InvalidInput;
        return out;
    }
    if (sketch.empty())
        return out;
    const Nearest n = Locator(sketch).nearest(pick);
    if (n.path < 0)
        return out;
    const std::size_t i = static_cast<std::size_t>(n.path);
    const Path& p = sketch[i];
    Pieces P;
    buildPieces(sketch, opt, P);
    const double total = P.start[i].back();
    const double at = P.start[i][static_cast<std::size_t>(n.seg)] +
                      n.t * (P.start[i][static_cast<std::size_t>(n.seg) + 1] - P.start[i][static_cast<std::size_t>(n.seg)]);
    const std::vector<double> cuts = cutsOf(P, i);
    Paths parts;
    if (!p.closed) {
        double left = 0.0, right = total;
        for (const double c : cuts) {
            if (c < at && c > left)
                left = c;
            if (c > at && c < right)
                right = c;
        }
        if (left > P.eps)
            parts.push_back(partOf(p, 0.0, left));
        if (total - right > P.eps)
            parts.push_back(partOf(p, right, total));
    } else if (cuts.size() >= 2) {
        // The stretch between the cuts on either side of the pick, round the loop; the rest from the right cut on.
        double left = -1.0, right = -1.0;
        for (const double c : cuts) {
            if (c < at)
                left = c;
            if (c > at && right < 0.0)
                right = c;
        }
        if (left < 0.0)
            left = cuts.back();
        if (right < 0.0)
            right = cuts.front();
        const double d = right <= left ? left - right : left + total - right;
        if (d > P.eps) {
            const Path opened = splitAt(p, right)[1];
            parts.push_back(partOf(opened, 0.0, std::min(d, length(opened))));
        }
    }
    out.sketch.erase(out.sketch.begin() + static_cast<std::ptrdiff_t>(i));
    out.sketch.insert(out.sketch.begin() + static_cast<std::ptrdiff_t>(i), parts.begin(), parts.end());
    out.done = true;
    out.path = static_cast<int>(i);
    out.point = n.point;
    out.eps = P.eps;
    return out;
}

SketchEdit extendStroke(const Paths& sketch, Point pick, double maxLength, const SketchOptions& opt)
{
    const detail::ExtendedPrecision precision;
    SketchEdit out;
    out.sketch = sketch;
    if (!finitePoint(pick) || !(maxLength >= 0.0 && maxLength <= std::ldexp(1.0, 250)) ||
        !(opt.eps == 0.0 || (opt.eps >= std::ldexp(1.0, -250) && opt.eps <= std::ldexp(1.0, 250)))) {
        out.status = Status::InvalidInput;
        return out;
    }
    if (sketch.empty())
        return out;
    const Nearest n = Locator(sketch).nearest(pick);
    if (n.path < 0)
        return out;
    const std::size_t i = static_cast<std::size_t>(n.path);
    const Path& p = sketch[i];
    if (p.closed || p.v.size() < 2)
        return out;
    Pieces P;
    buildPieces(sketch, opt, P);
    const double total = P.start[i].back();
    const double at = P.start[i][static_cast<std::size_t>(n.seg)] +
                      n.t * (P.start[i][static_cast<std::size_t>(n.seg) + 1] - P.start[i][static_cast<std::size_t>(n.seg)]);
    const bool atEnd = at >= 0.5 * total;
    const std::size_t nv = p.v.size();
    // The end segment, taken towards the end that grows: from a to b with bulge.
    const Point a = atEnd ? p.v[nv - 2].p : p.v[1].p;
    const Point b = atEnd ? p.v[nv - 1].p : p.v[0].p;
    const double bulge = atEnd ? p.v[nv - 2].bulge : -p.v[0].bulge;
    if (a.x == b.x && a.y == b.y)
        return out;
    const Box all = bounds(sketch);
    const double span = std::hypot(all.xmax - all.xmin, all.ymax - all.ymin);
    const double reach = maxLength > 0.0 ? maxLength : 2.0 * span + 1.0;
    Point e;
    double extBulge = 0.0, radius = 0.0, sweep = 0.0;
    Point centre;
    if (bulge == 0.0) {
        const double L = std::hypot(b.x - a.x, b.y - a.y);
        e = Point{b.x + (b.x - a.x) / L * reach, b.y + (b.y - a.y) / L * reach};
    } else {
        detail::arcCentre(a, b, bulge, centre, radius);
        sweep = 4.0 * std::atan(bulge);
        // Short of a full turn by more than the eps, counting every segment next to the end that is on the same circle
        // in the same direction (an arc given in pieces): an arc alone does not come back to its own start.
        double turned = std::fabs(sweep);
        for (std::size_t k = 1; k + 1 < nv; ++k) {
            const std::size_t seg = atEnd ? nv - 2 - k : k;     // the next segment inward
            const Point sa = p.v[seg].p, sb = p.v[seg + 1].p;
            const double sbu = p.v[seg].bulge;
            const double grow = atEnd ? sbu : -sbu;            // its bulge in the direction of growth
            if (sbu == 0.0 || (grow > 0.0) != (bulge > 0.0) || (sa.x == sb.x && sa.y == sb.y))
                break;
            Point sc;
            double sr = 0.0;
            detail::arcCentre(sa, sb, sbu, sc, sr);
            if (!(std::hypot(sc.x - centre.x, sc.y - centre.y) + std::fabs(sr - radius) <= 4.0 * P.eps))
                break;
            turned += std::fabs(4.0 * std::atan(sbu));
        }
        double phi = kTwoPi - turned - std::max(1e-9, 4.0 * P.eps / radius);
        if (maxLength > 0.0)
            phi = std::min(phi, maxLength / radius);
        phi = std::min(phi, turnInBox(centre, radius, b, sweep > 0 ? 1.0 : -1.0, phi, grown(all, 2 * P.eps)));
        if (!(phi > 0.0))
            return out;
        const double s = sweep > 0 ? phi : -phi;
        const double cs = std::cos(s), sn = std::sin(s);
        const Point r{b.x - centre.x, b.y - centre.y};
        e = Point{centre.x + cs * r.x - sn * r.y, centre.y + sn * r.x + cs * r.y};
        extBulge = std::tan(s / 4.0);
    }
    // The pieces of the extension; its first end shares the id of the stroke's end, so the stroke's own end segment
    // meeting it there is known.
    const std::int32_t endId = [&]() {
        std::int32_t base = 0;
        for (std::size_t k = 0; k < i; ++k)
            base += static_cast<std::int32_t>(sketch[k].v.size());
        return base + static_cast<std::int32_t>(atEnd ? nv - 1 : 0);
    }();
    std::vector<detail::SegmentPiece> ext;
    detail::segmentPieces(b, e, extBulge, P.origin, P.eps, ext);
    double best = -1.0;
    Point hit;
    double offset = 0.0;
    std::int32_t id = P.nextId;
    for (std::size_t j = 0; j < ext.size(); ++j) {
        Piece X;
        X.sp = ext[j];
        X.v0 = j == 0 ? endId : id - 1;
        X.v1 = id++;
        const detail::ContactPiece cx = contactPiece(X, -1);
        Path xs;
        xs.v.push_back(Vertex{Point{X.sp.p0.x + P.origin.x, X.sp.p0.y + P.origin.y}, 0.0, Tag()});
        xs.v.push_back(Vertex{Point{X.sp.p1.x + P.origin.x, X.sp.p1.y + P.origin.y}, 0.0, Tag()});
        Box xb = bounds(xs);
        if (bulge != 0.0)
            xb = Box{centre.x - radius, centre.y - radius, centre.x + radius, centre.y + radius};
        xb = grown(xb, 2 * P.eps);
        for (std::size_t q = 0; q < P.all.size(); ++q) {
            const Piece& B = P.all[q];
            if (!meet(xb, B.box))
                continue;
            const detail::ContactResult r = detail::contacts(cx, contactPiece(B, static_cast<std::int32_t>(q)), P.eps);
            auto consider = [&](double t, Point at) {
                const double s = offset + t;
                if (s > P.eps && (best < 0.0 || s < best)) {
                    best = s;
                    hit = at;
                }
            };
            for (int k = 0; k < r.count; ++k)
                consider(r.c[k].tA, r.c[k].p);
            for (int k = 0; k < r.overlaps; ++k) {
                const double t = std::min(r.o[k].tA0, r.o[k].tA1);
                consider(t, detail::pointAtParam(X.sp.cv, t));
            }
        }
        if (best >= 0.0)
            break;                       // the pieces are in order along the extension
        offset += X.sp.len;
    }
    if (best < 0.0)
        return out;
    const Point q{hit.x + P.origin.x, hit.y + P.origin.y};
    Path np = p;
    if (bulge == 0.0) {
        (atEnd ? np.v[nv - 1] : np.v[0]).p = q;
    } else {
        const double grow = best / radius;
        const double total2 = sweep + (sweep > 0 ? grow : -grow);
        const double nb = std::tan(total2 / 4.0);
        if (atEnd) {
            np.v[nv - 1].p = q;
            np.v[nv - 2].bulge = nb;
        } else {
            np.v[0].p = q;
            np.v[0].bulge = -nb;
        }
    }
    out.sketch[i] = np;
    out.done = true;
    out.path = static_cast<int>(i);
    out.point = q;
    out.eps = P.eps;
    return out;
}

} // namespace experimental
} // namespace camclip
