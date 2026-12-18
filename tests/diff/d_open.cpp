// CamClip v1. SPDX-License-Identifier: MIT
//
// Differential test of offsetOpen against Clipper2 2.0.1 InflatePaths (EndType::Round for open
// paths, EndType::Joined for bands, bracketed as a grow).
// Each path is flattened at chord tolerance e (chords with their ends on the
// arc, so every point of the path is within e of the flattening and the reverse). Since
// band(F, x) lies inside band(P, x + e) and band(P, x) inside band(F, x + e), Clipper2's round
// joins and ends fall short of the circle by at most its arc tolerance a, and offsetOpen lies
// within [w, w + 6 eps] of the paths (G4, G5):
//
//   C2 inflate(F, w - e - 2g)  <=  offsetOpen(P, w)  <=  C2 inflate(F, w + 6 eps + e + a + 2g).
//
// With miter joins (polylines, family F3) the corner tips scale with the distance, so the outer
// bound takes 6 eps times the miter limit; the ends stay round on both sides.
//
//   DOP1 membership: random points in the grown box and points 4 (e + g) beside the middle of
//        every result segment: inside the inner bound implies inside the result, which implies
//        inside the outer bound.
//   DOP2 area: area(inner) - slack <= area(result) <= area(outer) + slack, slack = 2 g times the
//        perimeters of the result and of the flattening.
//   DOP3 status Ok and attempt 0 on every case.
//
// Families: F0 random open paths that cross themselves, lines and arcs; F1 bands of random loops
// (star loops with arcs and crossing loops); F2 lathe profiles and several paths together; F3
// polylines with miter joins (limit 2 to 6) and round ends, on Clipper2's grid. Sizes 1 to 200, w
// log-uniform from 1e-3 to the size.
//
// Arguments: seed, cases per family; or "replay FILE" to run again the cases a failure printed.

#include <algorithm>
#include <cstdlib>
#include <cmath>
#include <cstdio>
#include <cstdint>
#include <cstring>
#include <string>
#include <vector>

#include "../unit/offset_oracle.h"
#include "../unit/openoffset_oracle.h"
#include "camclip/measure.h"
#include "camclip/openoffset.h"
#include "camclip/polyline.h"
#include "check.h"
#include "clipper_oracle.h"
#include "gen.h"
#include "oracle.h"

using namespace camclip;
using namespace camclip::test;
using offsetcheck::mkpt;

namespace {

long g_cases = 0, g_points = 0;

Ring flattenPath(const Path& p, double e)
{
    Ring r;
    const std::size_t n = p.v.size();
    const std::size_t segs = refSegmentCount(p);
    for (std::size_t i = 0; i < segs; ++i) {
        const camclip::Vertex& v = p.v[i];
        if (v.bulge == 0.0) {
            r.push_back(v.p);
            continue;
        }
        Path seg;
        seg.closed = false;
        seg.v.push_back(v);
        camclip::Vertex w = p.v[(i + 1) % n];
        w.bulge = 0.0;
        seg.v.push_back(w);
        const std::vector<Point> pts = flatten(seg, e, ChordSide::Inside);
        for (std::size_t k = 0; k + 1 < pts.size(); ++k)
            r.push_back(pts[k]);
    }
    if (!p.closed)
        r.push_back(p.v.back().p);
    return r;
}

bool insideRings(const Rings& rs, Point q)
{
    int w = 0;
    for (const Ring& r : rs) {
        const std::size_t n = r.size();
        for (std::size_t i = 0; i < n; ++i) {
            const Point a = r[i], b = r[(i + 1) % n];
            if ((a.y <= q.y) != (b.y <= q.y)) {
                const long double t = (static_cast<long double>(q.y) - a.y) / (static_cast<long double>(b.y) - a.y);
                const long double x = a.x + t * (static_cast<long double>(b.x) - a.x);
                if (x > q.x)
                    w += b.y > a.y ? 1 : -1;
            }
        }
    }
    return w != 0;
}

double ringsLength(const Rings& rs, bool closed)
{
    double s = 0.0;
    for (const Ring& r : rs)
        for (std::size_t i = 0; i + (closed ? 0 : 1) < r.size(); ++i) {
            const Point a = r[i], b = r[(i + 1) % r.size()];
            s += std::hypot(b.x - a.x, b.y - a.y);
        }
    return s;
}

// Clipper2's inflate of open rings and closed ones (bands) together, as one union.
Rings c2Band(const Rings& open, const Rings& closed, double delta, C2Join join, double ml, int precision, double a)
{
    Rings all;
    if (!open.empty()) {
        const Rings o = c2Inflate(open, delta, join, C2End::Round, ml, precision, a);
        all.insert(all.end(), o.begin(), o.end());
    }
    if (!closed.empty()) {
        const Rings c = c2Inflate(closed, delta, join, C2End::Joined, ml, precision, a);
        all.insert(all.end(), c.begin(), c.end());
    }
    return c2Union(all, C2Fill::NonZero, precision);
}

void runCase(const Paths& P, double w, JoinType join, double miterLimit, const std::string& name, double e, double gr,
             int precision, Rng& rng)
{
    ++g_cases;
    OffsetOptions o;
    o.check = OffsetCheck::Exact;
    o.join = join;
    o.miterLimit = miterLimit;
    Report rep;
    const Region O = offsetOpen(P, w, o, &rep);
    const bool clean = rep.status == Status::Ok && rep.attempt == 0;
    CHECK_MSG(clean, name + ": status or attempt");
    GUARANTEE("DOP3 offsetOpen not Ok at attempt 0", clean ? 0.0 : 1.0, 0.0);
    const double eps = rep.eps;
    Rings open, closed;
    for (const Path& p : P)
        (p.closed ? closed : open).push_back(flattenPath(p, e));
    const double a = std::max(1e-4, w * 1e-4);
    const C2Join cj = join == JoinType::Miter ? C2Join::Miter : join == JoinType::Square ? C2Join::Square : C2Join::Round;
    const double tipFactor = join == JoinType::Round ? 1.0 : miterLimit;
    const Rings inner = c2Band(open, closed, w - e - 2 * gr, cj, miterLimit, precision, a);
    const Rings outer = c2Band(open, closed, w + 6 * eps * tipFactor + e + a + 2 * gr, cj, miterLimit, precision, a);
    const Paths res = O.paths();
    // DOP2.
    const double L = offsetcheck::perimeter(O) + ringsLength(open, false) + ringsLength(closed, true);
    const double slack = L * 2 * gr;
    const double area = O.area(), ai = c2Area(inner), ao = c2Area(outer);
    CHECK_MSG(area >= ai - slack && area <= ao + slack, name + ": area outside the bracket");
    const double scale = std::max(1.0, std::fabs(ao));
    GUARANTEE("DOP2 area below the inner bound, relative", (ai - slack - area) / scale, 0.0);
    GUARANTEE("DOP2 area above the outer bound, relative", (area - ao - slack) / scale, 0.0);
    // DOP1.
    const Box b = O.bounds();
    std::vector<Point> qs;
    for (int k = 0; k < 200; ++k)
        qs.push_back(mkpt(rng.uniform(b.xmin - 1, b.xmax + 1), rng.uniform(b.ymin - 1, b.ymax + 1)));
    const double h = 4 * (e + gr);
    for (const Path& p : res)
        for (std::size_t i = 0; i < refSegmentCount(p); ++i) {
            const Point m = refPointOn(p, i, 0.5), m1 = refPointOn(p, i, 0.49), m2 = refPointOn(p, i, 0.51);
            const double tx = m2.x - m1.x, ty = m2.y - m1.y, tl = std::hypot(tx, ty);
            if (!(tl > 0))
                continue;
            qs.push_back(mkpt(m.x - h * ty / tl, m.y + h * tx / tl));
            qs.push_back(mkpt(m.x + h * ty / tl, m.y - h * tx / tl));
        }
    long wrong = 0;
    for (const Point q : qs) {
        const bool inR = refWinding(res, q) != 0;
        const bool bad = (insideRings(inner, q) && !inR) || (inR && !insideRings(outer, q));
        if (insideRings(inner, q) && !inR)
            ++wrong;
        if (inR && !insideRings(outer, q))
            ++wrong;
        if (bad && std::getenv("DOPEN_DEBUG") && wrong < 4) {
            const offsetcheck::SourceDistance sdd(P);
            std::printf("  %s q (%.9g, %.9g) inR %d inner %d outer %d dist %.9g w %.9g\n", name.c_str(), q.x, q.y,
                        static_cast<int>(inR), static_cast<int>(insideRings(inner, q)),
                        static_cast<int>(insideRings(outer, q)), static_cast<double>(sdd.exact(q)), w);
            if (wrong == 1)
                for (const Path& p : P)
                    for (const camclip::Vertex& v : p.v)
                        std::printf("    v (%.9g, %.9g) b %g\n", v.p.x, v.p.y, v.bulge);
        }
        ++g_points;
    }
    if (wrong > 0) {
        // The case, exactly (its width comes from exp and log, its paths partly from sin and cos:
        // another platform may draw another case under the same name).
        std::printf("%s failed; width %.17g, join %d, miter limit %.17g; its paths (x, y, bulge):\n", name.c_str(), w,
                    static_cast<int>(join), miterLimit);
        for (const Path& p : P) {
            std::printf("  path: %s, %zu vertices\n", p.closed ? "closed" : "open", p.v.size());
            for (const camclip::Vertex& v : p.v)
                std::printf("    %.17g %.17g %.17g\n", v.p.x, v.p.y, v.bulge);
        }
        for (const Point q : qs) {
            const bool inR = refWinding(res, q) != 0;
            if (insideRings(inner, q) && !inR)
                std::printf("  point (%.17g, %.17g): inside the inner band, not in the result\n", q.x, q.y);
            if (inR && !insideRings(outer, q))
                std::printf("  point (%.17g, %.17g): in the result, outside the outer band\n", q.x, q.y);
        }
    }
    CHECK_MSG(wrong == 0, name + ": " + std::to_string(wrong) + " points outside the bracket");
    GUARANTEE("DOP1 points outside the bracket", static_cast<double>(wrong), 0.0);
}

// p with its vertices rounded to Clipper2's grid g (Clipper2 rounds its input so: on the grid, both
// libraries offset the same paths).
Path onGrid(Path p, double g)
{
    for (camclip::Vertex& v : p.v)
        v.p = mkpt(std::nearbyint(v.p.x / g) * g, std::nearbyint(v.p.y / g) * g);
    return p;
}

// A case as runCase prints it when it fails: the name line, the paths and the points.
struct Dumped {
    std::string name;
    double w = 0.0, ml = 2.0;
    JoinType join = JoinType::Round;
    Paths P;
    std::vector<Point> points;
};

std::vector<Dumped> readDumps(const char* file)
{
    std::vector<Dumped> cases;
    std::FILE* f = std::fopen(file, "r");
    if (!f) {
        std::printf("cannot open %s\n", file);
        std::exit(2);
    }
    char buf[512];
    while (std::fgets(buf, sizeof buf, f)) {
        const std::string line(buf);
        double x = 0, y = 0, b = 0;
        int j = 0;
        if (line.find(" failed; width ") != std::string::npos) {
            Dumped d;
            d.name = line.substr(0, line.find(" failed; width "));
            std::sscanf(line.c_str() + line.find("width ") + 6, "%lf", &d.w);
            std::sscanf(line.c_str() + line.find("join ") + 5, "%d", &j);
            std::sscanf(line.c_str() + line.find("limit ") + 6, "%lf", &d.ml);
            d.join = static_cast<JoinType>(j);
            cases.push_back(d);
        } else if (cases.empty()) {
            continue;
        } else if (line.find("path: ") != std::string::npos) {
            Path p;
            p.closed = line.find("closed") != std::string::npos;
            cases.back().P.push_back(p);
        } else if (line.find("point (") != std::string::npos) {
            std::sscanf(line.c_str() + line.find('(') + 1, "%lf, %lf", &x, &y);
            cases.back().points.push_back(mkpt(x, y));
        } else if (!cases.back().P.empty() && std::sscanf(buf, "%lf %lf %lf", &x, &y, &b) == 3) {
            camclip::Vertex v;
            v.p = mkpt(x, y);
            v.bulge = b;
            cases.back().P.back().v.push_back(v);
        }
    }
    std::fclose(f);
    return cases;
}

std::uint64_t fnv(std::uint64_t h, double x)
{
    std::uint64_t u = 0;
    std::memcpy(&u, &x, sizeof u);
    for (int k = 0; k < 8; ++k)
        h = (h ^ ((u >> (8 * k)) & 0xff)) * 1099511628211ull;
    return h;
}

// For a point q and the polylines of P: on each segment whose offset line passes within 1e-6
// (relative to max(1, w)) of q: t, where q projects on the segment (0 to 1 over it), and
// |distance from the line| - w in Real (positive: outside the exact offset line of the segment,
// extended).
void lineMargins(const Paths& P, Point q, double w)
{
    for (std::size_t pi = 0; pi < P.size(); ++pi)
        for (std::size_t i = 0; i + 1 < P[pi].v.size(); ++i) {
            const Point a = P[pi].v[i].p, b = P[pi].v[i + 1].p;
            const Real dx = Real(b.x) - Real(a.x), dy = Real(b.y) - Real(a.y);
            const Real qx = Real(q.x) - Real(a.x), qy = Real(q.y) - Real(a.y);
            const Real l2 = dx * dx + dy * dy;
            const Real t = (qx * dx + qy * dy) / l2;
            const Real d = (dx * qy - dy * qx) / sqrt(l2);
            const Real m = fabs(d) - Real(w);
            if (static_cast<double>(fabs(m)) < 1e-6 * std::max(1.0, w))
                std::printf("      segment %zu-%zu: t %.6f, side %+d, |d| - w = %.6e\n", i, i + 1,
                            static_cast<double>(t), d > Real(0) ? 1 : -1, static_cast<double>(m));
        }
}

// d_open replay FILE: each case runCase printed, run again with its checks, then the evidence that
// tells whether the result or the bracket is off: the result (status, area, an FNV hash of its
// coordinates, its vertices in hexadecimal), the inner band (area, hash), and for each printed point its membership and its
// margins from the offset lines of the segments near it, for the paths as given and for the paths
// rounded to Clipper2's grid.
int replay(const char* file)
{
    const int precision = 8;
    const double gr = c2Grid(precision);
    for (const Dumped& d : readDumps(file)) {
        const double e = d.join == JoinType::Miter ? 0.0 : 1e-4;
        std::printf("replay %s: %zu paths, width %.17g, join %d, miter limit %.17g\n", d.name.c_str(), d.P.size(), d.w,
                    static_cast<int>(d.join), d.ml);
        Paths P = d.P;
        for (std::size_t i = 0; i < P.size(); ++i)
            P[i] = stamped(P[i], static_cast<int>(i));
        // The checks run on the paths as the family draws them now: F3's on the grid.
        Paths R = P;
        if (d.name.rfind("F3 ", 0) == 0)
            for (Path& p : R)
                p = onGrid(p, gr);
        Rng rng(9);
        runCase(R, d.w, d.join, d.ml, d.name + " replay", e, gr, precision, rng);
        for (int rounded = 0; rounded < 2; ++rounded) {
            Paths Q = P;
            if (rounded)
                for (Path& p : Q)
                    p = onGrid(p, gr);
            OffsetOptions o;
            o.check = OffsetCheck::Exact;
            o.join = d.join;
            o.miterLimit = d.ml;
            Report rep;
            const Region O = offsetOpen(Q, d.w, o, &rep);
            const Paths res = O.paths();
            std::uint64_t h = 1469598103934665603ull;
            std::size_t nv = 0;
            for (const Path& p : res)
                for (const camclip::Vertex& v : p.v) {
                    h = fnv(fnv(fnv(h, v.p.x), v.p.y), v.bulge);
                    ++nv;
                }
            Rings open, closed;
            for (const Path& p : Q)
                (p.closed ? closed : open).push_back(flattenPath(p, e));
            const double a = std::max(1e-4, d.w * 1e-4);
            const C2Join cj = d.join == JoinType::Miter ? C2Join::Miter
                                                        : d.join == JoinType::Square ? C2Join::Square : C2Join::Round;
            const Rings inner = c2Band(open, closed, d.w - e - 2 * gr, cj, d.ml, precision, a);
            std::uint64_t hi = 1469598103934665603ull;
            for (const Ring& r : inner)
                for (const Point p : r)
                    hi = fnv(fnv(hi, p.x), p.y);
            std::printf("  paths %s: result status %d attempt %d, %zu paths %zu vertices, area %.17g, hash %016llx;"
                        " inner band area %.17g, hash %016llx\n",
                        rounded ? "rounded to the grid" : "as given", static_cast<int>(rep.status), rep.attempt,
                        res.size(), nv, O.area(), static_cast<unsigned long long>(h), c2Area(inner),
                        static_cast<unsigned long long>(hi));
            for (const Point q : d.points) {
                std::printf("    point (%.17g, %.17g): in the result %d, in the inner band %d\n", q.x, q.y,
                            static_cast<int>(refWinding(res, q) != 0), static_cast<int>(insideRings(inner, q)));
                lineMargins(Q, q, d.w);
            }
            for (std::size_t i = 0; i < res.size(); ++i)
                for (const camclip::Vertex& v : res[i].v)
                    std::printf("    v %zu %a %a %a\n", i, v.p.x, v.p.y, v.bulge);
        }
    }
    return finish();
}

} // namespace

int main(int argc, char** argv)
{
    if (argc == 3 && std::string(argv[1]) == "replay")
        return replay(argv[2]);
    const Args args = parseArgs(argc, argv, 9, 24);
    Rng rng(args.seed);
    const int precision = 8;
    const double gr = c2Grid(precision);
    const double e = 1e-4;
    auto box = [](double s) {
        Box b;
        b.xmin = -s;
        b.ymin = -s;
        b.xmax = s;
        b.ymax = s;
        return b;
    };
    auto width = [&](double s) { return std::exp(rng.uniform(std::log(1e-3), std::log(s))); };
    for (long k = 0; k < args.count; ++k) {
        const double s = rng.uniform(1.0, 200.0);
        const Paths P = {stamped(randomOpenPath(rng, rng.range(1, 40), box(s), rng.uniform(0.0, 0.6), 0.8), 0)};
        runCase(P, width(s), JoinType::Round, 2.0, "F0 case " + std::to_string(k), e, gr, precision, rng);
    }
    for (long k = 0; k < args.count; ++k) {
        const double s = rng.uniform(1.0, 200.0);
        Paths P;
        if (k % 2 == 0)
            P.push_back(stamped(randomStarLoop(rng, rng.range(3, 60), mkpt(0, 0), 0.4 * s, s, rng.uniform(0.0, 0.6)), 0));
        else
            P.push_back(stamped(randomCrossingLoop(rng, rng.range(2, 30), box(s), rng.uniform(0.0, 0.6), 0.8), 0));
        runCase(P, width(s), JoinType::Round, 2.0, "F1 case " + std::to_string(k), e, gr, precision, rng);
    }
    for (long k = 0; k < args.count; ++k) {
        Paths P;
        if (k % 2 == 0) {
            P.push_back(stamped(genLatheProfile(rng, rng.range(3, 10)), 0));
            runCase(P, rng.uniform(0.1, 3.0), JoinType::Round, 2.0, "F2 profile " + std::to_string(k), e, gr, precision, rng);
            continue;
        }
        const double s = rng.uniform(1.0, 200.0);
        for (int i = 0; i < rng.range(2, 4); ++i)
            P.push_back(stamped(randomOpenPath(rng, rng.range(1, 15), box(s), rng.uniform(0.0, 0.5), 0.8), i));
        P.push_back(stamped(randomStarLoop(rng, rng.range(3, 20), mkpt(0, 0), 0.2 * s, 0.5 * s, 0.3), 9));
        runCase(P, width(s), JoinType::Round, 2.0, "F2 paths " + std::to_string(k), e, gr, precision, rng);
    }
    for (long k = 0; k < args.count; ++k) {
        const double s = rng.uniform(1.0, 200.0);
        Paths P;
        if (k % 3 == 2) {
            P.push_back(stamped(randomStarLoop(rng, rng.range(3, 30), mkpt(0, 0), 0.4 * s, s, 0.0), 0));
        } else {
            // A zig-zag along x: no self-crossing, and no turn within 5.7 degrees of a reversal,
            // where Clipper2 squares the inner side of a spike as well (cos of the turn below
            // -0.999, its rule #593), which is not the band with corners that offsetOpen makes.
            std::vector<Point> z;
            double x = -s;
            const int n = rng.range(2, 30);
            for (int i = 0; i < n; ++i) {
                const double y = rng.uniform(-s, s);
                if (!z.empty())
                    x += std::max(rng.uniform(0.02, 0.2) * s, 0.06 * std::fabs(y - z.back().y));
                z.push_back(mkpt(x, y));
            }
            Path zz;
            for (const Point q : z) {
                camclip::Vertex v;
                v.p = q;
                zz.v.push_back(v);
            }
            P.push_back(stamped(zz, 0));
        }
        // On Clipper2's grid: Clipper2 rounds its input to it, which turns a short segment by up to
        // g sqrt(2) / l and moves its offset line, in a miter far along it, by more than the bracket's
        // 2 g (d_open_replay holds such a case, off the grid, and its evidence).
        for (Path& p : P)
            p = onGrid(p, gr);
        const double ml = rng.uniform(2.0, 6.0);
        runCase(P, width(s), JoinType::Miter, ml, "F3 miter " + std::to_string(k), 0.0, gr, precision, rng);
    }
    std::printf("%ld offsetOpen results, %ld membership points\n", g_cases, g_points);
    return finish();
}
