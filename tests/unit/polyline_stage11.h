// CamClip v1. SPDX-License-Identifier: MIT
//
// Module polyline: fitArcs, simplify (paths and regions), tidy (G13
// and G15, P24 and P25). Included once, by
// t_polyline.cpp. Distances are measured by tests/unit/polyline_oracle.h (long double, centre
// form, exact orientation), the region checks with locate and the Locator.
//
//   P24.1  a 720-gon of a circle (r 10, tol 0.001) becomes at most 4 arcs, all arcs
//   P24.2  a square with 10 points per side becomes exactly 4 lines
//   P24.3  a zig-zag of amplitude 0.1 at tol 0.001 is not smoothed (12 points, 12 segments)
//          P24.1 to P24.3 in 8 orientations and at scales 2^-4 to 2^6, the output scaled bit for
//          bit (G14)
//   P24.4  deviation within tol both ways, measured: dense noisy polylines of random line-arc
//          paths, lathe profiles flattened, the contours of bird1 and bird2 at 0.01 mm
//   P24.5  every vertex of the result is an input point, in order (arc ends are input vertices:
//          a closed loop stays exactly closed); every arc at most half a turn
//   P25.1  simplify of paths: Hausdorff within tol both ways (Neither, Left, Right)
//   P25.2  Left and Right: no input vertex of a replaced stretch strictly on the forbidden side of
//          its chord (exact orientation): the result never passes on that side
//   P25.3  fewer segments, never more; output vertices are input vertices with their bulges (G15);
//          with a side every arc is an input arc
//   P25.4  inputs: dense jittered lines between arcs (lathe profiles, star loops with arcs), the
//          contours of bird1 and bird2, the grown offset of bird1 (dense, with join arcs) thinned
//          with KeepOff::Left (never towards the part)
//   P25.5  simplify of regions (pockets with islands made dense, bird1 as a region): Shrink lies
//          inside, Grow contains the input (boundary samples located against the other region,
//          the G3 bound 4 eps of the boolean allowed); the result boundary is within tol + 4 eps
//          of the input boundary; points farther than tol + 4 eps from the input boundary keep
//          their membership
//   T1     tidy: Hausdorff within minLength + minSagitta both ways; no arc flatter than
//          minSagitta is left; on bird1 and bird2, lathe profiles with short segments and flat arcs
//          put in, star loops
//   T2     tidy, simplify and fitArcs refuse what is outside the domain (an empty result) and
//          treat a tolerance of 0 exactly
//   P24.6  the reference itself: an arc against the 96 chords of its points (the sagitta, both
//          ways), a detour whose largest distance lies between two samples, a line against
//          itself
//   P25.6  simplify of a region keeps a small hole and a small island at tol 0.1 to 1 in all
//          three biases
//   T3     tidy leaves no segment of no length (repeated points, a point between two arcs over
//          half a turn, a loop that repeats its start, random paths), and absorbs a short line
//          before an arc over half a turn backwards

#include <chrono>
#include <cstdint>
#include <map>
#include <string>
#include <utility>

#include "camclip/boolean.h"
#include "camclip/offset.h"
#include "camclip/query.h"
#include "dxfmin.h"
#include "polyline_oracle.h"

namespace stage11 {

using camclip::test::polyref::Local;
using camclip::test::polyref::Real;
using camclip::test::polyref::localHausdorff;
using camclip::test::polyref::makeSeg;
using camclip::test::polyref::SegL;

double toD(Real x) { return static_cast<double>(x); }

using Clock = std::chrono::steady_clock;
double since(Clock::time_point t0) { return std::chrono::duration<double>(Clock::now() - t0).count(); }

// ---- Inputs.

// The path flattened at chord tolerance e (vertices on the arcs), every point but the ends of an
// open path moved by up to jitter in each coordinate.
std::vector<Point> densePoints(const Path& p, double e, double jitter, Rng& rng)
{
    std::vector<Point> pts = flatten(p, e, ChordSide::Inside);
    for (std::size_t i = 0; i < pts.size(); ++i) {
        if (!p.closed && (i == 0 || i + 1 == pts.size()))
            continue;
        pts[i].x += rng.uniform(-jitter, jitter);
        pts[i].y += rng.uniform(-jitter, jitter);
    }
    return pts;
}

// Every line of the path split into k pieces whose inner points are moved by up to jitter across
// the line; arcs kept.
Path denseLines(const Path& p, int k, double jitter, Rng& rng)
{
    Path out;
    out.closed = p.closed;
    const std::size_t segs = p.segmentCount();
    for (std::size_t i = 0; i < segs; ++i) {
        const Vertex& v = p.v[i];
        out.v.push_back(v);
        if (v.bulge != 0.0)
            continue;
        const Point a = v.p, b = p.end(i);
        const double len = std::hypot(b.x - a.x, b.y - a.y);
        if (len == 0.0)
            continue;
        const double nx = -(b.y - a.y) / len, ny = (b.x - a.x) / len;
        for (int j = 1; j < k; ++j) {
            const double t = static_cast<double>(j) / k;
            const double s = rng.uniform(-jitter, jitter);
            Vertex w = v;
            w.p = pt(a.x + t * (b.x - a.x) + s * nx, a.y + t * (b.y - a.y) + s * ny);
            out.v.push_back(w);
        }
    }
    if (!p.closed)
        out.v.push_back(p.v.back());
    return out;
}

struct Drawing {
    std::string name;
    double mm = 1.0;                 // one mm in drawing units
    Paths loops;                     // closed contours
    Paths open;
};

std::vector<Drawing> birds()
{
    std::vector<Drawing> out;
    for (const char* file : {"bird1.dxf", "bird2.dxf"}) {
        const std::string path = std::string(sampleDir()) + "/" + file;
        if (!fileExists(path.c_str())) {
            SKIP(std::string("polyline: ") + path + " is missing");
            continue;
        }
        DxfDrawing dw;
        std::string error;
        if (!readDxf(path, dw, &error)) {
            CHECK_MSG(false, std::string("polyline: ") + file + " not read: " + error);
            continue;
        }
        Drawing d;
        d.name = file;
        d.mm = 1.0 / dw.toMm;
        for (const DxfContour& c : dw.contours)
            (c.path.closed ? d.loops : d.open).push_back(c.path);
        out.push_back(d);
    }
    return out;
}

std::vector<Point> pointsOf(const Path& p)
{
    std::vector<Point> pts;
    for (const Vertex& v : p.v)
        pts.push_back(v.p);
    return pts;
}

bool linesOnly(const Path& p)
{
    for (std::size_t i = 0; i < p.segmentCount(); ++i)
        if (p.v[i].bulge != 0.0)
            return false;
    return true;
}

std::size_t arcCount(const Path& p)
{
    std::size_t n = 0;
    for (std::size_t i = 0; i < p.segmentCount(); ++i)
        n += p.v[i].bulge != 0.0 ? 1 : 0;
    return n;
}

bool sameBits(const Path& a, const Path& b)
{
    if (a.closed != b.closed || a.v.size() != b.v.size())
        return false;
    for (std::size_t i = 0; i < a.v.size(); ++i)
        if (a.v[i].p.x != b.v[i].p.x || a.v[i].p.y != b.v[i].p.y || a.v[i].bulge != b.v[i].bulge)
            return false;
    return true;
}

// ---- fitArcs.

struct Totals {
    std::size_t in = 0, out = 0, arcs = 0;
};

Path fitCase(const std::string& name, const std::vector<Point>& pts, bool closed, double tol,
             Totals* totals = nullptr)
{
    const Path out = fitArcs(pts, closed, tol);
    const Path in = polyline(pts, closed);
    const Local L = localHausdorff(in, out, 16);
    CHECK_MSG(L.mapped, name + ": P24.5 every vertex of the result is an input point, in order");
    CHECK_MSG(out.closed == closed && out.segmentCount() <= in.segmentCount() && out.segmentCount() >= 1,
              name + ": P24.5 closed as asked, no more segments than the input");
    bool halfTurn = true;
    for (std::size_t i = 0; i < out.segmentCount(); ++i)
        halfTurn = halfTurn && std::fabs(out.v[i].bulge) <= 1.0;
    CHECK_MSG(halfTurn, name + ": P24.5 every arc at most half a turn");
    GUARANTEE("P24.4 fitArcs: every input point within tol of the result [of tol]", toD(L.toOut) / tol, 1.0);
    GUARANTEE("P24.4 fitArcs: every result point within tol of the input [of tol]", toD(L.toIn) / tol, 1.0);
    if (totals) {
        totals->in += in.segmentCount();
        totals->out += out.segmentCount();
        totals->arcs += arcCount(out);
    }
    return out;
}

// The cosine and sine of each angle in double-double, rounded once: the same points on every
// platform (Apple's libm gave other last bits, and the fit of P24.1 another answer). On x86 the
// points are those of libm sin and cos, bit for bit (checked: 720 of 720).
std::vector<Point> circle720()
{
    using camclip::test::DD;
    std::vector<Point> pts;
    for (int i = 0; i < 720; ++i) {
        const DD a = DD(i * kPi / 360);
        pts.push_back(pt(5 + 10 * static_cast<double>(cos(a)), -3 + 10 * static_cast<double>(sin(a))));
    }
    return pts;
}

std::vector<Point> square40()
{
    std::vector<Point> sq;
    for (int i = 0; i < 10; ++i)
        sq.push_back(pt(i, 0));
    for (int i = 0; i < 10; ++i)
        sq.push_back(pt(10, i));
    for (int i = 10; i > 0; --i)
        sq.push_back(pt(i, 10));
    for (int i = 10; i > 0; --i)
        sq.push_back(pt(0, i));
    return sq;
}

std::vector<Point> zigzag()
{
    std::vector<Point> zz;
    for (int i = 0; i < 10; ++i)
        zz.push_back(pt(i, (i % 2) * 0.1));
    zz.push_back(pt(9, 5));
    zz.push_back(pt(0, 5));
    return zz;
}

std::vector<Point> transformedPoints(const std::vector<Point>& pts, int orientation, int exponent)
{
    std::vector<Point> out;
    for (const Point& p : pts) {
        const Point q = orient8(p, orientation);
        out.push_back(pt(std::ldexp(q.x, exponent), std::ldexp(q.y, exponent)));
    }
    return out;
}

// P24.6, the reference itself: an arc against the 96 chords of its own
// points, and the chords against the arc. Both distances are the sagitta of one chord,
// r (1 - cos(pi / 192)), reached in the middle of every chord; 17 sample points would sample
// the arc at chord ends only and measure 0. Also a line
// against a detour whose largest distance lies between two sample points, and a line against
// itself (0).
void p24Reference()
{
    const double r = 10.0;
    Path chords;
    chords.closed = false;
    for (int i = 0; i <= 96; ++i) {
        Vertex v;
        v.p = pt(r * std::cos(i * kPi / 96), r * std::sin(i * kPi / 96));
        chords.v.push_back(v);
    }
    Path arc;
    arc.closed = false;
    arc.v.push_back(Vertex{chords.v.front().p, 1.0, Tag()});
    arc.v.push_back(Vertex{chords.v.back().p, 0.0, Tag()});
    const Real sag = static_cast<Real>(r) * (1 - std::cos(static_cast<long double>(kPiL) / 192));
    const Local L = localHausdorff(chords, arc, 16);
    const double e1 = toD(std::fabs(L.toIn - sag) / sag), e2 = toD(std::fabs(L.toOut - sag) / sag);
    // The certified value is within 2^-24 (6e-8) of itself of the true maximum (certifiedMax).
    CHECK_MSG(L.mapped && e1 < 1e-7 && e2 < 1e-7,
              "P24.6 the reference measures the sagitta of an arc over its chords: " + std::to_string(toD(L.toIn)) +
                  " and " + std::to_string(toD(L.toOut)) + " for " + std::to_string(toD(sag)));
    GUARANTEE("P24.6 reference: arc over 96 chords, relative error of the measured distance", std::fmax(e1, e2), 1e-7);
    // The old 17 samples of the arc fell on chord vertices (angles 12 i pi / 192), so it
    // measured 0 one way. A detour (1,0)-(1,1)-(2,1)-(2,0) in a
    // line from 0 to 16: the points of the straight line between x = 1 and 2 are up to 0.5 from
    // it, at x = 1.5, between the samples at the integers (the old oracle measured 0).
    Path boxy;
    boxy.moveTo(pt(0, 0)).lineTo(pt(1, 0)).lineTo(pt(1, 1)).lineTo(pt(2, 1)).lineTo(pt(2, 0)).lineTo(pt(16, 0));
    Path flat;
    flat.moveTo(pt(0, 0)).lineTo(pt(16, 0));
    // The detour is the input, the straight line its simplification (every vertex of the line is
    // a vertex of the detour): toIn measures the line against the detour, toOut the detour
    // against the line.
    const Local S = localHausdorff(boxy, flat, 16);
    std::printf("P24.6 the straight line against the detour: %.17g (0.5 expected), back %.17g (1)\n", toD(S.toIn),
                toD(S.toOut));
    CHECK_MSG(S.mapped && std::fabs(toD(S.toIn) - 0.5) < 1e-12 && std::fabs(toD(S.toOut) - 1.0) < 1e-12,
              "P24.6 the reference finds the largest distance between samples: " + std::to_string(toD(S.toIn)) +
                  " and " + std::to_string(toD(S.toOut)));
    const Local Z = localHausdorff(flat, flat, 16);
    CHECK_MSG(Z.toOut == 0 && Z.toIn == 0, "P24.6 a line against itself measures 0");
}

void p24Fixed()
{
    const std::vector<Point> c = circle720(), s = square40(), z = zigzag();
    const double tol = 0.001;
    for (int k = 0; k < 8; ++k)
        for (int e = -4; e <= 6; e += 2) {
            const double t = std::ldexp(tol, e);
            const std::string at = " (orientation " + std::to_string(k) + ", scale 2^" + std::to_string(e) + ")";
            const Path pc = fitCase("P24.1 circle" + at, transformedPoints(c, k, e), true, t);
            CHECK_MSG(pc.segmentCount() <= 4 && arcCount(pc) == pc.segmentCount(),
                      "P24.1 a 720-gon of a circle is at most 4 arcs" + at + ": " +
                          std::to_string(pc.segmentCount()) + " segments, " + std::to_string(arcCount(pc)) + " arcs");
            const Path ps = fitCase("P24.2 square" + at, transformedPoints(s, k, e), true, t);
            CHECK_MSG(ps.segmentCount() == 4 && arcCount(ps) == 0,
                      "P24.2 a square of 10 points a side is 4 lines" + at + ": " + std::to_string(ps.segmentCount()));
            const Path pz = fitCase("P24.3 zig-zag" + at, transformedPoints(z, k, e), true, t);
            CHECK_MSG(pz.segmentCount() == 12, "P24.3 a zig-zag is not smoothed" + at + ": " +
                                                   std::to_string(pz.segmentCount()) + " segments for 12 points");
            if (e == 0)
                continue;
            // G14: the result at scale 2^e is the result at scale 1 scaled (orientation k).
            const Path base = fitArcs(transformedPoints(c, k, 0), true, tol);
            CHECK_MSG(sameBits(fitArcs(transformedPoints(c, k, e), true, t), scalePow2(base, e)),
                      "G14 fitArcs scales by 2^e bit for bit" + at);
        }
    // Open forms: a quarter of the circle and a side of the square.
    std::vector<Point> quarter(c.begin(), c.begin() + 181);
    const Path pq = fitCase("P24.1 open quarter circle", quarter, false, tol);
    CHECK_MSG(pq.segmentCount() == 1 && arcCount(pq) == 1, "P24.1 an open quarter circle is one arc");
    std::vector<Point> side(s.begin(), s.begin() + 11);
    const Path pl = fitCase("P24.2 open side", side, false, tol);
    CHECK_MSG(pl.segmentCount() == 1 && arcCount(pl) == 0, "P24.2 ten collinear points are one line");
    p24Reference();
}

void p24Random(Rng& rng, long count)
{
    Totals t;
    for (long i = 0; i < count; ++i) {
        Rng r = rng.fork(static_cast<std::uint64_t>(i));
        const double scale = std::ldexp(1.0, r.range(-3, 6));
        const double tol = scale * std::exp(r.uniform(std::log(1e-4), std::log(1e-2)));
        Path p;
        const int kind = r.range(0, 2);
        if (kind == 0)
            p = randomStarLoop(r, r.range(3, 12), pt(0, 0), 2 * scale, 8 * scale, 0.7);
        else if (kind == 1)
            p = genLatheProfile(r, r.range(2, 8), scale / 4);
        else
            p = randomOpenPath(r, r.range(2, 8), Box{-9 * scale, -9 * scale, 9 * scale, 9 * scale}, 0.7, 0.8);
        const std::vector<Point> pts = densePoints(p, tol / 4, r.coin() ? tol / 8 : 0.0, r);
        fitCase("P24.4 random " + std::to_string(i), pts, p.closed, tol, &t);
    }
    std::printf("P24.4 random: %ld dense polylines, %zu segments in, %zu out (%zu arcs)\n", count, t.in, t.out,
                t.arcs);
}

void p24Drawings(const std::vector<Drawing>& ds, bool longRun)
{
    for (const Drawing& d : ds) {
        for (const double mmTol : longRun ? std::vector<double>{0.002, 0.01, 0.05} : std::vector<double>{0.01}) {
            const double tol = mmTol * d.mm;
            Totals t;
            const auto t0 = Clock::now();
            std::size_t loops = 0;
            for (std::size_t i = 0; i < d.loops.size(); ++i) {
                if (!linesOnly(d.loops[i]) || d.loops[i].v.size() < 8)
                    continue;
                fitCase("P24.4 " + d.name + " loop " + std::to_string(i), pointsOf(d.loops[i]), true, tol, &t);
                ++loops;
            }
            std::printf("P24.4 %s at %g mm: %zu loops of lines, %zu segments in, %zu out (%zu arcs), %.2f s with "
                        "the checks\n",
                        d.name.c_str(), mmTol, loops, t.in, t.out, t.arcs, since(t0));
        }
    }
}

// ---- simplify of paths.

int sideOf(KeepOff k) { return k == KeepOff::Left ? 1 : k == KeepOff::Right ? -1 : 0; }
const char* nameOf(KeepOff k) { return k == KeepOff::Left ? "Left" : k == KeepOff::Right ? "Right" : "Neither"; }

Path simplifyCase(const std::string& name, const Path& in, double tol, KeepOff k, Totals* totals = nullptr)
{
    const Path out = simplify(in, tol, k);
    const Local L = localHausdorff(in, out, 16, sideOf(k));
    const std::string at = name + " (" + nameOf(k) + ")";
    CHECK_MSG(L.mapped, at + ": P25.3 every vertex of the result is an input vertex, in order");
    CHECK_MSG(out.closed == in.closed && out.segmentCount() <= in.segmentCount() && out.segmentCount() >= 1,
              at + ": P25.3 no more segments than the input");
    GUARANTEE("P25.1 simplify: every input point within tol of the result [of tol]", toD(L.toOut) / tol, 1.0);
    GUARANTEE("P25.1 simplify: every result point within tol of the input [of tol]", toD(L.toIn) / tol, 1.0);
    if (k != KeepOff::Neither) {
        GUARANTEE("P25.2 simplify one-sided: input vertices strictly on the forbidden side [count]",
                  static_cast<double>(L.wrongCount), 0.0);
        // Every arc of the result is an input arc: same start, same end, same bulge.
        std::map<std::pair<double, double>, double> bulgeAt;
        for (std::size_t i = 0; i < in.segmentCount(); ++i)
            if (in.v[i].bulge != 0.0)
                bulgeAt[std::make_pair(in.v[i].p.x, in.v[i].p.y)] = in.v[i].bulge;
        bool arcsKept = true;
        for (std::size_t i = 0; i < out.segmentCount(); ++i)
            if (out.v[i].bulge != 0.0) {
                const auto it = bulgeAt.find(std::make_pair(out.v[i].p.x, out.v[i].p.y));
                arcsKept = arcsKept && it != bulgeAt.end() && it->second == out.v[i].bulge;
            }
        CHECK_MSG(arcsKept, at + ": P25.3 with a side every arc of the result is an input arc, bit for bit");
    }
    if (totals) {
        totals->in += in.segmentCount();
        totals->out += out.segmentCount();
        totals->arcs += arcCount(out);
    }
    return out;
}

void p25Paths(Rng& rng, long count)
{
    Totals t[3];
    for (long i = 0; i < count; ++i) {
        Rng r = rng.fork(1000 + static_cast<std::uint64_t>(i));
        const double scale = std::ldexp(1.0, r.range(-3, 6));
        const double tol = scale * std::exp(r.uniform(std::log(1e-4), std::log(1e-2)));
        Path p;
        const int kind = r.range(0, 3);
        if (kind == 0)
            p = denseLines(randomStarLoop(r, r.range(3, 12), pt(0, 0), 2 * scale, 8 * scale, 0.5), r.range(2, 40),
                           tol * r.uniform(0.0, 1.5), r);
        else if (kind == 1)
            p = denseLines(genLatheProfile(r, r.range(2, 8), scale / 4), r.range(2, 40), tol * r.uniform(0.0, 1.5), r);
        else if (kind == 2)
            p = polyline(densePoints(randomStarLoop(r, r.range(3, 10), pt(0, 0), 2 * scale, 8 * scale, 0.7), tol / 2,
                                     tol / 4, r),
                         true);
        else
            p = randomOpenPath(r, r.range(3, 30), Box{-9 * scale, -9 * scale, 9 * scale, 9 * scale}, 0.3, 0.8);
        // Arcs of one circle, split: neighbouring arcs to merge.
        if (r.coin(0.2)) {
            Path s = splitArcs(p, r.uniform(0.1, 1.0));
            if (!s.empty())
                p = s;
        }
        for (const KeepOff k : {KeepOff::Neither, KeepOff::Left, KeepOff::Right}) {
            const Path s = simplifyCase("P25.4 random " + std::to_string(i), p, tol, k, &t[static_cast<int>(k)]);
            if (i % 10 == 0) {
                // G14: scaling the input by 2^e scales the output bit for bit.
                const int e = r.range(-8, 8);
                CHECK_MSG(sameBits(simplify(scalePow2(p, e), std::ldexp(tol, e), k), scalePow2(s, e)),
                          "G14 simplify scales by 2^e bit for bit, case " + std::to_string(i));
            }
        }
    }
    for (const KeepOff k : {KeepOff::Neither, KeepOff::Left, KeepOff::Right})
        std::printf("P25.4 random, %s: %zu segments in, %zu out\n", nameOf(k), t[static_cast<int>(k)].in,
                    t[static_cast<int>(k)].out);
}

void p25Drawings(const std::vector<Drawing>& ds, bool longRun)
{
    for (const Drawing& d : ds) {
        for (const double mmTol : longRun ? std::vector<double>{0.002, 0.01, 0.05} : std::vector<double>{0.01}) {
            for (const KeepOff k : {KeepOff::Neither, KeepOff::Left, KeepOff::Right}) {
                Totals t;
                const auto t0 = Clock::now();
                for (std::size_t i = 0; i < d.loops.size(); ++i)
                    simplifyCase("P25.4 " + d.name + " loop " + std::to_string(i), d.loops[i], mmTol * d.mm, k, &t);
                for (std::size_t i = 0; i < d.open.size(); ++i)
                    if (d.open[i].segmentCount() >= 2)
                        simplifyCase("P25.4 " + d.name + " open " + std::to_string(i), d.open[i], mmTol * d.mm, k, &t);
                std::printf("P25.4 %s at %g mm, %s: %zu segments in, %zu out, %.2f s with the checks\n", d.name.c_str(),
                            mmTol, nameOf(k), t.in, t.out, since(t0));
            }
        }
    }
}

// The grown offset of bird1 (dense: offset lines and a join arc at every convex vertex), thinned
// with KeepOff::Left: never towards the part.
void p25Offset(const std::vector<Drawing>& ds, bool longRun)
{
    for (const Drawing& d : ds) {
        if (d.name != "bird1.dxf" && !longRun)
            continue;
        const Region part = makeRegion(d.loops, FillRule::EvenOdd);
        CHECK(part.status() == Status::Ok);
        for (const double mmDelta : longRun ? std::vector<double>{0.5, 3.0} : std::vector<double>{3.0}) {
            const Region grown = offset(part, mmDelta * d.mm);
            CHECK(grown.status() == Status::Ok);
            for (const double mmTol : {0.005, 0.02}) {
                Totals t;
                const auto t0 = Clock::now();
                for (const Contour& c : grown.contours())
                    simplifyCase("P25.4 " + d.name + " offset", c.path, mmTol * d.mm, KeepOff::Left, &t);
                std::printf("P25.4 %s grown by %g mm (%zu loops), thinned at %g mm, Left: %zu segments in, %zu out "
                            "(%zu arcs), %.2f s with the checks\n",
                            d.name.c_str(), mmDelta, grown.size(), mmTol, t.in, t.out, t.arcs, since(t0));
            }
        }
    }
}

// ---- simplify of regions.

struct RegionStats {
    double band = 0.0;        // largest distance of a result boundary sample from the input boundary
    long   wrongSide = 0;     // Shrink: result samples outside the input; Grow: input samples outside the result
    long   membership = 0;    // points beyond tol + 4 eps of the input boundary with another answer
    long   points = 0;
};

void boundarySamples(const Region& r, int per, std::vector<Point>& out)
{
    for (const Contour& c : r.contours())
        for (std::size_t i = 0; i < c.path.segmentCount(); ++i) {
            const SegL s = makeSeg(c.path.v[i].p, c.path.end(i), c.path.v[i].bulge);
            for (int k = 0; k < per; ++k) {
                Real x, y;
                camclip::test::polyref::pointAt(s, (k + 0.5L) / per, x, y);
                out.push_back(pt(static_cast<double>(x), static_cast<double>(y)));
            }
        }
}

void regionCase(const std::string& name, const Region& R, double tol, Bias bias, Rng& rng, Totals* totals = nullptr)
{
    Report rep;
    const Region S = simplify(R, tol, bias, Options(), &rep);
    const char* bname = bias == Bias::Shrink ? "Shrink" : bias == Bias::Grow ? "Grow" : "Either";
    const std::string at = name + " (" + bname + ")";
    CHECK_MSG(S.status() == Status::Ok && rep.status == Status::Ok, at + ": P25.5 status Ok");
    const double eps = std::fmax(S.tolerance(), R.tolerance());
    const Locator locR(R), locS(S);
    std::vector<Point> sS, sR;
    boundarySamples(S, 4, sS);
    boundarySamples(R, 4, sR);
    double band = 0.0;
    long wrong = 0;
    for (const Point& p : sS) {
        band = std::fmax(band, locR.nearest(p).distance);
        if (bias == Bias::Shrink && locR.locate(p, 4 * eps) == Location::Outside)
            ++wrong;
        if (bias == Bias::Grow && locR.locate(p, 4 * eps) == Location::Inside)
            ++wrong;
    }
    for (const Point& p : sR) {
        if (bias == Bias::Shrink && locS.locate(p, 4 * eps) == Location::Inside)
            ++wrong;
        if (bias == Bias::Grow && locS.locate(p, 4 * eps) == Location::Outside)
            ++wrong;
    }
    GUARANTEE("P25.5 simplify(Region): result boundary within tol + 4 eps of the input boundary [of the bound]",
              band / (tol + 4 * eps), 1.0);
    if (bias != Bias::Either)
        GUARANTEE("P25.5 simplify(Region) Shrink inside, Grow containing: samples on the wrong side [count]",
                  static_cast<double>(wrong), 0.0);
    // Points away from the input boundary keep their membership.
    const Box b = R.bounds();
    long changed = 0;
    for (int k = 0; k < 400; ++k) {
        const Point p = pt(rng.uniform(b.xmin, b.xmax), rng.uniform(b.ymin, b.ymax));
        if (locR.anyCloser(p, tol + 4 * eps))
            continue;
        const bool inR = locR.locate(p, 0.0) == Location::Inside;
        const bool inS = locS.locate(p, 0.0) == Location::Inside;
        changed += inR != inS ? 1 : 0;
    }
    GUARANTEE("P25.5 simplify(Region): points beyond tol + 4 eps of the boundary that change side [count]",
              static_cast<double>(changed), 0.0);
    CHECK_MSG(S.segmentCount() <= R.segmentCount(), at + ": P25.5 no more segments than the input");
    if (totals) {
        totals->in += R.segmentCount();
        totals->out += S.segmentCount();
    }
}

void p25Regions(Rng& rng, long count, const std::vector<Drawing>& ds)
{
    Totals t[3];
    for (long i = 0; i < count; ++i) {
        Rng r = rng.fork(5000 + static_cast<std::uint64_t>(i));
        const double scale = std::ldexp(1.0, r.range(-2, 6));
        const double tol = scale * std::exp(r.uniform(std::log(1e-3), std::log(3e-2)));
        // A pocket with islands, every loop made dense and jittered within tol / 4.
        const Paths loops = randomLoopWithHoles(r, r.range(4, 12), pt(0, 0), 10 * scale, 16 * scale, 0.5, 3);
        Paths dense;
        for (const Path& l : loops)
            dense.push_back(polyline(densePoints(l, tol / 4, tol / 8, r), true));
        const Region R = makeRegion(dense);
        if (R.status() != Status::Ok || R.empty()) {
            CHECK_MSG(false, "P25.5 input region " + std::to_string(i) + " not made");
            continue;
        }
        int bi = 0;
        for (const Bias bias : {Bias::Either, Bias::Shrink, Bias::Grow})
            regionCase("P25.5 pocket " + std::to_string(i), R, tol, bias, r, &t[bi++]);
    }
    const char* names[3] = {"Either", "Shrink", "Grow"};
    for (int b = 0; b < 3; ++b)
        std::printf("P25.5 pockets with islands, %s: %zu segments in, %zu out\n", names[b], t[b].in, t[b].out);
    for (const Drawing& d : ds) {
        const Region R = makeRegion(d.loops, FillRule::EvenOdd);
        for (const Bias bias : {Bias::Either, Bias::Shrink, Bias::Grow}) {
            Totals tt;
            const auto t0 = Clock::now();
            regionCase("P25.5 " + d.name, R, 0.01 * d.mm, bias, rng, &tt);
            std::printf("P25.5 %s as a region at 0.01 mm, %s: %zu segments in, %zu out, %.2f s with the checks\n",
                        d.name.c_str(), names[static_cast<int>(bias)], tt.in, tt.out, since(t0));
        }
    }
}

// ---- tidy.

Path tidyCase(const std::string& name, const Path& in, double minLength, double minSagitta, Totals* totals = nullptr,
              long* shortLeft = nullptr)
{
    const Path out = tidy(in, minLength, minSagitta);
    const Local L = localHausdorff(in, out, 16);
    CHECK_MSG(L.mapped, name + ": T1 every vertex of the result is an input vertex, in order");
    CHECK_MSG(out.closed == in.closed && out.segmentCount() <= in.segmentCount() && out.segmentCount() >= 1,
              name + ": T1 no more segments than the input");
    const double bound = minLength + minSagitta;
    GUARANTEE("T1 tidy: every input point within minLength + minSagitta of the result [of the bound]",
              toD(L.toOut) / bound, 1.0);
    GUARANTEE("T1 tidy: every result point within minLength + minSagitta of the input [of the bound]",
              toD(L.toIn) / bound, 1.0);
    bool flatLeft = false;
    for (std::size_t i = 0; i < out.segmentCount(); ++i) {
        const SegL s = makeSeg(out.v[i].p, out.end(i), out.v[i].bulge);
        if (s.arc && camclip::test::polyref::sagitta(s) < static_cast<Real>(minSagitta) * (1 - 1e-12L))
            flatLeft = true;
        if (shortLeft && detail::segLength(out.v[i].p, out.end(i), out.v[i].bulge) < minLength)
            ++*shortLeft;
    }
    CHECK_MSG(!flatLeft, name + ": T1 no arc flatter than minSagitta is left");
    if (totals) {
        totals->in += in.segmentCount();
        totals->out += out.segmentCount();
    }
    return out;
}

// Short segments and flat arcs put into a path: at random vertices a short line (up to
// 1.5 minLength) or a flat arc replaces the start of the segment.
Path withDebris(const Path& p, double minLength, double minSagitta, Rng& rng)
{
    Path out;
    out.closed = p.closed;
    for (std::size_t i = 0; i < p.v.size(); ++i) {
        out.v.push_back(p.v[i]);
        if (i >= p.segmentCount() || p.v[i].bulge != 0.0 || !rng.coin(0.4))
            continue;
        const Point a = p.v[i].p, b = p.end(i);
        const double len = std::hypot(b.x - a.x, b.y - a.y);
        if (len < 4 * minLength)
            continue;
        const double s = rng.uniform(0.05, 1.5) * minLength / len;
        Vertex w = p.v[i];
        w.p = pt(a.x + s * (b.x - a.x) + rng.uniform(-0.3, 0.3) * minLength,
                 a.y + s * (b.y - a.y) + rng.uniform(-0.3, 0.3) * minLength);
        // The short piece itself an arc now and then; the rest of the segment a flat arc.
        out.v.back().bulge = rng.coin(0.3) ? rng.uniform(-0.5, 0.5) : 0.0;
        if (rng.coin(0.5))
            w.bulge = (rng.coin() ? 1 : -1) * rng.uniform(0.1, 2.0) * minSagitta / (len / 2);
        out.v.push_back(w);
    }
    return out;
}

void t1Tidy(Rng& rng, long count, const std::vector<Drawing>& ds)
{
    Totals t;
    long shortLeft = 0;
    for (long i = 0; i < count; ++i) {
        Rng r = rng.fork(9000 + static_cast<std::uint64_t>(i));
        const double scale = std::ldexp(1.0, r.range(-3, 6));
        const double minLength = scale * std::exp(r.uniform(std::log(1e-3), std::log(0.2)));
        const double minSagitta = scale * std::exp(r.uniform(std::log(1e-4), std::log(1e-2)));
        Path p;
        const int kind = r.range(0, 2);
        if (kind == 0)
            p = genLatheProfile(r, r.range(2, 8), scale / 4);
        else if (kind == 1)
            p = randomStarLoop(r, r.range(3, 14), pt(0, 0), 2 * scale, 8 * scale, 0.5);
        else
            p = denseLines(randomStarLoop(r, r.range(3, 8), pt(0, 0), 2 * scale, 8 * scale, 0.5), r.range(2, 30),
                           minLength * 0.1, r);
        p = withDebris(p, minLength, minSagitta, r);
        const Path o = tidyCase("T1 random " + std::to_string(i), p, minLength, minSagitta, &t, &shortLeft);
        if (i % 10 == 0) {
            const int e = r.range(-8, 8);
            CHECK_MSG(sameBits(tidy(scalePow2(p, e), std::ldexp(minLength, e), std::ldexp(minSagitta, e)),
                               scalePow2(o, e)),
                      "G14 tidy scales by 2^e bit for bit, case " + std::to_string(i));
        }
    }
    std::printf("T1 random: %zu segments in, %zu out, %ld shorter than minLength left\n", t.in, t.out, shortLeft);
    for (const Drawing& d : ds) {
        Totals td;
        long left = 0;
        for (const Path& l : d.loops)
            tidyCase("T1 " + d.name, l, 0.1 * d.mm, 0.005 * d.mm, &td, &left);
        std::printf("T1 %s, minLength 0.1 mm, minSagitta 0.005 mm: %zu segments in, %zu out, %ld short left\n",
                    d.name.c_str(), td.in, td.out, left);
    }
    // Fixed: a line with one short middle segment; an open path ending in a short segment; a flat arc.
    {
        Path p;
        p.moveTo(pt(0, 0)).lineTo(pt(10, 0)).lineTo(pt(10.05, 0.02)).lineTo(pt(20, 0));
        const Path o = tidyCase("T1 one short segment", p, 0.1, 0.0);
        CHECK_MSG(o.segmentCount() == 2, "T1 the short segment is absorbed");
        Path q;
        q.moveTo(pt(0, 0)).lineTo(pt(10, 0)).lineTo(pt(10, 10)).lineTo(pt(10.03, 10.04));
        const Path oq = tidyCase("T1 short last segment", q, 0.1, 0.0);
        CHECK_MSG(oq.segmentCount() == 2 && oq.v.back().p.x == 10.03, "T1 the end of an open path stays");
        Path a;
        a.moveTo(pt(0, 0)).bulgeTo(pt(10, 0), 1e-4).lineTo(pt(10, 5));
        const Path oa = tidyCase("T1 flat arc", a, 0.0, 0.01);
        CHECK_MSG(arcCount(oa) == 0 && oa.segmentCount() == 2, "T1 an arc of sagitta 5e-4 becomes a line at 0.01");
        const Path ob = tidyCase("T1 arc kept", a, 0.0, 1e-4);
        CHECK_MSG(arcCount(ob) == 1, "T1 an arc of sagitta 5e-4 stays at 1e-4");
    }
}

// ---- T3: tidy leaves no segment of no length, and absorbs a short segment backwards where the
// segment after it cannot receive.

long zeroLengthSegments(const Path& p)
{
    long z = 0;
    for (std::size_t i = 0; i < p.segmentCount(); ++i)
        z += sameBits(Path().moveTo(p.v[i].p), Path().moveTo(p.end(i))) ? 1 : 0;
    return z;
}

void t3Tidy(Rng& rng, long count)
{
    long zero = 0, cases = 0;
    auto run = [&](const std::string& name, const Path& p, double minLength, double minSagitta) {
        ++cases;
        bool onePoint = true;
        for (const Vertex& v : p.v)
            onePoint = onePoint && v.p.x == p.v[0].p.x && v.p.y == p.v[0].p.y;
        if (onePoint) {
            // A path that is one point throughout (tidy.cpp): an open one becomes that point (one
            // vertex, no segment), a loop keeps its vertices (its arcs, of no sagitta, made
            // lines). Not a T1 case (T1 asks for at least one segment); checked here.
            const Path o = tidy(p, minLength, minSagitta);
            bool ok = o.closed == p.closed && o.v.size() == (p.closed ? p.v.size() : 1);
            for (const Vertex& v : o.v)
                ok = ok && v.p.x == p.v[0].p.x && v.p.y == p.v[0].p.y;
            CHECK_MSG(ok, name + ": T3 a path that is one point throughout");
            return o;
        }
        const Path o = tidyCase(name, p, minLength, minSagitta);
        const long z = zeroLengthSegments(o);
        zero += z;
        CHECK_MSG(z == 0, name + ": T3 a segment of no length is left");
        return o;
    };
    {
        Path a;
        a.moveTo(pt(0, 0)).lineTo(pt(10, 0)).lineTo(pt(10, 0)).lineTo(pt(10, 0)).lineTo(pt(20, 5));
        const Path o = run("T3 open path with a triple point", a, 0.1, 0.0);
        CHECK_MSG(o.segmentCount() == 2, "T3 a triple point is one vertex");
        Path c;
        c.closed = true;
        c.v.push_back(Vertex{pt(0, 0), 2.0, Tag()});
        c.v.push_back(Vertex{pt(10, 0), 0.0, Tag()});
        c.v.push_back(Vertex{pt(10, 0), 2.0, Tag()});
        const Path oc = run("T3 a point between two arcs over half a turn", c, 0.1, 0.0);
        CHECK_MSG(oc.segmentCount() == 2, "T3 the point between two big arcs goes");
        Path b;
        b.closed = true;
        for (const Point q : {pt(0, 0), pt(10, 0), pt(10, 10), pt(0, 10), pt(0, 0)})
            b.v.push_back(Vertex{q, 0.0, Tag()});
        const Path ob = run("T3 a loop that repeats its start", b, 0.1, 0.0);
        CHECK_MSG(ob.segmentCount() == 4, "T3 the repeated start goes");
        // A short line before an arc of more than half a turn: absorbed backwards.
        Path k;
        k.moveTo(pt(0, 0)).lineTo(pt(10, 0)).lineTo(pt(10.05, 0)).bulgeTo(pt(14, 0), 2.0).lineTo(pt(20, 0));
        const Path ok = run("T3 a short line before a big arc", k, 0.1, 0.0);
        CHECK_MSG(ok.segmentCount() == 3, "T3 a short line before a big arc is absorbed backwards: " +
                                              std::to_string(ok.segmentCount()) + " segments");
    }
    // Random paths with repeated points, short steps and big arcs.
    for (long i = 0; i < count; ++i) {
        Rng r = rng.fork(12000 + static_cast<std::uint64_t>(i));
        const double scale = std::ldexp(1.0, r.range(-3, 6));
        Path p;
        p.closed = r.coin();
        const int m = r.range(3, 14);
        Point cur = pt(0, 0);
        for (int k = 0; k < m; ++k) {
            const int kind = r.range(0, 5);
            if (kind == 1)
                cur = pt(cur.x + 0.01 * scale * r.uniform(-1, 1), cur.y + 0.01 * scale * r.uniform(-1, 1));
            else if (kind > 1)
                cur = pt(cur.x + 5 * scale * r.uniform(-1, 1), cur.y + 5 * scale * r.uniform(-1, 1));
            const double bu = r.range(0, 2) == 0 ? 1.5 * r.uniform(-1, 1) : 0.0;
            p.v.push_back(Vertex{cur, bu, Tag()});
        }
        if (!p.closed)
            p.v.back().bulge = 0.0;
        run("T3 random " + std::to_string(i), p, 0.1 * scale, 0.001 * scale);
    }
    std::printf("T3 tidy: %ld cases, %ld segments of no length left\n", cases, zero);
    GUARANTEE("T3 tidy: segments of no length left [count]", static_cast<double>(zero), 0.0);
}

// ---- P25.6: simplify(Region) loses no loop by its own simplification.

void p25Features()
{
    auto ring = [](Point c, double r, int n, bool ccw) {
        std::vector<Point> p;
        for (int i = 0; i < n; ++i) {
            const double a = (ccw ? 1 : -1) * 2 * kPi * i / n;
            p.push_back(pt(c.x + r * std::cos(a), c.y + r * std::sin(a)));
        }
        return polyline(p, true);
    };
    // A plate with a small hole, and a big hole with a small island in it.
    const Region R = makeRegion(Paths{rect(0, 0, 20, 20), ring(pt(5, 5), 0.3, 40, false), ring(pt(14, 14), 4, 80, false),
                                      ring(pt(14, 14), 0.35, 40, true)});
    long lost = 0;
    Rng rng(77);
    for (const double tol : {0.1, 0.5, 1.0})
        for (const Bias bias : {Bias::Either, Bias::Shrink, Bias::Grow}) {
            regionCase("P25.6 small hole and island at tol " + std::to_string(tol), R, tol, bias, rng);
            const Region S = simplify(R, tol, bias);
            const bool hole = locate(S, pt(5, 5), 0.0) == Location::Outside;
            const bool island = locate(S, pt(14, 14), 0.0) == Location::Inside;
            CHECK_MSG(hole && island && S.size() == R.size(),
                      "P25.6 at tol " + std::to_string(tol) + ": the small hole and island stay");
            lost += (hole ? 0 : 1) + (island ? 0 : 1);
        }
    std::printf("P25.6 small hole and island, tol 0.1 to 1, three biases: %ld lost\n", lost);
    GUARANTEE("P25.6 simplify(Region): holes and islands lost by their own simplification [count]",
              static_cast<double>(lost), 0.0);
}

// ---- T2: the domain and a tolerance of 0.

void t2Domain()
{
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const Path sq = rect(0, 0, 1, 1);
    for (const double bad : {nan, -1.0, kInf, 0x1p+251}) {
        CHECK_MSG(simplify(sq, bad).empty(), "T2 simplify refuses a tol outside [0, 2^250]");
        CHECK_MSG(fitArcs(square40(), true, bad).empty(), "T2 fitArcs refuses a tol outside [0, 2^250]");
        CHECK_MSG(tidy(sq, bad, 0.0).empty() && tidy(sq, 0.0, bad).empty(), "T2 tidy refuses outside [0, 2^250]");
        Report rep;
        const Region r = simplify(makeRegion(sq), bad, Bias::Either, Options(), &rep);
        CHECK_MSG(r.empty() && r.status() == Status::InvalidInput && rep.status == Status::InvalidInput,
                  "T2 simplify(Region) refuses a tol outside [0, 2^250]");
    }
    Path far;
    far.moveTo(pt(0, 0)).lineTo(pt(0x1p+251, 0)).lineTo(pt(0, 1));
    CHECK_MSG(simplify(far, 1.0).empty() && tidy(far, 1.0, 1.0).empty(), "T2 a path outside the domain is refused");
    std::vector<Point> nanPts = square40();
    nanPts[3].x = nan;
    CHECK_MSG(fitArcs(nanPts, true, 0.1).empty(), "T2 fitArcs refuses a point that is not finite");
    // tol 0: exactly collinear vertices go, nothing else.
    Path line;
    line.moveTo(pt(0, 0)).lineTo(pt(1, 0)).lineTo(pt(2, 0)).lineTo(pt(3, 1e-300)).lineTo(pt(4, 0));
    const Path s0 = simplify(line, 0.0);
    CHECK_MSG(s0.v.size() == 4, "T2 simplify at tol 0 removes exactly collinear vertices only");
    const Path f0 = fitArcs(square40(), true, 0.0);
    CHECK_MSG(f0.segmentCount() == 4, "T2 fitArcs at tol 0: the square is 4 lines (collinear points exactly)");
    CHECK_MSG(sameBits(tidy(sq, 0.0, 0.0), sq), "T2 tidy at 0 and 0 changes nothing");
    CHECK_MSG(simplify(Path(), 1.0).empty() && fitArcs(std::vector<Point>(), false, 1.0).empty() &&
                  tidy(Path(), 1.0, 1.0).empty() && simplify(Region(), 1.0).empty(),
              "T2 empty in, empty out");
}

void run(std::uint64_t seed, long count, bool longRun)
{
    // The default suite: 300 cases a family (count sizes the flatten tests there); the long
    // test: count cases a family.
    const long n = longRun ? count : 300;
    const auto t0 = Clock::now();
    Rng rng(seed ^ 0x5111u);
    const std::vector<Drawing> ds = birds();
    p24Fixed();
    p24Random(rng, n);
    p24Drawings(ds, longRun);
    p25Paths(rng, n);
    p25Drawings(ds, longRun);
    p25Offset(ds, longRun);
    p25Regions(rng, n / 15, ds);
    p25Features();
    t1Tidy(rng, n, ds);
    t2Domain();
    t3Tidy(rng, n);
    std::printf("fitArcs, simplify and tidy tests: %.1f s\n", since(t0));
}

} // namespace stage11
