// CamClip v1. SPDX-License-Identifier: MIT
//
// Differential test against Clipper2 2.0.1:
// simplify of polylines, with Clipper2's SimplifyPaths as a
// vertex-count reference only. Clipper2's SimplifyPath removes a vertex whose distance from the
// line through its current neighbours is at most epsilon; it states no bound against the input,
// so its output is not a reference for the bound, only for the count.
//
//   DS1  CamClip's result is within tol of the input both ways, measured as
//        a Ramer-Douglas-Peucker thinning states it (every input vertex within tol of the result,
//        measured to the segments, not their lines) and the other way (every point of the result
//        within tol of the input), on the local pieces of tests/unit/polyline_oracle.h
//   DS2  the vertex counts of both, per family, printed with their ratio; Clipper2's measured
//        distance printed beside them (not a check: Clipper2 promises none)
//   DS3  CamClip never returns more vertices than it was given
//
// Families: F1 the contours of bird1 and bird2 at 0.002, 0.01 and 0.05 mm; F2 dense jittered
// star polygons (closed); F3 lathe profiles flattened densely (open); F4 pockets: the loops of a
// pocket with islands flattened and jittered.
//
// Arguments: [seed] [count] (count: cases of F2, F3 and F4 each).

#include <clipper2/clipper.h>

#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "camclip/polyline.h"
#include "camclip/types.h"
#include "check.h"
#include "dxfmin.h"
#include "gen.h"
#include "../unit/polyline_oracle.h"

using namespace camclip;
using namespace camclip::test;

namespace {

using polyref::Local;
using polyref::localHausdorff;

Point pt(double x, double y)
{
    Point p;
    p.x = x;
    p.y = y;
    return p;
}

struct Family {
    std::string name;
    long cases = 0;
    std::size_t in = 0, cc = 0, c2 = 0;      // vertices: input, CamClip, Clipper2
    double c2Worst = 0.0;                    // Clipper2's largest distance, in units of tol
};

void oneCase(Family& f, const std::vector<Point>& pts, bool closed, double tol)
{
    const Path in = polyline(pts, closed);
    const Path out = simplify(in, tol);
    const Local L = localHausdorff(in, out, 8);
    CHECK_MSG(L.mapped, f.name + ": the result's vertices are input vertices, in order");
    GUARANTEE("DS1 CamClip: every input vertex within tol of the result, to segments [of tol]",
              static_cast<double>(L.toOut) / tol, 1.0);
    GUARANTEE("DS1 CamClip: every result point within tol of the input [of tol]",
              static_cast<double>(L.toIn) / tol, 1.0);
    CHECK_MSG(out.v.size() <= in.v.size(), f.name + ": DS3 no more vertices than the input");

    Clipper2Lib::PathsD c2in(1);
    for (const Point& p : pts)
        c2in[0].push_back(Clipper2Lib::PointD(p.x, p.y));
    const Clipper2Lib::PathsD c2out = Clipper2Lib::SimplifyPaths(c2in, tol, closed);
    std::vector<Point> back;
    for (const Clipper2Lib::PointD& p : c2out[0])
        back.push_back(pt(p.x, p.y));
    const Path c2path = polyline(back, closed);
    const Local C = localHausdorff(in, c2path, 8);
    if (C.mapped)
        f.c2Worst = std::fmax(f.c2Worst, static_cast<double>(std::fmax(C.toOut, C.toIn)) / tol);
    ++f.cases;
    f.in += in.v.size();
    f.cc += out.v.size();
    f.c2 += back.size();
}

void print(const Family& f)
{
    std::printf("DS2 %-28s %5ld cases: input %8zu vertices, CamClip %7zu, Clipper2 %7zu (ratio %.3f); "
                "Clipper2's largest distance %.3g tol\n",
                f.name.c_str(), f.cases, f.in, f.cc, f.c2, f.c2 ? static_cast<double>(f.cc) / static_cast<double>(f.c2) : 0.0, f.c2Worst);
}

std::vector<Point> jittered(const Path& p, double e, double jitter, Rng& rng)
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

} // namespace

int main(int argc, char** argv)
{
    const Args args = parseArgs(argc, argv, 11, 200);
    Rng rng(args.seed);

    for (const char* file : {"bird1.dxf", "bird2.dxf"}) {
        const std::string path = std::string(sampleDir()) + "/" + file;
        if (!fileExists(path.c_str())) {
            SKIP(std::string("F1: ") + path + " is missing");
            continue;
        }
        DxfDrawing dw;
        std::string error;
        if (!readDxf(path, dw, &error)) {
            CHECK_MSG(false, std::string("F1: ") + file + " not read: " + error);
            continue;
        }
        for (const double mm : {0.002, 0.01, 0.05}) {
            Family f;
            f.name = std::string("F1 ") + file + " " + std::to_string(mm).substr(0, 5) + " mm";
            for (const DxfContour& c : dw.contours) {
                bool lines = true;
                for (std::size_t i = 0; i < c.path.segmentCount(); ++i)
                    lines = lines && c.path.v[i].bulge == 0.0;
                if (!lines || c.path.v.size() < 4)
                    continue;
                std::vector<Point> pts;
                for (const Vertex& v : c.path.v)
                    pts.push_back(v.p);
                oneCase(f, pts, c.path.closed, mm / dw.toMm);
            }
            print(f);
        }
    }

    Family f2, f3, f4;
    f2.name = "F2 dense star polygons";
    f3.name = "F3 lathe profiles (open)";
    f4.name = "F4 pocket loops";
    for (long i = 0; i < args.count; ++i) {
        Rng r = rng.fork(static_cast<std::uint64_t>(i));
        const double scale = std::ldexp(1.0, r.range(-2, 6));
        const double tol = scale * std::exp(r.uniform(std::log(1e-4), std::log(1e-2)));
        const Path star = randomStarLoop(r, r.range(3, 16), pt(0, 0), 2 * scale, 8 * scale, 0.7);
        oneCase(f2, jittered(star, tol / 4, tol / 4, r), true, tol);
        const Path profile = genLatheProfile(r, r.range(2, 8), scale / 4);
        oneCase(f3, jittered(profile, tol / 4, tol / 8, r), false, tol);
        const Paths pocket = randomLoopWithHoles(r, r.range(4, 12), pt(0, 0), 10 * scale, 16 * scale, 0.5, 3);
        for (const Path& l : pocket)
            oneCase(f4, jittered(l, tol / 4, tol / 4, r), true, tol);
    }
    print(f2);
    print(f3);
    print(f4);
    return finish();
}
