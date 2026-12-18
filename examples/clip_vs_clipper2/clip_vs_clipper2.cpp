// CamClip v1. SPDX-License-Identifier: MIT
//
// Example: clip wavy arc toolpaths against a pocket, once with CamClip (arc-native) and once
// with Clipper2 (on flattened geometry), and write a self-contained HTML page that shows both
// results side by side, with the measured size, end error, path deviation and time.
//
// Usage: clip_vs_clipper2 [out.html] [template.html]
//   out.html       default clip_vs_clipper2.html in the current directory
//   template.html  default page.html next to this source (CAMCLIP_EXAMPLE_TEMPLATE)

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iterator>
#include <sstream>
#include <string>
#include <vector>

#include "camclip/camclip.h"
#include "clipper_oracle.h"

using namespace camclip;
using Clock = std::chrono::steady_clock;

namespace {

std::string num(double v)
{
    char buf[40];
    std::snprintf(buf, sizeof buf, "%.17g", v);
    return buf;
}

std::string pathJson(const Path& p)
{
    std::string s = std::string("{\"closed\":") + (p.closed ? "true" : "false") + ",\"v\":[";
    for (std::size_t i = 0; i < p.v.size(); ++i)
        s += (i ? ",[" : "[") + num(p.v[i].p.x) + "," + num(p.v[i].p.y) + "," + num(p.v[i].bulge) + "]";
    return s + "]}";
}

std::string ringJson(const std::vector<Point>& r)
{
    std::string s = "[";
    for (std::size_t i = 0; i < r.size(); ++i)
        s += (i ? ",[" : "[") + num(r[i].x) + "," + num(r[i].y) + "]";
    return s + "]";
}

template <class T, class F>
std::string listJson(const std::vector<T>& items, F f)
{
    std::string s = "[";
    for (std::size_t i = 0; i < items.size(); ++i)
        s += (i ? "," : "") + f(items[i]);
    return s + "]";
}

// Pocket: rounded rectangle 120 x 70 mm, corner radius 12; a round hole; a slot.
Region pocket()
{
    const double q = std::tan(std::atan(1.0) / 2.0);   // bulge of a quarter turn
    Path outer;
    outer.moveTo({12, 0}).lineTo({108, 0}).bulgeTo({120, 12}, q).lineTo({120, 58}).bulgeTo({108, 70}, q)
         .lineTo({12, 70}).bulgeTo({0, 58}, q).lineTo({0, 12}).bulgeTo({12, 0}, q).close();
    Path hole;
    hole.moveTo({26, 35}).arcTo({26, 35}, {40, 35}, false).close();
    Path slot;
    slot.moveTo({72, 41}).lineTo({100, 41}).bulgeTo({100, 55}, 1).lineTo({72, 55}).bulgeTo({72, 41}, 1).close();
    const Paths loops{outer, hole, slot};
    return makeRegion(loops, FillRule::EvenOdd);   // the hole and the slot lie inside the outer loop
}

// Toolpaths: 13 rows, each 8 arcs of alternating bend, x from -8 to 128.
Paths toolpaths()
{
    Paths tools;
    for (int k = 0; k < 13; ++k) {
        const double y = 2.5 + 5.4 * k;
        Path p;
        p.moveTo({-8, y});
        double x = -8;
        for (int j = 0; j < 8; ++j) {
            x += 17;
            p.bulgeTo({x, y}, (j % 2) ? -0.28 : 0.28);
        }
        tools.push_back(p);
    }
    return tools;
}

// One comparison at one chord tolerance, as a JSON object.
std::string compare(const Region& region, const Paths& tools, double chordTol)
{
    const int precision = 4;   // Clipper2 decimal places: a 0.1 um grid in mm
    const int reps = 50;

    std::vector<ClipPiece> cc;
    auto t0 = Clock::now();
    for (int r = 0; r < reps; ++r)
        cc = clipOpen(tools, region);
    const double ccMs = std::chrono::duration<double, std::milli>(Clock::now() - t0).count() / reps;
    Paths inside;
    for (const ClipPiece& c : cc)
        if (c.side != Side::Outside)
            inside.push_back(c.path);

    // Clipper2 needs polylines; the flattening is in its time, as an application pays it.
    test::Rings c2;
    std::vector<std::vector<Point>> regionFlat;
    t0 = Clock::now();
    for (int r = 0; r < reps; ++r) {
        regionFlat = flatten(region, chordTol);
        test::Rings toolFlat;
        for (const Path& p : tools)
            toolFlat.push_back(flatten(p, chordTol));
        c2 = test::c2ClipOpen(test::C2Op::Intersection, toolFlat, regionFlat, test::C2Fill::EvenOdd, precision);
    }
    const double c2Ms = std::chrono::duration<double, std::milli>(Clock::now() - t0).count() / reps;

    // End error: distance of a cut point from the true pocket edge (CamClip's exact query).
    // Path deviation: distance of the middle of each Clipper2 chord from the true toolpaths.
    double ccEnd = 0, c2End = 0, c2Dev = 0;
    Point worst{0, 0};
    std::size_t ccSegs = 0, ccArcs = 0, c2Pts = 0, flatPts = 0;
    for (const Path& p : inside) {
        ccSegs += p.segmentCount();
        for (std::size_t s = 0; s < p.segmentCount(); ++s)
            ccArcs += p.isArc(s) ? 1u : 0u;
        ccEnd = std::max(ccEnd, std::max(distance(region, p.v.front().p), distance(region, p.v.back().p)));
    }
    for (const auto& r : c2) {
        c2Pts += r.size();
        for (const Point& e : {r.front(), r.back()}) {
            const double d = distance(region, e);
            if (d > c2End) {
                c2End = d;
                worst = e;
            }
        }
        for (std::size_t i = 0; i + 1 < r.size(); ++i) {
            const Point m{(r[i].x + r[i + 1].x) / 2, (r[i].y + r[i + 1].y) / 2};
            double d = 1e300;
            for (const Path& t : tools)
                d = std::min(d, distance(t, m));
            c2Dev = std::max(c2Dev, d);
        }
    }
    for (const auto& r : regionFlat)
        flatPts += r.size();

    std::ostringstream o;
    o << "{\"chordTol\":" << num(chordTol) << ",\"precision\":" << precision
      << ",\"stats\":{\"ccPieces\":" << inside.size() << ",\"ccSegs\":" << ccSegs << ",\"ccArcs\":" << ccArcs
      << ",\"ccMs\":" << num(ccMs) << ",\"ccEndErr\":" << num(ccEnd) << ",\"c2Pieces\":" << c2.size()
      << ",\"c2Pts\":" << c2Pts << ",\"c2Ms\":" << num(c2Ms) << ",\"c2EndErr\":" << num(c2End)
      << ",\"c2Dev\":" << num(c2Dev) << ",\"worstX\":" << num(worst.x) << ",\"worstY\":" << num(worst.y)
      << ",\"regionSegs\":" << region.segmentCount() << ",\"regionFlatPts\":" << flatPts
      << ",\"c2Version\":\"" << test::c2Version() << "\"}"
      << ",\"region\":" << listJson(region.paths(), pathJson)
      << ",\"regionFlat\":" << listJson(regionFlat, ringJson)
      << ",\"tools\":" << listJson(tools, pathJson)
      << ",\"cc\":" << listJson(inside, pathJson)
      << ",\"c2\":" << listJson(c2, ringJson) << "}";
    return o.str();
}

} // namespace

int main(int argc, char** argv)
{
    const std::string out = argc > 1 ? argv[1] : "clip_vs_clipper2.html";
    const std::string tpl = argc > 2 ? argv[2] : CAMCLIP_EXAMPLE_TEMPLATE;

    std::ifstream in(tpl, std::ios::binary);
    if (!in) {
        std::fprintf(stderr, "cannot read the page template %s\n", tpl.c_str());
        return 1;
    }
    std::string page((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    const std::string mark = "/*CAMCLIP_DATA*/null";
    const std::size_t at = page.find(mark);
    if (at == std::string::npos) {
        std::fprintf(stderr, "the template %s has no %s marker\n", tpl.c_str(), mark.c_str());
        return 1;
    }

    const Region region = pocket();
    const Paths tools = toolpaths();
    std::string data = "{";
    const char* tols[] = {"0.1", "0.01", "0.001"};
    for (int i = 0; i < 3; ++i) {
        data += std::string(i ? "," : "") + "\"" + tols[i] + "\":" + compare(region, tools, std::atof(tols[i]));
        std::printf("chord tolerance %s mm done\n", tols[i]);
    }
    data += "}";
    page.replace(at, mark.size(), data);

    std::ofstream os(out, std::ios::binary);
    os << page;
    if (!os) {
        std::fprintf(stderr, "cannot write %s\n", out.c_str());
        return 1;
    }
    std::printf("wrote %s\n", out.c_str());
    return 0;
}
