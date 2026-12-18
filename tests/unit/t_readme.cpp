// CamClip v1. SPDX-License-Identifier: MIT
//
// The examples of README.md compile and do what the README says.
// Every ```cpp block of README.md appears in this file line for line (blank lines and the
// indentation aside): the test reads both files and checks that, so a README example that is
// edited without this file fails here. Each block is followed by checks of what its comments
// promise.

#include <camclip/camclip.h>
using namespace camclip;

#include <cmath>
#include <cstdio>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include "check.h"
#include "gen.h"

// ---- Quick start. The README's program, with its main renamed so that this file keeps its own.
// Its headers are included above, so the includes in the block change nothing.
int quickStart();
#define main quickStart
#include <camclip/camclip.h>
#include <cstdio>
using namespace camclip;

int main()
{
    // A 60 x 40 plate whose right end is a half circle, with a 10 mm bore.
    Path plate;
    plate.moveTo({0, 0}).lineTo({60, 0}).bulgeTo({60, 40}, 1.0).lineTo({0, 40}).close();
    Region part = makeRegion({plate, reversed(circle({20, 20}, 5))});

    // The centre path of a 6 mm cutter outside the part: 3 mm out, never closer.
    Region toolpath = offset(part, 3.0);
    if (toolpath.status() != Status::Ok) return 1;

    for (const Contour& loop : toolpath.contours()) {
        const Point s = loop.path.v[0].p;
        std::printf("G0 X%.4f Y%.4f\n", s.x, s.y); // rapid to the start of the loop
        for (std::size_t i = 0; i < loop.path.segmentCount(); ++i) {
            const Point end = loop.path.v[(i + 1) % loop.path.v.size()].p;
            ArcInfo arc;
            if (arcOf(loop.path, i, arc))          // a true arc: G2/G3 with its centre
                std::printf("%s X%.4f Y%.4f I%.4f J%.4f\n", arc.sweep < 0 ? "G2" : "G3", end.x,
                            end.y, arc.centre.x - arc.start.x, arc.centre.y - arc.start.y);
            else                                   // a line
                std::printf("G1 X%.4f Y%.4f\n", end.x, end.y);
        }
    }
    return 0;
}
#undef main

namespace {

// What the README says of the quick start's output: a G0 to the start of each of the two loops,
// six segments around the plate (three of them arcs: two corner arcs of radius 3 and the end arc
// of radius 23) and two half arcs of radius 2 in the bore.
void quickStartOutput()
{
    CHECK(quickStart() == 0);
    Path plate;
    plate.moveTo({0, 0}).lineTo({60, 0}).bulgeTo({60, 40}, 1.0).lineTo({0, 40}).close();
    const Region toolpath = offset(makeRegion({plate, reversed(circle({20, 20}, 5))}), 3.0);
    CHECK(toolpath.status() == Status::Ok && toolpath.contours().size() == 2);
    std::vector<double> outerArcs, boreArcs;
    std::size_t outerLines = 0, boreLines = 0;
    for (const Contour& loop : toolpath.contours())
        for (std::size_t i = 0; i < loop.path.segmentCount(); ++i) {
            ArcInfo arc;
            const bool isArc = arcOf(loop.path, i, arc);
            if (loop.isHole()) {
                if (isArc) boreArcs.push_back(arc.radius); else ++boreLines;
            } else {
                if (isArc) outerArcs.push_back(arc.radius); else ++outerLines;
            }
        }
    CHECK(outerLines == 3 && outerArcs.size() == 3);
    CHECK(boreLines == 0 && boreArcs.size() == 2);
    std::size_t r3 = 0, r23 = 0;
    for (double r : outerArcs) {
        if (std::fabs(r - 3.0) < 1e-6) ++r3;
        if (std::fabs(r - 23.0) < 1e-6) ++r23;
    }
    CHECK(r3 == 2 && r23 == 1);
    for (double r : boreArcs)
        CHECK_NEAR(r, 2.0, 1e-6);
}

const double kPi = 3.14159265358979323846;

void tour()
{
    // ---- Paths and regions
    // A 100 x 60 plate with rounded corners and two holes, in millimetres.
    Path plate = roundedRect({50, 30}, 50, 30, 5);
    Path hole1 = circle({25, 30}, 8);
    Path hole2;
    hole2.moveTo({60, 20}).lineTo({85, 20}).bulgeTo({85, 40}, 1.0).lineTo({60, 40}).close();
    Region part = makeRegion({plate, reversed(hole1), reversed(hole2)});
    // part.status() == Status::Ok; part.size() == 3: one outer loop, two holes
    CHECK(part.status() == Status::Ok && part.size() == 3);
    CHECK(part[0].depth == 0 && part[1].isHole() && part[2].isHole());
    const double plateArea = 100.0 * 60.0 - (4.0 - kPi) * 25.0;
    const double holes = kPi * 64.0 + 25.0 * 20.0 + kPi * 100.0 / 2.0;
    CHECK_NEAR(part.area(), plateArea - holes, 1e-9);

    // ---- Booleans
    Region stock = makeRegion(rect(0, 0, 120, 80));
    Region pocket = makeRegion(circle({60, 40}, 25));
    Region left = subtract(stock, pocket);            // the stock with a round hole
    Region both = unite(pocket, makeRegion(rect(50, 30, 110, 50)));
    double overlap = intersectionArea(stock, pocket); // pi * 25^2
    CHECK(left.size() == 2 && left[1].isHole());
    CHECK_NEAR(left.area(), 120.0 * 80.0 - kPi * 625.0, 1e-9);
    CHECK(both.size() == 1 && both.area() > kPi * 625.0);
    CHECK_NEAR(overlap, kPi * 625.0, 1e-9);

    // ---- Offsets
    Region grown = offset(part, 3.0);                 // 3 mm outside, round corners
    Region shrunk = offset(part, -1.5);               // 1.5 mm inside
    OffsetOptions sharp;
    sharp.join = JoinType::Miter;
    sharp.miterLimit = 2.0;
    Region mitred = offset(part, 2.0, sharp);
    std::vector<Region> rings = offsetRings(pocket, 1.0, 2.0);   // a pocket ladder: 1, 3, 5, ... mm in
    bool roomForTool = isThickerThan(pocket, 6.0);                // a 6 mm tool fits somewhere
    CHECK(grown.status() == Status::Ok && grown.area() > part.area());
    CHECK(shrunk.status() == Status::Ok && shrunk.area() < part.area());
    CHECK(mitred.status() == Status::Ok && mitred.area() > part.area());
    CHECK(rings.size() == 12);   // radii 24, 22, ..., 2: a ring at 25 mm in is empty
    CHECK_NEAR(rings[0].area(), kPi * 24.0 * 24.0, 1e-4);
    CHECK(roomForTool && !isThickerThan(pocket, 51.0));

    // ---- Open paths
    Path cut;
    cut.moveTo({0, 0}).lineTo({40, 0}).bulgeTo({60, 20}, 0.41421356237309503).lineTo({60, 50});
    Region kerf = offsetOpen(cut, 1.5);        // everything within 1.5 mm of the cut, round ends
    SideOffset right = offsetSide(cut, -3.0);  // the tool centre 3 mm right of the cut
    // right.pieces: open paths in the direction of the cut
    CHECK(kerf.status() == Status::Ok && kerf.size() == 1);
    CHECK_NEAR(kerf.area(), 3.0 * length(cut) + kPi * 2.25, 1e-4);
    CHECK(right.status == Status::Ok && right.pieces.size() == 1);
    CHECK_NEAR(length(right.pieces[0]), 40.0 + kPi / 2.0 * 23.0 + 30.0, 1e-5);

    // ---- Clipping
    Paths toolpaths = {polyline({{-10, 40}, {130, 40}}, false)};
    std::vector<ClipPiece> pieces = clipOpen(toolpaths, left);
    for (const ClipPiece& p : pieces)
        if (p.side == Side::Inside) { /* cut here, from p.s0 to p.s1 along the path */ }
    bool safe = avoids(polyline({{0, 90}, {120, 90}}, false), stock);   // a rapid above the stock
    std::vector<Interval> spans = levelIntervalsY(left, 40.0);           // a raster line at y = 40
    Box box = boundsInWindow(left, Box{0, 0, 60, 80});
    CHECK(pieces.size() == 5);   // outside, inside, outside (the hole), inside, outside
    CHECK(pieces[1].side == Side::Inside && pieces[2].side == Side::Outside && pieces[3].side == Side::Inside);
    CHECK_NEAR(pieces[1].s0, 10.0, 1e-9);
    CHECK_NEAR(pieces[1].s1, 45.0, 1e-9);
    CHECK(safe && !avoids(polyline({{0, 70}, {120, 70}}, false), stock));
    CHECK(spans.size() == 2);
    CHECK_NEAR(spans[0].hi, 35.0, 1e-9);
    CHECK_NEAR(spans[1].lo, 85.0, 1e-9);
    CHECK(box.xmin == 0 && box.ymin == 0 && box.xmax == 60 && box.ymax == 80);

    // ---- Sweep
    Region tool = makeRegion(circle({0, 0}, 3));
    Path move = polyline({{10, 10}, {50, 25}}, false);
    Region swept = sweep(tool, move);             // the area the tool covers along the move
    Region remaining = subtract(stock, swept);
    CHECK(swept.status() == Status::Ok);
    CHECK_NEAR(swept.area(), 6.0 * std::hypot(40.0, 15.0) + kPi * 9.0, 1e-4);
    CHECK_NEAR(remaining.area(), stock.area() - swept.area(), 1e-4);

    // ---- Queries
    Location where = locate(part, {10, 10}, 1e-6);       // Inside, Outside or OnBoundary
    Nearest n = nearest(part, {-5, 30});                 // n.point, n.distance, n.path, n.seg
    double gap = distance(part, {-5, 30});
    Locator index(part);                                 // many queries on one region
    bool clear = !index.anyCloser({-5, 30}, 2.0);
    Nesting tree = nest({plate, hole1, hole2});          // containment of loops as given
    CHECK(where == Location::Inside && locate(part, {25, 30}, 1e-6) == Location::Outside);
    CHECK(locate(part, {0, 30}, 1e-6) == Location::OnBoundary);
    CHECK(n.path == 0);
    CHECK_NEAR(n.point.x, 0.0, 1e-12);
    CHECK_NEAR(n.point.y, 30.0, 1e-12);
    CHECK_NEAR(gap, 5.0, 1e-12);
    CHECK(clear && index.anyCloser({-5, 30}, 6.0));
    CHECK(tree.parent[0] == -1 && tree.parent[1] == 0 && tree.parent[2] == 0 && tree.depth[2] == 1);

    // ---- Measures
    double a = area(plate), L = length(plate);
    Box b = bounds(plate);
    Point mid = pointAt(plate, L / 2);
    std::vector<Path> halves = splitAt(cut, length(cut) / 2);
    ArcInfo arc;
    if (arcOf(cut, 1, arc)) { /* arc.centre, arc.radius, arc.sweep: for G2 and G3 */ }
    CHECK_NEAR(a, plateArea, 1e-9);
    CHECK_NEAR(L, 2.0 * 90.0 + 2.0 * 50.0 + 2.0 * kPi * 5.0, 1e-9);
    CHECK(b.xmin == 0 && b.ymin == 0 && b.xmax == 100 && b.ymax == 60);
    CHECK(std::isfinite(mid.x) && halves.size() == 2);
    CHECK_NEAR(length(halves[0]), length(cut) / 2, 1e-9);
    CHECK(arcOf(cut, 1, arc) && std::fabs(arc.radius - 20.0) < 1e-12 && arc.sweep > 0);

    // ---- Polylines
    std::vector<Point> chords = flatten(cut, 0.01);              // chords within 0.01 mm
    Path fitted = fitArcs(chords, false, 0.01);                   // lines and arcs within 0.01 mm
    Path fewer = simplify(fitted, 0.05);                          // fewer segments, within 0.05 mm
    Path neat = tidy(fewer, 0.1, 0.001);                          // no segment under 0.1 mm
    Region coarse = simplify(part, 0.05, Bias::Grow);             // contains the part
    CHECK(chords.size() > 10 && fitted.segmentCount() <= 4 && fewer.segmentCount() <= fitted.segmentCount());
    CHECK(neat.segmentCount() <= fewer.segmentCount() && !neat.empty());
    CHECK(coarse.status() == Status::Ok && coarse.area() >= part.area() - 1e-4);

    // ---- Status
    Report report;
    Region r = offset(part, 3.0, OffsetOptions(), &report);
    if (report.status == Status::InvalidInput) { /* NaN, an infinity, or a coordinate beyond 2^250 */ }
    else if (report.status == Status::Fallback) { /* the documented safe substitute */ }
    // report.eps is the tolerance used; r.status() and r.tolerance() say the same
    CHECK(report.status == Status::Ok && r.status() == Status::Ok && report.eps == r.tolerance());
    Report bad;
    const Region refused = offset(part, std::nan(""), OffsetOptions(), &bad);
    CHECK(bad.status == Status::InvalidInput && refused.empty() && refused.status() == Status::InvalidInput);

    // ---- Tolerance
    Options opt;
    opt.eps = 1e-6;                                   // a tolerance of your own (0: automatic)
    Region merged = unite(left, both, opt);
    double e = tolerance(bounds(plate));              // the automatic eps for this work
    CHECK(merged.status() == Status::Ok && merged.tolerance() >= 1e-6 && merged.tolerance() < 2.1e-6);
    CHECK(e == std::ldexp(1.0, -26));                 // half diagonal 58.3, rounded up to 64 = 2^6
    CHECK(part.tolerance() == e);
}

// ---- The README and this file agree.

std::string readFile(const std::string& name)
{
    std::ifstream in(name, std::ios::binary);
    std::stringstream ss;
    ss << in.rdbuf();
    return ss.str();
}

std::vector<std::string> normalisedLines(const std::string& text)
{
    std::vector<std::string> out;
    std::istringstream in(text);
    std::string line;
    while (std::getline(in, line)) {
        const std::size_t a = line.find_first_not_of(" \t\r");
        if (a == std::string::npos)
            continue;
        const std::size_t b = line.find_last_not_of(" \t\r");
        out.push_back(line.substr(a, b - a + 1));
    }
    return out;
}

bool contains(const std::vector<std::string>& hay, const std::vector<std::string>& needle)
{
    if (needle.empty())
        return true;
    for (std::size_t i = 0; i + needle.size() <= hay.size(); ++i) {
        std::size_t j = 0;
        while (j < needle.size() && hay[i + j] == needle[j])
            ++j;
        if (j == needle.size())
            return true;
    }
    return false;
}

void readmeAgrees()
{
    const std::string readme = readFile(std::string(test::sourceDir()) + "/README.md");
    const std::string self = readFile(std::string(test::sourceDir()) + "/tests/unit/t_readme.cpp");
    CHECK(!readme.empty() && !self.empty());
    const std::vector<std::string> mine = normalisedLines(self);
    std::size_t blocks = 0, pos = 0;
    for (;;) {
        const std::size_t open = readme.find("```cpp", pos);
        if (open == std::string::npos)
            break;
        const std::size_t start = readme.find('\n', open);
        const std::size_t close = readme.find("```", start);
        CHECK(start != std::string::npos && close != std::string::npos);
        if (start == std::string::npos || close == std::string::npos)
            break;
        const std::vector<std::string> block = normalisedLines(readme.substr(start + 1, close - start - 1));
        ++blocks;
        CHECK_MSG(contains(mine, block), "README.md example " + std::to_string(blocks) + " is not in t_readme.cpp: " +
                                             (block.empty() ? std::string() : block[0]));
        pos = close + 3;
    }
    std::printf("README.md: %zu C++ examples, each compiled and run here\n", blocks);
    CHECK(blocks >= 10);
}

} // namespace

int main(int argc, char** argv)
{
    test::parseArgs(argc, argv, 1, 1);
    quickStartOutput();
    tour();
    readmeAgrees();
    return test::finish();
}
