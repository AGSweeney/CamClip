// G-code Trim: boundary sources and the region. SPDX-License-Identifier: MIT

#include "boundary.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <map>
#include <set>
#include <utility>


namespace gt {

using namespace camclip;

namespace {

Point pt(double x, double y)
{
    Point p;
    p.x = x;
    p.y = y;
    return p;
}

std::string str(double v, int decimals) { return formatNumber(v, decimals); }

} // namespace

// ---- XY geometry ---------------------------------------------------------------------------

bool xyFeedPath(const Block& b, Path& out)
{
    out = Path();
    if (!b.isMove || b.machineMove || b.unsupported || !b.start.knownXY() || !b.end.knownXY())
        return false;
    if (b.motion == Motion::Feed) {
        out.moveTo(pt(b.start.x, b.start.y)).lineTo(pt(b.end.x, b.end.y));
        return true;
    }
    if ((b.motion == Motion::CW || b.motion == Motion::CCW) && b.plane == Plane::XY
        && b.haveCentre) {
        out.moveTo(pt(b.start.x, b.start.y))
            .arcTo(pt(b.end.x, b.end.y), pt(b.cx, b.cy), b.motion == Motion::CW);
        return out.v.size() >= 2;
    }
    return false;
}

bool xyMovePath(const Block& b, Path& out)
{
    if (xyFeedPath(b, out))
        return true;
    out = Path();
    if (!b.isMove || b.machineMove || !b.start.knownXY() || !b.end.knownXY())
        return false;
    out.moveTo(pt(b.start.x, b.start.y)).lineTo(pt(b.end.x, b.end.y));
    return true;
}

// ---- DXF -----------------------------------------------------------------------------------

bool loadDxf(const std::string& fileName, DxfBoundary& out, std::string* error)
{
    out = DxfBoundary();
    out.fileName = fileName;
    if (!test::readDxf(fileName, out.drawing, error))
        return false;
    std::set<std::string> layers;
    for (const test::DxfContour& c : out.drawing.contours) {
        if (c.path.closed)
            layers.insert(c.layer);
        else
            ++out.openChains;
    }
    out.layers.assign(layers.begin(), layers.end());
    return true;
}

double dxfScale(const DxfBoundary& dxf, Units programUnits, UnitChoice choice, std::string* note)
{
    const double progMm = programUnits == Units::Inch ? 25.4 : 1.0;
    double drawMm = 1.0;
    std::string how;
    switch (choice) {
    case UnitChoice::MM: drawMm = 1.0; how = "mm (override)"; break;
    case UnitChoice::Inch: drawMm = 25.4; how = "inch (override)"; break;
    case UnitChoice::Auto:
        if (dxf.drawing.unitsStated) {
            drawMm = dxf.drawing.toMm;
            how = "$INSUNITS " + std::to_string(dxf.drawing.insunits) + " ("
                  + (drawMm == 1.0 ? std::string("mm")
                     : drawMm == 25.4 ? std::string("inch")
                                      : formatFeed(drawMm) + " mm")
                  + ")";
        } else {
            drawMm = progMm;
            how = "not stated in the DXF; taken as the program units";
        }
        break;
    }
    if (note)
        *note = how;
    return drawMm / progMm;
}

// ---- Chains --------------------------------------------------------------------------------

std::vector<Chain> findChains(const Program& prog, double tol)
{
    std::vector<Chain> chains;
    const double cell = std::max(tol, 1e-12) * 4.0;
    using Key = std::pair<std::int64_t, std::int64_t>;
    auto keyOf = [cell](Point p) {
        return Key(static_cast<std::int64_t>(std::floor(p.x / cell)),
                   static_cast<std::int64_t>(std::floor(p.y / cell)));
    };

    struct Elem {
        int  block;
        Path path;
    };
    std::vector<Elem> run;

    auto flush = [&]() {
        std::map<Key, std::vector<std::size_t>> starts;
        std::size_t from = 0;
        for (std::size_t j = 0; j < run.size(); ++j) {
            const Point s = run[j].path.v.front().p;
            starts[keyOf(s)].push_back(j);
            const Point e = run[j].path.v.back().p;
            const Key k = keyOf(e);
            std::size_t best = run.size();
            for (std::int64_t dx = -1; dx <= 1; ++dx)
                for (std::int64_t dy = -1; dy <= 1; ++dy) {
                    auto it = starts.find(Key(k.first + dx, k.second + dy));
                    if (it == starts.end())
                        continue;
                    for (std::size_t i : it->second) {
                        const Point p = run[i].path.v.front().p;
                        if (i >= from && std::hypot(p.x - e.x, p.y - e.y) <= tol)
                            best = std::min(best, i);
                    }
                }
            if (best == run.size())
                continue;
            Chain c;
            Path path;
            for (std::size_t m = best; m <= j; ++m) {
                const Path& mp = run[m].path;
                if (path.empty())
                    path.moveTo(mp.v.front().p);
                for (std::size_t s = 0; s + 1 < mp.v.size(); ++s)
                    path.bulgeTo(mp.v[s + 1].p, mp.v[s].bulge);
                c.blocks.push_back(run[m].block);
            }
            // Close exactly on the first point.
            path.v.back().p = path.v.front().p;
            if (path.v.size() > 2 || (path.v.size() == 2 && path.v[0].bulge != 0.0)) {
                path.close();
                const double len = length(path);
                if (len > 0.0 && std::fabs(area(path)) > tol * len) {
                    c.path = path;
                    c.length = len;
                    c.firstLine = prog.blocks[static_cast<std::size_t>(c.blocks.front())].line;
                    c.lastLine = prog.blocks[static_cast<std::size_t>(c.blocks.back())].line;
                    c.z = prog.blocks[static_cast<std::size_t>(c.blocks.front())].end.z;
                    chains.push_back(c);
                }
            }
            from = j + 1;
            starts.clear();
        }
        run.clear();
    };

    for (std::size_t i = 0; i < prog.blocks.size(); ++i) {
        const Block& b = prog.blocks[i];
        if (!b.isMove)
            continue;                       // comments, feeds, modes: do not break a run
        Path p;
        const bool feed = xyFeedPath(b, p) && b.start.kz && b.end.kz && b.start.z == b.end.z;
        const bool hasLength = feed && length(p) > 0.0;
        if (!feed) {
            flush();
            continue;
        }
        if (!hasLength)
            continue;
        if (!run.empty()) {
            const Block& prev = prog.blocks[static_cast<std::size_t>(run.back().block)];
            if (prev.end.z != b.start.z)
                flush();
        }
        run.push_back({static_cast<int>(i), p});
    }
    flush();
    return chains;
}

int chainOfLine(const std::vector<Chain>& chains, int line)
{
    for (std::size_t c = 0; c < chains.size(); ++c)
        if (line >= chains[c].firstLine && line <= chains[c].lastLine)
            return static_cast<int>(c);
    return -1;
}

// ---- Shapes --------------------------------------------------------------------------------

bool shapePath(const Shape& s, Path& out, std::string* error)
{
    out = Path();
    if (s.kind == Shape::Rect) {
        if (!(s.c > 0.0) || !(s.d > 0.0)) {
            if (error)
                *error = "rectangle needs a positive width and height";
            return false;
        }
        out = rect(s.a, s.b, s.a + s.c, s.b + s.d);
        return true;
    }
    if (!(s.c > 0.0)) {
        if (error)
            *error = "circle needs a positive radius";
        return false;
    }
    out = circle(pt(s.a, s.b), s.c);
    return true;
}

std::string shapeLabel(const Shape& s, int decimals)
{
    if (s.kind == Shape::Rect)
        return "Rect x " + str(s.a, decimals) + " y " + str(s.b, decimals) + " w "
               + str(s.c, decimals) + " h " + str(s.d, decimals);
    return "Circle at " + str(s.a, decimals) + ", " + str(s.b, decimals) + " r "
           + str(s.c, decimals);
}

// ---- The region ----------------------------------------------------------------------------

namespace {

// The loops are taken as simple and as not crossing one another (nest() reports crossing and
// duplicate loops, which are refused here); outer loops are turned counter-clockwise and holes
// clockwise by their depth in the nest() tree, and makeRegion with the non-zero rule builds the
// region, so each hole cuts out of the loop around it.
Region assembleRegion(const Paths& loops, const Nesting& nesting)
{
    Paths oriented;
    oriented.reserve(loops.size());
    for (std::size_t i = 0; i < loops.size(); ++i) {
        const Path ccw = orientedCounterClockwise(loops[i]);
        oriented.push_back((nesting.depth[i] % 2) == 0 ? ccw : reversed(ccw));
    }
    return makeRegion(oriented, FillRule::NonZero);
}

} // namespace

Boundary buildBoundary(std::vector<BoundaryLoop> loops)
{
    Boundary out;
    out.loops = std::move(loops);
    if (out.loops.empty()) {
        out.error = "No boundary loop selected";
        return out;
    }
    Paths paths;
    for (const BoundaryLoop& l : out.loops) {
        if (!inDomain(l.path)) {
            out.error = "Loop '" + l.label + "' is degenerate or outside the input domain";
            return out;
        }
        paths.push_back(l.path);
    }
    const Nesting n = nest(paths);
    out.depth = n.depth;
    for (std::size_t i = 0; i < paths.size(); ++i) {
        if (n.duplicateOf[i] >= 0) {
            out.error = "Loops '" + out.loops[static_cast<std::size_t>(n.duplicateOf[i])].label
                        + "' and '" + out.loops[i].label + "' are the same loop";
            return out;
        }
    }
    for (std::size_t i = 0; i < paths.size(); ++i) {
        if (n.crossing[i]) {
            std::string other;
            for (std::size_t j = 0; j < paths.size(); ++j)
                if (j != i && n.crossing[j]) {
                    other = out.loops[j].label;
                    break;
                }
            out.error = "Loop '" + out.loops[i].label + "' crosses loop '" + other
                        + "' (overlapping loops are not supported yet)";
            return out;
        }
    }
    out.region = assembleRegion(paths, n);
    if (out.region.empty() || out.region.status() == Status::InvalidInput)
        out.error = "The loops do not make a valid region";
    return out;
}

} // namespace gt
