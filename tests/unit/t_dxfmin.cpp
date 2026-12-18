// CamClip v1. SPDX-License-Identifier: MIT
//
// The minimal DXF reader of tests/support/dxfmin.cpp.
//
// Gate: dxfmin reads the seven fixtures of CAMCLIP_DXF_DIR and rejects
// binary.dxf. Each fixture is checked against what is in it: entity counts, chains, closure, arc directions, lengths and bounds.
// The sample drawings on Q: are read too when they are there, and compared with the entity
// counts of the same table. Cases given as text cover the rules of chaining.
//
//   D0.1  fixture lengths against their closed forms
//   D0.2  every chain is continuous: consecutive segments share one stored point (by
//         construction of Path), every arc has a finite bulge, no segment has zero length
//   D0.3  soups of lines and arcs whose ends nearly meet, in clusters of two and more ends
//         within the join tolerance: every piece is in one contour, the length changes by at
//         most twice the tolerance per joint, and no two open chains of one layer are left
//         with free ends within the tolerance (dxfmin.h)

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "check.h"
#include "dxfmin.h"
#include "gen.h"
#include "oracle.h"

using namespace camclip;
using namespace camclip::test;

namespace {

const double kPi = 3.14159265358979323846;

double length(const Path& p) { return static_cast<double>(refLength(p)); }
double area(const Path& p) { return static_cast<double>(refArea(p)); }

// Exact bounds: end points and the axis extremes of every arc that lie in its sweep.
Box bounds(const Path& path)
{
    Box b;
    bool first = true;
    auto add = [&](double x, double y) {
        if (first) {
            b.xmin = b.xmax = x;
            b.ymin = b.ymax = y;
            first = false;
        }
        b.xmin = std::fmin(b.xmin, x);
        b.xmax = std::fmax(b.xmax, x);
        b.ymin = std::fmin(b.ymin, y);
        b.ymax = std::fmax(b.ymax, y);
    };
    for (const Vertex& v : path.v)
        add(v.p.x, v.p.y);
    for (std::size_t s = 0; s < refSegmentCount(path); ++s) {
        long double cx = 0, cy = 0, r = 0, a0 = 0, sweep = 0;
        if (!refArc(path, s, cx, cy, r, a0, sweep))
            continue;
        for (int q = -8; q <= 8; ++q) {
            const long double ang = q * 1.5707963267948966192313216916397514L;
            const long double u = (ang - a0) / sweep;        // fraction of the sweep
            if (u > 0.0L && u < 1.0L)
                add(static_cast<double>(cx + r * std::cos(ang)), static_cast<double>(cy + r * std::sin(ang)));
        }
    }
    return b;
}

int arcCount(const Path& p)
{
    int n = 0;
    for (std::size_t s = 0; s < refSegmentCount(p); ++s)
        if (p.v[s].bulge != 0.0)
            ++n;
    return n;
}

// D0.2 for every contour of a drawing.
void wellFormed(const DxfDrawing& d, const std::string& name)
{
    double bad = 0.0;
    for (const DxfContour& c : d.contours) {
        const std::size_t n = refSegmentCount(c.path);
        if (n == 0)
            bad += 1.0;
        if (c.path.closed && n < 2)
            bad += 1.0;
        for (std::size_t s = 0; s < n; ++s) {
            const Vertex& a = c.path.v[s];
            const Vertex& b = c.path.v[(s + 1) % c.path.v.size()];
            if (!std::isfinite(a.p.x) || !std::isfinite(a.p.y) || !std::isfinite(a.bulge))
                bad += 1.0;
            if (a.p.x == b.p.x && a.p.y == b.p.y && !(c.fromCircle))
                bad += 1.0;
        }
    }
    GUARANTEE(("D0.2 malformed segments in " + name).c_str(), bad, 0.0);
}

std::string fixture(const char* name)
{
    return std::string(dxfDir()) + "/" + name;
}

bool readFixture(const char* name, DxfDrawing& d)
{
    std::string error;
    const bool ok = readDxf(fixture(name), d, &error);
    CHECK_MSG(ok, std::string(name) + ": " + error);
    if (ok)
        wellFormed(d, name);
    return ok;
}

// 1: chaining.dxf. 3 LINE and 1 ARC with 0.03 gaps that chain into one loop.
void chainedLoop(const DxfDrawing& d, const std::string& src)
{
    CHECK_MSG(d.contours.size() == 1, src + ": " + std::to_string(d.contours.size()) + " contours");
    if (d.contours.size() != 1)
        return;
    const DxfContour& k = d.contours[0];
    CHECK_MSG(k.path.closed, src + ": closed");
    CHECK_MSG(refSegmentCount(k.path) == 4, src + ": 4 segments");
    CHECK_MSG(arcCount(k.path) == 1, src + ": one arc");
    CHECK(k.pieces == 4 && k.layer == "C" && !k.fromCircle);
    for (std::size_t s = 0; s < k.path.v.size(); ++s) {
        long double cx = 0, cy = 0, r = 0, a0 = 0, sweep = 0;
        if (refArc(k.path, s, cx, cy, r, a0, sweep)) {
            // The arc is not moved: the lines take up the gaps.
            CHECK_NEAR(static_cast<double>(cx), 20.0, 1e-12);
            CHECK_NEAR(static_cast<double>(cy), 10.03, 1e-12);
            CHECK_NEAR(static_cast<double>(r), 10.0, 1e-12);
        }
    }
    // Two of the lines are slanted by the 0.03 gap: sqrt(20^2 + 0.03^2) each.
    const double want = 10.0 * kPi + 20.0 + 2.0 * std::hypot(20.0, 0.03);
    GUARANTEE("D0.1 fixture length error", std::fabs(length(k.path) - want), 1e-11);
    CHECK_NEAR(length(k.path), 60.0 + 10.0 * kPi, 1e-3);
    const Box b = bounds(k.path);
    CHECK_NEAR(b.xmin, 0.0, 1e-9);
    CHECK_NEAR(b.ymin, 0.0, 1e-9);
    CHECK_NEAR(b.xmax, 30.0, 1e-9);
    CHECK_NEAR(b.ymax, 20.03, 1e-9);
}

void fixtureChaining()
{
    DxfDrawing d;
    if (!readFixture("chaining.dxf", d))
        return;
    CHECK(d.counts.line == 3 && d.counts.arc == 1 && d.counts.circle == 0);
    CHECK(d.unitsStated && d.toMm == 1.0 && d.insunits == 4);
    CHECK(d.skipped.empty() && d.paperSpace == 0);
    chainedLoop(d, "chaining.dxf");
    // The same loop as text, pieces in another order and direction.
    const std::string text = "0\nSECTION\n2\nENTITIES\n"
                             "0\nLINE\n8\nC\n10\n0\n20\n0\n11\n20\n21\n0\n"
                             "0\nLINE\n8\nC\n10\n20\n20\n20\n11\n0\n21\n20\n"
                             "0\nARC\n8\nC\n10\n20\n20\n10.03\n40\n10\n50\n-90\n51\n90\n"
                             "0\nLINE\n8\nC\n10\n0\n20\n20\n11\n0\n21\n0.03\n"
                             "0\nENDSEC\n0\nEOF\n";
    DxfDrawing e;
    std::string error;
    CHECK(readDxfText(text, e, &error, 0.06));
    chainedLoop(e, "text");
}

// 2: entities.dxf. One each of LINE, ARC, CIRCLE, LWPOLYLINE, POLYLINE; others skipped.
void fixtureEntities()
{
    DxfDrawing d;
    if (!readFixture("entities.dxf", d))
        return;
    CHECK(d.counts.line == 1 && d.counts.arc == 1 && d.counts.circle == 1);
    CHECK(d.counts.lwpolyline == 1 && d.counts.polyline == 1 && d.counts.vertex == 5);
    CHECK(d.counts.point == 1);
    CHECK(d.skipped.size() == 2 && d.skipped["SPLINE"] == 1 && d.skipped["TEXT"] == 1);
    CHECK(d.unitsStated && d.toMm == 1.0);
    CHECK_MSG(d.contours.size() == 4, std::to_string(d.contours.size()) + " contours, expected 4");
    if (d.contours.size() != 4)
        return;
    const DxfContour& la = d.contours[0];
    CHECK(!la.path.closed && refSegmentCount(la.path) == 2 && la.pieces == 2 && la.layer == "CUT");
    GUARANTEE("D0.1 fixture length error", std::fabs(length(la.path) - (30.0 + 10.0 * kPi)), 1e-11);
    CHECK(la.path.v[0].p.x == 0.0 && la.path.v[1].p.x == 30.0 && la.path.v[1].p.y == 0.0);
    CHECK(la.path.v[2].p.x == 30.0 && la.path.v[2].p.y == 20.0 && la.path.v[1].bulge > 0.0);

    const DxfContour& ci = d.contours[1];
    CHECK(ci.fromCircle && ci.path.closed && ci.path.v.size() == 2 && ci.layer == "HOLES");
    CHECK(ci.path.v[0].p.x == 12.0 && ci.path.v[0].p.y == 10.0 && ci.path.v[1].p.x == 18.0);
    GUARANTEE("D0.1 fixture length error", std::fabs(length(ci.path) - 6.0 * kPi), 1e-11);
    CHECK_NEAR(area(ci.path), 9.0 * kPi, 1e-11);            // counter-clockwise

    const DxfContour& lw = d.contours[2];
    CHECK(lw.path.closed && refSegmentCount(lw.path) == 4 && arcCount(lw.path) == 1);
    GUARANTEE("D0.1 fixture length error", std::fabs(length(lw.path) - (30.0 + 5.0 * kPi)), 1e-11);
    // The bulge of 1 is on the closing segment, from (40, 10) back to (40, 0): it bulges to
    // the left of the square, to x = 35.
    CHECK_NEAR(bounds(lw.path).xmin, 35.0, 1e-12);
    CHECK_NEAR(area(lw.path), 100.0 + 12.5 * kPi, 1e-11);

    const DxfContour& pl = d.contours[3];
    CHECK(pl.path.closed && refSegmentCount(pl.path) == 4 && arcCount(pl.path) == 1);
    CHECK(pl.layer == "HOLES");
    GUARANTEE("D0.1 fixture length error", std::fabs(length(pl.path) - (30.0 + 5.0 * kPi)), 1e-11);
    // The spline control vertex at (999, 999) is left out.
    for (const Vertex& v : pl.path.v)
        CHECK(v.p.x < 100.0 && v.p.y < 100.0);
    // Drawing bounds 0, 0, 75, 20: the POLYLINE's arc from (70, 0) to (70, 10) reaches 75.
    Box all;
    bool first = true;
    for (const DxfContour& c : d.contours) {
        const Box b = bounds(c.path);
        if (first)
            all = b;
        first = false;
        all.xmin = std::fmin(all.xmin, b.xmin);
        all.ymin = std::fmin(all.ymin, b.ymin);
        all.xmax = std::fmax(all.xmax, b.xmax);
        all.ymax = std::fmax(all.ymax, b.ymax);
    }
    CHECK_NEAR(all.xmin, 0.0, 1e-9);
    CHECK_NEAR(all.ymin, 0.0, 1e-9);
    CHECK_NEAR(all.xmax, 75.0, 1e-9);
    CHECK_NEAR(all.ymax, 20.0, 1e-9);
}

// 3: nesting.dxf. 2 LWPOLYLINE, 2 CIRCLE, 1 LINE: a plate, two holes, an island, a line.
void fixtureNesting()
{
    DxfDrawing d;
    if (!readFixture("nesting.dxf", d))
        return;
    CHECK(d.counts.lwpolyline == 2 && d.counts.circle == 2 && d.counts.line == 1);
    CHECK_MSG(d.contours.size() == 5, std::to_string(d.contours.size()) + " contours, expected 5");
    if (d.contours.size() != 5)
        return;
    CHECK(d.closedCount() == 4 && d.openCount() == 1);
    CHECK(area(d.contours[0].path) == 6000.0);              // plate 100 x 60
    CHECK_NEAR(area(d.contours[1].path), 100.0 * kPi, 1e-10);   // hole, radius 10
    CHECK(area(d.contours[2].path) == 900.0);               // hole 30 x 30
    CHECK_NEAR(area(d.contours[3].path), 25.0 * kPi, 1e-10);    // island, radius 5
    CHECK(!d.contours[4].path.closed && length(d.contours[4].path) == 10.0);
    CHECK(d.contours[0].layer == "PLATE" && d.contours[3].layer == "ISLAND");
    // The nesting the reference oracle sees: the island is inside the square hole, which is
    // inside the plate; the line is outside everything.
    const Point island = d.contours[3].path.v[0].p;
    CHECK(refWinding(d.contours[2].path, island) == 1 && refWinding(d.contours[0].path, island) == 1);
    CHECK(refWinding(d.contours[1].path, island) == 0);
    CHECK(refWinding(d.contours[0].path, d.contours[4].path.v[0].p) == 0);
}

// 4: ocs_mirror.dxf. 2 ARC, 1 CIRCLE, 1 LWPOLYLINE; extrusion (0, 0, -1) mirrors x and turns
// arcs round; the ARC with extrusion (1, 0, 0) is not in the plane and is skipped.
void fixtureOcs()
{
    DxfDrawing d;
    if (!readFixture("ocs_mirror.dxf", d))
        return;
    CHECK(d.counts.arc == 1 && d.counts.circle == 1 && d.counts.lwpolyline == 1);
    CHECK(d.skipped.size() == 1 && d.skipped["ARC"] == 1);
    CHECK_MSG(d.contours.size() == 3, std::to_string(d.contours.size()) + " contours, expected 3");
    if (d.contours.size() != 3)
        return;
    const Path& arc = d.contours[0].path;
    CHECK(!arc.closed && arc.v.size() == 2 && arc.v[0].bulge < 0.0);       // clockwise
    CHECK(arc.v[0].p.x == -15.0 && arc.v[0].p.y == 0.0);
    CHECK(arc.v[1].p.x == -10.0 && arc.v[1].p.y == 5.0);
    long double cx = 0, cy = 0, r = 0, a0 = 0, sweep = 0;
    CHECK(refArc(arc, 0, cx, cy, r, a0, sweep));
    CHECK_NEAR(static_cast<double>(cx), -10.0, 1e-14);
    CHECK_NEAR(static_cast<double>(cy), 0.0, 1e-14);
    GUARANTEE("D0.1 fixture length error", std::fabs(length(arc) - 2.5 * kPi), 1e-11);

    const Path& lw = d.contours[1].path;
    CHECK(!lw.closed && lw.v.size() == 2 && lw.v[0].bulge == -1.0);
    CHECK(lw.v[0].p.x == 0.0 && lw.v[1].p.x == -10.0 && lw.v[1].p.y == 0.0);
    const Box b = bounds(lw);                                 // the bulge stays below
    CHECK_NEAR(b.xmin, -10.0, 1e-12);
    CHECK_NEAR(b.ymin, -5.0, 1e-12);
    CHECK_NEAR(b.xmax, 0.0, 1e-12);
    CHECK_NEAR(b.ymax, 0.0, 1e-12);

    const DxfContour& circle = d.contours[2];
    CHECK(circle.fromCircle && circle.path.v[0].p.x == -5.0 && circle.path.v[1].p.x == -1.0);
    CHECK(circle.path.v[0].p.y == 4.0);
    CHECK_NEAR(area(circle.path), 4.0 * kPi, 1e-12);        // a circle stays counter-clockwise
    bool warned = false;
    for (const std::string& w : d.warnings)
        if (w.find("not in the XY plane") != std::string::npos)
            warned = true;
    CHECK(warned);
}

// 5: r12_crlf.dxf. R12 without HEADER, CRLF line ends, padded group codes.
void fixtureR12()
{
    DxfDrawing d;
    if (!readFixture("r12_crlf.dxf", d))
        return;
    CHECK(d.counts.line == 3 && d.counts.arc == 1);
    CHECK(!d.unitsStated && d.toMm == 25.4);
    CHECK_MSG(d.contours.size() == 1, std::to_string(d.contours.size()) + " contours, expected 1");
    if (d.contours.size() != 1)
        return;
    const DxfContour& k = d.contours[0];
    CHECK(k.path.closed && refSegmentCount(k.path) == 4 && arcCount(k.path) == 1 && k.layer == "0");
    GUARANTEE("D0.1 fixture length error", std::fabs(length(k.path) - (3.0 + 0.5 * kPi)), 1e-13);
    CHECK_NEAR(area(k.path), 1.0 + 0.125 * kPi, 1e-14);
}

// 6: skipped.dxf. Unsupported entities, a paper-space LINE, a 3D POLYLINE, and one LINE.
void fixtureSkipped()
{
    DxfDrawing d;
    if (!readFixture("skipped.dxf", d))
        return;
    const std::map<std::string, int> want{{"SPLINE", 3}, {"ELLIPSE", 1}, {"INSERT", 1}, {"TEXT", 1},
                                          {"MTEXT", 1},  {"HATCH", 1},   {"DIMENSION", 1},
                                          {"SOLID", 1},  {"3DFACE", 1},  {"LEADER", 1},
                                          {"POLYLINE", 1}};
    CHECK(d.skipped == want);
    CHECK(d.paperSpace == 1);
    CHECK(d.counts.line == 1 && d.counts.polyline == 0 && d.counts.vertex == 0);
    CHECK(d.unitsStated && d.toMm == 25.4 && d.insunits == 1);
    CHECK(d.contours.size() == 1);
    if (d.contours.size() == 1) {
        CHECK(d.contours[0].layer == "KEEP" && !d.contours[0].path.closed);
        CHECK(length(d.contours[0].path) == 1.0);
    }
}

// 7: binary.dxf must be rejected. So must everything else that is not an ASCII DXF.
void rejected()
{
    DxfDrawing d;
    std::string error;
    const std::string binary = fixture("binary.dxf");
    if (fileExists(binary.c_str())) {
        CHECK(!readDxf(binary, d, &error));
        CHECK_MSG(error.find("Binary") != std::string::npos, "binary.dxf: " + error);
        CHECK(d.contours.empty());
    } else {
        SKIP("binary.dxf is missing: " + binary);
    }
    error.clear();
    CHECK(!readDxfText(std::string("AutoCAD Binary DXF\r\n\x1a\0\0", 23), d, &error));
    CHECK(error.find("Binary") != std::string::npos);
    CHECK(!readDxfText("hello\nworld\n", d, &error));
    CHECK(!readDxfText("", d, &error));
    CHECK(!readDxfText("  \r\n \n", d, &error));
    error.clear();
    CHECK(!readDxfText("0\nSECTION\n2\nHEADER\n0\nENDSEC\n0\nEOF\n", d, &error));
    CHECK_MSG(error.find("ENTITIES") != std::string::npos, error);
    CHECK(!readDxf(fixture("missing.dxf"), d, &error));
    // Only unsupported entities: read, nothing to cut, counted.
    CHECK(readDxfText("0\nSECTION\n2\nENTITIES\n0\nSPLINE\n8\n0\n0\nENDSEC\n0\nEOF\n", d, &error));
    CHECK(d.contours.empty() && d.skipped["SPLINE"] == 1);
    // An unreadable number leaves the entity out; the rest is read.
    CHECK(readDxfText("0\nSECTION\n2\nENTITIES\n0\nLINE\n8\n0\n10\nabc\n20\n0\n11\n1\n21\n0\n"
                      "0\nLINE\n8\n0\n10\n0\n20\n0\n11\n1\n21\n0\n0\nENDSEC\n0\nEOF\n",
                      d, &error));
    CHECK(d.contours.size() == 1 && d.skipped["LINE"] == 1 && d.counts.line == 1);
}

std::string doc(const std::string& entities, int insunits = 4)
{
    return "0\nSECTION\n2\nHEADER\n9\n$INSUNITS\n70\n" + std::to_string(insunits)
           + "\n0\nENDSEC\n0\nSECTION\n2\nENTITIES\n" + entities + "0\nENDSEC\n0\nEOF\n";
}

// "0 LINE|8 A|10 0" -> one group per two lines.
std::string pairs(const std::string& s)
{
    std::string out;
    for (char ch : s)
        out += (ch == ' ' || ch == '|') ? '\n' : ch;
    return out + "\n";
}

void chainingRules()
{
    DxfDrawing d;
    std::string error;
    // An open chain: LINE, ARC, LINE given shuffled and reversed, with 0.03 mm gaps.
    CHECK(readDxfText(doc(pairs("0 LINE|8 A|10 40.03|20 0|11 60|21 0|"
                                "0 LINE|8 A|10 10|20 0|11 0|21 0|"
                                "0 ARC|8 A|10 25|20 0|40 15|50 0|51 180")),
                      d, &error));
    CHECK(d.contours.size() == 1);
    if (d.contours.size() == 1) {
        const Path& p = d.contours[0].path;
        CHECK(!p.closed && refSegmentCount(p) == 3 && arcCount(p) == 1 && d.contours[0].pieces == 3);
        // It starts with the first entity of the chain as written, extended at both ends.
        const double ends = std::fabs(p.v.front().p.x - 60.0) + std::fabs(p.v.back().p.x - 0.0);
        const double endsOther = std::fabs(p.v.front().p.x - 0.0) + std::fabs(p.v.back().p.x - 60.0);
        CHECK(ends == 0.0 || endsOther == 0.0);
        wellFormed(d, "open chain");
    }
    // Two arcs with a gap between them: a line bridges it and both arcs keep their shape.
    CHECK(readDxfText(doc(pairs("0 ARC|8 A|10 0|20 0|40 10|50 0|51 90|"
                                "0 ARC|8 A|10 0|20 0.04|40 10|50 90|51 180")),
                      d, &error));
    CHECK(d.contours.size() == 1);
    if (d.contours.size() == 1) {
        const Path& p = d.contours[0].path;
        CHECK(refSegmentCount(p) == 3 && arcCount(p) == 2);
        CHECK(p.v[1].bulge == 0.0 && p.v[1].tag.kind == SegKind::Generated);
        for (std::size_t s = 0; s < 3; s += 2) {
            long double cx = 0, cy = 0, r = 0, a0 = 0, sweep = 0;
            CHECK(refArc(p, s, cx, cy, r, a0, sweep));
            CHECK_NEAR(static_cast<double>(r), 10.0, 1e-12);
        }
        CHECK_NEAR(length(p), 10.0 * kPi + 0.04, 1e-12);
    }
    // Limits: another layer is not joined; a 0.1 mm gap is not joined; in inches the
    // tolerance is 0.06 mm = 0.00236 in.
    CHECK(readDxfText(doc(pairs("0 LINE|8 A|10 0|20 0|11 10|21 0|0 LINE|8 B|10 10|20 0|11 10|21 10")),
                      d, &error));
    CHECK(d.contours.size() == 2);
    CHECK(readDxfText(doc(pairs("0 LINE|8 A|10 0|20 0|11 10|21 0|0 LINE|8 A|10 10.1|20 0|11 10.1|21 10")),
                      d, &error));
    CHECK(d.contours.size() == 2);
    CHECK(readDxfText(doc(pairs("0 LINE|8 A|10 0|20 0|11 10|21 0|0 LINE|8 A|10 10.05|20 0|11 10.05|21 10")),
                      d, &error));
    CHECK(d.contours.size() == 1);
    CHECK(readDxfText(doc(pairs("0 LINE|8 A|10 0|20 0|11 10|21 0|0 LINE|8 A|10 10.002|20 0|11 10.002|21 10"), 1),
                      d, &error));
    CHECK(d.contours.size() == 1);
    CHECK(readDxfText(doc(pairs("0 LINE|8 A|10 0|20 0|11 10|21 0|0 LINE|8 A|10 10.003|20 0|11 10.003|21 10"), 1),
                      d, &error));
    CHECK(d.contours.size() == 2);
    // An explicit tolerance replaces the one of the units; 0 chains nothing.
    CHECK(readDxfText(doc(pairs("0 LINE|8 A|10 0|20 0|11 10|21 0|0 LINE|8 A|10 10|20 0|11 10|21 10")),
                      d, &error, 0.0));
    CHECK(d.contours.size() == 2);
    // A single line, and two lines there and back, are not loops.
    CHECK(readDxfText(doc(pairs("0 LINE|8 A|10 0|20 0|11 10|21 0|0 LINE|8 A|10 10|20 0|11 0|21 0")),
                      d, &error));
    CHECK(d.contours.size() == 1 && !d.contours[0].path.closed);
    // A triangle of three lines closes exactly.
    CHECK(readDxfText(doc(pairs("0 LINE|8 A|10 0|20 0|11 10|21 0|0 LINE|8 A|10 10|20 0|11 5|21 8|"
                                "0 LINE|8 A|10 5|20 8|11 0|21 0")),
                      d, &error));
    CHECK(d.contours.size() == 1 && d.contours[0].path.closed && d.contours[0].path.v.size() == 3);
    CHECK(d.contours.size() == 1 && area(d.contours[0].path) == 40.0);
    // LWPOLYLINE bulges: a closed two-vertex polyline with bulge 1 twice is a circle.
    CHECK(readDxfText(doc(pairs("0 LWPOLYLINE|8 A|90 2|70 1|10 0|20 0|42 1|10 10|20 0|42 1")), d, &error));
    CHECK(d.contours.size() == 1 && d.contours[0].path.closed && !d.contours[0].fromCircle);
    CHECK_NEAR(area(d.contours[0].path), 25.0 * kPi, 1e-12);
    // A closed polyline that repeats its first point at the end loses the repeat.
    CHECK(readDxfText(doc(pairs("0 LWPOLYLINE|8 A|90 5|70 1|10 0|20 0|10 4|20 0|10 4|20 3|10 0|20 3|10 0|20 0")),
                      d, &error));
    CHECK(d.contours.size() == 1 && d.contours[0].path.v.size() == 4 && area(d.contours[0].path) == 12.0);
    // An ARC of a full turn is a circle; an arc over half a turn keeps its bulge above 1.
    CHECK(readDxfText(doc(pairs("0 ARC|8 A|10 0|20 0|40 2|50 30|51 30|0 ARC|8 B|10 0|20 0|40 2|50 0|51 270")),
                      d, &error));
    CHECK(d.contours.size() == 2 && d.contours[0].fromCircle && d.contours[0].path.closed);
    if (d.contours.size() == 2) {
        CHECK_NEAR(d.contours[1].path.v[0].bulge, std::tan(3.0 * kPi / 8.0), 1e-14);
        CHECK_NEAR(length(d.contours[1].path), 3.0 * kPi, 1e-13);
        CHECK(d.contours[1].path.v[1].p.x == 0.0 && d.contours[1].path.v[1].p.y == -2.0);
    }
    // The ARC of a full turn is the same contour a CIRCLE gives, vertex for vertex, which is
    // what fromCircle says; it is still counted as the ARC it was.
    {
        DxfDrawing asArc, asCircle;
        CHECK(readDxfText(doc(pairs("0 ARC|8 A|10 3|20 -1|40 2|50 30|51 30")), asArc, &error));
        CHECK(readDxfText(doc(pairs("0 CIRCLE|8 A|10 3|20 -1|40 2")), asCircle, &error));
        CHECK(asArc.contours.size() == 1 && asCircle.contours.size() == 1);
        CHECK(asArc.counts.arc == 1 && asArc.counts.circle == 0 && asCircle.counts.circle == 1);
        if (asArc.contours.size() == 1 && asCircle.contours.size() == 1) {
            const Path& a = asArc.contours[0].path;
            const Path& c = asCircle.contours[0].path;
            CHECK(asArc.contours[0].fromCircle && asCircle.contours[0].fromCircle);
            CHECK(a.closed && c.closed && a.v.size() == 2 && c.v.size() == 2);
            for (std::size_t i = 0; i < 2 && a.v.size() == 2 && c.v.size() == 2; ++i)
                CHECK(a.v[i].p.x == c.v[i].p.x && a.v[i].p.y == c.v[i].p.y && a.v[i].bulge == 1.0
                      && c.v[i].bulge == 1.0);
        }
    }
    // One short arc is an open arc: its ends are within the join tolerance (0.06 mm) because
    // it is small, not because it returns to its start. It is not closed into a D shape.
    CHECK(readDxfText(doc(pairs("0 ARC|8 A|10 0|20 0|40 0.01|50 0|51 90")), d, &error));
    CHECK(d.contours.size() == 1);
    if (d.contours.size() == 1) {
        const Path& p = d.contours[0].path;
        CHECK(!p.closed && p.v.size() == 2 && refSegmentCount(p) == 1 && arcCount(p) == 1);
        CHECK(p.v[0].tag.kind == SegKind::Source && p.v[0].p.x == 0.01 && p.v[1].p.y == 0.01);
        CHECK_NEAR(p.v[0].bulge, std::tan(kPi / 8.0), 1e-15);
        CHECK_NEAR(length(p), 0.005 * kPi, 1e-16);
        wellFormed(d, "one short arc");
    }
    // The same for two short arcs in a row (half a turn of radius 0.01) and for a short
    // arc with a short line: a speck stays an open chain.
    CHECK(readDxfText(doc(pairs("0 ARC|8 A|10 0|20 0|40 0.01|50 0|51 90|0 ARC|8 A|10 0|20 0|40 0.01|50 90|51 180")),
                      d, &error));
    CHECK(d.contours.size() == 1 && !d.contours[0].path.closed && d.contours[0].pieces == 2);
    CHECK(d.contours.size() == 1 && refSegmentCount(d.contours[0].path) == 2);
    CHECK(readDxfText(doc(pairs("0 ARC|8 A|10 0|20 0|40 0.01|50 0|51 90|0 LINE|8 A|10 0|20 0.01|11 -0.01|21 0.01")),
                      d, &error));
    CHECK(d.contours.size() == 1 && !d.contours[0].path.closed && refSegmentCount(d.contours[0].path) == 2);
    // An arc that does come back to its start, short of it by less than the tolerance, is a
    // loop: the gap (0.0175) is closed with a generated line and the arc keeps its shape.
    CHECK(readDxfText(doc(pairs("0 ARC|8 A|10 0|20 0|40 10|50 0|51 359.9")), d, &error));
    CHECK(d.contours.size() == 1);
    if (d.contours.size() == 1) {
        const Path& p = d.contours[0].path;
        CHECK(p.closed && p.v.size() == 2 && !d.contours[0].fromCircle);
        CHECK(p.v[0].bulge > 1000.0 && p.v[1].bulge == 0.0 && p.v[1].tag.kind == SegKind::Generated);
        CHECK_NEAR(area(p), 100.0 * kPi, 1e-3);
        wellFormed(d, "nearly full arc");
    }
    // A small triangle whose ends are one point is a loop however small it is; with a gap
    // it is three lines.
    CHECK(readDxfText(doc(pairs("0 LINE|8 A|10 0|20 0|11 0.02|21 0|0 LINE|8 A|10 0.02|20 0|11 0|21 0.02|"
                                "0 LINE|8 A|10 0|20 0.02|11 0|21 0")),
                      d, &error));
    CHECK(d.contours.size() == 1 && d.contours[0].path.closed && d.contours[0].path.v.size() == 3);
    CHECK(readDxfText(doc(pairs("0 LINE|8 A|10 0|20 0|11 0.02|21 0|0 LINE|8 A|10 0.02|20 0|11 0|21 0.02|"
                                "0 LINE|8 A|10 0|20 0.02|11 0|21 0.001")),
                      d, &error));
    CHECK(d.contours.size() == 1 && !d.contours[0].path.closed && refSegmentCount(d.contours[0].path) == 3);
    // Entities in a BLOCKS section are not drawing content.
    CHECK(readDxfText("0\nSECTION\n2\nBLOCKS\n0\nLINE\n8\n0\n10\n0\n20\n0\n11\n9\n21\n9\n0\nENDSEC\n"
                      "0\nSECTION\n2\nENTITIES\n0\nLINE\n8\n0\n10\n0\n20\n0\n11\n1\n21\n0\n0\nENDSEC\n0\nEOF\n",
                      d, &error));
    CHECK(d.contours.size() == 1 && d.counts.line == 1 && length(d.contours[0].path) == 1.0);
    // 20,000 lines written last to first chain into one path (the hash grid stays linear).
    std::string many;
    const int n = 20000;
    for (int i = n - 1; i >= 0; --i)
        many += pairs("0 LINE|8 A|10 " + std::to_string(i) + "|20 0|11 " + std::to_string(i + 1) + "|21 "
                      + std::to_string((i + 1) % 2));
    // Each line goes from (i, 0) to (i + 1, (i + 1) mod 2): the next starts 0 or 1 away, so
    // only the joints at even x chain: n / 2 - 1 pairs, and the first and the last line alone.
    CHECK(readDxfText(doc(many), d, &error));
    CHECK(d.counts.line == n && d.contours.size() == static_cast<std::size_t>(n / 2 + 1));
    std::string zig;
    for (int i = n - 1; i >= 0; --i)
        zig += pairs("0 LINE|8 A|10 " + std::to_string(i) + "|20 " + std::to_string(i % 2) + "|11 "
                     + std::to_string(i + 1) + "|21 " + std::to_string((i + 1) % 2));
    CHECK(readDxfText(doc(zig), d, &error));
    CHECK(d.contours.size() == 1);
    if (d.contours.size() == 1) {
        CHECK(d.contours[0].pieces == n && refSegmentCount(d.contours[0].path) == static_cast<std::size_t>(n));
        CHECK_NEAR(length(d.contours[0].path), n * std::sqrt(2.0), 1e-8);
    }
}

// The sample drawings of the table in 11.5, when the directory is there.
void samples()
{
    struct Sample {
        const char* name;
        int line, arc, lwpolyline, polyline, vertex;
    };
    const Sample table[] = {{"Breakme.dxf", 58, 19, 6, 0, 0},
                            {"bird1.dxf", 0, 0, 0, 3, 18688},
                            {"bird2.dxf", 0, 0, 0, 21, 20096}};
    for (const Sample& s : table) {
        const std::string file = std::string(sampleDir()) + "/" + s.name;
        if (!fileExists(file.c_str())) {
            SKIP("sample drawing is missing: " + file);
            continue;
        }
        DxfDrawing d;
        std::string error;
        CHECK_MSG(readDxf(file, d, &error), std::string(s.name) + ": " + error);
        wellFormed(d, s.name);
        std::size_t segments = 0;
        for (const DxfContour& c : d.contours)
            segments += refSegmentCount(c.path);
        std::printf("%-34s %d LINE %d ARC %d CIRCLE %d LWPOLYLINE %d POLYLINE %d VERTEX -> %zu closed, "
                    "%zu open, %zu segments, %zu skipped types\n",
                    s.name, d.counts.line, d.counts.arc, d.counts.circle, d.counts.lwpolyline,
                    d.counts.polyline, d.counts.vertex, d.closedCount(), d.openCount(), segments,
                    d.skipped.size());
        CHECK_MSG(d.counts.line == s.line && d.counts.arc == s.arc && d.counts.lwpolyline == s.lwpolyline
                      && d.counts.polyline == s.polyline && d.counts.vertex == s.vertex,
                  std::string(s.name) + ": entity counts differ from the table of fixtures");
        CHECK(!d.contours.empty());
    }
}

} // namespace

// D0.3 Soups: up to nine lines and arcs on a coarse grid with their ends moved by up to 0.6 of
// the join tolerance, so that two, three or more ends often lie within it of each other.
// Without the second pass of the chaining (joinOpenChains), 23 drawings in 100,000 of this
// generator would keep two open chains with free ends within the tolerance (the first, drawing 3416,
// two ends 0.041 apart under the tolerance of 0.06).
void soups(long count)
{
    Rng rng(2024);
    const double tol = dxfJoinTolMm;
    long bad = 0, lost = 0, nearEnds = 0, contours = 0, closed = 0;
    double worstLen = 0.0;
    auto num = [](double v) {
        char b[64];
        std::snprintf(b, sizeof b, "%.17g", v);
        return std::string(b);
    };
    for (long it = 0; it < count; ++it) {
        const int n = rng.range(1, 9);
        const double grid = rng.coin(0.3) ? 0.05 : rng.coin() ? 1.0 : 0.1;
        const double jitter = tol * (rng.coin(0.3) ? 0.0 : rng.uniform(0.0, 1.2));
        auto coord = [&]() { return grid * rng.range(-3, 3) + rng.uniform(-jitter, jitter) * 0.5; };
        std::string e;
        long double lenIn = 0.0L;
        for (int i = 0; i < n; ++i) {
            if (rng.coin(0.6)) {
                const double x0 = coord(), y0 = coord(), x1 = coord(), y1 = coord();
                lenIn += std::hypot(static_cast<long double>(x1) - x0, static_cast<long double>(y1) - y0);
                e += pairs("0 LINE|8 A|10 " + num(x0) + "|20 " + num(y0) + "|11 " + num(x1) + "|21 " + num(y1));
            } else {
                const double cx = coord(), cy = coord();
                const double r = grid * rng.range(1, 3) * (rng.coin(0.2) ? 0.1 : 1.0);
                const double a0 = 90.0 * rng.range(0, 3) + (rng.coin(0.3) ? rng.uniform(-3, 3) : 0.0);
                const double a1 = 90.0 * rng.range(0, 3) + (rng.coin(0.3) ? rng.uniform(-3, 3) : 0.0);
                double sw = std::fmod(a1 - a0, 360.0);
                if (sw <= 0)
                    sw += 360.0;
                lenIn += static_cast<long double>(r) * sw * 3.14159265358979323846264L / 180;
                e += pairs("0 ARC|8 A|10 " + num(cx) + "|20 " + num(cy) + "|40 " + num(r) + "|50 " + num(a0) + "|51 "
                           + num(a1));
            }
        }
        const std::string text = doc(e);
        DxfDrawing d;
        std::string err;
        if (!readDxfText(text, d, &err)) {
            ++bad;
            continue;
        }
        int zeroLines = 0, collapsed = 0;
        for (const std::string& w : d.warnings) {
            if (w.find("LINE of no length") != std::string::npos)
                ++zeroLines;
            if (w.find("collapsed") != std::string::npos)
                ++collapsed;
        }
        int pieces = 0;
        long double lenOut = 0.0L;
        for (const DxfContour& c : d.contours) {
            ++contours;
            closed += c.path.closed ? 1 : 0;
            pieces += c.pieces;
            lenOut += refLength(c.path);
        }
        if (collapsed == 0) {
            if (pieces != n - zeroLines)
                ++lost;
            const double dl = static_cast<double>(std::fabs(lenOut - lenIn));
            worstLen = std::max(worstLen, dl / (2.0 * tol * std::max(pieces, 1)));
        }
        for (std::size_t i = 0; i < d.contours.size(); ++i) {
            const Path& p = d.contours[i].path;
            if (p.closed)
                continue;
            for (std::size_t j = i + 1; j < d.contours.size(); ++j) {
                const Path& q = d.contours[j].path;
                if (q.closed || d.contours[j].layer != d.contours[i].layer)
                    continue;
                for (const Point& a : {p.v.front().p, p.v.back().p})
                    for (const Point& b : {q.v.front().p, q.v.back().p})
                        if (std::hypot(a.x - b.x, a.y - b.y) <= tol)
                            ++nearEnds;
            }
        }
    }
    std::printf("D0.3 soups: %ld drawings, %ld contours (%ld closed), %ld not read, %ld with pieces lost or used twice, "
                "%ld pairs of free ends within the tolerance; length change worst %.3g of 2 tol per joint\n",
                count, contours, closed, bad, lost, nearEnds, worstLen);
    GUARANTEE("D0.3 soups not read", static_cast<double>(bad), 0.0);
    GUARANTEE("D0.3 soups with pieces lost or used twice", static_cast<double>(lost), 0.0);
    GUARANTEE("D0.3 pairs of free ends of two open chains within the join tolerance", static_cast<double>(nearEnds), 0.0);
    GUARANTEE("D0.3 length change [2 tol per joint]", worstLen, 1.0);
}

int main(int argc, char** argv)
{
    parseArgs(argc, argv, 1, 0);
    chainingRules();
    soups(100000);
    rejected();
    if (!fileExists(fixture("chaining.dxf").c_str())) {
        SKIP(std::string("the fixture directory is missing: ") + dxfDir());
    } else {
        fixtureChaining();
        fixtureEntities();
        fixtureNesting();
        fixtureOcs();
        fixtureR12();
        fixtureSkipped();
    }
    samples();
    return finish();
}
