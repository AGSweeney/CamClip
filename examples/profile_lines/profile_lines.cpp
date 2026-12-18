// CamClip v1. SPDX-License-Identifier: MIT
//
// Example: profile on the lines. Every closed loop of a DXF becomes a G-code toolpath with the
// tool centre on the line and arcs kept as G2/G3; inner loops are cut first, and each loop starts
// at its vertex nearest the tool. The program is then parsed back (with the parser of
// examples/gcode_trim) and measured against the drawing both ways with CamClip's distance
// queries; the run fails if any point is further off than two units of the last decimal.
// --no-check skips that check, which is nearly all of the run time.
//
// Usage: profile_lines in.dxf out.nc [options]
//   --units mm|inch   units of the drawing (default: $INSUNITS; inch when the file has none)
//   --depth v         cut depth, positive          (default 0.5 mm / 0.02 in)
//   --feed v          cutting feed per minute      (default 600 mm / 24 in)
//   --plunge v        plunge feed per minute       (default 150 mm / 6 in)
//   --safe-z v        retract height               (default 5 mm / 0.2 in)
//   --rpm v           spindle speed, 0 for no M3   (default 18000)
//   --decimals n      decimals of coordinates      (default 4 mm / 5 in)
//   --no-check        write the program without reading it back and measuring it
// The program is in the units of the drawing: G21 for mm, G20 for inch.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include "camclip/camclip.h"
#include "dxfmin.h"
#include "gcode.h"

using namespace camclip;

static std::string num(double v, int d) { return gt::formatNumber(v, d); }

int main(int argc, char** argv)
{
    if (argc < 3 || argv[1][0] == '-') {
        std::fprintf(stderr, "usage: profile_lines in.dxf out.nc [--units mm|inch] [--depth v] [--feed v]\n"
                             "       [--plunge v] [--safe-z v] [--rpm v] [--decimals n] [--no-check]\n");
        return 2;
    }
    const std::string in = argv[1], out = argv[2];
    std::string units;
    double depth = NAN, feed = NAN, plunge = NAN, safeZ = NAN, rpm = 18000;
    int dec = -1;
    bool check = true;
    for (int i = 3; i < argc; ++i) {
        const std::string o = argv[i];
        if (o == "--no-check") { check = false; continue; }
        if (i + 1 >= argc) { std::fprintf(stderr, "%s needs a value\n", o.c_str()); return 2; }
        const char* v = argv[++i];
        if (o == "--units") units = v;
        else if (o == "--depth") depth = std::fabs(std::atof(v));
        else if (o == "--feed") feed = std::atof(v);
        else if (o == "--plunge") plunge = std::atof(v);
        else if (o == "--safe-z") safeZ = std::atof(v);
        else if (o == "--rpm") rpm = std::atof(v);
        else if (o == "--decimals") dec = std::atoi(v);
        else { std::fprintf(stderr, "unknown option %s\n", o.c_str()); return 2; }
    }
    if (!units.empty() && units != "mm" && units != "inch") { std::fprintf(stderr, "--units is mm or inch\n"); return 2; }

    test::DxfDrawing dwg;
    std::string err;
    if (!test::readDxf(in, dwg, &err)) { std::fprintf(stderr, "DXF: %s\n", err.c_str()); return 1; }
    Paths loops;
    for (const auto& c : dwg.contours) if (c.path.closed) loops.push_back(c.path);
    std::printf("DXF: %zu closed loops, %zu open chains, $INSUNITS %d\n", loops.size(), dwg.openCount(), dwg.insunits);
    for (const auto& w : dwg.warnings) std::printf("  warning: %s\n", w.c_str());
    const bool inch = units.empty() ? dwg.toMm == 25.4 : units == "inch";
    if (units.empty() && !dwg.unitsStated)
        std::printf("  note: the file does not state its units; inch is assumed (use --units)\n");
    if (std::isnan(depth)) depth = inch ? 0.02 : 0.5;
    if (std::isnan(feed)) feed = inch ? 24 : 600;
    if (std::isnan(plunge)) plunge = inch ? 6 : 150;
    if (std::isnan(safeZ)) safeZ = inch ? 0.2 : 5;
    if (dec < 0) dec = inch ? 5 : 4;
    if (!(depth > 0 && feed > 0 && plunge > 0 && safeZ > 0 && dec >= 1 && dec <= 8)) {
        std::fprintf(stderr, "depth, feeds and safe Z must be positive, decimals 1 to 8\n");
        return 2;
    }

    // Inner loops first (deepest nesting level first), and within a level the nearest loop next,
    // each started at its vertex nearest the tool.
    const Nesting nst = nest(loops);
    for (std::size_t i = 0; i < loops.size(); ++i)
        if (nst.crossing[i] || nst.duplicateOf[i] >= 0)
            std::printf("  note: loop %zu %s\n", i, nst.crossing[i] ? "crosses another loop" : "duplicates another loop");
    std::vector<bool> done(loops.size(), false);
    std::vector<Path> order;
    Point at{0, 0};
    const int maxDepth = loops.empty() ? 0 : *std::max_element(nst.depth.begin(), nst.depth.end());
    for (int lvl = maxDepth; lvl >= 0; --lvl) {
        for (;;) {
            int best = -1; std::size_t bestV = 0; double bd = INFINITY;
            for (std::size_t i = 0; i < loops.size(); ++i) {
                if (done[i] || nst.depth[i] != lvl) continue;
                for (std::size_t k = 0; k < loops[i].v.size(); ++k) {
                    const double d = std::hypot(loops[i].v[k].p.x - at.x, loops[i].v[k].p.y - at.y);
                    if (d < bd) { bd = d; best = int(i); bestV = k; }
                }
            }
            if (best < 0) break;
            const std::size_t b = static_cast<std::size_t>(best);
            done[b] = true;
            Path p = bestV ? rotateStart(loops[b], bestV) : loops[b];
            order.push_back(p);
            at = p.v[0].p;
        }
    }

    // Write the program.
    std::ostringstream g;
    const char* u = inch ? "in" : "mm";
    g << "(Profile on the lines: " << in.substr(in.find_last_of("/\\") + 1) << ")\n";
    g << "(" << order.size() << " closed loops, tool centre on the line, inner loops first)\n";
    g << "(depth " << num(depth, dec) << " " << u << ", feed " << gt::formatFeed(feed) << ", plunge "
      << gt::formatFeed(plunge) << ", safe Z " << num(safeZ, dec) << (rpm > 0 ? ", spindle " + std::to_string(int(rpm)) + " rpm)\n" : ", no spindle)\n");
    g << (inch ? "G20" : "G21") << " G90 G17 G94\n";
    g << "G0 Z" << num(safeZ, dec) << "\n";
    if (rpm > 0) g << "M3 S" << rpm << "\nG4 P2\n";
    std::size_t nLines = 0, nArcs = 0;
    double cutLen = 0;
    for (const Path& p : order) {
        g << "G0 X" << num(p.v[0].p.x, dec) << " Y" << num(p.v[0].p.y, dec) << "\n";
        g << "G1 Z" << num(-depth, dec) << " F" << gt::formatFeed(plunge) << "\n";
        bool first = true;
        for (std::size_t s = 0; s < p.segmentCount(); ++s) {
            const Point e = p.end(s);
            ArcInfo a;
            if (arcOf(p, s, a)) {
                g << (a.sweep < 0 ? "G2" : "G3") << " X" << num(e.x, dec) << " Y" << num(e.y, dec)
                  << " I" << num(a.centre.x - a.start.x, dec) << " J" << num(a.centre.y - a.start.y, dec);
                ++nArcs;
            } else {
                g << "G1 X" << num(e.x, dec) << " Y" << num(e.y, dec);
                ++nLines;
            }
            if (first) { g << " F" << gt::formatFeed(feed); first = false; }
            g << "\n";
        }
        cutLen += length(p);
        g << "G0 Z" << num(safeZ, dec) << "\n";
    }
    if (rpm > 0) g << "M5\n";
    g << "G0 X0 Y0\nM30\n";
    const std::string text = g.str();
    std::ofstream(out, std::ios::binary) << text;
    std::printf("Program: %zu G1 lines, %zu G2/G3 arcs, cut length %.4f %s, %zu bytes\n", nLines, nArcs, cutLen, u, text.size());

    if (!check) {
        std::printf("CHECK: skipped (--no-check)\n");
        return 0;
    }

    // Read it back: the cutting moves at Z < 0 as paths, from the parser's own centres.
    const gt::Program prog = gt::parseProgram(text);
    Paths cut;
    Path cur;
    double worstMismatch = 0;
    auto flush = [&] { if (cur.v.size() > 1) cut.push_back(cur); cur = Path(); };
    for (const auto& b : prog.blocks) {
        if (!b.isMove) continue;
        const bool cutting = b.end.kz && b.end.z < 0 && b.start.kz && b.start.z < 0;
        const bool xy = b.start.x != b.end.x || b.start.y != b.end.y || b.fullCircle;
        if (!cutting || !xy) { if (!cutting) flush(); continue; }
        if (cur.v.empty()) cur.moveTo({b.start.x, b.start.y});
        if (b.motion == gt::Motion::Feed) cur.lineTo({b.end.x, b.end.y});
        else if (b.haveCentre) {
            double mm = 0;
            cur.arcTo({b.end.x, b.end.y}, {b.cx, b.cy}, b.motion == gt::Motion::CW, Tag(), &mm);
            worstMismatch = std::max(worstMismatch, mm);
        } else std::printf("  line %d: arc without a centre\n", b.line);
    }
    flush();
    for (auto& w : prog.warnings) std::printf("  parser: line %d: %s\n", w.line, w.message.c_str());

    // Deviation both ways, sampled every 1/2000 of a loop and at least 20 points per segment span.
    auto dev = [](const Paths& from, const Paths& to) {
        double worst = 0;
        for (const Path& p : from) {
            const double L = length(p);
            const int n = std::max<int>(2000, int(p.segmentCount()) * 20);
            for (int k = 0; k <= n; ++k) {
                const Point q = pointAt(p, L * k / n);
                double d = INFINITY;
                for (const Path& t : to) d = std::min(d, distance(t, q));
                worst = std::max(worst, d);
            }
        }
        return worst;
    };
    double outLen = 0;
    for (const Path& p : cut) outLen += length(p);
    const double a = dev(loops, cut), b = dev(cut, loops);
    std::printf("Read back: %zu cut paths (expected %zu), length %.6f (drawing %.6f, diff %.2e)\n",
                cut.size(), order.size(), outLen, cutLen, std::fabs(outLen - cutLen));
    std::printf("Deviation drawing -> program %.3e %s, program -> drawing %.3e %s\n", a, u, b, u);
    std::printf("Worst arc end-radius mismatch in the program %.3e %s (rounding to %d decimals)\n", worstMismatch, u, dec);
    const double tol = 2 * std::pow(10.0, -dec);
    const bool ok = cut.size() == order.size() && a <= tol && b <= tol;
    std::printf("CHECK: %s (limit %.1e %s: two units of the last decimal)\n", ok ? "PASS" : "FAIL", tol, u);
    return ok ? 0 : 1;
}
