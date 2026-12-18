// CamClip 1.1. SPDX-License-Identifier: MIT
//
// The release fixtures of docs/geometry3d.md section 5.5, in millimetres, as plain numbers:
// the stock, the two cut programs and their closed forms. Header only.
//
//   stock   a disc of radius 20 about (0, 0) over Z [-10, 0)
//   cut A   the disc of radius 10 about (0, 0) over [-4, 0): a flat cutter of radius 6 plunges
//           at (4, 0) to Z -4 and goes once around the circle of radius 4 about (0, 0)
//           (counter-clockwise, P1); the band of a full turn of centreline radius 4 <= 6 is the
//           disc of radius 10
//   cut B   concentric: the disc of radius 5 about (0, 0) over [-7, 0): a flat cutter of
//           radius 5 plunges at (0, 0) to Z -7
//           offset: the disc of radius 5 about (8, 0) over [-7, 0): a flat cutter of radius 3
//           plunges at (10, 0) to Z -7 and goes once around the circle of radius 2 about (8, 0)
//           (clockwise, P1)
//
// Each program starts above the stock at an explicit position, flags its cutting moves itself
// and retracts with a move it does not flag. The closed forms use only the radii and depths:
//
//   stock 4000 pi; after A 3600 pi; after A and B (either order) 3525 pi concentric and
//   3425 pi + 4 lens offset, lens the overlap of the discs of radius 10 and 5 whose centres
//   are 8 apart; sections at Z -8, -5, -2: 400 pi, 375 pi, 300 pi (concentric), 400 pi,
//   375 pi, 275 pi + lens (offset).
#pragma once

#include <chrono>
#include <cmath>
#include <vector>

#include "moves3.h"

namespace stock3d {

const double kPi = 3.14159265358979323846;

struct Program {
    const char* name = "";
    camclip::Cutter3 cutter;
    camclip::Point3 start;
    std::vector<Move> moves;
};

inline camclip::Cutter3 flatCutter(double radius, double length)
{
    camclip::Cutter3 c;
    c.profile = camclip::CutterProfile3::FlatEnd;
    c.radius = radius;
    c.length = length;
    return c;
}

inline Move rapid(double x, double y, double z) { return Move{MoveKind::Rapid, x, y, z, 0.0, 0.0, 0, false}; }
inline Move feed(double x, double y, double z, bool cut) { return Move{MoveKind::Feed, x, y, z, 0.0, 0.0, 0, cut}; }
inline Move arc(bool clockwise, double x, double y, double z, double i, double j, int turns, bool cut)
{
    return Move{clockwise ? MoveKind::ArcCW : MoveKind::ArcCCW, x, y, z, i, j, turns, cut};
}

// The stock region and levels.
inline camclip::Region stockRegion() { return camclip::makeRegion(camclip::circle(camclip::Point{0.0, 0.0}, 20.0)); }
const double kStockLow = -10.0, kStockHigh = 0.0;

inline Program cutA()
{
    Program p;
    p.name = "A";
    p.cutter = flatCutter(6.0, 20.0);
    p.start = camclip::Point3{0.0, 0.0, 5.0};
    p.moves = {rapid(4, 0, 5), feed(4, 0, -4, true), arc(false, 4, 0, -4, 0, 0, 1, true), feed(4, 0, 5, false),
               rapid(0, 0, 5)};
    return p;
}

inline Program cutB(bool offset)
{
    Program p;
    p.start = camclip::Point3{0.0, 0.0, 5.0};
    if (!offset) {
        p.name = "B";
        p.cutter = flatCutter(5.0, 20.0);
        p.moves = {feed(0, 0, -7, true), feed(0, 0, 5, false)};
    } else {
        p.name = "B offset";
        p.cutter = flatCutter(3.0, 20.0);
        p.moves = {rapid(10, 0, 5), feed(10, 0, -7, true), arc(true, 10, 0, -7, 8, 0, 1, true), feed(10, 0, 5, false),
                   rapid(0, 0, 5)};
    }
    return p;
}

// The overlap of the discs of radius r1 = 10 and r2 = 5 whose centres are d = 8 apart:
// r1^2 acos((d^2 + r1^2 - r2^2) / (2 d r1)) + r2^2 acos((d^2 + r2^2 - r1^2) / (2 d r2))
//   - sqrt((-d + r1 + r2)(d + r1 - r2)(d - r1 + r2)(d + r1 + r2)) / 2
// = 100 acos(139/160) + 25 acos(-11/80) - sqrt(7 * 13 * 3 * 23) / 2.
inline double lensArea()
{
    return 100.0 * std::acos(139.0 / 160.0) + 25.0 * std::acos(-11.0 / 80.0) - 0.5 * std::sqrt(7.0 * 13.0 * 3.0 * 23.0);
}

struct Expected {
    double stock = 0.0, afterA = 0.0, afterBoth = 0.0;
    double sections[3] = {0.0, 0.0, 0.0};   // at kSectionLevels
};
const double kSectionLevels[3] = {-8.0, -5.0, -2.0};

inline Expected expected(bool offset)
{
    Expected e;
    e.stock = 4000.0 * kPi;
    e.afterA = 3600.0 * kPi;
    const double lens = lensArea();
    e.afterBoth = offset ? 3425.0 * kPi + 4.0 * lens : 3525.0 * kPi;
    e.sections[0] = 400.0 * kPi;
    e.sections[1] = 375.0 * kPi;
    e.sections[2] = offset ? 275.0 * kPi + lens : 300.0 * kPi;
    return e;
}

// The circles every section boundary lies on (centre x, centre y, radius): the stock's, A's
// and B's.
struct Circle {
    double x, y, r;
};
inline std::vector<Circle> fixtureCircles(bool offset)
{
    return {Circle{0, 0, 20}, Circle{0, 0, 10}, offset ? Circle{8, 0, 5} : Circle{0, 0, 5}};
}

// The bound of a section area at level z against its closed form (section 4.7 of the
// contracts): the tube of width rho about the exact circles present at z, 2 rho P + pi rho^2 C,
// plus G11 of the measured area, 1e-13 of the area and the arc terms (at most the discs of
// those circles). rho is 9 m eps (V22: m cutting moves, eps the largest reported tolerance).
inline double sectionBound(bool offset, bool withA, bool withB, double z, double rho)
{
    const std::vector<Circle> c = fixtureCircles(offset);
    double P = 0.0, C = 0.0, S = 0.0;
    const bool present[3] = {true, withA && z >= -4.0, withB && z >= -7.0};
    for (int k = 0; k < 3; ++k)
        if (present[k]) {
            P += 2.0 * kPi * c[static_cast<std::size_t>(k)].r;
            C += 1.0;
            S += kPi * c[static_cast<std::size_t>(k)].r * c[static_cast<std::size_t>(k)].r;
        }
    return 2.0 * rho * P + kPi * rho * rho * C + 1e-13 * (2.0 * S);
}

// The bound of the remaining volume: the section bounds over the bands of constant geometry
// times their thickness, plus the rounding of the volume (V17).
inline double volumeBound(bool offset, bool withA, bool withB, double rho, double V)
{
    const double bands[4] = {-10.0, -7.0, -4.0, 0.0};
    double b = 0.0;
    for (int k = 0; k < 3; ++k)
        b += (bands[k + 1] - bands[k]) * sectionBound(offset, withA, withB, bands[k], rho);
    return b + 0x1p-52 * std::fabs(V);
}

// One program replayed and cut from stock, as one transaction.
struct CutRun {
    Replay replay;
    camclip::Result3<std::size_t> result;
    double seconds = 0.0;
};

// Replays program from its start in stock's frame and, when the replay holds, cuts its flagged
// moves from stock (cutStock: all of them, or on any failure none).
inline CutRun runProgram(camclip::LayeredSolid& stock, const Program& program, double maxMismatch = 1e-3,
                         const camclip::Options3& opt = camclip::Options3())
{
    CutRun run;
    const auto t0 = std::chrono::steady_clock::now();
    run.replay = replay(stock.frame(), true, program.start, program.moves, maxMismatch);
    if (run.replay.ok())
        run.result = camclip::cutStock(stock, run.replay.path, run.replay.cutting, program.cutter, opt);
    run.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    return run;
}

} // namespace stock3d
