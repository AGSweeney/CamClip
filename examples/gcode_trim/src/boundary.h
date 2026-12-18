// G-code Trim: the boundary, from a DXF, from closed chains of the program, or typed shapes.
// SPDX-License-Identifier: MIT
#pragma once

#include <string>
#include <vector>

#include "camclip/camclip.h"
#include "dxfmin.h"
#include "gcode.h"

namespace gt {

// ---- XY geometry of a move ---------------------------------------------------------------

// True if the block is a feed move (G1, or G2/G3 with a centre) in the XY plane with known
// start and end; out receives its XY path (a full circle as two half arcs).
bool xyFeedPath(const Block& b, camclip::Path& out);
// The XY path of any move with known XY ends (rapids included); false otherwise.
bool xyMovePath(const Block& b, camclip::Path& out);

// ---- DXF -------------------------------------------------------------------------------------

struct DxfBoundary {
    std::string fileName;
    camclip::test::DxfDrawing drawing;
    std::vector<std::string> layers;     // layers that hold closed loops, sorted
    int openChains = 0;                  // open chains, not used
};
bool loadDxf(const std::string& fileName, DxfBoundary& out, std::string* error);

enum class UnitChoice { Auto, MM, Inch };
// Factor from drawing units to program units. note receives a plain description.
double dxfScale(const DxfBoundary& dxf, Units programUnits, UnitChoice choice, std::string* note);

// ---- Closed chains of the program -----------------------------------------------------------

struct Chain {
    std::vector<int> blocks;     // indices into Program::blocks of its moves
    int    firstLine = 0, lastLine = 0;
    double z = 0.0;
    camclip::Path path;          // closed
    double length = 0.0;
};
// Runs of consecutive XY feed moves at one Z that come back to a start point within tol.
std::vector<Chain> findChains(const Program& prog, double tol);
// The chain that holds the move on the given line, -1 if none.
int chainOfLine(const std::vector<Chain>& chains, int line);

// ---- Typed shapes --------------------------------------------------------------------------

struct Shape {
    enum Kind { Rect, Circle } kind = Rect;
    double a = 0.0, b = 0.0, c = 0.0, d = 0.0;   // rect: x, y, width, height; circle: cx, cy, r
};
bool shapePath(const Shape& s, camclip::Path& out, std::string* error);
std::string shapeLabel(const Shape& s, int decimals);

// ---- The region ----------------------------------------------------------------------------

struct BoundaryLoop {
    camclip::Path path;          // closed, program units
    std::string   label;         // where it comes from
};

struct Boundary {
    camclip::Region region;
    std::vector<BoundaryLoop> loops;
    std::vector<int> depth;      // per loop: 0 outer, 1 hole, ...
    std::string error;           // empty if the region is usable
    bool ok() const { return error.empty() && !region.empty(); }
};

Boundary buildBoundary(std::vector<BoundaryLoop> loops);

} // namespace gt
