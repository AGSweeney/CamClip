// G-code Trim: everything the GUI and the command line share. SPDX-License-Identifier: MIT
#pragma once

#include <set>
#include <string>
#include <vector>

#include "boundary.h"
#include "gcode.h"
#include "trim.h"

namespace gt {

struct Session {
    // Program.
    std::string gcodeFile;
    Program     prog;
    bool        haveProgram = false;
    UnitChoice  programUnits = UnitChoice::Auto;   // override of the program's G20/G21

    // Boundary sources.
    std::string dxfFile;
    DxfBoundary dxf;
    bool        haveDxf = false;
    std::set<std::string> dxfLayers;               // selected layers
    UnitChoice  dxfUnits = UnitChoice::Auto;
    std::string dxfUnitsNote;
    double      dxfFactor = 1.0;

    std::vector<Chain> chains;                     // closed chains of the program
    std::set<int> chainSel;                        // selected chain indices
    bool        clipChains = false;                // clip the selected chains' own moves too

    std::vector<Shape> shapes;

    // Trim.
    Settings settings;
    Boundary boundary;
    TrimResult result;
    bool trimmed = false;
    std::vector<std::string> notes;                // plain notes about the inputs

    bool loadProgram(const std::string& file, std::string* error);
    bool loadProgramText(const std::string& text, const std::string& name);
    bool loadDxfFile(const std::string& file, std::string* error);

    Units units() const;              // program units after the override
    std::string boundaryName() const;
    // Builds the boundary from the selected sources and trims the program.
    void rebuild();
    // A line number of a move in a chain -> select that chain. False if none holds it.
    bool selectChainByLine(int line);
};

std::string fileNameOf(const std::string& path);
std::string todayIso();
std::string statsText(const Session& s);

} // namespace gt
