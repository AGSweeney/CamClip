// G-code Trim: command line options. SPDX-License-Identifier: MIT
#pragma once

#include <string>
#include <vector>

#include "session.h"

namespace gt {

struct CmdLine {
    bool cli = false;
    bool verify = false;
    bool help = false;
    std::string screenshot;
    std::vector<std::string> positional;

    bool outside = false;
    bool haveCutZ = false, haveSafeZ = false, havePlunge = false;
    double cutZ = 0.0, safeZ = 0.0, plunge = 0.0;
    std::vector<int> chainLines;
    std::vector<Shape> shapes;
    std::vector<std::string> layers;
    bool haveLayers = false;
    UnitChoice dxfUnits = UnitChoice::Auto;
    UnitChoice progUnits = UnitChoice::Auto;
    bool clipChains = false;
    std::string date;
};

bool parseCmdLine(const std::vector<std::string>& args, CmdLine& out, std::string* error);

// Loads the files and applies every option. inFile, dxfFile and outFile are taken from the
// positional arguments: in [boundary.dxf] [out]. For the command line the last one is the
// output; for the screenshot there is no output.
bool applyCmdLine(const CmdLine& c, Session& s, bool lastIsOutput, std::string* outFile,
                  std::string* error);

const char* usageText();

} // namespace gt
