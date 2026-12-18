// G-code Trim: command line options. SPDX-License-Identifier: MIT

#include "options.h"

#include <cmath>
#include <cstdlib>

namespace gt {

namespace {

bool toNumber(const std::string& s, double& v)
{
    char* end = nullptr;
    v = std::strtod(s.c_str(), &end);
    return end != s.c_str() && *end == 0 && std::isfinite(v);
}

bool numberList(const std::string& s, std::vector<double>& out)
{
    out.clear();
    std::size_t at = 0;
    while (at <= s.size()) {
        std::size_t comma = s.find(',', at);
        if (comma == std::string::npos)
            comma = s.size();
        double v = 0.0;
        if (!toNumber(s.substr(at, comma - at), v))
            return false;
        out.push_back(v);
        at = comma + 1;
    }
    return true;
}

bool unitChoice(const std::string& s, UnitChoice& u)
{
    if (s == "mm")
        u = UnitChoice::MM;
    else if (s == "inch" || s == "in")
        u = UnitChoice::Inch;
    else if (s == "auto")
        u = UnitChoice::Auto;
    else
        return false;
    return true;
}

bool endsWithDxf(const std::string& s)
{
    if (s.size() < 4)
        return false;
    std::string e = s.substr(s.size() - 4);
    for (char& c : e)
        c = static_cast<char>(c >= 'A' && c <= 'Z' ? c - 'A' + 'a' : c);
    return e == ".dxf";
}

} // namespace

const char* usageText()
{
    return "Usage:\n"
           "  gcode_trim [in.nc] [boundary.dxf] [options]          the window\n"
           "  gcode_trim --cli in.nc [boundary.dxf] out.nc [options]\n"
           "  gcode_trim --screenshot shot.png in.nc [boundary.dxf] [options]\n"
           "Options:\n"
           "  --outside                keep the cuts outside the boundary (keep-out zone)\n"
           "  --cut-z v                clip feed moves at Z <= v (default: Z < 0)\n"
           "  --safe-z v               retract height (default: highest Z of the program)\n"
           "  --plunge-feed v          plunge feed (default: the program's last plunge feed)\n"
           "  --boundary-from-gcode N  the closed chain of moves holding line N (repeatable)\n"
           "  --clip-boundary-chain    also clip the boundary chain's own moves\n"
           "  --rect x,y,w,h           a rectangle (repeatable), program units\n"
           "  --circle cx,cy,r         a circle (repeatable), program units\n"
           "  --layers a,b             DXF layers to use (default: all with closed loops)\n"
           "  --dxf-units mm|inch|auto     --program-units mm|inch|auto\n"
           "  --date YYYY-MM-DD        date in the header comment (default: today)\n"
           "  --verify                 check the result (command line); exit 2 on failure\n";
}

bool parseCmdLine(const std::vector<std::string>& args, CmdLine& c, std::string* error)
{
    auto fail = [&](const std::string& m) {
        if (error)
            *error = m;
        return false;
    };
    for (std::size_t i = 0; i < args.size(); ++i) {
        const std::string& a = args[i];
        auto value = [&](std::string& v) {
            if (i + 1 >= args.size())
                return false;
            v = args[++i];
            return true;
        };
        std::string v;
        double d = 0.0;
        std::vector<double> list;
        if (a == "--cli") {
            c.cli = true;
        } else if (a == "--verify") {
            c.verify = true;
        } else if (a == "--help" || a == "-h") {
            c.help = true;
        } else if (a == "--outside") {
            c.outside = true;
        } else if (a == "--inside") {
            c.outside = false;
        } else if (a == "--clip-boundary-chain") {
            c.clipChains = true;
        } else if (a == "--screenshot") {
            if (!value(c.screenshot))
                return fail("--screenshot needs a file name");
        } else if (a == "--cut-z" || a == "--safe-z" || a == "--plunge-feed") {
            if (!value(v) || !toNumber(v, d))
                return fail(a + " needs a number");
            if (a == "--cut-z") {
                c.haveCutZ = true;
                c.cutZ = d;
            } else if (a == "--safe-z") {
                c.haveSafeZ = true;
                c.safeZ = d;
            } else {
                if (!(d > 0.0))
                    return fail("--plunge-feed must be positive");
                c.havePlunge = true;
                c.plunge = d;
            }
        } else if (a == "--boundary-from-gcode") {
            if (!value(v) || !toNumber(v, d) || d < 1.0)
                return fail("--boundary-from-gcode needs a line number");
            c.chainLines.push_back(static_cast<int>(d));
        } else if (a == "--rect") {
            if (!value(v) || !numberList(v, list) || list.size() != 4)
                return fail("--rect needs x,y,w,h");
            Shape s;
            s.kind = Shape::Rect;
            s.a = list[0];
            s.b = list[1];
            s.c = list[2];
            s.d = list[3];
            c.shapes.push_back(s);
        } else if (a == "--circle") {
            if (!value(v) || !numberList(v, list) || list.size() != 3)
                return fail("--circle needs cx,cy,r");
            Shape s;
            s.kind = Shape::Circle;
            s.a = list[0];
            s.b = list[1];
            s.c = list[2];
            c.shapes.push_back(s);
        } else if (a == "--layers") {
            if (!value(v))
                return fail("--layers needs a list");
            c.haveLayers = true;
            std::size_t at = 0;
            while (at <= v.size()) {
                std::size_t comma = v.find(',', at);
                if (comma == std::string::npos)
                    comma = v.size();
                c.layers.push_back(v.substr(at, comma - at));
                at = comma + 1;
            }
        } else if (a == "--dxf-units" || a == "--program-units") {
            UnitChoice u = UnitChoice::Auto;
            if (!value(v) || !unitChoice(v, u))
                return fail(a + " needs mm, inch or auto");
            (a == "--dxf-units" ? c.dxfUnits : c.progUnits) = u;
        } else if (a == "--date") {
            if (!value(c.date))
                return fail("--date needs a date");
        } else if (a.size() > 1 && a[0] == '-' && a[1] == '-') {
            return fail("unknown option " + a);
        } else {
            c.positional.push_back(a);
        }
    }
    return true;
}

bool applyCmdLine(const CmdLine& c, Session& s, bool lastIsOutput, std::string* outFile,
                  std::string* error)
{
    std::vector<std::string> pos = c.positional;
    if (lastIsOutput) {
        if (pos.size() < 2) {
            if (error)
                *error = "--cli needs an input program and an output file";
            return false;
        }
        if (outFile)
            *outFile = pos.back();
        pos.pop_back();
    }
    std::string inFile, dxfFile;
    for (const std::string& p : pos) {
        if (endsWithDxf(p) && dxfFile.empty())
            dxfFile = p;
        else if (inFile.empty())
            inFile = p;
        else {
            if (error)
                *error = "unexpected argument " + p;
            return false;
        }
    }
    if (!inFile.empty() && !s.loadProgram(inFile, error))
        return false;
    if (!dxfFile.empty() && !s.loadDxfFile(dxfFile, error))
        return false;
    s.programUnits = c.progUnits;
    s.dxfUnits = c.dxfUnits;
    if (c.haveLayers) {
        s.dxfLayers.clear();
        for (const std::string& l : c.layers) {
            bool found = false;
            for (const std::string& have : s.dxf.layers)
                found = found || have == l;
            if (!found) {
                if (error)
                    *error = "the DXF has no closed loop on layer " + l;
                return false;
            }
            s.dxfLayers.insert(l);
        }
    }
    for (int line : c.chainLines) {
        if (!s.selectChainByLine(line)) {
            if (error)
                *error = "line " + std::to_string(line) + " is not in a closed chain of moves";
            return false;
        }
    }
    s.clipChains = c.clipChains;
    s.shapes = c.shapes;
    s.settings.outside = c.outside;
    if (c.haveCutZ) {
        s.settings.cutZSet = true;
        s.settings.cutZ = c.cutZ;
    }
    if (c.haveSafeZ)
        s.settings.safeZ = c.safeZ;
    if (c.havePlunge)
        s.settings.plungeFeed = c.plunge;
    s.settings.date = c.date;
    return true;
}

} // namespace gt
