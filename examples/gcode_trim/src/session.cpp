// G-code Trim: the shared session. SPDX-License-Identifier: MIT

#include "session.h"

#include <cmath>
#include <ctime>
#include <cstdio>
#include <fstream>
#include <sstream>

namespace gt {

using namespace camclip;

std::string fileNameOf(const std::string& path)
{
    const std::size_t slash = path.find_last_of("/\\");
    return slash == std::string::npos ? path : path.substr(slash + 1);
}

std::string todayIso()
{
    const std::time_t t = std::time(nullptr);
    std::tm tmv{};
#ifdef _WIN32
    localtime_s(&tmv, &t);
#else
    localtime_r(&t, &tmv);
#endif
    char buf[16];
    std::strftime(buf, sizeof buf, "%Y-%m-%d", &tmv);
    return buf;
}

bool Session::loadProgram(const std::string& file, std::string* error)
{
    std::ifstream in(file, std::ios::binary);
    if (!in) {
        if (error)
            *error = "cannot open " + file;
        return false;
    }
    std::stringstream ss;
    ss << in.rdbuf();
    gcodeFile = file;
    return loadProgramText(ss.str(), file);
}

bool Session::loadProgramText(const std::string& text, const std::string& name)
{
    gcodeFile = name;
    prog = parseProgram(text);
    haveProgram = true;
    chains = findChains(prog, std::pow(10.0, -prog.decimals));
    chainSel.clear();
    settings.safeZ = prog.maxZKnown ? prog.maxZ : (prog.units == Units::Inch ? 0.2 : 5.0);
    if (prog.plungeFeedKnown)
        settings.plungeFeed = prog.plungeFeed;
    else if (prog.firstFeedKnown)
        settings.plungeFeed = prog.firstFeed;
    else
        settings.plungeFeed = prog.units == Units::Inch ? 4.0 : 100.0;
    return true;
}

bool Session::loadDxfFile(const std::string& file, std::string* error)
{
    DxfBoundary d;
    if (!loadDxf(file, d, error))
        return false;
    dxf = d;
    dxfFile = file;
    haveDxf = true;
    dxfLayers.clear();
    dxfLayers.insert(dxf.layers.begin(), dxf.layers.end());
    return true;
}

Units Session::units() const
{
    switch (programUnits) {
    case UnitChoice::MM: return Units::MM;
    case UnitChoice::Inch: return Units::Inch;
    case UnitChoice::Auto: break;
    }
    return prog.units;
}

std::string Session::boundaryName() const
{
    std::string s;
    auto add = [&](const std::string& part) {
        if (!s.empty())
            s += " + ";
        s += part;
    };
    if (haveDxf && !dxfLayers.empty())
        add(fileNameOf(dxfFile));
    for (int c : chainSel) {
        const Chain& ch = chains[static_cast<std::size_t>(c)];
        add("program loop lines " + std::to_string(ch.firstLine) + "-"
            + std::to_string(ch.lastLine));
    }
    if (!shapes.empty())
        add(std::to_string(shapes.size()) + (shapes.size() == 1 ? " typed shape" : " typed shapes"));
    return s.empty() ? std::string("none") : s;
}

bool Session::selectChainByLine(int line)
{
    const int c = chainOfLine(chains, line);
    if (c < 0)
        return false;
    chainSel.insert(c);
    return true;
}

void Session::rebuild()
{
    notes.clear();
    trimmed = false;
    result = TrimResult();
    std::vector<BoundaryLoop> loops;
    const int dec = prog.decimals;

    if (haveDxf) {
        dxfFactor = dxfScale(dxf, units(), dxfUnits, &dxfUnitsNote);
        int k = 0;
        for (const test::DxfContour& c : dxf.drawing.contours) {
            if (!c.path.closed || !dxfLayers.count(c.layer))
                continue;
            BoundaryLoop l;
            l.path = dxfFactor == 1.0 ? c.path : transformed(c.path, Transform::scale(dxfFactor));
            l.label = "DXF " + c.layer + " #" + std::to_string(++k);
            loops.push_back(l);
        }
        if (dxf.openChains > 0)
            notes.push_back("DXF: " + std::to_string(dxf.openChains)
                            + " open chain(s) are not used");
    }
    settings.passThrough.clear();
    for (int c : chainSel) {
        const Chain& ch = chains[static_cast<std::size_t>(c)];
        BoundaryLoop l;
        l.path = ch.path;
        l.label = "program loop lines " + std::to_string(ch.firstLine) + "-"
                  + std::to_string(ch.lastLine);
        loops.push_back(l);
        if (!clipChains)
            settings.passThrough.insert(ch.blocks.begin(), ch.blocks.end());
    }
    for (std::size_t i = 0; i < shapes.size(); ++i) {
        BoundaryLoop l;
        std::string err;
        if (!shapePath(shapes[i], l.path, &err)) {
            notes.push_back("Shape " + std::to_string(i + 1) + ": " + err + "; not used");
            continue;
        }
        l.label = "shape " + std::to_string(i + 1) + " (" + shapeLabel(shapes[i], dec) + ")";
        loops.push_back(l);
    }

    boundary = buildBoundary(loops);
    if (!haveProgram || !boundary.ok())
        return;
    settings.boundaryName = boundaryName();
    if (settings.date.empty())
        settings.date = todayIso();
    if (prog.maxZKnown && settings.atDepth(settings.safeZ))
        notes.push_back("Safe Z is at cutting depth");
    result = trimProgram(prog, boundary.region, settings);
    trimmed = result.error.empty();
}

std::string statsText(const Session& s)
{
    if (!s.trimmed)
        return std::string();
    const Stats& st = s.result.stats;
    const int dec = s.prog.decimals;
    char buf[1024];
    std::snprintf(buf, sizeof buf,
                  "Cut moves clipped: %d (arcs %d)\n"
                  "  kept whole: %d\n  removed whole: %d\n  split: %d\n"
                  "Cut length: %.*f\n  kept: %.*f\n  removed: %.*f\n"
                  "Retracts added: %d (rejoins %d)\n"
                  "Plunges on the removed side left out: %d\n"
                  "Kept cut lines written: G1 %d, G2/G3 %d (arcs as G1: %d)\n"
                  "Ramps kept whole across the boundary: %d\n"
                  "Boundary moves passed through: %d\n"
                  "Rapids below safe Z over a keep-out zone: %d\n"
                  "Output lines: %zu\n",
                  st.cutMoves, st.arcsIn, st.movesKept, st.movesRemoved, st.movesSplit, dec,
                  st.cutLength, dec, st.keptLength, dec, st.removedLength, st.retracts,
                  st.rejoins, st.plungesRemoved, st.lineLinesOut, st.arcLinesOut, st.arcsAsLines, st.rampsWhole,
                  st.passedThrough, st.rapidsAcross, s.result.out.size());
    return buf;
}

} // namespace gt
