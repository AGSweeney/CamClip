// G-code Trim: the command line. SPDX-License-Identifier: MIT

#include "cli.h"

#include <cstdio>
#include <fstream>

#include "verify.h"

namespace gt {

int runCli(const CmdLine& c)
{
    Session s;
    std::string outFile, err;
    if (!applyCmdLine(c, s, true, &outFile, &err)) {
        std::fprintf(stderr, "gcode_trim: %s\n%s", err.c_str(), usageText());
        return 1;
    }
    if (!s.haveProgram) {
        std::fprintf(stderr, "gcode_trim: no program\n");
        return 1;
    }
    s.rebuild();

    const Program& p = s.prog;
    std::printf("program: %s, %zu lines, units %s%s, %d decimals%s\n",
                fileNameOf(s.gcodeFile).c_str(), p.blocks.size(),
                s.units() == Units::Inch ? "inch" : "mm",
                p.unitsStated ? "" : " (not stated)", p.decimals,
                p.decimalsDetected ? "" : " (default)");
    std::printf("closed chains in the program: %zu\n", s.chains.size());
    for (std::size_t i = 0; i < s.chains.size(); ++i) {
        const Chain& ch = s.chains[i];
        std::printf("  chain %zu: lines %d-%d, Z %s, length %s%s\n", i + 1, ch.firstLine,
                    ch.lastLine, formatNumber(ch.z, p.decimals).c_str(),
                    formatNumber(ch.length, p.decimals).c_str(),
                    s.chainSel.count(static_cast<int>(i)) ? "  [boundary]" : "");
    }
    if (s.haveDxf)
        std::printf("dxf: %s, units %s, factor to program units %g\n",
                    fileNameOf(s.dxfFile).c_str(), s.dxfUnitsNote.c_str(), s.dxfFactor);
    std::printf("boundary loops: %zu\n", s.boundary.loops.size());
    for (std::size_t i = 0; i < s.boundary.loops.size(); ++i)
        std::printf("  %s%s\n", s.boundary.loops[i].label.c_str(),
                    i < s.boundary.depth.size() && (s.boundary.depth[i] % 2) ? "  (hole)" : "");
    for (const std::string& n : s.notes)
        std::printf("note: %s\n", n.c_str());
    if (!s.boundary.ok()) {
        std::fprintf(stderr, "gcode_trim: boundary: %s\n", s.boundary.error.c_str());
        return 1;
    }
    if (!s.result.error.empty()) {
        std::fprintf(stderr, "gcode_trim: %s\n", s.result.error.c_str());
        return 1;
    }
    std::printf("mode: %s, cutting depth: %s, safe Z %s, plunge feed %s\n",
                s.settings.outside ? "outside" : "inside",
                s.settings.cutZSet ? ("Z <= " + formatNumber(s.settings.cutZ, p.decimals)).c_str()
                                   : "Z < 0",
                formatNumber(s.settings.safeZ, p.decimals).c_str(),
                formatFeed(s.settings.plungeFeed).c_str());

    std::ofstream out(outFile, std::ios::binary);
    if (!out) {
        std::fprintf(stderr, "gcode_trim: cannot write %s\n", outFile.c_str());
        return 1;
    }
    out << s.result.text(p.eol);
    out.close();
    std::printf("wrote %s\n%s", outFile.c_str(), statsText(s).c_str());

    std::vector<std::string> all;
    for (const ParseWarning& w : p.warnings)
        all.push_back("line " + std::to_string(w.line) + ": " + w.message);
    for (const TrimWarning& w : s.result.warnings)
        all.push_back("line " + std::to_string(w.line) + ": " + w.message);
    std::printf("warnings: %zu\n", all.size());
    for (std::size_t i = 0; i < all.size() && i < 30; ++i)
        std::printf("  %s\n", all[i].c_str());

    if (c.verify) {
        const VerifyReport v = verifyTrim(p, s.result, s.boundary.region, s.settings);
        std::printf("%s", reportText(v).c_str());
        return v.ok ? 0 : 2;
    }
    return 0;
}

} // namespace gt
