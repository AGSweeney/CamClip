// G-code Trim: headless check of a trimmed program. SPDX-License-Identifier: MIT
//
// The output is parsed again with the same parser, as a controller would read it, and checked
// with CamClip's own predicates: every XY feed move at cutting depth must lie on the kept side
// of the boundary (within / avoids), or miss it by no more than the rounding of the output.

#include "verify.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <set>
#include <utility>

#include "boundary.h"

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

using Key = std::pair<std::int64_t, std::int64_t>;

Key keyOf(double x, double y, double scale)
{
    return Key(std::llround(x * scale), std::llround(y * scale));
}

bool isCut(const Block& b, const Settings& s, Path& p)
{
    return xyFeedPath(b, p) && b.start.kz && b.end.kz && b.start.z == b.end.z
           && s.atDepth(b.start.z) && length(p) > 0.0;
}

std::string num(double v)
{
    char buf[64];
    std::snprintf(buf, sizeof buf, "%.3g", v);
    return buf;
}

} // namespace

VerifyReport verifyTrim(const Program& original, const TrimResult& result, const Region& region,
                        const Settings& s)
{
    VerifyReport v;
    const int dec = original.decimals;
    const double unit = std::pow(10.0, -dec);
    const double scale = std::pow(10.0, dec);
    v.allowance = 2.0 * unit;
    const Locator loc(region);

    // Endpoints of the original cut moves, at the precision of the program.
    std::set<Key> ends;
    std::set<int> passLines;
    for (std::size_t i = 0; i < original.blocks.size(); ++i) {
        const Block& b = original.blocks[i];
        if (s.passThrough.count(static_cast<int>(i)))
            passLines.insert(b.line);
        if (!b.isMove || !b.start.knownXY() || !b.end.knownXY())
            continue;
        ends.insert(keyOf(b.start.x, b.start.y, scale));
        ends.insert(keyOf(b.end.x, b.end.y, scale));
    }
    auto atEnd = [&](Point p) {
        for (std::int64_t dx = -2; dx <= 2; ++dx)
            for (std::int64_t dy = -2; dy <= 2; ++dy) {
                Key k = keyOf(p.x, p.y, scale);
                k.first += dx;
                k.second += dy;
                if (ends.count(k))
                    return true;
            }
        return false;
    };
    auto onBoundary = [&](Point p) { return loc.locate(p, v.allowance) == Location::OnBoundary; };

    const Program out = parseProgram(result.text("\n"));
    if (out.blocks.size() != result.out.size())
        v.failures.push_back("re-parse gives " + std::to_string(out.blocks.size())
                             + " lines, the writer wrote " + std::to_string(result.out.size()));

    // ---- Every cut move on the kept side ----
    for (std::size_t k = 0; k < out.blocks.size(); ++k) {
        const Block& b = out.blocks[k];
        Path p;
        if (!isCut(b, s, p))
            continue;
        const bool passed = k < result.out.size() && result.out[k].kind == OutKind::Verbatim
                            && passLines.count(result.out[k].srcLine);
        if (!passed) {
            ++v.outCutMoves;
            v.outKeptLength += length(p);
            if (b.motion == Motion::Feed)
                ++v.outLines;
            else
                ++v.outArcs;
        }
        const bool good = s.outside ? loc.avoids(p) : loc.within(p);
        if (good) {
            ++v.exact;
            continue;
        }
        double worst = 0.0;
        for (const ClipPiece& pc : loc.clipOpen(Paths{p})) {
            const bool wrong = s.outside ? pc.side == Side::Inside : pc.side == Side::Outside;
            if (!wrong)
                continue;
            const double len = length(pc.path);
            for (int q = 0; q <= 16; ++q) {
                const Point at = pointAt(pc.path, len * q / 16.0);
                worst = std::max(worst, loc.nearest(at).distance);
            }
        }
        v.worstWrongSide = std::max(v.worstWrongSide, worst);
        if (worst <= v.allowance) {
            ++v.withinRounding;
        } else {
            ++v.wrongSide;
            v.failures.push_back("output line " + std::to_string(k + 1) + " (" + b.text
                                 + ") is on the wrong side by " + num(worst));
        }
    }

    // ---- Lengths ----
    const Stats& st = result.stats;
    if (st.cutLength > 0.0) {
        v.lengthIdentity = std::fabs(st.keptLength + st.removedLength - st.cutLength) / st.cutLength;
        v.geomIdentity =
            std::fabs(st.keptGeomLength + st.removedGeomLength - st.cutLength) / st.cutLength;
    }
    if (st.keptLength > 0.0)
        v.outLengthDiff = std::fabs(v.outKeptLength - st.keptLength) / st.keptLength;
    if (v.lengthIdentity > 1e-9)
        v.failures.push_back("kept + removed differs from the cut length by " + num(v.lengthIdentity));
    if (v.geomIdentity > 1e-9)
        v.failures.push_back("measured kept + removed differs from the cut length by "
                             + num(v.geomIdentity));

    // ---- Retract, rapid, plunge ----
    // A sequence starts at a retract. Its exit point must be on the boundary or at a move end
    // of the program. Then either a rapid at safe Z to the re-entry point follows, with a
    // plunge to cutting depth and a cut from there (or a line of the program that starts
    // there), or the program's own move up follows and the program's next X Y move ends it.
    for (std::size_t k = 0; k < result.out.size() && k < out.blocks.size(); ++k) {
        if (result.out[k].kind != OutKind::Retract)
            continue;
        ++v.sequences;
        const Block& r = out.blocks[k];
        const Point exit = pt(r.start.x, r.start.y);
        std::string why;
        if (!(onBoundary(exit) || atEnd(exit)))
            why += " exit point neither on the boundary nor at a move end;";
        std::size_t j = k + 1;
        while (j < result.out.size()
               && (result.out[j].kind == OutKind::Mode || result.out[j].kind == OutKind::Extras))
            ++j;
        if (j < result.out.size() && result.out[j].kind == OutKind::Rapid) {
            const Point entry = pt(out.blocks[j].end.x, out.blocks[j].end.y);
            const std::size_t m = j + 1;
            if (m < result.out.size() && result.out[m].kind == OutKind::Plunge) {
                const Block& pl = out.blocks[m];
                if (!pl.end.kz || !s.atDepth(pl.end.z))
                    why += " plunge not to cutting depth;";
                if (!(onBoundary(entry) || atEnd(entry)))
                    why += " re-entry neither on the boundary nor at a move end;";
                std::size_t q = m + 1;
                while (q < out.blocks.size() && !out.blocks[q].isMove)
                    ++q;
                if (q < out.blocks.size()) {
                    const Block& nb = out.blocks[q];
                    Path p;
                    // Not a cut (a ramp, an arc that is not clipped, ...): the plunge must
                    // then bring the tool back to where the program is.
                    if (!isCut(nb, s, p) && !atEnd(entry))
                        why += " plunge before a line of the program away from its position;";
                    if (!nb.start.kz || nb.start.z != pl.end.z)
                        why += " the move after the plunge starts at another depth;";
                }
            } else if (!atEnd(entry)) {
                why += " rejoin point is not a move end of the program;";
            }
        }
        if (!why.empty()) {
            ++v.sequencesBad;
            v.failures.push_back("output line " + std::to_string(k + 1) + ":" + why);
        }
    }
    // Every inserted rapid that moves in XY does so at safe Z.
    for (std::size_t k = 0; k < result.out.size() && k < out.blocks.size(); ++k) {
        if (result.out[k].kind != OutKind::Rapid)
            continue;
        const Block& rp = out.blocks[k];
        if (!rp.hasX && !rp.hasY)
            continue;
        ++v.insertedRapids;
        if (!rp.start.kz || rp.start.z != s.safeZ || rp.end.z != s.safeZ)
            ++v.rapidsBelowSafe;
    }
    if (v.sequences != st.retracts)
        v.failures.push_back("found " + std::to_string(v.sequences) + " retract sequences, the "
                             "writer reports " + std::to_string(st.retracts));
    if (v.rapidsBelowSafe > 0)
        v.failures.push_back(std::to_string(v.rapidsBelowSafe) + " inserted rapids below safe Z");
    v.ok = v.failures.empty();
    return v;
}

std::string reportText(const VerifyReport& v)
{
    char buf[2048];
    std::snprintf(buf, sizeof buf,
                  "verify: %s\n"
                  "  output cut moves (excl. pass-through): %d (G1 %d, G2/G3 %d)\n"
                  "  checked (incl. pass-through) on the kept side, exact: %d;"
                  " within rounding allowance %.3g: %d; wrong side: %d"
                  " (worst %.3g)\n"
                  "  |kept+removed-cut|/cut: %.3g (parameters), %.3g (measured pieces)\n"
                  "  kept length re-measured from output: rel. diff %.3g\n"
                  "  retract sequences: %d, bad %d; inserted XY rapids %d, below safe Z: %d\n",
                  v.ok ? "PASS" : "FAIL", v.outCutMoves, v.outLines, v.outArcs, v.exact,
                  v.allowance, v.withinRounding, v.wrongSide, v.worstWrongSide, v.lengthIdentity,
                  v.geomIdentity, v.outLengthDiff, v.sequences, v.sequencesBad, v.insertedRapids,
                  v.rapidsBelowSafe);
    std::string s = buf;
    for (const std::string& f : v.failures)
        s += "  FAIL: " + f + "\n";
    return s;
}

} // namespace gt
