// G-code Trim: trimming a program to a region. SPDX-License-Identifier: MIT
//
// The XY feed moves at cutting depth are clipped with one Locator::clipOpen call. Each move's
// pieces are joined into runs of kept and removed pieces. A move kept whole is written as it
// was; a split move is written as new G1/G2/G3 lines, one per segment of its kept runs. A
// removed stretch becomes a retract at its exit point, a rapid at safe Z to the re-entry point
// and a plunge at the plunge feed, followed by the program's own feed.
//
// The writer is in one of three states:
//   Normal     the output tool is where the program's tool is;
//   Retracted  it is at safe Z above the exit point of a removed stretch;
//   XYOff      it is at the program's Z (above cutting depth) but not at the program's XY,
//              after the program itself moved up out of a removed stretch. The next move that
//              gives both X and Y above cutting depth ends this state by itself; anything else
//              is preceded by a rapid at safe Z to the program's XY.

#include "trim.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>

#include "boundary.h"

namespace gt {

using namespace camclip;

namespace {

const double kPi = 3.14159265358979323846;

Point pt(double x, double y)
{
    Point p;
    p.x = x;
    p.y = y;
    return p;
}

bool keptSide(Side side, bool outside)
{
    if (side == Side::Boundary)
        return true;
    return outside ? side == Side::Outside : side == Side::Inside;
}

// The angular travel a grbl-style controller computes for an arc from its rounded words.
double controllerTravel(Point s, Point c, Point e, bool cw)
{
    const double rx = s.x - c.x, ry = s.y - c.y, tx = e.x - c.x, ty = e.y - c.y;
    double t = std::atan2(rx * ty - ry * tx, rx * tx + ry * ty);
    if (cw) {
        if (t >= -5e-7)
            t -= 2.0 * kPi;
    } else if (t <= 5e-7) {
        t += 2.0 * kPi;
    }
    return t;
}

const char* motionWord(Motion m)
{
    switch (m) {
    case Motion::Rapid: return "G0";
    case Motion::Feed: return "G1";
    case Motion::CW: return "G2";
    case Motion::CCW: return "G3";
    default: return "";
    }
}

bool hasDistanceWord(const Block& b)
{
    for (const Word& w : b.words)
        if (w.letter == 'G') {
            const long g = std::lround(w.value * 10.0);
            if (g == 900 || g == 910)
                return true;
        }
    return false;
}

// The words of a block that are not geometry: everything but N, X Y Z I J K R and the motion
// G word, with the comments. Empty if there are none.
std::string extrasOf(const Block& b)
{
    std::string s;
    for (const Word& w : b.words) {
        if (w.letter == 'N' || w.letter == 'X' || w.letter == 'Y' || w.letter == 'Z'
            || w.letter == 'I' || w.letter == 'J' || w.letter == 'K' || w.letter == 'R')
            continue;
        if (w.letter == 'G') {
            const long g = std::lround(w.value * 10.0);
            if (g == 0 || g == 10 || g == 20 || g == 30)
                continue;
        }
        if (!s.empty())
            s += ' ';
        s += w.letter;
        s += w.text;
    }
    if (!b.comments.empty()) {
        if (!s.empty())
            s += ' ';
        s += b.comments;
    }
    return s;
}

// Puts a motion word into a line, after its block delete and N word if it has them.
std::string withMotionWord(const std::string& text, const std::string& word)
{
    std::size_t i = 0;
    while (i < text.size() && (text[i] == ' ' || text[i] == '\t' || text[i] == '/'))
        ++i;
    if (i < text.size() && (text[i] == 'N' || text[i] == 'n')) {
        ++i;
        while (i < text.size() && std::isdigit(static_cast<unsigned char>(text[i])))
            ++i;
        return text.substr(0, i) + " " + word + text.substr(i);
    }
    return text.substr(0, i) + word + " " + text.substr(i);
}

// A pure Z move (G0/G1 with Z and no X or Y) from a known point.
bool pureZ(const Block& b)
{
    return b.isMove && b.hasZ && !b.hasX && !b.hasY && !b.machineMove && b.end.kz
           && b.start.knownXY() && (b.motion == Motion::Feed || b.motion == Motion::Rapid);
}

struct Run {
    bool kept = false;
    double s0 = 0.0, s1 = 0.0;
    std::vector<const Path*> pieces;
};

enum class State { Normal, Retracted, XYOff };

class Writer {
public:
    Writer(const Program& prog, const Settings& s, TrimResult& r)
        : m_s(s), m_r(r), m_dec(prog.decimals)
    {
    }

    void header(const std::string& text) { add(text, OutKind::Header, 0); }

    // A line of the program as it is, after the modal fixes it needs.
    void verbatim(const Block& b, bool incBefore)
    {
        if (b.isMove && !hasDistanceWord(b) && m_outIncremental != incBefore) {
            add(incBefore ? "G91" : "G90", OutKind::Mode, b.line);
            m_outIncremental = incBefore;
        }
        std::string text = b.text;
        if (b.isMove && !b.motionWord && m_outMotion != b.motion) {
            const std::string word = motionWord(b.motion);
            if (word.empty())
                warn(b.line, "Modal cycle or probe continues after an inserted move; check this "
                             "line", Path());
            else
                text = withMotionWord(text, word);
        }
        if (b.isMove && !b.feedWord && b.feedKnown && (!m_outFeedKnown || m_outFeed != b.feed)
            && b.motion != Motion::Rapid)
            add("F" + formatFeed(b.feed), OutKind::FeedRestore, b.line);
        add(text, OutKind::Verbatim, b.line);
        if (b.motionWord || b.isMove)
            m_outMotion = b.motion;
        if (hasDistanceWord(b))
            m_outIncremental = b.incremental;
        if (b.feedKnown && (b.feedWord || b.isMove)) {
            m_outFeed = b.feed;
            m_outFeedKnown = true;
        }
        if (b.isMove) {
            if (b.end.knownXY())
                m_cur = pt(b.end.x, b.end.y);
            if (b.end.kz)
                m_curZ = b.end.z;
        }
    }

    // The words of a split or removed move that are not geometry (F, S, M, comments, modes).
    void extras(const Block& b, bool incBefore)
    {
        const std::string e = extrasOf(b);
        if (e.empty())
            return;
        if (!hasDistanceWord(b) && m_outIncremental != incBefore) {
            add(incBefore ? "G91" : "G90", OutKind::Mode, b.line);
            m_outIncremental = incBefore;
        }
        add(e, OutKind::Extras, b.line);
        if (hasDistanceWord(b))
            m_outIncremental = b.incremental;
        if (b.feedWord) {
            m_outFeed = b.feed;
            m_outFeedKnown = true;
        }
    }

    void retract(int line, Point at)
    {
        absolute(line);
        add("G0 Z" + formatNumber(m_s.safeZ, m_dec), OutKind::Retract, line);
        m_outMotion = Motion::Rapid;
        m_exit = at;
        m_curZ = m_s.safeZ;
        m_state = State::Retracted;
        ++m_r.stats.retracts;
        m_r.preview.retracts.push_back(at);
    }

    // Rapid at safe Z to p; then a plunge to z at the plunge feed and the program's feed, or
    // nothing (the caller continues with a line of the program).
    void reenter(int line, Point p, double z, bool plunge, double feed, bool feedKnown)
    {
        absolute(line);
        rapidXY(line, p);
        if (plunge) {
            add("G1 Z" + formatNumber(z, m_dec) + " F" + formatFeed(m_s.plungeFeed),
                OutKind::Plunge, line);
            m_outMotion = Motion::Feed;
            m_outFeed = m_s.plungeFeed;
            m_outFeedKnown = true;
            m_curZ = z;
            if (feedKnown) {
                add("F" + formatFeed(feed), OutKind::FeedRestore, line);
                m_outFeed = feed;
            } else {
                warn(line, "No feed is known here; the plunge feed stays in force", Path());
            }
            m_r.preview.plunges.push_back(p);
        } else {
            ++m_r.stats.rejoins;
        }
        m_state = State::Normal;
    }

    void rapidZ(int line, double z)
    {
        add("G0 Z" + formatNumber(z, m_dec), OutKind::Rapid, line);
        m_outMotion = Motion::Rapid;
        m_curZ = z;
    }

    // Retracted -> XYOff: the program moved up (a pure Z line, already written) above p.
    void leaveRetracted(Point programXY)
    {
        m_programXY = programXY;
        m_state = State::XYOff;
        ++m_r.stats.rejoins;
    }

    // XYOff -> Normal by a move of the program that gives X and Y.
    void xyRestored() { m_state = State::Normal; }

    // XYOff -> Normal by a rapid at safe Z to the program's XY.
    void restoreXY(int line)
    {
        absolute(line);
        const double z = m_curZ;
        const bool raise = z < m_s.safeZ;
        if (raise)
            rapidZ(line, m_s.safeZ);
        m_exit = m_cur;
        rapidXY(line, m_programXY);
        if (raise)
            rapidZ(line, z);
        m_state = State::Normal;
    }

    // One segment of a kept run, from the current output point.
    void segment(const Block& b, const Path& piece, std::size_t seg)
    {
        absolute(b.line);
        const Point e = piece.end(seg);
        const std::string xs = formatNumber(e.x, m_dec), ys = formatNumber(e.y, m_dec);
        const Point ev = pt(std::strtod(xs.c_str(), nullptr), std::strtod(ys.c_str(), nullptr));
        if (ev.x == m_cur.x && ev.y == m_cur.y)
            return;                                   // nothing left after rounding
        ArcInfo a;
        Path one;
        one.moveTo(piece.start(seg)).bulgeTo(e, piece.v[seg].bulge);
        if (arcOf(piece, seg, a)) {
            const bool cw = a.sweep < 0.0;
            double ci = a.centre.x - m_cur.x, cj = a.centre.y - m_cur.y;
            if (b.arcAbsolute) {
                ci = a.centre.x;
                cj = a.centre.y;
            }
            const std::string is = formatNumber(ci, m_dec), js = formatNumber(cj, m_dec);
            const double iv = std::strtod(is.c_str(), nullptr), jv = std::strtod(js.c_str(), nullptr);
            const Point c = b.arcAbsolute ? pt(iv, jv) : pt(m_cur.x + iv, m_cur.y + jv);
            const double travel = controllerTravel(m_cur, c, ev, cw);
            if (std::fabs(travel - a.sweep) <= 1e-3) {
                add(std::string(cw ? "G2" : "G3") + " X" + xs + " Y" + ys + " I" + is + " J" + js,
                    OutKind::Split, b.line);
                m_outMotion = cw ? Motion::CW : Motion::CCW;
                m_cur = ev;
                ++m_r.stats.arcLinesOut;
                m_r.preview.keptArcs.push_back(one);
                return;
            }
            ++m_r.stats.arcsAsLines;
            const double sag = a.radius * (1.0 - std::cos(a.sweep / 2.0));
            warn(b.line, "A short arc piece (sagitta " + formatNumber(std::fabs(sag), m_dec + 2)
                             + ") is written as G1: its rounded words would turn the other way",
                 one);
        }
        add("G1 X" + xs + " Y" + ys, OutKind::Split, b.line);
        m_outMotion = Motion::Feed;
        m_cur = ev;
        ++m_r.stats.lineLinesOut;
        m_r.preview.keptLines.push_back(one);
    }

    void keptWhole(const Path& p)
    {
        for (std::size_t i = 0; i < p.segmentCount(); ++i) {
            Path one;
            one.moveTo(p.start(i)).bulgeTo(p.end(i), p.v[i].bulge);
            (p.isArc(i) ? m_r.preview.keptArcs : m_r.preview.keptLines).push_back(one);
        }
    }

    void warn(int line, const std::string& msg, const Path& geom)
    {
        m_r.warnings.push_back({line, msg, geom});
    }

    State state() const { return m_state; }
    Point current() const { return m_cur; }
    void setCurrent(Point p) { m_cur = p; }

private:
    void add(const std::string& text, OutKind kind, int line)
    {
        m_r.out.push_back({text, kind, line});
    }
    void absolute(int line)
    {
        if (m_outIncremental) {
            add("G90", OutKind::Mode, line);
            m_outIncremental = false;
        }
    }
    void rapidXY(int line, Point p)
    {
        const std::string xs = formatNumber(p.x, m_dec), ys = formatNumber(p.y, m_dec);
        add("G0 X" + xs + " Y" + ys, OutKind::Rapid, line);
        m_outMotion = Motion::Rapid;
        m_cur = pt(std::strtod(xs.c_str(), nullptr), std::strtod(ys.c_str(), nullptr));
        m_r.preview.newRapids.push_back({m_exit, p});
    }

    const Settings& m_s;
    TrimResult& m_r;
    int m_dec;
    Motion m_outMotion = Motion::None;
    bool m_outIncremental = false;
    double m_outFeed = 0.0;
    bool m_outFeedKnown = false;
    State m_state = State::Normal;
    Point m_cur;
    double m_curZ = 0.0;
    Point m_exit;
    Point m_programXY;
};

std::string headerComment(const Settings& s)
{
    std::string name = s.boundaryName;
    for (char& c : name)
        if (c == '(' || c == ')')
            c = c == '(' ? '[' : ']';
    return "(Trimmed by gcode_trim: boundary " + name + ", mode "
           + (s.outside ? "outside" : "inside") + ", " + s.date + ")";
}

} // namespace

std::string TrimResult::text(const std::string& eol) const
{
    std::string s;
    for (const OutLine& l : out) {
        s += l.text;
        s += eol;
    }
    return s;
}

Preview previewOf(const Program& prog)
{
    Preview pv;
    for (const Block& b : prog.blocks) {
        Path p;
        if (!xyMovePath(b, p) || length(p) <= 0.0)
            continue;
        if (b.motion == Motion::Rapid)
            pv.originalRapid.push_back(p);
        else
            pv.originalFeed.push_back(p);
    }
    return pv;
}

TrimResult trimProgram(const Program& prog, const Region& region, const Settings& s)
{
    TrimResult r;
    if (prog.unitsMixed) {
        r.error = "The program switches between G20 and G21 with motion in both; not supported";
        return r;
    }
    if (region.empty()) {
        r.error = "No boundary region";
        return r;
    }
    r.preview = previewOf(prog);
    const Locator loc(region);

    // ---- Classify the blocks ----
    enum class Kind { Other, Cut, Ramp, PlungeRemoved };
    const std::size_t n = prog.blocks.size();
    std::vector<Kind> kind(n, Kind::Other);
    std::vector<int> source(n, -1);
    Paths paths;
    std::vector<std::size_t> blockOf;
    for (std::size_t i = 0; i < n; ++i) {
        const Block& b = prog.blocks[i];
        if (!b.isMove)
            continue;
        if (s.passThrough.count(static_cast<int>(i))) {
            ++r.stats.passedThrough;
            continue;
        }
        // The program's own plunge to cutting depth at a point on the removed side.
        if (pureZ(b) && b.start.kz && b.end.z < b.start.z && s.atDepth(b.end.z)) {
            const Location at = loc.locate(pt(b.start.x, b.start.y), 0.0);
            if (at == (s.outside ? Location::Inside : Location::Outside)) {
                kind[i] = Kind::PlungeRemoved;
                ++r.stats.plungesRemoved;
            }
            continue;
        }
        Path p;
        if (b.motion == Motion::Rapid) {
            if (s.outside && xyMovePath(b, p) && length(p) > 0.0 && b.start.kz && b.end.kz
                && std::min(b.start.z, b.end.z) < s.safeZ && !loc.avoids(p)) {
                ++r.stats.rapidsAcross;
                r.warnings.push_back({b.line, "Rapid below safe Z crosses the keep-out zone; "
                                              "not changed", p});
            }
            continue;
        }
        if (!xyFeedPath(b, p)) {
            if ((b.motion == Motion::Feed || b.motion == Motion::CW || b.motion == Motion::CCW)
                && b.start.kz && s.atDepth(b.start.z) && !b.start.knownXY() && !b.machineMove)
                r.warnings.push_back({b.line, "Feed move at cutting depth from an unknown XY "
                                              "position; passed through", Path()});
            continue;
        }
        if (!b.start.kz || !b.end.kz)
            continue;
        if (b.start.z == b.end.z) {
            if (!s.atDepth(b.start.z) || length(p) <= 0.0)
                continue;
            kind[i] = Kind::Cut;
            source[i] = static_cast<int>(paths.size());
            paths.push_back(p);
            blockOf.push_back(i);
        } else if (s.atDepth(b.start.z) || s.atDepth(b.end.z)) {
            kind[i] = Kind::Ramp;
            if (length(p) > 0.0 && !(s.outside ? loc.avoids(p) : loc.within(p))) {
                ++r.stats.rampsWhole;
                r.warnings.push_back(
                    {b.line, "Ramp/helix (XY and Z together) leaves the kept side; kept whole", p});
            }
        }
    }

    // ---- Clip all cut moves at once ----
    const std::vector<ClipPiece> pieces = loc.clipOpen(paths);
    std::vector<std::vector<Run>> runs(paths.size());
    for (const ClipPiece& pc : pieces) {
        const std::size_t src = static_cast<std::size_t>(pc.source);
        const bool kept = keptSide(pc.side, s.outside);
        std::vector<Run>& rs = runs[src];
        if (rs.empty() || rs.back().kept != kept) {
            Run run;
            run.kept = kept;
            run.s0 = pc.s0;
            rs.push_back(run);
        }
        rs.back().s1 = pc.s1;
        rs.back().pieces.push_back(&pc.path);
        const double len = pc.s1 - pc.s0;
        if (kept) {
            r.stats.keptLength += len;
            r.stats.keptGeomLength += length(pc.path);
        } else {
            r.stats.removedLength += len;
            r.stats.removedGeomLength += length(pc.path);
        }
    }
    for (std::size_t k = 0; k < paths.size(); ++k) {
        const Block& b = prog.blocks[blockOf[k]];
        if (runs[k].empty()) {
            kind[blockOf[k]] = Kind::Other;     // refused by the library: pass through
            r.warnings.push_back({b.line, "Move could not be clipped (outside the input "
                                          "domain); passed through", paths[k]});
            continue;
        }
        ++r.stats.cutMoves;
        r.stats.cutLength += length(paths[k]);
        if (b.motion != Motion::Feed)
            ++r.stats.arcsIn;
    }

    // ---- Write ----
    Writer w(prog, s, r);
    std::size_t first = 0;
    if (n > 0) {
        const std::string& t = prog.blocks[0].text;
        if (t.find_first_not_of(" \t%") == std::string::npos && t.find('%') != std::string::npos) {
            w.verbatim(prog.blocks[0], false);
            first = 1;
        }
    }
    w.header(headerComment(s));

    bool incBefore = false;
    for (std::size_t i = 0; i < first; ++i)
        incBefore = prog.blocks[i].incremental;
    for (std::size_t i = first; i < n; ++i) {
        const Block& b = prog.blocks[i];
        const Block& prev = prog.blocks[i > 0 ? i - 1 : 0];
        const Point start = pt(b.start.x, b.start.y);
        if (kind[i] == Kind::Cut) {
            if (w.state() == State::XYOff)
                w.restoreXY(b.line);
            const std::vector<Run>& rs = runs[static_cast<std::size_t>(source[i])];
            const Path& whole = paths[static_cast<std::size_t>(source[i])];
            const bool allKept = rs.size() == 1 && rs[0].kept;
            const bool allRemoved = rs.size() == 1 && !rs[0].kept;
            if (allKept) {
                ++r.stats.movesKept;
                if (w.state() == State::Retracted)
                    w.reenter(b.line, start, b.start.z, true, prev.feed, prev.feedKnown);
                w.verbatim(b, incBefore);
                w.keptWhole(whole);
            } else {
                if (allRemoved)
                    ++r.stats.movesRemoved;
                else
                    ++r.stats.movesSplit;
                w.extras(b, incBefore);
                for (const Run& run : rs) {
                    if (!run.kept) {
                        if (w.state() != State::Retracted)
                            w.retract(b.line, w.current());
                        continue;
                    }
                    if (w.state() == State::Retracted)
                        w.reenter(b.line, run.pieces.front()->v.front().p, b.start.z, true,
                                  b.feed, b.feedKnown);
                    for (const Path* pc : run.pieces)
                        for (std::size_t sg = 0; sg < pc->segmentCount(); ++sg)
                            w.segment(b, *pc, sg);
                }
                if (w.state() == State::Normal)
                    w.setCurrent(pt(b.end.x, b.end.y));
            }
        } else if (kind[i] == Kind::PlungeRemoved) {
            // The program plunges where nothing is kept: stay up.
            w.extras(b, incBefore);
            if (w.state() != State::Retracted)
                w.retract(b.line, w.current());
        } else if (b.isMove && w.state() == State::Retracted) {
            if (pureZ(b) && !s.atDepth(b.end.z)) {
                // The program moves up: follow it in Z, catch up in XY later.
                w.verbatim(b, incBefore);
                w.leaveRetracted(start);
            } else if (pureZ(b) && b.motion == Motion::Feed) {
                // A feed plunge of the program at a kept point: rapid above it, then the line.
                w.reenter(b.line, start, b.start.z, false, 0.0, false);
                w.verbatim(b, incBefore);
            } else if (b.start.kz && s.atDepth(b.start.z)) {
                w.reenter(b.line, start, b.start.z, true, prev.feed, prev.feedKnown);
                w.verbatim(b, incBefore);
            } else {
                w.reenter(b.line, start, b.start.z, false, 0.0, false);
                if (b.start.kz)
                    w.rapidZ(b.line, b.start.z);
                w.verbatim(b, incBefore);
            }
        } else if (b.isMove && w.state() == State::XYOff) {
            if (pureZ(b) && !s.atDepth(b.end.z)) {
                w.verbatim(b, incBefore);
            } else if ((b.motion == Motion::Rapid || b.motion == Motion::Feed) && b.hasX
                       && b.hasY && !b.incremental && !b.machineMove && b.end.kz
                       && !s.atDepth(b.end.z)) {
                w.verbatim(b, incBefore);
                w.xyRestored();
            } else {
                w.restoreXY(b.line);
                w.verbatim(b, incBefore);
            }
        } else {
            w.verbatim(b, incBefore);
        }
        incBefore = b.incremental;
    }
    return r;
}

} // namespace gt
