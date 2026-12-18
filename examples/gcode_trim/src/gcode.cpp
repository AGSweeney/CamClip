// G-code Trim: G-code parser. SPDX-License-Identifier: MIT

#include "gcode.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>

namespace gt {

namespace {

char upper(char c) { return static_cast<char>(std::toupper(static_cast<unsigned char>(c))); }
bool isDigit(char c) { return c >= '0' && c <= '9'; }
bool isSpace(char c) { return c == ' ' || c == '\t' || c == '\r' || c == '\n'; }

int decimalsOf(const std::string& number)
{
    const std::size_t dot = number.find('.');
    if (dot == std::string::npos)
        return 0;
    int n = 0;
    for (std::size_t i = dot + 1; i < number.size() && isDigit(number[i]); ++i)
        ++n;
    return n;
}

// Splits a line into words and comments. False if the line holds something this parser does
// not read (an expression or a parameter), which is then passed through unchanged.
bool lex(const std::string& line, std::vector<Word>& words, std::string& comments)
{
    bool ok = true;
    std::size_t i = 0;
    const std::size_t n = line.size();
    while (i < n) {
        const char c = line[i];
        if (isSpace(c) || c == '%' || (c == '/' && words.empty())) {
            ++i;
            continue;
        }
        if (c == '(') {
            const std::size_t close = line.find(')', i);
            const std::size_t end = close == std::string::npos ? n : close + 1;
            comments += line.substr(i, end - i);
            i = end;
            continue;
        }
        if (c == ';') {
            comments += line.substr(i);
            break;
        }
        if (c == '#' || c == '[' || c == '$' || c == '=' || c == '<') {
            ok = false;
            break;
        }
        if (!std::isalpha(static_cast<unsigned char>(c))) {
            ok = false;
            break;
        }
        Word w;
        w.letter = upper(c);
        ++i;
        while (i < n && isSpace(line[i]))
            ++i;
        std::string num;
        if (i < n && (line[i] == '+' || line[i] == '-'))
            num += line[i++];
        while (i < n && (isDigit(line[i]) || line[i] == '.' || line[i] == ' ' || line[i] == '\t')) {
            if (line[i] != ' ' && line[i] != '\t')
                num += line[i];
            ++i;
        }
        if (num.empty() || num == "+" || num == "-" || num == ".") {
            ok = false;
            break;
        }
        char* endp = nullptr;
        w.value = std::strtod(num.c_str(), &endp);
        if (endp == num.c_str() || !std::isfinite(w.value)) {
            ok = false;
            break;
        }
        w.text = num;
        words.push_back(w);
    }
    return ok;
}

int gcode10(double v) { return static_cast<int>(std::lround(v * 10.0)); }

} // namespace

bool Block::hasWord(char letter) const
{
    for (const Word& w : words)
        if (w.letter == letter)
            return true;
    return false;
}

std::string formatNumber(double v, int decimals)
{
    char buf[64];
    std::snprintf(buf, sizeof buf, "%.*f", decimals, v);
    std::string s = buf;
    // No negative zero.
    bool zero = true;
    for (char c : s)
        if (c >= '1' && c <= '9')
            zero = false;
    if (zero && !s.empty() && s[0] == '-')
        s.erase(0, 1);
    return s;
}

std::string formatFeed(double v)
{
    std::string s = formatNumber(v, 3);
    if (s.find('.') != std::string::npos) {
        while (!s.empty() && s.back() == '0')
            s.pop_back();
        if (!s.empty() && s.back() == '.')
            s.pop_back();
    }
    return s;
}

Program parseProgram(const std::string& text)
{
    Program prog;
    if (text.find("\r\n") != std::string::npos)
        prog.eol = "\r\n";

    // Modal state.
    Motion motion = Motion::None;
    Plane plane = Plane::XY;
    bool incremental = false;
    bool arcAbsolute = false;
    bool haveUnits = false;
    Units units = Units::MM;
    bool movedSinceUnits = false;
    double feed = 0.0;
    bool feedKnown = false;
    Pos pos;
    int maxDecimals = -1;
    bool warnedPlane = false;

    auto warn = [&](int line, const std::string& msg) { prog.warnings.push_back({line, msg}); };

    std::size_t at = 0;
    int lineNo = 0;
    while (at <= text.size()) {
        std::size_t nl = text.find('\n', at);
        if (nl == std::string::npos) {
            if (at == text.size())
                break;
            nl = text.size();
        }
        std::string lineText = text.substr(at, nl - at);
        if (!lineText.empty() && lineText.back() == '\r')
            lineText.pop_back();
        at = nl + 1;
        ++lineNo;

        Block b;
        b.text = lineText;
        b.line = lineNo;
        b.start = pos;

        const bool ok = lex(lineText, b.words, b.comments);
        if (!ok) {
            b.unsupported = true;
            const std::size_t first = lineText.find_first_not_of(" \t");
            const bool system = first != std::string::npos && lineText[first] == '$';
            if (!system) {
                warn(lineNo, "Line not understood (expression, parameter or unknown syntax); "
                             "passed through, position assumed unknown");
                pos.kx = pos.ky = pos.kz = false;
            }
        }

        // G codes of the line.
        bool g53 = false, g28 = false, g30 = false, g92 = false, g10 = false, g4 = false;
        bool wcsChange = false, g92reset = false;
        Motion lineMotion = motion;
        if (ok) {
            for (const Word& w : b.words) {
                if (w.letter != 'G')
                    continue;
                const int g = gcode10(w.value);
                switch (g) {
                case 0: lineMotion = Motion::Rapid; b.motionWord = true; break;
                case 10: lineMotion = Motion::Feed; b.motionWord = true; break;
                case 20: lineMotion = Motion::CW; b.motionWord = true; break;
                case 30: lineMotion = Motion::CCW; b.motionWord = true; break;
                case 382: case 383: case 384: case 385:
                    lineMotion = Motion::Probe; b.motionWord = true; break;
                case 730: case 810: case 820: case 830: case 840: case 850: case 860: case 870:
                case 880: case 890: case 760:
                    lineMotion = Motion::Cycle; b.motionWord = true; break;
                case 800: lineMotion = Motion::None; b.motionWord = true; break;
                case 170: plane = Plane::XY; break;
                case 180: plane = Plane::XZ; break;
                case 190: plane = Plane::YZ; break;
                case 200: case 210: {
                    const Units u = g == 200 ? Units::Inch : Units::MM;
                    if (haveUnits && u != units && movedSinceUnits)
                        prog.unitsMixed = true;
                    if (!haveUnits) {
                        prog.units = u;
                        prog.unitsStated = true;
                    }
                    haveUnits = true;
                    units = u;
                    movedSinceUnits = false;
                    break;
                }
                case 900: incremental = false; break;
                case 910: incremental = true; break;
                case 901: arcAbsolute = true; break;
                case 911: arcAbsolute = false; break;
                case 530: g53 = true; break;
                case 280: g28 = true; break;
                case 300: g30 = true; break;
                case 920: g92 = true; break;
                case 921: case 922: case 923: g92reset = true; break;
                case 100: g10 = true; break;
                case 40: g4 = true; break;
                case 540: case 550: case 560: case 570: case 580: case 590: case 591: case 592:
                case 593:
                    wcsChange = true; break;
                case 930:
                    warn(lineNo, "G93 inverse time feed is not supported; feeds of split moves "
                                 "will be wrong");
                    break;
                case 70: case 80:
                    warn(lineNo, "Lathe diameter/radius mode (G7/G8) is not supported");
                    break;
                default: break;
                }
            }
        }
        motion = lineMotion;
        b.motion = motion;
        b.plane = plane;
        b.incremental = incremental;
        b.arcAbsolute = arcAbsolute;

        // Words.
        double vx = 0, vy = 0, vz = 0, vi = 0, vj = 0, vr = 0, vp = 0;
        bool hi = false, hj = false, hr = false, hp = false;
        if (ok) {
            for (const Word& w : b.words) {
                switch (w.letter) {
                case 'X': b.hasX = true; vx = w.value; break;
                case 'Y': b.hasY = true; vy = w.value; break;
                case 'Z': b.hasZ = true; vz = w.value; break;
                case 'I': hi = true; vi = w.value; break;
                case 'J': hj = true; vj = w.value; break;
                case 'R': hr = true; vr = w.value; break;
                case 'P': hp = true; vp = w.value; break;
                case 'F':
                    feed = w.value;
                    feedKnown = true;
                    b.feedWord = true;
                    if (!prog.firstFeedKnown) {
                        prog.firstFeed = w.value;
                        prog.firstFeedKnown = true;
                    }
                    break;
                default: break;
                }
                if (w.letter == 'X' || w.letter == 'Y' || w.letter == 'Z' || w.letter == 'I'
                    || w.letter == 'J' || w.letter == 'K' || w.letter == 'R')
                    maxDecimals = std::max(maxDecimals, decimalsOf(w.text));
            }
        }
        b.feed = feed;
        b.feedKnown = feedKnown;
        const bool axes = b.hasX || b.hasY || b.hasZ;

        if (ok) {
            if (wcsChange || g92reset) {
                pos.kx = pos.ky = pos.kz = false;
            }
            if (g92) {
                if (b.hasX) { pos.x = vx; pos.kx = true; }
                if (b.hasY) { pos.y = vy; pos.ky = true; }
                if (b.hasZ) { pos.z = vz; pos.kz = true; }
            } else if (g10) {
                if (b.hasX) pos.kx = false;
                if (b.hasY) pos.ky = false;
                if (b.hasZ) pos.kz = false;
            } else if (g28 || g30) {
                b.isMove = true;
                b.machineMove = true;
                pos.kx = pos.ky = pos.kz = false;
            } else if (g4) {
                // Dwell: P is a time, no axis moves.
            } else if (axes && motion != Motion::None) {
                b.isMove = true;
                movedSinceUnits = true;
                Pos e = pos;
                auto axis = [&](bool has, double v, double& p, bool& k) {
                    if (!has)
                        return;
                    if (g53) {
                        k = false;
                    } else if (incremental) {
                        if (k)
                            p += v;
                    } else {
                        p = v;
                        k = true;
                    }
                };
                axis(b.hasX, vx, e.x, e.kx);
                axis(b.hasY, vy, e.y, e.ky);
                axis(b.hasZ, vz, e.z, e.kz);
                if (g53)
                    b.machineMove = true;
                if (motion == Motion::Cycle) {
                    e.kz = false;
                } else if (motion == Motion::Probe) {
                    if (b.hasX) e.kx = false;
                    if (b.hasY) e.ky = false;
                    if (b.hasZ) e.kz = false;
                } else if ((motion == Motion::CW || motion == Motion::CCW) && !g53) {
                    if (plane != Plane::XY) {
                        if (!warnedPlane)
                            warn(lineNo, "Arcs outside the XY plane (G18/G19) are not clipped; "
                                         "they are passed through");
                        warnedPlane = true;
                    } else if (hp && std::lround(vp) != 1) {
                        b.unsupported = true;
                        warn(lineNo, "Multi-turn arc (P word) is not clipped; passed through");
                    } else if (pos.knownXY() && e.knownXY()) {
                        const double dx = e.x - pos.x, dy = e.y - pos.y;
                        if (hr) {
                            const double d2 = dx * dx + dy * dy;
                            double h2 = 4.0 * vr * vr - d2;
                            if (d2 == 0.0) {
                                b.unsupported = true;
                                warn(lineNo, "R-form arc with its end at its start; passed through");
                            } else {
                                if (h2 < 0.0 && -h2 <= 1e-9 * 4.0 * vr * vr)
                                    h2 = 0.0;
                                if (h2 < 0.0) {
                                    b.unsupported = true;
                                    warn(lineNo, "R-form arc radius too small for its chord; "
                                                 "passed through");
                                } else {
                                    double h = -std::sqrt(h2) / std::sqrt(d2);
                                    if (motion == Motion::CCW)
                                        h = -h;
                                    if (vr < 0.0)
                                        h = -h;
                                    b.cx = pos.x + 0.5 * (dx - dy * h);
                                    b.cy = pos.y + 0.5 * (dy + dx * h);
                                    b.haveCentre = true;
                                }
                            }
                        } else if (hi || hj || arcAbsolute) {
                            if (arcAbsolute) {
                                b.cx = vi;
                                b.cy = vj;
                            } else {
                                b.cx = pos.x + vi;
                                b.cy = pos.y + vj;
                            }
                            b.haveCentre = true;
                            // A controller of the grbl family runs a full circle when the
                            // angle from start to end about the centre is under 5e-7 rad,
                            // as after incremental moves that do not add up exactly.
                            const double rx = pos.x - b.cx, ry = pos.y - b.cy;
                            const double tx = e.x - b.cx, ty = e.y - b.cy;
                            const double turn =
                                std::atan2(rx * ty - ry * tx, rx * tx + ry * ty);
                            b.fullCircle = (dx == 0.0 && dy == 0.0)
                                           || (std::fabs(turn) <= 5e-7 && (rx != 0.0 || ry != 0.0)
                                               && (tx != 0.0 || ty != 0.0) && rx * tx + ry * ty > 0.0);
                            if (b.fullCircle) {
                                e.x = pos.x;
                                e.y = pos.y;
                            }
                            if (b.fullCircle && b.cx == pos.x && b.cy == pos.y) {
                                b.haveCentre = false;
                                b.unsupported = true;
                                warn(lineNo, "Arc with its centre at its start; passed through");
                            }
                        } else {
                            b.unsupported = true;
                            warn(lineNo, "Arc without I J or R; passed through");
                        }
                    }
                }
                pos = e;
            } else if ((motion == Motion::CW || motion == Motion::CCW) && (hi || hj) && !axes) {
                warn(lineNo, "Arc without an end point; passed through");
                b.unsupported = true;
            } else if (axes && motion == Motion::None) {
                warn(lineNo, "Axis words without a motion mode; passed through");
            }
        }
        b.end = pos;

        if (b.isMove && b.end.kz) {
            if (!prog.maxZKnown || b.end.z > prog.maxZ) {
                prog.maxZ = b.end.z;
                prog.maxZKnown = true;
            }
        }
        if (b.isMove && motion == Motion::Feed && b.hasZ && !b.hasX && !b.hasY && b.start.kz
            && b.end.kz && b.end.z < b.start.z && feedKnown) {
            prog.plungeFeed = feed;
            prog.plungeFeedKnown = true;
        }
        prog.blocks.push_back(std::move(b));
    }

    if (maxDecimals >= 1) {
        prog.decimals = std::min(maxDecimals, 6);
        prog.decimalsDetected = true;
    } else {
        prog.decimals = prog.units == Units::Inch ? 5 : 4;
    }
    if (prog.unitsMixed)
        warn(0, "The program switches between G20 and G21 with motion in both: not supported");
    return prog;
}

} // namespace gt
