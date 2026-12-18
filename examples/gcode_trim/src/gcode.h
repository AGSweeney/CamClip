// G-code Trim: a parser for a grblHAL-style G-code dialect. SPDX-License-Identifier: MIT
//
// Every line of the file becomes one Block that keeps its text. The parser follows the modal
// state (motion, plane, distance modes, units, feed) and the tool position, so that each motion
// block knows where it starts and ends. Positions are in program units and in the active work
// coordinate system; an axis whose position cannot be known (after G28, G53, a change of work
// coordinate system, an expression) is marked unknown until an absolute word sets it again.
#pragma once

#include <string>
#include <vector>

namespace gt {

enum class Units { MM, Inch };
enum class Motion { None, Rapid, Feed, CW, CCW, Cycle, Probe };
enum class Plane { XY, XZ, YZ };

struct Pos {
    double x = 0.0, y = 0.0, z = 0.0;
    bool kx = false, ky = false, kz = false;   // known
    bool knownXY() const { return kx && ky; }
    bool known() const { return kx && ky && kz; }
};

struct Word {
    char        letter = 0;   // upper case
    double      value = 0.0;
    std::string text;         // the number as written
};

// One line of the program.
struct Block {
    std::string text;          // the line without its end of line
    int         line = 0;      // 1-based line number in the file
    std::vector<Word> words;   // outside comments, in order
    std::string comments;      // every comment of the line, with its delimiters

    // What the block does.
    bool   motionWord = false;     // an explicit G0..G3, G38.x, G73, G8x, G80 in the line
    bool   isMove = false;         // the tool moves under the modal motion (axis words)
    bool   machineMove = false;    // G53, G28, G30: the end is not in work coordinates
    Motion motion = Motion::None;  // the modal motion in force for this block
    Plane  plane = Plane::XY;
    bool   incremental = false;    // G91 in force
    bool   arcAbsolute = false;    // G90.1 in force (I J K absolute)
    bool   hasX = false, hasY = false, hasZ = false;
    Pos    start, end;             // positions before and after the block
    bool   haveCentre = false;     // an arc in the XY plane with a valid centre
    double cx = 0.0, cy = 0.0;     // its centre
    bool   fullCircle = false;     // an XY arc that returns to its start
    double feed = 0.0;             // modal feed after the block
    bool   feedKnown = false;
    bool   feedWord = false;       // an F word in this block
    bool   unsupported = false;    // expressions, multi-turn arcs, ...: passed through as is

    bool hasWord(char letter) const;
};

struct ParseWarning {
    int         line = 0;
    std::string message;
};

struct Program {
    std::vector<Block> blocks;
    Units  units = Units::MM;
    bool   unitsStated = false;     // a G20 or G21 in the program
    bool   unitsMixed = false;      // both G20 and G21 with motion between them: not supported
    int    decimals = 4;            // decimals of coordinates in the program (or the default)
    bool   decimalsDetected = false;
    std::string eol = "\n";
    double maxZ = 0.0;              // highest known Z the program reaches
    bool   maxZKnown = false;
    double plungeFeed = 0.0;        // feed of the last G1 plunge (pure Z, downward)
    bool   plungeFeedKnown = false;
    double firstFeed = 0.0;
    bool   firstFeedKnown = false;
    std::vector<ParseWarning> warnings;
};

Program parseProgram(const std::string& text);

// Number formatting for output: fixed decimals, no negative zero.
std::string formatNumber(double v, int decimals);
// A feed: up to 3 decimals, trailing zeros dropped.
std::string formatFeed(double v);

} // namespace gt
