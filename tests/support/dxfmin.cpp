// CamClip v1. SPDX-License-Identifier: MIT

#include "dxfmin.h"

#include <algorithm>
#include <charconv>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <sstream>
#include <unordered_map>

#include "gen.h"
#include "parse_double.h"

namespace camclip {
namespace test {

namespace {

const double kPi = 3.14159265358979323846;

struct Group {
    int         code = 0;
    std::string value;
};

struct Entity {
    std::string        type;
    std::vector<Group> groups;
};

struct Piece {
    Path        path;
    std::string layer;
    int         entity = 0;
    int         count = 1;
    bool        circle = false;
    bool        used = false;
};

std::string trimmed(const std::string& s)
{
    std::size_t a = 0, b = s.size();
    while (a < b && (s[a] == ' ' || s[a] == '\t' || s[a] == '\r' || s[a] == '\n'))
        ++a;
    while (b > a && (s[b - 1] == ' ' || s[b - 1] == '\t' || s[b - 1] == '\r' || s[b - 1] == '\n'))
        --b;
    return s.substr(a, b - a);
}

bool parseInt(const std::string& s, int& out)
{
    const char* first = s.data();
    const char* last = s.data() + s.size();
    if (first != last && *first == '+')
        ++first;
    const std::from_chars_result r = std::from_chars(first, last, out);
    return r.ec == std::errc() && r.ptr == last;
}

bool parseDouble(const std::string& s, double& out)
{
    const char* first = s.data();
    const char* last = s.data() + s.size();
    if (first != last && *first == '+')
        ++first;
    return parseDoubleField(first, last, out) && std::isfinite(out);
}

Point pt(double x, double y)
{
    Point p;
    p.x = x;
    p.y = y;
    return p;
}

double dist(Point a, Point b) { return std::hypot(a.x - b.x, a.y - b.y); }
bool same(Point a, Point b) { return a.x == b.x && a.y == b.y; }

// Cosine and sine of an angle in degrees, exact at the multiples of a quarter turn.
void cosSinDeg(double deg, double& c, double& s)
{
    double r = std::fmod(deg, 360.0);
    if (r < 0.0)
        r += 360.0;
    if (r == 0.0) {
        c = 1.0;
        s = 0.0;
    } else if (r == 90.0) {
        c = 0.0;
        s = 1.0;
    } else if (r == 180.0) {
        c = -1.0;
        s = 0.0;
    } else if (r == 270.0) {
        c = 0.0;
        s = -1.0;
    } else {
        c = std::cos(r * kPi / 180.0);
        s = std::sin(r * kPi / 180.0);
    }
}

Vertex vx(Point p, double bulge, int entity)
{
    Vertex v;
    v.p = p;
    v.bulge = bulge;
    v.tag.user = entity;
    return v;
}

// Fields common to all entities.
struct Common {
    std::string layer = "0";
    bool        paper = false;
    bool        mirror = false;     // extrusion (0, 0, -1): x is negated, arcs turn round
    bool        tilted = false;     // any other extrusion than (0, 0, 1)
    bool        bad = false;        // a number could not be read
};

Common commonOf(const Entity& e)
{
    Common c;
    double nx = 0.0, ny = 0.0, nz = 1.0;
    for (const Group& g : e.groups) {
        if (g.code == 8) {
            c.layer = g.value;
        } else if (g.code == 67) {
            int v = 0;
            if (parseInt(g.value, v) && v == 1)
                c.paper = true;
        } else if (g.code == 210 || g.code == 220 || g.code == 230) {
            double v = 0.0;
            if (!parseDouble(g.value, v))
                c.bad = true;
            else if (g.code == 210)
                nx = v;
            else if (g.code == 220)
                ny = v;
            else
                nz = v;
        }
    }
    const double len = std::sqrt(nx * nx + ny * ny + nz * nz);
    if (len > 0.0) {
        const bool axial = std::fabs(nx) <= 1e-9 * len && std::fabs(ny) <= 1e-9 * len;
        c.tilted = !axial;
        c.mirror = axial && nz < 0.0;
    }
    return c;
}

// Reads the first group with the given code as a number. Missing: 0. Unreadable: bad.
double number(const Entity& e, int code, bool& bad)
{
    for (const Group& g : e.groups) {
        if (g.code == code) {
            double v = 0.0;
            if (!parseDouble(g.value, v))
                bad = true;
            return v;
        }
    }
    return 0.0;
}

int integer(const Entity& e, int code)
{
    for (const Group& g : e.groups) {
        if (g.code == code) {
            int v = 0;
            if (parseInt(g.value, v))
                return v;
            double d = 0.0;
            if (parseDouble(g.value, d))
                return static_cast<int>(d);
            return 0;
        }
    }
    return 0;
}

// Removes zero-length lines; a closed path also loses a repeated closing point. Returns
// false if nothing usable is left.
bool tidyPolyline(Path& p)
{
    std::vector<Vertex>& v = p.v;
    if (p.closed && v.size() > 1 && same(v.front().p, v.back().p))
        v.pop_back();
    for (std::size_t i = 0; i + 1 < v.size();) {
        if (same(v[i].p, v[i + 1].p))
            v.erase(v.begin() + static_cast<std::ptrdiff_t>(i));
        else
            ++i;
    }
    if (p.closed && v.size() > 1 && same(v.front().p, v.back().p))
        v.pop_back();
    if (!p.closed && !v.empty()) {
        v.back().bulge = 0.0;
    }
    if (v.size() < 2)
        return false;
    if (p.closed && v.size() == 2 && v[0].bulge == 0.0 && v[1].bulge == 0.0)
        return false;                         // there and back along one line
    return true;
}

bool lastIsLine(const Path& p)
{
    return p.v.size() >= 2 && p.v[p.v.size() - 2].bulge == 0.0;
}

bool firstIsLine(const Path& p)
{
    return p.v.size() >= 2 && p.v[0].bulge == 0.0;
}

// Appends b to a. b starts within the join tolerance of the end of a. A line takes up the
// gap; two arcs get a line between them, because moving the end of an arc changes the arc.
void joinPaths(Path& a, const Path& b)
{
    if (same(a.v.back().p, b.v.front().p) || lastIsLine(a)) {
        a.v.pop_back();
        a.v.insert(a.v.end(), b.v.begin(), b.v.end());
    } else if (firstIsLine(b)) {
        a.v.back().bulge = 0.0;
        a.v.back().tag = b.v.front().tag;
        a.v.insert(a.v.end(), b.v.begin() + 1, b.v.end());
    } else {
        a.v.back().bulge = 0.0;
        a.v.back().tag = Tag();
        a.v.back().tag.kind = SegKind::Generated;
        a.v.insert(a.v.end(), b.v.begin(), b.v.end());
    }
}

// Makes an open path whose ends are within the join tolerance a closed one.
void closePath(Path& p)
{
    if (same(p.v.back().p, p.v.front().p) || lastIsLine(p)) {
        p.v.pop_back();
    } else if (firstIsLine(p)) {
        p.v.front().p = p.v.back().p;
        p.v.pop_back();
    } else {
        p.v.back().bulge = 0.0;
        p.v.back().tag = Tag();
        p.v.back().tag.kind = SegKind::Generated;
    }
    p.closed = true;
}

std::size_t segmentsOf(const Path& p)
{
    if (p.v.empty())
        return 0;
    return p.closed ? p.v.size() : p.v.size() - 1;
}

bool hasArc(const Path& p)
{
    const std::size_t n = segmentsOf(p);
    for (std::size_t i = 0; i < n; ++i)
        if (p.v[i].bulge != 0.0)
            return true;
    return false;
}

// The largest distance from the start of an open path to one of its vertices or to the
// middle of one of its arcs.
double reachOf(const Path& p)
{
    const Point o = p.v.front().p;
    double reach = 0.0;
    const std::size_t n = segmentsOf(p);
    for (std::size_t i = 0; i < n; ++i) {
        const Point a = p.v[i].p, b = p.v[i + 1].p;
        reach = std::max(reach, dist(o, b));
        if (p.v[i].bulge != 0.0) {
            // The middle of the arc lies bulge * chord / 2 to the right of the chord.
            const double k = 0.5 * p.v[i].bulge;
            const Point m = pt(0.5 * (a.x + b.x) + k * (b.y - a.y), 0.5 * (a.y + b.y) - k * (b.x - a.x));
            reach = std::max(reach, dist(o, m));
        }
    }
    return reach;
}

// Is an open chain whose ends are within the join tolerance a loop? It must have something
// to enclose (three segments, or two with an arc, or one arc that comes back to its start),
// and unless its ends are one point it must leave its start by more than the tolerance: a
// chain that stays within the tolerance of its start, such as one short arc, has ends that
// are close because it is small, not because it returns.
bool isLoop(const Path& chain, double tol)
{
    const std::size_t n = segmentsOf(chain);
    if (!(n >= 3 || hasArc(chain)))
        return false;
    const double own = dist(chain.v.back().p, chain.v.front().p);
    if (own > tol)
        return false;
    if (own == 0.0)
        return n >= 2;
    return reachOf(chain) > tol;
}

// The ends of the open pieces in a hash grid of cell size tol.
class EndGrid {
public:
    EndGrid(const std::vector<Piece>& pieces, double tol) : m_pieces(pieces), m_tol(tol)
    {
        for (std::size_t i = 0; i < pieces.size(); ++i) {
            if (pieces[i].path.closed)
                continue;
            m_cells[key(pieces[i].path.v.front().p)].push_back(static_cast<int>(2 * i));
            m_cells[key(pieces[i].path.v.back().p)].push_back(static_cast<int>(2 * i + 1));
        }
    }

    // The nearest end of an unused piece on the layer within tol of p: 2 * piece + end, or
    // -1. Ties go to the lowest number. *found receives the distance.
    int nearest(Point p, const std::string& layer, double* found) const
    {
        int best = -1;
        double bestDist = 0.0;
        const std::int64_t cx = cell(p.x), cy = cell(p.y);
        for (std::int64_t dx = -1; dx <= 1; ++dx) {
            for (std::int64_t dy = -1; dy <= 1; ++dy) {
                const auto it = m_cells.find(pack(cx + dx, cy + dy));
                if (it == m_cells.end())
                    continue;
                for (int e : it->second) {
                    const Piece& q = m_pieces[static_cast<std::size_t>(e / 2)];
                    if (q.used || q.layer != layer)
                        continue;
                    const Point end = (e & 1) ? q.path.v.back().p : q.path.v.front().p;
                    const double d = dist(p, end);
                    if (d > m_tol)
                        continue;
                    if (best < 0 || d < bestDist || (d == bestDist && e < best)) {
                        best = e;
                        bestDist = d;
                    }
                }
            }
        }
        if (found)
            *found = bestDist;
        return best;
    }

private:
    std::int64_t cell(double x) const { return static_cast<std::int64_t>(std::floor(x / m_tol)); }
    static std::uint64_t pack(std::int64_t x, std::int64_t y)
    {
        return (static_cast<std::uint64_t>(x) * 0x9E3779B97F4A7C15ull)
               ^ (static_cast<std::uint64_t>(y) + 0x7F4A7C15ull
                  + (static_cast<std::uint64_t>(x) << 21));
    }
    std::uint64_t key(Point p) const { return pack(cell(p.x), cell(p.y)); }

    const std::vector<Piece>&                           m_pieces;
    double                                              m_tol;
    std::unordered_map<std::uint64_t, std::vector<int>> m_cells;
};

// Extends the chain at its end for as long as an unused piece end matches.
void extendForward(Path& chain, int& count, const std::string& layer, std::vector<Piece>& pieces,
                   const EndGrid& grid, double tol)
{
    for (;;) {
        double d = 0.0;
        const int e = grid.nearest(chain.v.back().p, layer, &d);
        if (e < 0)
            return;
        // The chain returns to its own start at least as closely: it is a loop, stop here.
        const double own = dist(chain.v.back().p, chain.v.front().p);
        if (own <= d && isLoop(chain, tol))
            return;
        Piece& q = pieces[static_cast<std::size_t>(e / 2)];
        q.used = true;
        count += q.count;
        joinPaths(chain, (e & 1) ? reversedCopy(q.path) : q.path);
    }
}

// Free ends of two open chains of one layer that lie within the tolerance of each other are
// one point as well. The pass above takes the nearest free end at each step, and where more
// than two ends lie within the tolerance of each other (a cluster) it can leave two chains
// whose free ends are that close: the end it took was nearer, and the one it left is then
// nearest to an end that is already used. Such chains are joined here, the closest pair first
// (ties by contour and end), until no pair is left. Joining keeps the positions of the two
// outer ends, so every pair that can arise is a pair of ends of the chains as they are now:
// the chains with an end within the tolerance of another chain's end are found once, and each
// join removes one chain, so this ends. A free end within the tolerance of a joint inside a
// chain (three ends at one point) stays free: a path passes a point once.
void joinOpenChains(std::vector<DxfContour>& contours, double tol, std::vector<std::string>& warnings)
{
    auto endOf = [&](std::size_t c, int which) {
        const Path& p = contours[c].path;
        return which == 0 ? p.v.front().p : p.v.back().p;
    };
    std::vector<std::size_t> candidates;
    {
        std::vector<Piece> ends;                 // the open contours as pieces, for the grid
        std::vector<std::size_t> owner;
        for (std::size_t c = 0; c < contours.size(); ++c) {
            if (contours[c].path.closed || contours[c].path.v.empty())
                continue;
            Piece q;
            q.path = contours[c].path;
            q.layer = contours[c].layer;
            ends.push_back(q);
            owner.push_back(c);
        }
        const EndGrid grid(ends, tol);
        for (std::size_t i = 0; i < ends.size(); ++i) {
            bool near = false;
            for (int which = 0; which < 2 && !near; ++which) {
                ends[i].used = true;             // not its own ends
                double d = 0.0;
                near = grid.nearest(endOf(owner[i], which), ends[i].layer, &d) >= 0;
                ends[i].used = false;
            }
            if (near)
                candidates.push_back(owner[i]);
        }
    }
    std::vector<bool> gone(contours.size(), false);
    for (;;) {
        bool found = false;
        std::size_t bi = 0, bj = 0;
        int ei = 0, ej = 0;
        double best = 0.0;
        for (std::size_t x = 0; x < candidates.size(); ++x) {
            const std::size_t i = candidates[x];
            if (gone[i] || contours[i].path.closed)
                continue;
            for (std::size_t y = x + 1; y < candidates.size(); ++y) {
                const std::size_t j = candidates[y];
                if (gone[j] || contours[j].path.closed || contours[j].layer != contours[i].layer)
                    continue;
                for (int wi = 0; wi < 2; ++wi)
                    for (int wj = 0; wj < 2; ++wj) {
                        const double d = dist(endOf(i, wi), endOf(j, wj));
                        if (d <= tol && (!found || d < best)) {
                            found = true;
                            best = d;
                            bi = i;
                            bj = j;
                            ei = wi;
                            ej = wj;
                        }
                    }
            }
        }
        if (!found)
            break;
        // a ends at its joined end, b starts at its own.
        Path a = ei == 0 ? reversedCopy(contours[bi].path) : contours[bi].path;
        const Path b = ej == 1 ? reversedCopy(contours[bj].path) : contours[bj].path;
        joinPaths(a, b);
        DxfContour& c = contours[bi];
        c.pieces += contours[bj].pieces;
        c.firstEntity = std::min(c.firstEntity, contours[bj].firstEntity);
        c.fromCircle = false;
        gone[bj] = true;
        if (isLoop(a, tol))
            closePath(a);
        c.path = a;
        if (!tidyPolyline(c.path)) {
            warnings.push_back("a chain collapsed to nothing and was left out");
            gone[bi] = true;
        }
    }
    std::vector<DxfContour> kept;
    for (std::size_t c = 0; c < contours.size(); ++c)
        if (!gone[c])
            kept.push_back(std::move(contours[c]));
    contours.swap(kept);
}

} // namespace

std::size_t DxfDrawing::closedCount() const
{
    std::size_t n = 0;
    for (const DxfContour& c : contours)
        if (c.path.closed)
            ++n;
    return n;
}

std::size_t DxfDrawing::openCount() const
{
    return contours.size() - closedCount();
}

bool readDxfText(const std::string& data, DxfDrawing& out, std::string* error, double joinTol)
{
    out = DxfDrawing();
    auto fail = [error](const std::string& why) {
        if (error)
            *error = why;
        return false;
    };
    if (data.compare(0, 18, "AutoCAD Binary DXF") == 0)
        return fail("Binary DXF is not supported");
    if (trimmed(data).empty())
        return fail("The file is empty");

    // Group code and value, one per line.
    std::vector<Group> groups;
    {
        std::size_t pos = 0;
        std::vector<std::string> lines;
        while (pos <= data.size()) {
            const std::size_t nl = data.find('\n', pos);
            const std::size_t end = nl == std::string::npos ? data.size() : nl;
            lines.push_back(data.substr(pos, end - pos));
            if (nl == std::string::npos)
                break;
            pos = nl + 1;
        }
        while (!lines.empty() && trimmed(lines.back()).empty())
            lines.pop_back();
        for (std::size_t i = 0; i + 1 < lines.size(); i += 2) {
            Group g;
            if (!parseInt(trimmed(lines[i]), g.code))
                return fail("Not a DXF file: line " + std::to_string(i + 1)
                            + " is not a group code");
            g.value = trimmed(lines[i + 1]);
            groups.push_back(g);
        }
        if (groups.empty())
            return fail("Not a DXF file");
    }

    // Sections.
    std::vector<Entity> entities;
    bool haveEntities = false;
    {
        std::string section;
        bool inEntities = false;
        for (std::size_t i = 0; i < groups.size(); ++i) {
            const Group& g = groups[i];
            if (g.code == 0 && g.value == "SECTION") {
                section.clear();
                if (i + 1 < groups.size() && groups[i + 1].code == 2)
                    section = groups[++i].value;
                inEntities = section == "ENTITIES";
                haveEntities = haveEntities || inEntities;
                continue;
            }
            if (g.code == 0 && (g.value == "ENDSEC" || g.value == "EOF")) {
                section.clear();
                inEntities = false;
                continue;
            }
            if (section == "HEADER" && g.code == 9 && g.value == "$INSUNITS"
                && i + 1 < groups.size() && groups[i + 1].code == 70) {
                parseInt(groups[i + 1].value, out.insunits);
                continue;
            }
            if (!inEntities)
                continue;
            if (g.code == 0) {
                Entity e;
                e.type = g.value;
                entities.push_back(e);
            } else if (!entities.empty()) {
                entities.back().groups.push_back(g);
            }
        }
    }
    if (!haveEntities)
        return fail("No ENTITIES section");

    switch (out.insunits) {
    case 1: out.toMm = 25.4; out.unitsStated = true; break;
    case 2: out.toMm = 304.8; out.unitsStated = true; break;
    case 4: out.toMm = 1.0; out.unitsStated = true; break;
    case 5: out.toMm = 10.0; out.unitsStated = true; break;
    case 6: out.toMm = 1000.0; out.unitsStated = true; break;
    default: out.toMm = 25.4; out.unitsStated = false; break;
    }
    const double tol = joinTol >= 0.0 ? joinTol : dxfJoinTolMm / out.toMm;

    std::vector<Piece> pieces;
    int tiltedCount = 0;
    auto skip = [&out](const std::string& type) { ++out.skipped[type]; };

    for (std::size_t i = 0; i < entities.size(); ++i) {
        const Entity& e = entities[i];
        const int number_ = static_cast<int>(i);
        if (e.type == "VERTEX" || e.type == "SEQEND")
            continue;                                    // taken with their POLYLINE below
        Common c = commonOf(e);
        // The vertices of a POLYLINE follow it up to SEQEND.
        std::size_t lastVertex = i;
        if (e.type == "POLYLINE") {
            while (lastVertex + 1 < entities.size() && entities[lastVertex + 1].type == "VERTEX")
                ++lastVertex;
        }
        if (c.paper) {
            ++out.paperSpace;
            continue;
        }
        Piece piece;
        piece.layer = c.layer;
        piece.entity = number_;
        bool bad = c.bad;
        bool made = false;

        if (e.type == "LINE") {
            const Point a = pt(number(e, 10, bad), number(e, 20, bad));
            const Point b = pt(number(e, 11, bad), number(e, 21, bad));
            if (!bad) {
                ++out.counts.line;
                if (same(a, b)) {
                    out.warnings.push_back("LINE of no length left out");
                } else {
                    piece.path.v.push_back(vx(a, 0.0, number_));
                    piece.path.v.push_back(vx(b, 0.0, number_));
                    made = true;
                }
            }
        } else if (e.type == "ARC" || e.type == "CIRCLE") {
            if (c.tilted) {
                skip(e.type);
                ++tiltedCount;
                continue;
            }
            double cx = number(e, 10, bad);
            const double cy = number(e, 20, bad);
            const double r = number(e, 40, bad);
            const double a0 = e.type == "ARC" ? number(e, 50, bad) : 0.0;
            const double a1 = e.type == "ARC" ? number(e, 51, bad) : 0.0;
            if (!bad && !(r > 0.0))
                bad = true;
            if (!bad) {
                if (c.mirror)
                    cx = -cx;
                double sweep = std::fmod(a1 - a0, 360.0);
                if (sweep <= 0.0)
                    sweep += 360.0;
                if (e.type == "CIRCLE" || sweep == 360.0) {
                    ++(e.type == "CIRCLE" ? out.counts.circle : out.counts.arc);
                    piece.path = genCircle(pt(cx, cy), r);
                    for (Vertex& v : piece.path.v)
                        v.tag.user = number_;
                    piece.circle = true;
                } else {
                    ++out.counts.arc;
                    double c0 = 0.0, s0 = 0.0, c1 = 0.0, s1 = 0.0;
                    cosSinDeg(a0, c0, s0);
                    cosSinDeg(a1, c1, s1);
                    const double sign = c.mirror ? -1.0 : 1.0;
                    const double bulge = std::tan(sweep * kPi / 720.0);
                    piece.path.v.push_back(vx(pt(cx + sign * r * c0, cy + r * s0), sign * bulge,
                                              number_));
                    piece.path.v.push_back(vx(pt(cx + sign * r * c1, cy + r * s1), 0.0, number_));
                }
                made = true;
            }
        } else if (e.type == "LWPOLYLINE" || e.type == "POLYLINE") {
            const int flags = integer(e, 70);
            const bool lw = e.type == "LWPOLYLINE";
            if (!lw && (flags & (16 | 64)) != 0) {       // polygon mesh, polyface mesh
                skip(e.type);
                i = lastVertex;
                continue;
            }
            // A 3D polyline that lies in one plane of constant z is ordinary 2D geometry
            // (the digitised sample drawings are written this way). Its vertices are in
            // world coordinates and carry no bulge. One that leaves the plane is skipped.
            const bool threeD = !lw && (flags & 8) != 0;
            if (threeD) {
                bool flat = true, haveZ = false, badZ = false;
                double z0 = 0.0;
                for (std::size_t k = i + 1; k <= lastVertex; ++k) {
                    const double z = number(entities[k], 30, badZ);
                    if (!haveZ)
                        z0 = z;
                    haveZ = true;
                    if (z != z0)
                        flat = false;
                }
                if (!flat || badZ) {
                    skip(e.type);
                    i = lastVertex;
                    continue;
                }
                c.tilted = false;
                c.mirror = false;
            }
            if (c.tilted) {
                skip(e.type);
                ++tiltedCount;
                i = lastVertex;
                continue;
            }
            const double sign = c.mirror ? -1.0 : 1.0;
            piece.path.closed = (flags & 1) != 0;
            int vertices = 0;
            if (lw) {
                bool open = false;
                for (const Group& g : e.groups) {
                    double v = 0.0;
                    if (g.code != 10 && g.code != 20 && g.code != 42)
                        continue;
                    if (!parseDouble(g.value, v)) {
                        bad = true;
                        break;
                    }
                    if (g.code == 10) {
                        piece.path.v.push_back(vx(pt(sign * v, 0.0), 0.0, number_));
                        open = true;
                    } else if (open && g.code == 20) {
                        piece.path.v.back().p.y = v;
                    } else if (open) {
                        piece.path.v.back().bulge = sign * v;
                    }
                }
            } else {
                for (std::size_t k = i + 1; k <= lastVertex; ++k) {
                    const Entity& ve = entities[k];
                    ++vertices;
                    if ((integer(ve, 70) & 16) != 0)
                        continue;                        // spline frame control point
                    const double x = number(ve, 10, bad);
                    const double y = number(ve, 20, bad);
                    const double b = threeD ? 0.0 : number(ve, 42, bad);
                    piece.path.v.push_back(vx(pt(sign * x, y), sign * b, number_));
                }
                i = lastVertex;
            }
            if (!bad) {
                ++(lw ? out.counts.lwpolyline : out.counts.polyline);
                out.counts.vertex += vertices;
                if (tidyPolyline(piece.path))
                    made = true;
                else
                    out.warnings.push_back(e.type + " without a usable segment left out");
            }
        } else if (e.type == "POINT") {
            ++out.counts.point;
            continue;
        } else {
            skip(e.type);
            continue;
        }

        if (bad) {
            skip(e.type);
            out.warnings.push_back(e.type + " with an unreadable number left out");
            continue;
        }
        if (made)
            pieces.push_back(piece);
    }
    if (tiltedCount > 0)
        out.warnings.push_back(std::to_string(tiltedCount)
                               + " entities not in the XY plane, skipped");
    if (out.paperSpace > 0)
        out.warnings.push_back(std::to_string(out.paperSpace) + " paper-space entities ignored");
    for (const auto& kv : out.skipped)
        out.warnings.push_back(std::to_string(kv.second) + " " + kv.first + " skipped");

    // Chain the open pieces of each layer.
    const EndGrid grid(pieces, tol > 0.0 ? tol : 1e-300);
    for (std::size_t i = 0; i < pieces.size(); ++i) {
        Piece& p = pieces[i];
        if (p.used)
            continue;
        p.used = true;
        DxfContour c;
        c.layer = p.layer;
        c.firstEntity = p.entity;
        c.fromCircle = p.circle;
        c.path = p.path;
        c.pieces = p.count;
        if (!c.path.closed && tol > 0.0) {
            extendForward(c.path, c.pieces, c.layer, pieces, grid, tol);
            c.path = reversedCopy(c.path);
            extendForward(c.path, c.pieces, c.layer, pieces, grid, tol);
            c.path = reversedCopy(c.path);
            if (isLoop(c.path, tol))
                closePath(c.path);
            if (!tidyPolyline(c.path)) {
                out.warnings.push_back("a chain collapsed to nothing and was left out");
                continue;
            }
        }
        out.contours.push_back(c);
    }
    if (tol > 0.0)
        joinOpenChains(out.contours, tol, out.warnings);
    std::stable_sort(out.contours.begin(), out.contours.end(),
                     [](const DxfContour& a, const DxfContour& b) {
                         return a.firstEntity < b.firstEntity;
                     });
    return true;
}

bool readDxf(const std::string& fileName, DxfDrawing& out, std::string* error, double joinTol)
{
    std::ifstream f(fileName.c_str(), std::ios::binary);
    if (!f) {
        out = DxfDrawing();
        if (error)
            *error = "Cannot open " + fileName;
        return false;
    }
    std::ostringstream ss;
    ss << f.rdbuf();
    return readDxfText(ss.str(), out, error, joinTol);
}

} // namespace test
} // namespace camclip
