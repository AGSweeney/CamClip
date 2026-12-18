// CamClip v1. SPDX-License-Identifier: MIT

#include "gen.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <fstream>

#ifndef CAMCLIP_DXF_DIR
#define CAMCLIP_DXF_DIR ""
#endif
#ifndef CAMCLIP_SAMPLE_DIR
#define CAMCLIP_SAMPLE_DIR ""
#endif
#ifndef CAMCLIP_SOURCE_DIR
#define CAMCLIP_SOURCE_DIR ""
#endif
#ifndef CAMCLIP_PARANOID
#define CAMCLIP_PARANOID 0
#endif
#ifndef CAMCLIP_TIMING_GATES
#define CAMCLIP_TIMING_GATES 0
#endif

namespace camclip {
namespace test {

namespace {

const double kPi = 3.14159265358979323846;

Point pt(double x, double y)
{
    Point p;
    p.x = x;
    p.y = y;
    return p;
}
Point sub(Point a, Point b) { return pt(a.x - b.x, a.y - b.y); }
double dot(Point a, Point b) { return a.x * b.x + a.y * b.y; }
double cross(Point a, Point b) { return a.x * b.y - a.y * b.x; }
double norm(Point a) { return std::hypot(a.x, a.y); }

Vertex vx(Point p, double bulge = 0.0)
{
    Vertex v;
    v.p = p;
    v.bulge = bulge;
    return v;
}

std::uint64_t splitmix(std::uint64_t& x)
{
    x += 0x9E3779B97F4A7C15ull;
    std::uint64_t z = x;
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
    return z ^ (z >> 31);
}

std::uint64_t rotl(std::uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }

// Angle at a between the directions to b and to c, 0 .. pi.
double angleAt(Point a, Point b, Point c)
{
    const Point u = sub(b, a);
    const Point w = sub(c, a);
    return std::atan2(std::fabs(cross(u, w)), dot(u, w));
}

// Is the direction angle a (radians) inside the arc that starts at a0 and sweeps by sweep?
bool angleInSweep(double a, double a0, double sweep)
{
    double d = a - a0;
    if (sweep >= 0.0) {
        d = std::fmod(d, 2.0 * kPi);
        if (d < 0.0)
            d += 2.0 * kPi;
        return d <= sweep;
    }
    d = std::fmod(-d, 2.0 * kPi);
    if (d < 0.0)
        d += 2.0 * kPi;
    return d <= -sweep;
}

// Smallest and largest distance from o to the segment a -> b with the given bulge.
void distanceRange(Point o, Point a, Point b, double bulge, double& lo, double& hi)
{
    const double da = norm(sub(a, o));
    const double db = norm(sub(b, o));
    hi = std::max(da, db);
    lo = std::min(da, db);
    if (bulge == 0.0) {
        const Point d = sub(b, a);
        const double len2 = dot(d, d);
        if (len2 > 0.0) {
            const double t = dot(sub(o, a), d) / len2;
            if (t > 0.0 && t < 1.0)
                lo = std::min(lo, std::fabs(cross(d, sub(o, a))) / std::sqrt(len2));
        }
        return;
    }
    Point c;
    double r = 0.0;
    arcCentre(a, b, bulge, c, r);
    const double a0 = std::atan2(a.y - c.y, a.x - c.x);
    const double sweep = sweepOfBulge(bulge);
    const Point oc = sub(o, c);
    const double doc = norm(oc);
    if (doc == 0.0) {
        lo = std::min(lo, r);
        hi = std::max(hi, r);
        return;
    }
    const double toward = std::atan2(oc.y, oc.x);
    if (angleInSweep(toward, a0, sweep))
        lo = std::min(lo, std::fabs(doc - r));
    if (angleInSweep(toward + kPi, a0, sweep))
        hi = std::max(hi, doc + r);
}

// Smallest and largest distance from o to a closed path.
void distanceRange(Point o, const Path& path, double& lo, double& hi)
{
    lo = 0.0;
    hi = 0.0;
    const std::size_t n = path.v.size();
    for (std::size_t i = 0; i < n; ++i) {
        double l = 0.0, h = 0.0;
        distanceRange(o, path.v[i].p, path.v[(i + 1) % n].p, path.v[i].bulge, l, h);
        if (i == 0 || l < lo)
            lo = l;
        if (i == 0 || h > hi)
            hi = h;
    }
}

Path scaledAbout(const Path& path, Point o, double f)
{
    Path r = path;
    for (Vertex& v : r.v) {
        v.p.x = o.x + (v.p.x - o.x) * f;
        v.p.y = o.y + (v.p.y - o.y) * f;
    }
    return r;
}

} // namespace

// ---------------------------------------------------------------------------------- Rng

Rng::Rng(std::uint64_t seed)
{
    std::uint64_t x = seed;
    for (std::uint64_t& s : m_s)
        s = splitmix(x);
}

std::uint64_t Rng::next()
{
    const std::uint64_t result = rotl(m_s[1] * 5, 7) * 9;
    const std::uint64_t t = m_s[1] << 17;
    m_s[2] ^= m_s[0];
    m_s[3] ^= m_s[1];
    m_s[1] ^= m_s[2];
    m_s[0] ^= m_s[3];
    m_s[2] ^= t;
    m_s[3] = rotl(m_s[3], 45);
    return result;
}

double Rng::uniform()
{
    return static_cast<double>(next() >> 11) * (1.0 / 9007199254740992.0);
}

double Rng::uniform(double lo, double hi)
{
    return lo + (hi - lo) * uniform();
}

int Rng::range(int lo, int hi)
{
    if (hi <= lo)
        return lo;
    const std::uint64_t span = static_cast<std::uint64_t>(static_cast<std::int64_t>(hi) - lo) + 1;
    return static_cast<int>(lo + static_cast<std::int64_t>(next() % span));
}

bool Rng::coin(double probability)
{
    return uniform() < probability;
}

Rng Rng::fork(std::uint64_t stream) const
{
    std::uint64_t x = stream;
    const std::uint64_t a = splitmix(x);
    const std::uint64_t b = splitmix(x);
    return Rng(m_s[0] ^ a ^ rotl(m_s[2], 23) ^ (b * 0x9E3779B97F4A7C15ull));
}

// ------------------------------------------------------------------------ arc mathematics

double bulgeOfSweep(double sweep)
{
    return std::tan(sweep / 4.0);
}

double sweepOfBulge(double bulge)
{
    return 4.0 * std::atan(bulge);
}

void arcCentre(Point a, Point b, double bulge, Point& centre, double& radius)
{
    const Point d = sub(b, a);
    const double f = (1.0 - bulge * bulge) / (4.0 * bulge);
    centre.x = 0.5 * (a.x + b.x) - d.y * f;
    centre.y = 0.5 * (a.y + b.y) + d.x * f;
    radius = norm(d) * (1.0 + bulge * bulge) / (4.0 * std::fabs(bulge));
}

double bulgeOfCentre(Point a, Point b, Point centre, bool clockwise)
{
    const double h = 0.5 * norm(sub(b, a));
    double r = 0.5 * (norm(sub(a, centre)) + norm(sub(b, centre)));
    if (r < h)
        r = h;                                  // no circle of that radius: a half turn
    const double q = std::sqrt((r - h) * (r + h));
    const double side = cross(sub(b, a), sub(centre, a));    // > 0: centre on the left
    // Counter-clockwise with the centre on the left, or clockwise with it on the right, is
    // the arc under half a turn.
    const bool minor = clockwise ? (side <= 0.0) : (side >= 0.0);
    const double mag = minor ? h / (r + q) : (r + q) / h;
    return clockwise ? -mag : mag;
}

// --------------------------------------------------------------------------------- shapes

Path genPolygon(const std::vector<Point>& points)
{
    Path p;
    p.closed = true;
    for (const Point& q : points)
        p.v.push_back(vx(q));
    return p;
}

Path genOpen(const std::vector<Point>& points)
{
    Path p = genPolygon(points);
    p.closed = false;
    return p;
}

Path genRect(double xmin, double ymin, double xmax, double ymax)
{
    return genPolygon({pt(xmin, ymin), pt(xmax, ymin), pt(xmax, ymax), pt(xmin, ymax)});
}

Path genCircle(Point centre, double radius)
{
    Path p;
    p.closed = true;
    p.v.push_back(vx(pt(centre.x - radius, centre.y), 1.0));
    p.v.push_back(vx(pt(centre.x + radius, centre.y), 1.0));
    return p;
}

Path genRegularPolygon(int n, Point centre, double radius, double phase)
{
    Path p;
    p.closed = true;
    for (int i = 0; i < n; ++i) {
        const double a = phase + 2.0 * kPi * static_cast<double>(i) / static_cast<double>(n);
        p.v.push_back(vx(pt(centre.x + radius * std::cos(a), centre.y + radius * std::sin(a))));
    }
    return p;
}

Path genRoundedRect(Point centre, double halfX, double halfY, double cornerRadius)
{
    const double r = cornerRadius;
    const double q = std::sqrt(2.0) - 1.0;      // tan(pi / 8): a quarter turn
    const double x0 = centre.x - halfX, x1 = centre.x + halfX;
    const double y0 = centre.y - halfY, y1 = centre.y + halfY;
    // A side has no line when the corner radius is the whole half extent. That is decided
    // from the arguments and the two ends of the side are then one point by construction:
    // x0 + r and x1 - r are equal in exact arithmetic but round differently away from the
    // origin, and comparing them would leave a line of about 1e-16 between two arcs.
    const bool flatX = halfX == r, flatY = halfY == r;
    const double xa = flatX ? centre.x : x0 + r, xb = flatX ? centre.x : x1 - r;
    const double ya = flatY ? centre.y : y0 + r, yb = flatY ? centre.y : y1 - r;
    // Line start, then arc start, for each of the four sides.
    const Point lineStart[4] = {pt(xa, y0), pt(x1, ya), pt(xb, y1), pt(x0, yb)};
    const Point arcStart[4] = {pt(xb, y0), pt(x1, yb), pt(xa, y1), pt(x0, ya)};
    const bool sideHasLine[4] = {!flatX, !flatY, !flatX, !flatY};
    Path p;
    p.closed = true;
    for (int i = 0; i < 4; ++i) {
        // Also when the half extent exceeds the radius by less than the coordinates can show.
        const bool noLine = !sideHasLine[i]
                            || (lineStart[i].x == arcStart[i].x && lineStart[i].y == arcStart[i].y);
        if (!noLine)
            p.v.push_back(vx(lineStart[i]));
        if (r > 0.0)
            p.v.push_back(vx(arcStart[i], q));
    }
    return p;
}

Path genSlot(Point centre, double length, double width)
{
    const double r = 0.5 * width;
    const double h = 0.5 * length;
    Path p;
    p.closed = true;
    p.v.push_back(vx(pt(centre.x - h, centre.y - r)));
    p.v.push_back(vx(pt(centre.x + h, centre.y - r), 1.0));
    p.v.push_back(vx(pt(centre.x + h, centre.y + r)));
    p.v.push_back(vx(pt(centre.x - h, centre.y + r), 1.0));
    return p;
}

Path genDShape(Point centre, double radius, double cut)
{
    const double s = std::sqrt((radius - cut) * (radius + cut));
    const Point top = pt(centre.x + cut, centre.y + s);
    const Point bottom = pt(centre.x + cut, centre.y - s);
    Path p;
    p.closed = true;
    p.v.push_back(vx(top));
    p.v.push_back(vx(bottom, bulgeOfCentre(bottom, top, centre, false)));
    return p;
}

Path genLens(Point centre, double radius, double distance)
{
    const double h = 0.5 * distance;
    const double s = std::sqrt((radius - h) * (radius + h));
    const Point top = pt(centre.x, centre.y + s);
    const Point bottom = pt(centre.x, centre.y - s);
    Path p;
    p.closed = true;
    // The right side of the lens belongs to the left circle and the reverse. Each arc is the
    // minor arc over a chord of half length s whose centre lies h from the chord, so its bulge
    // is s / (radius + h). The bulge is computed from h itself and not from the stored end
    // points: for a small distance s rounds to the radius, the end points are those of a full
    // circle, and only the bulge (just under 1) still says how far apart the centres are.
    const double bulge = s / (radius + h);
    p.v.push_back(vx(bottom, bulge));
    p.v.push_back(vx(top, bulge));
    return p;
}

Path genFlatArc(double radius, double sagitta)
{
    const double chord = 2.0 * std::sqrt(sagitta * (2.0 * radius - sagitta));
    Path p;
    p.closed = false;
    p.v.push_back(vx(pt(0.0, 0.0), -2.0 * sagitta / chord));   // clockwise: bulges to +y
    p.v.push_back(vx(pt(chord, 0.0)));
    return p;
}

// --------------------------------------------------------------------------- random loops

Path randomStarLoop(Rng& rng, int n, Point centre, double rMin, double rMax, double arcProbability)
{
    if (n < 3)
        n = 3;
    // Angular jitter, limited so that every wedge is under half a turn.
    const double jitter = std::min(0.8, 0.45 * static_cast<double>(n) - 1.0);
    Path p;
    p.closed = true;
    for (int i = 0; i < n; ++i) {
        const double a = 2.0 * kPi * (static_cast<double>(i) + jitter * rng.uniform())
                         / static_cast<double>(n);
        const double r = rng.uniform(rMin, rMax);
        p.v.push_back(vx(pt(centre.x + r * std::cos(a), centre.y + r * std::sin(a))));
    }
    for (int i = 0; i < n; ++i) {
        const bool arc = rng.coin(arcProbability);
        const bool outward = rng.coin();
        const double u = rng.uniform(0.05, 1.0);
        if (!arc)
            continue;
        const Point a = p.v[static_cast<std::size_t>(i)].p;
        const Point b = p.v[static_cast<std::size_t>((i + 1) % n)].p;
        const double atA = angleAt(a, centre, b);
        const double atB = angleAt(b, centre, a);
        // The end tangents of the arc deviate from the chord by half its sweep. The arc lies
        // in the triangle of its chord and its two end tangents, and that triangle lies in
        // the wedge of the two vertices when the deviation is below these angles.
        double limit = outward ? std::min(kPi - atA, kPi - atB) : std::min(atA, atB);
        limit = 0.9 * std::min(limit, 0.5 * kPi);
        const double deviation = u * limit;
        const double bulge = std::tan(0.5 * deviation);
        p.v[static_cast<std::size_t>(i)].bulge = outward ? bulge : -bulge;
    }
    return p;
}

Paths randomLoopWithHoles(Rng& rng, int n, Point centre, double rMin, double rMax,
                          double arcProbability, int maxHoles)
{
    Paths out;
    out.push_back(randomStarLoop(rng, n, centre, rMin, rMax, arcProbability));
    double inner = 0.0, outer = 0.0;
    distanceRange(centre, out[0], inner, outer);
    const double room = 0.9 * inner;            // holes stay inside this disc
    std::vector<Point> hc;
    std::vector<double> hr;
    for (int h = 0; h < maxHoles; ++h) {
        for (int attempt = 0; attempt < 20; ++attempt) {
            const double rho = rng.uniform(0.08, 0.3) * room;
            const double dist = rng.uniform(0.0, 1.0) * (room - rho);
            const double ang = rng.uniform(0.0, 2.0 * kPi);
            const Point c = pt(centre.x + dist * std::cos(ang), centre.y + dist * std::sin(ang));
            bool free = true;
            for (std::size_t j = 0; j < hc.size(); ++j)
                if (norm(sub(c, hc[j])) <= 1.05 * (rho + hr[j]))
                    free = false;
            if (!free)
                continue;
            const int hn = rng.range(3, std::max(3, n / 3));
            Path hole = randomStarLoop(rng, hn, c, 0.4 * rho, rho, arcProbability);
            double lo = 0.0, hi = 0.0;
            distanceRange(c, hole, lo, hi);
            // An arc bulging outward may pass the largest vertex radius: bring the loop back
            // into its disc. A scaling keeps every bulge.
            hole = scaledAbout(hole, c, 0.999 * rho / hi);
            out.push_back(reversedCopy(hole));
            hc.push_back(c);
            hr.push_back(rho);
            break;
        }
    }
    return out;
}

namespace {

Path randomVertices(Rng& rng, int n, const Box& box, double arcProbability, double maxBulge)
{
    Path p;
    for (int i = 0; i < n; ++i) {
        const double x = rng.uniform(box.xmin, box.xmax);
        const double y = rng.uniform(box.ymin, box.ymax);
        const bool arc = rng.coin(arcProbability);
        const double b = rng.uniform(-maxBulge, maxBulge);
        p.v.push_back(vx(pt(x, y), arc ? b : 0.0));
    }
    return p;
}

} // namespace

Path randomCrossingLoop(Rng& rng, int n, const Box& box, double arcProbability, double maxBulge)
{
    Path p = randomVertices(rng, n, box, arcProbability, maxBulge);
    p.closed = true;
    return p;
}

Path randomOpenPath(Rng& rng, int n, const Box& box, double arcProbability, double maxBulge)
{
    Path p = randomVertices(rng, n, box, arcProbability, maxBulge);
    p.closed = false;
    if (!p.v.empty())
        p.v.back().bulge = 0.0;
    return p;
}

// ------------------------------------------------------------------ exact transformations

Point orient8(Point p, int k)
{
    k &= 7;
    if (k >= 4)
        p.y = -p.y;
    for (int q = k & 3; q > 0; --q) {
        const double x = p.x;
        p.x = -p.y;
        p.y = x;
    }
    return p;
}

Path orient8(const Path& path, int k)
{
    Path r = path;
    const bool mirror = (k & 7) >= 4;
    for (Vertex& v : r.v) {
        v.p = orient8(v.p, k);
        if (mirror)
            v.bulge = -v.bulge;
    }
    return r;
}

Paths orient8(const Paths& paths, int k)
{
    Paths r;
    for (const Path& p : paths)
        r.push_back(orient8(p, k));
    return r;
}

Path scalePow2(const Path& path, int exponent)
{
    Path r = path;
    for (Vertex& v : r.v) {
        v.p.x = std::ldexp(v.p.x, exponent);
        v.p.y = std::ldexp(v.p.y, exponent);
    }
    return r;
}

Paths scalePow2(const Paths& paths, int exponent)
{
    Paths r;
    for (const Path& p : paths)
        r.push_back(scalePow2(p, exponent));
    return r;
}

Path shifted(const Path& path, double dx, double dy)
{
    Path r = path;
    for (Vertex& v : r.v) {
        v.p.x += dx;
        v.p.y += dy;
    }
    return r;
}

Path reversedCopy(const Path& path)
{
    const std::size_t n = path.v.size();
    Path r;
    r.closed = path.closed;
    r.v.resize(n);
    for (std::size_t k = 0; k < n; ++k) {
        r.v[k].p = path.v[n - 1 - k].p;
        r.v[k].bulge = 0.0;
        r.v[k].tag = Tag();
        // New segment k is old segment n - 2 - k backwards; in a closed path the new last
        // segment is the old last one.
        if (k + 2 <= n) {
            r.v[k].bulge = -path.v[n - 2 - k].bulge;
            r.v[k].tag = path.v[n - 2 - k].tag;
        } else if (path.closed) {
            r.v[k].bulge = -path.v[n - 1].bulge;
            r.v[k].tag = path.v[n - 1].tag;
        }
    }
    return r;
}

Path rotatedStart(const Path& closedPath, std::size_t first)
{
    Path r = closedPath;
    if (!r.v.empty())
        std::rotate(r.v.begin(), r.v.begin() + static_cast<std::ptrdiff_t>(first % r.v.size()),
                    r.v.end());
    return r;
}

// ------------------------------------------------------------------------------- families

Paths genPencil(int n, Point centre, double halfLength, double gap)
{
    Paths out;
    for (int i = 0; i < n; ++i) {
        const double a = kPi * static_cast<double>(i) / static_cast<double>(n);
        const Point q = pt(centre.x + static_cast<double>(i % 4) * gap, centre.y);
        const Point d = pt(halfLength * std::cos(a), halfLength * std::sin(a));
        out.push_back(genOpen({pt(q.x - d.x, q.y - d.y), pt(q.x + d.x, q.y + d.y)}));
    }
    return out;
}

Paths genConcentricCircles(int n, Point centre, double firstRadius, double step)
{
    Paths out;
    for (int i = 0; i < n; ++i)
        out.push_back(genCircle(centre, firstRadius + static_cast<double>(i) * step));
    return out;
}

Paths genTangentCircles(int n, Point point, double firstRadius, double ratio)
{
    Paths out;
    double r = firstRadius;
    for (int i = 0; i < n; ++i) {
        Path c;
        c.closed = true;
        // Built from the common point so that every circle has it as a stored vertex.
        c.v.push_back(vx(point, 1.0));
        c.v.push_back(vx(pt(point.x + 2.0 * r, point.y), 1.0));
        out.push_back(c);
        r *= ratio;
    }
    return out;
}

Paths genKissingCircles(Point point, double leftRadius, double rightRadius)
{
    Paths out;
    Path left, right;
    left.closed = right.closed = true;
    // Both start at the common point, which is a stored vertex of each.
    left.v.push_back(vx(point, 1.0));
    left.v.push_back(vx(pt(point.x - 2.0 * leftRadius, point.y), 1.0));
    right.v.push_back(vx(point, 1.0));
    right.v.push_back(vx(pt(point.x + 2.0 * rightRadius, point.y), 1.0));
    out.push_back(left);
    out.push_back(right);
    return out;
}

Paths genThreeKissingCircles(double ra, double rb, double rc)
{
    // Centres A = (0, 0), B = (ra + rb, 0) and C above the x axis at ra + rc from A and
    // rb + rc from B.
    // cx = (ab^2 + ac^2 - bc^2) / (2 ab), with ac^2 - bc^2 = (ra - rb) (ra + rb + 2 rc) so that
    // a large third circle does not cancel the small ones away.
    const double ab = ra + rb, ac = ra + rc;
    const double cx = (ab * ab + (ra - rb) * (ab + 2.0 * rc)) / (2.0 * ab);
    const double cy = std::sqrt((ac - cx) * (ac + cx));
    Paths out;
    Path a, b;
    a.closed = b.closed = true;
    // A and B meet in the stored vertex (ra, 0).
    a.v.push_back(vx(pt(ra, 0.0), 1.0));
    a.v.push_back(vx(pt(-ra, 0.0), 1.0));
    b.v.push_back(vx(pt(ra, 0.0), 1.0));
    b.v.push_back(vx(pt(ra + 2.0 * rb, 0.0), 1.0));
    out.push_back(a);
    out.push_back(b);
    out.push_back(genCircle(pt(cx, cy), rc));
    return out;
}

Paths genPlateWithTouchingHole(double plateRadius, double holeRadius)
{
    Paths out;
    Path plate, hole;
    plate.closed = hole.closed = true;
    // Both start at the point of contact (plateRadius, 0). The hole runs clockwise.
    plate.v.push_back(vx(pt(plateRadius, 0.0), 1.0));
    plate.v.push_back(vx(pt(-plateRadius, 0.0), 1.0));
    hole.v.push_back(vx(pt(plateRadius, 0.0), -1.0));
    hole.v.push_back(vx(pt(plateRadius - 2.0 * holeRadius, 0.0), -1.0));
    out.push_back(plate);
    out.push_back(hole);
    return out;
}

Paths genTouchingSquares(double size, double shift)
{
    Paths out;
    out.push_back(genRect(0.0, 0.0, size, size));
    out.push_back(genRect(size, shift, 2.0 * size, shift + size));
    return out;
}

Paths genDiagonalLines(int n, double length, double pitch)
{
    Paths out;
    for (int i = 0; i < n; ++i) {
        const double y = static_cast<double>(i) * pitch;
        out.push_back(genOpen({pt(0.0, y), pt(length, y + length)}));
    }
    return out;
}

Path genKinkedFillet(double outer, double inner, double filletRadius, double kink)
{
    const double h = inner;
    const double r = filletRadius;
    const Point t1 = pt(h + r, h);                 // on the horizontal wall
    const Point t2 = pt(h, h + r);                 // on the vertical wall, before the turn
    const Point d = sub(t2, t1);
    const double c = std::cos(kink), s = std::sin(kink);
    const Point t2k = pt(t1.x + c * d.x - s * d.y, t1.y + s * d.x + c * d.y);
    Path p;
    p.closed = true;
    p.v.push_back(vx(pt(0.0, 0.0)));
    p.v.push_back(vx(pt(outer, 0.0)));
    p.v.push_back(vx(pt(outer, h)));
    p.v.push_back(vx(t1, -(std::sqrt(2.0) - 1.0)));   // a quarter turn, clockwise: concave
    p.v.push_back(vx(t2k));
    p.v.push_back(vx(pt(t2k.x, outer)));
    p.v.push_back(vx(pt(0.0, outer)));
    return p;
}

Paths genPlateWithSquareHole(double plateHalf, double holeHalf)
{
    Paths out;
    out.push_back(genRect(-plateHalf, -plateHalf, plateHalf, plateHalf));
    out.push_back(reversedCopy(genRect(-holeHalf, -holeHalf, holeHalf, holeHalf)));
    return out;
}

Path genIssue873Like()
{
    const double turn = std::acos(0.996268);
    const double y = 2.6 * std::tan(0.5 * turn);
    return genPolygon({pt(0.0, 0.0), pt(2.6, -y), pt(5.2, 0.0), pt(2.6, 40.0)});
}

Path genDigitisedOutline(std::uint64_t seed, int n)
{
    Rng rng(seed);
    Path p;
    p.closed = true;
    p.v.reserve(static_cast<std::size_t>(n));
    for (int i = 0; i < n; ++i) {
        const double a = 2.0 * kPi * static_cast<double>(i) / static_cast<double>(n);
        const double r = 100.0 + 8.0 * std::sin(7.0 * a) + 3.0 * std::sin(23.0 * a)
                         + rng.uniform(-0.02, 0.02);
        p.v.push_back(vx(pt(r * std::cos(a), r * std::sin(a))));
    }
    return p;
}

Path genLatheProfile(Rng& rng, int features, double scale)
{
    // The corners of a staircase: up the face, then along -x at the radius, with shoulders up and
    // down, grooves and tapers.
    std::vector<Point> c;
    double x = 0.0, r = rng.uniform(8.0, 25.0);
    c.push_back(pt(0.0, 0.0));
    c.push_back(pt(0.0, r));
    for (int f = 0; f < features; ++f) {
        const int kind = rng.range(0, 3);
        x -= rng.uniform(3.0, 12.0);
        c.push_back(pt(x, r));
        if (kind == 0 || kind == 1) {   // a shoulder up or down
            double dr = rng.uniform(1.5, 6.0);
            if (kind == 1 || r + dr > 40.0)
                dr = -std::min(dr, r - 4.0);
            if (std::fabs(dr) < 1.0)
                dr = 2.0;
            r += dr;
            c.push_back(pt(x, r));
        } else if (kind == 2) {         // a groove: down, along, up
            const double depth = rng.uniform(1.0, std::min(4.0, r - 3.0));
            const double width = rng.uniform(1.0, 5.0);
            c.push_back(pt(x, r - depth));
            x -= width;
            c.push_back(pt(x, r - depth));
            c.push_back(pt(x, r));
        } else {                        // a taper
            double dr = rng.uniform(-4.0, 4.0);
            if (r + dr < 4.0 || r + dr > 40.0)
                dr = -dr;
            x -= rng.uniform(3.0, 10.0);
            r += dr;
            c.push_back(pt(x, r));
        }
    }
    x -= rng.uniform(3.0, 12.0);
    c.push_back(pt(x, r));
    // Interior corners: left sharp, chamfered or rounded (a tangent arc), at most 0.4 of the
    // shorter leg; the radii and chamfers are small, as on a turned part.
    Path p;
    p.closed = false;
    p.v.push_back(vx(c[0]));
    for (std::size_t i = 1; i + 1 < c.size(); ++i) {
        const Point a = c[i - 1], v = c[i], b = c[i + 1];
        const double la = std::hypot(v.x - a.x, v.y - a.y), lb = std::hypot(b.x - v.x, b.y - v.y);
        const double ux = (v.x - a.x) / la, uy = (v.y - a.y) / la, wx = (b.x - v.x) / lb, wy = (b.y - v.y) / lb;
        const double turn = std::atan2(ux * wy - uy * wx, ux * wx + uy * wy);
        const int mod = rng.range(0, 2);
        const double cap = 0.4 * std::min(la, lb);
        if (mod == 0 || std::fabs(turn) < 0.05 || cap < 0.1) {
            p.v.push_back(vx(v));
            continue;
        }
        if (mod == 1) {                 // chamfer
            const double t = std::min(cap, rng.uniform(0.2, 2.0));
            p.v.push_back(vx(pt(v.x - t * ux, v.y - t * uy)));
            p.v.push_back(vx(pt(v.x + t * wx, v.y + t * wy)));
            continue;
        }
        // A fillet of radius rf: tangent length rf tan(|turn| / 2).
        double rf = rng.uniform(0.2, 2.0);
        double t = rf * std::tan(std::fabs(turn) / 2.0);
        if (t > cap)
            t = cap;
        camclip::Vertex s = vx(pt(v.x - t * ux, v.y - t * uy));
        s.bulge = std::tan(turn / 4.0);
        p.v.push_back(s);
        p.v.push_back(vx(pt(v.x + t * wx, v.y + t * wy)));
    }
    p.v.push_back(vx(c.back()));
    for (camclip::Vertex& v : p.v) {
        v.p.x *= scale;
        v.p.y *= scale;
    }
    return p;
}

// ---------------------------------------------------------------------------- centre form

CentrePath toCentreForm(const Path& path)
{
    CentrePath out;
    out.closed = path.closed;
    const std::size_t n = path.v.size();
    if (n == 0)
        return out;
    out.start = path.v[0].p;
    const std::size_t segs = path.closed ? n : n - 1;
    for (std::size_t i = 0; i < segs; ++i) {
        const Vertex& a = path.v[i];
        const Point b = path.v[(i + 1) % n].p;
        CentreSeg s;
        s.end = b;
        if (a.bulge != 0.0) {
            double r = 0.0;
            s.arc = true;
            s.clockwise = a.bulge < 0.0;
            arcCentre(a.p, b, a.bulge, s.centre, r);
        }
        out.seg.push_back(s);
    }
    return out;
}

CentrePath roundedDecimals(const CentrePath& path, int decimals)
{
    const double f = std::pow(10.0, decimals);
    auto r = [f](double x) { return std::round(x * f) / f; };
    CentrePath out = path;
    out.start = pt(r(path.start.x), r(path.start.y));
    for (CentreSeg& s : out.seg) {
        s.end = pt(r(s.end.x), r(s.end.y));
        if (s.arc)
            s.centre = pt(r(s.centre.x), r(s.centre.y));
    }
    if (out.closed && !out.seg.empty())
        out.seg.back().end = out.start;
    return out;
}

Path fromCentreForm(const CentrePath& path)
{
    Path out;
    out.closed = path.closed;
    Point cur = path.start;
    for (const CentreSeg& s : path.seg) {
        if (!s.arc) {
            out.v.push_back(vx(cur));
        } else if (s.end.x == cur.x && s.end.y == cur.y) {
            const double b = s.clockwise ? -1.0 : 1.0;
            out.v.push_back(vx(cur, b));
            out.v.push_back(vx(pt(2.0 * s.centre.x - cur.x, 2.0 * s.centre.y - cur.y), b));
        } else {
            out.v.push_back(vx(cur, bulgeOfCentre(cur, s.end, s.centre, s.clockwise)));
        }
        cur = s.end;
    }
    if (!path.closed)
        out.v.push_back(vx(cur));
    return out;
}

// -------------------------------------------------------------------------- configuration

const char* dxfDir() { return CAMCLIP_DXF_DIR; }
const char* sampleDir() { return CAMCLIP_SAMPLE_DIR; }
const char* sourceDir() { return CAMCLIP_SOURCE_DIR; }
bool paranoid() { return CAMCLIP_PARANOID != 0; }
bool timingGates() { return CAMCLIP_TIMING_GATES != 0; }

// The reference loop of timing.h: a fixed brute-force nearest-segment scan in plain doubles (no
// library code), of the same kind of work as the timed queries: loads, products, square roots,
// branches.
namespace {
double g_referenceSink = 0.0;
} // namespace

double referenceLoopMs()
{
    using clock = std::chrono::steady_clock;
    static std::vector<double> seg;   // x0, y0, dx, dy of 96 segments
    if (seg.empty()) {
        Rng r(12345);
        for (int i = 0; i < 96; ++i) {
            seg.push_back(r.uniform(-1, 1));
            seg.push_back(r.uniform(-1, 1));
            seg.push_back(r.uniform(-0.2, 0.2));
            seg.push_back(r.uniform(-0.2, 0.2));
        }
    }
    const auto t0 = clock::now();
    double sum = 0.0;
    double px = -1.0, py = 0.37;
    for (int q = 0; q < 25000; ++q) {
        px += 0.000333;
        py = -py * 0.999;
        double best = HUGE_VAL;
        for (std::size_t s = 0; s < seg.size(); s += 4) {
            const double wx = px - seg[s], wy = py - seg[s + 1];
            const double dx = seg[s + 2], dy = seg[s + 3];
            double t = (wx * dx + wy * dy) / (dx * dx + dy * dy);
            t = t < 0.0 ? 0.0 : (t > 1.0 ? 1.0 : t);
            const double ex = wx - t * dx, ey = wy - t * dy;
            const double d = std::sqrt(ex * ex + ey * ey);
            if (d < best)
                best = d;
        }
        sum += best;
    }
    g_referenceSink += sum;
    return std::chrono::duration<double, std::milli>(clock::now() - t0).count();
}

bool fileExists(const char* path)
{
    std::ifstream f(path, std::ios::binary);
    return f.good();
}

} // namespace test
} // namespace camclip
