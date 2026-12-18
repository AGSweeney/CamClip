// CamClip v1. SPDX-License-Identifier: MIT
//
// Example (prototype): fit lines and arcs to the dense polylines of a DXF drawing, and write a
// self-contained HTML page that shows the input and the fitted paths with the measured
// deviation.
//
// The fitting here is a quick prototype of fitArcs, written for this example
// only. The library function fitArcs has its own numbered checks;
// this code is not it and has not been through them. The deviation it prints is measured with
// CamClip's exact distance queries, in both directions, so the numbers on the page are real.
//
// Usage: fit_arcs <in.dxf> [tol_mm] [out.html]
//   tol_mm    largest allowed deviation in mm (default 0.01)
//   out.html  default fit_arcs.html in the current directory
//
// Method, per run of line segments (arcs already in the drawing are kept as they are):
//   - A closed loop of lines starts at its sharpest corner.
//   - From the current point, the longest span is found by doubling and bisection. A span is a
//     line if every inner vertex is within tol of the chord and the projections run forward.
//     Otherwise it is an arc through its first, middle and last vertex if the vertices run
//     round the arc in order, the arc turns at most half a turn, and
//     max |distance to centre - r| + max over edges of len^2 / (8 r) <= tol.
//     The second term bounds how far a polyline edge leaves the arc between two vertices.
//   - Arc ends are input vertices, so a closed loop stays exactly closed.

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include "camclip/camclip.h"
#include "dxfmin.h"

using namespace camclip;
using Clock = std::chrono::steady_clock;

namespace {

const double kPi = 3.14159265358979323846;

Point sub(Point a, Point b) { return {a.x - b.x, a.y - b.y}; }
double cross(Point a, Point b) { return a.x * b.y - a.y * b.x; }
double dot(Point a, Point b) { return a.x * b.x + a.y * b.y; }
double norm(Point a) { return std::hypot(a.x, a.y); }

// Angle from a0 to a, in the direction s (+1 counter-clockwise, -1 clockwise), in [0, 2 pi).
double progress(double a0, double a, int s)
{
    double d = s > 0 ? a - a0 : a0 - a;
    while (d < 0)
        d += 2 * kPi;
    while (d >= 2 * kPi)
        d -= 2 * kPi;
    return d;
}

struct Span {
    std::size_t i = 0, j = 0;   // first and last vertex
    double bulge = 0.0;         // 0: a line
};

class Fitter {
public:
    Fitter(const std::vector<Point>& p, double tol) : p_(p), tol_(tol) {}

    bool line(std::size_t i, std::size_t j) const
    {
        const Point a = p_[i], d = sub(p_[j], a);
        const double l2 = dot(d, d);
        if (l2 == 0.0)
            return false;
        const double l = std::sqrt(l2);
        double prev = 0.0;
        for (std::size_t k = i + 1; k < j; ++k) {
            const Point v = sub(p_[k], a);
            const double t = dot(v, d) / l2;
            if (t < prev || t > 1.0 || std::fabs(cross(d, v)) / l > tol_)
                return false;
            prev = t;
        }
        return true;
    }

    bool arc(std::size_t i, std::size_t j, double* bulge) const
    {
        if (j - i < 2)
            return false;
        const Point a = p_[i], m = p_[(i + j) / 2], e = p_[j];
        const Point b = sub(m, a), c = sub(e, a);
        const double den = 2.0 * cross(b, c);
        if (std::fabs(den) <= 1e-12 * norm(b) * norm(c))
            return false;
        const double b2 = dot(b, b), c2 = dot(c, c);
        const Point u{(c.y * b2 - b.y * c2) / den, (b.x * c2 - c.x * b2) / den};
        const Point centre{a.x + u.x, a.y + u.y};
        const double r = norm(u);
        const int s = cross(sub(m, a), sub(e, m)) > 0 ? 1 : -1;
        const double a0 = std::atan2(a.y - centre.y, a.x - centre.x);
        const double sweep = progress(a0, std::atan2(e.y - centre.y, e.x - centre.x), s);
        if (sweep <= 0.0 || sweep > kPi)
            return false;   // at most half a turn
        double dev = 0.0, edge = 0.0, prev = 0.0;
        for (std::size_t k = i; k <= j; ++k) {
            const Point q = sub(p_[k], centre);
            dev = std::max(dev, std::fabs(norm(q) - r));
            if (k > i && k < j) {
                const double t = progress(a0, std::atan2(q.y, q.x), s);
                if (t < prev || t > sweep)
                    return false;   // the vertices must run round the arc in order
                prev = t;
            }
            if (k < j) {
                const double len = norm(sub(p_[k + 1], p_[k]));
                edge = std::max(edge, len * len / (8.0 * r));
            }
        }
        if (dev + edge > tol_)
            return false;
        *bulge = s * std::tan(sweep / 4.0);
        return true;
    }

    bool fits(std::size_t i, std::size_t j, Span& out) const
    {
        double b = 0.0;
        if (line(i, j)) {
            out = {i, j, 0.0};
            return true;
        }
        if (arc(i, j, &b)) {
            out = {i, j, b};
            return true;
        }
        return false;
    }

    std::vector<Span> run() const
    {
        std::vector<Span> spans;
        const std::size_t last = p_.size() - 1;
        std::size_t i = 0;
        while (i < last) {
            Span best{i, i + 1, 0.0}, s;
            std::size_t good = i + 1, bad = last + 1, step = 2;
            while (good < last) {
                const std::size_t j = std::min(i + step, last);
                if (!fits(i, j, s)) {
                    bad = j;
                    break;
                }
                good = j;
                best = s;
                step *= 2;
            }
            while (bad <= last && bad - good > 1) {
                const std::size_t mid = good + (bad - good) / 2;
                if (fits(i, mid, s)) {
                    good = mid;
                    best = s;
                } else {
                    bad = mid;
                }
            }
            spans.push_back(best);
            i = best.j;
        }
        return spans;
    }

private:
    const std::vector<Point>& p_;
    double tol_;
};

struct Stats {
    std::size_t segIn = 0, segOut = 0, arcsIn = 0, arcsOut = 0, linesOut = 0;
    double inToOut = 0.0;   // largest distance from an input point to the fitted path
    double outToIn = 0.0;   // largest distance from a fitted point to the input path
};

// Distance checks of one fitted span against its own run of input vertices (an upper bound of
// the distance to the whole path).
void measure(const std::vector<Point>& p, const Span& s, Stats& st)
{
    Path seg;
    seg.moveTo(p[s.i]).bulgeTo(p[s.j], s.bulge);
    for (std::size_t k = s.i; k <= s.j; ++k)
        st.inToOut = std::max(st.inToOut, distance(seg, p[k]));
    Path in;
    in.moveTo(p[s.i]);
    for (std::size_t k = s.i + 1; k <= s.j; ++k)
        in.lineTo(p[k]);
    const std::size_t n = std::max<std::size_t>(8, 4 * (s.j - s.i));
    ArcInfo ai;
    const bool isArc = arcOf(seg, 0, ai);
    for (std::size_t k = 1; k < n; ++k) {
        const double t = static_cast<double>(k) / static_cast<double>(n);
        Point q;
        if (isArc) {
            const double a = ai.startAngle + t * ai.sweep;
            q = {ai.centre.x + ai.radius * std::cos(a), ai.centre.y + ai.radius * std::sin(a)};
        } else {
            q = {p[s.i].x + t * (p[s.j].x - p[s.i].x), p[s.i].y + t * (p[s.j].y - p[s.i].y)};
        }
        st.outToIn = std::max(st.outToIn, distance(in, q));
    }
}

// Fits the runs of lines of one path; arcs of the input are kept.
Path fitPath(const Path& src, double tol, Stats& st)
{
    const std::size_t n = src.v.size();
    const std::size_t segs = src.segmentCount();
    st.segIn += segs;
    for (std::size_t k = 0; k < segs; ++k)
        st.arcsIn += src.isArc(k) ? 1u : 0u;
    if (segs == 0)
        return src;

    // Start: after an arc if there is one, else at the sharpest corner of a closed loop.
    std::size_t start = 0;
    if (src.closed) {
        bool found = false;
        for (std::size_t k = 0; k < n && !found; ++k)
            if (src.v[k].bulge != 0.0) {
                start = (k + 1) % n;
                found = true;
            }
        if (!found) {
            double sharpest = -1.0;
            for (std::size_t k = 0; k < n; ++k) {
                const Point in = sub(src.v[k].p, src.v[(k + n - 1) % n].p);
                const Point out = sub(src.v[(k + 1) % n].p, src.v[k].p);
                const double turn = std::fabs(std::atan2(cross(in, out), dot(in, out)));
                if (turn > sharpest) {
                    sharpest = turn;
                    start = k;
                }
            }
        }
    }

    Path out;
    out.closed = false;
    const Point first = src.v[start].p;
    out.moveTo(first);
    std::vector<Point> run{first};
    auto flush = [&]() {
        if (run.size() >= 2) {
            const Fitter f(run, tol);
            for (const Span& s : f.run()) {
                out.bulgeTo(run[s.j], s.bulge);
                (s.bulge != 0.0 ? st.arcsOut : st.linesOut) += 1;
                measure(run, s, st);
            }
        }
        run.assign(1, out.v.back().p);
    };
    for (std::size_t c = 0; c < segs; ++c) {
        const std::size_t k = (start + c) % n;
        const Point end = src.v[(k + 1) % n].p;
        if (src.v[k].bulge != 0.0) {
            flush();
            out.bulgeTo(end, src.v[k].bulge);
            st.arcsOut += 1;
            run.assign(1, end);
        } else if (norm(sub(end, run.back())) > tol * 1e-6) {
            run.push_back(end);
        }
    }
    flush();
    if (src.closed)
        out.close();
    st.segOut += out.segmentCount();
    return out;
}

std::string num(double v)
{
    char buf[32];
    std::snprintf(buf, sizeof buf, "%.10g", v);
    return buf;
}

std::string pathJson(const Path& p)
{
    std::string s = std::string("{\"closed\":") + (p.closed ? "true" : "false") + ",\"v\":[";
    for (std::size_t i = 0; i < p.v.size(); ++i)
        s += (i ? ",[" : "[") + num(p.v[i].p.x) + "," + num(p.v[i].p.y) + "," + num(p.v[i].bulge) + "]";
    return s + "]}";
}

std::string jsonText(const std::string& t)
{
    std::string s = "\"";
    for (char c : t) {
        if (c == '"' || c == '\\')
            s += '\\';
        if (static_cast<unsigned char>(c) >= 0x20)
            s += c;
    }
    return s + "\"";
}

} // namespace

int main(int argc, char** argv)
{
    if (argc < 2) {
        std::fprintf(stderr, "usage: fit_arcs <in.dxf> [tol_mm] [out.html]\n");
        return 2;
    }
    const std::string in = argv[1];
    const double tolMm = argc > 2 ? std::atof(argv[2]) : 0.01;
    const std::string outName = argc > 3 ? argv[3] : "fit_arcs.html";
    if (!(tolMm > 0.0)) {
        std::fprintf(stderr, "the tolerance must be greater than 0\n");
        return 2;
    }

    test::DxfDrawing dwg;
    std::string err;
    if (!test::readDxf(in, dwg, &err)) {
        std::fprintf(stderr, "cannot read %s: %s\n", in.c_str(), err.c_str());
        return 1;
    }
    const double tol = tolMm / dwg.toMm;   // in drawing units

    Paths inputs, fitted;
    Stats st;
    const auto t0 = Clock::now();
    for (const test::DxfContour& c : dwg.contours) {
        inputs.push_back(c.path);
        fitted.push_back(fitPath(c.path, tol, st));
    }
    const double ms = std::chrono::duration<double, std::milli>(Clock::now() - t0).count();

    std::printf("%s: %zu paths, %zu segments in (%zu arcs), %zu out (%zu arcs, %zu lines)\n",
                in.c_str(), inputs.size(), st.segIn, st.arcsIn, st.segOut, st.arcsOut, st.linesOut);
    std::printf("tolerance %g mm; worst input-to-fit %.3g mm, fit-to-input %.3g mm; %.1f ms "
                "(fitting and measuring)\n",
                tolMm, st.inToOut * dwg.toMm, st.outToIn * dwg.toMm, ms);

    std::string name = in;
    const std::size_t slash = name.find_last_of("/\\");
    if (slash != std::string::npos)
        name = name.substr(slash + 1);
    std::ostringstream o;
    o << "{\"file\":" << jsonText(name) << ",\"toMm\":" << num(dwg.toMm) << ",\"tolMm\":" << num(tolMm)
      << ",\"segIn\":" << st.segIn << ",\"arcsIn\":" << st.arcsIn << ",\"segOut\":" << st.segOut
      << ",\"arcsOut\":" << st.arcsOut << ",\"linesOut\":" << st.linesOut
      << ",\"inToOut\":" << num(st.inToOut * dwg.toMm) << ",\"outToIn\":" << num(st.outToIn * dwg.toMm)
      << ",\"ms\":" << num(ms) << ",\"input\":[";
    for (std::size_t i = 0; i < inputs.size(); ++i)
        o << (i ? "," : "") << pathJson(inputs[i]);
    o << "],\"fitted\":[";
    for (std::size_t i = 0; i < fitted.size(); ++i)
        o << (i ? "," : "") << pathJson(fitted[i]);
    o << "]}";

    std::ifstream tf(CAMCLIP_FIT_TEMPLATE, std::ios::binary);
    if (!tf) {
        std::fprintf(stderr, "cannot read the page template %s\n", CAMCLIP_FIT_TEMPLATE);
        return 1;
    }
    std::string page((std::istreambuf_iterator<char>(tf)), std::istreambuf_iterator<char>());
    const std::string mark = "/*FIT_DATA*/null";
    const std::size_t at = page.find(mark);
    if (at == std::string::npos) {
        std::fprintf(stderr, "the template has no %s marker\n", mark.c_str());
        return 1;
    }
    page.replace(at, mark.size(), o.str());
    std::ofstream os(outName, std::ios::binary);
    os << page;
    if (!os) {
        std::fprintf(stderr, "cannot write %s\n", outName.c_str());
        return 1;
    }
    std::printf("wrote %s\n", outName.c_str());
    return 0;
}
