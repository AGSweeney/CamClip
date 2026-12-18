// CamClip v1. SPDX-License-Identifier: MIT
//
// The offsetAccuracy replay: every closed contour of every drawing of the fixture and sample
// directories, after a 6-decimal encoding (each coordinate and bulge written with 6 decimals in the drawing's unit and
// read back), at 1.5 and 3.0 mm and at 0.0625 and 0.125 in, outside and inside. Each contour is
// its own region (makeRegion, NonZero). The offsets run with OffsetCheck::Exact.
//
//   RA1 P9 by brute force at a sampling step of 0.005 mm along every result segment: the distance
//       to the contour in [|delta|, |delta| + 6 eps] (a margin-based program has -1e-6 and tol).
//   RA2 policy: Status::Ok, attempt 0, no fan tie, no doubtful face, no rejected edge.
//   RA3 every result loop closed (its last vertex joins its first: Path::closed and at least two
//       vertices); an outside offset is never empty.
//   RA4 circle in, circle out (isCircle), of radius R + delta within 3/2 eps (G7), and every
//       point rounded to the G-code step 0.001 mm still within [R, R + step] of the centre
//       (outside) or [R - step, R] (inside), up to the rounding of the step itself.
//
// A drawing that is not there is reported and skipped.

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cctype>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <system_error>
#include <string>
#include <vector>

#include "../unit/offset_oracle.h"
#include "camclip/boolean.h"
#include "camclip/measure.h"
#include "camclip/offset.h"
#include "check.h"
#include "dxfmin.h"
#include "gen.h"
#include "oracle.h"

using namespace camclip;
using namespace camclip::test;
using offsetcheck::mkpt;

namespace {

double six(double x)
{
    char buf[64];
    std::snprintf(buf, sizeof buf, "%.6f", x);
    return std::strtod(buf, nullptr);
}

Path encoded(const Path& p)
{
    Path q = p;
    for (auto& v : q.v) {
        v.p.x = six(v.p.x);
        v.p.y = six(v.p.y);
        v.bulge = six(v.bulge);
    }
    return q;
}

long g_offsets = 0, g_points = 0, g_circles = 0, g_unclean = 0;

void runContour(const std::string& name, const Path& raw, double toMm)
{
    const Path p = encoded(raw);
    Report mr;
    const Region R = makeRegion({p}, FillRule::NonZero, Options(), &mr);
    if (R.empty())
        return;
    const offsetcheck::SourceDistance sd(R.paths());
    Point centre;
    double radius = 0.0;
    const bool circle = R.size() == 1 && isCircle(R[0].path, &centre, &radius);
    for (double mm : {1.5, 3.0, 0.0625 * 25.4, 0.125 * 25.4})
        for (int side : {1, -1}) {
            const double t = mm / toMm;   // in drawing units
            OffsetOptions o;
            o.check = OffsetCheck::Exact;
            Report rep;
            const Region O = offset(R, side * t, o, &rep);
            ++g_offsets;
            const bool clean = rep.status == Status::Ok && rep.attempt == 0 && rep.fanTies == 0 &&
                               rep.doubtfulFaces == 0 && rep.rejectedEdges == 0;
            if (!clean) {
                ++g_unclean;
                std::printf("%s at %g mm side %d: status %d attempt %d doubtful %d rejected %d\n", name.c_str(), mm, side,
                            static_cast<int>(rep.status), rep.attempt, rep.doubtfulFaces, rep.rejectedEdges);
            }
            CHECK_MSG(clean, name + ": policy");
            if (side > 0)
                CHECK_MSG(!O.empty(), name + ": an outside offset is empty");
            for (const Contour& c : O.contours())
                CHECK_MSG(c.path.closed && c.path.v.size() >= 2, name + ": a loop not closed");
            // RA1: every 0.005 mm.
            const double step = 0.005 / toMm, e = rep.eps;
            double lo = HUGE_VAL, hi = -HUGE_VAL;
            for (const Contour& c : O.contours())
                for (std::size_t i = 0; i < refSegmentCount(c.path); ++i) {
                    Path one;
                    one.v.push_back(c.path.v[i]);
                    camclip::Vertex end;
                    end.p = c.path.v[(i + 1) % c.path.v.size()].p;
                    one.v.push_back(end);
                    const double len = static_cast<double>(refLength(one));
                    const int k = std::max(1, static_cast<int>(std::ceil(len / step)));
                    for (int j = 0; j <= k; ++j) {
                        const Point q = refPointOn(c.path, i, static_cast<double>(j) / k);
                        const double m = static_cast<double>((sd(q, t + 8 * e) - t) / e);
                        lo = std::min(lo, m);
                        hi = std::max(hi, m);
                        ++g_points;
                    }
                }
            if (lo <= hi) {
                GUARANTEE_AT_LEAST("G4 RA1 (distance - |delta|) / eps at 0.005 mm", lo, 0.0);
                GUARANTEE("G5 RA1 (distance - |delta|) / eps at 0.005 mm", hi, 6.0);
            }
            // RA4.
            if (circle && !O.empty()) {
                ++g_circles;
                Point c2;
                double r2 = 0.0;
                const bool still = O.size() == 1 && isCircle(O[0].path, &c2, &r2);
                CHECK_MSG(still, name + ": circle in, circle out");
                const double want = radius + side * (t + 4 * e);
                ArcInfo a;
                if (still)
                    for (std::size_t i = 0; i < O[0].path.v.size(); ++i)
                        if (arcOf(O[0].path, i, a))
                            GUARANTEE("G7 RA4 offset circle radius - (R +- d), eps", std::fabs(a.radius - want) / e, 1.5);
                const double gstep = 0.001 / toMm;
                for (const Contour& c : O.contours())
                    for (std::size_t i = 0; i < refSegmentCount(c.path); ++i)
                        for (int j = 0; j < 16; ++j) {
                            const Point q = refPointOn(c.path, i, j / 16.0);
                            const Point r = mkpt(std::round(q.x / gstep) * gstep, std::round(q.y / gstep) * gstep);
                            const double dr = std::hypot(r.x - centre.x, r.y - centre.y) - radius;
                            // Outside: in [t, t + step] (with the rounding of the step: sqrt(2)/2 step).
                            const double slackRound = std::sqrt(0.5) * gstep;
                            const double off = side > 0 ? dr - t : -dr - t;
                            GUARANTEE_AT_LEAST("RA4 rounded circle point, (distance - t) / step", (off + slackRound) / gstep, 0.0);
                            GUARANTEE("RA4 rounded circle point, (distance - t) / step upper", (off - slackRound) / gstep, 1.0);
                        }
            }
        }
}

} // namespace

int main(int argc, char** argv)
{
    (void)parseArgs(argc, argv, 1, 0);
    const auto t0 = std::chrono::steady_clock::now();
    long drawings = 0, contours = 0;
    for (const std::string& dir : {std::string(dxfDir()), std::string(sampleDir())}) {
        std::vector<std::string> files;
        std::error_code ec;
        for (const auto& entry : std::filesystem::directory_iterator(dir, ec)) {
            std::string ext = entry.path().extension().string();
            std::transform(ext.begin(), ext.end(), ext.begin(), [](unsigned char ch) { return static_cast<char>(std::tolower(ch)); });
            if (ext == ".dxf")
                files.push_back(entry.path().filename().string());
        }
        std::sort(files.begin(), files.end());
        for (const std::string& f : files) {
            const std::string file = dir + "/" + f;
            DxfDrawing d;
            std::string err;
            if (!readDxf(file, d, &err))
                continue;
            ++drawings;
            int idx = 0;
            for (const DxfContour& c : d.contours) {
                if (!c.path.closed)
                    continue;
                ++contours;
                runContour(f + " contour " + std::to_string(idx++), c.path, d.toMm);
            }
        }
    }
    if (drawings == 0)
        SKIP("no drawing found in " + std::string(dxfDir()) + " or " + std::string(sampleDir()));
    const double s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::printf("%ld drawings, %ld closed contours, %ld offsets (%ld of circles), %ld points, %ld not clean, %.1f s\n", drawings,
                contours, g_offsets, g_circles, g_points, g_unclean, s);
    GUARANTEE("RA2 offsets not clean", static_cast<double>(g_unclean), 0.0);
    return finish();
}
