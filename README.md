# CamClip

[![CI](https://github.com/AGSweeney/CamClip/actions/workflows/ci.yml/badge.svg)](https://github.com/AGSweeney/CamClip/actions/workflows/ci.yml)

CamClip is a C++17 library of 2D geometry for CAM (mills and lathes) in which a path is made of
straight lines and true circular arcs, in and out: booleans, offsets, tool sweeps and clipping
never turn an arc into chords. Opt-in 3D geometry in `camclip/camclip3d.h` extends the planar
library with 3D paths of lines, arcs and helices, layered prismatic stock, and the stock a
flat-end cutter removes along its moves; [`examples/helix_split`](examples/helix_split) and
[`examples/stock3d`](examples/stock3d) show it at work.

![The same shape kept as true arcs by CamClip and approximated by chords in a polygon library](docs/images/arc-vs-polygon.svg)

- **True arcs in and out.** The offset of an arc is an arc on the same centre, and a rounded
  corner is one arc. Results go straight to G2/G3 with their centres.
- **No chord error, no margins to add.** Nothing is flattened (arcs above the radius cap aside,
  see the table notes), so there is no flattening tolerance to choose and no allowance to add
  for it. Results hold stated bounds of a few times a working tolerance that is about 1.5e-8 mm
  for a 64 mm part.
- **An offset is never closer than you asked.** A tool path made by `offset` never gouges the
  part: no point of it is nearer the source than the distance asked (guarantee G4, measured by
  the test suite).
- **Exact topology.** Every result loop is closed and simple, holes and islands come as a tree,
  and the same input gives the same output bit for bit.
- **Tags.** Every output segment carries the tag of the input segment it came from, so you know
  which edge of the drawing each cut follows.
- **Status travels with the result.** Every region says whether it is `Ok`, was `Repaired`, is a
  documented safe `Fallback`, or had `InvalidInput`.

See it working: the
[interactive comparison](https://agsweeney.github.io/CamClip/clip-vs-clipper2.html) clips arc
tool paths against a pocket with CamClip and with Clipper2, side by side.

Version 1.4.0: the planar API of `include/camclip` is frozen for version 1; the 3D geometry
(frames, 3D paths, layered solids and cutter sweeps) is in headers of its own
(`camclip/camclip3d.h`). Experimental headers in `include/camclip/experimental`, outside the
frozen API, give the medial axis, pocket clearing with a limited engagement, free-form curves to
lines and arcs, the faces of a loose sketch with trim and extend, and bounds of sloped 3D cuts. MIT licence.

## Quick start

```cpp
#include <camclip/camclip.h>
#include <cstdio>
using namespace camclip;

int main()
{
    // A 60 x 40 plate whose right end is a half circle, with a 10 mm bore.
    Path plate;
    plate.moveTo({0, 0}).lineTo({60, 0}).bulgeTo({60, 40}, 1.0).lineTo({0, 40}).close();
    Region part = makeRegion({plate, reversed(circle({20, 20}, 5))});

    // The centre path of a 6 mm cutter outside the part: 3 mm out, never closer.
    Region toolpath = offset(part, 3.0);
    if (toolpath.status() != Status::Ok) return 1;

    for (const Contour& loop : toolpath.contours()) {
        const Point s = loop.path.v[0].p;
        std::printf("G0 X%.4f Y%.4f\n", s.x, s.y); // rapid to the start of the loop
        for (std::size_t i = 0; i < loop.path.segmentCount(); ++i) {
            const Point end = loop.path.v[(i + 1) % loop.path.v.size()].p;
            ArcInfo arc;
            if (arcOf(loop.path, i, arc))          // a true arc: G2/G3 with its centre
                std::printf("%s X%.4f Y%.4f I%.4f J%.4f\n", arc.sweep < 0 ? "G2" : "G3", end.x,
                            end.y, arc.centre.x - arc.start.x, arc.centre.y - arc.start.y);
            else                                   // a line
                std::printf("G1 X%.4f Y%.4f\n", end.x, end.y);
        }
    }
    return 0;
}
```

The output has a G0 to the start of each of the two loops, six segments around the plate (three
of them arcs: two corner arcs of radius 3 and the end arc of radius 23) and two half arcs of
radius 2 in the bore. The test `t_readme` compiles and runs this program and checks that.

## Build

CMake 3.20 or newer, a C++17 compiler, and Ninja for the presets:

```
cmake --preset release
cmake --build --preset release
ctest --preset release
```

Without the presets, with any generator:

```
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j4
ctest --test-dir build -j4 -E "t_noding_long_f8|bench_offset"
cmake --install build --prefix <where>
```

A clean clone needs nothing else: the default suite runs from the files in the repository.
Single-config and multi-config generators (Ninja Multi-Config, Visual Studio, Xcode) are
supported; with a multi-config generator add `--config Release` to the build and `-C Release`
to `ctest`. Build with `-DCAMCLIP_BUILD_TESTS=OFF` for the library alone. CamClip builds a
static library.

Platforms: the default suite passes on Windows x86-64 MinGW-w64 GCC 13.1, Windows x86-64 MSVC
2022 (which builds the library and tests warning-free under /W4 /WX), Linux x86-64 glibc GCC 15.3
and GCC 11.4, Alpine Linux x86-64 musl GCC 13.2, Linux ARM64 GCC 13.3 and macOS ARM64 Apple
Clang 21. The manual's chapter Platforms (chapter 11) gives the
results on each. Continuous integration runs the
default suite on Linux, macOS and Windows on every push to main.

Build options (all optional):

| Option | Default | What it does |
|---|---|---|
| `CAMCLIP_BUILD_TESTS` | `ON` at top level | The tests, the test support library and the tools. |
| `CAMCLIP_WERROR` | `ON` at top level | Warnings are errors. |
| `CAMCLIP_INSTALL` | `ON` | Install rules for the library, its headers and its CMake package. |
| `CAMCLIP_DXF_DIR` | `tests/data/dxf` | The seven small DXF fixtures, which are in the repository. |
| `CAMCLIP_SAMPLE_DIR` | empty | A folder with the large sample drawings `bird1.dxf`, `bird2.dxf` and `Breakme.dxf`, which are not distributed. Without it, the tests, replays and benchmark rows that need them skip with a message, and the benchmark uses its generated stand-in outline. |
| `CAMCLIP_FETCH_CLIPPER2` | `OFF` | Fetch the pinned Clipper2 2.0.1 release and apply the one-line patch in the repository, for the differential tests. |
| `CAMCLIP_CLIPPER2_DIR` | empty | Or point at a prepared copy of Clipper2 2.0.1 with that patch. |
| `CAMCLIP_TIMING_GATES` | `OFF` | Make the timing checks fail the tests. The budgets are for a quiet reference PC, so leave it off elsewhere. |

The differential tests (`tests/diff`, named `d_*`) and `examples/clip_vs_clipper2` compare
CamClip with [Clipper2](https://github.com/PolyClipping/Clipper2) 2.0.1 plus a one-line fix to
`CrossProductSign`. The oracle is pinned to 2.0.1, not to Clipper2's current release 3.0.0, so
that results stay comparable. Without `CAMCLIP_FETCH_CLIPPER2` or `CAMCLIP_CLIPPER2_DIR` these
tests are not built and CMake says so in one line. Clipper2 is a test oracle only: the library
neither includes nor links it, and a test checks that.

The long tests (label `long`) run only with `ctest -C Long`. Put local paths in a
`CMakeUserPresets.json`, which git ignores.

## How it compares

| | **CamClip** | [Clipper2](https://github.com/PolyClipping/Clipper2) | [CavalierContours](https://github.com/jbuckmccready/cavalier_contours) [^cc] | [CGAL](https://www.cgal.org/) | [Boost.Geometry](https://github.com/boostorg/geometry) |
|---|---|---|---|---|---|
| Primary focus | 2D CAM geometry (mill and lathe) | Polygon clipping and offsetting | Arc polylines | Computational geometry, 2D and 3D | Generic geometry, 2D and partly 3D |
| Native circular arcs | ✅ bulge form; G2/G3 centre form in and out | ❌ | ✅ at most a half circle per segment | ✅ specialised traits and kernels | ❌ |
| Arc-preserving Booleans | ✅ [^cap] | ❌ | ✅ two closed polylines at a time [^ccbool] | ✅ circle-segment polygons | ❌ |
| Arc-preserving offsets | ✅ round joins [^join] | ❌ | ✅ round joins | Partial: line-only input; exact conic or approximated arc output [^cgaloff] | ❌ |
| Polygon Booleans | ✅ | ✅ | Limited [^ccbool] | ✅ | ✅ |
| Clipping open paths against a region | ✅ lines and arcs; pieces keep their source and arc-length range | Lines only: clips open polylines, not arcs | Limited [^ccopen] | Constructible (Arrangement_2) | Lines only: linestrings against polygons |
| Concentric offset rings | ✅ one call (`offsetRings`) [^rings] | Repeated offsets | Repeated offsets | Repeated offsets | Repeated offsets |
| Tool sweeps along arc moves (Minkowski sum, no rotation) | ✅ [^sweep] | ❌ polygonal Minkowski sum or round-end inflate | Limited: offset both sides of an open polyline | Constructible for line-only polygons (Minkowski_sum_2) | ❌ polygonal buffer |
| Fitting arcs to polylines | ✅ within a tolerance [^fit] | ❌ | ❌ | ❌ | ❌ |
| One-sided simplification | ✅ | ❌ two-sided only | ❌ redundant-vertex removal only | Limited: topology-preserving, two-sided | ❌ two-sided Douglas-Peucker |
| Coordinates | doubles, tolerance chosen from the size of the work | 64-bit integers (doubles scaled on input) | doubles, fixed epsilons | exact kernels available | floating point |
| Stated, tested distance bounds for results [^bounds] | ✅ numbered and measured ([report](docs/guarantees.md)) | ❌ no stated bound; integer coordinates, partly exact predicates | ❌ fixed epsilons chosen by trial | Exact arithmetic (a different model) | ❌ |
| Dependencies | None (C++17 standard library) | None (C++17) | Rust: 4 small crates; C++: none (C++14, header only) | Boost, plus GMP and MPFR or Boost.Multiprecision | Boost |
| Licence | MIT | BSL-1.0 | MIT or Apache-2.0 (Rust); MIT (C++) | GPL-3.0+ or LGPL-3.0+ by package, or commercial [^cgallic] | BSL-1.0 |

Maturity and speed: CamClip is 1.4.0, a new library from one developer; the others are
established projects. CamClip puts correctness first. It has no published head-to-head benchmark
of booleans and offsets against Clipper2, and on dense polygon work it should be expected to be
slower. Most of its own speed targets are not met: on one core of an Intel Xeon W-2255,
`makeRegion` of an 18,684-segment drawing with an outside and an inside 3 mm offset takes
386 ms against a target of 150 ms (the manual's table of timing targets, in chapter 1, lists
every workload). The `clip_vs_clipper2` example, where CamClip is faster, is its best case: arc
tool paths that Clipper2 must flatten first.

[^cc]: The column describes the maintained Rust crate `cavalier_contours`. The original C++
    library, [CavalierContours](https://github.com/jbuckmccready/CavalierContours), is no longer
    actively developed (not archived).
[^cap]: Arcs stay arcs on the same circle. Only arcs with a radius above `2^44 eps`, thousands
    of times the size of the work, become chords (`Report::chordedArcs`); the result is still
    within the stated tolerance.
[^ccbool]: The Booleans of `cavalier_contours` take two closed, non-self-intersecting
    polylines, with no holes, multi-polygons or fill rules.
[^join]: Round joins are exact arcs about the source vertex. Miter and square joins are
    supported, but their corners are lines, and they are several times slower than round ones.
    Open paths get round ends only.
[^cgaloff]: CGAL's `offset_polygon_2` and `inset_polygon_2` take a polygon of line segments
    and give exact conic arcs; `approximated_offset_2` gives circular arcs within a bound. A
    boundary that already has arcs cannot be offset.
[^ccopen]: `cavalier_contours` has no open-path clipping call; its Booleans are made for closed
    polylines, and some open cases may work.
[^rings]: Rings, not a pocketing tool path: each ring is a full offset of the region, with no
    linking or ordering.
[^sweep]: The shape moves without rotating. One move takes from about 0.007 ms (a line, a convex
    shape) to about 2.0 ms (an arc with a 60-edge shape) on one core of an Intel Xeon W-2255, so it is not meant
    for real-time stock simulation.
[^fit]: Lines and arcs within the tolerance you give. It tries the arc through the first,
    middle and last points of a stretch; it is not a tangent-continuous (biarc) fitter.
[^bounds]: A documented bound for each result, checked by the test suite and reported with its
    measured worst case: for example, an offset boundary is never closer than the distance asked
    and at most `6 eps` farther. Clipper2's integer grid with partly exact predicates is a
    different, also strong, robustness model, but it states no distance bound for its results.
[^cgallic]: The kernel and support libraries are LGPL; most geometric algorithms, including the
    Boolean set operations and Minkowski sums, are GPL.

Libraries, repositories and licences as published in December 2026 (Clipper2 3.0.0 is its
current release).

## Use it from CMake

From an installed CamClip:

```cmake
find_package(CamClip 1.0 REQUIRED)        # with CMAKE_PREFIX_PATH=<where>
target_link_libraries(myapp PRIVATE camclip::camclip)
```

or with the source tree inside yours:

```cmake
add_subdirectory(third_party/CamClip)     # builds the library only, no tests
target_link_libraries(myapp PRIVATE camclip::camclip)
```

Both ways are tested (`config_install`, and `config_subdirectory` in the long tests). Through
`add_subdirectory`, CamClip builds only the library and leaves the parent's configuration
alone: it sets no build type, adds no cache entry, and `camclip` is the only target it creates
(`config_subdirectory_config` checks this). Its install rules are kept, so a library of yours
that links `camclip::camclip` can be installed and exported with your own targets, into your
`CMAKE_INSTALL_LIBDIR` and `CMAKE_INSTALL_INCLUDEDIR` (else `lib` and `include`). Set
`CAMCLIP_INSTALL` to `OFF` before `add_subdirectory` to leave them out.

## What is in the library

- Standard library only, doubles, namespace `camclip`. Every function is re-entrant and
  thread-safe: calls share no settings or caches, and each thread keeps its own working memory,
  which is freed when the thread ends. An operation runs on the calling thread; there are no
  threads inside an operation. A call sets the floating-point mode it needs (rounding,
  precision) and restores the caller's on return.
- Regions: any closed paths resolved by a fill rule (non-zero, even-odd, positive, negative) into
  a tree of outer loops, holes and islands with a documented orientation, order and start vertex.
- Booleans: union, intersection, difference, exclusive or, the union of many, the area of an
  intersection.
- Offsets: regions grown or shrunk with round, miter and square joins; pocket rings; bands about
  open paths with round ends; one side of an open path; a thickness test.
- Sweep: the area a tool shape covers moving along a path without rotating (the Minkowski sum).
- Open paths against a region: the pieces inside, outside and on the boundary; raster lines;
  the bounds inside a window.
- Queries: point location, winding numbers, nearest points, distances, a reusable index, the
  containment tree of loops.
- Measures: area, length, bounds, orientation, points along a path, splitting.
- Polylines: arcs to chords (line segments that approximate an arc), chords to lines and arcs,
  simplification (also one-sided), tidying of short segments.
- 3D geometry, opt-in through `camclip/camclip3d.h` (`camclip/camclip.h` does not include it):
  - `geometry3.h`: points, vectors, frames, rigid transforms, exact predicates on planes, the
    `Result3` result type and the 3D tolerances;
  - `path3.h`: 3D paths of lines, circular arcs and constant-pitch helices about a frame axis:
    evaluation, length, split, trim, join, bounds, contacts with planes, planar paths lifted into
    a frame and back, tessellation;
  - `layered_solid.h`: prismatic solids as half-open slabs of planar regions on exact levels:
    sections, the material above a level, volumes and booleans with the strong guarantee;
  - `sweep3.h`: the stock a vertical flat-ended cutter removes along the moves the caller flags
    as cutting (lines at one level, arcs about the axis, plunges), as one transaction, and a
    tool-free prism subtraction.

  Contracts, limits and the measured guarantees V1 to V28 are in
  [`docs/geometry3d.md`](docs/geometry3d.md).
- Experimental, not part of the supported API and free to change: `camclip/experimental/ramp3.h`
  gives inner and outer bounds of the volume that ramps, helices with rise and plunges remove,
  with flat-end, ball, bull-nose and drill tools, and cuts stock with the inner bounds, so that
  the stock never loses material that the exact cut would keep.

## A short tour

Every example below is compiled and run by the test `t_readme`, which also checks that the text
here and the test agree. Lengths are in your units (millimetres here); angles are in radians.

```cpp
#include <camclip/camclip.h>
using namespace camclip;
```

### Paths and regions

A `Path` is a list of vertices; vertex `i` starts segment `i`, which is a line (`bulge` 0) or an
arc (`bulge = tan(sweep / 4)`, positive counter-clockwise). `arcTo` takes the end, centre and
direction of G2/G3 and DXF arcs. A `Region` is made by the library only: closed loops, simple,
outer loops counter-clockwise, holes clockwise, as a tree.

```cpp
// A 100 x 60 plate with rounded corners and two holes, in millimetres.
Path plate = roundedRect({50, 30}, 50, 30, 5);
Path hole1 = circle({25, 30}, 8);
Path hole2;
hole2.moveTo({60, 20}).lineTo({85, 20}).bulgeTo({85, 40}, 1.0).lineTo({60, 40}).close();
Region part = makeRegion({plate, reversed(hole1), reversed(hole2)});
// part.status() == Status::Ok; part.size() == 3: one outer loop, two holes
```

### Booleans

```cpp
Region stock = makeRegion(rect(0, 0, 120, 80));
Region pocket = makeRegion(circle({60, 40}, 25));
Region left = subtract(stock, pocket);            // the stock with a round hole
Region both = unite(pocket, makeRegion(rect(50, 30, 110, 50)));
double overlap = intersectionArea(stock, pocket); // pi * 25^2
```

`boolean(op, a, b)` takes the operation as a value, `boolean(op, paths, paths, rule)` loose paths,
and `unite(regions)` a list.

### Offsets

A round join is the arc that rounds an outside corner, centred on the corner of the source.

```cpp
Region grown = offset(part, 3.0);                 // 3 mm outside, round corners
Region shrunk = offset(part, -1.5);               // 1.5 mm inside
OffsetOptions sharp;
sharp.join = JoinType::Miter;
sharp.miterLimit = 2.0;
Region mitred = offset(part, 2.0, sharp);
std::vector<Region> rings = offsetRings(pocket, 1.0, 2.0);   // a pocket ladder: 1, 3, 5, ... mm in
bool roomForTool = isThickerThan(pocket, 6.0);                // a 6 mm tool fits somewhere
```

With `safeSide` (the default) no point of an offset is closer to the source than the distance
asked, so a tool path from it never gouges; `sourceCoverage` tells which stretches of a source
contour an offset still follows.

### Open paths

```cpp
Path cut;
cut.moveTo({0, 0}).lineTo({40, 0}).bulgeTo({60, 20}, 0.41421356237309503).lineTo({60, 50});
Region kerf = offsetOpen(cut, 1.5);        // everything within 1.5 mm of the cut, round ends
SideOffset right = offsetSide(cut, -3.0);  // the tool centre 3 mm right of the cut
// right.pieces: open paths in the direction of the cut
```

### Clipping

```cpp
Paths toolpaths = {polyline({{-10, 40}, {130, 40}}, false)};
std::vector<ClipPiece> pieces = clipOpen(toolpaths, left);
for (const ClipPiece& p : pieces)
    if (p.side == Side::Inside) { /* cut here, from p.s0 to p.s1 along the path */ }
bool safe = avoids(polyline({{0, 90}, {120, 90}}, false), stock);   // a rapid above the stock
std::vector<Interval> spans = levelIntervalsY(left, 40.0);           // a raster line at y = 40
Box box = boundsInWindow(left, Box{0, 0, 60, 80});
```

`clipInside`, `clipOutside`, `sides`, `within` and `crosses` answer the same question in other
shapes; a `Locator` answers it for many paths against one region.

### Sweep

```cpp
Region tool = makeRegion(circle({0, 0}, 3));
Path move = polyline({{10, 10}, {50, 25}}, false);
Region swept = sweep(tool, move);             // the area the tool covers along the move
Region remaining = subtract(stock, swept);
```

### Queries

```cpp
Location where = locate(part, {10, 10}, 1e-6);       // Inside, Outside or OnBoundary
Nearest n = nearest(part, {-5, 30});                 // n.point, n.distance, n.path, n.seg
double gap = distance(part, {-5, 30});
Locator index(part);                                 // many queries on one region
bool clear = !index.anyCloser({-5, 30}, 2.0);
Nesting tree = nest({plate, hole1, hole2});          // containment of loops as given
```

### Measures

```cpp
double a = area(plate), L = length(plate);
Box b = bounds(plate);
Point mid = pointAt(plate, L / 2);
std::vector<Path> halves = splitAt(cut, length(cut) / 2);
ArcInfo arc;
if (arcOf(cut, 1, arc)) { /* arc.centre, arc.radius, arc.sweep: for G2 and G3 */ }
```

### Polylines

```cpp
std::vector<Point> chords = flatten(cut, 0.01);              // chords within 0.01 mm
Path fitted = fitArcs(chords, false, 0.01);                   // lines and arcs within 0.01 mm
Path fewer = simplify(fitted, 0.05);                          // fewer segments, within 0.05 mm
Path neat = tidy(fewer, 0.1, 0.001);                          // no segment under 0.1 mm
Region coarse = simplify(part, 0.05, Bias::Grow);             // contains the part
```

## The tolerance

Every operation works to one tolerance, `eps`, chosen from the size of the work: `M` is half the
diagonal of the bounding box of everything in the operation, rounded up to a power of two, and
`eps = M * 2^-32` (with a floor at the spacing of the doubles where the work sits far from the
origin). For a part up to 64 mm across, `eps` is about 1.5e-8 mm; up to 1 m, 2.4e-7 mm: far below
any machine step. `tolerance(box)` gives the value, `Report::eps` and `Region::tolerance()` the
value an operation used, and `Options::eps` sets one of your own.

```cpp
Options opt;
opt.eps = 1e-6;                                   // a tolerance of your own (0: automatic)
Region merged = unite(left, both, opt);
double e = tolerance(bounds(plate));              // the automatic eps for this work
```

`eps` decides what is the same: points closer than it are one point, and a loop thinner than it
is a sliver (a loop of almost no width) and is dropped. Every bound below is a small multiple of
it.

## What you can rely on

The manual states sixteen guarantees, G1 to G16; the test suite checks each one and prints the
worst case it measured against the bound. The [guarantee report](docs/guarantees.md) collects
those lines; its ids (G1 to G16, P1 to P27 and others) are the numbered checks named in the
test headers. It comes from the maintainer's run of the default suite with the optional sample
drawings and the Clipper2 oracle, so a clean clone produces fewer lines. In plain words:

- Every result loop is closed exactly and simple; outer loops run counter-clockwise, holes
  clockwise; no result loop is a sliver, and nothing larger is ever dropped.
- Booleans, `makeRegion`, clipping and sweeps: every point of a result boundary is within
  `4 eps` of an input curve (of the exact sweep), and a point farther than `4 eps` from every
  input curve is inside the result exactly when the operation says so.
- Offsets with `safeSide` (the default): no point of the result is closer to the input than the
  distance asked, and none is farther than the distance plus `6 eps` (round joins). A slot exactly
  twice the distance wide does not pass a tool. Without `safeSide` the distance is within `3 eps`
  either way. Offset arcs are arcs on the source centre; round joins are arcs about the vertex.
  An offset that should be empty is empty.
- `locate` with a tolerance of at least `eps` says `OnBoundary` exactly when the point is within
  it, and otherwise gives the exact winding answer. Distances are within `eps / 16`.
- `area`, `length`: relative error under 1e-13; `bounds` exact, arc extremes included.
- `flatten`, `fitArcs`, `simplify`, `tidy` stay within the tolerance you give, both ways; a
  one-sided `simplify` never crosses to the forbidden side.
- The same input gives the same output bit for bit; scaling by a power of two scales the output
  exactly. Input points and whole input segments that survive keep their exact coordinates and
  bulges, and every segment carries the tag of the input segment it came from.

## Status

Every operation that builds a region returns its status in the region (`Region::status()`) and,
if you pass a `Report*`, in the report with the tolerance used and counters of what happened.

```cpp
Report report;
Region r = offset(part, 3.0, OffsetOptions(), &report);
if (report.status == Status::InvalidInput) { /* NaN, an infinity, or a coordinate beyond 2^250 */ }
else if (report.status == Status::Fallback) { /* the documented safe substitute */ }
// report.eps is the tolerance used; r.status() and r.tolerance() say the same
```

- `Ok`: every internal check passed.
- `Repaired`: the result holds every guarantee, but needed a second attempt or moved a doubtful
  piece to the safe side (the report says which).
- `Fallback`: the result is a documented safe substitute and holds the structural
  guarantees only: a boolean returns its first operand unchanged (a stock keeps its material),
  `makeRegion` and a shrinking offset return an empty region (nothing is cut), a growing offset,
  `offsetOpen` and `sweep` return a rounded box that contains the true result, and
  `intersectionArea` the smaller area (`overlaps` says true). The tests never see one.
- `InvalidInput`: input outside the domain (a NaN or an infinity, a coordinate beyond `2^250`, an
  open path where a loop is needed, a negative width, ...); the result is empty.

Functions without a status (measures, queries, clipping, the polyline functions) give the empty
answer for input outside the domain: an empty path or list, 0, false, `Outside`. Nothing throws,
except `std::bad_alloc` when memory runs out. `inDomain()` makes the decision up front.

## Examples

[`examples/`](examples) holds seven programs (see their READMEs):

- [`clip_vs_clipper2`](examples/clip_vs_clipper2) clips arc tool paths against a pocket and
  draws them beside Clipper2's flattened result; it needs the Clipper2 oracle. Its page is the
  [interactive comparison](https://agsweeney.github.io/CamClip/clip-vs-clipper2.html).
- [`fit_arcs`](examples/fit_arcs) fits lines and arcs to the dense polylines of a DXF.
- [`helix_split`](examples/helix_split) splits a three-turn helix at a level with the opt-in 3D
  paths (`camclip/camclip3d.h`), measures both pieces and joins them back to the original.
- [`stock3d`](examples/stock3d) replays plain numeric moves (rapids, feeds, arcs in centre form
  with explicit turns) into 3D paths, cuts a disc of stock with them, and checks the volumes and
  sections against closed forms; it also shows how each refusal is reported.
- [`medial_axis`](examples/medial_axis) finds the medial axis of a pocket, its necks and the parts a
  round tool reaches, and draws them (experimental API, [docs/medial-axis.md](docs/medial-axis.md)).
- [`profile_lines`](examples/profile_lines) writes G-code on the lines of a DXF, with arcs as
  G2/G3.
- [`gcode_trim`](examples/gcode_trim) trims a G-code program to a boundary. It is a separate
  CMake project that needs Qt 6; the top-level build does not include it.

## Documentation

- [`docs/DESIGN.md`](docs/DESIGN.md): the design as built: the data and numeric model, the
  arrangement that every region operation runs on, how each operation works, how failures are
  handled, and the guarantees.
- [`docs/manual/camclip-manual.pdf`](docs/manual/camclip-manual.pdf): the manual: how to use
  CamClip, how it works and why, how it is verified, how to move a program from Clipper2, and
  how to use the 3D geometry (Part IV).
- [`docs/guarantees.md`](docs/guarantees.md): the guarantee report: every numbered check with
  its bound and its measured worst case.
- [`docs/geometry3d.md`](docs/geometry3d.md): the contracts of the 3D geometry: conventions,
  the result type, tolerances, the guarantees V1 to V28 with their measured worst cases, limits
  and failure handling.
- [`CONTRIBUTING.md`](CONTRIBUTING.md), [`ROADMAP.md`](ROADMAP.md),
  [`CHANGELOG.md`](CHANGELOG.md) and [`SECURITY.md`](SECURITY.md).

## Licence

MIT, see [`LICENSE`](LICENSE).
