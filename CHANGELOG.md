# Changelog

All notable changes to CamClip are listed here. Versions follow
[Semantic Versioning](https://semver.org/).

## 1.1.0

The first public release.

3D geometry for spatial tool paths and prismatic stock, in opt-in headers. The planar API of
version 1 is unchanged: `camclip/camclip.h` does not include the new headers, and a program that
uses only the planar API builds and links as before. `find_package(CamClip 1.0)` finds 1.1.0.

### The library

- `camclip/geometry3.h`: points, vectors, boxes, planes, frames and rigid transforms; lifting
  and projection between a frame and the world; exact predicates on caller doubles (the side of
  a plane, parallel and coincident planes, a line against a plane, handedness); the result type
  `Result3` with a status, a reason, the tolerances used and every planar report of the work;
  `Options3`, `Limits3` and the 3D tolerances.
- `camclip/path3.h`: 3D paths of lines, circular arcs and constant-pitch helices about an axis of
  their frame, built from the previous position, the end point and the absolute centre with
  explicit turns; evaluation, tangents, length and arc-length lookup, reversal, split (at a
  parameter or a level), trim and join (bit for bit), tight bounds, rigid transforms, contacts
  with a plane (exact for lines, arcs and helices against perpendicular and parallel planes;
  bracketed, never guessed, against oblique planes), planar paths lifted into a frame and
  recovered, and opt-in tessellation.
- `camclip/layered_solid.h`: layered prismatic solids of half-open slabs on exact levels:
  building, extrusion, `sectionAt`, `sectionBelow`, `materialAbove`, `airAbove`, the volume as an
  exact sum rounded once, and the four booleans with regularised results, caps and the strong
  guarantee.
- `camclip/sweep3.h`: `removePrism` (a planar footprint over a level range, knowing no tool);
  the removal volume of a vertical flat-ended cutter along a line at one level, an arc about the
  axis with any whole turns, or a plunge; `cutStock`, which removes the moves the caller flags
  as cutting as one transaction. Ramps, helices with rise, other profiles and tilted axes are
  refused with the move's index.
- `camclip/camclip3d.h`: the planar API and the four 3D headers.

### Verification

- The guarantees V1 to V28 of [`docs/geometry3d.md`](docs/geometry3d.md), each with a numbered
  check that prints its measured worst case: unit tests and long parts for every header
  (`t_geometry3`, `t_path3`, `t_layered`, `t_sweep3`), the release fixtures and seeded random
  invariants (`r_release3`: concentric and offset cuts against closed forms, rigid motions,
  subdivision, the volume identity, monotonic removal), and the 3D benchmark `tools/bench3d`.

### Documentation and examples

- Part IV of the manual, 3D Geometry for Tool Paths and Stock (chapters 13 to 18), whose
  listings the tests `t_manual3d_*` compile and run, `docs/geometry3d.md`, and the 3D section of
  `docs/DESIGN.md`.
- Two examples: `helix_split` and `stock3d` (plain numeric moves replayed into 3D paths and cut
  from a disc of stock, with closed forms and the failure handling).

## 1.0.0-rc1

The first release candidate. The API of `include/camclip` is frozen for 1.0.

### The library

- Paths of lines and true circular arcs (bulge form, with G2/G3 centre form in and out), tags
  that follow every input segment through every operation, and regions: closed loops resolved
  by a fill rule (non-zero, even-odd, positive, negative) into a tree of outer loops, holes and
  islands.
- Booleans: union, intersection, difference, exclusive or, the union of many, the area of an
  intersection, an overlap test.
- Offsets of regions with round, miter and square joins, a gouge-safe side by default
  (`safeSide`), concentric pocket rings, a thickness test and source coverage; offsets of open
  paths with round ends, and one side of an open path.
- Sweeps: the area a tool shape covers moving along a path of lines and arcs (Minkowski sum,
  no rotation).
- Clipping of open paths against a region (inside, outside and boundary pieces with their source
  and arc-length range), raster level intervals and bounds inside a window.
- Queries (point location, winding numbers, nearest points, distances, a reusable `Locator`,
  loop nesting) and measures (area, length, exact bounds, points along a path, splitting).
- Polylines: flattening, fitting lines and arcs to polylines, simplification (also one-sided),
  tidying.
- One automatic tolerance chosen from the size of the work, a status and a `Report` with every
  result, and a documented safe fallback for each operation.
- C++17 and the standard library only; a static library with a CMake package
  (`find_package(CamClip)`) and `add_subdirectory` support.

### Verification

- Sixteen numbered guarantees (G1 to G16), each checked by the test suite with its measured
  worst case; the [guarantee report](docs/guarantees.md) lists them.
- Unit, property, replay and captured-case (`.ccl`) tests, differential tests against Clipper2
  2.0.1 (optional), and a long suite.
- Tested with GCC and Clang on x86-64 (Windows with MinGW-w64, Linux) and 64-bit ARM (macOS,
  Linux), and with MSVC (Visual Studio 2022) on x86-64 Windows.

### Documentation and examples

- The manual (`docs/manual/camclip-manual.pdf`), `docs/DESIGN.md`, and a chapter on moving a
  program from Clipper2.
- Four examples: `clip_vs_clipper2`, `fit_arcs`, `profile_lines` and `gcode_trim` (Qt 6).

### Known limits

Speed: most timing targets of the manual are not met. See
[ROADMAP.md](ROADMAP.md) and the manual's open items.
