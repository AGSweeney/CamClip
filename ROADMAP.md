# Roadmap

CamClip 1.1.0 is complete in function: every operation of the planar API is built, the opt-in 3D
geometry (`camclip/camclip3d.h`) provides frames, 3D paths, layered solids and cutter sweeps, and
every correctness check of the default suite passes. What remains is mostly speed, wider testing,
and reproducible public numbers. The manual's table of open items (chapter 1) gives each item
with its evidence; this page is the short version. Nothing here changes the frozen planar API.

## Speed

Most timing targets of the manual are not met. Each time below is from one core and names the
machine it came from; the times are indicative, not gated. The manual's table of timing targets
(chapter 1) and the public benchmark in the chapter Guarantees (chapter 12) list every workload.

- **Offsets of dense drawings.** `makeRegion` of an 18,684-segment drawing with an outside and
  an inside 3 mm offset takes 322 ms on an Intel Core i9-14900T (Windows x86-64 MinGW-w64
  GCC 13.1, Release), against a target of 150 ms and a requirement of 300 ms. One 3 mm offset
  of the dense drawing of the public benchmark (16,000 vertices, many features under 3 mm)
  takes about 16 s on an Intel Xeon W-2255 (Linux x86-64 GCC 15). Putting each clean chain of
  the raw offset curve into the arrangement as a polyline is a candidate remedy.
- **Sweeps.** One move of a lathe insert takes 0.31 to 17.8 ms on the Core i9-14900T, against
  0.03 ms; an arc move costs 17 to 19 times a line move. The subtract and area steps that
  follow take 0.67 to 0.83 ms and 0.12 to 0.18 ms, against 0.15 and 0.1 ms. The cost is the
  fixed cost of a region operation on a few dozen segments; a direct path for small input is a
  candidate.
- **Long toolpaths.** The sweep of a whole toolpath is slow: on the Xeon W-2255 the round tool
  along 1,000 moves takes 0.8 to 1.8 s, and the insert along 100 moves 0.28 to 4.2 s.
- **Pocket ladders.** `offsetRings` computes every ring from the region itself: on the Core
  i9-14900T 14 rings take 33 ms (target 3 ms), and a 29-ring pocket of a large drawing 2.1 s
  (target 1 s). An incremental ladder is the planned optimisation.
- **Pencil noding.** `makeRegion` of a closed pencil of 1,000 lines meeting within `eps` takes
  380 to 391 s on an AMD EPYC 4124P, against a target of 2 s for its noding.
- **Miter and square joins.** They take 7 to 19 times as long as round joins; building the
  corners into the raw offset curve would remove the corner booleans.
- **A chain-level bypass in booleans** for contours that do not interact.

## Testing and platforms

- **The guarantee report and the timing targets from a clean clone.** The public benchmark
  workload (`bench_workload`) runs from a clean clone, but the timing targets of the manual and
  part of the guarantee report use the large sample drawings, which are not distributed.
- **A head-to-head benchmark of booleans and offsets against Clipper2.**
- **A recorded run of the F8 gate** of the long suite (its 400 parts, 200,000 cases) on version
  1.1.0, and of the long suite with MSVC; every other long test, with the one-million-case fuzz
  run, passes on Linux x86-64.
- **Wider fuzzing**: scales outside 1 mm to 1 m, and brute-force checks of each interval and cut
  point.
- **Proofs** for the cases that are measured but not proven: three or more arcs tangent at one
  point with near-equal radii, and the success of the output repairs.

## 3D geometry

The contracts and measured guarantees are in `docs/geometry3d.md`; the benchmark is
`tools/bench3d` (the manual's chapter 3D Geometry, chapter 13).

- **Batches of many separate cuts.** `cutStock` subtracts each move's prism from every slab it
  meets, and each subtraction works on the whole region of the slab, so a batch of `n` separate
  slots in one slab grows faster than `n`: 10, 100 and 300 slots take 0.018, 12.8 and 104 s on
  one core of an Intel Core i9-14900T. A subtraction that works only on the part of a region
  near the footprint is the candidate remedy.
- **Many levels made by cutting.** `n` cuts at `n` distinct depths each meet every slab above
  their tip: 100 and 300 levels take 1.5 and 13.5 s.
- **Sloped floors, ramps and helices with rise, ball, bull-nose and drill profiles, tilted
  axes.** Refused (`Unsupported`). A slab model cannot hold a sloped floor exactly; the planned
  work removes only a proven inner bound of such a cut.
- **Accuracy of the Microsoft runtime.** The 3D tests pass with MSVC 2022 (`/W4 /WX`), and
  `t_path3` measures the accuracy that the 3D bounds assume of `sin`, `cos` and `sqrt` (A1 to
  A3) there; that runtime documents no bound of its own.
- **Sanitizers over the long parts and with Clang.** AddressSanitizer and
  UndefinedBehaviorSanitizer cover, with GCC, the default 3D tests and the main planar unit
  tests.

## Fitting and simplification

- `fitArcs` tries only the arc through the first, middle and last point of a stretch; a better
  search would fit more arcs, and a tangent-continuous (biarc) mode is a candidate.
- A one-sided `simplify` thins little on convex stretches, and arcs are not merged across the
  start of a closed path.
- The one-sided bound for regions (G13) holds in one direction only.

## Not planned for version 1

Voronoi or medial-axis offsets, splines and ellipses as segment types (fit them with `fitArcs`),
exact arithmetic for result coordinates, threads inside an operation, butt and square ends on
open paths, bevel joins, and triangulation.
