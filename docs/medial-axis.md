# Clearance and the medial axis (experimental)

`camclip/experimental/medial.h` is not part of the supported API. No guarantee of `docs/guarantees.md`
covers it, and its names and results can change in any version. This file is its contract, its error
model and the list of what exists.

| Milestone | Content | State |
|---|---|---|
| M0 | baselines, fixtures, this note | done |
| M1 | the largest inscribed circle with bounds, without a graph | done |
| M2 | medial axis of regions of lines | done, in one construction with M3 |
| M3 | circular arcs | done |
| M3b | letter outlines | done: every letter has its axis |
| M4 | topology checks, clearance events, necks, spatial index | done |
| M5 | an example and a comparison with its users | example and adapter sketch done; the comparison in an application is pending |

## 1. Terms

- The **clearance** d(p) of a point p inside a region is its distance to the whole boundary, holes
  included. The `Region` as given is the authority: its stored lines and arcs, not the drawing
  it was made from.
- A **component** is an outer loop with its holes. An island in a hole is a component of its own. The
  nearest boundary point of a point in a component lies on the loops of that component, since the
  line to any other loop crosses them first.
- The **medial axis** is the closure of the interior points with two or more geometrically distinct
  nearest boundary points, with isolated centres of maximal disks. Two segments that meet at
  one contact are one contact. A convex corner ends a branch at clearance 0. A branch that ends at the centre
  of curvature of an arc ends at a positive clearance, at that centre, and the centre belongs to
  the axis.
- A disk gives one isolated node whose contact is the whole circle. A concentric ring gives a closed
  curve of constant clearance with no node of degree three.

## 2. Outcomes

| Case | Status | Result |
|---|---|---|
| Empty valid region | `Ok` | no disk |
| Every check passed | `Ok` | disk |
| The region came with `Repaired` | `Repaired`, reason `Upstream` | disk, with the same bounds |
| The region came with `Fallback` or `InvalidInput` | that status, reason `Upstream` | none |
| Outside the input domain | `InvalidInput`, `OutsideDomain` | none |
| An option is negative, not finite, or a work limit under 1 | `InvalidInput`, `BadOption` | none |
| A valid tolerance that the arithmetic cannot decide | `Fallback`, `ToleranceFloor` | none |
| Work limit reached | `Fallback`, `WorkLimit` | none |

No partial result is returned as usable.

## 3. The largest inscribed circle

`largestInscribedCircle` searches boxes ("cells"), the one with the largest upper bound first, and
stops when the upper and the lower radius are within the tolerance: 0.5 % of the upper radius, or
`radiusTol`.

**Error of a distance.** Let E be the tolerance of the box of the component, divided by 16. By
guarantee G10 a computed distance is within E of the exact one, and the inside/outside answer is exact
for a point farther than E from the boundary. E is 2^-36 of the half diagonal, or more for work far from the
origin.

**Lower bound.** For a centre that is inside, at a computed distance D > E, the disk of radius D - E lies
in the region.

**Upper bound over a cell** with centre c and half diagonal h, the smaller of two:

1. The signed distance changes by at most the distance moved: sd(c) + h. Where the sign is not
   decided, the distance counts as positive.
2. The clearance is at most the distance to each site, so it is at most every weighted mean of them. Each
   distance is replaced by a convex function that is not below it on the cell. The largest value of a
   convex function over a box is at a corner, so four evaluations bound the mean.

For a line the convex function is the distance itself. For an arc there are three: the distance to its
chord plus the sagitta; the distance to one of its points; and, where every foot from the cell lies on
the arc, the radial distance with its concave part replaced by a tangent. The weights come from a
small linear program. They are computed in doubles and need not be optimal: the bound is formed from
whatever weights came out. Two E are added for the distances behind it.

In a slot along an axis the mean of the two walls is the half width everywhere, so one cell bounds a slot
of any length. Where three walls meet, the bound is sharp at the centre.

**What the result does not say.** Many centres can reach the same radius. The result gives one, the
same on every run of one build. A small gap between the radii does not bound the distance to
another best centre.

**Known worst cases.** A long slot that is turned against the axes, and a long curved slot, need cells
in proportion to length over width. A ring of radius 1,000 and width 1 takes about 95,000 cells at 0.5 %.
On curved plateaus the cost grows as the square root of the accuracy asked for. The work limit (200,000
cells) ends such a search with `WorkLimit`.

## 4. The medial axis

`medialAxis` returns, for every outer loop with its holes, the nodes and edges of the whole axis. Nothing is pruned.

**Sites.** An edge names the two pieces of boundary that it keeps its distance from: a segment by contour and index, or
the vertex at the start of a segment where the boundary turns into the region. Tags are not used as identity.

**Construction.** The disks that touch the boundary at a point q, seen along the normal there, lie inside each other.
So each other site allows one largest radius at q, in closed form, and the smallest of them gives the maximal disk at
q. Along a site the limiting site changes at breakpoints, found by bisection; between two breakpoints the centres run
along one edge. Each edge is found twice, once from each side.

**Completeness.** If the disks at two points of a site are limited by the same other site, only a whole hole can lie
between them unseen: any other part of the boundary would have to pass through a disk. The sites around such a hole see the two
sites, which do not see them. So every edge must have its counterpart; where one is missing the site is
evaluated at the contact and its range is split. The graph is returned when no counterpart is missing.

**Nodes** follow from the order of the edges along the loops, never from positions that are close. These checks
come after:

- each node is equally far from every site that meets there, within 8 times the tolerance of the component;
- every edge that ends there ends at that place;
- every part of the boundary without an edge lies on the disk of the node there, within the same 8 times: so the contacts of
  the edges and the disks of the nodes cover the whole boundary;
- the graph is connected, and its independent closed curves are as many as the holes.

A failed check gives `Fallback` with `CheckFailed`, a counterpart that cannot be found `Unresolved`. A component without a
graph does not affect the others.

| Node | Edges | Where |
|---|---|---|
| `Corner` | 1 | a convex corner, clearance 0 |
| `ArcCentre` | 1 | the centre of a convex arc that the disk touches along its length |
| `SiteChange` | 2 | the axis goes on with another site |
| `Junction` | 3 or more | |
| `Isolated` | 0 | the component is a disk |

**Extrema.** The clearance along an edge turns where the two contacts face each other across the disk, at most twice.
Each edge lists these places: the smallest is a neck, the largest a wide place. The largest clearance of a component is at a
node or at an extremum.

**Samples.** The centre and the radius along an edge form a plane conic in three coordinates, so over a span without an
extremum they leave the chord farthest at one place, where the tangent is parallel to it. `sampleEdge` finds that
place and splits the span until the distance there is within the tolerance asked for.

**Conditioning.** Where two sites meet at a small angle the position along their edge is badly conditioned: a tiny
error of the foot moves the centre far along the bisector, while the centre stays equally far from both.
`MedialNode::error` is the spread of the edge ends when each is computed by itself. The node is the end that is
nearest to the same distance from all its sites.

Hard places:

- **Touching loops.** Two loops of a `Region` may touch at a point. Such a component gives `Fallback`.
- **Nearly straight arcs.** An arc of a radius over 2^10 times the size of its component gives `Fallback` with `Unsupported`.
- **Short edges.** A range over which the centre moves less than 4 times the tolerance is part of a node.
- **Nearly tangent joins.** A convex join with a small bend gives a true branch, from the corner to the place where the
  axis would end or pass without the bend. Rounding the numbers of a drawing to a few decimals makes such bends at every
  rounded corner. A bend counts as smooth where the graph passes every check that way. Otherwise the component is
  built again with every bend as the corner it is, and has a branch at each convex one. `cornerBranches`
  says what each is worth (section 6).
  With bends of about 1e-8 the rounding can still win: of 14,000 random shapes with rounded corners, taken at 2 to 11 decimals, 7 get
  `Fallback`, 6 of them at 8 decimals.

**Work.** A tree of boxes keeps the sites out that the disk found so far cannot reach. It changes the work and not
the result, bit for bit. A region whose disks reach most of its sites still needs time in proportion to the square
of their number.

What later uses need from the graph, beside the clearance:

- the **arc length** of every edge: the start point of a spiral is the point of the axis that is in
  the middle by distance along it plus clearance at its ends [1];
- the **pair of contacts** at every point of an edge: the two lines to them cut a region in two at a
  neck [1];
- samples along an edge at a stated spacing, with the contacts of each sample [2].

[1] M. Held, C. Spielberger, Improved spiral high-speed machining of multiply-connected pockets,
Computer-Aided Design & Applications 11(3), 2014. [2] M. Held, S. de Lorenzo, On the generation of
spiral-like paths within planar shapes, Journal of Computational Design and Engineering 5, 2018.

## 5. Where a tool fits

For a round tool of radius r, the parts of the axis with a clearance of at least r show where its centre can be. They
fall apart where the region shrunk by r does, and close around the same holes.

`clearanceEvents` lists what changes while r goes down from the largest clearance:

| Event | Meaning |
|---|---|
| `Maximum` | a part starts: the widest place of its surroundings |
| `Neck` | two parts join; a larger tool does not pass. `maximum` names the wider part, `other` the one that ends |
| `Loop` | a part closes around a hole; a larger tool does not get all the way around |

There is one neck less than maxima, and one loop for each hole. On a stretch of constant clearance the rounding
makes tiny peaks; parts that last for less than 16 times the tolerance are left out, and that is the stated
uncertainty of every event.

`clearanceParts` gives the parts for one radius: their ranges of edges, their largest clearance and their closed
curves. Within the uncertainty of an event it says `ambiguous`, since the parts may or may not be joined there.

The result is geometry of the region as given. If the region is already the area for the centre of a tool, its radius
must not be taken off again. Stock, holder and depth are not considered.

## 6. Use in an application (sketch)

A consumer that has its own graph of points with a radius can fill it from the result:

```cpp
for (const MedialComponent& c : medialAxis(region).components) {
    if (c.status == Status::Fallback)
        continue;                                  // keep the previous method for this component
    for (const MedialNode& n : c.nodes)
        addNode(n.centre, n.radius);               // a disk has one node and no edge
    for (int e = 0; e < int(c.edges.size()); ++e)
        addBranch(c.edges[e].from, c.edges[e].to, sampleEdge(region, c, e, tolerance));
}
```

- Every convex corner has a branch, also a join that is smooth but for the fit of an arc or the digits of a file.
  `cornerBranches` gives for each the bend, the join, the edges and the distance that stays uncovered without them: no
  point there is farther from the disk of the node where the branch ends. For two walls with the bend b and a disk of
  radius r that is r (1 / cos(b / 2) - 1). The limit is the caller's: `edgesWithout` tells the edges that are left for one. Nothing
  is left out otherwise.
- Node indices are shared by the edges that meet, so ends need not be matched by position. Two edges can join the same
  two nodes, and an edge can return to its own node.
- Between two samples the clearance is linear within the tolerance asked for. This says nothing about the cut of an
  interpolated tool motion: checks of the swept cut stay with the consumer.
- For an entry position, `largestInscribedCircle` answers without a graph.
- Paths that clear a pocket along the axis with a limited engagement: `camclip/experimental/clearing.h`
  ([clearing.md](clearing.md)).

## 7. Decisions

| Decision | Why |
|---|---|
| Weighted means of distances as a second upper bound | the Lipschitz bound alone needs cells as small as 0.5 % of the radius along a whole plateau |
| E from guarantee G10, not a new error analysis of the distance functions | G10 is stated and measured over the whole input domain |
| One call returns one disk over all components | the local maximum of each component belongs to the graph |
| No position tolerance yet | no function of M1 can promise one |
| One construction for lines and arcs, no table of bisector types | the curvature that a site allows at a point is one formula each for a point, a line and an arc |
| Completeness from counterparts, not from comparing all pairs | each edge is found from both sides, and a missing side is an observable fault |
| Contacts of necks as data on the edge, not as nodes | nodes stay the places where sites meet |

## 8. Tests

`t_medial_disk` compares closed forms with both radii; checks the centre and the contacts with the reference
functions of the tests; samples single cells and whole regions for points above the upper radius; compares with inward
offsets on both sides; and checks moves, turns, reflections, exact scaling, split walls, other
loop orders and every outcome of section 2. `medial_letters` replays the letter outlines of
`tests/data/letters`. `bench_medial` times the search against two searches by inward offsets.

`t_medial_axis` checks the graph of known shapes, letters and random regions against the reference functions: the
clearance of nodes, samples and extrema, the contacts and their sides, the incidence, and the sampling error. For
completeness it lets disks grow from random interior points until the boundary stops them, without the library, and
looks for each centre on the graph. It compares moves, turns, reflections, exact scaling, split walls and other loop
orders, and the largest clearance with `largestInscribedCircle`. The contacts of the edges have to fill the boundary without
overlap, but for parts on the disk of a node. Shapes with rounded corners are also taken with their numbers rounded to 2 to
11 decimals, and smooth curves fitted with lines and arcs. The graph with the tree of boxes is compared bit for
bit with the one that looks at every site, and the parts for many radii with the pieces and holes of inward offsets.

The runner of the case files has the operations `inscribed_circle` and `medial_axis`. `bench_medial --axis` times the axis. The example
`examples/medial_axis` prints a graph and its events and writes a drawing.

## 9. Cost

One core of an AMD EPYC 4124P, GCC 13.2, release build; medians, in milliseconds. "Circle" is
`largestInscribedCircle` at 0.5 %, "samples" every edge sampled to 0.005. The shapes are random stars, and for the last
two rows a plate with many holes.

| Shape | Segments | Circle | Axis | Samples |
|---|---|---|---|---|
| lines | 128 | 0.13 | 3.8 | 1.3 |
| arcs | 128 | 0.36 | 4.5 | 2.5 |
| lines | 512 | 0.59 | 17.3 | 3.8 |
| arcs | 512 | 1.4 | 20.4 | 6.2 |
| lines | 2,048 | 2.1 | 101.2 | 9.7 |
| arcs | 2,048 | 5.6 | 116.6 | 16.0 |
| holes | 260 | 9.9 | 14.4 | 32.4 |
| holes | 1,028 | 46.2 | 56.2 | 129.6 |

The 17 letter outlines of `tests/data/letters` take 1.9 ms in the median for axis and samples together, and 2.6 ms at
most.

**Memory.** On the stars the largest amount in use during a call is about 2.1 kB for each segment (4.2 MB at 2,048 segments), and
the result takes about 0.3 kB for each.

**Axis or offsets.** To learn how a region falls apart for one tool radius, an inward offset is enough. On the stars the axis with
`clearanceParts` takes less time than offsets from about the second radius on with arcs, and from the third to the
tenth with lines (the tenth at 2,048 lines). For the largest circle alone, use `largestInscribedCircle`.
