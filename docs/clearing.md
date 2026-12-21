# Clearing with a limited engagement (experimental)

`camclip/experimental/clearing.h` is not part of the supported API. No guarantee of `docs/guarantees.md`
covers it, and its names and results can change in any version. It builds on the medial axis
([medial-axis.md](medial-axis.md)).

## 1. What it makes

`clearingPaths(pocket, options)` gives the paths of the centre of a round tool that clear a pocket at one depth, with
the **engagement**, the angle of the tool's rim that cuts, held at or below `options.engagement`. A straight side cut
at the step-over e engages acos(1 - e / r); `sideCutEngagement(r, e)` gives that angle, so a limit can be stated as the
step-over it allows on a straight wall.

The result has the region of the tool centre (`centres`: the pocket offset inward by the radius) and one part for each
connected piece of it. A part is a list of moves:

| Kind | What it is |
|---|---|
| `Entry` | a full circle of radius r / 2 at the widest place, or one point where the pocket is no wider than the tool. The caller brings the tool to depth there: by a helix down onto the circle, or by a drill |
| `Cut` | lines and true arcs; `engagement` is the largest found on it |
| `Link` | inside what is cleared, cutting nothing; `smooth` when it leaves, runs and arrives without a corner |

Every move starts at the very point where the one before it ends. Paths are open and use the arcs of `Path` (bulges),
so a full circle is two or three arcs.

The walls are left with cusps of at most `wallCusp` (default 0.01 r), for a finishing pass along the boundary of
`centres`. Corners of the pocket sharper than the tool stay uncut, as with any round tool.

## 2. How

**Entry.** The tool starts at the centre of the largest disk of the axis, on a circle of radius r / 2, and grows it by a
spiral of half circles that meet without a corner: in each turn a half circle about a centre moved by g / 2 and one
about the centre, so that the circle grows by g and is concentric again. The growth of each turn is the largest for
which the engagement stays within the limit, the outward lean of the heading on the first half included.

**Arcs of the largest disks.** Then the tool follows the medial axis, edge by edge. At each step the next disk is the
largest one at a point farther along the edge; the tool cuts the parts of its circle that are not yet cleared. What has been
cleared is kept as disks: when the centre has been all over the disk (c, rho), the stock is gone within rho + r of c.
The engagement at a position is the rim, in the half ahead of the heading, outside all the cleared disks grown by r.
Both are unions of angle intervals in closed form.

The step is the longest found by search for which

- the engagement over the circle still to be cut stays within the limit, against **all** that is cleared, not only the
  disk before;
- the cusp on the walls between two circles that touch them stays within `wallCusp`;
- the new disk meets the one before, so that the line between their centres lies in what is cleared.

The engagement of a candidate step is found at samples of its circle, more closely near the largest; a peak between
samples can be missed by a few hundredths of a degree. With `proveEngagement` each step found is also proved (below).

Where no step of at least 0.02 r meets these, the step is 0.02 r and the cut is reported in `over` when its engagement
is more than 2 % over the limit. This happens at sharp corners, where the engagement reaches about 90° for a moment,
and where the pocket is hardly wider than the tool: a lobe of exactly the tool's radius, such as the outward offset of a
sharp spike by r, is a spike of no width in `centres`, and the tool slots it at up to 180°. The engagement reported for
such a cut is the largest found at its samples and can be a few degrees low; within the limit the samples are closer. Where two disks of such a step do not meet, the tool follows the
sampled axis between them.

Edges are taken depth first from the widest place, the narrowest end first. One way (default), every cut runs
counter-clockwise about what it clears: a climb cut with a clockwise spindle. With `bothDirections`, each cut starts at
its nearer end, so about half of them are conventional, and the links are much shorter.

**Proved engagement.** With `proveEngagement`, the search aims at 0.999 of the limit, and the step it finds is taken only
where the engagement on the whole of its circle is proved within the limit; else the step is shortened by a tenth, down to
0.02 r. A piece of the circle is proved when an upper bound over it is within the limit; the pieces are halved where it is
not, up to 16 times. For each old disk the part of the rim it covers at every point of the piece is found two ways, and both
count:

- first order: the point moves at most rho w / 2 from the middle of a piece of w radians, so its distance to the disk and
  the direction to it stay within bounds, and the heading turns by w / 2; the half width at the largest distance, less
  the turn of the direction, is covered throughout;
- second order: each edge of the covered interval is within M w^2 / 8 of the line through its values at the ends of the
  piece, with M a bound of its second derivative from the speed and curvature of the circle and the chain rule through
  acos. Near a tangency, where that derivative is unbounded, only the first order counts.

What none of the disks covers bounds the engagement. Without the second order, a circle along which the engagement stays
near the limit needed pieces so fine that the proof took five times the work of the search. The arithmetic is in doubles
with a margin of 1e-9 rad on each interval; during development the bound was compared with the exact engagement at 10
million points inside its pieces without a case below it. A cut whose step cannot be shortened further and is not
proved within 1.02 times the limit is counted in `over`, with the bound as its engagement.

Over the fixed shapes of section 5 the proof lengthens the cut by 0.4 % (77,215 against 76,899 mm in all), and it finds
the peaks the samples miss: up to 0.04° over the limit, where the step is then shortened.

**Links.** A link is a shortest curve of an arc, a line and an arc, of the largest radius up to r / 2 that fits (halved up to five times), that leaves
and arrives with the headings of the moves at its ends and lies in the cleared disks; else a straight line there; else the
path through the centres of the disks back to the last disk both ends share, pulled tight, with the same curves at its
corners where they fit. `linkRadius` sets the largest radius of those arcs instead of r / 2; with 0 a link is a straight
line where that is free, else straight lines through the cleared disks, and is not called smooth.

**Rest machining.** `clearingPaths(pocket, options, cleared)` takes a region that holds no material at this depth: what an
earlier, larger tool cleared, or where the stock does not reach (open sides, the stock of an earlier setup). Only its part
within the pocket counts. `ClearingResult::material` is what is left to cut: the pocket less `cleared`, less what lies
within `wallCusp` of the pocket's boundary, which is left to the pass along the walls like the cusps.

- The cleared region joins the cleared disks before the first cut, as disks along its own medial axis, inside it. The
  engagement counts the rim inside them as cut; the disks cover a little less than the region, so it reads high, never
  low, near its edges.
- Every position along the axis is tested against `material` exactly (the region queries): where the disk of radius
  rho + r touches none of it, the tool has nothing to do there. Such stretches are passed over without a move and kept
  as cleared, each kept disk meeting the one before or joined to it by a line along which the tool touches no material,
  so links can cross them.
- Where some of a part is cleared, the tool starts on cleared ground: the `Entry` is one point, on the way from the widest
  cleared place to the first cut, as near the cut as the tool stays more than r from the material. The caller brings the
  tool to depth there without cutting. A part with no material to cut has no moves.
- A link leg that is not proved free (its ends can lie in parts made free by the cleared region, away from the disks
  of the axis) goes through the free disks instead, by a breadth-first search over the disks that meet.

**Leads.** With `leads`, the head and the tail of each cut where the tool reaches at most half of `wallCusp` into material
not cut yet are moves of their own, of kind `Lead`, on the same arc: the path is the same, to be fed like links. Each
position counts against all that is cut so far together: at 72 points of the tool's rim, those more than the margin
outside every disk swept so far must be farther than that from the material (the pocket less the band of the cusp, less
what is cleared). The cut is walked in from each end, at samples a quarter of the cusp apart. The ends of a cut often run
where the tool is inside what two earlier cuts, or a cut and the cleared region, cleared together, but inside neither
alone; that stretch is also the turn towards the next cut, so it is kept as a lead rather than left out.

Each cut starts and ends a little inside the free gaps beside it, by at most 0.1 r and at most half of each gap, so that
the tool arrives and leaves on free ground.

## 3. Outcomes

| Case | Status | Result |
|---|---|---|
| Every part has its moves | `Ok` | moves |
| The pocket or its offset came with `Repaired` | `Repaired`, reason `Upstream` | moves |
| The pocket came with `Fallback` or `InvalidInput`, or its offset failed | that status, `Upstream` | none |
| `cleared` came with `Fallback` or `InvalidInput`, or a boolean of it failed | that status, `Upstream` | none |
| Nothing left to cut in a part (rest machining) | `Ok` | the part without moves |
| Outside the input domain | `InvalidInput`, `OutsideDomain` | none |
| A radius out of the domain, an engagement not in (0, 2 pi / 3], a negative or not finite cusp, `maxCuts` under 1 | `InvalidInput`, `BadOption` | none |
| The tool does not fit | `Ok` | no part |
| A part without a medial axis, also after tidying and opening it by 10^-6 r (below) | the part: `Fallback`, `NoAxis` | none for that part |
| More cuts than `maxCuts` in a part | the part: `Fallback`, `WorkLimit` | none for that part |

A part whose medial axis is not found is tried again with its loops tidied by δ = 10^-6 r (segments shorter than δ
absorbed by their neighbours, at most δ away), then shrunk by 2δ and grown back by δ, so that it stays inside the part.
This handles two cases the axis does not take: a notch that the tool fits to a rounding error, where an arc of the wall
meets a line with the same tangent and the region of the centre has a horn of angle 0, which the opening rounds; and a
step of a few 10^-8 between a line and an arc, which the tidying absorbs. The tool then stops at most δ (2 · 10^-6)^(1/2),
about 1.4 · 10^-9 r, short of a horn's tip, and 2δ short of the wall elsewhere.

The other parts are not affected by a part that fails; the result has the worst status of its parts.

## 4. Tests

`t_clearing` checks every result with a meter that knows only the positions of the paths: the rim of the tool outside
all the disks of the tool at earlier positions, taken 0.01 r and 0.05 rad apart, and with rest machining the rim inside
the cleared region (the rim circle clipped by it, exactly). It runs in six parts (the fixed shapes; the outcomes, exact
scaling, `proveEngagement` and 40 random regions with holes; rest machining; links of a smaller radius and notches; leads; steps) and checks, besides the outcomes of
section 3:

| Check | Bound | Measured |
|---|---|---|
| CL2 tool centre past the boundary of `centres` | 1e-6 r | 0 |
| CL3 engagement by the meter of cuts not reported in `over`, above the limit | 2.5° | 2.1° |
| CL3 share of the cut length more than 10 % (and 1.2°) over the limit, for pockets with room | 0.5 % | 0.18 %; 0.33 % with rest machining |
| CL4 engagement of links | 2.5° | 0 |
| CL5 points the tool can reach that no position comes within r + `wallCusp` of | 0 | 0 |
| CL6 turn of a smooth link between positions 0.05 rad apart | 0.055 | 0.05 |

The same checks run on the fixed shapes with `proveEngagement` (CL11), and with a cleared region (CL12): the rest after
a tool three times as large (one way and both ways), an open side, everything cleared (no moves, no material), nothing
cleared, and six pockets with random holes in the stock. With rest machining CL5 leaves out points in the cleared region
and within `wallCusp` of the walls; an `Entry` that is a point lies at least r from the material. CL13 runs the rest
after a tool three times as large both ways with `linkRadius` 0 and r / 8. With `leads` (the shapes in turn: full
clearing one way, the rest both ways), CL14 measures how far the tool on a lead reaches into material not cut, by the
meter's positions: at most 0.24 of the cusp (bound 0.6), and CL15 checks the same lengths and end as without leads. Leads
are 6.1 % of the cut length there. CL16 clears rectangles with notches the tool fits to 2^-22, and CL17 pockets with steps of a few 10^-8 between a line and an arc: every part has its moves.

With `bothDirections`, the rest after a tool three times as large over the fixed shapes cuts 11,317 and links 5,045;
with `linkRadius` r / 8, 4,720 (6 % less), and with 0, 3,388 (33 % less). The rest of the link length is the way between
the scattered pieces.

After a tool three times as large, the rest cut over the fixed shapes is 33.7 % of the whole (11,111 against 32,990): all
of it where the larger tool does not fit (the slots and the ring), none in the circle, and from 2.7 % (rounded rectangle)
to 43 % (islands) in the others.

The meter reads a little high: between two positions a small part of the rim seems uncut. With positions four times
closer, its greatest readings over the limit fall from 3.5° to at most 1.5°. Results are the same bit for bit when the
pocket and the radius are scaled by a power of two, and from one call to the next.

## 5. Length and cost

r = 5. Cut length against the area divided by the step-over (the length of straight passes at that step-over, without
their turns), and link length one way and both ways:

| Pocket | Step-over | Engagement | Cut | Area / step | Links, one way | Links, both ways |
|---|---|---|---|---|---|---|
| square 60 | 1 | 36.9° | 4,085 | 3,600 | 1,690 | 525 |
| square 60 | 2 | 53.1° | 2,290 | 1,800 | 1,077 | 511 |
| rounded 100 × 60 | 1 | 36.9° | 7,780 | 5,876 | 3,901 | 558 |
| L | 1 | 36.9° | 8,911 | 6,250 | 5,469 | 692 |
| dumbbell | 1 | 36.9° | 7,215 | 4,920 | 3,715 | 922 |
| slot 90 × 13 | 1 | 36.9° | 2,004 | 1,170 | 1,208 | 175 |
| ring 45 / 20 | 1 | 36.9° | 8,271 | 5,105 | 5,555 | 581 |
| three islands | 1 | 36.9° | 12,077 | 7,007 | 7,908 | 1,458 |
| three islands | 2 | 53.1° | 6,298 | 3,503 | 4,284 | 1,347 |

The cut is 1.1 to 1.7 times the length of straight passes, which would engage up to 180° wherever they turn into the
stock. The slot is the longest in proportion: it is little wider than the tool, and its cuts are short arcs.

Time on one core of an AMD EPYC 4124P, GCC 13.2, release build; medians of 7 calls, in milliseconds:

| Pocket | step 1, one way | step 1, both ways | step 2, one way | step 2, both ways |
|---|---|---|---|---|
| square 60 | 19.0 | 32.2 | 7.4 | 12.1 |
| rounded 100 × 60 | 35.3 | 65.7 | 9.9 | 17.3 |
| L | 71.1 | 131.3 | 21.7 | 38.5 |
| dumbbell | 124.4 | 236.2 | 37.6 | 68.3 |
| slot 90 × 13 | 158.0 | 325.2 | 42.4 | 84.4 |
| ring 45 / 20 | 86.6 | 164.7 | 22.3 | 39.4 |
| three islands | 194.3 | 383.8 | 56.8 | 104.0 |

Most of the time goes to the engagement of candidate steps. With `proveEngagement`, same machine:

| Pocket | step 1, one way | step 1, both ways | step 2, one way | step 2, both ways |
|---|---|---|---|---|
| square 60 | 34.9 | 79.9 | 11.2 | 22.9 |
| rounded 100 × 60 | 88.0 | 192.4 | 16.8 | 33.5 |
| L | 171.9 | 393.0 | 36.6 | 78.7 |
| dumbbell | 321.1 | 812.0 | 66.3 | 153.1 |
| slot 90 × 13 | 410.1 | 1,157.8 | 79.1 | 207.1 |
| ring 45 / 20 | 248.4 | 613.3 | 43.9 | 99.9 |
| three islands | 507.4 | 1,296.2 | 104.4 | 242.9 |

## 6. Open

- In a corner of the pocket the last position touches both walls, and the rim between the two contacts meets the last
  of the stock: about 90° in a square corner, on a very thin chip. Any path that reaches the corner does this. These
  cuts are counted in `over`, so that the caller can slow the feed there.
- In tight places a tangent link can have pieces much shorter than r (down to about 0.005 r), each a line of a program.
  Avoiding them would mean a corner instead.
- The order of the branches is depth first from the widest place; it is not optimised for the length of the links.
- Without `proveEngagement` the engagement is found at samples; with it, each step is proved, at 1.5 to 3.6 times the time.
- Rest machining passes over what is cleared stretch by stretch along the axis; the order of the parts left is that of
  the axis, not optimised for the links between them.
- One depth only; levels, the entry helix and the finishing pass are the caller's.
