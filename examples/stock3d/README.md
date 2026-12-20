# stock3d

A disc of stock cut by two programs of plain numeric moves, with every volume and section
checked against its closed form, and the failure handling of the replay and the cut
(`camclip/camclip3d.h`, `docs/geometry3d.md` section 5.5, V24 and V25).

```sh
stock3d               # both fixtures, both cut orders, then the failure handling
stock3d concentric    # the concentric fixture only
stock3d offset        # the offset fixture only
```

The example runs in the default test suite as `example_stock3d`; its exit status is 0 when every
check passes.

## The files

- `moves3.h` replays plain numeric moves (`Rapid`, `Feed`, `ArcCW`, `ArcCCW`, each with its end
  point, an arc's absolute XY centre and turn word, and the program's own cutting flag) into a
  `Path3` and one cutting flag per segment. It uses only the public headers. The mapping is the
  CAM program's: the library never reads a program, never classifies a move from its geometry
  and never chooses a tool.
- `fixtures3.h` holds the stock, the two cut programs and their closed forms, as plain numbers.
- `stock3d.cpp` runs them and prints the results.

The release test `r_release3` (`tests/replay/`) uses the same two headers.

## The rules of the replay

- The start position is explicit; a replay without one is refused.
- An arc is rebuilt from the position before it, its end point and its absolute XY centre, in
  the direction given. A change of Z along it is kept: the segment is a helix, never flattened.
- When the planar ends of an arc are near (equal, or apart in the plane by at most the caller's
  mismatch limit), the turn word must be given: within the stated resolution the end may be the
  start, so the arc may be no turn or a whole one, and controllers differ on it. With P given,
  near ends take the sweep nearest P whole turns. For ends that are not near, whole extra turns
  are `P - 1`.
- The radius mismatch of an arc is measured, and refused above the caller's limit.
- A rapid is a segment of the path (the path stays continuous) that never cuts; a rapid that
  says it cuts is refused.
- A refused replay carries the error, the move and the library's status alone: no partial
  path, flags or lists.
- Cutting intent comes from the move's flag alone. A move not flagged removes nothing.
- A move without length is skipped and listed.

## The fixtures (millimetres)

The stock is a disc of radius 20 about (0, 0) over Z [-10, 0): 4000 pi.

- Cut A: a cutter of radius 6 plunges at (4, 0) to Z -4 and goes once around the circle of
  radius 4 about (0, 0), counter-clockwise with P1. It removes the disc of radius 10 over
  [-4, 0): 3600 pi remains.
- Cut B, concentric: a cutter of radius 5 plunges at (0, 0) to Z -7, removing the disc of
  radius 5 over [-7, 0): 3525 pi remains after both cuts, in either order. The sections at
  Z -8, -5 and -2 are 400 pi, 375 pi and 300 pi.
- Cut B, offset: a cutter of radius 3 plunges at (10, 0) and goes once around the circle of
  radius 2 about (8, 0), clockwise with P1, removing the disc of radius 5 about (8, 0) over
  [-7, 0). After both cuts 3425 pi + 4 L remains, and the section at Z -2 is 275 pi + L, where
  L = 100 acos(139/160) + 25 acos(-11/80) - sqrt(7 * 13 * 3 * 23) / 2 = 54.91062185967077 is
  the lens of the two discs.

Each volume and section is checked against its stated bound: the tube of width
`rho = 9 m eps` about the exact circles (`m` cutting moves, `eps` the reported tolerance),
`2 rho P + pi rho^2 C`, plus the rounding of the area and the volume. The two cut orders are
compared by the volume of their exclusive or.

## The failure handling

The example then shows each refusal: a replay without a start position, a full circle without
a turn word, an arc whose end is one unit in the last place from its start without a turn word,
a rapid flagged as cutting, a cutting plunge followed by a descending helix flagged as cutting
(the helix kept as a helix by the replay and refused by `cutStock` with `Unsupported`,
`NotConstantLevel` and its index; the batch is one transaction, so the stock is unchanged bit
for bit, the plunge included), and a move through the stock that is not flagged (it removes
nothing).

## Experimental: bounded cuts

`stock3d bounded` (the test `example_stock3d_bounded`) cuts two programs that `cutStock`
refuses, through the experimental layer `camclip/experimental/ramp3.h`, which is not part of the
supported API (`docs/geometry3d.md` section 10):

- **A helical bore with a flat end.** Three turns of radius 5 run from Z 1 to Z -8 with a cutter
  of radius 3, then one full circle at Z -8. The exact removal is the band of radii 2 to 8 over
  the depth, 480 pi.
- **A zig-zag ramp with a bull nose.** The cutter has radius 3 and corner 1. It ramps along a
  slot of length 30 down to Z -6, then makes a level pass. Every ramp lies inside the slot, so
  the exact removal is the slot: the tool's own solid to depth 6, plus the slot's section times
  30. The section is 2 (17 + pi / 4).

Each program is cut by `cutPathBounded` at the steps 0.2 and 0.1, and three checks follow:

- the removed volume is at most the exact one;
- the removed volume plus the reported uncertain volume is at least the exact one;
- `cutStock` refuses the program and leaves the stock unchanged.

The flat bore leaves no uncertain material, because the final circle clears the bands of the
helix. The bull-nose slot's uncertain volume halves with the step.
