# The medial axis of a pocket (experimental)

Two rooms, a corridor 8 wide between them and a round island in one room. The example

- builds the medial axis and prints its nodes;
- samples every edge to 0.005 and compares each clearance with a distance query;
- lists the events: the widest places, the necks, and the radius at which a tool no longer gets around
  the island;
- says into how many parts the pocket falls for a tool of a given radius, and compares with an inward offset;
- writes a drawing as SVG.

```sh
medial_axis                     # tool radius 5
medial_axis 3.5 pocket.svg      # another radius, and the drawing
```

In the drawing the axis is orange, the disks at the widest places are blue, those at necks and loops
green.

The API is `camclip/experimental/medial.h`. It is not part of the supported API;
[docs/medial-axis.md](../../docs/medial-axis.md) is its contract. The example runs as the test
`example_medial_axis`.
