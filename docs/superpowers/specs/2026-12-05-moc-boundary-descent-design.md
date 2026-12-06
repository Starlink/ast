# Design: astAddRegion finds every cell, at the cost of the boundary

Date: 2026-12-05.
Branch: `u/timj/moc-boundary-descent`, off master; rebased onto master once PR 123 (the STC-S corpus) merges, which brings the issue note cited below.
Status: draft for approval.

## Intent

`astAddRegion` converts a Region into the HEALPix cells of a Moc by the rule its documentation states: a cell at MaxOrder is in the Moc when its centre is inside the Region.
Today the search that applies the rule is incomplete, and slow when asked to be complete.
The default search misses islands and holes smaller than a cell of its starting grid, and the only setting meant to be complete, MinOrder equal to MaxOrder, tests the whole bounding box at full resolution and takes minutes at order 12.
Neither setting applies the rule exactly: a cell at MaxOrder whose four corners were found inside its parent's test is accepted without its centre being tested, and one whose corners were all outside is dropped the same way, so a notch or a sliver thinner than a cell is decided by the corners, not the centre.
This design makes the default search complete, exact and fast at once: it finds the Region's boundary first, as a mesh of points, descends only through the cells the boundary passes through, and decides every other cell by one centre test.
The centre rule does not change, and the MinOrder attribute keeps its meaning as the order of the starting grid; it stops affecting which cells are found.

## Why now

The Rust port's STC-S corpus work compared AST's Mocs with those of the CDS `moc` crate (`docs/issues/2026-12-02-stcschan-c-defects.md` on PR 123, "Performance note").
Measured on Linux x86_64 with gcc `-O2` against AST 9.6.0; the counts are MocLength, the number of cells in the normalised Moc:

| Document | MaxOrder | AST, MinOrder = MaxOrder | AST, default MinOrder | CDS `stcs2moc` |
|---|---|---|---|---|
| `adass2010-figure1` (CmpRegion with a Box) | 12 | 198.6 s, 37009 cells | 1.43 s, 36958 cells (51 missed) | refused |
| `adass2010-figure1-nobox` | 12 | 67.9 s, 24929 | 0.51 s, 24929 | 0.064 s |
| `polygon` | 12 | 2.48 s, 3854 | 0.052 s, 3852 (2 missed) | 0.0042 s |

A profile of the exhaustive setting (`perf`, Release build, orders 9 and 10) puts about half the time in `sincos` from the HPX inverse projection and the Polygon inside test, and most of the rest in the ERFA spherical routines and SkyFrame `Distance` that the inside test calls.
The time quadruples with each order, so it is linear in the number of points tested, at a few microseconds a point.
The exhaustive setting tests nine points in every cell of the bounding box one order below MaxOrder: it pays for the area at full resolution.
The default search pays only near the boundary, which is why it is 50 to 140 times faster, but it decides a coarse cell from nine samples, which is how it loses features smaller than a cell.
The CDS library classifies each coarse cell as fully inside, fully outside or on the boundary with geometric predicates and descends only through the last.

The CDS column above is a different rule.
`stcs2moc` rasterises with `cone_coverage_approx` two orders deeper, an overlap rule that admits false positives by design, so the thousandfold gap in the issue note compares two rules, and the port's corpus test can only accept the two within a ring either side of the boundary.
The Rust port's maintainer then built a centre-rule oracle on cdshealpix (cell enumeration and centres from cdshealpix, inside tests from spherical geometry, compound documents as the boolean algebra of the primitive predicates, exact because the rule is pointwise) and compared AST with MinOrder equal to MaxOrder against it over the corpus (2026-12-05).
Every shape at orders 8 to 12 gave zero differing cells, and AST's exhaustive search was 15 to 40 times slower than the hierarchical oracle (4.4 s against 0.31 s for the compound without its Box at order 10; 0.79 s against 0.045 s with the Box at order 8).
So on the same rule AST's exhaustive search is exact for every corpus shape, and the corpus cannot show the corner inheritance described above, because none of its features is smaller than a cell.
The default search is the other way round: fast and incomplete.
A Circle of radius 1 degree at MaxOrder 8 starts its grid at order 3, where a cell is about 7 degrees across, and the nine test points of every starting cell miss the Circle, so the Moc is empty, in C and in the port alike.

The IVOA MOC 2.0 recommendation does not say how a cell at a region's boundary is chosen; it leaves construction to implementations.
The CDS HEALPix library offers three rules, overlap, centre and fully-inside, and AST's rule is its `cone_coverage_centers`.
AST keeps the centre rule (decided 2026-12-05).

## Goals

- The default search finds exactly the cells whose centres are inside the Region, for every Region that reaches the adaptive search and has a boundary mesh, whatever MinOrder is.
- Its cost is proportional to the length of the boundary at MaxOrder resolution plus the number of coarse cells, not to the area at full resolution: within a small factor of a hierarchical centre-rule search such as the port's cdshealpix oracle, and not slower than today's default on any Region.
- MinOrder at or above MaxOrder means every cell of the bounding box at MaxOrder is centre-tested, with no classification at all. It gives the same cells as the default, is exact by construction, and is the oracle the tests compare the default against; it may stay slow.
- The Moc of a Region a user builds today changes only where today's search misapplied the rule: cells it missed are added, and cells it accepted or dropped from inherited corner flags are decided by their centres.

## Non-goals

- Any other inclusion rule (overlap, fully inside), or an attribute to choose one.
- Per-class geometric predicates (circle against cell, polygon against cell).
- `astAddPixelMask`: its region of interest is a pixel array with no boundary mesh, and it keeps today's nine-point classification unchanged.
- The defect that the Moc of a Region covering the whole sky is empty (`NegateRanges`, issue 116 defect 2): a separate change to `moc.c`.
- The Rust and Java ports: they adopt the algorithm after this lands; nothing here waits on them.
- Making the per-point cost cheaper (the trigonometry): a possible later gain, not part of this.

## Anti-goals

- A search that is fast but can still miss a cell, however rarely: the point of the change is that completeness no longer depends on a tuning attribute.
- A change to the cells of a Region whose today's Moc already follows the centre rule.
- New public API or attributes.

## Constraints

- C99 in `src/moc.c`, no new compiler warnings, clean under the sanitizers (`AST_ENABLE_WARNINGS`, `AST_ENABLE_SANITIZERS`); British spelling; the prologue history of `moc.c` records the change.
- Tests are C11 (`ast_tester/testmoc.c`), built by the CMake tree; new assertions follow its `stopit`/`checkCells` style.
- News fragments under `newsfragments/`: `+moc-boundary.performance` for the speed, and `+moc-boundary.behaviour` saying that cells may be added and removed relative to earlier releases, because the search now applies the centre rule exactly (a `behaviour` fragment means a minor version bump). The names take the PR number once there is one.
- The MinOrder attribute's documentation and the `astAddRegion` prologue (which SUN/211 is generated from) are updated to describe the new behaviour; the MinOrder default and the `MAXBOX` cap on the starting grid are unchanged.
- Memory: the mesh and the per-order cell sets stay within a fixed bound (see "Mesh density") so that a large Region at a high order cannot exhaust memory.

## Approaches considered

1. **Boundary-mesh descent** (chosen). Sample the Region's boundary with `astRegMesh`, map the samples once into the search's grid coordinates, and know for each coarse cell whether the boundary passes through it. Cells without boundary are uniform and one centre test decides them; cells with boundary are subdivided. Generic over Region classes, because `astRegMesh` is; reuses the mesh machinery that `astOverlap` already relies on; exact under a stated density condition.
2. **Analytic cell predicates per Region class**, as CDS does. Fastest, but one implementation per class, nothing generic for CmpRegion, Prism, Interval, negated Regions or Mocs used as Regions, and a duplicate of an existing library. Not chosen.
3. **A cheaper exhaustive search**: one centre test per MaxOrder cell instead of 2.25 points, cheaper projection trigonometry. Perhaps three times faster, far from the hundredfold gap, and the default would stay incomplete. Not chosen on its own.

## The design

### Where it sits

`AddRegion` (in `src/moc.c`) chooses an HPX-like projection in which the Region's bounding box is defined, maps the Region into that projection's grid coordinates at MaxOrder (`mapped_min`, a deep copy whose current Frame is the grid Frame at MaxOrder and whose base Frame is the Region's own), builds a starting grid at MinOrder over the bounding box (after the complement step for Regions larger than half the sky), and calls `PutBox`, which calls `PutCell` chunk by chunk.
`PutCell` classifies each cell at an order below MaxOrder from nine test points mapped through `map[order]` (grid coordinates at that order to grid coordinates at MaxOrder) and the Region's inside test; at MaxOrder it tests the centre alone.
Cells all in are added to the `CellList`; cells with mixed points are split into four children at the next order, and the children's corner knowledge is passed down in `inorout`, which at MaxOrder stands in for the centre test.

The change replaces the nine-point classification and the corner inheritance, for Regions only, with a lookup in a set of boundary cells per order followed by a single centre test.
`PutCell` keeps the nine-point path for `regtype` 1 (pixel masks).

### Grid conventions the design relies on

In the grid at order o, cell (ix, iy) has its centre at grid coordinates (ix, iy) and spans half a unit either side (the code's `HALF`).
Its four children at order o+1 are (2ix-1+a, 2iy-1+b) for a, b in {0, 1} (`AppendChildren`), so the parent of (gx, gy) at order o+1 is (floor((gx+1)/2), floor((gy+1)/2)).
A cell at order o has side 2^(MaxOrder-o) in MaxOrder grid units.
A boundary mesh point with MaxOrder grid coordinates (x, y) lies in cell (nint(x), nint(y)) at MaxOrder.

### The boundary cell sets

Before `PutBox`, a new step builds, for each order from MinOrder to MaxOrder-1, the set of cells at that order that the Region's boundary may pass through:

1. Choose the mesh density as described in "Mesh density", and take the boundary mesh of `mapped_min` with `astRegMesh`. Its points are in grid coordinates at MaxOrder. For a CmpRegion this is the pieces of the component boundaries that lie on the compound boundary.
2. For each mesh point, the cell at MaxOrder, then its ancestors at each order down to MinOrder by the parent rule above. Each order's cells are kept as a sorted array of unique 64-bit keys packing (ix, iy), so that a lookup is a binary search.
3. Dilate each order's set by r_o cells in both axes (the (2r_o+1)² neighbourhood of every boundary cell), where r_o is given in "Mesh density"; with a dense enough mesh r_o is 1 at every order.

The sets live in the `CellList` (or a sibling structure handed to `PutCell` with it) and are freed with it.

### Classification in PutCell

For a cell at order o below MaxOrder, with the boundary sets present:

- If the cell is in the dilated boundary set at order o, it is mixed: its four children go to the next order with unknown state (`inorout` zero), and no point is tested for it.
- Otherwise it is uniform: its centre is mapped through `map[o]` and tested against the Region; all in adds the whole cell to the `CellList`, all out drops it.

Two further cases come from the projection rather than from the Region.
Not every cell of the grid is a used cell: in the XPH projections the boundaries between the four gores cross the equatorial facets diagonally and cut the cells they pass through in half at every order, and a cut cell is used in one gore while its children lie in both; in HPX the diagonal of the duplicated half-facet does the same.
The sky on the far side of the gore boundary is therefore shown at MaxOrder by used cells in another quadrant of the grid, and the Region's boundary through it is recorded in that quadrant's cells, not in the cut cell's square.
So a cut cell is subdivided whether or not the boundary sets hold it, and a cell with no used children is dropped untested, since whatever sky it shows is shown and tested where its used cells are.
`UsedChildren` tells the cases apart from the round trip of the four child centres through the XphMap at the next order: a used child comes back unchanged, an unused one comes back bad or moved.
A cell with four used children is a used cell wholly within one gore, and all its descendants are too.

At MaxOrder every cell's centre is tested; nothing is inherited from the parent.
So every tested point is a cell centre, and the nine-point test and the passing-down of corner knowledge are not used for Regions.

### MinOrder at or above MaxOrder

The starting grid is the bounding box at MaxOrder itself and every cell's centre is tested; the boundary sets are not built and no cell is classified.
This replaces today's clamp of the starting order to MaxOrder-1 with nine points per cell.
It is exact by construction and independent of the mesh machinery, which is what makes it the oracle for the tests, and it costs what the area costs, as the documentation says.

### Why this is exact

A cell at order o whose square does not meet the Region's boundary lies wholly inside or wholly outside, so every MaxOrder cell centre within it is on the same side as its own centre, and one centre test is exact.
This needs every MaxOrder cell of the coarse cell to be shown within the coarse cell's square, which holds for a used cell wholly within one gore; a cut cell is subdivided instead, as described under "Classification in PutCell".
If the boundary does meet the cell, some point of the boundary lies within the cell, and that point is within half the mesh spacing s of a mesh point along the boundary, which therefore lies within the cell dilated by ceil(s / side_o) cells; such a cell is in the dilated set and is subdivided rather than decided.
The condition is that the true boundary stays within s of the mesh between neighbouring mesh points: it holds for every Region class, whose boundaries are great-circle arcs and small circles (and their images in the projection) that are smooth at the scale of a MaxOrder cell, so the sagitta between neighbouring mesh points is far below a cell.
This is the same assumption `astOverlap` makes of the same mesh.
Mesh points along a boundary are not perfectly evenly spaced (an Ellipse's parametric mesh varies by about 1.4 in spacing, and the HPX projection stretches the sky by up to about 1.7 in its polar facets), so the density below leaves a margin of about four at the finest classified order.

### Mesh density

The dilation radius at order o is r_o = max(1, ceil(s / side_o)), where s is the largest mesh spacing in MaxOrder grid units along any piece of the boundary and side_o = 2^(MaxOrder-o).
The target is s at most 1, so that r_o is 1 everywhere with the margin above at the finest classified order (side 2).

The mesh size is chosen from the boundary length in grid units, which AST does not expose, so it is measured leaf by leaf, because a CmpRegion gives each component its own MeshSize points over that component's whole boundary and keeps only the pieces on the compound boundary: the spacing of the kept pieces is the component's whole length over MeshSize, however little of it is kept.

1. Walk the Region tree of `mapped_min`: a CmpRegion's two components come from `astDecompose`, and anything else is a leaf. An Stc never reaches the walk, because the axis picking at the start of `astAddRegion` replaces an Stc by a pick of its encapsulated Region. `mapped_min` is a Region whose current Frame is the grid at MaxOrder, so a leaf's mesh is already in grid coordinates unless a CmpRegion between it and `mapped_min` carries a Mapping of its own (a compound Region built in one Frame and mapped into another before being combined): the simplified Mapping of each such CmpRegion is composed into the Mapping the leaves below it are measured through.
2. For each leaf, the boundary length L_i in grid units: the mesh at the leaf's current MeshSize (default 200), mapped to the grid, summing the distances between consecutive points and closing the loop. A chord sum underestimates a curved loop by far less than the margin.
3. Two leaf classes have meshes that ignore MeshSize and are handled by their geometry. A Moc leaf's mesh is the corners of its boundary cells at its own MaxOrder k, so its spacing is 2^(MaxOrder-k) whatever MeshSize is; it contributes that to s and nothing to the length. A PointList's mesh is its points, each of which lies in one cell at every order, so it contributes nothing to either. A NullRegion's mesh is a single bad point, which the fallback below catches.
4. Set MeshSize on `mapped_min` to M = clamp(ceil(max_i L_i), 200, MESHMAX); the CmpRegion class passes the value down to every component, so every component is sampled at a spacing of at most max_i L_i / M. Setting the attribute clears the cached mesh, so the mesh taken next is fresh, and `mapped_min` is the search's private copy, so no attribute of the caller's Region changes.
5. s is the larger of max_i L_i / M and the largest Moc-leaf spacing; r_o follows.

s is the mean gap along the longest leaf, not the largest gap measured.
The mesh of a Region on the sky is not continuous in grid coordinates: neighbouring points on the sky fall on opposite sides of a seam of the projection, or in different facets around a pole, and the gap between them in grid coordinates is a jump the size of a facet.
The jumps inflate L_i, and so M, which costs time and nothing else, but the largest gap of such a mesh measures a jump rather than the sampling of the boundary, and a margin that wide subdivides nearly every cell: measured on the test Regions, the largest gap was 38 and 46 times the mean where a mesh crossed a seam, against 1.2 for a mesh that did not, and the search with that margin took as long as the exhaustive one.
The mean is safe for an honest mesh because the boundary between two neighbouring points is within about half a grid unit of one of them, while r_o is at least one cell at every classified order, so the margin at order MaxOrder-1 reaches at least two grid units beyond the cell holding a mesh point.

MESHMAX is 2^21 points (my call: 32 MB for the PointSet and about 16 MB for the MaxOrder key array); when ceil(max_i L_i) exceeds it, s exceeds 1 and the dilation radii grow instead, so the result stays exact and only the cost rises.

### Fallbacks

The new classification is used only when every condition holds; otherwise `PutCell` behaves exactly as today:

- `regtype` is 0 (a Region, not a pixel mask).
- The leaf walk and `astRegMesh` complete without error, and the compound mesh has at least one point. A Region without a usable boundary (an Interval with an open bound, a NullRegion) fails here.
- No point of the compound mesh or of a leaf mesh is `AST__BAD`. A bad point would mean boundary the projection cannot place, and the search would rather be slow than wrong there. The plan measures how often this happens over the test corpus; the expectation is never, because the projection was chosen so that the Region's bounding box is defined in it.

An error met while building the sets is cleared before falling back, so that a Region without a usable mesh still gets its Moc.

### MinOrder, documentation and the exhaustive setting

MinOrder keeps its meaning: the order of the starting grid, with the same default (MaxOrder-5, lowered when the bounding box would hold more than `MAXBOX` cells) and the same reporting.
Its documentation and the `astAddRegion` prologue drop the warning that islands and holes smaller than a cell at MinOrder may be missed, and say instead that MinOrder affects only the time taken: a higher starting order tests more cells.
MinOrder at or above MaxOrder is documented as testing every cell at MaxOrder, slow and unnecessary for completeness.

### Tests

All in `ast_tester/testmoc.c`.
The oracle is the setting MinOrder equal to MaxOrder, which tests every centre with no classification; each new check runs the default search and the oracle at an order where the oracle takes under a few seconds and asserts the two Mocs are identical, by `astAddRegion( ..., AST__XOR, ... )` giving an empty Moc.

- `checkLargeRegionMinOrder`: the tolerance of fifty differing cells between the three starting orders becomes zero; the three Mocs are identical.
- A Circle of radius 1 degree at MaxOrder 8 with MinOrder unset (starting grid at order 3): today's default gives an empty Moc; the new default equals the oracle, and `astGetI( moc, "MocLength" )` is non-zero.
- A hole and an island smaller than a starting-grid cell: a Circle of radius 5 degrees with a Circle of radius 0.1 degrees removed (CmpRegion, AND with the small Circle negated) and a separate Circle of radius 0.1 degrees added (OR), at MaxOrder 10 with MinOrder unset (default 5, cells of about 1.8 degrees). Today's default misses both; the new default equals the oracle, `astTestCell` at the hole's centre is false and at the island's centre true.
- A Polygon with a spike one MaxOrder cell wide and several starting cells long, equal to the oracle. Today's search, at any setting, drops spike cells whose centres are inside but whose corners are out; the new one keeps them.
- A CmpRegion that keeps a small piece of a large component's boundary, as the headline document does (a Circle of radius 20 degrees intersected with a Box a few degrees across), equal to the oracle: the case the leaf-by-leaf density is for.
- A CmpRegion with a Moc component, equal to the oracle: the Moc-leaf spacing rule.
- A Circle centred on RA 0, equal to the oracle: a plain regression check across the projection's equatorial join.
- The headline document, the STC-S text of the corpus's `adass2010-figure1.stcs` embedded in the test and read through an StcsChan with StcsArea set: at MaxOrder 10 the default equals the oracle; at MaxOrder 12 with MinOrder unset, MocLength equals a constant measured once against the oracle after the change (today's exhaustive search gives 37009, and the exact rule may differ by a few), and the run takes well under the default ctest timeout.
- Timing is reported in the pull request and the news fragment, not asserted by a test.

Existing checks in `testmoc.c` that compare Mocs from `astAddRegion` at high orders may change where today's search misapplied the rule; each such change is explained in its commit.

### Ports and fixtures

The STC-S corpus's `.moc` files are the CDS crate's and do not change.
The Rust port's border-tolerance comparison of AST Mocs with CDS Mocs is unaffected or improved.
The port's cdshealpix centre-rule oracle is an independent check of the C result once the port adopts the algorithm: the default search should then match it with zero differing cells on every corpus shape, at every MinOrder.
The Rust and Java ports copy the algorithm later.

Notes for a port, from the C implementation:

- The classification of a cell that a gore boundary cuts in half (see the addendum below) depends on which quadrant `XphCellGore` and `HpxCellUsed` give each half cell to, through the round trip of the four child centres in `UsedChildren`. A port must reproduce the same band ownership, or the cut cells it keeps whole will differ from the C result and the round trip will report the wrong children as unused.
- The bounding box of the Region is found from a mesh too, through `astGetRegionBounds` on the mapped copy, and a mesh of fewer than the default 200 points can miss the extremes of a large Region so badly that the complement is searched. The search therefore clears a caller's MeshSize below 200 on its private copy before taking the bounds; a port that finds the bounds its own way must still make sure the bounds enclose the whole Region.
- The leaf walk composes the Mapping of a nested CmpRegion into the Mapping the leaves below it are measured through (step 1 of "Mesh density"). Measuring such a leaf in its own Frame gives a boundary length in the wrong units: in the C code before this was fixed, the leaf's points fell outside the grid, the mesh had bad points, and the search fell back to the nine-point test and missed small pieces of the compound Region.
- The mesh spacing s is the mean gap along the longest leaf (step 5 of "Mesh density"), not the largest gap measured, and the margin r_o never falls below one cell at any order; the note under step 5 says why the largest gap cannot be used.

## Left to the builder

- The exact restructuring of `PutCell` so the Region path and the pixel-mask path share what they can without a tangle of flags.
- The key packing and the sort-and-unique and dilation code, and whether the sets are built top-down from the MaxOrder set or bottom-up.
- Whether to keep the nine-point corner machinery as is for pixel masks or to simplify it now that Regions do not use it.
- The placement of the leaf walk and the other new static functions, their names, and the exact wording of the prologue and attribute documentation.
