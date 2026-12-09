# astAddRegion with MinOrder above MaxOrder coarsens the complement the wrong way round

**Status:** open
**Date:** 8 December 2026
**Affects:** `src/moc.c` (`astAddRegion`, `IncorporateCells`) and the `MinOrder` attribute documentation.

## Summary

With `MinOrder` above `MaxOrder`, `astAddRegion` tests the centres of the cells at `MinOrder` and coarsens the result to `MaxOrder`.
For a Region whose cells are found directly, a cell at `MaxOrder` is included if any of its cells at `MinOrder` has its centre inside the Region.
For a Region whose cells are found by collecting the cells outside it and negating the result (a negated Region, a Polygon with clockwise vertices, or any Region that extends beyond the box round its boundary), a cell at `MaxOrder` is included only if every one of its cells at `MinOrder` has its centre inside the Region.
The Moc of a negated Region is therefore the exact complement of the Moc of the Region, and every cell that the boundary passes through is given to whichever of the two was searched directly.

## Reproducer

Public C API only.
The Polygon is the first one used by `ast_tester/testmocboundary.c`: longitude 7.03125 to 18.28125 degrees, latitude 0 to 8 degrees, in an ICRS SkyFrame.

```c
AstMoc *moc = astMoc( "MaxOrder=5,MinOrder=7" );
astAddRegion( moc, AST__OR, polygon );          /* 36 cells */
astNegate( polygon );
AstMoc *neg = astMoc( "MaxOrder=5,MinOrder=7" );
astAddRegion( neg, AST__OR, polygon );          /* 12252 cells = 12288 - 36 */
```

The 36 cells are those with at least one order-7 centre inside the Polygon.
The negated Polygon contains order-7 centres in every one of the cells that the boundary passes through, yet `neg` holds none of them.
Searching the same Polygon at `MinOrder` 5 or below gives 32 cells and 12267 cells (with `Closed` set), which overlap at the 11 cells whose centres are on the boundary, as expected.

`testmocboundary` checks the oversampled Mocs only for the cells all of whose `MinOrder` centres are inside the Region and the cells none of which are.
Asserting the any-centre rule for every Region fails at 18 cells for the negated and the clockwise Polygon, 40 for the sky outside two Polygons and 52 for a negated Polygon round the north pole.

## Cause

`IncorporateCells` converts the collected cells at `MinOrder` to ranges of nested indices, coarsens each range to `MaxOrder` by shifting its ends right (so a range that covers any part of a coarse cell covers all of it), and only then negates the ranges when the cells collected were those outside the Region.
Coarsening a set and complementing the result is not the same as complementing the set and coarsening that: the complement inherits the all-descendants rule.

## Impact

The `MinOrder` attribute documentation says that for `astAddRegion` the value affects only the time taken and that the search finds the cells whose centres are inside the Region whatever the value.
Above `MaxOrder` neither statement holds: the direct search applies the any-centre rule, giving more cells than the centre rule, and the complement search applies the all-centres rule, giving fewer.
A caller who negates a Region to get the Moc of the rest of the sky at `MinOrder` above `MaxOrder` loses every boundary cell.

## Possible fixes

- When the collected cells are to be negated and `oversample` is positive, coarsen each range to the cells it covers wholly (round the lower end up and the upper end plus one down before shifting) so that the negation yields the any-centre rule.
- Or negate the ranges at `MinOrder`, before coarsening, which gives the same result and keeps one coarsening rule.
- Either way, state in the `MinOrder` documentation that a value above `MaxOrder` includes a cell at `MaxOrder` if any cell within it at `MinOrder` has its centre inside the Region, and extend `testmocboundary` to assert that rule for every Region.
