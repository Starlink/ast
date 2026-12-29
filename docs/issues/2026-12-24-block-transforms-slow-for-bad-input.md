# Block transformations are slower than the original code for bad input

**Status:** open, minor
**Date:** 24 December 2026
**Affects:** `src/sphmap.c` and `src/matrixmap.c`, and to a lesser extent `src/polymap.c` and `src/chebymap.c`.

## Summary

PolyMap, MatrixMap, ChebyMap and SphMap transform points in blocks.
A block does the same arithmetic for a point with a bad input as for any other, and sets the result bad afterwards.
The original code stops as soon as it finds a bad input, so it is faster when nearly all of the points are bad.

A PolyMap or ChebyMap does not add up the terms of a block in which every point is bad, or outside the domain of the ChebyMap, but evaluates its points one at a time as the original code does.
What is left of the loss is the time taken to form the powers of the block, which is where the bad points are found.
A block with even one good point still does the arithmetic for all of its points.
A MatrixMap always does so.

## Evidence

### Whole images

`perf/bench_frameset` timed 177 FITS headers and FrameSets on an Apple M1 Ultra.
Five of them are slower than in AST 9.6.0 from pixels to world coordinates because most of their positions, between 48 and 81 per cent, are outside the map.
The SphMap of 9.6.0 skipped a bad position almost for nothing, and the new one does the arithmetic for a whole block of 256 if any position in it is good.

| Header | Speed compared with 9.6.0 |
| --- | ---: |
| `zpn` | 0.71 |
| `tsc` | 0.89 |
| `cobe` | 0.90 |
| `car1` | 0.91 |
| `car2` | 0.92 |

### Single Mappings

Millions of points per second, as the median of five runs on an Apple M4 Max, before and after pull requests 121 (PolyMap and MatrixMap) and 128 (ChebyMap).
The loops of PolyMap and ChebyMap were changed again by pull request 148, and these measurements have not been repeated since.
The Mappings have two inputs and two outputs, the PolyMap and ChebyMap are of degree 3, and there are 65,536 points.
In the rows marked "runs", 1000 good points and 1000 bad points follow each other in turn; in the rows above them the bad points are spread evenly.

| Class | Input | Before | 121 | 128 |
| --- | --- | --- | --- | --- |
| PolyMap | all good | 19 | 84 | 90 |
| PolyMap | 10% bad | 19 | 64 | 63 |
| PolyMap | half bad | 23 | 34 | 33 |
| PolyMap | half bad, runs | 23 | 34 | 41 |
| PolyMap | all bad | 33 | 21 | 30 |
| ChebyMap | all good | 19 | 19 | 85 |
| ChebyMap | 10% bad | 19 | 19 | 62 |
| ChebyMap | half bad | 23 | 23 | 32 |
| ChebyMap | half bad, runs | 23 | 24 | 38 |
| ChebyMap | all bad | 32 | 32 | 28 |
| ChebyMap | all outside its domain | 30 | 31 | 28 |
| MatrixMap | all good | 261 | 1130 | 1125 |
| MatrixMap | 10% bad | 280 | 344 | 345 |
| MatrixMap | half bad | 371 | 409 | 409 |
| MatrixMap | half bad, runs | 342 | 466 | 466 |
| MatrixMap | all bad | 510 | 351 | 351 |

## Impact

Small.
The new code is faster unless well over half of the points are bad.
Bad positions usually come in large areas, for example outside the domain of a ChebyMap or in the corners of an all-sky image, and so in long runs of points.

## Possible fixes

A SphMap could transform the good positions of a block one at a time if there are only a few of them.

For a MatrixMap, the scan that counts the bad input values of a block could count them for each input.
If an input is bad at every point of the block, each output with a non-zero matrix element for that input is bad at every point, and needs no arithmetic.
