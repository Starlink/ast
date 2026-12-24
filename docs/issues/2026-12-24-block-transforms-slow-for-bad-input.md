# Block transformations are slower than the original code for bad input

**Status:** open, in pull requests 121 and 128 only
**Date:** 24 December 2026
**Affects:** `src/polymap.c`, `src/matrixmap.c` and `src/chebymap.c` as changed by those pull requests.
The code on `master` is not affected.

## Summary

Pull requests 121 (PolyMap and MatrixMap) and 128 (ChebyMap) transform points in blocks.
A block does the same arithmetic for a point with a bad input as for any other, and sets the result bad afterwards.
The original code stops as soon as it finds a bad input, so it is faster when most of the points are bad.

## Evidence

Millions of points per second, as the median of three runs on an Apple M4 Max.

| Class | Input | `master` | 121 | 128 |
| --- | --- | --- | --- | --- |
| PolyMap | all good | 20 | 84 | 75 |
| PolyMap | 10% bad | 19 | 65 | 59 |
| PolyMap | half bad | 23 | 35 | 32 |
| PolyMap | all bad | 33 | 22 | 20 |
| ChebyMap | all good | 18 | 19 | 73 |
| ChebyMap | 10% bad | 19 | 19 | 57 |
| ChebyMap | half bad | 23 | 24 | 30 |
| ChebyMap | all bad | 33 | 33 | 20 |
| ChebyMap | all outside its domain | 32 | 30 | 20 |
| MatrixMap | all good | 260 | 1150 | 892 |
| MatrixMap | 10% bad | 280 | 344 | 336 |
| MatrixMap | half bad | 367 | 404 | 380 |
| MatrixMap | all bad | 501 | 350 | 331 |

## Impact

Small.
The new code is faster unless well over half of the points are bad.
Large areas of bad positions do occur, for example outside the domain of a ChebyMap or in the corners of an all-sky image.

## Possible fix

Each block already records which of its points are bad.
If they all are, set the output bad and go on to the next block without doing the arithmetic.
