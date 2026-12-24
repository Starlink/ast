# A MatrixMap discards rotations smaller than about 3 milliarcseconds

**Status:** open
**Date:** 24 December 2026
**Affects:** `src/matrixmap.c` (`CompressMatrix`), and through it the alignment of any two images.

## Summary

When a MatrixMap is created or simplified, an off-diagonal element is set to zero if it is no more than `sqrt( DBL_EPSILON )` (1.5E-8) of the largest element in its row and of the largest element in its column.
In a matrix that rotates positions on the sky that is an angle in radians, so a rotation by less than 3.07 milliarcseconds is lost.
Two images whose reference points are closer together than that are aligned as if they had the same reference point.

## Reproducer

```c
double t = 1.0E-8;                      /* 2 milliarcseconds in radians */
double m[ 4 ] = { cos( t ), -sin( t ), sin( t ), cos( t ) };
double x = 0.0, y = 1.0, u, v;
AstMatrixMap *map = astMatrixMap( 2, 2, 0, m, " " );
astTran2( map, 1, &x, &y, 1, &u, &v );
printf( "expected %g, got %g\n", -sin( t ), u );
```

```text
expected -1e-08, got 0
```

The next table is for two TAN images centred on RA 150, Dec 2 degrees whose headers differ only in `CRVAL2`.

| Pixel size | Difference in `CRVAL2` | Expected shift | Shift given by `astConvert` |
| --- | --- | --- | --- |
| 200 mas | 1 mas | -0.0050 pixel | 0 |
| 200 mas | 3 mas | -0.0150 pixel | 0 |
| 200 mas | 3.1 mas | -0.0155 pixel | -0.0155 pixel |
| 14 mas | 3 mas | -0.2143 pixel | 0 |
| 0.1 mas | 3 mas | -30 pixels | 0 |

## Cause

`CompressMatrix` looks for a matrix that can be stored as a unit or a diagonal matrix, and sets the small elements to zero as it goes.
The tolerance was `DBL_EPSILON` until September 2003, when it was raised to its square root (see the history in the prologue of `src/matrixmap.c`, which does not say why).
The inverse matrix is recalculated from the changed forward matrix, so the two transformations still agree with each other and nothing shows that a shift has been lost.

## Impact

The error is never more than about 3 milliarcseconds, which does not matter for most images.
It is a large part of a pixel for the sharpest optical and infrared images, and many pixels for an image made by very long baseline interferometry.
A small correction to the pointing that has been measured and stored in a header can disappear without any warning.

## Possible fixes

- Use a tolerance that allows only for rounding errors.
  With `1.0E3*DBL_EPSILON` every shift in the table is correct, and all of the existing tests still pass.
- Set the elements to zero only if that leaves a unit or a diagonal matrix, since otherwise nothing is gained by it.
  This is not enough on its own, because the matrix that relates two images on the same grid is close to a unit matrix.

Issue #106 also concerns the simplification of MatrixMaps, but is a different fault.
