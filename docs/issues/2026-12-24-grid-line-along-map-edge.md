# astGrid can fail if a grid line runs along the edge of the map

**Status:** open
**Date:** 24 December 2026
**Affects:** `src/plot.c` (`Crv`).

## Summary

If a grid line runs exactly along the edge of an all-sky map, rounding errors decide on which side of the map each point of the line is drawn.
`astGrid` reports the error "Number of breaks in plotted curve exceeds 1000" if the line changes sides too often, and the grid is left unfinished.
Which maps fail depends on the compiler, its options and the processor.

## Reproducer

Draw a grid (`Grid=1`) over this map, using a library built with GCC 16 on arm64 either as a Debug build or with the option `-ffp-contract=off`.
Neither of those fuses a multiplication and an addition.

```text
NAXIS1  = 800
NAXIS2  = 400
CTYPE1  = 'GLON-CYP'
CTYPE2  = 'GLAT-CYP'
CRVAL1  = 120.0
CRVAL2  = 45.0
CRPIX1  = 400.5
CRPIX2  = 200.5
CDELT1  = -0.45
CDELT2  = 0.45
```

In both of those builds seven of the 62 `gridgeom_*-oblique-*` tests fail with this error.
They are the ones that draw a Galactic grid for the COD, COO, COP, CYP, HPX, MER and PCO projections.

This table is for maps like the one above, with 16 projections and a range of reference points.

| Build | Maps | `astGrid` fails |
| --- | --- | --- |
| Apple clang 21, arm64, default options | 768 | 0 |
| Apple clang 21, x86-64, `-ffp-contract=off` | 192 | 0 |
| GCC 16, arm64, `-ffp-contract=off` | 192 | 14 |

The 14 maps have their reference point at longitude 120 degrees and use the same seven projections as the tests that fail.

With other reference points the error is seen in default builds as well.
This table is for 18 projections, with reference points at longitudes 0, 45, 120 and 180 degrees and latitudes 0, 30, 45 and 90 degrees, each with a Galactic and an FK5 grid.
Both builds are for arm64 with Apple clang 21 and default options.

| Version | Maps | `astGrid` fails |
| --- | --- | --- |
| Before SphMap was vectorised | 576 | 23 |
| After | 576 | 6 |

One that fails in both is the Galactic grid of a `GLON-AIT` map with its reference point at longitude 45 and latitude 90 degrees.

## Cause

The meridian through the reference point of such a map runs through both native poles.
Its other half (longitude 300 in the example) lies along native longitude 180 degrees, which is the edge of the map, where every position appears on both sides.
The points on it are put on one side or the other by the rounding errors in the rotation from Galactic to native coordinates.
In the default build with Apple clang, 1481 of 20001 points spread evenly along that meridian are on the opposite side from the one before.

`Crv` starts a new section of the curve at each jump, and reports an error if there are more than `AST__PLOT_CRV_MXBRK` (1000) of them.

## Impact

`astGrid` may fail for an ordinary all-sky map, but only if a grid line runs along its edge.

## Possible fixes

- If there are too many breaks, draw the line again with its constant coordinate moved by a very small amount, so that all of it lies on one side of the map.
- Or keep the sections that have been found and go on without reporting an error.

The tests that fail should be kept as they are, since they show the fault.
