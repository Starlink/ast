# Flux conservation needs a linear approximation to the Mapping

**Status:** fixed for sections without a linear approximation; the accuracy within linear panels is unchanged
**Date:** 29 December 2026
**Affects:** `src/mapping.c` (`ResampleAdaptively`, `ResampleSection`, `RebinAdaptively`, `RebinWithBlocking`), for `astResample<X>` and `astRebinSeq<X>` with the `AST__CONSERVEFLUX` flag.

## Resolution

The first of the possible fixes below is implemented by the new function `PixelAreas` in `src/mapping.c`.
Where there is no linear approximation, `astResample` and `astRebinSeq` find the area of each pixel from the transformed positions of its corners.
If a corner is undefined, or the mean position of the corners is further from the position of the centre than a tenth of the size of the pixel, the area comes from a step of 0.05 pixels around the centre instead.
`tol` can be zero, which means that no linear approximation is used, and only pixels without a defined position or size are left out.
Pixels that all have the same position, because the Mapping is constant there, have a size of zero.
An axis that has no effect anywhere in the grid is ignored, as before.
`astRebinSeq` also reports an error now if a linear Mapping gives the input pixels no size because the matrix is not square; it multiplied the values by about 5E-309.

The reproducer now gives

```text
tol 0.1    astResample: largest error 3.9e-03   astRebinSeq: status 0, 100.0% of the pixels used
tol 0.01   astResample: largest error 1.3e-03   astRebinSeq: status 0, 100.0% of the pixels used
tol 0.001  astResample: largest error 4.2e-04   astRebinSeq: status 0, 100.0% of the pixels used
tol 0.0001 astResample: largest error 6.8e-05   astRebinSeq: status 0, 100.0% of the pixels used
```

For the TAN-SIP image described below, the largest error is 7.2E-5 for a `tol` of 1E-4 and 5.6E-6 for 1E-5.
Both were errors before.
For the image of the whole sky in the AIT projection, no pixel with a defined position is left out by either function, and the rms error of the area is about 4.3E-4 for a `tol` of 0.01 or less.
The largest differences are at the poles, where one output pixel covers about 100 input pixels and the area changes across the pixel.
The area from the corners is 4 to 6% above the true area for the eight pixels next to a pole, and the gradient at the centre, which these errors are relative to, is 3% below it.

These are the times for 1400 by 1400 pixels and the PcdMap of the reproducer, on one core of an Apple M1 Ultra.

| Scheme | `tol` | `astResample` | With the flag | `astRebinSeq` | With the flag |
|---|---|---|---|---|---|
| `AST__LINEAR` | 0 | 0.012 s | 0.066 s | 0.028 s | 0.088 s |
| `AST__LINEAR` | 1E-4 | 0.072 s | 0.184 s | 0.089 s | 0.208 s |
| `AST__LINEAR` | 0.01 | 0.014 s | 0.014 s | 0.029 s | 0.030 s |
| `AST__LANCZOS`, order 3 | 0 | 0.067 s | 0.123 s | 0.415 s | 0.477 s |
| `AST__LANCZOS`, order 3 | 1E-4 | 0.135 s | 0.249 s | 0.480 s | 0.599 s |

If the Mapping has no useful linear approximation, a `tol` of zero is therefore both faster and more accurate than a small value.

Results are unchanged where there is a linear approximation, so the first point of the summary still applies there.
The second of the possible fixes would remove it, but it needs a decision because it changes existing results.

The rest of this report describes the behaviour before this change.

## Summary

`AST__CONSERVEFLUX` scales each pixel value by the ratio of the output and input pixel sizes.
AST takes this ratio from the linear approximation to the Mapping, so that one factor is used for each panel of the approximation.
This has three consequences for a Mapping that is not linear:

- The factor is much less accurate than the positions, and jumps from one panel to the next.
- `astResample` reports an error if any part of the output has no linear approximation, so flux cannot be conserved if `tol` is small, or if the Mapping is undefined or discontinuous somewhere in the output.
- `astRebinSeq` leaves out the input pixels in any part of the input that has no linear approximation.
  It reports an error only if that is so for every part, so most of the flux can be lost without a message.

None of this is a property of the problem.
The area of a pixel on the other grid can be found for any Mapping from the positions of its neighbours, and other packages do so.
The warping code of the LSST Science Pipelines, which uses AST for its coordinates, takes it from the source positions of the previous column and row.

## Reproducer

```c
/* Output position to input position: r' = r*( 1 + 1.0E-8*r*r ), which is a
   distortion of 3.5 pixels in the corners. The area of an output pixel on
   the input grid is ( 1 + 1.0E-8*r*r )*( 1 + 3.0E-8*r*r ). */
AstPcdMap *map = astPcdMap( 1.0E-8, cen, "Invert=1" );
for( int i = 0; i < 4; i++ ) {
   int64_t nused = 0;
   double worst = 0.0;
   /* "in" is 1.0 everywhere, so each output value is the area that was used. */
   astResampleD( map, 2, lbig, ubig, in, NULL, AST__LINEAR, NULL, NULL,
                 AST__CONSERVEFLUX, tols[ i ], 2000, AST__BAD, 2, lo, hi, lo, hi, out, NULL );
   printf( "tol %-6g astResample: ", tols[ i ] );
   if( astOK ) {
      for( int k = 0; k < N*N; k++ ) {
         double x = k % N + 1 - cen[ 0 ], y = k / N + 1 - cen[ 1 ], r2 = x*x + y*y;
         worst = fmax( worst, fabs( out[ k ]/( ( 1 + 1E-8*r2 )*( 1 + 3E-8*r2 ) ) - 1 ) );
      }
      printf( "largest error %.1e", worst );
   } else {
      printf( "error           " );
      astClearStatus;
   }
   astRebinSeqD( map, 0.0, 2, lo, hi, in, NULL, AST__NEAREST, NULL,
                 AST__REBININIT | AST__REBINEND | AST__CONSERVEFLUX, tols[ i ], 2000,
                 AST__BAD, 2, lo, hi, lo, hi, out, NULL, weights, &nused );
   printf( "   astRebinSeq: status %d, %.1f%% of the pixels used\n",
           astStatus, 100.0*nused/( N*N ) );
   astClearStatus;
}
```

```text
tol 0.1    astResample: largest error 3.9e-03   astRebinSeq: status 0, 100.0% of the pixels used
tol 0.01   astResample: largest error 1.3e-03   astRebinSeq: status 0, 100.0% of the pixels used
tol 0.001  astResample: largest error 4.2e-04   astRebinSeq: status 0, 100.0% of the pixels used
tol 0.0001 astResample: error              astRebinSeq: status 0, 10.8% of the pixels used
```

`in` is 1200 by 1200 pixels for `astResample`, with bounds `lbig` and `ubig` of -99 and 1100.
The other arrays are 1000 by 1000 pixels, and `cen` is (500.5,500.5).

## Accuracy of the factor

`tol` limits the error of a position.
If the second derivative of the Mapping is constant, the positional error over a panel grows with the square of its size, but the error of the gradient grows with its size.
The error of the pixel area is therefore proportional to the square root of `tol`.
Making `tol` ten times smaller makes the area only about three times more accurate.

These are the errors for an output image of 1400 by 1400 pixels of 0.2 arcsec, in the TAN projection.
The input is a TAN-SIP image with a cubic distortion that reaches 10 pixels at the middle of an edge 1000 pixels from the centre.

| Method | Rms error | Largest error | Largest step between adjacent pixels |
|---|---|---|---|
| `tol` 0.1 | 1.4E-3 | 4.6E-3 | 5.0E-3 |
| `tol` 0.01 | 4.9E-4 | 1.7E-3 | 2.3E-3 |
| `tol` 0.001 | 1.5E-4 | 5.0E-4 | 5.3E-4 |
| `tol` 0.0001 | error reported | | |
| Differences from the previous column and row | 1.7E-5 | 4.0E-5 | 3.0E-8 |
| Corners of each pixel | 9.5E-9 | 1.0E-8 | 1.3E-11 |

Photometry is often expected to be accurate to 1E-3, so the errors for a usual value of `tol` are not negligible.
The total over the image is much more accurate (3E-6 for a `tol` of 0.01), because the errors within a panel cancel.

The descriptions of the flag say that `tol` can be reduced if the joints between the panels are visible.
That works only down to the value at which a panel of the smallest size has no linear approximation.
`ResampleAdaptively` and `RebinAdaptively` do not divide a section of fewer than 68 pixels in two dimensions.

If both images are undistorted TAN images, with tangent points 0.05 degrees apart, the largest error is 1.8E-6 and all this is unimportant.

## Undefined and discontinuous Mappings

An image of the whole sky in the AIT projection has corners that do not correspond to any position on the sky.
Resampling a CAR image of the whole sky to it with `AST__CONSERVEFLUX` gives an error for every value of `tol` from 1 to 1E-5.
Without the flag, the undefined pixels are set to the bad value and the rest are correct.

With `astRebinSeq`, 26% of the input pixels that would otherwise be used are left out for a `tol` of 0.1, and 99% for 0.01.
No error is reported.
The documentation says that there is an error if the Mapping cannot be approximated by a piece-wise linear transformation.

`RebinAdaptively` leaves these sections out deliberately, which is right for pixels whose positions are undefined.
It does not distinguish them from pixels whose positions are defined but not linear.

## Possible fixes

1. If a section has no linear approximation, find the factor for each pixel instead of reporting an error or leaving the section out.
   The corners of the pixels in a section of N by M pixels are a grid of N+1 by M+1 points, so this needs one more transformation of about as many points as before.
   In two dimensions the area is half the cross product of the diagonals of the quadrilateral.
   With any number of axes it is the determinant of the mean differences between opposite faces of the pixel.
   For the distorted image above this took 0.07 s.
   `tol` could then be zero, as it can without the flag.
2. Use the same factors for sections that do have a linear approximation, so that `tol` affects only positions.
   This removes the steps, but it transforms every corner, and so loses most of the speed of the linear approximation.
   A cheaper choice is to interpolate the factor between the corners of a panel.
   This changes existing results by up to the errors in the table.
3. At least report an error or a count if `astRebinSeq` leaves out input pixels whose positions are defined, and describe what it does.

The first is recommended, because it only affects cases that now fail or lose data.
The second is a change in results, so it needs a decision.

The corners need care where the Mapping is discontinuous or undefined.
In the AIT example 1792 pixels on the edge of the sky have a good centre and a bad corner, and a few others have corners on opposite sides of the image.
These areas were wrong by up to 70%.
A difference over a small step within the pixel would avoid this for most of them, at the cost of more transformations.
It could be used only where a corner is bad, or where the sides of the quadrilateral are very different.

## Related changes

Two simpler defects were found at the same time, and are corrected on the branch that adds this report:

- `astResample` reported an error for any output region of fewer than 68 pixels in two dimensions, such as 8 by 8, even if the Mapping was exactly linear.
- `astRebinSeq` ignored `maxpix` if flux was to be conserved.
