# astPolyTran takes the error of a 2-D fit to be half its true value

**Status:** open
**Date:** 28 December 2026
**Affects:** `src/polymap.c` (`FitPoly2D`), and so `astPolyTran` for a PolyMap or ChebyMap that has two inputs and two outputs.

## Summary

`astPolyTran` fits polynomials of increasing order.
It stops when the error of the fit is less than `acc`, and if that does not happen it accepts the fit of the highest order if its error is less than `maxacc`.
Both are documented as geodesic distances.

For a 2-D PolyMap the error that it compares with them is exactly half the root mean square distance between the fitted and the true positions.
So it can accept a fit that is up to twice as bad as the caller allows, and it can stop at a lower order than it should.

The coefficients themselves are the best fit for the order that is chosen.
A fit to a 1-D PolyMap is not affected.

This fault was first described in `2026-12-01-sip-replacement-inverse.md`.

## Reproducer

The program finds the smallest `maxacc` for which a fit is accepted, which is the error that `astPolyTran` calculates.
It compares it with the root mean square error at the positions to which the polynomial is fitted, which form a grid of `2*order` points on each axis.
Setting `acc` to zero prevents a lower order from being used.

```c
#define ORDER 5
#define N ( 2*ORDER )
const double coeffs[] = { 1.0, 1, 1, 0,   1.0E-4, 1, 2, 0,   2.0E-7, 1, 1, 2,
                          1.0, 2, 0, 1,   1.0E-4, 2, 1, 1,   2.0E-7, 2, 0, 3 };
const double lbnd[] = { -500.0, -500.0 }, ubnd[] = { 500.0, 500.0 };
double x[ N*N ], y[ N*N ], u[ N*N ], v[ N*N ], x2[ N*N ], y2[ N*N ];
double sum = 0.0, lo = 0.0, hi = 10.0;
AstPolyMap *map = astPolyMap( 2, 2, 6, coeffs, 0, NULL, " " );
AstPolyMap *fit = astPolyTran( map, 0, 0.0, 1.0E6, ORDER, lbnd, ubnd );
for( int i = 0; i < N*N; i++ ) {
   x[ i ] = -500.0 + 1000.0*( i/N )/( N - 1 );
   y[ i ] = -500.0 + 1000.0*( i%N )/( N - 1 );
}
astTran2( map, N*N, x, y, 1, u, v );
astTran2( fit, N*N, u, v, 0, x2, y2 );
for( int i = 0; i < N*N; i++ ) {
   sum += pow( x2[ i ] - x[ i ], 2 ) + pow( y2[ i ] - y[ i ], 2 );
}
for( int i = 0; i < 60; i++ ) {
   double mid = 0.5*( lo + hi );
   if( astPolyTran( map, 0, 0.0, mid, ORDER, lbnd, ubnd ) ) hi = mid; else lo = mid;
}
printf( "true RMS %.6f, astPolyTran finds %.6f\n", sqrt( sum/( N*N ) ), hi );
```

```text
true RMS 0.298727, astPolyTran finds 0.149363
```

The ratio is 2.0000 for orders 3 to 6, and 1.0000 for a similar 1-D PolyMap.

## Cause

`SamplePoly2D` divides the positions by a scale factor before the fit, and uses the same factor `s` for both axes.
The squares of the scaled residuals therefore add up to `tv = sum( d*d )/( s*s )`, where `d` is the distance at each of the `nsamp` positions.
`FitPoly2D` then finds the error as

```c
facc = 1.0/(scales[2]*scales[2]) + 1.0/(scales[3]*scales[3]);
*racc = sqrt( tv/(2*nsamp*facc) );
```

Both scale factors are `s`, so `facc` is `2/(s*s)`, and `racc` is `sqrt( sum( d*d )/( 4*nsamp ) )`.
The 1-D function, `FitPoly1D`, uses `scales[ 1 ]*sqrt( tv/nsamp )`, which is correct.

## What it affects

AST calls `astPolyTran` in two places, both in `src/fitschan.c`.

- `SIPInverse` fits the inverse of a SIP distortion, when a header is read or written.
  It is not affected in practice, because it then checks the fit at 441 positions and rejects it if any is wrong by more than 0.01 pixels.
- `SIPIntWorld` fits the forward transformation, when `astWrite` is given a PolyMap that has only inverse coefficients.
  This has no other check, so the A and B coefficients can have a root mean square error of up to 0.02 pixels instead of 0.01.

Programs that call `astPolyTran` themselves are affected in the same way.

## Suggested fix

```c
*racc = scales[ 2 ]*sqrt( tv/nsamp );
```

In a trial on 28 December 2026 the calculated error was then equal to the true one for all four orders.
All of the tests passed with no change to any reference file, except that the `wcsdiff` comparisons with WCSLIB were not run.

This changes the results of programs that call `astPolyTran` with a 2-D PolyMap.
Some will be given a polynomial of higher order, and some will be given no polynomial where they are now.
So it needs a `behaviour` news fragment, and a test that compares the smallest `maxacc` that is accepted with the true error, as above.

The error would still be an average, so the error at some positions can be several times larger than `maxacc`.
The documentation of `acc` and `maxacc` should say so.
