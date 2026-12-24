# FitsTol is documented as a maximum error but is applied to the RMS error

**Status:** open
**Date:** 24 December 2026
**Affects:** `src/fitschan.c` (`FitLine`, `FitOK`) and the documentation of the `FitsTol` attribute.

## Summary

The documentation says that `FitsTol` is the maximum departure from linearity, in pixels, allowed on any axis when a header is written.
The value is in fact compared with the root mean square departure from a fitted straight line, and the header that is written does not use the constant term of that fit.
An axis that is slightly curved can be written with an error of three times `FitsTol`.

## Reproducer

The axis is a quadratic that departs from its tangent at the middle of the image by 0.3 pixels at each end.

```c
double k = 0.3/2450.25;                  /* 0.3 pixels at 49.5 pixels from the middle */
double coeffs[] = { -50.5 + 50.5*50.5*k, 1.0, 0.0,
                    1.0 - 2.0*50.5*k,    1.0, 1.0,
                    k,                   1.0, 2.0 };
AstPolyMap *map = astPolyMap( 1, 1, 3, coeffs, 0, NULL,
                              "IterInverse=1,NiterInverse=20,TolInverse=1E-13" );
AstFrameSet *fs = astFrameSet( astFrame( 1, "Domain=GRID" ), " " );
astAddFrame( fs, AST__BASE, map, astFrame( 1, "Label(1)=Distance,Unit(1)=mm" ) );
AstFitsChan *out = astFitsChan( NULL, NULL, "Encoding=FITS-WCS" );
astSetFitsI( out, "NAXIS1", 100, " ", 0 );
printf( "FitsTol %g, astWrite returns %d", astGetD( out, "FitsTol" ), astWrite( out, fs ) );
astClear( out, "Card" );
AstFrameSet *fs2 = astRead( out );
double worst = 0.0;
for( int i = 1; i <= 100; i++ ) {
   double x = i, value, x2;
   astTran1( fs, 1, &x, 1, &value );
   astTran1( fs2, 1, &value, 0, &x2 );
   if( fabs( x2 - x ) > worst ) worst = fabs( x2 - x );
}
printf( ", largest error %.2f pixels\n", worst );
```

```text
FitsTol 0.1, astWrite returns 1, largest error 0.30 pixels
```

## Cause

`FitLine` fits a straight line to 101 points along each pixel axis by least squares.
`FitOK` accepts the fit if the root mean square of the residuals is less than the tolerance.
For a quadratic that is 0.30 of the departure from the tangent at the ends of the axis.
The header uses only the slope of the fit, and passes through the true position at the reference pixel, so the constant term, which allows for a third of the departure, is lost.

## Impact

A header can be less accurate than a program that sets `FitsTol` has asked for.
If the `TabOK` attribute allows a `-TAB` table then the axis in the example is written as one, so this affects headers written with the default attributes.

## Possible fixes

- Compare the tolerance with the largest departure from the line that will be written.
  Some FrameSets that are accepted now would then be refused, or written with a non-linear algorithm, unless `FitsTol` is increased.
- Or change the documentation to describe what is done.

Issue #75 describes a similar fault in `astLinearApprox`.
