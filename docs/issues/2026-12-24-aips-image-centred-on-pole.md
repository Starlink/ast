# AIPS images centred exactly on the north celestial pole may be read upside down

**Status:** open, needs a decision
**Date:** 24 December 2026
**Affects:** `src/fitschan.c` (`SpecTrans`, `WcsNatPole`, `SkyPole`).

## Summary

If `CRVAL2` of an image with a zenithal projection (TAN, SIN, ARC, STG or NCP) approaches 90 degrees, the longitude of each pixel approaches a limit.
If it is exactly 90 degrees, the longitudes jump by 180 degrees.
This is right for a FITS-WCS header, but probably not for an AIPS header.
wcslib does the same as AST.

## Reproducer

```text
NAXIS   = 2
NAXIS1  = 100
NAXIS2  = 100
CTYPE1  = 'RA---TAN'
CTYPE2  = 'DEC--TAN'
CRPIX1  = 50.0
CRPIX2  = 50.0
CRVAL1  = 30.0
CDELT1  = -0.1
CDELT2  = 0.1
CROTA2  = 0.0
EPOCH   = 2000.0
```

With this header in the FitsChan `fc`:

```c
const double r2d = 57.29577951308232, crval2[] = { 89.0, 89.999, 90.0 };
double x = 50.0, y = 90.0, pos[ 2 ];
for( int i = 0; i < 3; i++ ) {
   AstFitsChan *in = astCopy( fc );
   astSetFitsF( in, "CRVAL2", crval2[ i ], " ", 0 );
   astClear( in, "Card" );
   printf( "%s, CRVAL2 = %g: ", astGetC( in, "Encoding" ), crval2[ i ] );
   AstFrameSet *fs = astRead( in );
   astTran2( fs, 1, &x, &y, 1, pos, pos + 1 );
   astNorm( fs, pos );
   printf( "RA %.2f, Dec %.2f\n", pos[ 0 ]*r2d, pos[ 1 ]*r2d );
}
```

```text
FITS-AIPS, CRVAL2 = 89: RA 210.00, Dec 87.01
FITS-AIPS, CRVAL2 = 89.999: RA 210.00, Dec 86.01
FITS-AIPS, CRVAL2 = 90: RA 30.00, Dec 86.01
```

## Cause

The position of the reference point does not define the orientation of an image that is centred on a pole.
FITS-WCS defines it using `LONPOLE`, with a default of zero if `CRVAL2` is 90 degrees, and 180 degrees for any smaller value.
The AIPS conventions have no such keyword.
The usual formula for the tangent plane, `RA = CRVAL1 + atan2( L, cos(CRVAL2) - M sin(CRVAL2) )` where (L,M) is the offset from the reference pixel, has no discontinuity.
It gives a longitude of 210 degrees in the last case, which needs a `LONPOLE` of 180 degrees.
The formulae for the other projections are similar.

What AIPS itself does at the pole has not been checked, since its memos on these projections could not be found.
The same question applies to FITS-CLASS and FITS-IRAF headers.

AST uses the same rule to read and to write these encodings, so an image that it writes is read back correctly.
AIPS or CLASS may however show the image rotated by 180 degrees.

## Possible fix

`SpecTrans` could set `LONPOLE` to 180 degrees for a FITS-AIPS header in which `CRVAL2` is 90 degrees, as it now does for the GLS projection, and the functions that write headers would have to follow the same rule.
This would differ from wcslib, so what AIPS does should be confirmed first.
