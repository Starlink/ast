# FITS-AIPS writes the rotation of linear axes in a way that nothing can read

**Status:** open
**Date:** 24 December 2026
**Affects:** `src/fitschan.c` (`AIPSFromStore`, `AIPSPPFromStore`).

## Summary

If a FrameSet has no celestial axes, a rotation of its first two non-spectral axes is written with the FITS-AIPS and FITS-AIPS++ encodings as a `CROTAi` card on the first of them.
AIPS does not use such a card and neither does AST, so the rotation is lost when the header is read.

The card is not part of the AIPS conventions, so the rotation should not be written that way.

## Evidence

- "A User's Guide for the Flexible Image Transport System" (NASA, 1997, section 4) says that "AIPS uses the CROTA2 keyword to represent the angle, in decimal degrees, of the declination or latitude axis" and that "AIPS does not use the CROTA1 keyword".
- The description of `crota` in WCSLIB (`wcs.h`) says that in the AIPS convention `CROTAi` may only be associated with the latitude axis of a pair of celestial axes, and that any other `CROTAi` is ignored.
- Note 6 in the prologue of `AIPSFromStore` says that any rotation must be restricted to the celestial plane, as does the documentation of the encoding for a FrameSet with more than two axes.

## Reproducer

```text
CTYPE1  = 'PIXEL'
CTYPE2  = 'PIXEL'
CRPIX1  = 0.0
CRPIX2  = 0.0
CRVAL1  = 0.0
CRVAL2  = 0.0
CD1_1   = 0.8660254
CD1_2   = -0.5
CD2_1   = 0.5
CD2_2   = 0.8660254
```

With this header, a rotation by 30 degrees, in the FitsChan `fc`:

```c
const char *encoding[] = { "FITS-WCS", "FITS-AIPS", "FITS-AIPS++" };
AstFrameSet *fs = astRead( fc );
for( int i = 0; i < 3; i++ ) {
   AstFitsChan *out = astFitsChan( NULL, NULL, "Encoding=%s", encoding[ i ] );
   double x = 100.0, y = 100.0, a, b, x2, y2, crota = 0.0;
   astSetFitsI( out, "NAXIS1", 100, " ", 0 );
   astSetFitsI( out, "NAXIS2", 100, " ", 0 );
   astWrite( out, fs );
   astClear( out, "Card" );
   astGetFitsF( out, "CROTA1", &crota );
   astClear( out, "Card" );
   AstFrameSet *fs2 = astRead( out );
   astTran2( fs, 1, &x, &y, 1, &a, &b );
   astTran2( fs2, 1, &a, &b, 0, &x2, &y2 );
   printf( "%-11s CROTA1 = %.0f, %.0f pixels out\n", encoding[ i ], crota,
           hypot( x2 - x, y2 - y ) );
}
```

```text
FITS-WCS    CROTA1 = 0, 0 pixels out
FITS-AIPS   CROTA1 = 150, 137 pixels out
FITS-AIPS++ CROTA1 = 150, 137 pixels out
```

The rotation of a pair of celestial axes is written as `CROTA2` and is read back correctly.

## Cause

When there are no celestial axes, both functions choose the first two non-spectral axes as the plane of the rotation and store the angle on the first of them.
The reader looks for `CROTAi` only if there are both a longitude and a latitude axis.

## Possible fixes

- For FITS-AIPS, write nothing (so that `astWrite` returns zero) if the axes are rotated and are not celestial.
- For FITS-AIPS++, use `CDi_j` cards, as its documentation says is done whenever `CROTAi` and `CDELTi` cannot be used.
