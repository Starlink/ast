# The units given by CUNIT are ignored on celestial axes that use a table

**Status:** open
**Date:** 29 December 2026
**Affects:** `src/fitschan.c` (`WcsCelestial`), for celestial axes with the `-TAB` algorithm.

## Summary

`astRead` takes the celestial coordinates in the table of a `-TAB` axis to be in degrees whatever `CUNITi` says, with no warning.
For celestial axes with a projection, any unit of angle is accepted and the values are converted.

Section 8.2 of the FITS Standard (version 4.0) says that celestial coordinates must be in degrees, so a header with another unit does not conform to it.

## Reproducer

```c
const double lon[] = { 0.10, 0.11, 0.13, 0.16, 0.20 };
const double lat[] = { 0.30, 0.31, 0.33, 0.36, 0.40 };
const char *unit[] = { "deg", "arcsec" };
AstMapping *map = (AstMapping *) astCmpMap( astLutMap( 5, lon, 1.0, 1.0, " " ),
                                            astLutMap( 5, lat, 1.0, 1.0, " " ), 0, " " );
AstFrameSet *fs = astFrameSet( astFrame( 2, "Domain=GRID" ), " " );
astAddFrame( fs, AST__BASE, map, astSkyFrame( " " ) );
AstFitsChan *fc = astFitsChan( NULL, NULL, "Encoding=FITS-WCS,TabOK=1" );
for( int i = 0; i < 2; i++ ) {
   double x = 2.0, y = 2.0, a, b;
   astClear( fc, "Card" );
   astSetFitsI( fc, "NAXIS1", 5, " ", 1 );
   astSetFitsI( fc, "NAXIS2", 5, " ", 1 );
   astWrite( fc, fs );
   astSetFitsS( fc, "CUNIT1", unit[ i ], " ", 1 );
   astSetFitsS( fc, "CUNIT2", unit[ i ], " ", 1 );
   astClear( fc, "Card" );
   AstFrameSet *fs2 = astRead( fc );
   astTran2( fs2, 1, &x, &y, 1, &a, &b );
   printf( "CUNIT %s: %.4f %.4f degrees\n", unit[ i ], a*AST__DR2D, b*AST__DR2D );
}
```

```text
CUNIT deg: 6.3025 17.7617 degrees
CUNIT arcsec: 6.3025 17.7617 degrees
```

The second line should be 3600 times smaller.

## Cause

`CelestialUnits` converts the values in the FitsStore to degrees, but the coordinates of a `-TAB` axis are in a table that is read separately.
`WcsCelestial` scales the values from the table by `AST__DD2R`.

## Possible fix

Include the factor for the unit when `WcsCelestial` scales the values that come from the table.
`testtabunits` in `ast_tester/testfitschan.c` records what is done now, and would have to be changed.
`docs/reports/wcslib-validation-9.7.0.md` lists this as the only difference from WCSLIB that is not deliberate.
