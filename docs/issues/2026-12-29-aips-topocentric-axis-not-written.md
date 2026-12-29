# A spectral axis with a topocentric standard of rest is not written as FITS-AIPS

**Status:** open
**Date:** 29 December 2026
**Affects:** `src/fitschan.c` (`AIPSSpectral`), for headers written with the FITS-AIPS and FITS-AIPS++ encodings.

## Summary

`astRead` understands every standard of rest that the AIPS keyword `VELREF` can give.
`astWrite` can only write four of them, and returns zero for a FrameSet that has any of the others.
The most important is the topocentric one, which is part of the AIPS conventions: the example header in appendix B.1 of AIPS Memo 117 has the comment `256 RADIO, 1 LSR 2 HEL 3 OBS` on its `VELREF` card.
Nothing wrong is written.

## Reproducer

```text
CTYPE1  = 'FREQ'
CUNIT1  = 'Hz'
CRPIX1  = 1.0
CRVAL1  = 1.42E9
CDELT1  = 1.0E4
RESTFRQ = 1.420405752E9
SPECSYS = 'TOPOCENT'
```

With this header in the FitsChan `fc`:

```c
const char *rest[] = { "LSRK", "LSRD", "Barycentric", "Geocentric",
                       "Topocentric", "Galactic", "Local_group", "Source" };
AstFrameSet *fs = astRead( fc );
for( int i = 0; i < 8; i++ ) {
   AstFitsChan *aips = astFitsChan( NULL, NULL, "Encoding=FITS-AIPS" );
   AstFitsChan *aipspp = astFitsChan( NULL, NULL, "Encoding=FITS-AIPS++" );
   astSetFitsI( aips, "NAXIS1", 100, " ", 0 );
   astSetFitsI( aipspp, "NAXIS1", 100, " ", 0 );
   astSetC( fs, "StdOfRest", rest[ i ] );
   printf( "%-12s FITS-AIPS %d, FITS-AIPS++ %d\n", rest[ i ], astWrite( aips, fs ),
           astWrite( aipspp, fs ) );
}
```

```text
LSRK         FITS-AIPS 1, FITS-AIPS++ 1
LSRD         FITS-AIPS 1, FITS-AIPS++ 1
Barycentric  FITS-AIPS 1, FITS-AIPS++ 1
Geocentric   FITS-AIPS 1, FITS-AIPS++ 1
Topocentric  FITS-AIPS 0, FITS-AIPS++ 0
Galactic     FITS-AIPS 0, FITS-AIPS++ 0
Local_group  FITS-AIPS 0, FITS-AIPS++ 0
Source       FITS-AIPS 0, FITS-AIPS++ 0
```

## Cause

`AIPSSpectral` has the codes for `LSRK`, `BARYCENT`, `LSRD` and `GEOCENTR` only.

## Possible fix

Write `TOPOCENT` as `-OBS` with 3 added to `VELREF`, which `IsAIPSSpectral` already reads.
AIPS++ also has codes for the source (6) and the centre of the Galaxy (7).
For the source, the header would have to give its velocity as well.
There is no code for the Local Group.
