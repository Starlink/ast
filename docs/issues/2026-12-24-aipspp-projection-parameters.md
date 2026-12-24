# Projection parameters in a FITS-AIPS++ header are ignored

**Status:** open
**Date:** 24 December 2026
**Affects:** `src/fitschan.c` (`SpecTrans`).

## Summary

`astWrite` stores the parameters of a projection as `PROJPn` keywords if `Encoding` is `FITS-AIPS++`, as AIPS++ does.
`astRead` ignores them in a header with that encoding, so the default values are used instead.
If the parameters have no usable defaults, as in a conic projection, the header cannot be read.
The positions are wrong by degrees for some projections, and no warning is given.

## Reproducer

```text
CTYPE1  = 'RA---CEA'
CTYPE2  = 'DEC--CEA'
CRPIX1  = 50.5
CRPIX2  = 50.5
CRVAL1  = 80.0
CRVAL2  = 35.0
CDELT1  = -0.2
CDELT2  = 0.2
PV2_1   = 0.5
RADESYS = 'FK5'
EQUINOX = 2000.0
```

With this header in the FitsChan `fc`:

```c
const double r2d = 57.29577951308232;
AstFitsChan *out = astFitsChan( NULL, NULL, "Encoding=FITS-AIPS++" );
AstFrameSet *fs = astRead( fc );
double x = 100.0, y = 70.0, lon, lat;
char card[ 81 ];
astTran2( fs, 1, &x, &y, 1, &lon, &lat );
printf( "original:  %.6f %.6f\n", lon*r2d, lat*r2d );
astWrite( out, fs );
astClear( out, "Card" );
if( astFindFits( out, "PROJP%d", card, 0 ) ) printf( "%.30s\n", card );
astClear( out, "Card" );
fs = astRead( out );
astTran2( fs, 1, &x, &y, 1, &lon, &lat );
printf( "read back: %.6f %.6f\n", lon*r2d, lat*r2d );
```

```text
original:  67.683098 36.340813
PROJP1  =                  0.5
read back: 67.378633 38.278384
```

## Cause

`SpecTrans` converts each `PROJPn` keyword to `PVi_n`, but only if the encoding is FITS-PC or FITS-IRAF.

## Possible fix

Include `FITSAIPSPP_ENCODING` in that test.
The code that decides between `PROJPn` and `PVi_n` values, for headers that have both, is also used for the other two encodings, so it needs no change.
AIPS++ headers are only likely to be read as old data, but the keyword is one that AIPS++ wrote.
