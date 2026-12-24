# A GLS image away from the origin is not written with the FITS-AIPS or FITS-CLASS encoding

**Status:** open
**Date:** 24 December 2026
**Affects:** `src/fitschan.c` (`AIPSFromStore`, `CLASSFromStore`).

## Summary

`astWrite` writes the GLS projection in a FITS-AIPS or FITS-CLASS header only if the reference longitude and latitude are both zero.
AIPS and CLASS support any reference point, so an image that AST reads from one of their headers cannot be written in the same form.
Hardly any single spectrum with a GLS projection can be written as FITS-CLASS, because `CLASSFromStore` first moves the reference point to its only spatial pixel.
Nothing wrong is written: `astWrite` returns zero.

## Reproducer

```text
NAXIS   = 2
NAXIS1  = 100
NAXIS2  = 100
CTYPE1  = 'RA---GLS'
CTYPE2  = 'DEC--GLS'
CRPIX1  = 50.0
CRPIX2  = 50.0
CRVAL1  = 80.0
CRVAL2  = 5.0
CDELT1  = -0.01
CDELT2  = 0.01
EPOCH   = 2000.0
```

With this header in the FitsChan `fc`:

```c
const char *enc[] = { "FITS-AIPS", "FITS-AIPS++", "FITS-WCS" };
AstFrameSet *fs = astRead( fc );
for( int i = 0; i < 3; i++ ) {
   AstFitsChan *out = astFitsChan( NULL, NULL, "Encoding=%s", enc[ i ] );
   printf( "%s: %d\n", enc[ i ], astWrite( out, fs ) );
}
```

```text
FITS-AIPS: 0
FITS-AIPS++: 1
FITS-WCS: 1
```

## Cause

Both functions change the code SFL to GLS, but only accept it if `CRVAL` is zero on both axes, since the two projections are otherwise different.
`AIPSFromStore` also refuses any projection parameters, and an image read from a GLS header has the parameters PVi_0 to PVi_2 of the longitude axis if the reference latitude is not zero.

## Possible fix

`AIPSPPFromStore` calls `IsGLS` to find whether an SFL projection with those parameters is the AIPS projection, and writes GLS without them if it is.
The other two functions could do the same before they check the reference point.
An SFL projection for which `IsGLS` is false must still be refused, unless its reference point is at the origin.
`CLASSFromStore` can also accept any SFL projection if there is a single spatial pixel, which is then the reference pixel, so the projection has no effect.
With these changes the positions read back from both encodings agree with the original to 1E-10 arcsec, for several reference points.
`2026-12-01-gls-reference-latitude.md` describes the difference between the two projections.
