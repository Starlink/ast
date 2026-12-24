# FITS-PC and FITS-IRAF write a grism spectrum without its parameters

**Status:** open
**Date:** 24 December 2026
**Affects:** `src/fitschan.c` (`PCFromStore`, `IRAFFromStore`).

## Summary

A spectrum with a grism axis (`-GRI` or `-GRA`) and no other axes is written with the FITS-PC and FITS-IRAF encodings as if it had been written completely.
The `PVi_m` cards that describe the grism are left out, and `astRead` rejects the header.

The grism algorithm comes from FITS-WCS paper III (2006) and is not part of either older convention, so the right behaviour is not to write the FrameSet.
IRAF treats an axis type that it does not know as linear, so it would read such a header and give wrong wavelengths without a warning.

## Reproducer

```text
CTYPE1  = 'WAVE-GRA'
CUNIT1  = 'Angstrom'
CRPIX1  = 50.0
CRVAL1  = 5000.0
CDELT1  = 2.0
PV1_0   = 316000.0
PV1_1   = 1.0
PV1_2   = 27.0
```

With this header in the FitsChan `fc`:

```c
const char *encoding[] = { "FITS-WCS", "FITS-PC", "FITS-IRAF", "FITS-AIPS" };
AstFrameSet *fs = astRead( fc );
for( int i = 0; i < 4; i++ ) {
   AstFitsChan *out = astFitsChan( NULL, NULL, "Encoding=%s", encoding[ i ] );
   astSetFitsI( out, "NAXIS1", 100, " ", 0 );
   int n = astWrite( out, fs );
   printf( "%-9s astWrite returns %d", encoding[ i ], n );
   if( n ) {
      astClear( out, "Card" );
      AstFrameSet *fs2 = astRead( out );
      printf( ", the header %s", fs2 ? "can be read" : "cannot be read" );
      if( !astOK ) astClearStatus;
   }
   printf( "\n" );
}
```

```text
FITS-WCS  astWrite returns 1, the header can be read
FITS-PC   astWrite returns 1, the header cannot be read
FITS-IRAF astWrite returns 1, the header cannot be read
FITS-AIPS astWrite returns 0
```

The error is "Cannot implement spectral algorithm code '-GRA' specified in FITS-WCS keyword 'CTYPE1'".

## Cause

Both functions check that the projection parameters can be represented only if there are celestial axes.
Without celestial axes the parameters are ignored.

## Possible fix

Return zero from both functions if there are projection parameters on any axis that cannot be represented, whether or not there are celestial axes.
