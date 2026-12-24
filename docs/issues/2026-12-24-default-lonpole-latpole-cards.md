# An image with LONPOLE or LATPOLE cards is not written as FITS-IRAF or FITS-AIPS

**Status:** open
**Date:** 24 December 2026
**Affects:** `src/fitschan.c` (`SkyPole`, `IRAFFromStore`, `AIPSFromStore`, `CLASSFromStore`).

## Summary

`astWrite` does not use the FITS-IRAF or FITS-AIPS encoding for an image that was read from a header with a `LONPOLE` or `LATPOLE` card, even if the card has no effect.
Many headers are like this, since astropy always writes both cards.
A `LATPOLE` card also prevents a cube from being written as FITS-CLASS.
Nothing wrong is written: `astWrite` returns zero.

## Reproducer

```text
NAXIS   = 2
NAXIS1  = 100
NAXIS2  = 100
CTYPE1  = 'RA---TAN'
CTYPE2  = 'DEC--TAN'
CRPIX1  = 50.0
CRPIX2  = 50.0
CRVAL1  = 80.0
CRVAL2  = 5.0
CDELT1  = -0.01
CDELT2  = 0.01
RADESYS = 'FK5'
EQUINOX = 2000.0
```

With this header in the FitsChan `fc`:

```c
const char *card[] = { " ", "LONPOLE = 180.0", "LATPOLE = 5.0" };
for( int i = 0; i < 3; i++ ) {
   AstFitsChan *in = astCopy( fc );
   if( i > 0 ) astPutFits( in, card[ i ], 0 );
   astClear( in, "Card" );
   AstFrameSet *fs = astRead( in );
   AstFitsChan *iraf = astFitsChan( NULL, NULL, "Encoding=FITS-IRAF" );
   AstFitsChan *aips = astFitsChan( NULL, NULL, "Encoding=FITS-AIPS" );
   printf( "%-15s FITS-IRAF %d, FITS-AIPS %d\n", card[ i ], astWrite( iraf, fs ),
           astWrite( aips, fs ) );
}
```

```text
                FITS-IRAF 1, FITS-AIPS 1
LONPOLE = 180.0 FITS-IRAF 0, FITS-AIPS 0
LATPOLE = 5.0   FITS-IRAF 0, FITS-AIPS 0
```

The three headers describe the same image: 180 degrees is the default `LONPOLE` for this projection, and `LATPOLE` is not used by a zenithal projection.

## Cause

If a WcsMap with a zenithal projection has values for `LONPOLE` and `LATPOLE`, `SkyPole` copies them to the FitsStore as they are.
The FITS-IRAF, FITS-AIPS and FITS-CLASS conventions have neither keyword, so the functions that write them refuse any value (`CLASSFromStore` allows a `LONPOLE` of 180 degrees).

## Possible fix

The three functions could ask whether the values differ from the defaults, or have no effect, before refusing them.
`SkyPole` should not simply leave them out, because the cards of a FITS-WCS header are usually preserved when it is read and written again.
