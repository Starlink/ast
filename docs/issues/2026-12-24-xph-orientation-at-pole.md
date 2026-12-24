# An XPH image centred on a celestial pole can be written with the wrong orientation

**Status:** open
**Date:** 24 December 2026
**Affects:** `src/fitschan.c` (`SkyPole`).

## Summary

An image in the XPH projection (the "butterfly" form of HEALPix) has its reference point at a native pole.
If that point is also a celestial pole, `astWrite` works out the wrong value for `LONPOLE`.
The header that it writes describes an image that has been turned through some angle, or the FrameSet is not written at all.
There is no error or warning.

## Reproducer

```text
CTYPE1  = 'RA---XPH'
CTYPE2  = 'DEC--XPH'
CRPIX1  = 500.5
CRPIX2  = 500.5
CRVAL1  = 120.0
CRVAL2  = 90.0
CDELT1  = -0.18
CDELT2  = 0.18
LONPOLE = 90.0
```

With this header in the FitsChan `fc`:

```c
AstFrameSet *fs = astRead( fc );
AstFitsChan *out = astFitsChan( NULL, NULL, "Encoding=FITS-WCS" );
double x = 700.0, y = 600.0, ra, dec, x2, y2, crval = 0.0;
astSetFitsI( out, "NAXIS1", 1000, " ", 0 );
astSetFitsI( out, "NAXIS2", 1000, " ", 0 );
astWrite( out, fs );
astClear( out, "Card" );
astGetFitsF( out, "CRVAL1", &crval );
astClear( out, "Card" );
printf( "CRVAL1 = %.1f, LONPOLE %s\n", crval,
        astTestFits( out, "LONPOLE", NULL ) ? "given" : "not given" );
astClear( out, "Card" );
AstFrameSet *fs2 = astRead( out );
astTran2( fs, 1, &x, &y, 1, &ra, &dec );
astTran2( fs2, 1, &ra, &dec, 0, &x2, &y2 );
printf( "%.0f pixels out\n", hypot( x2 - x, y2 - y ) );
```

```text
CRVAL1 = 90.0, LONPOLE not given
223 pixels out
```

WCSLIB agrees with the way in which AST reads the original headers, to better than 1E-11 of a pixel, and confirms that the headers written by AST are wrong.
These results are for square images of 1000 by 1000 pixels with `CRVAL1 = 120`.

| `CRVAL2` | `LONPOLE` | 1, 60 and 120 degrees across | 180, 270 and 360 degrees across |
| --- | --- | --- | --- |
| 90 | not given (0) | correct | correct |
| 90 | 30, 45 or 90 | not written | wrong by hundreds of pixels |
| 90 | 180 | not written | correct |
| -90 | not given (180) | not written | correct |
| -90 | 30 or 90 | not written | wrong by hundreds of pixels |
| -90 | 0 | correct | correct |

Without a `LONPOLE` card, an image whose reference point is 0.1 degrees from the pole is written correctly.

## Cause

`LONPOLE` is the native longitude of the celestial pole, and `SkyPole` finds it by transforming the celestial pole into native coordinates.
If the celestial pole is at a native pole its native longitude is undefined, and the value that comes back has nothing to do with the orientation of the image.

The other projections with their reference point at a native pole are zenithal.
`SkyPole` leaves `LONPOLE` at its default for those, because any rotation can be put into the `PCi_j` matrix.
That cannot be done for XPH, which only looks the same after a rotation by a multiple of 90 degrees.
The images in the table that are written correctly in spite of the fault are those for which the error in the orientation is such a multiple.

## Possible fix

If the reference point is at both a native and a celestial pole, transform a different point, such as the one on the celestial equator with the same celestial longitude as `CRVAL1`.
If `phi` is its native longitude, then `LONPOLE` is `phi - 180` degrees at the north celestial pole and `phi` at the south celestial pole.
The change to `CanMerge` described in `2026-12-24-explicit-lonpole-stops-cancelling.md` is needed as well.
Without it, an image at the south celestial pole that has a `LONPOLE` card of 0 or 180 is refused.
With both changes every image in the table is written correctly, and all of the existing tests still pass.
