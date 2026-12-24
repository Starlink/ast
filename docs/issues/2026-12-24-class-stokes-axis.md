# A FITS-CLASS header with a fourth axis cannot be written

**Status:** open
**Date:** 24 December 2026
**Affects:** `src/fitschan.c` (`AddEncodingFrame`, `MakeIntWorld`, `CLASSFromStore`).

## Summary

The spectra written by CLASS have four axes, the last being `STOKES`: see the example in the section "Spectra" of the CLASS manual.
AST can read such a header, but cannot write the FrameSet with the FITS-CLASS encoding.
The documentation of the `Encoding` attribute says that the current Frame must have at least three axes, so more than three should be possible.
Nothing wrong is written: `astWrite` returns zero.

## Reproducer

```text
NAXIS   = 4
NAXIS1  = 921
NAXIS2  = 1
NAXIS3  = 1
NAXIS4  = 1
CTYPE1  = 'FREQ'
CRVAL1  = 0.0
CDELT1  = 39062.5
CRPIX1  = 578.812988281
CTYPE2  = 'RA---GLS'
CRVAL2  = 315.384333333
CDELT2  = 0.00835555750817
CRPIX2  = 0.0
CTYPE3  = 'DEC--GLS'
CRVAL3  = 68.174875
CDELT3  = 0.00505729609368
CRPIX3  = 0.0
CTYPE4  = 'STOKES'
CRVAL4  = 1.0
CDELT4  = 1.0
CRPIX4  = 0.0
RADESYS = 'FK5'
EQUINOX = 2000.0
RESTFREQ= 110201354300.0
VELO-LSR= 2500.0
SPECSYS = 'LSRK'
DELTAV  = -106.265872717
DATE-OBS= '2009-09-07T18:47:46.352'
```

With this header in the FitsChan `fc`:

```c
printf( "Encoding %s, ", astGetC( fc, "Encoding" ) );
AstFrameSet *fs = astRead( fc );
printf( "%d axes\n", astGetI( fs, "Nout" ) );
astSet( fc, "Encoding=FITS-CLASS" );
printf( "astWrite returns %d\n", astWrite( fc, fs ) );
```

```text
Encoding FITS-CLASS, 4 axes
astWrite returns 0
```

It returns 1 if the cards for the fourth axis are removed and `NAXIS` is 3.

## Cause

`AddEncodingFrame` changes the current Frame to one that CLASS supports, with a spectral axis in the rest frame of the source and a pair of celestial axes.
Any other axes are left out.
There are then four pixel axes but only three WCS axes, and `MakeIntWorld` does not accept more pixel axes than WCS axes.
`CLASSFromStore` has code to ignore any WCS axes after the third, but is not reached.

## Possible fix

`AddEncodingFrame` could keep the other axes, after the three that CLASS needs, and `CLASSFromStore` could write their keywords.
If they are not written, the header should not still say that there are four axes.
