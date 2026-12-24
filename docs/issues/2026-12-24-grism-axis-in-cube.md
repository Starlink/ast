# A grism axis is not recognised when a FrameSet with other axes is written

**Status:** open
**Date:** 24 December 2026
**Affects:** `src/fitschan.c` (`SpectralAxes`, `ExtractGrismMap`).

## Summary

A spectrum with a grism axis (`-GRI` or `-GRA`) is written exactly.
If the FrameSet has any other axes, such as the celestial axes of a cube, the grism is not recognised.
The axis is then written as a straight line if it is close enough to one, and otherwise the FrameSet is not written.

## Reproducer

```text
CTYPE1  = 'WAVE-GRA'
CTYPE2  = 'RA---TAN'
CTYPE3  = 'DEC--TAN'
CUNIT1  = 'Angstrom'
CRPIX1  = 50.0
CRPIX2  = 50.0
CRPIX3  = 50.0
CRVAL1  = 5000.0
CRVAL2  = 150.0
CRVAL3  = 2.0
CDELT1  = 20.0
CDELT2  = -0.001
CDELT3  = 0.001
PV1_0   = 316000.0
PV1_1   = 1.0
PV1_2   = 27.0
```

With this header in the FitsChan `fc`:

```c
AstFrameSet *fs = astRead( fc );
AstFitsChan *out = astFitsChan( NULL, NULL, "Encoding=FITS-WCS" );
char *ctype;
for( int i = 1; i <= 3; i++ ) {
   char key[ 9 ];
   snprintf( key, sizeof( key ), "NAXIS%d", i );
   astSetFitsI( out, key, 100, " ", 0 );
}
printf( "astWrite returns %d", astWrite( out, fs ) );
astClear( out, "Card" );
astGetFitsS( out, "CTYPE1", &ctype );
printf( ", CTYPE1 is %s\n", ctype );
```

```text
astWrite returns 1, CTYPE1 is WAVE
```

This table gives the largest error on the spectral axis over its 100 pixels, for the header above and for the same axis on its own.

| `CDELT1` | Spectrum | Cube |
| --- | --- | --- |
| 2 Angstrom | below 1E-11 pixel | 0.025 pixel |
| 5 Angstrom | below 1E-11 pixel | 0.063 pixel |
| 10 Angstrom | below 1E-11 pixel | 0.13 pixel |
| 20 Angstrom | below 1E-11 pixel | 0.26 pixel |
| 50 Angstrom | below 1E-11 pixel | not written |

That a line 0.26 pixels out is accepted is a separate fault, described in `2026-12-24-fitstol-is-an-rms-limit.md`.

## Cause

`SpectralAxes` changes the spectral axis to wavelength in metres and simplifies the Mapping from pixels to all the axes.
`ExtractGrismMap` then looks for a GrismMap that is the last step on the spectral axis.
In a cube the GrismMap is inside a parallel CmpMap, beside the Mapping for the sky, and the conversion to metres is added after that.
`astSimplify` does not merge the two, so the last step is the conversion and the GrismMap is not found.

## Possible fix

Use `astMapSplit` to separate the spectral axis from the others before the Mapping is simplified.
For the header above, and for the same header with `AWAV-GRA` and `WAVE-GRI`, that gives a WinMap followed by a GrismMap, as it does for a spectrum on its own.
