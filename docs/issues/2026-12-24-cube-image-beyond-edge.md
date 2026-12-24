# A cube-face image that crosses the end of the cube cannot be written after its coordinate system is changed

**Status:** open
**Date:** 24 December 2026
**Affects:** `src/fitschan.c` (`MakeIntWorld`, `FitLine`, `CrossOK`).

## Summary

The TSC, CSC and QSC projections lay four faces of a cube in a line, at native longitudes from -45 to 315 degrees.
An image that extends more than 45 degrees to the left of its reference point goes beyond the end of the line.
Such an image can be read and transformed correctly, but `astWrite` refuses to write it as FITS-WCS if its coordinate system has been changed.
No wrong header is written.

An unrotated image was already refused before `CrossOK` was added.
One at an angle to the pixel axes was written then, but is now refused if one of its corners is beyond the end of the line.

## Reproducer

```text
CTYPE1  = 'RA---TSC'
CTYPE2  = 'DEC--TSC'
CRPIX1  = 50.5
CRPIX2  = 50.5
CRVAL1  = 120.0
CRVAL2  = 30.0
CDELT1  = -1.2
CDELT2  = 1.2
RADESYS = 'ICRS'
```

With this header in the FitsChan `fc`:

```c
const char *system[] = { "ICRS", "ECLIPTIC" };
AstFrameSet *fs = astRead( fc );
for( int i = 0; i < 2; i++ ) {
   AstFitsChan *out = astFitsChan( NULL, NULL, "Encoding=FITS-WCS" );
   astSetC( fs, "System", system[ i ] );
   astSetFitsI( out, "NAXIS1", 100, " ", 0 );
   astSetFitsI( out, "NAXIS2", 100, " ", 0 );
   printf( "%s: astWrite returns %d\n", system[ i ], astWrite( out, fs ) );
}
```

```text
ICRS: astWrite returns 1
ECLIPTIC: astWrite returns 0
```

With the reference point at the centre of the image, an unrotated image is refused if it is more than 90 degrees across, and one that is rotated by 45 degrees if it is more than about 64 degrees across.

## Cause

A position beyond the left end of the line is taken to be at the other end, so it has the same celestial coordinates as a position 360 degrees to the right.
To find the matrix for the header, the writer projects the celestial coordinates back on to the plane and checks that the result is a linear function of the pixel position.
The position comes back 360 degrees from where it started, so the check fails.

This does not happen in the original coordinate system, because the projection and its inverse are next to each other in the Mapping and `astSimplify` removes them both.
A conversion between coordinate systems is a SlaMap, which cannot be merged with the rotations on either side of it, so the two projections are kept apart.

## Possible fix

Ignore a position if the linear function gives the same celestial coordinates as the Mapping does, although it gives a different position in the plane.
It is not enough to ignore every position that the inverse transformation does not give back.
A distorted Mapping with an inaccurate inverse has many of those, and a trial of that rule wrote wrong headers for some Mappings that are now correctly refused.
These three conditions together should be safe, where `p` is the pixel position, `w` is the output of the Mapping, and `v` is the output of the linear function:

- The inverse transformation of `w` gives a pixel position `q` that is not `p`.
- The Mapping transforms `q` into `w`, so the inverse is accurate there.
- The inverse transformation of `v` also gives `q`.

`FitLine` would need the same change for an unrotated image.
