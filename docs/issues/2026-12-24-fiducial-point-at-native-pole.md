# A fiducial point at a native pole is not treated as FITS-WCS paper II requires

**Status:** the first two faults were fixed on 28 December 2026; the third is open. See [Resolution](#resolution).
**Date:** 24 December 2026
**Affects:** `src/fitschan.c` (`WcsNatPole`, `SkyPole`, `SpecTrans`, `IsGLS`), `src/sphmap.c` (`MapMerge`).

## Summary

If `PVi_0` is 1, `PVi_1` and `PVi_2` give the native coordinates of the fiducial point, whose celestial coordinates are the `CRVAL` values.
`WcsNatPole` has special code for a native latitude of +90 or -90 degrees.
There are three faults, all of which only affect unusual headers:

1. At -90 degrees the longitudes are 180 degrees from those of wcslib if `CRVAL2` is exactly +90 or -90.
2. The special code is used for any native latitude within 1.9 arc-seconds of a pole, and the position given by the header is then wrong by up to that amount.
3. An image with an SFL projection and its fiducial point at the south poles of both systems is not written if `CRVAL1` is exactly 180 degrees.

## Reproducer

This header has its fiducial point at the native south pole, which is also the celestial south pole.

```text
CTYPE1  = 'RA---SFL'
CTYPE2  = 'DEC--SFL'
CRPIX1  = 50.0
CRPIX2  = 40.0
CRVAL2  = -90.0
CDELT1  = -0.25
CDELT2  = 0.25
PV1_0   = 1.0
PV1_1   = 0.0
PV1_2   = -90.0
RADESYS = 'ICRS'
```

With this header in the FitsChan `fc`:

```c
const double r2d = 57.29577951308232, crval1[] = { 80.0, 180.0 };
double x = 47.0, y = 72.0, lon, lat;
AstFitsChan *in, *out;
for( int i = 0; i < 2; i++ ) {
   in = astCopy( fc );
   out = astFitsChan( NULL, NULL, "Encoding=FITS-WCS" );
   astSetFitsF( in, "CRVAL1", crval1[ i ], " ", 0 );
   astClear( in, "Card" );
   AstFrameSet *fs = astRead( in );
   astTran2( fs, 1, &x, &y, 1, &lon, &lat );
   astSetFitsI( out, "NAXIS1", 100, " ", 0 );
   astSetFitsI( out, "NAXIS2", 80, " ", 0 );
   printf( "CRVAL1 %g: %.2f %.2f, astWrite returns %d\n", crval1[ i ],
           lon*r2d, lat*r2d, astWrite( out, fs ) );
}
```

```text
CRVAL1 80: 85.39 -82.00, astWrite returns 1
CRVAL1 180: 185.39 -82.00, astWrite returns 0
```

wcslib 8.6 gives longitudes of 265.39 and 5.39 degrees for these images.
If `CRVAL2` is changed to -89.99, it gives 85.38 and 185.38 degrees, which agree with AST.

## Cause

1. The fiducial point and the native north pole are at opposite points on the sky, so `WcsNatPole` adds 180 degrees to `CRVAL1` to get the longitude of the native pole.
   But if the fiducial point is at a celestial pole, note 1 in section 2.4 of paper II "forces us to define" the longitude of the native pole to be `CRVAL1`, and wcslib does so.
2. The test is `astEQUAL( sin_theta0, 1.0 )`, and the sine changes very slowly near a pole.
   A smaller tolerance would not help by itself, since the general formulae are inaccurate close to a pole.
3. To write a header, the projection and rotation in the Mapping must cancel with their inverses.
   A rotation by exactly 180 degrees about the polar axis is a diagonal MatrixMap between two SphMaps, which `astSimplify` tries to replace with a shift in longitude.
   `MapMerge` in `sphmap.c` only does so if the two SphMaps then have the same `PolarLong` value, but it compares the values as numbers, so 360 degrees is not equal to zero.
   The projection does not cancel, and most of the pixels in a row close to the pole are outside the map, so the row cannot be seen to be linear.
   Comparing the values as angles is not enough, because it leaves a shift of 360 degrees between the projection and its inverse, and that also stops them from cancelling.

## Suggested resolution

For the first fault, do not add 180 degrees in `WcsNatPole` if `cos( delta0 )` is zero.
`SkyPole` must then add 180 degrees to LONPOLE in the same case.
For an AIPS GLS header with a reference latitude of -90, `SpecTrans` must set LONPOLE to 180, as it already does at +90, and `IsGLS` must expect that value.
A GLS header is read with the positions that AIPS intended without this change, but the FITS-WCS header that AST writes for it is read differently by wcslib.

The other two are not likely to matter.

## Resolution

The first fault was fixed on 28 December 2026 in the way suggested above.
`FiducialAtPole` in `src/fitschan.c` tests for the case, and is used by `WcsNatPole`, `SkyPole`, `SpecTrans` and `IsGLS`.
`wcsconv/inputs/fiducial-southpole.head` is the header above, with `CRVAL1 = 80`, and agrees with wcslib.

An AIPS GLS header with a reference latitude of -90 degrees is still read with the positions that AIPS intended.
The FITS-WCS header that AST writes for it now has `LONPOLE = 180`, so wcslib agrees about that header.

The second fault was fixed on the same day.
`FiducialAtNativePole` now decides whether the fiducial point is at a native pole from the cosine of its latitude, so only a rounding error is allowed.
The general formulae in `WcsNatPole` were replaced with equivalent ones that do not lose accuracy close to a pole.
They agree with values calculated to 60 digits to better than 1E-12 radians, for fiducial points that are between 1E-8 and 3E-4 degrees from a pole.
`wcsconv/inputs/fiducial-nearpole.head` is an example, and agrees with wcslib.

The third fault is still open.
It needs a change to how `astSimplify` merges a rotation with two SphMaps, which would affect much more than FITS headers.
It now occurs for a header with `LONPOLE = 180` rather than for one with the default value.
