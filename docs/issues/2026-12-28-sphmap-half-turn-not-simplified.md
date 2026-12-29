# A half turn between two SphMaps is not always simplified

**Status:** fixed on 28 December 2026. See [Resolution](#resolution).
**Date:** 28 December 2026
**Affects:** `src/sphmap.c` (`MapMerge`), and through it `astWrite` for one kind of FITS-WCS header.

## Summary

An inverted SphMap, a MatrixMap that rotates by 180 degrees about the polar axis, and another SphMap are together equivalent to a shift in longitude.
`astSimplify` makes that replacement only if the `PolarLong` values of the SphMaps match, but it adds 180 degrees to the first value and then compares the two as numbers.
It therefore finds that 0 matches 180, but not that 180 matches 0.

The simplified and unsimplified Mappings give the same positions, so this does no harm by itself.
It matters when something relies on the simplification, and `astWrite` does.

This fault was first described in `2026-12-24-fiducial-point-at-native-pole.md`.

## Reproducer

```c
const double diag[] = { -1.0, -1.0, 1.0 }, pi = acos( -1.0 );
const double polarlong[ 4 ][ 2 ] = { { 0.0, 180.0 }, { 180.0, 0.0 },
                                     { 90.0, 270.0 }, { 270.0, 90.0 } };
for( int i = 0; i < 4; i++ ) {
   AstSphMap *s1 = astSphMap( "UnitRadius=1" );
   AstSphMap *s2 = astSphMap( "UnitRadius=1" );
   AstMatrixMap *mm = astMatrixMap( 3, 3, 1, diag, " " );
   astSetD( s1, "PolarLong", polarlong[ i ][ 0 ]*pi/180.0 );
   astSetD( s2, "PolarLong", polarlong[ i ][ 1 ]*pi/180.0 );
   astInvert( s1 );
   AstMapping *map = astSimplify( astCmpMap( astCmpMap( s1, mm, 1, " " ),
                                             s2, 1, " " ) );
   printf( "%g then %g: %s\n", polarlong[ i ][ 0 ], polarlong[ i ][ 1 ],
           astGetC( map, "Class" ) );
}
```

```text
0 then 180: ShiftMap
180 then 0: CmpMap
90 then 270: ShiftMap
270 then 90: CmpMap
```

All four should give a ShiftMap.

Reflections are affected in the same way, and so are other pairs of values that differ by a whole number of turns, such as 0 and -180.

## Effect on FITS headers

This header is read correctly, but the FrameSet cannot be written with the FITS-WCS encoding: `astWrite` returns zero.

```text
NAXIS1  = 100
NAXIS2  = 80
CTYPE1  = 'RA---SFL'
CTYPE2  = 'DEC--SFL'
CRPIX1  = 50.0
CRPIX2  = 40.0
CRVAL1  = 180.0
CRVAL2  = -90.0
CDELT1  = -0.25
CDELT2  = 0.25
PV1_0   = 1.0
PV1_1   = 0.0
PV1_2   = -90.0
LONPOLE = 180.0
RADESYS = 'ICRS'
```

The fiducial point has to be at the south pole of both coordinate systems, with `CRVAL1` and `LONPOLE` both exactly 180 degrees.
The same header is written if `CRVAL1` is 0, 80 or 270, if `LONPOLE` is 0 or 179.9, or if the projection is CAR, AIT or CEA.
Such a header is not likely to be found in practice.

To write a header, the projection and rotation in the Mapping must cancel with their inverses.
Without the simplification the projection remains, and most of the pixels in a row close to the pole are outside the map, so the row cannot be seen to be linear.

## Resolution

The shift that replaces the MatrixMap can include any whole number of turns.
`MapMerge` now chooses the number that brings the first `PolarLong` value closest to the second, and makes the replacement if the two are then equal.

It is not enough to compare the two values as angles.
That would leave a shift of 360 degrees between the projection and its inverse, which also stops them from cancelling.
With the shift chosen as above, the one for a Mapping and the one for its inverse are exact opposites.

All four cases of the reproducer now give a ShiftMap, and the header above is written.
`testsphmap` tests every change of sign with many pairs of `PolarLong` values, and `testfitschan` tests AIPS GLS headers that have their reference point at each pole and `CRVAL1 = 180`.
