# LONPOLE and LATPOLE cards stop a projection cancelling with its inverse

**Status:** open
**Date:** 24 December 2026
**Affects:** `src/wcsmap.c` (`CanMerge`) and `src/fitschan.c` (`SkyPole`).

## Summary

When a header has `LONPOLE` or `LATPOLE` cards, AST keeps their values as projection parameters 3 and 4 of the longitude axis of the WcsMap.
The WcsMap itself does not use them, because the rotation that they describe is held in the Mappings next to it.
`CanMerge` compares them all the same, so a WcsMap that has them set does not cancel with the inverse of one that is otherwise identical.

This has two effects.

- Aligning two images on the same grid is far slower than it should be if only one of the headers has the cards, even if they hold the default values.
  WCSLIB, and so Astropy, writes both cards in every header.
- Some images with a cube-face or HEALPix projection cannot be written as FITS-WCS at all.

## Reproducer: alignment

```c
AstFrameSet *fs[ 2 ];
for( int i = 0; i < 2; i++ ) {
   AstFitsChan *in = astFitsChan( NULL, NULL, " " );
   astSetFitsS( in, "CTYPE1", "RA---TAN", " ", 0 );
   astSetFitsS( in, "CTYPE2", "DEC--TAN", " ", 0 );
   astSetFitsF( in, "CRVAL1", 150.0, " ", 0 );
   astSetFitsF( in, "CRVAL2", 2.0, " ", 0 );
   astSetFitsF( in, "CDELT1", -0.0001, " ", 0 );
   astSetFitsF( in, "CDELT2", 0.0001, " ", 0 );
   astSetFitsF( in, "CRPIX1", 512.0, " ", 0 );
   astSetFitsF( in, "CRPIX2", 512.0, " ", 0 );
   if( i == 1 ) astSetFitsF( in, "LONPOLE", 180.0, " ", 0 );   /* the default */
   astClear( in, "Card" );
   fs[ i ] = astRead( in );
   astInvert( fs[ i ] );
}
AstFrameSet *cvt = astConvert( fs[ 0 ], fs[ 1 ], " " );
AstMapping *map = astSimplify( astGetMapping( cvt, AST__BASE, AST__CURRENT ) );
printf( "%s\n", astGetC( map, "Class" ) );
```

```text
CmpMap
```

The result should be a UnitMap, and is one if the `LONPOLE` card is left out.
Transforming a million points takes 0.058 seconds instead of 0.0003 seconds, and the positions have rounding errors of up to 3E-10 of a pixel instead of being exact.

## Reproducer: cube-face image

```text
CTYPE1  = 'RA---TSC'
CTYPE2  = 'DEC--TSC'
CRPIX1  = 50.5
CRPIX2  = 50.5
CRVAL1  = 120.0
CRVAL2  = 45.0
CDELT1  = -0.92
CDELT2  = 0.92
```

With this header in the FitsChan `fc`:

```c
AstFrameSet *fs = astRead( fc );
AstFitsChan *out = astFitsChan( NULL, NULL, "Encoding=FITS-WCS" );
astSetFitsI( out, "NAXIS1", 100, " ", 0 );
astSetFitsI( out, "NAXIS2", 100, " ", 0 );
printf( "astWrite returns %d\n", astWrite( out, fs ) );
```

```text
astWrite returns 0
```

The images tried were square, with 1000 pixels on each side and the reference point at the centre.
With the reference point at RA 120, Dec 45 degrees, a TSC or QSC image is refused if it is 92 degrees or more across but not if it is 88, and an HPX image is refused at 360 degrees.
CSC images are refused at 60 degrees and at 92 degrees or more.
An XPH image that has a `LONPOLE = 0` card is refused at every size tried up to 270 degrees.
None is refused if the reference point is on the equator or at the north pole and there is no `LONPOLE` card.
`ast_tester/fixtures/wcsconv/inputs/tsc.head`, which has `CRVAL2 = -90` and a `LONPOLE` card, is also refused.

## Cause

To find the matrix for the header, the writer joins the pixel to sky Mapping to the inverse of the projection, and relies on `astSimplify` to cancel the two projections.
Only one of the two WcsMaps has the extra parameters set, so they are left in the Mapping.
For most projections the result is still linear and the header is written.
In a cube-face or HEALPix projection there are parts of the plane that no facet covers, and there the projection and its inverse do not give back the original position, so `MakeIntWorld` finds that the Mapping is not linear.

The parameters are set in the second WcsMap even when the header has no `LONPOLE` card.
For a projection whose fiducial point is on the native equator (the cylindrical ones, for example) and a positive `CRVAL2`, `SkyPole` finds a `LONPOLE` of 360 degrees where the default is zero, does not see that they are the same angle, and stores it.
An ordinary CAR, MER, AIT or SFL image is written with an unnecessary `LONPOLE = 360.0` for the same reason.

## Possible fixes

- In `CanMerge`, leave out parameters 3 and 4 of the longitude axis, and do not require the two WcsMaps to have the same number of parameters on that axis.
  The TPN projection, which is specific to AST, is the exception because it does use them.
  Setting them made no difference to the positions given by any of 28 other projections.
  With that change the first example gives a UnitMap, every image described above is written, and all of the existing tests still pass.
- In `SkyPole`, compare `LONPOLE` with its default as an angle, so that 360 is taken to be the same as zero.
