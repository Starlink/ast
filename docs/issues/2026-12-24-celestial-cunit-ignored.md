# The units given by CUNIT are ignored on celestial axes

**Status:** fixed, 24 December 2026, in the primary axis description and the alternate ones, but not for axes that use the `-TAB` algorithm. See [Resolution](#resolution).
**Date:** 24 December 2026
**Affects:** `src/fitschan.c` (`WcsCelestial`).

## Summary

For a celestial axis with a recognised projection, `astRead` takes `CRVALi`, `CDELTi` and `CDi_j` to be in degrees whatever `CUNITi` says.
A header with `CUNIT2 = 'arcsec'` is therefore read with the wrong pixel size and the wrong reference position, with no error or warning.

Section 8.2 of the FITS Standard (version 4.0) says that "Units for celestial coordinate systems defined in this Standard must be degrees", so such a header does not conform to it.
WCSLIB nevertheless accepts any angular unit and converts the values to degrees.
A unit that has been given should be respected.

## Reproducer

```text
CTYPE1  = 'RA---TAN'
CTYPE2  = 'DEC--TAN'
CUNIT1  = 'arcsec'
CUNIT2  = 'arcsec'
CRPIX1  = 100.0
CRPIX2  = 100.0
CRVAL1  = 0.0
CRVAL2  = 0.0
CDELT1  = -1.0
CDELT2  = 1.0
```

With this header in the FitsChan `fc`:

```c
AstFrameSet *fs = astRead( fc );
double x[ 2 ] = { 100.0, 100.0 }, y[ 2 ] = { 100.0, 101.0 }, ra[ 2 ], dec[ 2 ];
astTran2( fs, 2, x, y, 1, ra, dec );
printf( "one pixel is %.2f arcsec\n", ( dec[ 1 ] - dec[ 0 ] )*AST__DR2D*3600.0 );
```

```text
one pixel is 3599.63 arcsec
```

| `CUNIT2` | `CDELT2` | AST | WCSLIB 8.6 |
| --- | --- | --- | --- |
| `deg` | 0.01 | 36 arcsec | 36 arcsec |
| `arcsec` | 1.0 | 3599.63 arcsec | 1 arcsec |
| `arcmin` | 0.01 | 36 arcsec | 0.6 arcsec |
| `rad` | 0.0001 | 0.36 arcsec | 20.6265 arcsec |

## Cause

`WcsCelestial` scales the celestial axes by `AST__DD2R` and converts the reference position in the same way.
The branch for axes that use the `-TAB` algorithm assumes in the same way that the coordinates in the table are in degrees.
The `cunit` item of the FitsStore is not used for these axes.

## Impact

Few headers use anything but degrees, but one that does is read wrongly without any sign of it.

## Possible fixes

- Find the factor that converts the given unit to degrees and apply it to `CRVALi`, and to `CDELTi` or `CDi_j`, for each celestial axis.
  `LONPOLE`, `LATPOLE` and the projection parameters are always in degrees and must be left alone.
- Report an error if the unit is not an angle.
- Do the same for the alternate axis descriptions (`CUNITia`), and for the coordinates of axes that use the `-TAB` algorithm.
- Include the unit in the round trip tests, with WCSLIB as an independent check.

## Resolution

`astRead` now converts `CRVALi`, and `CDELTi` or `CDi_j`, from the unit given by `CUNITi` to degrees, for each celestial axis of the primary description and of every alternate one (`CUNITia`).
The reproducer prints `one pixel is 1.00 arcsec`, and AST gives the WCSLIB value in every row of the table, both in a primary description and in an alternate one.

- `FitsToStore` calls the new function `CelestialUnits`, which scales the values in the FitsStore, so `WcsCelestial` still finds degrees there.
  `LONPOLE`, `LATPOLE` and the projection parameters are left alone.
- `SpecTrans` needs some of the values before that, to translate `CROTAi` and the NCP and GLS projections, and uses the new function `CardFactor` to convert them.
- A unit that is not an angle does not cause an error, since such a header could be read before.
  The values are taken to be in degrees, and the new "BadUnit" warning is issued, which is included in the default value of the `Warnings` attribute.
- `astWrite` still writes these values in degrees.
  It always writes a `CUNITi` card, with the value `deg`, for helioprojective and heliographic coordinates.
  For any other celestial axis it only does so in place of a `CUNITi` card that the FitsChan already has.

The part that is not fixed is the `-TAB` algorithm.
The coordinates in the table are still taken to be in degrees whatever `CUNITi` says, with no warning.
To fix that, `WcsCelestial` would have to include the factor when it scales the values that come from the table.

`testcelestialunits` in `ast_tester/testfitschan.c` checks these cases, and `testtabunits` in the same file records what is done for `-TAB` axes.
