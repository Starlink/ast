# VELREF is ignored when an AIPS header is read

**Status:** fixed on 28 December 2026. See [Resolution](#resolution).
**Date:** 24 December 2026
**Affects:** `src/fitschan.c` (`SpecTrans`, `IsAIPSSpectral`), for headers read with the FITS-AIPS and FITS-AIPS++ encodings.

## Summary

AIPS uses the keyword `VELREF` to record the standard of rest of a spectral axis and whether a velocity follows the radio or the optical definition.
AST understands the older form, in which the standard of rest is part of the axis type (`FREQ-LSR`, `VELO-HEL`), but it never looks at `VELREF`.
A header written by AIPS can therefore be read without its standard of rest, with the wrong definition of velocity, or without a spectral axis at all.

This is a fault in reading data that the encoding exists to support, since `VELREF` is part of the AIPS conventions.

## Evidence

- The example image header in appendix B.1 of AIPS Memo 117 (E. W. Greisen, "AIPS FITS File Format", 30 May 2012, page 73) has `CTYPE3 = 'FREQ'`, with the standard of rest given only by the card `VELREF = 2 />256 RADIO, 1 LSR 2 HEL 3 OBS`.
- The description of `spcaips` in WCSLIB (`spc.h`) lists the values: 1 is the kinematic local standard of rest, 2 is barycentric (written as "HEL") and 3 is topocentric (written as "OBS").
  AIPS++ added 4 to 7 for the dynamic local standard of rest, the geocentre, the source and the centre of the Galaxy.
  256 is added for a radio velocity.
  `VELREF` takes precedence over a standard of rest in the axis type.

## Reproducer

```text
CTYPE1  = 'RA---SIN'
CTYPE2  = 'DEC--SIN'
CTYPE3  = 'FREQ'
CRVAL1  = 267.25
CRVAL2  = 70.1166666667
CRVAL3  = 1.42033693682E9
CRPIX1  = 256.0
CRPIX2  = 257.0
CRPIX3  = 1.0
CDELT1  = -8.333333535E-4
CDELT2  = 8.333333535E-4
CDELT3  = 2.44140625E4
CROTA2  = 0.0
VELREF  = 1
RESTFREQ= 1.420405752E9
EPOCH   = 2000.0
```

With this header in the FitsChan `fc`:

```c
AstFrameSet *fs = astRead( fc );
printf( "System %s, StdOfRest %s\n", astGetC( fs, "System(3)" ),
        astTest( fs, "StdOfRest(3)" ) ? astGetC( fs, "StdOfRest(3)" ) : "not set" );
```

```text
System FREQ, StdOfRest not set
```

| `CTYPE3` | `VELREF` | AST | WCSLIB 8.6 |
| --- | --- | --- | --- |
| `FREQ` | 1 | frequency, no standard of rest | frequency, `LSRK` |
| `FREQ` | 2 | frequency, no standard of rest | frequency, `BARYCENT` |
| `VELO` | 257 | relativistic velocity, no standard of rest | radio velocity, `LSRK` |
| `VELO-HEL` | 2 | radio velocity, barycentric | optical velocity, `BARYCENT` |
| `VELO-HEL` | 258 | radio velocity, barycentric | radio velocity, `BARYCENT` |
| `FELO` | 2 | not a spectral axis | optical velocity, `BARYCENT` |

## Impact

A SpecFrame with no standard of rest is taken to be heliocentric.
A header with `VELREF = 1` is then out by up to 20 km/s, the speed of the Sun relative to the kinematic local standard of rest, when it is converted to another standard of rest.
At 1000 km/s the radio and optical definitions differ by 3.3 km/s, and the radio and relativistic definitions by 1.7 km/s.

## Possible fixes

- In `SpecTrans`, use `VELREF` to supply the standard of rest if there is no `SPECSYS` card, and to choose between `VRAD` and `VOPT` for a `VELO` axis.
  Give it precedence over the axis type, as WCSLIB does.
- Recognise `FELO` without a standard of rest.
- Consider writing `VELREF` with the FITS-AIPS and FITS-AIPS++ encodings.
  AIPS itself writes it, so this would not add a keyword that AIPS does not know.

## Resolution

`SpecTrans` now uses `VELREF` for the primary axis description, in the way that `spcaips` in WCSLIB does.
`SPECSYS` takes precedence over it, and it takes precedence over the standard of rest in the axis type.
A value that has no meaning is ignored.
All the rows of the table above now give the same result as WCSLIB.

`VELREF` is also written with the FITS-AIPS and FITS-AIPS++ encodings, if there is a spectral axis.
A linear axis of optical velocity is now written as `VELO` with a `VELREF` value below 256.
It was written as `FELO`, which AIPS uses for an axis that is linear in frequency.

One difference from WCSLIB is deliberate.
If there is no `VELREF`, WCSLIB takes a type such as `VELO-LSR` to be an optical velocity, because it treats a missing keyword as zero.
AST takes it to be a radio velocity, as it always has.
Older headers written by AST rely on this.

The topocentric, source and galactocentric standards of rest can be read, but an axis that has one of them is still not written with these encodings.

`aips-freq.head`, `aips-velo.head` and `aips-felo.head` in `ast_tester/fixtures/wcsconv/inputs` are examples, and `testfitschan` tests every value of `VELREF`.
