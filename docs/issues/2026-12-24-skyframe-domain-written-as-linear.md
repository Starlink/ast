# A SkyFrame whose Domain is not SKY is written as linear axes that cannot be read back

**Status:** open
**Date:** 24 December 2026
**Affects:** `src/fitschan.c` (`IsASkyFrame`, `OtherAxes`, `TidyOffsets`), and the example headers `skyref.head` and `skyref-alt.head` in `ast_tester/fixtures/wcsconv/inputs`.

## Summary

`astWrite` treats a SkyFrame as celestial axes only if its Domain is `SKY`.
If the Domain has any other value the axes are written as linear axes, without their projection or reference system, but with the axis types `RA` and `Dec`.
`astWrite` reports success, and `astRead` then rejects the header.

## Reproducer

```text
CTYPE1  = 'RA---TAN'
CTYPE2  = 'DEC--TAN'
CRPIX1  = 50.0
CRPIX2  = 50.0
CRVAL1  = 150.0
CRVAL2  = 2.0
CDELT1  = -0.001
CDELT2  = 0.001
RADESYS = 'ICRS'
```

With this header in the FitsChan `fc`:

```c
const char *domain[] = { "SKY", "FIELD1" };
AstFrameSet *fs = astRead( fc );
for( int i = 0; i < 2; i++ ) {
   AstFitsChan *out = astFitsChan( NULL, NULL, "Encoding=FITS-WCS" );
   char *ctype;
   astSetC( fs, "Domain", domain[ i ] );
   astSetFitsI( out, "NAXIS1", 100, " ", 0 );
   astSetFitsI( out, "NAXIS2", 100, " ", 0 );
   printf( "Domain %s: astWrite returns %d", domain[ i ], astWrite( out, fs ) );
   astClear( out, "Card" );
   astGetFitsS( out, "CTYPE1", &ctype );
   printf( ", CTYPE1 is %s", ctype );
   astClear( out, "Card" );
   printf( ", the header %s be read\n", astRead( out ) ? "can" : "cannot" );
   if( !astOK ) astClearStatus;
}
```

```text
Domain SKY: astWrite returns 1, CTYPE1 is RA---TAN, the header can be read
Domain FIELD1: astWrite returns 1, CTYPE1 is RA, the header cannot be read
```

The error is "A longitude axis ('RA') was found without a corresponding latitude axis."

## Cause

The macro `IsASkyFrame` tests the Domain as well as the class, so that a SkyFrame used for some other purpose, such as a POLANAL Frame, is not written as a position on the sky.
`OtherAxes` then uses the Symbol of each axis as its axis type.
`RA` and `Dec` are names that the reader takes to be celestial.

## The same fault after reading SREF keywords

AST writes the keywords `SREFIS`, `SREFi` and `SREFPi` to record the reference position of a SkyFrame that describes offsets, together with a second description of the axes that uses `OFLN` and `OFLT`.
When `WcsSkyFrame` reads them it sets the Domain of the SkyFrame to `SKY_ORIGIN` or `SKY_POLE`, and leaves `TidyOffsets` to clear it again.
`TidyOffsets` does so only if the header also has the `OFLN` and `OFLT` description.
Headers written by AST always have it.
A header that has `SREFIS` with ordinary axes only, such as `skyref.head`, keeps the odd Domain and cannot be written.

The two example headers also give `SREFi` in degrees, whereas AST reads and writes these keywords in radians.
The value 120.0 is read as a longitude of 458:21:58, and the reference output of the two headers records that.
The comments on the cards that AST writes, and its documentation, do not mention the unit.

## Impact

A program that sets the Domain of a SkyFrame, for instance to tell two images apart, cannot store the result as a FITS header.

## Possible fixes

- Treat every SkyFrame as celestial axes except those with a Domain known to be used for another purpose.
  The Domain is already kept, as the value of `WCSNAME`.
- For any SkyFrame that is still written as linear axes, use axis types that the reader does not take to be celestial.
- Clear the temporary Domain in `TidyOffsets` whether or not there is a description of offsets.
- Give the unit of `SREFi` and `SREFPi` in the comment on each card and in the documentation, convert the values in the two example headers to radians, and make their reference output again.
