# FitsRounding can discard digits that matter from a header value

**Status:** open
**Date:** 24 December 2026
**Affects:** `src/fitschan.c` (`RoundFString`, `CheckZero`) and the documentation of the `FitsRounding` attribute.

## Summary

A run of four or more zeros or nines that extends beyond the tenth significant digit of a header value is taken to be the result of rounding errors.
The run is removed together with every digit after it, even if those digits are significant.
A Julian date such as 2460000.000001 is therefore written as 2460000.0.

## Reproducer

```text
CTYPE1  = 'TIME'
CUNIT1  = 'd'
CRPIX1  = 50.0
CRVAL1  = 2460000.000001
CDELT1  = 1.0E-7
```

With this header in the FitsChan `fc`:

```c
AstFrameSet *fs = astRead( fc );
for( int digits = 10; digits <= 30; digits += 20 ) {
   AstFitsChan *out = astFitsChan( NULL, NULL, "Encoding=FITS-WCS,FitsRounding=%d", digits );
   char card[ 81 ];
   astSetFitsI( out, "NAXIS1", 99, " ", 0 );
   astWrite( out, fs );
   astClear( out, "Card" );
   astFindFits( out, "CRVAL1", card, 0 );
   printf( "FitsRounding=%d: %.30s\n", digits, card );
}
```

```text
FitsRounding=10: CRVAL1  =            2460000.0
FitsRounding=30: CRVAL1  =   2460000.0000009001
```

Both headers have `CRPIX1` close to 49, where the value should be 2460000.0000009, so the first is out by 9 pixels.
The default value of `FitsRounding` is 10.
A frequency axis with channels of 0.1 Hz and a reference value of 1420000000.05 Hz is written as 1420000000.0, which is half a channel out.

## Cause

The values are rounded only when a card is formatted as text, so a header that is read back from the FitsChan it was written to is not affected.

`EncodeFloat` formats the value and passes it to `CheckZero`, which calls `RoundFString`.
`RoundFString` cuts the text at the start of the run without looking at what follows it.
The documentation of `FitsRounding` describes this, but does not say that the value may be changed by more than its rounding error.

## Impact

It affects any value with few digits before a run of zeros or nines and significant digits after it, which is most likely for a time or a frequency.
The change can be up to about 1E-10 of the value, so a celestial position given in degrees changes by no more than a few hundredths of a milliarcsecond.

## Possible fixes

- Remove the run only if that changes the value by no more than about 10 times `DBL_EPSILON` of its size.
  A rounding error such as 0.30000000000000004 passes that test, and the examples above do not.
  Larger rounding errors would then be left in a header, which is untidy but harmless.
- Compare the change with the size of a pixel where that is known, as it is for `CRVALi`.
- Say in the documentation of `FitsRounding` that it can change the value.
