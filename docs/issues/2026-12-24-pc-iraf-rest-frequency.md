# FITS-PC and FITS-IRAF headers do not keep the rest frequency or the standard of rest

**Status:** open
**Date:** 24 December 2026
**Affects:** `src/fitschan.c` (`PCFromStore`, `IRAFFromStore`) and the documentation of the `Encoding` attribute.

## Summary

A spectral axis written with the FITS-PC or FITS-IRAF encoding keeps its axis type, but its rest frequency and standard of rest are not written.
This is true of every spectral system.
Neither encoding is documented as having that limit.

The velocity of the source is lost as well.
A spectrum in the rest frame of the source, such as one read from a FITS-CLASS header, is then read back as if it were heliocentric, so its frequencies are wrong by the redshift of the source.

Neither convention has a keyword for these values as far as is known, so this is not a fault in following them.
Writing the values would be an addition made by AST so that a FrameSet can be written and read back without loss, and would have to be described as that.

## Evidence

- IRAF: its source code (the `iraf-community` repository, searched on 24 December 2026) does not contain the names `RESTFREQ`, `RESTFRQ`, `RESTWAV`, `SPECSYS` or `VELREF`.
  `sys/mwcs/iwewcs.x` treats an axis type that it does not know as linear.
  IRAF would therefore ignore the extra cards.
- FITS-PC: the encoding follows the 1996 draft by Greisen and Calabretta, of which no copy was found.
  The summary of the draft in "A User's Guide for the Flexible Image Transport System" (NASA, 1997, section 4) has no keyword for either value.

## Reproducer

```text
CTYPE1  = 'VRAD'
CUNIT1  = 'm/s'
CRPIX1  = 1.0
CRVAL1  = 1000000.0
CDELT1  = 1000.0
RESTFRQ = 1.420405752E9
SPECSYS = 'LSRK'
```

With this header in the FitsChan `fc`:

```c
const char *encoding[] = { "FITS-WCS", "FITS-AIPS", "FITS-PC", "FITS-IRAF" };
AstFrameSet *fs = astRead( fc );
for( int i = 0; i < 4; i++ ) {
   AstFitsChan *out = astFitsChan( NULL, NULL, "Encoding=%s", encoding[ i ] );
   astSetFitsI( out, "NAXIS1", 100, " ", 0 );
   astWrite( out, fs );
   astClear( out, "Card" );
   AstFrameSet *fs2 = astRead( out );
   printf( "%-9s rest frequency %s, standard of rest %s\n", encoding[ i ],
           astTest( fs2, "RestFreq" ) ? "kept" : "lost",
           astTest( fs2, "StdOfRest" ) ? "kept" : "lost" );
}
```

```text
FITS-WCS  rest frequency kept, standard of rest kept
FITS-AIPS rest frequency kept, standard of rest kept
FITS-PC   rest frequency lost, standard of rest lost
FITS-IRAF rest frequency lost, standard of rest lost
```

AST already reads both values if `RESTFREQ` (or `RESTFRQ`) and `SPECSYS` cards are present in a FITS-PC or FITS-IRAF header, so only the writer would need to change.

## Impact

Low.
These encodings exist mainly so that old data can be read, and new headers are better written with FITS-WCS.
A program that does write one of them and reads it back can no longer convert the axis to another spectral system or standard of rest.
If the spectrum was in the rest frame of the source, it can do so but gets the wrong answer: with `SPECSYS = 'SOURCE'`, `SSYSSRC = 'LSRK'` and `ZSOURCE = 0.01`, a frequency of 109.1 GHz in the local standard of rest becomes 110.2 GHz.
The FITS-AIPS and FITS-AIPS++ encodings refuse such a spectrum.

## Possible fixes

- Write `RESTFREQ` and `SPECSYS`, with comments on the cards that say they are additions made by AST, and say the same in the documentation of the two encodings.
- Or leave the writer alone and add the limit to the documentation.
- In either case, refuse a spectrum in the rest frame of the source, as the FITS-AIPS encoding does, unless its velocity can be written too.
