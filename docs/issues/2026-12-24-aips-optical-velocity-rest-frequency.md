# FITS-AIPS headers lose the rest frequency of an optical velocity axis

**Status:** open
**Date:** 24 December 2026
**Affects:** `src/fitschan.c` (`AIPSFromStore`, `AIPSPPFromStore`).

## Summary

An optical velocity axis is written with the FITS-AIPS and FITS-AIPS++ encodings as `CTYPEi = 'FELO-...'`, but without the `RESTFREQ` card.
The rest frequency is needed to relate a velocity to a frequency or a wavelength, so the axis cannot be used for that once the header has been read back.
Frequency and radio velocity axes are written with `RESTFREQ`.

This is a fault in following the AIPS conventions.
The example AIPS image header in appendix B.1 of AIPS Memo 117 (page 73) has a `RESTFREQ` card, and page 69 says that velocities need a reference spectral line and that `RESTFREQ` "has been widely used" to give its frequency.
The documentation of the FITS-AIPS encoding says that it can represent optical velocity.

## Reproducer

```text
CTYPE1  = 'VOPT-F2W'
CUNIT1  = 'm/s'
CRPIX1  = 32.0
CRVAL1  = 9120000.0
CDELT1  = 21882.0
RESTFRQ = 1.420405752E9
SPECSYS = 'BARYCENT'
```

With this header in the FitsChan `fc`:

```c
const char *encoding[] = { "FITS-WCS", "FITS-AIPS", "FITS-AIPS++" };
AstFrameSet *fs = astRead( fc );
for( int i = 0; i < 3; i++ ) {
   AstFitsChan *out = astFitsChan( NULL, NULL, "Encoding=%s", encoding[ i ] );
   double x = 1.0, f;
   astSetFitsI( out, "NAXIS1", 64, " ", 0 );
   astWrite( out, fs );
   astClear( out, "Card" );
   AstFrameSet *fs2 = astRead( out );
   int kept = astTest( fs2, "RestFreq" );
   astSet( fs2, "System=FREQ,Unit=Hz" );
   astTran1( fs2, 1, &x, 1, &f );
   printf( "%-11s rest frequency %s, pixel 1 is at %.5g Hz\n", encoding[ i ],
           kept ? "kept" : "lost", f );
}
```

```text
FITS-WCS    rest frequency kept, pixel 1 is at 1.3815e+09 Hz
FITS-AIPS   rest frequency lost, pixel 1 is at 9.7261e+13 Hz
FITS-AIPS++ rest frequency lost, pixel 1 is at 9.7261e+13 Hz
```

## Cause

`SpectralAxes` stores the rest value of an optical velocity (`VOPT`) or redshift (`ZOPT`) axis as a wavelength, in the `restwav` item of the FitsStore, and that of any other axis as a frequency, in `restfrq`.
`AIPSFromStore` and `AIPSPPFromStore` write `RESTFREQ` only from `restfrq`.

## Impact

The velocities themselves are read back correctly, but any conversion to frequency or wavelength uses the default rest frequency of 100000 GHz and is meaningless.

## Possible fix

If `restfrq` has no value but `restwav` has, write `RESTFREQ` as `AST__C/restwav`.
`WcsSpectral` already does the same conversion when a header is read.
