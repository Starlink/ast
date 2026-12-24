# The reference value of a tabulated spectral axis can be replaced by zero

**Status:** open, minor
**Date:** 24 December 2026
**Affects:** `src/fitschan.c` (`ReadCrval`).

## Summary

`astWrite` stores the reference value of a spectral axis that uses the `-TAB` algorithm in the AST-specific keyword `AXREFi`, since `CRVALi` holds an index into the table.
If a FrameSet is written to the FitsChan from which it was read, `ReadCrval` uses the old `CRVALi` as the reference value for the new header, and so `AXREFi` becomes zero.

This only happens if the application puts the table back into the FitsChan after reading the FrameSet, because `ReadCrval` cannot otherwise read the old header.
`AXREFi` is only used to set the attributes of a dual sideband axis (`DSBSpecFrame`), so positions and frequencies are not affected.

## Reproducer

```c
double lut[ 100 ], value;
for( int i = 0; i < 100; i++ ) lut[ i ] = 1.0E11 + 1.0E6*i + 2.0E6*sin( 0.7*i );
AstLutMap *map = astLutMap( 100, lut, 1.0, 1.0, " " );
AstFrame *grid = astFrame( 1, "Domain=GRID" );
AstSpecFrame *spec = astSpecFrame( "System=FREQ,Unit=Hz" );
AstFrameSet *fs = astFrameSet( grid, " " );
astAddFrame( fs, 1, map, spec );
astSet( fc, "TabOK=1,Encoding=FITS-WCS" );
astSetFitsI( fc, "NAXIS1", 100, " ", 0 );
astWrite( fc, fs );
for( int i = 0; i < 2; i++ ) {
   astClear( fc, "Card" );
   astGetFitsF( fc, "AXREF1", &value );
   printf( "AXREF1 = %.8g\n", value );
   AstKeyMap *tables = astGetTables( fc );
   astClear( fc, "Card" );
   fs = astRead( fc );
   astPutTables( fc, tables );
   astWrite( fc, fs );
}
```

```text
AXREF1 = 1.0004968e+11
AXREF1 = 0
```

## Possible fix

`ReadCrval` could use `AXREFi` if it is present, as is done when a header is read, and otherwise give no reference value for an axis whose `CTYPEi` ends in `-TAB`.
