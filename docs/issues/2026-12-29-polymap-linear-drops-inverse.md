# Simplifying a linear PolyMap discards the inverse it was given

**Status:** open, needs a decision
**Date:** 29 December 2026
**Affects:** `src/polymap.c` (`MapMerge`), and so ChebyMap, which inherits it.

## Summary

`PolyMap::MapMerge` replaces a PolyMap whose forward transformation is linear with a MatrixMap and a ShiftMap.
It looks only at the forward transformation.
If the PolyMap was given coefficients for its inverse transformation as well, they are dropped, and the inverse of the simpler Mapping is the exact inverse of the forward transformation.

If the two sets of coefficients describe a true inverse pair, nothing is lost.
If they do not, `astSimplify` returns a Mapping whose inverse transformation differs from that of the Mapping it was given, which `astSimplify` is documented not to do.

The comment in the source (`src/polymap.c:4113-4121`) shows that this was deliberate:

> We only check the original forward transformation since, if the simplificiation is possible, the inverse transformation will be defined automatically by the simpler Mappings (I suppose this could potentially throw away information if the forward and inverse transformations of the PolyMap are not a genuine inverse pair, but I can't immediately see why anyone would define an inverse transformation that was not a genuine inverse of the forward transformation).

The question is whether that should stay as it is and be documented, or be restricted.

## Reproducer

```c
double fwd[] = { 2.0, 1, 1 };            /* y = 2x */
double inv_a[] = { 0.5, 1, 1 };          /* x = 0.5y, the true inverse */
double inv_b[] = { 0.7, 1, 1 };          /* x = 0.7y, not the inverse */
double x[] = { 1.0, 3.0 }, y[ 2 ];

AstPolyMap *p1 = astPolyMap( 1, 1, 1, fwd, 1, inv_a, " " );
AstPolyMap *p2 = astPolyMap( 1, 1, 1, fwd, 1, inv_b, " " );

AstMapping *s2 = astSimplify( p2 );
astTran1( p2, 2, x, 0, y ); printf( "p2 inverse          : %g %g\n", y[ 0 ], y[ 1 ] );
printf( "simplify(p2) class  : %s\n", astGetC( s2, "Class" ) );
astTran1( s2, 2, x, 0, y ); printf( "simplify(p2) inverse: %g %g\n", y[ 0 ], y[ 1 ] );

AstPolyMap *p2i = astCopy( p2 );
astInvert( p2i );
AstCmpMap *pair = astCmpMap( p1, p2i, 1, " " );
AstMapping *sp = astSimplify( pair );
astTran1( pair, 2, x, 1, y ); printf( "pair forward        : %g %g\n", y[ 0 ], y[ 1 ] );
printf( "simplify(pair) class: %s\n", astGetC( sp, "Class" ) );
astTran1( sp, 2, x, 1, y );   printf( "simplified forward  : %g %g\n", y[ 0 ], y[ 1 ] );
```

At `9175f378`:

```text
p2 inverse          : 0.7 2.1
simplify(p2) class  : ZoomMap
simplify(p2) inverse: 0.5 1.5
pair forward        : 1.4 4.2
simplify(pair) class: UnitMap
simplified forward  : 1 3
```

The second half is a PolyMap followed by the inverse of another with the same forward transformation and a different inverse.
Each becomes a ZoomMap, and the two cancel.
This does not go through `PolyMap::Equal`, which does compare the inverse coefficients (fixture `neg_poly_different_inverse_coeffs`).

## Possible resolutions

1. Keep it, and say so in the documentation of PolyMap and ChebyMap: an inverse that is supplied is taken to be the true inverse of the forward transformation, and simplification may replace it with the exact one.
   For a true inverse pair this is an improvement, since a fitted inverse is replaced with an exact one.
2. Only replace a linear PolyMap if it has no inverse coefficients, or if `IterInverse` is set.
   No information is then lost, but far fewer PolyMaps are simplified, including every one made by `astPolyTran`.
3. Replace it only if the inverse coefficients are also linear and are the inverse of the forward ones to within a tolerance.
   This keeps the simplification for a true pair and refuses it for the case above, but a fitted inverse of a linear forward transformation need not be exactly linear.

Whichever is chosen, a PolyMap whose inverse is not linear at all (a fit with higher terms) is replaced now, and should be considered too.

## Tests

The fixture `poly_fitted_inverse_cancel` pins what happens now for a fitted inverse.
There is no test of a linear PolyMap by itself with an inverse that disagrees with its forward transformation.

See also `2026-12-29-polymap-alone-not-simplified.md`: the PolyMap in the first half of the reproducer is simplified by itself only because its matrix is diagonal.
