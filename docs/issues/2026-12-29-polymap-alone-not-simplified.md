# A linear PolyMap simplifies inside a CmpMap but not by itself

**Status:** open
**Date:** 29 December 2026
**Affects:** `src/mapping.c` (`Simplify`), `src/polymap.c` (`MapMerge`), and so ChebyMap, which inherits PolyMap's `MapMerge`.

## Summary

`PolyMap::MapMerge` replaces a PolyMap whose forward transformation is linear with a MatrixMap followed by a ShiftMap.
If the PolyMap is a component of a CmpMap this works.
If the same PolyMap is given to `astSimplify` by itself, the simpler form is found and then thrown away, and `astSimplify` returns the original PolyMap.

The two results transform positions identically, and `astSimplify` is allowed to return its input unchanged, so this is an inconsistency rather than a wrong answer.
But a program that simplifies a Mapping before it looks at its class, or before it writes it out, gets a different object depending on whether the PolyMap happened to be inside a CmpMap.

A PolyMap by itself is simplified if the MatrixMap and ShiftMap combine into a single Mapping: a diagonal matrix gives a WinMap or ZoomMap, and a zero shift gives a MatrixMap.
A matrix that is not diagonal, with a shift that is not zero, has no single Mapping equivalent to it, and that is the case that fails.

## Reproducer

```c
/* y1 = 3*x1 + x2 + 0.5 ;  y2 = -x1 + 2 */
double coeffs[] = {  3.0, 1, 1, 0,
                     1.0, 1, 0, 1,
                     0.5, 1, 0, 0,
                    -1.0, 2, 1, 0,
                     2.0, 2, 0, 0 };
AstPolyMap *pm = astPolyMap( 2, 2, 5, coeffs, 0, NULL, " " );

AstMapping *alone = astSimplify( pm );
printf( "alone       : %s\n", astGetC( alone, "Class" ) );

AstCmpMap *cm = astCmpMap( pm, astUnitMap( 2, " " ), 1, " " );
AstMapping *inside = astSimplify( cm );
printf( "in a CmpMap : %s\n", astGetC( inside, "Class" ) );
if( astIsACmpMap( inside ) ) {
   AstMapping *a, *b; int series, ia, ib;
   astDecompose( inside, &a, &b, &series, &ia, &ib );
   printf( "              = %s then %s\n", astGetC( a, "Class" ), astGetC( b, "Class" ) );
}
```

At `9175f378`:

```text
alone       : PolyMap
in a CmpMap : CmpMap
              = MatrixMap then ShiftMap
```

## Cause

`Mapping::Simplify` (`src/mapping.c:17003-17023`) deals with a Mapping that is not a CmpMap by putting it in a list of one element and calling `astMapMerge` on the list repeatedly.
It stops when the list has more than one element or when a call makes no change, and returns a clone of the original Mapping if the list has more than one element.

`PolyMap::MapMerge` (`src/polymap.c:4113-4250`) makes the MatrixMap and the ShiftMap, combines them in a CmpMap, simplifies that, and puts the result in the list in place of the PolyMap.
The list still has one element, so `Mapping::Simplify` goes round again, and this time it nominates the CmpMap.
`CmpMap::MapMerge` expands a series CmpMap in a list of one element into its two components.
The list now has two elements, so `Mapping::Simplify` gives up and returns the PolyMap.

Inside a CmpMap the list belongs to `CmpMap::Simplify`, which can deal with a list of any length, so the simpler form is kept.

## Possible fixes

1. Let `Mapping::Simplify` accept a list that has grown.
   If a merge that changed something leaves more than one element, make a series CmpMap from the list and return it, or simplify it with `CmpMap::Simplify`.
   A Mapping by itself would then be simplified exactly as it is inside a CmpMap.
   This changes the result of `astSimplify` for any class whose `MapMerge` replaces itself with a CmpMap, not only PolyMap, so the simplify fixtures would have to be regenerated and checked.
2. Make `PolyMap::MapMerge` leave the PolyMap alone if the list has one element and the result would be a CmpMap.
   This saves the wasted work and makes what happens now deliberate, but the inconsistency stays.

Only the first removes the inconsistency.

## Tests

`ast_tester/testchebymap.c` and the fixture `cheby_linear_lone_reduce` cover the cases that give a single Mapping.
Nothing covers the case above.
Either fix needs a simplify fixture for a linear PolyMap by itself with a matrix that is not diagonal: a positive one for the first fix and a negative one for the second.

See also `2026-12-29-polymap-linear-drops-inverse.md`, which is about the same branch of `PolyMap::MapMerge`.
