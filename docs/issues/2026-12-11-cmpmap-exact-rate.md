# CmpMap has no exact Rate method

Found on 2026-12-10 while removing the functions that `-Wunused-function` reports.

## Summary

`astRate` on a CmpMap uses the numerical method of the Mapping class.
That method returns the mean gradient over an interval chosen automatically, subdividing each candidate interval into eight, so one call transforms the whole CmpMap many times.

`src/cmpmap.c` carried an exact implementation that was never installed in the vtab.
For Mappings in series it applies the chain rule, summing the products of the component rates over the intermediate axes.
For Mappings in parallel it delegates to whichever component owns both the input and the output, and returns zero when they belong to different components.
David Berry added it, installed in the vtab, in December 2004 (commit a1437d00, with the RateMap class).
He disabled it in March 2010 (commit 7aec7a75, "Fix bugs in astRate") with this note in place of the vtab entry:

> For some reason the CmpMap implementation of astRate can be immensely slow for complex Mapping, so it's currently disable until such time as I have time to sort it out.

The function was deleted in the commit "Fix pedantic, unused and prototype warnings in the library sources", because an uninstalled static function is a warning under the profile the build now keeps clean.
The vtab comment in `src/cmpmap.c` records that the parent class's `Rate` is used.
The code is kept below so the question does not get lost.

The numerical method is also wrong for some CmpMaps if the input value is zero or very small: see `2026-12-29-astrate-wrong-near-zero.md`.
An exact method would avoid that.

When FITS headers are read and written, `ChainRate` in `src/fitschan.c` applies the chain rule to Mappings that have one input and one output.

## Why it was slow

This is a reading of the code, not a measurement.

For a series CmpMap the implementation calls `astRate` once per intermediate axis on each component.
Where a component is itself a CmpMap, each of those calls recurses, so a tree of depth `d` with `n` intermediate axes per level makes of the order of `n^d` leaf calls.
Where a leaf has no `Rate` method of its own, each leaf call runs the full numerical search on that leaf, whereas the inherited method runs that search once on the whole CmpMap.

The classes with an analytic `Rate` are FrameSet, GrismMap, MatrixMap, NormMap, PermMap, ShiftMap, SpecMap, SplineMap, SwitchMap, TimeMap, TranMap, UnitMap, WinMap and ZoomMap.
WcsMap, PolyMap, ChebyMap, MathMap, SlaMap, SphMap, LutMap and PcdMap all use the numerical method, so a typical FITS-WCS CmpMap has at least one numerical leaf and the chain rule multiplies that cost by the number of intermediate axes at every level above it.

## Suggested resolution

Measure before reinstating anything.
Build representative CmpMaps (a FITS-WCS pixel-to-sky chain of WinMap, MatrixMap, WcsMap and PermMap; a deep nested CmpMap; a parallel CmpMap) and compare the inherited numerical `Rate` with the implementation below for time and for accuracy against finite differences at small step.

If the chain rule is worth keeping, bound its cost.
One rule is to use the chain rule only when every leaf of the CmpMap tree has its own `Rate` method, which can be tested by comparing a component's vtab `Rate` pointer with the Mapping class's, and otherwise to fall back to the inherited numerical method on the whole CmpMap.
Another is to accept the numerical leaf cost but cache the transformed intermediate positions so that the recursion does not repeat work.

The series branch of the implementation allocates and transforms the intermediate position on every call.
A reinstated version should check the `astMalloc` result and the status after `astTranN` before using `at2`.

## The removed implementation

The vtab note and the function, as they stood before the deletion.

```c
/* For some reason the CmpMap implementation of astRate can be immensely
   slow for complex Mapping, so it's currently disable until such time as
   I have time to sort it out.

   mapping->Rate = Rate;
*/
```

```c
static double Rate( AstMapping *this, double *at, int ax1, int ax2, int *status ){
/*
*  Name:
*     Rate

*  Purpose:
*     Calculate the rate of change of a Mapping output.

*  Type:
*     Private function.

*  Synopsis:
*     #include "cmpmap.h"
*     result = Rate( AstMapping *this, double *at, int ax1, int ax2, int *status )

*  Class Membership:
*     CmpMap member function (overrides the astRate method inherited
*     from the Mapping class ).

*  Description:
*     This function returns the rate of change of a specified output of
*     the supplied Mapping with respect to a specified input, at a
*     specified input position.

*  Parameters:
*     this
*        Pointer to the Mapping to be applied.
*     at
*        The address of an array holding the axis values at the position
*        at which the rate of change is to be evaluated. The number of
*        elements in this array should equal the number of inputs to the
*        Mapping.
*     ax1
*        The index of the Mapping output for which the rate of change is to
*        be found (output numbering starts at 0 for the first output).
*     ax2
*        The index of the Mapping input which is to be varied in order to
*        find the rate of change (input numbering starts at 0 for the first
*        input).
*     status
*        Pointer to the inherited status variable.

*  Returned Value:
*     The rate of change of Mapping output "ax1" with respect to input
*     "ax2", evaluated at "at", or AST__BAD if the value cannot be
*     calculated.

*/

/* Local Variables: */
   AstMapping *c1;
   AstMapping *c2;
   AstCmpMap *map;
   double result;
   int old_inv1;
   int old_inv2;
   int nin1;
   int nin2;
   double *at2;
   double r1;
   double r2;
   int nout1;
   int i;

/* Check inherited status */
   if( !astOK ) return AST__BAD;

/* Get a pointer to the CmpMap structure. */
   map = (AstCmpMap *) this;

/* Note the current Invert flags of the two component Mappings. */
   old_inv1 = astGetInvert( map->map1 );
   old_inv2 = astGetInvert( map->map2 );

/* Temporarily reset them to the values they had when the CmpMap was
   created. */
   astSetInvert( map->map1, map->invert1 );
   astSetInvert( map->map2, map->invert2 );

/* If the CmpMap itself has been inverted, invert the component Mappings.
   Also note the order in which the Mappings should be applied if in series. */
   if( !astGetInvert( this ) ) {
      c1 = map->map1;
      c2 = map->map2;
   } else {
      c1 = map->map2;
      c2 = map->map1;
      astInvert( c1 );
      astInvert( c2 );
   }

/* First deal with Mappings in series. */
   if( map->series ) {

/* Get the number of inputs to the two component Mappings. */
      nin1 = astGetNin( c1 );
      nin2 = astGetNin( c2 );

/* Allocate workspace to hold the result of transforming the supplied "at"
   position using the first component. */
      at2 = astMalloc( sizeof( double )*(size_t) nin2 );

/* Transform the supplied "at" position using the first component. */
      astTranN( c1, 1, nin1, 1, at, 1, nin2, 1, at2 );

/* The required rate of change is the sum of the products of the rate of
   changes of the two component mappings, summed over all the output axes
   of the first componment. */
      result = 0.0;
      for( i = 0; i < nin2; i++ ) {

/* Find the rate of change of output "i" of the first component with
   respect to input "ax2" at the supplied "at" position. */
         r1 = astRate( c1, at, i, ax2 );

/* Find the rate of change of output "ax1" of the second component with
   respect to input "i" at the transformed "at2" position. */
         r2 = astRate( c2, at2, ax1, i );

/* If both are good, increment the ryunning total by the product of the
   two rates. Otherwise, break. */
         if( r1 != AST__BAD && r2 != AST__BAD ) {
            result += r1*r2;
         } else {
            result = AST__BAD;
            break;
         }
      }

/* Free the workspace. */
      at2 = astFree( at2 );

/* Now deal with Mappings in parallel. */
   } else {

/* Get the number of inputs and outputs for the lower component Mappings. */
      nin1 = astGetNin( map->map1 );
      nout1 = astGetNout( map->map1 );

/* If both input and output relate to the lower component Mappings, use its
   astRate method. */
      if( ax1 < nout1 && ax2 < nin1 ) {
         result = astRate( map->map1, at, ax1, ax2 );

/* If both input and output relate to the upper component Mappings, use its
   astRate method. */
      } else if( ax1 >= nout1 && ax2 >= nin1 ) {
         result = astRate( map->map2, at + nin1, ax1 - nout1, ax2 - nin1 );

/* If input and output relate to different component Mappings, return
   zero. */
      } else {
         result = 0.0;
      }
   }

/* Reinstate the original Invert flags of the component Mappings .*/
   astSetInvert( map->map1, old_inv1 );
   astSetInvert( map->map2, old_inv2 );

/* Return the result. */
   return result;
}
```
