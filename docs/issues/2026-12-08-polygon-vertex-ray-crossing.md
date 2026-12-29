# Polygon Transform misclassifies points on the line from its reference point through a vertex

**Status:** open
**Date:** 8 December 2026
**Affects:** `src/polygon.c` (`Transform`), `src/frame.c` (`LineCrossing`); `astTran<X>`, `astPointInRegion` and `astMask<X>` applied to a Polygon in a basic Frame.

## Summary

A Polygon decides whether a point is inside it by counting how many edges the line from a cached interior reference point to the test point crosses.
When that line passes through a vertex, the crossing belongs to the end of one edge and the start of the next.
`LineCrossing` counts a crossing within the half-open interval `[start, end)` of each edge, so in exact arithmetic the vertex is counted once and the parity is right.
The line directions are unit vectors, whose components are not exactly representable, and the rounding in the crossing distances can place the crossing just before the end of the first edge or just before the start of the second.
The vertex is then counted twice or not at all, and a point well outside the Polygon is reported inside, or the reverse.

## Demonstration

This uses only the public C API.
The triangle has vertices (7.5, 4.5), (55.5, 4.5) and (7.5, 52.5).
Its cached reference point is (19.5, 16.5), the midpoint of the widest perpendicular that `Polywidth` finds, and the line from there through the vertex (55.5, 4.5) continues through (60, 3), (63, 2), (66, 1) and (69, 0), all of which lie outside the triangle.

```c
#include <stdio.h>
#include "ast.h"

int main( void ) {
   const double v[ 2 ][ 3 ] = { { 7.5, 55.5, 7.5 }, { 4.5, 4.5, 52.5 } };
   const double px[ 5 ] = { 60.0, 63.0, 69.0, 60.0, 61.0 };
   const double py[ 5 ] = { 3.0, 2.0, 0.0, 3.5, 3.0 };
   double tx[ 5 ], ty[ 5 ];
   int status = 0, i;

   astWatch( &status );
   astBegin;
   AstPolygon *tri = astPolygon( astFrame( 2, " " ), 3, 3, (const double *) v,
                                 NULL, " " );
   astTran2( tri, 5, px, py, 1, tx, ty );
   for( i = 0; i < 5; i++ ) {
      printf( "(%g,%g) is %s\n", px[ i ], py[ i ],
              tx[ i ] != AST__BAD ? "inside" : "outside" );
   }
   astEnd;
   return status != 0;
}
```

Output on x86-64:

```
(60,3) is inside
(63,2) is inside
(69,0) is inside
(60,3.5) is outside
(61,3) is outside
```

On an ARM processor, where the compiler uses fused multiply-adds, all five are classified correctly.
Other polygons fail there instead.
In a test of 10,000 points in each of 3882 random triangles, 6 of the triangles had a point on the wrong side on ARM and 8 on x86-64.

The first three points are outside the triangle but on the line through the vertex; the last two are their neighbours and are classified correctly.
`astPointInRegion` gives the same answers, since it uses the same Transform method.
A square with vertices (0, 0), (10, 0), (10, 10) and (0, 10) classifies points on the extended diagonals, such as (12, 12), correctly, because every quantity in that calculation is exactly representable.

## Cause

`Transform` in `src/polygon.c` builds a line from `this->in` to the test point with `astLineDef`, then calls `astLineContains` and `astLineCrossing` for each edge and takes an even number of crossings to mean inside.
`LineCrossing` in `src/frame.c` solves `start1 + t1.dir1 = start2 + t2.dir2` and reports a crossing when `0 <= t1 < length1` and `0 <= t2 < length2`.
Repeating that arithmetic in double precision for the test point (60, 3) gives, for the edge from (7.5, 4.5) to (55.5, 4.5), `t2 = 48.0` with `length2 = 48.0`, which is the end point and is rightly excluded, and for the edge from (55.5, 4.5) to (7.5, 52.5), `t2 = -3.97E-15`, which should be the start point and be included but is excluded.
No edge is counted, and the point is reported inside.
Which way the rounding falls depends on the coordinates, so for other polygons the vertex is counted twice instead, with the same effect on the parity.

## Impact

Any `astTran<X>` or `astPointInRegion` call on a Polygon can misclassify a point that is collinear, to within rounding, with the reference point and a vertex.
`astMask<X>` is affected for such a point when it lies inside the bounding box that `Mask<X>` computes from the Polygon; a point outside that box is never passed to Transform.
In the triangle above the misclassified pixel centres lie outside the box, so the mask is right and `astTran2` is wrong, which is why `ast_tester/testmaskboundary.c` does not compare the two for the triangle at scale 10.
Polygons on the sky use the SkyFrame `LineCrossing`, which has its own tolerances and has not been examined.

## Possible fixes

Count a crossing at a vertex by the side of the test line that the other end of each edge lies on, so that an edge is counted when its two ends lie strictly on opposite sides of the line, and a vertex exactly on the line is counted once whichever way the rounding falls.
Alternatively, when a crossing distance lies within a small tolerance of zero or of the edge length, repeat the count from a second reference point, such as the midpoint of the line from `this->in` to the test point if that is inside, and accept the result only when the two agree.
Either change belongs in `Transform` in `src/polygon.c` or in `LineCrossing` in `src/frame.c`, with a regression test using the triangle above and a non-convex Polygon whose vertex lines cross pixel centres inside its bounding box, so that `astMask<X>` is covered as well.
