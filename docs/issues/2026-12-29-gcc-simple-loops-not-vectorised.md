# GCC does not vectorise the loops of the simplest Mappings

**Status:** open
**Date:** 29 December 2026
**Affects:** the `Transform` functions in `src/matrixmap.c` (diagonal matrices), `src/shiftmap.c`, `src/winmap.c` and `src/zoommap.c`.

## Summary

These Mappings scale or shift each axis, and take special action for bad values.
Clang turns their loops into vector instructions, but GCC does not, because it must assume that the multiplication or addition could cause a trap.
The option `-fno-trapping-math` removes that restriction.
With it, GCC 16 makes these Mappings about 1.75 times faster on an Apple M1 Ultra, and the results are the same to the last bit.

It would also remove the branch that is taken for every value, which may be what makes the time for a diagonal MatrixMap erratic on an AMD EPYC 9555.

## Cause

The loop for a diagonal matrix is typical.

```c
for( point = 0; point < npoint; point++ ){
   val = *(indata++);
   if( val != AST__BAD ){
      *(outdata++) = diag_term*val;
   } else {
      *(outdata++) = AST__BAD;
   }
}
```

A vector version has to do the multiplication for every value, and then select the bad value where it is needed.
By default GCC will not multiply by a value that the source says is not used, because that could raise a floating point exception.
`-fopt-info-vec-all` reports "not vectorized: unsupported control flow in loop".

Writing the loop with the multiplication outside the test, and a conditional expression to select the result, is not enough.
GCC 16 gives the same report for it.

## Measurements

Two builds of version 9.7.0 with GCC 16 (`-O3`) were compared on an M1 Ultra, one with `-fno-trapping-math` for the whole library.
Times are nanoseconds for each point, for 65536 points with two axes, from `bench_survey`.

| Mapping | Default options | `-fno-trapping-math` | Times faster |
| --- | ---: | ---: | ---: |
| MatrixMap, diagonal | 0.649 | 0.372 | 1.7 |
| ShiftMap | 0.657 | 0.348 | 1.9 |
| WinMap | 0.659 | 0.373 | 1.8 |
| ZoomMap | 0.650 | 0.377 | 1.7 |

The time for a single point does not change.
The two builds gave the same bits for all four Mappings, in both directions, for 5000 positions that included bad values, NaNs, infinities and values that overflow.

The same was not found in any other `Transform` function of the classes that were checked, which included GrismMap, LutMap, PcdMap, PermMap, SpecMap, TimeMap, UnitNormMap and WcsMap.

On an EPYC 9555 with GCC 11.5, a diagonal MatrixMap took between 0.64 and 0.92 nanoseconds in most runs, but between 2.4 and 3.7 in 4 runs out of 15.
The same source took 0.92 in nearly every run of version 9.6.0.
Branch prediction is the likely cause, but this has not been proved.
An EPYC 7713 and an EPYC 7702P, with the same compiler, do not show this: they took about 1.3 nanoseconds with both versions.
The option has not been tried on any of these computers, or on any other x86-64 processor.

## Impact

The gain is small for an image with a projection, which takes 30 nanoseconds or more for each point.
It matters most for Mappings that are linear, such as those between two images with the same projection, or for the axis of a spectrum.

## Possible fixes

- Compile the four files with `-fno-trapping-math`, if the compiler accepts it.
  `src/vmath.c`, `src/vpoly.c` and `src/vspline.c` already use it, through `AST_VMATH_FLAGS` in `CMakeLists.txt` and `VMATH_CFLAGS` in `configure.ac`.
  Those also contain `-ffp-contract=off`, which would change the last digits of a WinMap and of a MatrixMap with a full matrix on ARM processors, so the four files need the one option by itself.
- Put one loop that scales and shifts an axis in `src/vmath.c`, and use it for all four classes.
  It would then be compiled for AVX2 and AVX-512 as well, but the last digits of a WinMap could change on ARM processors, for the same reason.

The first is simpler.
Whichever is chosen should be timed on an EPYC processor before and after, by running `bench_survey -r 20 -t MatrixMap_diagonal` at least ten times.
