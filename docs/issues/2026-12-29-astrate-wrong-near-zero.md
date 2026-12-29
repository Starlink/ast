# astRate can be wrong if the input value is zero or very small

**Status:** open
**Date:** 29 December 2026
**Affects:** `src/mapping.c` (`Rate`), for every class that does not have its own `Rate` method, including CmpMap.

## Summary

`astRate` finds the rate of change of most Mappings numerically.
If the input value is zero, or very small compared with the scale on which the output changes, it can choose an interval so short that the output changes by no more than its rounding error.
The result is then wrong, with no error or warning.
It can be zero.

## Reproducer

```c
const double at[] = { 0.0, 1.0E-3, 1.0, 1000.0 };
AstSpecFrame *vrad = astSpecFrame( "System=VRAD,Unit=m/s,RestFreq=1.420405752 GHz" );
AstSpecFrame *velo = astSpecFrame( "System=VELO,Unit=km/s,RestFreq=1.420405752 GHz" );
AstFrameSet *fs = astConvert( vrad, velo, " " );
for( int i = 0; i < 4; i++ ) {
   printf( "at %g m/s: %.8f\n", at[ i ], astRate( fs, at + i, 1, 1 ) );
}
```

```text
at 0 m/s: 0.00095934
at 0.001 m/s: 0.00000000
at 1 m/s: 0.00100000
at 1000 m/s: 0.00100000
```

The answer should be 0.001 to six figures or more at every one of these velocities.
AST 9.6.0 gives the same values.

With `Unit=m/s` in both Frames the Mapping is a single SpecMap, which has an exact `Rate` method, and the results are right.
The change of unit makes it a CmpMap, which does not (see `2026-12-11-cmpmap-exact-rate.md`).

## Cause

The first interval that `Rate` tries is about `DBL_EPSILON*1E9` (2.2E-7) times the input value, or 2.2E-7 if that is zero.
It then tries larger and smaller ones, and uses the one in which the gradient is most constant.

This Mapping calculates a frequency of about 1.4E9 Hz on the way to a velocity.
A change of 2E-10 m/s in the input is lost in the rounding error of the frequency, so the output is the same at every point of the interval.
The gradient is then zero everywhere in it, and in the next interval too, which `Rate` takes to mean that the Mapping is linear.

At zero, the interval is long enough for the output to change, but only by a few rounding errors.

## Impact

A reference value of zero is common for a velocity axis.
FITS headers are not affected, because `ChainRate` in `src/fitschan.c` applies the chain rule to the parts of the Mapping of a spectral axis.
Programs that call `astRate` themselves are.

## Possible fixes

- Do not accept an interval in which the output changes by less than some multiple of its rounding error, such as `1E4*DBL_EPSILON` times its largest absolute value, unless no longer interval can be used.
  This would not be enough by itself, because here the rounding error arises in an intermediate value that is much larger than the output.
- Do not take a gradient of zero in two intervals to mean that the Mapping is linear until a much longer interval has given zero too.
- Give CmpMap an exact `Rate` method, which would avoid the problem for Mappings like this one.
