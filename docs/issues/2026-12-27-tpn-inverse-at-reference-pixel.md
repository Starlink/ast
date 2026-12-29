# The reference pixel of a TPN image can have a bad inverse

**Status:** open
**Date:** 27 December 2026
**Affects:** `wcslib/tpn.c` (`astTPNfwd`).

## Summary

`astTPNfwd` inverts the TPN polynomial with Newton's method, and stops when each step is no more than 1e-5 of the coordinate it changes.
At the reference pixel both coordinates should be zero, so the limit is then a fraction of a rounding error, and may never be met.
After 50 steps the function gives up, and the sky position of the reference pixel transforms to a bad pixel position.

It needs an unusual header.
The polynomial must have a constant term (`PVi_0`), and cross terms (`PVi_2`) that are not small compared with the linear ones.

## Reproducer

```text
CTYPE1  = 'RA---TPN'
CTYPE2  = 'DEC--TPN'
CRPIX1  = 50.0
CRPIX2  = 40.0
CDELT1  = -0.5
CDELT2  = 0.5
CRVAL1  = 10.0
CRVAL2  = 50.0
RADESYS = 'ICRS'
PV2_1   = 1.0
PV1_0   = 1.0
PV1_1   = 20.0
PV1_2   = 35.0
```

Pixel positions transformed to the sky and back, on macOS (aarch64) at `9b6bbab0`:

```text
(50, 40)                     -> (11.555342, 49.989603) -> bad
(50.000000001, 40.000000001) -> (11.555342, 49.989603) -> (50.000000001, 40.000000001)
(51, 41)                     -> (23.127961, 49.753463) -> (51, 41)
```

The result depends on the last bits of the arithmetic, so the same header may work on another platform or with another version of AST.
At `591b351c` this one gives a good position, but 258 of 2000 headers with random coefficients (`PVi_0` up to 1, `PVi_2` up to 0.5) do not.

## How often it happens

Each row is 2000 headers with random coefficients, and `PVi_1` within 1% of 1.

| Constant terms up to | Cross terms up to | Reference pixel bad |
| ---: | ---: | ---: |
| 0 | 2 | 0 |
| 1 | 0.01 | 1 |
| 1 | 0.5 | 240 |
| 1 | 2 | 590 |
| 1 | 40 | 58 |
| 0.001 | 40 | 46 |

A pixel 0.0001 away was never bad.
None of 16 000 headers with coefficients like those SCAMP writes (`TPV` or `TPN`, constant terms up to 0.1 degrees, cross and higher terms up to 0.01) had a bad reference pixel.

## Cause

The test is

```c
if( fabs(dx) <= tol*fabs(x) && fabs(dy) <= tol*fabs(y) ) {
```

The position being matched, `xi`, is equal to the constant term but for a rounding error of about 1e-16, so the solution is about 1e-17 rather than zero.
The step is found from `f - xi`, which can only be a multiple of the rounding error of the constant term.
Often it is exactly zero after one step, and the test is met.
But if the products with the cross terms round the other way, it changes between values of about that size for ever, and `dx` is as large as `x`.

## Possible fix

Also accept a step that is negligible compared with the positions, for instance

```c
if( fabs(dx) <= tol*fabs(x) + eps && fabs(dy) <= tol*fabs(y) + eps ) {
```

with `eps` equal to `4*DBL_EPSILON*prj->r0`, which is 5e-14 degrees.
In a trial of `astTPNfwd` by itself, with constant terms up to 1 and cross terms up to 2, this reduced the failures at the reference pixel from 2467 to 2 in 20 000.
Results elsewhere in the image did not change.
