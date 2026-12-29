# The reference pixel of a SIP header moves when it is written

**Status:** fixed on 28 December 2026. See [Resolution](#resolution).
**Date:** 24 December 2026
**Affects:** `src/fitschan.c` (`SIPIntWorld`).

## Summary

When a FrameSet with a SIP distortion is written, `CRPIXi` is found with the inverse of the distortion, which is only an approximation.
The reference pixel in the new header is therefore not the original one, and every position in the image moves with it.

## Evidence

`sip.head` and `sip2.head` in `ast_tester/fixtures/wcsconv/inputs` both have `CRPIX1 = 128` and `CRPIX2 = 128`.

| | Axis 1 | Axis 2 |
| --- | --- | --- |
| `CRPIXi` written | 127.993456 | 127.991675 |
| Shift of `CRPIXi` | -0.006544 | -0.008325 |
| `AP_0_0` and `BP_0_0` written | -0.0065437 | -0.0083252 |

The shift is equal to the constant term of the inverse polynomial.
Sky positions given by the new header differ from the original ones by up to 0.0107 of a pixel over the 256 by 256 pixels of the image.
`sip-3d.head` and `sip-3d-swap.head` behave in the same way.

The shift is as large as the constant term of the forward polynomial, if it has one.
A header with `CRPIX1 = 50`, `A_0_0 = 5` and `A_2_0 = 0.0001` is written with `CRPIX1 = 44.997503` and still has `A_0_0 = 5`, so every position moves by about 5 pixels.

## Cause

`SIPIntWorld` transforms the origin of intermediate world coordinates to pixel coordinates with the inverse of the whole Mapping, which includes the inverse polynomial.
That polynomial has been fitted to the forward one, and does not take the origin exactly to the origin.
The forward polynomial has no error at that point.

`2026-12-01-sip-replacement-inverse.md` describes why the fitted inverse is less accurate than intended.
A better fit would reduce this error but not remove it.

## Possible fix

Use the position given by the inverse only as a first estimate, and correct it with the forward transformation until it maps to the origin.
The forward transformation is exact, so a few steps of Newton's method are enough.

## Resolution

`SIPIntWorld` now finds `CRPIXi` with the exact inverse of the distortion, which `SIPMapping` provides since the change described in `2026-12-01-sip-replacement-inverse.md`.
A header is therefore written with the reference pixel that it was read with: 128 for `sip.head` and `sip2.head`, and 50 for the example with `A_0_0 = 5`.
Sky positions given by the new headers differ from the original ones by less than 1E-9 of a pixel.

A distortion that has no linear terms was not written at all, because its inverse could not be found at the reference point.
It is now written, and `testfitssip` has cases for it.

The constant and linear terms of a distortion are moved into `CRPIXi` and the CD matrix when a header is written, since the SIP convention does not allow them.
This used to be done only if the inverse was found by iteration.
`AnalysePoly` now also does it for a distortion that has an inverse polynomial, which it changes to match.
