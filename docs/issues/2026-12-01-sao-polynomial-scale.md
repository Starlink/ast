# SAO CO polynomial cards move the reference pixel by tens of degrees

Found by `ast_tester/wcsdiff.py` on 2026-12-01.

## Symptom

`wcsconv/inputs/sao-tan.head` is a TAN with CRVAL (180, 45), CRPIX
(1024.5, 1024.5), CDELT 1.111e-4 and SAO polynomial distortion cards
`CO1_1 ... CO1_10`, `CO2_1 ... CO2_10` close to the identity (CO1_2 = 1,
CO2_3 = 1, other terms at most 2.5e-6).

At the reference pixel wcslib, which ignores the CO cards, returns
(3.1388, 0.7874) rad, that is CRVAL.  AST returns (-0.9820, 0.5557) rad,
about 136 degrees of longitude and 13 degrees of latitude away, and at pixel
(1, 1) the two differ by a similar amount.

## What is known

AST implements the SAO convention and wcslib does not, so a difference is
expected.  Its size is not: near-identity polynomial coefficients should
move the reference pixel by at most a few arcseconds, unless the SAO
convention scales its coefficients in units (pixels, arcseconds) that make
these particular values large, or the fixture's coefficients were never
meant to be physical.  Either way the result should be checked against the
SAO definition (Mink's `wcstools`, the `CO` polynomial in
`platepos.c`) with these coefficients.

## Suggested resolution

Evaluate the SAO polynomial for pixel (1024.5, 1024.5) by hand or with
wcstools and compare with AST's output.  If AST is right, note in the
fixture that the coefficients are deliberately unphysical.  If not, fix the
scaling in `src/fitschan.c`'s SAO handling.
