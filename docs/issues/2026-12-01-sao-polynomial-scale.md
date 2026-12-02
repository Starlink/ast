# SAO CO polynomial cards: AST matches wcstools; the fixture is unphysical

Found by `ast_tester/wcsdiff.py` on 2026-12-01; resolved on 2026-12-02.

## Symptom

`wcsconv/inputs/sao-tan.head` is a TAN with CRVAL (180, 45), CRPIX
(1024.5, 1024.5), CDELT 1.111e-4 and SAO polynomial distortion cards
`CO1_1 ... CO1_10`, `CO2_1 ... CO2_10` with CO1_2 = 1, CO2_3 = 1 and the
remaining terms at most 2.5e-6.

At the reference pixel both libraries return CRVAL.  Away from it they part
company: at pixel (2048, 2048) wcslib, which ignores the CO cards, returns
(3.1388, 0.7874) rad, while AST returns (-0.9820, 0.5557) rad, 88 degrees
away, and pixel (1, 1) differs by a similar amount.

## What the investigation found

wcstools (Doug Mink; `wcsinit.c` and `platepos.c`, read from the copy of
wcstools 3.8.7 in Caltech-IPAC/Montage) switches a header carrying `CO1_1`
to its PLATE model.  `platepos()` forms `x`, `y` as pixel offsets from CRPIX,
evaluates the polynomial with coefficients indexed constant, x, y, x^2, y^2,
xy, x^3, y^3, x^2y, xy^2, r^2, xr^2, yr^2, treats the result as standard
coordinates xi, eta **in degrees**, and deprojects them about CRVAL with the
tangent-plane relations of the DSS `amdpos` code.  CDELT and the CD matrix
play no part.

AST's `SAOTrans` in `src/fitschan.c` maps the same coefficients onto TPN
PV terms, folding the r^2, xr^2 and yr^2 terms into the quadratic and cubic
PV terms, and marks CDELT, CD and CROTA as used so that the polynomial's own
scale is not applied twice; the FITS-WCS header it writes back has
CDELT = 1.  A Python port of `platepos()` with this header's coefficients
gives:

| pixel | xi, eta (deg) | wcstools | AST |
| --- | --- | --- | --- |
| (1024.5, 1024.5) | 0, 0 | (180.00000, 45.00000) | (180.00000, 45.00000) |
| (1025.5, 1024.5) | 1, 0 | (181.41393, 44.99127) | (181.41393, 44.99127) |
| (1, 1) | -1022.69, -1023.48 | (126.76981, -28.15274) | (126.76981, -28.15274) |
| (2048, 2048) | 1026.46, 1026.73 | (303.73602, 31.84087) | (303.73602, 31.84087) |

AST reproduces wcstools to the fifth decimal at every point.  The large
displacements are the fixture's doing: CO1_2 = 1 is a plate scale of one
degree per pixel, so the image corners sit more than 1000 degrees from the
tangent point and wrap around the sky.  A real SAO plate solution has CO1_2
of order the pixel scale in degrees, 1e-4 here.

## Resolution

No defect in AST.  wcslib has no SAO plate model, so the `wcsdiff` row stays
`DIFF` by convention.  The fixture could carry a comment that its
coefficients are not physical, or a realistic scale could be substituted
when its references are next regenerated; neither is needed for the tests
it serves.
