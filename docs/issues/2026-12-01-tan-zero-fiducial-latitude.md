# A zero fiducial latitude on a TAN is honoured by wcslib and ignored by AST

Found by `ast_tester/wcsdiff.py` on 2026-12-01.

## Symptom

`wcsconv/inputs/projp-pv.head` (RA---TAN with PROJP0-2 = 0 and PV1_0, PV1_1,
PV1_2 = 0) and `wcsconv/inputs/alt-spectral.head` (RA---TAN on axis 2 with
PV2_1 = PV2_2 = 0) give different skies in the two libraries.  At the
reference pixel of projp-pv AST returns (3.14159, 0.78540) rad, that is
CRVAL, while wcslib returns (0, 0.78540) rad; the two are 90 degrees apart
over the whole image and 13 of 24 sample points are valid in one library
only.

## Cause

FITS-WCS paper II defines PVi_1a and PVi_2a on the longitude axis as the
native longitude and latitude of the fiducial point, (phi_0, theta_0).  Both
headers set them to zero explicitly.  wcslib applies (0, 0), which for a
zenithal projection puts the fiducial point on the native equator, a point
TAN projects to infinity, and derives the celestial rotation from it.  AST's
`WcsMap` for these headers has PV(lon)_1 = PV(lon)_2 = 0 set but reports
`NatLat` as 90 degrees, so the explicit zero is treated as the zenithal
default and the result is a plain TAN.  This is not the PolyTan path: with
no latitude PV terms and no longitude terms above m = 2, `GetUsedPolyTan`
does not select the distorted-TAN convention for either header.

## Suggested resolution

Decide whether a fiducial latitude of exactly zero on a zenithal projection
is to be honoured (paper II), rejected with a warning (it is degenerate for
TAN), or treated as the default as now; make `WcsMap`'s `NatLat` and the
FitsChan prologue agree with the decision; and add these two headers' values
to a C test.  The `wcsdiff` expectations file records both rows as `DIFF`
with this issue in the note.
