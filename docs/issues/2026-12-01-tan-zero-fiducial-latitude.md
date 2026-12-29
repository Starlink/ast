# A zero fiducial latitude on a TAN is honoured by wcslib and ignored by AST

Found by `ast_tester/wcsdiff.py` on 2026-12-01.  Fixed on 2026-12-28, except that
AST deliberately ignores a theta_0 of zero in the cases described here: see
[Resolution](#resolution).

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

## Why AST does this (added 2026-12-02)

The rule is deliberate, dates from 2004, and was recorded as a correction.

**What the paper says.**  FITS-WCS paper II section 2.5 (Calabretta &
Greisen 2002, from the arXiv source of the paper): "We therefore reserve
keywords PVi_1a and PVi_2a attached to longitude coordinate i to specify
phi_0 and theta_0 respectively."  The offset is a separate option: "The
operation is controlled by the value of PVi_0a attached to longitude
coordinate i; the offset is to be applied only when this differs from its
default value of zero."  Nothing makes PVi_1a and PVi_2a conditional on
PVi_0a.  Section 2.6 adds: "We recommend that FITS writers include the
PVi_1a, PVi_2a, PVi_3a, and PVi_4a cards in the header, even if only to
denote the correct use of the default values."  wcslib implements the paper
literally: `celset` (`cel.c`) takes phi_0 and theta_0 from PVi_1a and
PVi_2a whenever they are given and uses them for the native-to-celestial
rotation, and applies the (x_0, y_0) offset only when PVi_0a is non-zero.

**What AST does.**  `GetFiducialNSC` in `src/fitschan.c` uses PV(lon)_1 and
PV(lon)_2 only when PV(lon)_0 is non-zero; otherwise the fiducial point is
the projection's fixed reference point (`NatLon`, `NatLat`).  So PV(lon)_0
switches on the whole user-specified construct, not just the offset.

**How it came to be.**  The `src/wcsmap.c` history shows the support being
worked out after the paper appeared: 4-JUN-2003 "Changed to allow a
user-specified fiducial point to be stored in projection parameter PVi_1
and PVi_2 for the longitude axis"; 23-SEP-2003 "Changed so that the NatLat
and NatLon attributes refer to the fixed values for the projections defined
in FITS-WCS paper II, rather than the user-defined values".  Then the
`src/fitschan.c` entry of 17-AUG-2004 (commit 5ace3a7f, no commit message):
"Correct GetFiducialNSC so that the stored values for longitude parameters
1 and 2 are ignored unless the value of parameter 0 is not zero."  Before
that commit `GetFiducialNSC` read PV(lon)_1 and PV(lon)_2 unconditionally,
as the paper says.

The word "correct" and the code around it say why.  The PROJP translation
in `SpecTrans`, from the same period, carries this comment: "Some people
produce headers with both PROJP and PV.  Even worse, the PROJP and PV values
are sometimes inconsistent.  In this case we trust the PV values rather
than the PROJP values, but only if the PV values are not obviously incorrect
for some reason.  In particular, we check that, if either PVi_1 or PVi_2
(where i = longitude axis) is present, then PVi_0 is also present."  Real
headers of the time carried PV terms on the longitude axis that were not
paper II fiducial points: the draft of paper II had defined a TAN with
polynomial correction terms held in PVi_m on both axes (AST keeps it as the
TPN projection; `WcsCelestial` describes it as "the old TAN with correction
terms projection which was removed from the final version of the FITS-WCS
paper II"), and such headers have PV1_1 = 1 and PV1_2 = 0 as linear
coefficients.  Read as (phi_0, theta_0) = (1 deg, 0 deg) they would wreck
every such image.  A non-zero PV(lon)_0, which the paper's own examples of
the feature set (and which `celfix` sets for GLS), became AST's signature
that a header means the paper II construct.  The paper also says the
construct "by itself ... lacks utility" without the offset, which makes
"no offset requested, so no user-specified fiducial point" a defensible
reading, though not the paper's.

**Consequences today.**  `GetUsedPolyTan` catches the polynomial headers
that have latitude PV terms or longitude terms above m = 4; the gate in
`GetFiducialNSC` still protects a TAN with only PV1_1 and PV1_2, at the cost
of ignoring a genuine paper II fiducial point whose writer did not set
PVi_0a.  The two headers here are the second case, and so is any header that
followed section 2.6's recommendation to write the PV cards with explicit
values.  It is also why the GLS translation (see
`2026-12-01-gls-reference-latitude.md`) sets PV(lon)_0 = 1.

## Suggested resolution

Honour PV(lon)_1 and PV(lon)_2 whenever they are set and the projection is
not TPN, as the paper says and wcslib does, keeping the PV(lon)_0 test only
for the offset; and decide separately how to treat a theta_0 for which the
projection is undefined (zero for a zenithal projection), where a warning
seems right.  The risk is a draft-era TAN header carrying only PV1_1 and
PV1_2; `GetUsedPolyTan` could treat PV1_1 = 1 with PV1_2 = 0 on a TAN as
that convention.  Make `WcsMap`'s `NatLat` and the FitsChan prologue agree
with the decision, and add these two headers' values to a C test.  The
`wcsdiff` expectations file records both rows as `DIFF` with this issue in
the note.

## Resolution

Decided and fixed on 2026-12-28.  `GetFiducialNSC` now uses PV(lon)_1 and
PV(lon)_2 whenever they are set, as the paper says and wcslib does, and PV(lon)_0
only controls the offset.

`IgnoreFiducial` describes the one exception.  Both parameters are ignored if
theta_0 is zero, PV(lon)_0 is zero or not set, and the reference point of the
projection is the native pole.  Such a header, taken literally, has CRPIX 90
degrees from the position given by CRVAL.  That is not useful, whereas headers do
exist in which every projection parameter is zero, or in which PV(lon)_1 = 1 and
PV(lon)_2 = 0 are the coefficients of a polynomial with no distortion.
`CheckFiducial` issues a `BadPV` warning and clears the parameters, so that they are
not written to another header that wcslib would then read differently.

The exception does not depend on the type of projection beyond its reference
point, so it includes all the zenithal projections.  If theta_0 is zero in any
other projection the parameters are used.

`projp-pv.head` and `alt-spectral.head` therefore remain `DIFF`, by design.
`fiducial-nopv0.head` (SFL) and `fiducial-nopv0-tan.head` (TAN) were added, with
values that are used, and are `AGREE`.  Before the change they were 40 and 30
degrees from the positions given by wcslib.
