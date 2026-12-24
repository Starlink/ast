# The default LONPOLE ignores the native longitude of the fiducial point

Found by `ast_tester/wcsdiff.py` on 2026-12-24.

## Symptom

`wcsconv/inputs/fiducial-defpole.head` (RA---SFL with PV1_0 = 1, PV1_1 = 20
and PV1_2 = 35, and no LONPOLE) gives positions that differ from those of
wcslib by up to 2.1 degrees over an image 20 degrees across.  The two agree at
the reference pixel, so the difference is a rotation about it.

## Cause

The FITS Standard 4.0, section 8.3, gives the default of LONPOLEa as phi_0 if
delta_0 >= theta_0, and phi_0 + 180 degrees otherwise, where phi_0 is the
native longitude of the fiducial point: "Normally, phi_0 is zero unless a
non-zero value has been set for PVi_1a, which is associated with the
longitude axis."  wcslib does this.  FITS-WCS paper II section 2.2 gives plain
0 and 180 degrees, without considering a non-zero phi_0.

`WcsNatPole` in `src/fitschan.c` uses 0 or pi without adding phi_0.  With
LONPOLE = 0 added to the header, which is the value AST assumes, wcslib gives
AST's positions to 5E-14 degrees.

`SkyPole` uses the same defaults to decide whether to write LONPOLE:

- for a non-zenithal projection it leaves LONPOLE out when it is 0 or 180, so
  another reader takes the default to be phi_0 or phi_0 + 180;
- for a zenithal projection it writes LONPOLE only if PVi_3 was set in the
  WcsMap, so a header read without LONPOLE is written without one.

AST reads its own headers consistently, as both functions make the same
assumption.  Only a header with a non-zero PVi_0 and a non-zero PVi_1 is
affected.

The other `fiducial-*` headers with a non-zero PVi_1 give LONPOLE or PVi_3, so
they do not depend on the default.

## Fix

Not fixed.  Adding phi_0 to the default in both functions would follow the
Standard.  A native dump holds the rotation itself, so existing dumps would
not change meaning, but a FITS header that AST wrote without LONPOLE for such a
projection would then be read differently.

## Related

`2026-12-01-tan-zero-fiducial-latitude.md` suggests using PVi_1 and PVi_2
whenever they are set, not only when PVi_0 is non-zero.  That would make this
default matter for more headers, so the two are best changed together.
`2026-12-01-gls-reference-latitude.md` is not affected: the GLS translation
sets PVi_1 to zero.
