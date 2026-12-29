# The default LONPOLE ignores the native longitude of the fiducial point

Found by `ast_tester/wcsdiff.py` on 2026-12-24.  Fixed on 2026-12-28: see
[Resolution](#resolution).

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

Only a header with a non-zero PVi_0 and a non-zero PVi_1 is affected.

`SkyPole` used the same defaults to decide whether to write LONPOLE, so AST read
its own headers consistently, but another reader took the default to be phi_0
or phi_0 + 180.  It now always writes LONPOLE if phi_0 is not zero, so only the
reading of headers is affected.

The other `fiducial-*` headers with a non-zero PVi_1 give LONPOLE or PVi_3, so
they do not depend on the default.

## Suggested resolution

Adding phi_0 to the default in `WcsNatPole` would follow the
Standard.  A native dump holds the rotation itself, so existing dumps would
not change meaning, but a FITS header that an older version of AST wrote without
LONPOLE for such a projection would then be read differently.

## Related

`2026-12-01-tan-zero-fiducial-latitude.md` suggests using PVi_1 and PVi_2
whenever they are set, not only when PVi_0 is non-zero.  That would make this
default matter for more headers, so the two are best changed together.
`2026-12-01-gls-reference-latitude.md` is not affected: the GLS translation
sets PVi_1 to zero.

## Resolution

Fixed on 2026-12-28.  `WcsNatPole` and `SkyPole` now add phi_0 to the default, as
the Standard says.  PVi_1 and PVi_2 are now used when PVi_0 is not set, so the
default matters for those headers too (see
`2026-12-01-tan-zero-fiducial-latitude.md`).

`SkyPole` still writes LONPOLE whenever phi_0 is not zero, because software that
follows paper II rather than the Standard takes a different default.  The
exception is a zenithal projection whose fiducial point is the native pole.  Its
longitude then has no effect other than on the default LONPOLE, so
`CelestialAxes` leaves out PVi_1, and all software has the same default.

`fiducial-defpole.head` is now `AGREE`, and `fiducial-defpole180.head` was added for
a reference latitude south of theta_0, where the default is phi_0 + 180 degrees.
