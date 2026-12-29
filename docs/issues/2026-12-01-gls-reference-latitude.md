# AIPS GLS with a non-zero reference point is read as an oblique SFL

Found by `ast_tester/wcsdiff.py` on 2026-12-01.  Fixed on 2026-12-24: see
[Resolution](#resolution).

## Symptom

`wcsconv/inputs/gls.head` (GLON-GLS, CRVAL 10 5, CRPIX 180.5 90.5, CDELT 0.01) and
`plot/proj/gls-oblique.head` (CRVAL 120 45) give different sky positions in AST
and in wcslib (astropy 8.0, wcslib 8.6):

| header | pixel | AST (lon, lat) rad | wcslib (lon, lat) rad | separation |
| --- | --- | --- | --- | --- |
| gls.head | (360, 180) | (0.1430377978, 0.1028441594) | (0.1430377116, 0.1028871594) | 8.9 arcsec |
| gls-oblique.head | (100.875, 178.33) | (-2.0972, -0.6828) | (4.9681, 0.6113) | 84 degrees |

The difference grows with the reference latitude: 8.9 arcsec at CRVAL2 = 5,
84 degrees at CRVAL2 = 45.

## Cause

`SpecTrans` in `src/fitschan.c` (search "AIPS \"GLS\" projections") rewrites
GLS to SFL and then, in the words of its comment, "modif[ies] the native
latitude at the fiducial point, theta_0, as is done in wcslib function celfix".
The block that would do so is compiled out:

```c
         if( 0 && shifted ) {
```

so AST reads the header as a standard oblique SFL with the celestial reference
point at CRVAL, which rotates the graticule.  AIPS defined GLS as
x = (lon - lon0) cos(lat), y = lat - lat0 with no rotation, and wcslib's
`celfix` implements that by moving theta_0, which is what the disabled code
was written to do.

## History (added 2026-12-02)

The repository history shows the code was disabled in the same commit that
wrote it, and that nothing explains why.

- **2004-08-12**, commit 270785e9: `SpecTrans` first translates `-GLS` to
  `-SFL`, following FITS-WCS paper II section 6.1.4: when the PCi_j
  off-diagonals are zero, move CRPIX on the latitude axis by CRVAL2/CDELT2
  and set CRVAL2 to zero.  This is the AIPS semantics for an unrotated
  image, and it refuses rotated ones.
- **2013-06-12**, commit e4d64825, "Fix support for reading AIPS "GLS"
  projections", released in V7.3.2 with the news line "Fix support for
  reading GLS projections from FITS headers" and the prologue entry "Fix
  support for reading GLS projections, and add support for rotated GLS
  projections".  The CRPIX recipe is removed and replaced by the `celfix`
  approach, which handles rotation: set PV(lon)_0 = 1, PV(lon)_1 = 0,
  PV(lon)_2 = CRVAL2.  The replacement arrives already wrapped in
  `if( 0 && shifted )`.  No comment, commit message or news entry gives a
  reason, and the comment above it still describes the shift as being done.
- Nothing has touched the block since.  The net effect of the 2013 commit
  is therefore that a GLS header with a non-zero reference point, rotated or
  not, has been read as an oblique SFL ever since, including the unrotated
  case the 2004 code handled correctly.

wcslib's `celfix` (`wcsfix.c`, astropy's bundled copy) does for GLS exactly
what the disabled block would: it comments that in the AIPS convention a
non-zero reference latitude "simply translates the reference point to that
latitude", and effects it by setting theta_0 through PVi_0a = 1, PVi_1a = 0
and PVi_2a = CRVAL2.

## Evidence that enabling the block fixes it

Both approaches were emulated by editing the headers before reading them
with AST and comparing with wcslib at three pixels each:

| header | AST as it is | disabled block enabled | 2004 CRPIX recipe |
| --- | --- | --- | --- |
| gls.head (CRVAL2 = 5) | 8.9 arcsec | 0.003 arcsec | 0.003 arcsec |
| gls-oblique.head (CRVAL2 = 45) | 84 degrees | 0.003 arcsec | 0.000 arcsec |

The residual of a few milliarcseconds is not a difference between the two
libraries.  With the block enabled in the library, rather than emulated by
editing the headers, they agree to 3E-10 arcsec for both headers.

## Why it may have been disabled

Two mechanisms are consistent with the code, neither confirmed:

- AST applies PV(lon)_1 and PV(lon)_2 as the fiducial point only when
  PV(lon)_0 is non-zero (`GetFiducialNSC` in `src/fitschan.c`), and a
  non-zero PV(lon)_0 also switches on the IWC origin shift in
  `WcsCelestial`.  The block sets PV(lon)_0 = 1 for that reason, so a
  problem with the combination in 2013 would have been a reason to switch
  it off while shipping the rotated-GLS support; the emulation above shows
  the combination works today.
- The header that prompted the fix may have come from software that writes
  `-GLS` while meaning paper II's SFL, where a non-zero CRVAL2 is an oblique
  graticule; applying the AIPS semantics would then have broken it, and
  disabling the block made that header right at the cost of every true AIPS
  GLS header.

## Suggested resolution

Remove the `0 &&` so the shift is applied, then regenerate the expected
outputs for `wcsconv/inputs/gls.head` and the `plot/proj/gls*` sweep headers
(the wcsconv references, the oracle sections and the plot references all
encode the oblique reading) and run `wcsdiff.py --check`: both rows should
move from `DIFF` to `AGREE`.  If a writer that labels SFL as GLS is a real
concern, a FitsChan attribute in the manner of `CarLin` would let a reader
choose, but the default should be the AIPS semantics, which is what the
code's own comment, the 2004 code, wcslib and the only published definition
all say.

## Resolution

Fixed on 2026-12-24 by enabling the block.  David Berry does not remember why
it was disabled, but thought that a non-standard header may have been the
reason.  A header whose writer misread the standard should not decide how
every other one is read, so no attribute was added to choose between the two
readings.

Removing the `0 &&` was not enough, because the block and the code that writes
headers had faults that the disabled code hid:

- The block looked for `CRVAL` without the version letter, so an alternate GLS
  description would have been given the reference latitude of the primary one.
- If the latitude axis had no `CRVAL`, the longitude would have been used.
- GLS has a second meaning, described [below](#the-other-meaning-of-gls).
  `IRAFFromStore` and `PCFromStore` write any SFL projection as GLS, as they
  should, and such a header would then have been read back as an upright image.
  `SpecTrans` now reads GLS as SFL if the header follows one of those
  conventions.
- A projection read from an AIPS GLS header now has the parameters PV(lon)_0 to
  PV(lon)_2, which `AIPSPPFromStore` ignored.  It now writes the projection as
  GLS, which implies the parameters, if `IsGLS` finds that the native and
  celestial latitudes of the fiducial point are equal, and that LONPOLE and
  LATPOLE do not rotate the graticule.
- If the image is then given another coordinate system it is no longer AIPS GLS,
  but still has these parameters.  FITS-PC and FITS-AIPS++ have no projection
  parameters for the longitude axis, and `PCFromStore` and `AIPSPPFromStore`
  wrote a header for a different projection, as they did for any other image with
  a shifted fiducial point.  They now write nothing if `IsShifted` finds that the
  parameters have an effect.
- If the reference latitude is 90 degrees the default LONPOLE of zero turns the
  graticule through 180 degrees, so `SpecTrans` now sets LONPOLE to 180.
- `ClassTrans` uses GLS for a FITS-CLASS header that has no projection code, but
  `SpecTrans` had noted the codes before calling it, so this was not translated.
  The projection was then a WcsMap of type AST__GLS, which is another name for
  AST__SFL and so has a rotated graticule.  `SpecTrans` now reads the codes again.
- `SkySys` used the code GLS for a WcsMap of type AST__GLS, in every encoding.
  A header with that code would now be read as an upright image, as wcslib
  reads it, so `SkySys` uses SFL.

`AIPSFromStore` and `CLASSFromStore` wrote GLS only if both reference values were
zero, where the two readings are the same, so few images read from an AIPS or
CLASS header could be written in the same form.  They now also use `IsGLS`.  A
FITS-CLASS header for a single spatial pixel has its reference point at that
pixel, so any SFL projection can then be written as GLS.  FITS-WCS paper II
(section 6.1.4) recommends that the AIPS version of GLS not be written, but
these two encodings follow older conventions, which have no other name for it.

`testgls` in `ast_tester/testfitschan.c` compares positions with the AIPS
formula, which is also the one in the CLASS manual, and reads back what each
encoding writes.  `testglssfl` in the same file does this for the other meaning
of GLS, `testshifted` for other images with a shifted fiducial point, and
`testclass` for FITS-CLASS cubes and spectra.  The headers `gls-rotated`,
`gls-alternate` and `sfl-oblique` were added to `wcsconv/inputs`, and all the
GLS rows of `wcsdiff-expected.txt` are now `AGREE`.

If the reference latitude is exactly 90 or -90 degrees the reference longitude
is not defined by the position of the reference point, and the libraries
differ:

| CRVAL2 | AST | wcslib 8.6 |
| --- | --- | --- |
| 90 | agrees with the AIPS formula | 180 degrees from it in longitude |
| -90 | agrees with the AIPS formula | 180 degrees from it in longitude |

Neither case is likely in a real header.  See
`2026-12-24-fiducial-point-at-native-pole.md` for the reason at -90 degrees.
The FITS-WCS header that AST writes for either has LONPOLE = 180, with which
wcslib gives the positions of the AIPS formula.

### The other meaning of GLS

Not all software takes GLS to be the AIPS projection.  To these it is what
FITS-WCS paper II now calls SFL, in which the graticule is rotated if the
reference latitude is not zero:

- IRAF.  `sys/mwcs/wfgls.x` finds the native pole from the reference point, with a
  LONGPOLE of 180 degrees if the reference declination is negative and otherwise
  zero.  `sys/mwcs/wfinit.x` has `gls` in its list of projections, but not `sfl`.
- The draft of paper II that the FITS-PC encoding is based on.  The versions of
  wcslib that implement it, such as the one in SExtractor, have no special
  treatment for GLS.  AST also used the name until paper II changed it.

The two meanings can be distinguished because the AIPS convention has only
`CDELTi` and `CROTAi` to describe the scale and rotation of an image.
`SpecTrans` takes GLS to mean SFL if the header has any `CDi_j`, `CDiiijjj`,
`PCiiijjj` or `CmVALi` keywords.  `PCFromStore` leaves out the elements of the PC
matrix that have their default values, so it now writes one of them whatever its
value if the reference latitude is not zero.  An upright GLS image with a non-zero
reference latitude cannot be described by FITS-IRAF or FITS-PC, and is not
written.

A GLS image from AIPS that was later processed by IRAF also has `CDi_j` keywords.
Nothing in its header shows where it came from, so it is read as IRAF would read
it.

AST and a transcription of the IRAF code agree to 2E-9 arcsec.  wcslib 8.6 does
not make this distinction: `celfix` applies the AIPS definition to every GLS
header, so it differs from AST and from IRAF for one that has `CDi_j` keywords.
