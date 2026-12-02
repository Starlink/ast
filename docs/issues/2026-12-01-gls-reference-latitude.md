# AIPS GLS with a non-zero reference point is read as an oblique SFL

Found by `ast_tester/wcsdiff.py` on 2026-12-01.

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

The 3 milliarcsecond residual is a separate small difference between the
two libraries' SFL deprojection and is not what the disabled block is about.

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
