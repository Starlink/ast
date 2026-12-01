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

## Suggested resolution

Either re-enable the shift (and check the sign convention that may have led
to it being disabled), or document in the FitsChan prologue that a GLS header
with a non-zero reference latitude is read as an oblique SFL.  Add the two
headers' expected values to a test either way.  The `wcsdiff` expectations
file records both rows as `DIFF` with this issue in the note.
