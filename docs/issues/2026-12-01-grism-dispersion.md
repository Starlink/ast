# WAVE-GRI ignores the reference pixel

Found by `ast_tester/wcsdiff.py` on 2026-12-01.

## Symptom

`wcsconv/inputs/grism.head`:

```
CTYPE1 = 'WAVE-GRI'   CRVAL1 = 5.000E-07   CRPIX1 = 50.0   CDELT1 = 1.000E-10
CUNIT1 = 'm'          PV1_0 = 3.000E-06    PV1_1 = 1       PV1_2 = 0.0
```

Every forward row of the header oracle satisfies, to 1e-22 m,

    AST wavelength = CRVAL1 + p * CDELT1

where `p` is the pixel coordinate itself, while wcslib (8.6) gives

    wcslib wavelength = CRVAL1 + (p - CRPIX1) * CDELT1

so the two are exactly 50 pixels, one CRPIX1, apart on every row: at pixel 1
AST gives 5.001e-07 m and wcslib 4.951e-07 m.  The inverse section shows the
same 50.000 px offset on every row.

## Cause

Both libraries treat these grism parameters as a linear dispersion (with
PV1_2 = alpha = 0 and the default refractive terms the grism relation
collapses to its linear part), so the optics agree.  What AST loses is the
CRPIX1 shift: on an axis in metres the shift and scale terms of the chain are
of order 1e-7 and 1e-10, and a simplification that treats terms below 1e-12
as zero removes the shift that places the reference pixel (see below).

## Likely already fixed

Pull request 101 (`u/timj/grism-gra-tests`, open on 2026-12-01) carries a fix
whose description matches this symptom exactly: terms smaller than 1e-12 in a
WinMap, ShiftMap, ZoomMap or MatrixMap were treated as zero by astSimplify,
so it could remove the shift that places the reference pixel of an axis in SI
units.  A wavelength axis in metres with CDELT1 = 1e-10 is such an axis.  The
same pull request changes this fixture's PV1_0 to a physical ruling density.

## Suggested resolution

Merge pull request 101, regenerate this header's oracle sections, and run
`wcsdiff.py --check`: the row should change from `DIFF` to `AGREE`, the check
will report the class change, and the expectations file is then updated.  If
the row stays `DIFF`, the chain for a WAVE-GRI axis in `src/fitschan.c` and
`src/grismmap.c` needs a second look.
