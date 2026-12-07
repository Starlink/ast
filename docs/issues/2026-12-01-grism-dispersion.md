# WAVE-GRI ignores the reference pixel

Found by `ast_tester/wcsdiff.py` on 2026-12-01; resolved on 2026-12-07 by pull request 101.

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

## Resolution

Pull request 101 (`u/timj/grism-gra-tests`) fixed it.  Terms smaller than
1e-12 in a WinMap, ShiftMap, ZoomMap or MatrixMap were treated as zero by
astSimplify, so it removed the shift that places the reference pixel of an
axis in SI units; the terms are now compared with a relative tolerance.  The
same pull request gives this fixture's PV1_0 a physical ruling density and
finds the scale of a grism axis analytically rather than by numerical
differentiation.

With the branch rebased onto master on 2026-12-07 and the header's oracle
sections regenerated, `wcsdiff.py` classifies `wcsconv/inputs/grism.head` as
`AGREE`: the forward wavelengths differ from wcslib's by 2.1e-16 relative and
the inverse pixels by 1.2e-12 px.

The same run classified the five grating headers the pull request adds under
`wcsconv/inputs/`.  The three `AWAV-GRA` headers (`awav-gra-coude`,
`awav-gra-hydra`, `awav-gra-mars`), which are the KPNO examples of Paper III,
agree with wcslib to 7e-12 px.  `awav-gri` and `wave-gra` are `DIFF` by
6.5e-7 relative, 0.0025 px at the ends of the array: in each the axis is in
one medium and the grism works in the other, so the chain converts between air
and vacuum wavelength, and AST uses the IUGG (1999) refractive index of Paper
III eq. (65) where wcslib's `spx.c` uses the Edlén (1953) index.  Both rows
carry that note in `oracle/wcsdiff-expected.txt`, and
`fixtures/oracle/README.md` records the comparison with an independent
implementation of the paper's equations.
