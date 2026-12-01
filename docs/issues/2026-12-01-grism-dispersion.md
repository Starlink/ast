# WAVE-GRI disagrees with wcslib by one per cent

Found by `ast_tester/wcsdiff.py` on 2026-12-01.

## Symptom

`wcsconv/inputs/grism.head`:

```
CTYPE1 = 'WAVE-GRI'   CRVAL1 = 5.000E-07   CRPIX1 = 50.0   CDELT1 = 1.000E-10
CUNIT1 = 'm'          PV1_0 = 3.000E-06    PV1_1 = 1       PV1_2 = 0.0
```

At pixel 1 AST gives 5.001e-07 m and wcslib (8.6) gives 4.951e-07 m, a
relative difference of 0.0101.  wcslib's value equals the linear
extrapolation CRVAL1 + (1 - CRPIX1) CDELT1 exactly; AST's value is one
pixel step on the other side of CRVAL1.

## What is known

With PV1_2 (alpha) = 0, PV1_3 (n_r) defaulting to 1 and the remaining
parameters zero, FITS-WCS paper III's grism relation degenerates so that the
intermediate coordinate and the wavelength are related by the linear
dispersion alone; wcslib's result is consistent with that.  AST's `GrismMap`
produces a strongly non-linear relation for the same parameters.  Either the
two implementations read the parameters differently (for instance which of
PV1_0 and PV1_1 is the grating constant and which the order), or one of
them mishandles this degenerate parameter set.  The fixture's parameters are
not physically meaningful (G = 3e-6 lines per metre), so the header exercises
parsing rather than optics.

## Suggested resolution

Work the paper III grism equations by hand for these parameters, compare
with `src/grismmap.c` and with wcslib's `spcx2s` GRI branch, and either fix
the library that disagrees or record the convention difference in the
FitsChan prologue.  Add a physically meaningful grism header to the corpus
so the comparison is not confined to a degenerate case.
