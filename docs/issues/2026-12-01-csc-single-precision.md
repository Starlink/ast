# CSC projection polynomials are evaluated in single precision

Found by `ast_tester/wcsdiff.py` and the transform-oracle CI on 2026-12-01.

## Symptom

On `plot/proj/csc.head` and `plot/proj/csc-oblique.head` AST and current
wcslib (8.6) disagree by up to 0.011 arcsec in the forward transform:

| pixel | AST (lon, lat) rad | wcslib (lon, lat) rad | separation |
| --- | --- | --- | --- |
| (350.5625, 489.074) | (1.357675025, 1.193872905) | (1.357675025, 1.193872852) | 0.0108 arcsec |
| (425.46875, 555.630) | (-2.736879205, 1.130282747) | (3.546306156, 1.130282727) | 0.0063 arcsec |

Every other projection in the sweep agrees to better than 1e-6 arcsec.

The same code made the oracle values for these headers depend on
multiply-add contraction: inverse row 19 differs by 2.4e-5 px between a
fused and an unfused build (`transform_oracle_overrides.txt`), and the
inverse of a forward point lands 3e-4 degrees from the original sky, which
the round-trip check has to excuse.

## Cause

`wcslib/proj.c` (vendored wcslib 2.9) declares the COBE quadrilateralized
spherical cube coefficients and working variables as `float`:

```c
    float     a, b, xf, xx, yf, yy, z0, z1, z2, z3, z4, z5, z6;
    const float p01 = -0.02819452;
```

Current wcslib evaluates the same polynomials in double precision.  The
0.011 arcsec is single-precision rounding, about 5e-8 radians.

## Suggested resolution

Promote the CSC variables and coefficients in `astCSCset`, `astCSCfwd` and
`astCSCrev` to `double`.  This would move the recorded oracle values for the
CSC fixtures (regenerate them), remove the contraction sensitivity, and
bring AST within the usual 1e-6 arcsec of wcslib.  The projection remains an
approximation by construction, so inverse(forward(P)) still differs from P
by the polynomial fit error.
