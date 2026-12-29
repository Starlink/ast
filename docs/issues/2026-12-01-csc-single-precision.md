# CSC projection: the spherical geometry around the COBE polynomials is single precision

Found by `ast_tester/wcsdiff.py` and the transform-oracle CI on 2026-12-01; the
cause was pinned down on 2026-12-02 by emulating both libraries' arithmetic.
Fixed on 2026-12-28: see [Resolution](#resolution).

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

The quadrilateralized spherical cube code in both libraries descends from
the COBE software.  The face-plane polynomials and their coefficients are
single precision in both: current wcslib (`cscx2s` and `cscs2x` in `prj.c`,
as bundled with astropy) still declares `const float p00 = -0.27292696f`
and so on, with `f` suffixes, and evaluates `xf, yf, xx, yy, z0..z6, chi,
psi` as `float`.  The polynomial pair is an approximate inverse by
construction, which is what the oracle's 3e-4 degree round-trip excuse
measures.

The two libraries differ in everything around the polynomial.

- Vendored `wcslib/proj.c` (wcslib 2.9), `astCSCfwd` and `astCSCrev`:
  every working variable is `float`, including the direction cosines
  `l, m, n`, the normalisation `1.0/sqrt(a*a + b*b + 1.0)` and, in
  `astCSCfwd`, `cthe, eta, xi, rho`.  The deprojected latitude is
  `astASind(n)` with `n` a float, and the longitude `astATan2d(m, l)` of two
  floats.
- Current wcslib: `cscx2s` has `double l, m, n` and
  `double t = 1.0/sqrt((double)(chi*chi + psi*psi) + 1.0)`; `cscs2x` has
  `double sinphi, cosphi, sinthe, costhe, l, m, n, zeta, eta, xi` and goes
  to float only at `float chi = (float)(xi/zeta)`, the input to the
  polynomial.

The size fits.  At latitude 64.8 degrees `n` is 0.90, where a float ulp is
6e-8, so rounding `n` moves it by up to 3e-8 and the latitude by
`dn / cos(theta)`, up to 7e-8 rad or 0.015 arcsec.  The observed
differences of 0.006 to 0.011 arcsec lie in that range.

## Emulation

Both schemes were implemented in numpy for the second pixel of the table,
with the COBE inverse polynomial in `float32` in both and the geometry in
`float32` or `float64`:

| arithmetic | lon (rad) | lat (rad) |
| --- | --- | --- |
| float polynomial, float geometry (wcslib 2.9) | 3.546306134 | 1.130282747 |
| AST recorded (-2.736879205 + 2 pi) | 3.546306102 | 1.130282747 |
| float polynomial, double geometry (wcslib 8.x) | 3.546306156 | 1.130282727 |
| wcslib recorded | 3.546306156 | 1.130282727 |

The mixed scheme reproduces wcslib to every digit shown.  The all-float
scheme reproduces AST's latitude to every digit, and its longitude to
within one float ulp of the intermediates; the remaining 3e-8 rad in
longitude is the order of float operations feeding `astATan2d` and was not
pursued.  The 0.011 arcsec is therefore the single-precision rounding of
`l, m, n` in AST's copy, not a difference in the polynomial.

## Are there other single-precision sites?

No.

- Vendored wcslib: `float` appears only in `astCSCfwd` and `astCSCrev`
  (45 lines of `proj.c`); no other `wcslib/*.c` file uses it.  TSC and QSC,
  the other quad-cube projections, are double in both generations.
- Current wcslib: `float` appears only in `cscx2s` and `cscs2x` of `prj.c`;
  `cel.c`, `sph.c`, `spc.c`, `spx.c`, `lin.c`, `wcs.c`, `wcsfix.c`, `tab.c`
  and `dis.c` have none.  The precision gap between the two generations of
  wcslib is confined to the CSC geometry.
- AST's own `src/`: `float` occurs in the Grf graphics interface, which
  passes float coordinates to the drawing primitives (so `plot.c`,
  `plot3d.c`, `fplot.c` and the `grf*.c` files convert at the point of
  drawing); in the typed-data instantiations of `astResample`, `astRebin`,
  `astMask`, `astConvex` and `astOutline` (`DECLARE_GENERIC(F,float)`); in
  KeyMap, Table and FitsTable float-typed storage; and in `astbad.c` and
  `astCheckNaNF`.  None is coordinate-transformation arithmetic.
  `wcsmap.c`, `sphmap.c`, `specmap.c`, `slamap.c`, `polymap.c` and
  `skyframe.c` have no `float` at all.

## Suggested resolution

Port the bodies of current wcslib's `cscx2s` and `cscs2x` into `astCSCrev`
and `astCSCfwd`: keep the coefficients and the face-plane polynomial in
`float`, as COBE and wcslib do, and compute the direction cosines, the
normalisation and the trigonometry in `double`.  That brings AST's CSC
within the usual 1e-6 arcsec of wcslib.

Promoting everything to `double` is not equivalent.  A float ulp on a face
coordinate of order 0.5 is 6e-8 of a 45 degree face, 0.01 arcsec, so an
all-double AST would differ from wcslib by about the same amount as today,
with the rounding on wcslib's side instead; and the polynomial's own fit
error is a hundred times larger than either, so nothing is gained in
accuracy.

After the port the recorded oracle values for the two CSC fixtures move at
the 1e-8 rad level; splice regenerated sections in rather than regenerating
the oracle wholesale.  The multiply-add contraction sensitivity lives in the
float polynomial and will remain, as it does in wcslib, so the
`golden-inv-rows 19` override probably stays.

## Resolution

Fixed on 2026-12-28 by porting `cscs2x` and `cscx2s` of WCSLIB 8.10 into
`astCSCfwd` and `astCSCrev`, with the polynomials in single precision and
everything else in double precision.

The error was larger than the sweep headers show.  Near the centre of a polar
face the latitude is the arcsine of a value close to one, so it lost most of its
digits: the old code was up to 3 arcsec from WCSLIB there.  It was within 0.03
arcsec at latitudes below 75 degrees, and within 0.08 arcsec everywhere in the
other direction.  `wcsconv/inputs/csc-pole.head` is an image of such a
region.

The new code gives the same bits as WCSLIB 8.10 at 720,000 points in each
direction when the two are compiled in the same way.  They need not be: the
polynomials depend on whether multiply-adds are fused, and WCSLIB then differs
from itself by up to 0.016 arcsec from pixels to the sky and 0.08 arcsec from the
sky to pixels.  `wcsdiff.py` therefore allows 0.02 arcsec for this projection, and
one inverse row of each CSC header is left out of the oracle comparison (see
`transform_oracle_overrides.txt`).  The cases in `ast_tester/testwcsmap.c` have
values from WCSLIB and a tolerance of 0.02 arcsec.
