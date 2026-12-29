# The SIP replacement inverse misses its 0.01 px target, and misses the image when CRPIX is outside it

Found by `ast_tester/wcsdiff.py` on 2026-12-01; analysed on 2026-12-02 with
pyast (AST 9.5) and astropy 8.0.  Fixed on 2026-12-28: see
[Resolution](#resolution).

## Symptom

`wcsconv/inputs/sip.head` and `wcsconv/inputs/sip2.head` are 256 by 256
images with CRPIX (128, 128) and a third-order SIP distortion; sip.head
also carries AP/BP inverse coefficients, sip2.head does not.  Round trips
through AST's inverse, inverse(forward(p)) against p on a 99 by 99 grid
inside the image:

| inverse used | RMS | maximum |
| --- | --- | --- |
| AST default (`SipReplace` fit) | 0.0122 px | 0.0183 px |
| header AP/BP (`SipReplace=0`, sip.head) | 0.0015 px | 0.0133 px |
| AST iterative (`SipReplace=0`, sip2.head) | 0.0000 px | 0.0000 px |
| astropy `all_world2pix` | 0.0000 px | 0.0000 px |

With the default, 2167 of 3721 points inside the image exceed the 0.01 px
the code comment promises, and the replacement is eight times worse in RMS
than the header's own inverse it discards.

## How the inverse is made

`SIPMapping` in `src/fitschan.c`: when `SipReplace` is set (the default) the
header's AP/BP terms are ignored and

    astPolyTran( pmap, 0, 0.0001, 0.01, 7, lbnd, ubnd )

fits a new inverse, with `lbnd = -dim`, `ubnd = 2*dim` on each axis, the
comment saying "over an area three times the size of the image"; if the fit
is refused, the PolyMap falls back to its iterative inverse.

`ReplaceTransformation` in `src/polymap.c` loops over polynomial orders 2 to
7.  At each order it samples the forward transform on a regular grid of
`2*order` points per axis over the domain (`SamplePoly2D`), fits the inverse
to those samples by least squares (`FitPoly2D`), and accepts the fit when
the reported accuracy is below 0.0001, or below 0.01 at order 7.  For
order 7 that is a 14 by 14 grid, 196 samples, for 56 coefficients.

## Why the result is worse than 0.01 px

1. **The accuracy is a root-mean-square over the fit's own knots, not a
   maximum.**  The test uses the residuals at the 196 sample points that
   were fitted.  Measured on exactly those knots the RMS geodesic residual is
   0.0129 px and the largest is 0.075 px, at the far corner of the domain.

2. **The reported RMS is half the true one.**  `FitPoly2D` reports
   `racc = sqrt( tv / (2*nsamp*facc) )` with `facc = 1/s^2 + 1/s^2` for the
   two (equal) scale factors of the residual columns, which evaluates to
   `RMS(d)/2` where `d` is the geodesic residual per sample.  The
   measurement confirms it: RMS(d)/2 on the knots is 0.00646, the number
   that passed the 0.01 test, while RMS(d) is 0.0129.  The documented
   meaning of `maxacc` is a geodesic distance in the input space, so the
   effective acceptance is twice what the caller asked for.

3. **The domain is in offsets from CRPIX, not in pixels.**  The PolyMap's
   inputs are the SIP variables u, v, which are pixel offsets from CRPIX
   (a ShiftMap of -CRPIX precedes it).  `lbnd = -dim`, `ubnd = 2*dim` were
   written as if the inputs were pixel coordinates 1 to dim.  For this
   header the fitted region is pixels -128 to 640, half a width beyond one
   edge and one and a half beyond the other, rather than the intended
   image plus one width on each side.  The fit then spends its error budget
   far from the image: the residual grows from 0.018 px inside the image to
   0.075 px one and a half widths out.

4. **A reference pixel outside the image leaves the image unfitted.**  With
   the domain tied to CRPIX, moving CRPIX moves the fitted region off the
   data.  Round trips inside the same 256 by 256 image, varying only CRPIX:

   | CRPIX | fitted region (pixels) | fitted inverse RMS / max | iterative |
   | --- | --- | --- | --- |
   | 1 | -255 to 513 | 0.0137 / 0.0197 px | exact |
   | 128 | -128 to 640 | 0.0122 / 0.0183 px | exact |
   | 256 | 0 to 768 | 0.0131 / 0.0420 px | exact |
   | 600 | 344 to 1112 | 13.2 / 36.4 px | exact |
   | 1000 | 744 to 1512 | 230 / 375 px | 2.2 / 30 px |

   At CRPIX = 600 the image lies wholly outside the fitted region, the fit
   is still accepted, and every pixel in the image is tens of pixels wrong.
   Headers with CRPIX well outside the image are common for tiles that share
   a tangent point.  (At CRPIX = 1000 the fixture's cubic terms make the
   forward transform itself fold over the image, which is why even the
   iterative inverse degrades there; that is the synthetic header, not AST.)

## Suggested resolution

- Express the fit domain in the PolyMap's input coordinates: the image is
  `1 - CRPIX` to `dim - CRPIX` in u and v, so fit over `[1 - CRPIX - dim,
  dim - CRPIX + dim]`, or over the image alone with the iterative inverse
  for points outside it.
- Judge the fit by the maximum residual on a grid denser than the knots, in
  the units the documentation promises, and fix the factor of two in
  `racc` (use `scales[2]` and `scales[3]` consistently with the residual
  definition, or report `sqrt(tv/nsamp)` scaled back).
- Keep the header's AP/BP inverse when it round-trips better than the
  fitted one, or default `SipReplace` to off and fall back to the exact
  iterative inverse, which this analysis shows to be the only one that
  meets the stated accuracy.
- Add the CRPIX = 600 case to the C tests: it fails loudly and is the one a
  user would meet first.

The `wcsdiff` expectations file recorded both rows as `DIFF` with this issue
in the note.

## Resolution

Fixed on 2026-12-28.  `SIPInverse` now fits the inverse over the area of the image
and a margin of a tenth of its size on each side, in the coordinates that the
PolyMap uses.  It then checks the fit at 441 positions in that area, including the
edges and corners, and rejects it if any is wrong by more than 0.01 px.

The inverse is found by iteration instead if the fit is rejected, if the header
does not have the size of the image, or if either dimension is less than 100
pixels.  A fit to a small image takes longer than it saves, and is of no use if
the positions wanted are not in that image.

`SipReplace` can now be negative, to use iteration for every image.  The inverse
polynomial in the header is still ignored by default, because it is often
inaccurate, and is used if `SipReplace` is zero.

The largest errors in round trips inside the image, in pixels, are:

| Header | Before | Fitted | Iteration | AP/BP in the header |
| --- | --- | --- | --- | --- |
| `sip.head` | 0.018 | 1.1E-4 | 1.3E-10 | 0.013 |
| `sip-mosaic.head` | 0.034 | 9.4E-5 | 1.2E-10 | 0.13 |

`wcsconv/inputs/sip-mosaic.head` was added.  It has the distortion and reference
pixel of a real CCD whose CRPIX1 is -3925.  Both rows are now `AGREE`.

The iteration takes 0.13 to 0.16 s for a million positions, including the
projection, and the fitted polynomial takes 0.11 s.  The rest of the
transformation takes 0.10 s of that.

`SIPIntWorld` writes the fitted polynomial as AP/BP.  If the inverse is found by
iteration it fits one over the image itself and checks it in the same way, and
leaves AP/BP out if any position is wrong by more than 0.01 px.

`astPolyTran` still reports half the true RMS residual (point 2 above).  Changing it
would alter the results of every program that calls it, so it has been left as it
is.
