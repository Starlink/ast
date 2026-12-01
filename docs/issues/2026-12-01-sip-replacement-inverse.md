# The SIP replacement inverse misses its 0.01 px target

Found by `ast_tester/wcsdiff.py` on 2026-12-01.

## Symptom

`wcsconv/inputs/sip.head` and `wcsconv/inputs/sip2.head` round-trip through
wcslib and AST to different pixels: AST's inverse of a forward position is up
to 0.016 px from astropy's iterated inverse of the same position, inside the
image.  For `sip2.head`, which carries no AP/BP cards, the oracle's own
inverse of forward(1, 1) is (1.0086, 1.0100).  The second-order
`sip-alt.head` round-trips at 2e-5 px.

## Cause

With `SipReplace` set (the default) FitsChan ignores any AP/BP inverse
coefficients in the header and fits its own inverse polynomial with
`astPolyTran` over three times the image area, accepting a fit whose
residual is below 0.01 px, and falls back to an iterative inverse otherwise
(`SIPMapping` in `src/fitschan.c`).  The fitted inverse for these two
headers is accepted yet lands 0.016 px from the true inverse inside the
image, so either the acceptance test measures something other than the
worst in-image residual, or the fit domain of three times the image is wide
enough that the polynomial degree chosen cannot hold 0.01 px everywhere.

## Suggested resolution

Measure the fitted inverse's residual on a dense grid over the image for
these headers, compare it with the 0.01 px acceptance in `SIPMapping`, and
either tighten the fit (degree, domain or acceptance test) or document the
achieved accuracy.  Until then the `wcsdiff` expectations file records both
rows as `DIFF` with this issue in the note.
