# Small spectral-axis differences from wcslib

Found by `ast_tester/wcsdiff.py` on 2026-12-01.  Two sizes of difference,
one of which needs an explanation.

## VRAD-V2F: 3e-7 relative

`wcsconv/inputs/vrad-v2f.head` (VRAD-V2F, CRVAL1 0, CRPIX1 512.5,
CDELT1 1000 m/s, RESTFRQ 1.4204e9 Hz, SPECSYS LSRK).  At pixel 1 AST gives
-511937.2544 m/s and wcslib (8.6) -511937.1011 m/s: 0.15 m/s apart, 3e-7
relative.  Both agree that the axis is linear in frequency with the velocity
step converted at the reference (a naive conversion using the derivative at
the reference frequency is 8.5e-4 off both of them), so the libraries use the
same construction and differ in a constant or a rounding step.  Candidates:
the value of c (both are documented as 299792458 m/s), the handling of the
rest frequency, or an intermediate conversion through wavelength.

## VOPT from a frequency grid: 1.3e-9 relative

`vopt-f2w.head` and `vopt-geo.head` differ by 1.3e-9 relative, just above the
harness threshold of 1e-9.  This is consistent with last-digit arithmetic in
two implementations of the same formula and needs no action beyond the note
in the expectations file, unless the VRAD case above turns out to share a
cause.

## Suggested resolution

Compute the VRAD-V2F value at pixel 1 by hand from paper III and compare with
`src/specmap.c` and wcslib's `spcx2s`; whichever library disagrees with the
hand value has the defect.
