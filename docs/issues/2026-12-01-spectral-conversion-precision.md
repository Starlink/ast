# Non-linear spectral axes: the reference-point derivative is numerical

Found by `ast_tester/wcsdiff.py` on 2026-12-01; diagnosed on 2026-12-02.  Fixed
on 2026-12-28: see [Resolution](#resolution).

## Symptom

`wcsconv/inputs/vrad-v2f.head` (VRAD-V2F, CRVAL1 0, CRPIX1 512.5,
CDELT1 1000 m/s, RESTFRQ 1.4204e9 Hz, SPECSYS LSRK).  The axis is linear in
apparent (relativistic) radial velocity V; at the reference VRAD = 0, so
the frequency there is RESTFRQ and dV/dVRAD is exactly 1.  Working paper III
by hand, with Decimal arithmetic, gives at pixel 1

    V = (1 - 512.5) * 1000 = -511500 m/s
    nu/nu0 = sqrt((c - V) / (c + V))
    VRAD = c (1 - nu/nu0) = -511937.101079 m/s

wcslib (8.6) returns -511937.1011 m/s; AST returns -511937.2544 m/s.  Over
the oracle's 24 sample points AST's value is the exact one scaled on the
linear variable by a constant factor 1 + 2.998e-7.  The pixel-to-VRAD
Mapping AST builds has a rate of 1000.0002996 m/s per pixel at the reference
pixel where the header prescribes exactly 1000, so the scale AST applies to
CDELT is 0.9999997004 instead of 1.

## Cause

`NonLinSpecWcs` in `src/fitschan.c` (search "Find the rate of change of S
with respect to X") obtains dS/dX at the reference point with

    ds = astRate( map1, &crv, 0, 0 );

where `map1` is the SpecMap from the linear variable X (here V) to the
S-type (VRAD).  `SpecMap`'s `Rate` method (`src/specmap.c`) is analytic only
for a SpecMap holding a single frequency-to-wavelength or
wavelength-to-frequency conversion; for every other conversion, and for any
chain of two, it calls the generic numerical `Rate` of `src/mapping.c`.
That method estimates the mean gradient over an interval chosen for
self-consistency, seeded with `DBL_EPSILON * 1e9 * |x0|`, or
`DBL_EPSILON * 1e9` (about 2e-7) when the input is exactly zero.  A
reference value of 0 m/s is the common case for a velocity axis, and an
interval of 2e-7 m/s on a function whose natural scale is c leaves the
gradient dominated by rounding: the estimate is 1 - 3.0e-7 instead of 1.

The same path explains the two VOPT headers (`vopt-f2w`, `vopt-geo`), which
differ from wcslib by 1.3e-9 relative: there the reference is a frequency
of 3.45e11 Hz, the seed interval is 7.7e4 Hz, and the numerical derivative
is correspondingly better but still not exact.  wcslib computes these
derivatives analytically (`spcspxe`/`spcxpse` in `spc.c`), so its values
coincide with the hand calculation.

## Suggested resolution

Give `SpecMap` an exact `Rate` for every conversion type it supports and
compose them through the chain rule for a SpecMap of several conversions,
as pull request 101 did for `GrismMap`.  Closed forms exist for all of them
except the air-wavelength refraction, which can keep the numerical path.
`NonLinSpecWcs` then gets dS/dX exact without change, the pixel scale of a
VRAD-V2F axis at a zero reference becomes exactly CDELT, and the two
`wcsdiff` rows for VRAD-V2F and the VOPT headers should flip from `DIFF`
to `AGREE`.  Add this header's value at pixel 1 as a C test.

## Resolution

Fixed on 2026-12-28.  `Rate` in `src/specmap.c` now has the exact derivative of
every conversion with respect to the spectral value, including the refraction one
and the changes of rest frame, and combines them by the chain rule.  Only the
derivative of a 3D SpecMap with respect to the sky position is still numerical.

This was not only a loss of precision.  At a velocity of zero the numerical rate
of the conversions from radio and optical velocity was wrong by 4 per cent.  `astRate` also returned a rate
where the conversion gives no value, and 1 rather than 0 for an output of a 3D
SpecMap with no conversions with respect to a different input.  `testspecmap.c`
compares the rate of every conversion with a numerical derivative.

`NonLinSpecWcs` did need a change.  If CUNIT is not the default unit (`km/s`, for
example) the Mapping from X to S is a CmpMap that ends with a change of unit, and
`astRate` differentiates a CmpMap numerically.  `ChainRate` in `src/fitschan.c`
applies the chain rule to the components instead.  It is also used for grisms, and
when the header is written.

The two rows named above are now `AGREE`, as is `vopt-geo`, with differences of
1E-13.  `vrad-v2f-kms.head` and `vopt-f2w-kms.head` are new and have units of km/s.
WCSLIB rejects headers with the spectral codes of the draft of paper III.  The
values for these agree with its values for the equivalent codes in the final
version to between 4E-16 and 3E-13, or 3E-11 for `beta-frq`.
