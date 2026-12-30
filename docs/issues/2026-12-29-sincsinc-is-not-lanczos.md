# AST__SINCSINC is not the Lanczos kernel, and is cut off before it reaches zero

**Status:** open; needs a decision on whether to change the kernel
**Date:** 29 December 2026
**Affects:** `src/mapping.c` (`SincSinc`, and the places in `ResampleSection` and `RebinSection` that set its parameter), for `astResample<X>`, `astRebin<X>` and `astRebinSeq<X>`.

## Summary

`AST__SINCSINC` uses the kernel `sinc(pi*x).sinc(k*pi*x)`.
The second factor is an envelope, and `params[1]` is meant to be the number of pixels from the centre at which it reaches zero.
Up to now the documentation said this, and said that `params[0]=2, params[1]=2` is sometimes known as the Lanczos kernel.

The envelope is twice as wide as that.
At `params[1]` pixels it has fallen only to 2/pi, or 0.64, and the kernel is cut off there.
The kernel is therefore close to a plain sinc function with its ends cut off, which is what the envelope is there to avoid.

The results are much less accurate than those of the Lanczos kernel or of `AST__SINCCOS`.
If a star with a full width at half maximum of 3 pixels is moved by half a pixel on both axes, with `params[1]=2`, the largest error is 14% of its peak.
It is 3% for the Lanczos kernel and 1% for `AST__SINCCOS`.

The scheme has worked like this in every release that has `astResample`, since version 1.3 in June 1999, and it is the default in three programs of KAPPA.
On the branch that adds this report, the documentation describes what the scheme does, and the new scheme `AST__LANCZOS` provides the Lanczos kernel.
The question is whether `AST__SINCSINC` should change as well.

## Reproducer

```c
/* The response to one bright pixel gives the kernel. */
int lo = 1, up = 41;
double in[ 41 ] = { 0 }, out[ 41 ], params[] = { 2, 2 }, shift[] = { 0.5 };
in[ 20 ] = 1.0;
AstShiftMap *map = astShiftMap( 1, shift, " " );
astResampleD( map, 1, &lo, &up, in, NULL, AST__SINCSINC, NULL, params, 0, 0.0, 100,
              AST__BAD, 1, &lo, &up, &lo, &up, out, NULL );
for( int i = 19; i < 23; i++ ) printf( " %8.4f", out[ i ] );
```

| Scheme | -1.5 | -0.5 | 0.5 | 1.5 |
|---|---|---|---|---|
| `AST__SINCSINC` | -0.1833 | 0.6833 | 0.6833 | -0.1833 |
| `AST__LANCZOS` | -0.0625 | 0.5625 | 0.5625 | -0.0625 |
| `AST__SINCCOS` | -0.0801 | 0.5801 | 0.5801 | -0.0801 |

## Cause

`ResampleSection` sets `k` to `0.5/params[1]`, and `SincSinc` cuts the kernel off where `k*pi*x` is `pi/2`.
This is right for `AST__SINCCOS`, because a cosine is zero at `pi/2`.
A sinc function is zero at `pi`, so here `k` should be `1/params[1]` and the limit should be `pi`.

The history shows how this came about.

| Date | Kernel |
|---|---|
| 18 December 1998 | `sinc(x).sinc(x/2)` with two pixels on each side and no parameters, described as "sometimes known as the Lanczos kernel", which it was |
| 29 January 1999 | `params` was added, together with `AST__SINCCOS`; both kernels were given `k = 0.5/params[1]` and the limit of `pi/2`, with the comment "If the sinc(k*x) term has not reached zero" |
| 4 June 1999 | The present description, with the envelope that "goes to zero" at `params[1]` |

The comments and the description agree on what was intended, and the first version did it.
So this looks like a mistake made when the parameters were added, and not a choice.
`astResample` was new in version 1.3, so the first version of the kernel was never released.

## Effect on results

The table is for a circular Gaussian star that is moved by a part of a pixel, averaged over all parts of a pixel on both axes.
The errors are for the pixels within one full width at half maximum (FWHM) of the centre, as a percentage of the peak.
The noise is the variance of an output pixel, for independent input pixels with a variance of one.

| Kernel | `params[1]` | Rms error, FWHM 2.5 | FWHM 4 | Largest, FWHM 2.5 | FWHM 4 | Noise |
|---|---|---|---|---|---|---|
| `AST__SINCSINC` | 2 | 4.7 | 2.7 | 15.0 | 10.7 | 1.06 |
| `AST__LANCZOS` | 2 | 1.4 | 0.4 | 3.9 | 1.2 | 0.66 |
| `AST__SINCCOS` | 2 | 1.1 | 0.6 | 2.6 | 1.6 | 0.70 |
| `AST__SINC` | (2 pixels) | 7.8 | 4.3 | 26.4 | 17.7 | 1.37 |
| `AST__LINEAR` | | 4.2 | 1.8 | 13.4 | 7.0 | 0.44 |
| `AST__SINCSINC` | 3 | 3.2 | 2.5 | 9.6 | 8.9 | 0.75 |
| `AST__LANCZOS` | 3 | 0.4 | 0.2 | 1.0 | 0.6 | 0.79 |
| `AST__SINCCOS` | 3 | 0.3 | 0.3 | 1.0 | 0.6 | 0.82 |

- For these stars the errors of `AST__SINCSINC` with `params[1]=2` are at least as large as those of `AST__LINEAR`, and it has more than twice the noise.
- The mean noise with `params[1]=2` is slightly more than in the input.
- `AST__SINCSINC` is too bright at the peak where `AST__LINEAR` is too faint, so images look sharp, which may be why this was not noticed.
- The total flux of a star is not affected, because the weights are normalised.
  Peak fluxes, small apertures and fitted shapes are.
- For an image from a CCD with stars and `params[1]=3`, the difference between `AST__SINCSINC` and a Lanczos kernel had an rms of 0.24 of the noise.

If `params[1]` is 1 or less, only one pixel on each side is used.
There `AST__SINCSINC` is almost the same as linear interpolation, and it is better than a Lanczos kernel of that order.
A correction would make this case worse: the rms error for a FWHM of 2.5 goes from 4.2 to 5.4%.

## Who uses it

This is from a search of the Starlink software collection.

- KAPPA: it is the initial default of WCSALIGN, WCSMOSAIC and PLUCK.
  REGRID, SQORST, SLIDE, ALIGN2D and LISTSHOW offer it.
  The run-time default for `params[1]` is 2 where one is described.
  The descriptions say that it is "a valuable general-purpose scheme", and that SincCos "gives similar results", which is not so.
- SMURF: MAKEMAP, MAKECUBE, UNMAKEMAP, UNMAKECUBE and SC2SIM offer it, `smf_alignndf` uses it with a width of 2, and `jsajoin` and `jsasplit` with 3 and 2.
- SMURF: `pol2map` and `matchbeam` call WCSALIGN with `params=[2,0]`, which gives the kernel with one pixel on each side.
  `[0,2]` may have been intended, as in another call in `pol2map`.
- POLPACK: POLEDIT offers it for the values of new columns.

PyAST makes it available to programs that were not searched.
The LSST Science Pipelines do not use it.

## Options

| | Change | For | Against |
|---|---|---|---|
| A | None, beyond the description and `AST__LANCZOS` | Old results can be reproduced; nobody is surprised | Programs that use it, some by default, keep a poor kernel |
| B | Correct `AST__SINCSINC`: `k = 1/params[1]`, and a limit of `pi` | Every program improves without being changed, and gets the fast loop of `AST__LANCZOS` for the usual widths | Results change without a change in the program; the present kernel is no longer available |
| C | As B, and add a scheme with the present kernel | As B, and old results can be reproduced by changing one name | One more scheme, which nobody should choose for new work |
| D | As A, and make KAPPA and SMURF offer Lanczos and use it by default | Each program changes in its own release, with a note, and users can choose | Needs changes in several packages; other programs keep the poor kernel |

D is recommended.
The kernel has been the same for 27 years, so there are published data whose processing depends on it, and a program that names a scheme should go on getting it.
The harm is mostly in the default of the KAPPA programs, and it can be corrected there, where users will see it.
If nobody needs to reproduce old results, B is simpler and helps more programs.

With B or C, the change needs a `behaviour` news fragment, and changes to the reference values of `testresample` and `testrebin` if any depend on this kernel.
The case of `params[1]` below 2 needs its own decision, for the reason given above.

## Questions

1. Does anybody need the present results, for example to add new data to an existing set of maps made with SMURF or KAPPA?
2. Was the wider envelope ever intended?
   Nothing in the source or its history says so.
3. Should WCSALIGN, WCSMOSAIC and PLUCK change their default, and if so to Lanczos or to SincCos?
4. Is `params=[2,0]` in `pol2map` and `matchbeam` what was meant?
