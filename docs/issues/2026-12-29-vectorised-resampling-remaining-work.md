# Vectorised resampling: what is done and what remains

**Status:** open; done for `astResample<X>` with `AST__LANCZOS`, to be decided for rebinning, the other kernels and masks
**Date:** 29 December 2026
**Affects:** `src/mapping.c`, `src/vlanczos.c`, for `astResample<X>`, `astRebin<X>` and `astRebinSeq<X>`.

## Summary

The kernel schemes of `astResample` and `astRebinSeq` call a function for every weight of every pixel, and then add up the input pixels one at a time.
With two pixels on each side of a point, they take 50 to 100 ns for each pixel, where `AST__LINEAR` takes 6 to 8 ns.

`astResample` with `AST__LANCZOS` now finds the weights for 64 points at a time, and adds the pixels in vector loops.
It is about four times faster.
Three things could follow:

1. `astRebinSeq` with `AST__LANCZOS`, which is unchanged.
   A prototype of the loop is 4 to 5.5 times faster.
2. The other kernels.
   They do not need a vectorised function each: one set of sums serves all of them, and only the weights differ.
   Five of the seven are worth doing.
3. Masks, whose bits have to be combined with OR.
   The caller can do this today from C, with `AST__UINTERP`, but not from Python.

All times are for one core of an Apple M1 Ultra that was also running other programs, unless another processor is named.

## What is done

`src/vlanczos.c` is used for `float` and `double` data in one or two dimensions, for integer orders from 2 to 10.
`InterpolateLanczosD` and `InterpolateLanczosF` in `src/mapping.c` call it.
Everything else uses the general loop as before.

- All the weights of one axis come from the sine and cosine of two angles, which are found for the whole block of points.
- Each point has its footprint searched for bad values first, so the usual case has no tests in the sums.
- The sums use `double` for both types.
- There are builds for any processor, for AVX2 and for AVX-512, and one is chosen at run time.

These are the times of `astResampleF` for each output pixel of a 1000 by 1000 image, with a PcdMap and a `tol` of zero.

| Order | Before | After | Before, bad values and variances | After |
|---|---|---|---|---|
| 2 | 102 ns | 28 ns | 112 ns | 43 ns |
| 3 | 159 ns | 40 ns | 176 ns | 63 ns |
| 4 | 210 ns | 50 ns | 250 ns | 88 ns |
| 5 | 285 ns | 63 ns | 356 ns | 124 ns |

On an AMD EPYC 9555 with GCC 15.3, only the arithmetic was timed, without the transformation of the positions.
This is the gain over a loop that finds two sines for each weight, for `float` data without and with bad values and variances.

| Order | 128 bits | AVX2 | AVX-512 |
|---|---|---|---|
| 2 | 5.5, 4.2 | 7.0, 5.2 | 8.1, 5.8 |
| 3 | 6.0, 4.1 | 7.2, 4.5 | 8.2, 4.8 |
| 4 | 6.0, 4.6 | 8.3, 6.7 | 9.4, 7.2 |
| 5 | 6.1, 4.3 | 7.8, 5.9 | 8.8, 6.2 |

Most of the gain comes from the order of the loops and needs no special processor.

`testvlanczos` passes for all three builds on that processor.
The weights are within 7E-16 of the exact values.
The Autotools files were changed too, but that build has not been tried.

Any extension must keep the stack small.
A first version made a separate copy of the sums for each combination of order, type and options within one function.
Without optimisation it needed more than 169 kB of stack, which overflowed the 512 kB that macOS gives to a thread, and `testclassinit` failed now and then.
The present version needs 27 kB when optimised, and 92 kB in the sanitizer build.

## 1. astRebinSeq with AST__LANCZOS

`astRebinSeq` takes 0.41 s for 1400 by 1400 pixels at order 3, where `astResample` takes 0.07 s.
It uses `KERNEL_2D` in `src/mapping.c`, which calls the kernel function 12 times for each input pixel and builds a table of 36 weights.

The weights can come from the same code as for `astResample`.
The sums cannot, because the output pixels are what is added to.
Neighbouring input pixels add to the same output pixels, so different points cannot be handled together.
The loop along one row of one footprint can be vectorised, and the additions to each output pixel then stay in the same order.

A prototype for `float` data without bad values or variances gave these times for each input pixel, without the transformation of the positions.

| Order | Kernel function for each weight | Weights for a block of points | Gain |
|---|---|---|---|
| 2 | 110 ns | 27 ns | 4.1 |
| 3 | 187 ns | 34 ns | 5.5 |
| 5 | 329 ns | 60 ns | 5.5 |

The results of the two differ by no more than 2.4E-15 of their values.
The 0.41 s above would become about 0.12 s.
This is an estimate from the table, not a measurement.

The real function also has to handle these:

- `AST__USEBAD`, `AST__USEVAR`, `AST__GENVAR` and `AST__VARWGT`, and the factors for each pixel with `AST__CONSERVEFLUX`.
  `AST__GENVAR` divides by the weight and leaves out weights of zero.
- Input pixels near an edge of the output array, where the part of the kernel beyond the edge is reflected back.
  These are few and can stay with the general loop, but the order of the points must be kept.
- The count of the pixels used.

`astRebinSeq` does not accept `AST__UKERN1`, so a test cannot compare the two loops as `testresample` does.
The test has to calculate the expected output itself.

`AST__LANCZOS` is not in a release yet, so no released results would change.

## 2. The other kernels

These are the times for `float` data with two pixels on each side of the point, a PcdMap and a `tol` of zero.

| Scheme | `astResampleF` | `astRebinSeqF` |
|---|---|---|
| `AST__NEAREST` | 4 ns | 5 ns |
| `AST__LINEAR` | 6 ns | 8 ns |
| `AST__GAUSS` | 52 ns | 72 ns |
| `AST__SOMB` | 65 ns | 76 ns |
| `AST__SINC` | 66 ns | 83 ns |
| `AST__SINCGAUSS` | 90 ns | 106 ns |
| `AST__SINCCOS` | 91 ns | 106 ns |
| `AST__SOMBCOS` | 92 ns | 108 ns |
| `AST__SINCSINC` | 99 ns | 114 ns |
| `AST__LANCZOS` | 25 ns | 115 ns |

`AST__NEAREST` and `AST__LINEAR` are fast already.

For the rest, most of the time goes on the weights.
In a model of the present loop, vectorising only the sums made each kernel 10 to 25% faster, and the kernel functions took most of what was left.
Both parts are needed, but only the weights depend on the kernel:

| Scheme | What the weights need |
|---|---|
| `AST__SINCSINC`, `AST__SINCCOS` | The same sines and cosines of two angles as `AST__LANCZOS`, combined differently, and a test for the end of the envelope |
| `AST__SINC` | The sine of one angle |
| `AST__GAUSS`, `AST__SINCGAUSS` | A vector exponential, which `src/vmath.c` does not have |
| `AST__SOMB`, `AST__SOMBCOS` | A vector Bessel function; not worth it unless somebody needs it |
| `AST__UKERN1` | Nothing can be done, because the caller supplies the function; only the sums could gain |

So the sums, the search for bad values, the edges and the choice of processor would be shared, and only `Weights` in `src/vlanczos.c` would have other versions.
The other kernels should then take about as long as `AST__LANCZOS` for the same number of pixels, but this has not been tried.

Two things need care:

- `AST__LANCZOS` uses the fast loop only if its order is an integer and the footprint is no wider than the kernel.
  The envelopes of the other schemes can have any width, so the end of the envelope can be between two pixels, and each weight needs a test for it.
- These schemes are in releases.
  Their results would change in the last digits, and `float` data by more, because the sums are now in `float`.
  This needs a `behaviour` news fragment.

Integer data, and three or more dimensions, would still use the general loop.
A cube whose third axis is independent of the others could be done as a set of images, but AST does not look for this.

The envelope of `AST__SINCSINC` is not what its name and history suggest, as described in `2026-12-29-sincsinc-is-not-lanczos.md`.
That should be decided first, because if the kernel is corrected it is the Lanczos kernel, and has the fast loop already.

## 3. Masks

An image often comes with a mask, an integer array in which each bit is a flag.
The mask of the output has to have a bit set if any input pixel that was used has it set.
No scheme of `astResample` does this.
`AST__NEAREST` loses flags, and the others treat the mask as a number.

The warping code of the LSST Science Pipelines works like this.

- A bit is copied from each input pixel whose weight is not zero.
- The mask can have a smaller kernel than the image.
  A linear kernel is usual, so that a bad pixel does not flag the whole footprint of a Lanczos kernel.
- Some bits can be chosen to use the footprint of the image's kernel all the same, such as the one for the edge of the detector.

### With the present functions

`AST__UINTERP` passes a block of positions to a function of the caller, so it can combine bits in any way.
This one was compared with a direct calculation for a mask of 1400 by 1400 pixels, and all of the output pixels were right.

```c
/* params: pixels on each side of the point, and the bits to be combined. */
static void OrBits( int ndim, const AstDim lbnd[], const AstDim ubnd[], const int in[],
                    const int in_var[], AstDim npoint, const AstDim offset[],
                    const double *const coords[], const double params[], int flags,
                    int badval, int out[], int out_var[], AstDim *nbad ) {
   const int a = (int) params[ 0 ], bits = (int) params[ 1 ];
   const AstDim nx = ubnd[ 0 ] - lbnd[ 0 ] + 1;
   *nbad = 0;
   for( AstDim p = 0; p < npoint; p++ ) {
      const double x = coords[ 0 ][ p ], y = coords[ 1 ][ p ];
      int value = badval;
      if( x != AST__BAD && y != AST__BAD ) {
         /* At the centre of a pixel, all the other weights are zero. */
         const AstDim fx = (AstDim) floor( x ), fy = (AstDim) floor( y );
         const AstDim x0 = ( x == fx ) ? fx : fx - a + 1, x1 = ( x == fx ) ? fx : fx + a;
         const AstDim y0 = ( y == fy ) ? fy : fy - a + 1, y1 = ( y == fy ) ? fy : fy + a;
         if( x0 >= lbnd[ 0 ] && x1 <= ubnd[ 0 ] && y0 >= lbnd[ 1 ] && y1 <= ubnd[ 1 ] ) {
            value = 0;
            for( AstDim j = y0; j <= y1; j++ )
               for( AstDim i = x0; i <= x1; i++ )
                  value |= in[ ( j - lbnd[ 1 ] )*nx + i - lbnd[ 0 ] ];
            value &= bits;
         }
      }
      if( value == badval ) (*nbad)++;
      out[ offset[ p ] ] = value;
   }
}
```

It took about 9 ns for each pixel with one pixel on each side of the point, and 23 ns with three.
The image itself takes 40 ns with an order-3 Lanczos kernel.

There are two drawbacks.
The caller has to write it in C or Fortran, and pyast has no way to pass a function.
Each call transforms all the positions again, which does not matter for a PcdMap or with a linear approximation, but does for a slow Mapping with a `tol` of zero.

### Possible additions

1. Add a scheme, perhaps `AST__BITOR`, for the integer types, with the number of pixels on each side as `params[0]`.
   It would work from every language.
   Bits that need a wider footprint would take a second call.
2. Add a function that resamples an image, its variances and its mask together, and transforms the positions once.
   This is a new interface with many arguments.
3. Change nothing, and put the function above in the documentation of `astUinterp`.

The first is recommended.
These points need a decision:

- Whether an output pixel is bad if part of its footprint is outside the input, as above, or uses the part that is inside, as the kernel schemes do.
  The second suits AST better.
- What marks an output pixel with no input.
  A mask has no bad value, so the caller should be able to give the bits to be set, and `badval` could serve for that.
- Whether an input pixel that is bad in the image should still pass on its flags, although it was not used.
  The scheme does not see the image, so it would do so.

## Order of work

1. `astRebinSeq` with `AST__LANCZOS`, before the scheme is released, so that its results do not change afterwards.
2. The decision about `AST__SINCSINC`.
3. The `AST__BITOR` scheme.
4. The other kernels, starting with those made of sines and cosines.
