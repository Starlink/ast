# Design: faster SplineMap for large numbers of points

Status: approved on 2026-12-27.

## Intent

The standard Rubin FrameSets now contain a SplineMap (`ast_tester/fixtures/wcsconv/inputs/lsst2.ast` is an example), and it takes 82 to 93 per cent of the time of the whole transformation from pixels to sky, in both directions.
SphMap, PolyMap and ChebyMap have been made faster by working on blocks of points, and by builds for AVX2 and AVX-512 chosen at run time.
This work does the same for SplineMap.

Nanoseconds per point on an Apple M4 Max, for 65536 points and the 30 by 30 cubic spline of `lsst2.ast`:

| | Forward, pixel order | Inverse, pixel order | Forward, random order | Inverse, random order |
|---|---|---|---|---|
| Whole FrameSet now | 262 | 1014 | 318 | 1143 |
| SplineMap now | 214 | 876 | 262 | 1060 |
| Throwaway prototype | 16 | 40 | 40 | 76 |

The prototype is for cubic splines only, and has no builds for AVX2 or AVX-512.
Its results differ from those of the present code by at most 9e-16 of their value.

## Goals

- SplineMap is several times faster in both directions for large arrays (1000 points and more), on ARM and on x86-64, with GCC and Clang, in both build systems, with no build option.
- All spline orders from 1 to 6 are supported, in any combination on the two axes. Cubic splines (order 4 on both) are the ones to tune for.
- The result for a point does not depend on how many points are transformed with it, in either direction.
- All processors with a fused multiply-add give the same bits for the forward transformation, whatever the compiler, provided the result is finite.
- Inverses agree between platforms to well within `InvTol`, but not bit for bit.

## Non-goals

- Transforming one point, or a few, faster. It must not become more than 5 per cent slower.
- Changes to what a SplineMap does: its attributes, its dump, its limits, and which positions are bad.
- A better initial guess, or another method, for the inverse.
- Special treatment of bad or infinite coefficients.
  Now a bad coefficient gives a bad output only when a row of the sum comes to exactly `AST__BAD`, as it does if `kx` is 1; otherwise it gives a very large number.
  With `kx` of 1 and `ky` above 1 it may in future give the large number too.
- Changes to the Rust repository. The order of operations is written down in `vspline.c`, so that the port can follow it. Until it does, the two differ in the last digits.

## How it works now

`Transform` calls `Db2val` twice for each point, once for u and once for v.
`Db2val` finds the knot interval in y, calls `Dbvalu` for each of the `ky` rows of coefficients, and calls it once more to combine them.
Each `Dbvalu` finds its knot interval by a search that starts at the first knot, and then runs de Boor's algorithm, with its divisions.
For a cubic spline that is ten evaluations in one dimension for each point, although all the rows, and both outputs, share the same knots.

Each iteration of `IterInverse` transforms every point, including those that have converged, and then calls `Db2val` four more times for each of the others, for the derivatives at the same position.

## Approaches considered

1. **De Boor's algorithm as now, with a copy for each order.** The Rust port does this. It keeps every bit, but the port takes 170 ns where C takes 206.
2. **One search for each axis, and basis functions shared by u, v and the derivatives, in blocks.** This is the prototype. Results change in the last digits.
3. **Approach 2 with builds for AVX2 and AVX-512** (chosen by the owner, who accepts changes in the last digits). It is done in two stages, so that most of the gain comes first and the builds are judged by timings.

## Design

### The arithmetic: `src/vspline.c` and `src/vspline.h`

A new file holds the arithmetic, beside `src/vpoly.c`, which does the same for polynomials.
It is separate because the two share no arithmetic: only `src/vmath_build.h`, which chooses the build.
Like `vpoly.c` it uses no other part of AST, so that a test can include it, and it is compiled with the same options in both build systems.

For a block of points inside the basic interval on both axes, it provides:

1. **The knot interval on each axis.** The search first tries the interval of the point before, and then searches the whole basic interval. The hint affects speed only, never the answer.
2. **The basis functions on each axis**, and their first derivatives when asked for. A position in a knot interval has `k` functions that are not zero. They come from the Cox-de Boor recurrence, and the derivatives from the functions of order `k-1` that it has already formed.
3. **The sums** over the `kx` by `ky` coefficients that apply: u and v, and when asked for their four derivatives.

It provides the same for one point, with the same bits.
A copy for cubic splines, with constant loop limits, comes from the same source as the general one.
The choice of build is made once in each call, not once for each point.

### What stays in `splinemap.c`

The decisions about which points are bad or outside, `OutUnit`, and the iteration.
`Rate` uses the function for one point.
After stage 2 `Db2val`, `Dbvalu` and `Dintrv` have no callers, and are removed.

### Behaviour that must not change

- The spline is defined from `tx[kx-1]` to `tx[nx]` and from `ty[ky-1]` to `ty[ny]`, with both limits included.
- A position with a bad value on either axis gives bad values on both.
- Any other position outside, on either axis, gives bad values, or with `OutUnit` set the input values, with derivatives of one and zero. A NaN is outside.
- An interior knot belongs to the interval above it, the last one where knots coincide.
- The upper limit belongs to the last interval whose width is not zero, so that the value there is the limit from below.
- If no interval on an axis has any width, every position inside gives bad values, whatever `OutUnit` is.
  Its derivatives are bad too. (`Rate` now gives zero in one such case, where the axis has order 1; that is not kept.)
- A spline of order 1 on an axis has a derivative of zero with respect to it, so the equations of the inverse are singular, and give bad values, wherever the guess is inside the basic interval.

### Rounding

The order of operations is fixed, and is the same for a block, for one point, for the cubic copy and in every build.
Multiplications and additions that can be fused are written with the `MA` macro of `vmath_build.h`; the compiler fuses nothing else.

The basis functions are not negative and add up to one, so the rounding error of a value is limited by the size of the coefficients that apply.
Tests of old against new values allow 50 times DBL_EPSILON times the largest magnitude among those coefficients.
For a derivative the limit is multiplied by `k-1` and divided by the width of the knot interval.

Fused arithmetic is adopted under the rule used for PolyMap: it must make the forward transformation of a cubic spline at least 5 per cent faster at 65536 points on the Mac or an AMD host, and not more than 2 per cent slower on any.
If it is not adopted, every platform gives the same bits without it.
This is decided before the fate of the builds in stage 3, because it affects that.

### The inverse

It works on one block at a time, and uses the functions of `vspline.c` directly, not `astTransform`.

- The initial guess is `x = 2u - u'` as now, or `u` itself if there is no value for `u'`. The same applies to y.
- Guesses are restricted to the box of all the knots, reduced by 1e-16 of its size, as now.
- Each iteration finds the values and the derivatives together, and only for the points that have not converged.
- The two equations are solved in the loop, as `polymap.c` does with the limits in `matrixmap.h`, with `astMtrSolveVec` for any that are outside those limits.
- The test for convergence, `InvNiter`, `InvTol`, and bad values for points that are singular or do not converge, are as now.

One detail has to change.
A point that has converged just outside the box is now moved back to its edge only if some other point needs another iteration, so its result depends on the points transformed with it.
It will always be moved back.
This changes a result by no more than the size of the last step, which is within `InvTol`.

## Stages

Each is a separate commit or group of commits, and can be timed by itself.

1. `vspline.c` with its base build, and the forward transformation and `Rate`.
2. The inverse.
3. The builds for AVX2 and AVX-512. The owner times these on AMD hosts, with fused arithmetic on and off.

Each of the two builds in stage 3 is kept if it makes the forward or inverse transformation at least 5 per cent faster on a host that would use it, and neither more than 2 per cent slower.
The exception is that if fused arithmetic is adopted, the AVX2 build is kept whatever its speed, because without it x86-64 processors would not give the same bits as ARM.
The AVX-512 build can be dropped in either case, as its processors can run the AVX2 build.
The coefficients of neighbouring points come from different places in memory, so the sums gain less from wide vectors than polynomials do, and the outcome is not certain.

The branch is stacked on `u/timj/polymap-vectorization`, which has `vmath_build.h`, and is a separate pull request.

## Testing

Before the code changes, tests are added that pass with the present code, where they can, to fix the behaviour listed above.

- `testvspline`, new, includes `vspline.c`. It compares values and derivatives with a plain evaluation of the definition, for all 36 pairs of orders, to the limit under Rounding. It requires the same bits from a block, from one point, and from every build that the processor can run.
- Its knots include uneven spacing, repeated interior knots, end knots that do not coincide, and a single interval. Its positions include every knot, both limits, and points in random order.
- `testsplinemapblock`, new, uses the public interface. One large call must give the bits of many small ones in both directions, with bad, NaN and outside points among the good ones, and with `OutUnit` set and clear.
- Results are compared with values recorded from the present code, before stage 1, for `lsst2.ast` and for synthetic splines: forward to the limit under Rounding, inverse to `InvTol`, and with the same points bad.
- `testsplinemapedge` and `testsplinemap_c` pass unchanged.
- The full matrix of builds used for SphMap is run, including `make check`, the tarball, sanitizers, and builds whose own flags include `-ffast-math`.

## Benchmarks

`perf/bench_transform` gains `spline4_fwd` and `spline4_inv`, for a cubic spline with 30 by 30 coefficients.
Pixel order and random order are both timed, as is the whole of `lsst2.ast`.
The hosts are the owner's Mac, and AMD EPYC 7702P (AVX2) and 9555 (AVX-512), which the owner runs with a script like the one used for PolyMap.

Targets on the Mac at 65536 points, in pixel order: SplineMap at least 8 times as fast as now forward, and 12 times in the inverse.
The code must be no slower than now on any host.

## Also delivered

News fragments (performance and behaviour), prologue histories, and entries in `PLAN.md` for the new tests.

## Left to the builder

- The names and argument lists of the functions in `vspline.h`.
- The size of a block, and the number of points from which blocks are used.
- How the sums are arranged for vectors: within a point or across points.
- The exact form of the recurrence, for example where a division becomes a multiplication by a reciprocal, provided it is the same everywhere.
- How points that have converged are left out.
- Whether the Newton step is in `vspline.c` or `splinemap.c`, provided the result for a point does not depend on the others, even in a build with `-ffast-math`.

## Outcome

- **Fused arithmetic is used.** It made the forward transformation of 65536 points 13 per cent faster on an Apple M4 Max, 10 per cent on an EPYC 9555 with AVX-512, and 3 to 4 per cent with AVX2 on that and on an EPYC 7713P, so it met the rule. The inverse gained 17 and 15 per cent on the first two, and was 2 to 3 per cent slower on the EPYC 7713P.
- **A processor without a fused multiply-add rounds each product and sum.** The instruction would otherwise be replaced by a call to a function. Its results may differ in the last digits.
- **Both builds are kept.** For 65536 points forward, the AVX2 build was 1.18 times as fast as the one for any processor on the EPYC 9555, and 1.26 times on the EPYC 7713P. The AVX-512 build was 1.11 times as fast as the AVX2 build, both with fused arithmetic, and 1.12 times for the inverse.
- **The hosts** were an EPYC 7713P and a 9555. The 7702P named above was not used.
- **Transformations in place** give the right results in both directions, which they did not before. Arrays that overlap in part are copied first.
