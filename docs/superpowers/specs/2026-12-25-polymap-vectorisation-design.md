# Design: faster PolyMap and ChebyMap for large numbers of points

Status: draft for the owner's approval.

## Intent

The Rust port took the block loops of pull requests 121 and 128, and then made them faster.
On an Apple M4 Max it now runs the forward transformations of large arrays 1.6 to 2.5 times as fast as C.
Its proposals for C are in `docs/issues/polynomial-speedups-for-c.md` of `starlink-astrs`.
This work takes the useful ones, and adds builds for AVX2 and AVX-512 chosen at run time, as `src/vmath.c` has for SphMap.

## Goals

- PolyMap and ChebyMap are faster in both directions for large arrays (1000 points and more), on ARM and on x86-64, with GCC and Clang, in both build systems, with no build option.
- The result for a point does not depend on how many points are transformed with it.
- All processors with a fused multiply-add give the same bits, whatever the compiler, provided the result is finite.
- Those are also the bits that the Rust port will give, once it uses fused arithmetic in the same places.

## Non-goals

- Transforming one point, or a few, faster. The time goes on the fixed cost of `astTransform`. It must not become more than 5 per cent slower.
- NaN in place of a second evaluation for bad inputs (the Rust proposal's item 4).
- Another order of evaluation, such as Horner's. It would change results by more, and would need the Rust port to follow.
- MatrixMap, WcsMap or any other class.
- Changes to the Rust repository. A matching patch is delivered here for the owner to apply.

## How it works now

`TransformLoopBlocked` (`polymap.c`) handles 16 or more points in blocks of 256.
`astPolyPowersBlock` forms rows of powers (Chebyshev values in a ChebyMap), and then each term makes one pass to store the coefficient, one for each power used and one to add the term to the output.
`TransformLoopScalar` handles fewer points, and any flagged point of a block.
Neither file has compiler options of its own, so:

- on x86-64 only SSE2 is used;
- GCC may not vectorise the loops at all at `-O2`, the default with Autotools;
- whether arithmetic is fused is up to the compiler.
  Clang on ARM, and GCC in its default mode where the processor allows, already fuse ChebyMap's recurrence `2*x*T(n) - T(n-1)`, so ChebyMap results already differ between platforms.

The iterative inverses transform every guess with the polynomial and then with one Mapping of derivatives for each input, and form the same powers each time.

## Approaches considered

1. **The Rust proposals alone**, inside `polymap.c` and `chebymap.c`. Small, but leaves x86-64 with SSE2 and the rounding with the compiler.
2. **The proposals, with the arithmetic in a file of its own that has builds for AVX2 and AVX-512** (chosen by the owner). More code, but it reuses a technique already proven in `vmath.c`.

The owner also accepts fused arithmetic if it is faster, all fused platforms and Rust agree, and the change is of a few ULP.

## Design

### The arithmetic: `src/vpoly.c` and `src/vpoly.h`

A new file holds all the floating-point arithmetic on powers and terms.
Like `vmath.c` it uses no other part of AST, so that a test can include it.
It is compiled with the same options as `vmath.c`, which must again follow the user's own flags in both build systems.
The macros that choose a build (`VMATH_USE_AVX2`, `VMATH_USE_AVX512`, `VMATH_HAS_FMA`, `MA` and so on) move from `vmath.c` to a private header that both include.
SphMap's results must not change.

It provides, for a block of up to 256 points:

- the powers of an input, each being the one before times the input;
- the Chebyshev values of an input, including the scaling and shift into [-1,1];
- the sum of the terms of one output.

The choice of build is made once in each call, and a call does a whole input or a whole output, not one term.
It also provides the same arithmetic for one point, for `TransformLoopScalar` and `PolyPowers`.
The decisions about bad values, and about positions outside a ChebyMap's box, stay in `polymap.c` and `chebymap.c`.

### Rounding

With factors f1 to fk, the powers above zero in axis order, a term is added to the sum s as

    t = c*f1*...*f(k-1)        rounded after each multiplication
    s = fma( t, fk, s )        or s = t*fk + s, rounded twice, without FMA

A term with no factors is `s = s + c`.
The recurrence is `fma( 2*x, T(n), -T(n-1) )`, and the scaling is `fma( x, scale, offset )`.

- **Zero powers must be skipped, not multiplied by 1.0.** `TransformLoopScalar` multiplies by them now, which is harmless only while nothing is fused: if the last factor were 1.0, the sum would be rounded differently from the block's.
- Without FMA the results are those of today's code on such a processor, bit for bit.
- A sum in which large terms cancel can change by many ULP of the result. The change is limited by the size of the terms, not of the result, and so is comparable with the rounding error that the result already has. Tests of old against new results must allow for that: a few times DBL_EPSILON times the sum of the magnitudes of the terms.

Fused arithmetic is adopted if it makes `poly2_fwd`, `poly5_fwd` or `cheby3_fwd` at least 5 per cent faster at 65536 points on the Mac or an AMD host, and none of them more than 2 per cent slower on any.
Otherwise the same code is kept with `use_fma` zero everywhere, which also gives the same bits on every platform.

### One pass for each term

A term with up to three factors is added in one pass over the block, and a term with more uses a work array for its product.
A bad coefficient makes the output bad at every point, as now; the caller finds it before any arithmetic.
The output array is not one of the inputs (such calls already use the per-point loop) and never overlaps the rows of powers.

### Iterative inverses

The cached array of derivative Mappings becomes one PolyMap, or ChebyMap, with n + n*n outputs: the n outputs of the polynomial, and then for each of them its derivative with respect to each input.
`astGetJacobian` is protected and is used only by these two classes, so it may be changed to return it.
Both iterative inverses, and ChebyMap's `LinearGuess`, use it.

- PolyMap's `IterInverse` makes one `astTransform` call in each iteration.
- ChebyMap's `IterSteps` evaluates it at each trial position, and keeps the derivatives of an accepted trial for the next iteration. The whole batch is evaluated only at the start, and after a position has been nudged.

This changes no result by itself.

### The rest of an inverse

After that, profile `poly2_inv` and `cheby3_inv` at 65536 and 1048576 points.
Two changes are candidates, and neither changes a result:

- iterating over batches of a few thousand points, so that the arrays stay in cache and a batch stops when its own points have converged;
- solving for one or two axes in the loop itself, without a call to `astMtrSolveVec`.

Keep each only if it makes one of those benchmarks at least 5 per cent faster and none of the four more than 2 per cent slower.

### AVX2 and AVX-512

Each function for a block has a base build, one for AVX2 and FMA and one for AVX-512, chosen as in `vmath.c`.
The existing configuration checks are used.

## Stages

Each is a separate commit or group of commits, and can be timed by itself.

1. The new file, one pass for each term, and fused arithmetic where every processor being compiled for has it.
2. The combined polynomial and derivatives.
3. The rest of the inverse, as the profile directs.
4. The builds for AVX2 and AVX-512.

## Testing

- `testvpoly` includes `vpoly.c`, and compares each function bit for bit with a plain evaluation that calls `fma` where the rules above say so, and with one that never does. Every build the processor can run must give the bits of the fused one.
- It covers one to four or more factors, terms with no factors, zero powers in every position, block sizes 1, 2, 3, 7, 15, 16, 17, 255 and 256, and infinities and overflow, where a NaN need only match a NaN.
- `testpolymapblock` and `testchebymapblock` still require one large call to give the bits of many small ones. Cases are added for terms whose last axis has a zero power.
- Forward results are compared with those of master to the limit given under Rounding. Inverse results are compared to the tolerance of the inverse.
- Bad inputs and coefficients raise no floating-point exception that they do not raise now.
- The full matrix of builds used for SphMap is run, including `make check`, the tarball, sanitizers, and builds whose own flags include `-ffast-math`.

## Benchmarks

`perf/bench_transform` already covers the forward and inverse transformations.
They are run on the owner's Mac, and by the owner on AMD EPYC 7702P (AVX2) and 9555 (AVX-512), with a script like the one used for SphMap that compares master with each stage.
The base build without FMA must be no slower than master.
On ARM the target is to match the port's forward speed for large arrays to within 10 per cent.

## Also delivered

- News fragments (performance and behaviour), prologue histories, and entries in `PLAN.md` for a new test.
- A patch for the Rust port that fuses the same operations and has AVX2 and AVX-512 builds of its loops, or a note if it cannot be done there simply. Until the port has it, the two differ in the last digits.

## Left to the builder

- The names and argument lists of the functions in `vpoly.h`, and the name of the shared private header.
- Whether the arithmetic for one point is a function of its own or the block function with one point, subject to the limit on small calls.
- Whether 16 points is still the best place to change to the block loop.
- Whether adding two terms in each pass is worth trying. It gives the same bits.
