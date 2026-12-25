# PolyMap and MatrixMap blocked evaluation and a transform benchmark

Date: 2026-12-02

## Intent

Starlink/ast pull request 51 (E. Madison Bray) adds an opt-in SIMD build that
vectorises SphMap, PolyMap and MatrixMap with GCC's `libmvec`, `-ffast-math`
and `#pragma omp simd`.
Inside its PolyMap and MatrixMap kernels is a change that does not depend on
any of that: the loops are inverted so that the innermost loop runs over points, and the points
are taken in cache-sized chunks.
The Rust port applied that loop order on its own, with no fast-math and no
explicit SIMD, and its two-dimensional PolyMap (labelled degree 5 there, though
no power in it exceeds 2) went from 1.4x to about 5x the speed of C at large
point counts with every output bit unchanged (`starlink-astrs`
commit `d5eb37d4`, `docs/reports/2026-10-19-port-progress-report.md`).
In the pull request's own discussion its author agreed the chunking alone "may
have been a pretty big win" but had no before-and-after measurement of it.

This change brings the loop reorganisation into the default build of the C
library, keeps the pull request's author as the author of the code taken from
it, and leaves the pull request itself to carry only what is SIMD-specific.
It also gives the repository a way to measure a change like this: a benchmark
program that compares a build against a baseline run of another build.

## Goals

- PolyMap's `Transform` evaluates sixteen or more points in blocks, points
  innermost, in the default build, with every result identical bit for bit to
  the per-point loop it replaces.
  The transform oracle corpus, which already pins thousands of PolyMap
  outputs, is the proof.
- MatrixMap's `Transform` does the same for a full matrix: the first input's
  term initialises a block of outputs and each further input's term is added
  across the block, bit for bit what the per-point loop gives, including the
  sign of a zero output and the NaN from an infinite input times a zero
  element.
- The rule for bad values is unchanged: an output is bad only if one of its
  terms uses a non-zero power of a bad input, which `testpolymap` pins at 100
  points and which the pull request's "every output bad" fix-up breaks.
- A benchmark program in `perf/`, built with the tests, that records a sweep
  of point counts to a CSV and compares a run against a baseline CSV.
- A demonstration of the speed-up on this host, before and after, in the pull
  request description.
- A C test that drives the blocked loop and the per-point loop over the same
  points and requires bit-for-bit agreement, including bad values at block
  edges, the iterative inverse, a ChebyMap and a transformation in place.

## Non-goals

- Anything that needs `-ffast-math`, `libmvec` or a build option: the SIMD
  pull request keeps its vector `atan2`, `sin` and `cos`, its pragmas, its
  `UseSIMD` attribute and its thread-local switch.
- SphMap.
  Its cost is `atan2`, `sqrt`, `sin` and `cos` per point, which only a vector
  maths library speeds up; the pull request keeps that.
- ChebyMap.
  Its powers are Chebyshev polynomials formed by a recurrence that could be
  blocked the same way; it stays on the per-point loop here, and the
  benchmark times it as a control.
- Committing benchmark numbers to the repository, or running the benchmark in
  CI.
  Numbers belong to one machine and one compiler.

## Approaches considered

### Benchmark baseline

1. **Cherry-pick the pull request's `perf/bench_simd.c` and generalise it**
   (chosen).
   The program already has the right shape: a calibrated batch per point
   count, medians over reps, CSV out, a summary table.
   Its one coupling to the SIMD work is that it pairs a scalar and a SIMD run
   through the `UseSIMD` attribute in one process.
   The generalisation replaces that pairing with a baseline CSV from another
   run, so that the same mechanism compares two builds (before and after a
   change) or two code paths (`-v scalar` against `-v simd`, in a library that
   has the attribute).
2. A Python comparison script over two CSVs.
   Rejected: it adds nothing the C program cannot do in a few lines, and the
   perf directory stays dependency-free.
3. The Rust port's `ast-bench compare --base`, which builds the base commit in
   a worktree and alternates rounds.
   The alternation is the better methodology, but two `libast` builds cannot
   live in one process, so it would have to drive two binaries from a script.
   The README documents the worktree recipe by hand instead.

### Where the chunk size comes from

1. **A fixed block of 256 points** (chosen).
   The Rust port uses 256; the rows of powers and the term buffer for the
   benchmark's degree-2 two-dimensional PolyMap are then 14 KiB and fit in a
   level-1 cache.
   For a degree-5 PolyMap they are 26 KiB, which with the block's inputs and
   outputs is about the size of a 32 KiB level-1 cache.
2. The pull request's `astCPUCacheSize`: 155 lines of CPUID and `sysconf`
   code in `memory.c`, exposed as a public function, giving a chunk of half
   the level-2 cache (about 4,700 points here for the degree-2 PolyMap).
   Measured against fixed blocks of 64 to 65,536 points on this host (see
   Measurements); the level-1-sized block is at least as fast, so the cache
   probe stays with the SIMD pull request, which can still use it to size the
   SIMD chunk.

### Bad values

1. **Evaluate again, point by point** (chosen).
   The blocked loop takes a bad input as zero when it forms the powers, so its
   outputs for that point are nonsense.
   Powers of the `AST__BAD` flag value itself would overflow, and stop a program
   that traps floating-point exceptions.
   After each block, every point with a bad input is evaluated again by the
   per-point code, which applies the rules.
   This is what the Rust port does, and it keeps the bad-value rule exactly.
2. The pull request's fix-up: set every output of such a point bad.
   Rejected: it changes results and fails `testpolymap`.
3. Fall back to the per-point loop for any block containing a bad point.
   Rejected: scattered bad values would put the whole array on the slow path.

### Authorship

The code taken from the pull request is committed with its author as the git
author and no AI attribution, as the owner asked.
The extraction commit's message lists what was changed on extraction (the
pragmas, build gate and `UseSIMD` switch removed; the bad-value fix-up
replaced; the zero-coefficient skip dropped; one allocation for the rows; the
in-place fallback), and the prologue history carries one entry for the
original design and one for those adaptations.
Everything else (the generalised benchmark, the test, the header fix, the
documentation) is in separate commits with the usual attribution.

## Design

### `polymap.c`

`Transform` keeps its validation, `Invert` handling and iterative-inverse
branch, then chooses a loop:

- `TransformLoopBlocked` when there are at least `POLYMAP_BLOCK_MIN` (16)
  points, the `PolyPowers` virtual method is the PolyMap one (so the powers
  are plain powers), and no output array is the same array as an input array.
- `TransformLoopScalar` otherwise.

`TransformLoopScalar` is the old loop over a range of points, with the
workspace for the powers either allocated inside it or supplied by the caller,
so that `TransformLoopBlocked` can call it for a single point with a bad input
without an allocation.
An earlier draft factored the per-point body into a function of its own,
called once per point; that made ChebyMap, which always takes the per-point
path, 12 to 16 per cent slower and PolyMap at one to eight points 2 to 5 per
cent slower, the same cost the Rust port recorded for the same factoring, so
the body stays in the loop.

`TransformLoopBlocked` allocates `row0` (the first row of each input) and one
buffer of `(nrows + 1) * blen` doubles, where `nrows` is the sum over inputs of
`mxpow + 1` and `blen` is `min(256, npoint)`.
The zero-power rows are filled with 1.0 once.
For each block it forms each power of each input as the previous power times
the input (as `PolyPowers` does), then for each output zeroes the output,
and for each term fills the term buffer with the coefficient, multiplies in
the row of each non-zero power in input order, and adds the term to the
output.
A bad coefficient sets the output bad across the block and ends that output's
terms, as the per-point loop does.
The arithmetic per point is the per-point loop's in the same order, so the
bits agree.
Finally each point with a bad input is re-evaluated with
`TransformLoopScalar`; the per-point workspace for that is allocated the first
time it is needed.

The in-place fallback exists because the re-evaluation reads a point's inputs
after the block's outputs are written.
AST's documentation neither promises nor forbids in-place transforms, and the
per-point loop happens to support an output array that is exactly an input
array; the check keeps that working.

### `polymap.h`

The `astPolyPowers` macro named its sixth parameter `offset` but expanded
`point`, so it compiled only where a variable called `point` was in scope.
It is fixed; this is the one change outside the pull request's code.

### `matrixmap.c`

`Transform` keeps its validation and `Invert` handling, then chooses a loop:

- `TransformLoopBlocked` for a full matrix with at least
  `MATRIXMAP_BLOCK_MIN` (16) points when no output array is the same array as
  an input array.
- `TransformLoopScalar` otherwise: the old loops for full, diagonal and unit
  matrices, unchanged.

`TransformLoopBlocked` takes the points in blocks of `MATRIXMAP_BLOCK_POINTS`
(256).
For each block and each output it first checks the row for a bad element,
which makes the output bad at every point of the block; otherwise it sets each
output to `0.0 + m0 * in0`, then for each further input adds `m * in` across
the block, in input order.
The leading `0.0 +` is the per-point loop's `sum = 0.0; sum += ...`, and keeps
a product that is a negative zero from changing the sign of the output; no
term is skipped for a zero element, so an infinite input times a zero element
is NaN as before.
The inputs of a block are first scanned for the flag value (a count, which
vectorises).
If there are any, each is taken as zero in the sums, since the flag value times
an element could overflow and raise a floating-point exception, and then every
output whose element for a bad input is non-zero is set bad at those points.
Unlike PolyMap no point is re-evaluated, since the rule for a matrix is simply
"bad where the element is non-zero".
There is no workspace and no allocation.

The pull request's kernel skipped zero elements and let the first term
initialise the output without the `0.0 +`; both change bits in corner cases
(a negative zero output, a non-finite input), so neither is kept.
It also sent the whole call to the per-point loop if any element was bad;
filling the row is simpler and exact.

### `perf/`

`bench_transform` (renamed from `bench_simd`) times eleven transforms over the
pull request's sweep of point counts: SphMap both ways, the degree-2 PolyMap
and its iterative inverse, the degree-1 and degree-5 PolyMaps, a degree-3
ChebyMap, the diagonal and full 2x2 MatrixMaps, a full 3x3 MatrixMap, and a
series CmpMap of the full 2x2 MatrixMap, the degree-5 PolyMap and the full
2x2 MatrixMap.
The CmpMap is not simplified, so its components see the batches of at most
8,192 points into which a series CmpMap splits a transformation, as they do
in a WCS pipeline.
Options: `-o` CSV, `-r` reps, `-N` largest point count, `-t` transform list,
`-v default|scalar|simd` (through `astHasAttribute( map, "UseSIMD" )`, so
the program needs no knowledge of the build), `--baseline` CSV and
`--markdown`.
The summary gives, per transform and point count, the baseline throughput,
the new throughput and their ratio.
A smoke ctest runs the smallest point counts once so that the program cannot
rot.
`perf/README.md` gives the worktree recipe for a before-and-after comparison
and the caveats.

### Tests

`ast_tester/testpolymapblock.c` transforms the same points in one call and in
calls of fewer than sixteen points, and compares the bits.
`ast_tester/testmatrixmapblock.c` does the same for MatrixMap, and also pins
the sign of a zero output, the NaN from an infinite input, a bad element,
non-square matrices and the inverse matrix.
The existing `testpolymap` bad-input case and the transform oracles cover the
rest.

## Measurements

The tables are in the pull request description; they belong to one host (an
AMD EPYC 7713P with 512 KiB of level-2 cache per core, GCC 14.4 at `-O3` for
the baseline x86-64 instruction set, so SSE2 vectors of two doubles), and are
not repeated here.
In summary, with `perf/bench_transform` run on master and on this branch one
after the other:

- The degree-2 PolyMap is 1.4x faster at 16 points, 3x from 256 points and
  3.4x to 3.8x from 1,024 points to 16.7 million.
- The degree-1 PolyMap is 3x faster from 512 points and 3.2x to 3.6x from
  4,096.
- The iterative inverse of the degree-2 PolyMap, which is Newton iterations
  of the forward transformation over all the points, is 1.8x to 1.9x faster
  from 256 points.
- The full 2x2 MatrixMap is 1.2x faster at 32 points, 2.2x at 256, 3.3x at
  1,024, 4.1x to 5.1x from 4,096 to 1 million, and 3.4x to 3.5x at 4 to 16.7
  million, where it reaches the throughput of the diagonal matrix and is bound
  by memory bandwidth.
- The full 3x3 MatrixMap is 2.7x faster at 256 points, 3.7x at 1,024, 4.1x to
  4.2x from 4,096 to 262,144, and 2.8x to 3.2x from 1 million.
- Below 16 points nothing changes: the per-point loop is the original one
  moved into `TransformLoopScalar`, and the branch measures within the
  run-to-run noise, which a build compared against itself at those sizes
  puts at 0.94x to 1.03x.
  SphMap, the diagonal MatrixMap, whose loop is unchanged, and ChebyMap are
  within that noise at every size.

The block size was chosen by running the same benchmark against builds with
blocks of 64, 1,024, 4,096 and 65,536 points.
Blocks of 64 and 1,024 are within noise of 256 (64 is a little slower for the
degree-1 PolyMap, 1,024 a little faster for the degree-2), while 4,096, which
is what half the level-2 cache gives for the degree-2 PolyMap here, is 8 to
16 per cent slower from 4,096 points up and 65,536 is 13 to 20 per cent
slower.
So the cache-sized chunk of the pull request does not pay in the default
build, and the level-1-sized block of the Rust port is kept.

## Left to the builder

- Nothing in the C; the design above is what was built.
- Follow-ups, each its own change: a blocked ChebyMap recurrence; dropping
  the `if( pow > 0 )` branch from the per-point loop for a point whose powers
  are all good, which the Rust port measured at 53 to 38 ns per point.
  Both are done by the ChebyMap speed-up,
  `docs/superpowers/specs/2026-12-09-chebymap-speed-up-design.md`.
