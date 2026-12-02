# PolyMap blocked evaluation and a transform benchmark

Date: 2026-12-02

## Intent

Starlink/ast pull request 51 (E. Madison Bray) adds an opt-in SIMD build that
vectorises SphMap, PolyMap and MatrixMap with GCC's `libmvec`, `-ffast-math`
and `#pragma omp simd`.
Inside its PolyMap kernel is a change that does not depend on any of that: the
loops are inverted so that the innermost loop runs over points, and the points
are taken in cache-sized chunks.
The Rust port applied that loop order on its own, with no fast-math and no
explicit SIMD, and its degree-5 PolyMap went from 1.4x to about 5x the speed of
C at large point counts with every output bit unchanged (`starlink-astrs`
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
- MatrixMap and SphMap.
  The pull request reorganises MatrixMap too, and the Rust port found the same
  gain there; that is a separate change with its own measurement.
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
   The Rust port uses 256; the rows of powers and the term buffer for a
   degree-5 two-dimensional PolyMap are then 14 KiB and fit in a level-1
   cache.
2. The pull request's `astCPUCacheSize`: 155 lines of CPUID and `sysconf`
   code in `memory.c`, exposed as a public function, giving a chunk of half
   the level-2 cache (about 4,700 points here).
   Measured against fixed blocks of 64 to 65,536 points on this host (see
   Measurements); the level-1-sized block is at least as fast, so the cache
   probe stays with the SIMD pull request, which can still use it to size the
   SIMD chunk.

### Bad values

1. **Evaluate again, point by point** (chosen).
   The blocked loop forms the powers of the `AST__BAD` flag value for a bad
   input, so its outputs for that point are nonsense.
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

### `perf/`

`bench_transform` (renamed from `bench_simd`) times eight transforms over the
pull request's sweep of point counts: SphMap both ways, the degree-5 PolyMap
and its iterative inverse, the degree-1 PolyMap, a degree-3 ChebyMap, and the
diagonal and full 2x2 MatrixMaps.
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
The existing `testpolymap` bad-input case and the transform oracles cover the
rest.

## Measurements

The tables are in the pull request description; they belong to one host (an
AMD EPYC 7713P with 512 KiB of level-2 cache per core, GCC 14.4 at `-O3` for
the baseline x86-64 instruction set, so SSE2 vectors of two doubles), and are
not repeated here.
In summary, with `perf/bench_transform` run on master and on this branch one
after the other:

- The degree-5 PolyMap is 1.4x faster at 16 points, 3x from 256 points and
  3.4x to 3.8x from 1,024 points to 16.7 million.
- The degree-1 PolyMap is 3x faster from 512 points and 3.2x to 3.6x from
  4,096.
- The iterative inverse of the degree-5 PolyMap, which is Newton iterations
  of the forward transformation over all the points, is 1.8x to 1.9x faster
  from 256 points.
- Below 16 points nothing changes: the per-point loop is the original one
  moved into `TransformLoopScalar`, and the branch measures within the
  run-to-run noise, which a build compared against itself at those sizes
  puts at 0.94x to 1.03x.
  SphMap, MatrixMap and ChebyMap are unchanged within that noise at every
  size.

The block size was chosen by running the same benchmark against builds with
blocks of 64, 1,024, 4,096 and 65,536 points.
Blocks of 64 and 1,024 are within noise of 256 (64 is a little slower for the
degree-1 PolyMap, 1,024 a little faster for the degree-5), while 4,096, which
is what half the level-2 cache gives for the degree-5 PolyMap here, is 8 to
16 per cent slower from 4,096 points up and 65,536 is 13 to 20 per cent
slower.
So the cache-sized chunk of the pull request does not pay in the default
build, and the level-1-sized block of the Rust port is kept.

## Left to the builder

- Nothing in the C; the design above is what was built.
- Follow-ups, each its own change: MatrixMap's loop order (the pull request
  and the Rust port both have it); a blocked ChebyMap recurrence; dropping
  the `if( pow > 0 )` branch from the per-point loop for a point whose powers
  are all good, which the Rust port measured at 53 to 38 ns per point.
