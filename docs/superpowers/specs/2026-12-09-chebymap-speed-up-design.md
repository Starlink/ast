# ChebyMap speed-up: blocked evaluation, a cheaper Newton solve and an inverse oracle

> **The solver of section 2 was not used.** Pull request 136, which was merged
> first, replaced `palDmat` in both iterative inverses with `astMtrSolveVec`.
> That solves two or three equations directly, and whether it takes a matrix to
> be singular does not depend on the units of the axes, as the two 1e-20 tests
> of `palDmat` and of `astPolySolve` do.
> There is therefore no `astPolySolve` in the library, and this work does not
> change how the Newton systems are solved.
> The text below is as it was written.

Design note, 2026-12-09.
Builds on the blocked PolyMap and MatrixMap evaluation of
`2026-12-02-polymap-speed-up-design.md` (pull request 121) and on the ChebyMap
bounded iterative inverse of pull request 81.

## Intent

A ChebyMap is now at parity with PolyMap in what it can do, but not in speed.
Measured in the `build-perf` tree (GCC 14.4, `-O3`) at 16384 points:

| transformation | Mpx/s |
| --- | --- |
| ChebyMap forward, degree 3, 12 terms | 21 |
| PolyMap forward, the same 12 terms | 82 |
| ChebyMap iterative inverse | 2.3 |
| PolyMap iterative inverse | 7.1 |

The forward gap is entirely that `Transform` in `src/polymap.c` uses
`TransformLoopBlocked` only when the `PolyPowers` slot of the virtual function
table is PolyMap's own, and ChebyMap overrides it.
The inverse gap has three parts, measured with `perf` on the inverse alone:
about half is polynomial evaluation (the forward map, the Jacobian maps, which
`GetJacobian` in `src/chebymap.c` builds as ChebyMaps, and the backtracking
trials), about a quarter is the Newton loop's own bookkeeping, and about a
sixth is `palDmat`, the general PAL Gauss-Jordan routine, called once per point
per iteration to solve a 2x2 system.

This work closes the forward gap, removes the solver cost from both classes'
iterative inverses, trims the per-point loop that remains for small batches and
bad points, and records the iterative inverses in the transform oracle so that
all of this, and any later change, is held to today's results.

## Goals

- A ChebyMap of sixteen or more points evaluates through the blocked loop, bit
  for bit the same as the per-point loop.
- Both iterative inverses solve their per-point Newton systems without
  `palDmat`, keeping its singularity decisions.
- The per-point loop skips its per-input tests for a point whose powers are all
  good, bit for bit the same as before.
- `bench_transform` times the ChebyMap iterative inverse as `cheby3_inv`.
- The transform oracle holds converged iterative-inverse sections for a
  two-dimensional and a three-dimensional ChebyMap and a three-dimensional
  PolyMap, captured before the solver changes.

## Non-goals

- Compacting the Jacobian evaluation to unconverged points: in the measured
  case every Jacobian was needed for the convergence test, so it only pays for
  strongly non-linear maps.
- Clenshaw summation: it changes bits and does not fit a sparse
  multi-dimensional term list.
- Fusing the forward and Jacobian evaluations into one pass, or reducing the
  Newton loop's bookkeeping: both are larger restructurings with smaller gains.
- SIMD pragmas or build gates: as in pull request 121, the loop order alone is
  the gain.
- Changing which points converge, how many iterations are taken, or any result
  by more than solver rounding.

## Anti-goals

- Any change to the bits a PolyMap or ChebyMap forward evaluation produces.
  The blocked and per-point paths must agree exactly, as `testpolymapblock`
  already requires of PolyMap.
- A subclass of PolyMap that overrides `astPolyPowers` but not the new block
  hook must never be evaluated by the blocked loop as an ordinary polynomial.
- A regenerated oracle that churns existing sections with this host's rounding.
  Only new sections are added.

## Constraints

- C99 in `src/`, public C API only in tests, C11 for every test.
- Prologue histories in `src/polymap.c`, `src/polymap.h` and `src/chebymap.c`
  record each change.
- No new warnings in `build-warn` (Debug, sanitizers, `AST_ENABLE_WARNINGS`);
  tests pass in `build-warn` and `build-rel`, run with the LD_PRELOAD recipe
  this host needs.
- British spelling throughout.
- News fragment: one `performance` fragment covering the blocked ChebyMap,
  the solver, the per-point loop and the benchmark.
  No result changes by a single bit, so there is no `behaviour` fragment.
  There is no pull request yet, so it is named
  `+chebymap-speed-up.performance` and renamed to the pull request number
  when one is opened.
- `docs/issues/2026-12-02-chebymap-per-point-evaluation.md` is resolved by
  this work (both its sections) and is deleted in its own commit, since
  `docs/issues` holds open issues only.
- Fixtures added to `ast_tester/fixtures/simplify` need a row in
  `simplify/cases.txt` and sections in `simplify_fixtures.oracle`, or the
  coverage scan fails.
  Only `simplify/cases.txt` is in the default distribution; the dumps and the
  oracle are not.

## Approaches considered

### Blocked ChebyMap evaluation

1. Duplicate `TransformLoopBlocked` in `chebymap.c` with the Chebyshev
   recurrence inlined.
   Rejected: two copies of the term loop to keep identical, which the original
   author's comment in `Transform` already warns against.
2. Teach the PolyMap blocked loop about ChebyMap, testing the class and reading
   its scale arrays.
   Rejected: breaks the class boundary and still does not help a third
   subclass.
3. A protected virtual block-wise powers method, with a PolyMap implementation
   and a ChebyMap override, and the blocked loop calling it.
   **Chosen.** One term loop, one recurrence per class, each the same arithmetic
   as its per-point method.

### Newton solve

1. Closed-form 2x2 and 3x3 solves, with `palDmat` kept for larger systems.
   Fastest for the common sizes, but two code paths and a second singularity
   rule.
2. A small elimination with partial pivoting that solves only, skipping the
   explicit inverse and the un-permutation `palDmat` computes, and keeps its
   1e-20 pivot and running-determinant tests.
   **Chosen by the user.** One path for every size and identical singular
   decisions.
   The builder check refined it: `palDmat`'s pivot at each later column
   depends on its row arithmetic, so matching its singular decisions already
   means copying that arithmetic, and once copied, eliminating the right-hand
   side above the pivot as well as below reproduces its solution bit for bit
   at every size for a few flops more.
   The design takes that refinement, so the solver changes no result at all.

### Iterative-inverse oracle

1. A fourth oracle file with its own corpus directory, generator and checker
   arguments.
   Rejected: machinery for three fixtures.
2. Negative fixtures in the simplify corpus, which already feeds the transform
   oracle and already holds two forward-only fixtures whose inverse sections
   are iterative: `neg_chebymap_standalone.map` (6 converged rows of 24, the
   rest sampled outside its box) and `lsst.map` (24 of 24, PolyMap).
   **Chosen.** New fixtures with declared domains, so every row converges.

## Design

### 1. The block-wise powers hook

A new protected virtual method on PolyMap, declared in `src/polymap.h` beside
`astPolyPowers` with the same macro form:

```c
int astPolyPowersBlock( AstPolyMap *this, double **work, int stride,
                        int ncoord, const int *mxpow, double **ptr,
                        int start, int npoint, int fwd, int *redo );
```

- `work[coord]` points at row zero of the rows for input `coord`; row `p` is
  `work[coord] + p*stride`, each row holding at least `npoint` values.
  Row zero is the caller's and is always 1.0; the method fills rows 1 to
  `mxpow[coord]` for points `start` to `start+npoint-1` of `ptr`.
- `redo[point]` (`npoint` values, indexed from zero within the block) is set
  by the method to 1 for a point whose block results must be discarded and
  evaluated again one point at a time, otherwise 0.
  The method returns the number of points it flagged.
  When that number is zero the caller does not read `redo`, so the method
  need not have written it; when it is non-zero every element has been
  written.
- Every input has at least two rows, `max(2, mxpow[coord] + 1)`, as the
  per-point workspace already does, because ChebyMap's per-point method
  writes the first power of an input it then uses no power of, and its block
  override does the same.

PolyMap's implementation forms each row as the previous row times the input
value, the arithmetic `TransformLoopBlocked` does now.
It counts the input values equal to `AST__BAD` in the loop that stores the
first power, which the compiler vectorises, and only when there are any does it
write `redo`, setting it for a point with any such input.
The usual block has none, and then costs no flag stores at all.

ChebyMap's override, when the transformation has scale arrays, scales the
block into row 1 (`x*scale + offset`, the same expression as `PolyPowers`),
then forms each further row as `2.0*x*T(p-1) - T(p-2)` with `x` read from
row 1, written as the same expression as the per-point recurrence so that the
compiler's contraction choices match, and sets `redo` for a point with a bad
input or with `!(fabs(x) <= 1.0)` on any axis, which is the per-point method's
out-of-domain test with its NaN behaviour, and returns the number of points
it set.
When the transformation has no scale arrays (a legacy ChebyMap whose
coefficients describe an ordinary polynomial) it calls the parent
implementation, as `PolyPowers` does.

`TransformLoopBlocked` calls the hook for each block in place of its inline
row loop, and after the term accumulation evaluates each point with `redo` set
through `TransformLoopScalar`, which is what it does now for points it finds
by scanning the inputs for `AST__BAD`; that scan is replaced by `redo`.
When the hook returns zero the block is not scanned at all, so the per-point
test of every input that the loop did before is gone from the usual block,
which is why the PolyMap forward sweeps also speed up.
When the hook flags every point of the block, which is common where a large area
of positions is bad or outside the domain, the terms are not accumulated, since
none of the sums would be used, and one call of `TransformLoopScalar` evaluates
the whole block.

`Transform` uses the blocked loop when `npoint >= POLYMAP_BLOCK_MIN`, no
output array is an input array, and either the `PolyPowers` slot is PolyMap's
own or the `PolyPowersBlock` slot is not PolyMap's own.
The last clause is the anti-goal above: a subclass that overrides the
per-point powers without the block hook stays per point.

The ChebyMap vtable initialiser saves the parent pointer and installs the
override, as it does for `PolyPowers`.

### 2. The solver

A protected function in `src/polymap.c`, declared in `src/polymap.h` under
`astCLASS`:

```c
int astPolySolve( int n, double *mat, double *vec );
```

It solves `mat . x = vec` for an `n` by `n` row-major `mat` in place, leaving
the solution in `vec`, and returns non-zero if the system is singular.
It is `palDmat` (`pal/palDmat.c`) with the work that only the matrix inverse
needs removed, and nothing else altered, so that its solution is bit for bit
`palDmat`'s and its singular decisions are `palDmat`'s:

- the same partial pivoting, choosing the largest magnitude in the column at
  or below the diagonal, and the same row swap of `mat` and `vec`;
- the same 1e-20 tests, on the chosen pivot's magnitude and on the running
  product of the pivots, which declare the system singular;
- the same row arithmetic: the reciprocal of the pivot is formed once, the
  pivot row and the right-hand side are multiplied by it, and every other row,
  above the pivot as well as below, has the pivot row times its own entry in
  the pivot column subtracted from it, right-hand side included;
- omitted: the updates of columns already eliminated, the sign flip and
  scaling of the pivot column, the `iw` permutation record and the final
  un-permutation, which only build the inverse matrix.

On a singular system it returns at once; the contents of `mat` and `vec` are
then undefined, as `palDmat`'s are.
The builder may unroll `n == 2` inside the function provided the operations
and their order are unchanged, so the bits are too.

`IterInverse` in `src/polymap.c` and in `src/chebymap.c` call it in place of
`palDmat`, and drop the `iw` work array and `det`.
Nothing else changes in either loop.
`palDmat` stays in the library for its other callers.

Because the bits are unchanged, PolyMap's inverse, which passes matrices
holding `AST__BAD` straight to the solver and takes its bad outputs from the
singular verdict, behaves exactly as before.
The builder checks this directly: the iterative-inverse outputs of the build
before this step and the build after it must agree bit for bit on the sampled
points of the new oracle fixtures and on the benchmark's inputs.
The oracle's tolerance check is then a second, looser guard.

### 3. The per-point term loop

In `TransformLoopScalar`, after `astPolyPowers`, test once per point whether
any input with `mxpow > 0` has `AST__BAD` in its first power.
If none has, accumulate the terms with no per-input tests: for each term,
start from the coefficient (still stopping on a bad coefficient, as now), then
multiply by `work[in][pow]` for every input in order, including the zero power,
whose value is exactly 1.0 and so leaves the term unchanged bit for bit.
Otherwise run the present loop.
A ChebyMap point outside its domain has bad first powers and takes the present
loop, so the out-of-domain rule is untouched.

### 4. The benchmark

`bench_chebymap` in `perf/bench_transform.c` gains a `cheby3_inv` sweep built
as `bench_polymap` builds `poly2_inv`: the largest sweep's inputs are
transformed forward, and the inverse sweep is fed with those outputs.
The ChebyMap has no inverse coefficients, so `IterInverse` defaults on.
The sweep is added first, so its numbers before the other changes are the
baseline for the news fragment.

### 5. The oracle fixtures

Three negative fixtures from `ast_tester/gen_simplify_fixtures.c`, each with
`IterInverse` set explicitly to 1 so the dump says what it is for:

- `neg_chebymap_iterinverse_2d`: two inputs, two outputs, the degree-3
  coefficients of the benchmark's `cheby3` over its box.
- `neg_chebymap_iterinverse_3d`: three inputs, three outputs, degree 2, a
  dominant linear part with small cross terms, over a box.
- `neg_polymap_iterinverse_3d`: three inputs, three outputs, degree 2, mild
  non-linearity over a box on which Newton converges from the linear guess.

Each ChebyMap box is symmetric about zero with a power-of-two half-width, so
that its edges scale to exactly plus and minus one on every host, fused
multiply-add or not; the first two sampled rows of a section are the all-low
and all-high corners, which would otherwise fall outside the domain by a
rounding error on some hosts.
Each gets a range in `transform_oracle_domains.txt` equal to its box (the
PolyMap one a box inside which every sampled point converges), with a comment
saying so, and a `yes` row in `simplify/cases.txt`.
`gen_simplify_fixtures` writes every fixture to a fixed relative path, so it
is run from a temporary directory and only the three new dumps are copied
into the tree.
Their sections are generated with `build-dev`'s `gen_transform_oracle` into a
temporary file and spliced into `simplify_fixtures.oracle` by section header,
at the alphabetical position the generator would give them; no existing
section changes.
The sections carry this host's rounding; the user may regenerate them on their
own machine.
This step lands before the solver change.

### 6. Test

`ast_tester/testchebymapblock.c`, after `testpolymapblock.c`: the same points
transformed in one call and in calls of fewer than sixteen points must agree
bit for bit, for

- a degree-3 two-dimensional ChebyMap over several blocks with a partial final
  block;
- bad inputs scattered through the points, including at the first and last
  point of a block;
- points outside the box, on one axis and on both, including at block edges,
  and an output whose terms use only the zero power of the out-of-domain axis,
  which must stay good;
- a legacy ChebyMap with no scale arrays, read with `astFromString` from a
  dump without bounds, which takes PolyMap's powers;
- the inverse Chebyshev coefficients through `Invert`;
- the iterative inverse;
- exactly sixteen and fifteen points;
- a transformation in place.

It is registered in `ast_tester/CMakeLists.txt`, `ast_tester/Makefile.am` and
`PLAN.md`.
The `ChebyMap` case in `testpolymapblock.c`, whose comment says a ChebyMap
always evaluates one point at a time, keeps its assertion and loses that
sentence.

### Order of commits

1. `cheby3_inv` sweep.
2. Oracle fixtures, domains, cases, manifest, spliced sections.
3. Block hook: header, PolyMap implementation, blocked loop, `Transform`
   condition; ChebyMap override; test; registration.
4. Solver and both callers, with the bit-for-bit before-and-after check.
5. Per-point term loop.
6. Delete the resolved issue note; performance fragment; design-note
   cross-reference from `2026-12-02-polymap-speed-up-design.md`; `PLAN.md`.

The base is the rebased `polymap-speed-up` branch, since master has pull
request 81 but not 121; the work goes on a new branch
`u/timj/chebymap-speed-up` stacked on it.

Each of 3, 4 and 5 is checked in `build-warn` (full suite) and `build-rel`
(the PolyMap, ChebyMap and oracle tests) before the next starts, and timed
with `bench_transform` against the step-1 baseline.

## Left to the builder

- Exact names and prologue wording, within the conventions above.
- The coefficients and boxes of the 3-D fixtures, subject to every oracle row
  converging.
- How `redo` is sized and reused across blocks.
- Whether the legacy-ChebyMap test case needs a helper to strip the bound
  keywords from a dump, or a literal dump string.
