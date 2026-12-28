# SplineMap Vectorisation Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Make SplineMap several times faster in both directions for 1000 points and more, with results that change only in the last digits.

**Architecture:** A new internal file, `src/vspline.c`, finds the knot intervals of a block of points, forms the basis functions once for each axis, and adds up both outputs and their derivatives from them.
`splinemap.c` keeps every decision about bad and outside points, and runs the inverse one block at a time.
Builds for AVX2 and AVX-512 come last, and are kept only if timings justify them.

**Tech Stack:** C99, CMake and Autotools, GCC and Clang.

**Spec:** `docs/superpowers/specs/2026-12-27-splinemap-vectorisation-design.md`

## Global Constraints

- No build option, attribute or environment variable for users. No change to attributes, dumps or limits.
- All orders from 1 to 6, in any combination on the two axes. Tune for order 4 on both.
- The result for a point does not depend on how many points are transformed with it, or on which, in either direction.
- Every build in the library gives the same bits for finite forward results, on every processor.
- Forward results differ from the present ones by at most `50*DBL_EPSILON` times the largest magnitude among the coefficients that apply. For a derivative the limit is multiplied by `k-1` and divided by the width of the knot interval. Inverses agree to `InvTol`. The same points are bad.
- Every rule under "Behaviour that must not change" in the spec holds.
- `src/vspline.c` includes no AST header but `vspline.h` and `vmath_build.h`, uses no inherited status, and has no static data that is written to.
- Nothing is allocated for each block or each iteration: the work arrays are automatic, and come to less than 32 kB in any one function. (Batches of the PolyMap inverse, which allocate, lost up to half their speed on one AMD processor.)
- Calls with 1 to 7 points become no more than 5 per cent slower.
- C99; British spelling; no new compiler warnings; prologue history updated in every changed file in `src/`; both build systems changed together.
- Comments describe the code, not this plan or earlier versions.
- Never push, and never post to GitHub. The Rust repository is read only.
- New builds go in the scratchpad or in new `build-spline*` directories. Leave `build-dev/`, `build-bench/`, `../ast-base` and `../ast-blk` alone.
- Benchmarks run with nothing else running.

## Review Focus

1. A large call in which some points are bad, NaN, infinite or outside, and lie anywhere in a block, including a block with no good point: the others have the bits they have alone (Tasks 1, 3 and 4).
2. A transformation in place, where the output arrays are the input arrays, in both directions (Tasks 1 and 4).
3. An inverse whose iteration leaves the basic interval but stays within the outermost knots, with `OutUnit` set and clear: each point ends as it does now (Tasks 1 and 4).
4. A position exactly on a repeated interior knot, or on the upper limit when the last knots coincide: the value from the interval that the spec names, with no division by a width of zero (Task 2).
5. An inverse with `InvNiter` of zero, or with every point failing to converge: every such point is bad, and nothing is read before it is set (Task 4).

## Files

| File | Responsibility |
| --- | --- |
| `src/vspline.h`, `src/vspline.c` (new) | Knot intervals, basis functions, sums, the first guess and step of the inverse, and the choice of build |
| `src/splinemap.c` | Calls `vspline.c`; loses `Db2val`, `Dbvalu` and `Dintrv` |
| `ast_tester/testvspline.c` (new) | `vspline.c` against a plain evaluation of the definition |
| `ast_tester/testsplinemapblock.c` (new) | One large call against many small ones, through the public interface |
| `perf/bench_transform.c`, `perf/README.md` | Four new transforms |
| `CMakeLists.txt`, `Makefile.am`, `ast_tester/CMakeLists.txt`, `ast_tester/Makefile.am`, `PLAN.md`, `newsfragments/` | Build and documentation |

## Before Task 1

Rebase `u/timj/splinemap-vectorization` onto the tip of `u/timj/polymap-vectorization` (`git rebase --onto u/timj/polymap-vectorization 6ae3ebb4`).
The branch has only documents, so there are no conflicts.
If the PolyMap branch changes later, rebase again; nothing here depends on how its inverse is divided into batches.

---

### Task 1: Tests, records and benchmarks of the present code

**Files:** Create `ast_tester/testsplinemapblock.c`. Modify `perf/bench_transform.c`, `perf/README.md`, `ast_tester/CMakeLists.txt`, `ast_tester/Makefile.am`, `PLAN.md`.

**Interfaces:**
- Produces: in `testsplinemapblock.c`, `static void check_agree( const char *what, AstMapping *map, int npoint, const double *x, const double *y, int forward )`. It transforms the points in one call, in calls of 1 and of 7, and in one call in place, and requires the same bits from all (two NaNs are the same).
- Produces: `static AstSplineMap *make_spline( int kx, int ky, int nx, int ny, double amp, const char *options )` in the same file, a spline over (-2048:2048) on each axis, with knots repeated `k` times at each end and evenly spaced between. Its coefficients are the Greville abscissae plus a smooth change of at most `amp`, so that it is close to a unit Mapping and has an inverse.
- Produces: in the scratchpad, `splinedump LIBRARY-BUILD OUTPUT`, a program that writes the raw doubles of the cases of Step 4.

- [ ] **Step 1: Write `testsplinemapblock.c`** with these cases, each through `check_agree` with 1030 points in pseudo-random order:
  - `cubic`: orders (4,4), 30 by 30, forward and inverse;
  - `orders`: (1,1), (1,4), (4,1), (2,3), (3,2), (5,6) and (6,6), forward, and inverse for those without a 1;
  - `mixed`: `cubic` with `AST__BAD` in x at every 7th point and in y at every 11th, a NaN at point 100, infinities at 101 and 102, and positions outside at every 13th, forward and inverse, with `OutUnit` 0 and 1. Also assert, forward: a bad input gives two bad outputs; an outside or NaN one gives two bad outputs with `OutUnit=0`, and its own values with `OutUnit=1`;
  - `hopeless`: 300 points, all `AST__BAD`, then all outside, in both directions;
  - `wide knots`: end knots that do not coincide, so that the basic interval is smaller than the box of all the knots, with points between the two, in both directions and with `OutUnit` 0 and 1.
- [ ] **Step 2: Run it.** `ctest -R testsplinemapblock --output-on-failure`. Expected: PASS on the present code. An inverse case may fail because a point that converged outside the box is moved back only if another point needs an iteration. Confirm that this is the cause, leave that case out here, and add it in Task 4.
- [ ] **Step 3: Benchmarks.** Add `spline4_fwd` and `spline4_inv`, for a cubic spline of 30 by 30 coefficients over (-2048:2048) in pixel order (x runs fastest, 4096 to a row), and `spline4r_fwd` and `spline4r_inv` for the random positions the other transforms use. Describe them in the header comment and the README. Run `bench_transform -t spline4_fwd,spline4_inv,spline4r_fwd,spline4r_inv -N 65536`. Expected: about 200 and 900 ns a point in pixel order on the Mac.
- [ ] **Step 4: Record the present results.** In the scratchpad write `splinedump` and run it on a build of this commit. Its cases are the SplineMap of `lsst2.ast` and the whole FrameSet, and `make_spline` for all 36 pairs of orders. Each has 20,011 points, including every knot and both limits, in both directions, with `astRate` for all four derivatives at 500 of them. Write a script `splinecmp.py OLD NEW` that applies the limits in Global Constraints and lists any point that is bad in only one. Expected: comparing a second run with the first reports no difference.
- [ ] **Step 5: Keep a build** of this commit, Release, for the timings of later tasks.
- [ ] **Step 6: Add the test to both build systems and `PLAN.md`, and commit:** `splinemap: test and time large calls`.

---

### Task 2: The arithmetic, with one build

**Files:** Create `src/vspline.h`, `src/vspline.c`, `ast_tester/testvspline.c`. Modify `CMakeLists.txt`, `Makefile.am`, `ast_tester/CMakeLists.txt`, `ast_tester/Makefile.am`, `PLAN.md`.

**Interfaces:**
- Consumes: `VMATH_INLINE` and `MA` from `vmath_build.h`.
- Produces, in `vspline.h`:

```c
/* The highest order, and the largest number of points in a block. */
#define AST__VSPLINE_MAXK 6
#define AST__VSPLINE_BLOCK 64

/* A pair of bivariate splines on the same knots. Coefficient (i,j), i along
   x, is element i + nx*j of "cu" and "cv". */
typedef struct AstVspline {
   int kx, ky;
   int nx, ny;
   const double *tx, *ty;
   const double *cu, *cv;
} AstVspline;

void astVsplineEval( const AstVspline *spline, int n, const double *x,
                     const double *y, int deriv, double *const *out );
void astVsplineGuess( int n, const double *want, const double *got,
                      double *guess );
void astVsplineStep( int n, const double *const *f, double dettol,
                     double minsum, double maxsum, double *dx, double *dy,
                     int *solved );
```

- `astVsplineEval` puts u and v in `out[0]` and `out[1]` and, if `deriv` is set, du/dx, du/dy, dv/dx and dv/dy in `out[2]` to `out[5]`. The caller promises that 1 <= n <= `AST__VSPLINE_BLOCK`, that every position is inside the basic interval on both axes, that `tx[nx] > tx[kx-1]` and `ty[ny] > ty[ky-1]`, and that no output overlaps an input. One point is a block of one.
- `astVsplineGuess` gives `2*want - got`.
- `astVsplineStep` takes the residuals in `f[0]` and `f[1]` and the derivatives in `f[2]` to `f[5]`. It solves for the step with the formulae in `IterInverse` of `polymap.c`, and clears `solved[i]` where the equations are outside the three limits. It is here, and not in `splinemap.c`, so that a build with `-ffast-math` gives a point the same bits wherever it is in a block.

**The recurrence.** For the interval `i` with `t[i] <= x < t[i+1]`, with `R(j) = t[i+j] - x` and `L(j) = x - t[i+1-j]`, start with `N[0] = 1` and for `j = 1` to `k-1` do:

```
saved = 0
for r = 0 to j-1:
   w = N[r]/( t[i+r+1] - t[i+r+1-j] )
   N[r] = saved + R(r+1)*w
   saved = L(j-r)*w
N[j] = saved
```

Each width spans interval `i`, so none is zero.
The derivatives of order `k` come from the values of `w` in the last pass, `j = k-1`: `D[r] = (k-1)*( w[r-1] - w[r] )`, with `w[-1]` and `w[k-1]` taken as zero, and `D[0] = 0` if `k` is 1.
The sum for one row of coefficients is over x, in the order `(c0*B0 + c1*B1) + (c2*B2 + c3*B3)`, and then the two that remain for higher orders; the sum over rows runs from the first to the last.

- [ ] **Step 1: Write `testvspline.c`,** which includes `vspline.c` as `testvpoly.c` includes `vpoly.c`. Its reference evaluates each basis function from the recursive definition in `long double`, taking 0/0 as 0. Its cases:
  - `orders`: all 36 pairs of orders with uneven knots, 200 positions with every knot and both limits among them, against the reference to the limits in Global Constraints;
  - `repeated`: interior knots repeated up to `k` times, with positions on them: the value is that of the interval above;
  - `upper limit`: end knots that coincide and that do not: the value and derivatives are the limits from below;
  - `single interval`: `n == k`;
  - `one and many`: blocks of 1, 2, 3, 7, 8, 15, 16, 17, 63 and 64 give each point the bits of a block of one, in random order and in sorted order, with and without `deriv`; and u and v do not depend on `deriv`;
  - `cubic copy`: the general code, called for a cubic spline, gives the bits of the copy for cubics;
  - `sentinels`: elements after the `n`th of each output are not written;
  - `guess and step`: against plain formulae, with equations that are singular, tiny (1e-201) and huge (1e201), for which `solved` is zero.
- [ ] **Step 2: Add the test and an empty `vspline.c`** to both build systems, with `AST_VMATH_FLAGS` and `VMATH_CFLAGS` as for `vpoly`. Run `ctest -R testvspline`. Expected: it does not build, as the functions are not defined.
- [ ] **Step 3: Implement `vspline.c`.** One `VMATH_INLINE` kernel takes the two orders as arguments, and a call with the constants (4,4) is the copy for cubics. The search tries the interval of the point before, then bisects from `k-1` to `n`; on the upper limit it steps back to the last interval with a width. Products that can be fused use `MA`, and `use_fma` comes from a macro:

```c
/* Whether to fuse. Every build must fuse, or none, to give the same bits. */
#if !defined( VSPLINE_FMA )
#define VSPLINE_FMA 0
#endif
```

- [ ] **Step 4: Run** `ctest -R testvspline`, in the Release and sanitizer builds, and in x86-64 builds with and without `ROSETTA_ADVERTISE_AVX=1`. Expected: PASS in all four.
- [ ] **Step 5: See the test catch a fault.** Take the interval below a repeated knot, and separately leave out one derivative term. Expected: `repeated` and `orders` fail. Restore the source, `touch` it, rebuild, and see the test pass.
- [ ] **Step 6: Commit:** `vspline: arithmetic of splines for a block of points`.

---

### Task 3: The forward transformation and Rate

**Files:** Modify `src/splinemap.c`, `ast_tester/testsplinemapblock.c`.

**Interfaces:**
- Consumes: `AstVspline` and `astVsplineEval`.
- Produces: `static void EvalBlock( AstSplineMap *this, int n, const double *x, const double *y, int deriv, double **out, int *status )`, for any positions and `n <= AST__VSPLINE_BLOCK`. It puts in `out` what `Db2val` gives now for each output and derivative: bad values for a bad position; for one outside, bad values or, with `OutUnit`, the input and derivatives of 1, 0, 0 and 1; and bad values inside if an axis has no interval with a width. It copies the positions that are inside to its own arrays before it writes any output, so `out[0]` and `out[1]` may be `x` and `y`.

- [ ] **Step 1: Write the failing test** `rate` in `testsplinemapblock.c`: a SplineMap of order 1 on x whose x knots all coincide, and `astRate` of output 1 with respect to input 1 at that position. Assert `AST__BAD`. Also assert that `astRate` gives the same bits for a position whatever was transformed before, and equals a central difference to 1e-6 for the cubic.
- [ ] **Step 2: Run it.** Expected: FAIL, with 0 where a bad value is wanted.
- [ ] **Step 3: Implement `EvalBlock`,** and use it in `Transform` for each block of the forward transformation and in `Rate` for one point. A block whose points are all inside need not be gathered and scattered. The validation in `Rate`, and its use of the parent method for an inverted SplineMap, stay.
- [ ] **Step 4: Run** `ctest -R 'spline|wcsconv|lsst2'` in Release and sanitizer builds. Expected: all pass, with `testsplinemapedge` and `testsplinemap_c` unchanged. If a stored result in `wcsconv` differs in its last digits, find the point, show that it is within the limits, and record a ruling before changing the fixture.
- [ ] **Step 5: Compare with the record:** `splinecmp.py` on the forward and `astRate` cases. Expected: nothing outside the limits, except the `astRate` case of Step 1.
- [ ] **Step 6: Time** `spline4_fwd` and `spline4r_fwd` against the build kept in Task 1. Expected: at least 8 times faster in pixel order at 65536 points, and 1 to 7 points no more than 5 per cent slower. If a target is missed, try blocks of 32 and 128 and sums across points, and record what was tried.
- [ ] **Step 7: Commit:** `splinemap: evaluate the splines in vspline.c`.

---

### Task 4: The inverse

**Files:** Modify `src/splinemap.c`, `ast_tester/testsplinemapblock.c`.

**Interfaces:**
- Consumes: `EvalBlock`, `astVsplineGuess`, `astVsplineStep`, and `MTRSOLVE_DETTOL`, `MTRSOLVE_MINSUM` and `MTRSOLVE_MAXSUM` from `matrixmap.h`.
- Produces: `static void InverseBlock( AstSplineMap *this, int n, const double *u, const double *v, double *x, double *y, int *status )`, which `IterInverse` calls for each block. `x` and `y` may be `u` and `v`.

- [ ] **Step 1: Write the failing test** `edge of the box`: a cubic spline whose inverse at some points converges just outside the box of its knots. One such point alone, and the same point in a call with another that needs more iterations, must have the same bits and be inside the box. Add `inverse limits`: `InvNiter=0` and `InvNiter=1` with `InvTol=0` give all bad values, and one hopeless point among 299 good ones leaves the good ones with the bits they have alone.
- [ ] **Step 2: Run it.** Expected: `edge of the box` FAILS; `inverse limits` passes.
- [ ] **Step 3: Implement `InverseBlock`** as the spec's section "The inverse" says:
  - copy the wanted positions, as `x` and `y` may be the same arrays;
  - after each iteration keep the points that have not converged together at the front of the work arrays, with their indices, so that `EvalBlock` sees only those;
  - use `astMtrSolveVec` where `solved` is zero and no value is bad, and a bad result where it gives none;
  - test for convergence with `dx*dx + dy*dy <= InvTol*InvTol*( x*x + y*y )`, with x and y after the step;
  - restrict each result to the box once more when its point has converged;
  - read `InvNiter`, `InvTol` and `OutUnit` once for each call of `IterInverse`.
- [ ] **Step 4: Remove `Db2val`, `Dbvalu`, `Dintrv`** and their prototypes. Add the prologue history for the whole change, including the two changes in behaviour.
- [ ] **Step 5: Run** `ctest -R 'spline|wcsconv|lsst2'` as in Task 3, then the whole suite in Release and sanitizer builds. Expected: all pass.
- [ ] **Step 6: Compare with the record:** the inverse cases and the whole FrameSet. Expected: within `InvTol`, and the same points bad.
- [ ] **Step 7: Time** `spline4_inv`, `spline4r_inv` and the whole of `lsst2.ast`. Expected: at least 12 times faster in pixel order at 65536 points, and 1 to 7 points no more than 5 per cent slower.
- [ ] **Step 8: Commit:** `splinemap: do the inverse in blocks`.

---

### Task 5: AVX2, AVX-512 and fused arithmetic

**Files:** Modify `src/vspline.c`, `ast_tester/testvspline.c`.

**Interfaces:**
- Consumes: `VMATH_USE_AVX2`, `VMATH_USE_AVX512`, `VMATH_AVX2`, `VMATH_AVX512`, `VMATH_HAS_FMA`, `HaveAvx2` and `HaveAvx512`.
- Produces: `EvalAvx2` and `EvalAvx512`, with the arguments of `astVsplineEval`, which chooses between them and the base build once in each call. `astVsplineGuess` and `astVsplineStep` keep one build.

- [ ] **Step 1: Extend `testvspline.c`** to require the bits of the base build from each build that the processor can run, for every case of `orders`, and to print which it ran. With `VSPLINE_FMA` set, a build without the instruction is not compared.
- [ ] **Step 2: Run it.** Expected: it does not build, as `EvalAvx2` is not defined.
- [ ] **Step 3: Add the two builds** as `vpoly.c` does.
- [ ] **Step 4: Run** `testvspline` and `testsplinemapblock` on arm64, and on x86-64 under Rosetta with and without AVX2 offered. Repeat with `-DVSPLINE_FMA=1`. Expected: PASS. Check with `otool -tv` that each build has vectors of its own width.
- [ ] **Step 5: Time fused arithmetic on the Mac:** `spline4_fwd` with `VSPLINE_FMA` 0 and 1.
- [ ] **Step 6: Make a kit for the AMD hosts** in `build-spline-amd/`, like `build-poly-amd3/`. It builds the commit of Task 1, and this one with the base build only, with AVX2, and with AVX2 and AVX-512, each with `VSPLINE_FMA` 0 and 1. It runs the tests, then times the four transforms up to 1,048,576 points. Run it here first with stand-ins for the Linux commands.
- [ ] **Step 7: Commit** `vspline: builds for AVX2 and AVX-512`, and ask the owner to run the kit on EPYC 7702P and 9555.

---

### Task 6: Settle the builds, and finish

**Files:** Modify `src/vspline.c`, `src/splinemap.c`, `PLAN.md`. Create `newsfragments/+splinemap-vectorised.performance` and `newsfragments/+splinemap-vectorised.behaviour`.

- [ ] **Step 1: Decide on fused arithmetic** by the rule in the spec: at least 5 per cent faster forward at 65536 points on one host, and not more than 2 per cent slower on any. If it is not adopted, remove `VSPLINE_FMA` and write the products and sums plainly.
- [ ] **Step 2: Decide on each build** by the rule in the spec, and remove one that fails it.
- [ ] **Step 3: Check that no size is slower** than the commit of Task 1 on any host, beyond 5 per cent for 1 to 7 points.
- [ ] **Step 4: Write the news.** Performance: SplineMap, with the measured gains. Behaviour: results change in the last digits; an inverse no longer depends on the points transformed with it; `astRate` gives a bad value for an axis whose knots all coincide.
- [ ] **Step 5: Run the whole matrix** used for SphMap: GCC 15 and 16, Clang, C99 and C11, static, no threads, sanitizers, x86-64, `-ffast-math`, `-march=x86-64-v3`, `make check`, and a build from the tarball. Expected: all pass, with no new warning.
- [ ] **Step 6: Commit** `splinemap: settle the builds, and news`, and draft the description of the pull request in the scratchpad.
