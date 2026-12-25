# SphMap Vectorisation Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Make SphMap faster on every platform with branchless trigonometric kernels, ported from the Rust port, that give the same bits everywhere.

**Architecture:** A new internal file, `src/vmath.c`, holds the kernels and two block functions that classify, compute and repair up to 256 points.
`SphMap`'s `Transform` only loops over blocks.
On x86-64 the same code is also compiled for AVX2 and FMA and chosen at run time.

**Tech Stack:** C99, CMake and Autotools, GCC and Clang.

**Spec:** `docs/superpowers/specs/2026-12-25-sphmap-vectorisation-design.md`

**Rust source:** `/Users/timj/work/lsst/starlink-astrs/crates/starlink-ast/src` (`$RS` below), read only.

## Global Constraints

- Always on: no build option, attribute or environment variable selects the old arithmetic.
- No `libmvec`, OpenMP, `-ffast-math`, `target_clones` or CPU-specific intrinsics.
- Each arctangent, sine and cosine is within 1 ULP of the exact value, rounded.
- A point gives the same bits whatever the number of points in the call.
- A bad value never enters the arithmetic.
- `src/vmath.c` includes no AST header other than `vmath.h` (and `config.h`), and uses no inherited status.
- Nothing is added to `ast.h`.
- C99; British spelling; no new compiler warnings; prologue history updated in every changed file in `src/`.
- Port the Rust arithmetic operation for operation, with fdlibm's notice and the comments that justify it.
- Both build systems are changed together.
- Never push, and never post to GitHub.
- Builds go in new directories (`build-sph*`); leave `build-dev/` and `build-bench/` alone.

## Review Focus

1. The library built with `-ffast-math` in `CFLAGS`: results stay right to a few ULP, by libm (Task 2).
2. In-place transformation in which the outputs are the input arrays in a different order, with bad and zero points: same results as out of place (Task 3).
3. A block of mostly ordinary points with one on the equator or prime meridian: that point's other coordinate has the kernel's bits, not libm's (Task 3).
4. An inverted SphMap, and a SphMap with a non-zero `PolarLong`, on more than one block: poles and direction are right in every block (Task 3).
5. Longitude or latitude of `-0.0` in the inverse: the sign of the zero in y or z is as before (Task 3).

## Files

| File | Responsibility |
| --- | --- |
| `src/vmath.h`, `src/vmath.c` | Kernels, block functions, run-time choice of build |
| `src/sphmap.c` | `Transform` loops over blocks |
| `ast_tester/testvmath.c` | Kernels against double-double references and the Rust fixture |
| `ast_tester/testsphmapblock.c` | SphMap through the public interface |
| `ast_tester/fixtures/vmath/kernels.txt`, `sphmap.txt` | Bits from the Rust kernels |
| `CMakeLists.txt`, `configure.ac`, `Makefile.am`, `ast_tester/CMakeLists.txt`, `ast_tester/Makefile.am`, `ast_tester/fixtures/DIST_MANIFEST` | Build and distribution |
| `src/plot.c` | Only if a CI grid fails (Task 7) |

---

### Task 1: Kernels, checked against Rust

**Files:**
- Create: `src/vmath.h`, `src/vmath.c`, `ast_tester/testvmath.c`, `ast_tester/fixtures/vmath/kernels.txt`
- Modify: both `ast_tester` build files, `DIST_MANIFEST`, `CMakeLists.txt`, `configure.ac`, `Makefile.am`, `PLAN.md`

**Interfaces:**
- Produces, in `vmath.h`:

```c
#define AST__VMATH_BLOCK 256
double astVmathAtan2( double y, double x );
void astVmathSinCos( double x, double *s, double *c );
```

- Produces, static in `vmath.c` (the test includes `vmath.c`, so it can call these):

```c
static VMATH_INLINE double Atan2Kernel( double y, double x, int use_fma );
static VMATH_INLINE int Atan2Covers( double y, double x );
static VMATH_INLINE void SinCosKernel( double x, double *s, double *c );
static VMATH_INLINE int SinCosCovers( double x );
```

  `use_fma` is always a literal constant at the call. `VMATH_INLINE` is `inline __attribute__((always_inline))` with GCC and Clang, else `inline`.
- Produces: the CMake variable `AST_VMATH_FLAGS` and the Automake variable `$(VMATH_CFLAGS)`.

- [ ] **Step 1: Record the Rust results.**
  In the scratchpad, make a small crate with copies of `$RS/vmath/*.rs` and `$RS/test_inputs.rs`.
  Write `kernels.txt`: a header comment naming the `starlink-astrs` commit and the generation method, then one record per line as 16-digit hexadecimal bit patterns:
  `A y x atan2` and `S x sin cos`.
  Use 1500 of each, covered inputs only: `angle_pairs`, the atan2 interval boundaries (7/16, 11/16, 19/16, 39/16, 1) and three doubles either side in all quadrants, and multiples of pi/4 from -40 to 40 with two doubles either side.
  Do not change the Rust repository.

- [ ] **Step 2: Write `testvmath.c`,** starting with `#include "vmath.c"`. Tests, each printing the failing input:

| Test | Assertion |
| --- | --- |
| `test_rust_bits` | every fixture record matches bit for bit, for `use_fma` 0, and for 1 where the build has hardware FMA; the number of records read is 3000 |
| `test_atan2_ulp` | 10^6 `angle_pairs` and the boundary ratios: within 1 ULP of the reference |
| `test_sincos_ulp` | 5x10^5 pairs and the pi/4 multiples: within 1 ULP of the reference |
| `test_atan2_limits` | the table in Rust's `atan2_covers_limits_are_exact`, less the rows with an argument of 2^511 or more, which must all be rejected |
| `test_sincos_limits` | rejects 0, -0, NaN, infinities, 1e7; accepts 5e-324, 1e6 and their negatives |
| `test_covers_quiet` | after `feclearexcept`, `Atan2Covers` raises neither `FE_OVERFLOW` nor `FE_INVALID` for (1000, 1000), (2^510, 2^-900), (`-DBL_MAX`, 1), (1, `-DBL_MAX`) |
| `test_single_value` | `astVmathAtan2` and `astVmathSinCos` equal the kernel's bits where covered, and equal libm's for zeros of both signs, infinities, NaN and 1e7 |

  Port the double-double references `sin_cos_reference` and `atan2_reference`, and SplitMix64, from `test_inputs.rs`.
  Register the test in both build systems, compiled with the library's vmath options, and add the fixture to `DIST_MANIFEST`.

- [ ] **Step 3: Run it and see it fail** to compile, as `vmath.c` does not exist.

- [ ] **Step 4: Write the kernels** from `atan2.rs` and `sincos.rs`, with the four differences given in the spec:
  - quadrant: `q = fnum - 4.0*( ( fnum*0.25 + TOINT ) - TOINT )`; then select on `q == 0`, `fabs( q ) == 2`, `q == 1`, else -1;
  - covers, with `&&` so that nothing is evaluated for an oversized argument: `ax < 2^511 && ay < 2^511 && ay >= 2^-967 && ay*2^-498 < ax*2^498 && ay*2^511 >= ax*2^-511`;
  - the finiteness tests become `fabs( v ) <= DBL_MAX` selects;
  - under `__FAST_MATH__`, or if `FLT_EVAL_METHOD` is not 0, define `VMATH_LIBM_ONLY`, for which both covers functions return 0. `testvmath` then runs only the libm part of `test_single_value`.

- [ ] **Step 5: Add the compiler options,** each tested on its own, in this order, since Clang's `-fno-fast-math` resets the ones after it:
  `-fno-fast-math -fno-math-errno -fno-trapping-math -ffp-contract=off -ftree-vectorize`, and `-fvect-cost-model=dynamic` for GCC only.
  - CMake: `check_c_compiler_flag`, then `set_source_files_properties( src/vmath.c PROPERTIES COMPILE_OPTIONS ... )`.
  - Automake: test each with `-Werror`; build `vmath.c` as `libast_vmath.la`, added to the existing `noinst_LTLIBRARIES`, with the PIC options `libast` uses, and add it to all four forms of `libast_la_LIBADD`.
  - If `-ffp-contract=off` is refused, use `#pragma STDC FP_CONTRACT OFF`.
  - A comment beside the options says that a user's `-ffp-contract=fast` in Automake's `CFLAGS` overrides them and that `testvmath` then fails.

- [ ] **Step 6: Run the test** with Apple clang and GCC 16:

```sh
cmake -B build-sph -DCMAKE_BUILD_TYPE=Release -DAST_C_STANDARD=11 -DAST_ENABLE_WARNINGS=ON
cmake --build build-sph -j8 && ctest --test-dir build-sph -R testvmath --output-on-failure
```

  Repeat in `build-sph-gcc` with `-DCMAKE_C_COMPILER=/opt/homebrew/bin/gcc-16`, and in `build-sph-x86` with `-DCMAKE_OSX_ARCHITECTURES=x86_64 -DAST_WITH_YAML=OFF -DCMAKE_DISABLE_FIND_PACKAGE_PkgConfig=ON`.
  Expected: PASS in all three, with no warnings from the new files.

- [ ] **Step 7: Commit** `vmath: branchless atan2 and sincos kernels ported from the Rust port`.

---

### Task 2: Block functions that vectorise

**Files:** Modify `src/vmath.h`, `src/vmath.c`, `ast_tester/testvmath.c`

**Interfaces:**
- Consumes: Task 1's kernels and single-value functions.
- Produces, for `1 <= n <= AST__VMATH_BLOCK`; the output arrays may be the input arrays:

```c
void astVmathCartToSph( int n, double bad, double polarlong,
                        const double *x, const double *y, const double *z,
                        double *lon, double *lat );
void astVmathSphToCart( int n, double bad, const double *lon,
                        const double *lat, double *x, double *y, double *z );
```

- [ ] **Step 1: Write the failing tests** in `testvmath.c`:

| Test | Assertion |
| --- | --- |
| `test_block_values` | for n of 1, 2, 3, 7, 255 and 256, each output has the bits of the single-value functions applied to that point (`atan2(y,x)`, `atan2(z,sqrt(x*x+y*y))`; `cos(lon)*cos(lat)`, `sin(lon)*cos(lat)`, `sin(lat)`) |
| `test_block_bad` | one bad coordinate, on each axis in turn, at positions 0, 1, 254 and 255: all outputs bad there, neighbours unchanged; no `FE_OVERFLOW` or `FE_INVALID` raised |
| `test_block_poles` | (0,0,1), (1e-14,0,1) and (0,0,-1) give (`polarlong`, +-pi/2); (0,0,0) gives (0,0) |

- [ ] **Step 2: Run and see it fail** to compile.

- [ ] **Step 3: Implement** the four steps in the spec's `sphmap.c` section. Order matters:
  1. `special = x == bad || y == bad || z == bad`, or any magnitude of 2^511 or more, or NaN; replace those points with 1.0 on every axis.
  2. On the replaced values, add the pole test (`mxerr = fabs( 1000.0*z )*DBL_EPSILON`, both `fabs(x) < mxerr` and `fabs(y) < mxerr`) and the covers tests; replace again. Write these with `|` and `&`, using a form of the covers expression without `&&`, which is safe now that oversized values are gone.
  3. Kernel loop, local arrays only.
  4. If the count is not zero, repair from the original inputs: bad, then pole, then the single-value functions with `eraC2s`'s two zero rules.

  The inverse is the same with `SinCosCovers`, and no pole rule.

- [ ] **Step 4: Run `testvmath`** in the three builds. Expected: PASS.

- [ ] **Step 5: Check that the loops vectorise,** at `-O2` and `-O3`, compiling `vmath.c` alone with the options of Task 1:
  - GCC 16: `-fopt-info-vec-optimized` lists the classification and kernel loops of both functions;
  - Clang, arm64 and x86-64: `-Rpass=loop-vectorize` lists the same loops.
  If one is missing, use `-fopt-info-vec-missed` or `-Rpass-analysis=loop-vectorize` and change the form of the code, not the results.
  Record the outcome in the commit message.

- [ ] **Step 6: Check a fast-math build.**
  Configure Autotools in a clone with `CFLAGS="-O2 -ffast-math"`, and CMake with `-DCMAKE_C_FLAGS=-ffast-math`; run `testvmath` in each.
  Expected: PASS, by libm for Autotools and by the kernels for CMake.

- [ ] **Step 7: Commit** `vmath: transform blocks of points between Cartesian and spherical`.

---

### Task 3: SphMap uses the block functions

**Files:**
- Modify: `src/sphmap.c` (`Transform`, includes, history), build files, `PLAN.md`
- Create: `ast_tester/testsphmapblock.c`, `ast_tester/fixtures/vmath/sphmap.txt`

**Interfaces:** Consumes Task 2's two functions.

- [ ] **Step 1: Build master for comparison:** `git worktree add --detach ../ast-base master`, and build it as in `perf/README.md`.

- [ ] **Step 2: Record `sphmap.txt`** from the Rust `c2s_kernel` and `s2c_kernel`, as in Task 1: 300 records each of `F x y z lon lat` and `I lon lat x y z`, covered points only.

- [ ] **Step 3: Write `testsphmapblock.c`,** public interface only:

| Test | Assertion |
| --- | --- |
| `test_rust_bits` | all 600 records match bit for bit. This proves that the library's own build of `vmath.c` has the right options |
| `test_any_count` | 1100 points in one call match calls of 1, 7 and 256 points, bit for bit, both directions, with bad, pole and zero points at 0, 255, 256 and 1099 |
| `test_special` | bad on each axis, both poles, zero vector, signed zeros on each axis, infinities and NaN give the values recorded in Step 4 exactly; inverse with lon or lat of -0.0 likewise |
| `test_zero_coordinate` | (x, y, 0) has latitude 0 and the longitude bits of (x, y, 0.5); (lon, 0) has x and y bits equal to the cosine and sine from (lon, 0) alone and within 1 ULP of libm |
| `test_large_angle` | 1e7 and 1e9 radians match libm to 4 ULP |
| `test_attributes` | 600 points, with `PolarLong=1.5` and with `Invert=1`: right in all three blocks |
| `test_in_place` | outputs that are the inputs, and are the inputs in a different order (forward: lon into y, lat into x; inverse: x into lat, y into lon), equal the out-of-place results |
| `test_quiet` | 512 points with bad values raise no `FE_OVERFLOW` or `FE_INVALID` |

- [ ] **Step 4: Run it against `../ast-base`** and put master's results for `test_special` in the test as constants.
  Expected there: `test_special`, `test_any_count`, `test_attributes` and `test_in_place` pass; `test_rust_bits` fails.

- [ ] **Step 5: Change `Transform`** to loop over blocks of `AST__VMATH_BLOCK`, calling `astVmathCartToSph` with `AST__BAD` and `astGetPolarLong( this )`, or `astVmathSphToCart`.
  Remove the include of `pal.h`.

- [ ] **Step 6: Run the new tests, then the whole suite** in the three builds.
  Expected: only failures that `../ast-base` also has. For any fixture that changes, show that the difference is last-bit rounding before regenerating it.
  A "Number of breaks" error from a grid goes to Task 7.

- [ ] **Step 7: Commit** `sphmap: transform points in blocks with vectorised kernels`.

---

### Task 4: Measure the baseline

**Files:** none committed, unless Step 3 succeeds (`src/vmath.c`)

- [ ] **Step 1: Benchmark on this Mac** against `../ast-base`:

```sh
../ast-base/build/perf/bench_transform -t sphmap_fwd,sphmap_inv -o base.csv
build-sph/perf/bench_transform -t sphmap_fwd,sphmap_inv --baseline base.csv --markdown
```

  Expected, from the Rust port: about 3x forward and 1.5x inverse at large counts.
  If either direction is slower than master at 1024 points or more, stop and find out why.
  If 1 to 8 points is more than 20 per cent slower, report it to the owner.

- [ ] **Step 2: Time special points and profile,** with a scratch program: 65,536 points that are half bad, all bad, and all on the equator, on both libraries.
  Then profile both directions and list what is left in `sphmap.c` and the block functions outside the kernels.

- [ ] **Step 3: Make one attempt to make the x86-64 baseline forward cheaper,** judged by its speed in `build-sph-x86` and by `testvmath` passing unchanged.
  Try splitting `q` and `x` once for both the residual's products, or a mask in place of Veltkamp's multiplication.
  Keep it only if every bit is unchanged and it is at least 5 per cent faster.

- [ ] **Step 4: Report the figures to the owner,** with Step 2's list of remaining hotspots. Do not wait for a reply.

---

### Task 5: AVX2 and FMA build, chosen at run time

**Files:** Modify `src/vmath.c`, `CMakeLists.txt`, `cmake/config.h.cmake.in`, `configure.ac`, `ast_tester/testvmath.c`

**Interfaces:**
- Produces: `HAVE_VMATH_AVX2` in `config.h`; static functions `CartToSphBase`, `CartToSphAvx2`, `SphToCartBase` and `SphToCartAvx2`, with the arguments of the public functions.

- [ ] **Step 1: Write the failing test** `test_builds_agree`: where `HAVE_VMATH_AVX2` is defined and the CPU has both features, the two builds agree bit for bit over 10^6 points each way, including special ones.
  If the CPU lacks them, print that the comparison was skipped.

- [ ] **Step 2: Add the configuration test** to both build systems: a program with an `__attribute__((target("avx2,fma")))` function that uses `__builtin_fma`, called if `__builtin_cpu_supports( "avx2" ) && __builtin_cpu_supports( "fma" )`, must link.

- [ ] **Step 3: Implement.**
  The bodies become `VMATH_INLINE` functions with a `use_fma` argument.
  The Base wrapper passes 1 only if the target has hardware FMA (`__FMA__`, `__ARM_FEATURE_FMA` or `__aarch64__`); the Avx2 wrapper always passes 1.
  Leave the second build out if `__AVX2__` and `__FMA__` are both defined, or under `VMATH_LIBM_ONLY`.
  Keep the choice of build in one function, so that another can be added there.

- [ ] **Step 4: Run the suite** in `build-sph-x86` under Rosetta, and again with `-DCMAKE_C_FLAGS=-march=x86-64-v3`.
  Check with `otool -tv` that `CartToSphAvx2` uses `ymm` registers and `vfnmadd` or `vfmadd`.
  Expected: PASS, and `test_builds_agree` not skipped.

- [ ] **Step 5: Commit** `vmath: use AVX2 and FMA where the processor has them`.

- [ ] **Step 6: Give the owner a script to run on Milan and Turin nodes.** It builds master, Task 3's commit and this one with the conda-forge GCC, runs `testvmath`, `testsphmapblock` and the plotting tests, and makes the two comparisons with `bench_transform`.
  On Turin it also times a scratch patch, not committed, that adds an `avx512f,avx512dq,avx512vl,fma` build.
  The owner pushes the branch, or carries it across as a `git bundle`.
  Required: both directions faster than master on Milan at 1024 points or more. Report the AVX-512 figure for a separate decision.

---

### Task 6: Trial of fused arithmetic throughout the kernels

The kernels so far use a fused multiply-add only for the quotient's residual, so that every processor gives the same bits.
This trial finds what is gained by using it in the polynomials and reductions as well.

**Files:** `src/vmath.c`, `ast_tester/testvmath.c`; committed only if the owner agrees at Step 4

- [ ] **Step 1: On a scratch branch, add explicit `fma` calls,** selected by the `use_fma` argument, to the polynomials of `Atan2Kernel` and `SinCosKernel`, the `den` and `1 + a*a` terms, and the reduction by pi/2, where the product need no longer be exact.
  Add `use_fma` to `SinCosKernel`.
  Do not use `-ffp-contract=fast`: which operations it fuses depends on the compiler, so GCC and Clang would differ. Explicit calls match Rust's `mul_add`, and give arm64 and AVX2 the same bits.
- [ ] **Step 2: Test the accuracy.** `test_atan2_ulp` and `test_sincos_ulp` must still pass at 1 ULP for `use_fma` 1. Record the largest difference in SphMap output between `use_fma` 0 and 1.
- [ ] **Step 3: Measure** against Task 5's commit on this Mac, and add the branch to the owner's script for Milan and Turin.
- [ ] **Step 4: Give the owner the figures and stop for a decision.**
  Recommend it if either direction gains at least 10 per cent on both arm64 and Milan.
  If adopted, x86-64 processors without FMA differ from all others by the amount in Step 2, and the Rust port must make the same change.
  The fixtures then come from the changed Rust kernels, with one set of results for each value of `use_fma`; `test_builds_agree` allows the measured difference; and the spec's goals and the behaviour news fragment say so.

---

### Task 7: Grid lines along the edge of the map (only if needed)

Skip this if every plotting test passes in every build that CI uses. Say so in the final report.

**Files:** Modify `src/plot.c`, `docs/issues/2026-12-24-grid-line-along-map-edge.md`; create `newsfragments/+grid-line-map-edge.bugfix`

- [ ] **Step 1: Reproduce** with GCC 16 on arm64 and `-ffp-contract=off`: `ctest -R 'gridgeom_.*-oblique-galactic'`. Expected: seven failures (COD, COO, COP, CYP, HPX, MER, PCO), on master too.
- [ ] **Step 2: Find where `astGrid` draws a line of constant coordinate** and handles the `Crv_nbrk > AST__PLOT_CRV_MXBRK` error. Write the exact change (the function, the size of the shift relative to the axis range, and how the first attempt's output is discarded) in the issue note, and show it to the owner before coding.
- [ ] **Step 3: Implement it.** Redraw once with the constant coordinate moved; if that also has too many breaks, report the existing error. Never keep a partial line.
- [ ] **Step 4: Run every plotting test** in all builds. Expected: the seven pass and no other output changes.
- [ ] **Step 5: Commit** `plot: draw a grid line that runs along the edge of the map`.

---

### Task 8: Documentation and full verification

**Files:** Create `newsfragments/+sphmap-vectorised.performance`, `newsfragments/+sphmap-vectorised.behaviour`; check `PLAN.md`

- [ ] **Step 1: Write the news fragments.**
  Performance: SphMap transforms large numbers of points several times faster, on Linux and macOS, with no build option. Use measured figures.
  Behaviour: results may differ from earlier releases in the last digits (each arctangent, sine and cosine by up to 1 ULP), and are now the same on every platform.
  Check with `uvx towncrier build --draft --version "$(cat version.number)"`.

- [ ] **Step 2: Run the local CI matrix** on the final commit, comparing with `../ast-base`:
  Apple clang and GCC 16 with Fortran and warnings; the developer profile with sanitizers, using Homebrew's clang; `-DBUILD_SHARED_LIBS=OFF`; `-DAST_WITH_PTHREADS=OFF`; x86-64 under Rosetta, plain and `-march=x86-64-v3`; GCC 16 with `-ffp-contract=off`.
  Expected: no new warnings and no new failures.

- [ ] **Step 3: Run the Autotools check** in a clone: `./bootstrap.local`, `./configure --without-fortran`, `make -j8`, `make -j8 check`, `make dist`; then build the tarball with CMake and run `ctest`.
  Repeat Task 2's vectorisation check on Autotools' own command line for `vmath.c`.

- [ ] **Step 4: Commit,** remove the `../ast-base` worktree, and give the owner the benchmark tables, the plotting results, and the follow-up for the Rust port (recompute special points value by value).
