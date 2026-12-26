# PolyMap and ChebyMap Vectorisation Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Make PolyMap and ChebyMap faster in both directions for 1000 points and more, with the same bits on every processor that has a fused multiply-add.

**Architecture:** A new internal file, `src/vpoly.c`, holds all the arithmetic on powers and terms, for a block of up to 256 points and for one point, with base, AVX2 and AVX-512 builds chosen at run time.
`polymap.c` and `chebymap.c` keep every decision about bad values and boxes.
The iterative inverses evaluate a polynomial and its derivatives with one Mapping.

**Tech Stack:** C99, CMake and Autotools, GCC and Clang.

**Spec:** `docs/superpowers/specs/2026-12-25-polymap-vectorisation-design.md`

## Global Constraints

- **Do not build, test or time anything on the owner's Mac until the owner has said that the other agent has finished.**
- No build option, attribute or environment variable for users.
- The result for a point does not depend on how many points are transformed with it.
- Every build with a fused multiply-add gives the same bits for finite results. Without one, the results are those of master on such a processor, bit for bit.
- A term is `t = c*f1*...*f(k-1)`, then `s = fma( t, fk, s )`; with no factors, `s = s + c`. Sums start at 0.0. The recurrence is `fma( 2*x, T(n), -T(n-1) )` and the scaling `fma( x, scale, offset )`.
- Zero powers are skipped, never multiplied by 1.0.
- `NudgeIntoDomain`, `AxisBounds`, `astMtrSolveVec` and the initial guess's MatrixMap are not changed.
- `src/vpoly.c` includes no AST header but `vpoly.h` and `vmath_build.h`, and uses no inherited status.
- Bad inputs and coefficients raise no floating-point exception that they do not raise now.
- Calls with a few points become no more than 5 per cent slower.
- SphMap's results do not change.
- C99; British spelling; no new compiler warnings; prologue history updated in every changed file in `src/`; both build systems changed together.
- Never push, and never post to GitHub. The Rust repository is read only.
- New builds go in the scratchpad or new `build-poly*` directories. Leave `build-dev/`, `build-bench/`, `../ast-base` and `../ast-blk` alone.
- Benchmarks run with nothing else running.

## Review Focus

1. Positions exactly on the edges of a ChebyMap's box whose scale and offset are not exact (such as [0.1,0.3]): good, not bad, in both directions, in large and small calls (Task 3).
2. An output with a bad coefficient next to one without, for few points and for many: only that output is bad, with no overflow raised (Task 3).
3. A bad or outside-box input that one output does not use: that output has the bits it has when the input is good (Task 3).
4. A PolyMap or ChebyMap that has done an inverse and is then copied, dumped, inverted, or unlocked and locked again: the same results after as before (Task 5).
5. Inverse calls in which every point is bad, or some points never converge: those points do not affect the others, and every point is as on master (Task 5).

## Files

| File | Responsibility |
| --- | --- |
| `src/vmath_build.h` (new) | Macros and processor tests that choose a build, for `vmath.c` and `vpoly.c` |
| `src/vpoly.h`, `src/vpoly.c` (new) | Powers, Chebyshev values, sums of terms, and the choice of build |
| `src/vmath.c` | Loses what moves to `vmath_build.h` |
| `src/polymap.c`, `src/polymap.h`, `src/chebymap.c` | Call `vpoly.c`; one Mapping for the derivatives |
| `ast_tester/testvpoly.c` (new) | `vpoly.c` against plain evaluations |
| `ast_tester/testpolymapblock.c`, `testchebymapblock.c`, `testchebyinverse.c` | New cases |
| `CMakeLists.txt`, `Makefile.am`, `ast_tester/CMakeLists.txt`, `ast_tester/Makefile.am`, `PLAN.md`, `newsfragments/` | Build and documentation |

---

### Task 1: Share what chooses a build

**Files:** Create `src/vmath_build.h`. Modify `src/vmath.c`, `Makefile.am`.

**Interfaces:**
- Produces: `VMATH_LIBM_ONLY`, `VMATH_INLINE`, `VMATH_NOINLINE`, `VMATH_HAS_FMA`, `VMATH_USE_AVX2`, `VMATH_USE_AVX512`, `VMATH_AVX512`, `VMATH_FMA`, `MA`, `static int HaveAvx2( void )` and `static int HaveAvx512( void )`, all as `vmath.c` defines them now, the last two only where the matching `USE` macro is 1. Also the `STDC FP_CONTRACT` pragma, and a new macro for the AVX2 attribute:

```c
#define VMATH_AVX2 __attribute__((target("avx2,fma")))
```

- [ ] **Step 1: Keep the object code.** Build `vmath.c` from the current commit for arm64, and for x86-64 with `-arch x86_64`, with the library's options and `HAVE_VMATH_AVX2` and `HAVE_VMATH_AVX512` set, by Apple clang and (arm64) GCC 16. Save each `objdump -d`.
- [ ] **Step 2: Move the definitions** with their comments to `vmath_build.h`, include it after `config.h`, and use `VMATH_AVX2` where `vmath.c` spells out the attribute. Add the header to `libast_vmath_la_SOURCES`.
- [ ] **Step 3: Compare.** Repeat Step 1. Expected: identical disassembly.
- [ ] **Step 4: Run** `ctest -R 'testvmath|testsphmapblock'`. Expected: both pass.
- [ ] **Step 5: Commit:** `vmath: move the choice of build to a header`.

---

### Task 2: The arithmetic, with one build

**Files:** Create `src/vpoly.h`, `src/vpoly.c`, `ast_tester/testvpoly.c`. Modify both build systems, `PLAN.md`.

**Interfaces:**
- Consumes: `vmath_build.h`.
- Produces, in `vpoly.h`:

```c
#define AST__VPOLY_BLOCK 256   /* the most points that a block function takes */

/* Rows of n values, "stride" apart. Row 0 holds 1.0 and row 1 the input, on
   entry. Rows 2 to mxpow are filled. */
void astVpolyPowers( int n, int mxpow, int stride, double *rows );
void astVpolyCheby( int n, int mxpow, int stride, double *rows );

/* x = x*scale + offset, in place. */
void astVpolyScale( int n, double scale, double offset, double *x );

/* The sum of the terms of one output. rows[i] is row 0 of input i, and
   power[k][i] the power of input i in term k. No coefficient may be bad. */
void astVpolySum( int n, int ncoord, int nterm, const double *coeff,
                  int *const *power, double *const *rows, int stride,
                  double *out );

/* The same for one point: powers[i][p] is power p of input i. */
void astVpolyPowers1( int mxpow, double *powers );
void astVpolyCheby1( int mxpow, double *powers );
double astVpolyScale1( double x, double scale, double offset );
double astVpolySum1( int ncoord, int nterm, const double *coeff,
                     int *const *power, double *const *powers );
```

- Produces, static in `vpoly.c`: always-inlined `PowersKernel`, `ChebyKernel`, `ScaleKernel`, `SumKernel`, `Cheby1Kernel` and `Sum1Kernel`, with the arguments above and then a constant `int use_fma` (not for the powers, which have no addition).
- Produces: `VPOLY_FMA`, 1 unless defined on the compiler's command line, for timing only. Base builds pass `VMATH_HAS_FMA && VPOLY_FMA`. Task 7 removes it.

- [ ] **Step 1: Write `testvpoly.c`,** starting with `#include "vpoly.c"`, with a reference `ref_sum( ..., int fused )` and `ref_cheby( ..., int fused )` that evaluate one point as the constraints say, with `fma()` or without. Values match if their bits do, or both are NaN.

| Test | Assertion |
| --- | --- |
| `test_sum` | every kernel with `use_fma` 0 matches `ref_sum( 0 )`, and with 1 matches `ref_sum( 1 )`, for 1 to 6 inputs; terms of 0 to 6 factors; a zero power in each position, first, middle and last; n of 1, 2, 3, 7, 15, 16, 17, 255 and 256; and a stride equal to n and greater than n |
| `test_powers`, `test_cheby`, `test_scale` | the same, for `mxpow` 0, 1, 2, 3 and 9. With `mxpow` 0 or 1 nothing is written |
| `test_one_point` | each `...1` function gives the bits of the block function, for every case above |
| `test_special` | infinities, NaN, 1e200 cubed, and -0.0 match the references. A sum with no terms is +0.0 |
| `test_untouched` | values beyond n in each row and in `out`, and rows above `mxpow`, keep a marker value |

  Where `VMATH_HAS_FMA` is 0, `use_fma` 1 is still tested, since `fma()` is then a correct function. If `VMATH_LIBM_ONLY`, compare to a relative 1e-13 instead of bit for bit.

- [ ] **Step 2: Add the files to the builds.**
  - CMake: `vpoly.c` in `AST_SOURCES` and given `AST_VMATH_FLAGS`; `testvpoly` as `testvmath` is, linked with only `m`.
  - Automake: `src/vpoly.c src/vpoly.h` in `libast_vmath_la_SOURCES`; `testvpoly` as `testvmath` is, including the pattern line for `CFLAGS`.
- [ ] **Step 3: Run it.** Expected: fails to compile, as `vpoly.c` does not exist.
- [ ] **Step 4: Write `vpoly.c`.** The one algorithm that is not determined above is the sum over a block, for each term, with `restrict` on the output and rows:

```
gather pointers to the rows of the factors, in axis order, skipping zero powers
0: out += c                     1: out = MA( c, f1, out )
2: out = MA( c*f1, f2, out )    3: out = MA( c*f1*f2, f3, out )
4 or more: work = c*f1*f2*f3; pending = f4;
           for each further factor: work *= pending; pending = it;
           out = MA( work, pending, out )
```

  `work` is a local array of `AST__VPOLY_BLOCK` doubles.
- [ ] **Step 5: Run** `testvpoly` with Apple clang and GCC 16, plain and with the address and undefined sanitizers. Expected: passes, no warnings.
- [ ] **Step 6: Check that the loops vectorise,** at `-O2` with both compilers. Expected: the disassembly of `astVpolySum`, `astVpolyPowers`, `astVpolyCheby` and `astVpolyScale` has two-lane `fmla`/`fmul` instructions (`.2d`).
- [ ] **Step 7: Add `testvpoly` to `PLAN.md` and commit:** `vpoly: arithmetic of polynomials for a block of points`.

---

### Task 3: PolyMap and ChebyMap use it

**Files:** Modify `src/polymap.c`, `src/chebymap.c`, `ast_tester/testpolymapblock.c`, `ast_tester/testchebymapblock.c`.

**Interfaces:** Consumes `vpoly.h`. No signature in `polymap.h` changes.

- [ ] **Step 1: Keep master's results.** In the scratchpad, write `polydump.c`: 65536 seeded points through the benchmark's poly1, poly2, poly5 and cheby3 maps forward, and poly2 and cheby3 inverse, as hexadecimal, in calls of 65536 points and of 7. Run it with a build of master.
- [ ] **Step 2: Add test cases,** each through `check_agree` as well:

| File and test | Assertion |
| --- | --- |
| `testpolymapblock`: `test_zero_powers` | terms x\*y^0, x^0\*y, x^2\*y^0 and a constant, with coefficients 1/3, 1/7, 0.1 and 0.3 and 600 points: large and small calls give the same bits |
| `testpolymapblock`: `test_many_inputs` | five inputs, terms with 1 to 5 factors: the same |
| `testpolymapblock`: `test_quiet` | after `feclearexcept`, calls of 1, 7 and 600 points with bad inputs, and with the bad coefficient of `test_bad_coefficient`, raise neither `FE_OVERFLOW` nor `FE_INVALID` |
| `testpolymapblock`: `test_dependence` | also: the second output at a point whose x is bad has the bits it has with x good |
| `testchebymapblock`: `test_edges` | boxes [0.1,0.3], [-3,13] and [1e6,1e6+0.7] on each axis: both edges and the doubles just inside are good forward in calls of 1 and 600 points, and the inverse of their images is good and within 1e-6 of a half-width |
| `testchebymapblock`: `test_quiet` | as for PolyMap, with positions outside the box as well |

- [ ] **Step 3: Run them on the unchanged library.** They check that behaviour is kept, so most pass now. Record any that fail: a failure here is a fault in master or in the test, to be understood before going on.
- [ ] **Step 4: Change `polymap.c`.**
  - `POLYMAP_BLOCK_POINTS` becomes `AST__VPOLY_BLOCK`; the threshold stays at 16 points.
  - `PolyPowers` and `PolyPowersBlock` store the input, or what replaces a bad one, and call `astVpolyPowers1` and `astVpolyPowers`.
  - `TransformLoopBlocked`: for each output look for a bad coefficient first. If there is one fill the output with `AST__BAD`, else call `astVpolySum`. The row for the term goes from `buf`.
  - `TransformLoopScalar`: before the points, find whether any output has a bad coefficient. At each point an output is bad if it has one, or if a term uses a power that is `AST__BAD`; otherwise it is `astVpolySum1`. The two loops for good and bad powers so become one, whose tests are skipped if all powers and coefficients are good.
- [ ] **Step 5: Change `chebymap.c`.**
  - `PolyPowers`: `astVpolyScale1`, then the existing allowance for round-off and the box test, then `astVpolyCheby1`.
  - `PolyPowersBlock`: store the inputs with zero for a bad one, `astVpolyScale`, then flag and zero the points outside the box, then `astVpolyCheby`.
- [ ] **Step 6: Run** `ctest -R 'poly|cheby'`, then the whole suite in Release (Apple clang) and Debug with sanitizers (Homebrew clang). Expected: all pass, no warnings.
- [ ] **Step 7: Compare with master,** using `polydump`. Expected:
  - calls of 65536 and of 7 points give the same bits;
  - forward results differ from master's by no more than 4 (PolyMap) or 16 (ChebyMap, where the slope of T3 is up to 9) times `DBL_EPSILON` times the sum of the magnitudes of the terms;
  - inverse results differ by no more than twice `TolInverse`, relative to the position (PolyMap) or the half-width (ChebyMap);
  - a build with `-ffp-contract=off -DVPOLY_FMA=0` gives the bits of master built with `-ffp-contract=off`.
- [ ] **Step 8: Commit:** `polymap, chebymap: do the arithmetic in vpoly.c`.
- [ ] **Step 9: Time it on the Mac:** master, this commit, and this commit with `-DVPOLY_FMA=0`, in turn three times, taking the best:
  `bench_transform -t poly1_fwd,poly2_fwd,poly5_fwd,cheby3_fwd,poly2_inv,cheby3_inv -r 3 -N 65536`.
  Expected: calls of 1 and 10 points no more than 5 per cent slower than master, and forward at 65536 points within 10 per cent of the port's time in `docs/perf/2026-12-25-macos-aarch64-roman-block-powers.txt` of `starlink-astrs`.
  If the port is further ahead than that, try adding two terms in each pass, and keep it if it is at least 5 per cent faster.
- [ ] **Step 10: Record** the timings, and the provisional answer on fused arithmetic by the rule in the spec, for the pull request.

---

### Task 4: AVX2 and AVX-512

**Files:** Modify `src/vpoly.c`, `ast_tester/testvpoly.c`. Create `build-poly-amd/run.sh` (not committed).

**Interfaces:** Produces static `PowersAvx2`, `ChebyAvx2`, `ScaleAvx2`, `SumAvx2`, `Cheby1Avx2`, `Scale1Avx2`, `Sum1Avx2`, and `PowersAvx512`, `ChebyAvx512`, `ScaleAvx512`, `SumAvx512`, with the arguments of the public functions. One point uses the AVX2 build on a processor with AVX-512, as the bits are the same. `astVpolyPowers1` has only a base build.

- [ ] **Step 1: Write `test_builds`** in `testvpoly.c`, with a table of builds as in `testvmath.c`. Each build that the processor has gives the bits of the references with `fused` equal to `VPOLY_FMA`, for all the cases of `test_sum`, `test_powers`, `test_cheby`, `test_scale` and `test_one_point`. The public functions give the bits of the best build. It prints the builds tested.
- [ ] **Step 2: Run it** as x86-64, with `ROSETTA_ADVERTISE_AVX=1`. Expected: fails to compile, as the functions do not exist.
- [ ] **Step 3: Write the builds,** each a wrapper round the same kernel with `use_fma` equal to `VPOLY_FMA`, chosen in the public functions in the order AVX-512, AVX2, base.
- [ ] **Step 4: Run it again.** Expected: passes and says that AVX2 was tested. The disassembly of the AVX2 functions has `ymm` registers, and of the AVX-512 ones `zmm`.
- [ ] **Step 5: Run the x86-64 suite,** with the AVX2 build chosen, and again with `ROSETTA_ADVERTISE_AVX=0`. Expected: all pass. `polydump` with AVX2 gives the forward bits of the arm64 build, and without it the bits of master for x86-64.
- [ ] **Step 6: Commit:** `vpoly: builds for AVX2 and AVX-512`.
- [ ] **Step 7: Make the kit for AMD hosts** from `build-sph-turin/run.sh`: a bundle, and the versions `master` (9b6bbab0), `stage1` (Task 3), `stage2` (this commit) and `stage2-nofma` (`-DVPOLY_FMA=0`). It runs `testvpoly`, `testpolymapblock`, `testchebymapblock` and all tests of `stage2`, counts `ymm` and `zmm` in `vpoly.c.o`, and times the six benchmarks of Task 3 with `-N 65536`. Check it with `bash -n`.
- [ ] **Step 8: Give the owner the kit** for a Rome or Milan node and a Turin node, and carry on with Task 5 meanwhile.

---

### Task 5: The polynomial and its derivatives together

**Files:** Modify `src/polymap.h`, `src/polymap.c`, `src/chebymap.c`, `ast_tester/testchebyinverse.c`, `ast_tester/testpolymapblock.c`, `ast_tester/testchebymapblock.c`.

**Interfaces:** Produces:

```c
AstPolyMap *astGetJacobian_( AstPolyMap *, int * );   /* was AstPolyMap ** */
struct AstPolyMap *jacobian;                          /* was ** */
```

  The Mapping has `nin` inputs and `nout*( 1 + nin )` outputs. Output `i` is output `i` of the original forward transformation, and output `nout + i*nin + j` its derivative with respect to input `j`, counting from zero. The first `nout` have the original terms in the original order, and the derivatives the terms and order they have now. It belongs to the PolyMap, and has no inverse.

- [ ] **Step 1: Keep the inverse results** of the last commit with `polydump`, on arm64.
- [ ] **Step 2: Change `testchebyinverse.c`** to the new interface. Keep every check: scaled and mixed derivatives, a zero derivative that is defined, no inverse, the same pointer from a second call, and one after `astInvert`. Add that the first `nout` outputs have the bits of the ChebyMap's own.
- [ ] **Step 3: Add test cases** to both block tests:

| Test | Assertion |
| --- | --- |
| `test_inverse_after_use` | after one inverse call, a copy, a map read back from its dump, the map after two `astInvert` calls, and the map after `astUnlock( map, 1 )` and `astLock( map, 1 )`, all give the first call's bits |
| `test_inverse_failures` | 600 points all bad give all bad. In 600 points where every tenth has no solution (a target far outside the range of the forward transformation), every point has the bits it has on its own. A ChebyMap gives bad values at exactly those points; a PolyMap returns its last iterate, as now |

- [ ] **Step 4: Run them.** Expected: `testchebyinverse` does not compile. Run the block tests against the unchanged library: they pass.
- [ ] **Step 5: Change `polymap.c`:** `GetJacobian` builds the one PolyMap with the option `IterInverse=0`, and leaves a bad coefficient bad and does not multiply it by the power. A derivative with no terms needs no term, as an output with none is zero. Then change the function that frees the cache, `GetObjSize`, `ManageLock` and the prologues, and make `IterInverse` use one PointSet of `ncoord*( 1 + ncoord )` coordinates and one `astTransform` in each iteration.
- [ ] **Step 6: Change `chebymap.c`:**
  - `GetJacobian` sorts and combines the derivative terms of each output as now, and copies the original terms unsorted. It still checks the total number of terms against `INT_MAX`, now for the whole Mapping.
  - `LinearGuess` makes one `astTranN` call. The derivatives come back as the matrix in row order.
  - `IterSteps` evaluates the new Mapping (a new argument `jacob`) at each trial, and copies all `ncoord*( 1 + ncoord )` values of an accepted trial to `work`.
  - `IterInverse` evaluates the whole batch only at the start and after a nudge.
- [ ] **Step 7: Run** `ctest -R 'poly|cheby'`, then the whole suite in Release and with sanitizers. Expected: all pass, no leaks, no warnings.
- [ ] **Step 8: Compare** with Step 1. Expected: the same bits.
- [ ] **Step 9: Time** `poly2_inv` and `cheby3_inv` as in Task 3. Expected: both faster at 65536 points, and calls of 1 and 10 points no more than 5 per cent slower. If not, find out why before committing.
- [ ] **Step 10: Commit:** `polymap, chebymap: evaluate a polynomial and its derivatives together`.

---

### Task 6: The rest of an inverse

**Files:** Modify `src/polymap.c`, `src/chebymap.c`, only as the results below allow.

- [ ] **Step 1: Profile** `poly2_inv` and `cheby3_inv` at 65536 and 1048576 points with `sample`, and record the share of time in the evaluation, `astMtrSolveVec`, the rest of the loop and memory allocation.
- [ ] **Step 2: Try batches,** in `Transform`: call `astIterInverse` for successive ranges of points, with PointSets that share the arrays of `in` and `result` through `astSetPoints`. Time batches of 1024, 2048 and 4096 points. Results have the same bits.
- [ ] **Step 3: Try solving in the loop,** for one and two axes, with the formulae, order and tests for singularity of `astMtrSolveVec`, falling back to it when the sum of the products is outside its safe range. Results agree to the tolerance of the inverse.
- [ ] **Step 4: Keep each only if** it makes one of the two benchmarks at least 5 per cent faster at 65536 or 1048576 points and none of the four figures more than 2 per cent slower. Judge the second on top of the first if that was kept.
- [ ] **Step 5: For each one kept,** run the whole suite and `polydump`, and commit it by itself: `polymap: iterate over batches of points`, `polymap, chebymap: solve small systems in the loop`. Record the figures for any that was not.

---

### Task 7: Settle fused arithmetic, and finish

**Files:** Modify `src/vpoly.c`, `ast_tester/testvpoly.c`, prologues, `PLAN.md`. Create `newsfragments/+polymap-vectorised.performance` and `.behaviour`, `docs/superpowers/plans/2026-12-26-rust-fused-polynomials.patch`.

This needs the owner's timings from Task 4.

- [ ] **Step 1: Decide,** by the spec's rule, from `stage2` against `stage2-nofma` on both AMD hosts and the two on the Mac: adopt if `poly2_fwd`, `poly5_fwd` or `cheby3_fwd` gains 5 per cent or more at 65536 points on any host, and none loses more than 2 per cent on any. Give the owner the figures and the answer.
- [ ] **Step 2: Remove `VPOLY_FMA`.** If fused arithmetic is adopted, it is replaced by 1. If not, `use_fma` is 0 everywhere, and `testvpoly` compares every build with the references that are not fused. Run `testvpoly` on arm64 and x86-64, and commit.
- [ ] **Step 3: Write the Rust patch** in a clone of `starlink-astrs` in the scratchpad, on top of `2026-12-25-rust-fused-kernels.patch`, whose `ma::<FMA>` it uses. It fuses the last factor in `add_term` and the code for one point (which must skip zero powers), the recurrence and the scaling, and has an AVX2 and FMA build of the block loop chosen as `vmath/mod.rs` chooses. Run the port's own tests, and compare `polydump`'s forward points with it. Expected: the same bits on arm64. If fused arithmetic was not adopted, no patch is needed: check that the unpatched port gives the bits of C, and say so.
- [ ] **Step 4: Write the news.** Performance: the gains measured on the three hosts. Behaviour: results may differ in the last digits, and which processors now agree.
- [ ] **Step 5: Run every configuration** used for SphMap: GCC with Fortran, sanitizers, Autotools with `make check` and the tarball, clang, static, no threads, x86-64, x86-64-v3, GCC without fusing, and the two Autotools builds with `-funsafe-math-optimizations` in `CFLAGS`, whose test list gains `testvpoly testpolymapblock testchebymapblock`. Expected: all pass, no warnings.
- [ ] **Step 6: Commit,** make a second kit for the AMD hosts with `master`, `stage2` and `final`, timed with `-N 1048576`, and give it to the owner. Expected: no transformation of 1000 points or more slower than master.
- [ ] **Step 7: Draft the pull request** in the scratchpad, with the timings from the three hosts.
