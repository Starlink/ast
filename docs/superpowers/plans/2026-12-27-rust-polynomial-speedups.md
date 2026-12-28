# Speed-ups for polynomials in the Rust port

This is a report for the Rust port of AST, with a patch at the end.
The patch is against commit `389feb47`, the head of the port's branch `u/timj/sync-9b6bbab0`.
It brings over the parts of the C branch `u/timj/polymap-vectorization` that the port does not have.
No result changes: every transformation gives the same bits as before.

## What the port already has

The C work began from the port's own ideas, so most of it is there already:

- terms evaluated in blocks of 256 points with the point loop innermost;
- terms that skip powers of zero;
- a polynomial and its derivatives evaluated together in the iterative inverse;
- small systems of equations solved in the loop over points.

The port has no fused multiply-adds in its polynomials, and it should stay that way.
C was tried with them, and the gain was between a loss of 2 per cent and a gain of 4.6 per cent, so C now rounds every product and sum.
With that, C and the unpatched port give identical bits for the forward transformations of PolyMaps of degree 1, 2 and 5 and a ChebyMap of degree 3.

## What the patch adds

1. **Builds for AVX2 and AVX-512.**
   Rust compiles for SSE2 on x86-64 unless told otherwise, so the block loops used vectors of two numbers.
   `poly_transform_blocked` now chooses between three builds of the same loops when it is called, with the tests that `vmath` already has.
   Nothing is fused in any of them, so all give the same bits.
   This changes nothing on ARM.
2. **Terms added in pairs.**
   Two neighbouring terms that have one or two factors each share a pass over the points, which loads and stores the sums once and not twice.
   The order of the additions is kept.
3. **Rows aligned to 64 bytes.**
   Without this, every AVX-512 vector and half of the AVX2 ones can straddle two cache lines.
4. **Blocks from 8 points, not 16.**
5. **The iterative inverse in batches of 30,000 points.**
   Each iteration passes over all of the points again, so for a large array it reads everything from main memory each time.
   A batch stays in the cache.
   ChebyMap finds its linear first guess again for each batch, and the cost of that is too small to see in the timings.

## Measurements

### Apple M4 Max

Times are nanoseconds per point, each the median of five or six runs, for a whole call of `transform`.
The last column is how many times faster the patched port is.

| Transformation | Points | Before | After | Ratio |
| --- | ---: | ---: | ---: | ---: |
| PolyMap, degree 1, forward | 8 | 18.17 | 13.93 | 1.30 |
| PolyMap, degree 1, forward | 12 | 16.26 | 10.28 | 1.58 |
| PolyMap, degree 1, forward | 1,024 | 1.75 | 1.59 | 1.10 |
| PolyMap, degree 1, forward | 65,536 | 1.59 | 1.44 | 1.10 |
| PolyMap, degree 1, forward | 262,144 | 1.59 | 1.44 | 1.10 |
| PolyMap, degree 2, forward | 8 | 27.35 | 18.73 | 1.46 |
| PolyMap, degree 2, forward | 12 | 25.22 | 14.41 | 1.75 |
| PolyMap, degree 2, forward | 1,024 | 3.05 | 3.01 | 1.01 |
| PolyMap, degree 2, forward | 65,536 | 2.86 | 2.71 | 1.06 |
| PolyMap, degree 2, forward | 262,144 | 2.86 | 2.71 | 1.05 |
| PolyMap, degree 2, iterative inverse | 8 | 147.51 | 115.29 | 1.28 |
| PolyMap, degree 2, iterative inverse | 12 | 131.97 | 89.86 | 1.47 |
| PolyMap, degree 2, iterative inverse | 1,024 | 27.26 | 27.08 | 1.01 |
| PolyMap, degree 2, iterative inverse | 65,536 | 29.01 | 24.37 | 1.19 |
| PolyMap, degree 2, iterative inverse | 262,144 | 50.77 | 24.32 | 2.09 |
| PolyMap, degree 5, forward | 8 | 75.84 | 40.16 | 1.89 |
| PolyMap, degree 5, forward | 12 | 73.28 | 33.44 | 2.19 |
| PolyMap, degree 5, forward | 1,024 | 9.93 | 9.20 | 1.08 |
| PolyMap, degree 5, forward | 65,536 | 9.59 | 8.82 | 1.09 |
| PolyMap, degree 5, forward | 262,144 | 9.61 | 8.82 | 1.09 |
| ChebyMap, degree 3, forward | 8 | 35.51 | 22.17 | 1.60 |
| ChebyMap, degree 3, forward | 12 | 33.12 | 16.81 | 1.97 |
| ChebyMap, degree 3, forward | 1,024 | 5.37 | 5.25 | 1.02 |
| ChebyMap, degree 3, forward | 65,536 | 5.01 | 4.86 | 1.03 |
| ChebyMap, degree 3, forward | 262,144 | 5.01 | 4.86 | 1.03 |
| ChebyMap, degree 3, iterative inverse | 8 | 292.20 | 255.97 | 1.14 |
| ChebyMap, degree 3, iterative inverse | 12 | 251.56 | 198.98 | 1.26 |
| ChebyMap, degree 3, iterative inverse | 1,024 | 76.33 | 77.03 | 0.99 |
| ChebyMap, degree 3, iterative inverse | 65,536 | 81.21 | 67.75 | 1.20 |
| ChebyMap, degree 3, iterative inverse | 262,144 | 90.39 | 67.82 | 1.33 |

The size of the batches does not matter below 30,000 points, so any gain there comes from the other changes.

### x86-64

**The patched port has not been timed on an x86-64 processor.**
The C library, whose loops are the same, has been timed on an AMD EPYC 9555, which has AVX-512.
These are the gains there at 65,536 points:

| Transformation | AVX-512 build against AVX2 build | Aligned rows against unaligned, AVX-512 |
| --- | ---: | ---: |
| PolyMap, degree 1, forward | 1.07 | 1.09 |
| PolyMap, degree 2, forward | 1.17 | 1.20 |
| PolyMap, degree 5, forward | 1.33 | 1.35 |
| ChebyMap, degree 3, forward | 1.22 | 1.21 |
| PolyMap, degree 2, iterative inverse | 1.04 | 1.03 |
| ChebyMap, degree 3, iterative inverse | 1.02 | 1.05 |

In an earlier version of the C code, the build for the processor's own vectors was faster than the SSE2 build by 1.37 to 1.56 times on an EPYC 7702P, which has only AVX2, and by 1.51 to 1.90 times on the EPYC 9555.
The port should gain about as much, but that is an expectation and not a measurement.

**Batches are the least certain part, and should not be applied until they have been timed on x86-64 Linux.**
In C, batches of 4,000 were timed on two AMD processors, against no batches, for the inverse of the ChebyMap:

| Processor | 65,536 points | 262,144 points |
| --- | ---: | ---: |
| EPYC 9555 | 0.91 | 1.23 |
| EPYC 7702P | 0.52 | 0.70 |

The cause is that each batch allocated and freed its own work arrays, and glibc returned that memory to the kernel, which had to supply it again for the next batch.
On the EPYC 9555 the losses went away when glibc was told to keep freed memory, and the inverse of the ChebyMap at 262,144 points was then 1.17 times as fast with batches as without.
C now allocates its work arrays once for each call and uses them for every batch.
The patch does not do that: each batch makes its own `PointSet`s, so on Linux it can be expected to have the same fault.
The port should share its work arrays between batches before it adopts them.
To leave batches out, make `inverse_batches` return the single range `0..npoint`.

## Checks

All were run with the patch applied, on an M4 Max.

- `cargo test -p starlink-ast` passes: 6035 tests, none failing.
- `cargo fmt --check` and `cargo clippy --all-targets -p starlink-ast -- -D warnings` are clean.
- Outputs before and after the patch are bit-identical for forward and inverse calls of 7, 12 and 20,011 points, some of them bad or without a solution.
- An x86-64 build run under Rosetta gives those same bits, both with AVX2 offered and without.
- The AVX2 functions contain 256-bit arithmetic and the AVX-512 functions 512-bit arithmetic, seen in the disassembly.
  **The AVX-512 build has been compiled but never run**, since Rosetta does not offer AVX-512.

## Points for review

- The block tests compared one large call with calls of 13 points.
  Those now use blocks as well, so the comparison would have proved nothing.
  The patch changes them to calls of 7.
- The new test `iterative_inverse_in_batches` checks the points on each side of the edges of a batch.
  It was seen to fail when each batch was made one point short.
- `docs/audits/mapmerge/polymap.md` and `chebymap.md` cite line numbers in the changed files, and `test_audit_citations` checks them.
  The patch moves those numbers to where the same lines now are, and changes nothing else in the two files.
- There are two new `unsafe` functions, each called only after a test for the processor features it needs.
  They follow the pattern in `vmath`.

## Applying it

From the top of the port's repository, with this file's path in `REPORT`:

```shell
sed -n '/^~~~~diff$/,/^~~~~$/p' "$REPORT" | sed '1d;$d' > /tmp/polynomials.patch
git apply --check /tmp/polynomials.patch && git apply /tmp/polynomials.patch
```

## The patch

~~~~diff
diff --git a/PLAN.md b/PLAN.md
index a867d143..a99cc267 100644
--- a/PLAN.md
+++ b/PLAN.md
@@ -1564,7 +1564,7 @@ pin.
 | testgrismmap.c | `test_grismmap.rs` | ported 2026-12-07 (sync to `f1473813`), one `#[test]` per C check over the three dispersers: the attribute defaults, the grating equation in both directions, bad and undispersed inputs, the constant inverse of a grism with no dispersion, the analytic rate against a numerical derivative with the tolerance scaled to its conditioning, the cancel rules and the copy, equality and dump round trips; the port's two tests of the old cancel rule are gone |
 | testwinmap.c | `test_winmap.rs` | ported 2026-12-07 (sync to `f1473813`), one `#[test]` per C check: the small shift, the axis in joules, distinct shifts, the residue, the identity chain, the shift moved past a MatrixMap, the exact difference, the 936 windows that only scale and the small terms |
 | testmathmap.c | — | a native C test, with no Fortran original, that a MathMap transforms in place through `astTran1`, `astTran2` and `astTranN` as it does out of place (Starlink/ast PR 133, sync to `25a8d20c`, §8). Its check is of aliased C arrays, which the Rust API cannot express: `Points` and `PointsMut` cannot share storage, and `tran1`, `tran2` and `transform` return new values. The check falls to the C shim's `astTran1`, `astTran2` and `astTranN` when `starlink-ast-capi` lands, under tier 3 |
-| testpolymapblock.c | `test_polymapblock.rs` | ported 2026-12-24 (sync to `b8c42f7b`), a `#[test]` for each group of C checks: one call and calls of fewer than 16 points agree bit for bit; with cases of four inputs, non-finite values and many points of the iterative inverse added. `common/blocks.rs` names the two checks with no Rust counterpart, in-place transforms and floating-point exceptions |
+| testpolymapblock.c | `test_polymapblock.rs` | ported 2026-12-24 (sync to `b8c42f7b`), a `#[test]` for each group of C checks: one call and calls of fewer than eight points agree bit for bit; with cases of four inputs, non-finite values and many points of the iterative inverse added. `common/blocks.rs` names the two checks with no Rust counterpart, in-place transforms and floating-point exceptions |
 | testchebymapblock.c | `test_chebymapblock.rs` | ported 2026-12-24 (sync to `b8c42f7b`), as `test_polymapblock.rs`; with the ends of boxes whose scale and offset are rounded, and iterative inverses with unsolved and singular points, added |
 | testmatrixmapblock.c | `test_matrixmapblock.rs` | ported 2026-12-24 (sync to `b8c42f7b`), as `test_polymapblock.rs`; an infinite input through a zero element is bad, where `astTranP` gives NaN |
 | testunit.c | `src/units/dim_anal.rs` `mod tests` | ported 2026-12-11 (sync to `f0b825e2`) as the in-module test `analyser_returns_ten_powers`: `m/s**2` and `pixel` give their ten powers and a scale of 1; the C test calls the protected `astUnitAnalyser`, which the port has no public counterpart of, so it runs on the unit tree and the dimensional analysis behind it, as `testchebyinverse.c`'s protected checks do. `test_no_units`, added in Starlink/ast PR 140, is `units_with_nothing_in_the_parentheses_are_an_error` and `blank_units_are_not_an_error` in `src/units/tests.rs` (2026-12-27, sync to `9b6bbab0`) |
diff --git a/crates/starlink-ast/src/mappings/chebymap.rs b/crates/starlink-ast/src/mappings/chebymap.rs
index a60c5050..13705146 100644
--- a/crates/starlink-ast/src/mappings/chebymap.rs
+++ b/crates/starlink-ast/src/mappings/chebymap.rs
@@ -46,8 +46,8 @@ use super::cmpmap::{CmpMap, Composition};
 use super::helpers::ast_equal;
 use super::mtr_solve::mtr_solve_vec;
 use super::polymap::{
-    PolyFit, PolyMap, PolyPowers, PolyTerm, PowerBlock, monomial_powers, monomial_powers_block,
-    poly_transform,
+    PolyFit, PolyMap, PolyPowers, PolyTerm, PowerBlock, inverse_batches, monomial_powers,
+    monomial_powers_block, poly_transform,
 };
 use super::rate::numeric_rate;
 use super::unit::UnitMap;
@@ -117,6 +117,7 @@ fn nudge_into_domain(mut bound: f64, towards: f64, scale: f64, offset: f64) -> f
 /// end outside the range, most of all where the two terms nearly cancel. A
 /// position further out is left outside, and the series is never evaluated
 /// beyond the range.
+#[inline(always)]
 fn clamp_round_off(x: f64, offset: f64) -> f64 {
     let excess = x.abs() - 1.0;
     if excess > 0.0 && x.is_finite() && excess <= 2.0 * f64::EPSILON * (1.0 + offset.abs()) {
@@ -1948,6 +1949,7 @@ impl PolyPowers for ChebyMap {
         all_good
     }
 
+    #[inline(always)]
     fn poly_powers_block(&self, block: &mut PowerBlock<'_>, forward: bool) {
         let Some((scale, offset)) = self.normalization(forward) else {
             return monomial_powers_block(block);
@@ -1983,14 +1985,19 @@ impl ChebyMap {
         crate::mappings::validate_transform_into(self, &pts, forward, Some(&out))?;
         let fwd = self.effective_forward(forward);
         if !fwd && self.poly.iter_inverse() {
-            if R::CHECKS {
-                return self.iter_inverse_transform(pts, &mut out);
+            for batch in inverse_batches(pts.npoint()) {
+                let pts = pts.points(batch.clone());
+                let mut out = out.points_mut(batch);
+                if R::CHECKS {
+                    self.iter_inverse_transform(pts, &mut out)?;
+                    continue;
+                }
+                // The iterative inverse recognizes only BAD_VALUE.
+                let mut bad_in = PointSet::from_points(&pts);
+                R::to_bad_value(&mut bad_in);
+                self.iter_inverse_transform(bad_in.as_points(), &mut out)?;
+                R::from_bad_value(self, forward, bad_in.npoint(), &mut out);
             }
-            // The iterative inverse recognizes only BAD_VALUE.
-            let mut bad_in = PointSet::from_points(&pts);
-            R::to_bad_value(&mut bad_in);
-            self.iter_inverse_transform(bad_in.as_points(), &mut out)?;
-            R::from_bad_value(self, forward, bad_in.npoint(), &mut out);
             return Ok(());
         }
         if let Some(tables) = self.poly.term_tables(fwd) {
diff --git a/crates/starlink-ast/src/mappings/polymap.rs b/crates/starlink-ast/src/mappings/polymap.rs
index 47c16762..9684d2ca 100644
--- a/crates/starlink-ast/src/mappings/polymap.rs
+++ b/crates/starlink-ast/src/mappings/polymap.rs
@@ -1220,7 +1220,7 @@ pub(crate) fn poly_transform<P: PolyPowers + ?Sized>(
     // Below this many points the per-point loop is faster: the blocked
     // loop's buffers cost more than its vectorized arithmetic saves. Both
     // give the same results.
-    const BLOCKED_MIN: usize = 16;
+    const BLOCKED_MIN: usize = 8;
     if pts.npoint() >= BLOCKED_MIN {
         poly_transform_blocked(basis, forward, tables, pin, pout, pts.npoint(), bad);
         return;
@@ -1322,6 +1322,8 @@ fn eval_point<P: PolyPowers + ?Sized>(
 // The loop order is that of C's `TransformLoopBlocked` (polymap.c). It is
 // kept out of line because the per-point loop, which small point counts use,
 // is about 15% slower when both are inlined into the caller.
+//
+// Nothing is fused, whatever the build, so every CPU gives the same bits.
 #[inline(never)]
 fn poly_transform_blocked<P: PolyPowers + ?Sized>(
     basis: &P,
@@ -1331,6 +1333,71 @@ fn poly_transform_blocked<P: PolyPowers + ?Sized>(
     pout: &mut [&mut [f64]],
     npoint: usize,
     bad: f64,
+) {
+    #[cfg(target_arch = "x86_64")]
+    if crate::vmath::x86_has_avx512() {
+        // SAFETY: the CPU has all of the function's target features.
+        return unsafe { poly_blocks_avx512(basis, forward, tables, pin, pout, npoint, bad) };
+    }
+    #[cfg(target_arch = "x86_64")]
+    if crate::vmath::x86_has_avx2_fma() {
+        // SAFETY: the CPU has AVX2, which is all the function's target
+        // feature requires.
+        return unsafe { poly_blocks_avx2(basis, forward, tables, pin, pout, npoint, bad) };
+    }
+    poly_blocks(basis, forward, tables, pin, pout, npoint, bad);
+}
+
+/// [`poly_blocks`] built for AVX2.
+///
+/// # Safety
+///
+/// The CPU must have AVX2.
+#[cfg(target_arch = "x86_64")]
+#[target_feature(enable = "avx2")]
+unsafe fn poly_blocks_avx2<P: PolyPowers + ?Sized>(
+    basis: &P,
+    forward: bool,
+    tables: &TermTables<'_>,
+    pin: &[&[f64]],
+    pout: &mut [&mut [f64]],
+    npoint: usize,
+    bad: f64,
+) {
+    poly_blocks(basis, forward, tables, pin, pout, npoint, bad);
+}
+
+/// [`poly_blocks`] built for AVX-512.
+///
+/// # Safety
+///
+/// The CPU must have the features [`crate::vmath::x86_has_avx512`] tests for.
+#[cfg(target_arch = "x86_64")]
+#[target_feature(enable = "avx2,avx512f,avx512dq,avx512vl")]
+unsafe fn poly_blocks_avx512<P: PolyPowers + ?Sized>(
+    basis: &P,
+    forward: bool,
+    tables: &TermTables<'_>,
+    pin: &[&[f64]],
+    pout: &mut [&mut [f64]],
+    npoint: usize,
+    bad: f64,
+) {
+    poly_blocks(basis, forward, tables, pin, pout, npoint, bad);
+}
+
+/// The loops of [`poly_transform_blocked`]. This and all that it calls for
+/// each block are inlined, so that each of its callers holds a build of them
+/// for its own target features.
+#[inline(always)]
+fn poly_blocks<P: PolyPowers + ?Sized>(
+    basis: &P,
+    forward: bool,
+    tables: &TermTables<'_>,
+    pin: &[&[f64]],
+    pout: &mut [&mut [f64]],
+    npoint: usize,
+    bad: f64,
 ) {
     const BLOCK: usize = 256;
     let stride = BLOCK.min(npoint);
@@ -1345,17 +1412,25 @@ fn poly_transform_blocked<P: PolyPowers + ?Sized>(
         })
         .collect();
     let nrows: usize = tables.max_pows.iter().map(|&m| power_rows(m)).sum();
-    let mut rows = vec![0.0; nrows * stride];
+    // The rows, and after them two more for the sum and for a product. They
+    // start at a multiple of 64 bytes, the size of the longest vectors and of
+    // most CPUs' cache lines, so that no vector of a full block's rows is
+    // split between two lines.
+    const ALIGN: usize = 64;
+    const SPARE: usize = ALIGN / size_of::<f64>() - 1;
+    let mut buffer = vec![0.0; (nrows + 2) * stride + SPARE];
+    // `align_offset` may decline to answer, which costs only speed.
+    let skip = buffer.as_ptr().align_offset(ALIGN).min(SPARE);
+    let (rows, work) = buffer[skip..].split_at_mut(nrows * stride);
+    let (acc, term) = work.split_at_mut(stride);
     for &row in &first {
         rows[row * stride..][..stride].fill(1.0);
     }
-    let mut acc = vec![0.0; stride];
-    let mut term = vec![0.0; stride];
     for start in (0..npoint).step_by(BLOCK) {
         let len = BLOCK.min(npoint - start);
         basis.poly_powers_block(
             &mut PowerBlock {
-                rows: &mut rows,
+                rows: &mut *rows,
                 stride,
                 max_pows: tables.max_pows,
                 input: pin,
@@ -1367,19 +1442,35 @@ fn poly_transform_blocked<P: PolyPowers + ?Sized>(
         for (out, term_indices) in pout.iter_mut().zip(tables.by_output) {
             let acc = &mut acc[..len];
             acc.fill(0.0);
-            for &idx in term_indices {
+            let term_of = |idx: usize| {
                 let t = &tables.terms[idx];
                 let coeff = if t.coeff == BAD_VALUE {
                     f64::NAN
                 } else {
                     t.coeff
                 };
-                let mut factors = first
+                let factors = first
                     .iter()
                     .zip(&t.powers)
                     .filter(|&(_, &pow)| pow > 0)
                     .map(|(&first, &pow)| &rows[(first + pow) * stride..][..len]);
-                add_term(acc, coeff, &mut factors, &mut term[..len]);
+                (coeff, factors)
+            };
+            let mut indices = term_indices.iter().copied().peekable();
+            while let Some(idx) = indices.next() {
+                let (c, mut f) = term_of(idx);
+                // Two neighbours with one or two factors each share a pass.
+                if let Some(short) = short_term(f.clone())
+                    && let Some(&next) = indices.peek()
+                {
+                    let (d, g) = term_of(next);
+                    if let Some(next_short) = short_term(g) {
+                        indices.next();
+                        add_pair(acc, c, short, d, next_short);
+                        continue;
+                    }
+                }
+                add_term(acc, c, &mut f, &mut term[..len]);
             }
             for (o, &a) in out[start..start + len].iter_mut().zip(acc.iter()) {
                 *o = if a.is_nan() { bad } else { a };
@@ -1388,6 +1479,53 @@ fn poly_transform_blocked<P: PolyPowers + ?Sized>(
     }
 }
 
+/// The factors of a term that has one or two of them.
+#[derive(Clone, Copy)]
+enum ShortTerm<'a> {
+    One(&'a [f64]),
+    Two(&'a [f64], &'a [f64]),
+}
+
+/// The factors as a [`ShortTerm`], or `None` if there are none or more than
+/// two.
+#[inline(always)]
+fn short_term<'a>(mut factors: impl Iterator<Item = &'a [f64]>) -> Option<ShortTerm<'a>> {
+    let f1 = factors.next()?;
+    match (factors.next(), factors.next()) {
+        (None, _) => Some(ShortTerm::One(f1)),
+        (Some(f2), None) => Some(ShortTerm::Two(f1, f2)),
+        _ => None,
+    }
+}
+
+/// Add two terms to `acc`, the one with coefficient `c` first. This gives the
+/// bits of two calls of [`add_term`], but loads and stores each sum once.
+#[inline(always)]
+fn add_pair(acc: &mut [f64], c: f64, f: ShortTerm<'_>, d: f64, g: ShortTerm<'_>) {
+    match (f, g) {
+        (ShortTerm::One(f1), ShortTerm::One(g1)) => {
+            for ((a, &f1), &g1) in acc.iter_mut().zip(f1).zip(g1) {
+                *a = *a + c * f1 + d * g1;
+            }
+        }
+        (ShortTerm::One(f1), ShortTerm::Two(g1, g2)) => {
+            for (((a, &f1), &g1), &g2) in acc.iter_mut().zip(f1).zip(g1).zip(g2) {
+                *a = *a + c * f1 + d * g1 * g2;
+            }
+        }
+        (ShortTerm::Two(f1, f2), ShortTerm::One(g1)) => {
+            for (((a, &f1), &f2), &g1) in acc.iter_mut().zip(f1).zip(f2).zip(g1) {
+                *a = *a + c * f1 * f2 + d * g1;
+            }
+        }
+        (ShortTerm::Two(f1, f2), ShortTerm::Two(g1, g2)) => {
+            for ((((a, &f1), &f2), &g1), &g2) in acc.iter_mut().zip(f1).zip(f2).zip(g1).zip(g2) {
+                *a = *a + c * f1 * f2 + d * g1 * g2;
+            }
+        }
+    }
+}
+
 /// Add `coeff` times the product of `factors`, multiplied in order, to `acc`,
 /// point by point. `term` is work space. Up to three factors take one pass
 /// over the points.
@@ -1466,6 +1604,7 @@ pub(crate) fn monomial_powers(
 }
 
 /// [`monomial_powers`] for a block of points, a bad input's powers being NaN.
+#[inline(always)]
 pub(crate) fn monomial_powers_block(block: &mut PowerBlock<'_>) {
     block.fill(
         |_, x| if x == BAD_VALUE { f64::NAN } else { x },
@@ -1515,6 +1654,7 @@ impl PolyPowers for PolyMap {
         monomial_powers(work, stride, max_pows, input)
     }
 
+    #[inline(always)]
     fn poly_powers_block(&self, block: &mut PowerBlock<'_>, _forward: bool) {
         monomial_powers_block(block);
     }
@@ -1629,6 +1769,18 @@ fn eval_poly_into(
     }
 }
 
+/// The ranges of points that an iterative inverse solves for in turn, so that
+/// the arrays each iteration works on stay in the last level of cache. A
+/// point's result does not depend on the others in its batch.
+// The size is not a power of two, since arrays of such a length can start at
+// addresses that compete for the same lines of a cache.
+pub(crate) fn inverse_batches(npoint: usize) -> impl Iterator<Item = std::ops::Range<usize>> {
+    const BATCH: usize = 30_000;
+    (0..npoint)
+        .step_by(BATCH)
+        .map(move |start| start..npoint.min(start + BATCH))
+}
+
 /// Take one Newton-Raphson step at each point not yet flagged as resolved,
 /// flag each point that it resolves, and return the number of those.
 ///
@@ -1885,12 +2037,15 @@ impl PolyMap {
             // coefficients (polymap.c:6092), which are typically only an
             // approximation of the true inverse (the FITS-SIP convention).
             // It recognizes only BAD_VALUE.
-            let mut target = PointSet::from_points(&pts);
-            R::to_bad_value(&mut target);
-            let mut result = PointSet::zeros(target.npoint(), self.nin);
-            self.newton_raphson_inverse(&target, &mut result)?;
-            out.copy_from(&result.as_points());
-            R::from_bad_value(self, forward, result.npoint(), &mut out);
+            for batch in inverse_batches(pts.npoint()) {
+                let mut target = PointSet::from_points(&pts.points(batch.clone()));
+                R::to_bad_value(&mut target);
+                let mut result = PointSet::zeros(target.npoint(), self.nin);
+                self.newton_raphson_inverse(&target, &mut result)?;
+                let mut out = out.points_mut(batch);
+                out.copy_from(&result.as_points());
+                R::from_bad_value(self, forward, result.npoint(), &mut out);
+            }
         } else if let Some(tables) = self.term_tables(false) {
             poly_transform(self, false, &tables, &pts, &mut out, R::BAD);
         } else {
diff --git a/crates/starlink-ast/tests/test_chebymapblock.rs b/crates/starlink-ast/tests/test_chebymapblock.rs
index 39042eb9..90dd1abc 100644
--- a/crates/starlink-ast/tests/test_chebymapblock.rs
+++ b/crates/starlink-ast/tests/test_chebymapblock.rs
@@ -4,7 +4,7 @@
 //! A ChebyMap gives the same results however many points it transforms at
 //! once.
 //!
-//! Ancestor: `ast_tester/testchebymapblock.c`. Sixteen or more points are
+//! Ancestor: `ast_tester/testchebymapblock.c`. Eight or more points are
 //! transformed in blocks, whose Chebyshev polynomials are formed together,
 //! and fewer one at a time. The two must agree bit for bit.
 //! `common/blocks.rs` lists what the Rust test cannot check. The cases of a
@@ -96,7 +96,7 @@ fn is_bad(v: f64) -> bool {
 }
 
 /// The degree-3 ChebyMap over several blocks, then with bad inputs at the
-/// first and last point, and either side of a boundary between calls of 13
+/// first and last point, and either side of a boundary between calls of 7
 /// points and of one between blocks of 256.
 #[test]
 fn degree_3() {
@@ -104,14 +104,14 @@ fn degree_3() {
     let np = 600;
     let cm = cheby3();
     let mut axes = [u.fill(np, -BOX, BOX), u.fill(np, -BOX, BOX)];
-    check_agree("cheby3", &cm, &axes, true, 13);
+    check_agree("cheby3", &cm, &axes, true, 7);
 
-    for i in [0, 12, 13, np - 1] {
+    for i in [0, 6, 7, np - 1] {
         axes[0][i] = BAD_VALUE;
     }
     axes[1][255] = BAD_VALUE;
     axes[1][256] = BAD_VALUE;
-    let out = check_agree("cheby3 with bad inputs", &cm, &axes, true, 13);
+    let out = check_agree("cheby3 with bad inputs", &cm, &axes, true, 7);
     for i in 0..np {
         let bad = is_bad(axes[0][i]) || is_bad(axes[1][i]);
         assert_eq!(is_bad(out[0][i]), bad, "point {i}");
@@ -132,7 +132,7 @@ fn outside_the_box() {
     axes[0][511] = -BOX;
     axes[1][511] = BOX;
     axes[0][300] = f64::NAN;
-    let out = check_agree("outside the box", &cheby3(), &axes, true, 13);
+    let out = check_agree("outside the box", &cheby3(), &axes, true, 7);
     for o in &out {
         assert!(!is_bad(o[511]), "a point on the edge of the box is bad");
         for i in [0, 12, 256] {
@@ -147,7 +147,7 @@ fn outside_the_box() {
     let mut axes = [u.fill(np, -BOX, BOX), u.fill(np, -BOX, BOX)];
     axes[0][5] = 9999.0;
     let cm = chebymap(2, 2, &SPLIT, BOX);
-    let out = check_agree("one input outside the box", &cm, &axes, true, 13);
+    let out = check_agree("one input outside the box", &cm, &axes, true, 7);
     assert!(is_bad(out[0][5]));
     assert!(!is_bad(out[1][5]));
 }
@@ -170,7 +170,7 @@ fn rounded_edges() {
         )
         .unwrap();
         let axis = (0..np).map(|i| if i % 2 == 0 { lbnd } else { ubnd });
-        let out = check_agree("rounded edges", &cm, &[axis.collect()], true, 13);
+        let out = check_agree("rounded edges", &cm, &[axis.collect()], true, 7);
         assert!(!out[0].iter().any(|&v| is_bad(v)), "[{lbnd}, {ubnd}]");
     }
 }
@@ -193,7 +193,7 @@ fn flagged_blocks() {
         }
     }
     let cm = chebymap(2, 2, &SPLIT, BOX);
-    let out = check_agree("flagged blocks", &cm, &axes, true, 13);
+    let out = check_agree("flagged blocks", &cm, &axes, true, 7);
     for i in 0..np {
         let x_bad = i < 256 || (i >= 512 && i % 2 == 0);
         let y_bad = i >= 512 && i % 2 == 1;
@@ -214,7 +214,7 @@ fn unused_input() {
     axes[2][7] = 100.0;
     axes[2][100] = f64::NAN;
     let cm = chebymap(3, 2, &DEP3, 8.0);
-    let out = check_agree("unused input", &cm, &axes, true, 13);
+    let out = check_agree("unused input", &cm, &axes, true, 7);
     assert!(!out.iter().flatten().any(|&v| is_bad(v)));
 }
 
@@ -227,14 +227,14 @@ fn shapes() {
     axes[0][20] = BAD_VALUE;
     axes[1][40] = 9.0;
     let cm = chebymap(2, 1, &TWO_ONE, 8.0);
-    let out = check_agree("two inputs, one output", &cm, &axes, true, 13);
+    let out = check_agree("two inputs, one output", &cm, &axes, true, 7);
     assert!(is_bad(out[0][20]) && is_bad(out[0][40]) && !is_bad(out[0][41]));
 
     let mut axis = u.fill(np, -4.0, 4.0);
     axis[17] = BAD_VALUE;
     axis[40] = 5.0;
     let cm = chebymap(1, 1, &ONE_ONE, 4.0);
-    let out = check_agree("one input, one output", &cm, &[axis], true, 13);
+    let out = check_agree("one input, one output", &cm, &[axis], true, 7);
     assert!(is_bad(out[0][17]) && is_bad(out[0][40]) && !is_bad(out[0][18]));
 }
 
@@ -261,7 +261,7 @@ fn legacy() {
     let np = 600;
     let mut axes = [u.fill(np, -1.0, 1.0), u.fill(np, -1.0, 1.0)];
     axes[0][30] = BAD_VALUE;
-    let out = check_agree("legacy", &legacy, &axes, true, 13);
+    let out = check_agree("legacy", &legacy, &axes, true, 7);
     assert!(is_bad(out[0][30]) && !is_bad(out[0][31]));
 
     let pm = PolyMap::new(2, 2, &terms(2, &CHEBY3), None).unwrap();
@@ -288,10 +288,10 @@ fn inverse_coefficients() {
     let mut axes = [u.fill(np, -1024.0, 1024.0), u.fill(np, -1024.0, 1024.0)];
     axes[0][100] = BAD_VALUE;
     axes[1][200] = 1500.0;
-    let out = check_agree("inverse coefficients", &cm, &axes, false, 13);
+    let out = check_agree("inverse coefficients", &cm, &axes, false, 7);
     assert!(is_bad(out[0][100]) && is_bad(out[0][200]) && !is_bad(out[0][201]));
     cm.invert();
-    let inverted = check_agree("inverted ChebyMap", &cm, &axes, true, 13);
+    let inverted = check_agree("inverted ChebyMap", &cm, &axes, true, 7);
     assert_eq!(inverted, out);
 }
 
@@ -305,7 +305,7 @@ fn iterative_inverse() {
     assert!(cm.iter_inverse());
     let axes = [u.fill(np, -BOX, BOX), u.fill(np, -BOX, BOX)];
     let fwd = tran(&cm, &axes, true, np);
-    let out = check_agree("iterative inverse", &cm, &fwd, false, 13);
+    let out = check_agree("iterative inverse", &cm, &fwd, false, 7);
     check_agree("iterative inverse", &cm, &fwd, false, 300);
     for i in 0..np {
         for (o, a) in out.iter().zip(&axes) {
@@ -328,7 +328,7 @@ fn iterative_inverse_with_unsolved_points() {
     }
     fwd[1][1024] = BAD_VALUE;
     fwd[1][1025] = f64::INFINITY;
-    let out = check_agree("unsolved points", &cm, &fwd, false, 13);
+    let out = check_agree("unsolved points", &cm, &fwd, false, 7);
     assert!(is_bad(out[0][97]) && is_bad(out[0][1024]) && is_bad(out[0][1025]));
     assert!(!is_bad(out[0][98]));
 
@@ -336,7 +336,7 @@ fn iterative_inverse_with_unsolved_points() {
     // iteration starts.
     let even = chebymap(1, 1, &[1.0, 1., 2.], 4.0);
     let axis = u.fill(np, -1.2, 1.0);
-    let out = check_agree("singular start", &even, &[axis], false, 13);
+    let out = check_agree("singular start", &even, &[axis], false, 7);
     assert!(out[0].iter().any(|&v| is_bad(v)) && !out[0].iter().all(|&v| is_bad(v)));
 }
 
@@ -344,7 +344,7 @@ fn iterative_inverse_with_unsolved_points() {
 #[test]
 fn threshold() {
     let mut u = Uniform::new();
-    for np in [15, 16, 17] {
+    for np in [7, 8, 9] {
         let axes = [u.fill(np, -BOX, BOX), u.fill(np, -BOX, BOX)];
         check_agree(&format!("{np} points"), &cheby3(), &axes, true, 1);
     }
diff --git a/crates/starlink-ast/tests/test_polymapblock.rs b/crates/starlink-ast/tests/test_polymapblock.rs
index 9c549544..ae45c627 100644
--- a/crates/starlink-ast/tests/test_polymapblock.rs
+++ b/crates/starlink-ast/tests/test_polymapblock.rs
@@ -3,7 +3,7 @@
 
 //! A PolyMap gives the same results however many points it transforms at once.
 //!
-//! Ancestor: `ast_tester/testpolymapblock.c`. Sixteen or more points are
+//! Ancestor: `ast_tester/testpolymapblock.c`. Eight or more points are
 //! transformed in blocks and fewer one at a time, and the two must agree bit
 //! for bit. `common/blocks.rs` lists what the Rust test cannot check. The
 //! cases of four inputs, of non-finite values and of an iterative inverse over
@@ -116,7 +116,7 @@ fn poly2() {
     let np = 1030;
     let pm = polymap(2, 2, &POLY2);
     let mut axes = [u.fill(np, -2048.0, 2048.0), u.fill(np, -2048.0, 2048.0)];
-    check_agree("poly2", &pm, &axes, true, 13);
+    check_agree("poly2", &pm, &axes, true, 7);
 
     for i in 0..np {
         if i % 7 == 0 {
@@ -130,7 +130,7 @@ fn poly2() {
     axes[1][256] = BAD_VALUE;
     axes[0][511] = BAD_VALUE;
     axes[0][np - 1] = BAD_VALUE;
-    let out = check_agree("poly2 with bad inputs", &pm, &axes, true, 13);
+    let out = check_agree("poly2 with bad inputs", &pm, &axes, true, 7);
     for i in 0..np {
         let bad = is_bad(axes[0][i]) || is_bad(axes[1][i]);
         assert_eq!(is_bad(out[0][i]), bad, "point {i}");
@@ -246,15 +246,15 @@ fn inverses() {
     axes[0][100] = BAD_VALUE;
 
     let mut pm = PolyMap::new(2, 2, &terms(2, &LIN_F), Some(&terms(2, &LIN_I))).unwrap();
-    check_agree("inverse coefficients", &pm, &axes, false, 13);
+    check_agree("inverse coefficients", &pm, &axes, false, 7);
     pm.invert();
-    let out = check_agree("inverted PolyMap", &pm, &axes, true, 13);
+    let out = check_agree("inverted PolyMap", &pm, &axes, true, 7);
     assert!((out[0][0] - (0.5 * axes[0][0] - 0.125 * axes[1][0])).abs() <= 1.0e-9);
 
     let pm = polymap(2, 2, &QUAD);
     assert!(pm.iter_inverse());
     axes[1][200] = f64::NAN;
-    let out = check_agree("iterative inverse", &pm, &axes, false, 13);
+    let out = check_agree("iterative inverse", &pm, &axes, false, 7);
     for axis in &out {
         assert!(is_bad(axis[100]) && !is_bad(axis[101]));
         assert!(is_bad(axis[200]) && !is_bad(axis[201]));
@@ -275,11 +275,38 @@ fn iterative_inverse_of_many_points() {
     axes[1][1024] = BAD_VALUE;
     for niter in [1, 4, 12] {
         pm.set_niter_inverse(niter);
-        check_agree("iterative inverse of many points", &pm, &axes, false, 13);
+        check_agree("iterative inverse of many points", &pm, &axes, false, 7);
         check_agree("iterative inverse of many points", &pm, &axes, false, 300);
     }
 }
 
+/// An iterative inverse is done in batches of 30000 points. The points either
+/// side of the edges of a batch, and those that share one with a point that is
+/// bad or has no solution, get the results of small calls.
+#[test]
+fn iterative_inverse_in_batches() {
+    let mut u = Uniform::new();
+    let pm = polymap(2, 2, &QUAD);
+    let (lbnd, ubnd) = ([-600.0; 2], [600.0; 2]);
+    let mut cm = ChebyMap::new(2, 2, &terms(2, &QUAD), None, &lbnd, &ubnd, None, None).unwrap();
+    cm.set_iter_inverse(true).unwrap();
+    let maps: [(&dyn Mapping, f64); 2] = [(&pm, 500.0), (&cm, 0.9)];
+    for (map, hi) in maps {
+        for np in [29_999, 30_000, 30_001, 60_011] {
+            let mut axes = [u.fill(np, -hi, hi), u.fill(np, -hi, hi)];
+            axes[0][29_998] = BAD_VALUE;
+            if np > 30_001 {
+                axes[1][30_001] = -1.0e6;
+                axes[1][59_999] = BAD_VALUE;
+            }
+            let out = check_agree("iterative inverse in batches", map, &axes, false, 7);
+            for (i, &x) in out[0].iter().enumerate().filter(|&(i, _)| i != 30_001) {
+                assert_eq!(is_bad(x), i == 29_998 || i == 59_999, "point {i} of {np}");
+            }
+        }
+    }
+}
+
 /// A ChebyMap forms its Chebyshev powers for a block through its own method;
 /// the two paths must still agree.
 #[test]
@@ -290,7 +317,7 @@ fn chebymap() {
     let cm = ChebyMap::new(2, 2, &terms(2, &POLY2), None, &lbnd, &ubnd, None, None).unwrap();
     let mut axes = [u.fill(np, -2048.0, 2048.0), u.fill(np, -2048.0, 2048.0)];
     axes[0][8] = BAD_VALUE;
-    check_agree("ChebyMap", &cm, &axes, true, 13);
+    check_agree("ChebyMap", &cm, &axes, true, 7);
 }
 
 /// Either side of the threshold between the two loops.
@@ -298,7 +325,7 @@ fn chebymap() {
 fn threshold() {
     let mut u = Uniform::new();
     let pm = polymap(2, 2, &POLY2);
-    for np in [15, 16, 17] {
+    for np in [7, 8, 9] {
         let axes = [u.fill(np, -2048.0, 2048.0), u.fill(np, -2048.0, 2048.0)];
         check_agree(&format!("{np} points"), &pm, &axes, true, 1);
     }
diff --git a/docs/audits/mapmerge/chebymap.md b/docs/audits/mapmerge/chebymap.md
index 839458f1..a806e212 100644
--- a/docs/audits/mapmerge/chebymap.md
+++ b/docs/audits/mapmerge/chebymap.md
@@ -21,12 +21,12 @@ ChebyMap in a list of one (`mapping.c:17038-17050 (fn Simplify)`) and calls
 default.
 
 The Rust ChebyMap does not delegate to `PolyMap::map_merge`
-(`polymap.rs:1973-1995 (fn map_merge)`). It has its own
-(`chebymap.rs:2104-2159 (fn map_merge)`), which runs the coefficient consolidation
+(`polymap.rs:2128-2150 (fn map_merge)`). It has its own
+(`chebymap.rs:2111-2166 (fn map_merge)`), which runs the coefficient consolidation
 through `PolyMap::consolidated_terms`
 (`polymap.rs:874-918 (fn consolidated_terms)`) and then falls through to the
 shared direct merge; the neighbor cancellation is
-`ChebyMap::try_merge` (`chebymap.rs:2063-2102 (fn try_merge)`).
+`ChebyMap::try_merge` (`chebymap.rs:2070-2109 (fn try_merge)`).
 
 C's linear replacement is there too, reached through
 `PolyMap::linear_replacement` (`polymap.rs:933-996 (fn linear_replacement)`) with
@@ -40,29 +40,29 @@ normalization into the matrix and the offsets, and the port follows.
 | 1 | Initialize the returned index to -1 | polymap.c:3802-3803 (fn MapMerge) | -- | ceremony | n/a: the Rust signature returns `Option<usize>`, so "no change" is `None` rather than a sentinel index |
 | 2 | Check the global error status and bail out | polymap.c:3805-3806 (fn MapMerge) | -- | ceremony | n/a: errors travel in `AstResult`, so there is no ambient status to test on entry |
 | 3 | Save a pointer to the nominated PolyMap | polymap.c:3808-3809 (fn MapMerge) | -- | ceremony | n/a: the Rust method already has `&self` |
-| 4 | See if the PolyMap can be replaced by a simpler Mapping, without reference to its neighbors | polymap.c:3811-3813 (fn MapMerge) | chebymap.rs:2126-2156 (fn map_merge) | architecture | ported |
+| 4 | See if the PolyMap can be replaced by a simpler Mapping, without reference to its neighbors | polymap.c:3811-3813 (fn MapMerge) | chebymap.rs:2133-2163 (fn map_merge) | architecture | ported |
 | 5 | Get the input and output counts of the transformation as constructed | polymap.c:3815-3823 (fn MapMerge) | polymap.rs:946-947 (fn linear_replacement) | architecture | ported |
-| 6 | Take a deep copy to modify | polymap.c:3825-3827 (fn MapMerge) | chebymap.rs:2148-2149 (fn map_merge) | architecture | ported |
+| 6 | Take a deep copy to modify | polymap.c:3825-3827 (fn MapMerge) | chebymap.rs:2155-2156 (fn map_merge) | architecture | ported |
 | 7 | Combine coefficients that refer to the same combination of input powers, forward then inverse | polymap.c:3829-3935 (fn MapMerge) | polymap.rs:874-918 (fn consolidated_terms) | architecture | ported |
-| 8 | If any transformation changed, store the new PolyMap in place of the old and report a change | polymap.c:3937-3950 (fn MapMerge) | polymap.rs:913-917 (fn consolidated_terms), chebymap.rs:2154-2155 (fn map_merge) | architecture | ported |
-| 9 | Test whether the forward transformation is linear, accumulating an offset vector and a matrix with the input normalization folded in | polymap.c:3952-4069 (fn MapMerge) | polymap.rs:938-983 (fn linear_replacement), chebymap.rs:2136-2138 (fn map_merge) | architecture | ported |
+| 8 | If any transformation changed, store the new PolyMap in place of the old and report a change | polymap.c:3937-3950 (fn MapMerge) | polymap.rs:913-917 (fn consolidated_terms), chebymap.rs:2161-2162 (fn map_merge) | architecture | ported |
+| 9 | Test whether the forward transformation is linear, accumulating an offset vector and a matrix with the input normalization folded in | polymap.c:3952-4069 (fn MapMerge) | polymap.rs:938-983 (fn linear_replacement), chebymap.rs:2143-2145 (fn map_merge) | architecture | ported |
 | 10 | If it is linear, build the ShiftMap and MatrixMap and compose them | polymap.c:4071-4082 (fn MapMerge) | polymap.rs:985-995 (fn linear_replacement) | architecture | ported |
-| 11 | Replace the PolyMap in the list with that composition | polymap.c:4084-4091 (fn MapMerge) | chebymap.rs:2140 (fn map_merge) | architecture | ported |
-| 12 | Return the index of the first modified element | polymap.c:4092-4094 (fn MapMerge) | chebymap.rs:2141 (fn map_merge) | architecture | ported |
+| 11 | Replace the PolyMap in the list with that composition | polymap.c:4084-4091 (fn MapMerge) | chebymap.rs:2147 (fn map_merge) | architecture | ported |
+| 12 | Return the index of the first modified element | polymap.c:4092-4094 (fn MapMerge) | chebymap.rs:2148 (fn map_merge) | architecture | ported |
 | 13 | Free the offset and matrix arrays | polymap.c:4096-4099 (fn MapMerge) | -- | ceremony | n/a: owned values are dropped |
-| 14 | Otherwise see if the PolyMap can be merged with a neighbor | polymap.c:4105-4107 (fn MapMerge) | chebymap.rs:2158 (fn map_merge) | architecture | ported |
-| 15 | The only merge available is a PolyMap with its own inverse, in series | polymap.c:4109-4113 (fn MapMerge) | chebymap.rs:2070-2077 (fn try_merge) | architecture | ported |
-| 16 | Temporarily set the nominated PolyMap's Invert flag to the requested value | polymap.c:4115-4119 (fn MapMerge) | chebymap.rs:2087-2091 (fn try_merge) | architecture | ported |
-| 17 | Read the nominated PolyMap's shape at that orientation | polymap.c:4121-4123 (fn MapMerge) | chebymap.rs:2100 (fn try_merge) | architecture | ported |
+| 14 | Otherwise see if the PolyMap can be merged with a neighbor | polymap.c:4105-4107 (fn MapMerge) | chebymap.rs:2165 (fn map_merge) | architecture | ported |
+| 15 | The only merge available is a PolyMap with its own inverse, in series | polymap.c:4109-4113 (fn MapMerge) | chebymap.rs:2077-2084 (fn try_merge) | architecture | ported |
+| 16 | Temporarily set the nominated PolyMap's Invert flag to the requested value | polymap.c:4115-4119 (fn MapMerge) | chebymap.rs:2094-2098 (fn try_merge) | architecture | ported |
+| 17 | Read the nominated PolyMap's shape at that orientation | polymap.c:4121-4123 (fn MapMerge) | chebymap.rs:2107 (fn try_merge) | architecture | ported |
 | 18 | Take each neighbor in turn, skipping one that does not exist or is not a PolyMap | polymap.c:4125-4135 (fn MapMerge) | mappings/simplify.rs:1770-1791 (fn default_map_merge) | architecture | ported |
-| 19 | Require the neighbor to be used in the opposite direction | polymap.c:4137-4138 (fn MapMerge) | chebymap.rs:2074-2076 (fn try_merge) | architecture | ported |
-| 20 | Set the neighbor's Invert flag so the equality test compares like with like | polymap.c:4140-4148 (fn MapMerge) | chebymap.rs:2092-2094 (fn try_merge) | architecture | ported |
-| 21 | Use astEqual to check the coefficients and the rest are equal | polymap.c:4150-4152 (fn MapMerge) | chebymap.rs:2095-2097 (fn try_merge), chebymap.rs:2166-2197 (fn equal) | architecture | ported |
+| 19 | Require the neighbor to be used in the opposite direction | polymap.c:4137-4138 (fn MapMerge) | chebymap.rs:2081-2083 (fn try_merge) | architecture | ported |
+| 20 | Set the neighbor's Invert flag so the equality test compares like with like | polymap.c:4140-4148 (fn MapMerge) | chebymap.rs:2099-2101 (fn try_merge) | architecture | ported |
+| 21 | Use astEqual to check the coefficients and the rest are equal | polymap.c:4150-4152 (fn MapMerge) | chebymap.rs:2102-2104 (fn try_merge), chebymap.rs:2173-2204 (fn equal) | architecture | ported |
 | 22 | Re-instate the neighbor's Invert flag | polymap.c:4154-4155 (fn MapMerge) | -- | ceremony | n/a: the two ChebyMaps are compared as copies, so the list entries are never mutated and nothing is restored |
-| 23 | Move on if the neighbor differs | polymap.c:4157-4159 (fn MapMerge) | chebymap.rs:2095-2097 (fn try_merge) | architecture | ported |
-| 24 | Replace both entries with UnitMaps and leave the loop | polymap.c:4161-4183 (fn MapMerge) | chebymap.rs:2100-2101 (fn try_merge), mappings/simplify.rs:1843-1850 (fn default_map_merge) | architecture | ported |
+| 23 | Move on if the neighbor differs | polymap.c:4157-4159 (fn MapMerge) | chebymap.rs:2102-2104 (fn try_merge) | architecture | ported |
+| 24 | Replace both entries with UnitMaps and leave the loop | polymap.c:4161-4183 (fn MapMerge) | chebymap.rs:2107-2108 (fn try_merge), mappings/simplify.rs:1843-1850 (fn default_map_merge) | architecture | ported |
 | 25 | Re-instate the nominated PolyMap's Invert flag if it was not replaced | polymap.c:4186-4188 (fn MapMerge) | -- | ceremony | n/a: nothing was mutated, so nothing is restored |
-| 26 | Return the result | polymap.c:4191-4192 (fn MapMerge) | chebymap.rs:2158 (fn map_merge) | ceremony | ported |
+| 26 | Return the result | polymap.c:4191-4192 (fn MapMerge) | chebymap.rs:2165 (fn map_merge) | ceremony | ported |
 
 ## Rows 16 to 21 — the comparison is `astEqual`, both here and in C
 
@@ -91,7 +91,7 @@ ones a second time, so a pair agreeing on their forward transformations, their
 bounding boxes and the *shape* of their inverses canceled however far apart their
 inverse coefficients were; upstream `ec86cfaf` compares the inverse
 transformation's own coefficients and powers, and ChebyMap picks that up through
-`self.poly.equal` (`chebymap.rs:2166 (fn equal)`).
+`self.poly.equal` (`chebymap.rs:2173 (fn equal)`).
 `docs/issues/c-library-quirks.md` carries the history.
 
 ## Rows 9 to 11 — the linear replacement, with the normalization folded in
@@ -167,4 +167,4 @@ returning the same index. The merge loop runs to convergence either way, and C's
 own next pass strips the redundant UnitMap, so both routes settle on the same
 list. The dimension is the one C uses: the input count of the pair as applied,
 which is the nominated ChebyMap's effective `nin`
-(`chebymap.rs:2099-2100 (fn try_merge)`).
+(`chebymap.rs:2106-2107 (fn try_merge)`).
diff --git a/docs/audits/mapmerge/polymap.md b/docs/audits/mapmerge/polymap.md
index 960ad4ae..a3fd29b5 100644
--- a/docs/audits/mapmerge/polymap.md
+++ b/docs/audits/mapmerge/polymap.md
@@ -15,10 +15,10 @@ coefficients and, if the result is linear, replace the PolyMap with a ShiftMap a
 MatrixMap; then, failing that, cancel the PolyMap against an adjacent inverse
 PolyMap.
 
-`PolyMap::map_merge` is `polymap.rs:1973-1995 (fn map_merge)`; the two reductions
+`PolyMap::map_merge` is `polymap.rs:2128-2150 (fn map_merge)`; the two reductions
 it runs before it looks at a neighbor are `PolyMap::replace_with_simpler`
 (`polymap.rs:1011-1055 (fn replace_with_simpler)`), and the neighbor half is
-`PolyMap::try_merge` (`polymap.rs:2002-2040 (fn try_merge)`) reached through
+`PolyMap::try_merge` (`polymap.rs:2157-2195 (fn try_merge)`) reached through
 `default_map_merge`.
 
 ChebyMap inherits this whole body in C, and in the port too: both halves are
@@ -33,29 +33,29 @@ input normalization as an argument. What differs is only which of them
 | 1 | Initialize the returned result to -1 | polymap.c:3802-3803 (fn MapMerge) | -- | ceremony | n/a: the Rust signature returns `Option<usize>`, so "no change" is `None` rather than a sentinel index |
 | 2 | Check the global error status and bail out | polymap.c:3805-3806 (fn MapMerge) | -- | ceremony | n/a: errors travel in `AstResult`, so there is no ambient status to test on entry |
 | 3 | Save a pointer to the nominated PolyMap | polymap.c:3808-3809 (fn MapMerge) | -- | ceremony | n/a: the Rust method already has `&self` |
-| 4 | See if the PolyMap can be replaced by something simpler, without reference to its neighbors | polymap.c:3811-3813 (fn MapMerge) | polymap.rs:1979-1992 (fn map_merge) | architecture | ported |
+| 4 | See if the PolyMap can be replaced by something simpler, without reference to its neighbors | polymap.c:3811-3813 (fn MapMerge) | polymap.rs:2134-2147 (fn map_merge) | architecture | ported |
 | 5 | Get the input and output counts of the transformation as constructed | polymap.c:3815-3823 (fn MapMerge) | polymap.rs:946-947 (fn linear_replacement) | architecture | ported |
 | 6 | Take a deep copy to modify | polymap.c:3825-3827 (fn MapMerge) | polymap.rs:1033-1054 (fn replace_with_simpler) | architecture | ported |
 | 7 | Combine coefficients that refer to the same combination of input powers, forward then inverse | polymap.c:3829-3935 (fn MapMerge) | polymap.rs:874-918 (fn consolidated_terms) | architecture | ported |
 | 8 | If any transformation changed, store the new PolyMap in place of the old and report a change | polymap.c:3937-3950 (fn MapMerge) | polymap.rs:913-917 (fn consolidated_terms), polymap.rs:1015-1020 (fn replace_with_simpler) | architecture | ported |
 | 9 | Test whether the forward transformation is linear, accumulating an offset vector and a matrix with the input normalization folded in | polymap.c:3952-4069 (fn MapMerge) | polymap.rs:938-983 (fn linear_replacement) | architecture | ported |
 | 10 | If it is linear, build the ShiftMap and MatrixMap and compose them | polymap.c:4071-4082 (fn MapMerge) | polymap.rs:985-995 (fn linear_replacement) | architecture | ported |
-| 11 | Replace the PolyMap in the list with that composition | polymap.c:4084-4091 (fn MapMerge) | polymap.rs:1988-1990 (fn map_merge) | architecture | ported |
-| 12 | Return the index of the first modified element | polymap.c:4092-4094 (fn MapMerge) | polymap.rs:1991 (fn map_merge) | architecture | ported |
+| 11 | Replace the PolyMap in the list with that composition | polymap.c:4084-4091 (fn MapMerge) | polymap.rs:2143-2145 (fn map_merge) | architecture | ported |
+| 12 | Return the index of the first modified element | polymap.c:4092-4094 (fn MapMerge) | polymap.rs:2146 (fn map_merge) | architecture | ported |
 | 13 | Free the offset and matrix arrays | polymap.c:4096-4099 (fn MapMerge) | -- | ceremony | n/a: owned values are dropped |
-| 14 | Otherwise see if the PolyMap can be merged with a neighbor | polymap.c:4105-4107 (fn MapMerge) | polymap.rs:1994 (fn map_merge) | architecture | ported |
-| 15 | The only merge available is a PolyMap with its own inverse, in series | polymap.c:4109-4113 (fn MapMerge) | polymap.rs:2009-2016 (fn try_merge) | architecture | ported |
-| 16 | Temporarily set the nominated PolyMap's Invert flag to the requested value | polymap.c:4115-4119 (fn MapMerge) | polymap.rs:2024-2028 (fn try_merge) | architecture | ported |
-| 17 | Read the nominated PolyMap's shape at that orientation | polymap.c:4121-4123 (fn MapMerge) | polymap.rs:2036-2038 (fn try_merge) | architecture | ported |
+| 14 | Otherwise see if the PolyMap can be merged with a neighbor | polymap.c:4105-4107 (fn MapMerge) | polymap.rs:2149 (fn map_merge) | architecture | ported |
+| 15 | The only merge available is a PolyMap with its own inverse, in series | polymap.c:4109-4113 (fn MapMerge) | polymap.rs:2164-2171 (fn try_merge) | architecture | ported |
+| 16 | Temporarily set the nominated PolyMap's Invert flag to the requested value | polymap.c:4115-4119 (fn MapMerge) | polymap.rs:2179-2183 (fn try_merge) | architecture | ported |
+| 17 | Read the nominated PolyMap's shape at that orientation | polymap.c:4121-4123 (fn MapMerge) | polymap.rs:2191-2193 (fn try_merge) | architecture | ported |
 | 18 | Take each neighbor in turn, skipping one that does not exist or is not a PolyMap | polymap.c:4125-4135 (fn MapMerge) | mappings/simplify.rs:1770-1791 (fn default_map_merge) | architecture | ported |
-| 19 | Require the neighbor to be used in the opposite direction | polymap.c:4137-4138 (fn MapMerge) | polymap.rs:2013-2015 (fn try_merge) | architecture | ported |
-| 20 | Set the neighbor's Invert flag so the equality test compares like with like | polymap.c:4140-4148 (fn MapMerge) | polymap.rs:2029-2031 (fn try_merge) | architecture | ported |
-| 21 | Use astEqual to check the coefficients and the rest are equal | polymap.c:4150-4152 (fn MapMerge) | polymap.rs:2032-2034 (fn try_merge), polymap.rs:2042-2078 (fn equal) | architecture | ported |
+| 19 | Require the neighbor to be used in the opposite direction | polymap.c:4137-4138 (fn MapMerge) | polymap.rs:2168-2170 (fn try_merge) | architecture | ported |
+| 20 | Set the neighbor's Invert flag so the equality test compares like with like | polymap.c:4140-4148 (fn MapMerge) | polymap.rs:2184-2186 (fn try_merge) | architecture | ported |
+| 21 | Use astEqual to check the coefficients and the rest are equal | polymap.c:4150-4152 (fn MapMerge) | polymap.rs:2187-2189 (fn try_merge), polymap.rs:2197-2233 (fn equal) | architecture | ported |
 | 22 | Re-instate the neighbor's Invert flag | polymap.c:4154-4155 (fn MapMerge) | -- | ceremony | n/a: the two PolyMaps are compared as copies, so the list entries are never mutated and nothing is restored |
-| 23 | Move on if the neighbor differs | polymap.c:4157-4159 (fn MapMerge) | polymap.rs:2032-2034 (fn try_merge) | architecture | ported |
-| 24 | Otherwise replace both with UnitMaps and leave the loop | polymap.c:4161-4183 (fn MapMerge) | polymap.rs:2038-2039 (fn try_merge), mappings/simplify.rs:1843-1850 (fn default_map_merge) | architecture | ported |
+| 23 | Move on if the neighbor differs | polymap.c:4157-4159 (fn MapMerge) | polymap.rs:2187-2189 (fn try_merge) | architecture | ported |
+| 24 | Otherwise replace both with UnitMaps and leave the loop | polymap.c:4161-4183 (fn MapMerge) | polymap.rs:2193-2194 (fn try_merge), mappings/simplify.rs:1843-1850 (fn default_map_merge) | architecture | ported |
 | 25 | Re-instate the nominated PolyMap's Invert flag if it was not replaced | polymap.c:4186-4188 (fn MapMerge) | -- | ceremony | n/a: nothing was mutated, so nothing is restored |
-| 26 | Return the result | polymap.c:4191-4192 (fn MapMerge) | polymap.rs:1994 (fn map_merge) | ceremony | ported |
+| 26 | Return the result | polymap.c:4191-4192 (fn MapMerge) | polymap.rs:2149 (fn map_merge) | ceremony | ported |
 | 27 | Setting or clearing IterInverse, NiterInverse or TolInverse clears the simplified record | polymap.c:7203 (fn astMAKE_CLEAR1), polymap.c:7209-7216 (fn astMAKE_SET1) | polymap.rs:375-376 (fn set_iter_inverse_as), polymap.rs:393 (fn clear_iter_inverse), polymap.rs:423-425 (fn set_niter_inverse), polymap.rs:496-497 (fn set_tol_inverse_as) | ceremony | ported |
 
 ## Row 7 — both directions, not just the applied one
@@ -82,7 +82,7 @@ inversion, and leaves `invert_list` alone, so the replacement inherits the
 entry's applied direction rather than absorbing it. `replace_with_simpler` reads
 `self.forward` / `self.inverse` and the struct's own coordinate counts, never the
 orientation-aware accessors, so the stored `Invert` flag selects nothing; the
-entry's flag is carried over unchanged at `polymap.rs:1989-1990 (fn map_merge)`.
+entry's flag is carried over unchanged at `polymap.rs:2144-2145 (fn map_merge)`.
 
 ## Row 9 — what makes a PolyMap linear is the forward coefficients, nothing else
 
@@ -131,7 +131,7 @@ Both replace-with-simpler steps are the head of C's `MapMerge`, not a separate
 `Simplify` override: `polymap.c` has no `Simplify` vtab slot, and the base
 `Simplify` reaches this body by nominating the PolyMap in a list of one
 (`mapping.c:17038-17050 (fn Simplify)`). `replace_with_simpler` is called from
-`map_merge` alone (`polymap.rs:1988 (fn map_merge)`), so a PolyMap reduces only inside the merge
+`map_merge` alone (`polymap.rs:2143 (fn map_merge)`), so a PolyMap reduces only inside the merge
 loop — which is what stops the `IsSimp` card landing on a leaf C never stamps.
 
 It is also what makes the `Ident` guard reach this half. C's public dispatcher
@@ -163,7 +163,7 @@ of their inverses canceled however far apart their inverse coefficients were.
 inverse transformation's own coefficients and powers
 (`polymap.c:908-926 (fn Equal)`), and the port now compares the inverse terms
 exactly as it compares the forward ones
-(`polymap.rs:2061-2077 (fn equal)`). `docs/issues/c-library-quirks.md` carries
+(`polymap.rs:2216-2232 (fn equal)`). `docs/issues/c-library-quirks.md` carries
 the history.
 
 ## Row 24 — C leaves two UnitMaps, the port leaves one entry
@@ -174,4 +174,4 @@ composes the pair into a single UnitMap and closes the gap in `default_map_merge
 returning the same index. The merge loop runs to convergence either way, and C's
 own next pass strips the redundant UnitMap, so both routes settle on the same
 list. The dimension is the one C uses: the input count of the pair as applied,
-which is the nominated PolyMap's effective `nin` (`polymap.rs:2036-2038 (fn try_merge)`).
+which is the nominated PolyMap's effective `nin` (`polymap.rs:2191-2193 (fn try_merge)`).
~~~~
