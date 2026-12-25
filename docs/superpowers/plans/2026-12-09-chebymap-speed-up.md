# ChebyMap Speed-Up Implementation Plan

> **Task 5 was dropped.** Pull request 136 replaced `palDmat` in both iterative
> inverses before this work was merged, so there is no `astPolySolve` in the
> library. See the note at the head of the design note.

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Evaluate a ChebyMap through the blocked PolyMap loop bit for bit, replace the per-point `palDmat` call in both iterative inverses with a solve-only copy that returns the same bits, trim the per-point term loop, benchmark the ChebyMap inverse, and pin the iterative inverses in the transform oracle.

**Architecture:** A new protected virtual method `astPolyPowersBlock` on PolyMap fills a block of power rows and flags points that must be re-evaluated per point; `TransformLoopBlocked` calls it, PolyMap implements it with plain powers and ChebyMap overrides it with the Chebyshev recurrence. A protected `astPolySolve` in `polymap.c` is `palDmat` with the inverse-matrix work removed, called by both `IterInverse`s. New negative simplify fixtures feed the transform oracle with converged iterative inverses.

**Tech Stack:** C99 library code, C11 tests, CMake build trees `build-warn` (Debug, ASan/UBSan, warnings), `build-rel` (Release), `build-dev` (Debug, ASan, oracle generation), `build-perf` (Release, no conda flags, benchmarks).

**Spec:** `docs/superpowers/specs/2026-12-09-chebymap-speed-up-design.md`

## Global Constraints

- Branch `u/timj/chebymap-speed-up`, stacked on `polymap-speed-up`. Never push.
- C99 in `src/`; tests use the public `ast.h` API only and are built as C11 (`set_target_properties(... C_STANDARD 11)` is applied by `ast_add_test`).
- British spelling in code comments, prologues, tests, fragments and Markdown.
- Every change to `src/polymap.c`, `src/polymap.h` or `src/chebymap.c` adds a dated entry to the file's prologue history block (`*     9-DEC-2026 (TIMJ):` form, placed after the last entry).
- No new compiler warnings: after each `src/` change, `cmake --build build-warn -j16 2>&1 | grep -E 'warning:' | grep -E 'polymap|chebymap'` must print only the pre-existing `-Wunused-parameter` lines (none in a function this plan touches).
- Tests run under the host's preload recipe, because the conda environment shadows the repo's libraries through RPATH. Every command below assumes these names, set once per shell from the repo root:
  ```bash
  B_WARN=$PWD/build-warn; B_REL=$PWD/build-rel; B_DEV=$PWD/build-dev; B_PERF=$PWD/build-perf
  ASAN=$(gcc -print-file-name=libasan.so)
  PRE_WARN=$ASAN:$B_WARN/libast_pal.so.9:$B_WARN/libast_cminpack.so.9        # for ctest in build-warn
  PRE_REL=$B_REL/libast_pal.so.9:$B_REL/libast_cminpack.so.9                  # for ctest in build-rel
  PRE_DEV=$ASAN:$B_DEV/libast.so.9:$B_DEV/libast_pal.so.9:$B_DEV/libast_cminpack.so.9   # binaries run by hand from build-dev
  PRE_PERF=$B_PERF/libast.so.9:$B_PERF/libast_pal.so.9:$B_PERF/libast_cminpack.so.9     # binaries run by hand from build-perf
  ```
  A binary run by hand from a sanitizer tree also needs `ASAN_OPTIONS=detect_leaks=0`. `ast_test` and `bench_transform_smoke` fail only under the ctest-wide preload and pass bare; nothing else may fail.
- Commit messages end with `Generated with AI` and `Co-Authored-By: SLAC AI`, each on its own line after a blank line.
- News fragment `newsfragments/+chebymap-speed-up.performance`, one paragraph, no `behaviour` fragment. Do not edit `ast.news`.
- `docs/issues` holds open issues only; a resolved note is deleted in its own commit.
- Oracle: never regenerate an existing section; splice new sections only.

## Review Focus

1. A ChebyMap output that uses no power of some input, in a batch of sixteen or more points: the override writes that input's first power, so its rows must have room. Pinned by `test_dependence` in Task 4.
2. A NaN input value (not `AST__BAD`): the per-point method's `fabs(x) <= 1.0` test is false for NaN, so the point is out of domain; the block path must flag it for re-evaluation rather than carry NaN powers into the terms. Pinned by `test_outside_box` in Task 4.
3. A point exactly on the box edge, where `x*scale + offset` is exactly plus or minus one: inside in both paths. Pinned by `test_outside_box` in Task 4.
4. A ChebyMap with more inputs than outputs (two in, one out) through the blocked loop. Pinned by `test_shapes` in Task 4.
5. The solver at `n = 1` and `n = 3`, and on a matrix holding `AST__BAD`: the oracle corpus has a 1-D ChebyMap inverse (`cap_cheby_consolidate`), the new 3-D fixtures, and `neg_polymap_unused_input` whose Jacobian is singular everywhere. Pinned by the whole-oracle bit-for-bit diff in Task 5.

---

### Task 1: `cheby3_inv` benchmark sweep

**Files:**
- Modify: `perf/bench_transform.c` (header comment list near line 13; `bench_chebymap` at lines 502-521; its call in `main` at line 822)
- Modify: `perf/README.md` if it lists the sweeps by name (check with `rg -n cheby3 perf/README.md`)

**Interfaces:**
- Produces: sweep label `cheby3_inv`, the ChebyMap's iterative inverse fed with the forward outputs of the largest sweep's inputs, exactly as `bench_polymap` builds `poly2_inv` (lines 479-492).

- [ ] **Step 1: Extend `bench_chebymap`**

Change the signature to `static int bench_chebymap( FILE *fout, const double *in0, const double *in1, double *out0, double *out1, double *win0, double *win1, int nreps, double *rep_times )`. After the forward sweep, if `selected( "cheby3_inv" )`, transform `N_SWEEP[g_nsweep - 1]` points forward into `win0`/`win1` with `astTranP` and run `run_sweep` with `forward = 0`, label `"cheby3_inv"`, inputs `win0`/`win1`, outputs `out0`/`out1`. In `main`, pass `lon, lat` as `win0, win1`, as the `poly2` call does. Add `cheby3_inv` to the header comment list after `cheby3_fwd`.

- [ ] **Step 2: Build and smoke-test**

Run:
```bash
cmake --build build-warn --target bench_transform 2>&1 | grep -E 'warning:|error' ; ctest --test-dir build-warn -R bench_transform_smoke
cmake --build build-perf --target bench_transform
```
Expected: no warnings, `100% tests passed`.

- [ ] **Step 3: Record the baseline**

Run:
```bash
env LD_PRELOAD=$PRE_PERF $B_PERF/perf/bench_transform -r 5 -o /tmp/cheby-base.csv -t cheby3_fwd,cheby3_inv,poly2_fwd,poly2_inv,poly5_fwd 2>&1 | grep -E 'N=16384'
```
Expected: five lines; `cheby3_inv` near 2.3 Mpx/s and `cheby3_fwd` near 21 Mpx/s at 16384 points. Keep `/tmp/cheby-base.csv` for every later `--baseline` comparison.

- [ ] **Step 4: Commit**

```bash
git add perf/bench_transform.c perf/README.md
git commit -m "perf: time the ChebyMap iterative inverse as cheby3_inv"
```

---

### Task 2: Iterative-inverse oracle fixtures

**Files:**
- Modify: `ast_tester/gen_simplify_fixtures.c` (`gen_chebymap_fixtures` ends at line 1166; `gen_polymap_fixtures` at 1170-1192)
- Create: `ast_tester/fixtures/simplify/neg_chebymap_iterinverse_2d.map`, `neg_chebymap_iterinverse_3d.map`, `neg_polymap_iterinverse_3d.map` (generated)
- Modify: `ast_tester/fixtures/simplify/cases.txt` (after the `neg_polymap_unused_input` row, line 509)
- Modify: `ast_tester/fixtures/oracle/transform_oracle_domains.txt` (append a commented group)
- Modify: `ast_tester/fixtures/oracle/simplify_fixtures.oracle` (six spliced sections)
- Modify: `docs/superpowers/specs/2026-12-09-chebymap-speed-up-design.md` (drop the `DIST_MANIFEST` sentence in Constraints and in section 5: simplify fixtures and `simplify_fixtures.oracle` are not in the default distribution, only `simplify/cases.txt` is)

**Interfaces:**
- Produces: three fixtures with `IterInv = 1` in their dumps, each with forward and inverse sections of 24 rows, every inverse output non-`BAD`. Task 5 diffs regenerated oracles against the committed file, so these sections must be byte-identical to what `build-dev`'s generator prints.

- [ ] **Step 1: Add the three cases to the generator**

In `gen_chebymap_fixtures`, after the `neg_chebymap_standalone` block, add two blocks that call `write_negative_fixture`:

`neg_chebymap_iterinverse_2d`: `astChebyMap( 2, 2, 12, coeff_f, 0, NULL, lbnd, ubnd, NULL, NULL, " " )` with the twelve `(coeff, out, px, py)` rows of `CHEBY3_COEFF_F` in `perf/bench_transform.c` lines 165-176 and `lbnd = {-2048, -2048}`, `ubnd = {2048, 2048}`, then `astSetI( cm, "IterInverse", 1 )`.

`neg_chebymap_iterinverse_3d`: `astChebyMap( 3, 3, 12, coeff_f, 0, NULL, lbnd, ubnd, NULL, NULL, " " )`, box `{-8,-8,-8}` to `{8,8,8}`, rows `(coeff, out, px, py, pz)`:
```
1.0,  1, 1,0,0    0.05, 1, 0,1,0    0.02, 1, 2,0,0    0.01, 1, 0,1,1
1.0,  2, 0,1,0    0.05, 2, 0,0,1    0.02, 2, 0,2,0    0.01, 2, 1,0,1
1.0,  3, 0,0,1    0.05, 3, 1,0,0    0.02, 3, 0,0,2    0.01, 3, 1,1,0
```
then `astSetI( cm, "IterInverse", 1 )`.

In `gen_polymap_fixtures`, after the `neg_polymap_unused_input` block, add `neg_polymap_iterinverse_3d`: `astPolyMap( 3, 3, 9, coeff_f, 0, NULL, " " )` with rows
```
1.0, 1, 1,0,0    0.01, 1, 2,0,0    0.005, 1, 0,1,1
1.0, 2, 0,1,0    0.01, 2, 0,2,0   -0.005, 2, 1,0,1
1.0, 3, 0,0,1    0.01, 3, 0,0,2    0.005, 3, 1,1,0
```
then `astSetI( pm, "IterInverse", 1 )`. Each block carries a comment in the file's style saying the fixture exists to give the transform oracle a converged iterative inverse (bounded ChebyMap in two and three dimensions, unbounded PolyMap in three).

- [ ] **Step 2: Generate the dumps from a temporary directory**

Run:
```bash
cmake --build build-dev --target gen_simplify_fixtures
rm -rf /tmp/gsf && mkdir -p /tmp/gsf/ast_tester/fixtures/simplify && ( cd /tmp/gsf && env LD_PRELOAD=$PRE_DEV ASAN_OPTIONS=detect_leaks=0 $B_DEV/ast_tester/gen_simplify_fixtures > /dev/null )
cp /tmp/gsf/ast_tester/fixtures/simplify/neg_{chebymap_iterinverse_2d,chebymap_iterinverse_3d,polymap_iterinverse_3d}.map ast_tester/fixtures/simplify/
diff <(ls /tmp/gsf/ast_tester/fixtures/simplify) <(ls ast_tester/fixtures/simplify | grep -v cases.txt)
grep -c 'IterInv = 1' ast_tester/fixtures/simplify/neg_*_iterinverse_*.map
```
Expected: the `diff` is empty (the generator still produces exactly the committed set plus the three), and each new dump has one `IterInv = 1` line.

- [ ] **Step 3: Register the fixtures**

Append to `cases.txt`, each preceded by a one-line `#` comment in the file's style:
```
neg_chebymap_iterinverse_2d        | simplify/neg_chebymap_iterinverse_2d.map | simplify/neg_chebymap_iterinverse_2d.map | yes
neg_chebymap_iterinverse_3d        | simplify/neg_chebymap_iterinverse_3d.map | simplify/neg_chebymap_iterinverse_3d.map | yes
neg_polymap_iterinverse_3d         | simplify/neg_polymap_iterinverse_3d.map  | simplify/neg_polymap_iterinverse_3d.map  | yes
```
Check `ast_tester/test_simplify.tap` and `ast_tester/Makefile.am`: if either enumerates fixtures by name rather than reading `cases.txt`, add the three there too.

- [ ] **Step 4: Run the simplify tests and the oracle scan; the scan must fail**

Run:
```bash
cmake --build build-warn -j16 > /dev/null && env LD_PRELOAD=$PRE_WARN ctest --test-dir build-warn -R 'iterinverse_(2d|3d)' --output-on-failure | tail -3
env LD_PRELOAD=$PRE_WARN ctest --test-dir build-warn -R transform_oracle_simplify --output-on-failure | grep -E 'NOSECTION|tests passed'
```
Expected: the simplify, `_noop`, `_astequal` and `roundtrip_` tests for the three pass; `transform_oracle_simplify` fails with three `NOSECTION simplify/neg_..._iterinverse_...map` lines.

- [ ] **Step 5: Declare the domains**

Append to `transform_oracle_domains.txt`, under a comment saying these fixtures exist for the iterative inverse and are sampled over their boxes so that every inverse row converges:
```
simplify/neg_chebymap_iterinverse_2d.map   -2048 2048
simplify/neg_chebymap_iterinverse_3d.map   -8 8
simplify/neg_polymap_iterinverse_3d.map    -4 4
```

- [ ] **Step 6: Generate and check the new sections**

Run:
```bash
cmake --build build-dev --target gen_transform_oracle
env LD_PRELOAD=$PRE_DEV ASAN_OPTIONS=detect_leaks=0 $B_DEV/ast_tester/gen_transform_oracle ast_tester/fixtures /tmp/new_simplify.oracle /tmp/h.oracle /tmp/f.oracle 2>&1 | grep -i 'iterinverse' ; echo "generator done"
```
Then, with a short Python script, extract the six `[simplify/neg_..._iterinverse_...  ...]` sections from `/tmp/new_simplify.oracle` and check: each has 24 rows; no inverse row has `BAD` in its output columns; for every inverse row, output `k` differs from the corresponding forward input `k` (same row of the forward section) by less than `1e-6*max(1,|x|)`. Expected: all three checks hold for all three fixtures. If a PolyMap row fails to converge, shrink its box (keep it a power of two) and return to Step 5.

- [ ] **Step 7: Splice the sections**

Insert the six sections into `ast_tester/fixtures/oracle/simplify_fixtures.oracle` at the position `/tmp/new_simplify.oracle` gives them (immediately before the section that follows them there), copying their text byte for byte and leaving every other line of the committed file untouched. Verify:
```bash
diff <(grep '^\[' /tmp/new_simplify.oracle) <(grep '^\[' ast_tester/fixtures/oracle/simplify_fixtures.oracle)
git diff --stat ast_tester/fixtures/oracle/simplify_fixtures.oracle
```
Expected: the header diff is empty and the stat shows only insertions.

- [ ] **Step 8: Rebuild the fixture mirror and run the oracle check in both trees**

Run:
```bash
cmake --build build-warn -j16 > /dev/null && env LD_PRELOAD=$PRE_WARN ctest --test-dir build-warn -R 'transform_oracle' | tail -3
cmake --build build-rel -j16 > /dev/null && env LD_PRELOAD=$PRE_REL ctest --test-dir build-rel -R 'transform_oracle|iterinverse' | tail -3
```
Expected: `100% tests passed` in both.

- [ ] **Step 9: Correct the spec and commit**

Remove the `DIST_MANIFEST` mentions from the spec (Constraints bullet and section 5). Commit:
```bash
git add ast_tester/gen_simplify_fixtures.c ast_tester/fixtures/simplify/neg_*_iterinverse_*.map ast_tester/fixtures/simplify/cases.txt ast_tester/fixtures/oracle/transform_oracle_domains.txt ast_tester/fixtures/oracle/simplify_fixtures.oracle docs/superpowers/specs/2026-12-09-chebymap-speed-up-design.md
git commit -m "oracle: record converged iterative inverses of a ChebyMap and a PolyMap"
```
The message body says the sections were generated on this Linux host.

---

### Task 3: The block-wise powers hook on PolyMap

**Files:**
- Modify: `src/polymap.h` (vtab slot after line 208; prototype after line 291; macro after line 377; history)
- Modify: `src/polymap.c` (`PolyPowers` prototype at line 421 and definition at 4901; `astInitPolyMapVtab_` at 2524; `TransformLoopBlocked` at 6479-6720; `Transform` at 6836-6842; dispatcher after `astPolyPowers_` at 8379; history)
- Test: `ast_tester/testpolymapblock.c` (unchanged; must still pass)

**Interfaces:**
- Produces, in `polymap.h`:
  - vtab slot `void (* PolyPowersBlock)( AstPolyMap *, double **, int, int, const int *, double **, int, int, int, int *, int * );`
  - `void astPolyPowersBlock_( AstPolyMap *, double **, int, int, const int *, double **, int, int, int, int *, int * );` under `astCLASS`
  - `#define astPolyPowersBlock(this,work,stride,ncoord,mxpow,ptr,start,npoint,fwd,redo) astINVOKE(V,astPolyPowersBlock_(astCheckPolyMap(this),work,stride,ncoord,mxpow,ptr,start,npoint,fwd,redo,STATUS_PTR))`
- Contract (spec section 1): `work[coord]` is row zero of input `coord`; row `p` is `work[coord] + p*stride`; row zero is the caller's and holds 1.0; the method fills rows 1 to `mxpow[coord]` for points `start .. start+npoint-1` of `ptr`, and writes `redo[0 .. npoint-1]`, 1 for a point to be re-evaluated per point. Every input has at least `max(2, mxpow[coord] + 1)` rows.
- Task 4 overrides this slot in `chebymap.c`.

- [ ] **Step 1: Run the existing bit test as the baseline**

Run: `env LD_PRELOAD=$PRE_WARN ctest --test-dir build-warn -R 'testpolymapblock|testmatrixmapblock|testpolymap_c|testchebymap_c' | tail -2`
Expected: `100% tests passed`.

- [ ] **Step 2: Declare the method**

Add the slot, prototype and macro to `polymap.h` beside their `PolyPowers` counterparts, with a history entry: the protected `astPolyPowersBlock` method fills the power rows for a block of points and flags the points the blocked loop must evaluate again one at a time.

- [ ] **Step 3: Implement PolyMap's version and the dispatcher**

In `polymap.c`: declare `static void PolyPowersBlock( AstPolyMap *, double **, int, int, const int *, double **, int, int, int, int *, int * );` with the other prototypes; set `vtab->PolyPowersBlock = PolyPowersBlock;` in `astInitPolyMapVtab_`; define `PolyPowersBlock` with a full prologue (Name, Purpose, Type "Protected virtual function", Synopsis, Class Membership, Description stating the contract above, Parameters, Notes that row zero is the caller's and that a subclass overriding `astPolyPowers` must override this too or the per-point loop is used). The body: for each input, for each point in the block, `redo[point]` is 1 if any input is `AST__BAD`; each row `p >= 1` is the row `p-1` times the input value, the expression `wp[ point ] = wprev[ point ]*xvec[ point ]` now at line 6633. Add `astPolyPowersBlock_` after `astPolyPowers_`, dispatching through `astMEMBER(this,PolyMap,PolyPowersBlock)`.

- [ ] **Step 4: Make the blocked loop call it**

In `TransformLoopBlocked`: size each input's rows as `astMAX( 2, mxpow[ in_coord ] + 1 )` when computing `row0` and `nrows`; allocate `double **rows` (one pointer per input, `buf + row0[in]*blen`) and `int *redo` (`blen` ints) once; replace the inline row loop (lines 6625-6637) with `astPolyPowersBlock( this, rows, blen, ncoord_in, mxpow, ptr_in, start, n, forward, redo )`; replace the bad-input scan (lines 6688-6696) with `if( redo[ point ] )`. Keep the lazy allocation of the per-point `work` arrays and the call to `TransformLoopScalar` unchanged. Update the function's prologue (the Description paragraph that says the inline powers are plain powers and the bad scan).

- [ ] **Step 5: Extend the `blocked` condition in `Transform`**

Replace the `PolyPowers == PolyPowers` test (lines 6836-6838) with: blocked if `npoint >= POLYMAP_BLOCK_MIN` and either `vtab->PolyPowers == PolyPowers` or `vtab->PolyPowersBlock != PolyPowersBlock`, where `vtab` is `(AstPolyMapVtab *) astVTAB( this )`; keep the in-place exclusion. Reword the comment: a subclass gets the blocked loop by overriding `astPolyPowersBlock` along with `astPolyPowers`. Add the `polymap.c` history entry.

- [ ] **Step 6: Build, check warnings, run the suite in both trees**

Run (a clean rebuild first, so the warning count covers every file):
```bash
cmake --build build-warn --target clean > /dev/null && cmake --build build-warn -j16 > /tmp/warn-task3.log 2>&1; grep -c 'warning:' /tmp/warn-task3.log
grep -E 'warning:' /tmp/warn-task3.log | grep -E 'polymap|chebymap' | grep -v Wunused-parameter ; echo "warnings checked"
env LD_PRELOAD=$PRE_WARN ctest --test-dir build-warn -j16 | tail -6
cmake --build build-rel -j16 > /dev/null && env LD_PRELOAD=$PRE_REL ctest --test-dir build-rel -R 'polymap|chebymap|cheby|oracle' | tail -3
```
Expected: the warning count is the branch baseline (1408 on 2026-12-09 before this task; write the number you get into Task 7 Step 3); no new warnings in the two files; `build-warn` fails only `ast_test` and `bench_transform_smoke` (preload artefacts); `build-rel` `100% tests passed`.

- [ ] **Step 7: Confirm PolyMap speed is unchanged**

Run: `env LD_PRELOAD=$PRE_PERF $B_PERF/perf/bench_transform -r 5 -t poly2_fwd,poly5_fwd --baseline /tmp/cheby-base.csv --markdown 2>/dev/null | grep -E '\| 16384 \|'`
Expected: speed-up column within 0.9x to 1.1x for both.

- [ ] **Step 8: Commit**

```bash
git add src/polymap.c src/polymap.h
git commit -m "polymap: form the powers of a block through a protected virtual method"
```

---

### Task 4: ChebyMap override and `testchebymapblock`

**Files:**
- Modify: `src/chebymap.c` (parent pointer with `parent_polypowers` at line 292; override installed with it at 2680-2681; new `PolyPowersBlock` beside `PolyPowers` at 2712; history)
- Create: `ast_tester/testchebymapblock.c`
- Modify: `ast_tester/CMakeLists.txt` (after line 425), `ast_tester/Makefile.am` (after lines 100 and 192), `PLAN.md` (after line 301), `ast_tester/testpolymapblock.c` (the header bullet at lines 27-28 and the `test_chebymap` comment: drop the claim that a ChebyMap always evaluates one point at a time)

**Interfaces:**
- Consumes: `astPolyPowersBlock` contract from Task 3; `parent_polypowersblock` saved in `astInitChebyMapVtab_`.
- Produces: `static void PolyPowersBlock( AstPolyMap *this_polymap, double **work, int stride, int ncoord, const int *mxpow, double **ptr, int start, int npoint, int fwd, int *redo, int *status )` in `chebymap.c`.

- [ ] **Step 1: Write `testchebymapblock.c`**

Copy the helpers of `testpolymapblock.c` (`fail`, `uniform`, `fill`, `tran_chunked`, `same_bits`, `check_agree`, with `MAXPOINT 1100`, `MAXAXES 3`, the message prefix `testchebymapblock`). Header prologue in the same form, listing the cases below. Coefficients: `CHEBY3` as Task 2 (12 rows), box `BOX = 2048.0`. Tests, each calling `check_agree( what, map, np, nin, in, forward, nout, out, chunk )` with chunk 13 unless stated:

- `test_cheby3`: 600 points uniform in the box, forward; then with `x[0]`, `x[12]`, `x[13]`, `y[255]`, `y[256]`, `x[599]` set to `AST__BAD`.
- `test_outside_box`: 600 points, then `x[0] = -3000`, `y[12] = 2049`, `x[256] = 5000` with `y[256] = -5000`, `x[511] = -2048.0` and `y[511] = 2048.0` (exactly on the edge, must come out non-`BAD`), `x[300] = NAN` (`<math.h>`), and a second ChebyMap whose only term for output 2 is `(1.0, 2, 0, 1)` while output 1 is `(1.0, 1, 1, 0)`: with `x[5] = 9999` output 2 at point 5 must be non-`BAD` after the one-call transform (assert this directly as well as the agreement).
- `test_dependence`: three inputs, two outputs, rows `(1.0,1,1,0,0) (0.5,1,2,0,0) (1.0,2,0,1,0) (0.25,2,0,2,0)`, box `{-8,-8,-8}`..`{8,8,8}`, 300 points, the third input filled with a mix of values and `AST__BAD`; outputs must agree and be non-`BAD` where `x`, `y` are good.
- `test_shapes`: two inputs, one output, rows `(1.0,1,1,0) (0.5,1,0,1) (0.1,1,1,1)`, 300 points; and one input, one output, rows `(1.0,1,1) (0.3,1,3)`, box `{-4}`..`{4}`, 300 points.
- `test_legacy`: build a ChebyMap as in `test_cheby3`, `astToString` it, remove every line containing `FSCL` or `FOFF`, `astFromString` the rest; the result must have `TranForward` 1 and must agree chunked versus whole on 600 points in `[-1, 1]`.
- `test_inverse_coefficients`: `astChebyMap( 2, 2, 12, CHEBY3, 12, CHEBY3, lbnd, ubnd, lbnd2, ubnd2, " " )` with `lbnd2 = {-1024,-1024}`, `ubnd2 = {1024,1024}`; check `forward = 0` on 600 points in the second box, then `astInvert` and check `forward = 1`.
- `test_iterative_inverse`: `test_cheby3`'s map (no inverse coefficients, `IterInverse` defaults on); transform 600 in-box points forward into `fx, fy`, then `check_agree( "iterative inverse", map, 600, 2, {fx,fy}, 0, 2, out, 13 )`.
- `test_threshold`: 16 points and 15 points, chunk 1.
- `test_in_place`: as `testpolymapblock.c` lines 380-401 with the ChebyMap.

`main` runs them all and prints ` All ChebyMap block tests passed` or the failure count, as `testpolymapblock.c` does.

- [ ] **Step 2: Register and run the test before the override**

Add `ast_add_test(testchebymapblock)` after `testmatrixmapblock` in `ast_tester/CMakeLists.txt`; add `testchebymapblock \` and the `_SOURCES`/`_LDADD` pair in `Makefile.am` after the `testmatrixmapblock` ones; add a `PLAN.md` bullet after `testmatrixmapblock`'s: `- testchebymapblock — a ChebyMap must give the same results however many points it transforms at once, including points outside its box, which take the per-point loop.` Run:
```bash
cmake --build build-warn -j16 2>&1 | grep -E 'warning:.*testchebymapblock' ; env LD_PRELOAD=$PRE_WARN ctest --test-dir build-warn -R testchebymapblock --output-on-failure | tail -3
```
Expected: no warnings; PASS (both paths are the per-point loop until the override exists; this run proves the test itself is sound).

- [ ] **Step 3: Implement the override**

In `chebymap.c`: declare `static void (* parent_polypowersblock)( AstPolyMap *, double **, int, int, const int *, double **, int, int, int, int *, int * );` beside `parent_polypowers`; in `astInitChebyMapVtab_` save `polymap->PolyPowersBlock` into it and install `PolyPowersBlock`; define `PolyPowersBlock` after `PolyPowers` with a full prologue. Body: if `(fwd && !this->scale_f) || (!fwd && !this->scale_i)`, call the parent and return. Otherwise set every `redo[point]` to 0, then for each input: row 1 gets `x = ptr[coord][start+point]*scales[coord] + offsets[coord]` for each point, except that a point whose input is `AST__BAD` or has `!(fabs( x ) <= 1.0)` gets `redo[point] = 1` (its row values are irrelevant but must be written, write `x`); then for `p` from 2 to `mxpow[coord]`, `row_p[point] = 2.0*row_1[point]*row_{p-1}[point] - row_{p-2}[point]` for every point, written as that one expression. Add the history entry.

- [ ] **Step 4: Run the block tests, the suite and the warnings check**

Run:
```bash
cmake --build build-warn -j16 2>&1 | grep -E 'warning:' | grep -E 'polymap|chebymap' | grep -v Wunused-parameter ; echo "warnings checked"
env LD_PRELOAD=$PRE_WARN ctest --test-dir build-warn -j16 | tail -6
cmake --build build-rel -j16 > /dev/null && env LD_PRELOAD=$PRE_REL ctest --test-dir build-rel -R 'polymap|chebymap|cheby|oracle' | tail -3
```
Expected: `testchebymapblock` and `testpolymapblock` pass; `build-warn` fails only the two preload artefacts; `build-rel` `100% tests passed`.

- [ ] **Step 5: Confirm the blocked loop is in use**

Run: `cmake --build build-perf -j16 > /dev/null && env LD_PRELOAD=$PRE_PERF $B_PERF/perf/bench_transform -r 5 -t cheby3_fwd,cheby3_inv --baseline /tmp/cheby-base.csv --markdown 2>/dev/null | grep -E '\| (1024|16384) \|'`
Expected: `cheby3_fwd` at least 2.5x at 16384; `cheby3_inv` above 1.2x. Note the numbers for the fragment.

- [ ] **Step 6: Commit**

```bash
git add src/chebymap.c ast_tester/testchebymapblock.c ast_tester/CMakeLists.txt ast_tester/Makefile.am PLAN.md ast_tester/testpolymapblock.c
git commit -m "chebymap: form the Chebyshev powers of a block, so a ChebyMap uses the blocked loop"
```

---

### Task 5: `astPolySolve` replaces `palDmat` in both inverses

**Files:**
- Modify: `src/polymap.h` (prototype and macro under `astCLASS`; history)
- Modify: `src/polymap.c` (new function near `PolyPowers`; `IterInverse` lines 2665, 2671, 2753, 2837, 2873; history)
- Modify: `src/chebymap.c` (`IterInverse` lines 1910, 1916, 2041, 2201, 2284; history)

**Interfaces:**
- Produces: `int astPolySolve_( int n, double *mat, double *vec, int *status );` and `#define astPolySolve(n,mat,vec) astPolySolve_(n,mat,vec,STATUS_PTR)` (a plain protected function, not a method: no object to check). Returns non-zero when singular. `mat` is `n*n` row-major, `vec` has `n` elements; both are overwritten; on success `vec` holds the solution.

- [ ] **Step 1: Capture the pre-change oracle**

Run (build-dev is at Task 4's state):
```bash
cmake --build build-dev -j16 > /dev/null && env LD_PRELOAD=$PRE_DEV ASAN_OPTIONS=detect_leaks=0 $B_DEV/ast_tester/gen_transform_oracle ast_tester/fixtures /tmp/before_s.oracle /tmp/before_h.oracle /tmp/before_f.oracle > /dev/null 2>&1; ls -l /tmp/before_*.oracle
```
Expected: three files written.

- [ ] **Step 2: Implement `astPolySolve_`**

Declare it in `polymap.h` beside `astPolyPowers_`'s prototype and macro. Define it in `polymap.c` with a full prologue (Type "Protected function"; Description: solves the system by the elimination `palDmat` performs, keeping its pivoting, its two 1e-20 singularity tests and its arithmetic, and omitting the work that builds the inverse matrix, so its solution is bit for bit `palDmat`'s). The algorithm is fixed by that requirement; follow `pal/palDmat.c` lines 91-165 exactly, keeping:

```c
/* for each column k: find imx, the row at or below k with the largest
   fabs( mat[ i*n + k ] ); if that magnitude < 1.0E-20 return 1;
   if imx != k swap rows k and imx of mat and the two elements of vec;
   det *= mat[ k*n + k ]; if( fabs( det ) < 1.0E-20 ) return 1;
   r = 1.0/mat[ k*n + k ];  (palDmat stores r into the pivot slot)
   for j > k:  mat[ k*n + j ] *= r;          (pivot row, columns after k)
   yk = vec[ k ]*r;  vec[ k ] = yk;
   for every i != k:
      for j > k:  mat[ i*n + j ] -= mat[ i*n + k ]*mat[ k*n + j ];
      vec[ i ] -= mat[ i*n + k ]*yk;
   return 0 after the last column. */
```
`det` starts at 1.0 and changes sign on a swap, as in `palDmat`. Columns `j < k` and the pivot column `j == k` are left alone (they only feed the inverse). Do not unroll yet.

- [ ] **Step 3: Call it from both inverses**

In `polymap.c` `IterInverse`: delete `det` and `iw` (declaration, `astMalloc`, `astFree`), and replace `palDmat( ncoord, mat, vec, &det, &sing, iw );` with `sing = astPolySolve( ncoord, mat, vec );`. Same in `chebymap.c` `IterInverse`: `if( !sing ) sing = astPolySolve( ncoord, mat, vec );`. Remove the "work space for palDmat" comments. Add the three history entries.

- [ ] **Step 4: Build, warnings, suite**

Run the Task 4 Step 4 commands. Expected: same results.

- [ ] **Step 5: The bit-for-bit check**

Run:
```bash
cmake --build build-dev -j16 > /dev/null && env LD_PRELOAD=$PRE_DEV ASAN_OPTIONS=detect_leaks=0 $B_DEV/ast_tester/gen_transform_oracle ast_tester/fixtures /tmp/after_s.oracle /tmp/after_h.oracle /tmp/after_f.oracle > /dev/null 2>&1
cmp /tmp/before_s.oracle /tmp/after_s.oracle && cmp /tmp/before_h.oracle /tmp/after_h.oracle && cmp /tmp/before_f.oracle /tmp/after_f.oracle && echo "oracles identical"
```
Expected: `oracles identical`. A difference means the arithmetic departed from `palDmat`; fix the solver, not the expectation.

- [ ] **Step 6: Time it**

Run: `cmake --build build-perf -j16 > /dev/null && env LD_PRELOAD=$PRE_PERF $B_PERF/perf/bench_transform -r 5 -t cheby3_inv,poly2_inv --baseline /tmp/cheby-base.csv --markdown 2>/dev/null | grep -E '\| 16384 \|'`
Expected: both faster than after Task 4. If `poly2_inv` gains under 5 percent, unroll `n == 2` inside `astPolySolve_` with the identical operations in the identical order, rerun Step 5 (must still be identical) and Step 6.

- [ ] **Step 7: Commit**

```bash
git add src/polymap.c src/polymap.h src/chebymap.c
git commit -m "polymap, chebymap: solve the Newton systems without building the inverse matrix"
```

---

### Task 6: Branch-free per-point term loop

**Files:**
- Modify: `src/polymap.c` (`TransformLoopScalar`, the term loop at lines 6411-6462; history)

**Interfaces:**
- Consumes: `astPolyPowers` fills `work[in][1]` for every input with `mxpow[in] > 0` (and ChebyMap for every input).

- [ ] **Step 1: Implement**

After the `astPolyPowers` call, compute `allgood`: 0 if any input with `mxpow[ in_coord ] > 0` has `work[ in_coord ][ 1 ] == AST__BAD`, else 1. If `allgood`, run a term loop with no per-input tests: `term = *outcof; if( term == AST__BAD ) { outval = AST__BAD; } else { for every in_coord: term *= work[ in_coord ][ (*outpow)[ in_coord ] ]; outval += term; }`, still stopping the coefficient loop when `outval` is `AST__BAD`. Otherwise run the existing loop unchanged. Comment why the zero power's exact 1.0 leaves the term unchanged bit for bit, and why a ChebyMap point outside its box takes the existing loop. History entry.

- [ ] **Step 2: Build, warnings, block tests, suite**

Run the Task 4 Step 4 commands. Expected: `testpolymapblock` and `testchebymapblock` pass (their chunk-13 calls go through this loop and must match the untouched blocked loop bit for bit); nothing else changes.

- [ ] **Step 3: Oracle bit check and timing**

Repeat Task 5 Step 5 (regenerate into `/tmp/after2_*.oracle`, `cmp` against `/tmp/before_*.oracle`). Expected: identical. Run `bench_transform -r 5 -t poly5_fwd,cheby3_fwd --baseline /tmp/cheby-base.csv --markdown` and read the `N=1`, `N=4` and `N=8` rows: equal or faster, never slower than 0.95x.

- [ ] **Step 4: Commit**

```bash
git add src/polymap.c
git commit -m "polymap: skip the per-input tests for a point whose powers are all good"
```

---

### Task 7: Close the issue, write the fragment, cross-reference

**Files:**
- Delete: `docs/issues/2026-12-02-chebymap-per-point-evaluation.md`
- Create: `newsfragments/+chebymap-speed-up.performance`
- Modify: `newsfragments/121.performance` (drop the final sentence `A ChebyMap still evaluates one point at a time.`)
- Modify: `docs/superpowers/specs/2026-12-02-polymap-speed-up-design.md` (line 291, the follow-ups bullet: point at the 2026-12-09 design note)

- [ ] **Step 1: Delete the resolved issue note in its own commit**

```bash
git rm docs/issues/2026-12-02-chebymap-per-point-evaluation.md
git commit -m "docs/issues: ChebyMap now evaluates in blocks and the per-point loop is branch-free"
```

- [ ] **Step 2: Write the fragment and the cross-reference**

The fragment, one paragraph in the style of `121.performance`: a ChebyMap now transforms sixteen or more points in blocks like a PolyMap, with results unchanged bit for bit, giving the measured forward and iterative-inverse speed-ups at large point counts (Task 4 Step 5 numbers); both iterative inverses solve their Newton systems without building the matrix inverse, with results unchanged bit for bit; the per-point loop used for small batches skips its per-input tests when no input is bad; `bench_transform` times the ChebyMap inverse. Edit `121.performance` and the 2026-12-02 design note as listed.

- [ ] **Step 3: Final whole-branch verification**

Run:
```bash
cmake --build build-warn -j16 2>&1 | grep -c 'warning:' ; env LD_PRELOAD=$PRE_WARN ctest --test-dir build-warn -j16 | tail -6 ; ctest --test-dir build-warn -R '^ast_test$|bench_transform_smoke' | tail -2
cmake --build build-rel -j16 > /dev/null && env LD_PRELOAD=$PRE_REL ctest --test-dir build-rel -j16 | tail -4
git log --oneline polymap-speed-up..HEAD
```
Expected: warning count equal to the count before Task 3 (record it in Task 3 Step 6); only the two preload artefacts fail under the preload and both pass bare; `build-rel` all pass except `ast_test` if its preload artefact appears there too; nine commits on the branch.

- [ ] **Step 4: Commit**

```bash
git add newsfragments/+chebymap-speed-up.performance newsfragments/121.performance docs/superpowers/specs/2026-12-02-polymap-speed-up-design.md
git commit -m "newsfragments: the ChebyMap speed-up"
```
