# Grid Geometry Test Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** A ctest that judges every drawn grid line against the Mapping, over every projection AST supports, plus the `Crv` fix that makes it pass.

**Architecture:** A new C test program `testgridgeom` records the polylines `astGrid` draws through an `astGrfSet` `Line` function and checks them against the Plot's Mapping (segment residual, line coverage, missing lines). A table `fixtures/plot/geometry.txt` drives one ctest per row; a generator writes the sweep headers. `Crv` in `src/plot.c` gains a midpoint validation of the chords it accepts, which fixes the hops the sweep found.

**Tech Stack:** C99 against the public `ast.h` API; CMake/ctest; autotools TAP script; the existing `grf_log` module for unregistered graphics functions.

**Spec:** `docs/superpowers/specs/2026-11-28-grid-geometry-test-design.md`

## Global Constraints

- Branch `u/timj/grid-geometry` off `grid-gap-hops`; never push.
- C99, public API only (`ast.h`); British spelling everywhere; `src/plot.c` edits get a prologue history entry dated 28-NOV-2026 with initials `TIMJ`.
- Developer build: `cmake -B build-review -DCMAKE_BUILD_TYPE=Debug -DAST_ENABLE_WARNINGS=ON -DAST_ENABLE_SANITIZERS=ON -DAST_C_STANDARD=11`. No new warnings from new or changed files; ASan/UBSan clean.
- In this environment the conda `libast_pal`/`libast_cminpack` shadow the build; run tests as
  `B=$PWD/build-review; env LD_PRELOAD=$(gcc -print-file-name=libasan.so):$B/libast_pal.so.9:$B/libast_cminpack.so.9 ctest --test-dir $B ...`. Never `export` that preload (it kills the shell's helpers). `ast_test` fails for this reason and is ignored.
- Autotools link lines for C tests start with `$(AST_PLUGIN_KEEP)`.
- Commit messages end with the two attribution lines given in the session reminder. Fixup commits use `git commit --fixup`.
- Gate constant `KRES = 0.75` Tol; coverage `KCOV = 2`, run `KRUN = 3`, `NSUB = 8`, `NCOV = 3000`, tiny-segment limit `0.25` tolg, round-trip limit `0.25` tolg, `linemin = max( 5 tolg, 2.5 * 0.015 * max(w,h) )`.
- Levels: `gate` (A and B fail), `residual` (A fails, B reports), `report` (nothing fails). Exit 0 pass, 1 fail at level, 2 setup failure.

## Review Focus

1. A header the FitsChan cannot turn into a FrameSet (missing CTYPE, bad PV) must exit 2 with a message, never 0 or 1. Test in Task 5.
2. An AST error raised by `astSet` or `astGrid` (an unknown attribute in `ATTR`) must exit 2, not report a pass with zero segments. Test in Task 5.
3. A `LEVEL` word outside the three allowed must be a usage error (exit 2). Test in Task 5.
4. A plot whose current Frame has two axes but is not a SkyFrame (`specflux`, `timeplot`) must run check A and, with `Grid` off, skip B without touching latitude ranges. Covered by the mirrored rows in Task 7; the assertion is that those rows pass.
5. The `Crv` change must not alter any Plot3D log fixture or the Moc outline segment counts. Test in Task 3.

---

### Task 1: Branch and design documents

**Files:**
- Create: branch `u/timj/grid-geometry`
- Commit: `docs/superpowers/specs/2026-11-28-grid-geometry-test-design.md`, `docs/superpowers/plans/2026-11-28-grid-geometry-test.md`

- [ ] **Step 1: Create the branch from the fix branch**

Run: `git checkout -b u/timj/grid-geometry grid-gap-hops`
Expected: `Switched to a new branch`; `git log --oneline -1` shows `Regenerate the HPX and TSC grid references`.

- [ ] **Step 2: Commit the design and this plan**

```bash
git add docs/superpowers/specs/2026-11-28-grid-geometry-test-design.md docs/superpowers/plans/2026-11-28-grid-geometry-test.md
git commit -m "Design and plan for the grid geometry test"
```

---

### Task 2: A failing test for the hops the #114 fix leaves

**Files:**
- Modify: `ast_tester/testgridgap.c`

**Interfaces:**
- Produces: `testgridgap` now draws two FrameSets (equatorial and oblique HPX), each in Galactic and FK5, with the same midpoint-on-sky assertion.

- [ ] **Step 1: Add the oblique header and loop over both**

Turn the single `cards[]` array into two: the existing one and a copy with `CRVAL1  = 120.0`, `CRVAL2  = 45.0`. Wrap the existing body in a loop over the two card sets; the failure message gains the word `equatorial` or `oblique`. Update the prologue Description to say both reference points are drawn and why (the oblique one moves the facet gaps so FK5 meridians cross them at hop lengths that match the local sampling).

- [ ] **Step 2: Build and run it; it must fail on the oblique plots**

Run: `cmake --build build-review --target testgridgap -j16 && cd build-review/ast_tester && env LD_PRELOAD=... ./testgridgap`
Expected: `testgridgap: N of the M lines in the oblique FK5 grid cross a gap in the sky` (and likely the oblique Galactic one), exit 1. The equatorial plots still pass.

- [ ] **Step 3: Commit the failing test**

```bash
git add ast_tester/testgridgap.c
git commit -m "testgridgap: draw an oblique HPX grid as well"
```

---

### Task 3: `Crv` validates the chords it accepts

**Files:**
- Modify: `src/plot.c` (prologue history near line 775; `Crv` locals near line 7776; after the segment-acceptance loop ending at the line `Point to the next segment.` and before `Do not allow isolated segments to be OK`, around line 8059)
- Test: `ast_tester/testgridgap.c` (Task 2), `plot3dlog_*` ctests, `/tmp/mocprobe` segment counts

**Interfaces:**
- Produces: `static double CrvChordDist2( double xa, double ya, double xb, double yb, double px, double py )` in `src/plot.c`: squared distance in graphics coordinates from `(px,py)` to the chord from `(xa,ya)` to `(xb,yb)`, clamped to the chord's ends.

- [ ] **Step 1: Record the Moc baseline**

Run: `cd /tmp/mocprobe && ./run_moc.sh` (built against `build-review` in the #115 review; rebuild the probe if the binary is gone, see `build-review/tolcheck/` for the link line pattern).
Expected: four lines of `Moc order ... segments`; keep the output.

- [ ] **Step 2: Add the helper and the check**

Declare `CrvChordDist2` in the static prototypes block (near `static void CrvLine(`) and define it before `Crv`.
In `Crv`, add locals `double midd[ CRV_NSEG ], midx[ CRV_NSEG ], midy[ CRV_NSEG ]; int midi[ CRV_NSEG ]; int nmid, j;`.
After the acceptance loop, before the isolated-segment pass, insert the check:

```c
/* The tests above accept a segment on the evidence of its neighbours
   alone, so a chord across a gap in the mapping that happens to match
   them in length and direction is accepted too. Check every accepted
   segment long enough for such a chord to be out by more than the
   tolerance: map the curve at the segment's parameter midpoint and
   require that point to lie within the tolerance of the chord. */
   nmid = 0;
   for( i = 0; i < CRV_NSEG; i++ ) {
      if( seg_ok[ i ] && dl2[ i ] > 4.0*Crv_limit ) {
         midi[ nmid ] = i;
         midd[ nmid++ ] = 0.5*( d[ i ] + d[ i + 1 ] );
      }
   }
   if( nmid > 0 ) {
      Crv_map( nmid, midd, midx, midy, method, class, status GLOBALS_NAME );
      for( j = 0; j < nmid && astOK; j++ ) {
         i = midi[ j ];
         if( midx[ j ] == AST__BAD || midy[ j ] == AST__BAD ||
             CrvChordDist2( x[ i ], y[ i ], x[ i + 1 ], y[ i + 1 ],
                            midx[ j ], midy[ j ] ) > Crv_limit ) {
            seg_ok[ i ] = 0;
            if( i > 0 ) seg_ok[ i - 1 ] = 0;
         }
      }
   }
```

Add the prologue history entry: `Crv: check each accepted segment longer than twice the tolerance by mapping the curve at its midpoint, so that a chord across a gap or hole in the projection that matches its neighbours in length and direction is no longer drawn straight.`

- [ ] **Step 3: Rebuild and run the failing test**

Run: `cmake --build build-review -j16 2>&1 | grep -E 'plot.c.*warning|error'` then the Task 2 command.
Expected: no warnings from the new lines; ` All grid gap tests passed`, exit 0.

- [ ] **Step 4: Check nothing else moved**

Run: `env LD_PRELOAD=... ctest --test-dir build-review -R 'plot3dlog_|^grid_|testgridgap|testplot' -j16`
Expected: `100% tests passed`.
Run: `cd /tmp/mocprobe && ./run_moc.sh`
Expected: identical segment counts to Step 1.
If a `plot3dlog_*` log differs, inspect the diff ctest prints: a chord split where a hop was removed is legitimate and the fixture is regenerated from the new output with a note in the commit message; any other change is a bug in Step 2.

- [ ] **Step 5: Commit**

```bash
git add src/plot.c
git commit -m "Crv: check accepted chords against the curve at their midpoint"
```

---

### Task 4: Sweep headers, generator and table

**Files:**
- Create: `ast_tester/gen_proj_heads.c`, `ast_tester/fixtures/plot/proj/*.head` (61 files), `ast_tester/fixtures/plot/geometry.txt`
- Modify: `ast_tester/fixtures/DIST_MANIFEST`, `ast_tester/CMakeLists.txt` (generator target next to `gen_keymap_mapsz`, line 625)

**Interfaces:**
- Produces: `gen_proj_heads DIR` writes `DIR/<code>.head` and `DIR/<code>-oblique.head` for every projection in its table and prints the sweep rows of `geometry.txt` to stdout.
- Produces: `fixtures/plot/geometry.txt` with fields `name | head | attr | fattr | box | level`.

- [ ] **Step 1: Write the generator**

`int main( int argc, char **argv )`; `argv[1]` is the output directory (default `.`).
A static table with one entry per code: `code`, `naxis1`, `naxis2`, `cdelt`, up to eight `PV2_m`/`PV1_m` card strings, and an `oblique_only` flag. Values from the spec table; ZPN uses `PV2_1 = 1.0`, `PV2_3 = -0.05`; TPN uses `PV1_1 = 1.0`, `PV2_1 = 1.0`, `PV1_7 = 1.0E-6`, `PV2_10 = 1.0E-6`; NCP is `oblique_only`.
Each header has exactly these cards in this order: `NAXIS   = 2`, `NAXIS1`, `NAXIS2`, `CTYPE1  = 'GLON-<code>'`, `CTYPE2  = 'GLAT-<code>'`, `CRVAL1`, `CRVAL2` (`0.0, 0.0` or `120.0, 45.0`), `CRPIX1  = naxis1/2 + 0.5`, `CRPIX2`, `CDELT1  = -cdelt`, `CDELT2  = cdelt`, then the PV cards. Numeric values printed with `%g`.
For each header print two rows to stdout:
`<code>[-oblique]-galactic | plot/proj/<code>[-oblique].head | Grid=1,System=Galactic |  |  | residual` and the FK5 twin.
Prologue in the house style saying what it writes and that the outputs are committed.

- [ ] **Step 2: Build it and generate**

Add to `ast_tester/CMakeLists.txt` after `gen_keymap_mapsz`: the same four lines for `gen_proj_heads`.
Run: `cmake --build build-review --target gen_proj_heads -j16 && cd build-review/ast_tester && env LD_PRELOAD=... ./gen_proj_heads $PWD/../../ast_tester/fixtures/plot/proj > /tmp/sweep_rows.txt && ls ../../ast_tester/fixtures/plot/proj | wc -l`
Expected: `61`; `/tmp/sweep_rows.txt` has 122 lines.

- [ ] **Step 3: Write `geometry.txt`**

Header comment: the field list, the three levels and what each fails, that the first block mirrors `cases.txt` and must be kept in step with it, that the second block is generated by `gen_proj_heads`.
Block 1: the twenty `cases.txt` rows (`name | head | attr | fattr | box`) copied verbatim with level `gate`.
Block 2: the 122 generated rows.

- [ ] **Step 4: Manifest**

Add `plot/geometry.txt` and `plot/proj/*.head` after `plot/expected/*.svg` in `DIST_MANIFEST`.
Run: `cmake -B build-review` (reconfigure)
Expected: no `FATAL_ERROR`; the staging target copies the new files (`ls build-review/ast_tester/fixtures/plot/proj | wc -l` gives 61).

- [ ] **Step 5: Commit**

```bash
git add ast_tester/gen_proj_heads.c ast_tester/fixtures/plot/proj ast_tester/fixtures/plot/geometry.txt ast_tester/fixtures/DIST_MANIFEST ast_tester/CMakeLists.txt
git commit -m "Add a projection sweep for the grid geometry test"
```

---

### Task 5: `testgridgeom`, check A

**Files:**
- Create: `ast_tester/testgridgeom.c`
- Modify: `ast_tester/CMakeLists.txt` (executable only; tests come in Task 7)

**Interfaces:**
- Produces: `testgridgeom NAME HEAD ATTR FATTR LEVEL [XLO YLO XHI YHI]`, exit codes 0/1/2, summary line format below.
- Internal structure (so Task 6 can extend it): a `Record` of polylines (`double *x, *y; int nv; int *start; int npoly;`) filled by `static int RecordLine( AstKeyMap *, int, const float *, const float * )`; `static int SetupPlot( ... )` reproducing `testgrid.c` lines 150-178; `static int CheckResidual( AstPlot *plot, AstFrame *frm, Record *rec, Classify *cls, double tolg, Stats *st )` filling per-segment `axis` (0, 1, or -1), `value`, `residual`; `static void PrintSummary( const char *name, const Stats *st )`.

- [ ] **Step 1: Write the program with check A only**

Prologue in the house style (Name, Purpose, Description with the check A rules from the spec, the constants with their rationale, the exit codes). Document only what this task implements; Task 6 extends the prologue when it adds check B and the environment variables.
Setup exactly as the spec's "The program" section; `astSet( plot, "Grf=1,Border=0" )` after the row's `ATTR`; `astGrfSet( plot, "Line", (AstGrfFun) RecordLine )`.
Check A exactly as the spec's six numbered rules, including the jump rule (sub-chord > 5× median and > 0.25 tolg: measure to its ends), bad samples splitting the sampled curve, the round-trip test, the midpoint used only to choose the endpoint, the ambiguity rule (chosen axis changes by more than a tenth of the other: `axis = -1` but residual kept).
Summary line: `NAME tol=T seg=N class=N tiny=N unmapped=N singular=N ambig=N maxres=R.RRtol flagged=N | ...` with the check B fields appended by Task 6.
Detail lines (at most 12): `  NAME seg (x0,y0)-(x1,y1) len=L.LL tol: residual R.RR tol (axis N = <astFormat value>)`.
Argument validation: fewer than 5 arguments, or a `LEVEL` not in {`gate`,`residual`,`report`}, prints usage to stderr and exits 2; an unreadable header, no FrameSet, or `!astOK` after `astGrid` prints a message and exits 2.

- [ ] **Step 2: Build it**

Add `add_executable(testgridgeom testgridgeom.c)` with `target_include_directories(... ${TEST_INCLUDES})`, `target_link_libraries(testgridgeom PRIVATE ast $<LINK_LIBRARY:WHOLE_ARCHIVE,ast_err-static> $<LINK_LIBRARY:WHOLE_ARCHIVE,ast_grf_log-static> $<LINK_LIBRARY:WHOLE_ARCHIVE,ast_grf3d-static> m)`, `target_compile_definitions(... HAVE_CONFIG_H)`, `ast_apply_dev_options(testgridgeom)`, `add_dependencies(testgridgeom ast_stage_fixtures)`.
Run: `cmake --build build-review --target testgridgeom -j16 2>&1 | grep -E 'warning|error'`
Expected: nothing.

- [ ] **Step 3: Run the three Review Focus cases and one real row**

From `build-review/ast_tester` with the preload:
`./testgridgeom hpx fixtures/wcsconv/inputs/hpx.head "border=1" " " gate 0.5 0.5 300.5 200.5` → summary line with `flagged=0`, exit 0.
`./testgridgeom hpx fixtures/wcsconv/inputs/hpx.head "Nonsense=1" " " gate` → message on stderr, exit 2.
`./testgridgeom hpx fixtures/wcsconv/inputs/hpx.head " " " " loud` → usage, exit 2.
`./testgridgeom nofile /nonexistent.head " " " " gate` → message, exit 2.

- [ ] **Step 4: Prove the gate against master's `Crv`**

Run: `git show master:src/plot.c > /tmp/plot_master.c && cp /tmp/plot_master.c src/plot.c && cmake --build build-review --target ast -j16`, then the `hpx` and `tsc` commands (tsc: `fixtures/wcsconv/inputs/tsc.head "border=1" " " gate 1 1 1600 1600`).
Expected: `hpx` flagged=1 with residual about 2.3 tol, `tsc` flagged=2 with residual about 1.0 tol, exit 1 for both.
Then: `git checkout -- src/plot.c && cmake --build build-review --target ast -j16` and rerun both → exit 0.

- [ ] **Step 5: Commit**

```bash
git add ast_tester/testgridgeom.c ast_tester/CMakeLists.txt
git commit -m "testgridgeom: check every drawn grid segment against its curve"
```

---

### Task 6: `testgridgeom`, check B and levels

**Files:**
- Modify: `ast_tester/testgridgeom.c`

**Interfaces:**
- Produces: `static int CheckCoverage( AstPlot *plot, AstFrame *frm, Record *rec, Classify *cls, double tolg, double linemin, Stats *st )`; summary line gains `| grid=G lines=A/B gaps=N worst=R.Rtol missing=N`; environment variables `GRIDGEOM_DEBUG` and `GRIDGEOM_DROP`.

- [ ] **Step 1: Implement check B exactly as the spec**

Propagation of classification along polylines; clustering per axis (split at span/1000, median representative, wrap merge through `astAxDistance`); support by own segments per polyline; line test with `linemin` and the gap-multiple rule (`Gap(axis)` read after `astGrid`, skipped when `LogTicks(axis)`); ranges from a 61 × 61 grid with sky clamps and no extension; `NCOV` samples per line; exclusions for jumps (step > 5× median) and for boundaries (two perturbations: `1e-6` axis units, and one scaled to move about `2 tolg`: `eps2 = 2*tolg * (axis step between samples) / (median graphics step)`), either side bad or far apart; coverage by own segments through a bucket grid with cell `max( 2 tolg, w/400 )`; runs; the missing-line rule between the lowest and highest line (not for a longitude axis spanning more than half a turn).
`GRIDGEOM_DEBUG`: print clusters per axis and the first six uncovered samples of the first reported line. `GRIDGEOM_DROP`: remove the longest polyline from the record before checking and print which.
Levels decide the exit status.

- [ ] **Step 2: Run the mirrored rows and the self-test**

From `build-review/ast_tester` with the preload, loop over the twenty `cases.txt` rows (a shell loop like `test_grid.tap`'s, or the one in `build-review/tolcheck/run_cases.sh` adapted to the new argument order and `gate`).
Expected: every row `gaps=0 missing=0 flagged=0`, exit 0.
Run with `GRIDGEOM_DROP=1` for `car3`, `hpx`, `tsc`, `zpx`.
Expected: `car3` and `zpx` report a missing line; `hpx` and `tsc` report a gap; exit 1.

- [ ] **Step 3: Commit**

```bash
git add ast_tester/testgridgeom.c
git commit -m "testgridgeom: check that every grid line is drawn where it is visible"
```

---

### Task 7: CMake tests from the table

**Files:**
- Modify: `ast_tester/CMakeLists.txt` (after `add_grid_test`'s loop, near line 1018)

**Interfaces:**
- Produces: ctests `gridgeom_<name>` for every row of `fixtures/plot/geometry.txt`.

- [ ] **Step 1: Add `add_gridgeom_test` and the loop**

`function(add_gridgeom_test)` with `cmake_parse_arguments(P "" "NAME;HEAD;ATTR;FATTR;BOX;LEVEL" "" ${ARGN})`; `ast_require_fixture("plot/geometry.txt" "${P_HEAD}")`; empty `ATTR`/`FATTR` become `" "`; `BOX` split on spaces into a list; `add_test(NAME gridgeom_${P_NAME} COMMAND testgridgeom ${P_NAME} fixtures/${P_HEAD} "${P_ATTR}" "${P_FATTR}" ${P_LEVEL} ${_box_list} WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})`; `ASAN_OPTIONS=detect_leaks=0` under sanitizers.
Loop: `ast_read_test_data("${AST_FIXTURE_SOURCE_ROOT}/plot/geometry.txt" _gridgeom_tests 6)` and a `foreach` that splits each record on `|` into the six arguments, as the `grid_` loop does.

- [ ] **Step 2: Configure and run them all**

Run: `cmake -B build-review && cmake --build build-review -j16 && env LD_PRELOAD=... ctest --test-dir build-review -R '^gridgeom_' -j16 --output-on-failure`
Expected: 142 tests, `100% tests passed`. If a sweep row fails check A, that is a library defect: stop and report it rather than lowering its level.

- [ ] **Step 3: Commit**

```bash
git add ast_tester/CMakeLists.txt
git commit -m "ctest: one grid geometry test per row of geometry.txt"
```

---

### Task 8: Autotools wiring

**Files:**
- Create: `ast_tester/test_gridgeom.tap`
- Modify: `ast_tester/Makefile.am` (after the `testgridgap` block, line 681-690; `EXTRA_DIST` at line 505)

- [ ] **Step 1: Write the TAP script**

Copy `test_grid.tap`'s structure: plan count from the non-comment lines of `fixtures/plot/geometry.txt`; `read -r name head attr fattr box level rest`; run `./testgridgeom "$name" "${fixtures}/${head}" "$attr" "$fattr" "$level" $box > "gridgeom_${name}.log" 2>&1 < /dev/null`; `ok`/`not ok $idx - $name`; on failure echo the log as `# ` comments. Executable bit set.

- [ ] **Step 2: Makefile.am**

```makefile
# testgridgeom checks the geometry of every grid line against the Mapping;
# gen_proj_heads writes the committed sweep headers under fixtures/plot/proj.
check_PROGRAMS += testgridgeom gen_proj_heads
TESTS += test_gridgeom.tap
testgridgeom_SOURCES = testgridgeom.c
testgridgeom_LDADD = $(AST_PLUGIN_KEEP) @LIBPAL@ @LIBCMINPACK@ \
    $(top_builddir)/libast.la \
    $(top_builddir)/libast_grf_log.la \
    $(top_builddir)/libast_grf3d.la \
    $(top_builddir)/libast_err.la \
    -lm
gen_proj_heads_SOURCES = gen_proj_heads.c
gen_proj_heads_LDADD   = $(CTEST_LDADD)
```

Add `test_gridgeom.tap` to `EXTRA_DIST`.

- [ ] **Step 3: Run the script against the CMake build**

Run: `cd build-review/ast_tester && env LD_PRELOAD=... srcdir=$PWD/../../ast_tester sh ../../ast_tester/test_gridgeom.tap | tail -5`
Expected: `1..142` at the top, 142 `ok` lines, no `not ok`.

- [ ] **Step 4: Commit**

```bash
git add ast_tester/test_gridgeom.tap ast_tester/Makefile.am
git commit -m "autotools: run the grid geometry tests under make check"
```

---

### Task 9: FMA build and promotion of sweep rows

**Files:**
- Modify: `ast_tester/fixtures/plot/geometry.txt`

- [ ] **Step 1: Run the table on the FMA build**

Run: `cmake --build build-fma -j16 && env LD_PRELOAD=$PWD/build-fma/libast_pal.so.9:$PWD/build-fma/libast_cminpack.so.9 ctest --test-dir build-fma -R '^gridgeom_' -j16 --output-on-failure` (no libasan in this preload: that build has no sanitizers).
Expected: `100% tests passed`. Collect the summary lines (`ctest ... -V | grep ' tol='`) and compare `gaps` and `missing` with the `build-review` run.

- [ ] **Step 2: Promote**

Every sweep row whose check B output is clean (`gaps=0 missing=0`) on both builds moves from `residual` to `gate`. Rows that are not clean stay at `residual` with a comment naming the reason (limb line, face edge, the COP 70° parallel pending Task 10).

- [ ] **Step 3: Rerun and commit**

Run: the Task 7 Step 2 ctest command.
Expected: `100% tests passed`.

```bash
git add ast_tester/fixtures/plot/geometry.txt
git commit -m "geometry.txt: gate the sweep rows that are clean on both arithmetic models"
```

---

### Task 10: The COP oblique 70° parallel

**Files:**
- Possibly modify: `src/plot.c`; `ast_tester/fixtures/plot/geometry.txt`

- [ ] **Step 1: Reproduce**

Run: `./testgridgeom cop-oblique-galactic fixtures/plot/proj/cop-oblique.head "Grid=1,System=Galactic" " " gate` with `GRIDGEOM_DEBUG=1`.
Expected: the missing-line report for `axis2=70` with lines at 60 and 80 present.

- [ ] **Step 2: Find why**

Draw the parallel alone with `astGridLine( plot, 2, start, length )` from a small probe (pattern: `build-review/tolcheck/`), log the `Line` calls, and read `DrawGrid`/`GridLine`/`Crv` in `src/plot.c` for the reason nothing is drawn: a start position in the conic cut, the bounding-box subdivision rule, or the range the Plot chose.

- [ ] **Step 3: Decide by the spec's rule**

A contained defect in `plot.c`: fix it with a history entry and a line in the `bugfix` news fragment, promote the row. Otherwise write the finding as a GitHub issue draft in the commit message body, keep the row at `residual` with a comment, and stop.

- [ ] **Step 4: Commit whatever was changed**

---

### Task 11: Documentation, news and final verification

**Files:**
- Modify: `PLAN.md` (after the `testgridgap` entry, line 211), `ast_tester/README` (after the `plot/expected/` bullet, line 21)
- Create: `newsfragments/+gridgeom.build`, `newsfragments/+crv-midpoint.bugfix` (rename to `<PR>.build`/`<PR>.bugfix` once the PR number exists)

- [ ] **Step 1: PLAN.md**

Two entries in the style of `testgridgap`'s: `testgridgeom` (what the two checks assert, what the sweep covers, the gate threshold and why, the levels) and `gen_proj_heads` (writes the committed headers under `fixtures/plot/proj`).

- [ ] **Step 2: README**

A bullet: `plot/geometry.txt` lists the rows of the geometry test and their levels; `plot/proj/` holds the generated headers, regenerated with `gen_proj_heads`.

- [ ] **Step 3: News fragments**

`+crv-midpoint.bugfix`: one paragraph: a grid line is no longer drawn straight across a gap or hole in the projection that is about as wide as the surrounding segments; astGrid, astGridLine and astCurve checked such a chord only against its neighbours.
`+gridgeom.build`: one paragraph: the test suite now checks the geometry of every grid line against the Mapping on every projection AST supports, independently of platform, and fails when a line leaves its curve by more than 0.75 of the Tol attribute.

- [ ] **Step 4: Full verification**

Run: `cmake --build build-review -j16 2>&1 | grep -cE 'warning:'` and compare with a build of `grid-gap-hops` (1622 in the #115 review build).
Expected: equal.
Run: the full ctest with the preload.
Expected: all pass except `ast_test` (environment).
Run: `uvx towncrier build --draft --version "$(cat version.number)" | head -40`
Expected: both fragments rendered under their sections.

- [ ] **Step 5: Commit**

```bash
git add PLAN.md ast_tester/README newsfragments/+gridgeom.build newsfragments/+crv-midpoint.bugfix
git commit -m "Document the grid geometry test and the Crv chord check"
```
