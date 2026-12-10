# Compiler Warnings Gate Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Zero C compiler warnings under the `AST_ENABLE_WARNINGS` profile with gcc and clang, every warning annotated on the pull request, and two pinned CI jobs that fail on any warning.

**Architecture:** Madison Bray's six unmerged PR 102 commits come first, unchanged.
The profile is trimmed in two places where zero is not sensible, then the remaining warnings are fixed class by class, each class one commit with its prologue history lines.
CI builds every job with the profile and no `-Werror`, a GitHub problem matcher turns the build log into annotations, and a counting step fails the two gate jobs when the log holds a C warning.

**Tech Stack:** C99 source built as C11, CMake 3.24+, GitHub Actions, gcc 14 and clang 22 locally, gcc 15 and Apple clang 21 in CI, conda-forge for a gcc 15 environment.

**Spec:** `docs/superpowers/specs/2026-12-10-warnings-gate-design.md`

## Global Constraints

- Branch `u/timj/compiler-warnings`; nothing is pushed.
- Never `--fixup` or squash onto any of Madison's six commits; corrections go in a new commit.
- British spelling in comments, prologues, commit messages, fragments and documents.
- Every `src/*.c` file touched gets a prologue history entry under a `10-DEC-2026 (TIMJ):` header (use the day of the commit); several fixes in one file on one day are separate indented lines under one header.
- Every commit message ends with the two attribution lines `Generated with AI` and `Co-Authored-By: SLAC AI`, separated from the body by a blank line.
- Only two `-Wno-` additions to the profile: `-Wno-unused-parameter` globally and `-Wno-missing-prototypes` per file on the F77 glue, `src/grf3d_pgplot.c` and the `star_compat` stubs.
- Pragmas: the rule for `-Wformat-nonliteral` at constructed-format sites; a last resort elsewhere, each commented and listed in the PR description.
- A warning that reveals a defect is fixed as a defect: regression test, `bugfix` news fragment.
- C11 for every build (`-DAST_C_STANDARD=11`); the local Fortran executables do not link on this machine (conda gfortran sysroot), so build with `-- -k` and judge by the C compiler output.
- Local `ctest` needs the preload below; `ast_test` fails under it and passes bare.

### Shared recipes

Configure (every one adds `-DAST_ENABLE_WARNINGS=ON -DAST_C_STANDARD=11 -DAST_BUILD_FORTRAN=ON`):

```bash
cmake -B build-wg-rel   -DCMAKE_BUILD_TYPE=Release -DAST_ENABLE_WARNINGS=ON -DAST_C_STANDARD=11 -DAST_BUILD_FORTRAN=ON
cmake -B build-wg-dbg   -DCMAKE_BUILD_TYPE=Debug -DAST_ENABLE_SANITIZERS=ON -DAST_ENABLE_WARNINGS=ON -DAST_C_STANDARD=11 -DAST_BUILD_FORTRAN=ON
cmake -B build-wg-nopth -DCMAKE_BUILD_TYPE=Release -DAST_WITH_PTHREADS=OFF -DAST_ENABLE_WARNINGS=ON -DAST_C_STANDARD=11 -DAST_BUILD_FORTRAN=ON
CC=clang cmake -B build-wg-clang -DCMAKE_BUILD_TYPE=Release -DAST_ENABLE_WARNINGS=ON -DAST_C_STANDARD=11 -DAST_BUILD_FORTRAN=ON
```

Build with a log (`X` is `rel`, `dbg`, `nopth` or `clang`):

```bash
cmake --build build-wg-X --parallel 16 -- -k 2>&1 | tee /tmp/wg-X.log
```

An incremental build only recompiles the files that changed, so its log holds only their warnings.
Every task's final zero check therefore comes from a `--clean-first` build of each tree it counts; incremental builds are for iterating.

Inventory of distinct warnings from a log, and per class:

```bash
inv() { grep ': warning:' "$1" | sed -E "s#^$PWD/##" | awk -F: '{print $1":"$2":"$NF}' | sort -u; }
inv /tmp/wg-rel.log | wc -l
inv /tmp/wg-rel.log | grep -- '-Wsign-compare'
```

Run the tests:

```bash
B=$PWD/build-wg-dbg
PRE=$(gcc -print-file-name=libasan.so):$B/libast_pal.so.9:$B/libast_cminpack.so.9
env LD_PRELOAD=$PRE ctest --test-dir $B -j16 --output-on-failure   # everything but ast_test
ctest --test-dir $B -R '^ast_test$' --output-on-failure           # ast_test bare
```

For `build-wg-rel` drop the `libasan.so` element of `PRE`.

Prologue history entry, appended after the last dated entry of the file's history block:

```
*     10-DEC-2026 (TIMJ):
*        Fix -Wsign-compare warnings: compare string lengths as size_t.
```

## Review Focus

1. A compile error in the tee'd build step must still fail the CI job, since `tee` would otherwise mask the compiler's exit status. Pinned in Task 12.
2. The problem matcher and the gate grep must ignore CMake's own `CMake Warning` lines, gfortran's two-line diagnostics and compiler `note:` lines, or the gate fails on text that is not a C warning. Pinned in Task 12.
3. A `-Wsign-compare` cast where the signed side can legitimately be negative (a `-1` sentinel, an `snprintf` failure) must not flip the comparison. Pinned in Task 6.
4. A `-Wmaybe-uninitialized` initialiser must not turn an "unset" path into a valid-looking value; it uses the sentinel the code already tests (`AST__BAD`, `NULL`, `-1`). Pinned in Task 10.
5. A caller of `astUnitAnalyser` that passes nine powers compiles unchanged and still overflows; the header bound, the prologue and the fragment say ten. Pinned in Task 9.

---

### Task 1: Bring in Madison's commits and record the baseline

**Files:**
- Modify: none by hand; six cherry-picks

**Interfaces:**
- Produces: the branch state every later task builds on, and `/tmp/wg-baseline-rel.txt`, `/tmp/wg-baseline-dbg.txt`, `/tmp/wg-baseline-clang.txt` as the before-counts

- [ ] **Step 1: Cherry-pick the six commits in order from the local ref `pr102/warnings`**

```bash
git cherry-pick 65552983 4c0d035b 9a6dbefb 99f08ed2 59806f3f b5d3ea49
```

Expected: six new commits, no conflicts, each still authored by `E. Madison Bray`.
If a conflict appears, resolve it by reading both sides; do not amend the commit's content beyond the resolution.

- [ ] **Step 2: Verify authorship and order**

Run: `git log --format='%h %an %s' -8`
Expected: the six subjects from PR 102 above the design commit, author `E. Madison Bray` on each.

- [ ] **Step 3: Configure and build the three baseline inventories**

Run the `rel`, `dbg` and `clang` configure and build recipes, then:

```bash
inv /tmp/wg-rel.log   > /tmp/wg-baseline-rel.txt;   wc -l /tmp/wg-baseline-rel.txt
inv /tmp/wg-dbg.log   > /tmp/wg-baseline-dbg.txt;   wc -l /tmp/wg-baseline-dbg.txt
inv /tmp/wg-clang.log > /tmp/wg-baseline-clang.txt; wc -l /tmp/wg-baseline-clang.txt
```

Expected: about 1270 for gcc Release and Debug, and more than 605 for clang now that Fortran is on.

- [ ] **Step 4: Check the Fortran test flag change behaves**

Run: `grep -c -- ' -w ' build-wg-rel/ast_tester/CMakeFiles/testcmpmap_f.dir/flags.make`
Expected: `0`, because `AST_ENABLE_WARNINGS` is on and Madison's commit only adds `-w` when it is off.

---

### Task 2: Trim the profile, add `AST_WARNINGS_AS_ERRORS`, system includes, stubs under the profile

**Files:**
- Modify: `CMakeLists.txt:142-166` (profile), `CMakeLists.txt:116-120` (options), `CMakeLists.txt:982-1052` (F77 sources), `CMakeLists.txt:1124-1131` (yaml includes), `CMakeLists.txt:1179-1209` (plplot includes)
- Modify: `ast_tester/CMakeLists.txt:1579-1597` (`ast_star_compat`)

**Interfaces:**
- Produces: CMake option `AST_WARNINGS_AS_ERRORS` (BOOL, default OFF); variable `AST_WARNING_FLAGS` now ending in `-Wno-unused-parameter` and, when the option is on, `-Werror`

- [ ] **Step 1: Add the option beside `AST_ENABLE_WARNINGS`**

`option(AST_WARNINGS_AS_ERRORS "Treat compiler warnings as errors (needs AST_ENABLE_WARNINGS)" OFF)`.

- [ ] **Step 2: Extend the profile**

In both the GNU and Clang lists append `-Wno-unused-parameter`, with a comment above the lists saying that AST's virtual-method signatures leave `this` and `status` unused by design.
After the lists, when `AST_WARNINGS_AS_ERRORS` is on, append `-Werror`; when it is on but `AST_ENABLE_WARNINGS` is off, `message(STATUS "AST_WARNINGS_AS_ERRORS has no effect without AST_ENABLE_WARNINGS")`.

- [ ] **Step 3: Per-file `-Wno-missing-prototypes`**

After `list(APPEND AST_SOURCES ${AST_FORTRAN_SOURCES})`, and guarded by `AST_WARNING_FLAGS` being non-empty:

```cmake
set_source_files_properties(${AST_FORTRAN_SOURCES} src/grf3d_pgplot.c
    PROPERTIES COMPILE_OPTIONS "-Wno-missing-prototypes")
```

with a comment that these files define entry points declared only in Fortran.
`src/grf3d_pgplot.c` is listed whether or not PGPLOT is found; a property on an unused source is harmless.
Do the same in `ast_tester/CMakeLists.txt` for the five `star_compat/*_standalone.c` sources, and add `ast_apply_dev_options(ast_star_compat)` after the existing sanitizer block.

- [ ] **Step 4: SYSTEM includes for third-party headers**

Change the four `target_include_directories` calls for `YAML_INCLUDE_DIR`, `FYAML_INCLUDE_DIRS` and `PLPLOT_INCLUDE_DIRS` to `SYSTEM PRIVATE`, with one comment at the first saying Homebrew's prefix on macOS is not a system directory for Apple clang.

- [ ] **Step 5: Reconfigure and rebuild `rel`, then check the trim**

```bash
inv /tmp/wg-rel.log | grep -c -- '-Wunused-parameter'
inv /tmp/wg-rel.log | grep -- '-Wmissing-prototypes' | grep -cE 'src/f[a-z0-9]+\.c|grf3d_pgplot|star_compat'
inv /tmp/wg-rel.log | grep -c -- '-Wmissing-prototypes'
```

Expected: `0`, `0`, and at most `10` (the real ones in `keymap.c`, `object.c`, `mapping.c`, `region.c` and `plot.c`, fixed in Task 4).

- [ ] **Step 6: Check the option**

```bash
cmake -B /tmp/wg-werr -DAST_ENABLE_WARNINGS=OFF -DAST_WARNINGS_AS_ERRORS=ON -DAST_C_STANDARD=11 2>&1 | grep 'no effect'
cmake -B /tmp/wg-werr -DAST_ENABLE_WARNINGS=ON  -DAST_WARNINGS_AS_ERRORS=ON -DAST_C_STANDARD=11 >/dev/null && grep -c -- '-Werror' /tmp/wg-werr/CMakeFiles/ast.dir/flags.make
```

Expected: the message line, then `1` or more.

- [ ] **Step 7: Commit**

Subject: `CMake: trim the warning profile and add AST_WARNINGS_AS_ERRORS`.
Body names the two trims and the SYSTEM includes.

---

### Task 3: Test-program warnings

**Files:**
- Modify: `ast_tester/testregions.c` (35 misleading-indentation), `ast_tester/testyamlchan.c:1425` and one more (misleading-indentation), `ast_tester/testchebymap.c` (6 format-zero-length), `ast_tester/testfitschan.c` (format-zero-length, format-overflow), `ast_tester/roundtrip.c` (format-zero-length), `ast_tester/testcorruptinput.c:759` (format-security), `ast_tester/testframe.c:57` (format-truncation), `ast_tester/gen_transform_oracle.c:93,100` (format-truncation, unused `file_contains`), `ast_tester/gen_simplify_fixtures.c` (unused function), `ast_tester/gen_keymap_mapsz.c:98` (format-nonliteral), `ast_tester/testregionhardening.c:58` (`astEllipse` over-read via `ast.h`)

- [ ] **Step 1: List the sites**

Run: `inv /tmp/wg-rel.log | grep -E '^ast_tester/|^build-wg-rel/ast\.h' ; inv /tmp/wg-clang.log | grep '^ast_tester/'`
Expected: about 60 lines; the `ast.h` ones name the including test in the log's `In file included from` lines.

- [ ] **Step 2: Fix `testyamlchan.c:1425` as a defect in the test**

The line `if( !fs2 ) stopit( 95, status ); astAnnul( fs ); return;` returns unconditionally, so the rest of that function never ran.
Brace the `if` so that all three statements are guarded, then run the test and read its output: whatever the formerly skipped code finds is fixed in this task or, if it is a library defect, noted for Task 9's defect handling.

- [ ] **Step 3: Fix the rest by pattern**

Misleading indentation: brace or re-indent so the guarded statements are the indented ones.
Zero-length and non-literal formats: `printf( "%s", s )` or a literal.
Truncation: size the buffer to the longest value the format can produce, or check the `snprintf` return as Madison did in `gen_transform_oracle.c`.
Unused helpers: remove them.
`testregionhardening.c:58`: pass arrays of the length `astEllipse` declares.

- [ ] **Step 4: Rebuild `rel` and `clang`; confirm zero in the tests**

Run: `inv /tmp/wg-rel.log | grep -cE '^ast_tester/|^build-wg-rel/ast\.h'; inv /tmp/wg-clang.log | grep -c '^ast_tester/'`
Expected: `0` and `0`.

- [ ] **Step 5: Run the touched tests**

Run: `env LD_PRELOAD=$PRE ctest --test-dir build-wg-dbg -R 'testregions|testyamlchan|testchebymap|testfitschan|testcorruptinput|testframe|testregionhardening|roundtrip' --output-on-failure`
Expected: all pass.

- [ ] **Step 6: Commit**

Subject: `ast_tester: fix the warnings in the test programs`.
Say in the body what `testyamlchan` skipped before.

---

### Task 4: Small source classes: pedantic, unused, missing prototypes, array parameters

**Files:**
- Modify: `src/channel.c:6937`, `src/frame.c:15888`, `src/moc.c` (pedantic `return expr;` in void functions); `src/cmpmap.c:3305` (unused `Rate`); `src/object.c` (unused `astDECLARE_GLOBALS`, two missing prototypes); `src/keymap.c` (4), `src/mapping.c` (2), `src/region.c` (1), `src/plot.c` (1), `src/frame.c:16416` (`astPickAxesId_`) missing prototypes plus clang's list; `src/ellipse.c:2610`, `src/table.c`, `src/plot.c`, `src/plot3d.c:6790`, `src/fitschan.c` array-parameter; `wcslib/proj.c:359`

- [ ] **Step 1: List the sites**

Run: `for w in Wpedantic Wunused-function Wunused-variable Wmissing-prototypes 'Warray-parameter'; do inv /tmp/wg-rel.log | grep -- "-$w"; inv /tmp/wg-clang.log | grep -- "-$w"; done | sort -u`

- [ ] **Step 2: Fix by pattern**

Pedantic: call the member function on one line and `return;` on the next.
`Rate` in `cmpmap.c`: read why it is unreferenced; if the class means to use it, wire it into the method table, otherwise delete it and its prototype.
`object.c`: delete the unused `astDECLARE_GLOBALS` in the function the log names.
Missing prototypes: `static` where nothing outside the file uses the function, otherwise declare it in the file's own header.
Array parameters: make the prototype and the definition agree, keeping the bound that matches every caller.
`wcslib/proj.c:359`: same, with a comment that this diverges from upstream wcslib 2.9.

- [ ] **Step 3: Rebuild `rel` and `clang`; confirm the classes are gone**

Run: `for w in Wpedantic Wunused-function Wunused-variable Wmissing-prototypes 'Warray-parameter'; do inv /tmp/wg-rel.log | grep -c -- "-$w"; inv /tmp/wg-clang.log | grep -c -- "-$w"; done`
Expected: ten zeros.

- [ ] **Step 4: Run the suite in `build-wg-dbg`**

Expected: all pass except `ast_test` under the preload, which passes bare.

- [ ] **Step 5: Prologue entries, then commit**

One history line per file.
Subject: `Fix pedantic, unused and prototype warnings in the library sources`.

---

### Task 5: F77 glue: strict prototypes, function-type casts, pointer signs

**Files:**
- Modify: `src/fmapping.c` (25 strict-prototypes at the `void (*)()` casts, 4 pointer-sign at `badval`-style arguments), `src/grf_pgplot.c:156-158` (three `F77_SUBROUTINE(pgxxx)( )` declarations), `src/ffitschan.c`, `src/fchannel.c`, `src/fyamlchan.c`, `src/fxmlchan.c`, `src/fstcschan.c`, `src/fmocchan.c`, `src/fintramap.c`, `src/ferror.c` (strict-prototypes and cast-function-type at the source/sink callback casts)

- [ ] **Step 1: List the sites**

Run: `for w in Wstrict-prototypes Wcast-function-type Wpointer-sign; do inv /tmp/wg-rel.log | grep -- "-$w"; inv /tmp/wg-clang.log | grep -- "-$w"; done | sort -u`
Expected: 60 lines or so, all in `src/f*.c` and `src/grf_pgplot.c`.

- [ ] **Step 2: Fix by pattern**

Empty parameter lists become the real list, or `( void )`.
A callback stored as a generic pointer is cast through `void (*)( void )` on the way in and on the way out, which both compilers exempt; use a `typedef` for the Fortran callback type where the same cast appears more than once in a file.
`pointer-sign`: cast to the `F77_<TYPE>_TYPE *` the macro expects, as Madison's `badval` change does.

- [ ] **Step 3: Rebuild `rel` and `clang`; confirm zero for the three classes**

Expected: six zeros from the per-class count.

- [ ] **Step 4: Run the Fortran-facing C tests**

Run: `env LD_PRELOAD=$PRE ctest --test-dir build-wg-dbg -R 'fitschan|channel|yamlchan|xmlchan|stcschan|mocchan|intramap|resample|rebin' --output-on-failure`
Expected: all pass.
The Fortran test programs cannot run here; CI runs them.

- [ ] **Step 5: Prologue entries, then commit**

Subject: `F77 interface: give callbacks and PGPLOT entry points full prototypes`.

---

### Task 6: `-Wsign-compare`

**Files:**
- Modify: `src/fitschan.c` (26), `src/fkeymap.c` (9), `src/fobject.c` (6), `src/ftable.c` (4), `src/ffitschan.c` (4), `src/f77.h.in` (the `f77.h:583` comparison), `src/mapping.c` (3), `src/yamlchan.c` (2), `src/skyframe.c` (2), `src/fluxframe.c`, others the inventory lists

- [ ] **Step 1: List the sites**

Run: `inv /tmp/wg-rel.log | grep -- '-Wsign-compare'; inv /tmp/wg-clang.log | grep -- '-Wsign-compare'`
Expected: 77 gcc lines and the clang lines, mostly overlapping.

- [ ] **Step 2: Fix each, deciding the side**

Where the signed local only ever holds a length or count, change its type to `size_t`.
Otherwise cast at the comparison.
For every cast, check the signed side cannot be negative on any path (a `-1` sentinel, a `strlen` result stored in `int`, an `snprintf` failure); where it can, compare after an explicit `< 0` test instead of casting.

- [ ] **Step 3: Rebuild `rel` and `clang`; confirm zero**

Expected: `0` and `0` for `-Wsign-compare`.

- [ ] **Step 4: Run the suite in `build-wg-dbg`**

Expected: all pass except `ast_test` under the preload.

- [ ] **Step 5: Prologue entries, then commit**

Subject: `Fix -Wsign-compare warnings`.

---

### Task 7: `-Wunused-but-set-variable`

**Files:**
- Modify: `src/fluxframe.c` (5), `src/stc.c` (4), `src/stcsearchlocation.c`, `src/stcresourceprofile.c`, `src/stccatalogentrylocation.c` (3 each), `src/specfluxframe.c` (3), `src/unitmap.c` (2), `src/stcobsdatalocation.c` (2), `src/grf_pgplot.c:1471`, `pal/palDat.c:86`, others listed

- [ ] **Step 1: List the sites**

Run: `inv /tmp/wg-rel.log | grep -- '-Wunused-but-set-variable'; inv /tmp/wg-clang.log | grep -- '-Wunused-but-set-variable'`

- [ ] **Step 2: Fix each**

Remove the variable and its assignments where nothing reads it.
Where the surrounding code clearly meant to use it (a status captured and then ignored before an error check), use it as intended; that is a behaviour change and needs a test only if a code path's outcome changes.
`pal/palDat.c`: fix in place; the commit message says it belongs upstream in PAL.

- [ ] **Step 3: Rebuild `rel` and `clang`; confirm zero**

- [ ] **Step 4: Run the suite in `build-wg-dbg`**

- [ ] **Step 5: Prologue entries, then commit**

Subject: `Remove variables that are set but never read`.

---

### Task 8: Format warnings in the library

**Files:**
- Modify: `src/axis.c:815,818`, `src/skyaxis.c:4423,4645`, `src/memory.c:4681,4759`, `src/fitschan.c:33228`, `src/stcschan.c:1070` (format-nonliteral at constructed formats); `src/fitschan.c:1920,21667,21668` (format-nonliteral through the `astGLOBAL` macro in `globals.h:96`); `src/timeframe.c:3198` (format-overflow: `%s` argument may be null); the four wrappers clang's `-Wmissing-format-attribute` names

- [ ] **Step 1: List the sites**

Run: `for w in Wformat-nonliteral Wformat-overflow Wmissing-format-attribute; do inv /tmp/wg-rel.log | grep -- "-$w"; inv /tmp/wg-clang.log | grep -- "-$w"; done | sort -u`

- [ ] **Step 2: Fix each**

Constructed formats: a `#pragma GCC diagnostic push` / `ignored "-Wformat-nonliteral"` / `pop` around the single `snprintf`, with a comment naming where the format is built.
The `fitschan.c` sites through `astGLOBAL`: check whether the stored string is a format or a value; if a value, print it with `"%s"`, otherwise pragma as above.
`timeframe.c:3198`: `TimeScaleString` returns `NULL` for an unknown scale; guard the call so a `NULL` is never passed to `%s`.
Format attributes: add `__attribute__((format(printf, N, M)))` to the declarations clang names, under the same compiler guard the headers already use for the `ast*Id_` wrappers.

- [ ] **Step 3: Rebuild `rel` and `clang`; confirm zero for the three classes**

- [ ] **Step 4: Run the suite in `build-wg-dbg`**

- [ ] **Step 5: Prologue entries, then commit**

Subject: `Fix format-string warnings and guard a null %s argument`.
Body lists each pragma site.

---

### Task 9: String-operation warnings and the defects behind them

**Files:**
- Modify: `src/unit.c:5202` and `src/unit.h:66` (`astUnitAnalyser_` bound), `src/plot3d.c:1341,6964` (`Text` up vector), `src/yamlchan.c:3114`, `src/fitschan.c:31163` and others (strncpy truncation), `src/plot3d.c`, `src/unit.c` (stringop-overflow), the `stringop-overread` sites
- Create: `ast_tester/testunit.c`
- Modify: `ast_tester/CMakeLists.txt` (`ast_add_test(testunit INTERNAL_HEADERS)`), `PLAN.md` (a line for `testunit` in the list of new tests near line 287)
- Create: `newsfragments/+unitanalyser.bugfix`

**Interfaces:**
- Produces: `double astUnitAnalyser_( const char *, double[10], int * )` in `src/unit.h`, protected

- [ ] **Step 1: Write the failing test `ast_tester/testunit.c`**

Protected interface, as `testresimp.c` does: `#define astCLASS testunit`, include `error.h`, `object.h`, `unit.h`, `ast_err.h`, and in `main` a local `int status_value = 0; int *status = &status_value;`, which is what `STATUS_PTR` names under `astCLASS`.
With `double powers[10]` followed by a canary `double` set to a known value:

```c
   scale = astUnitAnalyser( "m/s**2", powers );
   expect( powers[1] == 1.0 && powers[2] == -2.0 && scale == 1.0, "m/s**2 powers" );
   scale = astUnitAnalyser( "pixel", powers );
   expect( powers[9] == 1.0, "pixel is the tenth power" );
   expect( canary == known value, "nothing written past ten powers" );
```

`expect( int ok, const char *what )` is a static helper in the file that prints `what` on failure and counts failures for the exit status.

- [ ] **Step 2: Register and run it; verify it fails**

Add `ast_add_test(testunit INTERNAL_HEADERS)` next to `testresimp` in `ast_tester/CMakeLists.txt`.
Run: `cmake --build build-wg-dbg --target testunit && env LD_PRELOAD=$PRE ctest --test-dir build-wg-dbg -R '^testunit$' --output-on-failure`
Expected: FAIL, and under the sanitizer build a stack-buffer-overflow report before the assertions, because `DimAnal` writes ten values into the nine-element contract.

- [ ] **Step 3: Fix the bound**

Change `double powers[9]` to `double powers[10]` in `src/unit.h:66`, `src/unit.c:5202` and the prologue at `src/unit.c:5216`, and make the prologue's example array ten elements with "pixel" named as the tenth.
Within `unit.c` use `NQUANT` for the bound where the macro is visible.

- [ ] **Step 4: Run the test; verify it passes**

Expected: PASS, no sanitizer report.

- [ ] **Step 5: Decide the `plot3d.c` up vector**

Read the `Text` prologue at `src/plot3d.c:6830` and `ast_tester/testplot3dlog.c:252-270`, which feeds three components.
If the prologue documents a three-component up vector for a Plot3D, declare the parameter `const float up[]` at `plot3d.c:1341` and in the definition, and add a sentence to the prologue saying the third component is read.
If it does not, build `float up3[3] = { up[0], up[1], 0.0f }` as lines 5151-5153 do and pass that; then the `planes`, `rootcorner3` and `svg_behind` fixtures must still record `up=(…,…,0.000)`, which `ctest -R testplot3dlog` confirms.

- [ ] **Step 6: Fix the remaining string sites**

`strncpy` truncation: copy with a length that leaves room for the terminator and write it.
`-Wstringop-overflow` at `plot3d.c:6964` is the up vector above; `unit.c:5270` is the bound above.
Any site that proves to be a real over-read gets a test in the owning test program and a `bugfix` fragment.

- [ ] **Step 7: Rebuild `rel` and `dbg`; confirm zero**

Run: `inv /tmp/wg-rel.log | grep -c -- '-Wstringop'; inv /tmp/wg-dbg.log | grep -c -- '-Wstringop'`
Expected: `0` and `0`.

- [ ] **Step 8: News fragment and PLAN.md**

`newsfragments/+unitanalyser.bugfix`: the protected astUnitAnalyser wrote ten powers into the nine-element array its prototype declared; the prototype, the documentation and the example now say ten, and callers must pass an array of ten.
`PLAN.md`: one line for `testunit` in the style of the `testgridgap` entry.

- [ ] **Step 9: Run the suite in `build-wg-dbg`, prologue entries, commit**

Subject: `Unit: astUnitAnalyser returns ten powers, not nine`, then a second commit `Fix string-operation warnings` for the rest if the two sets of changes are separable; one commit otherwise.

---

### Task 10: `-Wmaybe-uninitialized` and `-Wsometimes-uninitialized`

**Files:**
- Modify: `src/moc.c`, `src/yamlchan.c`, `src/chebymap.c`, `src/mapping.c`, `src/mapping.h`, `src/plot.c`, `src/timeframe.c`, `src/skyframe.c`, `src/region.c`, `src/prism.c`, `src/ellipse.c`, `src/switchmap.h`, `src/object.h`, `src/pointset.h`, `src/mocchan.c`, `src/cmpframe.c`, and any other file the union lists

- [ ] **Step 1: Build the union of sites**

```bash
{ inv /tmp/wg-rel.log; inv /tmp/wg-dbg.log; inv /tmp/wg-clang.log; } | grep -E -- '-Wmaybe-uninitialized|-Wsometimes-uninitialized' | sort -u > /tmp/wg-uninit.txt
wc -l /tmp/wg-uninit.txt
```

Expected: about 65 distinct lines.
Header lines (`object.h`, `mapping.h`, `pointset.h`, `switchmap.h`) are fixed where the inline code or macro the log's `In file included from` chain names is expanded.

- [ ] **Step 2: Read each site before touching it**

Decide whether the compiler is wrong (every path that reads the variable does assign it) or right.
Right means a defect: fix it, add a test to the owning `ast_tester` program and a `bugfix` fragment.
Wrong means initialise at declaration with the sentinel the code already tests for that variable (`AST__BAD`, `NULL`, `0`, `-1`); never a value that makes a later `if( var ... )` take a branch it did not take before.

- [ ] **Step 3: Rebuild `rel`, `dbg` and `clang`; confirm zero**

Run: `for X in rel dbg clang; do inv /tmp/wg-$X.log | grep -cE -- '-Wmaybe-uninitialized|-Wsometimes-uninitialized'; done`
Expected: three zeros.
A site that survives initialising and whose restructuring would change behaviour gets a scoped pragma with a comment naming the false positive, and goes on the PR description list.

- [ ] **Step 4: Run the suite in `build-wg-dbg` and `build-wg-rel`**

- [ ] **Step 5: Prologue entries, then commit**

Subject: `Initialise variables the compilers cannot prove assigned`.
Body lists any pragma.

---

### Task 11: Cross-configuration passes: clang with Fortran, no pthreads, gcc 15 with PLplot, `-Werror`

**Files:**
- Modify: whatever the residue names

- [ ] **Step 1: Zero in the four local configurations**

Run the `rel`, `dbg`, `nopth` and `clang` builds; `inv` each log.
Expected: `0` for each.
Fix any residue, with prologue entries, in a commit `Fix the warnings only some configurations report`.

- [ ] **Step 2: Create the gcc 15 environment with PLplot**

```bash
mamba create -y -p /tmp/wg-gcc15 -c conda-forge gcc=15 gxx=15 gfortran=15 plplot libyaml pkg-config
```

Configure a fifth tree with `CC=/tmp/wg-gcc15/bin/gcc FC=/tmp/wg-gcc15/bin/gfortran PKG_CONFIG_PATH=/tmp/wg-gcc15/lib/pkgconfig CMAKE_PREFIX_PATH=/tmp/wg-gcc15` as `build-wg-gcc15`, Release, Fortran on, and confirm `grep PLPLOT_FOUND build-wg-gcc15/CMakeCache.txt` shows it found.
If PLplot is still not found, set `-DPLPLOT_INCLUDE_DIRS` and the library by hand from the environment.

- [ ] **Step 3: Build and inventory with gcc 15**

Run: `cmake --build build-wg-gcc15 --parallel 16 -- -k 2>&1 | tee /tmp/wg-gcc15.log; inv /tmp/wg-gcc15.log`
Expected: `src/grf_plplot.c` and `src/grf3d_plplot.c` now in the build, and zero warnings.
Fix the residue; gcc 15's `-Wmaybe-uninitialized` is the likely source, handled as in Task 10.

- [ ] **Step 4: `-Werror` builds**

Reconfigure `build-wg-rel` and `build-wg-clang` with `-DAST_WARNINGS_AS_ERRORS=ON` and build.
Expected: both complete (the Fortran executables excepted on this machine).
Reconfigure them back with the option off.

- [ ] **Step 5: Run the suite in `build-wg-rel` and `build-wg-nopth`**

- [ ] **Step 6: Commit the residue fixes**

One commit per configuration whose residue was non-empty, each with prologue entries.

---

### Task 12: CI: problem matcher, profile everywhere, gate jobs

**Files:**
- Create: `.github/problem-matchers/compiler.json`
- Modify: `.github/workflows/cmake.yaml` (matrix entries for the two Fortran Release jobs, the Configure, Build steps, Madison's `Annotate compiler diagnostics` step)

**Interfaces:**
- Produces: matcher owner `ast-compiler`; matrix keys `gate` (string `true`), `cc`, `fc`; log file `build/build.log`

- [ ] **Step 1: Write the matcher**

```json
{ "problemMatcher": [ { "owner": "ast-compiler", "pattern": [ {
  "regexp": "^(.+?\\.(?:c|h)):(\\d+):(\\d+):\\s+(warning|error):\\s+(.*?)(?:\\s+\\[(-W[^\\]]+)\\])?$",
  "file": 1, "line": 2, "column": 3, "severity": 4, "message": 5, "code": 6 } ] } ] }
```

- [ ] **Step 2: Test the expression against real output before wiring it in**

Save a log with planted warnings: add a temporary `int unused_probe;` to `src/axis.c` and a `printf( s )` to a test, build `rel` to `/tmp/wg-probe.log`, then revert.
Run a Python one-liner applying the regexp (`re.M`) to `/tmp/wg-probe.log`, to `/tmp/wg-clang.log` from a similar plant, and to a text containing a `CMake Warning at CMakeLists.txt:12 (message):` block, a gfortran block (`testcmpmap.f:12:34:` on one line, `Warning: Type mismatch` three lines later) and a `note:` line.
Expected: the gcc and clang warning lines match with the flag in group 6; the CMake, gfortran and `note:` texts match nothing.

- [ ] **Step 3: Rewrite the matrix entries**

The `ubuntu-latest` Release/shared/Fortran/no-sanitizer entry becomes `os: ubuntu-26.04` with `gate: true`, `cc: gcc-15`, `fc: gfortran-15`; the `macos-latest` one becomes `os: macos-26` with `gate: true`.
Comment above them: these two gate merging on zero C warnings, their job names are what branch protection must list, and a change to the pin is a change to that setting.
Remove `c_flags: '-fdiagnostics-add-output=sarif'` and its comment.

- [ ] **Step 4: Rewrite the steps**

After the dependency installs, a step `Pin the gate compilers` with `if: ${{ matrix.cc }}` (unset for every other entry) that runs `sudo apt-get install -y ${{ matrix.cc }} ${{ matrix.fc }}` and appends `CC=${{ matrix.cc }}` and `FC=${{ matrix.fc }}` to `$GITHUB_ENV`.
Configure adds `-DAST_ENABLE_WARNINGS=ON`.
Before Build: `Register the compiler problem matcher`, `echo "::add-matcher::.github/problem-matchers/compiler.json"`.
Build becomes `shell: bash` with `cmake --build build --parallel 2>&1 | tee build/build.log`.
After Build: `Remove the problem matcher`, `if: ${{ !cancelled() }}`, `echo "::remove-matcher owner=ast-compiler::"`.
Then `Count C compiler warnings`, `if: ${{ !cancelled() }}`, `shell: bash`:

```bash
n=$(grep -cE '^[^ ]+\.(c|h):[0-9]+:[0-9]+: warning:' build/build.log || true)
echo "C compiler warnings: $n" >> "$GITHUB_STEP_SUMMARY"
if [ "${{ matrix.gate }}" = "true" ] && [ "$n" -ne 0 ]; then
  echo "::error::$n C compiler warning(s); this job gates merging on zero"
  exit 1
fi
```

Delete Madison's `Annotate compiler diagnostics` step.
Keep the Test step and the Codecov step as they are.

- [ ] **Step 5: Check the build step fails on a compile error despite `tee`**

Run locally: `bash -eo pipefail -c 'cmake --build build-wg-rel --target ast 2>&1 | tee /tmp/x.log'` with a temporary syntax error planted in `src/axis.c`; revert after.
Expected: exit status non-zero.

- [ ] **Step 6: Validate the workflow file**

Run: `python3 -c "import yaml,sys; yaml.safe_load(open('.github/workflows/cmake.yaml'))"`
Expected: no output.
Check with `grep -n 'ubuntu-latest\|macos-latest' .github/workflows/cmake.yaml` that only the non-gate entries still say `-latest`.

- [ ] **Step 7: Commit**

Subject: `ci: build every job with the warning profile and gate two on zero warnings`.
Body says why the SARIF step goes: clang cannot write SARIF files, and one matcher now serves both compilers.

---

### Task 13: Documentation, fragment and the candidate-flag survey

**Files:**
- Modify: `CLAUDE.md:23-37`
- Create: `newsfragments/+compiler-warnings.feature`
- Create: `docs/superpowers/specs/2026-12-10-warnings-gate-candidates.md`

- [ ] **Step 1: CLAUDE.md**

Add `-DAST_WARNINGS_AS_ERRORS=ON` to the developer configure recipe.
Replace the sentence saying the C source is not warnings clean with: the source builds without warnings under this profile with gcc and clang, CI annotates any new warning on the pull request, and two jobs fail on one; a change must keep it that way.

- [ ] **Step 2: The fragment**

`newsfragments/+compiler-warnings.feature`, one paragraph: AST now builds without warnings under its development warning profile (`AST_ENABLE_WARNINGS`) with gcc and clang, and the new CMake option `AST_WARNINGS_AS_ERRORS` makes the compiler treat any warning as an error.
Follow `newsfragments/README.md`: no wrapping, no bullet, British spelling.

- [ ] **Step 3: Measure the candidate flags in one build**

```bash
cmake -B build-wg-cand -DCMAKE_BUILD_TYPE=Release -DAST_ENABLE_WARNINGS=ON -DAST_C_STANDARD=11 -DAST_BUILD_FORTRAN=ON \
  "-DCMAKE_C_FLAGS=-Wshadow -Wcast-qual -Wvla -Wdouble-promotion -Wnull-dereference -Wimplicit-fallthrough -Wundef -Wwrite-strings -Wconversion -Wfloat-equal -Wswitch-enum -Wduplicated-cond -Wlogical-op -Wredundant-decls"
cmake --build build-wg-cand --parallel 16 -- -k 2>&1 | tee /tmp/wg-cand.log
inv /tmp/wg-cand.log | grep -oE '\[-W[a-z=-]+\]' | sort | uniq -c | sort -rn
```

Repeat with `CC=clang`, dropping the flags clang rejects (`-Wduplicated-cond`, `-Wlogical-op`).

- [ ] **Step 4: Write the candidates document**

A table per compiler: flag, distinct warnings, the three files with most, one line on the dominant pattern.
A closing sentence that this is input to the next design and nothing here is acted on.

- [ ] **Step 5: Commit**

Subject: `Document the warnings gate and survey the next flags`.

---

### Task 14: Final verification and the hand-over note

**Files:**
- Create: `PR-compiler-warnings.md` (repository root, untracked, like `PR-chebymap-speed-up-performance.md`)

- [ ] **Step 1: Fresh inventories on the final branch**

Rebuild `rel`, `dbg`, `nopth`, `clang` and `gcc15` from clean (`--clean-first`) and `inv` each log.
Expected: five zeros.

- [ ] **Step 2: Full suites**

Run the suite in `build-wg-dbg` and `build-wg-rel` with the preload, then `ast_test` bare in each.
Expected: all pass.

- [ ] **Step 3: Commit audit**

Run: `git log --format='%h %an %s' master..HEAD`
Expected: the design commit, Madison's six with his name, then ours; no commit of his altered (`git diff pr102/warnings~2 HEAD -- ` on each of his files shows only our later commits' changes).
Run: `git log --format=%B master..HEAD | grep -c 'Co-Authored-By: SLAC AI'`
Expected: the number of our commits.

- [ ] **Step 4: Write `PR-compiler-warnings.md`**

Sections: what the branch does; the two trims and why; every pragma site; the defects fixed (`astUnitAnalyser`, `testyamlchan`, any from Task 10) with their fragments; what only CI can confirm (annotations land, gate fails on a planted warning, gcc 15.2 and Apple clang 21 residue, libfyaml and x86-64-v3 jobs); the two gate job names for branch protection; that it supersedes PR 102.

- [ ] **Step 5: Report**

Tell Tim the branch is ready to push, where the hand-over note is, and that the first CI run is expected to need one follow-up commit.
