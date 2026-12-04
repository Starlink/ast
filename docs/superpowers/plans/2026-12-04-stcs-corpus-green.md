# STC-S Corpus Made Green (PR 123) Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Make pull request 123 (`u/timj/stcs-corpus`) pass on every CI configuration and give its checker a write mode, so the later defect fixes can recapture the corpus from the C library.

**Architecture:** The checker `ast_tester/check_stcs_corpus.c` includes `compare_dumps.c` for its numeric rule; the rule switches to AST's own `astEQUAL` tolerance with lines split on single spaces, and the byte-exact Linux x86_64 branch goes. A `--write` option makes the same program capture a row's expectation files into the source tree and then check them. The wcsdiff expectations gain the one row the branch's new header needs.

**Tech Stack:** C11, CMake 3.24 ctest, the repository's `compare_dumps.c` and `compare_dumps_selftest.c`, `ast_tester/wcsdiff.py` (Python 3.11, numpy, astropy).

**Spec:** `docs/superpowers/specs/2026-12-03-stcschan-corpus-and-defects-design.md`, section "1. Pull request 123" and the Approaches "The numeric comparison rule", "Where the write mode lives".

## Global Constraints

- British spelling in code comments, prologues, fragments, fixtures and the plan's own documents.
- No new compiler warnings; clean under the AddressSanitizer and UndefinedBehaviorSanitizer build in `build-dev`, which is C11; the corpus ctests also pass in `build-rel` (Release, no sanitizers).
- Every ctest run on this host wraps the call in `env LD_PRELOAD=...` scoped to that call, never exported:
  `PRE=$(gcc -print-file-name=libasan.so):$PWD/build-dev/libast_pal.so.9:$PWD/build-dev/libast_cminpack.so.9` for `build-dev`; without the libasan term for `build-rel`.
- Expectation files are never edited by hand; `--write` captures them, and a changed file is explained in its commit message.
- `.moc` files and `corpus.txt` are never written by the checker.
- Nothing is pushed; one commit per task; commit messages end with `Generated with AI` and `Co-Authored-By: SLAC AI`.
- The branch is `u/timj/stcs-corpus`, head `c059e9e4`; pull request 123 is open, so fragments are named `123.<type>`.

## Review Focus

- A written line that differs from its expectation only by a trailing space must fail: the README promises byte-level white space (Task 2, negative ctest).
- A number differing beyond `astEQUAL`, such as a relative 1e-9, must fail, while the measured CI drifts (a relative 2e-12 and `3.779603e-16` against `7.930447e-16`) must pass (Task 1 selftest).
- A token that is not a number, such as `nan` or `<bad>`, matches only itself (Task 1 selftest).
- `--write` on a document that used to read and now fails must leave no stale `.native`, `.props.native`, `.warnings`, `.out*` or `.write-warnings` beside its new `.error`, and the reverse (Task 3 roundtrip test).
- `--write` for a name with no row in `corpus.txt` must exit 2 and write nothing (Task 3).

---

### Task 1: astEQUAL and single-space modes in compare_dumps.c

**Files:**
- Modify: `ast_tester/compare_dumps.c:36-60` (modes), `:98-122` (`lines_match`)
- Test: `ast_tester/compare_dumps_selftest.c`

**Interfaces:**
- Produces: `static int use_astequal;` (exists) and `static int single_space_tokens;` (new, default 0), both file statics a program that includes `compare_dumps.c` sets directly. With `single_space_tokens` set, `lines_match( const char *a, const char *b )` splits each line on single `' '` characters only, keeping empty tokens, so a doubled or trailing space is a difference and a tab stays inside its token. `tokens_match` is unchanged.

- [ ] **Step 1: Write the failing selftests**

In `compare_dumps_selftest.c` `main`, after the existing `lines_match` checks:

```c
   use_astequal = 1;
   fails += check( 1, tokens_match( "-0.20069734795308758", "-0.20069734795279143" ),
                   "astEQUAL accepts the CI's 1.5e-12 relative drift" );
   fails += check( 1, tokens_match( "3.779603e-16", "7.930447e-16" ),
                   "astEQUAL's floor accepts noise either side of zero" );
   fails += check( 0, tokens_match( "1.0", "1.000000001" ),
                   "astEQUAL rejects a relative 1e-9" );
   fails += check( 0, tokens_match( "nan", "1" ), "nan matches no number" );
   fails += check( 1, tokens_match( "<bad>", "<bad>" ), "a non-number matches itself" );
   use_astequal = 0;
   fails += check( 1, lines_match( "Circle 1 2 3 ", "Circle 1 2 3" ),
                   "default mode ignores a trailing space" );
   single_space_tokens = 1;
   fails += check( 0, lines_match( "Circle 1 2 3 ", "Circle 1 2 3" ),
                   "single-space mode sees a trailing space" );
   fails += check( 0, lines_match( "Circle 1  2", "Circle 1 2" ),
                   "single-space mode sees a doubled space" );
   fails += check( 1, lines_match( "   MapSz = 16 \t# Size", "   MapSz = 16 \t# Size" ),
                   "single-space mode keeps a tab inside its token" );
   single_space_tokens = 0;
```

- [ ] **Step 2: Build and run to see it fail to compile**

Run: `cmake --build build-dev --target compare_dumps_selftest 2>&1 | tail -3`
Expected: error, `single_space_tokens` undeclared.

- [ ] **Step 3: Add the mode**

In `compare_dumps.c` beside `use_astequal`: `static int single_space_tokens = 0;` with a comment saying what it is for. In `lines_match`, when it is set, walk both lines splitting on `' '` only (a `strchr` loop, not `strtok_r`, so empty tokens survive) and compare each pair with `tokens_match`; otherwise keep the `strtok_r( " \t" )` path. Update the file's header comment (lines 1 to 35) to name the mode.

- [ ] **Step 4: Run the selftest**

Run: `cmake --build build-dev --target compare_dumps_selftest && env LD_PRELOAD=$PRE ctest --test-dir build-dev -R compare_dumps_selftest --output-on-failure`
Expected: `100% tests passed`.

- [ ] **Step 5: Commit**

```bash
git add ast_tester/compare_dumps.c ast_tester/compare_dumps_selftest.c
git commit -m "compare_dumps: a single-space token mode, and selftests of the astEQUAL mode"
```

### Task 2: The checker compares by astEQUAL everywhere

**Files:**
- Modify: `ast_tester/check_stcs_corpus.c:1-60` (header comment), `:60-110` (platform macro, exclusion lists), `:281-315` (`texts_match`), `:530-545` (list lookups), `:661-716` (`corpus_row`), `:717-` (`main`)
- Modify: `ast_tester/CMakeLists.txt:467-507`
- Create: `cmake/stcs_corpus_negative.cmake`

**Interfaces:**
- Consumes: `use_astequal`, `single_space_tokens` from Task 1.
- Produces: `WRITES_NOTHING_EXCLUDED[]` and `READ_BACK_EXCLUDED[]` end with `{ NULL, NULL }`; `writes_nothing( name )`, `read_back_excluded( name )` and `corpus_row` scan to the terminator (the `NWRITES_NOTHING` and `NREAD_BACK` macros go). `texts_match` has no platform branch.

- [ ] **Step 1: Write the negative ctest**

`cmake/stcs_corpus_negative.cmake` (`cmake -P`, arguments `-DCHECKER=<exe> -DSRC=<staged fixtures root> -DWORK=<scratch dir> -DNAME=not`): copies `${SRC}/stcs/corpus.txt` and every `${SRC}/stcs/${NAME}.*` into `${WORK}/stcs/`, rewrites `${WORK}/stcs/${NAME}.out` with its trailing space removed (`string(REGEX REPLACE " \n" "\n" ...)`), runs `${CHECKER} ${WORK} ${NAME}` with `execute_process`, and ends with `message(FATAL_ERROR ...)` unless the result is 1 and the output contains `the text differs from not.out`. Register in `ast_tester/CMakeLists.txt` inside the `if(_stcs_ok)` block as test `stcs_corpus_negative` with `WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}` and the same `ASAN_OPTIONS` property as the corpus tests.

- [ ] **Step 2: Run it to see it fail**

Run: `cmake -B build-dev && cmake --build build-dev && env LD_PRELOAD=$PRE ctest --test-dir build-dev -R stcs_corpus_negative --output-on-failure`
Expected: FAIL. On this host the checker is byte-exact and does fail the altered `.out`, so this test passes before the change too; record that in the commit message and rely on Step 4's run in `build-rel`, where it also passes, as the gate that matters once the exact branch is gone.

- [ ] **Step 3: Change the rule**

In `check_stcs_corpus.c`: delete the `CAPTURE_PLATFORM` macro and the `capture_platform` early return in `texts_match`; at the top of `main`, after the argument check, set `use_astequal = 1;` and `single_space_tokens = 1;`. Terminate both exclusion lists with `{ NULL, NULL }` and make `writes_nothing`, `read_back_excluded` and the two counting loops in `corpus_row` stop at a NULL name. Rewrite the header comment's two paragraphs on the capture platform: every numeric token is compared by AST's `astEQUAL` (`compare_dumps.c`), every other token and the white space exactly, on every platform, because glibc 2.34 and 2.39 round libm results differently.

- [ ] **Step 4: Run the corpus tests in both builds**

Run: `cmake --build build-dev && env LD_PRELOAD=$PRE ctest --test-dir build-dev -R 'stcs_corpus|compare_dumps' --output-on-failure` and the same for `build-rel` with its preload.
Expected: `100% tests passed` in both, 56 tests in each.

- [ ] **Step 5: Commit**

```bash
git add ast_tester/check_stcs_corpus.c ast_tester/CMakeLists.txt cmake/stcs_corpus_negative.cmake
git commit -m "check_stcs_corpus: compare numbers by astEQUAL on every platform"
```

### Task 3: The write mode

**Files:**
- Modify: `ast_tester/check_stcs_corpus.c` (`main`, `check_text`, `check_error`, `check_variant`, `check_writing`, new helpers)
- Modify: `ast_tester/CMakeLists.txt:467-507` (a `regen_stcs_corpus` target)
- Create: `cmake/stcs_corpus_write_test.cmake`

**Interfaces:**
- Produces: `check_stcs_corpus [--write] <fixtures-dir> <name>`. With `--write`, `<fixtures-dir>` is the source root `ast_tester/fixtures`; the program captures the row's files, then checks them as the check mode would, and exits with the check's status.
- Statics: `static int writing = 0;`; `static void write_text( const char *dir, const char *ext, const char *text )` writes `<dir>/stcs/<docname>.<ext>` (exit 2 on failure); `static void remove_expectation( const char *dir, const char *ext )` removes that file if it exists; `static const char *error_code_name( int code )` returns the `ERROR_CODES` name or exits 2 saying "add it to ERROR_CODES".
- The CMake target `regen_stcs_corpus` runs `check_stcs_corpus --write ${AST_FIXTURE_SOURCE_ROOT} <name>` for every row of `corpus.txt`.

- [ ] **Step 1: Write the roundtrip test**

`cmake/stcs_corpus_write_test.cmake` (`cmake -P`, arguments `-DCHECKER -DSRC -DWORK`): for each of `adass2010-figure1` (an `indent` row), `timeinterval-allsky` (writes nothing, has `.write-warnings`) and `convex` (an `.error` row): copy `corpus.txt` and `<name>.stcs` alone into `${WORK}/stcs/`, plus a decoy `${WORK}/stcs/convex.native` holding `stale`; run `${CHECKER} --write ${WORK} <name>` and require exit 0; then for every file `${SRC}/stcs/<name>.*` except `.moc` require `cmake -E compare_files` equal with the regenerated one, require `${WORK}/stcs/convex.native` gone, and require that `${WORK}/stcs/` holds no file for `<name>` that `${SRC}` lacks. Finally run `${CHECKER} --write ${WORK} no-such-row` and require exit 2 with no new file in `${WORK}/stcs/`. Register as test `stcs_corpus_write` beside `stcs_corpus_negative`.

- [ ] **Step 2: Run it to see it fail**

Run: `cmake -B build-dev && cmake --build build-dev && env LD_PRELOAD=$PRE ctest --test-dir build-dev -R stcs_corpus_write --output-on-failure`
Expected: FAIL, the checker rejects `--write` as a usage error (exit 2).

- [ ] **Step 3: Implement the write mode**

In `main`: accept `--write` as `argv[1]`, set `writing`, shift the arguments. Flow in write mode, after `corpus_row`: read the document with all three attributes; if the read fails, `write_text( dir, "error", ... )` with `error_code_name( astStatus )`, a newline, `first_error`, a newline, and `remove_expectation` for `native`, `props.native`, `warnings`, `out`, `out-20`, `out-indent`, `write-warnings`; otherwise `remove_expectation( dir, "error" )` and let the existing check functions capture: `check_text` calls `write_text( dir, ext, got )` before comparing when `writing` is set; `check_variant` writes `write-warnings` when the warnings text is non-empty and removes it when empty, before its comparison; `check_writing` removes `out-indent` when the row does not say `indent`. Then fall through to the normal check path, so the run's exit status is the check's. The header comment gains a paragraph on `--write`, naming what it never writes (`.moc`, `corpus.txt`).

In `ast_tester/CMakeLists.txt`, inside the `foreach` over rows, append `COMMAND check_stcs_corpus --write "${AST_FIXTURE_SOURCE_ROOT}" "${_stcs_name}"` to a list, and after the loop `add_custom_target(regen_stcs_corpus ${_regen_commands} WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR} COMMENT "Recapture every STC-S corpus row from the library")` depending on `check_stcs_corpus`.

- [ ] **Step 4: Run the write test and the whole corpus**

Run: `cmake --build build-dev && env LD_PRELOAD=$PRE ctest --test-dir build-dev -R 'stcs_corpus' --output-on-failure`
Expected: `100% tests passed`, 56 tests. Then `env LD_PRELOAD=$PRE cmake --build build-dev --target regen_stcs_corpus && git status --short ast_tester/fixtures/stcs`
Expected: the target succeeds and the tree is unchanged (nothing listed), proving a capture on this host reproduces the committed files byte for byte.

- [ ] **Step 5: Commit**

```bash
git add ast_tester/check_stcs_corpus.c ast_tester/CMakeLists.txt cmake/stcs_corpus_write_test.cmake
git commit -m "check_stcs_corpus: a --write mode that captures a row's expectation files"
```

### Task 4: The wcsdiff row

**Files:**
- Modify: `ast_tester/fixtures/oracle/wcsdiff-expected.txt`

- [ ] **Step 1: See the test fail**

Run: `env LD_PRELOAD=$PRE ctest --test-dir build-dev -R '^wcsdiff$' --output-on-failure | grep problem`
Expected: `problem: programs/stcschan-demos/stcs-ex1-field.head: no row in the expectations file (class AGREE)`.

- [ ] **Step 2: Regenerate the expectations into the source tree**

Take the test's command from `ctest --test-dir build-dev -R '^wcsdiff$' -N -V`, replace `--check <staged path>` with `--write-expected ast_tester/fixtures/oracle/wcsdiff-expected.txt`, and run it from the repository root. Then `git diff --stat ast_tester/fixtures/oracle/wcsdiff-expected.txt`.
Expected: one insertion, no deletions. If any other row changed, stop: the oracle or the script has drifted and that is a separate finding.

- [ ] **Step 3: Add the note**

In the new row's note column: `the STC-S demonstration programs' field header, from fixtures/programs/stcschan-demos`.

- [ ] **Step 4: Run the test**

Run: `cmake --build build-dev && env LD_PRELOAD=$PRE ctest --test-dir build-dev -R '^wcsdiff$' --output-on-failure`
Expected: `100% tests passed`.

- [ ] **Step 5: Commit**

```bash
git add ast_tester/fixtures/oracle/wcsdiff-expected.txt
git commit -m "wcsdiff: the expectations row for the STC-S demonstration header"
```

### Task 5: README, corpus.txt header and fragments

**Files:**
- Modify: `ast_tester/fixtures/stcs/README.md` (sections "The STC-S corpus", "Layout", "Comparison", "Regenerating")
- Modify: `ast_tester/fixtures/stcs/corpus.txt:1-2`
- Rename: `newsfragments/+stcs-corpus.bugfix` to `newsfragments/123.bugfix`, `+stcs-corpus.build` to `123.build`, `+stcs-corpus.serialisation` to `123.serialisation`

- [ ] **Step 1: README**

Opening section: the C library's tree is the source and the Rust and Java ports copy it. "Layout": the `stcs` column reads `stcs=yes|no|-`, where `-` means the CDS crate has not checked the document yet, and a row written from C carries `moc=- stcs=-` until the Rust port fills them in with the `.moc` file. "Comparison": replace the capture-platform paragraphs with the rule of Task 2 (every numeric token by `astEQUAL`, everything else and the white space exactly, everywhere), with the reason: the files were captured on glibc 2.34 and Ubuntu's 2.39 rounds some libm results differently, the worst drift seen being a relative 2e-12 in Error-derived uncertainty boxes. "Regenerating": the command becomes `env LD_PRELOAD=... cmake --build build-dev --target regen_stcs_corpus`, or `build-dev/ast_tester/check_stcs_corpus --write ast_tester/fixtures <name>` for one row; `.moc` files and the `moc`/`stcs` columns are the Rust port's to supply.

- [ ] **Step 2: corpus.txt header and fragments**

Line 2 of `corpus.txt`: `# Fields: <name> moc=<order>|moc=- stcs=yes|no|- [indent]; README.md has the layout.` `git mv` the three fragments. In `123.build`, after the existing text, add one sentence: numeric tokens are compared by AST's astEQUAL tolerance on every platform, and the checker's `--write` option recaptures a document's expectation files from the library.

- [ ] **Step 3: Check the fragments and the whole suite**

Run: `ls newsfragments/ | grep -c '^123\.'` (expected 3, no `+stcs-corpus` left) and `cmake --build build-dev && env LD_PRELOAD=$PRE ctest --test-dir build-dev --output-on-failure 2>&1 | tail -3`
Expected: `100% tests passed`.

- [ ] **Step 4: Commit**

```bash
git add ast_tester/fixtures/stcs/README.md ast_tester/fixtures/stcs/corpus.txt newsfragments/
git commit -m "fixtures/stcs: the C library is the source of the corpus; fragments take the PR number"
```

### Task 6: Release-build gate and hand-back

- [ ] **Step 1: Release build**

Run: `cmake --build build-rel && env LD_PRELOAD=$PWD/build-rel/libast_pal.so.9:$PWD/build-rel/libast_cminpack.so.9 ctest --test-dir build-rel -R 'stcs_corpus|compare_dumps|wcsdiff|teststcschan' --output-on-failure | tail -3`
Expected: `100% tests passed`.

- [ ] **Step 2: Report**

`git log --oneline c059e9e4..HEAD` lists the five commits. Report them, the two local runs, and that the push and the CI check (every configuration green, the `-march=x86-64-v3` and macOS rows included) are Tim's.
