# Compiler Warnings Gate — Design

Date: 2026-12-10
Branch: `u/timj/compiler-warnings` (supersedes [PR 102](https://github.com/Starlink/ast/pull/102))

## Motivation

Madison Bray's PR 102 started fixing compiler warnings and added a CI step that turns GCC's SARIF output into annotations on the pull request.
The PR has sat since early November and now shows as conflicting, because two of its eight commits were Tim's and have since been merged by another route.

CI never enables `AST_ENABLE_WARNINGS`, so today's runs see only the compiler defaults and the warning profile the project defines for developers is not enforced anywhere.
With the profile on, master produces about 1275 distinct warnings under gcc and about 600 under clang.
Nobody notices a new one.

The intent is to reach zero warnings under the current profile on both compilers CI uses, keep it there by gating merges, and show every warning a pull request introduces as an annotation at the offending line so that a developer sees warnings from compilers they do not run themselves.
Once the gate holds, the profile can be ratcheted up flag by flag in later work.

## Goals

1. Rebase the six unmerged commits of PR 102 onto master, unchanged, and build on them.
2. Zero warnings under the project's warning profile, on gcc and clang, in every configuration the CI matrix builds, for every C source CI compiles.
   That includes the PLplot graphics modules, which both gate jobs compile, and the Starlink compatibility stubs the tests link against.
3. Every CI job builds with the warning profile and reports each warning as a GitHub annotation on the file and line.
4. Two designated CI jobs, one gcc and one clang, fail when any C warning is emitted, so that they can be made required checks for merging.
5. A CMake option that adds `-Werror` for developers who want the build itself to fail.
6. A measured list of candidate flags for the next round, so that ratcheting the profile is a plan rather than a survey.

## Non-goals

- Adding new warning flags to the profile.
  That is the next project.
  This one only trims the profile where a flag cannot sensibly reach zero.
- Warnings from the Fortran test programs.
  gfortran's argument-mismatch reports vary by compiler version and are not fixable in F77 that passes `%VAL` pointers by design.
  Madison's commit that silences them in non-warning builds stays as it is.
- Warnings from the autotools build.
  It has no warning profile and no CI annotation, and nothing here changes that.
- Making the gate jobs required checks.
  That is a branch-protection setting Tim flips once the gate is green.
- Upgrading or restructuring the vendored wcslib, pal, erfa or cminpack.

## Anti-goals

- Hiding a warning that points at a defect.
  A warning is fixed at its cause, not silenced, unless the design below names the class as by-design noise.
- Changing library behaviour without a test.
  A fix that turns out to alter what the code does is a bug fix and needs a regression test, not just a clean compile.
- A gate that breaks every open pull request when a runner image updates.
  The gate runs on pinned runners and compilers, so a toolchain bump is a deliberate change with its own pull request.
- Rewriting Madison's commits.
  They are rebased as they are.
  Anything that needs correcting goes in a new commit on top.

## Current state

### PR 102

Eight commits on `embray/ast` branch `warnings`, base `3d3f255`, 419 commits behind master.
Two are Tim's and already on master by other routes (`compare_dumps_selftest` split, lcov `inconsistent`).
The other six rebase onto today's master with no conflicts (verified in a scratch worktree):

| Commit | What it does |
| --- | --- |
| 6555298 | Fortran tests get `-w` unless `AST_ENABLE_WARNINGS` (CMake and configure.ac) |
| 4c0d035 | String-formatting warnings in `testframe.c`, `testfitschan.c`, `gen_transform_oracle.c` |
| 9a6dbef | Missing or misused status arguments in `testkeymap.f`, `testcmpmap.f` |
| 99f08ed | Fortran literal type warnings in `testmoc.f`, `testrebinseq.f`, `testtable.f`, `testkeymap.f` |
| 59806f3 | messgen built with `-Wno-format-overflow -Wno-unused-value` in the automake build |
| b5d3ea4 | CI: Linux Fortran job builds with `-fdiagnostics-add-output=sarif` and a jq step annotates |

### The inventory on master

Measured locally with gcc 14.4 and clang 22.1, `AST_ENABLE_WARNINGS=ON`, `AST_C_STANDARD=11`.
Counts are distinct file, line and flag triples.
The gcc build had Fortran on, so it includes the 72 F77 glue files `src/f*.c`; the clang build had Fortran off.
The gcc Debug build also had the sanitizers on, which matches CI, where every Debug job is a sanitizer or libfyaml job.
No local build has PLplot, so `src/grf_plplot.c` and `src/grf3d_plplot.c` are absent from these counts although both gate jobs compile them.
The compatibility stubs in `ast_tester/star_compat/*.c` are built without the profile today; under the trimmed profile they report 33 `-Wmissing-prototypes`, all Fortran-callable entry points, and nothing else.

| Flag | gcc Release | gcc Debug | clang (no F77 glue) |
| --- | --- | --- | --- |
| -Wmissing-prototypes | 532 (509 in `src/f*.c`) | 532 | 11 |
| -Wunused-parameter | 447 | 447 | 457 |
| -Wsign-compare | 77 | 77 | 48 |
| -Wmaybe-uninitialized / -Wsometimes-uninitialized | 47 | 45 | 32 |
| -Wstrict-prototypes | 45 | 45 | 3 |
| -Wmisleading-indentation | 37 | 37 | 1 |
| -Wunused-but-set-variable | 30 | 30 | 29 |
| -Wcast-function-type | 11 | 11 | 0 |
| -Wformat-nonliteral | 10 | 10 | 11 |
| -Wformat-zero-length | 8 | 8 | 0 |
| -Warray-parameter | 6 | 6 | 2 |
| -Wstringop-* | 7 | 8 | 0 |
| -Wpointer-sign | 4 | 4 | 0 |
| -Wformat-security, -Wformat-overflow, -Wformat-truncation | 6 | 9 | 0 |
| -Wpedantic | 3 | 3 | 3 |
| -Wunused-function, -Wunused-variable | 4 | 4 | 4 |
| -Wmissing-format-attribute | 0 | 0 | 4 |
| **Total** | **1274** | **1275** | **605** |

Release and Debug differ only in flow-analysis warnings: 18 `-Wmaybe-uninitialized` appear only at `-O3` and 16 only at `-O0`.
The union is what has to be fixed.

Vendored code contributes two warnings in total: `pal/palDat.c:86` (set but unused `status`) and `wcslib/proj.c:359` (array parameter bound mismatch).

Several warnings are reported in headers: the generated `ast.h` (an `astEllipseId_` over-read from a caller in `testyamlchan.c`), `f77.h` (sign compare), `object.h`, `mapping.h`, `pointset.h` (maybe-uninitialised through inline code) and `globals.h` (unused `ast_globals`, format nonliteral).
Those are fixed in the source headers under `src/`, from which `ast.h` is generated.

### CI

`.github/workflows/cmake.yaml` runs a twelve-entry matrix.
The last completed master run used `ubuntu-26.04` with GCC 15.2.0 and `macos-26-arm64` with AppleClang 21.0.0.
No job passes `AST_ENABLE_WARNINGS`.

GCC 15 supports `-fdiagnostics-add-output=sarif`, which writes one SARIF file per translation unit beside the object.
Clang does not: its `-fdiagnostics-format=sarif` replaces the text diagnostics on stderr with one JSON document per translation unit and clang itself warns that the format is unstable.
Parallel builds interleave those documents.

## Constraints

- British spelling in all code comments, prologues, commit messages and this document.
- Every `src/*.c` file touched gets a prologue history entry under a `DD-MON-YYYY (TIMJ):` header.
  Several fixes on one day in one file go as separate lines under one header.
- No `--fixup` or squash onto any of Madison's six commits.
  Fixups onto our own commits are fine until the branch is reviewed.
- C99 source compatibility is kept; C11 is what tests build with (`-DAST_C_STANDARD=11`).
- Any change under `src/` must not add a warning under the full profile and must pass the sanitizer build.
- A news fragment is required because a build option is added.
- Nothing is pushed; Tim pushes and opens the superseding pull request.
- The full test suite has to pass in Debug with sanitizers and in Release.
  Locally the ctest run needs the `LD_PRELOAD` scoping described in the project memory, because the conda environment shadows `libast_pal`.

## Approaches

### How the gate decides

**A. Zero warnings, fail on any (chosen).**
The profile is trimmed to what can reach zero, every remaining warning is fixed, and a gate job fails if the build log contains one.
No baseline file, no state, and a new warning is unmistakable.
The cost is paid once up front, and a compiler bump needs a deliberate update.

**B. Ratchet against a committed baseline.**
Count warnings per file and rule from SARIF or the log and fail when a count rises.
Gates immediately without fixing anything, but needs a baseline file to maintain, and a fix that moves a warning between files or rules reads as a regression.

Tim chose A, with the refinement that CI builds without `-Werror` so that every warning in a pull request is reported, and the gate is a separate step that fails after the build rather than the compiler failing on the first one.

### How warnings become annotations

**A. SARIF plus jq (PR 102 as it stands).**
Works for gcc 15 and later only.
Clang cannot write SARIF files, so clang jobs would need a second mechanism anyway.

**B. A GitHub problem matcher (chosen).**
A small JSON file in `.github/` holds one regular expression for the `file:line:col: warning: message [-Wflag]` line both compilers print.
The runner applies it to the build step's log and creates the annotations, with the flag as the annotation code.
One mechanism for both compilers, no jq, and the same log is what the gate step counts.
The cost is that Madison's SARIF step is removed; its commit stays in the history, and a later commit replaces the step.

### What to do with the two structural classes

**A. Fix them in the code.**
`(void) status;` in roughly 450 functions whose signatures are fixed by the virtual-method tables, and 509 hand-written prototypes for F77 entry points whose only caller is Fortran.
Pure noise that would also fight every future port.

**B. Trim the profile (chosen).**
`-Wno-unused-parameter` after `-Wextra`, and `-Wno-missing-prototypes` as a per-source compile option on the files whose non-static functions exist to be called from Fortran: the F77 glue, `grf3d_pgplot.c` and the `star_compat` stubs.
The remaining `-Wmissing-prototypes` reports in C sources are real and are fixed.

### Where the gate runs

Two existing Release jobs with Fortran on become the gate: Linux gcc and macOS clang.
Fortran on means the F77 glue is compiled by both compilers.
Both run on pinned runner labels with pinned compilers rather than `-latest`.
Every other job keeps annotating without gating, so Debug, sanitizer, static, no-pthreads and libfyaml configurations still show their warnings without blocking anything.

## Design

### Branch and commits

1. Create `u/timj/compiler-warnings` from master.
2. Cherry-pick Madison's six commits in order, unchanged.
   The two already-merged commits are dropped.
3. Our commits follow, one per warning class across the tree where the fix pattern is uniform, and one per area where it is not.
   A class commit touching many files carries the prologue history line for each.
4. The CI and CMake changes are separate commits so that they can be reviewed apart from the code fixes.

### Warning profile

In `CMakeLists.txt`:

- Append `-Wno-unused-parameter` to `AST_WARNING_FLAGS` for both GNU and Clang, with a comment explaining that AST's virtual-method signatures leave `this` and `status` unused by design.
- When `AST_ENABLE_WARNINGS` is on and the compiler is GNU or Clang, set `COMPILE_OPTIONS -Wno-missing-prototypes` as a source-file property on `AST_FORTRAN_SOURCES`, on `src/grf3d_pgplot.c` and on the `star_compat` sources, with a comment explaining that these define entry points declared only in Fortran.
- `ast_star_compat` gets `ast_apply_dev_options` like every other test target.
  `messgen` does not: it is a build-time tool vendored from Starlink and already carries its own two suppressions.
- The include directories of libyaml, libfyaml and PLplot become `SYSTEM` includes.
  On the macOS gate they live under Homebrew's prefix, which Apple clang does not treat as a system directory, so a warning inside `yaml.h` or `plplotP.h` would otherwise count against the gate and be unfixable in this tree.
- Add `option(AST_WARNINGS_AS_ERRORS "Treat compiler warnings as errors" OFF)`.
  When on, `-Werror` is appended to `AST_WARNING_FLAGS`.
  It has no effect without `AST_ENABLE_WARNINGS` and a configure-time message says so.
  It applies to C targets only.

The developer build recipe in `CLAUDE.md` gains `-DAST_WARNINGS_AS_ERRORS=ON`.

### CI

In `.github/workflows/cmake.yaml`:

- Every job configures with `-DAST_ENABLE_WARNINGS=ON`.
- A new file `.github/problem-matchers/compiler.json` holds the matcher.
  A step before the build registers it with `::add-matcher::`, and a step after the build removes it, so configure-time probe output is not matched.
- The build step runs under `shell: bash` and tees the output to `build/build.log`, so that a build failure still fails the step.
- A step `Count warnings` greps the log for lines of the form `<path>.c|.h:<line>:<col>: warning:` and writes the count to the job summary.
  Fortran diagnostics never match: gfortran prints the location on a separate line from the message, and the extension is excluded.
- When the matrix entry has `gate: true`, the same step exits non-zero if the count is not zero.
  The two gate entries are the Release, Fortran-on jobs, moved from `ubuntu-latest` and `macos-latest` to `ubuntu-26.04` and `macos-26`.
  The Linux gate installs and selects a pinned gcc major version (`gcc-15`), so the job is the same compiler whatever the image default becomes.
  The macOS gate uses the image's Apple clang; Xcode versions move with the image and the pin is the image label.
- Madison's SARIF step and the `-fdiagnostics-add-output=sarif` flag are removed in the commit that adds the matcher, with the commit message saying why.
- A workflow comment names the two gate jobs and says that their names are what branch protection requires, so a change to the pin is also a change to the protection setting.

### Fixing the warnings

Each class below names the fix pattern.
Where a site does not fit the pattern, the builder reads the code and fixes the cause.

- **-Wsign-compare (77).**
  Mostly `int` against `size_t` from `strlen`, `sizeof` and `astSizeOf`.
  Change the type of the local where it is only ever a size, otherwise cast at the comparison with a comment only where the cast is not obvious.
  The F77 glue and `f77.h` cases compare Fortran string lengths; cast there.
- **-Wmaybe-uninitialized and -Wsometimes-uninitialized (union of about 65).**
  Read each.
  Where the compiler is wrong, initialise the variable at declaration.
  Where the compiler is right, that is a defect: fix it, add a test in the relevant `ast_tester` program, and write a `bugfix` news fragment for it.
  `moc.c`, `yamlchan.c`, `chebymap.c` and `mapping.c` hold most of them.
- **-Wstrict-prototypes (45).**
  Empty parameter lists in declarations.
  `grf_pgplot.c` declares PGPLOT entry points as `F77_SUBROUTINE(pgupdt)( )` and the like; give each its argument list, or `( void )` where there are none.
  `fmapping.c` casts callbacks through `void (*)()`; use the full pointer type.
- **-Wmisleading-indentation (37).**
  Re-indent so that what is guarded is what looks guarded.
  35 are in `testregions.c`.
  The one via `ast.h` is an `astEllipse` call in `testyamlchan.c` whose indentation hides the macro's second statement.
- **-Wunused-but-set-variable (30).**
  Remove the variable, or use it where the surrounding code meant to.
  The `stc*.c` cluster and `fluxframe.c` are the bulk.
- **-Wcast-function-type (11).**
  The F77 glue casts a stored `void (*)( void )` to the Fortran callback type and back.
  Cast through `void (*)( void )` explicitly, which both compilers exempt, or store the pointer in a union.
- **-Wformat-nonliteral (10 gcc, 11 clang).**
  `axis.c`, `skyaxis.c`, `memory.c` and `fitschan.c` build a printf format at run time and pass it to `snprintf`.
  That is by design.
  Wrap those call sites in a `GCC diagnostic push/ignored/pop` pragma pair, which clang also honours, with a comment saying the format is constructed above.
  The `globals.h` and `gen_keymap_mapsz.c` cases are checked for a literal alternative first.
- **-Wmissing-format-attribute (clang, 4).**
  Add `__attribute__((format(printf, N, M)))` to the wrappers clang names, guarded by the existing compiler checks in the headers.
- **-Wmissing-prototypes outside the F77 glue (23 gcc, 11 clang).**
  Make the function `static`, or declare it in the header that owns it.
  `grf3d_pgplot.c` defines Fortran-callable `pg3d_*_` entry points; those get the same per-file treatment as the glue.
- **-Wformat-zero-length (8), -Wformat-security (3), -Wformat-truncation (2), -Wformat-overflow (1).**
  Tests passing `""` or a variable as the format; pass `"%s"` and the string.
  `timeframe.c:3198` passes a possibly null `%s` argument; guard it.
- **-Warray-parameter (6).**
  Declaration and definition disagree on an array bound; make them agree.
  `wcslib/proj.c:359` is one of them and is fixed in place with a comment that the vendored copy differs from upstream here.
- **-Wstringop-overflow, -Wstringop-overread, -Wstringop-truncation (8).**
  Each is read as a possible defect.
  `unit.c:5270` is one: the public `astUnitAnalyser_` takes `double powers[9]` and hands it to `DimAnal`, which expects `NQUANT` (ten) powers, so a tenth quantity writes past the caller's array.
  Whether the fix is in the public signature or in what `DimAnal` writes is decided by what the tenth quantity is and what the documented API promises; either way it is a bug fix with a test and a news fragment.
  `plot3d.c:6964` passes an 8-byte array where `astG3DText` reads 12 and is read the same way.
  `strncpy` truncation sites are rewritten to copy the terminator.
- **-Wpointer-sign (4).**
  `fmapping.c` passes `char *` where the macro wants `unsigned char *`; cast to the Fortran type as Madison did for `badval`.
- **-Wpedantic (3).**
  `return expr;` in a void function in `channel.c`, `frame.c` and `moc.c`; call and return separately.
- **-Wunused-function (3), -Wunused-variable (1).**
  Remove `Rate` in `cmpmap.c` if nothing can reach it, or wire it in if it was meant to be used.
  Test helpers are removed or used.
  The `globals.h:93` report is an `astDECLARE_GLOBALS` in a function in `object.c` that never reads the pointer it declares; remove the declaration there.
- **pal/palDat.c:86.**
  Fix in place and note in the commit message that it should go to upstream PAL.

Pragmas are the rule for `-Wformat-nonliteral` at a constructed-format site.
For any other class a scoped `GCC diagnostic` pragma is the last resort, used only when initialising or declaring differently does not satisfy the compiler and the restructuring that would is a behaviour change.
Every pragma carries a comment naming the false positive, and the pull request description lists them.
No `-Wno-` flag is added to the profile beyond the two named above.

### Verification

Before the branch is handed over:

1. Zero C warnings with the profile on, Fortran on and `AST_C_STANDARD=11`, in each of: gcc Release, gcc Debug with sanitizers, gcc Release with `AST_WITH_PTHREADS=OFF`, clang Release.
   gcc 14 is what is on the machine; a conda environment with `gcc=15 gfortran=15 plplot` from conda-forge matches CI's compiler major version and supplies PLplot, and is used for the final gcc pass so that the two PLplot modules are covered.
2. `ctest` passes in the Debug sanitizer build and in the Release build.
3. `-DAST_WARNINGS_AS_ERRORS=ON` builds cleanly in the same configurations.
4. The matcher regular expression is tested against a saved build log from this machine with a few warnings left in, so that it matches gcc's and clang's single-line form and nothing else.

What only CI can verify, and Tim sees on the first push: that the annotations land on the files in the pull request, that the two gate jobs fail when a warning is planted and pass when it is removed, and that gcc 15.2 and Apple clang 21 raise nothing gcc 14 and clang 22 did not.
The libfyaml and `-march=x86-64-v3` jobs can only be checked there too, since this machine has neither.
The end state is zero warnings in every job of the matrix, not only the two gates: residue in a non-gate job would annotate every later pull request.
Whatever the first run shows is fixed in a follow-up commit on the same branch before the pull request is called ready.

### Candidate flags for the next round

The builder measures the count each of these would add on the finished branch and records it in `docs/superpowers/specs/2026-12-10-warnings-gate-candidates.md`:
`-Wshadow`, `-Wcast-qual`, `-Wvla`, `-Wdouble-promotion`, `-Wnull-dereference`, `-Wimplicit-fallthrough`, `-Wundef`, `-Wwrite-strings`, `-Wconversion`, `-Wfloat-equal`, `-Wswitch-enum`, `-Wduplicated-cond`, `-Wlogical-op`, `-Wredundant-decls`.
That file is the input to the next brainstorm and is not acted on here.

### Documentation and news

- `newsfragments/+compiler-warnings.feature`, renamed to the PR number once the pull request exists: AST now builds without warnings under its development warning profile with gcc and clang, and a new `AST_WARNINGS_AS_ERRORS` CMake option turns warnings into errors.
  `feature` is the type the fragment README gives to new build options; the CI change is invisible to users and gets no fragment of its own.
  Any defect fixed along the way, such as the `astUnitAnalyser` array bound, gets its own `bugfix` fragment.
- `CLAUDE.md`: the developer build recipe adds `-DAST_WARNINGS_AS_ERRORS=ON`, and the sentence saying the source is not warnings clean is replaced by one saying it is and must stay so.
- `PLAN.md` is unchanged; this is not test conversion work.

## Left to the builder

- The exact regular expression in the matcher and the gate's grep, kept identical in what they match.
- The names of the gate jobs as GitHub renders them, recorded in the workflow comment.
- Whether a given `-Wmaybe-uninitialized` or `-Wstringop-*` site is a false positive or a defect.
- Commit granularity within a class when a file needs several unrelated fixes.
- Whether `grf_pgplot.c` and `grf3d_pgplot.c`, which CI does not compile, are built locally against PGPLOT for the zero check.
  They are fixed either way.
- Whether to reuse the rebased commits already in the scratch worktree `/tmp/ast-warn-rebase` or cherry-pick afresh; the result is the same six commits.
- Installing gcc 15 in a conda environment under `/tmp` for the final pass, and how `cmake` is pointed at it.

## Risks

- **Compiler drift.**
  gcc 15.2 in CI will report things gcc 14.4 does not, most likely `-Wmaybe-uninitialized`.
  Mitigated by the gcc 15 conda pass and by expecting one follow-up commit after the first CI run.
- **Annotation limits.**
  GitHub caps annotations per step and per job.
  At a zero baseline in every job a pull request rarely has more than a handful, so the cap does not bite; this is why the non-gate jobs must reach zero too.
- **A fix that changes behaviour.**
  Every flow-analysis and string-operation fix is read for that, and the full suite runs in two configurations.
- **Prologue conflicts.**
  Roughly sixty `src/*.c` prologues gain a history line, which conflicts with every other open branch that touches them.
  Mitigated by merging this branch promptly and by keeping each history line short.
