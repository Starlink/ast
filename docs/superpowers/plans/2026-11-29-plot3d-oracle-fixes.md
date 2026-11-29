# Plot3D oracle fixes and logging-backend SVG improvements — Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Fix the two Plot3D defects the Rust port found baked into the `fixtures/plot3d/` oracle (plane suffixes routed to the wrong Plot; `Norm` never read back from a dump), and bring the SVG pictures of the two logging graphics modules (`grf_log.c`, `grf3d_log.c`) the improvements the Rust port's `SvgGrf` already has: escaped text, correctly turned text, and optional blanking under text.

**Architecture:** `plot3d.c` gets two small corrections with a unit test that reads the Plot3D's own dump to see which inner Plot an attribute reached and whether `Norm` survives a round trip, and `Equal` learns to compare `Norm` so the existing round-trip check can catch the dump defect. The two logging modules gain a shared text-box helper each, XML escaping, a fixed 2D rotation, and an opt-in erase polygon written in the exact form the Rust `SvgGrf` writes, so the Rust port can compare its pictures with these byte for byte. Every reference the changes move is regenerated with the `build-dev` binaries and read once.

**Tech Stack:** C99 (`src/`) and C11 (tests that serialise), CMake `build-dev` (Debug, warnings, sanitizers), ctest; the whole-archive satellite linking of `ast_tester/CMakeLists.txt`.

**Spec:** the Rust port's design, `starlink-ast-rs/docs/superpowers/specs/2026-11-22-plot3d-design.md` ("Plot3D", the paragraph on the two oracle defects; "Recorded scene, camera and projector"; "SVG, egui and the browser page"), and `docs/superpowers/plans/2026-11-22-grf3d-log.md` in this repository, which the SVG tasks extend.

**Status:** Complete, 2026-11-29, on branch `u/timj/svg-fixes`: Tasks 1 to 6 landed as one commit each. The plot3dlog suite has 28 cases (the plan counted 27). The twenty 2D reference SVGs keep their committed polylines and only their text transforms were regenerated, because the Linux host that ran the plan segments curves differently from the macOS that drew `hpx`, `tsc` and `cobe`. The news fragments are named after pull request #118. After the final review the user asked for the erase polygon to be on by default, as the PGPLOT backend erases under its text: Task 5's setters now turn it off, the test programs take `--no-erase`, the ninth `cases.txt` field is `0` for the `svg_noerase` case (which replaces `svg_erase`), and the twenty 2D and four fixed-camera 3D reference SVGs carry the polygons.

## Why

The Rust port checks its `Plot3D` against the 26 `plot3dlog_*` cases byte for byte, and its 3D pictures against the four fixed-camera SVGs element for element.
Reviewing that design against the C turned up two defects in `plot3d.c` that the oracle now records as correct behaviour, and three ways the logging modules' SVG falls short of what the Rust `SvgGrf` draws for the browser plotter page.
The port's owner chose to fix the C first and regenerate the oracle rather than mirror the defects as quirks; `plot3d.c`'s documentation already describes the fixed behaviour, so no documentation changes.

The defects:

1. **Plane suffixes reach the wrong Plot.** `ClearAttrib` (`plot3d.c:2396`), `GetAttrib` (`:3435`), `SetAttrib` (`:5831`) and `TestAttrib` (`:6744`) send `_XZ` (and `_ZX`) to `this->plotyz` and `_YZ` (and `_ZY`) to `this->plotxz`, against the class prologue ("`_XZ` ... the plane spanned by the first and third axes").
   `fixtures/plot3d/expected/planes.log` shows it: `Colour_YZ=2` colours the lines of constant y, which are the XZ plane's.
2. **`Norm` is never read back.** `Dump` (`plot3d.c:7636`) writes each `Norm<n>` with `set` always 0, so a set value is written as a comment at most, and `astToString`'s Channel (`Comment=0,Full=-1`) writes nothing; `norm.dump` has no `Norm` card although the case sets all three.
   `Equal` (`plot3d.c:2830`) compares only the parent and the three inner Plots, so `testplot3dlog`'s round trip (`astToString`, `astFromString`, `astEqual`) could not notice.

The SVG shortfalls, each of which the Rust `SvgGrf` already handles:

3. **Text is written unescaped** into both SVGs (`grf_log.c` `astGText`, `grf3d_log.c` `SvgText`), so a label with `<` or `&` makes an invalid document.
4. **The 2D SVG turns text the wrong way.** `astGText` computes `angle = -atan2(upx, upy)` and emits `rotate(angle)`, but SVG's `rotate` is clockwise on a page whose y axis points down, so text whose up vector is `(-1, 0)` (reading upwards) is drawn reading downwards; the right value is `atan2(upx, upy)`.
   It also snaps the angle to 5-degree steps, where `grf3d_log.c` uses whole degrees.
5. **Nothing is blanked under text**, so grid lines run through labels; the PGPLOT and PLplot backends erase the text's box first.

## Global Constraints

- British spelling everywhere in this repository (`CLAUDE.md`).
- Every change to a `src/` file gets a `History` entry in its prologue, in the existing form `29-NOV-2026 (TIMJ):` followed by indented lines.
- No change to `grf.h` or `grf3d.h`; new set-up functions go in `grf_log.h` and `grf3d_log.h`.
- One news fragment per type touched by the pull request, named `<PR number>.<type>` in `newsfragments/` (README there); `ast.news` is not edited.
- Build and test with `build-dev` (`-DCMAKE_BUILD_TYPE=Debug -DAST_ENABLE_WARNINGS=ON -DAST_ENABLE_SANITIZERS=ON`); new and changed files compile without new warnings and pass the sanitizers.
- Tests that serialise to Native form are C11 (`CLAUDE.md`).
- A reference file is regenerated only by running the `build-dev` binary of the test that compares it, and each regenerated file is read once to confirm it shows the behaviour its case claims.
- The erase polygon and the escaping are written exactly as the Rust `SvgGrf` writes them (Task 4 and Task 5 give the strings), so the Rust port's byte-for-byte comparison of its 2D SVG with `grf_log.c` can cover them.
- `PLAN.md` is updated in the last task.

## Review Focus

1. A `Colour_ZX(Axes)` setting (the reversed spelling of the suffix) reaches the XZ Plot like `Colour_XZ(Axes)` does, in all four attribute functions (Task 1 test, both spellings).
2. `Norm(2)` set to a value and `Norm(1)` left unset: after a round trip through `astToString`/`astFromString`, `astTest(copy, "Norm(2)")` is true and `astTest(copy, "Norm(1)")` is false (Task 2 test).
3. `Norm(1)` set and then cleared: the dump has no `Norm1` card and the copy reports it unset (Task 2 test).
4. Text containing `<`, `>`, `&` and `"` in both SVGs stays a well-formed document and shows the characters (Task 3 tests).
5. With erase on, an empty text writes no polygon and no `<text>`, and in 3D a text whose box has an unprojectable corner writes neither (Task 5 tests).

---

### Task 1: Plane suffixes reach the Plot they name

**Files:**
- Modify: `src/plot3d.c` (`ClearAttrib` ~2396, `GetAttrib` ~3435, `SetAttrib` ~5831, `TestAttrib` ~6744; `History`)
- Create: `ast_tester/testplot3dattr.c`; modify `ast_tester/CMakeLists.txt` (`ast_add_test(testplot3dattr ...)` with the same libraries as `testplot3dlog`)
- Modify: `ast_tester/fixtures/plot3d/expected/planes.log`, `planes.dump` (regenerated), `ast_tester/fixtures/plot3d/cases.txt` (the `planes` comment)

**Interfaces:**
- Produces `ast_tester/testplot3dattr.c`, a program with `static int nfail` and one `static void test_<name>( void )` per check, in the style of `testgrf3dlog.c`, built with C11; Task 2 adds to it.
- Produces `static const char *plot_section( const char *dump, const char *plane )` in that program: the text of the dump between `<plane> =` (`PlotXY`, `PlotXZ` or `PlotYZ`) and its ` End Plot`, for the checks below.

- [ ] **Step 1: Write the failing test** `test_plane_suffixes` in `testplot3dattr.c`: build `astPlot3D( astFrame( 3, " " ), gbox, bbox, " " )` with `gbox` `{ 0, 0, 0, 1, 1, 1 }` and `bbox` `{ 0.5, 0.5, 0.5, 10.5, 10.5, 10.5 }`; `astSet( p, "Colour_XZ(Border)=3" )`; `dump = astToString( p )`; assert `plot_section( dump, "PlotXZ" )` contains the Border element's colour card (`plot.c`'s `Dump` writes `Col%d` with the element id plus one; `AST__BORDER_ID` is 0 in `plot.h`, so the card is `Col1`) with value 3, and `plot_section( dump, "PlotYZ" )` and `( ..., "PlotXY" )` do not; `astClear( p, "Colour_ZX(Border)" )`, dump again and assert no section has the card; `astSet( p, "Width_YZ(Border)=2" )` and assert only `PlotYZ` has the `Width%d` card; `astGetD( p, "Width_YZ(Border)" )` is 2 and `astGetD( p, "Width_XZ(Border)" )` is 1; `astTest( p, "Width_ZY(Border)" )` is true and `astTest( p, "Width_XZ(Border)" )` false. The single element `Border` is used rather than the group `Axes` so that `astTest` has one answer.
- [ ] **Step 2: Register and run** `ctest --test-dir build-dev -R testplot3dattr --output-on-failure` — Expected: FAIL (the `Col` card is in `PlotYZ`).
- [ ] **Step 3: Fix the four routings**: in each of the four functions, `"xz"`/`"zx"` selects `this->plotxz` and `"yz"`/`"zy"` selects `this->plotyz`. `History` entry: "Route the `_XZ` and `_YZ` attribute suffixes to the Plots they name; they were swapped."
- [ ] **Step 4: Run** the Step 2 command — Expected: PASS; `build-warn` compiles `testplot3dattr.c` without warnings.
- [ ] **Step 5: Regenerate `planes.log` and `planes.dump`** with the `build-dev` `testplot3dlog` and the `planes` row's arguments; read `planes.log` once: `COLOUR=2.0000` now precedes the `G3DLine` calls whose points have constant x (the YZ plane), and `WIDTH=2.0000` those with constant y (the XZ plane). Reword the `planes` comment in `cases.txt` to say which plane each suffix colours.
- [ ] **Step 6: Run** `ctest --test-dir build-dev -R 'plot3dlog|testplot3dattr' --output-on-failure` — Expected: PASS.
- [ ] **Step 7: Commit** — `plot3d: route the _XZ and _YZ attribute suffixes to the Plots they name`

### Task 2: `Norm` survives a dump, and `Equal` compares it

**Files:**
- Modify: `src/plot3d.c` (`Dump` ~7631, `Equal` ~2830; `History`)
- Modify: `ast_tester/testplot3dattr.c`
- Modify: `ast_tester/fixtures/plot3d/expected/norm.dump`, `svg_behind.dump` (regenerated)

**Interfaces:**
- Consumes Task 1's program.
- `Equal` compares, after the inner Plots, `TestNorm` and `GetNorm` for each of the three axes, so two Plot3Ds that differ in whether or in what `Norm` is set are unequal.

- [ ] **Step 1: Write the failing tests** in `testplot3dattr.c`: `test_norm_round_trip`: `astSet( p, "Norm(2)=0.5" )`, `copy = astFromString( astToString( p ) )`; assert `astEqual( p, copy )`, `astTest( copy, "Norm(2)" )` true with `astGetD` 0.5, `astTest( copy, "Norm(1)" )` false; then `astSet( p, "Norm(1)=1" ); astClear( p, "Norm(1)" )`, dump again, assert the dump has no `Norm1` and the new copy reports `Norm(1)` unset. `test_equal_sees_norm`: two Plot3Ds alike but for `Norm(3)=0` on one: `astEqual` is 0.
- [ ] **Step 2: Run** `ctest --test-dir build-dev -R testplot3dattr --output-on-failure` — Expected: FAIL (`astTest( copy, "Norm(2)" )` is false; `astEqual` is 1).
- [ ] **Step 3: Fix `Dump`** as `RootCorner` is written: `set = TestNorm( this, axis, status ); dval = set ? GetNorm( this, axis, status ) : astGetNorm( this, axis ); helpful = ( dval != -DBL_MAX ); astWriteDouble( channel, key, set, helpful, dval, "Text plane normal vector" )`. **Fix `Equal`**: after the three `astEqual` calls, `result` also requires, for each axis, `TestNorm( this, axis ) == TestNorm( that, axis )` and, when set, `GetNorm( this, axis ) == GetNorm( that, axis )`. `History` entry for both.
- [ ] **Step 4: Run** the Step 2 command — Expected: PASS.
- [ ] **Step 5: Regenerate `norm.dump` and `svg_behind.dump`**; read each once: `Norm1 = 1`, `Norm2 = 1`, `Norm3 = 0` cards in `norm.dump` and `Norm1 = 0`, `Norm2 = 0`, `Norm3 = 1` in `svg_behind.dump`, nothing else changed.
- [ ] **Step 6: Run** `ctest --test-dir build-dev -R 'plot3dlog|testplot3dattr|testloaderhardening|testcorruptinput' --output-on-failure` — Expected: PASS.
- [ ] **Step 7: Commit** — `plot3d: write a set Norm into a dump and compare Norm in Equal`

### Task 3: Escaped text in both SVGs

**Files:**
- Modify: `src/grf_log.c` (`astGText`; `History`), `src/grf3d_log.c` (`SvgText`; `History`)
- Create: `ast_tester/testgrflog.c` (the 2D module's unit test, modelled on `testgrf3dlog.c`: `tmpfile()` log and SVG, `next_svg`, `expect_svg`, `expect_contains`); modify `ast_tester/CMakeLists.txt` (`ast_add_test(testgrflog NO_DEFAULT_GRF_LIBS EXTRA_LIBS <whole-archive ast_grf_log-static>)`, include `src`)
- Modify: `ast_tester/testgrf3dlog.c`

**Interfaces:**
- Produces `static void SvgEscaped( FILE *fp, const char *text )` in each module (two copies, since a programme links both modules), writing `text` with `&` as `&amp;`, `<` as `&lt;`, `>` as `&gt;` and `"` as `&quot;`, exactly the Rust `xml_escape`.
- Produces `ast_tester/testgrflog.c`; Tasks 4 and 5 add to it.

- [ ] **Step 1: Write the failing tests**: in `testgrflog.c`, `test_svg_text_escaped`: `astGrfLogSetSvg` on a `tmpfile()`, skip the three header lines, `astGText( "a<b & \"c\">d", 0.5f, 0.5f, "CC", 0.0f, 1.0f )`, and the next SVG line contains `>a&lt;b &amp; &quot;c&quot;&gt;d</text>`. In `testgrf3dlog.c` `test_svg`, after a camera is set, the same text through `astG3DText` with ref `(0.5,0.5,0.5)`, up `(0,1,0)`, norm `(0,0,1)` gives the same escaped content.
- [ ] **Step 2: Run** `ctest --test-dir build-dev -R 'testgrflog|testgrf3dlog' --output-on-failure` — Expected: `testgrflog` fails to configure (no programme), then FAIL on the raw `<`.
- [ ] **Step 3: Implement** `SvgEscaped` in both modules and use it for the text content of `<text>`. `History` entries.
- [ ] **Step 4: Run** the Step 2 command and `ctest --test-dir build-dev -R 'grid_|plot3dlog' --output-on-failure` — Expected: PASS; no reference changes (no reference SVG's text holds those characters: `rg -o '>[^<]*[&<>][^<]*</text>' ast_tester/fixtures -g '*.svg'` finds nothing before and after).
- [ ] **Step 5: Commit** — `grf_log, grf3d_log: escape text in the SVG pictures`

### Task 4: The 2D SVG turns text the right way, in whole degrees

**Files:**
- Modify: `src/grf_log.c` (`astGText`; `History`)
- Modify: `ast_tester/testgrflog.c`
- Modify: `ast_tester/fixtures/plot/expected/*.svg` (the twenty references, regenerated)

**Interfaces:**
- `astGText` writes `transform="rotate(%d,%d,%d)"` with the angle `(int) round( atan2( upx, upy ) * R2D )` when it is not 0, in whole degrees as `grf3d_log.c` writes.

- [ ] **Step 1: Write the failing test** `test_svg_text_rotation` in `testgrflog.c`: up `(0,1)` gives a `<text` line with no `transform`; up `(-1,0)` gives ` transform="rotate(-90,`; up `(1,0)` gives `rotate(90,`; up `(0.5,0.866)` gives `rotate(30,`; up `(-0.0349, 0.9994)` (2 degrees) gives `rotate(-2,`, which the 5-degree steps cannot.
- [ ] **Step 2: Run** `ctest --test-dir build-dev -R testgrflog --output-on-failure` — Expected: FAIL (`rotate(90,` for the upward text; `rotate(-5,` for 2 degrees).
- [ ] **Step 3: Implement** the angle as in Interfaces; remove the 5-degree snapping. `History` entry: "Turn SVG text clockwise by `atan2(upx, upy)` degrees, as SVG's rotate is clockwise; the sign was reversed and the angle snapped to 5-degree steps."
- [ ] **Step 4: Run** the Step 2 command — Expected: PASS. Run `ctest --test-dir build-dev -R 'grid_' --output-on-failure` — Expected: FAIL on the `<text>` comparison for every case with turned text.
- [ ] **Step 5: Regenerate the twenty `fixtures/plot/expected/*.svg`** with the `build-dev` `testgrid`; read `aitoff.svg` and one case with upward axis labels once: rotated labels now read upwards; unrotated `<text>` elements are byte-identical to before (`diff` of each file shows only `transform` attributes changing).
- [ ] **Step 6: Run** `ctest --test-dir build-dev -R 'grid_|testgrflog' --output-on-failure` — Expected: PASS.
- [ ] **Step 7: Commit** — `grf_log: turn SVG text the right way, in whole degrees`

### Task 5: Optional blanking under text

**Files:**
- Modify: `src/grf_log.h`, `src/grf_log.c` (`astGrfLogInit`, `astGTxExt`, `astGText`; `History`), `src/grf3d_log.h`, `src/grf3d_log.c` (`astGrf3DLogInit`, `astG3DTxExt`, `SvgText`; `History`)
- Modify: `ast_tester/testgrflog.c`, `ast_tester/testgrf3dlog.c`
- Modify: `ast_tester/testgrid.c` (`--erase`), `ast_tester/testplot3dlog.c` (`--erase`), `cmake/run_plot3dlog_test.cmake` and `ast_tester/CMakeLists.txt` (an `ERASE` field), `ast_tester/fixtures/plot3d/cases.txt` (a new `svg_erase` row), `ast_tester/fixtures/plot3d/expected/svg_erase.{log,dump}` and the committed `svg_erase.svg` (`DIST_MANIFEST` already names `plot3d/expected/*`)

**Interfaces:**
- Produces `void astGrfLogSetSvgErase( int erase )` and `void astGrf3DLogSetSvgErase( int erase )`: when non-zero, each later `astGText`/`astG3DText` that draws into the SVG first writes `<polygon fill="black" points="x1,y1 x2,y2 x3,y3 x4,y4 "/>\n` with the four corners of the text's box in the order `astGTxExt`/`astG3DTxExt` return them, as integer page pixels through `SvgX`/`SvgY` (3D: projected through the camera first), with a trailing space before the closing quote exactly as the Rust `SvgGrf` writes it. Default 0; reset to 0 by `astGrfLogInit`/`astGrf3DLogInit` like the attributes.
- Produces `static int TextBox( ... )` in each module: the box computation moved out of `astGTxExt`/`astG3DTxExt` so the text function calls the same arithmetic; the extent functions' results are unchanged.
- `testgrid --erase` and `testplot3dlog --erase` call the setter after `SetSvg`; `cases.txt` gains an optional ninth field `erase` (blank or `1`) for the 3D cases.

- [ ] **Step 1: Write the failing tests**: `testgrflog.c` `test_svg_erase`: with erase on, `astGText( "ab", 0.5f, 0.5f, "BL", 0.0f, 1.0f )` writes a `<polygon fill="black" points="` line whose four pairs equal `SvgX`/`SvgY` of the corners `astGTxExt` returns for the same call, then the `<text` line; with erase off, no polygon; empty text writes nothing. `testgrf3dlog.c`: the same through the camera of `test_svg`, plus a text whose reference point is in the eye's plane (perspective, `w == 0`) writes neither element.
- [ ] **Step 2: Run** `ctest --test-dir build-dev -R 'testgrflog|testgrf3dlog' --output-on-failure` — Expected: FAIL (no such functions).
- [ ] **Step 3: Implement** the setters, `TextBox` in each module, and the polygon in `astGText` and `SvgText`; `--erase` in the two programmes; the `ERASE` field in the CMake function and script. `History` entries.
- [ ] **Step 4: Run** the Step 2 command — Expected: PASS. Run `ctest --test-dir build-dev -R 'grid_|plot3dlog' --output-on-failure` — Expected: PASS (nothing erases by default).
- [ ] **Step 5: Add the `svg_erase` case** to `cases.txt`: `test1`'s input, box and bbox, action `grid`, camera `auto`, erase `1`, with a comment saying it exists for the eye and for the Rust port's comparator; generate its log, dump and SVG with the `build-dev` binary; read the SVG once: a `<polygon` precedes each `<text`, and the log equals `test1.log` (erasing is not a graphics call).
- [ ] **Step 6: Run** `ctest --test-dir build-dev -R 'plot3dlog' --output-on-failure` — Expected: PASS, 27 cases.
- [ ] **Step 7: Commit** — `grf_log, grf3d_log: blank the box under SVG text on request`

### Task 6: Record

**Files:**
- Modify: `PLAN.md` (Batch 15: the fixes, `testplot3dattr`, `testgrflog`, the 27th case), `newsfragments/<PR>.bugfix` (Task 1), `newsfragments/<PR>.serialisation` (Task 2), `newsfragments/<PR>.build` (Tasks 3 to 5, the logging modules' SVG), `docs/superpowers/plans/2026-11-29-plot3d-oracle-fixes.md` (status line)

- [ ] **Step 1: Write the fragments**, one paragraph each in the README's form: what was wrong and what happens now, naming `astSet`/`astGet` plane suffixes, `Norm`, and the logging modules' SVG.
- [ ] **Step 2: Update `PLAN.md`** and this plan's status.
- [ ] **Step 3: Run** `ctest --test-dir build-dev --output-on-failure` — Expected: PASS.
- [ ] **Step 4: Commit** — `docs: record the Plot3D oracle fixes and the logging SVG improvements`

## Considered and not proposed

- **PGPLOT-like page geometry and font metrics** (the Rust `SvgOptions::equal_aspect`: a centred square inside a four-character margin, Helvetica widths for text extents). It changes Plot's layout, needs a font width table in C, and the logging modules exist to be simple; a Rust-only page setting.
- **A Unicode minus sign** (the Rust `GrfCap::Unicode`): a new `grf.h` capability and a `plot.c` change, a library behaviour rather than an SVG detail; propose separately if wanted.
- **Depth sorting in the 3D SVG**: the C draws call by call by design (`2026-11-22-grf3d-log.md`, "Out of scope").

## Downstream

After this merges, the Rust port moves its pin, re-mirrors `fixtures/plot3d/` (`planes`, `norm`, `svg_behind`, the new `svg_erase`) and the twenty `fixtures/plot/expected/*.svg`, makes `SvgGrf`'s default rotation follow the fixed C, closes its quirks entry on unescaped SVG text, and adds the erase polygon to its byte-for-byte comparison with `grf_log.c`.
