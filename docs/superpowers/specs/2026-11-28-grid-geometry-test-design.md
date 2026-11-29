# Grid geometry test: design

Date: 2026-11-28.
Status: for approval (revised after the builder check and the projection sweep spike).
Branch: new branch off `grid-gap-hops` (the fix for issue #114, PR #115), which is the known-green baseline for the twenty `cases.txt` plots.

## Intent

Issue #114 showed `Crv` in `src/plot.c` drawing a straight line across the gap between two HPX facets.
Nothing in the test suite could see it.
The `grid_<name>` tests compare only the `<text>` elements of the SVG that `testgrid` writes, because macOS and Linux segment the curves differently, so the polyline geometry has never been gated.
Only the Plot3D logs are compared byte for byte, and they do not cover 2-D grids.

This work adds a test that judges the drawn grid against the Mapping itself rather than against a stored picture.
It is platform independent by construction.
A prototype (`build-review/tolcheck/`) flags exactly the two hops master draws in the `hpx` and `tsc` fixtures while passing all twenty `cases.txt` plots on the fix branch.

It also widens what is drawn: every projection the WcsMap class supports, in a native and a rotated grid, at an equatorial and an oblique reference point, because seams and gaps are where curve drawing goes wrong and today only HPX, TSC and COBE exercise them.
A throwaway run of the prototype over that sweep (122 rows) found two further hops that the #114 fix does not catch, and this work fixes the cause in `Crv` on the same branch, so that the new test starts green everywhere.

## Goals

- Fail CI when any drawn grid segment lies more than 0.75 Tol from the curve the Mapping defines.
  This is the gate.
  It must fail on master's `plot.c` for the `hpx` and `tsc` fixtures.
- Report where a grid line stops being drawn although it is visible, and where a gap multiple between two drawn lines has no line.
  Gate on this where it is known clean (the `cases.txt` plots); report it on the sweep until each row has been looked at.
- Draw every projection in `PrjInfo` in `src/wcsmap.c`, with a Galactic (native) grid and an FK5 grid, at `CRVAL = (0, 0)` and at an oblique `CRVAL`.
- Fix `Crv` so that a chord it accepts is checked against the Mapping, closing the hop path the #114 fix left open.
- One ctest per case, so a failure names its case and the cases run in parallel.
- Work in both build systems: CMake (ctest) and Starlink autotools (`make check`, TAP).

## Non-goals

- Plot3D, `astCurve`, `astPolyCurve`, `astGenCurve`, `astRegionOutline` as test subjects.
  They share `Crv`, so the fix reaches them; testing them directly is a later step.
- The border (`astBorder`): it follows the edge of the valid region, not a curve of constant coordinate.
  The test draws with `Border=0`.
- Label text, label and tick placement, the choice of gap: the existing text comparison keeps that job.
- Correctness of the Mapping itself: WcsMap and wcslib tests keep that job.
- Tol values other than those already in `cases.txt` (default 0.01 for the sweep).
- Rendering to bitmaps or any dependence on PLplot or another graphics library.
- Cross-validation against wcslib's PGSBOX: a candidate follow-up, see the end of this document.

## Anti-goals

- A gate that fails on one platform and passes on another because the vertices moved.
- A test that passes when a hop across a gap is drawn.
- Stored geometry references of any kind.
- Retuning a sweep header until it passes, when the failure is the library's.

## Constraints

- C99 code using only the public API in `ast.h`, as the other converted tests do.
  Linked like `testgridgap`: `libast`, `ast_err`, `ast_grf_log` and `ast_grf3d` whole-archive, no default grf libraries.
  In `ast_tester/Makefile.am` the `_LDADD` must start with `$(AST_PLUGIN_KEEP)`, or `-dead_strip_dylibs` on macOS drops the satellite dylibs and the program segfaults.
- No new compiler warnings with `-DAST_ENABLE_WARNINGS=ON`; clean under AddressSanitizer and UndefinedBehaviorSanitizer; build with `-DAST_C_STANDARD=11`.
- British spelling in code, comments, fixtures and documentation.
- `src/plot.c` changes carry a prologue history entry.
- News fragments: one of type `bugfix` for the `Crv` change and one of type `build` for the test; a `PLAN.md` entry; an `ast_tester/README` note; a `DIST_MANIFEST` entry for every new fixture path.
- New fixtures stay small: each generated header is about a dozen cards.
- The checks must tolerate the places where a curve of constant coordinate is legitimately not a simple curve: coordinate singularities (the pole of a sky frame, the origin of a polar grid), the limb of a projection (the orthographic meridians at ±90°, the NCP equator), face and facet edges where the inverse mapping may land on either side, interior-labelling axes drawn at values that are not gap multiples, and the outermost grid lines whose presence is the Plot's own range decision.

## Approaches considered

1. **A new table-driven program, `testgridgeom`** (chosen).
   Mirrors `testgrid`'s Plot setup, registers a `Line` function through `astGrfSet`, runs the checks, exits non-zero on a gate failure.
   CMake adds one ctest per row of a table; autotools runs the same rows from a `.tap` script.
   Trade-off: one more program and fixture family, but the gate is separable, failures are attributable, and the generated headers are plain fixtures other tests can reuse.
2. **Fold the check into `testgrid`.**
   One run per case for smoke, labels and geometry.
   Rejected: the geometry check needs `Border=0` and a `Line` callback that would have to forward to `grf_log` to keep the SVG; a label diff and a geometry failure would come out of the same test; and the sweep rows would feed the label test with no reference.
3. **Build headers in C at test time** from a table of codes and parameters, with no committed header files.
   Rejected: what is tested would live in C rather than in a fixture someone can read, diff and reuse.

## What the sweep spike found

The prototype was run over 122 rows (31 projection codes, two reference points, two grid systems) against the fix branch.
115 rows are clean on both checks.
The rest:

- `hpx-obl-fk5`: an FK5 meridian hops 4.2 Tol across a facet gap, residual 2.1 Tol.
  `hpx-obl-galactic`: a parallel hops 1.6 Tol, residual 0.76 Tol.
  Both hops are about as long as the neighbouring segments, so `Crv`'s angle and scale tests see nothing and the #114 fix, which only guards the mean-length shortcut, does not apply.
  These are library defects and are fixed on this branch (below).
- `zpn-galactic`: the spike's ZPN polynomial had a non-zero constant term, which wcslib reads in radians, so the native pole became a hole 2.9° across and the lines through the reference point were chorded across it.
  Same mechanism, same fix; the header was unrealistic and the sweep uses a conventional polynomial instead.
- Legitimate residuals reach 0.46 Tol (XPH) on honestly curved chords, higher than the 0.16 Tol seen on the twenty `cases.txt` plots.
  `Crv`'s own acceptance bound on lateral deviation is tol/√2 = 0.707 Tol (`Crv_limit = 0.5*tol*tol`), so the gate is set just above it.
- `sin-galactic` (meridians at ±90°) and `ncp-obl-galactic` (the equator) report coverage gaps: these lines lie exactly on the projection limb, where the Plot can only draw fragments.
  The coverage check gains an exclusion for them.
- `cop-obl-galactic` had parallels at 60° and 80° but none at 70°, although 46 Tol of it would be visible.
  The investigation found two things.
  The spike's conic headers were not oblique: with theta_a equal to the oblique CRVAL2 of 45 the native pole coincides with the Galactic pole, which the parameters above now avoid.
  And the omission itself is in tick selection: `FindMajTicks` takes its major values from a sample of the axis values over the plotting area, and a small closed grid line can fall in a hole of that sample, so it gets no tick and no line (recorded as an issue draft in the branch history; it does not occur with the corrected header).

## Design

### The library change: `Crv` validates the chords it accepts

`Crv` decides that a segment between two tabulated points can be drawn straight from the angle between it and its neighbour, the ratio of their lengths, and (after #115) a total-length shortcut for short segments only.
None of these looks at the Mapping between the two points, so a hop across a gap that happens to match its neighbours in length and direction is drawn.

The change: before a segment is accepted as straight, `Crv` maps the curve at the parameter midpoint of the segment and requires that point to lie within `sqrt(Crv_limit)` (tol/√2, the bound the angle test already uses) of the chord; otherwise the segment is treated exactly as one that failed the angle test (not drawn straight, and its predecessor likewise, so that it is subdivided or, when subdivision has stopped, treated as a discontinuity).
Only segments longer than `2*sqrt(Crv_limit)` need the check: a shorter chord cannot be farther than the bound from any point between its ends.
The midpoints are mapped in one batched call to `Crv_map` per `Crv` invocation, alongside the existing points, so the cost is a fraction of the current transformations and zero at the deepest recursion levels where segments are short.
A midpoint that maps to a bad position counts as a failed check.

The 2018 purpose of the shortcut (no runaway subdivision on jagged Moc boundaries) is preserved: the shortcut path is unchanged, and the check only rejects chords whose midpoint is off the chord or lands near one of its ends.
A Moc boundary is sampled uniformly per mesh edge, so a chord spanning cells of different orders has a lopsided midpoint and gets one more level of subdivision: a circle of radius 0.3° at order 14 is drawn with about 16% more segments, still as one polyline, while orders 10 and 12 are unchanged.
The prologue history entry and the `bugfix` news fragment describe the user-visible effect: a grid line is no longer drawn straight across a gap or hole in the projection that is about as wide as the surrounding segments.

Verification of the library change: the two oblique HPX rows and the conventional ZPN row pass the gate; all twenty `cases.txt` rows and the rest of the sweep still pass; the Plot3D log fixtures (`plot3dlog_*`, compared byte for byte) and the SVG text comparisons are rerun, and any fixture whose curves legitimately moved is regenerated with a note in the commit; the Moc outline probe from the #115 review gives the same segment counts.

### The program: `ast_tester/testgridgeom.c`

Command line, matching `testgrid` so the same style of table drives both:

```
testgridgeom NAME HEAD ATTR FATTR LEVEL [XLO YLO XHI YHI]
```

`NAME` is used in messages.
`HEAD` is a file of FITS cards.
`ATTR` is applied to the Plot with `astSet`; `FATTR` is passed to `astFitsChan` as its attribute string (so `carlin=1` reaches the FitsChan), exactly as `testgrid` does.
`LEVEL` is `gate`, `residual` or `report` and decides which checks can fail the run (below).
The box, when given, is the pixel box; otherwise it comes from `NAXIS1` and `NAXIS2` as in `testgrid`.
An empty attribute column is passed as a single space, as the existing drivers do.

Setup is copied from `testgrid`: FitsChan with `FATTR`, cards read line by line, `astRead`, graphics box `0.1 .. 0.9` on both axes with the same aspect-ratio correction, `astPlot( fs, gbox, pbox, "title=A FITS test" )`, `astSet( plot, ATTR )`.
Then the test sets `Grf=1,Border=0` and registers its `Line` function; every other graphics function falls back to the linked `grf_log` module, which writes nothing unless initialised.
`astGrid` is called once.

The `Line` function records every polyline at float precision.
The Plot's polyline buffer grows without flushing (`Apoly` uses `astGrow`), so each polyline the function receives is one continuous piece of a curve between a pen-down and a pen-up, and polyline boundaries can be trusted as geometric events.

Graphics distances are measured in units of `tolg = Tol * max( width, height )` of the graphics box, with `Tol` read from the Plot after `astGrid` (so `cases.txt` rows that set `tol=0.001` are judged at their own tolerance).

### Check A: every drawn segment lies on its grid line (the gate)

For each segment of each polyline whose length is at least 0.25 tolg:

1. Map both endpoints and the midpoint to the current Frame with `astTran2( plot, ..., 1, ... )`.
   If either endpoint is bad the segment is counted as unmapped and skipped.
2. For each axis in turn, assume the segment lies on the line along which that axis is constant.
   The line's value is read from one endpoint, chosen as the one whose value agrees better with the value at the midpoint; the midpoint's value is used only for this choice, never as the value itself.
   An endpoint may sit on a coordinate singularity where the other axis is undefined (the origin of a polar grid), and the midpoint of a chord is itself off the curve by up to Tol, so neither can be used alone.
   If the midpoint is bad, the mean of the endpoint values through `astAxDistance` is used.
3. Sample the line at `NSUB + 1 = 9` equally spaced values of the other axis between the endpoint values (the difference taken with `astAxDistance`, so a longitude goes the short way round), map the samples back to graphics coordinates with `astTran2( plot, ..., 0, ... )`, and require the first and last sample to land within 0.25 tolg of the endpoints.
   A hypothesis whose endpoints do not round-trip says nothing and is dropped.
   A segment for which both hypotheses are dropped is counted as singular and skipped.
4. The residual is the distance from the segment's midpoint to the polyline through the samples, with two rules.
   A sub-chord longer than five times the median sub-chord and longer than 0.25 tolg is a jump in the mapping (the gap between facets): the curve does not run along it, so the midpoint is measured to that chord's end points instead of to the chord.
   Without this rule the chord across the gap lies along the hop and every hop scores zero.
   A bad sample likewise breaks the sampled curve into pieces; it is not a failure on its own, because a line grazing a projection limb produces bad samples by rounding, while a real hop over an invalid region still fails on distance.
5. The segment's residual is the smaller of the two hypotheses.
   When both pass, the axis is chosen by endpoint spread (the axis that changes less across the segment), since a short segment fits both lines.
   If the chosen axis still changes by more than a tenth of the other, the segment is ambiguous: its residual counts, but it does not vote for a line in check B.
6. The case fails if any residual exceeds `KRES = 0.75` tolg.

Rationale for 0.75: `Crv` itself accepts a lateral deviation of up to tol/√2 = 0.707 Tol, so a correctly working `Crv` never produces a residual above that; the sweep's largest legitimate residual is 0.46 Tol; master's `tsc` hop scores 1.0 and its `hpx` hop 2.3; the branch's oblique HPX hops score 0.76 and 2.1.
The constants `NSUB`, `KRES`, the tiny-segment limit, the round-trip limit and the jump rule are `#define`s documented in the prologue with these numbers.

### Check B: every grid line is drawn where it is visible

Only when the Plot's `Grid` attribute is on (read after `astGrid`, so the default applies).

Preparation:

- Segments too short, unmapped, singular or ambiguous to classify inherit the axis and value of the nearest classified segment in the same polyline, so a whole drawn polyline counts for its line.
- Per axis, the values of all classified segments are sorted and split into clusters where consecutive values differ by more than a thousandth of the span; each cluster is represented by its median; clusters the axis treats as equal (a longitude seen on both sides of the wrap, through `astAxDistance`) are merged.
- Each cluster's support is the total drawn length of its own segments, and, separately, the longest such total within a single polyline.
  A cluster is a *line* when that longest own-polyline support is at least `linemin = max( 5 tolg, 2.5 × 0.015 × max( width, height ) )`, that is a couple of major tick lengths (the Plot's used `MajTickLen` reads back as zero after `astGrid`, so the default 0.015 is used), and, when the axis has linear ticks and the Plot's used `Gap(axis)` is known, when its value is a multiple of that gap.
  Anything else is tick marks or an interior-labelling axis.
- The range of each axis over the plotting area comes from mapping a 61 × 61 grid of graphics positions to the current Frame, with no extension beyond what is seen (an extension produces samples at negative radius in a polar grid).
  For a SkyFrame the latitude range is clamped to ±90° and a longitude range wider than half a turn becomes the full circle.

Coverage of each line:

- Sample the line at `NCOV = 3000` values of the other axis across its range, map to graphics, and consider the samples that are good and inside the graphics box by a margin of 1.5 tolg.
- Leave out a sample next to a jump in the mapping (a step to a neighbour more than five times the median step).
- Leave out a sample on a boundary of the projection: the points at the line's value ± ε map more than five times the median step apart, or one of them is bad, for two values of ε, a tiny one (1e-6 in axis units: a meridian on a cube-face edge is drawn on whichever face the Plot's own samples fell) and one that moves about 2 tolg in graphics space (estimated from the local sample spacing: a line on the limb of an orthographic or NCP projection can only be drawn in fragments).
- A sample is uncovered when no segment *of that line* lies within `KCOV = 2` tolg of it; the search uses a bucket grid over the plotting area with cells no smaller than 2 tolg.
  Restricting to the line's own segments is what stops crossing lines from masking a gap.
- Consecutive uncovered samples form a run measured as graphics length.
  A line with a run longer than `KRUN = 3` tolg is reported, with its value, the counts and the run length.

Missing lines:

- For each axis with linear ticks and a known gap, every multiple of the gap strictly between the lowest and highest line found on that axis (not applied to a longitude axis whose lines span more than half a turn) should have a line.
  If it has none, the would-be line is sampled as above; when more than twenty samples are visible and the visible length is at least `linemin`, the line is reported missing.
  Multiples beyond the outermost lines are the Plot's range decision and are not judged.
  Where a grid line exists the Plot draws no separate major tick, so a wholly dropped line leaves no tick to compare against; this rule is what catches it.

### Levels

`LEVEL` decides what fails the run:

| Level | Check A | Check B |
| --- | --- | --- |
| `gate` | fails | fails |
| `residual` | fails | reports |
| `report` | reports | reports |

`report` exists for a row whose failure is a known library defect with an open issue: the row keeps running and its output stays visible.
At the end of this work no row is at `report`, because the defects the spike found are fixed on this branch; the level stays available for the future.

### Output

One summary line per case on stdout, in a fixed order of fields: segments, classified, tiny, unmapped, singular, ambiguous, worst residual in tolg, flagged, lines per axis, gaps, worst run, missing.
Before it, at most a dozen detail lines naming the offending segments (graphics coordinates, length and residual in tolg, the fitted line's axis and formatted value through `astFormat`) or lines (axis, value, counts, run length).
Exit status 0 on pass, 1 on a failure at the row's level, 2 on a setup failure (file not found, no FrameSet, AST error).

Two environment variables for development only, both documented in the prologue and off by default: `GRIDGEOM_DEBUG` prints the clusters per axis and the first uncovered samples of the first reported line; `GRIDGEOM_DROP` removes the longest polyline from the record before checking, which is the self-test that check B can see a dropped line.

### The table and the fixtures

One table drives the test: `fixtures/plot/geometry.txt`, pipe-delimited in the format `ast_read_test_data` already parses, with fields `name | head | attr | fattr | box | level`.
It holds:

1. One row for each of the twenty `cases.txt` plots, with the same `head`, `attr`, `fattr` and `box` values and a comment saying they mirror `cases.txt`, all at level `gate`.
   Duplicating these few rows is accepted so that there is one table, one schema and one place for any per-row exception.
2. The sweep rows, at level `residual` to start with; a row is promoted to `gate` once its check B output has been read and found clean on this platform and on the FMA build.

Generated headers live in `fixtures/plot/proj/`, named `<code>.head` and `<code>-oblique.head`, written by a new program `ast_tester/gen_proj_heads.c` that is built as a check program (like `gen_keymap_mapsz`) but not run as a test.
The headers are committed; the generator exists so they can be regenerated or extended reproducibly.
Each header carries `NAXIS1`, `NAXIS2`, `CTYPE1 = 'GLON-<code>'`, `CTYPE2 = 'GLAT-<code>'`, `CRVAL1`, `CRVAL2`, `CRPIX1`, `CRPIX2`, `CDELT1`, `CDELT2` and the `PV2_m` cards the projection needs.

Projections and their layout (all confirmed to read and draw in the spike):

| Family | Codes | Image | Parameters |
| --- | --- | --- | --- |
| Zenithal | AZP, SZP, TAN, STG, SIN, ARC, ZPN, ZEA, AIR, NCP, TPN | 400 × 400 px, 0.3°/px, a 120° field centred on the reference point | AZP mu=2, gamma=30; SZP mu=2, phi_c=180, theta_c=60; SIN xi=eta=0; ZPN a conventional polynomial with p0 = 0, p1 = 1 and a small cubic term (as in `wcsconv/inputs/zpn.head`), not the wcslib test polynomial; AIR theta_b=45; TPN PV1_1 = PV2_1 = 1 with cubic terms of 1e-6 |
| Cylindrical | CYP, CEA, CAR, MER | 800 × 400 px, 0.45°/px, the whole sphere (MER is clipped at the image edges) | CYP mu=1, lambda=1; CEA lambda=1 |
| Pseudo-cylindrical | SFL, GLS, PAR, MOL, AIT | 800 × 400 px, 0.45°/px | none |
| Conic | COP, COE, COD, COO | 800 × 400 px, 0.45°/px | theta_a=25, eta=15 (the reference point of a conic is at native latitude theta_a, so it must differ from the oblique CRVAL2 of 45 or the native pole coincides with the Galactic pole and the oblique header is not oblique) |
| Polyconic and Bonne | PCO, BON | 800 × 400 px, 0.45°/px | BON theta_1=25, for the same reason |
| Quad-cube | TSC, CSC, QSC | 800 × 600 px, 0.45°/px | none |
| HEALPix | HPX, XPH | 800 × 400 px, 0.45°/px (XPH 800 × 800) | HPX default H=4, K=3 |

The oblique variant of each header sets `CRVAL1 = 120`, `CRVAL2 = 45` and leaves `LONPOLE` at its default, which moves every seam relative to the Galactic grid.
NCP is undefined at a reference latitude of zero (FitsChan converts it to SIN with `PV2_2 = cot CRVAL2`), so it has only the oblique header.
GLS is FitsChan's alias for SFL and stays as a cheap check of that path.
Each header is drawn twice, with `Grid=1,System=Galactic` and with `Grid=1,System=FK5` in the `attr` column.
That is 61 headers and 122 rows, each taking a fraction of a second.

### Wiring

CMake (`ast_tester/CMakeLists.txt`):

- Build `testgridgeom` with `add_executable` and the same include, link (`ast`, `ast_err-static`, `ast_grf_log-static`, `ast_grf3d-static` whole-archive, `m`) and dev options as `testgridgap`, but without a default argument-less ctest.
- Build `gen_proj_heads` the way `gen_keymap_mapsz` is built.
- A function `add_gridgeom_test( NAME HEAD ATTR FATTR BOX LEVEL )` that adds `gridgeom_<name>` running the program directly in `${CMAKE_CURRENT_BINARY_DIR}` with the staged fixture paths, `ASAN_OPTIONS=detect_leaks=0` under sanitizers, and `ast_require_fixture` on the header.
  Loop it over `geometry.txt` with `ast_read_test_data( ... 6 )`.
- `DIST_MANIFEST` gains `plot/geometry.txt` and `plot/proj/*.head`.

Autotools (`ast_tester/Makefile.am`):

- `check_PROGRAMS += testgridgeom gen_proj_heads`, with `testgridgeom_LDADD = $(AST_PLUGIN_KEEP) @LIBPAL@ @LIBCMINPACK@ libast.la libast_grf_log.la libast_grf3d.la libast_err.la -lm`.
- `TESTS += test_gridgeom.tap`, a TAP producer modelled on `test_grid.tap` that runs the table, one `ok`/`not ok` per row, echoing the program's output as TAP comments on failure.
  Add it to `EXTRA_DIST`.

Documentation:

- `PLAN.md`: entries for `testgridgeom` and `gen_proj_heads` in the list of native C tests, in the style of the `testgridgap` entry.
- `ast_tester/README`: a paragraph on `plot/geometry.txt` and `plot/proj/`.
- `newsfragments/<PR>.bugfix` for the `Crv` change and `newsfragments/<PR>.build` for the test.
- The `cases.txt` header comment is unchanged; it already explains why polylines are not compared.

### Verification before the branch is finished

1. All `gridgeom_*` tests pass on the branch under `-DCMAKE_BUILD_TYPE=Debug -DAST_ENABLE_WARNINGS=ON -DAST_ENABLE_SANITIZERS=ON -DAST_C_STANDARD=11`, with no new warnings from the new or changed sources.
2. With master's `src/plot.c` swapped in and `libast` rebuilt, `gridgeom_hpx` and `gridgeom_tsc` fail on check A, and the oblique HPX sweep rows fail too; all other `cases.txt` rows still pass.
   Restore `plot.c` afterwards.
   This is the acceptance test for the gate and is recorded in the PR description.
3. `GRIDGEOM_DROP=1` on `car3`, `hpx`, `tsc` and `zpx` reports a gap or a missing line.
4. The whole table is also run on the FMA build (`build-fma`, which reproduces arm64 arithmetic) before any sweep row is promoted to `gate`.
5. The `.tap` script runs under `sh` and produces one result per row.
   Autotools cannot be bootstrapped locally; CI's `make check` jobs, including the macOS `-dead_strip_dylibs` job, are the check.
6. The full ctest suite passes (the known `ast_test` RPATH failure in this environment excepted), including the Plot3D log comparisons after the `Crv` change.
7. The Moc outline probe from the #115 review gives the same number of polylines before and after the `Crv` change, and segment counts that grow only where the boundary's cells change order (measured: order 14, radius 0.3°, 11792 to 13638; orders 10 and 12 unchanged).

## Considered and set aside: wcslib's PGSBOX as an independent tracer

Issue #114 was found by overlaying a wcslib-based grid (green) on AST's (red), which suggested wcslib's own grid drawer, PGSBOX, as a third-party validator.
PGSBOX (`pgsbox.f`, about 1,900 lines of Fortran, LGPL) draws through thirteen PGPLOT routines, all output primitives or viewport queries with equivalents in AST's grf interface, and takes its coordinate transformation from a user routine, NLFUNC, which an AST Mapping could implement.
So a C port drawing through `astGLine` and friends, with no PGPLOT at all, is feasible and its output would be captured by `grf_log` like any other.

It would not, however, validate what this work is about.
PGSBOX traces each grid line with a fixed number of steps in world coordinates (`NSTEP = 80`, adjusted to divide the gap) and joins consecutive samples with straight lines.
It has no test for a jump in pixel coordinates; the only discontinuity it knows of is the one its NLFUNC reports, and wcslib's `pgwcsl.c` reports only the native-longitude wrap at ±180°, which it splits at the boundary.
Across an HPX facet gap, a cube-face edge or a ZPN hole it would draw a chord of up to a step plus the gap, that is, it would hop more readily than AST's adaptive `Crv` does.
The green overlay in #114 therefore almost certainly came from a renderer with a pixel-jump test (CARTA's own or astropy's WCSAxes), not from PGSBOX.

What PGSBOX could still offer, a second opinion on which lines exist and how far they extend, from its 50 × 50 range sampling and nice-value gap selection, is weaker than what check B already derives from the Mapping directly.
A port is therefore not planned.
If an independent tracer is ever wanted as a cross-check, a fine fixed-step sampler of each line through the Mapping with a pixel-jump break is both simpler and stronger, and is essentially the sampler check B already contains.

## Left to the builder

- Exact PV values for the conventional ZPN and TPN headers, within the table above, so that every header reads and draws.
- The precise form of the `Crv` midpoint check: where in the per-segment loop it sits, how the midpoints are batched into the `Crv_map` call, and how a failed check is recorded so that the predecessor segment is also not drawn straight, following the pattern of the angle test.
- The estimate of the "2 tolg" perturbation for the limb exclusion.
- The wording of detail and summary lines, within the field order given.
- Internal structure of the program (the prototype at `build-review/tolcheck/tolcheck.c` is a working reference for every rule above, but is not written to the repository's standards and should be reorganised, not copied).
- Whether `gen_proj_heads` takes the output directory on its command line or writes to the current directory.
- The investigation of the missing 70° parallel in `cop-obl-galactic`: find why the Plot does not draw it; if it is a defect in `plot.c` with a contained fix, fix it on this branch and promote the row; otherwise record the finding as an issue and leave the row at `residual`.
