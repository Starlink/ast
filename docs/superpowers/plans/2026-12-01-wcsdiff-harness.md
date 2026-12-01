# Differential WCS Harness Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Compare wcslib (through astropy) against the AST transform oracle for every FITS header fixture, classify each header, and keep the classification under test.

**Architecture:** The generator gains one comment line per FrameSet forward section naming each output axis's kind and AST unit, spliced into the committed oracles. A Python script reads `headers.oracle`, re-reads each header with astropy, converts astropy's output into AST's units, compares forward world values, inverse pixels and validity masks, and classifies. A committed expectations file and a check mode make the classification a ctest, gated on astropy being importable.

**Tech Stack:** C99 (generator and utility), Python 3.11 with numpy and astropy (harness), unittest, CMake 3.24, ctest.

**Spec:** `docs/superpowers/specs/2026-12-01-wcsdiff-harness-design.md`

## Global Constraints

- Python 3.11 or later; the harness imports only the standard library, numpy and astropy.
- Pixel inputs in the oracle are FITS GRID coordinates (1-based): astropy is always called with `origin=1`.
- Metadata is added to oracle files only as lines beginning with `#`: `check_transform_oracle` and the Rust port skip those and nothing else.
- Sky axes are recorded in radians; astropy's degrees are converted to radians before any comparison.
- Thresholds: sky 1e-6 arcsec; other axes relative 1e-9; inverse pixels 1e-3 px; mask mismatches 0.
- Class precedence: `MISSING`, `NOMETA`, `NATIVE`, `WCSLIB_REJECT`, `AXES`, `UNITS`, `OFFSET`, `DIFF`, `MASK`, `AGREE`.
- Output rows sorted by fixture path; floats printed with `%.3g`; the harness writes only to stdout, the `--details` directory and the `--write-expected` file.
- British spelling in code comments, docstrings, README text and the expectations file.
- C changes compile without new warnings in `build-dev` (`-DAST_ENABLE_WARNINGS=ON -DAST_ENABLE_SANITIZERS=ON`) and pass under the sanitizers.
- Run C tests with the shadowing fix: `B=$PWD/build-dev; env LD_PRELOAD=$(gcc -print-file-name=libasan.so):$B/libast_pal.so.9:$B/libast_cminpack.so.9 ctest --test-dir $B ...`.
- Run Python with the environment interpreter, `python -I`, which has numpy and astropy.
- Commit messages: imperative subject, then the trailer lines `Generated with AI` and `Co-Authored-By: SLAC AI`.

## Review Focus

1. An oracle section whose fixture file is absent from the tree (a cut-down distribution): the harness must report it as `MISSING` and fail the check, never raise. Pinned in Task 3 by `test_missing_fixture_is_a_class`.
2. A section whose outputs are all BAD, or where astropy returns NaN at points AST has valid: metrics must stay finite and the class must be `MASK` when values agree elsewhere. Pinned in Task 4 by `test_mask_mismatch_is_counted`.
3. A unit string either side cannot parse (AST's `10**(-3)_W` style, or an empty `cunit`): class `UNITS` with both strings in the note, not an exception. Pinned in Task 4 by `test_unparseable_unit_is_units_class`.
4. astropy's iterative inverse failing to converge on a SIP header: `inv_px` becomes infinity and the row says so, the run continues. Pinned in Task 4 by `test_no_convergence_is_reported`.
5. A header wcslib parses with a different number of world axes, or celestial axes in other positions, than the oracle recorded: class `AXES`, no comparison of mismatched columns. Pinned in Task 4 by `test_axis_mismatch_is_axes_class`.

---

### Task 1: Axis metadata line in the oracle utility

**Files:**
- Modify: `ast_tester/transform_oracle.h` (declarations after `oracle_free_strings`)
- Modify: `ast_tester/transform_oracle_util.c` (append)
- Test: `ast_tester/test_oracle_util.c` (new test, called from `main`)

**Interfaces:**
- Produces: `int oracle_axes_line( AstFrame *frame, char *buf, size_t buflen )`. Writes `# axes: <kind>|<unit> <kind>|<unit> ...` with one entry per axis of `frame`, no trailing newline, and returns 1; returns 0 and writes an empty string when `frame` is NULL. Kinds: `lon`/`lat` for axes where `IsLonAxis(i)`/`IsLatAxis(i)` is true, becoming `lonoff`/`latoff` when the SkyFrame picked from the lon and lat axes has `SkyRefIs` other than `Ignored`; otherwise the Domain of the single picked axis: `SPECTRUM` → `spec`, `DSBSPECTRUM` → `dsb`, `TIME` → `time`, `FLUX` → `flux`, anything else → `other`. Unit: `rad` for sky kinds, else `astGetC( frame, "Unit(i)" )` with every space replaced by `_`, and `-` when empty. An AST error while probing an axis (for instance `IsLonAxis` on a non-sky axis) is cleared with `astClearStatus` and means "not that kind".

- [ ] **Step 1: Write the failing test**

Add to `test_oracle_util.c` and call it from `main` after `test_scan_tree`:

```c
static void test_axes_line(void) {
    const char *root = getenv("ORACLE_TEST_ROOT");
    if (!root) { fprintf(stderr, "skip test_axes_line (no ORACLE_TEST_ROOT)\n"); return; }
    char buf[256];
    AstFrame *base = NULL, *cur = NULL;
    /* Sky only: radians, no offsets. */
    AstMapping *m = oracle_load_mapping(root, "wcsconv/inputs/cobe.head", &base, &cur);
    CHECK(m && cur && oracle_axes_line(cur, buf, sizeof buf) == 1);
    CHECK(strcmp(buf, "# axes: lon|rad lat|rad") == 0);
    if (m) m = astAnnul(m); if (base) base = astAnnul(base); if (cur) cur = astAnnul(cur);
    /* Sky plus a spectral axis whose unit comes from CUNIT3. */
    m = oracle_load_mapping(root, "wcsconv/inputs/skyspec3d.head", &base, &cur);
    CHECK(m && cur && oracle_axes_line(cur, buf, sizeof buf) == 1);
    CHECK(strcmp(buf, "# axes: lon|rad lat|rad spec|Hz") == 0);
    if (m) m = astAnnul(m); if (base) base = astAnnul(base); if (cur) cur = astAnnul(cur);
    /* Offset sky coordinates. */
    m = oracle_load_mapping(root, "wcsconv/inputs/offset-sky.head", &base, &cur);
    CHECK(m && cur && oracle_axes_line(cur, buf, sizeof buf) == 1);
    CHECK(strcmp(buf, "# axes: lonoff|rad latoff|rad") == 0);
    if (m) m = astAnnul(m); if (base) base = astAnnul(base); if (cur) cur = astAnnul(cur);
    /* No frame: nothing written. */
    CHECK(oracle_axes_line(NULL, buf, sizeof buf) == 0 && buf[0] == 0);
}
```

- [ ] **Step 2: Run the test to verify it fails**

Run: `cd /sdf/home/t/timj/WORK/ast && cmake --build build-dev --target test_oracle_util -j16 2>&1 | rg -n 'error' | head -3`
Expected: `error: implicit declaration of function 'oracle_axes_line'`

- [ ] **Step 3: Implement `oracle_axes_line` in `transform_oracle_util.c` and declare it in `transform_oracle.h`**

Pick the lon and lat axes with `astPickAxes( frame, 2, axes, NULL )` (1-based axis numbers) only when both exist, and read `SkyRefIs` from that SkyFrame; pick single axes the same way for the Domain test. Use `snprintf` into the caller's buffer and stop writing when it is full.

- [ ] **Step 4: Run the test and the existing oracle tests**

Run: `cd /sdf/home/t/timj/WORK/ast && cmake --build build-dev --target test_oracle_util -j16 2>&1 | rg -n 'warning|error' | head -3; B=$PWD/build-dev; env LD_PRELOAD=$(gcc -print-file-name=libasan.so):$B/libast_pal.so.9:$B/libast_cminpack.so.9 ctest --test-dir $B -R 'test_oracle_util' --output-on-failure 2>&1 | tail -2`
Expected: no compiler output; `100% tests passed`.

- [ ] **Step 5: Commit**

```bash
git add ast_tester/transform_oracle.h ast_tester/transform_oracle_util.c ast_tester/test_oracle_util.c
git commit -m "Describe a FrameSet's output axes as an oracle metadata line" -m "Generated with AI" -m "Co-Authored-By: SLAC AI"
```

---

### Task 2: Generator writes the line; committed oracles gain it

**Files:**
- Modify: `ast_tester/gen_transform_oracle.c` (`transform_write`, `emit_fixture`)
- Modify: `ast_tester/fixtures/oracle/headers.oracle`, `ast_tester/fixtures/oracle/framesets.oracle` (comment lines only)
- Modify: `ast_tester/fixtures/oracle/README.md` (format section)

**Interfaces:**
- Consumes: `oracle_axes_line` from Task 1.
- Produces: in both oracle files, every forward section whose fixture loads as a FrameSet is followed immediately by its `# axes:` line. Simplify (`.map`/`.simp`) and bare-Mapping sections have no line.

- [ ] **Step 1: Change `transform_write` to take `const char *meta` and print it on its own line directly after the section header when non-NULL; in `emit_fixture` load with `&base, &cur`, build the line with `oracle_axes_line( cur, ... )` when `cur` is non-NULL, pass it for the forward section and NULL for the inverse, and annul the frames.**

- [ ] **Step 2: Regenerate into /tmp and verify every FrameSet forward section has the line**

Run:
```bash
cd /sdf/home/t/timj/WORK/ast && cmake --build build-dev --target gen_transform_oracle -j16 2>&1 | rg -n 'warning|error' | head -3
B=$PWD/build-dev; env LD_PRELOAD=$(gcc -print-file-name=libasan.so):$B/libast_pal.so.9:$B/libast_cminpack.so.9 ASAN_OPTIONS=detect_leaks=0 $B/ast_tester/gen_transform_oracle ast_tester/fixtures /tmp/s_meta.oracle /tmp/h_meta.oracle /tmp/f_meta.oracle
awk '/^\[.*dir=forward\]/{h=1; next} h && !/^# axes:/{print "no axes line after: " prev} {prev=$0; h=0}' /tmp/h_meta.oracle | head -3
rg -c '^# axes:' /tmp/h_meta.oracle /tmp/f_meta.oracle /tmp/s_meta.oracle
```
Expected: no `no axes line` output for `.head` sections; counts equal the number of forward sections in `h_meta` (one per header) and the number of FrameSet forward sections in `f_meta`; `s_meta` has 0.

- [ ] **Step 3: Splice the comment lines into the committed oracles**

Run this script once per file pair (`headers.oracle` with `/tmp/h_meta.oracle`, `framesets.oracle` with `/tmp/f_meta.oracle`); it inserts, after each committed header line, the `# axes:` line that follows the same header in the regenerated file, and changes nothing else:

```python
import sys
committed, regenerated, out = sys.argv[1:4]
meta = {}
lines = open(regenerated).read().splitlines(keepends=True)
for i, line in enumerate(lines[:-1]):
    if line.startswith("[") and lines[i + 1].startswith("# axes:"):
        meta[line] = lines[i + 1]
with open(out, "w") as f:
    for line in open(committed):
        f.write(line)
        if line in meta:
            f.write(meta[line])
```

Then: `diff ast_tester/fixtures/oracle/headers.oracle /tmp/headers_meta.oracle | rg -c '^<'` must print 0 and `rg -c '^>' ` must equal the `# axes:` count; copy the outputs over the committed files.

- [ ] **Step 4: Rebuild and run the oracle tests**

Run: `cd /sdf/home/t/timj/WORK/ast && cmake --build build-dev -j16 2>&1 | rg -n 'warning:|error:' | head -3; B=$PWD/build-dev; env LD_PRELOAD=$(gcc -print-file-name=libasan.so):$B/libast_pal.so.9:$B/libast_cminpack.so.9 ctest --test-dir $B -R 'oracle' 2>&1 | rg 'tests passed|Failed'`
Expected: `100% tests passed out of 6`.

- [ ] **Step 5: Document the line in `fixtures/oracle/README.md`**

Add, in the transform oracles section, a paragraph stating the `# axes:` line's position, the kind vocabulary (`lon lat lonoff latoff spec dsb time flux other`), the unit rules (`rad` for sky, AST's `Unit(i)` with spaces as `_`, `-` when empty), that readers skip it as a comment, and that `wcsdiff.py` depends on it.

- [ ] **Step 6: Commit**

```bash
git add ast_tester/gen_transform_oracle.c ast_tester/fixtures/oracle/headers.oracle ast_tester/fixtures/oracle/framesets.oracle ast_tester/fixtures/oracle/README.md
git commit -m "Record each FrameSet section's axis kinds and units in the oracles" -m "Generated with AI" -m "Co-Authored-By: SLAC AI"
```

---

### Task 3: Harness core: oracle parsing, header reading, classification

**Files:**
- Create: `ast_tester/wcsdiff.py`
- Create: `ast_tester/test_wcsdiff.py`

**Interfaces:**
- Produces in `wcsdiff.py`:
  - `BAD = "BAD"`; thresholds `SKY_ARCSEC = 1e-6`, `OTHER_REL = 1e-9`, `INV_PX = 1e-3`; `CLASSES = ("MISSING", "NOMETA", "NATIVE", "WCSLIB_REJECT", "AXES", "UNITS", "OFFSET", "DIFF", "MASK", "AGREE")` in precedence order.
  - `@dataclass class Section: nin: int; nout: int; inputs: np.ndarray; outputs: np.ndarray` (shape `(npoint, nin)` and `(npoint, nout)`, BAD stored as NaN).
  - `@dataclass class Fixture: relpath: str; forward: Section | None; inverse: Section | None; axes: list[tuple[str, str]] | None` (kind, unit per output axis; None when no `# axes:` line followed the forward header).
  - `parse_oracle(text: str) -> dict[str, Fixture]` keyed by relpath, `.head` fixtures only.
  - `read_cards(path: Path) -> list[str]`: lines truncated to 80 characters, blank lines skipped, each padded to 80.
  - `is_native(cards: list[str]) -> bool`: any card starting with `BEGAST`.
  - `@dataclass class Result: relpath: str; cls: str = "AGREE"; sky_arcsec: float = 0.0; other_rel: float = 0.0; inv_px: float = 0.0; mask_diff: int = 0; note: str = ""; worst: list[str] = field(default_factory=list); warnings: list[str] = field(default_factory=list)`.
  - `classify(r: Result, flags: set[str]) -> str`: `flags` holds any of the non-metric classes already established (`MISSING`, `NOMETA`, `NATIVE`, `WCSLIB_REJECT`, `AXES`, `UNITS`, `OFFSET`); the metric classes follow from the thresholds; the highest-precedence applicable class is returned.

- [ ] **Step 1: Write the failing tests**

```python
"""Tests for wcsdiff.py, the AST-against-wcslib differential harness."""
import math
import unittest
from pathlib import Path

import numpy as np

import wcsdiff

ORACLE = """# transform oracle
[wcsconv/inputs/a.head  nin=2 nout=2 dir=forward]
# axes: lon|rad lat|rad
  1 1  0.5 0.25
  2 2  BAD BAD

[wcsconv/inputs/a.head  nin=2 nout=2 dir=inverse]
  0.5 0.25  1 1

[simplify/x.map  nin=1 nout=1 dir=forward]
  1  2

[wcsconv/inputs/b.head  nin=1 nout=1 dir=forward]
  3  4
"""


class TestParse(unittest.TestCase):
    def test_sections_axes_and_bad(self):
        fx = wcsdiff.parse_oracle(ORACLE)
        self.assertEqual(sorted(fx), ["wcsconv/inputs/a.head", "wcsconv/inputs/b.head"])
        a = fx["wcsconv/inputs/a.head"]
        self.assertEqual(a.axes, [("lon", "rad"), ("lat", "rad")])
        self.assertEqual(a.forward.inputs.shape, (2, 2))
        self.assertTrue(np.isnan(a.forward.outputs[1]).all())
        self.assertEqual(a.inverse.outputs.tolist(), [[1.0, 1.0]])
        self.assertIsNone(fx["wcsconv/inputs/b.head"].axes)

    def test_read_cards_pads_truncates_and_skips_blank(self):
        p = Path("/tmp/wcsdiff_cards.head")
        p.write_text("SIMPLE  =                    T\n\n" + "X" * 90 + "\n")
        cards = wcsdiff.read_cards(p)
        self.assertEqual([len(c) for c in cards], [80, 80])
        self.assertEqual(cards[1], "X" * 80)

    def test_native_detection(self):
        self.assertTrue(wcsdiff.is_native(["BEGAST  = 'Begin FrameSet'".ljust(80)]))
        self.assertFalse(wcsdiff.is_native(["CTYPE1  = 'RA---TAN'".ljust(80)]))


class TestClassify(unittest.TestCase):
    def test_precedence_and_thresholds(self):
        r = wcsdiff.Result("x", sky_arcsec=2e-6)
        self.assertEqual(wcsdiff.classify(r, set()), "DIFF")
        r = wcsdiff.Result("x", mask_diff=1)
        self.assertEqual(wcsdiff.classify(r, set()), "MASK")
        r = wcsdiff.Result("x", mask_diff=1, inv_px=1e-2)
        self.assertEqual(wcsdiff.classify(r, set()), "DIFF")
        r = wcsdiff.Result("x", sky_arcsec=5.0)
        self.assertEqual(wcsdiff.classify(r, {"OFFSET"}), "OFFSET")
        self.assertEqual(wcsdiff.classify(r, {"NATIVE", "WCSLIB_REJECT"}), "NATIVE")
        self.assertEqual(wcsdiff.classify(wcsdiff.Result("x"), set()), "AGREE")
        self.assertEqual(wcsdiff.classify(wcsdiff.Result("x", other_rel=1e-8), set()), "DIFF")

    def test_missing_fixture_is_a_class(self):
        fx = wcsdiff.parse_oracle(ORACLE)["wcsconv/inputs/b.head"]
        r = wcsdiff.compare_fixture(fx, Path("/nonexistent"))
        self.assertEqual(r.cls, "MISSING")
        self.assertIn("b.head", r.note)


if __name__ == "__main__":
    unittest.main()
```

- [ ] **Step 2: Run the tests to verify they fail**

Run: `cd /sdf/home/t/timj/WORK/ast/ast_tester && python -I -m unittest test_wcsdiff -v 2>&1 | tail -3`
Expected: `ModuleNotFoundError: No module named 'wcsdiff'`

- [ ] **Step 3: Implement the module skeleton**

Create `wcsdiff.py` with the module docstring (purpose, dependencies, the three commands), the constants, dataclasses, `parse_oracle`, `read_cards`, `is_native`, `classify`, and a `compare_fixture(fixture: Fixture, root: Path) -> Result` that for now handles only the `MISSING` case (file absent under `root`) and otherwise returns a `Result` with class `AGREE`; Task 4 fills it in.

- [ ] **Step 4: Run the tests**

Run: `cd /sdf/home/t/timj/WORK/ast/ast_tester && python -I -m unittest test_wcsdiff -v 2>&1 | tail -3`
Expected: `OK` with 5 tests.

- [ ] **Step 5: Commit**

```bash
git add ast_tester/wcsdiff.py ast_tester/test_wcsdiff.py
git commit -m "Add the wcsdiff harness core: oracle parsing and classification" -m "Generated with AI" -m "Co-Authored-By: SLAC AI"
```

---

### Task 4: Comparison against astropy

**Files:**
- Modify: `ast_tester/wcsdiff.py`
- Test: `ast_tester/test_wcsdiff.py`

**Interfaces:**
- Consumes: `Fixture`, `Section`, `Result`, `classify`, `read_cards`, `is_native` from Task 3.
- Produces in `wcsdiff.py`:
  - `load_wcs(cards: list[str]) -> tuple[WCS | None, str, list[str]]`: `(wcs, error_first_line, warning_texts)`; builds `astropy.io.fits.Header.fromstring("".join(cards))` and `WCS(header, relax=True)` inside `warnings.catch_warnings(record=True)`.
  - `to_oracle_units(values: np.ndarray, cunit: str, unit: str) -> np.ndarray | None`: converts with `astropy.units`, trying `u.Unit(s)` then `u.Unit(s, format="fits")`, `_` in `unit` read back as a space; returns None when either string cannot be parsed or the units are not convertible; identity when both are empty or `-`.
  - `sky_sep_arcsec(lon1, lat1, lon2, lat2) -> np.ndarray`: great-circle separation of radian inputs in arcseconds (Vincenty formula).
  - `inverse_pixels(wcs, world_deg: np.ndarray) -> tuple[np.ndarray, str]`: `all_world2pix(world, 1)`; on `astropy.wcs.NoConvergence` returns an array of NaN and the note `"wcslib inverse did not converge"`.
  - `compare_fixture(fixture: Fixture, root: Path) -> Result` completed: `MISSING` → `NOMETA` (no axes line) → `NATIVE` → `WCSLIB_REJECT` → `AXES` (`wcs.naxis != nout`, or `wcs.wcs.lng`/`lat` not at the oracle's `lon`/`lat` (or offset) positions) → `OFFSET` (any `lonoff`/`latoff`) → forward comparison (masks, sky separation, other axes converted with `to_oracle_units`, `UNITS` if that returns None) → inverse comparison when the fixture has an inverse section (oracle inputs converted to degrees and wcslib units, `inverse_pixels`, maximum absolute pixel difference over points both sides give) → `classify`. A `dsb` axis is converted and compared like `spec`, and the note gains `AST DSB axis compared as its observed sideband`. `worst` holds up to five lines `"pixel (x, y): ast=(...) wcslib=(...) sep=..."` for the largest differences.

- [ ] **Step 1: Write the failing tests**

```python
class TestCompare(unittest.TestCase):
    ROOT = Path(__file__).resolve().parent / "fixtures"

    def _fixture(self, relpath):
        text = (self.ROOT / "oracle" / "headers.oracle").read_text()
        return wcsdiff.parse_oracle(text)[relpath]

    def test_units_conversion(self):
        out = wcsdiff.to_oracle_units(np.array([1.0e9]), "Hz", "GHz")
        np.testing.assert_allclose(out, [1.0])
        self.assertIsNone(wcsdiff.to_oracle_units(np.array([1.0]), "Hz", "furlongs"))
        np.testing.assert_allclose(wcsdiff.to_oracle_units(np.array([2.0]), "", "-"), [2.0])

    def test_sky_separation(self):
        sep = wcsdiff.sky_sep_arcsec(np.array([0.0]), np.array([0.0]), np.array([math.radians(1 / 3600)]), np.array([0.0]))
        np.testing.assert_allclose(sep, [1.0], rtol=1e-9)

    def test_sky_header_agrees(self):
        r = wcsdiff.compare_fixture(self._fixture("wcsconv/inputs/cobe.head"), self.ROOT)
        self.assertEqual(r.cls, "AGREE", r.note)
        self.assertLess(r.sky_arcsec, wcsdiff.SKY_ARCSEC)

    def test_offset_header_is_offset_class(self):
        r = wcsdiff.compare_fixture(self._fixture("wcsconv/inputs/offset-sky.head"), self.ROOT)
        self.assertEqual(r.cls, "OFFSET")

    def test_wcslib_reject_carries_message(self):
        r = wcsdiff.compare_fixture(self._fixture("wcsconv/inputs/tnx.head"), self.ROOT)
        self.assertEqual(r.cls, "WCSLIB_REJECT")
        self.assertTrue(r.note)

    def test_mask_mismatch_is_counted(self):
        fx = wcsdiff.parse_oracle(ORACLE)["wcsconv/inputs/a.head"]
        ast_out = fx.forward.outputs
        wcs_out = np.array([[0.5, 0.25], [0.1, 0.1]])  # wcslib valid where AST is BAD
        r = wcsdiff.Result("a")
        wcsdiff.compare_forward(r, fx, ast_out, wcs_out)
        self.assertEqual(r.mask_diff, 1)
        self.assertEqual(wcsdiff.classify(r, set()), "MASK")

    def test_axis_mismatch_is_axes_class(self):
        fx = wcsdiff.parse_oracle(ORACLE)["wcsconv/inputs/a.head"]
        self.assertEqual(wcsdiff.axes_flag(fx, naxis=3, lng=0, lat=1), "AXES")
        self.assertEqual(wcsdiff.axes_flag(fx, naxis=2, lng=1, lat=0), "AXES")
        self.assertIsNone(wcsdiff.axes_flag(fx, naxis=2, lng=0, lat=1))

    def test_unparseable_unit_is_units_class(self):
        fx = wcsdiff.parse_oracle(ORACLE.replace("lon|rad lat|rad", "spec|10**(-3)_W other|-"))["wcsconv/inputs/a.head"]
        r = wcsdiff.Result("a")
        flag = wcsdiff.convert_other_axes(r, fx, ["Hz", ""], np.array([[1.0, 2.0], [3.0, 4.0]]))
        self.assertEqual(flag, "UNITS")
        self.assertIn("10**(-3) W", r.note)

    def test_no_convergence_is_reported(self):
        from astropy.wcs import NoConvergence

        class Stub:
            def all_world2pix(self, world, origin):
                raise NoConvergence("stub")

        pix, note = wcsdiff.inverse_pixels(Stub(), np.array([[1.0, 2.0]]))
        self.assertTrue(np.isnan(pix).all())
        self.assertIn("converge", note)
```

The helpers these tests name, `compare_forward(r, fixture, ast_out, wcs_out) -> None` (fills `mask_diff`, `sky_arcsec`, `other_rel`, `worst` from already unit-aligned arrays), `axes_flag(fixture, naxis, lng, lat) -> str | None`, and `convert_other_axes(r, fixture, cunits, wcs_out) -> str | None` (returns `"UNITS"` or None and rewrites non-sky columns of `wcs_out` in place), are the pieces `compare_fixture` is built from.

- [ ] **Step 2: Run the tests to verify they fail**

Run: `cd /sdf/home/t/timj/WORK/ast/ast_tester && python -I -m unittest test_wcsdiff -v 2>&1 | rg -c 'ERROR|FAIL'`
Expected: 9 (every `TestCompare` test fails or errors; the Task 3 tests pass).

- [ ] **Step 3: Implement the helpers and complete `compare_fixture`**

- [ ] **Step 4: Run the tests**

Run: `cd /sdf/home/t/timj/WORK/ast/ast_tester && python -I -m unittest test_wcsdiff -v 2>&1 | tail -3`
Expected: `OK` with 14 tests. If `test_sky_header_agrees` fails because AST and wcslib disagree on cobe.head, that is a finding for Task 7, not a test to change: ledger it and pick `wcsconv/inputs/tan-rotated.head` for the test.

- [ ] **Step 5: Commit**

```bash
git add ast_tester/wcsdiff.py ast_tester/test_wcsdiff.py
git commit -m "Compare each oracle header against wcslib through astropy" -m "Generated with AI" -m "Co-Authored-By: SLAC AI"
```

---

### Task 5: Command line, details, expectations file and check mode

**Files:**
- Modify: `ast_tester/wcsdiff.py` (`main`)
- Test: `ast_tester/test_wcsdiff.py`
- Create: `ast_tester/fixtures/oracle/wcsdiff-expected.txt` (first run, notes empty)

**Interfaces:**
- Consumes: `compare_fixture`, `parse_oracle`, `Result`, `CLASSES`.
- Produces:
  - `format_row(r: Result) -> str`: `relpath | class | sky_arcsec | other_rel | inv_px | mask_diff` with floats as `%.3g` and `inf` spelt `inf`.
  - `write_expected(results: list[Result], path: Path) -> None`: header comment lines, then `relpath | class | sky_arcsec | other_rel | inv_px | mask_diff | note`; keeps the existing note for a relpath when the file already exists and the note is non-empty.
  - `load_expected(path: Path) -> dict[str, tuple[str, str]]`: relpath → (class, note).
  - `check_expected(results: list[Result], expected: dict) -> list[str]`: one problem line per changed class, per result without a row, per row without a result; metric changes are not problems.
  - `write_details(results: list[Result], directory: Path) -> None`: one file `<relpath with / as _>.txt` per non-AGREE result with note, warnings and worst points.
  - `main(argv: list[str]) -> int`: options `--root DIR` (fixture root, default `fixtures` next to the script), `--oracle FILE` (default `<root>/oracle/headers.oracle`), `--details DIR`, `--write-expected FILE`, `--check FILE`; prints the table and a summary line of counts per class; exit 1 when `--check` reports problems or any result is `MISSING` or `NOMETA`, else 0.

- [ ] **Step 1: Write the failing tests**

```python
class TestCli(unittest.TestCase):
    def test_check_reports_class_change_and_row_mismatch(self):
        results = [wcsdiff.Result("a.head", cls="AGREE"), wcsdiff.Result("b.head", cls="DIFF")]
        expected = {"a.head": ("DIFF", "was different"), "c.head": ("AGREE", "")}
        problems = wcsdiff.check_expected(results, expected)
        self.assertEqual(len(problems), 3)
        self.assertTrue(any("a.head" in p and "DIFF" in p and "AGREE" in p for p in problems))
        self.assertTrue(any("b.head" in p for p in problems))
        self.assertTrue(any("c.head" in p for p in problems))

    def test_write_expected_keeps_notes(self):
        p = Path("/tmp/wcsdiff_expected.txt")
        p.write_text("# header\na.head | AGREE | 0 | 0 | 0 | 0 | keep me\n")
        wcsdiff.write_expected([wcsdiff.Result("a.head", cls="DIFF", sky_arcsec=3.0)], p)
        row = [l for l in p.read_text().splitlines() if l.startswith("a.head")][0]
        self.assertIn("DIFF", row)
        self.assertTrue(row.endswith("keep me"))
        self.assertEqual(wcsdiff.load_expected(p)["a.head"], ("DIFF", "keep me"))

    def test_format_row(self):
        row = wcsdiff.format_row(wcsdiff.Result("x.head", cls="DIFF", sky_arcsec=1.23456e-5, inv_px=math.inf))
        self.assertEqual(row, "x.head | DIFF | 1.23e-05 | 0 | inf | 0")
```

- [ ] **Step 2: Run the tests to verify they fail**

Run: `cd /sdf/home/t/timj/WORK/ast/ast_tester && python -I -m unittest test_wcsdiff.TestCli -v 2>&1 | tail -2`
Expected: `AttributeError: module 'wcsdiff' has no attribute 'check_expected'`

- [ ] **Step 3: Implement the functions and `main`; make the script executable with `#!/usr/bin/env python3`**

- [ ] **Step 4: Run the unit tests, then the harness on the real oracle**

Run: `cd /sdf/home/t/timj/WORK/ast/ast_tester && python -I -m unittest test_wcsdiff 2>&1 | tail -1 && python -I wcsdiff.py --details /tmp/wcsdiff-details --write-expected fixtures/oracle/wcsdiff-expected.txt | tail -12`
Expected: `OK`; a summary line with counts per class and no `MISSING` or `NOMETA`; the expectations file has one row per `.head` section of the oracle (about 200).

- [ ] **Step 5: Run the check mode against the file just written**

Run: `cd /sdf/home/t/timj/WORK/ast/ast_tester && python -I wcsdiff.py --check fixtures/oracle/wcsdiff-expected.txt > /dev/null; echo "exit=$?"`
Expected: `exit=0`

- [ ] **Step 6: Commit**

```bash
git add ast_tester/wcsdiff.py ast_tester/test_wcsdiff.py ast_tester/fixtures/oracle/wcsdiff-expected.txt
git commit -m "Give wcsdiff a command line, a details dump and an expectations check" -m "Generated with AI" -m "Co-Authored-By: SLAC AI"
```

---

### Task 6: ctest registration and distribution manifest

**Files:**
- Modify: `ast_tester/CMakeLists.txt` (after the `transform_oracle_coverage_negative` block)
- Modify: `ast_tester/fixtures/DIST_MANIFEST` (after `oracle/transform_oracle_overrides.txt`)

**Interfaces:**
- Consumes: `wcsdiff.py --root --oracle --check`, `test_wcsdiff.py`, `fixtures/oracle/wcsdiff-expected.txt`.
- Produces: ctests `wcsdiff` and `wcsdiff_unit`, or both registered through `ast_add_skipped_test` when the configure-time Python cannot import astropy and numpy, or when the header oracle or expectations file is absent.

- [ ] **Step 1: Add the CMake block**

```cmake
# --- Cross-validation of the header oracle against wcslib (astropy) ---
find_package(Python3 COMPONENTS Interpreter QUIET)
set(_wcsdiff_python FALSE)
if(Python3_Interpreter_FOUND)
    execute_process(COMMAND "${Python3_EXECUTABLE}" -I -c "import astropy, numpy"
                    RESULT_VARIABLE _wcsdiff_rc OUTPUT_QUIET ERROR_QUIET)
    if(_wcsdiff_rc EQUAL 0)
        set(_wcsdiff_python TRUE)
    endif()
endif()
ast_fixture_status("oracle" "oracle/headers.oracle" _wcsdiff_oracle_ok)
ast_fixture_status("oracle" "oracle/wcsdiff-expected.txt" _wcsdiff_expected_ok)
if(_wcsdiff_python AND _wcsdiff_oracle_ok AND _wcsdiff_expected_ok)
    add_test(NAME wcsdiff
             COMMAND "${Python3_EXECUTABLE}" -I "${CMAKE_CURRENT_SOURCE_DIR}/wcsdiff.py"
                     --root "${AST_FIXTURE_BINARY_ROOT}"
                     --oracle "${AST_FIXTURE_BINARY_ROOT}/oracle/headers.oracle"
                     --check "${AST_FIXTURE_BINARY_ROOT}/oracle/wcsdiff-expected.txt")
    add_test(NAME wcsdiff_unit
             COMMAND "${Python3_EXECUTABLE}" -I -m unittest test_wcsdiff
             WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")
else()
    ast_add_skipped_test(wcsdiff)
    ast_add_skipped_test(wcsdiff_unit)
endif()
```

Add `oracle/wcsdiff-expected.txt` to `DIST_MANIFEST` next to the overrides file, with a comment that the `wcsdiff` ctest reads it.

- [ ] **Step 2: Reconfigure, build (copies the fixture), and run both tests**

Run: `cd /sdf/home/t/timj/WORK/ast && cmake --build build-dev -j16 2>&1 | rg -n 'CMake (Error|Warning)' | head -3; ctest --test-dir build-dev -R '^wcsdiff' --output-on-failure 2>&1 | rg 'Test +#|tests passed|Failed'`
Expected: both tests `Passed`, `100% tests passed out of 2`.

- [ ] **Step 3: Commit**

```bash
git add ast_tester/CMakeLists.txt ast_tester/fixtures/DIST_MANIFEST
git commit -m "Run the wcsdiff check and its unit tests under ctest when astropy is available" -m "Generated with AI" -m "Co-Authored-By: SLAC AI"
```

---

### Task 7: Triage, notes, documentation and news fragment

**Files:**
- Modify: `ast_tester/fixtures/oracle/wcsdiff-expected.txt` (notes)
- Modify: `c-library-quirks.md` (entries for intentional AST behaviours found) if the file is tracked; otherwise `docs/issues/` drafts only
- Create: `docs/issues/2026-12-01-<topic>.md` for each suspected defect
- Modify: `ast_tester/README` (new section "Cross-validation against wcslib")
- Create: `newsfragments/+wcsdiff.build`

**Interfaces:**
- Consumes: `/tmp/wcsdiff-details` from Task 5, the expectations file.

- [ ] **Step 1: Read every non-AGREE details file and write a note for its row**

Each note names the cause in one clause. Known candidates: the CAR headers with CarLin off (`SpecTrans` CRPIX wrap, see `c-library-quirks.md` and the memory of 2026-11-30); the `SREF` headers (`OFFSET`); TNX and ZPX (`wcslib has no TNX/ZPX`); unknown spectral codes; CLASS headers wcslib reads as linear axes; `skyref.head`, where AST's SkyRef comes out near 458 degrees. For a cause that looks like an AST defect, draft `docs/issues/2026-12-01-<topic>.md` with the header, the two libraries' values at one pixel, and the suspected code path.

- [ ] **Step 2: Re-run the check**

Run: `cd /sdf/home/t/timj/WORK/ast/ast_tester && python -I wcsdiff.py --check fixtures/oracle/wcsdiff-expected.txt | tail -3; echo "exit=$?"`
Expected: the per-class summary and `exit=0`.

- [ ] **Step 3: Document**

Add to `ast_tester/README`, in the file's existing heading style, a section "Cross-validation against wcslib": what `wcsdiff.py` compares, the three commands, where the expectations file is, the note convention, and that the ctest is skipped without astropy. Create `newsfragments/+wcsdiff.build` in one paragraph: the oracles carry each FrameSet's axis kinds and units, and a new `wcsdiff` ctest cross-validates every header fixture against wcslib through astropy, recording the classification of each header and failing when it changes.

- [ ] **Step 4: Commit**

```bash
git add ast_tester/fixtures/oracle/wcsdiff-expected.txt ast_tester/README newsfragments/+wcsdiff.build docs/issues c-library-quirks.md
git commit -m "Triage the wcsdiff classifications and document the harness" -m "Generated with AI" -m "Co-Authored-By: SLAC AI"
```

---

### Final verification

- [ ] Run: `cd /sdf/home/t/timj/WORK/ast && cmake --build build-dev -j16 2>&1 | rg -n 'warning:|error:' | head -3; B=$PWD/build-dev; env LD_PRELOAD=$(gcc -print-file-name=libasan.so):$B/libast_pal.so.9:$B/libast_cminpack.so.9 ctest --test-dir $B -R 'oracle|wcsdiff' 2>&1 | rg 'tests passed|Failed'; git status --short | rg -v '^\?\? (build|GROUP|HANDOFF|ISSUE|c-library|fred|lscratch)'`
  Expected: no compiler output, `100% tests passed out of 8`, and a clean tree apart from the pre-existing untracked files.
