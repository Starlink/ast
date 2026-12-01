# Differential WCS harness: AST against wcslib

Date: 2026-12-01

## Intent

AST and wcslib are the two independent implementations of FITS-WCS in wide
use.
Comparing them header by header over the fixture corpus finds places where AST
diverges from wcslib, so that each divergence can be classified as an AST bug,
a wcslib bug, or an intentional difference, and so that new divergences show up
when either library changes.
The first such comparison, on one header, found that AST moves the CAR
reference pixel by whole turns (`SpecTrans` in `fitschan.c`) while wcslib does
not, an intentional difference that nobody had written down.

AST's side of the comparison is the transform oracle this repository already
keeps: `ast_tester/fixtures/oracle/headers.oracle` records, for every FITS
header fixture with a transform, what this library's pixel-to-world and
world-to-pixel transforms produce at 24 sample points.
The harness compares wcslib against those recorded values, so it tests exactly
the library under development, needs no Python binding of AST, and can run as
a ctest.

## Goals

- One Python script that reads `headers.oracle`, and for every section whose
  fixture is a `.head` file reads the same header with astropy's wcslib
  wrapper, transforms the recorded inputs through wcslib, and compares the
  results with AST's recorded outputs: forward sections as world coordinates
  in AST's units, inverse sections as pixels, and the validity masks of both.
- A one-line classification per header, printed as a table, with a details
  file for anything that is not plain agreement.
- A committed expectations file recording each header's class with a
  human-written note for every divergence, and a check mode that fails when a
  class changes or a header has no row.
- A ctest that runs the check mode when astropy and numpy are importable and
  is reported as skipped otherwise, like the other fixture-gated tests.
- Headers that wcslib cannot parse (TNX, ZPX, unknown spectral types) are
  recorded as rejects with the error text, never as crashes.
- An initial triage: every header that does not agree gets a note naming the
  cause, and anything that looks like an AST bug gets an entry in the quirks
  report or a drafted issue.

## Non-goals

- Using starlink-pyast.
  The oracle is the AST side; no binding is imported.
- Alternate WCS keys.
  The oracle records a FrameSet's current Frame, which is the primary WCS.
  Comparing alternates would need the generator to emit a section per `Ident`
  Frame; that is a follow-up, and the nine alternate-key headers are compared
  on their primary WCS here.
- Comparing offset sky coordinates with absolute ones.
  Seven headers carry `SREF` cards, so AST's current Frame reports offsets
  from a reference point while wcslib reports absolute positions.
  Those headers are classified, not compared.
- Converting between celestial frames; both sides report the header's own
  system.
- Plots, tick choices or labels; performance of either library.

## Anti-goals

- Hiding divergence behind loose thresholds.
  A sky difference of a microarcsecond is a divergence worth a note.
- Counting a missing value on both sides as agreement without reporting it.
  Validity masks are compared and the mismatch count is a metric.
- Guessing AST's units from the FITS header.
  The oracle must say what units and kinds of axis it recorded; a section
  without that information is a failure, not a guess.
- Output that changes between runs for reasons other than the libraries.
  Rows are sorted by fixture path and numbers are formatted to fixed
  precision.

## Constraints

- Python 3.11 or later; the script imports only the standard library, numpy
  and astropy.
- The oracle's pixel inputs are FITS GRID coordinates (1-based), so astropy is
  called with `origin=1`.
- AST records sky axes in radians and other axes in the current Frame's
  units; astropy reports sky in degrees and other axes in `CUNIT` as wcslib
  normalises it.
- The oracle file format is read by `check_transform_oracle` (C) and by the
  Rust port's `parse_oracle`; both skip every line that starts with `#`, so
  metadata may be added only as comment lines.
- British spelling in the script, its comments, the README sections and the
  expectations file.
- The fixture tree is read-only; the harness writes only to stdout, the
  details directory it is given, and the expectations file when asked.
- A full run over the corpus completes in under a minute.
- The ctest is registered the way the oracle tests are: present when its
  inputs are, `ast_add_skipped_test` otherwise.

## Approaches

1. Pure Python with starlink-pyast for AST and astropy for wcslib.
   Flexible (units through `Unit(i)`, offset frames neutralised, alternate
   keys walked), but it tests pyast's bundled AST rather than this tree, so
   the binding must be rebuilt before every run and it cannot be a ctest here.
   Rejected.
2. The existing transform oracle as the AST side, astropy for wcslib.
   Tests exactly this library, every `.head` fixture with a transform is
   already covered (including the 61 projection sweep headers), the reader is
   a few dozen lines, and the comparison can be a ctest.
   Needs one generator change so the oracle states each axis's kind and unit.
   **Chosen.**
3. A C tool linking `libast` and the conda `libwcs` directly.
   No Python, but wcslib's header parsing and spectral setup in C is far more
   code, and wcslib alone has no SIP, which astropy adds.
   Rejected.

## Design

### Oracle metadata

- `gen_transform_oracle` writes one comment line immediately after the header
  of every forward section whose fixture is a FrameSet:
  `# axes: <kind>|<unit> <kind>|<unit> ...`, one entry per output axis.
- Kinds: `lon` and `lat` for a SkyFrame axis (`IsLonAxis`, `IsLatAxis`), with
  `lonoff` and `latoff` when the SkyFrame's `SkyRefIs` is not `Ignored`;
  `spec` and `dsb` for an axis whose picked Frame has Domain `SPECTRUM` or
  `DSBSPECTRUM`; `time` and `flux` likewise; `other` for anything else.
- Unit is the current Frame's `Unit(i)`, written with any space replaced by
  `_`, since the line is split on white space; for sky axes it is written as
  `rad` because that is what the values are.
- The committed `headers.oracle` and `framesets.oracle` gain this line for
  every FrameSet forward section by generating locally and splicing only the
  comment lines in; the line's content does not depend on the host.
- `check_transform_oracle` is unchanged; a test in `test_oracle_util.c` is not
  needed because the harness itself fails on a section without the line.

### Reading a header

- The harness reads a fixture's cards as `wcsconverter.c` does: lines over 80
  characters truncated, blank lines skipped, each padded to 80.
- A header containing a `BEGAST` card is an AST native dump and is classified
  `NATIVE` without calling wcslib.
- wcslib: `fits.Header.fromstring`, then `WCS(header, relax=True)` with
  warnings captured, not printed.
  An exception is a `WCSLIB_REJECT` with the message's first line; captured
  `FITSFixedWarning` texts go in the details file.

### Axes and units

- The number of world axes must equal the section's `nout`, and the celestial
  axes wcslib reports (`wcs.lng`, `wcs.lat`) must be the oracle's `lon` and
  `lat` (or offset) axes; otherwise the class is `AXES`.
- Sky values from astropy are converted from degrees to radians.
- For every other axis, astropy's values are converted from `wcs.cunit[i]` to
  the oracle's unit with `astropy.units`; a unit either side cannot parse is
  class `UNITS` with the two strings in the note.
- A `dsb` axis is compared as a spectral axis; AST reports the observed
  sideband and the note says so when it differs.

### Comparison

- Forward: wcslib transforms the section's recorded pixel inputs.
  AST `BAD` and astropy NaN form the validity masks; the mismatch count is a
  metric.
  Where both are valid, the sky pair is compared by great-circle separation
  computed in numpy and reported as the maximum in arcseconds; each other axis
  as the maximum relative difference `|a - w| / max(|w|, 1e-300)`, with the
  absolute difference kept for the details file.
- Inverse: the inverse section's inputs are AST's forward outputs; they are
  converted to wcslib's units and degrees and put through `all_world2pix`;
  the result is compared with AST's recorded pixels as a maximum absolute
  pixel difference, and the masks are compared.
  `NoConvergence` is caught and reported as infinity with a note.

### Classification

- Thresholds: sky 1e-6 arcsec; other axes relative 1e-9; mask mismatches 0;
  inverse pixels 1e-3 px, loose enough for two different iterative SIP
  inverses to agree.
- Classes in order of precedence: `NATIVE`, `WCSLIB_REJECT`, `AXES`,
  `UNITS`, `OFFSET`, `DIFF` (a value threshold exceeded, forward or inverse),
  `MASK` (only the validity masks differ), `AGREE`.
- A section without an `# axes:` line is class `NOMETA` and a failure of the
  run, never silently skipped.

### Output

- stdout: one row per header, sorted by fixture path:
  `relpath | class | sky_arcsec | other_rel | inv_px | mask_diff`
  with a summary line of counts per class.
- `--details DIR`: for every header not in `AGREE`, a text file with the
  error text for rejects, the captured warnings, and the five worst points
  with pixel coordinates and both libraries' values.
- `--write-expected FILE`: writes the expectations file with every header's
  class and metrics and an empty note column, never overwriting a non-empty
  note.
- `--check FILE`: compares each header's class with the file; a changed
  class, a header without a row, or a row without a header is a failure
  (exit status 1) and is printed; metric changes are printed as information.

### Expectations file

- `ast_tester/fixtures/oracle/wcsdiff-expected.txt`, next to the oracle it is
  derived from, pipe-delimited like the other fixture tables:
  `relpath | class | sky_arcsec | other_rel | inv_px | mask_diff | note`.
- The note is written by a person after triage and names the cause, for
  example "AST wraps CRPIX by whole turns for CAR (SpecTrans); wcslib keeps
  the reference window" or "wcslib has no TNX".

### Where it lives

- `ast_tester/wcsdiff.py`, executable, with a module docstring that states the
  three commands and the dependencies.
- ctest `wcsdiff` in `ast_tester/CMakeLists.txt`: at configure time the
  Python interpreter is asked to import astropy and numpy; on success the
  test runs `wcsdiff.py --check` against the committed expectations file
  with the fixture root and the header oracle from the build tree; otherwise
  `ast_add_skipped_test(wcsdiff)`.
  The test is also gated on the header oracle being present, like the oracle
  tests.
- A section in `ast_tester/fixtures/oracle/README.md` on the metadata line
  and the expectations file, and a short section in `ast_tester/README`
  called "Cross-validation against wcslib" describing the run and the triage
  convention.
- A `build` newsfragment.

### Triage

- The initial run produces the expectations file.
- Each non-AGREE row gets a note.
  Where the cause is an AST behaviour not already in `c-library-quirks.md`,
  add an entry there; where it looks like a defect, draft an issue file in
  `docs/issues/`.
  Candidates already known: the CAR reference-pixel wrap; `skyref.head`,
  where AST's SkyRef comes out near 458 degrees, suggesting `SREF1=120` is
  read as radians; the CLASS headers that wcslib reads as plain linear axes.

## Left to the builder

- The exact table formatting and column widths.
- Whether the details file is one file per header or one file with sections.
- How a Stokes or other categorical axis is compared (as plain numbers is
  acceptable).
- The order of checks inside the script, as long as a failure in one header
  never stops the run.
