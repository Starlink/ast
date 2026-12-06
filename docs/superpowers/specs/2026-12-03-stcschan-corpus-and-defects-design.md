# Design: the STC-S corpus made green, and the StcsChan defects it reported

Date: 2026-12-03.
Branch of record: `u/timj/stcs-corpus` (pull request 123), with the defect fixes to follow on a branch stacked on it.
Companion documents: `docs/issues/2026-12-02-stcschan-c-defects.md` (the report, defects 1 to 19), `ast_tester/fixtures/stcs/README.md` (the corpus), and the Rust port's `docs/issues/c-library-quirks.md` (the StcsChan entries, which also record the quirks this design fixes that the report does not number).

## Purpose

The Rust port of AST ported StcsChan function by function from `src/stcschan.c`, and while doing so built a corpus of STC-S documents whose readings and writings were validated against the CDS `stc-s` and `moc` crates.
That work found 19 defects in the C library, three of which pull request 122 fixed.
Pull request 123 brings the corpus and its checker into the C repository, with three small fixes.

From here the C library is canonical.
The remaining defects are fixed in C, the corpus expectations are captured from the fixed C library by the C checker, and the Rust and Java ports copy the resulting tree and adopt the fixes.
The one thing that still flows the other way is what only the CDS crates can produce: the `.moc` files and the `moc=`/`stcs=` columns of new rows, which the Rust port fills in and sends upstream after each sync.

## Goals

- Pull request 123 green on every CI configuration, including macOS and the `-march=x86-64-v3` build.
- Every open StcsChan defect of the report fixed (5 to 13, 16 to 19), and the five StcsChan quirks of the Rust port's quirks file that have a worked-out fix and are not in the report: `StcsLen` stored unclamped by the loader, the tokenizer splitting one parenthesis per word, a write with units naming no system, per-axis units passed as the rest of the property, and words after a redshift sub-phrase ignored with one more word taken from the source.
- The reader refuses a compound region nested deeper than a fixed limit instead of overflowing the stack.
- Defect 11, the empty Moc of a whole-sky Region, fixed in `src/moc.c`.
- Every item name a class writes to a dump fits the FITS native encoding, so that no attribute is lost and no CmpRegion or Prism is unreadable when an Object is written into a FITS header with `Encoding=NATIVE`, and every Native dump written so far still loads.
- Each fix carries a corpus document that reaches it where one can, a C assertion in `ast_tester/teststcschan.c` (or the Moc test), a prologue history line and a news fragment, and the report's Status line updated.
- The corpus checker can write the expectation files, so that one program defines their layout and the ports copy them.

## Non-goals

- Changing the Rust or Java ports.
  Their exclusion lists, their comparison rule and their copies of the corpus are theirs to update when they sync.
- Producing `.moc` files or the CDS columns of `corpus.txt` from C.
- The threefold growth of nested `Difference` regions (CmpRegion builds an XOR from copies): no fix is worked out; it stays a quirks-file entry.
- Giving KeyMap its own `astEqual` (noted under defect 14 of the report).
- Supporting the HIERARCH keyword convention in FitsChan, which would let a FITS header carry item names longer than eight characters.
  Tim has set it aside as future work with its own design; today a HIERARCH card is kept as an opaque comment card, and a long keyword given to `astSetFits<X>` is silently truncated to eight characters.
- Changing any attribute's name in the API: only the item names inside dumps change.
- Defect 1 of issue 116 (cells whose centre is inside a Region missed by `astAddRegion`), which is a separate search-algorithm change.

## Anti-goals

- A fix that changes what the library writes for a document without a regenerated expectation file and a note of why the text changed.
- An expectation file edited by hand.
- A corpus comparison that passes on one glibc and fails on another.
- A refusal of real STC-S input: the nesting limit must sit far above any description anyone writes.

## Constraints

- British spelling in code comments, prologues, fragments, fixtures and this document.
- A dated history entry in the prologue of every `src/*.c` file changed.
- No new compiler warnings; clean under the AddressSanitizer and UndefinedBehaviorSanitizer build (`build-dev`, C11), and the corpus ctests also pass in a Release build without sanitizers (`build-rel`).
- The corpus ctests need `LD_PRELOAD` of the build's `libast_pal.so.9` and `libast_cminpack.so.9` on this host (conda's copies shadow them through the RPATH); scope it to the ctest call, never export it.
- A news fragment per user-visible change (`newsfragments/README.md`); nothing is pushed by the builder.
- One commit per defect, each self-contained: fix, document(s), assertion, history line, fragment, Status line.

## Approaches

### Who regenerates the expectations when a fix changes what C writes

Three were considered.
**C captures** (chosen, Tim's decision): the checker gains a write mode and each fix PR regenerates its own files; the ports copy them.
**Lockstep**: fix C, mirror in Rust, regenerate there, copy back, then merge; one writer, but every C fix waits on port work.
**Hand-edit** the few changed files: no tool, fragile, silent about drift.
C is the library the corpus describes, and the direction "Rust writes" was only ever about seeding the corpus where the CDS validation lived.

### The numeric comparison rule

Pull request 123 fails 12 corpus ctests on Ubuntu and 8 on macOS, and none here, because the checker demands byte-identical text on any Linux x86_64 while this host's glibc 2.34 and Ubuntu 24.04's glibc 2.39 round some libm results differently.
Every difference in the CI logs was measured against three candidate rules:

| Rule | Differences it rejects |
|---|---|
| 4 ULPs (the checker's current off-platform rule) | the equatorial Polygon vertices written as `-1.208129e-15` against `-7.930447e-16`, and the Error-derived uncertainty boxes, up to 2e-12 relative (10 000 ULPs) |
| The Rust port's rule, relative 1e-13 with an absolute floor of 1e-14 | the uncertainty boxes, 1.3e-12 to 2e-12 relative, in `stcs-ex1`, `compound-with-time`, `circle-error-range` and `circle-position-error` |
| AST's own `astEQUAL`: `|a-b| <= max( 1e5*(|a|+|b|)*DBL_EPSILON, 1e-12 )` | none |

**Chosen: `astEQUAL`, everywhere, with no byte-exact platform.**
`compare_dumps.c` already implements it behind `--astequal`, so the checker turns that mode on rather than inventing a tolerance.
The exact-text branch goes: "Linux x86_64" is not one platform for libm.
Non-numeric tokens, white space, warnings and error messages stay exact everywhere.
The alternative of keeping exactness behind an environment variable for the capture host was rejected: it would give the capture host a different verdict from CI for the same files.

### Where the write mode lives

A `--write` option on `check_stcs_corpus` (chosen), or a separate generator program.
One program already knows the layout, the variants and the exclusions; a second would have to agree with it byte for byte.

### The nesting limit

The reader recurses once per compound region (`ReadSpaceArgs` calling itself, and `MakeSpaceRegion` likewise), with no bound.
Measured with a probe reading `Not ( Not ( … Circle 10 20 1 … ) )` through an StcsChan and then annulling, dumping, simplifying and transforming the Region, on this host:

| Build | 512 KiB stack | 1 MiB | 8 MiB |
|---|---|---|---|
| Release | ~700 | ~1 540 | ~13 300 |
| Debug with sanitizers | ~365 | ~810 | ~7 000 |

The read is the binding recursion; every later operation survives at least as deep.
A macOS secondary thread or a Java thread gives 512 KiB to 1 MiB, and the caller's frames come off the same stack first.
The deepest nesting in the corpus and the demonstration documents is 3.
**Chosen: 100**, Tim's call being a number between 100 and 10 000 that cannot overflow: 100 keeps a 3.6x margin on the worst measured build and matches the port's `MAX_STCS_NESTING`.
Alternatives: no limit (rejected: a corrupt or hostile description kills the process); 200 (1.8x margin, the most that would be defensible); 1 000 (overflows a 512 KiB thread in every build).

### Defect 8 is one case of a library-wide rule: dump item names

Two limits apply to the name of an item in a dump.
The Native text reader (`channel.c`, `MAX_NAME "8"`) matches a name of at most eight characters and reports "Cannot interpret the input data" for a longer one.
The FITS native encoding (`fitschan.c`, `CreateKeyword`) builds each keyword from the item name and a two-character sequence suffix inside the eight-character FITS keyword, and silently truncates a name longer than six; the protected `astReadInt` family documents that "names longer than 6 characters will not match any value".
Twenty-two dumped names in twelve source files break the six-character rule today: `Columns` (table.c), `DfB1950`, `FitsTol`, `PolyTan` (fitschan.c), `FitsPrj` (wcsmap.c), `IterInv`, `NiterInv` (polymap.c, splinemap.c), `OutUnit` (splinemap.c), `MaxOrder`, `MinOrder` (moc.c), `Operator`, `RegionA`, `RegionB` (cmpregion.c, prism.c), `RegAxes` (region.c), `StcsArea`, `StcsCoords`, `StcsLen`, `StcsProps` (stcschan.c), `TGapTyp` (plot.c), `VerboseRead`, `PreserveName`, `YamlEnc` (yamlchan.c).
Measured against the Release build: a name of nine or more characters cannot be read back from Native text (defect 8); a name of seven or more is written into a FITS native header as a truncated keyword (`MAXORD_A`, `STCSAR_A`, `FITSTO_A`) and read back at its default, unset, with no error; and because `RegionA` and `RegionB` are Object items, a CmpRegion or Prism written into a FITS header with `Encoding=NATIVE` cannot be read back at all ("The first component Region is missing").

Three ways were considered.
**Rename every dumped name to six characters or fewer, with each loader reading the old name as well** (chosen, Tim's decision): the API names do not change; a Native dump written by any earlier version still loads, because the loaders accept both spellings; a FITS native header written by an earlier version lost those items already and cannot be rescued.
**Widen the Native text reader** to longer names: a one-constant change that fixes the nine-plus names in Native text but nothing in the FITS encoding, which is bounded by the FITS keyword.
**Support HIERARCH** so that FITS keywords may be long: a FitsChan-wide feature (the card struct holds an eight-character name, some forty places touch it, the parser, `FormatCard`, keyword matching and the native encoding's sequence scheme all change), set aside as future work; a six-character name stays valid once it exists, so the rename is not wasted by it.
Renaming is also AST's own convention: FitsChan dumps `FitsDigits` as `FitsDg`.

### Defect 7: an Error range with too few upper values

Report an error, or replicate the last value for the missing upper values before averaging, as the branch below it already does for too few values altogether (chosen).
The reader's style throughout is to accept with a warning what it can make sense of, and the existing warning already says the mid value will be used.

### Defect 6: the return value of a refused write

`astWrite` is documented to return the number of objects written.
It returns 0 after the two refusals that write nothing: an Object that is neither a Region nor a KeyMap, and a KeyMap with nothing to write.
The warning for a KeyMap entry of the wrong class (`errname`) is not a refusal; the write goes on with the rest and its return value is unchanged.

### Pull request structure

Four pull requests, in order, so that each is reviewable and the corpus infrastructure lands before the behaviour changes that depend on it:

1. Pull request 123 made green (the checker's rule, the write mode, the wcsdiff row, the README).
2. The StcsChan defects, one commit each, on `u/timj/stcschan-defects` stacked on `u/timj/stcs-corpus`; defect 8 is not among them.
3. The Moc whole-sky fix (defect 11) on its own branch off master, as it is `src/moc.c` and the Moc tests.
4. The dump item names, on its own branch off master after pull request 123 has merged, as it touches twelve classes and fifty-odd fixture dumps, and the corpus `.native` files among them are recaptured by the checker's write mode.

## The changes

### 1. Pull request 123

1. `ast_tester/check_stcs_corpus.c`: remove `CAPTURE_PLATFORM` and the exact-text branch; set `compare_dumps.c`'s `use_astequal` on; compare each line's tokens split on single spaces (as the Rust port does), so that an extra or trailing space is still a difference, with a non-numeric token byte-equal and a numeric one within `astEQUAL`.
   The warnings, the write warnings and the error message stay exact.
2. `check_stcs_corpus --write <fixtures-source-dir> <name>`: writes the expectation files of one row into the source tree (`ast_tester/fixtures/stcs`, not the staged copy): `<name>.error`, or `<name>.native`, `.props.native`, `.warnings`, `.out`, `.out-20`, `.out-indent` where the row says `indent`, and `.write-warnings`, which is deleted when the writes give none.
   It never writes `.moc` or `corpus.txt`.
   A document in `WRITES_NOTHING_EXCLUDED` gets empty `.out` files, as now; the two exclusion lists gain a `{ NULL, NULL }` terminator so that they may be emptied by the fixes to come.
   After writing, the same run checks the row as the check mode would, so a capture is never committed unverified.
   A convenience for all rows (a CMake target or a loop in the README) is the builder's call.
3. `ast_tester/fixtures/stcs/README.md`: the C library is the source of the files and the ports copy them; the `astEQUAL` rule with the measured reason; the write mode; new rows written from C carry `moc=-` and `stcs=-`, where `-` in the `stcs` column means "not yet checked by the CDS crate", for the Rust port to fill in with the `.moc` file on its next sync.
   `corpus.txt`'s header line gains `stcs=yes|no|-`.
4. `ast_tester/fixtures/oracle/wcsdiff-expected.txt` gains the row for `programs/stcschan-demos/stcs-ex1-field.head`, written by `wcsdiff.py --write-expected` and kept with a note naming where the header came from; every other row must be unchanged.
5. News fragments renamed from `+stcs-corpus.*` to `123.*`; the `build` fragment also says how the corpus is compared and captured.
6. The three fixes already on the branch (defects 4, 14, 15) stay as they are.

### 2. The StcsChan defects

Each item: the change, then the document(s) added to `ast_tester/fixtures/stcs` and `corpus.txt`, then the assertion.
Assertions go in `ast_tester/teststcschan.c`, in a `test4` with in-memory documents in the style of `test3`, which stays as the record of pull request 122.
Line numbers are at `f07a7498`.
Documents are named by what they hold; the names below are suggestions.
Where a document is not possible, the reason is given, and the assertion stands alone.

**Crashes and undefined behaviour first.**

- **Defect 16** (`ReadProps`, 4440, 4446, 4502): test `word` for NULL before each comparison; `GetNextWord` returns NULL, not an empty string, at the end of the input once the context is done.
  `RedshiftInterval 1 2 unit` reports `AST__BADIN` through the existing unsupported-units path, naming the sub-phrase and no unit; `Redshift VELOCITY` stores no Doppler definition and goes on, ending as any redshift sub-phrase with no value does.
  Documents `redshift-unit-end` and `redshift-type-end`; both must not crash, their `.error` or expectations captured and reviewed.
- **Defect 17** (`Read`, 2610, 3024 to 3038): initialise `nword` to 0 and skip the units loop when the status is bad.
  Documents `circle-spher3` and `circle-unitspher`, each an `.error` of `AST__BADIN` "Unsupported space 'Flavor'".
- **Nesting limit** (`ReadSpaceArgs`, recursive at 5298, entered at 4309): a depth argument counted from 1 at the outermost compound; when it exceeds `MAX_NESTING` (100, a `#define` beside the other limits), `AST__BADIN` "astRead(StcsChan): Compound regions nested more than 100 deep cannot be read from an STC-S description" with the usual document fragment.
  Document `not-nested-101`, an `.error`.
  The assertion reads a `Not` nested exactly 100 deep in memory and checks it is a Region, and that 101 is refused with that message.
  The 100-deep document is not in the corpus: its Native dump would run to thousands of lines.
- **Defect 7** (`Read`, 3072 to 3086): when `naxes < nval < 2*naxes`, replicate `vals[ nval - 1 ]` into the missing upper values before averaging; the existing warning stands.
  Document `circle-error-three` (`Circle ICRS 10 20 1 Error 0.1 0.2 0.3`), whose uncertainty must now be stable; the assertion checks the uncertainty's widths against the hand-computed mid values.
  Valgrind on the document must report no uninitialised read.

**The reader.**

- **Defect 18, read half** (`Read`, 3295 to 3351): when there is no `DOPPLERDEF`, set the SpecFrame's System from the type alone: `AST__REDSHIFT` for `REDSHIFT` (the default type), and `AST__VOPTICAL` for `VELOCITY` with the existing warning "Doppler velocity definition defaulting to 'OPTICAL'" that the unknown-definition branch at 3327 already gives, since STC-S takes OPTICAL as the default definition and the writer does the same.
  Today `Redshift TOPOCENTER VELOCITY 300` reads to a wavelength axis in km/s and is written back as `Redshift TOPOCENTER OPTICAL 300`, a redshift.
  **Write half** (`WriteRegion`, the default type near 7522): a missing Type defaults to `REDSHIFT`, as the reader takes it.
  Documents `redshift-no-doppler` (`Redshift TOPOCENTER 0.5`) and `redshift-no-doppler-resolution` (the same with `Resolution 0.1`); both now write back as a redshift of 0.5.
  The committed `redshift-error-range` (`Redshift TOPOCENTER VELOCITY 300 Error 1 2`) changes: its `.native`, `.out`, `.out-20` and `.warnings` are recaptured, the text written becoming a VELOCITY OPTICAL sub-phrase and the warning appearing, and the commit message says so.
  This is my call, not one the report asked for; it is listed for Tim at approval.
- **Words after a redshift sub-phrase** (`ReadProps` end, the `con.done = 1` call): when the loop ends with a word in hand, add a warning naming the ignored words; drop the extra `GetNextWord` call and free the context directly, so a following `astRead` on the same source sees the next line.
  Document `redshift-trailing-words` with its `.warnings`.
  The assertion reads two one-line descriptions from one source in two `astRead` calls and gets both.
- **The parenthesis tokenizer** (`GetNextWord`, 1392 to 1412): strip every closing parenthesis from the end of a word, counting them, and return one `)` per count; likewise an opening parenthesis at the start.
  Document `nested-close-parens` (`Union ICRS ( Circle 1 2 3 Not ( Circle 4 5 6)) `), which reads to the same Region as the spaced form; the assertion compares the two reads' dumps.

**The writer.**

- **Defect 12** (`WriteProps`, the `Position` prefix near 6392): skip the `POSITION` property when the identifier is `Position`.
  `position` leaves `READ_BACK_EXCLUDED` in the checker and the README; its `.out` files are recaptured and must read back.
  Both exclusion lists in `check_stcs_corpus.c` become empty in this PR, and a zero-length array initialiser is not C: pull request 123 ends each list with a `{ NULL, NULL }` entry and counts by scanning to it, so a list may be empty and the mechanism stays for the next document that needs it.
- **Defect 13** (`GetRegionProps`, the PositionInterval branch at 1599): when `issky` and every lower and upper bound is undefined (`AST__BAD` or `±DBL_MAX`), describe the Region as `AllSky` (the branch at 1528) instead of warning.
  `timeinterval-allsky` leaves `WRITES_NOTHING_EXCLUDED`; its `.out` files are recaptured (an `AllSky ICRS TOPOCENTER` after the time sub-phrase) and must read back; its `.write-warnings` goes.
- **Defect 10** (`GetFmt`, 1189 to 1196): fall back to the first word's counts only when the end is reached before word `i` (`j < i`).
  Document `circle-last-word-format` (`Circle ICRS 20.1e0 10.25 1`), written as `20.1 10.25 1`.
- **Defect 19** (`GetRegionProps`, Polygon branch at 1726): ask `GetFmt` for word `j*nspace + i` inside the loop.
  Documents `polygon-mixed-digits` (`Polygon ICRS 10 22.125 11.5 21.25 10.75 20`, written with each value's own digits) and `box-icrs` (`Box ICRS 10 20 4 6`, written as a Polygon that is now a fixed point of read and write; the builder confirms this by the checker's read-back rule before adding it).
- **Defect 5** (`StoreTimeProp`, 5893): `astCopy( frm )` for `astClone( frm )`.
  No document can reach it (a TimeFrame read from STC-S has no Format set).
  The assertion builds an Interval on a TimeFrame with `TimeOrigin=50000` and `Format=iso.0T`, writes it, and expects `1995-10-10T12:00:32 1995-10-11T00:00:32` with the Interval's TimeOrigin still set.
- **Units naming no system** (`WriteRegion`, the "Illegal STC-S units" warnings for the spectral and redshift sub-phrases, near 7334 and its redshift counterpart): after the warning, return 0 from `WriteRegion` without converting, instead of calling `astSetSystem` with the sky or `AST__BADSYSTEM` value left in `sys`.
  No document reaches it (the reader rejects such a unit); the assertion writes a hand-built properties KeyMap with `SPECTRAL_PROPS` holding `UNIT furlong` and `RESOLUTION 0.1`, and expects 0, one warning and no error.
- **Per-axis units** (`WriteRegion`, 7010 to 7022): copy each word of the `UNIT` property into a buffer before `astSetUnit`.
  This is a behaviour fix, not a pin: `Read` sets ActiveUnit on a basic Frame (near 3016), so writing `Box CART2 10 20 4 6 unit deg m Resolution 0.5` today fails with "astSet(FrameSet): Cannot maintain FrameSet integrity" over the unit `deg m` (checked against `build-rel`).
  The Rust port's quirks entry, which says such a Frame does not set ActiveUnit, is wrong on this point; section 23 of the report says so for the port to pick up.
  Document `box-cart2-units-resolution` is added after the fix, as the checker has no file for a write that fails; the assertion writes the same description before and after, expecting the error then the text.
  Fragment under `serialisation`.

**Interface semantics.**

- **Defect 6** (`Write`, 6235 and 6198): `ret = 0` with the two refusal warnings.
  No document (the object is not read from STC-S); the assertion writes a SkyFrame and an empty KeyMap and expects 0 and the warning each time.
- **Defect 9 and the mutated properties KeyMap** (`Write`, 6174 and 6190): take `astCopy` of the properties KeyMap in both branches, annulling the pointer `astMapGet0A` returned.
  KeyMap's `Copy` deep-copies Object entries (`keymap.c`, 2568), so the nested sub-phrase KeyMaps are copies too.
  The assertion reads a Union with StcsProps set, sets KeyError on a nested `REGION1` KeyMap, writes the KeyMap, and expects the dump of the caller's KeyMap unchanged and KeyError still set.
- **StcsLen clamp** (`astLoadStcsChan`, 8862): when `StcsLen` was read, store it through `SetStcsLength`, as the other three attributes are stored.
  The assertion loads a dump with `StcsLen = -5` and expects `StcsLength` 0.

**Also in this PR.**

- The report's Status line for each defect and the summary table change in the commit of the fix to "Fixed on `u/timj/stcschan-defects`, in the commit `stcschan: <subject>`", with no sha, since a commit cannot carry its own and the branch is rebased before it merges.
  The commit that renames the fragments to the pull request's number also rewrites those lines to "Fixed upstream, PR <n>", as defects 1 to 3 read.
- The five quirks-file fixes and the nesting limit, which the report does not number, get sections 20 to 25 of the report in their fix commits (20 the loader's `StcsLen`, 21 the parenthesis tokenizer, 22 units naming no system, 23 per-axis units, 24 words after a redshift sub-phrase, 25 the nesting limit), each with Source, Observed, Fix and Status in the report's form and a pointer to its quirks-file entry, and a row each in the summary table, so that the report stays the one record of what the port found and C fixed.
- Fragments `+stcschan-<slug>.<type>` until the PR number is known: `hardening` for the crashes (defects 16 and 17) and the nesting limit, which is the section `newsfragments/README.md` defines for crashes and unbounded work on corrupt input; `serialisation` for reader and writer behaviour, including the dump names and the per-axis units; `bugfix` for the return value, the KeyMap side effect and the `StcsLen` clamp.
- One prologue history entry dated with the day, one line per defect.

### 3. The Moc whole-sky fix (defect 11)

`src/moc.c`, `NegateRanges` (6731): when there are no ranges to negate (`start >= this->nrange`) and a negation was asked for, add the single range `0` to `12*4^order - 1` at `order`, so that negating nothing gives everything, as issue 116 proposes for its defect 2.
The builder reads `AddRegion` (2464 onward) to confirm the call sites that reach the early return with a whole-sky Region: the negated NullRegion of `AllSky`, and an Interval whose sky axes are unbounded.
Assertions in `ast_tester/testmoc.c`: at `MaxOrder = MinOrder = 8`, a negated NullRegion on an ICRS SkyFrame gives a Moc whose MocArea is the whole sky and whose normalised length is 12 cells at order 0; the Interval `TimeInterval TT 1996-01-01T00:00:00 1996-01-01T00:30:00 AllSky ICRS` reads to likewise; a Circle of radius 170 degrees at order 1 is not empty; a Circle of radius 1 degree is unchanged.
A fragment under `bugfix`, and a comment on issue 116 is Tim's to post.
The corpus `.moc` files are the CDS crate's and do not change; the Rust port's `CDS_MOC_EXCLUDED` shrinks when it syncs.

### 4. The dump item names (defect 8 and the FITS native encoding)

1. Each of the twenty-two names above is written with a name of at most six characters, chosen by the builder in the style of the existing abbreviations (`FitsDg`, `FitsRn`), unique within its class's dump, and distinct from every other item of that class in the first six characters, since that is what the FITS keyword carries.
2. Each loader reads the new name and, when it is absent, the old one, for every data type including Object items (`astReadObject` for `RegionA` and `RegionB` in `cmpregion.c` and `prism.c`), so that every Native dump written by an earlier version still loads with the same values.
   The FITS native reader cannot deliver an old long name, so nothing is done for headers already written.
3. Two guards. A source scan, as a ctest driven by a CMake script, fails on any `astWrite<X>( channel, "<name>" )` in `src/*.c` whose name is longer than six characters, so that the rule cannot drift again.
   A round trip, in a new `ast_tester/testdumpnames.c`, writes an instance of each affected class with the renamed attributes set through a FitsChan with `Encoding=NATIVE` and through a plain Channel, reads each back, and asserts the attribute values and, for CmpRegion and Prism, that the Region reads at all and equals the original.
   A third check in the same program loads a Native dump that uses each old name and asserts the value, so the fallback is pinned.
4. The committed Native dumps that hold one of the renamed items (about fifty files: the simplify oracle's, the STC-S corpus's `.native` files, and a few others) must still match what the library writes where a test compares dump text.
   Those outside the STC-S corpus are updated by a scripted substitution of the item line (`^ *RegionA = ` to the new name, and so on), not regenerated, so that the diff holds those lines and nothing else; the corpus `.native` files are recaptured with `check_stcs_corpus --write` and must differ in those lines alone.
   `ast_tester/fixtures/stcs/README.md` notes that the Rust and Java ports apply the same substitution to their copies and read both spellings.
5. One prologue history entry per file changed; a `serialisation` fragment saying that an Object written into a FITS header with `Encoding=NATIVE` now keeps every attribute, that a CmpRegion or Prism so written now reads back, that Native dumps from earlier versions still load, and that a dump written by this version is read by an earlier version with those items ignored (or refused when the Channel's `Strict` attribute is set).
6. The report's defect 8 Status line and the Rust port's quirks entry for it point here; the Rust port's Native parser mirrors the fallback when it syncs.

## Verification

```shell
cmake --build build-dev
PRE=$(gcc -print-file-name=libasan.so):$PWD/build-dev/libast_pal.so.9:$PWD/build-dev/libast_cminpack.so.9
env LD_PRELOAD=$PRE ctest --test-dir build-dev --output-on-failure
cmake --build build-rel
env LD_PRELOAD=$PWD/build-rel/libast_pal.so.9:$PWD/build-rel/libast_cminpack.so.9 ctest --test-dir build-rel -R 'stcs_corpus|teststcschan|testmoc' --output-on-failure
```

- Each assertion is written before its fix and shown to fail on the branch's code, then to pass.
- Each recaptured expectation file is diffed against the committed one and the difference explained in the commit message.
- Valgrind (`--track-origins=yes`) on `check_stcs_corpus` for the documents of defects 7, 16 and 17 reports nothing.
- Pull request 123's CI is green on every configuration before the defects PR is opened.
- The nesting probe's figures above are the design's evidence; the builder need not repeat them.
- For the dump names: every ctest passes with the substituted fixtures, the diff of the fixture tree holds only item lines, and the FITS native round trip of a CmpRegion fails on master's code and passes after.

## Left to the builder

- Exact wording of the new warnings and error messages, within AST's style.
- The names of the new documents and the order of the commits within each group.
- Whether `test4` lives in one function or several, and where the YamlChan assertion goes.
- A CMake target for regenerating every row, if it earns its place.
- Tolerances for the uncertainty widths in the defect 7 assertion, using the file's `assertd`.
- How `--write` reports a row whose capture then fails its own check.
- The six-character spellings of the twenty-two names, and the script that substitutes them in the fixture dumps.
