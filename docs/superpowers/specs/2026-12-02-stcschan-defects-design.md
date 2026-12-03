# Design: three StcsChan defects reported by the Rust port

Date: 2026-12-02
Branch: `u/timj/stcschan-c-fixes`

## Purpose

The Rust port of AST is written function by function from the C source.
While designing its StcsChan, a review of `src/stcschan.c` found three paths on which the C fails, and each was reproduced against a build of master (report: `2026-12-02-stcschan-c-defects.md`).
None is reached by `ast_tester/teststcschan.c`, whose documents use Circle, Box and the compound operators and never write an all-sky Region.

| | Defect | Effect |
|---|---|---|
| 1 | `ReadSpaceArgs` stores the PositionInterval upper limits under `DLOLIMIT` (`src/stcschan.c:4937`), so `DHILIMIT` is never written and `MakeSpaceRegion` fails with AST__MPKER | No PositionInterval can be read, and AST cannot read what it writes for a Box or an Interval |
| 2 | `GetRegionProps` tests `Negated` (`src/stcschan.c:1506`) before its negated-NullRegion branch (`:1520`), so the AllSky branch is dead | AllSky is read but can never be written; a negated NullRegion is refused as unsupported |
| 3 | `Read` formats the "Unsupported units" error (`src/stcschan.c:2973`) from a `WordContext` and a buffer pointer it never initialises | `Circle ICRS 10 20 1 unit m` crashes `astRead` |

Fixing them in C lets the port carry corrected behaviour instead of recording three quirks, and restores the documented promise that anything `astRead` returns can be written again.

## Goals

- A PositionInterval reads to a Box, and a Box or Interval written as STC-S reads back.
- `AllSky` reads to a negated NullRegion and writes back as `AllSky`, and a negated NullRegion built directly writes the same way.
- A spatial unit AST does not accept for a spherical frame reports AST__BADIN with a defined message and does not crash.
- Each fix has an explicit C assertion in `ast_tester/teststcschan.c` that fails on the unfixed code.

## Non-goals

- No STC-S document corpus or fixture files.
  Tim decided (2026-12-02) that the Rust port will write the corpus, validate it with the CDS Rust STC-S and MOC tooling, and copy it back here later.
- The trailing space on every written line stays; the existing test's sink already strips it and the report does not count it as a defect.
- The Fortran test `teststcschan.f` is not changed.
- No other error or warning text changes.

## Anti-goals

- Adding a KeyMap property so that `Read` can quote a document fragment in one error message.
  Users would see the key in `StcsProps` output for the sake of one message.
- Changing the STC-S text written for a PositionInterval.
  The string property `HILIMIT` was already right, so written documents must come out byte for byte as before.

## Constraints

- British spelling in code comments, prologue, fragments and this document.
- A dated history entry in the `stcschan.c` prologue, as `CLAUDE.md` requires.
- No new compiler warnings, and clean under the AddressSanitizer and UndefinedBehaviorSanitizer build in `build-dev`, which is configured for C11.
- A news fragment per user-visible change in `newsfragments/`.
- Nothing is pushed.

## Approaches

**Defect 1** has one fix: write the second vector under `DHILIMIT`.

**Defect 2.**
Reorder the two branches so the negated-NullRegion test comes first, or keep the order and exclude NullRegion inside the `Negated` condition.
Both are equivalent; the reorder reads naturally and matches the report, so it was picked.

**Defect 3.**
Drop the fragment and quote the `UNIT` value alone, or have `ReadProps` store a fragment around the unit word in the properties KeyMap for `Read` to quote.
`Read` has no words left at that point, every other error after `ReadProps` quotes properties only, and the second option adds a user-visible key.
Dropping the fragment was picked.

**Where the assertions go.**
A `test3` in `ast_tester/teststcschan.c` with in-memory documents like the six already there, or a new program.
A new program splits StcsChan coverage across two files for no gain, so `test3` was picked.

**A C-side STC-S corpus** was considered and rejected by Tim; see Non-goals.

## The changes

1. `src/stcschan.c:4937`: store the upper limits under `DHILIMIT`.
2. `GetRegionProps`: test `astIsANullRegion( spreg ) && astGetNegated( spreg )` first and set `ALLSKY_ID`; the general `Negated` branch follows it unchanged.
3. `Read`: the "Unsupported units" error names the unit through `cval` only, and the `con` and `fbuf` declarations are removed from `Read`.
4. `ast_tester/teststcschan.c` gains `test3`, called from `main`, and a header line saying `test3` has no Fortran counterpart.
   It checks, in order:
   - `PositionInterval ICRS 10 20 30 40` reads to a Box whose bounds are 10 to 30 and 20 to 40 degrees.
   - A Box on an ICRS SkyFrame writes as `PositionInterval ICRS TOPOCENTER 10 20 30 40` and that line reads back to a Box with the same bounds.
   - `AllSky ICRS` reads to a NullRegion with `Negated` set, and writing it back gives one object and the single line `AllSky ICRS TOPOCENTER` with no warnings.
   - A negated NullRegion on an ICRS SkyFrame built directly writes the same line.
   - A negated Circle still writes through the `Not` path, and a plain NullRegion is still refused with the "does not support NullRegion" warning, so the reorder changed nothing else.
   - `Circle ICRS 10 20 1 unit m` sets status AST__BADIN, returns no object, and the error text names `m`, captured through `astSetPutErr` for that check only.
5. One history entry in the `stcschan.c` prologue dated 2-DEC-2026 (TIMJ), with a line per defect.
6. Three `serialisation` fragments, named with a `+` prefix because there is no pull request yet: `+stcschan-position-interval`, `+stcschan-allsky` and `+stcschan-unit-crash`.
7. One commit per defect on this branch, each carrying its code change, its part of `test3`, its history line and its fragment.
   The first commit creates `test3`; the others extend it.

## Verification

```shell
cmake --build build-dev
ctest --test-dir build-dev -R teststcschan --output-on-failure
```

Each part of `test3` is written before its fix and shown to fail on master's code, then shown to pass after it.
The AllSky line is confirmed by running, not assumed: the spatial writer never takes the Region's bounds, and `astGetUnc` returns NULL for a default uncertainty, so no other path should see the unbounded Region.

## Left to the builder

- Exact tolerances for the Box bounds in radians, using the file's `assertd`.
- How the error text is captured: `astSetPutErr` around the check, restoring the default afterwards if `error.c` offers a way, otherwise left installed with a note.
- Whether the negated Circle's `Not` line is compared exactly or only on its first word.
