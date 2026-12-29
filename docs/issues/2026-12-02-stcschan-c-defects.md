# Defects found porting StcsChan

**Status:** open
**Date:** 3 December 2026
**Affects:** `src/stcschan.c`, `src/moc.c` (defect 11) and `src/keymap.c` (defect 14).

These defects in the C library were found while designing and porting the Rust StcsChan.
The numbers are those that the port uses, and the ones that are missing have been fixed.
The line numbers are at `37f52a20`.
Each was found by reading the source or by the corpus comparison, and then confirmed by running a C program against a CMake build of the C library: Appendix C for 5 to 14 and Appendix F for 16 to 19, with valgrind's reports in Appendices D and F.
The programs were run again on 29 December 2026, at `591b351c`, and every defect in the table was still there.

| | Defect | Effect | Severity | Status |
|---|---|---|---|---|
| 5 | `StoreTimeProp` formats with a clone of the Region's TimeFrame when Format is set, and clears its TimeOrigin | A time in a TimeFrame with a TimeOrigin and a Format is written as an absolute time: 1858 instead of 1995 | Wrong output | Open |
| 6 | `Write` returns 1 for an object it refuses | `astWrite` reports one object written for a SkyFrame or an empty KeyMap, though it wrote nothing | Wrong return value | Open |
| 7 | `Read` averages an Error range with an element of `vals` it never set | The uncertainty of a space sub-phrase with between `naxes` and `2*naxes` Error values depends on the stack | Undefined result | Open |
| 8 | `Dump` writes attribute names longer than the Native reader accepts | A StcsChan dump with StcsCoords or StcsProps set cannot be read back | Functional, round trip broken | Open |
| 9 | `PutRegionProps` sets and clears KeyError on the caller's own KeyMaps | Writing a properties KeyMap leaves its space sub-phrase KeyMaps with KeyError set to false | Side effect on the caller's object | Open |
| 10 | `GetFmt` goes back to the first word's format when the word asked for is the last | The last of several numbers is written in the first one's format, which can drop digits | Wrong output | Open |
| 11 | `astAddRegion` adds no cells for a Region covering the whole sky (`moc.c`) | The Moc of `AllSky`, and of a Region that simplifies to it, is empty | Wrong output | Open |
| 12 | `WriteProps` writes a Position's position a second time | `Position ICRS 10 20` is written as `Position ICRS TOPOCENTER 10 20 10 20`, which the reader rejects | Functional, round trip broken | Open |
| 13 | `GetRegionProps` describes an Interval as a PositionInterval even when its sky bounds are undefined | `AllSky` after a time sub-phrase reads to a Region that writes nothing, with two warnings | Functional, round trip broken | Open |
| 14 | KeyMap has no `astEqual` of its own (`keymap.c`) | `astEqual` compares the class of two KeyMaps and not their contents, so any two are equal | Wrong result | Open |
| 16 | `ReadProps` compares the NULL word at the end of the text after a redshift `unit` or type | `RedshiftInterval 1 2 unit` and `Redshift VELOCITY` crash `astRead` with SIGSEGV | Crash on malformed input | Open |
| 17 | `Read` frees the words of a units split it never made, counted by an uninitialized `nword` | `SPHER3` and `UNITSPHER` report their error and then crash `astRead` with SIGSEGV on some runs | Crash on unsupported input | Open |
| 18 | `Read` sets no System for a redshift with no Doppler definition, and `WriteRegion` defaults its type differently | `Redshift TOPOCENTER 0.5` cannot be written; with a Resolution it is written as an optical velocity of −299787 km/s | Functional, round trip broken | Open |
| 19 | `GetRegionProps` formats every Polygon vertex with the format of the first vertex word | `Polygon ICRS 10 22.125 11.5 21.25 10.75 20` is written as `Polygon ICRS TOPOCENTER 10 22 12 21 11 20`; a Box in ICRS is written as a Polygon whose text is not a fixed point | Wrong output | Open |

## How they were found

The Rust port is written function by function from the C source, and is tested with a corpus of STC-S documents that covers the shapes and error paths of the reader and writer (`ast_tester/fixtures/stcs`).
The defects were found by reading each function, and when the port and C disagreed or C failed on a document of the corpus.
The documents of defects 16 to 18 are not in the corpus, as C crashes on them or cannot write them back.
Each is recorded, with what the port does about it, in an entry of the port's `docs/issues/c-library-quirks.md`, which the section names by its heading.

## Defect 5: a time with a Format is written without its TimeOrigin

### Source

`StoreTimeProp` formats a time with a TimeFrame `fmtfrm`.
When the TimeFrame `frm` of the time sub-phrase has its Format set, `fmtfrm` is that TimeFrame itself rather than a copy (`stcschan.c:5892-5893`):

```c
   if( astTestFormat( frm, 0 ) ) {
      fmtfrm = astClone( frm );
```

`frm` is the sub-phrase Region's own Frame (`spfrm = astRegFrame( spreg )`, `stcschan.c:6776`; `RegFrame` returns `astGetFrame` of the Region's FrameSet, a pointer to the Frame and not a copy, `region.c:4296`).
`StoreTimeProp` then clears the TimeOrigin of `fmtfrm` and converts from `frm` to `fmtfrm` (`stcschan.c:5953` and `5956`):

```c
   astClearTimeOrigin( fmtfrm );
   ...
   fs = astConvert( frm, fmtfrm, "" );
```

Both pointers name the same Frame, whose TimeOrigin is now cleared, so the conversion is a UnitMap and the time, an offset from the TimeOrigin, is formatted as an absolute time.

### Observed

A time Interval from 0.5 to 1 day after MJD 50000 (Appendix C, case `timeorigin`):

```
   [TimeInterval TT TOPOCENTER 1995-10-10T12:00:32.2 1995-10-11T00:00:32.2 ]
   ...
   with Format=iso.0T:
   [TimeInterval TT TOPOCENTER 1858-11-17T12:00:00 1858-11-18T00:00:00 ]
```

The caller's Interval keeps its TimeOrigin (the probe reads it back set after the write); the Frame cleared is the one inside the Region the write splits from it.

### Recorded, and the port

`c-library-quirks.md`, "An STC-S write of a time in a TimeFrame with a set Format ignores its TimeOrigin".
The port formats with a copy whose TimeOrigin is cleared and writes `1995-10-10T12:00:32 1995-10-11T00:00:32` (`a_time_with_a_format_is_written_as_an_absolute_time` in `test_stcschan.rs`).

### Status

Open.
A fix: `astCopy( frm )` in place of `astClone( frm )` at `stcschan.c:5893`.

## Defect 6: a refused object is reported as written

### Source

For an Object that is neither a Region nor a KeyMap, and for a KeyMap holding nothing it can write, `Write` adds a warning (`stcschan.c:6230` and `6198`) and goes on with no AREA and no COORDS, where (`stcschan.c:6245` and `6256`)

```c
      ret = coords ? WriteRegion( this, coords, props, status ) : 1;
      ...
      if( ret ) WriteProps( this, props, status );
```

sets `ret` to 1 and writes the empty properties KeyMap, which writes nothing.

### Observed

Appendix C, case `refused`:

```
   a SkyFrame:
   write -> 1, status 0
   W: Failed to write out a SkyFrame through a StcsChan. The StcsChan class cannot be used to write out a SkyFrame.
   an empty KeyMap:
   write -> 1, status 0
   W: The supplied KeyMap does not contains anything that can be written out through a StcsChan.
   a NullRegion:
   write -> 0, status 0
```

So `astWrite` returns 1 for a SkyFrame or an empty KeyMap and 0 for a Region it cannot describe.

### Recorded, and the port

`c-library-quirks.md`, "An StcsChan write of an object it cannot write returns 1".
The port mirrors it, and its documentation of `write` for StcsChan says so: "An object that is neither a Region nor a KeyMap, or a KeyMap with nothing to write, adds a warning, writes nothing and returns 1."

### Status

Open.
A fix: set `ret` to 0 with each of the warnings.

## Defect 7: an Error range is averaged with memory never set

### Source

`Read` reads up to `2*naxes` Error values into the local array `vals` and, when there are more than `naxes`, takes each axis's error as the mean of its value and the value `naxes` places later (`stcschan.c:3068-3076`):

```c
      if( astMapGet1D( props, "DERROR", 2*naxes, &nval, vals ) ) {
         if( nval > naxes ) {
            ...
            for( iaxis = 0; iaxis < naxes; iaxis++ ) {
               vals[ iaxis ] = 0.5*( vals[ iaxis ] + vals[ iaxis + naxes ] );
```

With more than `naxes` values but fewer than `2*naxes`, as in `Error 0.1 0.2 0.3` for two axes, `vals[ iaxis + naxes ]` at line 3075 is an element `astMapGet1D` did not set.

### Observed

Appendix C, case `errorrange`, gives an uncertainty whose second axis depends on that element:

```
   read 'Circle ICRS 10 20 1 Error 0.1 0.2 0.3' -> Circle, status 0
   ...
   uncertainty widths (arcsec): 1532.41 719.085
```

and valgrind reports "Conditional jump or move depends on uninitialised value(s)" in `astInitBox_` called from `SetUnc` called from `Read`, with the value "created by a stack allocation at astRead_" (Appendix D).

### Recorded, and the port

`c-library-quirks.md`, "An STC-S space Error range of fewer than two values per axis is averaged with unset memory".
The port gives such an axis the one value it has, with C's warning (`an_error_range_is_replaced_by_its_mid_value` in `test_stcschan.rs`).

### Status

Open.
A fix: report an error unless the number of values is one, `naxes` or `2*naxes`, or replicate the last value as the branch below does for too few.

## Defect 8: a StcsChan dump with StcsCoords or StcsProps set cannot be read back

### Source

`Dump` writes the attributes under their own names (`stcschan.c:8058` and `8066`), `StcsCoords` (ten characters) and `StcsProps` (nine), while the Native reader matches a name of at most eight (`MAX_NAME "8"`, `channel.c:150`, used at `channel.c:1200` and `1231`) and reports anything else as "Cannot interpret the input data" (`channel.c:1302`).

### Observed

Appendix C, case `dump`:

```
   [    StcsCoords = 1 	# Read the STC Coordinates component]
   ...
   ERR: astRead(Channel): Cannot interpret the input data: "StcsCoords = 1".
   ERR: Error while reading a StcsChan from a Channel.
   read back -> NULL, status 233933202
```

(233933202 is AST__BADIN.) `StcsArea` (eight characters) and `StcsLen` read back.

### Recorded, and the port

`c-library-quirks.md`, "A StcsChan dump with a set StcsCoords or StcsProps cannot be read back", which also cites the oracle case `stcschan_set` in `tools/oracle_fixtures/channel_dump_probe.c`.
The port mirrors it, as its Native parser has the same limit (`unreadable_dumps_match_c` in `test_channel_dump_oracle.rs`).

### Status

Open.
A fix: write and read names of at most eight characters, such as `StcsCrd` and `StcsPrp`.

## Defect 9: writing a properties KeyMap clears KeyError in the caller's KeyMaps

### Source

When the Object written is a KeyMap holding a sub-phrase key, `Write` uses it as the properties through a second pointer, not a copy (`stcschan.c:6185`, `props = astClone( object )`), and `WriteProps` takes `SPACE_PROPS` from it with `astMapGet0A`, which returns a pointer to the stored KeyMap.
`PutRegionProps` calls `astSetKeyError( km, 1 )` on entry and `astSetKeyError( km, 0 )` before it returns (`stcschan.c:2435` and `2553`), and `SetKeyError` sets the attribute in every KeyMap held in `km` at any depth (`keymap.c:9580`, the recursion at `keymap.c:9651`).

### Observed

Appendix C, case `keyerror`, writes a Union whose first argument KeyMap has KeyError set:

```
   before: SPACE_PROPS KeyError set 0; REGION1 KeyError 1
   [Union ICRS ( Circle 1 2 3 Circle 4 5 6 ) ]
   write -> 1, status 0
   after:  SPACE_PROPS KeyError set 1, value 0; REGION1 KeyError 0
```

### Recorded, and the port

`c-library-quirks.md`, "An STC-S write of a properties KeyMap clears KeyError in the caller's space sub-phrase KeyMap".
The port works on owned copies, so the caller's KeyMap is unchanged; the text written is the same.
The related entry "An STC-S write of a KeyMap changes the properties KeyMap it is given" records the other side effect of the same aliasing.

### Status

Open.
A fix: give `PutRegionProps` a deep copy (`astCopy`) of the space sub-phrase KeyMap.

## Defect 10: the last of several numbers takes the first one's format

### Source

`GetFmt` chooses the format of the `i`th word of a property by counting the digits of each word up to it, and goes back to the first word's counts when it reaches the end of the property (`stcschan.c:1189-1196`):

```c
/* If we find the terminating null before we have found the i'th word,
   break out of the loop using the first word instead of the i'th word. */
         if( *p == 0 ) {
            exp = exp0;
            before = before0;
            after = after0;
            break;
         }
```

The test is reached after the `i`th word has been counted too, so when that word is the last one the loop takes the first word's counts, which the comment intends only for an `i` past the end.

### Observed

Appendix C, case `getfmt`, reads two Circles and writes them back:

```
   read 'Circle ICRS 10.25 20.1e0 1' -> KeyMap, status 0
   [Circle ICRS TOPOCENTER 10.25 20.10 1 ]
   read 'Circle ICRS 20.1e0 10.25 1' -> KeyMap, status 0
   [Circle ICRS TOPOCENTER 20.1 10.2 1 ]
```

The second center value takes the first's format each time: `%.2f` from `10.25`, and `%.3g` from `20.1e0`, which writes `10.25` as `10.2`.

### Recorded, and the port

`c-library-quirks.md`, "An STC-S value written for the last of several words takes the format of the first".
The port mirrors it (`get_fmt` in `write.rs`).

### Status

Open.
A fix: go back to the first word only when the end is reached before word `i`, as in `if( *p == 0 && j < i )`.

## Defect 11: the Moc of a Region covering the whole sky is empty

### Source

`astAddRegion` (`moc.c` `AddRegion`, from `moc.c:2464`) adds no cells for a Region covering the whole sky.
Reading the source, the cells are lost in the negation that ends the search.
`AddRegion` records the Region's `Negated` flag and clears it (`negated = astGetNegated( picked )`, `moc.c:2688`), and negates the Region itself when `RegionBeyondBox` finds that it extends beyond the box round its boundary (`moc.c:2886-2888`).
For the negated NullRegion that `AllSky` reads to, the search is of a NullRegion, and for an Interval with unbounded sky axes it is of the Interval's complement; either way it finds no cells.
`NegateRanges` then returns at once for a Moc with no ranges (`moc.c:6784-6786`, "Nothing to do if the Moc is empty, or no ranges are to be negated"), so the negation of no cells is no cells rather than the whole sky.
This is the early return of the quirks entry "A Moc of a Region covering nearly the whole sky is empty at low orders", reported upstream as [Starlink/ast issue 116](https://github.com/Starlink/ast/issues/116); the path through it was read from the source and not re-probed.

### Observed

Appendix C, case `moc`, at MaxOrder and MinOrder 8:

```
   read 'AllSky ICRS' -> NullRegion, status 0
   MocLength 0
   read 'Circle ICRS 10 20 1' -> Circle, status 0
   MocLength 25
```

The whole sky is 12 cells at order 0.
The quirks entry records the same for `Union ICRS ( AllSky Circle 10 20 1 )` and for `TimeInterval ... AllSky ICRS`, whose Interval has unbounded sky axes.

### Recorded, and the port

`c-library-quirks.md`, "A Moc of a Region covering the whole sky is empty".
The port's Moc gives the same empty Moc, as its `add_region` follows C's; `CDS_MOC_EXCLUDED` in `test_stcschan_corpus.rs` holds the four corpus documents for which the CDS `moc` crate gives the whole sky, and `excluded_documents_still_disagree` fails when one starts agreeing.

### Status

Open.
A fix, the one issue 116 proposes for `NegateRanges`: when the ranges to be negated are empty, add the single range from 0 to 12·4^order − 1.

## Defect 12: a Position is written with its position twice

### Source

For a PointList, `GetRegionProps` stores the point as the `POSITION` item of the space sub-phrase (`stcschan.c:1800`), and `PutRegionProps` writes it as the shape's arguments (`stcschan.c:2473-2474`).
`WriteProps` then writes `POSITION` again, as the sub-phrase's Position property, with no prefix because the identifier is `Position` (`stcschan.c:6387-6388`):

```c
      prefix = !astChrMatch( id, "Position" ) ? "Position " : NULL;
      line = AddItem( this, spprops, "POSITION", prefix, line, &nc, &crem, linelen, status );
```

### Observed

Appendix C, case `position`:

```
   read 'Position ICRS 10 20' -> KeyMap, status 0
   [Position ICRS TOPOCENTER 10 20 10 20 ]
   write -> 1, status 0
   ERR: astRead(StcsChan): Unsupported or irrelevant word '10' found in STC-S space sub-phrase: 'Position ICRS TOPOCENTER 10 20 10'.
   read 'Position ICRS TOPOCENTER 10 20 10 20 ' -> NULL, status 233933202
```

So no PointList written by a StcsChan can be read back.

### Recorded, and the port

`c-library-quirks.md`, "An STC-S Position sub-phrase is written with its position twice".
The port writes what C writes; the corpus document `position.stcs` holds it, in `READ_BACK_EXCLUDED` in `test_stcschan_corpus.rs`.

### Status

Open.
A fix: skip the Position property in `WriteProps` when the identifier is `Position`.

## Defect 13: AllSky after a time sub-phrase reads to a Region that writes nothing

### Source

`TimeInterval TT 1996-01-01T00:00:00 1996-01-01T00:30:00 AllSky ICRS` reads to an Interval whose sky axes are unbounded.
`GetRegionProps` describes an Interval as a PositionInterval, which needs bounds, and refuses one whose bound is undefined (`stcschan.c:1603-1609` and `1627-1633`):

```c
         if( lbnd[ i ] == AST__BAD || lbnd[ i ] == DBL_MAX ||
             lbnd[ i ] == -DBL_MAX ) {
            astAddWarning( this, 1, "Spatial axis %d has an undefined "
                           "lower limit.", "astWrite", status, i + 1 );
```

with the same for the upper limit, the warnings at lines 1605 and 1629.

### Observed

Appendix C, case `allsky`:

```
   read 'TimeInterval TT 1996-01-01T00:00:00 1996-01-01T00:30:00 AllSky ICRS' -> Interval, status 0
   ...
   write -> 0, status 0
   W: Spatial axis 1 has an undefined lower limit.
   W: Spatial axis 1 has an undefined upper limit.
```

### Recorded, and the port

`c-library-quirks.md`, "An STC-S AllSky after a time sub-phrase reads to a Region that cannot be written".
The port mirrors it; the corpus document `timeinterval-allsky.stcs` holds it, in `WRITES_NOTHING_EXCLUDED`, with empty `.out` files.

### Status

Open.
A fix: write an Interval whose space axes are all unbounded as `AllSky`.

## Defect 14: astEqual takes any two KeyMaps to be equal

### Source

KeyMap does not override `astEqual`, and the Object version (`object.c:1926`) compares only the structure size and the class name.

### Observed

Appendix C, case `equal`, compares a KeyMap holding `ID` with one holding `NREG` and `FRAME`:

```
   astEqual -> 1
```

### Status

Open.
A fix: give KeyMap an `Equal` method that compares the entries.
`teststcschan.c` compares the dumps of two KeyMaps as text, because of this.

## Defect 16: a redshift sub-phrase ending at `unit` or at its type crashes the reader

### Source

`GetNextWord` returns NULL at the end of the text, and two places in `ReadProps` compare the word with a string without testing it.
After a `unit` in any sub-phrase, the test of the unit word against the units each sub-phrase allows begins (`stcschan.c:4497`):

```c
            while( ( timeid != NULL_ID && (  !strcmp( word, "s" ) ||
```

For a redshift sub-phrase, the last in a description, the word after `unit` is NULL when the text ends there.
After the redshift type, the test for a Doppler definition is (`stcschan.c:4436-4441`):

```c
         if( astChrMatch( word, "VELOCITY" ) ||
             astChrMatch( word, "REDSHIFT" ) ) {
            astMapPut0C( props, "TYPE", word, NULL );
            word = GetNextWord( this, &con, status );
         }

         if( astChrMatch( word, "OPTICAL" ) ||
```

`astChrMatch` dereferences both of its arguments.

### Observed

Appendix F, cases `rs-unit-end` (`RedshiftInterval 1 2 unit`) and `rs-type-end` (`Redshift VELOCITY`): each crashes with SIGSEGV in three runs of three, and valgrind reports an "Invalid read of size 1" at address `0x0`, in `ReadProps` for the first and in `astChrMatch_` called from `ReadProps` for the second.
Neither document is complete STC-S, a `unit` needing a unit and a redshift a value, so AST is entitled to refuse both, but with an error, not a crash.

### Recorded, and the port

`c-library-quirks.md`, "An STC-S redshift sub-phrase ending at `unit` or at its type crashes the reader".
The port reports C's unsupported-units error for the first, showing the NULL word as `(null)` as C's message would, and for the second stores no Doppler definition and reads on; `c_crashes` in `crates/starlink-ast/tests/test_stcschan.rs` pins both.
No corpus document holds them, as C crashes on both.

### Status

Open.
A fix: test `word` for NULL before both comparisons.

## Defect 17: an unsupported space flavor crashes the reader after its error

### Source

`Read` reports an error for a flavor other than `SPHER2`, `CART1`, `CART2` and `CART3`, and goes on with no Frame (`stcschan.c:2900-2904`):

```c
         } else {
            astError( AST__BADIN, "astRead(StcsChan): Unsupported "
                      "space 'Flavor' (%s) found in STC-S description.",
                      status, cval );
         }
```

For a Frame that is not a SkyFrame it then splits the units property into words (`stcschan.c:3020`) and frees them (`stcschan.c:3033-3035`):

```c
         words = astChrSplit( cval, &nword );
         ...
         for( iaxis = 0; iaxis < nword; iaxis++ ) {
            words[ iaxis ] = astFree( words[ iaxis ] );
         }
```

With the error status set, `astChrSplit` returns NULL before it sets `*n` (`memory.c`, "Check the global error status"), and `nword` is a local that is never initialized (`stcschan.c:2606`), so the loop reads `words[ iaxis ]` through a NULL pointer for as many axes as the stack gave `nword`.

### Observed

Appendix F, cases `spher3` (`Circle ICRS SPHER3 10 20 30 1`) and `unitspher` (`Circle ICRS UNITSPHER 10 20 1`): each reports the error and then crashes with SIGSEGV in three runs of six; on the others `astRead` returns NULL with AST__BADIN.
valgrind reports "Conditional jump or move depends on uninitialised value(s)" in `Read`, with the value "created by a stack allocation" in `Read`.

### Recorded, and the port

`c-library-quirks.md`, "An STC-S `SPHER3` or `UNITSPHER` space flavor crashes the reader after its error".
The port reports the error and returns it (`a_three_dimensional_spherical_flavor_is_an_error` in `crates/starlink-ast/tests/test_stcschan.rs`).
No corpus document holds it, as C's result is not repeatable; the `SPHER3` document the final review asked for was dropped from the corpus for that reason.

### Status

Open.
A fix: initialize `nword` to 0, or skip the units when the status is bad.

## Defect 18: a redshift with no Doppler definition cannot be written

### Source

`Read` takes a redshift sub-phrase with no type to be of type `REDSHIFT` (`stcschan.c:3295`), but sets the System of its SpecFrame only inside the test for a Doppler definition (`stcschan.c:3300-3340`):

```c
      if( !astMapGet0C( props, "TYPE", &type ) ) type = "REDSHIFT";
      ...
      if( astMapGet0C( props, "DOPPLERDEF", &cval ) ){
```

So `Redshift TOPOCENTER 0.5` reads to a SpecFrame left at its default System, wavelength.
`WriteRegion` asks for a unit of `km/s` for any System but `AST__REDSHIFT` (`stcschan.c:7563`), which a wavelength axis refuses.
With a Resolution, PixSize or Size in the properties, `WriteRegion` instead converts the Region to the System its Type and DopplerDef give, taking a missing Type to be `VELOCITY` (`stcschan.c:7522`), where the reader took it to be `REDSHIFT`.

### Observed

Appendix F, cases `rs-redshift` and `rs-res`:

```
== rs-redshift
!! AST: Error in routine main at line 17 in file rw.c.
!  astMatch(SpecFrame): Inappropriate units (km/s) specified for a wavelength axis.
!  Unable to accommodate the attribute setting "Unit(1)=km/s".
read: KeyMap status 0
write: 0 status 233934002
== rs-res
read: KeyMap status 0
OUT[Redshift TOPOCENTER VELOCITY OPTICAL -299787.45800039015 Resolution 0.1 ]
write: 1 status 0
```

The first cannot be written at all; the second writes the redshift 0.5, held as a wavelength, as an optical velocity.

### Recorded, and the port

`c-library-quirks.md`, "An STC-S redshift with no Doppler definition reads to a wavelength axis and cannot be written".
The port mirrors both, with C's messages and text (`redshift_writes` in `crates/starlink-ast/tests/test_stcschan.rs`); the corpus documents of redshift sub-phrases give a type and a Doppler definition, or the `VELOCITY` type.

### Status

Open.
A fix: set the System to `AST__REDSHIFT` when there is no Doppler definition and the type is `REDSHIFT`, and default the type to `REDSHIFT` in `WriteRegion` as `Read` does.

## Defect 19: every vertex of a Polygon is written in the first vertex's format

### Source

The Polygon branch of `GetRegionProps` asks `GetFmt` once, for word 0 of the `VERTICES` property, and formats every vertex coordinate with the one format (`stcschan.c:1726-1737`):

```c
/* Create a string holding the formatted vertex axis values, scaling
   to the required units. Use the Frame's Digits attribute to specify
   how many digits to use when formatting the axis values. */
      GetFmt( "VERTICES", spprops, 0, defdigs, fmt, status );
      nc = 0;
      for( j = 0; j < np; j++ ) {
         p = points + j;
         for( i = 0; i < nspace; i++ ) {
            if( *p != AST__BAD ) {
               FormatValue( buf, sizeof( buf ), fmt, scale*(*p), status );
```

`GetFmt` derives a format from the digits of the word asked for, so every vertex is written with the digits of the first vertex's longitude.
This is not defect 10, which is `GetFmt`'s own fallback to the first word when the word asked for is the last; here the caller asks for the first word every time.

### Observed

Appendix F, "Defect 19", reads each text and writes it back, then reads the written text and writes it again:

```
Polygon ICRS 10 22.125 11.5 21.25 10.75 20
  -> Polygon ICRS TOPOCENTER 10 22 12 21 11 20
Polygon ICRS 10.75 22.125 11.5 21.25 10 20
  -> Polygon ICRS TOPOCENTER 10.75 22.12 11.50 21.25 10.00 20.00
Box ICRS 10 20 4 6
  -> Polygon ICRS TOPOCENTER 7.830413 22.98523 12.16959 22.98523 12.08844 16.98936 7.911559 16.98936
  -> Polygon ICRS TOPOCENTER 7.830413 22.985230 12.169590 22.985230 12.088440 16.989360 7.911559 16.989360
```

The first text has four of its six values rounded to integers, the format of `10`, so the Polygon written is not the one read; the written text then reads and writes as itself, so nothing later shows the loss.
The second shows the format is the first word's, `%.2f` from `10.75`.
The third is a Box in ICRS, which AST writes as a Polygon: it was not read from STC-S, so it has no `VERTICES` property and takes the default `%.7g`; read back, the text sets the format from its first word, `%.6f` from `7.830413`, and is written differently, so the written text of a Box is not a fixed point.
The CDS `stc-s` crate (0.1.0) prints the first text back as `Polygon ICRS 10 22.125 11.5 21.25 10.75 20`, and the CDS `moc` crate's `stcs2moc` makes different MOCs from that text and from the text AST writes for it (422 and 487 cells at order 10, 5990 and 7078 at order 12).

### Recorded, and the port

`c-library-quirks.md`, "An STC-S Polygon is written with every vertex in the first vertex's format".
The port writes the same three texts (`write.rs`, the Polygon branch of `get_region_props`, `get_fmt("VERTICES", spprops, 0, defdigs)`), checked with a program using its public API that reads with StcsArea, StcsCoords and StcsProps set and writes at Indent 0 and StcsLength 70.
The port's `box-icrs` document is read in `tools/oracle_fixtures/stcschan_read_probe.c` but is not a corpus document, because its `.out` text reads and then writes other text, which neither the corpus's fixed-point check nor `READ_BACK_EXCLUDED` describes.

### Status

Open.
A fix: ask `GetFmt` for word `j*nspace + i` inside the loop over vertices, so each value is written with its own digits, together with the fix of defect 10 so that the last word keeps its own format.

## Appendix C: reproducer for defects 5 to 14

Built against a cmake build of `37f52a20` (`git archive 37f52a20` configured with `-DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=OFF -DAST_BUILD_FORTRAN=OFF`) in `$R`, and run one case per process so that a crash ends only its own case:

```sh
gcc stcs_defects_probe.c -o probe -I "$R" -L "$R" \
  -Wl,-rpath,"$R" -Wl,--disable-new-dtags \
  -last -last_pal -last_cminpack -last_err \
  -last_grf3d -last_grf_5.6 -last_grf_3.2 -last_grf_2.0 -lyaml -lm
for c in timeorigin refused errorrange dump keyerror getfmt moc position allsky equal; do
  echo "\$ ./probe $c"; LD_LIBRARY_PATH= ./probe $c; echo "[exit $?]"
done
```

Output (status 233933202 is AST__BADIN):

```
$ ./probe timeorigin
== a time Interval in a TimeFrame with a TimeOrigin
   [TimeInterval TT TOPOCENTER 1995-10-10T12:00:32.2 1995-10-11T00:00:32.2 ]
   write -> 1, status 0
   TimeOrigin of the TimeFrame after that write: set 1
   with Format=iso.0T:
   [TimeInterval TT TOPOCENTER 1858-11-17T12:00:00 1858-11-18T00:00:00 ]
   write -> 1, status 0
   TimeOrigin of the Interval's Frame after the write: set 1
[exit 0]
$ ./probe refused
== objects the write cannot describe
   a SkyFrame:
   write -> 1, status 0
   W: Failed to write out a SkyFrame through a StcsChan. The StcsChan class cannot be used to write out a SkyFrame.
   an empty KeyMap:
   write -> 1, status 0
   W: The supplied KeyMap does not contains anything that can be written out through a StcsChan.
   a NullRegion:
   write -> 0, status 0
   W: The supplied NullRegion cannot be written out since STC-S does not support NullRegion regions.
[exit 0]
$ ./probe errorrange
== an Error of three values for two axes
   read 'Circle ICRS 10 20 1 Error 0.1 0.2 0.3' -> Circle, status 0
   W: AST only supports topocentric sky frames, so 'TOPOCENTER' will be used in place of 'UNKNOWNRefPos'.
   W: An STC-S space sub-phrase contains an Error range. AST does not support error ranges so the mid value will be used as the error.
   uncertainty widths (arcsec): 1532.41 719.085
[exit 0]
$ ./probe dump
== a StcsChan dump with StcsCoords set
   [ Begin StcsChan 	# STC-S I/O Channel]
   [    StcsCoords = 1 	# Read the STC Coordinates component]
   [ End StcsChan]
   ERR: AST: Error in routine main at line 139 in file stcs_defects_probe.c.
   ERR: astRead(Channel): Cannot interpret the input data: "StcsCoords = 1".
   ERR: Error while reading a StcsChan from a Channel.
   read back -> NULL, status 233933202
[exit 0]
$ ./probe keyerror
== KeyError of the caller's space sub-phrase KeyMaps
   before: SPACE_PROPS KeyError set 0; REGION1 KeyError 1
   [Union ICRS ( Circle 1 2 3 Circle 4 5 6 ) ]
   write -> 1, status 0
   after:  SPACE_PROPS KeyError set 1, value 0; REGION1 KeyError 0
[exit 0]
$ ./probe getfmt
== the format of the last of two words
   read 'Circle ICRS 10.25 20.1e0 1' -> KeyMap, status 0
   W: AST only supports topocentric sky frames, so 'TOPOCENTER' will be used in place of 'UNKNOWNRefPos'.
   [Circle ICRS TOPOCENTER 10.25 20.10 1 ]
   write -> 1, status 0
   read 'Circle ICRS 20.1e0 10.25 1' -> KeyMap, status 0
   W: AST only supports topocentric sky frames, so 'TOPOCENTER' will be used in place of 'UNKNOWNRefPos'.
   [Circle ICRS TOPOCENTER 20.1 10.2 1 ]
   write -> 1, status 0
[exit 0]
$ ./probe moc
== the Moc of a Region covering the whole sky
   read 'AllSky ICRS' -> NullRegion, status 0
   W: AST only supports topocentric sky frames, so 'TOPOCENTER' will be used in place of 'UNKNOWNRefPos'.
   MocLength 0
   read 'Circle ICRS 10 20 1' -> Circle, status 0
   W: AST only supports topocentric sky frames, so 'TOPOCENTER' will be used in place of 'UNKNOWNRefPos'.
   MocLength 25
[exit 0]
$ ./probe position
== a Position written and read back
   read 'Position ICRS 10 20' -> KeyMap, status 0
   W: AST only supports topocentric sky frames, so 'TOPOCENTER' will be used in place of 'UNKNOWNRefPos'.
   [Position ICRS TOPOCENTER 10 20 10 20 ]
   write -> 1, status 0
   ERR: AST: Error in routine read_doc at line 50 in file stcs_defects_probe.c.
   ERR: astRead(StcsChan): Unsupported or irrelevant word '10' found in STC-S space sub-phrase: 'Position ICRS TOPOCENTER 10 20 10'.
   read 'Position ICRS TOPOCENTER 10 20 10 20 ' -> NULL, status 233933202
[exit 0]
$ ./probe allsky
== AllSky after a time sub-phrase
   read 'TimeInterval TT 1996-01-01T00:00:00 1996-01-01T00:30:00 AllSky ICRS' -> Interval, status 0
   W: AST only supports topocentric time frames, so 'TOPOCENTER' will be used in place of 'UNKNOWNRefPos'.
   W: AST only supports topocentric sky frames, so 'TOPOCENTER' will be used in place of 'UNKNOWNRefPos'.
   write -> 0, status 0
   W: Spatial axis 1 has an undefined lower limit.
   W: Spatial axis 1 has an undefined upper limit.
[exit 0]
$ ./probe equal
== astEqual on two different KeyMaps
   astEqual -> 1
[exit 0]
```

### The program

`stcs_defects_probe.c`:

```c
/* Reproduces the StcsChan defects found while porting the class.
   Usage: stcs_defects_probe <case>, one case per run so that a crash ends
   only its own case. */
#include "ast.h"
#include <stdio.h>
#include <string.h>

static const char *doc;
static int done;
static const char *source( void ) {
   if( done ) return NULL;
   done = 1;
   return doc;
}

#define MAXL 16
static char lines[ MAXL ][ 400 ];
static int nlines;
static void sink( const char *line ) {
   printf( "   [%s]\n", line );
   if( nlines < MAXL ) {
      strncpy( lines[ nlines ], line, 399 );
      lines[ nlines++ ][ 399 ] = 0;
   }
}

static void puterr( int status, const char *msg ) {
   printf( "   ERR: %s\n", msg );
}

static void show_warnings( AstStcsChan *ch ) {
   AstKeyMap *km = astWarnings( ch );
   const char *msg;
   char key[ 20 ];
   int i;
   if( !km ) return;
   for( i = 1; i <= astMapSize( km ); i++ ) {
      snprintf( key, sizeof( key ), "Warning_%d", i );
      if( astMapGet0C( km, key, &msg ) ) printf( "   W: %s\n", msg );
   }
   km = astAnnul( km );
}

static AstObject *read_doc( const char *text, const char *attrs ) {
   AstStcsChan *ch = astStcsChan( source, NULL, "ReportLevel=3" );
   AstObject *obj;
   if( attrs ) astSet( ch, "%s", attrs );
   doc = text;
   done = 0;
   obj = astRead( ch );
   printf( "   read '%s' -> %s, status %d\n", text,
           obj ? astGetC( obj, "Class" ) : "NULL", astStatus );
   show_warnings( ch );
   if( !astOK ) astClearStatus;
   ch = astAnnul( ch );
   return obj;
}

static int write_obj( AstObject *obj ) {
   AstStcsChan *ch = astStcsChan( NULL, sink, "ReportLevel=3" );
   int n;
   nlines = 0;
   n = astWrite( ch, obj );
   printf( "   write -> %d, status %d\n", n, astStatus );
   show_warnings( ch );
   if( !astOK ) astClearStatus;
   ch = astAnnul( ch );
   return n;
}

int main( int argc, char **argv ) {
   const char *c = argc > 1 ? argv[ 1 ] : "";
   AstObject *obj;
   astSetPutErr( puterr );
   astBegin;

   if( !strcmp( c, "timeorigin" ) ) {
      double lo = 0.5, hi = 1.0;
      AstTimeFrame *tf;
      AstInterval *iv;
      printf( "== a time Interval in a TimeFrame with a TimeOrigin\n" );
      tf = astTimeFrame( "TimeOrigin=MJD 50000,TimeScale=TT" );
      iv = astInterval( tf, &lo, &hi, NULL, " " );
      write_obj( (AstObject *) iv );
      printf( "   TimeOrigin of the TimeFrame after that write: set %d\n",
              astTest( tf, "TimeOrigin" ) );
      astSet( tf, "Format=iso.0T" );
      iv = astInterval( tf, &lo, &hi, NULL, " " );
      printf( "   with Format=iso.0T:\n" );
      write_obj( (AstObject *) iv );
      {
         AstFrame *rf = astGetRegionFrame( iv );
         printf( "   TimeOrigin of the Interval's Frame after the write: set %d\n",
                 astTest( rf, "TimeOrigin" ) );
         rf = astAnnul( rf );
      }

   } else if( !strcmp( c, "refused" ) ) {
      AstSkyFrame *sf = astSkyFrame( "System=ICRS" );
      printf( "== objects the write cannot describe\n" );
      printf( "   a SkyFrame:\n" );
      write_obj( (AstObject *) sf );
      printf( "   an empty KeyMap:\n" );
      write_obj( (AstObject *) astKeyMap( " " ) );
      printf( "   a NullRegion:\n" );
      write_obj( (AstObject *) astNullRegion( sf, NULL, " " ) );

   } else if( !strcmp( c, "errorrange" ) ) {
      AstRegion *unc;
      double lbnd[ 2 ], ubnd[ 2 ];
      printf( "== an Error of three values for two axes\n" );
      obj = read_doc( "Circle ICRS 10 20 1 Error 0.1 0.2 0.3", NULL );
      if( obj ) {
         unc = astGetUnc( (AstRegion *) obj, 0 );
         astGetRegionBounds( unc, lbnd, ubnd );
         printf( "   uncertainty widths (arcsec): %.6g %.6g\n",
                 ( ubnd[ 0 ] - lbnd[ 0 ] )*AST__DR2D*3600.0,
                 ( ubnd[ 1 ] - lbnd[ 1 ] )*AST__DR2D*3600.0 );
      }

   } else if( !strcmp( c, "dump" ) ) {
      AstStcsChan *ch = astStcsChan( NULL, NULL, "StcsCoords=1" );
      AstChannel *in;
      AstObject *back;
      FILE *f;
      int i;
      printf( "== a StcsChan dump with StcsCoords set\n" );
      nlines = 0;
      astWrite( astChannel( NULL, sink, " " ), ch );
      f = fopen( "stcschan.dump", "w" );
      for( i = 0; i < nlines; i++ ) fprintf( f, "%s\n", lines[ i ] );
      fclose( f );
      in = astChannel( NULL, NULL, "SourceFile=stcschan.dump" );
      back = astRead( in );
      printf( "   read back -> %s, status %d\n",
              back ? astGetC( back, "Class" ) : "NULL", astStatus );

   } else if( !strcmp( c, "keyerror" ) ) {
      AstKeyMap *props = astKeyMap( " " ), *sp, *r1, *r2, *got, *gotr1;
      printf( "== KeyError of the caller's space sub-phrase KeyMaps\n" );
      sp = astKeyMap( " " );
      astMapPut0C( sp, "ID", "Union", NULL );
      astMapPut0C( sp, "FRAME", "ICRS", NULL );
      astMapPut0I( sp, "NREG", 2, NULL );
      r1 = astKeyMap( "KeyError=1" );
      astMapPut0C( r1, "ID", "Circle", NULL );
      astMapPut0C( r1, "CENTRE", "1 2", NULL );
      astMapPut0C( r1, "RADIUS", "3", NULL );
      r2 = astKeyMap( " " );
      astMapPut0C( r2, "ID", "Circle", NULL );
      astMapPut0C( r2, "CENTRE", "4 5", NULL );
      astMapPut0C( r2, "RADIUS", "6", NULL );
      astMapPut0A( sp, "REGION1", r1, NULL );
      astMapPut0A( sp, "REGION2", r2, NULL );
      astMapPut0A( props, "SPACE_PROPS", sp, NULL );
      astMapGet0A( props, "SPACE_PROPS", &got );
      astMapGet0A( got, "REGION1", &gotr1 );
      printf( "   before: SPACE_PROPS KeyError set %d; REGION1 KeyError %d\n",
              astTest( got, "KeyError" ), astGetI( gotr1, "KeyError" ) );
      write_obj( (AstObject *) props );
      printf( "   after:  SPACE_PROPS KeyError set %d, value %d; REGION1 KeyError %d\n",
              astTest( got, "KeyError" ), astGetI( got, "KeyError" ),
              astGetI( gotr1, "KeyError" ) );

   } else if( !strcmp( c, "getfmt" ) ) {
      printf( "== the format of the last of two words\n" );
      obj = read_doc( "Circle ICRS 10.25 20.1e0 1",
                      "StcsArea=1,StcsCoords=1,StcsProps=1" );
      if( obj ) write_obj( obj );
      obj = read_doc( "Circle ICRS 20.1e0 10.25 1",
                      "StcsArea=1,StcsCoords=1,StcsProps=1" );
      if( obj ) write_obj( obj );

   } else if( !strcmp( c, "moc" ) ) {
      const char *docs[] = { "AllSky ICRS", "Circle ICRS 10 20 1", NULL };
      int i;
      printf( "== the Moc of a Region covering the whole sky\n" );
      for( i = 0; docs[ i ]; i++ ) {
         AstMoc *moc;
         obj = read_doc( docs[ i ], NULL );
         moc = astMoc( "MaxOrder=8,MinOrder=8" );
         astAddRegion( moc, AST__OR, (AstRegion *) obj );
         printf( "   MocLength %d\n", astGetI( moc, "MocLength" ) );
      }

   } else if( !strcmp( c, "position" ) ) {
      int i;
      printf( "== a Position written and read back\n" );
      obj = read_doc( "Position ICRS 10 20",
                      "StcsArea=1,StcsCoords=1,StcsProps=1" );
      write_obj( obj );
      for( i = 0; i < nlines; i++ ) {
         read_doc( lines[ i ], "StcsArea=1,StcsCoords=1,StcsProps=1" );
      }

   } else if( !strcmp( c, "allsky" ) ) {
      printf( "== AllSky after a time sub-phrase\n" );
      obj = read_doc( "TimeInterval TT 1996-01-01T00:00:00 1996-01-01T00:30:00 AllSky ICRS", NULL );
      if( obj ) write_obj( obj );

   } else if( !strcmp( c, "equal" ) ) {
      AstKeyMap *a = astKeyMap( " " ), *b = astKeyMap( " " );
      printf( "== astEqual on two different KeyMaps\n" );
      astMapPut0C( a, "ID", "Circle", NULL );
      astMapPut0I( b, "NREG", 2, NULL );
      astMapPut0C( b, "FRAME", "ICRS", NULL );
      printf( "   astEqual -> %d\n", astEqual( a, b ) );
   }

   astEnd;
   return 0;
}
```

## Appendix D: valgrind on defect 7

Defect 7, `LD_LIBRARY_PATH= valgrind -q --track-origins=yes ./probe errorrange`, the first of its reports (valgrind gives 210 lines naming uninitialized values as the value spreads through the uncertainty's construction):

```
==3311033== Conditional jump or move depends on uninitialised value(s)
==3311033==    at 0x48B8643: astInitBox_ (in /lscratch/timj/ast-pin-37f52a20/build/libast.so.9.6.0)
==3311033==    by 0x48B890C: astBox_ (in /lscratch/timj/ast-pin-37f52a20/build/libast.so.9.6.0)
==3311033==    by 0x4DF5FFD: SetUnc (in /lscratch/timj/ast-pin-37f52a20/build/libast.so.9.6.0)
==3311033==    by 0x4E00DE2: Read (in /lscratch/timj/ast-pin-37f52a20/build/libast.so.9.6.0)
==3311033==    by 0x10A922: read_doc (in /lscratch/timj/stcs-probe/probe)
==3311033==    by 0x10B2A5: main (in /lscratch/timj/stcs-probe/probe)
==3311033==  Uninitialised value was created by a stack allocation
==3311033==    at 0x48C2963: astRead_ (in /lscratch/timj/ast-pin-37f52a20/build/libast.so.9.6.0)
==3311033==
```

## Appendix F: reproducer for defects 16 to 19

Built against a cmake build of `u/timj/stcs-corpus` at `5fa64ee5` in `$R` and run one document per process.
`rw.c` reads the file named on its command line through a StcsChan with StcsArea, StcsCoords and StcsProps set, prints the class read and the warnings, and writes what it read back through a StcsChan at Indent 0 and StcsLength 70:

```sh
gcc rw.c -o rw -I "$R" -L "$R" -Wl,-rpath,"$R" -Wl,--disable-new-dtags \
  -last -last_pal -last_cminpack -last_err \
  -last_grf3d -last_grf_5.6 -last_grf_3.2 -last_grf_2.0 -lyaml -lm
printf 'RedshiftInterval 1 2 unit' > rs-unit-end.stcs
printf 'Redshift VELOCITY' > rs-type-end.stcs
printf 'Circle ICRS SPHER3 10 20 30 1' > spher3.stcs
printf 'Circle ICRS UNITSPHER 10 20 1' > unitspher.stcs
printf 'Redshift TOPOCENTER 0.5' > rs-redshift.stcs
printf 'Redshift TOPOCENTER 0.5 Resolution 0.1' > rs-res.stcs
for n in rs-unit-end rs-type-end spher3 unitspher; do
  echo "== $n"; LD_LIBRARY_PATH= ./rw $n.stcs
done
```

Three runs of the loop (status 233933202 is AST__BADIN, 233934002 AST__BADUN):

```
--- run 1
== rs-unit-end
Segmentation fault (core dumped)
== rs-type-end
Segmentation fault (core dumped)
== spher3
!! AST: Error in routine main at line 13 in file rw.c.
!  astRead(StcsChan): Unsupported space 'Flavor' (SPHER3) found in STC-S description.
read: NULL status 233933202
== unitspher
!! AST: Error in routine main at line 13 in file rw.c.
!  astRead(StcsChan): Unsupported space 'Flavor' (UNITSPHER) found in STC-S description.
read: NULL status 233933202
--- run 2
== rs-unit-end
Segmentation fault (core dumped)
== rs-type-end
Segmentation fault (core dumped)
== spher3
!! AST: Error in routine main at line 13 in file rw.c.
!  astRead(StcsChan): Unsupported space 'Flavor' (SPHER3) found in STC-S description.
Segmentation fault (core dumped)
== unitspher
!! AST: Error in routine main at line 13 in file rw.c.
!  astRead(StcsChan): Unsupported space 'Flavor' (UNITSPHER) found in STC-S description.
Segmentation fault (core dumped)
--- run 3
== rs-unit-end
Segmentation fault (core dumped)
== rs-type-end
Segmentation fault (core dumped)
== spher3
!! AST: Error in routine main at line 13 in file rw.c.
!  astRead(StcsChan): Unsupported space 'Flavor' (SPHER3) found in STC-S description.
read: NULL status 233933202
== unitspher
!! AST: Error in routine main at line 13 in file rw.c.
!  astRead(StcsChan): Unsupported space 'Flavor' (UNITSPHER) found in STC-S description.
read: NULL status 233933202
```

An earlier three runs crashed for `spher3` in the first and third and for `unitspher` in the second and third, so each of the two crashed in three runs of six; `rs-unit-end` and `rs-type-end` crashed in all six.
The output of `rs-redshift` and `rs-res` is in defect 18.

valgrind (`valgrind --track-origins=yes ./rw <file>`), for `rs-unit-end`:

```
==3557078== Invalid read of size 1
==3557078==    at 0x4E6D05E: ReadProps (in .../build/libast.so.9.6.0)
==3557078==    by 0x4E72B28: Read (in .../build/libast.so.9.6.0)
==3557078==    by 0x109475: main (in .../rw)
==3557078==  Address 0x0 is not stack'd, malloc'd or (recently) free'd
==3557078== Process terminating with default action of signal 11 (SIGSEGV): dumping core
```

for `rs-type-end`:

```
==3557099== Invalid read of size 1
==3557099==    at 0x4CB7ABE: astChrMatch_ (in .../build/libast.so.9.6.0)
==3557099==    by 0x4E6A9F0: ReadProps (in .../build/libast.so.9.6.0)
==3557099==    by 0x4E72B28: Read (in .../build/libast.so.9.6.0)
==3557099==    by 0x109475: main (in .../rw)
==3557099==  Address 0x0 is not stack'd, malloc'd or (recently) free'd
==3557099== Process terminating with default action of signal 11 (SIGSEGV): dumping core
```

and for `spher3`, a run that did not crash:

```
!! AST: Error in routine main at line 13 in file rw.c.
!  astRead(StcsChan): Unsupported space 'Flavor' (SPHER3) found in STC-S description.
==3557529== Conditional jump or move depends on uninitialised value(s)
==3557529==    at 0x4E73B4B: Read (in .../build/libast.so.9.6.0)
==3557529==    by 0x109475: main (in .../rw)
==3557529==  Uninitialised value was created by a stack allocation
==3557529==    at 0x4E72ACC: Read (in .../build/libast.so.9.6.0)
read: NULL status 233933202
```

### Defect 19

The same `rw`, on a Polygon with mixed decimals, on one whose first vertex has two decimals, and on a Box in ICRS, then on the text each one wrote:

```sh
printf 'Polygon ICRS 10 22.125 11.5 21.25 10.75 20' > poly-a.stcs
printf 'Polygon ICRS 10.75 22.125 11.5 21.25 10 20' > poly-b.stcs
printf 'Box ICRS 10 20 4 6' > box-icrs.stcs
for n in poly-a poly-b box-icrs; do
  echo "== $n"; LD_LIBRARY_PATH= ./rw $n.stcs
  LD_LIBRARY_PATH= ./rw $n.stcs | sed -n 's/^OUT\[\(.*\) \]$/\1/p' > $n-out.stcs
  echo "   read back:"; LD_LIBRARY_PATH= ./rw $n-out.stcs | grep OUT
done
```

```
== poly-a
read: KeyMap status 0
W: AST only supports topocentric sky frames, so 'TOPOCENTER' will be used in place of 'UNKNOWNRefPos'.
OUT[Polygon ICRS TOPOCENTER 10 22 12 21 11 20 ]
write: 1 status 0
   read back:
OUT[Polygon ICRS TOPOCENTER 10 22 12 21 11 20 ]
== poly-b
read: KeyMap status 0
W: AST only supports topocentric sky frames, so 'TOPOCENTER' will be used in place of 'UNKNOWNRefPos'.
OUT[Polygon ICRS TOPOCENTER 10.75 22.12 11.50 21.25 10.00 20.00 ]
write: 1 status 0
   read back:
OUT[Polygon ICRS TOPOCENTER 10.75 22.12 11.50 21.25 10.00 20.00 ]
== box-icrs
read: KeyMap status 0
W: AST only supports topocentric sky frames, so 'TOPOCENTER' will be used in place of 'UNKNOWNRefPos'.
OUT[Polygon ICRS TOPOCENTER 7.830413 22.98523 12.16959 22.98523 12.08844 16.98936 7.911559 16.98936 ]
write: 1 status 0
   read back:
OUT[Polygon ICRS TOPOCENTER 7.830413 22.985230 12.169590 22.985230 12.088440 16.989360 7.911559 16.989360 ]
```

`rw.c`:

```c
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "ast.h"
static char buf[100000]; static int done;
static const char *src(void){ if(done) return NULL; done=1; return buf; }
static void sink(const char *l){ printf("OUT[%s]\n", l); }
int main(int argc,char**argv){
  int status=0; astWatch(&status);
  FILE *f=fopen(argv[1],"r"); size_t n=fread(buf,1,sizeof buf-1,f); buf[n]=0; fclose(f);
  for(char *p=buf;*p;p++) if(*p=='\n') *p=' ';
  AstStcsChan *ch=astStcsChan(src,NULL,"ReportLevel=3,StcsArea=1,StcsCoords=1,StcsProps=1");
  AstObject *o=astRead(ch);
  printf("read: %s status %d\n", o?astGetC(o,"Class"):"NULL", status);
  AstKeyMap *w=astWarnings(ch); if(w){ const char*m; char k[30]; for(int i=1;;i++){sprintf(k,"Warning_%d",i); if(!astMapGet0C(w,k,&m))break; printf("W: %s\n",m);} }
  astClearStatus;
  if(o){ AstStcsChan *c2=astStcsChan(NULL,sink,"ReportLevel=3,Indent=0,StcsLength=70"); int nw=astWrite(c2,o); printf("write: %d status %d\n",nw,status);
   w=astWarnings(c2); if(w){ const char*m; char k[30]; for(int i=1;;i++){sprintf(k,"Warning_%d",i); if(!astMapGet0C(w,k,&m))break; printf("WW: %s\n",m);} } }
  return 0;
}
```
