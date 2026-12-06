# Defects found porting StcsChan: the C library and one third-party crate

Found 2026-12-02 and 2026-12-03 while designing and porting the Rust StcsChan, in Starlink/ast's `src/stcschan.c`, its test, its demonstration programs and, for one, `src/moc.c`, with one more in the CDS `moc` Rust crate the port's corpus is checked against.
Defects 1 to 3 were found in the design, at `5112313575156ef5d89c8321a1d48967f06a02c1` (`v9.6.0-31-g51123135`, 2026-11-30), and are fixed upstream by Starlink/ast PR 122 (`564746e2`, `32a08178`, `fa5833a5`), which is in the port's pin `37f52a20`.
Defects 4 to 15 were found while porting, and 16 to 19 in the final review of the port, at `37f52a20`, and their line numbers are at that commit.
Three of them are fixed on the submodule branch `u/timj/stcs-corpus`, which is waiting to go upstream (the port's PLAN.md §8 names its head); the rest are open.
Defects 1 to 3 were not reached by `ast_tester/teststcschan.c` until PR 122 added the documents that reach them, which is why they had gone unnoticed; 14 is in that test, and 15 in the demonstration programs.
Each was found by reading the source or by the corpus comparison, and then confirmed by running a C program against a cmake build of the C library on Linux x86_64: Appendix A for 1 to 3, Appendix C for 4 to 14, Appendix E for 15 and Appendix F for 16 to 19, with valgrind's reports in Appendices B, D and F.

| | Defect | Effect | Severity | Status |
|---|---|---|---|---|
| 1 | `ReadSpaceArgs` stores the PositionInterval upper limits under the lower limits' key | Every document with a PositionInterval fails to read with AST__MPKER; AST cannot read the STC-S it writes for a Box or an Interval | Functional, round trip broken | Fixed upstream, PR 122 (`564746e2`) |
| 2 | `GetRegionProps` tests `Negated` before its AllSky branch | AllSky is read but can never be written; a negated NullRegion is refused with a warning | Functional, round trip broken | Fixed upstream, PR 122 (`32a08178`) |
| 3 | `Read` formats an error message from a `WordContext` it never initializes | A document whose spatial unit AST does not support for a spherical frame crashes `astRead` with SIGSEGV | Crash on valid input | Fixed upstream, PR 122 (`fa5833a5`) |
| 4 | `ReadProps` sets the time identifier for `Time` inside a comment | A description starting with a `Time` sub-phrase crashes `astRead` with SIGSEGV | Crash on valid input | Fixed on `u/timj/stcs-corpus` (`57d97fc0`) |
| 5 | `StoreTimeProp` formats with a clone of the Region's TimeFrame when Format is set, and clears its TimeOrigin | A time in a TimeFrame with a TimeOrigin and a Format is written as an absolute time: 1858 instead of 1995 | Wrong output | Open |
| 6 | `Write` returns 1 for an object it refuses | `astWrite` reports one object written for a SkyFrame or an empty KeyMap, though it wrote nothing | Wrong return value | Open |
| 7 | `Read` averages an Error range with an element of `vals` it never set | The uncertainty of a space sub-phrase with between `naxes` and `2*naxes` Error values depends on the stack | Undefined result | Open |
| 8 | `Dump` writes attribute names longer than the Native reader accepts | A StcsChan dump with StcsCoords or StcsProps set cannot be read back | Functional, round trip broken | Open |
| 9 | `PutRegionProps` sets and clears KeyError on the caller's own KeyMaps | Writing a properties KeyMap leaves its space sub-phrase KeyMaps with KeyError set to false | Side effect on the caller's object | Open |
| 10 | `GetFmt` goes back to the first word's format when the word asked for is the last | The last of several numbers is written in the first one's format, which can drop digits | Wrong output | Open |
| 11 | `astAddRegion` adds no cells for a Region covering the whole sky (`moc.c`) | The Moc of `AllSky`, and of a Region that simplifies to it, is empty | Wrong output | Open |
| 12 | `WriteProps` writes a Position's position a second time | `Position ICRS 10 20` is written as `Position ICRS TOPOCENTER 10 20 10 20`, which the reader rejects | Functional, round trip broken | Open |
| 13 | `GetRegionProps` describes an Interval as a PositionInterval even when its sky bounds are undefined | `AllSky` after a time sub-phrase reads to a Region that writes nothing, with two warnings | Functional, round trip broken | Open |
| 14 | `teststcschan.c` compares KeyMaps with `astEqual`, which compares their class alone | The test's PROPS check passed for any KeyMap, and its fixture no longer matched what `astRead` returns | Test that cannot fail | Fixed on `u/timj/stcs-corpus` (`f4957c34`) |
| 15 | `stcschan-demo4.c` and `stcschan-demo5.c` test the `status` pointer, not the status | The demonstration programs never display their warnings | Wrong output | Fixed on `u/timj/stcs-corpus` (`665f1823`) |
| 16 | `ReadProps` compares the NULL word at the end of the text after a redshift `unit` or type | `RedshiftInterval 1 2 unit` and `Redshift VELOCITY` crash `astRead` with SIGSEGV | Crash on malformed input | Open |
| 17 | `Read` frees the words of a units split it never made, counted by an uninitialized `nword` | `SPHER3` and `UNITSPHER` report their error and then crash `astRead` with SIGSEGV on some runs | Crash on unsupported input | Open |
| 18 | `Read` sets no System for a redshift with no Doppler definition, and `WriteRegion` defaults its type differently | `Redshift TOPOCENTER 0.5` cannot be written; with a Resolution it is written as an optical velocity of −299787 km/s | Functional, round trip broken | Open |
| 19 | `GetRegionProps` formats every Polygon vertex with the format of the first vertex word | `Polygon ICRS 10 22.125 11.5 21.25 10.75 20` is written as `Polygon ICRS TOPOCENTER 10 22 12 21 11 20`; a Box in ICRS is written as a Polygon whose text is not a fixed point | Wrong output | Open |

The third-party defect is in its own section below ("A defect in the CDS `moc` crate").
A performance observation, not a defect, follows it ("Performance note: astAddRegion with MinOrder equal to MaxOrder").

## How they were found

The Rust port is written function by function from the C source, and the design for StcsChan asked for a C-oracle corpus covering every shape and every error path of the reader and writer.
An independent review of that design against `stcschan.c` reported that three paths could not be covered because the C itself fails on them: defects 1 to 3.
Each claim was then checked against the source with the line numbers below, and reproduced with a C program linked against the reference library.
The program, its build line and its complete output are in Appendix A; valgrind's report for defect 3 is in Appendix B.

Defects 4 to 15 were found while porting each C function, by reading it, and while capturing the corpus `crates/starlink-ast/tests/fixtures/stcs/` from the C library, when the port and C disagreed or C failed.
Defects 16 to 18 were found in the final review of the port, by reading the reader and writer again, and by the corpus documents it asked for, one for each path of the reader; the documents of these three defects are not in the corpus, as C crashes on them or cannot write them back.
Each is recorded, with what the port does about it, in an entry of `docs/issues/c-library-quirks.md`, which the section names by its heading, except defect 15, which the two examples record in their header comments.

## Defect 1: a PositionInterval cannot be read

### Source

`ReadSpaceArgs` reads the lower limits of a PositionInterval, one per spatial axis, and stores them as the string property `LOLIMIT` and the numeric vector `DLOLIMIT` (`stcschan.c:4914-4915`):

```c
         astMapPut0C( props, "LOLIMIT", prop, NULL );
         astMapPut1D( props, "DLOLIMIT", naxes, vals, NULL );
```

It then reads the upper limits in the same way and stores them as `HILIMIT` and, again, `DLOLIMIT` (`stcschan.c:4936-4937`):

```c
         astMapPut0C( props, "HILIMIT", prop, NULL );
         astMapPut1D( props, "DLOLIMIT", naxes, vals, NULL );
```

So the lower limits are overwritten by the upper limits and no `DHILIMIT` entry is ever made.
`MakeSpaceRegion` reads both vectors with `KeyError` set so that a missing key is an error (`stcschan.c:2035, 2050-2051`):

```c
   astSetKeyError( props, 1 );
   ...
   if( spaceid == POSITION_INTERVAL_ID ) {
      astMapGet1D( props, "DLOLIMIT", naxes, &nval, vec1 );
      astMapGet1D( props, "DHILIMIT", naxes, &nval, vec2 );
```

The second call fails with AST__MPKER, and `astRead` returns NULL.

### Observed

```
== Bug 1a: read a PositionInterval (valid STC-S 1.33)
   ERR (status 233934250): astMapGet1D(KeyMap): No value was found for DHILIMIT in the supplied KeyMap.
   astRead -> NULL, status 233934250 (AST__MPKER)
```

The writer is unaffected, and `GetRegionProps` writes a Box or an Interval as a PositionInterval (`stcschan.c:1570`), so AST cannot read its own output for those classes:

```
== Bug 1b: write a Box as STC-S, then read AST's own output back
   | PositionInterval ICRS TOPOCENTER 10 20 30 40
   astWrite -> 1, status 0
   ERR (status 233934250): astMapGet1D(KeyMap): No value was found for DHILIMIT in the supplied KeyMap.
   astRead -> NULL, status 233934250 (AST__MPKER)
```

The error also surfaces as a KeyMap message rather than an `astRead(StcsChan)` one, so a user sees nothing that points at the document.

### Fix

Store the second vector under `DHILIMIT` at `stcschan.c:4937`.
The property's string form `HILIMIT` is already correct, so written documents do not change.

### Status

Fixed upstream by `564746e2` (Starlink/ast PR 122), as proposed.

## Defect 2: AllSky can never be written

### Source

Reading `AllSky` makes a negated NullRegion (`stcschan.c:2060-2061`):

```c
    } else if( spaceid == ALLSKY_ID ) {
       result = (AstRegion *) astNullRegion( frm, NULL, "Negated=1", status );
```

`GetRegionProps`, which the writer calls for every spatial Region, tests for a negated Region first and only then for a negated NullRegion (`stcschan.c:1506-1522`):

```c
   if( astGetNegated( spreg ) ) {
      spaceid = NOT_ID;
      astNegate( spreg );
      ...
      astMapPut0C( spprops, "ID", "Not", NULL );
      ...
      astNegate( spreg );

/* Store properties that are specific to AllSky sub-phrases (i.e. none)... */
   } else if( astIsANullRegion( spreg ) && astGetNegated( spreg ) ) {
      spaceid = ALLSKY_ID;
      astMapPut0C( spprops, "ID", "AllSky", NULL );
```

The second branch requires `Negated` to be true, but every Region with `Negated` true has already taken the first branch, so the AllSky branch is dead code.
A negated NullRegion is instead written as `Not` around a plain NullRegion, which the writer rejects as unsupported.

### Observed

```
== Bug 2a: read AllSky (valid STC-S 1.33)
   astRead -> NullRegion, status 0
   Class NullRegion, Negated 1, Bounded 1
== Bug 2b: write what was read straight back
   astWrite -> 0, status 0
   warning 1: The supplied NullRegion cannot be written out since STC-S does not support NullRegion regions.

== Bug 2c: write a negated NullRegion (all sky) directly
   astWrite -> 0, status 0
   warning 1: The supplied NullRegion cannot be written out since STC-S does not support NullRegion regions.
```

The class documentation says that any Object returned by `astRead` can be written again with `astWrite`; for `AllSky` it cannot.

### Fix

Test for the negated NullRegion before the general `Negated` test, so that the AllSky branch is reached:

```c
   if( astIsANullRegion( spreg ) && astGetNegated( spreg ) ) {
      spaceid = ALLSKY_ID;
      astMapPut0C( spprops, "ID", "AllSky", NULL );
   } else if( astGetNegated( spreg ) ) {
      spaceid = NOT_ID;
      ...
```

### Status

Fixed upstream by `32a08178` (Starlink/ast PR 122), as proposed.

## Defect 3: a crash on an unsupported spatial unit

### Source

`Read` declares a word context and never initializes it (`stcschan.c:2581`):

```c
   WordContext con;          /* Context for finding next source word */
```

The only initialization of a `WordContext` is in `ReadProps`, on its own local variable (`stcschan.c:3624`), and that context is freed before `ReadProps` returns.
When the space sub-phrase names a unit that AST does not accept for a spherical frame, `Read` builds its message with `ContextFragment( &con, ... )` (`stcschan.c:2970-2973`):

```c
         } else if( astOK ) {
            astError( AST__BADIN, "astRead(StcsChan): Unsupported "
                      "units (%s) for a spherical co-ordinate system "
                      "within an STC-S description: '%s'.", status,
                      cval, ContextFragment( &con, &fbuf, status ) );
         }
```

`ContextFragment` walks `con->words[]` from `con->next` and appends each non-NULL pointer as a string, so it dereferences whatever the stack held.

### Observed

```
== Bug 3: an unsupported unit for a spherical system
Segmentation fault (core dumped)
```

valgrind (Appendix B) reports "Use of uninitialised value" and then "Invalid read of size 8" in `ContextFragment`, called from `Read`, with the uninitialized value "created by a stack allocation at astRead_".
Whether it crashes or prints garbage depends on the stack contents, so the message is undefined even when the process survives.

The document that triggers it, `Circle ICRS 10 20 1 unit m`, is valid STC-S: the grammar allows `m` as a spatial unit (below).
AST is entitled to refuse it for a spherical frame, but with an error, not a crash.

### Fix

`Read` has no word context at this point: `ReadProps` has consumed the words and freed its context, and the properties are now in the KeyMap.
Either drop the fragment from this message and quote the `UNIT` property alone, which is what the message already names in `%s`, or have `ReadProps` store the fragment around the unit word in the properties KeyMap for `Read` to quote.
The same `con` declaration should go.

### Status

Fixed upstream by `fa5833a5` (Starlink/ast PR 122), which drops the fragment and names the unit.

## Defect 4: a description starting with `Time` crashes the reader

### Source

`ReadProps` recognizes the time sub-phrase identifiers and records which one it read in `timeid`, which later decides that a KeyMap is made for the sub-phrase's properties.
For `Time` the assignment is inside the comment that starts on the line before (`stcschan.c:3714-3716`):

```c
         } else if( astChrMatch( word, "Time" ) ) {
            look_for = TIME_SCALE;  /* After "Time", we move on to find the
            timeid = TIME_ID;          time-scale, not the fill factor */
```

So after `Time` no time sub-phrase is recorded, no KeyMap is made, and the next property is stored through the KeyMap pointer, which is still NULL.

### Observed

At `37f52a20` (Appendix C, case `time`; valgrind's report is in Appendix D):

```
$ ./probe time
== the Time sub-phrase
Segmentation fault (core dumped)
[exit 139]
```

valgrind reports an "Invalid read of size 8" at address `0x10` in `astMapPut0C_`, called from `ReadProps`.
The same program against a build of `u/timj/stcs-corpus` reads the description (Appendix C, "Defect 4 with the fix").

### Recorded, and the port

`c-library-quirks.md`, "An STC-S description starting with a `Time` sub-phrase crashes the reader".
The port reads the sub-phrase as the comment intends, and the corpus document `time-identifier.stcs` (`Time TT MJD 50000.0`) holds it; its expectation files are what C gives with the fix applied.

### Status

Fixed on `u/timj/stcs-corpus` by `57d97fc0`, which moves `timeid = TIME_ID;` out of the comment.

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

## Defect 14: the StcsChan test's PROPS check cannot fail

### Source

`teststcschan.c` `test1` reads `doc3` with StcsProps set and compares the KeyMap with the fixture `stcschan-test1-doc3-props.ast` by `astEqual` (`ast_tester/teststcschan.c:522-525`).
A KeyMap does not override `astEqual`, and the Object version (`object.c:1926`) compares only the structure size and the class name, so the check passes for any KeyMap.
Because it could not fail, the fixture had drifted from what `astRead` returns: it lacks the numeric `D*` and `MJD*` entries and the KeyError the space sub-phrase is left with, and its `ID` and `REFPOS` words are normalized where `astRead` keeps them as written.

### Observed

Appendix C, case `equal`, compares a KeyMap holding `ID` with one holding `NREG` and `FRAME`:

```
   astEqual -> 1
```

### Recorded, and the port

`c-library-quirks.md`, "The StcsChan test compares the PROPS KeyMap with a fixture it does not match".
The port's test compares the KeyMap's dump text with the fixture, and asserts the entries C returns (`doc3_props_keymap_is_the_keymap_c_reads` in `test_stcschan.rs`).

### Status

Fixed on `u/timj/stcs-corpus` by `f4957c34`, which regenerates `stcschan-test1-doc3-props.ast` from `astRead` and has `teststcschan.c` compare the dump as text; the port mirrors the regenerated fixture.
`astEqual` on a KeyMap still compares the class alone, as KeyMap does not override the Object class's `Equal`; giving KeyMap its own would be a separate change.

## Defect 15: two demonstration programs never display their warnings

### Source

`stcschan-demo4.c` and `stcschan-demo5.c` display the warnings of each read only when no error has occurred, but test the `int *` argument `status` rather than the value it points to (`stcschan-demo4.c:238`, `stcschan-demo5.c:270`):

```c
         if( warnings && !status && astOK ) {
```

`status` is never NULL there, so the test is always false.

### Observed

Appendix E: with `stcs-ex1.txt` and `stcs-ex2.txt`, `stcschan-demo4` prints only its verdict, and the same program with `!*status` prints the four warnings first; `stcschan-demo5` likewise.

### Recorded, and the port

No quirks entry: the examples `stcschan_demo4.rs` and `stcschan_demo5.rs` record it in their header comments, and display the warnings as the corrected programs do.

### Status

Fixed on `u/timj/stcs-corpus` by `665f1823` (`!status` to `!*status` in both).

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

## Also observed

A line the writer produces ends in a space when it has room for one (`PositionInterval ICRS TOPOCENTER 10 20 30 40 ` in defect 1b): `AddItem` appends one after each property value if there is room (`stcschan.c:518-521` at `51123135`).
`teststcschan.c`'s sink strips trailing blanks before comparing, with a comment that this makes the C comparisons behave like the Fortran original's fixed-length string equality, so the behavior is known and is not counted as a defect.
It is noted because a byte-for-byte consumer of the output has to expect it.
At `37f52a20` the space is added at `stcschan.c:534-537`, and only when the line has room for it, so with Indent set a line whose last value fills it to StcsLength ends without one (a C probe writing a hand-built properties KeyMap at Indent 1 gave `Circle ICRS TOPOCENTER 10 20 1` at StcsLength 30, and the same with a trailing space at 31).
The port writes the same, and its module documentation says so.

## Can this be validated against third-party tooling?

Defects 1 and 2 are about the STC-S language, and both the specification and an independent parser confirm the inputs are valid:

- The IVOA STC-S grammar (Working Draft 1.0, 2013-09-17, section 5.2) lists the space sub-phrase identifiers as PositionInterval, AllSky, Circle, Ellipse, Box, Polygon, Convex and Position, with the productions `PositionInterval [fillfactor <fill>] <frame> [<refpos>] [<flavor>] ...` and `AllSky [fillfactor <fill>] <frame> [<refpos>] [<flavor>]`, and gives the spatial units as `deg, arcmin, arcsec, m, mm, km, AU, pc, kpc, Mpc` (Appendix A's EBNF adds `rad`).
  AST's class documentation cites version 1.30 of the earlier note, whose space sub-phrase has the same identifiers.
- The CDS `stc-s` Rust crate (<https://github.com/cds-astro/cds-stc-rust>, used by MOCPy's `MOC.from_stcs`) parses PositionInterval case-insensitively with lower and upper limits as a list of floats, its unit test using `PositionInterval ICRS GEOCENTER 170 -20 190 10 Resolution 0.0001`, and parses `AllSky` as the first of its geometries (`AllSkyParams::REGION_NAME`, `src/space/common/region.rs`).
  So the documents AST rejects (defect 1) and cannot produce (defect 2) are accepted by an independent implementation.

A semantic cross-check is possible once defect 1 is fixed: read a PositionInterval with AST, rasterize the Region into a Moc with `astAddRegion`, and compare with MOCPy's `MOC.from_stcs` of the same string at the same order.
Aladin also draws STC-S overlays and can show the same strings, which checks the geometry by eye.

Defect 3 is a memory error, not a language question; the tooling that validates it is valgrind or MemorySanitizer, as in Appendix B.
No STC-S tool bears on it beyond confirming that `unit m` is legal input.

## A defect in the CDS `moc` crate

The port's corpus (`crates/starlink-ast/tests/fixtures/stcs/`) compares the Moc of each document's Region with the MOC the CDS `moc` Rust crate's `stcs2moc` makes from the same text, which is the cross-check proposed above.
At version 0.19.3, `visit_box` in `src/deser/stcs.rs` reads the first `BSIZE` value for both sizes of a Box, and for its position angle as well:

```rust
    let mut a_deg = skybox.bsize().first().ok_or_else(|| Stc2MocError::Custom {
      msg: String::from("Empty bsize on latitude"),
    })?;
    let mut b_deg = skybox.bsize().first().ok_or_else(|| Stc2MocError::Custom {
      msg: String::from("Empty bsize on longitude"),
    })?;
    let mut pa_deg = skybox.bsize().first().copied().unwrap_or(90.0);
```

The semi-minor size then always equals the semi-major one, and the check that follows, `b <= 0.0 || a <= b`, refuses it ("Box semi-minor axis out of bounds"), so `stcs2moc` refuses every Box.
This was found by reading the crate's source after it refused the corpus documents with a Box.
The corpus records it in the comments of `corpus.txt`: `adass2010-figure1`, `compound-union` and `nested-intersection-difference` are `moc=-`, each with a comment saying that the crate refuses every Box, and `adass2010-figure1-nobox`, the same figure without its Box, is compared in its place.
The four documents in `CDS_MOC_EXCLUDED` in `test_stcschan_corpus.rs` are a different matter, defect 11 above: the CDS MOC is right for them and the C library's Moc is empty.
A fix: take the second `BSIZE` value for the second size; the position angle then needs a value of its own, as an STC-S Box has none (`BoxParams` in `stc-s` 0.1.0 holds only a center and `bsize`).
Filed on 2026-12-03 as <https://github.com/cds-astro/cds-moc-rust/issues/19>; the `stc-s` crate's Box parser, which accepts any number of values and splits them in half, is filed as <https://github.com/cds-astro/cds-stc-rust/issues/1>.

## Performance note: astAddRegion with MinOrder equal to MaxOrder

This is a performance observation and a suggestion, not a defect: `astAddRegion` gives the right Moc with MinOrder equal to MaxOrder, but slowly.
It was found while comparing the corpus Mocs with the CDS `moc` crate's by eye, which needs every cell AST would add.

The times below were measured on 2026-12-05 on Linux x86_64: the C library is the reference build at `37f52a20` (AST 9.6.0) compiled by gcc with `-O2`, and CDS is the `moc` crate 0.19.3, calling `moc::deser::stcs::stcs2moc(depth, Some(2), text)` in a release build.
The documents are the corpus's `adass2010-figure1.stcs`, `adass2010-figure1-nobox.stcs` and `polygon.stcs`; "default" is MinOrder left unset.

| Document | MaxOrder | MinOrder | C `astAddRegion` (s) | MocLength | CDS `stcs2moc` (s) | CDS cells (multi-order list) |
|---|---|---|---|---|---|---|
| `adass2010-figure1` | 12 | 12 | 198.6 | 37009 | refused | |
| `adass2010-figure1` | 12 | default | 1.43 | 36958 | refused | |
| `adass2010-figure1` | 8 | 8 | 0.84 | 2259 | refused | |
| `adass2010-figure1` | 8 | default | 0.055 | 2231 | refused | |
| `adass2010-figure1-nobox` | 12 | 12 | 67.9 | 24929 | 0.064 | 25146 |
| `adass2010-figure1-nobox` | 12 | default | 0.51 | 24929 | 0.064 | 25146 |
| `adass2010-figure1-nobox` | 8 | 8 | 0.30 | 1525 | 0.004 | 1583 |
| `polygon` | 12 | 12 | 2.48 | 3854 | 0.0042 | 4233 |
| `polygon` | 12 | default | 0.052 | 3852 | 0.0042 | 4233 |

The Rust port, in a release build, takes 186 s for the first row and gives the same 37009 cells, so the cost is the algorithm's, not one implementation's.
CDS refuses `adass2010-figure1` because it has a Box, which the crate's `visit_box` refuses in every case (the section above, <https://github.com/cds-astro/cds-moc-rust/issues/19>).
The CDS column is not a same-rule comparison.
`stcs2moc` rasterizes with cdshealpix's `cone_coverage_approx` at two orders deeper, the overlap rule, which is an upper approximation that admits false positives by design.
AST's rule is the center rule: it adds the cells whose centers lie inside the Region, which cdshealpix names `cone_coverage_centers`.
The two sets differ in the cells along the boundary, so the CDS cell counts bound AST's rather than match them, and the thousand-fold factor between the MinOrder = MaxOrder column and the CDS column (67.9 s against 0.064 s for `adass2010-figure1-nobox` at order 12) compared different work.

The same-rule comparison is below.
Each AST time is the Rust port in a release build (the C library measured within a few percent of the port on the rows of the first table), and the other column is a center-rule search built on cdshealpix: its native `cone_coverage_centers` for a cone, and for the other shapes the overlap cells filtered by a center test.
Both columns give the same cells, with no differing cell in any row.

| Document or shape | Order | AST, MinOrder = MaxOrder (s) | Center-rule search (s) | Ratio |
|---|---|---|---|---|
| `Circle ICRS 10 20 1` | 12 | 0.0156 | 0.00037 | 42 |
| `polygon` | 10 | 0.1514 | 0.003364 | 45 |
| `adass2010-figure1-nobox` | 10 | 4.43 | 0.31 | 14 |
| `adass2010-figure1` | 8 | 0.79 | 0.045 | 18 |

What the measurements show:

1. With MinOrder equal to MaxOrder, `astAddRegion` tests every cell of the Region's bounding box at MaxOrder through the Region's transformation, so its cost grows with the area at full resolution and with the cost of the Region's inside test.
   A CmpRegion (`adass2010-figure1`) costs several times a Polygon per point.
   At order 12 this is 50 to 140 times the cost of the default search.
2. The default search starts from a grid at MinOrder, whose default the attribute's documentation gives as "(MaxOrder-5), with a lower limit of zero" (7 at order 12, 3 at order 8), and it misses cells smaller than one cell of that grid, as the same documentation warns.
   It misses 51 of 37009 cells for `adass2010-figure1` at order 12, 28 of 2259 at order 8, and 2 of 3854 for `polygon` at order 12.
   A by-eye comparison with a CDS MOC therefore needs MinOrder equal to MaxOrder, which is the slow path.
   With the default MinOrder, `Circle ICRS 10 20 1` at MaxOrder 8 gives a Moc of no cells at all, in C and in the port, because no cell center at MinOrder 3 lies inside a circle of radius one degree.

A suggestion for the maintainers: the MinOrder equal to MaxOrder path could classify each coarse cell with `astOverlap` between the cell's boundary, as a Polygon, and the Region, and descend only through the cells that partly overlap it, keeping the center test at MaxOrder for those.
The exhaustive mode would then cost within a small factor of a hierarchical center-rule search, without missing cells.

## Appendix A: reproducer

Build against a cmake build of the AST source tree in `build/` (the `-last_*` libraries are the build's own; the rpath keeps a conda `libast` from being picked up instead):

```sh
R=/path/to/ast/build
gcc stcs_bugs_probe.c -o probe -I "$R" -L "$R" \
  -Wl,-rpath,"$R" -Wl,--disable-new-dtags \
  -last -last_pal -last_cminpack -last_err \
  -last_grf3d -last_grf_5.6 -last_grf_3.2 -last_grf_2.0 -lyaml -lm
LD_LIBRARY_PATH= stdbuf -o0 ./probe
```

Output (libast 9.6.0, the status 233934250 is AST__MPKER):

```
libast version 9006000

== Bug 1a: read a PositionInterval (valid STC-S 1.33)
   ERR (status 233934250): AST: Error in routine read_doc at line 59 in file stcs_bugs_probe.c.
   ERR (status 233934250): astMapGet1D(KeyMap): No value was found for DHILIMIT in the supplied KeyMap.
   astRead -> NULL, status 233934250 (AST__MPKER)
   warnings: none

== Bug 1b: write a Box as STC-S, then read AST's own output back
   | PositionInterval ICRS TOPOCENTER 10 20 30 40
   astWrite -> 1, status 0
   warnings: none
   ERR (status 233934250): AST: Error in routine read_doc at line 59 in file stcs_bugs_probe.c.
   ERR (status 233934250): astMapGet1D(KeyMap): No value was found for DHILIMIT in the supplied KeyMap.
   astRead -> NULL, status 233934250 (AST__MPKER)
   warnings: none

== Bug 2a: read AllSky (valid STC-S 1.33)
   astRead -> NullRegion, status 0
   warning 1: AST only supports topocentric sky frames, so 'TOPOCENTER' will be used in place of 'UNKNOWNRefPos'.
   Class NullRegion, Negated 1, Bounded 1
== Bug 2b: write what was read straight back
   astWrite -> 0, status 0
   warning 1: The supplied NullRegion cannot be written out since STC-S does not support NullRegion regions.

== Bug 2c: write a negated NullRegion (all sky) directly
   astWrite -> 0, status 0
   warning 1: The supplied NullRegion cannot be written out since STC-S does not support NullRegion regions.

== Bug 3: an unsupported unit for a spherical system (message built from an uninitialized WordContext)
Segmentation fault (core dumped)
```

`stcs_bugs_probe.c`:

```c
#include "ast.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAXL 64
#define LEN 400

static const char **src_lines;
static int src_i;
static char stored[ MAXL ][ LEN ];
static int nstored;
static const char *stored_ptrs[ MAXL + 1 ];

static const char *source( void ) {
   const char *l = src_lines[ src_i ];
   if ( l ) src_i++;
   return l;
}

static void sink( const char *line ) {
   printf( "   | %s\n", line );
   if ( nstored < MAXL ) {
      strncpy( stored[ nstored ], line, LEN - 1 );
      stored[ nstored ][ LEN - 1 ] = 0;
      nstored++;
   }
}

static void my_puterr( int status, const char *m ) {
   printf( "   ERR (status %d): %s\n", status, m );
}

static void show_warnings( AstStcsChan *ch ) {
   AstKeyMap *w = astWarnings( ch );
   const char *msg;
   char key[ 20 ];
   int i;
   if ( !w ) {
      printf( "   warnings: none\n" );
      return;
   }
   for ( i = 0; ; i++ ) {
      sprintf( key, "Warning_%d", i + 1 );
      if ( !astMapGet0C( w, key, &msg ) ) break;
      printf( "   warning %d: %s\n", i + 1, msg );
   }
   w = astAnnul( w );
}

static AstObject *read_doc( const char **lines, const char *opts ) {
   AstStcsChan *ch;
   AstObject *obj;
   src_lines = lines;
   src_i = 0;
   ch = astStcsChan( source, sink, "%s", opts );
   obj = astRead( ch );
   printf( "   astRead -> %s, status %d%s\n", obj ? astGetC( obj, "Class" ) : "NULL",
           astStatus, astStatus == AST__MPKER ? " (AST__MPKER)" :
           astStatus == AST__BADIN ? " (AST__BADIN)" : "" );
   show_warnings( ch );
   if ( !astOK ) astClearStatus;
   ch = astAnnul( ch );
   return obj;
}

static int write_obj( AstObject *obj, const char *opts ) {
   AstStcsChan *ch;
   int n;
   nstored = 0;
   ch = astStcsChan( NULL, sink, "%s", opts );
   n = astWrite( ch, obj );
   printf( "   astWrite -> %d, status %d\n", n, astStatus );
   show_warnings( ch );
   if ( !astOK ) astClearStatus;
   ch = astAnnul( ch );
   return n;
}

int main( void ) {
   AstSkyFrame *sf;
   AstBox *box;
   AstNullRegion *nr;
   AstObject *obj;
   double p1[ 2 ], p2[ 2 ];
   int i;

   astSetPutErr( my_puterr );
   astBegin;
   printf( "libast version %d\n", astVersion );

   printf( "\n== Bug 1a: read a PositionInterval (valid STC-S 1.33)\n" );
   {
      const char *d[] = { "PositionInterval ICRS 10 20 30 40", NULL };
      obj = read_doc( d, "ReportLevel=3" );
      if ( obj ) obj = astAnnul( obj );
   }

   printf( "\n== Bug 1b: write a Box as STC-S, then read AST's own output back\n" );
   sf = astSkyFrame( "System=ICRS" );
   p1[ 0 ] = 10.0 * AST__DD2R; p1[ 1 ] = 20.0 * AST__DD2R;
   p2[ 0 ] = 30.0 * AST__DD2R; p2[ 1 ] = 40.0 * AST__DD2R;
   box = astBox( sf, 1, p1, p2, NULL, " " );
   write_obj( (AstObject *) box, "ReportLevel=3" );
   for ( i = 0; i < nstored; i++ ) stored_ptrs[ i ] = stored[ i ];
   stored_ptrs[ nstored ] = NULL;
   obj = read_doc( stored_ptrs, "ReportLevel=3" );
   if ( obj ) obj = astAnnul( obj );
   box = astAnnul( box );

   printf( "\n== Bug 2a: read AllSky (valid STC-S 1.33)\n" );
   {
      const char *d[] = { "AllSky ICRS", NULL };
      obj = read_doc( d, "ReportLevel=3" );
      if ( obj ) {
         printf( "   Class %s, Negated %d, Bounded %d\n", astGetC( obj, "Class" ),
                 astGetI( obj, "Negated" ), astGetI( obj, "Bounded" ) );
         printf( "== Bug 2b: write what was read straight back\n" );
         write_obj( obj, "ReportLevel=3" );
         obj = astAnnul( obj );
      }
   }

   printf( "\n== Bug 2c: write a negated NullRegion (all sky) directly\n" );
   nr = astNullRegion( sf, NULL, "Negated=1" );
   write_obj( (AstObject *) nr, "ReportLevel=3" );
   nr = astAnnul( nr );

   printf( "\n== Bug 3: an unsupported unit for a spherical system "
           "(message built from an uninitialized WordContext)\n" );
   {
      const char *d[] = { "Circle ICRS 10 20 1 unit m", NULL };
      obj = read_doc( d, "ReportLevel=3" );
      if ( obj ) obj = astAnnul( obj );
   }

   sf = astAnnul( sf );
   astEnd;
   return 0;
}
```

## Appendix B: valgrind on defect 3

```
$ LD_LIBRARY_PATH= valgrind -q --track-origins=yes ./probe
...
== Bug 3: an unsupported unit for a spherical system (message built from an uninitialized WordContext)
==1495035== Use of uninitialised value of size 8
==1495035==    at 0x4E5E977: ContextFragment (in .../build/libast.so.9.6.0)
==1495035==    by 0x4E6C23A: Read (in .../build/libast.so.9.6.0)
==1495035==    by 0x109732: read_doc (in /tmp/stcsbugs/probe)
==1495035==    by 0x10A17E: main (in /tmp/stcsbugs/probe)
==1495035==  Uninitialised value was created by a stack allocation
==1495035==    at 0x492D963: astRead_ (in .../build/libast.so.9.6.0)
==1495035==
==1495035== Invalid read of size 8
==1495035==    at 0x4E5E977: ContextFragment (in .../build/libast.so.9.6.0)
==1495035==    by 0x4E6C23A: Read (in .../build/libast.so.9.6.0)
==1495035==    by 0x109732: read_doc (in /tmp/stcsbugs/probe)
==1495035==    by 0x10A17E: main (in /tmp/stcsbugs/probe)
==1495035==  Address 0x2028a694f0 is not stack'd, malloc'd or (recently) free'd
==1495035==
==1495035== Process terminating with default action of signal 11 (SIGSEGV): dumping core
==1495035==  Access not within mapped region at address 0x2028A694F0
==1495035==    at 0x4E5E977: ContextFragment (in .../build/libast.so.9.6.0)
==1495035==    by 0x4E6C23A: Read (in .../build/libast.so.9.6.0)
```

## Appendix C: reproducer for defects 4 to 14

Built against a cmake build of `37f52a20` (`git archive 37f52a20` configured with `-DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=OFF -DAST_BUILD_FORTRAN=OFF`) in `$R`, and run one case per process so that a crash ends only its own case:

```sh
gcc stcs_defects_probe.c -o probe -I "$R" -L "$R" \
  -Wl,-rpath,"$R" -Wl,--disable-new-dtags \
  -last -last_pal -last_cminpack -last_err \
  -last_grf3d -last_grf_5.6 -last_grf_3.2 -last_grf_2.0 -lyaml -lm
for c in time timeorigin refused errorrange dump keyerror getfmt moc position allsky equal; do
  echo "\$ ./probe $c"; LD_LIBRARY_PATH= ./probe $c; echo "[exit $?]"
done
```

Output (status 233933202 is AST__BADIN):

```
$ ./probe time
== the Time sub-phrase
Segmentation fault (core dumped)
[exit 139]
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

### Defect 4 with the fix

The `time` case against a cmake build of `u/timj/stcs-corpus` at `f4957c34`, built and run as above:

```
== the Time sub-phrase
   read 'Time TT MJD 50000' -> NULL, status 0
   W: AST only supports topocentric time frames, so 'TOPOCENTER' will be used in place of 'UNKNOWNRefPos'.
```

NULL is the right result: a single time has no area, and only StcsArea is set.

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

   if( !strcmp( c, "time" ) ) {
      printf( "== the Time sub-phrase\n" );
      fflush( stdout );
      obj = read_doc( "Time TT MJD 50000", NULL );

   } else if( !strcmp( c, "timeorigin" ) ) {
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

## Appendix D: valgrind on defects 4 and 7

Defect 4, `LD_LIBRARY_PATH= valgrind -q ./probe time`:

```
== the Time sub-phrase
==3311040== Invalid read of size 8
==3311040==    at 0x49947A7: astMapPut0C_ (in /lscratch/timj/ast-pin-37f52a20/build/libast.so.9.6.0)
==3311040==    by 0x4DF7AA1: ReadProps (in /lscratch/timj/ast-pin-37f52a20/build/libast.so.9.6.0)
==3311040==    by 0x4DFFB28: Read (in /lscratch/timj/ast-pin-37f52a20/build/libast.so.9.6.0)
==3311040==    by 0x10A922: read_doc (in /lscratch/timj/stcs-probe/probe)
==3311040==    by 0x10AD06: main (in /lscratch/timj/stcs-probe/probe)
==3311040==  Address 0x10 is not stack'd, malloc'd or (recently) free'd
==3311040==
==3311040==
==3311040== Process terminating with default action of signal 11 (SIGSEGV): dumping core
==3311040==  Access not within mapped region at address 0x10
```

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

## Appendix E: the demonstration programs, defect 15

`stcschan-demo4.c` and `stcschan-demo5.c` at `37f52a20`, each built as in Appendix C and also with the one test corrected:

```sh
sed '238s/!status/!*status/' stcschan-demo4.c > stcschan-demo4-fixed.c
sed '270s/!status/!*status/' stcschan-demo5.c > stcschan-demo5-fixed.c
```

and run on `stcs-ex1.txt` and `stcs-ex2.txt` from `crates/starlink-ast/tests/fixtures/programs/stcschan-demos/` (`stcs-ex1.txt` is the C distribution's; `stcs-ex2.txt`, written for the port, is the same with its Circle and Position moved to 179.5).
The STC-S line `stcschan-demo5` writes ends in a space, which this listing, like the valgrind listings' blank `==pid==` lines, shows without it:

```
$ ./stcschan-demo4 stcs-ex1.txt stcs-ex2.txt

   There is partial overlap between the two Regions.

[exit 0]
$ ./stcschan-demo4-fixed stcs-ex1.txt stcs-ex2.txt

The following warnings were issued reading file 'stcs-ex1.txt':

- AST only supports topocentric time frames, so 'TOPOCENTER' will be used in place of 'GEOCENTER'.

- AST only supports topocentric sky frames, so 'TOPOCENTER' will be used in place of 'GEOCENTER'.

The following warnings were issued reading file 'stcs-ex2.txt':

- AST only supports topocentric time frames, so 'TOPOCENTER' will be used in place of 'GEOCENTER'.

- AST only supports topocentric sky frames, so 'TOPOCENTER' will be used in place of 'GEOCENTER'.

   There is partial overlap between the two Regions.

[exit 0]
$ ./stcschan-demo5 stcs-ex2.txt stcs-ex1.txt
TimeInterval TT TOPOCENTER 1996-01-01T00:00:00.0 1996-01-01T00:30:00.0 Error 1.2 Circle ICRS TOPOCENTER 179.5 -11.5 0.5 Error 0.000889 0.0008890014 Spectral BARYCENTER 1420.4 unit MHz RedshiftInterval BARYCENTER VELOCITY OPTICAL 200 2300
[exit 0]
$ ./stcschan-demo5-fixed stcs-ex2.txt stcs-ex1.txt

The following warnings were issued reading file 'stcs-ex2.txt':

- AST only supports topocentric time frames, so 'TOPOCENTER' will be used in place of 'GEOCENTER'.

- AST only supports topocentric sky frames, so 'TOPOCENTER' will be used in place of 'GEOCENTER'.

The following warnings were issued reading file 'stcs-ex1.txt':

- AST only supports topocentric time frames, so 'TOPOCENTER' will be used in place of 'GEOCENTER'.

- AST only supports topocentric sky frames, so 'TOPOCENTER' will be used in place of 'GEOCENTER'.
TimeInterval TT TOPOCENTER 1996-01-01T00:00:00.0 1996-01-01T00:30:00.0 Error 1.2 Circle ICRS TOPOCENTER 179.5 -11.5 0.5 Error 0.000889 0.0008890014 Spectral BARYCENTER 1420.4 unit MHz RedshiftInterval BARYCENTER VELOCITY OPTICAL 200 2300
[exit 0]
```

## Appendix F: reproducer for defects 16 to 19

Built against a cmake build of `u/timj/stcs-corpus` at `5fa64ee5` in `$R`, whose `stcschan.c` differs from `37f52a20` only by the fix of defect 4, and run one document per process.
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
