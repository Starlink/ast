# StcsChan Defects Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Fix the three `stcschan.c` defects reported by the Rust port, each pinned by a C assertion in `ast_tester/teststcschan.c` that fails before the fix.

**Architecture:** Three local edits to `src/stcschan.c` (a KeyMap key, the order of two `if` branches, one error message plus two dead declarations).
A new `test3` in the existing C test program reads in-memory STC-S documents through the file's `source`/`sink` callbacks and asserts the Regions read and the lines written.
One commit per defect, each carrying its fix, its checks, its prologue history line and its news fragment.

**Tech Stack:** C99 library, C11 test build, CMake, ctest, AddressSanitizer and UndefinedBehaviorSanitizer in `build-dev`.

**Spec:** `docs/superpowers/specs/2026-12-02-stcschan-defects-design.md`

## Global Constraints

- British spelling in code comments, the prologue, the news fragments and the test header (centre, initialise, co-ordinate).
- No new compiler warnings from `src/stcschan.c` or `ast_tester/teststcschan.c`; `build-dev` has `AST_ENABLE_WARNINGS=ON`.
- Clean under the sanitizers: `build-dev` has `AST_ENABLE_SANITIZERS=ON` and `AST_C_STANDARD=11`. Do not reconfigure it.
- The `stcschan.c` prologue history gets one entry dated `2-DEC-2026 (TIMJ):` inserted before the `*class--` line (currently `src/stcschan.c:179`), extended by a line per task.
- News fragments are of type `serialisation`, one paragraph of one to three sentences, no markup, named with a `+` prefix because there is no pull request yet.
- The test uses the public API from `ast.h` only: `AST__DD2R`, `AST__BADIN`, `AST__NULL`, `astSetPutErr`, `astWarnings`.
- Written documents for a PositionInterval do not change byte for byte.
- Never push. Every commit message ends with the two lines `Generated with AI` and `Co-Authored-By: SLAC AI`, separated by a blank line.

### Build and run recipe

Used by every task. The ctest binaries carry an RPATH that loads a conda `libast_pal.so.9` first and fail with `undefined symbol: astEraFk45z` unless the build's own satellites are preloaded.
Scope the preload with `env`; never `export` it.

```shell
B=$PWD/build-dev
PRE=$(gcc -print-file-name=libasan.so):$B/libast_pal.so.9:$B/libast_cminpack.so.9
cmake --build build-dev 2>&1 | rg -i 'stcschan.*(warning|error)'; echo "build finished"
env LD_PRELOAD=$PRE ctest --test-dir build-dev -R '^teststcschan_c$' --output-on-failure
```

A clean build prints only `build finished`.
The test prints ` All StcsChan tests passed` and ctest reports `100% tests passed` when it passes; on failure `--output-on-failure` shows the assertion message, which is the text to compare with each "Expected" below.

## Review Focus

Inputs the spec implies but names no check for, most likely to bite first.
Each is pinned in the task named.

1. A PositionInterval with `fillfactor` and a reference position before the limits still reads to a Box with that fill factor (Task 1, document 9).
2. `AllSky` with a fill factor reads with `FillFactor` 0.5 and writes back with `fillfactor 0.5` (Task 2, document 11).
3. `AllSky` nested inside a `Union` reads to a CmpRegion and is written back inside the parentheses, which exercises the reordered branch through the recursive call (Task 2, document 12).
4. The unsupported-unit error is reached from a PositionInterval as well as a Circle, and neither crashes (Task 3, document 14).
5. A supported non-degree unit, `arcsec`, still scales the Region, so the neighbouring branch of the fixed message is untouched (Task 3, document 15).

## File structure

- `src/stcschan.c`: three edits at `ReadSpaceArgs` (line 4937), `GetRegionProps` (lines 1503-1522) and `Read` (lines 2581-2582 and 2970-2973), plus the prologue history.
- `ast_tester/teststcschan.c`: documents 7 to 15 appended to `docs[]`, an `NDOCS` bound in `source`, helpers `buff_to_doc`, `buff_join`, `read_doc`, `capture_err`, `check_unit_error`, the new `test3`, a call from `main`, and a header line.
- `newsfragments/+stcschan-position-interval.serialisation`, `+stcschan-allsky.serialisation`, `+stcschan-unit-crash.serialisation`.

Document indices are fixed for the whole plan and later tasks only append:

| index | document | task |
|---|---|---|
| 7 | `doc_buff`, the lines most recently written to `buff` | 1 |
| 8 | `PositionInterval ICRS 10 20 30 40` | 1 |
| 9 | `PositionInterval fillfactor 0.5 ICRS GEOCENTER 10 20 30 40` | 1 |
| 10 | `AllSky ICRS` | 2 |
| 11 | `AllSky fillfactor 0.5 ICRS` | 2 |
| 12 | `Union ICRS ( AllSky Circle 10 20 1 )` | 2 |
| 13 | `Circle ICRS 10 20 1 unit m` | 3 |
| 14 | `PositionInterval ICRS 10 20 30 40 unit m` | 3 |
| 15 | `Circle ICRS 10 20 1 unit arcsec` | 3 |

---

### Task 1: A PositionInterval reads, and a Box round-trips

**Files:**
- Modify: `ast_tester/teststcschan.c` (header lines 4-19, `docs[]` at line 136, `source` at line 141, new helpers after `sink`, new `test3` before `main`, `main` at lines 542-543)
- Modify: `src/stcschan.c:4936-4937` and the prologue before line 179
- Create: `newsfragments/+stcschan-position-interval.serialisation`

**Interfaces:**
- Produces: `static const char *doc_buff[ MAXBUFF + 1 ]` at `docs[7]`; `#define NDOCS`; `static void buff_to_doc( void )`; `static const char *buff_join( void )`; `static AstObject *read_doc( AstStcsChan *ch, int doc, const char *what, int *status )`; `static void test3( int *status )` with `ch` (ReportLevel=3), `sf` (ICRS SkyFrame), `obj`, `nobj`, `lbnd[2]`, `ubnd[2]`, `p1[2]`, `p2[2]` in scope for later tasks to extend.

- [ ] **Step 1: Add the scaffolding and the failing checks**

After `doc6` add documents 8 and 9 and `doc_buff`, then replace the `docs[]` initialiser and the bound in `source`:

```c
/* doc 7: the lines most recently written to buff, see buff_to_doc() */
static const char *doc_buff[ MAXBUFF + 1 ];

/* doc 8: a PositionInterval, which is what a Box or Interval is written as */
static const char *doc8[] = {
   "PositionInterval ICRS 10 20 30 40",
   NULL
};

/* doc 9: a PositionInterval with the optional words before the limits */
static const char *doc9[] = {
   "PositionInterval fillfactor 0.5 ICRS GEOCENTER 10 20 30 40",
   NULL
};

static const char **docs[] = { NULL, doc1, doc2, doc3, doc4, doc5, doc6,
                               doc_buff, doc8, doc9 };
#define NDOCS ( (int) ( sizeof( docs ) / sizeof( docs[ 0 ] ) ) )
```

In `source`, change `if( idoc < 1 || idoc > 6 ) return NULL;` to `if( idoc < 1 || idoc >= NDOCS ) return NULL;`.

After `assert_true` (line 234) and before `readast` (line 244) add the three helpers:

```c
/* Make the lines most recently written to buff readable as document 7. */
static void buff_to_doc( void ) {
   int i;
   for( i = 0; i < iwrite; i++ ) doc_buff[ i ] = buff[ i ];
   doc_buff[ iwrite ] = NULL;
}

/* Join the lines most recently written to buff with single spaces, for
   checks that do not depend on where the writer broke its lines. */
static const char *buff_join( void ) {
   static char joined[ MAXBUFF*BUFFLEN ];
   int i;
   joined[ 0 ] = '\0';
   for( i = 0; i < iwrite; i++ ) {
      if( i ) strcat( joined, " " );
      strcat( joined, buff[ i ] );
   }
   return joined;
}

/* Read document "doc" through "ch", recording a test failure if an error
   is reported or no Object is returned. */
static AstObject *read_doc( AstStcsChan *ch, int doc, const char *what,
                            int *status ) {
   AstObject *obj;
   char msg[ 200 ];
   if( *status != 0 ) return AST__NULL;
   idoc = doc; iread = 0;
   obj = astRead( ch );
   if( !astOK ) {
      astClearStatus;
      snprintf( msg, sizeof( msg ), "Failed to read %s", what );
      error( msg, status );
      obj = AST__NULL;
   } else if( obj == AST__NULL ) {
      snprintf( msg, sizeof( msg ), "No object read from %s", what );
      error( msg, status );
   }
   return obj;
}
```

They sit there because `read_doc` calls `error` and Task 3's `check_unit_error` calls `assert_true`.

Before `main` add `test3`:

```c
static void test3( int *status ) {
   AstStcsChan *ch;
   AstSkyFrame *sf;
   AstBox *box;
   AstObject *obj;
   double lbnd[2], ubnd[2];
   double p1[2], p2[2];
   int nobj;

   if( *status != 0 ) return;
   astBegin;

   ch = astStcsChan( source, sink, "ReportLevel=3" );
   sf = astSkyFrame( "System=ICRS" );

   /* --- doc 8: a PositionInterval reads to a Box --- */
   obj = read_doc( ch, 8, "a PositionInterval", status );
   if( obj ) {
      asserta( obj, "Class", "Box", status );
      astGetRegionBounds( (AstRegion *) obj, lbnd, ubnd );
      assertd( "PositionInterval lbnd[0]", lbnd[0], 10.0*AST__DD2R, status );
      assertd( "PositionInterval lbnd[1]", lbnd[1], 20.0*AST__DD2R, status );
      assertd( "PositionInterval ubnd[0]", ubnd[0], 30.0*AST__DD2R, status );
      assertd( "PositionInterval ubnd[1]", ubnd[1], 40.0*AST__DD2R, status );
   }

   /* --- doc 9: optional words before the limits --- */
   obj = read_doc( ch, 9, "a PositionInterval with a fill factor", status );
   if( obj ) {
      asserta( obj, "Class", "Box", status );
      assertd( "PositionInterval FillFactor", astGetD( obj, "FillFactor" ),
               0.5, status );
   }

   /* --- a Box writes as a PositionInterval and reads back --- */
   p1[0] = 10.0*AST__DD2R; p1[1] = 20.0*AST__DD2R;
   p2[0] = 30.0*AST__DD2R; p2[1] = 40.0*AST__DD2R;
   box = astBox( sf, 1, p1, p2, NULL, " " );
   iwrite = 0;
   nobj = astWrite( ch, (AstObject *) box );
   asserti( "Box N obj", nobj, 1, status );
   asserti( "Box iwrite", iwrite, 1, status );
   assertc( "Box line 1", buff[0],
            "PositionInterval ICRS TOPOCENTER 10 20 30 40", status );

   buff_to_doc();
   obj = read_doc( ch, 7, "the STC-S written for a Box", status );
   if( obj ) {
      asserta( obj, "Class", "Box", status );
      astGetRegionBounds( (AstRegion *) obj, lbnd, ubnd );
      assertd( "Box round trip lbnd[0]", lbnd[0], 10.0*AST__DD2R, status );
      assertd( "Box round trip lbnd[1]", lbnd[1], 20.0*AST__DD2R, status );
      assertd( "Box round trip ubnd[0]", ubnd[0], 30.0*AST__DD2R, status );
      assertd( "Box round trip ubnd[1]", ubnd[1], 40.0*AST__DD2R, status );
   }

   astEnd;

   if( *status != 0 ) printf( "test3 failed.\n" );
}
```

In `main`, add `test3( &status );` after `test1( &status );`.

In the header comment, after the `assertc()` line, add:

```c
 *  - test3 has no Fortran counterpart. It checks that a PositionInterval
 *    reads to a Box and that a Box written as STC-S reads back.
```

- [ ] **Step 2: Build and run to see the checks fail**

Run the recipe.
Expected: no warning lines from the build; the test output contains `No value was found for DHILIMIT in the supplied KeyMap` and `Failed to read a PositionInterval`, then `test3 failed.` and `StcsChan tests failed`; ctest reports the test as Failed.

- [ ] **Step 3: Store the upper limits under their own key**

In `src/stcschan.c` at lines 4936-4937, inside the "Get a hilimit value" block of `ReadSpaceArgs`, change the second line of

```c
         astMapPut0C( props, "HILIMIT", prop, NULL );
         astMapPut1D( props, "DLOLIMIT", naxes, vals, NULL );
```

to `astMapPut1D( props, "DHILIMIT", naxes, vals, NULL );`.
The earlier pair at lines 4914-4915 (`LOLIMIT` and `DLOLIMIT`) stays as it is.

- [ ] **Step 4: Build and run to see the checks pass**

Run the recipe.
Expected: no warning lines; ` All StcsChan tests passed`; `100% tests passed`.

- [ ] **Step 5: Prologue history and news fragment**

Insert before `*class--` in the `src/stcschan.c` prologue, after the `16-NOV-2026 (TIMJ):` entry:

```
*     2-DEC-2026 (TIMJ):
*        Store the upper limits of a PositionInterval under DHILIMIT when
*        reading, so that a PositionInterval can be read. They were stored
*        under DLOLIMIT, over the lower limits.
```

Create `newsfragments/+stcschan-position-interval.serialisation`:

```
astRead on an StcsChan now reads a PositionInterval space sub-phrase and returns a Box.
It used to fail with AST__MPKER for every document containing one, so the STC-S that astWrite produces for a Box or an Interval could not be read back.
```

- [ ] **Step 6: Commit**

```bash
git add src/stcschan.c ast_tester/teststcschan.c newsfragments/+stcschan-position-interval.serialisation
git commit -m "stcschan: read a PositionInterval

ReadSpaceArgs stored the upper limits of a PositionInterval under
DLOLIMIT, over the lower limits, and never wrote DHILIMIT, so
MakeSpaceRegion failed with AST__MPKER for every document containing
one. AST writes a Box or an Interval as a PositionInterval, so it could
not read its own output for those classes. Store the upper limits under
DHILIMIT. test3 in teststcschan.c reads a PositionInterval and reads
back the STC-S written for a Box.

Generated with AI

Co-Authored-By: SLAC AI"
```

---

### Task 2: An all-sky Region writes as AllSky

**Files:**
- Modify: `ast_tester/teststcschan.c` (documents 10-12 appended to `docs[]`, `test3` extended, header line extended)
- Modify: `src/stcschan.c:1503-1522` and the prologue entry from Task 1
- Create: `newsfragments/+stcschan-allsky.serialisation`

**Interfaces:**
- Consumes: `read_doc`, `buff_join`, `test3` locals from Task 1.
- Produces: `test3` gains locals `AstCircle *circle; AstNullRegion *nr; AstKeyMap *km; const char *msg;`.

- [ ] **Step 1: Add the failing checks**

Append after `doc9`:

```c
/* doc 10: the whole sky */
static const char *doc10[] = {
   "AllSky ICRS",
   NULL
};

/* doc 11: the whole sky with a fill factor */
static const char *doc11[] = {
   "AllSky fillfactor 0.5 ICRS",
   NULL
};

/* doc 12: AllSky inside a compound region */
static const char *doc12[] = {
   "Union ICRS ( AllSky Circle 10 20 1 )",
   NULL
};
```

and append `doc10, doc11, doc12` to the `docs[]` initialiser.

In `test3`, add the declarations named under Produces and insert before `astEnd`:

```c
   /* --- doc 10: AllSky reads to a negated NullRegion and writes back --- */
   obj = read_doc( ch, 10, "AllSky", status );
   if( obj ) {
      asserta( obj, "Class", "NullRegion", status );
      asserti( "AllSky Negated", astGetI( obj, "Negated" ), 1, status );
      iwrite = 0;
      nobj = astWrite( ch, obj );
      asserti( "AllSky N obj", nobj, 1, status );
      asserti( "AllSky iwrite", iwrite, 1, status );
      assertc( "AllSky line 1", buff[0], "AllSky ICRS TOPOCENTER", status );
      km = astWarnings( ch );
      assert_true( "AllSky write has no warnings", km == AST__NULL, status );
   }

   /* --- a negated NullRegion built directly writes the same way --- */
   nr = astNullRegion( sf, NULL, "Negated=1" );
   iwrite = 0;
   nobj = astWrite( ch, (AstObject *) nr );
   asserti( "Negated NullRegion N obj", nobj, 1, status );
   asserti( "Negated NullRegion iwrite", iwrite, 1, status );
   assertc( "Negated NullRegion line 1", buff[0], "AllSky ICRS TOPOCENTER",
            status );

   /* --- doc 11: the fill factor survives the round trip --- */
   obj = read_doc( ch, 11, "AllSky with a fill factor", status );
   if( obj ) {
      assertd( "AllSky FillFactor", astGetD( obj, "FillFactor" ), 0.5,
               status );
      iwrite = 0;
      nobj = astWrite( ch, obj );
      asserti( "AllSky fillfactor N obj", nobj, 1, status );
      assert_true( "AllSky fillfactor written",
                   strstr( buff_join(), "AllSky fillfactor 0.5 ICRS" ) != NULL,
                   status );
   }

   /* --- doc 12: AllSky inside a Union is written inside the Union --- */
   obj = read_doc( ch, 12, "a Union containing AllSky", status );
   if( obj ) {
      asserta( obj, "Class", "CmpRegion", status );
      iwrite = 0;
      nobj = astWrite( ch, obj );
      asserti( "Union AllSky N obj", nobj, 1, status );
      assert_true( "Union AllSky written",
                   strstr( buff_join(), "AllSky" ) != NULL, status );
      assert_true( "Union AllSky keeps the Circle",
                   strstr( buff_join(), "Circle 10 20 1" ) != NULL, status );
   }

   /* --- a negated Circle still writes through the Not path --- */
   p1[0] = 10.0*AST__DD2R; p1[1] = 20.0*AST__DD2R;
   p2[0] = 1.0*AST__DD2R;
   circle = astCircle( sf, 1, p1, p2, NULL, "Negated=1" );
   iwrite = 0;
   nobj = astWrite( ch, (AstObject *) circle );
   asserti( "Not Circle N obj", nobj, 1, status );
   assert_true( "Not Circle starts with Not",
                strncmp( buff[0], "Not ", 4 ) == 0, status );
   assert_true( "Not Circle contains the Circle",
                strstr( buff_join(), "Circle 10 20 1" ) != NULL, status );

   /* --- a plain NullRegion is still refused --- */
   nr = astNullRegion( sf, NULL, " " );
   iwrite = 0;
   nobj = astWrite( ch, (AstObject *) nr );
   asserti( "NullRegion N obj", nobj, 0, status );
   km = astWarnings( ch );
   if( km == AST__NULL ) {
      error( "No warning for an unsupported NullRegion", status );
   } else {
      asserti( "NullRegion warnings", astMapSize( km ), 1, status );
      if( astMapGet0C( km, "Warning_1", &msg ) ) {
         assertc( "NullRegion warning", msg,
                  "The supplied NullRegion cannot be written out since "
                  "STC-S does not support NullRegion regions.", status );
      }
   }
```

Extend the header line to: `It checks that a PositionInterval reads to a Box, that a Box written as STC-S reads back, and that an all-sky Region writes as AllSky.`

- [ ] **Step 2: Build and run to see the checks fail**

Run the recipe.
Expected: no warning lines; the test output contains `AllSky N obj (0) should be 1.`, then `test3 failed.`; ctest reports Failed.

- [ ] **Step 3: Test for the all-sky NullRegion first**

In `GetRegionProps`, `src/stcschan.c:1503-1522`, move the negated-NullRegion branch ahead of the general `Negated` branch so the chain begins:

```c
/* Store properties that are specific to AllSky sub-phrases (i.e. none).
   A negated NullRegion covers the whole sky, so it is tested for before
   the general test for a negated Region below, which would write it as a
   "Not" around a NullRegion that STC-S cannot describe. */
   if( astIsANullRegion( spreg ) && astGetNegated( spreg ) ) {
      spaceid = ALLSKY_ID;
      astMapPut0C( spprops, "ID", "AllSky", NULL );

/* If the Region has been negated, temporarily negate the Region, and
   write its properties into a new KeyMap by calling this function
   recursively. Then store the new KeyMap in the supplied KeyMap. */
   } else if( astGetNegated( spreg ) ) {
      spaceid = NOT_ID;
```

The body of the `Negated` branch and everything from `else if( astIsACircle( spreg ) )` on is unchanged.

- [ ] **Step 4: Build and run to see the checks pass**

Run the recipe.
Expected: no warning lines; ` All StcsChan tests passed`; `100% tests passed`.
If `AllSky write has no warnings is not true.` is the only failure, do not relax the assertion: print the warning text with `astMapGet0C( km, "Warning_1", &msg )` and report it, because a warning on that path is a finding the spec did not anticipate.

- [ ] **Step 5: Prologue history and news fragment**

Add to the `2-DEC-2026 (TIMJ):` entry:

```
*        Test for a negated NullRegion before the general Negated test in
*        GetRegionProps, so that an all-sky Region is written as AllSky
*        instead of being refused as an unsupported NullRegion.
```

Create `newsfragments/+stcschan-allsky.serialisation`:

```
astWrite on an StcsChan now writes a negated NullRegion as an AllSky space sub-phrase, so the Region that astRead returns for an AllSky document can be written again.
It used to be refused with a warning that STC-S does not support NullRegion regions.
```

- [ ] **Step 6: Commit**

```bash
git add src/stcschan.c ast_tester/teststcschan.c newsfragments/+stcschan-allsky.serialisation
git commit -m "stcschan: write an all-sky Region as AllSky

GetRegionProps tested Negated before its negated-NullRegion branch, so
the only branch that writes AllSky could never be reached and a negated
NullRegion was written as Not around a NullRegion, which the writer then
refused. Test for the all-sky NullRegion first. test3 reads AllSky and
writes it back, writes a negated NullRegion built directly, and checks
that a negated Circle still goes through Not and a plain NullRegion is
still refused.

Generated with AI

Co-Authored-By: SLAC AI"
```

---

### Task 3: An unsupported spatial unit is an error, not a crash

**Files:**
- Modify: `ast_tester/teststcschan.c` (documents 13-15, helpers `capture_err` and `check_unit_error`, `test3` extended, header line extended)
- Modify: `src/stcschan.c:2581-2582`, `src/stcschan.c:2970-2973`, and the prologue entry
- Create: `newsfragments/+stcschan-unit-crash.serialisation`

**Interfaces:**
- Consumes: `read_doc`, `test3` from Tasks 1 and 2.
- Produces: `static char errbuf[ 2000 ]`; `static void capture_err( int status_value, const char *message )`; `static void check_unit_error( AstStcsChan *ch, int doc, const char *what, int *status )`; `test3` gains locals `double centre[2]; double radius;`.

- [ ] **Step 1: Add the failing checks**

Append after `doc12`:

```c
/* doc 13: a spatial unit that AST does not support for a SkyFrame */
static const char *doc13[] = {
   "Circle ICRS 10 20 1 unit m",
   NULL
};

/* doc 14: the same unit on a PositionInterval */
static const char *doc14[] = {
   "PositionInterval ICRS 10 20 30 40 unit m",
   NULL
};

/* doc 15: a supported unit other than degrees */
static const char *doc15[] = {
   "Circle ICRS 10 20 1 unit arcsec",
   NULL
};
```

and append `doc13, doc14, doc15` to the `docs[]` initialiser.

After `read_doc` add:

```c
/* ---- Error message capture ---- */

static char errbuf[ 2000 ];

/* Error handler that appends each message to errbuf. */
static void capture_err( int status_value, const char *message ) {
   (void) status_value;
   if( strlen( errbuf ) + strlen( message ) + 2 < sizeof( errbuf ) ) {
      strcat( errbuf, message );
      strcat( errbuf, "\n" );
   }
}

/* Read document "doc", which names a spatial unit that AST does not
   support for a SkyFrame, and check that it is refused with AST__BADIN
   and a message that names the unit. */
static void check_unit_error( AstStcsChan *ch, int doc, const char *what,
                              int *status ) {
   AstObject *obj;
   char msg[ 200 ];
   if( *status != 0 ) return;
   errbuf[ 0 ] = '\0';
   astSetPutErr( capture_err );
   idoc = doc; iread = 0;
   obj = astRead( ch );
   astSetPutErr( NULL );
   if( astOK ) {
      snprintf( msg, sizeof( msg ), "No error for %s", what );
      error( msg, status );
   } else if( astStatus != AST__BADIN ) {
      astClearStatus;
      snprintf( msg, sizeof( msg ), "Unexpected error (not AST__BADIN) for %s",
                what );
      error( msg, status );
   } else {
      astClearStatus;
      assert_true( "unit error names the unit",
                   strstr( errbuf, "Unsupported units (m)" ) != NULL, status );
      assert_true( "unit error returns no object", obj == AST__NULL, status );
   }
}
```

`astSetPutErr( NULL )` restores the handler selected at link time; its prologue in `src/error.c:1099` says so.

In `test3`, add the declarations named under Produces and insert before `astEnd`:

```c
   /* --- docs 13 and 14: an unsupported unit is an error, not a crash --- */
   check_unit_error( ch, 13, "a Circle in metres", status );
   check_unit_error( ch, 14, "a PositionInterval in metres", status );

   /* --- doc 15: a supported unit other than degrees still scales --- */
   obj = read_doc( ch, 15, "a Circle in arcsec", status );
   if( obj ) {
      asserta( obj, "Class", "Circle", status );
      astCirclePars( (AstCircle *) obj, centre, &radius, NULL );
      assertd( "arcsec radius", radius, AST__DD2R/3600.0, status );
   }
```

Extend the header line to end: `..., that an all-sky Region writes as AllSky, and that an unsupported spatial unit is reported as AST__BADIN.`

- [ ] **Step 2: Build and run to see the checks fail**

Run the recipe.
Expected: no warning lines; ctest reports Failed.
The failure is one of: an AddressSanitizer report naming `ContextFragment` (SEGV or a bad pointer), an AST error about an invalid pointer, or `unit error names the unit is not true.` because the message holds garbage.
Any of these is the expected failure.

- [ ] **Step 3: Quote the unit alone and drop the dead context**

In `Read`, `src/stcschan.c:2970-2973`, change the error to

```c
         } else if( astOK ) {
            astError( AST__BADIN, "astRead(StcsChan): Unsupported "
                      "units (%s) for a spherical co-ordinate system "
                      "within an STC-S description.", status, cval );
         }
```

and delete the two declarations at `src/stcschan.c:2581-2582`:

```c
   WordContext con;          /* Context for finding next source word */
   char *fbuf;               /* Pointer to buffer holding document fragment */
```

Those are the only uses of `con` and `fbuf` inside `Read`; `ReadProps` at line 3561 keeps its own.

- [ ] **Step 4: Build and run to see the checks pass**

Run the recipe.
Expected: no warning lines (in particular no unused-variable warning); ` All StcsChan tests passed`; `100% tests passed`.

- [ ] **Step 5: Prologue history and news fragment**

Add to the `2-DEC-2026 (TIMJ):` entry:

```
*        The "Unsupported units" error in Read names the unit only. It
*        quoted a document fragment from a word context that Read never
*        initialised, which usually crashed.
```

Create `newsfragments/+stcschan-unit-crash.serialisation`:

```
astRead on an StcsChan now reports an AST__BADIN error for a space sub-phrase whose unit AST does not support for a spherical co-ordinate system, such as "Circle ICRS 10 20 1 unit m".
It used to build the error message from uninitialised memory and usually crashed.
```

- [ ] **Step 6: Commit**

```bash
git add src/stcschan.c ast_tester/teststcschan.c newsfragments/+stcschan-unit-crash.serialisation
git commit -m "stcschan: report an unsupported spatial unit without a crash

Read formatted the Unsupported units error from a WordContext and a
buffer pointer that it declared but never initialised; ReadProps had
already consumed the words and freed its own context, so the message
dereferenced whatever the stack held and usually crashed astRead on a
valid document such as Circle ICRS 10 20 1 unit m. Name the unit alone,
as every other error after ReadProps does, and remove the two
declarations. test3 checks the error and its message for a Circle and a
PositionInterval, and that arcsec still scales a Circle.

Generated with AI

Co-Authored-By: SLAC AI"
```

---

### Task 4: Whole-suite verification

**Files:** none changed.

- [ ] **Step 1: Run the whole test suite under the sanitizers**

```shell
B=$PWD/build-dev
PRE=$(gcc -print-file-name=libasan.so):$B/libast_pal.so.9:$B/libast_cminpack.so.9
env LD_PRELOAD=$PRE ctest --test-dir build-dev -j16 2>&1 | tail -15
```

Expected: `100% tests passed`, or every failure listed is `ast_test`, whose own RPATH loads the conda `libast.so.9` and which is a known environment failure, not a regression.
Any other failure blocks completion and is reported with its output.

- [ ] **Step 2: Check the branch**

```shell
git status --porcelain -- src ast_tester newsfragments docs
git log --oneline master..HEAD
```

Expected: the first prints nothing; the second lists five commits: the design, this plan, and one per task.

- [ ] **Step 3: Preview the release notes, if towncrier is available**

```shell
command -v uvx >/dev/null && uvx towncrier build --draft --version "$(cat version.number)" | sed -n '1,40p'
```

Expected: the three new fragments appear under the serialisation section with no formatting complaints. Skip without comment if `uvx` is absent.
