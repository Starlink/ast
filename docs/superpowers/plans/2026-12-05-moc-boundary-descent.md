# Moc Boundary Descent Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Make `astAddRegion` find exactly the cells whose centres are inside the Region, whatever MinOrder is, at a cost proportional to the length of the Region's boundary.

**Architecture:** Before the adaptive search, `AddRegion` samples the boundary of the Region (already mapped into grid coordinates at MaxOrder) with `astRegMesh`, records the cells at every search order that the boundary passes through as sorted 64-bit keys in the `CellList`, and `PutCell` subdivides those cells without testing while deciding every other cell by one centre test. The mesh density is chosen from the boundary length measured leaf by leaf through the Region tree. MinOrder at or above MaxOrder becomes a brute-force centre test of every bounding-box cell and is the oracle the tests compare the default search against.

**Tech Stack:** C99 in `src/moc.c`; C11 test in `ast_tester/testmoc.c`; CMake build trees `build-dev` (Debug, sanitizers) and `build-rel` (Release) already configured in the working tree.

**Spec:** `docs/superpowers/specs/2026-12-05-moc-boundary-descent-design.md`

## Global Constraints

- Library code is C99, no new compiler warnings, clean under the sanitizers; British spelling in all comments, prologues, tests and fragments; the prologue history of `src/moc.c` records the change (one `5-DEC-2026 (TIMJ):` entry, extended by each task that touches `moc.c`).
- The centre rule is unchanged: a cell at MaxOrder is in the Moc when its centre is inside the Region. No new public API or attribute. `astAddPixelMask` and its nine-point classification are unchanged. The MinOrder default (MaxOrder-5) and `MAXBOX` (262144) are unchanged.
- MESHMAX is 2^21 mesh points. The lower bound on the mesh size is 200.
- Oversampling is kept: MinOrder above MaxOrder still searches at order MinOrder and coarsens the result by `oversample` orders in `IncorporateCells`, as today; what changes is that the search at the top order tests every cell at its centre.
- Tests: every new check compares the default search against the brute-force oracle (MinOrder equal to MaxOrder) with the `checkSameCells` helper of Task 1, at an order where the oracle runs in seconds. Timing is never asserted. `testmoc_c` must finish in under 60 s in `build-dev`.
- Build and test commands, run from the repository root (`build-dev` is Debug with sanitizers and C11; `build-rel` is Release with C11):
  ```shell
  PRE=$(gcc -print-file-name=libasan.so):$PWD/build-dev/libast_pal.so.9:$PWD/build-dev/libast_cminpack.so.9
  cmake --build build-dev -j8 2>&1 | tail -3
  env LD_PRELOAD=$PRE ctest --test-dir build-dev -R '^testmoc_c$' --output-on-failure
  ```
  Never export `LD_PRELOAD`; put `env LD_PRELOAD=$PRE` inside the test command only. For the warnings check, `build-warn` has `AST_ENABLE_WARNINGS=ON`: `cmake --build build-warn -j8 2>&1 | rg -c 'src/moc\.c:.*warning:'` must not exceed the baseline recorded in Task 1.
- Commit messages end with the trailer lines `Generated with AI` and `Co-Authored-By: SLAC AI`. Never push.
- News fragments `newsfragments/+moc-boundary.performance` and `newsfragments/+moc-boundary.behaviour`, one paragraph each, no markup, British spelling (Task 4).

## Review Focus

1. A Region whose boundary mesh touches a facet seam of the chosen projection, such as a Circle centred on RA 0, Dec 0: the Moc must equal the oracle. Test `checkCircleOnSeam`, Task 2.
2. A Region whose Negated attribute is set when it is added: the complement's cells, equal to the oracle, and the Region's Negated attribute unchanged afterwards. Test `checkNegatedDefault`, Task 2.
3. A Region on which the caller has set MeshSize: the Moc equals the oracle and the caller's MeshSize is unchanged, because the search sets MeshSize only on its private copy. Test `checkCallerMeshSize`, Task 2.
4. An Stc wrapping a compound Region that keeps a small piece of a large component: the leaf walk must look through the Stc, or the kept piece is sampled too sparsely. Test `checkStcCompound`, Task 3.
5. A low MaxOrder (2) with the default MinOrder (0), where the starting grid is the twelve base cells and the boundary sets are built from order 0: equal to the oracle. Test `checkLowOrderDefault`, Task 2.

---

### Task 1: MinOrder at or above MaxOrder tests every cell centre

**Files:**
- Modify: `src/moc.c:2703-2716` (the MinOrder clamp in `AddRegion`), `src/moc.c:2856-2870` (the bounding-box transform from MaxOrder to MinOrder), `src/moc.c:119-280` (prologue history)
- Test: `ast_tester/testmoc.c`

**Interfaces:**
- Consumes: nothing new.
- Produces: in `testmoc.c`, `static AstMoc *mocOfRegion( AstRegion *region, int maxorder, int minorder, int *status )` (minorder below 0 leaves MinOrder unset; adds the Region with `AST__OR`) and `static void checkSameCells( AstMoc *a, AstMoc *b, const char *text, int *status )` (fails with `text` when the XOR of the two Mocs is not empty, printing the differing MocLength first). In `moc.c`, the invariant that when `minorder >= maxorder` on entry the search runs with `minorder == maxorder` at the raised order and `PutCell` tests centres only.

- [ ] **Step 1: Record the warnings baseline**

Run: `cmake --build build-warn -j8 2>&1 | rg -c 'src/moc\.c:.*warning:'`
Expected: a count (possibly 0); write it to the ledger as the baseline for every later task.

- [ ] **Step 2: Add the two helpers and the failing test to `ast_tester/testmoc.c`**

Place the helpers after `checkCells` (line 208 onwards) and the check after `checkOversampleNegate`.

```c
/* Make the Moc of a Region at a given MaxOrder. A negative minorder
   leaves MinOrder unset; MinOrder equal to MaxOrder tests every cell of
   the bounding box at its centre and is the oracle the other searches
   are compared with. */
static AstMoc *mocOfRegion( AstRegion *region, int maxorder, int minorder,
                            int *status ) {
   AstMoc *moc;
   if( *status != 0 ) return NULL;
   if( minorder < 0 ) {
      moc = astMoc( "MaxOrder=%d", maxorder );
   } else {
      moc = astMoc( "MaxOrder=%d,MinOrder=%d", maxorder, minorder );
   }
   astAddRegion( moc, AST__OR, region );
   return moc;
}

/* Two Mocs must hold the same cells. */
static void checkSameCells( AstMoc *a, AstMoc *b, const char *text,
                            int *status ) {
   AstMoc *diff;
   if( *status != 0 ) return;
   diff = astCopy( a );
   astAddRegion( diff, AST__XOR, b );
   if( astOK && astGetI( diff, "MocLength" ) != 0 ) {
      printf( "%s: the Mocs differ in %d normalised cells\n", text,
              astGetI( diff, "MocLength" ) );
      stopit( text, status );
   }
   diff = astAnnul( diff );
}

/* With MinOrder equal to MaxOrder every cell of the bounding box is tested
   at its centre. A Circle of radius two arc-minutes about the centre of a
   cell at order 8 (cells are about 13.7 arc-minutes across) contains that
   centre and no corner of any cell, so the Moc is exactly that one cell.
   The nine-point test one order below used to find no corner inside and
   drop the cell without testing its centre. */
static void checkBruteForceCentre( int *status ) {
   AstMoc *one, *moc;
   AstCircle *circle;
   AstSkyFrame *sf;
   const int64_t npix = 340025;
   double centre[ 2 ], radius;

   if( *status != 0 ) return;
   one = astMoc( "MaxOrder=8" );
   astAddCell( one, AST__OR, 8, npix );
   astGetRegionDisc( one, centre, &radius );

   sf = astSkyFrame( "System=ICRS" );
   radius = 2.0*AST__DPI/( 180.0*60.0 );
   circle = astCircle( sf, 1, centre, &radius, NULL, " " );
   moc = mocOfRegion( (AstRegion *) circle, 8, 8, status );

   if( astOK && astGetI( moc, "MocLength" ) != 1 ) {
      printf( "checkBruteForceCentre: MocLength %d\n",
              astGetI( moc, "MocLength" ) );
      stopit( "checkBruteForceCentre: the Moc is not the one cell whose "
              "centre is in the Circle", status );
   }
   if( astOK && !astTestCell( moc, 8, npix, 0 ) ) {
      stopit( "checkBruteForceCentre: the cell whose centre is in the "
              "Circle is missing", status );
   }
   if( !astOK ) {
      astClearStatus;
      stopit( "checkBruteForceCentre: error making the Mocs", status );
   }
   moc = astAnnul( moc );
   circle = astAnnul( circle );
   sf = astAnnul( sf );
   one = astAnnul( one );
}
```

Add `checkBruteForceCentre( status );` after `checkOversampleNegate( status );` in `main`.

- [ ] **Step 3: Run the test to verify it fails**

Run: `cmake --build build-dev -j8 2>&1 | tail -3 && env LD_PRELOAD=$PRE ctest --test-dir build-dev -R '^testmoc_c$' --output-on-failure | tail -8`
Expected: FAIL with `checkBruteForceCentre: MocLength 0` and `the Moc is not the one cell`.

- [ ] **Step 4: Change the MinOrder clamp in `AddRegion`**

At `src/moc.c:2703-2716` replace the clamp so that a MinOrder at or above MaxOrder raises `maxorder` to `minorder` (keeping `oversample = minorder - maxorder` as today) and leaves `minorder` equal to the raised `maxorder`; delete the `if( minorder < 0 ) minorder = 0;` line, which can no longer trigger. Reword the comment: a starting order at or above MaxOrder tests every cell of the bounding box at its centre at the higher order, and `IncorporateCells` coarsens the result back by `oversample` orders.

At `src/moc.c:2856-2870`, when `minorder == maxorder` skip the transform of the bounding box (which would compose `maps[ maxorder ]` with itself) and apply the one-cell margin directly to `glbnd_min`/`gubnd_min`.

- [ ] **Step 5: Run the test to verify it passes, and the rest of the Moc tests still pass**

Run: `cmake --build build-dev -j8 2>&1 | tail -3 && env LD_PRELOAD=$PRE ctest --test-dir build-dev -R '^testmoc_c$' --output-on-failure | tail -4`
Expected: `100% tests passed`. `checkOrderZero` (MaxOrder 0, where minorder equals maxorder) and `checkOversampleNegate` (MinOrder 6 above MaxOrder 5) pass unchanged.

- [ ] **Step 6: Add the prologue history entry**

Append to the history in `src/moc.c` after the `13-NOV-2026 (TIMJ):` entries:

```
*     5-DEC-2026 (TIMJ):
*        astAddRegion: a MinOrder at or above MaxOrder tests every cell of
*        the bounding box at its centre. It used to test nine points in
*        each cell one order below and accept or drop the cells at MaxOrder
*        from their corners without testing their centres.
```

- [ ] **Step 7: Check warnings and commit**

Run: `cmake --build build-warn -j8 2>&1 | rg -c 'src/moc\.c:.*warning:'`
Expected: no more than the baseline.

```bash
git add src/moc.c ast_tester/testmoc.c
git commit -m "moc: test every cell centre when MinOrder is at or above MaxOrder"
```

---

### Task 2: Descend only through the cells the boundary passes through

**Files:**
- Modify: `src/moc.c:316` (add `MESHMAX` and `KEYBIAS` beside `MAXBOX`), `src/moc.c:399-405` (`CellList`), `src/moc.c:555-606` (prototypes), `src/moc.c:2873-2920` (`AddRegion` after `RegionBeyondBox`: build the sets, free them), `src/moc.c:7227-7607` (`PutCell`), prologue history
- Test: `ast_tester/testmoc.c` (`checkLargeRegionMinOrder` at lines 347-430, plus new checks)

**Interfaces:**
- Consumes: `mocOfRegion`, `checkSameCells` from Task 1; `Comp_int64` (`src/moc.c:570`) for `qsort` and `bsearch`.
- Produces, all `static` in `src/moc.c`:
  - `CellList` gains `int64_t *bkey[ AST__MXORDHPX + 1 ]` (sorted unique keys of the cells the boundary passes through, per order), `size_t nbkey[ AST__MXORDHPX + 1 ]`, `int brad[ AST__MXORDHPX + 1 ]` (dilation radius per order) and `int boundary` (non-zero when the sets are in use). `memset( &clist, 0, ... )` in both callers leaves them empty, so `AddPixelMask` is untouched.
  - `double MeshLength( AstPointSet *mesh, int *status )`: the sum of the distances between consecutive points plus the closing distance, in the mesh's own coordinates; `AST__BAD` if the mesh has no points or any bad point.
  - `AstPointSet *BoundaryMesh( AstRegion *region, int maxorder, double *spacing, int *status )`: sets MeshSize on `region` and returns its boundary mesh in grid coordinates at MaxOrder with `*spacing` the largest mesh spacing in grid units, or NULL (status clear) when the Region has no usable mesh. Task 3 replaces its density measurement; the signature does not change.
  - `int BoundaryKeys( CellList *clist, AstPointSet *mesh, int minorder, double spacing, int *status )`: fills `bkey`, `nbkey`, `brad` for orders `minorder` to `maxorder - 1` and sets `boundary`; returns non-zero on success.
  - `int InBoundary( const CellList *clist, int order, AstDim ix, AstDim iy )`: non-zero when some cell within `brad[ order ]` of (ix, iy) in both axes has its key in `bkey[ order ]`.
  - Key packing: `#define KEYBIAS ( (int64_t) 1 << 30 )` and `key = ( ( (int64_t) iy + KEYBIAS ) << 32 ) | ( (int64_t) ix + KEYBIAS )`; grid indices can be negative by the safety margins and never exceed 5 × 2^27 plus the margin.

- [ ] **Step 1: Tighten `checkLargeRegionMinOrder`**

In `ast_tester/testmoc.c:347-430` change both `> 50.0` comparisons to require that `diff` is empty (`astGetI( diff, "MocLength" ) != 0`), and rewrite the comment above the function: the search now finds exactly the cells whose centres are inside the Circle whatever the starting order, so the three Mocs must be identical; keep the sentences about the lowered starting order, the chunked grid and the MinOrder default.

- [ ] **Step 2: Add the failing checks to `ast_tester/testmoc.c`**

Place them after `checkBruteForceCentre`, and call each from `main` after `checkBruteForceCentre( status );` in this order.

```c
/* The default search used to miss any Region smaller than the nine test
   points of a cell at the starting order: a Circle of radius 0.3 degrees
   at MaxOrder 8 starts at order 3, where the test points are 3.7 degrees
   apart, and gave an empty Moc. */
static void checkSmallCircleDefault( int *status ) {
   AstMoc *moc, *oracle;
   AstCircle *circle;
   AstSkyFrame *sf;
   const double d2r = AST__DPI/180.0;
   double centre[ 2 ] = { 30.0*d2r, 20.0*d2r }, radius = 0.3*d2r;

   if( *status != 0 ) return;
   sf = astSkyFrame( "System=ICRS" );
   circle = astCircle( sf, 1, centre, &radius, NULL, " " );
   moc = mocOfRegion( (AstRegion *) circle, 8, -1, status );
   oracle = mocOfRegion( (AstRegion *) circle, 8, 8, status );
   if( astOK && astGetI( moc, "MocLength" ) == 0 ) {
      stopit( "checkSmallCircleDefault: the default search gives an empty "
              "Moc", status );
   }
   checkSameCells( moc, oracle, "checkSmallCircleDefault: the default "
                   "search differs from the oracle", status );
   if( !astOK ) {
      astClearStatus;
      stopit( "checkSmallCircleDefault: error making the Mocs", status );
   }
   moc = astAnnul( moc );
   oracle = astAnnul( oracle );
   circle = astAnnul( circle );
   sf = astAnnul( sf );
}

/* A hole and an island of radius 0.1 degrees, far smaller than the 1.8
   degree cells of the default starting grid at MaxOrder 10, used to be
   filled in and missed. Positions are tested through the Moc as a Region:
   a position outside it transforms to AST__BAD. */
static void checkHoleAndIsland( int *status ) {
   AstMoc *moc, *oracle;
   AstCircle *big, *hole, *island;
   AstCmpRegion *cut, *shape;
   AstSkyFrame *sf;
   const double d2r = AST__DPI/180.0;
   double c1[ 2 ] = { 100.0*d2r, -20.0*d2r };
   double c2[ 2 ] = { 107.0*d2r, -20.0*d2r };
   double rbig = 5.0*d2r, rsmall = 0.1*d2r;
   double x[ 2 ], y[ 2 ], xout[ 2 ], yout[ 2 ];

   if( *status != 0 ) return;
   sf = astSkyFrame( "System=ICRS" );
   big = astCircle( sf, 1, c1, &rbig, NULL, " " );
   hole = astCircle( sf, 1, c1, &rsmall, NULL, " " );
   astNegate( hole );
   island = astCircle( sf, 1, c2, &rsmall, NULL, " " );
   cut = astCmpRegion( big, hole, AST__AND, " " );
   shape = astCmpRegion( cut, island, AST__OR, " " );

   moc = mocOfRegion( (AstRegion *) shape, 10, -1, status );
   oracle = mocOfRegion( (AstRegion *) shape, 10, 10, status );
   checkSameCells( moc, oracle, "checkHoleAndIsland: the default search "
                   "differs from the oracle", status );

   x[ 0 ] = c1[ 0 ]; y[ 0 ] = c1[ 1 ];
   x[ 1 ] = c2[ 0 ]; y[ 1 ] = c2[ 1 ];
   astTran2( moc, 2, x, y, 1, xout, yout );
   if( astOK && xout[ 0 ] != AST__BAD ) {
      stopit( "checkHoleAndIsland: the hole is filled in", status );
   }
   if( astOK && xout[ 1 ] == AST__BAD ) {
      stopit( "checkHoleAndIsland: the island is missing", status );
   }
   if( !astOK ) {
      astClearStatus;
      stopit( "checkHoleAndIsland: error making the Mocs", status );
   }
   moc = astAnnul( moc );
   oracle = astAnnul( oracle );
   shape = astAnnul( shape );
   cut = astAnnul( cut );
   island = astAnnul( island );
   hole = astAnnul( hole );
   big = astAnnul( big );
   sf = astAnnul( sf );
}

/* A Polygon 2 degrees long and 0.04 degrees wide, thinner than a cell at
   MaxOrder 10, is found cell by cell from its centres. The vertices run
   anti-clockwise as seen from inside the sphere, so the inside is the
   strip; the first assertion guards that orientation. */
static void checkThinPolygon( int *status ) {
   AstMoc *moc, *oracle;
   AstPolygon *spike;
   AstSkyFrame *sf;
   const double d2r = AST__DPI/180.0;
   double points[ 8 ] = { 202.0*d2r, 200.0*d2r, 200.0*d2r, 202.0*d2r,
                          9.98*d2r, 9.98*d2r, 10.02*d2r, 10.02*d2r };
   double x = 201.0*d2r, y = 10.0*d2r, xout, yout;

   if( *status != 0 ) return;
   sf = astSkyFrame( "System=ICRS" );
   spike = astPolygon( sf, 4, 4, points, NULL, " " );
   astTran2( spike, 1, &x, &y, 1, &xout, &yout );
   if( astOK && xout == AST__BAD ) {
      stopit( "checkThinPolygon: the Polygon's inside is not the strip",
              status );
   }
   moc = mocOfRegion( (AstRegion *) spike, 10, -1, status );
   oracle = mocOfRegion( (AstRegion *) spike, 10, 10, status );
   if( astOK && astGetI( oracle, "MocLength" ) == 0 ) {
      stopit( "checkThinPolygon: the oracle finds no cell", status );
   }
   checkSameCells( moc, oracle, "checkThinPolygon: the default search "
                   "differs from the oracle", status );
   if( !astOK ) {
      astClearStatus;
      stopit( "checkThinPolygon: error making the Mocs", status );
   }
   moc = astAnnul( moc );
   oracle = astAnnul( oracle );
   spike = astAnnul( spike );
   sf = astAnnul( sf );
}

/* A Circle centred on RA 0, Dec 0: its boundary mesh may touch a facet
   seam of the projection chosen for the search. */
static void checkCircleOnSeam( int *status ) {
   AstMoc *moc, *oracle;
   AstCircle *circle;
   AstSkyFrame *sf;
   const double d2r = AST__DPI/180.0;
   double centre[ 2 ] = { 0.0, 0.0 }, radius = 10.0*d2r;

   if( *status != 0 ) return;
   sf = astSkyFrame( "System=ICRS" );
   circle = astCircle( sf, 1, centre, &radius, NULL, " " );
   moc = mocOfRegion( (AstRegion *) circle, 9, -1, status );
   oracle = mocOfRegion( (AstRegion *) circle, 9, 9, status );
   checkSameCells( moc, oracle, "checkCircleOnSeam: the default search "
                   "differs from the oracle", status );
   if( !astOK ) {
      astClearStatus;
      stopit( "checkCircleOnSeam: error making the Mocs", status );
   }
   moc = astAnnul( moc );
   oracle = astAnnul( oracle );
   circle = astAnnul( circle );
   sf = astAnnul( sf );
}

/* A negated Circle gives the cells of its complement, and keeps its
   Negated attribute. */
static void checkNegatedDefault( int *status ) {
   AstMoc *moc, *oracle;
   AstCircle *circle;
   AstSkyFrame *sf;
   const double d2r = AST__DPI/180.0;
   double centre[ 2 ] = { 250.0*d2r, -40.0*d2r }, radius = 10.0*d2r;

   if( *status != 0 ) return;
   sf = astSkyFrame( "System=ICRS" );
   circle = astCircle( sf, 1, centre, &radius, NULL, " " );
   astNegate( circle );
   moc = mocOfRegion( (AstRegion *) circle, 8, -1, status );
   oracle = mocOfRegion( (AstRegion *) circle, 8, 8, status );
   checkSameCells( moc, oracle, "checkNegatedDefault: the default search "
                   "differs from the oracle", status );
   if( astOK && !astGetI( circle, "Negated" ) ) {
      stopit( "checkNegatedDefault: the Region's Negated attribute was "
              "cleared", status );
   }
   if( !astOK ) {
      astClearStatus;
      stopit( "checkNegatedDefault: error making the Mocs", status );
   }
   moc = astAnnul( moc );
   oracle = astAnnul( oracle );
   circle = astAnnul( circle );
   sf = astAnnul( sf );
}

/* The search sets MeshSize on its own copy of the Region, never on the
   caller's. */
static void checkCallerMeshSize( int *status ) {
   AstMoc *moc, *oracle;
   AstCircle *circle;
   AstSkyFrame *sf;
   const double d2r = AST__DPI/180.0;
   double centre[ 2 ] = { 300.0*d2r, 60.0*d2r }, radius = 4.0*d2r;

   if( *status != 0 ) return;
   sf = astSkyFrame( "System=ICRS" );
   circle = astCircle( sf, 1, centre, &radius, NULL, "MeshSize=20" );
   moc = mocOfRegion( (AstRegion *) circle, 9, -1, status );
   oracle = mocOfRegion( (AstRegion *) circle, 9, 9, status );
   checkSameCells( moc, oracle, "checkCallerMeshSize: the default search "
                   "differs from the oracle", status );
   if( astOK && astGetI( circle, "MeshSize" ) != 20 ) {
      stopit( "checkCallerMeshSize: the caller's MeshSize was changed",
              status );
   }
   if( !astOK ) {
      astClearStatus;
      stopit( "checkCallerMeshSize: error making the Mocs", status );
   }
   moc = astAnnul( moc );
   oracle = astAnnul( oracle );
   circle = astAnnul( circle );
   sf = astAnnul( sf );
}

/* At MaxOrder 2 the default MinOrder is 0, so the search starts from the
   twelve base cells. */
static void checkLowOrderDefault( int *status ) {
   AstMoc *moc, *oracle;
   AstCircle *circle;
   AstSkyFrame *sf;
   const double d2r = AST__DPI/180.0;
   double centre[ 2 ] = { 80.0*d2r, 10.0*d2r }, radius = 40.0*d2r;

   if( *status != 0 ) return;
   sf = astSkyFrame( "System=ICRS" );
   circle = astCircle( sf, 1, centre, &radius, NULL, " " );
   moc = mocOfRegion( (AstRegion *) circle, 2, -1, status );
   oracle = mocOfRegion( (AstRegion *) circle, 2, 2, status );
   checkSameCells( moc, oracle, "checkLowOrderDefault: the default search "
                   "differs from the oracle", status );
   if( !astOK ) {
      astClearStatus;
      stopit( "checkLowOrderDefault: error making the Mocs", status );
   }
   moc = astAnnul( moc );
   oracle = astAnnul( oracle );
   circle = astAnnul( circle );
   sf = astAnnul( sf );
}

/* A NullRegion has no usable boundary mesh, so the search falls back to
   the nine-point classification and still gives an empty Moc without
   error. */
static void checkNullRegionMoc( int *status ) {
   AstMoc *moc;
   AstNullRegion *null;
   AstSkyFrame *sf;

   if( *status != 0 ) return;
   sf = astSkyFrame( "System=ICRS" );
   null = astNullRegion( sf, NULL, " " );
   moc = mocOfRegion( (AstRegion *) null, 6, -1, status );
   if( astOK && astGetI( moc, "MocLength" ) != 0 ) {
      stopit( "checkNullRegionMoc: a NullRegion gives a non-empty Moc",
              status );
   }
   if( !astOK ) {
      astClearStatus;
      stopit( "checkNullRegionMoc: error adding a NullRegion", status );
   }
   moc = astAnnul( moc );
   null = astAnnul( null );
   sf = astAnnul( sf );
}

/* The STC-S document of figure 1 of the ADASS 2010 paper on the Moc
   class, as in the corpus (adass2010-figure1.stcs): a union of Circles,
   an intersection with a hole and a notch, and a Box. At MaxOrder 12 the
   default search used to miss 51 of its 37009 cells. */
static const char *stcs_figure[] = {
   "Union ICRS GEOCENTER ( Circle 180 10 20  Circle 190 10 20",
   "Intersection ( Circle 120 -10 20  Difference ( Circle 130 -10 20",
   "Circle 125 -10 2 )  Not (Circle 118 -8 3) )  Box 165 -30 30 60 )",
   NULL };
static int stcs_line = 0;
static const char *stcsSource( void ) {
   return stcs_figure[ stcs_line ] ? stcs_figure[ stcs_line++ ] : NULL;
}

static AstRegion *readStcsFigure( int *status ) {
   AstStcsChan *ch;
   AstObject *obj;
   if( *status != 0 ) return NULL;
   stcs_line = 0;
   ch = astStcsChan( stcsSource, NULL,
                     "StcsArea=1,StcsCoords=0,StcsProps=0" );
   obj = astRead( ch );
   ch = astAnnul( ch );
   if( astOK && ( !obj || !astIsARegion( obj ) ) ) {
      stopit( "readStcsFigure: the STC-S document did not read as a Region",
              status );
   }
   return (AstRegion *) obj;
}

static void checkStcsFigure( int *status ) {
   AstMoc *moc, *oracle;
   AstRegion *figure;

   if( *status != 0 ) return;
   figure = readStcsFigure( status );
   moc = mocOfRegion( figure, 10, -1, status );
   oracle = mocOfRegion( figure, 10, 10, status );
   if( astOK && astGetI( oracle, "MocLength" ) < 1000 ) {
      stopit( "checkStcsFigure: the Moc is too small to be a test", status );
   }
   checkSameCells( moc, oracle, "checkStcsFigure: the default search "
                   "differs from the oracle at MaxOrder 10", status );
   if( !astOK ) {
      astClearStatus;
      stopit( "checkStcsFigure: error making the Mocs", status );
   }
   moc = astAnnul( moc );
   oracle = astAnnul( oracle );
   figure = astAnnul( figure );
}
```

- [ ] **Step 3: Run the tests to verify they fail**

`stopit` reports only the first failure of a run, so watch the checks fail one at a time: move the check under test to the front of the new calls in `main`, run, and move it back, restoring the order given in Step 2 before committing.

Run: `cmake --build build-dev -j8 2>&1 | tail -3 && env LD_PRELOAD=$PRE ctest --test-dir build-dev -R '^testmoc_c$' --output-on-failure | tail -6`
Expected, in turn: `checkLargeRegionMinOrder` FAILS with a few cells differing between starting orders; `checkSmallCircleDefault` FAILS with `the default search gives an empty Moc` (if it passes, move the centre one degree east, rerun, and record the ruling); `checkHoleAndIsland` FAILS with `the hole is filled in` or a difference from the oracle; `checkThinPolygon` FAILS with a difference from the oracle; `checkStcsFigure` FAILS with a difference from the oracle at MaxOrder 10. `checkCircleOnSeam`, `checkNegatedDefault`, `checkCallerMeshSize`, `checkLowOrderDefault` and `checkNullRegionMoc` pin behaviour that already holds (a probe on 2026-12-05 confirmed a NullRegion gives an empty Moc without error and that the Negated attribute is preserved) and are expected to PASS now; record in the ledger which checks were seen failing.

- [ ] **Step 4: Add the constants, the `CellList` fields and the prototypes**

Beside `MAXBOX` at `src/moc.c:316` add `MESHMAX` (2097152) with a comment saying it bounds the number of boundary mesh points so the mesh and its cell keys stay within a fixed memory, and `KEYBIAS`. Extend `CellList` and add prototypes for `MeshLength`, `BoundaryMesh`, `BoundaryKeys` and `InBoundary` in the alphabetical prototype block at `src/moc.c:555-606`.

- [ ] **Step 5: Implement `MeshLength` and `BoundaryMesh`**

`BoundaryMesh( region, maxorder, spacing, status )` in this task: take `astRegMesh( region )`, measure `L = MeshLength( mesh )`; if `L` is `AST__BAD` return NULL. Set `M = clamp( ceil( L ), 200, MESHMAX )` with `astSetMeshSize( region, M )` (which clears the cached mesh and, for a CmpRegion or Stc, propagates to the components), take the mesh again, return it with `*spacing = L / M`, or NULL if the new mesh has a bad point or no points. Run the body with reporting off (`astReporting( 0 )` as in the projection loop of `AddRegion`) and clear any error before returning NULL, so a Region with no usable mesh falls back to today's search. Task 3 replaces the measurement of `L` with the leaf walk; keep `maxorder` in the signature now even though this version does not use it.

- [ ] **Step 6: Implement `BoundaryKeys` and `InBoundary`**

For each mesh point (x, y) in grid coordinates at MaxOrder, its cell is (nint(x), nint(y)); the parent of (gx, gy) at the order below is (floor((gx + 1)/2), floor((gy + 1)/2)) (the inverse of `AppendChildren`, which gives children (2ix - 1 + a, 2iy - 1 + b)). For every order o from `minorder` to `maxorder - 1`, collect the ancestor keys, `qsort` with `Comp_int64`, remove duplicates, store in `bkey[ o ]`/`nbkey[ o ]`, and set `brad[ o ] = max( 1, ceil( spacing / 2^(maxorder - o) ) )`. Set `clist->boundary = 1`. `InBoundary` tests the (2 brad + 1)² neighbours with `bsearch`; the dilated set is never materialised.

- [ ] **Step 7: Add the Region path to `PutCell`**

When `regtype == 0 && clist->boundary && order < clist->maxorder`: a cell for which `InBoundary` is true is subdivided into its four children (as the existing mixed-cell code does) with no corner knowledge, so the recursive call receives `inorout == NULL`; every other cell has one test point, its centre, mapped through `map[ order ]` and tested with the Region, and is added whole when inside or dropped when outside. At `order == clist->maxorder` every cell's centre is tested (`npoint == 1`, as today) and `inorout` is ignored on this path because it is always NULL. The nine-point code and the `iolist` corner inheritance stay for `regtype == 1`. Rewrite the Description and the Notes of the `PutCell` prologue to describe the two paths; the present Notes paragraph about passing corner information down is replaced by a statement that the Region path passes none.

- [ ] **Step 8: Wire the sets into `AddRegion`**

After the `RegionBeyondBox` block and the `clist` initialisation (`src/moc.c:2886-2900`), when `minorder < maxorder`: `mesh = BoundaryMesh( mapped_min, maxorder, &spacing, status )`; if non-NULL, `BoundaryKeys( &clist, mesh, minorder, spacing, status )` and annul the mesh. Free `clist.bkey[ i ]` in the existing cleanup loop. Add `AstPointSet *mesh` and `double spacing` to the local variables, in the file's alphabetical-by-type style.

- [ ] **Step 9: Run the tests to verify they pass**

Run: `cmake --build build-dev -j8 2>&1 | tail -3 && env LD_PRELOAD=$PRE ctest --test-dir build-dev -R '^testmoc_c$' --output-on-failure | tail -4`
Expected: `100% tests passed`, in under 60 s. If `checkStcsFigure` alone takes more than 30 s here, lower both of its orders to 9 and record the ruling.

- [ ] **Step 10: Extend the history entry, check warnings, commit**

Add to the `5-DEC-2026 (TIMJ):` entry a sentence that the default search now samples the boundary of the Region with its mesh, subdivides only the cells the boundary passes through and decides every other cell by one centre test, so every cell whose centre is inside the Region is found whatever MinOrder is.

Run: `cmake --build build-warn -j8 2>&1 | rg -c 'src/moc\.c:.*warning:'`
Expected: no more than the baseline.

```bash
git add src/moc.c ast_tester/testmoc.c
git commit -m "moc: descend only through the cells the Region's boundary passes through"
```

---

### Task 3: Sample each component of a compound Region densely enough

**Files:**
- Modify: `src/moc.c` (`BoundaryMesh` from Task 2; new `MeshScale`; prototypes; includes), prologue history
- Test: `ast_tester/testmoc.c`

**Interfaces:**
- Consumes: `BoundaryMesh`, `MeshLength` from Task 2; `astDecompose` (components of a CmpRegion, their negation flags in `invert1`/`invert2`), `astGetStcRegion`, `astRegMapping` (protected, declared in `region.h`), `astIsACmpRegion`, `astIsAStc`, `astIsAMoc`, `astIsAPointList`. Add `#include "stc.h"` and `#include "pointlist.h"` to `moc.c` if not already reachable.
- Produces: `static int MeshScale( AstRegion *region, AstMapping *map, int maxorder, double *length, double *spacing, int *status )`: walks the Region tree below `region`; on return `*length` is the largest boundary length of any leaf in grid units at MaxOrder and `*spacing` the largest mesh spacing of any Moc leaf (zero if none); returns zero if any leaf mesh has a bad point or an error occurs.

- [ ] **Step 1: Add the failing checks**

Place after `checkStcsFigure` and call from `main` after `checkStcsFigure( status );`.

```c
/* A Box of 6 degrees clipped by a Circle of radius 20 degrees keeps only a
   6 degree arc of the Circle's 123 degree boundary. The Circle must still
   be sampled at one point per cell along that arc, which needs its mesh
   size to follow its own length, not the length of the kept boundary. */
static void checkCompoundKeepsSmallPiece( int *status ) {
   AstMoc *moc, *oracle;
   AstBox *box;
   AstCircle *circle;
   AstCmpRegion *piece;
   AstSkyFrame *sf;
   const double d2r = AST__DPI/180.0;
   double c1[ 2 ] = { 180.0*d2r, 0.0 }, radius = 20.0*d2r;
   double c2[ 2 ] = { 199.0*d2r, 0.0 }, corner[ 2 ] = { 202.0*d2r, 3.0*d2r };

   if( *status != 0 ) return;
   sf = astSkyFrame( "System=ICRS" );
   circle = astCircle( sf, 1, c1, &radius, NULL, " " );
   box = astBox( sf, 0, c2, corner, NULL, " " );
   piece = astCmpRegion( circle, box, AST__AND, " " );
   moc = mocOfRegion( (AstRegion *) piece, 10, -1, status );
   oracle = mocOfRegion( (AstRegion *) piece, 10, 10, status );
   checkSameCells( moc, oracle, "checkCompoundKeepsSmallPiece: the default "
                   "search differs from the oracle", status );
   if( !astOK ) {
      astClearStatus;
      stopit( "checkCompoundKeepsSmallPiece: error making the Mocs", status );
   }
   moc = astAnnul( moc );
   oracle = astAnnul( oracle );
   piece = astAnnul( piece );
   box = astAnnul( box );
   circle = astAnnul( circle );
   sf = astAnnul( sf );
}

/* A Moc used as a component of a CmpRegion has a mesh of its boundary cell
   corners at its own order, eight cells apart at MaxOrder 10 for a Moc of
   order 7, whatever MeshSize says. */
static void checkCompoundWithMoc( int *status ) {
   AstMoc *moc, *oracle, *part;
   AstCircle *c7, *c10;
   AstCmpRegion *shape;
   AstSkyFrame *sf;
   const double d2r = AST__DPI/180.0;
   double c1[ 2 ] = { 50.0*d2r, 40.0*d2r }, r1 = 3.0*d2r;
   double c2[ 2 ] = { 54.0*d2r, 40.0*d2r }, r2 = 2.0*d2r;

   if( *status != 0 ) return;
   sf = astSkyFrame( "System=ICRS" );
   c7 = astCircle( sf, 1, c1, &r1, NULL, " " );
   part = mocOfRegion( (AstRegion *) c7, 7, 7, status );
   c10 = astCircle( sf, 1, c2, &r2, NULL, " " );
   shape = astCmpRegion( part, c10, AST__OR, " " );
   moc = mocOfRegion( (AstRegion *) shape, 10, -1, status );
   oracle = mocOfRegion( (AstRegion *) shape, 10, 10, status );
   checkSameCells( moc, oracle, "checkCompoundWithMoc: the default search "
                   "differs from the oracle", status );
   if( !astOK ) {
      astClearStatus;
      stopit( "checkCompoundWithMoc: error making the Mocs", status );
   }
   moc = astAnnul( moc );
   oracle = astAnnul( oracle );
   shape = astAnnul( shape );
   c10 = astAnnul( c10 );
   part = astAnnul( part );
   c7 = astAnnul( c7 );
   sf = astAnnul( sf );
}

/* The same clipped Circle wrapped in an Stc: the walk down the Region tree
   must look through the Stc to find the Circle. */
static void checkStcCompound( int *status ) {
   AstMoc *moc, *oracle;
   AstBox *box;
   AstCircle *circle;
   AstCmpRegion *piece;
   AstSkyFrame *sf;
   AstStcResourceProfile *stc;
   const double d2r = AST__DPI/180.0;
   double c1[ 2 ] = { 180.0*d2r, 0.0 }, radius = 20.0*d2r;
   double c2[ 2 ] = { 199.0*d2r, 0.0 }, corner[ 2 ] = { 202.0*d2r, 3.0*d2r };

   if( *status != 0 ) return;
   sf = astSkyFrame( "System=ICRS" );
   circle = astCircle( sf, 1, c1, &radius, NULL, " " );
   box = astBox( sf, 0, c2, corner, NULL, " " );
   piece = astCmpRegion( circle, box, AST__AND, " " );
   stc = astStcResourceProfile( piece, 0, NULL, " " );
   moc = mocOfRegion( (AstRegion *) stc, 10, -1, status );
   oracle = mocOfRegion( (AstRegion *) stc, 10, 10, status );
   checkSameCells( moc, oracle, "checkStcCompound: the default search "
                   "differs from the oracle", status );
   if( !astOK ) {
      astClearStatus;
      stopit( "checkStcCompound: error making the Mocs", status );
   }
   moc = astAnnul( moc );
   oracle = astAnnul( oracle );
   stc = astAnnul( stc );
   piece = astAnnul( piece );
   box = astAnnul( box );
   circle = astAnnul( circle );
   sf = astAnnul( sf );
}
```

- [ ] **Step 2: Run the tests to verify they fail**

Run: `cmake --build build-dev -j8 2>&1 | tail -3 && env LD_PRELOAD=$PRE ctest --test-dir build-dev -R '^testmoc_c$' --output-on-failure | tail -8`
Expected: FAIL with `checkCompoundKeepsSmallPiece: the Mocs differ in N normalised cells` (the kept arc is sampled about six cells apart under Task 2's density). After it, `checkCompoundWithMoc` fails the same way (the Moc leaf's spacing of eight cells is not accounted for), and `checkStcCompound` fails like the first.

- [ ] **Step 3: Implement `MeshScale` and use it in `BoundaryMesh`**

`MeshScale` recurses: a CmpRegion's two components come from `astDecompose` (annul them after); an Stc's Region from `astGetStcRegion`; a Moc leaf contributes `2^(maxorder - astGetMaxOrder( leaf ))` to `*spacing` and nothing to `*length`; a PointList leaf contributes nothing; any other leaf's length is `MeshLength` of `astRegMesh( leaf )`, transformed through `map` when `map` is not NULL, taking the maximum into `*length`. A bad point or error returns zero.

Frames: `astRegMesh` returns a mesh in the Region's current Frame. The top-level Region is `mapped_min`, whose current Frame is the grid, so its own mesh needs no transform and the top-level call passes `map` as NULL. The components of a CmpRegion (and the Region inside an Stc) are stored in that Region's base Frame, which for `mapped_min` is the sky, so when recursing into children pass `astRegMapping( mapped_min )` (base to current) as `map`, the same Mapping at every depth. A nested CmpRegion or Stc that has itself been mapped (its own `astRegMapping` does not simplify to a UnitMap) stores its children in a different Frame; return zero for it so the search falls back.

In `BoundaryMesh`, replace the measurement of `L` with `MeshScale( region, NULL, maxorder, &L, &mocspacing, status )`, where `MeshScale` obtains `astRegMapping( region )` for its children when `region` is a CmpRegion or Stc; on failure return NULL as before. After setting MeshSize to `M = clamp( ceil( L ), 200, MESHMAX )` and taking the mesh, return `*spacing = max( L / M, mocspacing )`. A Region tree with no leaf length at all (only Moc or PointList leaves) keeps `M` at the clamp's lower bound and relies on `mocspacing`.

- [ ] **Step 4: Run the tests to verify they pass**

Run: `cmake --build build-dev -j8 2>&1 | tail -3 && env LD_PRELOAD=$PRE ctest --test-dir build-dev -R '^testmoc_c$' --output-on-failure | tail -4`
Expected: `100% tests passed`.

- [ ] **Step 5: Extend the history entry, check warnings, commit**

Add to the `5-DEC-2026 (TIMJ):` entry that the mesh size is chosen from the longest component boundary of a compound Region, so a component of which only a small piece is kept is still sampled at one point per cell, and that a Moc component's own cell size sets the search's margin.

Run: `cmake --build build-warn -j8 2>&1 | rg -c 'src/moc\.c:.*warning:'`
Expected: no more than the baseline.

```bash
git add src/moc.c ast_tester/testmoc.c
git commit -m "moc: sample each component of a compound Region densely enough"
```

---

### Task 4: Documentation, the MaxOrder 12 pin, news fragments and timing

**Files:**
- Modify: `src/moc.c:2496-2522` (`astAddRegion` prologue Description), `src/moc.c:10437-10470` (MinOrder attribute Description), prologue history
- Create: `newsfragments/+moc-boundary.performance`, `newsfragments/+moc-boundary.behaviour`
- Test: `ast_tester/testmoc.c` (`checkStcsFigure`)

**Interfaces:**
- Consumes: `checkStcsFigure`, `readStcsFigure`, `mocOfRegion` from Task 2.
- Produces: nothing used later.

- [ ] **Step 1: Measure the exact cell count of the figure at MaxOrder 12**

Build the Release tree and run the oracle once with a throwaway driver (not committed) that reads the same STC-S text, builds `astMoc( "MaxOrder=12,MinOrder=12" )`, adds the Region and prints `MocLength`; then the same with MinOrder unset, timing both with `clock_gettime`. Link as the probe recipe in the project memory does: `-I build-rel -L build-rel -Wl,-rpath,$PWD/build-rel -Wl,--disable-new-dtags -Wl,--no-as-needed -last -last_err -last_grf3d -last_grf_5.6 -last_grf_3.2 -last_grf_2.0 -last_pal -last_cminpack -lm`, run with `env LD_PRELOAD=$PWD/build-rel/libast_pal.so.9:$PWD/build-rel/libast_cminpack.so.9`.

Run: `cmake --build build-rel -j8 2>&1 | tail -1` then the driver.
Expected: the two MocLength values are equal; record both times and the count in the ledger. The oracle may take a minute or two.

- [ ] **Step 2: Pin the count in `checkStcsFigure`**

Add to `checkStcsFigure`, after the MaxOrder 10 comparison: a Moc of the figure at MaxOrder 12 with MinOrder unset whose `MocLength` must equal the measured count, with a comment giving the date of the measurement and that the oracle gave the same value. Rebuild and run `testmoc_c`.

Run: `cmake --build build-dev -j8 2>&1 | tail -3 && env LD_PRELOAD=$PRE ctest --test-dir build-dev -R '^testmoc_c$' --output-on-failure | tail -4`
Expected: `100% tests passed`.

- [ ] **Step 3: Update the `astAddRegion` prologue**

Replace the two paragraphs at `src/moc.c:2496-2515` that describe the nine-point test and warn that islands and holes smaller than a cell at MinOrder may be missed. The new text: the cells are those whose centres are inside the Region; the search starts from a grid at order MinOrder over the bounding box, subdivides only the cells that the boundary of the Region passes through, found from a mesh of points along the boundary, and decides every other cell from its centre, so no island or hole is missed whatever MinOrder is; MinOrder affects only the time taken. Keep the following paragraph about the lowered starting order and MAXBOX. Add that a MinOrder at or above MaxOrder tests every cell of the bounding box at its centre, which is slow and not needed for completeness.

- [ ] **Step 4: Update the MinOrder attribute documentation**

Rewrite the Description at `src/moc.c:10437-10470`: the attribute gives the order of the initial grid used by `astAddRegion` and `astAddPixelMask`; for `astAddRegion` it no longer affects which cells are found, only the time taken; for `astAddPixelMask` the existing text about holes and islands smaller than a cell at MinOrder still holds, so keep it but scope it to pixel masks. Keep the default, the MAXBOX paragraph and the MinRes paragraph. Change the sentence "To ensure no pixels are missed, set MinOrder equal to MaxOrder, or slightly higher" to apply to pixel masks only.

- [ ] **Step 5: Write the news fragments**

`newsfragments/+moc-boundary.performance`: astAddRegion now finds the cells of a Region by sampling its boundary and subdividing only the cells the boundary passes through, so a Region at a high MaxOrder is converted in a time proportional to the length of its boundary rather than its area; give the measured times for the figure from Step 1 (default search before and after, and the exhaustive search before).

`newsfragments/+moc-boundary.behaviour`: astAddRegion now finds exactly the cells whose centres are inside the Region whatever MinOrder is, so compared with earlier releases a Moc may gain cells that the old search missed (islands and holes smaller than a cell at MinOrder, and features thinner than a cell at MaxOrder) and may lose a few cells that it accepted from their corners without testing their centres; MinOrder now affects only the time taken by astAddRegion.

- [ ] **Step 6: Complete the history entry and check the documentation builds**

Finish the `5-DEC-2026 (TIMJ):` entry with the documentation changes. Confirm the prologue is well formed by regenerating the header: `cmake --build build-dev -j8 2>&1 | rg -i 'error|warning' | head`.
Expected: no output.

- [ ] **Step 7: Run the whole test suite, check warnings, commit**

Run: `env LD_PRELOAD=$PRE ctest --test-dir build-dev -j8 2>&1 | tail -4`
Expected: all tests pass except the known `ast_test` artefact of the ctest-wide preload, which must pass when rerun bare: `ctest --test-dir build-dev -R '^ast_test$' | tail -2`.

Run: `cmake --build build-warn -j8 2>&1 | rg -c 'src/moc\.c:.*warning:'`
Expected: no more than the baseline.

```bash
git add src/moc.c ast_tester/testmoc.c newsfragments/+moc-boundary.performance newsfragments/+moc-boundary.behaviour
git commit -m "moc: document the boundary search and add the news fragments"
```
