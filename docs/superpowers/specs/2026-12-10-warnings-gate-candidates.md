# Candidate warning flags for the next gate

This note records what the next round of warning flags would cost.
It was measured on this branch at commit f019134e, before its final head, so the counts are indicative.
The survey added fourteen candidate flags to the `AST_ENABLE_WARNINGS` profile in a Release build with `-DAST_C_STANDARD=11` and the Fortran tests, once with gcc 14 and once with clang 22.
The flags were `-Wshadow -Wcast-qual -Wvla -Wdouble-promotion -Wnull-dereference -Wimplicit-fallthrough -Wundef -Wwrite-strings -Wconversion -Wfloat-equal -Wswitch-enum -Wduplicated-cond -Wlogical-op -Wredundant-decls`, and clang was given the twelve it supports, because `-Wduplicated-cond` and `-Wlogical-op` are gcc-only flags that were omitted from the clang build rather than observed to be rejected.
Counts are distinct file, line and message triples, so a warning repeated by several translation units or macro expansions is counted once, and they include the test programs and the vendored `wcslib/` sources.

## gcc 14

Distinct warnings in all: 6152.
Each gcc warning is attributed to the flag it names, which is why `-Wsign-conversion`, `-Wfloat-conversion` and `-Wdiscarded-qualifiers` appear although only `-Wconversion` and `-Wwrite-strings` were requested.
`-Wvla` and `-Wimplicit-fallthrough` produced nothing, and `-Wwrite-strings` appears only as `-Wdiscarded-qualifiers`.

| Flag | Distinct | Three files with most | Dominant pattern |
| --- | ---: | --- | --- |
| `-Wfloat-equal` | 3222 | ast_tester/testregions.c (638), src/fitschan.c (451), src/mapping.c (181) | Mostly `== AST__BAD` and `!= AST__BAD` tests (1899 of 3222 gcc sites, about 59%), which are the deliberate sentinel idiom, plus exact comparisons against `0.0` and test-suite equality checks. |
| `-Wsign-conversion` | 1043 | src/fitschan.c (112), src/moc.c (68), src/unit.c (56) | `int` counts and indices passed to `size_t` parameters such as `astMalloc( nin*sizeof(*b) )`, or stored into unsigned variables. |
| `-Wconversion` | 659 | src/fkeymap.c (84), src/mapping.c (61), src/fitschan.c (34) | `size_t` results from `strlen` stored in `int`, and the `astERROR_INVOKE` macro expansion, so many sites are one macro line. |
| `-Wfloat-conversion` | 354 | src/mapping.c (107), src/plot.c (77), wcslib/proj.c (67) | `double` expressions stored in `float` variables, and `astMAX`/`astMIN` macro expansions mixing the two; wcslib projection code is a large share. |
| `-Wcast-qual` | 349 | src/plot.c (32), src/unit.c (27), src/fitschan.c (26) | Casts that drop `const`, such as `astFree( (void *) cval )` and `(const double **)` conversions at the AST allocation and map-table interfaces. |
| `-Wdouble-promotion` | 274 | src/mapping.c (72), src/plot.c (51), wcslib/proj.c (35) | `float` operands promoted implicitly to `double` in arithmetic and comparisons such as `l == 0.0`. |
| `-Wdiscarded-qualifiers` | 110 | src/plot.c (36), src/fitschan.c (20), src/dssmap.c (18) | String literals and `const char *` values passed to non-const `char *` parameters (this is where gcc reports what `-Wwrite-strings` would flag). |
| `-Wnull-dereference` | 72 | src/plot.c (18), src/fitschan.c (14), src/polymap.c (6) | Pointers set from a possibly NULL object (`this->data`) or assigned `NULL` and then used on a path gcc cannot prove unreachable after an AST error. |
| `-Wswitch-enum` | 21 | src/yaml_backend.h (18), src/unit.c (3) | `switch` statements over an enum with a `default:` branch that omit some enumerators. |
| `-Wshadow` | 19 | ast_tester/testfitschan.c (11), src/unitnormmap.c (2), ast_tester/testchebymap.c (2) | Local declarations that hide an outer variable of the same name, mostly in the test suite. |
| `-Wundef` | 14 | src/ftable.c (4), src/fplot.c (2), src/fobject.c (2) | `#if NAME` on a macro that is not always defined, such as `NO_CHAR_FUNCTION` and `_dec_unix` in generated headers. |
| `-Wredundant-decls` | 12 | src/object.c (3), src/table.c (2), ast_tester/gen_simplify_fixtures.c (2) | Prototypes repeated in the same scope, such as a static forward declaration or an `extern` already visible from a header. |
| `-Wduplicated-cond` | 2 | src/yamlchan.c (1), src/timemap.c (1) | `else if` chains testing the same condition twice: the AZP branch of the YamlChan ASDF writer tested `type == AST__SZP` a second time, so the second branch was unreachable; fixed on this branch in `YamlChan: write and read the AZP projection as zenithal_perspective`. |
| `-Wlogical-op` | 1 | src/plot.c (1) | In the Plot vector-component check, `*dx != AST__BAD && *dx != AST__BAD` tested `*dx` twice where `*dy` was meant; fixed on this branch in `Plot: test both vector components for AST__BAD`. |

## clang 22

Distinct warnings in all: 6229.
Clang splits `-Wconversion` into `-Wsign-conversion`, `-Wshorten-64-to-32`, `-Wimplicit-float-conversion`, `-Wimplicit-int-float-conversion`, `-Wimplicit-int-conversion` and `-Wfloat-conversion`, and names the discarded-qualifier warning `-Wincompatible-pointer-types-discards-qualifiers`.
`-Wvla`, `-Wimplicit-fallthrough`, `-Wnull-dereference`, `-Wredundant-decls` and `-Wwrite-strings` produced nothing under clang.

| Flag | Distinct | Three files with most | Dominant pattern |
| --- | ---: | --- | --- |
| `-Wfloat-equal` | 2858 | ast_tester/testregions.c (567), src/fitschan.c (402), src/plot.c (157) | Mostly `== AST__BAD` and `!= AST__BAD` tests (1841 of 2858 clang sites, about 64%), which are the deliberate sentinel idiom, plus exact comparisons against `0.0` and test-suite equality checks. |
| `-Wsign-conversion` | 1176 | src/yamlchan.c (114), src/fitschan.c (109), src/moc.c (85) | `int` counts and indices passed to `size_t` parameters such as `astMalloc( nin*sizeof(*b) )`, or stored into unsigned variables. |
| `-Wshorten-64-to-32` | 745 | src/fkeymap.c (84), src/mapping.c (62), src/fitschan.c (42) | 64-bit `size_t`, `AstDim` and `ptrdiff_t` values stored in `int`, such as `n = strlen( s )` and `astGetNpoint( out )`; this is clang's share of what gcc reports as `-Wconversion`. |
| `-Wcast-qual` | 556 | src/mapping.c (90), src/fmapping.c (48), src/keymap.c (36) | Casts that drop `const`, such as `astFree( (void *) cval )` and `(const double **)` conversions at the AST allocation and map-table interfaces. |
| `-Wdouble-promotion` | 309 | src/plot.c (84), wcslib/proj.c (44), src/grf_pgplot.c (25) | `float` operands promoted implicitly to `double` in arithmetic and comparisons such as `l == 0.0`. |
| `-Wimplicit-float-conversion` | 213 | wcslib/proj.c (66), src/plot.c (65), src/plot3d.c (24) | `double` values narrowed to `float` in assignments and returns, concentrated in wcslib projections and plotting. |
| `-Wincompatible-pointer-types-discards-qualifiers` | 110 | src/plot.c (36), src/fitschan.c (20), src/dssmap.c (18) | The same sites as gcc's `-Wdiscarded-qualifiers`: string literals passed as `char *`. |
| `-Wimplicit-int-float-conversion` | 97 | src/polygon.c (33), src/moc.c (28), src/mapping.c (15) | Integer operands mixed with `double` or `float` where the integer may not be exactly representable, such as `dim[ 0 ] * grad[ i1 ]`. |
| `-Wfloat-conversion` | 69 | src/mapping.c (22), src/plot.c (16), src/prism.c (5) | `double` expressions stored in `float` variables, and `astMAX`/`astMIN` macro expansions mixing the two; the sites are concentrated in `src/mapping.c`, `src/plot.c` and `src/prism.c`. |
| `-Wimplicit-int-conversion` | 59 | src/mapping.c (8), src/object.c (6), src/memory.c (6) | Wider integers stored in narrower ones, including the `MAKE_SPREAD_NEAREST` macro instantiations in `src/mapping.c`. |
| `-Wshadow` | 18 | ast_tester/testfitschan.c (11), src/unitnormmap.c (2), star_compat/messgen.c (1) | Local declarations that hide an outer variable of the same name, mostly in the test suite. |
| `-Wundef` | 14 | src/ftable.c (4), src/fplot.c (2), src/fobject.c (2) | `#if NAME` on a macro that is not always defined, such as `NO_CHAR_FUNCTION` and `_dec_unix` in generated headers. |
| `-Wswitch-enum` | 5 | src/yaml_backend.h (4), src/unit.c (1) | `switch` statements over an enum with a `default:` branch that omit some enumerators. |

The flags themselves are input to the next design and none has been enabled; the two defects the survey exposed were fixed on this branch.
