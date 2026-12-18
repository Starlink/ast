# The YAML corpus

Each row is an ASDF document that a YamlChan reads, or one that it refuses, held to the expectation file beside it.
The C library's tree, `ast_tester/fixtures/yaml/`, is the source of the files: the documents are written by hand, the C library writes the expectations, and the Rust port of AST, at `crates/starlink-ast/tests/fixtures/yaml/`, copies them byte for byte.
Two programs check them: `ast_tester/check_yaml_corpus.c`, one `yaml_corpus_<name>` ctest for each row, checks the C library, and the YamlChan corpus test of the Rust port checks the port.
Only reading is covered: the corpus holds no expectation for what a YamlChan writes.

## Layout

`corpus.txt` has one row per document, its fields separated by white space, with `#` starting a comment that runs to the end of the line:

```text
<name> kind=object|rejected [preservename=0|1]
```

- `kind`: what the row is, which decides where its files are and what is checked (below).
- `preservename`: the PreserveName attribute of the YamlChan that reads the document; 0 when the row does not give it.

Names are unique across the two kinds.

The files of an `object` row, in this directory:

- `<name>.asdf`: the document, read once through a YamlChan with the row's PreserveName.
- `<name>.native`: the Object the read gives, as a default Channel writes it.

The files of a `rejected` row, in `rejected/`:

- `<name>.asdf`: the document, read once through a YamlChan with the row's PreserveName.
- `<name>.error`: the C name of the error code the read fails with (such as `AST__BYAML`) on its first line, and the message on its second.
  A read that gives no Object and no error is recorded instead as the single line `NULL`; no row does so at present.

The document is given to the YamlChan one line at a time, each line being the text up to a newline, without the newline.
A carriage return before a newline is kept, as a source function that removes only the newline would keep it, so `crlf.asdf` reaches the reader with its carriage returns.

The dumps use the extension `.native`, not `.ast`, because every `.ast` file in the fixture tree is taken for a transform fixture by the transform oracle's coverage test.

## Comparison

An object document reads as its expectations when its read gives an Object whose dump is the `.native` file, and the YamlEncoding attribute of the YamlChan is set after the read and is `ASDF`.

A rejected document reads as its expectations when its read fails with the error in its `.error` file.
The C checker takes the message of an `.error` file to be the first one the error reporting receives after the context message that names the calling routine.
For a failure inside the YAML parser (`AST__LYAML`) that message is the prefix line `astRead(YamlChan): libyaml parse error:`, so the parser's own text, which depends on the YAML library, is not recorded.
The checker is built only with libyaml, so that the prefix names the same library in every capture.

The dumps are compared by the rule of the STC-S corpus (`fixtures/stcs/README.md`): every numeric token by AST's own `astEQUAL` tolerance, as `compare_dumps.c` implements it, and every other token, and the white space between tokens, exactly, trailing spaces and the final newline included, each line being split on single spaces.
The files were captured on macOS aarch64.
The error files are compared exactly.

## Notes on documents

- `fitswcs_imaging`, `imaging_wcs`, `quantity`, `rotate_seq3d_cartesian`, `time_equinox`, `transforms_1d` and `transforms_2d` are the documents of the `testyamlchan` program (`ast_tester/fixtures/programs/testyamlchan/`), copied byte for byte.
  `zenithal-perspective-fixture` is its `zenithal_perspective.asdf`, and `corrupt-rotate3d-no-phi`, `corrupt-time-as-number` and `corrupt-wcs-step-not-object` are its three `corrupt_*.asdf` documents, each copied byte for byte under a name in the style of the other rows.
- `corrupt-wcs-step-not-object` fails in the KeyMap holding the steps, not in `yamlchan.c`, so its error is the KeyMap's (`AST__MPGER`).
- Every other document is written by hand as the smallest WCS that reaches its subject: two steps, the first holding a pixel frame and the transform, the second holding the output frame and no transform.
  Their tags carry version numbers that the class tests of `yamlchan.c` accept.
- The sky projection rows give the projection with `direction: pix2sky` and an ICRS `celestial_frame` as the output; each projection parameter the reader takes is given a value other than its default.
- `rotate-sequence-3d-spherical` and `rotate-sequence-3d-cartesian` give the two values of `rotation_type` the reader accepts.
  `rotate3d` gives `direction: native2celestial`, which the reader builds through a FitsChan, and `rotate3d-zxz` gives an Euler axis order, which it builds from the angles directly.
- `polynomial-ndarray-twelve-rows` is a polynomial of two inputs and degree 11 whose coefficients are an ndarray of twelve rows, each coefficient 100*(r+1) + c + 1 for row r and column c, so the dump shows where each came from: the coefficient for x to the power r and y to the power c must hold that value.
  The rows were read in alphabetical order of their keys, with rows 10 and 11 before row 2, before the reader copied them in the order of their indices.
- `value-ndarray` and `value-sequence` give the matrix and translation of an affine transform as ndarrays and as sequences: the matrix as a sequence of sequences, the translation as a flat sequence.
- `value-nan-inf` gives the offsets of ten shifts in each YAML 1.1 spelling of NaN and of infinity, which read as bad values and infinities, and `value-exponent` gives offsets with exponents as the Python asdf package writes them (`1.0e+20`), and with exponents but no decimal point (`1e+20`, `2E-3`), which read as floating point values.
  YAML 1.1, and so PyYAML, takes a number with an exponent but no decimal point to be a string; reading it as a floating point value is AST's extension, as YAML 1.2's core schema does.
- `value-quoted-special` names its frames with quoted YAML spellings of NaN and of infinity (`'.nan'`, `"-.Inf"`), which are strings and become the Domains `.NAN` and `-.INF`, and gives the offsets of two shifts as quoted numbers (`'2.5'`, `"-3"`), which read as numbers, although YAML and the Python asdf package take them to be strings.
- `value-hex-number` gives the offsets of four shifts as hexadecimal numbers: with a fraction (`0x1.8p0`, `0x1.8`), which read as floating point values, and without (`0x10`, `0x1e`), which read as integers although `e` is one of their digits.
  YAML 1.1 has no hexadecimal floating point numbers; reading them is AST's own.
- `name-id` and `name-ident` are the same document, read with PreserveName 0 and 1: the name of the WCS becomes the ID or the Ident of the FrameSet.
  The name of the ShiftMap becomes its ID or its Ident in the same way, but only the Ident appears in the dump: an ID is not kept when an Object is copied, and the ShiftMap is copied on its way into the FrameSet.
- `binary-trailer` is `shift.asdf` followed, after its `...` line, by bytes that are not UTF-8 (and no null character), standing for the binary blocks of an ASDF file; the read stops at the end of the WCS and never reaches them.
  `crlf` is `shift.asdf` with CRLF line endings, and `bom` is `shift.asdf` with a UTF-8 byte-order mark before its first line; all four give the same dump.
- `nested-wcs` holds a complete WCS below a top-level `roman` key, as a Roman file does; the reader looks for the WCS only among the entries of the top-level mapping, so it finds none.
- `corrupt-step-null-transform` gives a null transform on the middle one of three steps, and `corrupt-first-step-null-transform` on the first of two; a step that is not the last needs a transform, and both are refused as a step with no transform is.
  `single-step` is a wcs whose only step has a null transform: that step is the last, which needs no transform, and it reads as a FrameSet of one Frame.
- `frame-altaz` and `frame-earth-location` give the observatory's position in metres and in kilometres, and give the same observer position.
- `frame-barycentricmeanecliptic` gives its reference frame with the tag astropy writes, `barycentricmeanecliptic`, and `frame-ecliptic` with the tag `ecliptic-1.0.0`; both read as the same ECLIPTIC SkyFrame.
- The `corrupt-*` rows from `corrupt-compose-no-forward` to `corrupt-ndarray-ragged` are documents that crashed the reader, or made it read or write outside an array, before it checked what each names; each is now refused with the error given in its `.error` file.
  A compose with an empty `forward` list is refused as one with none, since an empty YAML sequence is not stored, so it has no row of its own; a fix_inputs key that is negative is refused as `corrupt-fix-inputs-key-out-of-range` is, and a remap_axes index that is negative as `corrupt-remap-axes-index` is.
- `corrupt-fitswcs-projection-version` is `fitswcs_imaging` with a projection of an unsupported major version, which crashed the reader; it is now refused with the version error alone, as a transform of an unsupported version is anywhere else.
- `corrupt-repeated-key-scalar-then-mapping` is `shift` with its first step's `frame` key given twice, first as a string and then as a mapping; the reader appends the mapping to the entry the string made, which cannot hold it, and the failed append left an element of uninitialised memory in the KeyMap that crashed its deletion.
  It is now refused with the KeyMap's conversion error.
- `corrupt-divide-no-outputs` is `divide` with two `identity` transforms of no dimensions, which have no outputs; the reader built no division for them and passed a null Mapping on, which crashed. It is now refused as a divide with no outputs.
- `corrupt-constant-dimensions` is `constant` with a `dimensions` of a thousand million.
  The `dimensions` of a constant is the number of inputs of the PermMap it is read as, so the reader refuses a value that is not from 1 to 65536, the most inputs a Mapping may have, before it allocates an array of that size.
- `inverse-permmap-more-outputs` and `inverse-permmap-more-outputs-folded` give a `constant` whose explicit inverse is a `remap_axes` of one input and two outputs, which the reader folds with the constant into one PermMap, whose inverse feeds both inputs from the one output, as the `remap_axes` does, and whose output is the constant.
  In `inverse-permmap-more-outputs` the remap_axes has an explicit inverse of its own, a `constant`, and is folded with it first; the outer fold takes only the permutation of the `remap_axes`, so both rows give the same dump.
- `class-truncated-transform` is `shift` with its transform's tag cut short to `shif`, `class-truncated-reference-frame` is `frame-barycentricmeanecliptic` with its reference frame's tag cut short to `b`, and `class-longer-transform` is `shift` with its transform's tag lengthened to `shiftx`.
  A tag names a class only if the whole of its name, up to the version, is the class's name, so each is refused; the two cut short were read as the classes whose names they begin.
- `ortho-polynomial-1d` has a window of [-1, 1], and its domain is given to the ChebyMap; `ortho-polynomial-1d-window` has a window of [0, 2], and is read with a WinMap before the ChebyMap.

## Notes on the reader

These rows record what the C library does where it does not do what the document says.
They are kept as captured, and the Rust port follows them.

- `obstime-byear`, `obstime-jyear` and `obstime-jd` give the time as a number with a `format`, and each number is read as an MJD: `GetTime` decides whether to prefix the value with `B`, `J` or `JD` by testing the format name rather than the value, and the format name always starts with the letters tested.
  `obstime-mjd` is read correctly only because the number is an MJD; `obstime-iso` is read correctly.
  The frame rows therefore give their times with the prefix in the value and no `format`, as `time_equinox` does.
- `value-ndarray-nodata` is refused, as the reader takes only ndarrays whose data are inline.
- `ortho-polynomial-1d-window` loses its domain: when a WinMap is needed, `ReadPoly` builds the ChebyMap over [-1, 1] and then builds the WinMap from the window to the same [-1, 1], rather than from the domain, so the WinMap maps [-1, 1] onto [0, 2].

## Regenerating

The expectation files are written by the C library, with the `--write` option of `check_yaml_corpus`:

```shell
cmake --build build --target regen_yaml_corpus
build/ast_tester/check_yaml_corpus --write ast_tester/fixtures <name>
```

The first recaptures every row, going on past a row whose capture fails and naming the failed rows at the end; the second recaptures one row.
Each writes the row's expectation file into the source tree, removes the file the name would have as a row of the other kind, and then checks the row as the ctest would, so a capture that disagrees with itself fails on the spot.
Neither writes the documents or `corpus.txt`: a new row is added by hand, with its document.
A regenerated file that differs from the committed one is a change in what the reader does, to be explained before it is committed, and the Rust port takes the committed files as they are.
