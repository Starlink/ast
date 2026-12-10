# The XML corpus

Each row is an Object written through an XmlChan, a document the XmlChan reader refuses, or a document holding several Objects that it reads in turn, held to the expectation files beside it.
The C library's tree, `ast_tester/fixtures/xml/`, is the source of the files: the C library writes them, and the Rust port of AST, at `crates/starlink-ast/tests/fixtures/xml/`, copies them byte for byte.
Two programs check them: `ast_tester/check_xml_corpus.c`, one `xml_corpus_<name>` ctest for each row, checks the C library, and `crates/starlink-ast/tests/test_xmlchan_corpus.rs` checks the Rust port.
The NATIVE and QUOTED formats are covered, and the IVOA (STC-X) readers through the `ivoa` rows.

## Layout

`corpus.txt` has one row per case, its fields separated by white space, with `#` starting a comment that runs to the end of the line:

```text
<name> kind=object|rejected|wrapped|ivoa [skip=0|1] [strict=0|1] [format=native|quoted|ivoa] [n=<count>]
```

- `kind`: what the row is, which decides where its files are and what is checked (below).
- `skip`: the Skip attribute of the XmlChan that reads a rejected, wrapped or `ivoa` document; 0 when the row does not give it.
- `strict`: the Strict attribute of that XmlChan; left unset when the row does not give it, and then the checker does not set it.
- `format`: the XmlFormat attribute of that XmlChan; left unset when the row does not give it.
- `n`: the number of Objects a wrapped document holds, given for a wrapped row and for no other.

Names are unique across the four kinds.

The files of an `object` row, in this directory:

- `<name>.native`: the Object, as a default Channel writes it; this is the input, written by the C library when the row was added and never by the checker.
- `<name>.<setting>.xml`, for each setting below: the text an XmlChan with the setting's attributes writes for the Object, each line as the sink receives it followed by a newline.

| setting | XmlChan attributes |
|---|---|
| `plain` | none |
| `indent` | `Indent=1,Comment=1` |
| `quoted` | `XmlFormat=quoted,Indent=1,Comment=1` |
| `full0` | `Indent=1,Comment=1,Full=0` |
| `full1` | `Indent=1,Comment=1,Full=1` |
| `len60` | `XmlLength=60` |
| `len60-indent` | `Indent=1,XmlLength=60` |
| `prefix` | `XmlPrefix=ast,Indent=1` |

Each `.xml` file, read back through a default XmlChan and written through a default Channel, must give the text of `<name>.native` itself, so no file of what it reads back to is stored.

The files of a `rejected` row, in `rejected/`:

- `<name>.xml`: the document, read once through an XmlChan with the row's Skip and XmlFormat.
- `<name>.error`: the C name of the error code the read fails with (such as `AST__BADIN`) on its first line, and the message on its second.

The files of a `wrapped` row, in `wrapped/`:

- `<name>.xml`: the document, read through one XmlChan with the row's Skip as many times as the row's `n`.
- `<name>.<k>.native`, for k from 1 to `n`: the k-th Object read, as a default Channel writes it.

The files of an `ivoa` row, in `ivoa/`:

- `<name>.xml`: the document, read through one XmlChan with the row's Skip, Strict and XmlFormat.
- `<name>.native`: the Object the read gives, as a default Channel writes it.
- `<name>.warnings`: the texts of `astWarnings` of that XmlChan after the read, the value of `Warning_1`, then of `Warning_2`, and so on, each followed by a newline; the file is empty when the read leaves no warnings.

The dumps use the extension `.native`, not `.ast`, because every `.ast` file in the fixture tree is taken for a transform fixture by the transform oracle's coverage test.

## Comparison

An object row writes as its expectations when the text written in each setting is its `.<setting>.xml` file, each write writes one Object, and each `.xml` file reads back to an Object whose dump is the `.native` text.

A rejected document reads as its expectations when its read fails with the error in its `.error` file.
The C checker takes the message of an `.error` file to be the first one the error reporting receives after the context message that names the calling routine.

A wrapped document reads as its expectations when its `n` reads give Objects whose dumps are its `.<k>.native` files, in turn, and the read after the last gives no Object and no error.

An `ivoa` document reads as its expectations when its read gives an Object whose dump is the `.native` file, the warnings of the XmlChan are the `.warnings` file, and the read after the Object gives no Object and no error.

The texts are compared by the rule of the STC-S corpus (`fixtures/stcs/README.md`): every numeric token by AST's own `astEQUAL` tolerance, as `compare_dumps.c` implements it, and every other token, and the white space between tokens, exactly, trailing spaces and the final newline included, each line being split on single spaces.
The files were captured on Linux x86_64, where they are also byte-exact.
The error files and the warnings files are compared exactly.

## Notes on documents

- A comment or processing instruction outside every element crashes the C reader when the document has no prologue yet, as `ReadContent` in `xml.c` reads `(*doc)->prolog->dtdec` without checking that there is a prologue, and the root element of a document that has been read is removed, so this holds after the first Object as well as before it.
  `wrapped/two-objects.xml` therefore starts with an XML declaration, which makes the prologue.
- `rejected/bad-int.xml` has the `_isa` element that ends the Mapping's values, so that `Nin` is read by the Mapping loader and fails as an integer; without it the value belongs to the ZoomMap and is reported as an element not recognised.
- `rejected/text-before-skip1.xml` is refused at Skip 1 as at Skip 0, as character data outside every element is refused whatever Skip is.
- `rejected/ivoa-sibling-skip1.xml` is passed over at Skip 1, but its namespace makes IVOA the format default, so the Frame after it is read by the IVOA readers, which have none for it.
- `wrapped/wrapper-prefix.xml` holds the `prefix` text of `zoommap`, `frameset` and `polygon` inside a `doc` element that declares the AST namespace on the prefix `a`, with the prefix of each element renamed to match and the declaration of each Object removed.
- `cmpmap-deep` ends in seven closing tags, 66 characters with no space or quote in them, longer than the `len60` limit.
  `OutputText` in `xmlchan.c` breaks a line at the latest space or closing quote before the limit, and, when the line has neither, after its last `>`; it used to keep the space and quote of the line before and break such a run at its own start, for ever.
- The `full1` files hold the `RefCnt` and `Nobj` values of the Objects written, which are the counts the C library holds when the checker writes them.
- The `.native` inputs were written once, through a default Channel, by a program that is not part of the tree, from the Objects below.

| row | construction |
|---|---|
| `frameset` | as `testxmlchan.c`: `astFrame(2, "Title=A new title")` and `astSkyFrame("")` joined by `astUnitMap(2, "")` with `astAddFrame` |
| `frame-escapes` | `astFrame(1, "")` with `astSetC(f, "Title", "Flux < 1 & \"Q\" > 'U'")` |
| `zoommap` | `astZoomMap(2, 1.5, "")` |
| `interval-bad` | `astInterval(astFrame(2, ""), {0, 0}, {1, AST__BAD}, NULL, "")` |
| `keymap` | `astKeyMap("")` with `astMapPut0C` "S" "text", `astMapPut0I` "I" 3, `astMapPut0D` "D" 1.5, `astMapPut1D` "V" {1, 2, 3} and `astMapPut0A` "O" `astZoomMap(1, 2.0, "")` |
| `cmpmap3` | `astCmpMap(astCmpMap(astZoomMap(2, 2.0, ""), astShiftMap(2, {1, 2}, ""), 1, ""), astWinMap(2, {0, 0}, {1, 1}, {0, 0}, {2, 3}, ""), 1, "")` |
| `cmpmap-deep` | `astZoomMap(1, 7.0, "")`, wrapped six times in `astCmpMap(astZoomMap(1, k, ""), m, 1, "")` for k from 6 down to 1 |
| `skyframe` | `astSkyFrame("System=FK4,Equinox=B1950,Epoch=1985.5,Format(1)=dms.2,Label(2)=Dec")` |
| `specframe` | `astSpecFrame("System=FREQ,Unit=GHz,RestFreq=345.8 GHz,StdOfRest=LSRK")` |
| `timeframe` | `astTimeFrame("System=MJD,TimeScale=TAI,TimeOrigin=51544.0")` |
| `circle-unc` | `astCircle(sf, 1, {1.0, 0.5}, {0.1}, NULL, "")` with `sf = astSkyFrame("")`, and `astSetUnc` with `astCircle(sf, 1, {1.0, 0.5}, {1.0e-4}, NULL, "")` |
| `polygon` | `astPolygon(astFrame(2, ""), 4, 4, {0, 1, 1, 0, 0, 0, 1, 1}, NULL, "")` |
| `stcschan` | `astStcsChan(NULL, NULL, "StcsArea=0,StcsLength=40")` |
| `xmlchan-default` | `astXmlChan(NULL, NULL, "")` |
| `xmlchan` | `astXmlChan(NULL, NULL, "XmlLength=60,XmlFormat=quoted,XmlPrefix=ast")` |

The unbounded limit of `interval-bad` is not in its dump, as a PointSet writes no value for a bad coordinate; `<bad>` appears only in the `full1` files, as the value of unset attributes.

## Regenerating

The expectation files are written by the C library, with the `--write` option of `check_xml_corpus`:

```shell
cmake --build build-dev --target regen_xml_corpus
build-dev/ast_tester/check_xml_corpus --write ast_tester/fixtures <name>
```

The first recaptures every row, going on past a row whose capture fails and naming the failed rows at the end; the second recaptures one row.
Each writes the row's files into the source tree (the `.native` and `.warnings` files of an `ivoa` row among them), removes the files the name would have as a row of another kind, and the `.<k>.native` files of a wrapped row beyond its `n`, and then checks the row as the ctest would, so a capture that disagrees with itself fails on the spot.
Neither writes the `.native` inputs, the documents or `corpus.txt`: a new row is added by hand, with its input.
A regenerated file that differs from the committed one is a change in what the writer or the reader does, to be explained before it is committed, and the Rust port takes the committed files as they are.
