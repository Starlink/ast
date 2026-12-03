# The STC-S corpus

Each document is an STC-S description in `<name>.stcs`, read by an StcsChan and held to the expectation files beside it.
The same files, byte for byte, are in the Rust port of AST, at `crates/starlink-ast/tests/fixtures/stcs/`, and in the C library, at `ast_tester/fixtures/stcs/`, and the two trees are kept the same.
Two programs check them: `crates/starlink-ast/tests/test_stcschan_corpus.rs` checks the Rust port, and `ast_tester/check_stcs_corpus.c`, one `stcs_corpus_<name>` ctest for each document, checks the C library.

## Layout

`corpus.txt` has one row per document, its fields separated by white space, with `#` starting a comment that runs to the end of the line:

```text
<name> moc=<order>|moc=- stcs=yes|no [indent]
```

- `moc=<order>`: the document's MOC at that HEALPix order is compared with the one the CDS `moc` Rust crate makes, and is in `<name>.moc`.
  `moc=-`: it is not, because the reader rejects the document or the `moc` crate refuses it (the comment says why).
- `stcs=yes|no`: whether the CDS `stc-s` Rust crate parses the document by the IVOA grammar; a `no` names the grammar point in the comment.
- `indent`: the document is also written back with Indent set at the default StcsLength, as `<name>.out-indent`.

The C checker reads the name and the `indent` field; the `moc` and `stcs` fields are for the Rust port's checks against the CDS crates.

The expectation files of a document the reader rejects:

- `<name>.error`: the C name of the error code (such as `AST__BADIN`) on its first line, and the message on its second.

Those of any other document:

- `<name>.native`: the Native dump of what the document reads to with StcsArea, StcsCoords and StcsProps all set, a KeyMap holding `AREA`, `COORDS` and `PROPS` where the document has them.
- `<name>.props.native`: the Native dump of the properties KeyMap the document reads to with StcsProps alone.
- `<name>.warnings`: the warnings of the read with all three attributes set, at ReportLevel 3, one per line; the file is empty when there are none.
- `<name>.out`: the text an StcsChan writes for that object with Indent 0 and StcsLength 70, each line as the sink receives it, trailing space included, followed by a newline.
- `<name>.out-20`: the same written with Indent 1 and StcsLength 20; StcsLength is ignored when Indent is zero, so this variant is written with Indent set.
- `<name>.out-indent`, for a row that says `indent`: the same written with Indent 1 and StcsLength 70.
- `<name>.write-warnings`, for a document whose writes give warnings: those warnings, at ReportLevel 3, one per line, which each of the writes above gives; a document without this file is written without a warning.

And of a document with `moc=<order>`:

- `<name>.moc`: the MOC the CDS `moc` crate's `stcs2moc` makes from the document at that order, in its ASCII form and nothing else, so Aladin and MOCPy read it.

The dumps use the extension `.native`, not `.ast`, because every `.ast` file in the fixture tree is taken for a transform fixture by the transform oracle's coverage test.

## Comparison

A document reads as its expectations when its read fails with the error in its `.error` file, or when its dumps match its `.native` and `.props.native` files and its warnings match its `.warnings` file.
The C checker takes the message of an `.error` file to be the first one the error reporting receives after the context message that names the calling routine.

A document writes as its expectations when the text written for the object it reads to is its `.out`, `.out-20` and, where the row says `indent`, `.out-indent` file, each write writes one object, and each gives the warnings of its `.write-warnings` file, or none.
Each of those texts must also read back to an object that is written, at Indent 0 and StcsLength 70, as the `.out` text.
The dump of that object is not compared with `.native`, as it differs in C as in the port: the written text holds the words the writer supplies by default, such as `TOPOCENTER`, which the properties KeyMap then records.

The files were captured on Linux x86_64, where they are byte for byte what the C library writes, and there the dumps and the written texts must be identical to them, trailing spaces included.
On any other platform a number may also differ in its last digits from the one in the file, as the system's mathematics library may round differently: the Rust port allows a number to differ within its `within_libm_rounding` (a relative 1e-13 with an absolute floor of 1e-14), and the C checker allows two numbers to differ by at most the 4 units in the last place of `compare_dumps.c`.
Every other token is compared exactly everywhere, and the white space too: the C checker compares the tokens of a line separated by any white space, and the Rust port those separated by single spaces, so that the Rust port also sees a trailing space off Linux x86_64.
The warnings and the error messages are compared exactly everywhere.

Two documents are checked for what they do instead, each listed by name with the reason in both programs.
`timeinterval-allsky`, in `WRITES_NOTHING_EXCLUDED`, writes no object, so its `.out` files are empty and it is not read back; its writes still give the warnings of its `.write-warnings` file.
`position`, in `READ_BACK_EXCLUDED`, writes text the reader rejects, and that text must still fail to read with `AST__BADIN`.
Each program fails when either document starts to behave like the others.

For a document with `moc=<order>`, the Rust port checks that the Moc it makes at that order from the Region the document reads to with StcsArea alone, with MinOrder equal to MaxOrder, differs from the CDS MOC only in the cells either side of the CDS MOC's boundary (its external and internal borders).
The CDS MOC must also be the one in the `.moc` file, so that a change in the cells the crate chooses is seen.
A document whose cells differ elsewhere is listed, with the reason, in `CDS_MOC_EXCLUDED` in `test_stcschan_corpus.rs`.

## Notes on documents

- `time-identifier` starts its time sub-phrase with the identifier `Time`, which crashed the C library before `timeid = TIME_ID;` in `ReadProps` was moved out of the comment that held it (`stcschan.c`, 3 December 2026).
- `timeinterval-allsky` reads to an Interval whose sky axes are unbounded, which the C library cannot write as a PositionInterval, so it writes nothing, with a warning for each limit of the first axis.
- `position` is written with its position twice, `Position ICRS TOPOCENTER 10 20 10 20`, which the reader rejects.
- A redshift sub-phrase at the end of a document never ends with a unit or with `VELOCITY` or `REDSHIFT`, and no document has `SPHER3` or `UNITSPHER` after its frame, as the C library crashes on each.

## Regenerating

The expectation files are written by the Rust port and the CDS crates:

```shell
STCS_CORPUS_WRITE=1 cargo test -p starlink-ast --test regions test_stcschan_corpus::write_expectations -- --ignored
```

A regenerated file that differs from the committed one is a change in what the reader or the writer does, to be explained before it is committed, and every new or changed file must pass `check_stcs_corpus` against the C library before it is.
