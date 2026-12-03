# The STC-S corpus

Each document is an STC-S description in `<name>.stcs`, read by the StcsChan of the Rust port and of the C library and held to the expectation files beside it.
The same files, byte for byte, go to `ast_tester/fixtures/stcs/` in the C library's repository, where a C test program checks the C library against them, and the two trees are kept the same.

## Layout

`corpus.txt` has one row per document, its fields separated by white space, with `#` starting a comment that runs to the end of the line:

```text
<name> moc=<order>|moc=- stcs=yes|no [indent]
```

- `moc=<order>`: the document's MOC at that HEALPix order is compared with the one the CDS `moc` crate makes, and is in `<name>.moc`.
  `moc=-`: it is not, because the reader rejects the document or the `moc` crate refuses it (the comment says why).
- `stcs=yes|no`: whether the CDS `stc-s` crate parses the document by the IVOA grammar; a `no` names the grammar point in the comment.
- `indent`: the document is also written back with Indent set at the default StcsLength, as `<name>.out-indent`.

The expectation files of a document the reader rejects:

- `<name>.error`: the C name of the error code (such as `AST__BADIN`) on its first line, and the message on its second.

Those of any other document:

- `<name>.native`: the Native dump of what the document reads to with StcsArea, StcsCoords and StcsProps all set, a KeyMap holding `AREA`, `COORDS` and `PROPS` where the document has them.
- `<name>.props.native`: the Native dump of the properties KeyMap the document reads to with StcsProps alone.
- `<name>.warnings`: the warnings of the read with all three attributes set, at ReportLevel 3, one per line; the file is empty when there are none.
- `<name>.out`: the text a StcsChan writes for that object with Indent 0 and StcsLength 70, each line as the sink receives it, trailing space included, followed by a newline.
- `<name>.out-20`: the same written with Indent 1 and StcsLength 20; StcsLength is ignored when Indent is zero, so this variant is written with Indent set.
- `<name>.out-indent`, for a row that says `indent`: the same written with Indent 1 and StcsLength 70.

And of a document with `moc=<order>`:

- `<name>.moc`: the MOC the CDS `moc` crate's `stcs2moc` makes from the document at that order, in its ASCII serialization and nothing else, so Aladin and MOCPy read it.

The dumps use the extension `.native`, not `.ast`, because every `.ast` file in the fixture tree is taken for a transform fixture by the transform oracle's coverage test.

## Comparison

A document reads as its expectations when its read fails with the error in its `.error` file, or when its dumps match its `.native` and `.props.native` files and its warnings match its `.warnings` file exactly.
The files were captured on Linux x86_64, where they are byte for byte what the C library at the pin dumps, and there the dumps must be identical to them.
On any other platform a numeric token may also differ from the file's within libm rounding (a relative 1e-13 with an absolute floor of 1e-14, as `c_text_eq` in `crates/starlink-ast/tests/common/mod.rs` allows), every other token being compared exactly.
The project's other golden files are captured on macOS; recapturing this corpus there would bring it to that convention.

A document writes as its expectations when the text written for the object it reads to is its `.out`, `.out-20` and, where the row says `indent`, `.out-indent` file, and one object is written.
The written files were captured on Linux x86_64, where they are byte for byte, trailing spaces included, what the C library at the pin writes for the object it reads, and there the text must be identical to them; elsewhere a numeric token may differ within libm rounding, as for the dumps.
The `.out` text must also read back to an object that is written as the same text.
Its dump is not compared with `.native`, as it differs in C as in the port: the written text holds the words the writer supplies by default, such as `TOPOCENTER`, which the properties KeyMap then records.
Two documents are listed, with the reason, in `crates/starlink-ast/tests/test_stcschan_corpus.rs`: `timeinterval-allsky`, in `WRITES_NOTHING_EXCLUDED`, writes nothing, so its `.out` files are empty, and `position`, in `READ_BACK_EXCLUDED`, writes text the reader rejects; both are what C does.

For a document with `moc=<order>`, the Moc the port makes at that order from the Region the document reads to with StcsArea alone, with MinOrder equal to MaxOrder, may differ from the CDS MOC only in the cells either side of the CDS MOC's boundary (its external and internal borders).
The CDS MOC must also be the one in the `.moc` file, so that a change in the crate's rasterization is seen.
A document whose cells differ elsewhere is listed, with the reason, in `CDS_MOC_EXCLUDED` in `crates/starlink-ast/tests/test_stcschan_corpus.rs`.

## Notes on documents

- `time-identifier` starts its time sub-phrase with the identifier `Time`, which crashes the C library at the pin, as `timeid = TIME_ID;` at `stcschan.c:3715` is inside a comment.
  Its expectation files were written by the port and checked, byte for byte, against the C library built with that one line moved out of the comment.
  The fix goes upstream with these files; until it lands, the C test program cannot pass on this document.
- `timeinterval-allsky` reads to an Interval whose sky axes are unbounded, which the C library cannot write as a PositionInterval, so it writes nothing, with a warning for each limit of the first axis.
- `position` is written with its position twice, `Position ICRS TOPOCENTER 10 20 10 20`, which the reader rejects.

## Regenerating

The expectation files are written by the port and the CDS crates:

```shell
STCS_CORPUS_WRITE=1 cargo test -p starlink-ast --test regions test_stcschan_corpus::write_expectations -- --ignored
```

A regenerated file that differs from the committed one is a change in what the reader or the writer does, to be explained before it is committed.
