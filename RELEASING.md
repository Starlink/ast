# Making an AST release

This document describes how to cut a release of AST: reviewing the open issues, choosing the version number, assembling the release notes, updating the documentation, and tagging.
The build mechanics (bootstrap, configure, `make dist`) are described in `README.md`.

## Overview

A release changes three tracked files:

- `version.number`, the single source of the version number for both CMake and Autotools;
- `ast.news`, the plain-text release notes that Starlink installs into its news directory;
- `sun_master.tex`, the master LaTeX source of SUN/210 and SUN/211, which carries a copy of the notes.

It also removes the files in `docs/issues` that describe issues that have been dealt with.

Release notes are not written at release time.
Each pull request adds a fragment to `newsfragments/` (see `newsfragments/README.md`), and `towncrier` assembles the fragments into `ast.news` when the release is made.
The V9.6.0 notes were the last to be written by hand.

## 1. Check the fragments

List the pull requests merged since the last tag and make sure that each one a user would notice has a fragment:

```shell
git log --merges --format='%h %s' v9.6.0..HEAD
ls newsfragments
```

CI checks every pull request for a fragment, but pull requests labelled `no news` skip the check and older ones may predate it.
Write any missing fragments now, as orphan fragments (`+<slug>.<type>`) if the pull request number is not worth recording.

Preview the section that the fragments will produce:

```shell
uvx towncrier build --draft --version "$(cat version.number)"
```

## 2. Review the open issues

`docs/issues` holds only the issues that are still open, each in its own file.
An issue is not always removed by the pull request that deals with it, so go through every file before a release.

1. Run the reproducer in each file against the version to be released.
   Do not rely on the status that the file gives, or on its silence: an issue may have been dealt with by a change that was made for another reason.
   A reproducer that no longer fails is not proof either, since some faults depend on the compiler or the processor, so find the change that dealt with it.
2. Read the whole of each file that has been dealt with before deleting it, and look for anything that is still open.
   Such things are often in a single sentence, for instance a case that was left out of the fix, another fault with the same cause, or a limit of a function that was found on the way.
   Check whether each one is still true, and give it a file of its own, with a reproducer, if no other file describes it.
3. Move anything that users need to know, such as a deliberate difference from other software, to the documentation.
4. Delete the file with `git rm`.
   The history keeps the analysis.
5. If only part of an issue has been dealt with, cut the file down to what is still open.
   A list of what has been fixed belongs in the release notes.
6. Correct everything that refers to a file that has gone, including the other issues:

   ```shell
   rg -n --hidden -g '!.git' -g '!docs/superpowers' '20[0-9]{2}-[0-9]{2}-[0-9]{2}-[a-z0-9-]+\.md' .
   ```

   The dated plans and specifications in `docs/superpowers` are records of the time when they were written, and are left as they are.
   So are the reports in `docs/reports`, each of which describes the version in its name.
   A report on a later version is a new file, with the version in its name, its title and its column headings.

An issue that is still open does not have to delay the release, but look for any that should, such as a crash or a wrong result in a common case.

## 3. Choose the version number

AST uses `MAJOR.MINOR.PATCH`.

- Bump `PATCH` for a release that contains only fixes and build changes (`hardening`, `performance`, `serialisation`, `bugfix`, `doc` and `build` fragments).
- Bump `MINOR` if any `feature` or `behaviour` fragment is present, that is if there is new API or if any documented behaviour or numerical result changes.
- Bump `MAJOR` only for a change that breaks source or binary compatibility, such as removing a public function or changing a public struct.
  A `breaking` fragment that merely enforces a rule the documentation already stated (as V9.4.0 did for immutable Mappings) is a `MINOR` bump.

Write the new number to `version.number`.
`src/version.h`, the CMake project version and the Autotools package version are all generated from it.

Write it to the `<version>` element of `component.xml` as well.
The Starlink build system generates that file from `component.xml.in`, but a copy is kept in the repository and nothing else updates it.

## 4. Build ast.news

```shell
uvx towncrier build --version "$(cat version.number)" --yes
```

This inserts a `Main Changes in VX.Y.Z` section below the preamble of `ast.news` and deletes the fragments.
Read the result and edit it as prose: add an overview paragraph if the release has a theme, merge fragments that describe the same thing, shorten those that say more than a user needs to know, and reorder the items within a section so that the most important come first.
Once built, `ast.news` is the source of truth; the fragments are gone.

Conventions for `ast.news`:

- The file is plain text that is also valid Markdown, so that `pandoc` can convert it.
- The heading of a release is underlined with `=` and the others with `-`, to the length of the heading, and text is wrapped at 79 columns.
- Items start with `- `, continuation lines are indented by two spaces, and nested items are indented by two more.
- The preamble above the marker line (`The changes made in each release are listed below, newest first.`) is not touched.
  towncrier looks for that exact line, which is recorded in `towncrier.toml`, and inserts the new section after it.

## 5. Update sun_master.tex

The release-notes section of `sun_master.tex` ends with one `\subsection` per release, followed by a closing paragraph that begins `Programs which are statically linked`.
That sentence appears three times in the file; the release notes go before the last occurrence.

1. Add a new subsection before that paragraph:

   ```latex
   \subsection{\xlabel{changes}\xlabel{list_of_most_recent_changes}Changes Introduced in VX.Y.Z}
   The following describes the most significant changes which have
   occurred in the AST library between versions VP.Q.R and VX.Y.Z (the
   current version):
   ```

2. Remove `\xlabel{changes}\xlabel{list_of_most_recent_changes}` from the previous release's `\subsection`, and remove `(the current version)` from its introductory sentence, so that each label exists exactly once.
3. Convert the new section of `ast.news` with `pandoc`, and put the output after the introductory sentence.
   If `ast.news` is changed later, convert it again and replace the text, rather than editing both files:

   ```shell
   pandoc -f markdown-raw_html -t latex --wrap=preserve \
     -M version="$(cat version.number)" \
     --lua-filter=newsfragments/latex.lua ast.news
   ```

   The filter writes each heading as a `\subsubsection` in title case and each list as an `enumerate` list, with one sentence per line.
4. Update `\stardocdate` near the top of the file to the release date.

Check the result:

- A configure option such as `--with-yaml` has to be in backquotes in `ast.news`, or its dashes become a long one.
- If the filter reports that a line begins with a number and a full stop, such as the year at the end of a sentence, reword the sentence so that the number falls elsewhere.
- If no TeX installation is available, at least check that `\begin` and `\end` pairs and braces balance.
  The documentation build in the Autotools workflow is the real check.

## 6. Verify

```shell
cmake -B build-dev -DAST_C_STANDARD=11
grep "current version" build-dev/src/version.h
cmake --build build-dev && ctest --test-dir build-dev --output-on-failure
```

If `starprolog` and `pdflatex` are installed, build the documentation as described in `README.md` under "Standalone Autotools releases" and check that `sun210.pdf` and `sun211.pdf` contain the new section.
Otherwise rely on the Autotools workflow, which builds the PDF-only distribution on every push.

## 7. Commit, tag and publish

Make these commits on a release branch:

1. `Remove the issues that have been dealt with`, containing the changes to `docs/issues` and to anything that refers to them.
2. `Prepare release notes for VX.Y.Z`, containing `ast.news`, `sun_master.tex` and the deleted fragments.
3. `This will be X.Y.Z`, containing `version.number` and `component.xml`.

Open a pull request, wait for CI, and merge it.
Then tag the merge commit on `master` and push the tag:

```shell
git tag -a vX.Y.Z -m "vX.Y.Z release" <merge commit>
git push origin vX.Y.Z
```

The Autotools workflow builds and tests the distribution and publishes the tarball to GitHub Releases once both platform jobs pass.
Check the release page for the tarball and the two PDFs.

Nothing needs to be done to `ast.news` after the release.
The next `towncrier build` inserts its section above the one just written.
