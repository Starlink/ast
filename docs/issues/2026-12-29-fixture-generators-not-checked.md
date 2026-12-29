# Nothing checks that the fixture generators still run

**Status:** open
**Date:** 29 December 2026
**Affects:** `ast_tester/gen_simplify_fixtures.c` and the other `gen_*` programs in `ast_tester`.

## Summary

The fixtures in `ast_tester/fixtures` are committed, and the tests read the committed files.
The programs that write them (`gen_simplify_fixtures`, `gen_frameset_fixtures`, `gen_native_fixtures`, `gen_proj_heads`, `gen_keymap_mapsz` and `gen_transform_oracle`) are built with the tests.
The test `keymap_mapsz` runs `gen_keymap_mapsz` and compares what it writes with the committed file, but no test and no CI job runs the others.
One of those can therefore stop being able to write a fixture, and nothing fails, because the file already in the repository keeps its tests passing.

This has happened.
Until the commit "test: make the whole simplify corpus regenerable again" (`68300fb0`, September 2026), `gen_simplify_fixtures` reported three failures of `astWrite` every time it ran, and two committed fixtures could not be made by it at all.
The cases that should have written them had been renamed and given numbers of axes that cannot be constructed.

## Cause

`write_fixture` in `gen_simplify_fixtures.c` reports a failed `astWrite` on standard error and returns.
The exit status of the program depends only on the AST status at the end, so a fixture that was not written does not make the program fail unless the error is still set.
Nobody reads the standard error of a generator that is run by hand.

## Possible fixes

- Count the fixtures that could not be written, and exit with a failure if there were any.
- Add a test, or a CI step, that runs each of the other generators into a scratch directory and requires it to succeed.
  Comparing what it writes with the committed files is a separate question, because some oracles are not reproduced exactly from one machine to another.
- Require that every row of each `cases.txt` names a fixture that the generator wrote in that run, so that a renamed case is found.
