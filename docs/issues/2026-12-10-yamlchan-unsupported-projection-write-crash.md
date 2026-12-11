# Writing a WcsMap with an unsupported projection to ASDF crashes

Found on 2026-12-10 while fixing the AZP branch of the YamlChan ASDF writer.

## Symptom

`astWrite` through a YamlChan with `YamlEncoding=ASDF` segfaults when the
FrameSet's Mapping contains a WcsMap whose projection has no ASDF class.
It was confirmed with a ZPN projection.

## Cause

In `src/yamlchan.c`, `WriteMapping` returns NULL (without error) for a
Mapping type that has no ASDF equivalent, which is the documented contract
for an unconvertible Mapping.
`WriteAsdfStep` stores that NULL in `km_transform` and passes it
straight to `SimplifyAsdf`.
`SimplifyAsdf` then calls `astMapGet0C( *km, "YAMLTAG", &tag )` on the NULL
KeyMap pointer.
The check that a Mapping was converted, `!map || km_transform`, is made only
after the simplification step.

In the usual pixel-to-sky step the next frame is a SkyFrame, so the NULL from
`WriteMapping` first passes through `AddR2D` and `WriteAsdfCompose`
(`src/yamlchan.c`, `WriteAsdfStep`, around lines 15631 to 15653) and through
`astAnnul( NULL )` before it reaches `SimplifyAsdf`.
That `AddR2D` path with a NULL KeyMap is untested.

## Expected behaviour

The existing `test_write_unsupported_frame` in `ast_tester/testyamlchan.c`
sets the pattern for a Frame with no ASDF equivalent: `astWrite` must either
report an error or write zero objects, and must not crash.
The same should hold for a Mapping with no ASDF equivalent.

## Suggested resolution

Stop at the NULL immediately after `WriteMapping` in `WriteAsdfStep`, rather
than only guarding `SimplifyAsdf`, so that the existing test of `km_transform` further down makes the step unwritable,
and add a test that writes a FrameSet containing a ZPN WcsMap.
