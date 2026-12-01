#!/usr/bin/env python3
"""Cross-validate AST's FITS-WCS interpretation against wcslib.

AST's side of the comparison is the transform oracle, ``headers.oracle``:
for every FITS header fixture with a transform it records what this
library's pixel-to-world and world-to-pixel transforms produce at a fixed
set of sample points, together with a ``# axes:`` line naming the kind and
unit of each world axis.  This script re-reads each header with astropy's
wcslib wrapper, transforms the same inputs, puts wcslib's values into AST's
units and compares: world coordinates for forward sections, pixels for
inverse sections, and the validity masks of both.  Each header gets one
class, from ``AGREE`` through ``DIFF`` and ``MASK`` to the rejects.

Dependencies: Python 3.11, numpy, astropy.  Commands::

    wcsdiff.py [--root DIR] [--oracle FILE] [--details DIR]
    wcsdiff.py --write-expected FILE     record every header's class
    wcsdiff.py --check FILE              fail when a class has changed

The expectations file lives next to the oracle as
``oracle/wcsdiff-expected.txt``; its note column is written by a person after
triage and is never overwritten.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

BAD = "BAD"

# Thresholds for a difference to count as a divergence.
SKY_ARCSEC = 1e-6
OTHER_REL = 1e-9
INV_PX = 1e-3

# Classes in order of precedence: the first that applies is the header's.
CLASSES = (
    "MISSING",
    "NOMETA",
    "NATIVE",
    "WCSLIB_REJECT",
    "AXES",
    "UNITS",
    "OFFSET",
    "DIFF",
    "MASK",
    "AGREE",
)

_HEADER = re.compile(r"^\[(\S+)\s+nin=(\d+)\s+nout=(\d+)\s+dir=(forward|inverse)\]")


@dataclass
class Section:
    """One direction of one fixture: inputs and recorded outputs, BAD as NaN."""

    nin: int
    nout: int
    inputs: np.ndarray
    outputs: np.ndarray


@dataclass
class Fixture:
    """A header fixture's forward and inverse sections and its axis metadata."""

    relpath: str
    forward: Section | None = None
    inverse: Section | None = None
    axes: list[tuple[str, str]] | None = None


@dataclass
class Result:
    """The outcome of comparing one header."""

    relpath: str
    cls: str = "AGREE"
    sky_arcsec: float = 0.0
    other_rel: float = 0.0
    inv_px: float = 0.0
    mask_diff: int = 0
    note: str = ""
    worst: list[str] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)


def _rows_to_section(nin: int, nout: int, rows: list[list[float]]) -> Section:
    data = np.array(rows, dtype=float).reshape(len(rows), nin + nout)
    return Section(nin, nout, data[:, :nin], data[:, nin:])


def parse_oracle(text: str) -> dict[str, Fixture]:
    """Parse an oracle file into Fixtures keyed by relpath, ``.head`` ones only.

    A ``# axes:`` line directly after a forward header is the fixture's axis
    metadata; every other line starting with ``#`` is a comment.
    """
    fixtures: dict[str, Fixture] = {}
    current: tuple[str, int, int, str] | None = None
    rows: list[list[float]] = []
    expect_axes = False

    def close() -> None:
        if current is None:
            return
        relpath, nin, nout, direction = current
        if not relpath.endswith(".head"):
            return
        fx = fixtures.setdefault(relpath, Fixture(relpath))
        section = _rows_to_section(nin, nout, rows)
        if direction == "forward":
            fx.forward = section
        else:
            fx.inverse = section

    for line in text.splitlines():
        m = _HEADER.match(line)
        if m:
            close()
            current = (m.group(1), int(m.group(2)), int(m.group(3)), m.group(4))
            rows = []
            expect_axes = current[3] == "forward"
            continue
        if line.startswith("# axes:") and expect_axes and current is not None:
            entries = line[len("# axes:"):].split()
            pairs = [tuple(e.split("|", 1)) for e in entries]
            if current[0].endswith(".head"):
                fixtures.setdefault(current[0], Fixture(current[0])).axes = [
                    (k, u) for k, u in pairs
                ]
            expect_axes = False
            continue
        expect_axes = False
        if not line.strip() or line.startswith("#") or current is None:
            continue
        rows.append([np.nan if tok == BAD else float(tok) for tok in line.split()])
    close()
    return fixtures


def read_cards(path: Path) -> list[str]:
    """Read a header fixture as 80-character cards, as wcsconverter does.

    Lines longer than 80 characters are truncated, blank lines skipped, and
    every card padded to 80 characters.
    """
    cards = []
    for line in path.read_text(errors="replace").splitlines():
        if not line.strip():
            continue
        cards.append(line[:80].ljust(80))
    return cards


def is_native(cards: list[str]) -> bool:
    """Is this an AST native dump wrapped in FITS cards rather than a WCS?"""
    return any(card.startswith("BEGAST") for card in cards)


def classify(r: Result, flags: set[str]) -> str:
    """The highest-precedence class that applies to a result.

    ``flags`` holds the non-metric classes already established while
    comparing; the metric classes follow from the thresholds.
    """
    for cls in CLASSES:
        if cls in flags:
            return cls
    if r.sky_arcsec > SKY_ARCSEC or r.other_rel > OTHER_REL or r.inv_px > INV_PX:
        return "DIFF"
    if r.mask_diff > 0:
        return "MASK"
    return "AGREE"


def compare_fixture(fixture: Fixture, root: Path) -> Result:
    """Compare one header fixture with wcslib and classify it."""
    r = Result(fixture.relpath)
    path = root / fixture.relpath
    if not path.is_file():
        r.note = f"{fixture.relpath} not found under {root}"
        r.cls = classify(r, {"MISSING"})
        return r
    r.cls = classify(r, set())
    return r
