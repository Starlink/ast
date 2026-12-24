"""Copy the solar headers used by the checks out of clones of sunpy and dkist.

usage: headers.py SUNPY_CLONE DKIST_CLONE OUTDIR
"""

import re
import sys
import warnings
from pathlib import Path

from astropy.io import fits

warnings.simplefilter("ignore")
sunpy, dkist, out = (Path(a) for a in sys.argv[1:])
out.mkdir(parents=True, exist_ok=True)
files = sorted((sunpy / "sunpy/data/test").glob("*.header")) + sorted((dkist / "dkist/data").rglob("*.hdr"))
for file in files:
    # The other HRT files are the same header with a different name.
    if "phi-hrt" in file.name and "stokes" not in file.name:
        continue
    try:
        header = fits.Header.fromtextfile(file)
    except Exception:
        header = fits.Header.fromstring(file.read_text(errors="replace"), sep="\n")
    header.pop("XTENSION", None)
    name = re.sub(r"\W", "_", file.name)[:60] + ".hdr"
    (out / name).write_text(header.tostring(sep="\n", endcard=False, padding=False))
print(len(list(out.glob("*.hdr"))), "headers in", out)
