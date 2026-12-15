"""Native-resolution spectra: the same stacks as the 25 nm files, in bins two detector rows wide.

    python native.py                    # every object with per-frame spectra in results/<name>/frames/
    python native.py 2026amwd 2026amwe  # just these

roman-slitless extracts every detector row; the 25 nm files (<element>_combined.csv, <element>_v<k>.csv,
host_<element>_combined.csv) bin that far below the resolution (a 25 nm grism bin holds ~11 resolution
elements). Next to each one this writes <same name>_native.csv, stacked from the same frames in
roman_slitless.spectrum.native_bins (2 rows: ~2.1 nm for the grism, 4-18 nm for the prism). The site shows
these and rebins them in the browser; template_match.py and the S/N flags keep using the 25 nm files.
run_batch.py calls write() after every extraction.
"""
import json
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).parent
RES = ROOT / "results"


def write(out: Path, summary: dict) -> int:
    """Write the native-resolution counterparts of an object's 25 nm spectra; returns how many."""
    from roman_slitless.spectrum import FrameSpectrum, combine, combine_host, native_bins

    for p in out.glob("*_native.csv"):
        p.unlink()
    frames = {f["obs_id"]: f["element"] for f in summary.get("frames", [])}
    cache = {}

    def load(ids):
        fs = []
        for o in ids:
            p = out / "frames" / f"{o}.csv"
            if not p.exists():
                return None  # per-frame spectra gone: rerun run_batch.py --redo
            if o not in cache:
                cache[o] = FrameSpectrum(pd.read_csv(p), dict(obs_id=o))
            fs.append(cache[o])
        return fs

    jobs = []
    for el in sorted(set(frames.values())):
        ids = [o for o, e in frames.items() if e == el]
        jobs += [(f"{el.lower()}_combined", ids, False), (f"host_{el.lower()}_combined", ids, True)]
    for v in summary.get("visits") or []:
        for el, fname in v.get("files", {}).items():
            jobs.append((Path(fname).stem, [o for o in v["obs_ids"] if frames.get(o) == el], False))
    n = 0
    for stem, ids, host in dict((j[0], j) for j in jobs).values():
        if not (out / f"{stem}.csv").exists() or not ids:
            continue
        fs = load(ids)
        if not fs or (host and not all("host_flam" in f.rows for f in fs)):
            continue
        el = frames[ids[0]]
        c = (combine_host if host else combine)(fs, native_bins(el))
        if len(c):
            c.to_csv(out / f"{stem}_native.csv", index=False)
            n += 1
    return n


def main(names):
    todo = names or sorted(p.parent.name for p in RES.glob("*/summary.json"))
    for name in todo:
        out = RES / name
        s = json.loads((out / "summary.json").read_text())
        print(name, write(out, s))


if __name__ == "__main__":
    main(sys.argv[1:])
