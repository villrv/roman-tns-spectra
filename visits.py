"""Split a transient's point-source spectrum by visit, so epochs are never stacked together.

    python visits.py                    # every transient-mode object in results/
    python visits.py 2026amwd 2026amwe  # just these

roman-slitless stacks every frame of an element into one spectrum, which is right for a host and wrong
for a transient observed weeks apart. For transient-mode objects this groups the frames into visits
(frames less than GAP_D apart) and stacks each visit on its own from results/<name>/frames/*.csv:
<element>_v<k>.csv. The host component stays stacked over all epochs (host_<element>_combined.csv).

summary.json gains "visits": [{k, mjd, phase, obs_ids, files: {PRISM: ..., GRISM: ...}, snr, unreliable}]
and "best_visit", the visit with the highest median S/N among the reliable ones; build_site.py and
template_match.py read both. A single-visit object points at the existing <element>_combined.csv.
run_batch.py calls split() after every transient extraction.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).parent
RES = ROOT / "results"
MJD0 = pd.Timestamp("1858-11-17")
GAP_D = 1.0  # a new visit starts after a gap longer than this


def group(mjds: list[float]) -> list[int]:
    """Visit index (0, 1, ...) for each MJD, in time order."""
    order = np.argsort(mjds)
    k, out, last = -1, [0] * len(mjds), None
    for i in order:
        if last is None or mjds[i] - last > GAP_D:
            k += 1
        out[i], last = k, mjds[i]
    return out


def stats(path: Path):
    from build_site import quality
    try:
        c = pd.read_csv(path)
    except (FileNotFoundError, pd.errors.EmptyDataError):
        return None, []
    c = c[np.isfinite(c.flam) & np.isfinite(c.flam_err) & (c.flam_err > 0)]
    if len(c) < 3:
        return None, []
    z = c.flam / c.flam_err
    return round(float(np.nanmedian(z)), 1), quality(z, c.chi2r) if "chi2r" in c else []


def split(out: Path, summary: dict, disc_mjd: float) -> dict:
    """Write the per-visit spectra of one object and return the summary with "visits" and "best_visit"."""
    from roman_slitless.spectrum import FrameSpectrum, combine, default_bins

    for p in out.glob("*_v[0-9]*.csv"):  # from an earlier split
        p.unlink()
    frames = [f for f in summary.get("frames", []) if f.get("mjd_mid") is not None]
    summary.pop("visits", None)
    summary.pop("best_visit", None)
    if summary.get("mode") != "transient" or not frames:
        return summary
    ks = group([f["mjd_mid"] for f in frames])
    visits = []
    for k in range(max(ks) + 1):
        fr = [f for f, kk in zip(frames, ks) if kk == k]
        mjd = float(np.median([f["mjd_mid"] for f in fr]))
        v = dict(k=k, mjd=round(mjd, 3), phase=round(mjd - disc_mjd, 1), obs_ids=[f["obs_id"] for f in fr], files={}, snr={}, unreliable={})
        for el in sorted({f["element"] for f in fr}):
            name = f"{el.lower()}_combined.csv" if max(ks) == 0 else f"{el.lower()}_v{k}.csv"
            if max(ks) > 0:
                paths = [out / "frames" / f"{f['obs_id']}.csv" for f in fr if f["element"] == el]
                if not all(p.exists() for p in paths):
                    v["missing_frames"] = True  # per-frame spectra deleted: rerun run_batch.py --redo
                    continue
                fs = [FrameSpectrum(pd.read_csv(p), dict(obs_id=p.stem)) for p in paths]
                c = combine(fs, default_bins(el))
                if not len(c):
                    continue
                c.to_csv(out / name, index=False)
            snr, bad = stats(out / name)
            if snr is None:
                continue
            v["files"][el], v["snr"][el] = name, snr
            if bad:
                v["unreliable"][el] = bad
        visits.append(v)
    summary["visits"] = visits

    def score(v):  # reliable before unreliable, then the best median S/N of any element
        good = [s for el, s in v["snr"].items() if el not in v["unreliable"]]
        return (bool(good), max(good or list(v["snr"].values()) or [-np.inf]))
    usable = [v for v in visits if v["files"]]
    summary["best_visit"] = max(usable, key=score)["k"] if usable else None
    return summary


def main(names):
    tg = pd.read_csv(ROOT / "data/targets.csv").drop_duplicates("name").set_index("name")
    names = names or sorted(p.name for p in RES.iterdir() if (p / "summary.json").exists())
    for name in names:
        s_path = RES / name / "summary.json"
        if not s_path.exists() or name not in tg.index:
            continue
        s = json.loads(s_path.read_text())
        if s.get("mode") != "transient":
            continue
        disc = (pd.Timestamp(tg.loc[name, "discdate"]) - MJD0) / pd.Timedelta(days=1)
        s = split(RES / name, s, disc)
        s_path.write_text(json.dumps(s, indent=1, allow_nan=False))
        vs = s.get("visits", [])
        print(f"{name}: {len(vs)} visit(s) " + ", ".join(
            f"v{v['k']} {v['phase']:+.0f} d {len(v['obs_ids'])} fr S/N {v['snr']}{' MISSING FRAMES' if v.get('missing_frames') else ''}{' unreliable' if v['unreliable'] else ''}"
            for v in vs) + f"; best v{s.get('best_visit')}", flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])
