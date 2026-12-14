"""Turn results/ into the static site's data: site/data/catalog.json, site/data/objects/<name>.json and CSV downloads.

    python build_site.py

The pages themselves (site/index.html, site/object.html, site/assets/) are static files; this script
only writes site/data/. Fluxes are in units of 1e-17 erg s^-1 cm^-2 A^-1, wavelengths in microns.
"""
import json
import math
import shutil
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).parent
RES = ROOT / "results"
OUT = ROOT / "site" / "data"
SI_TO_CGS = 100.0  # W m^-2 nm^-1 -> erg s^-1 cm^-2 A^-1
UNIT = 1e-17
MJD0 = pd.Timestamp("1858-11-17")


def rnd(v, n):
    return None if v is None or (isinstance(v, float) and not math.isfinite(v)) else round(v, n)


def clean(v):
    if isinstance(v, float) and not math.isfinite(v):
        return None
    if isinstance(v, (np.floating,)):
        return clean(float(v))
    if isinstance(v, (np.integer,)):
        return int(v)
    return v


def deep(o):
    if isinstance(o, dict):
        return {k: deep(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [deep(v) for v in o]
    return clean(o)


def spectrum(path: Path):
    """Combined spectrum as compact columns, or None."""
    if not path.exists():
        return None
    try:
        c = pd.read_csv(path)
    except pd.errors.EmptyDataError:  # no bins, or still being written by run_batch
        return None
    c = c[np.isfinite(c.flam) & np.isfinite(c.flam_err) & (c.flam_err > 0)]
    if len(c) < 3:
        return None
    f, e = c.flam * SI_TO_CGS / UNIT, c.flam_err * SI_TO_CGS / UNIT
    return dict(
        wl=[round(x / 1000, 4) for x in c.wavelength_nm],
        f=[float(f"{x:.4g}") for x in f], e=[float(f"{x:.3g}") for x in e],
        n=[int(x) for x in c.nframes],
        snr=round(float(np.nanmedian(f / e)), 1),
    )


def main():
    tg = pd.read_csv(ROOT / "data/targets.csv")
    hp = ROOT / "data/hosts.csv"  # from associate_hosts.py (a host-association plugin), when it has been run
    hosts = pd.read_csv(hp).set_index("name") if hp.exists() else pd.DataFrame()
    if OUT.exists():
        shutil.rmtree(OUT)
    (OUT / "objects").mkdir(parents=True)
    (OUT / "csv").mkdir()
    catalog = []
    for t in tg.to_dict("records"):
        name = t["name"]
        disc_mjd = (pd.Timestamp(t["discdate"]) - MJD0) / pd.Timedelta(days=1)
        rec = dict(name=name, prefix=t["prefix"], ra=t["ra"], dec=t["dec"], type=t["type"] if isinstance(t["type"], str) else "",
                   internal_names=t["internal_names"] if isinstance(t["internal_names"], str) else "",
                   z=clean(t["z"]), discdate=t["discdate"], discmag=clean(t["discmag"]), group=t["group"],
                   mode=t["mode"], n_prism=t["n_prism"], n_grism=t["n_grism"],
                   phase_min=clean(round(t["phase_min"], 1)), phase_max=clean(round(t["phase_max"], 1)),
                   status="pending", host_model=False, spectra={})
        if name in hosts.index:
            h = hosts.loc[name]
            h = h.iloc[0] if isinstance(h, pd.DataFrame) else h
            rec["host"] = {k: clean(v) if not isinstance(v, str) else v for k, v in h.items()}
        s_path = RES / name / "summary.json"
        if s_path.exists():
            s = json.loads(s_path.read_text())
            rec["status"] = s.get("status", "error")
            rec["host_model"] = bool(s.get("host_model"))
            detail = dict(rec)
            frames = []
            for m in s.get("frames", []):
                frames.append(dict(
                    obs_id=m["obs_id"], element=m["element"], detector=m["detector"], mjd=rnd(m["mjd_mid"], 4),
                    phase=rnd(m["mjd_mid"] - disc_mjd, 1) if m["mjd_mid"] is not None else None, exptime=rnd(m["exptime"], 1),
                    trace_snr=rnd(m["trace_snr"], 1), wavelength_from=m["wavelength_from"],
                    tie=m["tie"]["source"], model=m["model"]))
            detail["frames"] = sorted(frames, key=lambda f: (f["element"], f["mjd"] or 0))
            detail["failed"] = s.get("failed", {})
            detail["error"] = s.get("error")
            spectra = {}
            for el in ("prism", "grism"):
                for kind, fname in (("point", f"{el}_combined.csv"), ("host", f"host_{el}_combined.csv")):
                    sp = spectrum(RES / name / fname)
                    if sp:
                        spectra.setdefault(el.upper(), {})[kind] = sp
                        shutil.copy(RES / name / fname, OUT / "csv" / f"{name}_{kind}_{el}.csv")
            detail["spectra"] = spectra
            rec["spectra"] = {el: {k: v["snr"] for k, v in d.items()} for el, d in spectra.items()}
            m_path = RES / name / "match.json"  # from template_match.py
            if m_path.exists():
                mt = json.loads(m_path.read_text())
                h = mt.get("host") or {}
                t = mt.get("transient") or {}
                fit = {}
                if "z_best" in h:
                    fit.update(z=rnd(h["z_best"], 4), z_lo=rnd(h["z_lo"], 4), z_hi=rnd(h["z_hi"], 4), reliable=h["reliable"])
                if "best" in t:
                    fit.update(sn=t["best"]["label"], sn_cls=t["best"]["cls"], sn_z=rnd(t["best"]["z"], 3),
                               p_cls=t["p_class"].get(t["best"]["cls"]))
                rec["fit"] = detail["fit"] = fit or None
                detail["match"] = mt
            (OUT / "objects" / f"{name}.json").write_text(json.dumps(deep(detail), separators=(",", ":"), allow_nan=False))
        catalog.append(rec)
    meta = dict(built=datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC"), n=len(catalog),
                n_done=sum(c["status"] != "pending" for c in catalog),
                n_spectra=sum(bool(c["spectra"]) for c in catalog))
    (OUT / "catalog.json").write_text(json.dumps(deep(dict(meta=meta, objects=catalog)), separators=(",", ":"), allow_nan=False))
    print(f"{meta['n']} objects, {meta['n_done']} extracted, {meta['n_spectra']} with a spectrum -> {OUT}")


if __name__ == "__main__":
    main()
