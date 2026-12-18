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


# A combined spectrum is flagged unreliable (and shown without an S/N) when it looks like a bad
# extraction rather than a faint source: many bins far below zero (over-subtracted background or a
# neighbour's trace), frames that disagree with each other, or a clearly negative median.
BAD_NEG_FRAC = 0.2   # fraction of bins below -2 sigma
BAD_CHI2R = 2.0      # median chi2/dof of the frames about the combined flux, per bin
BAD_MEDIAN_SNR = -1.0


def quality(z: pd.Series, chi2r: pd.Series) -> list[str]:
    why = []
    if (z < -2).mean() >= BAD_NEG_FRAC:
        why.append(f"{(z < -2).mean():.0%} of bins below -2 sigma")
    if np.nanmedian(chi2r) > BAD_CHI2R:
        why.append(f"frames disagree (median chi2/dof {np.nanmedian(chi2r):.1f})")
    if np.median(z) < BAD_MEDIAN_SNR:
        why.append(f"median S/N {np.median(z):.1f}")
    return why


MIN_TIER_SNR = 5.0  # median per-bin S/N for a spectrum to count towards the "spectrum" tier
MAX_RELIABLE_CHI2R = 10.0  # a host fit worse than this does not describe the spectrum, whatever its p(z)
TNS_MATCH_DZ = 0.02        # our free-z host fit must land within this x (1+z) of the TNS redshift
# Host redshifts do not count as reliable until the host fit passes its own test: on 2026-12-17 the free-z fit
# recovered the TNS redshift for 1 of the 17 hosts that have one (2021lvk, S/N ~740, and 2025ixn, S/N 250,
# among the failures). Set True once template_match.py's host fit recovers known redshifts.
HOST_Z_VALIDATED = False
# A supernova type from our template match counts as measured only when something independent backs it: a TNS
# classification of the same class, or a transient bright enough (discovery mag <= this) that host light leaking
# into the point source does not dominate. 2026anif (23.8 mag, no TNS type) is the case this keeps out.
MAX_UNVALIDATED_DISCMAG = 21.0
TNS_CLASS = {"Ia": ("SN Ia",), "II": ("SN II", "SN IIP", "SN IIL"), "IIb": ("SN IIb",), "IIn": ("SN IIn",),
             "Ibc": ("SN Ib", "SN Ic", "SN Ib/c", "SN Ic-BL")}


def tns_agrees(cls: str, tns_type: str) -> bool:
    t = tns_type.split("[")[0].strip()
    return any(t == a or (a == "SN Ia" and t.startswith("SN Ia-")) for a in TNS_CLASS.get(cls, ()))


def tier(rec: dict, match: dict | None) -> tuple[str, str]:
    """Which of the table's three tiers an object is in, and why.

    measured   our spectrum gives something: a supernova type (when TNS does not call it something other than a
               SN), a reliable free-z host redshift, or a host spectrum consistent with the TNS redshift;
    spectrum   a host spectrum, or a point-source spectrum, with median S/N >= MIN_TIER_SNR and not flagged, but no
               measurement; point-source spectra of transients are not validated (the host/point split leaks host
               light into the point source), and one that template_match.py found far brighter than the
               discovery magnitude does not count;
    checked    we looked and there is nothing usable; the reason says why.
    """
    f = rec.get("fit") or {}
    h = (match or {}).get("host") or {}
    tns_type = rec.get("type") or ""
    if f.get("sn") and (not tns_type or tns_type.startswith("SN")):
        if tns_type and tns_agrees(f["sn_cls"], tns_type):
            return "measured", f"SN {f['sn_cls']} from the transient spectrum, as TNS classifies it"
        dm = rec.get("discmag")
        if not tns_type and dm is not None and dm <= MAX_UNVALIDATED_DISCMAG:
            return "measured", f"SN {f['sn_cls']} from the transient spectrum (bright transient, {dm:.1f} mag)"
        if not tns_type:
            return "spectrum", (f"SN {f['sn_cls']} candidate (z ~ {f['sn_z']:.2f}): template match on a faint transient, "
                                "not independently confirmed")
        return "spectrum", f"our template match (SN {f['sn_cls']}) disagrees with the TNS type {tns_type}"
    # "consistent with TNS" (tns_consistent) is judged with errors inflated by chi2r, so a fit that describes
    # nothing (chi2r ~ 1e5) is consistent with any redshift: ask instead that the free fit finds the TNS z
    if not HOST_Z_VALIDATED:
        h = {}
    if h.get("z_source") == "fit" and h.get("reliable") and h.get("chi2r", 1e9) <= MAX_RELIABLE_CHI2R:
        return "measured", "redshift from the host spectrum"
    free = h.get("free") or {}
    if (h.get("z_source") == "TNS" and free.get("reliable") and h.get("chi2r", 1e9) <= MAX_RELIABLE_CHI2R
            and abs(free["z_best"] - h["z_best"]) <= TNS_MATCH_DZ * (1 + h["z_best"])):
        return "measured", "host spectrum recovers the TNS redshift"
    t = (match or {}).get("transient") or {}
    too_bright = "brighter than the discovery" in (t.get("skipped") or "")
    un = rec.get("unreliable") or {}
    good = {f"{el}.{k}" for el, d in (rec.get("spectra") or {}).items() for k, v in d.items()
            if v is not None and v >= MIN_TIER_SNR and f"{el}.{k}" not in un}
    if any(g.endswith(".host") for g in good):
        return "spectrum", "host spectrum; host redshifts not yet validated" if not HOST_Z_VALIDATED else "host spectrum, no secure redshift"
    if any(g.endswith(".point") for g in good):
        if too_bright:
            return "checked", "point spectrum far brighter than the transient at discovery: host light"
        if rec.get("mode") == "transient":
            return "spectrum", "point-source spectrum only, not validated"
        return "spectrum", "spectrum, no secure redshift"
    if rec.get("status") == "pending":
        return "checked", "not extracted yet"
    if not rec.get("spectra"):
        return "checked", "no usable frames" if rec.get("status") != "ok" else "no trace detected"
    if un:
        ws = [w for v in un.values() for w in v]
        kinds = [k for k, key in (("many bins far below zero", "bins below"), ("frames disagree", "frames disagree"),
                                  ("negative flux", "median S/N")) if any(key in w for w in ws)]
        return "checked", "bad extraction: " + ", ".join(kinds)
    return "checked", f"too faint: median S/N per bin below {MIN_TIER_SNR:g}"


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
    out = dict(
        wl=[round(x / 1000, 4) for x in c.wavelength_nm],
        f=[float(f"{x:.4g}") for x in f], e=[float(f"{x:.3g}") for x in e],
        n=[int(x) for x in c.nframes],
        snr=round(float(np.nanmedian(f / e)), 1),
        unreliable=quality(c.flam / c.flam_err, c.chi2r) if "chi2r" in c else [],
    )
    nat = native(path.with_name(path.stem + "_native.csv"))
    if nat:
        out["native"] = nat
    return out


def native(path: Path):
    """Native-resolution stack (native.py), two detector rows per bin, for the page's rebin control; or None."""
    if not path.exists():
        return None
    try:
        c = pd.read_csv(path)
    except pd.errors.EmptyDataError:
        return None
    c = c[np.isfinite(c.flam) & np.isfinite(c.flam_err) & (c.flam_err > 0)]
    if len(c) < 3:
        return None
    f, e = c.flam * SI_TO_CGS / UNIT, c.flam_err * SI_TO_CGS / UNIT
    return dict(wl=[round(x / 1000, 5) for x in c.wavelength_nm], lo=[round(x / 1000, 5) for x in c.wl_lo],
                hi=[round(x / 1000, 5) for x in c.wl_hi], f=[float(f"{x:.4g}") for x in f], e=[float(f"{x:.3g}") for x in e])


def main():
    tg = pd.read_csv(ROOT / "data/targets.csv")
    hp = ROOT / "data/hosts.csv"  # from associate_hosts.py (a host-association plugin), when it has been run
    hosts = pd.read_csv(hp).set_index("name") if hp.exists() else pd.DataFrame()
    # TNS objects whose discovery instrument is Roman - WFI (TNS search, discovery_instrument=312)
    rp = ROOT / "data/roman_discoveries.csv"
    roman = pd.read_csv(rp, dtype=str).fillna("").set_index("name") if rp.exists() else pd.DataFrame()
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
        if name in roman.index:
            r = roman.loc[name]
            rec["roman"] = dict(internal_name=r.internal_name, groups=r.groups, source=r.disc_source)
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
                    if kind == "point" and len(s.get("visits") or []) > 1:
                        continue  # stacked across epochs: replaced by the per-visit spectra below
                    sp = spectrum(RES / name / fname)
                    if sp:
                        spectra.setdefault(el.upper(), {})[kind] = sp
                        shutil.copy(RES / name / fname, OUT / "csv" / f"{name}_{kind}_{el}.csv")
                        if "native" in sp:
                            shutil.copy(RES / name / fname.replace(".csv", "_native.csv"), OUT / "csv" / f"{name}_{kind}_{el}_native.csv")
            # transients: one point-source spectrum per visit (visits.py); the table and the default view use
            # the best visit, never a stack across epochs
            visits = s.get("visits") or []
            if len(visits) > 1:
                dv = []
                for v in visits:
                    vsp = {}
                    for EL, fname in v.get("files", {}).items():
                        sp = spectrum(RES / name / fname)
                        if sp:
                            vsp[EL] = sp
                            shutil.copy(RES / name / fname, OUT / "csv" / f"{name}_point_{EL.lower()}_v{v['k']}.csv")
                            if "native" in sp:
                                shutil.copy(RES / name / fname.replace(".csv", "_native.csv"),
                                            OUT / "csv" / f"{name}_point_{EL.lower()}_v{v['k']}_native.csv")
                    dv.append(dict(k=v["k"], mjd=v["mjd"], phase=v["phase"], nframes=len(v["obs_ids"]), spectra=vsp,
                                   missing_frames=bool(v.get("missing_frames"))))
                detail["visits"] = dv
                detail["best_visit"] = s.get("best_visit")
                best = next((v for v in dv if v["k"] == s.get("best_visit")), None)
                for EL in (best or {}).get("spectra", {}):
                    spectra.setdefault(EL, {}).setdefault("point", dict(best["spectra"][EL], visit=best["k"]))
                rec["n_visits"] = len(dv)
                rec["best_phase"] = best["phase"] if best else None
            detail["spectra"] = spectra
            rec["spectra"] = {el: {k: v["snr"] for k, v in d.items()} for el, d in spectra.items()}
            bad = {f"{el}.{k}": v["unreliable"] for el, d in spectra.items() for k, v in d.items() if v["unreliable"]}
            if bad:
                rec["unreliable"] = bad
            m_path = RES / name / "match.json"  # from template_match.py
            if m_path.exists():
                mt = json.loads(m_path.read_text())
                h = mt.get("host") or {}
                t = mt.get("transient") or {}
                fit = {}
                if "z_best" in h:
                    fit.update(z=rnd(h["z_best"], 4), z_lo=rnd(h["z_lo"], 4), z_hi=rnd(h["z_hi"], 4), reliable=h["reliable"],
                               z_source=h.get("z_source", "fit"), tns_ok=h.get("tns_consistent"))
                    if not HOST_Z_VALIDATED:  # no ticks on the table for a fit that has not passed its test
                        fit.update(reliable=False, tns_ok=None)
                if "best" in t:
                    fit.update(sn=t["best"]["label"], sn_cls=t["best"]["cls"], sn_z=rnd(t["best"]["z"], 3),
                               p_cls=t["p_class"].get(t["best"]["cls"]))
                rec["fit"] = detail["fit"] = fit or None
                detail["match"] = mt
            rec["tier"], rec["tier_reason"] = tier(rec, detail.get("match"))
            detail.update(tier=rec["tier"], tier_reason=rec["tier_reason"])
            (OUT / "objects" / f"{name}.json").write_text(json.dumps(deep(detail), separators=(",", ":"), allow_nan=False))
        if "tier" not in rec:
            rec["tier"], rec["tier_reason"] = tier(rec, None)
        catalog.append(rec)
    meta = dict(built=datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC"), n=len(catalog),
                n_done=sum(c["status"] != "pending" for c in catalog),
                n_spectra=sum(bool(c["spectra"]) for c in catalog),
                n_roman=sum("roman" in c for c in catalog),
                n_unreliable=sum("unreliable" in c for c in catalog),
                tiers={k: sum(c["tier"] == k for c in catalog) for k in ("measured", "spectrum", "checked")})
    (OUT / "catalog.json").write_text(json.dumps(deep(dict(meta=meta, objects=catalog)), separators=(",", ":"), allow_nan=False))
    print(f"{meta['n']} objects, {meta['n_done']} extracted, {meta['n_spectra']} with a spectrum -> {OUT}")


if __name__ == "__main__":
    main()
