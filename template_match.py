# /// script
# requires-python = ">=3.10"
# dependencies = ["numpy", "scipy", "pandas", "astropy", "sncosmo"]
# ///
"""Template matching of the combined spectra: a redshift for the host, and a type, redshift and phase for the transient.

    uv run template_match.py                 # every object in results/ with a spectrum
    uv run template_match.py 2026zjg 2019ota  # just these

Writes results/<name>/match.json, which build_site.py picks up.

Host: the 12 EAZY FSPS templates (data/templates/eazy/) as a non-negative combination at each z on a
log(1+z) grid; p(z) from chi^2 with the errors inflated by the best reduced chi^2 when that is > 1.

Transient (mode == "transient"): one SN template at a time from sncosmo (SN Ia: Hsiao, SALT3-NIR, Pierel+18
extended SALT2; core collapse: seven Vincenzi+19 host-corrected templates) plus, when the extraction has no
host model, the EAZY host templates at the same z, all non-negative. The phase is held to what TNS allows:
peak between 5 d before and 25 d after discovery (observer frame). The Vincenzi templates stop at 1.1 um
rest, so every transient template is compared over the same rest range, 0.30-1.09 um; the SN Ia templates
are also fitted over everything they cover ("full").

Spectra are 25 nm bins, so the redshift comes from continuum shape and blended features. Treat the
numbers as preliminary, and the class probabilities as relative chi^2 likelihoods, not calibrated.
"""
import json
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import nnls

ROOT = Path(__file__).parent
RES = ROOT / "results"
EAZY = ROOT / "data" / "templates" / "eazy"
SI_TO_CGS = 100.0  # W m^-2 nm^-1 -> erg s^-1 cm^-2 A^-1
UNIT = 1e-17
MJD0 = pd.Timestamp("1858-11-17")

HOST_Z = np.expm1(np.arange(0.0, np.log1p(2.0), 0.0005))
SN_Z = np.expm1(np.arange(np.log1p(0.002), np.log1p(0.5), 0.001))
MIN_HOST_SNR = 10.0  # integrated over the spectrum; below this the host fit is not attempted
COMMON_REST = (3000.0, 10900.0)  # A: every transient template covers this
PEAK_AFTER_DISC = (-5.0, 25.0)   # observer days, peak minus discovery
SN_TEMPLATES = [  # (sncosmo name, version or None, class, label)
    ("hsiao", "3.0", "Ia", "Hsiao"),
    ("salt3-nir", None, "Ia", "SALT3-NIR"),
    ("salt2-extended", None, "Ia", "SALT2-ext (Pierel+18)"),
    ("v19-1999em-corr", None, "II", "SN 1999em (IIP)"),
    ("v19-2008ax-corr", None, "Ibc", "SN 2008ax (IIb)"),
    ("v19-2007y-corr", None, "Ibc", "SN 2007Y (Ib)"),
    ("v19-2013ge-corr", None, "Ibc", "SN 2013ge (Ib/c)"),
    ("v19-2004gq-corr", None, "Ibc", "SN 2004gq (Ic)"),
    ("v19-2007gr-corr", None, "Ibc", "SN 2007gr (Ic)"),
    ("v19-2011ht-corr", None, "IIn", "SN 2011ht (IIn)"),
]


# ---------------------------------------------------------------- data
def load_spectra(name):
    """Point and host spectra per element: dict kind -> list of DataFrames (one per element) in 1e-17 cgs, A."""
    out = {}
    for el in ("prism", "grism"):
        for kind, fname in (("point", f"{el}_combined.csv"), ("host", f"host_{el}_combined.csv")):
            p = RES / name / fname
            if not p.exists():
                continue
            try:
                c = pd.read_csv(p)
            except pd.errors.EmptyDataError:
                continue
            c = c[np.isfinite(c.flam) & np.isfinite(c.flam_err) & (c.flam_err > 0)]
            if len(c) < 5:
                continue
            out.setdefault(kind, []).append(pd.DataFrame(dict(
                element=el.upper(), lo=c.wl_lo * 10.0, hi=c.wl_hi * 10.0, wl=c.wavelength_nm * 10.0,
                f=c.flam * SI_TO_CGS / UNIT, e=c.flam_err * SI_TO_CGS / UNIT)))
    return {k: pd.concat(v, ignore_index=True) for k, v in out.items()}


# ---------------------------------------------------------------- templates
class Cumulative:
    """Bin-averaged f_lambda of a rest-frame spectrum over arbitrary rest-frame bins, via its running integral."""

    def __init__(self, wave, flux):
        self.wave = np.asarray(wave, float)
        flux = np.asarray(flux, float)
        self.cum = np.concatenate([[0.0], np.cumsum(0.5 * (flux[1:] + flux[:-1]) * np.diff(self.wave))])

    def avg(self, lo, hi):
        return (np.interp(hi, self.wave, self.cum) - np.interp(lo, self.wave, self.cum)) / (hi - lo)


def eazy_templates():
    out = []
    for p in sorted(EAZY.glob("fsps_QSF_12_v3_0*.dat")):
        w, f = np.loadtxt(p, unpack=True)
        m = (w > 500) & (w < 60000)
        out.append(Cumulative(w[m], f[m] / np.median(f[m][(w[m] > 5000) & (w[m] < 6000)])))
    if not out:
        raise SystemExit(f"No EAZY templates in {EAZY}")
    return out


def host_matrix(temps, lo, hi, z):
    return np.column_stack([t.avg(lo / (1 + z), hi / (1 + z)) for t in temps])


# Emission-line groups (vacuum rest A, relative strength within the group). Each group is one non-negative
# column, so lines of a series tie the redshift together. Hydrogen ratios are Case B; dust is absorbed by
# keeping Balmer and Paschen as separate groups.
LINE_GROUPS = {
    "Balmer": [(6564.6, 1.0), (4862.7, 0.35), (4341.7, 0.165)],
    "Paschen": [(18756.1, 0.123), (12821.6, 0.056), (10941.1, 0.031), (10052.1, 0.019), (9548.6, 0.013)],
    "[N II]": [(6585.3, 1.0), (6549.9, 0.34)],
    "[S II]": [(6718.3, 1.0), (6732.7, 0.75)],
    "[S III]": [(9533.2, 1.0), (9071.1, 0.41)],
    "He I": [(10833.3, 1.0), (5877.3, 0.25)],
    "[O III]": [(5008.2, 1.0), (4960.3, 0.335)],
    "[O II]": [(3728.5, 1.0)],
    "[Fe II]": [(12570.2, 1.0), (16440.0, 0.75)],
}
LINE_FWHM = (100.0, 200.0, 350.0)  # observed A: instrument + galaxy extent along the dispersion


def line_matrix(lo, hi, z, fwhm):
    """Bin-averaged Gaussian line groups (unit total flux per group's first line)."""
    from scipy.special import erf
    sig = fwhm / 2.3548
    cols = []
    for lines in LINE_GROUPS.values():
        c = np.zeros(len(lo))
        for w, r in lines:
            mu = w * (1 + z)
            c += r * 0.5 * (erf((hi - mu) / (np.sqrt(2) * sig)) - erf((lo - mu) / (np.sqrt(2) * sig))) / (hi - lo)
        cols.append(c)
    return np.column_stack(cols)


def sn_template(name, version, step=2.0):
    import sncosmo
    src = sncosmo.get_source(name, version=version)
    wave = np.arange(max(src.minwave(), 1000.0), min(src.maxwave(), 25000.0), 10.0)
    phases = np.arange(np.ceil(src.minphase()), np.floor(src.maxphase()) + 1e-9, step)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        flux = src.flux(phases, wave)
    norm = np.nanmax(flux)
    return phases, [Cumulative(wave, np.nan_to_num(fl / norm)) for fl in flux], (wave[0], wave[-1])


# ---------------------------------------------------------------- fitting
def solve(A, f, e):
    Aw, fw = A / e[:, None], f / e
    scale = np.where(np.abs(Aw).max(0) > 0, np.abs(Aw).max(0), 1.0)
    coef, rnorm = nnls(Aw / scale, fw, maxiter=50 * A.shape[1])
    return coef / scale, rnorm ** 2


def pz_summary(z, chi2, ndof):
    """p(z) on the grid (flat in z), with errors inflated by the best reduced chi^2 when > 1."""
    best = int(np.argmin(chi2))
    inflate = max(1.0, chi2[best] / max(ndof, 1))
    lnp = -0.5 * (chi2 - chi2[best]) / inflate + np.log(np.gradient(z) + 1e-12)
    p = np.exp(lnp - lnp.max())
    p /= p.sum()
    c = np.cumsum(p)
    q = lambda x: float(np.interp(x, c, z))
    # best chi^2 more than 0.05 (1+z) away: how much the data prefer the best solution
    far = np.abs(np.log1p(z) - np.log1p(z[best])) > 0.05
    dchi2_alt = float((chi2[far].min() - chi2[best]) / inflate) if far.any() else None
    # peaks of p(z) above 10% of the highest
    pk = [i for i in range(1, len(p) - 1) if p[i] >= p[i - 1] and p[i] > p[i + 1] and p[i] > 0.1 * p.max()]
    pk = sorted(pk, key=lambda i: -p[i])[:4]
    return dict(z_best=float(z[best]), z_med=q(0.5), z_lo=q(0.16), z_hi=q(0.84), chi2=float(chi2[best]), ndof=int(ndof),
                chi2r=float(chi2[best] / max(ndof, 1)), dchi2_alt=dchi2_alt, peaks=[float(z[i]) for i in pk],
                reliable=bool(dchi2_alt is not None and dchi2_alt > 9 and len(pk) == 1)), p


def fit_host(spec, temps):
    lo, hi, f, e = (spec[k].to_numpy() for k in ("lo", "hi", "f", "e"))
    ok = np.isfinite(f) & np.isfinite(e) & (e > 0)
    lo, hi, f, e = lo[ok], hi[ok], f[ok], e[ok]
    snr_int = float(f.sum() / np.sqrt((e ** 2).sum()))
    if snr_int < MIN_HOST_SNR:
        return dict(skipped=f"integrated S/N {snr_int:.1f} < {MIN_HOST_SNR:g}", snr=float(np.median(f / e)), n=int(len(f)))
    design = lambda z, w: np.hstack([host_matrix(temps, lo, hi, z), line_matrix(lo, hi, z, w)])
    grid = np.array([[solve(design(z, w), f, e)[1] for w in LINE_FWHM] for z in HOST_Z])
    chi2 = grid.min(1)
    fwhm = LINE_FWHM[int(np.argmin(grid[int(np.argmin(chi2))]))]
    ndof = len(f) - len(temps) - len(LINE_GROUPS)
    summ, p = pz_summary(HOST_Z, chi2, ndof)
    A = design(summ["z_best"], fwhm)
    coef, _ = solve(A, f, e)
    model = A @ coef
    if not np.any(model > 0):
        return dict(skipped="no non-negative template fits", snr=float(np.median(f / e)), n=int(len(f)))
    lines = {k: float(f"{c:.3g}") for k, c in zip(LINE_GROUPS, coef[len(temps):]) if c > 0}
    summ.update(line_fwhm_A=fwhm, lines=lines)
    # p(z) decimated for the site: keep 400 points spaced evenly in log(1+z) up to where it is negligible
    keep = np.unique(np.linspace(0, len(HOST_Z) - 1, 400).astype(int))
    summ.update(snr=float(np.median(f / e)), snr_int=snr_int, n=int(len(f)),
                pz=dict(z=[round(float(x), 4) for x in HOST_Z[keep]], p=[float(f"{x:.3g}") for x in p[keep] / p.max()]),
                model=dict(element=spec.element.to_numpy()[ok].tolist(), wl=[round(x / 1e4, 4) for x in spec.wl.to_numpy()[ok]],
                           f=[float(f"{x:.4g}") for x in model]))
    return summ


def fit_transient(spec, phase_obs, temps, with_host, sn_cache):
    lo0, hi0, f0, e0 = (spec[k].to_numpy() for k in ("lo", "hi", "f", "e"))
    wl0, el0 = spec.wl.to_numpy(), spec.element.to_numpy()
    rows = []
    for name, ver, cls, label in SN_TEMPLATES:
        if name not in sn_cache:
            try:
                sn_cache[name] = sn_template(name, ver)
            except Exception as ex:  # template not available offline, or sncosmo download failed
                print(f"  skip {name}: {ex}", file=sys.stderr)
                sn_cache[name] = None
        if sn_cache[name] is None:
            continue
        phases, cums, (wmin, wmax) = sn_cache[name]
        for rng_name, (rmin, rmax) in (("common", COMMON_REST), ("full", (wmin, wmax))):
            if rng_name == "full" and cls != "Ia":
                continue
            best = None
            for z in SN_Z:
                rlo, rhi = lo0 / (1 + z), hi0 / (1 + z)
                m = (rlo >= max(rmin, wmin)) & (rhi <= min(rmax, wmax))
                if m.sum() < 8:
                    continue
                lo, hi, f, e = lo0[m], hi0[m], f0[m], e0[m]
                Hm = host_matrix(temps, lo, hi, z) if with_host else None
                pmin, pmax = (phase_obs - PEAK_AFTER_DISC[1]) / (1 + z), (phase_obs - PEAK_AFTER_DISC[0]) / (1 + z)
                for ip in np.flatnonzero((phases >= pmin) & (phases <= pmax)):
                    col = cums[ip].avg(lo / (1 + z), hi / (1 + z))[:, None]
                    A = np.hstack([col, Hm]) if with_host else col
                    coef, chi2 = solve(A, f, e)
                    if coef[0] <= 0:
                        continue
                    if best is None or chi2 < best["chi2"]:
                        best = dict(chi2=chi2, z=z, phase=float(phases[ip]), n=int(m.sum()), coef=coef, mask=m, ncol=A.shape[1])
            if best is None:
                continue
            m, z = best["mask"], best["z"]
            col = cums[int(np.flatnonzero(phases == best["phase"])[0])].avg(lo0[m] / (1 + z), hi0[m] / (1 + z))
            sn_part = best["coef"][0] * col
            host_part = host_matrix(temps, lo0[m], hi0[m], z) @ best["coef"][1:] if with_host else np.zeros(m.sum())
            ndof = best["n"] - best["ncol"] - 2  # amplitudes + z + phase
            rows.append(dict(template=name, label=label, cls=cls, range=rng_name, z=float(z), phase=best["phase"],
                             chi2=float(best["chi2"]), n=best["n"], ndof=int(ndof), chi2r=float(best["chi2"] / max(ndof, 1)),
                             host_frac=float(host_part.sum() / max((sn_part + host_part).sum(), 1e-30)),
                             model=dict(element=el0[m].tolist(), wl=[round(x / 1e4, 4) for x in wl0[m]],
                                        f=[float(f"{x:.4g}") for x in sn_part + host_part],
                                        sn=[float(f"{x:.4g}") for x in sn_part])))
    common = sorted([r for r in rows if r["range"] == "common"], key=lambda r: r["chi2"])
    full = sorted([r for r in rows if r["range"] == "full"], key=lambda r: r["chi2"])
    if not common:
        return dict(skipped=f"no template covers rest phase near {phase_obs:+.0f} d (observer, from discovery)")
    inflate = max(1.0, common[0]["chi2r"])
    cls_chi2 = {}
    for r in common:
        cls_chi2[r["cls"]] = min(cls_chi2.get(r["cls"], np.inf), r["chi2"])
    lik = {k: np.exp(-0.5 * (v - common[0]["chi2"]) / inflate) for k, v in cls_chi2.items()}
    tot = sum(lik.values())
    return dict(best=common[0], ranking=[{k: v for k, v in r.items() if k != "model"} for r in common],
                ia_full=full[0] if full else None, p_class={k: round(float(v / tot), 3) for k, v in sorted(lik.items(), key=lambda kv: -kv[1])},
                with_host=with_host, common_rest_um=[COMMON_REST[0] / 1e4, COMMON_REST[1] / 1e4], snr=float(np.median(f0 / e0)))


def match(name, temps, sn_cache, targets):
    s_path = RES / name / "summary.json"
    if not s_path.exists():
        return None
    summ = json.loads(s_path.read_text())
    spec = load_spectra(name)
    if not spec:
        return None
    t = targets.loc[name]
    out = dict(name=name, mode=summ.get("mode", t["mode"]), tns_z=None if pd.isna(t["z"]) else float(t["z"]),
               tns_type=t["type"] if isinstance(t["type"], str) else None, host_model=bool(summ.get("host_model")))
    host_spec = spec.get("host") if "host" in spec else (spec["point"] if out["mode"] == "host" else None)
    if host_spec is not None:
        out["host"] = fit_host(host_spec, temps)
        out["host"]["source"] = "host" if "host" in spec else "point"
    if out["mode"] == "transient" and "point" in spec:
        disc = (pd.Timestamp(t["discdate"]) - MJD0) / pd.Timedelta(days=1)
        mjds = [fr["mjd_mid"] for fr in summ.get("frames", []) if fr.get("mjd_mid") is not None]
        phase_obs = float(np.median(mjds) - disc) if mjds else float(t["phase_min"])
        out["phase_obs"] = phase_obs
        out["transient"] = fit_transient(spec["point"], phase_obs, temps, with_host=not out["host_model"], sn_cache=sn_cache)
    return out


def main(names):
    temps = eazy_templates()
    targets = pd.read_csv(ROOT / "data/targets.csv").drop_duplicates("name").set_index("name")
    names = names or sorted(p.name for p in RES.iterdir() if (p / "summary.json").exists())
    sn_cache = {}
    for name in names:
        res = match(name, temps, sn_cache, targets)
        if res is None:
            continue
        (RES / name / "match.json").write_text(json.dumps(res, indent=1, allow_nan=False, default=float))
        h, tr = res.get("host"), res.get("transient")
        msg = f"{name:10s} {res['mode']:9s} TNS z={res['tns_z']} type={res['tns_type']}"
        if h and "skipped" in h:
            msg += f" | host skipped: {h['skipped']}"
        elif h:
            msg += f" | host z={h['z_best']:.3f} [{h['z_lo']:.3f},{h['z_hi']:.3f}] chi2r={h['chi2r']:.2f} dchi2_alt={h['dchi2_alt']} {'OK' if h['reliable'] else '?'}"
        if tr and "skipped" in tr:
            msg += f" | SN skipped: {tr['skipped']}"
        elif tr:
            b = tr["best"]
            msg += f" | SN {b['label']} z={b['z']:.3f} ph={b['phase']:+.0f} chi2r={b['chi2r']:.2f} P={tr['p_class']}"
        print(msg, flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])
