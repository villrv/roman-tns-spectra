# /// script
# requires-python = ">=3.10"
# dependencies = ["numpy", "scipy", "pandas", "astropy", "sncosmo"]
# ///
"""Template matching of the combined spectra: a redshift for the host, and a type, redshift and phase for the transient.

    uv run template_match.py                 # every object in results/ with a spectrum
    uv run template_match.py 2026zjg 2019ota  # just these

Writes results/<name>/match.json, which build_site.py picks up. A transient seen in more than one visit
(visits.py) is fitted per visit at that visit's phase ("visits"); "transient" is the best visit's fit.

Host: at the TNS redshift when TNS has one (the free-z fit is kept as a check); otherwise the 12 EAZY FSPS templates (data/templates/eazy/) as a non-negative combination at each z on a
log(1+z) grid; p(z) from chi^2 with the errors inflated by the best reduced chi^2 when that is > 1.

Transient (mode == "transient"): within +-0.02 (1+z) of the TNS redshift when TNS has one; one SN template at a time from sncosmo (SN Ia: Hsiao, SALT3-NIR, Pierel+18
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
    ("v19-2008ax-corr", None, "IIb", "SN 2008ax (IIb)"),
    ("v19-2007y-corr", None, "Ibc", "SN 2007Y (Ib)"),
    ("v19-2013ge-corr", None, "Ibc", "SN 2013ge (Ib/c)"),
    ("v19-2004gq-corr", None, "Ibc", "SN 2004gq (Ic)"),
    ("v19-2007gr-corr", None, "Ibc", "SN 2007gr (Ic)"),
    ("v19-2011ht-corr", None, "IIn", "SN 2011ht (IIn)"),
]


# ---------------------------------------------------------------- data
def load_spectra(name, point_files=None):
    """Point and host spectra per element: dict kind -> list of DataFrames (one per element) in 1e-17 cgs, A.

    point_files: {ELEMENT: file name} of one visit (visits.py) instead of <element>_combined.csv."""
    out = {}
    for el in ("prism", "grism"):
        pt = f"{el}_combined.csv" if point_files is None else point_files.get(el.upper())
        for kind, fname in (("point", pt), ("host", f"host_{el}_combined.csv")):
            if fname is None:
                continue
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
    return {k: align_grism(pd.concat(v, ignore_index=True)) for k, v in out.items()}


GRISM_SHIFT_NM = -15.0  # grism minus prism: mean of the high-S/N transients (2026wpy -17.5, 2026zjg -12.5)


def align_grism(spec):
    """Put the grism on the prism's wavelength and flux scale.

    The grism wavelength solution is offset and its flux scale differs, so where both elements overlap the
    grism is shifted (nm grid) and scaled to best match the prism (chi^2 with both errors). The shift and scale
    are kept in spec.attrs["grism_align"]; no change when there is no prism or too little overlap.
    """
    g, p = spec[spec.element == "GRISM"], spec[spec.element == "PRISM"]
    spec.attrs["grism_align"] = None
    if g.empty or p.empty:
        return spec
    trials = []
    for dnm in np.arange(-30.0, 30.1, 2.5):
        wl = g.wl.to_numpy() + 10 * dnm
        m = (wl > p.wl.min()) & (wl < p.wl.max())
        if m.sum() < 8:
            continue
        fp = np.interp(wl[m], p.wl, p.f)
        ep = np.interp(wl[m], p.wl, p.e)
        fg, eg = g.f.to_numpy()[m], g.e.to_numpy()[m]
        w = 1 / (ep ** 2 + eg ** 2)
        sc = float(np.sum(w * fp * fg) / np.sum(w * fg ** 2)) if np.sum(w * fg ** 2) > 0 else np.nan
        if not np.isfinite(sc) or sc <= 0:
            continue
        chi2 = float(np.sum((fp - sc * fg) ** 2 / (ep ** 2 + (sc * eg) ** 2)))
        trials.append(dict(shift_nm=float(dnm), scale=sc, chi2=chi2, chi2r=chi2 / m.sum(), n=int(m.sum())))
    if not trials:
        return spec
    best = min(trials, key=lambda t: t["chi2"])
    default = min(trials, key=lambda t: abs(t["shift_nm"] - GRISM_SHIFT_NM))
    # keep the object's own shift only when it beats the default offset clearly (errors inflated by chi2r)
    best["source"] = "this object"
    if (default["chi2"] - best["chi2"]) / max(1.0, best["chi2r"]) < 9:
        best = dict(default, source=f"default {GRISM_SHIFT_NM:+g} nm")
    best = {k: (round(v, 3) if isinstance(v, float) else v) for k, v in best.items() if k != "chi2"}
    if not (0.3 < best["scale"] < 3.0):
        return spec
    gi = spec.element == "GRISM"
    for c in ("lo", "hi", "wl"):
        spec.loc[gi, c] = spec.loc[gi, c] + 10 * best["shift_nm"]
    spec.loc[gi, "f"] *= best["scale"]
    spec.loc[gi, "e"] *= best["scale"]
    spec.attrs["grism_align"] = best
    return spec


# Broad lines for classification (rest A). Paγ and He I 10830 are 11 nm apart, one 25 nm bin: one blend.
DIAG_LINES = [("Hα", 6564.6), ("Paδ", 10052.1), ("He I 1.083 + Paγ", 10885.0), ("Paβ", 12821.6), ("Paα", 18756.1)]
HYDROGEN = ("Hα", "Paβ", "Paα")  # unblended hydrogen lines
LINE_VFWHM = (3000.0, 6000.0, 10000.0)  # km/s
LINE_VSHIFT = (-3000.0, -1500.0, 0.0)   # km/s; P Cygni emission peaks sit at or blueward of rest


def line_diagnostics(spec, z, snr_det=5.0):
    """Broad Gaussian emission on a linear local continuum, per line, at a fixed z."""
    from scipy.special import erf
    lo0, hi0, wl0, f0, e0 = (spec[k].to_numpy() for k in ("lo", "hi", "wl", "f", "e"))
    out = {}
    for name, rest in DIAG_LINES:
        best = None
        for vs in LINE_VSHIFT:
            mu = rest * (1 + z) * (1 + vs / 3e5)
            m = np.abs(wl0 - mu) < 0.07 * mu  # +-7% window: about +-3 line widths
            if m.sum() < 8:
                continue
            lo, hi, wl, f, e = lo0[m], hi0[m], wl0[m], f0[m], e0[m]
            for vf in LINE_VFWHM:
                sig = mu * vf / 3e5 / 2.3548
                g = 0.5 * (erf((hi - mu) / (np.sqrt(2) * sig)) - erf((lo - mu) / (np.sqrt(2) * sig))) / (hi - lo)
                A = np.column_stack([np.ones_like(wl), (wl - mu) / mu, g])
                Aw, fw = A / e[:, None], f / e
                coef, *_ = np.linalg.lstsq(Aw, fw, rcond=None)
                chi2 = float(np.sum((fw - Aw @ coef) ** 2))
                cov = np.linalg.inv(Aw.T @ Aw) * max(1.0, chi2 / max(len(f) - 3, 1))
                if best is None or chi2 < best["chi2"]:
                    best = dict(chi2=chi2, flux=float(coef[2]), err=float(np.sqrt(cov[2, 2])), vfwhm=vf, vshift=vs,
                                n=int(m.sum()), cont=float(coef[0]))
        if best is None:
            continue
        snr = best["flux"] / best["err"]
        out[name] = dict(snr=round(snr, 1), flux=float(f"{best['flux']:.3g}"), ew_A=float(f"{best['flux'] / best['cont'] / (1 + z):.3g}") if best["cont"] > 0 else None,
                         fwhm_kms=best["vfwhm"], shift_kms=best["vshift"], n=best["n"], detected=bool(snr >= snr_det))
    return out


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


def fit_host(spec, temps, z_fix=None):
    """Host fit. With z_fix (the TNS redshift) the reported model and lines are at that z; the free-z p(z)
    is still computed, as a check of the TNS value and of our wavelength scale."""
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
    summ["z_source"] = "fit"
    if z_fix is not None:
        inflate = max(1.0, summ["chi2r"])
        chi2_fix = np.array([solve(design(z_fix, w), f, e)[1] for w in LINE_FWHM])
        fwhm = LINE_FWHM[int(np.argmin(chi2_fix))]
        free = {k: summ[k] for k in ("z_best", "z_lo", "z_hi", "reliable", "dchi2_alt", "peaks")}
        dchi2_tns = float((chi2_fix.min() - summ["chi2"]) / inflate)
        summ.update(z_source="TNS", free=free, dchi2_tns=dchi2_tns, tns_consistent=bool(dchi2_tns <= 9),
                    z_best=float(z_fix), z_med=float(z_fix), z_lo=float(z_fix), z_hi=float(z_fix),
                    chi2=float(chi2_fix.min()), chi2r=float(chi2_fix.min() / max(ndof, 1)), reliable=True)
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


MIN_SN_MEDIAN_SNR = 5.0  # median per-bin S/N of the point-source spectrum below which no SN fit is attempted
MAX_NEG_FRAC = 0.2       # as build_site.py's "unreliable": this fraction of bins below -2 sigma means a bad extraction
MAX_FREE_Z_CHI2R = 3.0   # without a TNS redshift the type, z and phase are all free: only a good fit counts
MIN_FIT_BINS = 15        # fewer bins than this inside a template's range: no classification
MAX_BRIGHTER_THAN_DISC = 1.0  # mag: a point spectrum brighter than the discovery magnitude by more than this
SYNTH_BAND = (10500.0, 14500.0)  # A, observed: where its magnitude is measured (prism and grism both cover it)
# is host light the point source took up (roman-slitless's host+point split is degenerate for faint transients
# on brighter hosts), not the transient: on 33 visits near discovery the point spectra were a median 1.2 mag
# too bright and never fainter, and 95 visits more than 80 d after discovery were still "detected"


def synth_mag(spec):
    """AB magnitude of the mean f_lambda over SYNTH_BAND, or None (too few bins, or not positive)."""
    m = (spec.wl >= SYNTH_BAND[0]) & (spec.wl <= SYNTH_BAND[1])
    if m.sum() < 5:
        return None
    flam = float(spec.f[m].mean()) * UNIT
    lam = 0.5 * (SYNTH_BAND[0] + SYNTH_BAND[1])
    fnu = flam * lam ** 2 / 2.998e18
    return float(-2.5 * np.log10(fnu) - 48.6) if fnu > 0 else None


def transient_gate(spec, discmag=None):
    """Reason not to classify this spectrum, or None. Template fits to noise give confident-looking but
    meaningless classes, so low-S/N or badly extracted spectra are not fitted, nor ones far brighter than the
    transient was at discovery (host light, see MAX_BRIGHTER_THAN_DISC)."""
    z = (spec.f / spec.e).to_numpy()
    mag = synth_mag(spec)
    if discmag is not None and mag is not None and mag < discmag - MAX_BRIGHTER_THAN_DISC:
        return (f"point spectrum AB {mag:.1f} at 1.05-1.45 um is {discmag - mag:.1f} mag brighter than the discovery "
                f"magnitude {discmag:.1f}: host light, not the transient")
    med, neg = float(np.median(z)), float(np.mean(z < -2))
    if neg >= MAX_NEG_FRAC:
        return f"bad extraction: {neg:.0%} of bins below -2 sigma"
    if med < MIN_SN_MEDIAN_SNR:
        return f"median S/N per bin {med:.1f} < {MIN_SN_MEDIAN_SNR:g}"
    return None


def fit_transient(spec, phase_obs, temps, with_host, sn_cache, z_ref=None, discmag=None):
    why = transient_gate(spec, discmag)
    mag = synth_mag(spec)
    if why:
        return dict(skipped=f"not classified: {why}", snr=float(np.median(spec.f / spec.e)), synth_mag=mag)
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
            zgrid = SN_Z if z_ref is None else SN_Z[np.abs(SN_Z - z_ref) <= 0.02 * (1 + z_ref)]
            for z in zgrid:
                rlo, rhi = lo0 / (1 + z), hi0 / (1 + z)
                m = (rlo >= max(rmin, wmin)) & (rhi <= min(rmax, wmax))
                if m.sum() < MIN_FIT_BINS:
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
                    # bins outside the template's range count as chi2 = 1 each, so that a redshift or template
                    # covering less of the spectrum does not win just by fitting fewer points
                    score = chi2 + (len(f0) - m.sum())
                    if best is None or score < best["score"]:
                        best = dict(score=score, chi2=chi2, z=z, phase=float(phases[ip]), n=int(m.sum()), coef=coef, mask=m, ncol=A.shape[1])
            if best is None:
                continue
            m, z = best["mask"], best["z"]
            col = cums[int(np.flatnonzero(phases == best["phase"])[0])].avg(lo0[m] / (1 + z), hi0[m] / (1 + z))
            sn_part = best["coef"][0] * col
            host_part = host_matrix(temps, lo0[m], hi0[m], z) @ best["coef"][1:] if with_host else np.zeros(m.sum())
            ndof = best["n"] - best["ncol"] - 2  # amplitudes + z + phase
            rows.append(dict(_mask=m, _mod=sn_part + host_part, template=name, label=label, cls=cls, range=rng_name, z=float(z), phase=best["phase"],
                             chi2=float(best["chi2"]), score=float(best["score"]), n=best["n"], ndof=int(ndof), chi2r=float(best["chi2"] / max(ndof, 1)),
                             host_frac=float(host_part.sum() / max((sn_part + host_part).sum(), 1e-30)),
                             model=dict(element=el0[m].tolist(), wl=[round(x / 1e4, 4) for x in wl0[m]],
                                        f=[float(f"{x:.4g}") for x in sn_part + host_part],
                                        sn=[float(f"{x:.4g}") for x in sn_part])))
    common = sorted([r for r in rows if r["range"] == "common"], key=lambda r: r["score"])
    full = sorted([r for r in rows if r["range"] == "full"], key=lambda r: r["score"])
    if not common:
        return dict(skipped=f"not classified: no template covers {MIN_FIT_BINS}+ bins near rest phase {phase_obs:+.0f} d (observer, from discovery)",
                    snr=float(np.median(f0 / e0)))
    inflate = max(1.0, common[0]["chi2r"])
    cls_chi2 = {}
    for r in common:
        cls_chi2[r["cls"]] = min(cls_chi2.get(r["cls"], np.inf), r["score"])
    lik = {k: np.exp(-0.5 * (v - common[0]["score"]) / inflate) for k, v in cls_chi2.items()}
    # Hydrogen lines outside the compared range decide H-rich vs H-poor, which the templates cannot see there.
    z_lines = z_ref if z_ref is not None else common[0]["z"]
    lines = line_diagnostics(spec, z_lines)
    h_det = [k for k in HYDROGEN if lines.get(k, {}).get("detected")]
    h_ia = h_det
    if h_det and full:
        # An SN Ia has near-IR emission of its own near Pa beta: ask whether the line survives once the best
        # full-range Ia template is subtracted.
        res = spec.copy()
        res.loc[full[0]["_mask"], "f"] = res.f.to_numpy()[full[0]["_mask"]] - full[0]["_mod"]
        res_lines = line_diagnostics(res[full[0]["_mask"]], z_lines)
        h_ia = [k for k in h_det if res_lines.get(k, {}).get("detected")]
    if h_det:
        lik = {k: (0.0 if k == "Ibc" or (k == "Ia" and h_ia) else v) for k, v in lik.items()}
        if sum(lik.values()) == 0:
            lik = {k: 1.0 for k in ("II", "IIn", "IIb") if k in cls_chi2}
    strip = lambda r: {k: v for k, v in r.items() if not k.startswith("_")}
    common, full = [strip(r) for r in common], [strip(r) for r in full]
    tot = sum(lik.values())
    p_class = {k: round(float(v / tot), 3) for k, v in sorted(lik.items(), key=lambda kv: -kv[1])}
    top = next(iter(p_class))
    best = next(r for r in common if r["cls"] == top)  # best template of the most likely class, after the line checks
    if z_ref is None and best["chi2r"] > MAX_FREE_Z_CHI2R:
        return dict(skipped=f"not classified: no TNS redshift and the best fit ({best['label']}, z={best['z']:.3f}) has chi2r {best['chi2r']:.1f} > {MAX_FREE_Z_CHI2R:g}",
                    snr=float(np.median(f0 / e0)))
    return dict(lines=lines, lines_z=float(z_lines), hydrogen=h_det, hydrogen_after_ia=h_ia, best=best, ranking=[{k: v for k, v in r.items() if k != "model"} for r in common],
                ia_full=full[0] if full else None, p_class={k: round(float(v / tot), 3) for k, v in sorted(lik.items(), key=lambda kv: -kv[1])},
                with_host=with_host, common_rest_um=[COMMON_REST[0] / 1e4, COMMON_REST[1] / 1e4], snr=float(np.median(f0 / e0)),
                synth_mag=mag)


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
               tns_type=t["type"] if isinstance(t["type"], str) else None, host_model=bool(summ.get("host_model")),
               discmag=None if pd.isna(t["discmag"]) else float(t["discmag"]))
    out["grism_align"] = {k: v.attrs.get("grism_align") for k, v in spec.items() if v.attrs.get("grism_align")} or None
    host_spec = spec.get("host") if "host" in spec else (spec["point"] if out["mode"] == "host" else None)
    if host_spec is not None:
        out["host"] = fit_host(host_spec, temps, z_fix=out["tns_z"])
        out["host"]["source"] = "host" if "host" in spec else "point"
    visits = [v for v in summ.get("visits") or [] if v.get("files")]
    if out["mode"] == "transient" and len(visits) > 1:
        # one fit per visit (visits.py), each at its own phase; "transient" is the best visit's
        out["visits"] = []
        for v in visits:
            vs = load_spectra(name, v["files"])
            if "point" not in vs:
                continue
            out["visits"].append(dict(k=v["k"], phase_obs=v["phase"], transient=fit_transient(
                vs["point"], v["phase"], temps, with_host=not out["host_model"], sn_cache=sn_cache, z_ref=out["tns_z"],
                discmag=out["discmag"])))
        best = next((v for v in out["visits"] if v["k"] == summ.get("best_visit")), None)
        fitted = [v for v in out["visits"] if v["transient"] and "best" in v["transient"]]
        if fitted and (best is None or "best" not in (best["transient"] or {})):
            best = max(fitted, key=lambda v: v["transient"]["snr"])  # the pipeline's pick failed the S/N cut
        if best:
            out["best_visit"], out["phase_obs"], out["transient"] = best["k"], best["phase_obs"], best["transient"]
    elif out["mode"] == "transient" and "point" in spec:
        disc = (pd.Timestamp(t["discdate"]) - MJD0) / pd.Timedelta(days=1)
        mjds = [fr["mjd_mid"] for fr in summ.get("frames", []) if fr.get("mjd_mid") is not None]
        phase_obs = float(np.median(mjds) - disc) if mjds else float(t["phase_min"])
        out["phase_obs"] = phase_obs
        out["transient"] = fit_transient(spec["point"], phase_obs, temps, with_host=not out["host_model"], sn_cache=sn_cache,
                                         z_ref=out["tns_z"], discmag=out["discmag"])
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
            msg += (f" | free z={h['free']['z_best']:.3f} dchi2(TNS)={h['dchi2_tns']:.1f}" if h.get("z_source") == "TNS" else "") + f" | host z={h['z_best']:.3f} [{h['z_lo']:.3f},{h['z_hi']:.3f}] chi2r={h['chi2r']:.2f} dchi2_alt={h['dchi2_alt']} {'OK' if h['reliable'] else '?'}"
        if tr and "skipped" in tr:
            msg += f" | SN skipped: {tr['skipped']}"
        elif tr:
            b = tr["best"]
            msg += f" | SN {b['label']} z={b['z']:.3f} ph={b['phase']:+.0f} chi2r={b['chi2r']:.2f} P={tr['p_class']} H={tr['hydrogen']} lines={ {k: v['snr'] for k, v in tr['lines'].items()} }"
        if res.get("grism_align"):
            msg += f" | grism {res['grism_align']}"
        print(msg, flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])
