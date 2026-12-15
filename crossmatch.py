"""Self-contained TNS x Roman slitless cross-match, for the nightly run (replaces the roman-general footprint files).

    fetch_tns(path)        TNS public-objects zip (needs TNS_BOT_ID, TNS_BOT_NAME, TNS_API_KEY in the environment)
    read_tns(path)         that zip as a DataFrame
    fetch_slitless()       every public Level-2 PRISM and GRISM exposure on MAST's search or its public S3 bucket,
                           with its detector polygon
    match(tns, exps)       one row per (TNS object, exposure) whose footprint holds the object
    build_targets(...)     data/targets.csv and data/exposures.csv rows, as targets.py has always written them
    roman_discoveries(...) TNS objects discovered by Roman, merged into data/roman_discoveries.csv

Credentials are read from the environment only and never printed or written anywhere.
"""
import io
import json
import os
import re
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import requests

TNS_ZIP = "https://www.wis-tns.org/system/files/tns_public_objects/tns_public_objects.csv.zip"
TAP = "https://mast.stsci.edu/vo-tap/api/v0.1/caom/sync"
MJD0 = pd.Timestamp("1858-11-17")
WINDOW = (-30.0, 365.0)  # days from discovery in which the transient may still be in the spectrum
# Exposures from the program-1022 visit at MJD 61304.4 have an L2 WCS off by ~195" (roman-slitless README)
BAD_WCS = (1022, 61304.3, 61304.5)
BOX_DEG = 0.12  # prefilter: detector centre within this of the object (a WFI detector is ~0.12 deg across)


def _tns_headers():
    key = os.environ.get("TNS_API_KEY") or os.environ.get("TNS_APIKEY")
    if not key or not os.environ.get("TNS_BOT_ID") or not os.environ.get("TNS_BOT_NAME"):
        raise RuntimeError("set TNS_BOT_ID, TNS_BOT_NAME and TNS_API_KEY in the environment")
    marker = "tns_marker" + json.dumps({"tns_id": int(os.environ["TNS_BOT_ID"]), "type": "bot",
                                        "name": os.environ["TNS_BOT_NAME"]}, separators=(",", ":"))
    return key, {"User-Agent": marker}


def fetch_tns(path: Path) -> Path:
    """Download the TNS public-objects table (a ~15 MB zip; the unzipped CSV is ~110 MB, so it stays zipped)."""
    key, hdr = _tns_headers()
    r = requests.post(TNS_ZIP, data={"api_key": key}, headers=hdr, timeout=600)
    if r.status_code != 200:
        raise IOError(f"TNS answered HTTP {r.status_code}")
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".tmp")
    tmp.write_bytes(r.content)
    tmp.replace(path)
    return path


def read_tns(path: Path) -> pd.DataFrame:
    with zipfile.ZipFile(path) as z:
        data = z.read(z.namelist()[0])
    first, rest = data.split(b"\n", 1)
    t = pd.read_csv(io.BytesIO(rest if b"," not in first else data), low_memory=False)
    t = t[np.isfinite(t.ra) & np.isfinite(t.declination)]
    return t.drop_duplicates("name").reset_index(drop=True)


def tap(query: str, maxrec: int = 500000) -> pd.DataFrame:
    from astropy.io.votable import parse_single_table

    r = requests.post(TAP, data={"LANG": "ADQL", "MAXREC": str(maxrec), "QUERY": query}, timeout=600)
    r.raise_for_status()
    df = parse_single_table(io.BytesIO(r.content)).to_table().to_pandas()
    for c in df.columns:
        if df[c].dtype == object:
            df[c] = df[c].astype(str)
    return df


def fetch_slitless(cache: Path | None = None) -> pd.DataFrame:
    """MAST's search, plus the L2 slitless files already on MAST's public S3 bucket that the search does not
    list yet (it lagged the bucket by about a week in December 2026, and missed some exposures outright).
    Those are described from their own ASDF headers; `cache` keeps what was read, so each file is read once."""
    t = tap("SELECT obs_id, filters, s_ra, s_dec, t_min, t_exptime, s_region FROM dbo.ObsPointing "
            "WHERE obs_collection='ROMAN' AND calib_level=2 AND filters IN ('PRISM', 'GRISM')")
    t = t.rename(columns={"filters": "element", "t_min": "mjd", "t_exptime": "exptime"})
    t["source"] = "mast"
    try:
        extra = s3_slitless(set(t.obs_id), cache)
    except Exception as ex:  # the bucket listing is a bonus: never lose the night over it
        print(f"S3 listing failed ({type(ex).__name__}: {ex}); MAST search only")
        extra = t.iloc[:0]
    return pd.concat([t, extra], ignore_index=True).sort_values("mjd").reset_index(drop=True)


S3 = "https://stpubdata.s3.amazonaws.com/"
S3_COLS = ["obs_id", "element", "s_ra", "s_dec", "mjd", "exptime", "s_region"]


def _s3_get(url: str, **kw) -> requests.Response:
    """GET with retries: the bucket drops the odd connection under parallel listing."""
    import time

    for k in range(5):
        try:
            return requests.get(url, timeout=120, **kw)
        except requests.RequestException:
            if k == 4:
                raise
            time.sleep(2 * (k + 1))


def _s3_list(prefix: str, delimiter: bool) -> tuple[list[str], list[str]]:
    """(sub-prefixes, keys) under a prefix of the public bucket, all pages."""
    subs, keys, token = [], [], None
    while True:
        q = {"list-type": "2", "prefix": prefix, **({"delimiter": "/"} if delimiter else {}),
             **({"continuation-token": token} if token else {})}
        r = _s3_get(S3, params=q)
        r.raise_for_status()
        subs += re.findall(r"<Prefix>([^<]*)</Prefix>", r.text)[1:]
        keys += re.findall(r"<Key>([^<]*)</Key>", r.text)
        token = (re.findall(r"<NextContinuationToken>([^<]*)<", r.text) or [None])[0]
        if not token:
            return subs, keys


def _s3_header(key: str) -> dict | None:
    """Pointing, start time and footprint from the YAML tree at the head of an L2 ASDF file."""
    try:
        r = _s3_get(S3 + key, headers={"Range": "bytes=0-196607"})
    except requests.RequestException:
        return None  # tried again next night
    if r.status_code not in (200, 206):
        return None
    text = r.content.decode(errors="replace")
    reg = re.search(r"s_region: *'?(POLYGON ICRS[-\d.\seE+]+)", text)  # flow-style YAML: may wrap lines
    exp = re.search(r"\bexposure:.*?start_time: !time/time-[\d.]+ ([\dT:.-]+)", text, re.S)
    dur = re.search(r"\bexposure_time: ([\d.]+)", text)
    if not (reg and exp):
        return None
    v = _polygons(reg.group(1))[0]
    ra0 = v[0, 0]
    return dict(s_ra=float((ra0 + np.mean((v[:, 0] - ra0 + 180) % 360 - 180)) % 360), s_dec=float(v[:, 1].mean()),
                mjd=float((pd.Timestamp(exp.group(1)) - MJD0) / pd.Timedelta(days=1)),
                exptime=float(dur.group(1)) if dur else np.nan, s_region=" ".join(reg.group(1).split()))


def s3_slitless(known: set[str], cache: Path | None = None) -> pd.DataFrame:
    """L2 PRISM/GRISM exposures on the public bucket (roman/public/<program>/L2/) that are not in `known`."""
    from concurrent.futures import ThreadPoolExecutor

    progs, _ = _s3_list("roman/public/", True)
    with ThreadPoolExecutor(8) as ex:
        keys = [k for _, ks in ex.map(lambda p: _s3_list(p + "L2/", False), progs) for k in ks]
    keys = {k.rsplit("/", 1)[1][:-len("_cal.asdf")]: k for k in keys if re.search(r"_(grism|prism)_cal\.asdf$", k)}
    want = {o: k for o, k in keys.items() if o not in known}
    old = pd.read_csv(cache) if cache is not None and cache.exists() else pd.DataFrame(columns=S3_COLS)
    old = old[old.obs_id.isin(want)]
    todo = [o for o in want if o not in set(old.obs_id)]
    with ThreadPoolExecutor(8) as ex:
        heads = list(ex.map(lambda o: _s3_header(want[o]), todo))
    new = pd.DataFrame([dict(obs_id=o, element=o.rsplit("_", 1)[1].upper(), **h) for o, h in zip(todo, heads) if h],
                       columns=S3_COLS)
    out = pd.concat([old, new], ignore_index=True)
    if cache is not None:
        out.to_csv(cache, index=False, float_format="%.6f")
    print(f"S3: {len(keys)} slitless L2 files, {len(want)} not in MAST's search; {len(new)} headers read, "
          f"{len(todo) - len(new)} unreadable")
    return out.assign(source="s3")


def _polygons(region: str):
    return [np.array(p.split(), float).reshape(-1, 2)
            for p in re.findall(r"POLYGON\s+(?:ICRS\s+)?([-\d.\s eE+]+)", region, re.I)]


def contains(region: str, ra: float, dec: float) -> bool:
    """True if an STC-S POLYGON (or union of polygons) holds (ra, dec)."""
    from matplotlib.path import Path as MPath

    for v in _polygons(region):
        v = v.copy()
        v[:, 0] = (v[:, 0] - ra + 180) % 360 - 180  # unwrap RA around the target
        if MPath(v).contains_point((0, dec)):
            return True
    return False


def match(tns: pd.DataFrame, exps: pd.DataFrame) -> pd.DataFrame:
    """(name, obs_id, mjd, element) for every TNS object inside an exposure's detector polygon."""
    ra, dec = tns.ra.to_numpy(), tns.declination.to_numpy()
    rows = []
    for e in exps.itertuples():
        near = np.abs(dec - e.s_dec) < BOX_DEG
        idx = np.nonzero(near)[0]
        dra = np.abs((ra[idx] - e.s_ra + 180) % 360 - 180) * np.cos(np.radians(e.s_dec))
        for i in idx[dra < BOX_DEG]:
            if contains(e.s_region, ra[i], dec[i]):
                rows.append((tns.name.iat[i], e.obs_id, e.mjd, e.element))
    return pd.DataFrame(rows, columns=["name", "obs_id", "mjd", "element"])


def build_targets(tns: pd.DataFrame, m: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Target and exposure tables (same columns and rules as targets.py)."""
    tns = tns.set_index("name")
    ex = m.drop_duplicates(["name", "obs_id"]).copy()
    ex = ex[ex.name.isin(tns.index)]
    ex["prog"] = ex.obs_id.str[1:6].astype(int)
    ex["bad_wcs"] = (ex.prog == BAD_WCS[0]) & ex.mjd.between(BAD_WCS[1], BAD_WCS[2])
    disc_mjd = (pd.to_datetime(tns.discoverydate) - MJD0) / pd.Timedelta(days=1)
    ex["phase"] = ex.mjd.to_numpy() - disc_mjd.loc[ex.name].to_numpy()
    ex["in_window"] = ex.phase.between(*WINDOW)
    ex = ex.sort_values(["name", "mjd"]).reset_index(drop=True)
    rows = []
    for name, e in ex.groupby("name"):
        t = tns.loc[name]
        ok = e[~e.bad_wcs]
        rows.append(dict(
            name=name, prefix=t.name_prefix, ra=t.ra, dec=t.declination,
            type=t.type if isinstance(t.type, str) else "", z=t.redshift,
            discdate=str(t.discoverydate)[:10], discmag=t.discoverymag, group=t.reporting_group,
            internal_names=t.internal_names if isinstance(t.internal_names, str) else "",
            n_prism=int((ok.element == "PRISM").sum()), n_grism=int((ok.element == "GRISM").sum()),
            n_bad_wcs=int(e.bad_wcs.sum()),
            phase_min=float(ok.phase.min()) if len(ok) else np.nan,
            phase_max=float(ok.phase.max()) if len(ok) else np.nan,
            mode="transient" if ok.in_window.any() else "host",
        ))
    tg = pd.DataFrame(rows)
    tg = tg[(tg.n_prism + tg.n_grism) > 0].reset_index(drop=True)
    return tg, ex


def _has_token(s: pd.Series, token: str) -> pd.Series:
    return s.fillna("").astype(str).apply(lambda v: token in [x.strip() for x in v.split(",")])


def roman_discoveries(tns: pd.DataFrame, known: pd.DataFrame | None) -> pd.DataFrame:
    """Objects whose discovery data source is Roman, or reported by RAPID, merged with the existing list.

    The public dump carries one data source per object, so objects Rubin found first and Roman confirmed
    only come from the existing list (built from the TNS discovery-instrument search)."""
    r = tns[_has_token(tns.source_group, "Roman") | _has_token(tns.reporting_group, "RAPID")]
    new = pd.DataFrame(dict(
        name=r.name, prefix=r.name_prefix,
        internal_name=r.internal_names.fillna("").astype(str).str.split(",").str[0].str.strip(),
        groups=r.reporting_group.fillna("").astype(str), disc_source=r.source_group.fillna("").astype(str),
        disc_date=r.discoverydate.astype(str).str[:10], disc_filter=r["filter"].fillna("").astype(str)))
    if known is not None and len(known):
        new = pd.concat([known.astype(str), new[~new.name.isin(known.name)]], ignore_index=True)
    return new.sort_values("disc_date", ascending=False).reset_index(drop=True)
