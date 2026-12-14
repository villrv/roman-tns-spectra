"""Build the target list: every TNS object whose position falls on a Roman WFI prism or grism L2 exposure.

    python targets.py [--general ~/code/roman-general]

Reads the footprint matches made in roman-general (results/prism/tns_in_prism.csv,
results/grism/tns_in_grism.csv) and the TNS public-objects dump (data/tns_public_objects.csv),
and writes data/targets.csv (one row per object) and data/exposures.csv (one row per object
and exposure).

Each object gets a mode:
  transient  at least one exposure from 30 d before to 365 d after discovery: the point source
             (transient) and the host component are both shown;
  host       every exposure is outside that window: only the host is shown.
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

WINDOW = (-30.0, 365.0)  # days from discovery in which the transient may still be in the spectrum
# Exposures from the program-1022 visit at MJD 61304.4 have an L2 WCS off by ~195" (roman-slitless README)
BAD_WCS = (1022, 61304.3, 61304.5)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--general", default=str(Path.home() / "code/roman-general"))
    a = ap.parse_args()
    g = Path(a.general)

    tns = pd.read_csv(g / "data/tns_public_objects.csv", low_memory=False)
    tns = tns.set_index("name")[["name_prefix", "ra", "declination", "redshift", "type", "discoverydate",
                                 "discoverymag", "reporting_group", "internal_names"]]

    pr = pd.read_csv(g / "results/prism/tns_in_prism.csv")[["name", "obs_id", "mjd"]].assign(element="PRISM")
    gr = pd.read_csv(g / "results/grism/tns_in_grism.csv")[["name", "obs_id", "mjd"]].assign(element="GRISM")
    ex = pd.concat([pr, gr], ignore_index=True).drop_duplicates(["name", "obs_id"])
    ex = ex[ex.name.isin(tns.index)]
    ex["prog"] = ex.obs_id.str[1:6].astype(int)
    ex["bad_wcs"] = (ex.prog == BAD_WCS[0]) & ex.mjd.between(BAD_WCS[1], BAD_WCS[2])
    tns = tns[~tns.index.duplicated()]
    disc_mjd = (pd.to_datetime(tns.discoverydate) - pd.Timestamp("1858-11-17")) / pd.Timedelta(days=1)
    disc = disc_mjd.loc[ex.name].values
    ex["phase"] = ex.mjd.values - disc
    ex["in_window"] = ex.phase.between(*WINDOW)
    ex = ex.sort_values(["name", "mjd"])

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
    tg = tg[(tg.n_prism + tg.n_grism) > 0]
    out = Path(__file__).parent / "data"
    out.mkdir(exist_ok=True)
    tg.to_csv(out / "targets.csv", index=False)
    ex.to_csv(out / "exposures.csv", index=False, float_format="%.5f")
    print(f"{len(tg)} objects ({(tg['mode'] == 'transient').sum()} transient, {(tg['mode'] == 'host').sum()} host-only), "
          f"{len(ex)} exposures ({ex.bad_wcs.sum()} with the bad 1022 WCS, skipped)")


if __name__ == "__main__":
    main()
