"""Host association as a plugin: run any host matcher over data/targets.csv and write data/hosts.csv.

    python associate_hosts.py --plugin some.module:associate

A plugin is a function that takes the targets table (columns name, ra, dec, type, z, ...) and returns a
DataFrame with one row per object it could match and these columns (extra columns are kept):

    name        TNS name, as in targets.csv
    host_ra     host position (deg)
    host_dec
    host_prob   probability that this is the host (0-1), or NaN if the matcher gives none
    host_name   catalogue name or id of the host, may be empty
    host_z      host redshift (spec or photo-z), may be NaN
    host_z_err
    host_catalog  which catalogue the host came from (e.g. "LS DR10", "Roman")

`build_site.py` shows these on each object's page when data/hosts.csv exists. The built-in plugin
`associate_hosts:nearest_none` returns nothing; Prost (or anything else) plugs in the same way.
See docs/issues/0001-host-association.md.
"""
import argparse
import importlib
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).parent
COLUMNS = ["name", "host_ra", "host_dec", "host_prob", "host_name", "host_z", "host_z_err", "host_catalog"]


def nearest_none(targets: pd.DataFrame) -> pd.DataFrame:
    """Placeholder matcher: matches nothing."""
    return pd.DataFrame(columns=COLUMNS)


def load(spec: str):
    mod, _, fn = spec.partition(":")
    if not fn:
        raise SystemExit(f"--plugin wants module:function, got {spec!r}")
    return getattr(importlib.import_module(mod), fn)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--plugin", default="associate_hosts:nearest_none")
    a = ap.parse_args()
    targets = pd.read_csv(ROOT / "data/targets.csv")
    out = load(a.plugin)(targets)
    missing = [c for c in COLUMNS if c not in out]
    if missing:
        raise SystemExit(f"plugin output lacks columns {missing}")
    out = out[out.name.isin(targets.name)].assign(host_plugin=a.plugin)
    out.to_csv(ROOT / "data/hosts.csv", index=False)
    print(f"{len(out)} of {len(targets)} objects matched to a host with {a.plugin} -> data/hosts.csv")


if __name__ == "__main__":
    main()
