"""Extract prism/grism spectra for every object in data/targets.csv with roman-slitless.

    python run_batch.py [--names 2026zjg 2026wpy] [--jobs 3] [--redo] [--redo-nohost]

Writes results/<name>/: summary.json, <element>_combined.csv (point source; for transients also
<element>_v<k>.csv per visit, see visits.py),
host_<element>_combined.csv (host component) and frames/<obs_id>.csv. The host profile comes from Roman:
the object's own trace when every exposure is outside -30..+365 d of discovery (mode "host"), otherwise a
Roman direct image, with its core masked when the image is from that window. An object with results/<name>/summary.json is skipped unless --redo;
--redo-nohost reruns the objects that were extracted without a host model (e.g. no Roman direct image).
"""
import argparse
import json
import logging
import traceback
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).parent
RES = ROOT / "results"
WINDOW = (-30.0, 365.0)  # as in targets.py


def one(row: dict, obs_ids: list[str], row_reject: float | None = None) -> tuple[str, str]:
    from roman_slitless import reduce_target
    from roman_slitless.skyportal import jsonable

    name = row["name"]
    out = RES / name
    (out / "frames").mkdir(parents=True, exist_ok=True)
    summary = dict(name=name, ra=row["ra"], dec=row["dec"], mode=row["mode"], requested=obs_ids)
    # host profile from Roman itself: the trace for faded transients, direct imaging when the transient may be there
    disc = (pd.Timestamp(row["discdate"]) - pd.Timestamp("1858-11-17")) / pd.Timedelta(days=1)
    host, window = ("roman", (disc + WINDOW[0], disc + WINDOW[1])) if row["mode"] == "transient" else ("trace", None)
    try:
        # host-only: centre on the nucleus, size the aperture to the galaxy, and keep doubled frames
        # (a few-px second image barely changes a galaxy's profile)
        res = reduce_target(row["ra"], row["dec"], elements=("PRISM", "GRISM"), obs_ids=obs_ids, host=host,
                            transient_mjd=window, workers=4, center_on_host=host == "trace",
                            reject_doubled=host != "trace", row_reject=row_reject)
    except Exception as ex:
        summary.update(status="error", error=f"{type(ex).__name__}: {ex}", traceback=traceback.format_exc()[-2000:])
        (out / "summary.json").write_text(json.dumps(jsonable(summary), indent=1))
        return name, "error"
    for f in res.frames:
        f.rows.to_csv(out / "frames" / f"{f.meta['obs_id']}.csv", index=False)
    for el, c in res.combined.items():
        c.to_csv(out / f"{el.lower()}_combined.csv", index=False)
    for el, c in res.host_combined.items():
        c.to_csv(out / f"host_{el.lower()}_combined.csv", index=False)
    host_model = any("host_flam" in f.rows for f in res.frames)
    summary.update(status="ok" if res.frames else "nothing", host_model=host_model,
                   host_source=res.host_source, light_offset=getattr(res, "light_offset", None),
                   frames=[f.meta for f in res.frames], failed=res.failed)
    summary = jsonable(summary)
    if row["mode"] == "transient":  # one point-source spectrum per visit, never stacked across epochs
        from visits import split
        summary = split(out, summary, disc)
    from native import write as write_native  # the same stacks at native resolution, for the site
    write_native(out, summary)
    (out / "summary.json").write_text(json.dumps(jsonable(summary), indent=1, allow_nan=False))
    return name, f"{len(res.frames)} frames, {len(res.failed)} failed, host={'yes' if host_model else 'no'}"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--names", nargs="*")
    ap.add_argument("--jobs", type=int, default=3)
    ap.add_argument("--redo", action="store_true")
    ap.add_argument("--redo-nohost", action="store_true")
    ap.add_argument("--row-reject", type=float, default=None,
                    help="drop detector rows whose profile-fit chi2/dof exceeds this many times the local median "
                         "(roman-slitless reduce_frame); off by default, the nightly run uses 10")
    a = ap.parse_args()
    logging.basicConfig(level=logging.WARNING, format="%(asctime)s %(levelname)s %(message)s")

    tg = pd.read_csv(ROOT / "data/targets.csv")
    ex = pd.read_csv(ROOT / "data/exposures.csv")
    ex = ex[~ex.bad_wcs]
    if a.names:
        tg = tg[tg.name.isin(a.names)]
    todo = []
    for row in tg.to_dict("records"):
        s = RES / row["name"] / "summary.json"
        if s.exists() and not a.redo:
            prev = json.loads(s.read_text())
            if not (a.redo_nohost and prev.get("status") == "ok" and not prev.get("host_model")):
                continue
        todo.append((row, sorted(ex.obs_id[ex.name == row["name"]])))
    # few exposures first, so the site fills up quickly
    todo.sort(key=lambda t: len(t[1]))
    print(f"{len(todo)} objects to extract", flush=True)
    crashed = run_pool(todo, a.jobs, a.row_reject)
    if crashed:
        # A worker killed for memory breaks the whole pool, and every object still queued is reported crashed with
        # it; rerun those one at a time, each in a pool of its own, so only an object that cannot fit alone fails.
        print(f"{len(crashed)} crashed; rerunning them one at a time", flush=True)
        for t in crashed:
            for r, _ in run_pool([t], 1, a.row_reject, label="rerun "):
                mark_crashed(r["name"])


def run_pool(todo, jobs, row_reject, label=""):
    """Extract todo in a pool of `jobs` fresh processes (one per object, so memory is returned between objects);
    returns the (row, obs_ids) whose worker died."""
    crashed = []
    with ProcessPoolExecutor(jobs, max_tasks_per_child=1) as pool:
        futs = {pool.submit(one, r, o, row_reject): (r, o) for r, o in todo}
        for i, fu in enumerate(as_completed(futs), 1):
            r = futs[fu][0]
            try:
                name, msg = fu.result()
            except Exception as e:  # a crashed worker must not stop the batch
                name, msg = r["name"], f"crashed: {e}"
                crashed.append(futs[fu])
            print(f"{label}[{i}/{len(todo)}] {name}: {msg}", flush=True)
    return crashed


def mark_crashed(name):
    """Record that the last run of `name` died (out of memory, most likely). A previous result is kept for the site,
    with last_run saying it is stale; with none, the summary is an error. Either way nightly.py retries it."""
    s = RES / name / "summary.json"
    prev = json.loads(s.read_text()) if s.exists() else None
    run = dict(status="crashed", date=pd.Timestamp.now("UTC").isoformat(timespec="seconds"),
               error="worker process died (out of memory?)")
    if prev and prev.get("status") in ("ok", "nothing"):
        prev["last_run"] = run
    else:
        prev = dict(name=name, status="error", error=run["error"], last_run=run)
    s.parent.mkdir(parents=True, exist_ok=True)
    s.write_text(json.dumps(prev, indent=1))


if __name__ == "__main__":
    main()
