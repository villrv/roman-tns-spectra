"""Nightly update: new TNS objects and new Roman slitless exposures -> extraction -> template fits -> site.

    python nightly.py                  # the whole thing
    python nightly.py --dry-run        # fetch and cross-match, report what would run, change nothing
    python nightly.py --push           # also push the commit to the current branch's upstream

Steps
  1. Fetch the TNS public-objects table (bot credentials from the environment) and the list of every public
     Level-2 PRISM/GRISM exposure on MAST (its search, plus files on its public S3 bucket the search
     does not list yet); cross-match by detector footprint (crossmatch.py).
  2. Compare with the committed data/exposures.csv. Objects to (re)extract: new objects, objects with new
     exposures, objects whose window/mode changed, plus up to --max-pending never-extracted ones.
     Roman discoveries go first, then objects with exposures near discovery.
  3. run_batch.py on them (--redo), template_match.py on them and on objects whose TNS type or z changed,
     then build_site.py.
  4. Write data/nightly/<date>.json and commit data/, results/ and site/ (frames/ stays ignored).

Nothing heavy is kept: L2 frames are range-read into memory by roman-slitless, and the TNS table is kept
zipped (data/tns/, git-ignored).
"""
import argparse
import fcntl
import json
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

import crossmatch as cm

ROOT = Path(__file__).parent
DATA = ROOT / "data"
# detector rows whose profile fit is this many times worse than their neighbours' are dropped (from 2026-12-16:
# 2018ktn showed a fake narrow "line" at 1.317 um from two such rows; the raw counts there are smooth)
ROW_REJECT = 10
RES = ROOT / "results"
TNS_ZIP = DATA / "tns" / "tns_public_objects.zip"


def log(msg):
    print(f"[{datetime.now().strftime('%H:%M:%S')}] {msg}", flush=True)


def run(cmd):
    log("$ " + " ".join(str(c) for c in cmd))
    subprocess.run(cmd, cwd=ROOT, check=True)


def plan(tg, ex, old_tg, roman, max_pending, max_retry=30):
    """Which objects to extract and which to re-fit, with the reason for each.

    New exposures and mode changes are judged against what each object's results/<name>/summary.json says was
    extracted (its "requested" exposures and "mode"), not against yesterday's tables, so an object deferred by
    --max-extract is still picked up the next night. An object whose last extraction ended in an error (an IRSA or
    MAST timeout, say) or whose worker died (run_batch.mark_crashed) is retried, up to max_retry a night, after everything else: its summary lists the exposures
    it requested, so without this it would look done."""
    good = ex[~ex.bad_wcs].groupby("name")["obs_id"].apply(set)
    why, pending, failed = {}, [], []
    for r in tg.itertuples():
        s = RES / r.name / "summary.json"
        if not s.exists():
            if r.name not in set(old_tg.name):
                why[r.name] = "new object"
            else:
                pending.append(r.name)
            continue
        prev = json.loads(s.read_text())
        new = good.get(r.name, set()) - set(prev.get("requested", []))
        if new:
            why[r.name] = f"{len(new)} new exposure(s)"
        elif prev.get("mode") and prev["mode"] != r.mode:
            why[r.name] = f"mode {prev['mode']} -> {r.mode}"
        elif prev.get("status") == "error" or (prev.get("last_run") or {}).get("status") == "crashed":
            failed.append(r.name)
    o = tg.merge(old_tg, on="name", how="inner", suffixes=("", "_old"))
    # Priority: Roman discoveries, then objects seen near discovery (transient mode, earliest epoch first)
    rank = tg.set_index("name")
    is_roman = set(roman.name)

    def key(n):
        pm = rank.loc[n, "phase_min"]
        return (n not in is_roman, rank.loc[n, "mode"] != "transient", abs(pm) if pd.notna(pm) else 1e9, n)

    for n in sorted(pending, key=key)[:max_pending]:
        why[n] = "never extracted"
    extract = sorted(why, key=key)
    retry = sorted(failed, key=key)[:max_retry]
    for n in retry:
        why[n] = "retry after error"
    extract += retry  # last, so --max-extract defers retries before new work
    changed = ((o.type.fillna("").astype(str) != o.type_old.fillna("").astype(str))
               | (o.z.round(5).fillna(-1) != o.z_old.round(5).fillna(-1)))
    refit = sorted(set(o.name[changed]) - set(extract))
    return extract, why, refit


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--push", action="store_true", help="git push after committing")
    ap.add_argument("--no-commit", action="store_true")
    ap.add_argument("--jobs", type=int, default=3, help="objects extracted in parallel")
    ap.add_argument("--max-pending", type=int, default=20, help="never-extracted objects to add per night")
    ap.add_argument("--max-retry", type=int, default=30, help="objects whose last extraction errored, retried per night")
    ap.add_argument("--max-extract", type=int, default=60, help="cap on objects extracted per night")
    a = ap.parse_args()

    lock = open(ROOT / ".nightly.lock", "w")
    try:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BlockingIOError:
        sys.exit("another nightly run is still going")

    date = datetime.now(timezone.utc).strftime("%Y-%m-%d")
    log("fetching TNS and the slitless exposure list (MAST search + public S3 bucket)")
    cm.fetch_tns(TNS_ZIP)
    tns = cm.read_tns(TNS_ZIP)
    exps = cm.fetch_slitless(DATA / "s3_slitless.csv")
    log(f"{len(tns)} TNS objects, {len(exps)} L2 slitless exposures (MJD {exps.mjd.min():.1f}-{exps.mjd.max():.1f})")
    tg, ex = cm.build_targets(tns, cm.match(tns, exps))
    old_tg = pd.read_csv(DATA / "targets.csv") if (DATA / "targets.csv").exists() else tg.iloc[:0]
    known = pd.read_csv(DATA / "roman_discoveries.csv", dtype=str) if (DATA / "roman_discoveries.csv").exists() else None
    roman = cm.roman_discoveries(tns, known)
    new_roman = sorted(set(roman.name) - set(known.name if known is not None else []))

    extract, why, refit = plan(tg, ex, old_tg, roman, a.max_pending, a.max_retry)
    skipped = extract[a.max_extract:]
    extract = extract[:a.max_extract]
    report = dict(date=date, n_tns=len(tns), n_exposures=len(exps), mjd_last=round(float(exps.mjd.max()), 3),
                  n_targets=len(tg), new_targets=sorted(set(tg.name) - set(old_tg.name)),
                  new_roman_discoveries=new_roman,
                  roman_on_slitless=sorted(set(roman.name) & set(tg.name)),
                  extract={n: why[n] for n in extract}, deferred=skipped, refit=refit)
    log(f"{len(tg)} targets ({len(report['new_targets'])} new); {len(new_roman)} new Roman discoveries; "
        f"extract {len(extract)}, defer {len(skipped)}, re-fit {len(refit)}")
    for n in extract:
        log(f"  {n}: {why[n]}")
    if a.dry_run:
        print(json.dumps(report, indent=1))
        return

    tg.to_csv(DATA / "targets.csv", index=False)
    ex.to_csv(DATA / "exposures.csv", index=False, float_format="%.5f")
    roman.to_csv(DATA / "roman_discoveries.csv", index=False)

    py = sys.executable
    status = {}
    if extract:
        try:
            run([py, "run_batch.py", "--redo", "--jobs", str(a.jobs), "--row-reject", str(ROW_REJECT), "--names", *extract])
        except subprocess.CalledProcessError as e:
            status["run_batch"] = f"exit {e.returncode}"
    fit = [n for n in extract + refit if (RES / n / "summary.json").exists()]
    if fit and (DATA / "templates" / "eazy").exists():
        try:
            run([py, "template_match.py", *fit])
        except subprocess.CalledProcessError as e:
            status["template_match"] = f"exit {e.returncode}"
    elif fit:
        status["template_match"] = "skipped: data/templates/eazy missing (see README)"
    run([py, "build_site.py"])

    for n in extract:
        s = RES / n / "summary.json"
        report["extract"][n] = {"why": why[n], "status": json.loads(s.read_text()).get("status") if s.exists() else "missing"}
    report["status"] = status
    (DATA / "nightly").mkdir(exist_ok=True)
    (DATA / "nightly" / f"{date}.json").write_text(json.dumps(report, indent=1))

    if a.no_commit:
        return
    run(["git", "add", "data/targets.csv", "data/exposures.csv", "data/roman_discoveries.csv", "data/s3_slitless.csv", "data/nightly",
         "results", "site/data"])
    if subprocess.run(["git", "diff", "--cached", "--quiet"], cwd=ROOT).returncode == 0:
        log("nothing changed")
        return
    msg = (f"Nightly {date}: {len(report['new_targets'])} new targets, {len(extract)} extracted"
           + (f", new Roman discoveries {', '.join(new_roman)}" if new_roman else ""))
    run(["git", "commit", "-q", "-m", msg])
    if a.push:
        push(py, fit if (DATA / "templates" / "eazy").exists() else [])


def push(py, fit, tries=3):
    """Push; when someone pushed to the branch meanwhile (site or code changes), replay this run's commit on
    top, keeping this run's data, then refit and rebuild with the code now checked out and push again."""
    for i in range(tries):
        if subprocess.run(["git", "push", "-q"], cwd=ROOT).returncode == 0:
            return
        log(f"push rejected (attempt {i + 1}); rebasing onto origin and rebuilding")
        run(["git", "pull", "-q", "--rebase", "-X", "theirs"])  # in a rebase, "theirs" is this run's commit
        if fit:
            subprocess.run([py, "template_match.py", *fit], cwd=ROOT)
        run([py, "build_site.py"])
        run(["git", "add", "results", "site/data"])
        run(["git", "commit", "-q", "--amend", "--no-edit"])
    raise SystemExit("could not push; the commit is kept locally and the next run rebases it")


if __name__ == "__main__":
    main()
