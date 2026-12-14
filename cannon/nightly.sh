#!/bin/bash
# Nightly run on Cannon (FASRC), started by scrontab (see cannon/README.md). Any extra arguments go to nightly.py,
# e.g. `cannon/nightly.sh --dry-run`.
set -euo pipefail

BASE=${BASE:-/n/holylabs/LABS/avillar_lab/Users/avillar/roman-tns}   # lab storage, not $HOME
REPO=${REPO:-$BASE/roman-tns-spectra}
SLITLESS=${SLITLESS:-$BASE/roman-slitless}
BRANCH=${BRANCH:-nightly}
ENVFILE=${ENVFILE:-$HOME/.config/roman-tns/tns.env}   # TNS_BOT_ID, TNS_BOT_NAME, TNS_API_KEY; chmod 600

# keep every cache in lab storage too (astropy/sncosmo templates, CRDS reference files, uv)
export XDG_CACHE_HOME=$BASE/.cache ROMAN_SLITLESS_CACHE=$BASE/.cache/roman_slitless UV_CACHE_DIR=$BASE/.uv-cache
export MPLCONFIGDIR=$BASE/.cache/matplotlib
mkdir -p "$XDG_CACHE_HOME/astropy" "$ROMAN_SLITLESS_CACHE" "$MPLCONFIGDIR"

# TNS credentials: already in the environment, else $ENVFILE if it has content, else ~/.bashrc (where they are
# exported on Cannon; batch jobs do not read it by themselves)
if [ -z "${TNS_API_KEY:-}" ]; then
  if [ -s "$ENVFILE" ]; then set -a; source "$ENVFILE"; set +a
  elif [ -r "$HOME/.bashrc" ]; then set +u; source "$HOME/.bashrc"; set -u
  fi
fi
[ -n "${TNS_API_KEY:-}" ] && [ -n "${TNS_BOT_ID:-}" ] && [ -n "${TNS_BOT_NAME:-}" ] || { echo "no TNS credentials" >&2; exit 1; }

echo "== $(date -u '+%F %T UTC') on $(hostname), job ${SLURM_JOB_ID:-none}"
git -C "$SLITLESS" pull -q --ff-only
cd "$REPO"
git checkout -q "$BRANCH"
# rebase rather than fast-forward: a run whose push was rejected leaves its commit here, and other sessions push
# site changes to the same branch; in a rebase "theirs" is the local commit, so its data wins
git fetch -q origin
git rebase -q --autostash -X theirs "origin/$BRANCH" || { git rebase --abort; echo "cannot rebase onto origin/$BRANCH" >&2; exit 1; }

# each object uses 4 download threads; run CPUS/4 objects at a time
JOBS=$(( ${SLURM_CPUS_PER_TASK:-8} / 4 )); [ "$JOBS" -ge 1 ] || JOBS=1
"$SLITLESS/.venv/bin/python" nightly.py --jobs "$JOBS" --push "$@"
