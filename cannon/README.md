# Nightly run on Cannon

`cannon/nightly.sh` runs `nightly.py` once a night as a Slurm cron job (`scrontab`):

1. download the TNS public-objects table and the list of every public L2 prism/grism exposure on MAST;
2. cross-match them by detector footprint, so it picks up both new TNS objects (Roman discoveries first)
   and new Roman pointings on older transients;
3. extract the new and changed objects with roman-slitless, fit templates, rebuild `site/`;
4. commit `data/`, `results/` and `site/data/` and push to the `nightly` branch.

Each night's summary is in `data/nightly/<date>.json`: new targets, new Roman discoveries, what was extracted and why.
Nothing heavy stays on disk: L2 frames are range-read into memory, and the TNS table is kept zipped
(`data/tns/`, about 15 MB, not committed).

## One-time setup (on a login node)

```bash
# 1. uv, and the two repositories side by side in ~/code
curl -LsSf https://astral.sh/uv/install.sh | sh        # installs to ~/.local/bin
mkdir -p ~/code ~/logs && cd ~/code
git clone -b host-spectrum git@github.com:villrv/roman-slitless.git
git clone -b nightly git@github.com:villrv/roman-tns-spectra.git

# 2. one environment for extraction, template matching and the site
cd ~/code/roman-slitless && uv sync --extra roman --extra plot
uv pip install --python .venv sncosmo scipy

# 3. EAZY host templates (not committed; see the main README)
cd ~/code/roman-tns-spectra && mkdir -p data/templates/eazy && for i in 01 02 03 04 05 06 07 08 09 10 11 12; do
  curl -sfL -o data/templates/eazy/fsps_QSF_12_v3_0$i.dat \
    "https://raw.githubusercontent.com/gbrammer/eazy-photoz/master/templates/fsps_full/fsps_QSF_12_v3_0$i.dat"; done

# 4. TNS bot credentials, readable only by you (never commit this file)
mkdir -p ~/.config/roman-tns && touch ~/.config/roman-tns/tns.env && chmod 600 ~/.config/roman-tns/tns.env
#    then edit it to hold three lines: TNS_BOT_ID=..., TNS_BOT_NAME=..., TNS_API_KEY=...
```

The job pushes with git over SSH, so the cluster account needs a key GitHub accepts for this repository:
a deploy key with write access (repository Settings → Deploy keys) is the narrowest choice.

## Test, then schedule

```bash
# dry run on a compute node: fetch, cross-match, print the plan, change nothing
salloc -p test -c 8 --mem=16G -t 30 && ~/code/roman-tns-spectra/cannon/nightly.sh --dry-run

# schedule: paste cannon/scrontab.txt into `scrontab -e`, with /n/home_dir replaced by `echo $HOME`
scrontab -e
scrontab -l        # check it
squeue --me -r     # the cron job shows as pending with its next start time
```

Logs go to `~/logs/roman-tns-nightly-<jobid>.out`; Slurm mails on failure.

## Knobs

- `nightly.py --max-pending N` (default 20): objects that were never extracted, added per night on top of new ones.
- `--max-extract N` (default 60): cap per night; the rest are listed under `deferred` and wait for the next night.
- `--no-commit`, `--dry-run` for testing; drop `--push` in `nightly.sh` to keep commits on the cluster.
- `REPO`, `SLITLESS`, `BRANCH`, `ENVFILE` environment variables override the paths in `nightly.sh`.
