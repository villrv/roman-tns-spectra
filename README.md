# roman-tns-spectra

A static website with Roman WFI prism and grism spectra of every TNS object that falls on a public
slitless L2 exposure: the transient and its host when the exposure is from -30 to +365 d of discovery,
otherwise the host only.

    python targets.py        # data/targets.csv, data/exposures.csv from the roman-general footprint matches
    python run_batch.py      # results/<name>/ via roman-slitless (branch host-spectrum); resumable
    python run_batch.py --redo-nohost   # rerun objects extracted without a host model
    python build_site.py     # site/data/
    python -m http.server 8765 --directory site

## Setup on a new machine

    git clone https://github.com/villrv/roman-slitless.git -b host-spectrum ~/code/roman-slitless
    cd ~/code/roman-slitless && uv sync --extra roman --extra plot
    git clone https://github.com/villrv/roman-tns-spectra.git ~/code/roman-tns-spectra

Run everything with `~/code/roman-slitless/.venv/bin/python` (the `host-spectrum` branch is needed for
host spectra). `data/targets.csv` and `data/exposures.csv` are committed, so `targets.py` (which needs
the local roman-general footprint matches) only has to be rerun to refresh the sample. `results/` is not
committed: rerun `run_batch.py` (resumable) or copy it over. Host profiles come from Roman itself
(trace for host-only objects, F158/F146 direct imaging for transients).

 `site/` is plain
HTML/JS with no build step, so it can be served as-is (e.g. GitHub Pages from `site/`).
