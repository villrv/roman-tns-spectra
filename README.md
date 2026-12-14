# roman-tns-spectra

A static website with Roman WFI prism and grism spectra of every TNS object that falls on a public
slitless L2 exposure: the transient and its host when the exposure is from -30 to +365 d of discovery,
otherwise the host only.

    python targets.py        # data/targets.csv, data/exposures.csv from the roman-general footprint matches
    python run_batch.py      # results/<name>/ via roman-slitless (branch host-spectrum); resumable
    python run_batch.py --redo-nohost   # rerun objects extracted without a host model
    python build_site.py     # site/data/
    python -m http.server 8765 --directory site

Use the roman-slitless environment (`~/code/roman-slitless/.venv/bin/python`). `site/` is plain
HTML/JS with no build step, so it can be served as-is (e.g. GitHub Pages from `site/`).
