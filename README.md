# roman-tns-spectra

A static website with Roman WFI prism and grism spectra of every TNS object that falls on a public
slitless L2 exposure: the transient and its host when the exposure is from -30 to +365 d of discovery,
otherwise the host only.

    python targets.py        # data/targets.csv, data/exposures.csv from the roman-general footprint matches
    python run_batch.py      # results/<name>/ via roman-slitless (branch host-spectrum); resumable
    python run_batch.py --redo-nohost   # rerun objects extracted without a host model
    python native.py         # *_native.csv: the same stacks in 2-detector-row bins (run_batch.py does this itself)
    uv run template_match.py # results/<name>/match.json: host z and SN type/z/phase (see below)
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

## Template matching

`template_match.py` fits every combined spectrum and writes `results/<name>/match.json`. `build_site.py` puts
the result in the catalog's "Template fit" column and on each object page (overlay, p(z), ranked templates).
It runs on its own with `uv run template_match.py [names...]`; the dependencies are declared in the script.

- **Host redshift:** the 12 EAZY FSPS templates plus emission-line groups (Balmer, Paschen, [N II], [S II],
  [S III], He I, [O III], [O II], [Fe II]; each group is one non-negative component, line width from a small grid)
  on a log(1+z) grid to z = 2. "Unambiguous" means one p(z) peak and Δχ² > 9 to any redshift more than 5% in (1+z)
  away. Spectra with integrated S/N < 10 are skipped. With 25 nm bins the redshift comes from lines and
  breaks; below z ≈ 0.16 Hα is off the blue end of the prism and hosts rarely get a unique answer.
- **Transient:** one sncosmo template at a time (SN Ia: Hsiao, SALT3-NIR, SALT2-extended; core collapse: seven
  Vincenzi+19 templates), plus the host templates when there is no host model, with the phase held to a peak
  5 d before to 25 d after discovery. All templates are compared over 0.30–1.09 µm rest (where the Vincenzi
  templates stop); the SN Ia templates are also fitted over everything they cover. Class percentages are
  relative χ² likelihoods. There are no TDE, Iax or SLSN templates. Spectra with median S/N per bin < 5, or with 20% of bins below
  -2σ (a bad extraction), are not classified: fits to noise give confident-looking but meaningless classes. With a TNS redshift, template redshifts
  are held within ±0.02 (1+z) of it. Bins a template does not cover count as χ² = 1 each, so a redshift that
  pushes most of the spectrum outside the template cannot win by fitting fewer points, and a fit needs 15 bins.
  Without a TNS redshift, where type, redshift and phase are all free, only a fit with χ²/dof ≤ 3 is classified.
- **Hydrogen check:** broad Gaussians on a local continuum for Hα, Paδ, He I 1.083 + Paγ (one blend at 25 nm
  bins), Paβ and Paα. Hα, Paβ or Paα at ≥ 5σ rules out SN Ib/c, and SN Ia too unless the best full-range Ia
  template accounts for the feature. This is what makes SN 2026wpy a Type II: its Paβ lies beyond 1.1 µm rest, where
  the core-collapse templates stop.
- **Grism:** its wavelength solution is offset. Before fitting, the grism is shifted and scaled onto the prism where
  they overlap; the default shift is -15 nm (2026wpy -17.5, 2026zjg -12.5), replaced by the object's own only when
  that is better by Δχ² > 9. The shift is recorded in match.json (`grism_align`); the site still shows the grism
  as extracted.

The EAZY templates are not committed (the eazy-photoz repository has no license file). Fetch them once:

    mkdir -p data/templates/eazy && for i in 01 02 03 04 05 06 07 08 09 10 11 12; do curl -sfL -o data/templates/eazy/fsps_QSF_12_v3_0$i.dat "https://raw.githubusercontent.com/gbrammer/eazy-photoz/master/templates/fsps_full/fsps_QSF_12_v3_0$i.dat"; done

sncosmo downloads the SN templates into `~/.astropy/cache/sncosmo` on first use.
