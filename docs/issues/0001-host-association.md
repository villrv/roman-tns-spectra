# Host association plugin (Prost)

**Labels:** enhancement, host-galaxies

## What

Each object's host spectrum is currently extracted at the TNS position. It isn't tied to a specific galaxy, and the site
shows nothing about which galaxy the host is. We want a host-association step that names the host, with its
position, association probability and redshift, and that the extraction and the site can use.

It should be a **plugin**, not hard-wired. The Prost update is happening elsewhere in the group, so this repo should
only define the interface and call whatever matcher is plugged in.

## Interface (in place)

`associate_hosts.py --plugin module:function` runs a matcher over `data/targets.csv` and writes `data/hosts.csv`.
The function takes the targets table and returns one row per matched object with:

| column | meaning |
|---|---|
| `name` | TNS name |
| `host_ra`, `host_dec` | host position (deg) |
| `host_prob` | probability that this is the host |
| `host_name` | catalogue id |
| `host_z`, `host_z_err` | host redshift (spec or photo-z) |
| `host_catalog` | e.g. LS DR10, Pan-STARRS, Roman |

`build_site.py` already shows these on each object's page when `data/hosts.csv` exists.

## To do

- [ ] Prost adapter: `plugins/prost_adapter.py:associate` wrapping the updated Prost, once its API settles.
- [ ] Roman-native catalogues: Prost with Roman source catalogues where there's no ground coverage (bulge fields).
- [ ] Use the host in the extraction:
  - for host-only objects, extract at the host centroid instead of the TNS position;
  - for transient objects, centre the host profile on the associated galaxy.
- [ ] Use `host_z` for the line markers when TNS has no redshift (most objects here are unclassified).
- [ ] Show the association on the site: P(host), offset, and a link to the host in its catalogue.
- [ ] Flag likely Galactic objects (no plausible host, or a stellar match) so they drop out of the host view.
