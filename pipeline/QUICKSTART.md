# MVROC pipeline quick start

Initialize a **fresh clone** and run the stage drivers in order. All commands
below use **cwd = `pipeline/`**.

For driver style, paths, and column schemas see [`PATTERN.md`](PATTERN.md).

---

## 1. Clone and enter the pipeline

```bash
git clone git@github.com:seap-udea/MVROC.git
cd MVROC/pipeline
```

Use a Python 3 environment of your choice (venv, conda, …).

---

## 2. Install dependencies

```bash
make install
```

This installs [`.bin/requirements.txt`](.bin/requirements.txt)
(`numpy`, `pandas`, `astropy`, `gdown`, …).

**Without `make`** (e.g. Windows): the Makefile targets only run Python
scripts, so run them directly from `pipeline/`:

| `make` target | Equivalent command |
|---|---|
| `make install` | `python -m pip install -r .bin/requirements.txt` |
| `make get_gdrive_data` | `python .bin/get_gdrive_data.py` |
| `make get_public_data` | `python .bin/get_public_data.py` |

---

## 3. Download data

Large files are gitignored. On a fresh clone, pull the pipeline data set from
Drive:

```bash
make get_gdrive_data
```

That fills `inputs/` (obs + MPCORB) and early products
(`outputs/mois`, `outputs/states`; both can also be rebuilt with
`states.py` and `mois.py`) from
[mvroc-pipeline-data](https://drive.google.com/drive/folders/1gddbkDYiGWRI4pVhKPfR5AGp5dNpTrBW?usp=drive_link).
The folder must be shared (*Anyone with the link / Viewer*). Existing local
files are **skipped**.

Check:

```bash
ls -lh inputs/
ls -lh outputs/mois/ outputs/states/
```

### Optional: refresh public inputs

Only when you want to **update** raw inputs from their public sources (not
needed for a normal first setup):

```bash
make get_public_data    # re-fetch inputs/obs_sbn… + inputs/mpcorb…; kernels from Drive
```

Delete the local files first if you need a forced refresh (`get_public_data`
also skips paths that are already present).

### SPICE kernels

`states.py` needs three SPICE kernels under `inputs/kernels/` (gitignored).
The optional refresh above places them there from Google Drive
(`mvroc-pipeline-data/inputs/kernels/`). They convert observation times and
give the Earth position used to compute geometry and absolute magnitude H.

| File | Role |
|---|---|
| `inputs/kernels/naif0012.tls` | Leap seconds (UTC -> ET) |
| `inputs/kernels/gm_de440.tpc` | GM of the Sun (DE440) |
| `inputs/kernels/de440s.bsp` | Planetary ephemeris (Earth position) |

---

## 4. Stage order

The pipeline is sequential. Each driver reads earlier outputs only.

```text
inputs
  → crossmatches → orbits → states → mois
  → periodograms → foldings → mocs → solutions → taxonomies
  → shapefit
```

| Order | Stage | Driver today | Number objects | CPU time | Notes |
|------:|-------|--------------|---------------:|----------|-------|
| 1 | `crossmatches` | `crossmatches.py` | 300,992 | 10.9 min (2 ms/object) | needs obs + MPCORB (+ MPC API) |
| 2 | `orbits` | `orbits.py` | 300,992 | 0.3 min (0.06 ms/object) | needs `crossmatches.csv` + MPCORB |
| 3 | `states` | `states.py` | 300,992 | 1.5 min (0.3 ms/object) | needs `orbits.csv`, obs and `inputs/kernels/` |
| 4 | `mois` | `mois.py` | 9,476 | 1.0 min (6 ms/object) | Nobs >= 100, in `states.parquet`, and not a comet; needs obs, states and `crossmatches.csv` |
| 5 | `periodograms` | `periodograms.py` | 8,000 | ~72 h (33,000 ms/object) | needs photometry (mois+states+crossmatches) |
| 6 | `foldings` | `foldings.py` | 7,737 | 59.3 min (460 ms/object) | needs `periodograms.csv` |
| 7 | `mocs` | `mocs_OI.py` | 816 | < 0.1 min (< 10 ms/object) | human select-1..5 in `foldings_figures/.gallapp_multi` → `mocs.csv`. j or g alone stay out; j or g plus a selected panel still enter |
| 8 | `solutions` | `solutions.py` | 739 | 4.5 min (365 ms/object) | needs `mocs.csv` |
| 9 | `taxonomies` | `taxonomies.py` | 739 | 1.6 min (130 ms/object) | needs `solutions.csv` (colors g-r, r-i, i-z) |
| 10 | shapefit | (future) | — | — | last stage |

Number of objects and CPU time are for the data available in November 2026.
The times come from the stage logs in `outputs/`. Periodograms come from
`code/figures/figures_mvroc_moi/processing.log`: the 18 November 2026 run used
2 workers, and 33,000 ms/object is the CPU time of one asteroid. The pipeline
driver runs one asteroid at a time, so the stage estimate is that CPU time
times 8,000 objects. The logs print the stage time to 0.1 min; `mocs` finished
below that resolution. The per-object value is the stage time divided by the
number of objects in the table.

`mocs_OI.py` reads the gallapp classification and writes `outputs/mocs/mocs.csv`. An object marked only `j` or only `g` is not a MOC. An object that also has a selected panel enters even when `j` or `g` is present.

---

## 5. Run the available drivers

One positional argument: a provid or `all`.

Build the early stages for the whole catalogue (in this order):

```bash
python crossmatches.py all
python orbits.py all
python states.py all
python mois.py all
```

With a single provid, `crossmatches.py`, `orbits.py`, `states.py` and
`mois.py` print a per-object summary (MPC designation and Rubin aliases,
orbital elements, geometry ranges and mean H, or the MOI decision).
`crossmatches.csv` and `orbits.csv` are appended like the other CSVs;
`states.parquet` is rewritten on every run and only objects whose orbit
changed are recomputed (`flag_updated`, `orbit_hash`).
`mois.py all` rewrites `mois.parquet`; a single provid only prints the
MOI decision.

Smoke-test one asteroid end-to-end (after data + upstream CSVs are in place):

```bash
python periodograms.py "1981 US22"
python foldings.py "1981 US22"
python solutions.py "1981 US22"
python taxonomies.py "1972 TC2"
```

Underscores in the name are fine (`1981_US22`). Process every object listed
in the stage upstream CSV:

```bash
python periodograms.py all
python foldings.py all
```

For a long catalogue run, `all quiet` prints only the asteroid name and the
elapsed line. The log still keeps the full text:

```bash
python periodograms.py all quiet
python periodograms.py all nproc=4
python periodograms.py all quiet nproc=4
python foldings.py all quiet
python mocs_OI.py all
python solutions.py all
python taxonomies.py all
```

`nproc=4` runs four asteroids at a time. Each worker loads its own copy of
the MOI photometry. The parent process writes `periodograms.csv`.

Each run **appends** to `outputs/<stage>/<stage>.csv` and writes a log plus
optional WebP figures. Re-running the same provid **skips** if that provid is
already in the CSV (delete the CSV to start clean).

Typical products after the smoke-test:

```text
outputs/periodograms/periodograms.csv
outputs/periodograms/periodograms_figures/1981_US22_periodogram.webp
outputs/foldings/foldings.csv
outputs/foldings/foldings_figures/1981_US22_folding.webp
outputs/solutions/solutions.csv
outputs/solutions/solutions_figures/1981_US22_solution.webp
outputs/taxonomies/taxonomies.csv
outputs/taxonomies/taxonomies_figures/1972_TC2_taxonomy.webp
```

`solutions.py` reads retained periods from `outputs/mocs/mocs.csv` (not from
foldings directly).

`taxonomies.py` reads the colors of `outputs/solutions/solutions.csv` and runs before shapefit.
Until `solutions.py` has run over the whole catalogue, complete that file with
simulated rows: `python -m dev.simulate_solutions`.

---

## 6. Minimal checklist

- [ ] `cd pipeline`
- [ ] `make install`
- [ ] `make get_gdrive_data`
- [ ] `make get_public_data` (SPICE kernels into `inputs/kernels/`)
- [ ] `python crossmatches.py all`, `python orbits.py all`,
      `python states.py all`, `python mois.py all`
- [ ] Upstream files present (for solutions: `mocs`)
- [ ] `python periodograms.py "1981 US22"`
- [ ] `python foldings.py "1981 US22"`
- [ ] `python solutions.py "1981 US22"`
- [ ] `python taxonomies.py all`

More detail: [`PATTERN.md`](PATTERN.md).

-----
[MVROC Team](https://github.com/seap-udea/MVROC) (2026-present)
