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

### Update the inputs: `get_data.py`

Stage 0 of the pipeline. It keeps the raw inputs up to date with their
public sources, without downloading the 1 GB Rubin export again:

```bash
python get_data.py all
```

- **Rubin observations** (`inputs/obs_sbn_X05_full.parquet`). The Asteroid
  Institute export is also published as daily partitions (rows that entered
  the MPC database on one day, `created_at`), and a partition is rewritten
  whenever its rows change. The driver reads only metadata to decide: the
  `index.json` manifest of the export and one listing of the Google Cloud
  Storage JSON API (size, MD5 and time written of every partition file). It
  compares them with `outputs/get_data/rubin_partitions.json`, downloads only
  the new or changed partitions to a staging folder, merges them by `id`
  (insert new rows, update changed rows, delete rows the MPC removed),
  checks the rows of every day against `index.json`, and deletes the
  partition files. The first run has no manifest: it downloads only the
  partitions written after the newest `created_at` / `updated_at` of the
  local copy.
- **Deduplicated observations** (`inputs/obs_sbn_X05_dedup.parquet`). The
  export keeps detections submitted twice (same time, position and band, two
  ids). This copy drops them (`obstime` to 10 ms, `ra`, `dec` to 1e-4 deg,
  `band`; column `dup_hash`), keeping the row with a designation, then the
  latest `created_at`. `obs_sbn_X05_full.parquet` stays an exact copy of the
  export.
- **MPCORB extended** (`inputs/mpcorb_extended.dat.gz`). HTTP HEAD of the MPC
  URL; downloaded only when the ETag or the size changed
  (`outputs/get_data/mpcorb_source.json`).

`DOWNLOAD = True` at the top of `get_data.py` writes the inputs. Set it to
`False` to only print what would be updated. Without
`inputs/obs_sbn_X05_full.parquet`, the full export is downloaded once.

### Optional: refresh public inputs

Only when you want to **update** raw inputs from their public sources (not
needed for a normal first setup; `get_data.py` above is the incremental way):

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
get_data (inputs)
  → crossmatches → orbits → classification → states → mois
  → periodograms → foldings → mocs → solutions → taxonomies
  → mvroc
```

| Order | Stage | Driver today | Number objects | CPU time | Notes |
|------:|-------|--------------|---------------:|----------|-------|
| 0 | `get_data` | `get_data.py` | 556 partitions | 4.5 min first run, 0.0 min when up to date | updates `inputs/` from the Rubin export partitions and the MPC; see section 3 |
| 1 | `crossmatches` | `crossmatches.py` | 300,992 | 10.9 min (2 ms/object) | needs obs + MPCORB (+ MPC API) |
| 2 | `orbits` | `orbits.py` | 300,992 | 0.3 min (0.06 ms/object) | needs `crossmatches.csv` + MPCORB |
| 3 | `classification` | `classification.py` | 300,992 | 0.2 min (0.04 ms/object) | needs `orbits.csv`; writes `orbit_class` and `classification_figures/orbital_distribution.webp` |
| 4 | `states` | `states.py` | 300,992 | 1.5 min (0.3 ms/object) | runs after classification; needs `orbits.csv`, obs and `inputs/kernels/` |
| 5 | `mois` | `mois.py` | 9,476 | 1.0 min (6 ms/object) | Nobs >= 100, in `states.parquet`, and not a comet; needs obs, states and `crossmatches.csv` |
| 6 | `periodograms` | `periodograms.py` | 8,000 | ~72 h (33,000 ms/object) | needs photometry (mois+states+crossmatches) |
| 7 | `foldings` | `foldings.py` | 7,737 | 59.3 min (460 ms/object) | needs `periodograms.csv` |
| 8 | `mocs` | `mocs_OI.py` | 816 | < 0.1 min (< 10 ms/object) | human select-1..5 in `foldings_figures/.gallapp_multi` → `mocs.csv`. j or g alone stay out; j or g plus a selected panel still enter |
| 9 | `solutions` | `solutions.py` | 739 | 4.5 min (365 ms/object) | needs `mocs.csv` |
| 10 | `taxonomies` | `taxonomies.py` | 739 | 1.6 min (130 ms/object) | needs `solutions.csv` (colors g-r, r-i, i-z) |
| 11 | `mvroc` | `mvroc.py` | 739 | 0.8 min (65 ms/object) | last stage; joins each solution into `outputs/mvroc/mvroc.csv` |

Number of objects and CPU time are for the data available in November 2026.
`get_data` was timed on 28 December 2026 from a copy of the export of 2026-12-28:
the first run downloaded 2 partitions (3.8 MB) and MPCORB (111 MB).
The times come from the stage logs in `outputs/`. Classification was timed
on 23 December 2026 with the same 300,992-object `orbits.csv`. The `mvroc`
catalogue was timed the same day. Periodograms come from
`code/figures/figures_mvroc_moi/processing.log`: the 18 November 2026 run used
2 workers, and 33,000 ms/object is the CPU time of one asteroid. The pipeline
driver runs one asteroid at a time, so the stage estimate is that CPU time
times 8,000 objects. The logs print the stage time to 0.1 min; `mocs` finished
below that resolution. The per-object value is the stage time divided by the
number of objects in the table.

`mocs_OI.py` reads the gallapp classification and writes `outputs/mocs/mocs.csv`. An object marked only `j` or only `g` is not a MOC. An object that also has a selected panel enters even when `j` or `g` is present.

### Orbital classes

`classification.py` reads `a`, `e` and `q` from `outputs/orbits/orbits.csv` and writes one `orbit_class` per `provid_vro` in `outputs/classification/classification.csv`. The orbital elements stay in `orbits.csv`. Distances are in au. `Q = a (1 + e)` is the aphelion. Each object receives the first matching class in the driver: missing elements, then invalid elements, then `HYA` and `PAA`, then the elliptic cuts from `IEO` to `TNO`, and `AST` otherwise.

| Class | Meaning | Definition |
|-------|---------|------------|
| `NO_DATA` | No orbit | `a`, `e` or `q` is missing |
| `REVIEW` | Elements to review | `a`, `e` or `q` is not finite, `e < 0`, `a <= 0` or `q < 0` |
| `HYA` | Hyperbolic asteroid | `e > 1` |
| `PAA` | Parabolic asteroid | `e = 1` |
| `IEO` | Interior Earth object (Atira) | `Q < 0.983` |
| `ATE` | Aten | `a < 1.0` and `Q > 0.983` |
| `APO` | Apollo | `a > 1.0` and `q < 1.017` |
| `AMO` | Amor | `1.017 < q < 1.3` |
| `MCA` | Mars-crossing asteroid | `1.3 < q < 1.666` and `a < 3.2` |
| `IMB` | Inner main belt | `a < 2.0` and `q > 1.666` |
| `MBA` | Main-belt asteroid | `2.0 < a < 3.2` and `q > 1.666` |
| `OMB` | Outer main belt | `3.2 < a < 4.6` |
| `TJN` | Jupiter Trojan | `4.6 < a < 5.5` and `e < 0.3` |
| `CEN` | Centaur | `5.5 < a < 30.1` |
| `TNO` | Trans-Neptunian object | `a > 30.1` |
| `AST` | Other asteroid | elliptic orbit that matches none of the cuts above |

`IEO`, `ATE`, `APO` and `AMO` are the near-Earth classes. The catalogue histogram counts unique MPC objects and leaves `NO_DATA` out of the figure. The final report prints the `NO_DATA` count.

---

## 5. Run the available drivers

One positional argument: a provid or `all` (`get_data.py` takes only `all`).

Build the early stages for the whole catalogue (in this order):

```bash
python get_data.py all
python crossmatches.py all
python orbits.py all
python classification.py all
python states.py all
python mois.py all
```

With a single provid, `crossmatches.py`, `orbits.py`, `classification.py`,
`states.py` and `mois.py` print a per-object summary (MPC designation and
Rubin aliases, orbital elements, orbital class, geometry ranges and mean H,
or the MOI decision).
`crossmatches.csv`, `orbits.csv` and `classification.csv` are appended like the other CSVs;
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
python mvroc.py all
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

`taxonomies.py` reads the colors of `outputs/solutions/solutions.csv`.
Until `solutions.py` has run over the whole catalogue, complete that file with
simulated rows: `python -m dev.simulate_solutions`.

`mvroc.py` is the last stage. It writes `outputs/mvroc/mvroc.csv`, one row per
solution. The row repeats the object identifiers, the observation summary
(`n_obs`, first and last epoch, band counts and mean `H`), the orbit, the
orbital class, the MOC and periodogram context, every column of
`solutions.csv` and every column of `taxonomies.csv`. `mvroc.csv` is rewritten
on every run. The shared pipeline helpers live in `mvroc_common.py`.

---

## 6. Minimal checklist

- [ ] `cd pipeline`
- [ ] `make install`
- [ ] `make get_gdrive_data`
- [ ] `make get_public_data` (SPICE kernels into `inputs/kernels/`)
- [ ] `python get_data.py all` (update the Rubin observations and MPCORB)
- [ ] `python crossmatches.py all`, `python orbits.py all`,
      `python classification.py all`, `python states.py all`,
      `python mois.py all`
- [ ] Upstream files present (for solutions: `mocs`)
- [ ] `python periodograms.py "1981 US22"`
- [ ] `python foldings.py "1981 US22"`
- [ ] `python solutions.py "1981 US22"`
- [ ] `python taxonomies.py all`
- [ ] `python mvroc.py all`

More detail: [`PATTERN.md`](PATTERN.md).

-----
[MVROC Team](https://github.com/seap-udea/MVROC) (2026-present)
