# MVROC pipeline driver pattern

How to write a stage driver under `pipeline/`. Global variables and helpers of the pipeline: `mvroc_common.py` . Reference implementations:
`get_data.py`, `crossmatches.py`, `orbits.py`, `classification.py`, `states.py`, `mois.py`, `legacy.py`,
`periodograms.py`, `foldings.py`, `mocs_OI.py`, `solutions.py`, `taxonomies.py`,
`shapefits.py`, `sizes.py`, `dynamics.py`, `mvroc.py`, `products.py`.

---

## 1. What a driver is

One stage = one script = one scientific step.

| Piece | Role |
|-------|------|
| `pipeline/<stage>.py` | Science, stage constants, plot, CSV/log/CLI |
| `pipeline/mvroc_common.py` | Shared helpers used by **more than one** stage |
| `pipeline/outputs/<stage>/` | Everything this stage writes |

Do not invent a new architecture. Copy the human style of the reference drivers.

---

## 2. Pipeline layout

Always run with **cwd = `pipeline/`**. Paths are relative strings from there.

```text
pipeline/                       # cwd for every driver
  inputs/                       # raw downloads (not committed to git)
    obs_sbn_X05_full.parquet    # Rubin MPC observations (exact copy of the export)
    obs_sbn_X05_dedup.parquet   # same, without duplicated detections (get_data)
    mpcorb_extended.dat.gz      # MPCORB extended (MPC)
    kernels/                    # SPICE kernels (used by states)
      naif0012.tls              #   leap seconds
      gm_de440.tpc              #   GM of the Sun (DE440)
      de440s.bsp                #   planetary ephemeris (Earth position)
  outputs/                      # stage outputs only
    get_data/
    crossmatches/
    orbits/
    classification/
    states/
    mois/
    legacy/
    periodograms/
    foldings/
    mics/
    solutions/
    taxonomies/
    shapefits/
    sizes/
    dynamics/
    mvroc/
    products/
  mvroc_common.py
  mvroc.py
  get_data.py
  products.py
  crossmatches.py
  orbits.py
  classification.py
  states.py
  mois.py
  legacy.py
  periodograms.py
  foldings.py
  mics_OI.py
  solutions.py
  taxonomies.py
  shapefits.py
  sizes.py
  dynamics.py
  PATTERN.md
```

| Path from `pipeline/` | Constant in `mvroc_common.py` | Role |
|-----------------------|------------------------|------|
| `inputs/` | `INPUTS` | Raw downloads (obs + MPCORB + kernels) |
| `inputs/kernels/` | `KERNELS` | SPICE kernels |
| `outputs/` | `OUTPUTS` | Per-stage pipeline outputs |

**Do not use** `pathlib.Path.resolve()`, `__file__`, or path helper wrappers
(`set_fig_dir`, `results_path`, …).

### Getting the data

Large files are **gitignored**. From **`pipeline/`**:

```bash
cd pipeline
make install
make get_gdrive_data
make get_outputs
make backup
```

**`make backup`** packs `outputs/` into `mvroc_pipeline_outputs.tar.gz`
and copies that archive to `gdrive-repo/mvroc-pipeline-data/` with
`rsync`. After the Drive copy has the same size as the local archive,
the local archive is deleted. The link `pipeline/gdrive-repo` must exist.
If the archive is already on Drive, it must be downloaded locally before
the copy.

**`make get_outputs`** downloads that archive from Google Drive and
unpacks it into `outputs/`. It stops on the master copy, which contains
`.lock_master`. That lock file is not published on GitHub.

**`make get_gdrive_data`** pulls the mirrored tree from
[mvroc-pipeline-data](https://drive.google.com/drive/folders/1gddbkDYiGWRI4pVhKPfR5AGp5dNpTrBW?usp=drive_link)
and **skips** paths that already exist locally:

| Local path (under `pipeline/`) | Role |
|--------------------------------|------|
| `inputs/obs_sbn_X05_full.parquet` | Rubin MPC observations (X05) |
| `inputs/mpcorb_extended.dat.gz` | MPCORB extended orbital elements |
| `inputs/greenstreet_et_al-2026.csv` | Greenstreet et al. (2026) rotation table |
| `mvroc_pipeline_outputs.tar.gz` | Packed `outputs/`, restored by `make get_outputs` |

Share that Drive folder as *Anyone with the link / Viewer* so `gdown` can
list and download it.

**SPICE kernels** are downloaded by `make get_public_data` from
[mvroc-pipeline-data](https://drive.google.com/drive/folders/1gddbkDYiGWRI4pVhKPfR5AGp5dNpTrBW?usp=drive_link)
into `inputs/kernels/` (also gitignored):

| Local path (under `pipeline/`) | Role |
|--------------------------------|------|
| `inputs/kernels/naif0012.tls` | Leap seconds (UTC -> ET) |
| `inputs/kernels/gm_de440.tpc` | GM of the Sun (DE440) |
| `inputs/kernels/de440s.bsp` | Planetary ephemeris (Earth position) |

Without `make` (e.g. on Windows), run the same scripts from `pipeline/`:
`python -m pip install -r .bin/requirements.txt`,
`python .bin/get_gdrive_data.py`, `python .bin/get_public_data.py`.

**Optional — update public inputs only** (not part of a normal first setup).
Use when refreshing obs / MPCORB from their public URLs, and to fetch the
SPICE kernels from Drive:

```bash
make get_public_data
```

| Local path (under `pipeline/`) | Source |
|--------------------------------|--------|
| `inputs/obs_sbn_X05_full.parquet` | Asteroid Institute public bucket |
| `inputs/mpcorb_extended.dat.gz` | Minor Planet Center |
| `inputs/kernels/naif0012.tls` | Google Drive `mvroc-pipeline-data/inputs/kernels/` |
| `inputs/kernels/gm_de440.tpc` | Google Drive `mvroc-pipeline-data/inputs/kernels/` |
| `inputs/kernels/de440s.bsp` | Google Drive `mvroc-pipeline-data/inputs/kernels/` |

Also skips existing local files; delete them first to force a refresh.

**Update — `get_data.py` (stage 0).** Keeps the observations and MPCORB up to
date:

```bash
python get_data.py all                             # check only: prints what changed
python get_data.py all full_download=true          # download the full Rubin file if it changed
python get_data.py all incremental_download=true   # download only the changed partitions
```

`full_download=true` compares the size and MD5 of the local copy with the
metadata of the remote full file (GCS JSON API) and downloads the whole file
only when they differ or there is no local copy. A copy updated with
`incremental_download=true` has the same rows but another MD5, so it counts
as outdated.

With `incremental_download=true` the full file is not downloaded again. The
Rubin export is also published as daily partitions (rows that entered
the MPC database on one day, `created_at`), and a partition is rewritten
whenever its rows change. The driver decides from metadata only (`index.json`
of the export and one listing of the Google Cloud Storage JSON API with
size, MD5 and time written of every partition file), downloads the new or
changed partitions to `outputs/get_data/partitions_staging/`, merges them
into `inputs/obs_sbn_X05_full.parquet` by `id` (upsert + delete), checks the
rows of every day against `index.json`, and deletes the partition files.
Their metadata is kept in `outputs/get_data/rubin_partitions.json` (Appendix
A.14).

Both downloads also write `inputs/obs_sbn_X05_dedup.parquet` (A.1b) and
update MPCORB when the MPC ETag or size changed. Without them nothing is
downloaded and no input is written.

Column schemas: Appendix A.1–A.2b (inputs), A.3–A.6 (crossmatches / orbits /
classification / states / mois) and A.4b (`classification.csv`).

---

## 3. Upstream and downstream

The pipeline is **sequential**. A driver assumes earlier stages already ran.

Before writing a driver, declare:

1. **Stage name** — short plural or stage noun (`periodograms`, `foldings`, `solutions`).
2. **Upstream** — stage outputs (or `inputs/`) that must exist first.
3. **Downstream** — stages that will read this stage later.

### Photometry (shared join)

Several photometric stages do **not** read `mois.parquet` alone. They call
`mv.load_moi_photometry()`, which builds one light-curve table by joining:

| Source | Path | Columns used |
|--------|------|--------------|
| MOI observations | `outputs/mois/mois.parquet` | `id`, `obstime`, `permid`, `provid`, `ra`, `dec`, `band`, `mag`, `rmsmag` |
| Absolute mag / geometry | `outputs/states/states.parquet` | `id`, `H`, `provid_mpc` (join on `id`) |
| Dual-provid aliases | `outputs/crossmatches/crossmatches.csv` | `provid_vro`, `provid_mpc` (merge aliases) |

Result columns: `id`, `obstime`, `permid`, `provid`, `ra`, `dec`, `band`,
`mag`, `rmsmag`, `H`, `provid_mpc`, `mpc_designation`, `night`.
Bands are normalized to `Lu`/`Lg`/`Lr`/`Li`/`Lz`/`Ly`. See Appendix A.9.

In this document, **photometry** always means that join — never a free-standing
file named `photometry.*`.

### Current stage order

| Order | Stage | Upstream (exact paths) | Writes |
|------:|-------|------------------------|--------|
| 0 | seed | external downloads for early drivers (`crossmatches` / `orbits` / `states` / `mois`; see **Getting the data** above) | `inputs/obs_sbn_X05_full.parquet`, `inputs/mpcorb_extended.dat.gz`, `inputs/kernels/naif0012.tls`, `inputs/kernels/gm_de440.tpc`, `inputs/kernels/de440s.bsp` |
| 0 | `get_data` | Asteroid Institute bucket (`index.json`, daily partitions, GCS JSON API), MPC (`mpcorb_extended.dat.gz`), `inputs/obs_sbn_X05_full.parquet` | `inputs/obs_sbn_X05_full.parquet`, `inputs/obs_sbn_X05_dedup.parquet`, `inputs/mpcorb_extended.dat.gz`, `outputs/get_data/rubin_partitions.json`, `mpcorb_source.json`, `get_data.log` |
| 1 | `crossmatches` | `inputs/obs_sbn_X05_full.parquet`, `inputs/mpcorb_extended.dat.gz`, MPC Identifier API | `outputs/crossmatches/crossmatches.csv`, `mpc_query_identifier.json`, `crossmatches.log` |
| 2 | `orbits` | `outputs/crossmatches/crossmatches.csv`, `inputs/mpcorb_extended.dat.gz` | `outputs/orbits/orbits.csv`, `orbits.log` |
| 3 | `classification` | `outputs/orbits/orbits.csv` | `outputs/classification/classification.csv`, `classification_figures/orbital_distribution.webp`, `classification.log` |
| 4 | `states` | `outputs/orbits/orbits.csv`, `inputs/obs_sbn_X05_full.parquet`, `inputs/kernels/naif0012.tls`, `inputs/kernels/gm_de440.tpc`, `inputs/kernels/de440s.bsp` | `outputs/states/states.parquet`, `states.log` |
| 5 | `mois` | `inputs/obs_sbn_X05_full.parquet`, `outputs/states/states.parquet`, `outputs/crossmatches/crossmatches.csv` | `outputs/mois/mois.parquet`, `mois.log` |
| 6 | `legacy` | `outputs/mois/mois.parquet`, `outputs/crossmatches/crossmatches.csv`, `inputs/greenstreet_et_al-2026.csv`, JPL SBDB query API | `outputs/legacy/legacy.csv`, `legacy.log` |
| 7 | `periodograms` | photometry = mois + states + crossmatches | `outputs/periodograms/periodograms.csv`, `periodograms_figures/*_periodogram.webp`, `periodograms.log` |
| 8 | `foldings` | `outputs/periodograms/periodograms.csv` + photometry | `outputs/foldings/foldings.csv`, `foldings_figures/*_folding.webp`, `foldings_data/*_P*_folding.csv`, `foldings.log` |
| 9 | `mics` | `outputs/foldings/foldings_figures/.gallapp_multi`, `outputs/foldings/foldings.csv`, `outputs/periodograms/periodograms.csv` | `outputs/mics/mics.csv`, `mics.log` |
| 10 | `solutions` | `outputs/mics/mics.csv`, `outputs/orbits/orbits.csv` + photometry | `outputs/solutions/solutions.csv`, `solutions_figures/*_S*_solution.webp`, `solutions_data/*_S*_folding.csv`, `solutions.log` |
| 11 | `remics` | `outputs/solutions/solutions.csv`, `outputs/solutions/solutions_figures/.gallapp_multi`, `outputs/solutions/solutions_figures/.gallapp_classes`, `outputs/mics/mics.csv` | `outputs/remics/remics.csv`, rewritten `solutions.csv` and `mics.csv`, `remics.log` |
| 12 | `taxonomies` | `outputs/solutions/solutions.csv` (colors `g-r`, `r-i`, `i-z`) | `outputs/taxonomies/taxonomies.csv`, `taxonomies_figures/*_taxonomy.webp`, `taxonomies.log` |
| 13 | `shapefits` | `outputs/taxonomies/taxonomies.csv`, `outputs/solutions/solutions.csv` + photometry | `outputs/shapefits/shapefits.csv`, `shapefits_figures/*_S*_shapefits.webp`, `shapefits.log` |
| 14 | `sizes` | `outputs/shapefits/shapefits.csv`, `outputs/taxonomies/taxonomies.csv`, `inputs/taxclass-albedos.csv` + photometry | `outputs/sizes/sizes.csv`, `sizes.log` |
| 15 | `dynamics` | `outputs/mois/mois.parquet` or `outputs/mics/mics.csv`, `outputs/orbits/orbits.csv`, JPL Horizons (planets) | `outputs/dynamics/dynamics_mois.csv` or `dynamics_mics.csv`, `libration_states_<sample>/<resonance>.csv`, `dynamics_figures/*_dynamics.webp`, `dynamics.log` |
| 16 | `mvroc` | `outputs/solutions/solutions.csv`, `outputs/remics/remics.csv`, `outputs/taxonomies/taxonomies.csv`, `outputs/shapefits/shapefits.csv`, `outputs/sizes/sizes.csv`, `outputs/mics/mics.csv`, `outputs/periodograms/periodograms.csv`, `outputs/orbits/orbits.csv`, `outputs/classification/classification.csv`, `outputs/crossmatches/crossmatches.csv`, `outputs/legacy/legacy.csv`, photometry | `outputs/mvroc/mvroc.csv`, `mvroc.log` |
| 17 | `products` | `outputs/mvroc/mvroc.csv`, `outputs/taxonomies/taxonomies.csv`, `outputs/classification/classification.csv`, `outputs/orbits/orbits.csv`, `outputs/mois/mois.parquet`, `outputs/mics/mics.csv`, `outputs/dynamics/dynamics_mois.csv`, `outputs/dynamics/dynamics_mics.csv`, `outputs/foldings/foldings_figures/`, `outputs/solutions/solutions_figures/` | `../products/gallery/orbital_distribution.png`, `../products/gallery/mvroc_vs_literature_periods.png`, `../products/reports/tab_pipeline.tex`, `../products/reports/pipeline.md`, `../products/reports/tab_fastrotators.tex`, `../products/reports/fastrotators.md`, `../products/figures/folding_figures/`, `../products/figures/solution_figures/`, `../products/releases/mvroc_YYYYMMDD.csv`, `../products/mvroc_latest.csv`, `../products/mvroc_quickstart.ipynb`, `outputs/products/products.log` |

`crossmatches`, `orbits`, `classification`, `states`, `mois`, `legacy` and `mics` have drivers.
Column schemas still apply (Appendix A).

`get_data` is the only driver that writes to `inputs/`: its products are
the raw inputs of the other stages. Its own files (manifest, MPCORB source
record, log) stay in `outputs/get_data/`.

`taxonomies` runs after `solutions` and before `mvroc`. Until `solutions.py` has run over the full
catalogue, `solutions.csv` is completed with simulated rows (colors of the
MVROC catalogue `code/data/mvroc (1).csv`) by:

```bash
python ../code/pipeline-dev/simulate_solutions.py
```

It appends in the `solutions.csv` schema and never touches provids already
written by `solutions.py`.

### Rules

- Read earlier stage results from the **exact** upstream paths above.
- Read raw downloads from `inputs/` when needed
  (`mv.OBSERVATIONS_PARQUET`, `mv.MPCORB_DAT`, kernels under `mv.KERNELS`).
- Do **not** reimplement an upstream stage inside a later driver.
- If an upstream file is missing, exit with a clear message.
- Document Inputs / Outputs (including upstream paths) in the driver docstring.
- Split monolithic procedures into thin drivers along this order.

### Example chain

```text
get_data (inputs) → crossmatches → orbits → classification → states → mois
  → periodograms → foldings → mocs → solutions → taxonomies
inputs → crossmatches → orbits → classification → states → mois
   → legacy
   → periodograms → foldings → mics → solutions → taxonomies
  → mvroc
```

**`get_data.py`** reads the public sources (no web scraping: `index.json`
of the Asteroid Institute export, the GCS JSON API, HTTP HEAD of the MPC
file) and writes:

- `inputs/obs_sbn_X05_full.parquet` (copy of the export, downloaded whole or
  updated from the daily partitions by `id`; written to `.tmp`, validated,
  then renamed)
- `inputs/obs_sbn_X05_dedup.parquet` (without duplicated detections)
- `inputs/mpcorb_extended.dat.gz` (only when the MPC published a new one)
- `outputs/get_data/rubin_partitions.json` (metadata of the merged partitions)
- `outputs/get_data/mpcorb_source.json` (ETag and size of the local MPCORB)
- `outputs/get_data/remote_record.json` (remote metadata seen by the last run)
- `outputs/get_data/get_data.log`

Partition files are downloaded to `outputs/get_data/partitions_staging/`
and deleted after the merge. Without a manifest (first run, or after
`outputs/` was cleaned) only the partitions written after the newest
`created_at` / `updated_at` of the local copy are downloaded. Without a
local copy, the full export is downloaded once.

**`crossmatches.py`** reads `inputs/obs_sbn_X05_full.parquet` and
`inputs/mpcorb_extended.dat.gz` (plus the MPC Designation Identifier API for
objects not in MPCORB) and writes:

- `outputs/crossmatches/crossmatches.csv` (one row per matched `provid_vro`)
- `outputs/crossmatches/mpc_query_identifier.json` (cache of API answers)
- `outputs/crossmatches/crossmatches.log`

**`orbits.py`** reads `outputs/crossmatches/crossmatches.csv` and
`inputs/mpcorb_extended.dat.gz` and writes:

- `outputs/orbits/orbits.csv` (one row per `provid_vro`)
- `outputs/orbits/orbits.log`

**`classification.py`** reads `outputs/orbits/orbits.csv` and writes:

- `outputs/classification/classification.csv` (one row per `provid_vro`,
  with `orbit_class`; the elements stay in `orbits.csv`)
- `outputs/classification/classification_figures/orbital_distribution.webp`
  (catalogue histogram, written by `all`; `NO_DATA` is omitted)
- `outputs/classification/classification.log`

Objects with missing orbital elements stay in the CSV as `NO_DATA`. The
final report prints that count. The stage applies no observation-count
cut. `states.py` runs next and reads the epoch and elements from
`orbits.csv`.

**`states.py`** reads `outputs/orbits/orbits.csv`,
`inputs/obs_sbn_X05_full.parquet` and `inputs/kernels/` and writes:

- `outputs/states/states.parquet` (one row per observation id; rewritten
  every run, see section 9)
- `outputs/states/states.log`

**`mois.py`** reads `inputs/obs_sbn_X05_full.parquet`,
`outputs/states/states.parquet` and
`outputs/crossmatches/crossmatches.csv` and writes:

- `outputs/mois/mois.parquet` (original observations of the selected
  objects; rewritten on every `all` run, see section 9)
- `outputs/mois/mois.log`

An object is a MOI when it has Nobs >= 100 in the original list, is
present in `states.parquet`, and is not a comet. A comet is an object
with `match_kind = comet`, MPC object type Comet, or a cometary
designation such as `C/2025 M2`, `P/2025 OZ695` or `(150P)`. A single
provid only prints that decision and does not rewrite the parquet.

**`periodograms.py`** reads photometry via `mv.load_moi_photometry()` and writes:

- `outputs/periodograms/periodograms.csv` (one row per asteroid)
- `outputs/periodograms/periodograms_figures/<provid>_periodogram.webp`
- `outputs/periodograms/periodograms.log`

**`foldings.py`** reads:

- `outputs/periodograms/periodograms.csv` (`periods_dem_h` vote tokens)
- photometry via `mv.load_moi_photometry()`

and writes:

- `outputs/foldings/foldings.csv` (one row per plotted two-peak solution)
- `outputs/foldings/foldings_figures/<provid>_folding.webp`
- `outputs/foldings/foldings.log`

**`mics_OI.py`** reads the human classification in
`outputs/foldings/foldings_figures/.gallapp_multi`, the panel periods in
`outputs/foldings/foldings.csv` and `n_obs` plus `p_rot_dem_h` from
`outputs/periodograms/periodograms.csv`, and writes:

- `outputs/mics/mics.csv` (one row per asteroid with at least one
  select-1 ... select-5 panel)
- `outputs/mics/mics.log`

Panel 1 is the first foldings.csv row of that provid. A figure marked
only j, only g, or only j and g is not a MIC. A figure that also carries
j or g still enters when it has a selected panel; j and g do not choose
the solution.

**`solutions.py`** reads:

- `outputs/mics/mics.csv` (`solutions`, `periods_h`)
- `outputs/orbits/orbits.csv` (`a`, for the orbital period of the baseline)
- photometry via `mv.load_moi_photometry()`

and writes:

- `outputs/solutions/solutions.csv` (one row per retained solution)
- `outputs/solutions/solutions_figures/<provid>_S<solution_id>_solution.webp`
- `outputs/solutions/solutions_data/<provid>_S<n>_folding.csv`
- `outputs/solutions/solutions.log`

**`taxonomies.py`** reads:

- `outputs/solutions/solutions.csv` (`g-r`, `r-i`, `i-z` and their errors)

and writes:

- `outputs/taxonomies/taxonomies.csv` (one row per solution)
- `outputs/taxonomies/taxonomies_figures/<provid>_taxonomy.webp`
- `outputs/taxonomies/taxonomies.log`

**`shapefits.py`** reads:

- `outputs/taxonomies/taxonomies.csv`
- `outputs/solutions/solutions.csv` (`solution_id`, `p_rot_h`)
- photometry via `mv.load_moi_photometry()`

Points farther than twice the light-curve amplitude from the two-peak curve
are excluded from the fit and from the reduced chi-square.

and writes:

- `outputs/shapefits/shapefits.csv` (one row per solution)
- `outputs/shapefits/shapefits_figures/<provid>_S<solution_id>_shapefits.webp`
- `outputs/shapefits/shapefits.log`

**`sizes.py`** reads:

- `outputs/shapefits/shapefits.csv`
- `outputs/taxonomies/taxonomies.csv`
- `inputs/taxclass-albedos.csv`
- photometry via `mv.load_moi_photometry()`

and writes:

- `outputs/sizes/sizes.csv` (one row per MIC asteroid)
- `outputs/sizes/sizes.log`

**`dynamics.py`** reads:

- `outputs/mois/mois.parquet` or `outputs/mics/mics.csv` (`provid`)
- `outputs/orbits/orbits.csv` (`epoch_tdb`, `a`, `e`, `incl`, `node`,
  `peri`, `M`)
- JPL Horizons state vectors of the Sun and the planets (network)

`python dynamics.py mois` reads the MOI. `python dynamics.py mics` reads
the MIC. An asteroid whose `a` falls inside a resonance window is integrated
with REBOUND (IAS15), and its critical argument is classified as librating or
circulating. It writes:

- `outputs/dynamics/dynamics_mois.csv` or `dynamics_mics.csv` (one row per asteroid, `flag_resonant`)
- `outputs/dynamics/libration_states_mois/<resonance>.csv` or `libration_states_mics/<resonance>.csv`
- `outputs/dynamics/dynamics_figures/<provid>_dynamics.webp`
- `outputs/dynamics/dynamics.log`

**`mvroc.py`** joins the solution catalogue and writes:

- `outputs/mvroc/mvroc.csv` (one row per solution; rewritten on every run)
- `outputs/mvroc/mvroc.log`

**`products.py`** is the last stage. It reads the catalogue and the
classification figures and writes the public products:

- `../products/gallery/orbital_distribution.png` (all, MOI and MIC class histograms)
- `../products/gallery/mvroc_vs_literature_periods.png` (catalogue periods against Greenstreet et al., Vavilov et al. and SBDB)
- `../products/gallery/mic_taxonomies.png` (taxonomy plane of the MIC asteroids with one letter class)
- `../products/gallery/period_vs_diameter.png` (rotation period against estimated diameter, with the cohesion curves of Vavilov et al. 2026)
- `../products/reports/tab_pipeline.tex` and `../products/reports/pipeline.md` (reduction counts)
- `../products/reports/tab_fastrotators.tex` and `../products/reports/fastrotators.md` (fast-rotator table)
- `../products/figures/folding_figures/` (copy of `outputs/foldings/foldings_figures/`)
- `../products/figures/solution_figures/` (copy of `outputs/solutions/solutions_figures/`)
- `../products/releases/mvroc_YYYYMMDD.csv` (catalogue release of that day)
- `../products/mvroc_latest.csv` (symbolic link to the latest release)
- `../products/RELEASE.md` (yields of the latest release)
- `../products/mvroc_quickstart.ipynb` (reads `mvroc_latest.csv`)
- `outputs/products/products.log`

`../products/README.md` is the static column guide of the public catalogue.
It does not store the object counts of a release.

The shared helpers are `mvroc_common.py`. `mvroc.py` is the catalogue driver.
`products.py` publishes that catalogue.

---

## 4. Layout and execution

```bash
cd pipeline
python get_data.py all full_download=true
python crossmatches.py all
python orbits.py all
python states.py all
python mois.py all
python periodograms.py "1981 US22"
python foldings.py all
python solutions.py "1981 US22"
python taxonomies.py all
python dynamics.py mics
python mvroc.py all
python products.py all
```

Create the output directory once at driver start:

```python
os.makedirs(OUT_DIR, exist_ok=True)
```

Do not re-check paths inside the per-asteroid loop.

### Stage constants (top of the driver)

```python
OUT_DIR = "outputs/foldings"
RESULTS_CSV = f"{OUT_DIR}/foldings.csv"
LOG_FILE = f"{OUT_DIR}/foldings.log"
UPSTREAM_CSV = "outputs/periodograms/periodograms.csv"  # if needed
RESULTS_COLUMNS = [
    "provid",
    "selected",
    "p_rot_fold_h",
    # ...
]
```

Shared paths live in `mvroc_common.py`:

```python
INPUTS = "inputs"
OUTPUTS = "outputs"

OBSERVATIONS_PARQUET = "inputs/obs_sbn_X05_full.parquet"
MPCORB_DAT = "inputs/mpcorb_extended.dat.gz"
KERNELS = "inputs/kernels"  # SPICE kernels

CROSSMATCHES_CSV = "outputs/crossmatches/crossmatches.csv"
ORBITS_CSV = "outputs/orbits/orbits.csv"
STATES_PARQUET = "outputs/states/states.parquet"
MOIS_PARQUET = "outputs/mois/mois.parquet"
MICS_CSV = "outputs/mics/mics.csv"
SOLUTIONS_CSV = "outputs/solutions/solutions.csv"
```

Photometry for photometric stages is loaded once with:

```python
df = mv.load_moi_photometry()
# joins mois.parquet + states.parquet + crossmatches.csv
# -> id, obstime, permid, provid, ra, dec, band, mag, rmsmag,
#    H, provid_mpc, mpc_designation, night
```

---

## 5. Naming

| Thing | Pattern | Example |
|-------|---------|---------|
| Driver file | `<stage>.py` | `periodograms.py`, `solutions.py` |
| Entry point | `mvroc_<stage>()` | `mvroc_periodograms()`, `mvroc_solutions()` |
| One-object science | `mvroc_<algo>_asteroid(...)` | `mvroc_periodogram_asteroid(...)` |
| Figure | `mvroc_<algo>_plot(...)` | `mvroc_folding_plot(...)`, `mvroc_solution_plot(...)` |
| Skip helper | `mv.already_in_outputs(provid, RESULTS_CSV)` | shared in `mvroc_common.py` |
| Skip set (many objects) | `mv.provids_in_outputs(RESULTS_CSV, column)` | reads the CSV once |
| Single-object printout | `print_<algo>(...)` | `print_crossmatch`, `print_orbit`, `print_state` |
| Arrays | plural `s` suffix | `ts`, `ys`, `dys` |
| Constants | `UPPER_CASE` | `NB`, `N_FREQ`, `MIN_MAG_ERROR` |

Repeated magic numbers become named constants (in the driver if stage-local;
in `mvroc_common.py` if shared). Prefer the literal `"H"` over a useless global
`PROP = "H"`.

Figure stems:

| Stage | Figure path |
|-------|-------------|
| classification | `outputs/classification/classification_figures/orbital_distribution.webp` |
| periodograms | `outputs/periodograms/periodograms_figures/<provid>_periodogram.webp` |
| foldings | `outputs/foldings/foldings_figures/<provid>_folding.webp` |
| solutions | `outputs/solutions/solutions_figures/<provid>_S<solution_id>_solution.webp` |
| taxonomies | `outputs/taxonomies/taxonomies_figures/<provid>_taxonomy.webp` |
| products | `../products/gallery/orbital_distribution.png`, `../products/gallery/mvroc_vs_literature_periods.png`, `../products/gallery/mic_taxonomies.png`, `../products/gallery/period_vs_diameter.png` |

---

## 6. `mvroc_common.py` vs the driver

**Put in `mvroc_common.py` only what a second stage already needs:**

- path constants (`INPUTS`, `OUTPUTS`, stage CSV/parquet paths)
- `load_moi_photometry`, `prepare_asteroid`, `observation_counts`, …
- `LogOutput`, `save_figure`, `slug`
- common helpers: `cadence_min_period`, `merge_frequencies`, `already_in_outputs`,
  `provids_in_outputs`
- shared constants: `MIN_MAG_ERROR`, `DPI`, …

**Keep in the driver:**

- stage science
- stage constants
- stage plot
- stage CSV / log / CLI

If unsure, leave it in the driver. Move to `mvroc_common.py` when a second stage
imports it for real. Prefer importing another driver's helpers only as a
temporary bridge; promote shared code into `mvroc_common.py` soon after.

---

## 7. File skeleton

```python
#!/usr/bin/env python3
"""One-line summary of the stage.

Stage: <stage>
Upstream: <upstream stages / paths>
Downstream: <who reads this next>

Usage (always from the pipeline/ directory):

    python <stage>.py "1981 US22"
    python <stage>.py 1981_US22
    python <stage>.py all
"""

import os
import sys
import time

import numpy as np
import pandas as pd

import mvroc_common as mv

# ---------------------------------------------------------------------------
# <Stage> constants
# ---------------------------------------------------------------------------
OUT_DIR = "outputs/<stage>"
RESULTS_CSV = f"{OUT_DIR}/<stage>.csv"
LOG_FILE = f"{OUT_DIR}/<stage>.log"
RESULTS_COLUMNS = ["provid", ...]

# ---------------------------------------------------------------------------
# Small helpers
# ---------------------------------------------------------------------------
def helper(...):
    """Summary.

    Parameters
    ----------
    ...

    Returns
    -------
    ...

    Examples
    --------
    >>> helper(...)
    ...
    """
    ...

# ---------------------------------------------------------------------------
# Plot
# ---------------------------------------------------------------------------
def mvroc_<algo>_plot(...):
    ...

# ---------------------------------------------------------------------------
# Science: one asteroid
# ---------------------------------------------------------------------------
def mvroc_<algo>_asteroid(df, provid, ..., qplot=True):
    ...

# ---------------------------------------------------------------------------
# <Stage> driver
# ---------------------------------------------------------------------------
def mvroc_<stage>():
    ...

if __name__ == "__main__":
    mvroc_<stage>()
```

Section headers sit **immediately** above the first routine (no blank line
after the `# ---` block). Use **one** blank line between routines — never two.

---

## 8. CLI

One positional argument only:

```text
python <stage>.py "<provid>" | python <stage>.py <provid_with_underscores> | python <stage>.py all
```

`get_data.py` accepts only `all` (it updates whole input files), plus
`full_download=true` or `incremental_download=true` (not both) to download and
write the inputs. Without them the run only compares the local inputs with the
remote ones.
`periodograms.py` and `foldings.py` also accept `all quiet`. The terminal
then prints only the asteroid banner and the elapsed line
(`elapsed`, progress, ok, fail). The log keeps the full text.
`periodograms.py` and `shapefits.py` also accept `all nproc=4`, alone or with `quiet`.
Workers compute the fits; the parent appends the stage CSV.
Every driver accepts `force`, with one provid or with `all`. `force`
recomputes objects already written by that stage and replaces their rows
and figures. Without `force`, a provid already in the stage CSV is skipped.
`products.py` accepts `all force`.

```python
# --> Check command-line arguments.
parsed = mv.read_provid_cli([arg.strip() for arg in sys.argv[1:]])
if parsed is None:
    print('Usage: python orbits.py "<provid>" | python orbits.py all')
    raise SystemExit(2)
target, force = parsed

# --> Get the target provid.
if target.lower() != "all":
    target = target.replace("_", " ")
```

- No argparse.
- No fig-dir or other dead flags. `force` is the flag that repeats work.
- If a parameter is almost always the same value, hard-code a constant.
- `qplot=True` is fine when it separates science from plotting.
- With a single provid, catalogue-wide stages (`crossmatches`, `orbits`,
  `states`) print a per-object summary (`print_<algo>`) instead of the
  catalogue summary printed with `all`.

---

## 9. Results CSV

- Path: `outputs/<stage>/<stage>.csv`
- At driver start: create with header if missing
- Per asteroid (or per solution): **append** with `header=False`
- Without `force`, never rewrite or upsert rows. The user can delete the CSV
  to start clean.
- With `force`, recompute the object and replace its previous rows.
  `all force` on the catalogue stages that build one row per object
  (`crossmatches`, `orbits`, `classification`) rewrites the stage CSV.
- Skip with `mv.already_in_outputs(provid, RESULTS_CSV)` unless `force`

```python
# --> Initialize the results CSV if it doesn't exist.
if not os.path.isfile(RESULTS_CSV):
    pd.DataFrame(columns=RESULTS_COLUMNS).to_csv(RESULTS_CSV, index=False)
    print(f"Created {RESULTS_CSV}")

...
if mv.already_in_outputs(provid, RESULTS_CSV):
    print(f"{provid}: already in {os.path.basename(RESULTS_CSV)}, skip")
    continue

...
pd.DataFrame([row], columns=RESULTS_COLUMNS).to_csv(
    RESULTS_CSV, mode="a", header=False, index=False
)
```

Do not write incidental `*_observations.csv` files unless the stage product
truly needs them.

Stages keyed by `provid_vro` (`crossmatches`, `orbits`) cannot use
`mv.already_in_outputs` (it reads a `provid` column); they read the done set
once with `mv.provids_in_outputs(RESULTS_CSV, "provid_vro")`.

**Parquet exception (`states`, `mois`).** A parquet file cannot be appended.
`states.py` rewrites `states.parquet` on every run: the `orbits.csv` row of
each object (`provid_mpc`, `permid`, epoch and MPCORB elements) is hashed
(`orbit_hash`); objects with an unchanged hash keep their rows
(`flag_updated = 0`) and new or changed objects are recomputed
(`flag_updated = 1`). The file is written to `states.parquet.tmp` and then
renamed.

`mois.py all` rewrites `mois.parquet` with the original observations of
every object that meets the quality cuts (Nobs >= 100, present in
`states.parquet`, and not a comet). The file is written to
`mois.parquet.tmp` and then renamed. A single provid only prints the
decision.

`get_data.py all full_download=true` replaces the observations only after the
size and MD5 of the new file are checked, and removes the manifest of the old
copy. `get_data.py all incremental_download=true` rewrites `inputs/obs_sbn_X05_full.parquet` only when a
partition changed: the merged table is written to
`obs_sbn_X05_full.parquet.tmp`, checked (unique ids, rows of every day equal
to `index.json`) and then renamed; the manifest is written last. A failed
run leaves the input and the manifest as they were.

**Schema guard.** Never append to (or merge with) a file written with other
columns: CSV stages call `mv.check_results_header(RESULTS_CSV,
RESULTS_COLUMNS)` at start; `states.py` checks the parquet schema the same
way. Both stop with "Delete it and run again".

---

## 10. Logging and comments

Mirror stdout to the stage log:

```python
# --> Create the output directory and set up logging.
os.makedirs(OUT_DIR, exist_ok=True)
log = open(LOG_FILE, "a", encoding="utf-8")
# --> Mirror all print() output to the log file and to the terminal.
sys.stdout = mv.LogOutput(sys.__stdout__, log)
```

Print style:

```text
====================
1981 US22
====================
  N = 670 observations
  Lr: N = 312, P_rot = 2.9377 h
  skip: no band with at least 5 points
```

- Detail lines indented with two spaces.
- Milestone comments use `# --> ...` (important procedure steps only).
- ASCII only in messages and docstrings (no fancy unicode arrows or dashes).

Example milestones inside science code:

```python
# --> Prepare multiband frame (drop Lu, reject magnitude outliers).
...
# --> Score each voted period with a joint 2-peak harmonic fit.
...
# --> One CSV row per plotted solution (selected + other two-peak panels).
```

---

## 11. Figures

- Save with `mv.save_figure(fig, path)` (WebP + MVROC watermark).
- Path: `f"{FIG_DIR}/{mv.slug(provid)}_<stem>.webp"`, with
  `FIG_DIR = f"{OUT_DIR}/<stage>_figures"`
- Keep **calculation** and **plot** in separate routines.
- Plotting is optional via `qplot=True` when the CSV row is the main product.

```python
path = f"{FIG_DIR}/{mv.slug(provid)}_periodogram.webp"
mv.save_figure(fig, path)
print(f"  democratic periodogram: {path}")
```

---

## 12. Docstrings

NumPy / human style. Full `Parameters` / `Returns` / `Examples` on helpers
and science routines. No double backticks. No `# doctest: +SKIP`.

```python
def cadence_min_period(ts):
    """Shortest resolvable photometric period: 2 x median delta t.

    Parameters
    ----------
    ts : array-like
        Observation times in days from an arbitrary zero point.

    Returns
    -------
    float
        Minimum photometric period in hours. 0.0 if fewer than two times.

    Examples
    --------
    >>> cadence_min_period([0.0, 0.01, 0.02, 0.03])
    0.48
    """
```

The entry point `mvroc_<stage>()` docstring must include:

- Stage / Upstream / Downstream (module docstring or driver docstring)
- Command-line
- Examples of invocation
- Inputs (upstream outputs + `inputs/` when needed)
- Outputs (CSV, figures, log)
- Returns

```python
def mvroc_solutions():
    """Run folded mics solutions from the command line.

    Must be launched from the pipeline/ directory.

    Stage: solutions
    Upstream: mics
    Downstream: taxonomies

    Command-line
    ------------
    Exactly one positional argument:

    * provid - one asteroid name, e.g. "1981 US22" or 1981_US22
    * all - process every asteroid listed in mics.csv

    Examples
    --------
    python solutions.py "1981 US22"
    python solutions.py all

    Inputs
    ------
    outputs/mics/mics.csv
        Retained solution ids and periods (columns solutions, periods_h).
    Photometry via mv.load_moi_photometry()
        Join of mois.parquet + states.parquet + crossmatches.csv.

    Outputs
    -------
    outputs/solutions/solutions.csv
        One row per retained MVROC solution.
    outputs/solutions/solutions_figures/<provid>_S<solution_id>_solution.webp
        One folded figure per retained solution.
    outputs/solutions/solutions.log
        Same text as the terminal.

    Returns
    -------
    None
    """
```

---

## 13. Checklist before merge

- [ ] Lives in `pipeline/<stage>.py`
- [ ] Runs from `pipeline/`
- [ ] Upstream / Downstream declared
- [ ] Reads `outputs/<upstream>/` and/or `inputs/` as documented
- [ ] Does not commit large `inputs/` files (see `.gitignore`)
- [ ] Writes only `outputs/<stage>/`
- [ ] Entry point `mvroc_<stage>()`; stage helpers in the same file
- [ ] CLI: `provid | all`, plus optional `force`
- [ ] CSV append + `mv.already_in_outputs` (or `mv.provids_in_outputs`;
      parquet stages: rewrite as in `states.py` / `mois.py`)
- [ ] Log via `mv.LogOutput`
- [ ] Full Parameters / Returns / Examples docstrings
- [ ] Important steps marked with `# -->`
- [ ] One blank line between routines; no blank after section headers
- [ ] No dead options, no Path resolve
- [ ] Smoke-test OK

---

## Appendix A. Files and columns

Paths relative to `pipeline/`. Schemas match the current driver outputs
(`crossmatches`, `orbits`, `states`) or the simulated / Drive products (the
rest). Color columns use LSST letters `u,g,r,i,z,y` (not `Lu`…).

### A.0 Color-column set (shared)

Used at the end of `foldings.csv` and `solutions.csv`. For every unordered
pair of filters in `(u, g, r, i, z, y)`:

| Column | Meaning |
|--------|---------|
| `<f1>-<f2>` | Mean color in magnitudes (NaN if either band missing) |
| `<f1>-<f2>_err` | Uncertainty on that color |

Pairs in order: `u-g`, `u-r`, `u-i`, `u-z`, `u-y`, `g-r`, `g-i`, `g-z`,
`g-y`, `r-i`, `r-z`, `r-y`, `i-z`, `i-y`, `z-y` (30 columns total).

---

### A.1 `inputs/obs_sbn_X05_full.parquet`

Rubin / Asteroid Institute MPC observations for station X05. Full ADPACS-like
observation schema (~90 columns). Photometric stages care about:

| Column | Meaning |
|--------|---------|
| `id` | Observation id (join key to states) |
| `provid` | Provisional / VRO designation |
| `permid` | Permanent number if numbered |
| `obstime` | Observation epoch |
| `ra`, `dec` | Sky position |
| `mag`, `rmsmag` | Apparent magnitude and error |
| `band` | Filter letter (`u`/`g`/`r`/`i`/`z`/`y` or `Lu`…) |
| `stn` | Observatory code (`X05`) |

Download: **Getting the data** (section 2) — `make get_gdrive_data`
(optional public refresh: `make get_public_data`). Updated by `get_data.py`,
which keeps it an exact copy of the remote export (duplicates included).

---

### A.1b `inputs/obs_sbn_X05_dedup.parquet`

Written by `get_data.py`. Same columns as A.1 plus `dup_hash`, without
duplicated detections: rows with the same `obstime` (rounded to 10 ms),
`ra` and `dec` (rounded to 1e-4 deg, about 0.36 arcsec) and `band` are one
detection submitted twice under two ids. In each group the kept row is the
one with a designation (`permid` or `provid`), then the latest
`created_at`, then the highest `id`.

| Column | Meaning |
|--------|---------|
| A.1 columns | As in `obs_sbn_X05_full.parquet` |
| `dup_hash` | uint64 hash of the rounded `obstime`, `ra`, `dec` and `band` |

---

### A.2 `inputs/mpcorb_extended.dat.gz`

MPCORB extended orbital-element file from the Minor Planet Center (gzip text).
Used by `crossmatches` (designation; other designations from column 217 in
fixed 11-character fields) and `orbits` (epoch, a, e, incl, node, peri, M);
not by photometric stages. Not a CSV;
parse with the MPCORB format. Download: **Getting the data** (section 2) —
`make get_gdrive_data` (optional: `make get_public_data`).

---

### A.2b `inputs/kernels/`

SPICE kernels used by `states` (from Drive via `make get_public_data`, gitignored):
`naif0012.tls` (leap seconds), `gm_de440.tpc` (GM of the Sun),
`de440s.bsp` (Earth position, ecliptic J2000).

---

### A.3 `outputs/crossmatches/crossmatches.csv`

VRO ↔ MPC designation map. One row per matched `provid_vro` (objects without
an MPC designation are not written and are retried on the next run). Search
order: `permid` in MPCORB, `provid` in MPCORB, `provid` among the MPCORB
other designations, MPC Designation Identifier API.

| Column | Meaning |
|--------|---------|
| `provid_vro` | VRO / provisional name used in observations |
| `provid_mpc` | MPC designation string (MPCORB format, e.g. `(1) Ceres`) |
| `permid` | MPC number (integer when numbered) |
| `match_kind` | Kind of MPC designation: `numbered`, `provisional` or `comet` |
| `n_vro_for_mpc` | How many VRO names map to this MPC object |
| `match_by` | Where the match came from: `permid`, `provid`, `other_desig` or `mpc_api` |

Also written under `outputs/crossmatches/`:

- `mpc_query_identifier.json` — cache of the MPC API answers
- `crossmatches.log` — mirrored stdout

---

### A.4 `outputs/orbits/orbits.csv`

MPCORB orbital elements of each cross-matched object. One row per
`provid_vro` (Rubin aliases of the same MPC object repeat its elements).
Objects with no orbit in MPCORB (mostly comets) get a row with empty epoch and
elements.

| Column | Meaning |
|--------|---------|
| `provid_vro` | VRO designation |
| `provid_mpc` | MPC designation |
| `permid` | Permanent number |
| `epoch_tdb` | Element epoch, `YYYY-MM-DD 00:00:00` TDB (MPCORB epochs are 0h TT; TT - TDB < 2 ms) |
| `a` | Semi-major axis (au) |
| `e` | Eccentricity |
| `q` | Perihelion distance a (1 - e) (au) |
| `incl` | Inclination (deg) |
| `node` | Longitude of ascending node (deg) |
| `peri` | Argument of perihelion (deg) |
| `M` | Mean anomaly at the epoch (deg) |
| `norb` | Mean motion (rad/d), `sqrt(mu / a^3)` with the MPC `mu = k^2` and `k = 0.01720209895` |
| `Porb` | Orbital period (d), `2 pi / norb` |

Also written: `outputs/orbits/orbits.log` — mirrored stdout.

---

### A.4b `outputs/classification/classification.csv`

Orbital class of every cross-matched object. One row per `provid_vro` of
`orbits.csv`. The class comes from the osculating `a`, `e` and `q` in
`orbits.csv`. Rows with missing elements are kept as `NO_DATA`. Aliases of
one MPC object keep one row each; the catalogue histogram counts physical
objects once and leaves `NO_DATA` out of the figure.

| Column | Meaning |
|--------|---------|
| `provid_vro` | VRO designation, join key to `orbits.csv` |
| `orbit_class` | `IEO`, `ATE`, `APO`, `AMO`, `MCA`, `IMB`, `MBA`, `OMB`, `TJN`, `CEN`, `TNO`, `AST`, `PAA`, `HYA`, `NO_DATA` or `REVIEW` |

Also written under `outputs/classification/`:

- `classification_figures/orbital_distribution.webp` — unique-object histogram, written by `all`, without `NO_DATA`
- `classification.log` — mirrored stdout; the `all` summary prints the `NO_DATA` count

`states.py` runs after this stage and reads `orbits.csv`.

---

### A.5 `outputs/states/states.parquet`

Per-observation geometric state and absolute magnitude. One row per
observation id whose `provid` is in `orbits.csv` (objects without elements get
empty geometry and H). Elements -> heliocentric state at the epoch
(`spiceypy.conics`) -> two-body propagation to the observation time
(`spiceypy.prop2b`) -> light-time corrected geometry, Earth from `de440s`.

| Column | Meaning |
|--------|---------|
| `id` | Observation id (join to mois / obs) |
| `provid_vro` | VRO designation |
| `provid_mpc` | MPC designation |
| `permid` | Permanent number (nullable) |
| `obstime` | Observation epoch (UTC) |
| `obs_et` | Observation time as ephemeris time (TDB s past J2000) |
| `deltat` | Days from the element epoch to the observation (TDB) |
| `r` | Heliocentric distance (au), light-time corrected |
| `delta` | Geocentric distance (au), light-time corrected |
| `alpha` | Phase angle (deg) |
| `mag` | Apparent magnitude (Rubin, any band) |
| `H` | Absolute magnitude, HG system with G = 0.15 and V = `mag` |
| `flag_updated` | `1` if computed in the run that last wrote the file, `0` if kept (orbit unchanged) |
| `orbit_hash` | Hash of `provid_mpc`, `permid`, the epoch and the MPCORB elements (a, e, incl, node, peri, M) |

`load_moi_photometry` takes `id`, `H`, `provid_mpc` from this file.

Also written: `outputs/states/states.log` — mirrored stdout.

---

### A.6 `outputs/mois/mois.parquet`

MOI-filtered observation subset written by `mois.py`. Same column layout as
`obs_sbn_X05_full.parquet` (~90 ADPACS columns). For now an object is kept
when it has Nobs >= 100 in the original list, is present in
`states.parquet`, and is not a comet. Key columns for later stages:

| Column | Meaning |
|--------|---------|
| `id` | Observation id |
| `provid` | Designation used as asteroid key downstream |
| `permid` | Permanent number (nullable) |
| `obstime` | Observation epoch |
| `ra`, `dec` | Sky position |
| `mag`, `rmsmag` | Apparent magnitude and error |
| `band` | Filter |

`load_moi_photometry` reads the key set above, then joins states + crossmatches.

---

### A.6b `outputs/legacy/legacy.csv`

Literature properties of the MOI, written by `legacy.py`. **One row per
object, source and property.** A property with no value is left out.

| Column | Meaning |
|--------|---------|
| `source` | `sbdb` or `g2026` |
| `provid` | MOI designation |
| `fullname` | Name written by the literature source |
| `parameter` | SBDB physical field, or `period_lsm_hr`, `period_fourier_hr`, `axial_elongation` |
| `value` | Literature value |
| `sigma` | Uncertainty when the source gives one |
| `reference` | `JPL SBDB` or `Greenstreet et al. 2026` |
| `note` | Empty in the current table |

Also written: `outputs/legacy/legacy.log` — mirrored stdout.

---

### A.7 `outputs/periodograms/periodograms.csv`

Democratic period search. **One row per asteroid.**

| Column | Meaning |
|--------|---------|
| `provid` | Asteroid name |
| `epoch_utc_ini` | First observation UTC |
| `epoch_utc_end` | Last observation UTC |
| `obs_duration` | Span in days |
| `n_obs` | Total points used |
| `n_obs_u` … `n_obs_y` | Counts per LSST band |
| `p_rot_dem_h` | Winning democratic rotation period (h) |
| `votes_dem` | Votes for the winner |
| `n_series_dem` | Number of series that cast votes |
| `bands_dem` | Band / combo labels that voted (`Lr+Lg+…`) |
| `periods_dem_h` | Vote tokens `label=period_h` joined by commas (input to foldings) |

Also written under `outputs/periodograms/`:

- `periodograms_figures/<provid>_periodogram.webp` — periodogram figure
- `periodograms.log` — mirrored stdout

---

### A.8 `outputs/foldings/foldings.csv`

Multiband two-peak folding of democratic candidates. **One row per plotted
solution** (selected and other two-peak panels).

| Column | Meaning |
|--------|---------|
| `provid` | Asteroid name |
| `selected` | `1` if chosen as best folding, else `0` |
| `p_rot_fold_h` | Folded rotation period (h) |
| `chi2_nu` | Reduced chi-square of the harmonic fit |
| `n_peaks` | Number of peaks in the folded curve |
| `power` | Lomb–Scargle / fit power |
| `amp_ratio` | Amplitude ratio diagnostic |
| `amp_data` | Peak-to-peak amplitude of the data |
| `span_alias` | `1` if period is a campaign-span alias, else `0` |
| + A.0 | Color columns |

Also written under `outputs/foldings/`:

- `foldings_figures/<provid>_folding.webp` — folding figure
- `foldings_data/<provid>_P<panel>_folding.csv` — phase, color-corrected H, H error and filter of one plotted solution. Panel 1 is the first `foldings.csv` row of that asteroid. `python foldings.py all data` writes these files from the periods already stored in `foldings.csv`, without rewriting the classification.
- `foldings.log` — mirrored stdout

---

### A.9 Photometry frame (`mv.load_moi_photometry()`)

In-memory only (not written as a stage file). Built from A.6 + A.5 + A.3.

| Column | Meaning |
|--------|---------|
| `id` | Observation id |
| `obstime` | datetime |
| `permid` | Permanent number (nullable) |
| `provid` | Canonical designation after dual-provid merge |
| `ra`, `dec` | Sky position (deg) |
| `band` | Normalized `Lu`/`Lg`/`Lr`/`Li`/`Lz`/`Ly` |
| `mag` | Apparent magnitude |
| `rmsmag` | Magnitude error (floored at `MIN_MAG_ERROR`) |
| `H` | Absolute magnitude from states |
| `provid_mpc` | MPC designation from states |
| `mpc_designation` | Cleaned MPC string (nullable) |
| `night` | `obstime` floored to calendar day |

---

### A.10 `outputs/mics/mics.csv`

Visually retained folding solutions. **One row per asteroid.**

| Column | Meaning |
|--------|---------|
| `provid` | Asteroid name |
| `n_obs` | Observation count at selection time |
| `n_solutions` | How many solutions were kept |
| `solutions` | Slash-separated solution ids, e.g. `1` or `1/2` |
| `periods_h` | Slash-separated periods (h), same order as `solutions` |
| `p_rot_dem_h` | Democratic period from periodograms (context) |
| `selection` | How it was chosen (e.g. `visual_folding`) |

---

### A.11 `outputs/solutions/solutions.csv`

Final folded solutions for retained mics periods. **One row per solution.**

| Column | Meaning |
|--------|---------|
| `provid` | Asteroid name |
| `solution_id` | Id from `mics.solutions` |
| `p_rot_h` | Rotation period (h) |
| `baseline_d` | Time span of the observations that enter the fold (d) |
| `baseline_porb` | That span in units of the orbital period |
| `chi2_nu` | Reduced chi-square |
| `n_peaks` | Peaks in the folded curve |
| `power` | Fit / periodogram power |
| `amp` | Model amplitude |
| `amp_ratio` | Amplitude ratio diagnostic |
| `amp_data` | Peak-to-peak data amplitude |
| `scatter` | Residual scatter |
| `span_alias` | Campaign-span alias flag |
| `alias_label` | Alias label if applicable (nullable) |
| `filters` | Comma-separated filters used, e.g. `g,r,i` |
| `n_filters` | Number of filters |
| `ref_filter` | Reference filter for colors (usually `r`) |
| `n_obs_u` … `n_obs_y` | Counts per band in the solution |
| + A.0 | Color columns |

Also written under `outputs/solutions/`:

- `solutions_figures/<provid>_S<solution_id>_solution.webp` — one folded figure per solution
- `solutions_data/<provid>_S<n>_folding.csv` — copy of the folding-data file of each retained panel. The first retained panel is S1, even when that panel is not P1. The columns are the same as `foldings_data`: phase, H, H_err and filt.
- `solutions.log` — mirrored stdout

---

### A.12 `outputs/taxonomies/taxonomies.csv`

Taxonomic class of every solution. **One row per solution** of
`solutions.csv`. Method of `code/taxonomies_classification.ipynb`:
reflectances normalised to g with the LSST AB solar magnitudes, gri slope from
a weighted straight-line fit anchored at `R_g = 1` (with the covariance of
`R_r`, `R_i`), `(i-z)' = (i-z)_ast - (i-z)_sun` (`(i-z)_sun = 0.02` mag), and
class from the boxes of Carruba et al. (2026) resolved with a decision tree
(C -> B -> X, D -> X -> L, S -> Q -> A) and Monte Carlo probabilities.
Solutions without `g-r`, `r-i` or `i-z` get `taxonomy_lsst = no data` and NaN
values.

| Column | Meaning |
|--------|---------|
| `provid` | Asteroid name |
| `solution_id` | Id from `solutions.solution_id` |
| `R_g`, `R_g_err` | Reflectance in g (1, error 0) |
| `R_r`, `R_r_err` | Reflectance in r normalised to g, and its error |
| `R_i`, `R_i_err` | Reflectance in i normalised to g, and its error |
| `R_ri_cov` | Covariance of `R_r` and `R_i` (shared g) |
| `slope_lsst`, `slope_lsst_err` | gri slope (%/100nm) and its error |
| `intercept`, `intercept_err` | Intercept `a` of `R(lambda) = a + b lambda` |
| `cov_ab` | Covariance of `a` and `b` (`b` in %/100nm) |
| `chi2`, `ndof`, `p_value` | Fit chi-square, degrees of freedom (1), P(chi2 >= chi2) |
| `i_z_ast` | i-z of the asteroid (LSST) |
| `i_z`, `i_z_err` | `(i-z)'` = `i_z_ast` - solar i-z, and its error |
| `g_i_err` | Error of g-i: `solutions.g-i_err` when present, otherwise derived from the g-r and r-i errors |
| `taxonomy_lsst` | Class letter, `indeterminate`, `unclassified` or `no data` |
| `p_class_lsst` | Probability of the assigned outcome |
| `candidates_lsst` | Classes with P >= 0.05, e.g. `L 0.55 / S 0.40` |
| `P_A` … `P_X` | Probability of each class (`A,B,C,D,L,Q,S,V,X`) |

Also written under `outputs/taxonomies/`:

- `taxonomies_figures/<provid>_taxonomy.webp` — taxonomy plane + reflectance fit per solution
- `taxonomies.log` — mirrored stdout

---

### A.13 `outputs/shapefits/shapefits.csv`

Contact-binary and ellipsoid fits of every retained solution. **One row per
solution** of `solutions.csv`. The folded magnitudes are color-corrected onto
the reference filter of the solution. `chi_r_sph` and `chi_r_ell` are the
reduced chi-square of the two models. `absr_deltam_sph` and `absr_deltam_ell`
are the mean absolute residual divided by the peak-to-peak amplitude of
that model.

| Column | Meaning |
|--------|---------|
| `provid` | Asteroid name |
| `solution_id` | Id from `solutions.solution_id` |
| `p_rot_h` | Rotation period of the solution (h) |
| `chi_r_sph` | Reduced chi-square of the touching-spheres fit |
| `absr_deltam_sph` | Mean absolute residual divided by `amp_sph` |
| `q_sph`, `q_sph_err` | Canonical radius ratio, at most 1, and its error |
| `phi_sph_deg`, `phi_sph_err_deg` | Aspect angle of the contact binary (deg) |
| `amp_sph` | Peak-to-peak amplitude of the contact-binary model |
| `m_mid_sph` | Midpoint magnitude of the contact-binary model |
| `m_sep` | Magnitude when the two spheres are fully separated |
| `p_rot_sph_h` | Rotation period fitted by the contact-binary model (h) |
| `chi_r_ell` | Reduced chi-square of the ellipsoid fit |
| `absr_deltam_ell` | Mean absolute residual divided by `amp_ell` |
| `a_over_b`, `a_over_b_err` | Ellipsoid axis ratio `a/b` and its error |
| `amp_ell` | Peak-to-peak amplitude of the ellipsoid model |
| `m_mid_ell` | Midpoint magnitude of the ellipsoid model |
| `m_ab` | Magnitude of the ellipsoid a-b face |
| `p_rot_ell_h` | Rotation period fitted by the ellipsoid model (h) |

Also written under `outputs/shapefits/`:

- `shapefits_figures/<provid>_S<solution_id>_shapefits.webp` — folded curve, both models, residuals and drawings
- `shapefits.log` — mirrored stdout

---

### A.14 `outputs/sizes/sizes.csv`

Size estimate of every MIC asteroid, written by `sizes.py` after
`shapefits.py`. **One row per asteroid.** The procedure follows
Vavilov et al. (2026). `H_V` is the weighted mean of the band absolute
magnitudes converted to V. The albedo comes from the colour class, or
from `classy` when the asteroid has no taxonomic class, using
`inputs/taxclass-albedos.csv`. When no albedo can be estimated, `p_V`
lies between the extreme percentiles of that table.

| Column | Meaning |
|--------|---------|
| `provid` | Asteroid name |
| `H_V`, `H_V_err` | Absolute magnitude in V and its error |
| `n_H`, `bands_HV` | Measurements and bands used for `H_V` |
| `taxonomy_size` | Class used for the albedo, from the colours or from `classy` |
| `p_taxonomy` | Probability of that class |
| `taxonomy_source` | `colors`, `classy` or `none` |
| `albedo_source` | `colors`, `classy` or `range` |
| `classes_albedo` | Classes combined by the 90 percent rule |
| `p_V`, `p_V_min`, `p_V_max` | Geometric albedo and its bounds |
| `D_km`, `D_km_min`, `D_km_max` | Diameter in km and its range |

Also written under `outputs/sizes/`:

- `sizes.log` — mirrored stdout

---

### A.15 `outputs/mvroc/mvroc.csv`

Catalogue join written by `mvroc.py`. **One row per solution** of
`solutions.csv`. Object fields are repeated on every solution of the same
asteroid. `mvroc.csv` is rewritten on every run.

| Column | Meaning |
|--------|---------|
| `provid`, `solution_id` | Asteroid name and solution id |
| `provid_mpc`, `mpc_designation`, `permid` | MPC designation and permanent number |
| `provid_vro`, `provids_vro` | Rubin designation of the solution and every alias of the MPC object |
| `match_kind`, `match_by`, `n_vro_for_mpc` | Cross-match fields |
| `n_obs`, `epoch_utc_ini`, `epoch_utc_end`, `obs_duration` | MOI observations: count, first and last UTC epoch, span in days |
| `n_u` … `n_y` | MOI counts per band |
| `H_u` … `H_y` | Mean absolute magnitude per band |
| `epoch_tdb`, `a`, `e`, `q`, `Q`, `incl`, `node`, `peri`, `M`, `norb`, `Porb` | Orbit used |
| `orbit_class` | Orbital class from `classification.csv` |
| `n_solutions`, `selection` | MIC selection |
| `p_rot_dem_h`, `votes_dem`, `n_series_dem`, `bands_dem` | Democratic period search |
| solution columns | Every `solutions.csv` column except `provid` and `solution_id`, including fold metrics, solution band counts and colors |
| `Q_quality`, `band` | Quality score and use band from `remics.csv`. Catalogue `Q` remains the aphelion |
| taxonomy columns | Every `taxonomies.csv` column except `provid` and `solution_id` |
| shape-fit columns | Every `shapefits.csv` column except `provid`, `solution_id` and `p_rot_h` |
| size columns | Every `sizes.csv` column except `provid` |
| `sbdb_H`, `sbdb_G`, `sbdb_diameter`, `sbdb_extent`, `sbdb_GM`, `sbdb_density`, `sbdb_rot_per`, `sbdb_pole`, `sbdb_albedo`, `sbdb_BV`, `sbdb_UB`, `sbdb_IR`, `sbdb_spec_T`, `sbdb_spec_B` | SBDB physical properties of the asteroid |
| `g2026_period_lsm_hr`, `g2026_period_fourier_hr`, `g2026_axial_elongation` | Greenstreet et al. (2026) period and axial elongation |

Also written under `outputs/mvroc/`:

- `mvroc.log` — mirrored stdout

---

### A.16 Public products (`../products/`)

Written by `products.py all`, the last stage. Paths are relative to the
repository root.

| Path | Meaning |
|------|---------|
| `products/gallery/orbital_distribution.png` | Orbital classes of all objects, the MOI and the MIC |
| `products/gallery/mvroc_vs_literature_periods.png` | Catalogue periods against Greenstreet et al., Vavilov et al. and SBDB |
| `products/gallery/mic_taxonomies.png` | Taxonomy plane of the MIC asteroids with one letter class |
| `products/gallery/period_vs_diameter.png` | Rotation period against estimated diameter, with the cohesion curves of Vavilov et al. (2026) |
| `products/reports/tab_pipeline.tex` | LaTeX macros of the reduction counts |
| `products/reports/pipeline.md` | Markdown version of `tab_pipeline.tex` |
| `products/reports/tab_fastrotators.tex` | Body of the fast-rotator table, from `\begin{tabular*}` to `\end{tabular*}` |
| `products/reports/fastrotators.md` | Markdown version of `tab_fastrotators.tex` |
| `products/figures/folding_figures/` | Folding figures and gallapp class files for public classification |
| `products/figures/solution_figures/` | Solution figures and gallapp class files for public classification |
| `products/releases/mvroc_YYYYMMDD.csv` | Catalogue release named with the products date |
| `products/mvroc_latest.csv` | Symbolic link to the latest dated release |
| `products/RELEASE.md` | Yields of the latest release, rewritten by `products.py` |
| `products/mvroc_quickstart.ipynb` | Notebook that reads `mvroc_latest.csv` |
| `products/README.md` | Static contents of `products/` and the catalogue columns |

Also written under `pipeline/outputs/products/`:

- `products.log` — mirrored stdout

---

### A.17 `outputs/dynamics/dynamics_mois.csv` and `dynamics_mics.csv`

Written by `dynamics.py`. **One row per asteroid** of the chosen sample:
`mois.parquet` for `dynamics_mois.csv`, `mics.csv` for `dynamics_mics.csv`.
An asteroid without orbital elements in `orbits.csv` has no row.

| Column | Meaning |
|--------|---------|
| `provid` | Asteroid name, as in the sample table |
| `a` | Semimajor axis of `orbits.csv` (au), used to choose the window |
| `resonance` | Resonance window key; empty outside every window |
| `state` | `librating`, `circulating` or `no_window` |
| `max_gap_deg` | Widest arc never visited by the critical argument (deg) |
| `flag_resonant` | 1 when `state` is `librating`, 0 otherwise |
| `t_max_yr` | Integration time (yr); empty for `no_window` |
| `epoch_tdb` | Epoch of the elements and start of the integration |

Also written under `outputs/dynamics/`:

- `libration_states_mois/<resonance>.csv` or `libration_states_mics/<resonance>.csv` — `provid` and `state` of each window
- `dynamics_figures/<provid>_dynamics.webp` — critical argument against time
- `dynamics.log` — mirrored stdout

---

### A.14 `outputs/get_data/rubin_partitions.json`

Manifest written by `get_data.py` after every merge: the metadata of the
partitions now contained in `inputs/obs_sbn_X05_full.parquet`. The next run
compares it with the remote metadata. It is ignored (first-run rule) when
`merged_rows` differs from the rows of the local copy.

| Key | Meaning |
|-----|---------|
| `synced_at` | Time of the merge (UTC) |
| `index_last_updated` | `last_updated` of the `index.json` used |
| `merged_file`, `merged_rows` | Local copy and its number of rows |
| `partitions` | One entry per day `YYYY-MM-DD` |
| `partitions.<day>.num_observations` | Rows of the partition (`index.json`) |
| `partitions.<day>.earliest_obstime`, `latest_obstime` | Observation time range |
| `partitions.<day>.generation` | Id of the `parquet_generations/<id>/` folder |
| `partitions.<day>.files` | `uri`, `size`, `md5` (base64) and `updated` (time written) of each parquet file |

Also written under `outputs/get_data/`:

- `mpcorb_source.json` — URL, size, ETag and Last-Modified of the downloaded MPCORB
- `remote_record.json` — remote metadata seen by the last run, with or without
  download; every run prints what changed since then
- `get_data.log` — mirrored stdout

-----
[MVROC Team](https://github.com/seap-udea/MVROC) (2026-present)
