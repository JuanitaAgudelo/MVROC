# MVROC pipeline

This directory holds the stage drivers, the raw inputs and the stage outputs.
Initialize a fresh clone and run the drivers in order. All commands below use
**cwd = `pipeline/`**.

For driver style, paths, and column schemas see [`PATTERN.md`](PATTERN.md).

---

## Clone and enter the pipeline

```bash
git clone git@github.com:seap-udea/MVROC.git
cd MVROC/pipeline
```

Use a Python 3 environment of your choice (venv, conda, …).

---

## Install dependencies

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
| `make get_outputs` | `python .bin/get_pipeline_outputs.py` |
| `make backup` | `python .bin/backup_pipeline_outputs.py` |

---

## Download data

Large files are gitignored. On a fresh clone, pull the pipeline data set from
Drive:

```bash
make get_gdrive_data
make get_outputs
```

`make get_gdrive_data` fills `inputs/` (obs, MPCORB and the Greenstreet
table) from
[mvroc-pipeline-data](https://drive.google.com/drive/folders/1gddbkDYiGWRI4pVhKPfR5AGp5dNpTrBW?usp=drive_link).
The folder must be shared (*Anyone with the link / Viewer*). Existing local
files are **skipped**.

### Get the pipeline outputs

A local copy of this repository does not include `outputs/`. Those files
stay outside git. To restore them from the published archive:

```bash
cd pipeline
make install
make get_outputs
```

`make get_outputs` downloads `mvroc_pipeline_outputs.tar.gz` from the same
Drive folder and unpacks it into `pipeline/outputs/`. After that, the stage
tables, logs and figures of the last backup are in the local copy. The
command skips the download when `mvroc_pipeline_outputs.tar.gz` is already
present, and still unpacks that archive.

Without `make`:

```bash
python .bin/get_pipeline_outputs.py
```

`make get_outputs` does not run on the master copy of the repository. That
copy contains `pipeline/.lock_master`, which is not published on GitHub.
On the master copy the outputs are produced by the drivers and saved with
`make backup`. That command packs `outputs/`, copies the archive to
Google Drive, and then deletes the local `mvroc_pipeline_outputs.tar.gz`.

Check:

```bash
ls -lh inputs/
ls -lh outputs/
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

## Stage order

The pipeline is sequential. Each driver reads earlier outputs only.

```text
inputs
  → crossmatches → orbits → classification → states → mois
  → legacy
  → periodograms → foldings → mics → solutions → remics
  → taxonomies → shapefits → sizes → dynamics → mvroc → products
```

| Order | Stage | Driver today | Number objects | CPU time | Files | Notes |
|------:|-------|--------------|---------------:|----------|-------|-------|
| 1 | `crossmatches` | `crossmatches.py` | 300,992 | 10.9 min (2 ms/object) | 3 files, 15.4 MB, 5,262 kB/file | needs obs + MPCORB (+ MPC API) |
| 2 | `orbits` | `orbits.py` | 300,992 | 0.3 min (0.06 ms/object) | 2 files, 35.8 MB, 18,311 kB/file | needs `crossmatches.csv` + MPCORB |
| 3 | `classification` | `classification.py` | 300,992 | 0.2 min (0.04 ms/object) | 3 files, 4.2 MB, 1,432 kB/file | needs `orbits.csv`; writes `orbit_class` and `classification_figures/orbital_distribution.webp` |
| 4 | `states` | `states.py` | 300,992 | 1.5 min (0.3 ms/object) | 2 files, 358.6 MB, 183,602 kB/file | runs after classification; needs `orbits.csv`, obs and `inputs/kernels/` |
| 5 | `mois` | `mois.py` | 9,476 | 1.0 min (6 ms/object) | 2 files, 221.7 MB, 113,495 kB/file | Nobs >= 100, in `states.parquet`, and not a comet; needs obs, states and `crossmatches.csv` |
| 6 | `legacy` | `legacy.py` | 9,476 | 5.1 min | 2 files, 596 kB, 298 kB/file | after `mois`; SBDB physical properties and Greenstreet et al. (2026) periods of the MOI; needs `mois.parquet`, `crossmatches.csv` and `inputs/greenstreet_et_al-2026.csv` |
| 7 | `periodograms` | `periodograms.py` | 8,000 | ~72 h (33,000 ms/object) | 9,456 files, 504.1 MB, 54.6 kB/file | needs photometry (mois+states+crossmatches) |
| 8 | `foldings` | `foldings.py` | 7,737 | 71.4 min (554 ms/object) | 33,484 files, 1.09 GB, 34.2 kB/file | needs `periodograms.csv` |
| 9 | `mics` | `mics_OI.py` | 816 | < 0.1 min (< 10 ms/object) | 2 files, 49.7 kB, 24.8 kB/file | human select-1..5 in `foldings_figures/.gallapp_multi` → `mics.csv`. j or g alone stay out; j or g plus a selected panel still enter |
| 10 | `solutions` | `solutions.py` | 739 | 4.5 min (365 ms/object) | 1,155 files, 77.4 MB, 68.6 kB/file | needs `mics.csv` |
| 11 | `remics` | `remics_OI.py` | 1,605 | < 0.1 min | 3 files | after the manual classification of the solution figures; removes solutions marked `e`, rewrites `mics.csv`, writes `remics.csv` with the classes, `Q` and the use band |
| 12 | `taxonomies` | `taxonomies.py` | 739 | 1.6 min (130 ms/object) | 195 files, 14.3 MB, 74.8 kB/file | needs `solutions.csv` (colors g-r, r-i, i-z) |
| 13 | `shapefits` | `shapefits.py` | 739 | 20.5 min (1,664 ms/object) | 1,150 files, 105.6 MB, 94.0 kB/file | after `taxonomies`; contact-binary and ellipsoid fits of each retained solution; needs `solutions.csv` and photometry |
| 14 | `sizes` | `sizes.py` | 1,036 | 2.0 min (116 ms/object) | 2 files, 450 kB, 225 kB/file | after `shapefits`; H_V, albedo and diameter of each MIC asteroid, following Vavilov et al. (2026); needs `shapefits.csv`, `taxonomies.csv`, photometry and `inputs/taxclass-albedos.csv` |
| 15 | `dynamics` | `dynamics.py` | 861 | 0.8 min (1.3 s/integrated object) | 58 files, 2.6 MB, 46.6 kB/file | after `mics`; resonance state and `flag_resonant` of each MIC asteroid (38 integrated, 7 librating); needs `mics.csv`, `orbits.csv` and a connection to JPL Horizons for the planets |
| 16 | `mvroc` | `mvroc.py` | 739 | 0.8 min (65 ms/object) | 4 files, 1.6 MB, 398 kB/file | joins each solution into `outputs/mvroc/mvroc.csv` |
| 17 | `products` | `products.py` | 739 | 0.1 min | 9,381 files, 926.6 MB, 101 kB/file | last stage; writes `../products/gallery/orbital_distribution.png`, the reports in `../products/reports/`, copies the folding and solution figures, releases `../products/releases/mvroc_YYYYMMDD.csv` and writes `../products/RELEASE.md` |

Number of objects and CPU time are for the data available in November 2026.
The times come from the stage logs in `outputs/`. Classification was timed
on 23 December 2026 with the same 300,992-object `orbits.csv`. The `mvroc`
catalogue was timed the same day. Shapefits was timed on
24 December 2026 with 4 workers; 20.5 min is the wall time of that run.
Sizes was timed on 26 December 2026 on 1,036 MIC asteroids; 2.0 min is the
wall time of that run.
The resonance search of `dynamics` was timed on 28 December 2026 on 861 MIC
asteroids, 38 of them inside a resonance window. Two full runs took 0.7 and
0.8 min of wall time, including the JPL Horizons queries for the planets, so
the time also depends on the network. The other 823 asteroids are not
integrated. The cost grows with the integration time of each window: none of
these asteroids falls in a Neptune window, which integrates 50,000 to 150,000
years, so those have not been timed.
Foldings is 59.3 min for the figures and `foldings.csv`, plus 12.1 min for
the panel-data run of 26 December 2026. Periodograms come from
`code/figures/figures_mvroc_moi/processing.log`: the 18 November 2026 run used
2 workers, and 33,000 ms/object is the CPU time of one asteroid. The pipeline
driver runs one asteroid at a time, so the stage estimate is that CPU time
times 8,000 objects. The logs print the stage time to 0.1 min; `mics` finished
below that resolution. The per-object value is the stage time divided by the
number of objects in the table. The files column was measured on
26 December 2026. It gives the number of files, the total size on disk and
the mean size per file, with 1 kB = 1024 bytes. Each stage counts the files
under `outputs/<stage>/`. Products also counts `../products/`. The folding
count leaves out `gallapp-sidecars-521.zip` and the backup of `.gallapp_multi`.

`mics_OI.py` reads the gallapp classification and writes `outputs/mics/mics.csv`. An object marked only `j` or only `g` is not a MIC. An object that also has a selected panel enters even when `j` or `g` is present.

`solutions.py` writes one folding figure per solution in `outputs/solutions/solutions_figures/`. The class scheme for those curves is in `tmp/classes.md`: `excluded` (e), `uncertain` (u), `clustered` (r), `clean-fold` (c), `noisy` (n), `scattered` (s), `undersampled` (d), `phase-incomplete` (p), `contaminated` (x), `anomalous` (a) and `non-harmonic` (h). The marks `jpl-sbdb` (j) and `green` (g) record a published period. The gallapp file `outputs/solutions/solutions_figures/.gallapp_classes` holds that class list. `make cleanstep STEP=solutions` keeps that class list.

`remics_OI.py` runs after the solution figures have been classified by eye. It reads `outputs/solutions/solutions_figures/.gallapp_multi`. A solution marked `e` is removed from `outputs/solutions/solutions.csv`, and its solution figure is deleted. If every solution of an asteroid is excluded, the asteroid is removed from `outputs/mics/mics.csv`. If only some solutions are excluded, the asteroid stays in `mics.csv` and those solution ids are removed from its row. The excluded lines are then deleted from `.gallapp_multi`, so a later run does not treat a remaining curve as excluded. `outputs/remics/remics.csv` stores the solutions that remain, with the class letters, for example `s, d, p, a`, the quality score `Q` and the use band. A solution marked `e` is left out of `remics.csv`. The rules for `Q` are in `tmp/classes.md`. Run `python remics_OI.py all`. After that run, `taxonomies`, `shapefits`, `sizes`, `mvroc` and `products` have to be run again so their tables match the solutions that remain. The run of 27 December 2026 read 1,605 solutions, excluded 355, removed 175 asteroids, and kept 1,250 solutions of 861 asteroids. One solution, 2025 MU9 S2, had no classification and was kept.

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

## Run the available drivers

One positional argument: a provid or `all`. Add `force` to recompute objects
that are already in the stage output.

Build the early stages for the whole catalogue (in this order):

```bash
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
python foldings.py all data quiet
python mics_OI.py all
python solutions.py all
python remics_OI.py all
python taxonomies.py all
python shapefits.py all quiet nproc=4
python sizes.py all
python dynamics.py all
python mvroc.py all
python products.py all
```

`nproc=4` runs four asteroids at a time. Each worker loads its own copy of
the MOI photometry. The parent process writes `periodograms.csv` or
`shapefits.csv`.

Each run **appends** to `outputs/<stage>/<stage>.csv` and writes a log plus
optional WebP figures. Re-running the same provid **skips** if that provid is
already in the CSV. `force` recomputes that provid and replaces its rows and
figures:

```bash
python orbits.py all force
python periodograms.py "1981 US22" force
```

Typical products after the smoke-test:

```text
outputs/periodograms/periodograms.csv
outputs/periodograms/periodograms_figures/1981_US22_periodogram.webp
outputs/foldings/foldings.csv
outputs/foldings/foldings_figures/1981_US22_folding.webp
outputs/foldings/foldings_data/1981_US22_P1_folding.csv
outputs/solutions/solutions.csv
outputs/solutions/solutions_figures/1981_US22_S1_solution.webp
outputs/solutions/solutions_data/1981_US22_S1_folding.csv
outputs/taxonomies/taxonomies.csv
outputs/taxonomies/taxonomies_figures/1972_TC2_taxonomy.webp
outputs/shapefits/shapefits.csv
outputs/shapefits/shapefits_figures/1981_US22_S1_shapefits.webp
outputs/sizes/sizes.csv
```

`solutions.py` reads retained periods from `outputs/mics/mics.csv` (not from
foldings directly).

`taxonomies.py` reads the colors of `outputs/solutions/solutions.csv`.

`shapefits.py` runs after `taxonomies.py`. It fits each retained solution to a
contact-binary model and to an equator-on ellipsoid, and writes
`outputs/shapefits/shapefits.csv` plus one figure per solution.
Points farther than twice the light-curve amplitude from the two-peak curve
are left out of the fit and of the reduced chi-square.
`python shapefits.py all nproc=4` fits four asteroids at a time.
`python shapefits.py "1997 NN1" force` repeats that asteroid even if it is
already in `shapefits.csv`, and replaces its rows and figures.
Until `solutions.py` has run over the whole catalogue, complete that file with
simulated rows: `python ../code/pipeline-dev/simulate_solutions.py`.

`sizes.py` runs after `shapefits.py`. It estimates the diameter of each MIC
asteroid with the procedure of Vavilov et al. (2026). The absolute magnitude
`H_V` is the weighted mean of the band absolute magnitudes of that asteroid,
converted to V with the solar colours. The geometric albedo comes from the
colour class when the asteroid has one, using `inputs/taxclass-albedos.csv`
and the 90 percent rule of Vavilov et al. (2026). An asteroid without a
taxonomic class is classified with `classy` in the Mahlke taxonomy, and the
albedo is taken from that class. When no albedo can be estimated, the albedo
is placed between the smallest 16th percentile and the largest 84th
percentile of the class table, and the diameter is computed across that
interval. The diameter is `D = 1329 km * 10**(-H_V/5) / sqrt(p_V)`. The
smaller end of the range uses the upper albedo and `H_V` plus its error.
The larger end uses the lower albedo and `H_V` minus its error.
`sizes.py` writes `outputs/sizes/sizes.csv`, one row per MIC asteroid.
`python sizes.py all quiet` prints only the asteroid name and the elapsed
line. `python sizes.py "1981 US22" force` repeats that asteroid and replaces
its row. The albedo table is built by `python3 .bin/taxclass_albedos.py`
from `inputs/ssoBFT-latest_Asteroid.parquet`.

`dynamics.py` runs before `mvroc.py`. It reads the objects of
`outputs/mics/mics.csv` and their elements in `outputs/orbits/orbits.csv`, and
integrates the asteroids whose semimajor axis falls inside one of the
mean-motion resonance windows of the driver. The asteroids start from those MPC
elements. The planets start from JPL Horizons at the epoch of the elements, and
REBOUND (IAS15) integrates the system with the asteroids as test particles. An
asteroid is `librating`, with `flag_resonant = 1`, when its critical argument
leaves an arc wider than 10 degrees unvisited. `python dynamics.py all` writes
`outputs/dynamics/dynamics.csv`, `libration_states/` and one figure of the
critical argument per integrated asteroid. `mvroc.py` does not read these
results yet.

`mvroc.py` writes `outputs/mvroc/mvroc.csv`, one row per
solution. The row repeats the object identifiers, the observation summary
(`n_obs`, first and last epoch, band counts and mean `H`), the orbit, the
orbital class, the MIC and periodogram context, every column of
`solutions.csv`, the quality score and the use band of `remics.csv`,
every column of `taxonomies.csv`, every shape-fit column of
`shapefits.csv`, every size column of `sizes.csv`, and the literature
columns `sbdb_*` and `g2026_*` from
`outputs/legacy/legacy.csv`. The orbit column `Q` is the aphelion, so the
remics quality score is stored as `Q_quality` and the use band as `band`. `mvroc.csv` is rewritten
on every run. The catalogue stage writes only that table and `mvroc.log`.
The shared pipeline helpers live in `mvroc_common.py`.

`products.py` is the last stage. Run `python products.py all` after `mvroc.py all`.
It writes `../products/gallery/orbital_distribution.png`, the orbital-class
histograms of all objects, the MOI and the MIC, and
`../products/gallery/mvroc_vs_literature_periods.png`, the catalogue
periods against Greenstreet et al., Vavilov et al. and SBDB. It writes
`../products/gallery/mic_taxonomies.png`, the taxonomy plane of the MIC
asteroids that keep one letter class, without the indeterminate and
unclassified solutions, and
`../products/gallery/period_vs_diameter.png`, the rotation period against
the estimated diameter, with the cohesion curves of Vavilov et al. (2026).
The cohesion curves and the rotator classes use a density of 1.5 g/cm3.
Normal rotators are small squares. Rapid rotators, shorter than 2.2 h and
requiring more than 1 hPa, are pentagons of the same size. Fast rotators are
triangles. Super fast rotators, which require more than 1 kPa and at most
10 kPa, are diamonds, and ultra fast rotators, which require more than 10 kPa,
are stars. Those three classes carry the diameter error, and each solution is
drawn separately. Points are coloured by the taxonomic class stored for the
size estimate. It writes the LaTeX reports
`../products/reports/tab_pipeline.tex` and
`../products/reports/tab_fastrotators.tex`, and the markdown versions
`../products/reports/pipeline.md` and
`../products/reports/fastrotators.md`. It copies the folding figures
to `../products/figures/folding_figures/` and the solution figures to
`../products/figures/solution_figures/`, including the gallapp class files used
for public classification. It copies `outputs/mvroc/mvroc.csv` to
`../products/releases/mvroc_YYYYMMDD.csv`, where the date is the day of the
products run, and points `../products/mvroc_latest.csv` at that
release. It writes `../products/RELEASE.md` with the yields of that
release. `../products/mvroc_quickstart.ipynb` shows how to read
`mvroc_latest.csv`. Column meanings are in `../products/README.md`.

More detail: [`PATTERN.md`](PATTERN.md).

-----
[MVROC Team](https://github.com/seap-udea/MVROC) (2026-present)
