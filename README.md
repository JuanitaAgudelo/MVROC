# Medellin VRO Catalogue

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23486386.svg)](https://doi.org/10.5281/zenodo.23486386)

The Medellín Vera Rubin Observatory Catalogue (MVROC) is a catalogue of photometric and dynamical properties of Solar System small bodies measured in the public Rubin observations reported to the Minor Planet Center. Each row of the catalogue is one retained rotation solution. An asteroid can contribute more than one row when more than one period folds the data well.

The public table is [`products/mvroc_latest.csv`](products/mvroc_latest.csv): 1,148 solutions, 124 columns, 739 asteroids. It joins the designation, the observations, the orbit, the orbital class, the rotation solution, the colors and the photometric taxonomy. Column meanings are in [`products/README.md`](products/README.md). A missing value is NaN.

## Scientific team

The catalogue was built by Team 5 at [Open Tools, Open Sky: Doing LSST Science with Public Rubin Data & LINCC Frameworks](https://plazasmalagon.com/lsst-science-public-rubin-data-products-hackathon-UdeA-2026/), a LATAM Hack Days workshop held in person at the Universidad de Antioquia, Medellín, Colombia, on 13–15 October 2026.

- Jorge Iván Zuluaga Callejas, Universidad de Antioquia, Colombia
- Juanita Andrea Agudelo, Universidad de Antioquia, Colombia
- Nicolás Pan, Universidad de la República, Uruguay
- Valeria Judith Burgoa Camacho, Universidad Mayor de San Andrés, Bolivia
- Angie Melissa Gutiérrez Estupiñán, Universidad Industrial de Santander, Colombia
- Pedro Bernardinelli, mentor, Universidade de São Paulo, Brazil

<img src="products/gallery/Medellin-VROC-team.webp" alt="Medellin VRO Catalogue team" width="50%">

*From left to right: Jorge, Juanita, Vale, Nico, and Angie, with Pedro behind them. Behind the group are the city of Medellín, the Universidad de Antioquia station of the Medellín Metro, and the dome of the Planetario de Medellín observatory.*

## Repository layout

| Path | Role |
|---|---|
| [`pipeline/`](pipeline/) | Stage drivers, `inputs/`, and `outputs/` |
| [`pipeline/README.md`](pipeline/README.md) | Setup, outputs download and how to run the pipeline |
| [`pipeline/PATTERN.md`](pipeline/PATTERN.md) | Driver layout, stage order and column schemas |
| [`products/`](products/) | Public catalogue, figures and the column guide |
| [`products/mvroc_latest.csv`](products/mvroc_latest.csv) | Latest catalogue release |
| [`products/mvroc_quickstart.ipynb`](products/mvroc_quickstart.ipynb) | Notebook that reads the latest catalogue |
| [`products/gallery/`](products/gallery/) | Figures used by this README |
| [`paper/`](paper/) | Catalogue paper and its figures |

Pipeline scripts run with cwd = `pipeline/` and write `outputs/`. The last stage, `products.py`, writes the public files under `products/`. New clone: start with [`pipeline/README.md`](pipeline/README.md).

## Inputs

Raw downloads live under [`pipeline/inputs/`](pipeline/inputs/). Large files are kept outside git. The observation parquet is in [this Google Drive folder](https://drive.google.com/drive/folders/1l99VF8mxHfaqc82aR4SSCKunrfRnXzCZ?usp=sharing).

| File | Format | Role |
|---|---|---|
| `obs_sbn_X05_full.parquet` | Parquet | Original Rubin MPC observations (12 October 2026; 8,078,546 rows) |
| `mpcorb_extended.dat.gz` | gzip text | MPCORB extended orbital elements (Minor Planet Center) |
| `greenstreet_et_al-2026.csv` | CSV | Rotation periods and axial elongations of Greenstreet et al. (2026) |
| `kernels/naif0012.tls` | SPICE text kernel | Leap seconds (UTC -> ephemeris time) |
| `kernels/gm_de440.tpc` | SPICE text kernel | GM of the Sun (DE440) |
| `kernels/de440s.bsp` | SPICE binary kernel | Planetary ephemeris (Earth position) |

Download from `pipeline/`:

```bash
cd pipeline
make install
make get_gdrive_data
make get_outputs
make get_public_data
```

Without `make`, run `python -m pip install -r .bin/requirements.txt`, `python .bin/get_gdrive_data.py`, `python .bin/get_pipeline_outputs.py` and `python .bin/get_public_data.py` from `pipeline/`. `make get_outputs` does not run on the master copy.

## Catalogue

The current release is `products/releases/mvroc_20261223.csv`. The measurements run from 2025-04-22 to 2026-03-07. The sample contains 217,602 measurements. Periods run from 0.083 h to 48.0 h, with a median of 4.95 h. 426 asteroids have one solution, 231 have two, 70 have three, 10 have four and 2 have five.

<img src="products/gallery/orbital_distribution.png" alt="Orbital classes of all matched objects, the MOI and the MIC" width="70%">

## How to use the catalogue

Open [`products/mvroc_quickstart.ipynb`](products/mvroc_quickstart.ipynb) from `products/`. The notebook reads `mvroc_latest.csv` by name.

```python
import pandas as pd

mvroc = pd.read_csv("products/mvroc_latest.csv")
print(len(mvroc), "solutions")
print(mvroc["provid"].nunique(), "asteroids")
mvroc[["provid", "solution_id", "p_rot_h", "orbit_class", "taxonomy_lsst"]].head()
```

`p_rot_h` is the rotation period of that solution, in hours.

## Acknowledgements

The authors express their gratitude to the organizers of the 'Open Tools, Open Sky: Doing LSST Science with Public Rubin Data & LINCC Frameworks' workshop, especially Juan Carlos Muñoz-Cuartas, Andrés A. Plazas Malagón, and all participating mentors and staff. We thank the Universidad de Antioquia (Medellín, Colombia) and the Institute of Physics’ FACom research group for their hospitality. We acknowledge support from the LSST Discovery Alliance (LSST-DA), the LINCC Frameworks initiative funded by Schmidt Sciences, the Vera C. Rubin Observatory Project Office, and the Minor Planet Center (MPC).

## AI Disclosure

Portions of the code review, refactoring, inline documentation, debugging, and repository restructuring in this project were assisted by AI language models (used as coding assistants inside Cursor and related tools).

The human authors assert that all scientific ideas, the overall project conception, the design of the numerical and scientific experiments, the interpretation of the results, and the conclusions drawn from this catalogue are original contributions of the human authors. AI tools were used exclusively as coding and writing assistants — analogous to a spell-checker or a compiler — and bear no intellectual authorship over the scientific content of this work. AI models also assisted with translation from Spanish (the native language of several authors) into English, and with English spelling and grammar review.

MIT License — Zuluaga, Agudelo, Pan, Burgoa, Gutierrez & Bernardinelli (2026).

-----
[MVROC Team](https://github.com/seap-udea/MVROC) (2026-present)
