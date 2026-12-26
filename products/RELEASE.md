# MVROC release

The latest catalogue release is [`releases/mvroc_20261226.csv`](releases/mvroc_20261226.csv), also reached as [`mvroc_latest.csv`](mvroc_latest.csv). This file summarises the reduction of 26 December 2026.

## Yields

MOI is the sample of asteroids with at least 100 observations. MIC is the MVROC Objects in Catalog, the visually selected set. The literature rows count MIC asteroids whose folding figure carries a Greenstreet or SBDB flag.

| Quantity | N |
|---|---:|
| Observation rows | 8,078,546 |
| Rubin designations matched to the MPC | 300,992 |
| Distinct MPC objects | 298,003 |
| MOI Rubin designations (at least 100 observations) | 9,476 |
| MOI observations | 2,377,612 |
| MIC asteroids (visual selection) | 1,036 |
| Rotation solutions | 1,605 |
| MIC with a Greenstreet flag | 56 |
| MIC with an SBDB flag | 29 |
| MIC with either literature flag | 85 |
| MIC without a literature flag | 951 |

The catalogue table has 1,605 rows, one per rotation solution, covering the 1,036 MIC asteroids. Of the 1,605 solutions, 343 have the colours required for taxonomy, and 297 of those receive a letter class.

## Sample

The current release contains 1,605 solutions of 1,036 asteroids and 176 columns. The measurements run from 2025-04-22 to 2026-04-10. Each asteroid has between 100 and 769 measurements (median 326). The sample contains 334,262 measurements in all. 583 asteroids are numbered. An orbit and a rotation period are filled for every asteroid. `H_r` is filled for 1,036 asteroids. `g-r` is filled for 1,603 solutions. A taxonomic class other than `no data` is filled for 343 solutions.

The mean in each band is the average number of measurements among asteroids with at least one measurement in that band. The last row is the mean of `n_obs`.

| Band | Asteroids with observations | Mean observations per asteroid |
|---|---:|---:|
| u | 429 | 36.9 |
| g | 1,035 | 89.6 |
| r | 1,036 | 117.9 |
| i | 1,032 | 87.2 |
| z | 237 | 48.9 |
| y | 125 | 15.4 |
| all | 1,036 | 322.6 |

| Quantity | Minimum | Median | Maximum |
|---|---:|---:|---:|
| Measurements | 100 | 326 | 769 |
| Observation span [d] | 0.087 | 9.04 | 234.3 |
| Semimajor axis [au] | 1.26 | 2.70 | 76.53 |
| Eccentricity | 0.006 | 0.131 | 0.561 |
| Inclination [deg] | 0.45 | 8.08 | 33.01 |
| $H_r$ [mag] | 6.34 | 17.58 | 24.92 |
| Rotation period [h] | 0.083 | 5.0 | 48.0 |

592 asteroids have one solution, 337 have two, 91 have three, 14 have four and 2 have five.

Column meanings are in [`README.md`](README.md).
