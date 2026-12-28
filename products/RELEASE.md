# MVROC release

The latest catalogue release is [`releases/mvroc_20261228.csv`](releases/mvroc_20261228.csv), also reached as [`mvroc_latest.csv`](mvroc_latest.csv). This file summarises the reduction of 28 December 2026.

## Yields

MOI is the sample of asteroids with at least 100 observations. MIC is the MVROC Objects in Catalog, the visually selected set. The literature rows count MIC asteroids whose folding figure carries a Greenstreet or SBDB flag.

| Quantity | N |
|---|---:|
| Observation rows | 8,078,546 |
| Rubin designations matched to the MPC | 300,992 |
| Distinct MPC objects | 298,003 |
| MOI Rubin designations (at least 100 observations) | 9,476 |
| MOI observations | 2,377,612 |
| MIC asteroids (visual selection) | 861 |
| Rotation solutions | 1,250 |
| MIC with a Greenstreet flag | 56 |
| MIC with an SBDB flag | 23 |
| MIC with either literature flag | 79 |
| MIC without a literature flag | 782 |

The catalogue table has 1,250 rows, one per rotation solution, covering the 861 MIC asteroids. Of the 1,250 solutions, 219 have the colours required for taxonomy, and 195 of those receive a letter class.

## Sample

The current release contains 1,250 solutions of 861 asteroids and 182 columns. The measurements run from 2025-04-22 to 2026-04-10. Each asteroid has between 100 and 769 measurements (median 337). The sample contains 287,926 measurements in all. 506 asteroids are numbered. An orbit and a rotation period are filled for every asteroid. `H_r` is filled for 861 asteroids. `g-r` is filled for 1,249 solutions. A taxonomic class other than `no data` is filled for 219 solutions.

The mean in each band is the average number of measurements among asteroids with at least one measurement in that band. The last row is the mean of `n_obs`.

| Band | Asteroids with observations | Mean observations per asteroid |
|---|---:|---:|
| u | 361 | 36.8 |
| g | 860 | 92.3 |
| r | 861 | 124.2 |
| i | 859 | 90.7 |
| z | 169 | 53.8 |
| y | 89 | 15.0 |
| all | 861 | 334.4 |

| Quantity | Minimum | Median | Maximum |
|---|---:|---:|---:|
| Measurements | 100 | 337 | 769 |
| Observation span [d] | 0.158 | 9.04 | 234.3 |
| Semimajor axis [au] | 1.26 | 2.70 | 76.53 |
| Eccentricity | 0.006 | 0.130 | 0.516 |
| Inclination [deg] | 0.73 | 8.13 | 33.01 |
| $H_r$ [mag] | 6.34 | 17.52 | 24.08 |
| Rotation period [h] | 0.213 | 4.92 | 44.11 |

543 asteroids have one solution, 252 have two, 61 have three and 5 have four.

Column meanings are in [`README.md`](README.md).
