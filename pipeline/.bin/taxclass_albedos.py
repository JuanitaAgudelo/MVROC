#!/usr/bin/env python3
"""Build inputs/taxclass-albedos.csv from the SsODNet asteroid table.

Reads inputs/ssoBFT-latest_Asteroid.parquet and keeps asteroids that have
both a best-estimate geometric albedo, albedo.value, and a taxonomic
complex, taxonomy.complex. For each complex the table stores the sample
size and the albedo median, mean, minimum, maximum, quartiles, and the
16th and 84th percentiles.

The complex is the SsODNet grouping of the adopted class, so a subclass
such as Ch or Xk is counted with its parent complex. Every taxonomic
scheme present in the table is included.

Run from pipeline/:

    cd pipeline
    python3 .bin/taxclass_albedos.py
"""

from __future__ import annotations

import os

import pandas as pd

INPUT_PARQUET = "inputs/ssoBFT-latest_Asteroid.parquet"
OUTPUT_CSV = "inputs/taxclass-albedos.csv"
COLUMNS = [
    "albedo.value",
    "taxonomy.complex",
]


def pipeline_dir():
    """pipeline/ directory (parent of .bin/)."""
    return os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def load_albedo_complex(path):
    """Asteroids with a positive albedo and a taxonomic complex."""
    table = pd.read_parquet(path, columns=COLUMNS)
    albedo = pd.to_numeric(table["albedo.value"], errors="coerce")
    complex_name = table["taxonomy.complex"].astype("string").str.strip()
    keep = albedo.notna() & (albedo > 0) & complex_name.notna() & (complex_name != "")
    return pd.DataFrame(
        {
            "taxclass": complex_name[keep].to_numpy(),
            "albedo": albedo[keep].to_numpy(),
        }
    )


def albedo_table(sample):
    """One row per taxonomic complex, with the albedo summary."""
    rows = []
    for taxclass, group in sample.groupby("taxclass", sort=True):
        albedo = group["albedo"]
        rows.append(
            {
                "taxclass": taxclass,
                "n": int(albedo.size),
                "albedo_median": float(albedo.median()),
                "albedo_mean": float(albedo.mean()),
                "albedo_p16": float(albedo.quantile(0.16)),
                "albedo_p84": float(albedo.quantile(0.84)),
                "albedo_q25": float(albedo.quantile(0.25)),
                "albedo_q75": float(albedo.quantile(0.75)),
                "albedo_min": float(albedo.min()),
                "albedo_max": float(albedo.max()),
            }
        )
    return pd.DataFrame(rows)


def main():
    pipe = pipeline_dir()
    os.chdir(pipe)

    if not os.path.isfile(INPUT_PARQUET):
        raise SystemExit(f"missing {INPUT_PARQUET}")

    sample = load_albedo_complex(INPUT_PARQUET)
    if sample.empty:
        raise SystemExit("no asteroid has both an albedo and a taxonomic complex")

    table = albedo_table(sample)
    table.to_csv(OUTPUT_CSV, index=False, float_format="%.6f")
    print(f"wrote {OUTPUT_CSV} ({len(table)} classes, {len(sample):,} asteroids)")
    print(table.to_string(index=False))


if __name__ == "__main__":
    main()
