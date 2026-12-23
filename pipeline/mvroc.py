#!/usr/bin/env python3
"""Join every MVROC solution into the catalogue table mvroc.csv.

Stage: mvroc
Upstream: outputs/solutions/solutions.csv, outputs/taxonomies/taxonomies.csv,
outputs/mocs/mocs.csv, outputs/periodograms/periodograms.csv,
outputs/orbits/orbits.csv, outputs/classification/classification.csv,
outputs/crossmatches/crossmatches.csv, photometry (mois, states, crossmatches)
Downstream: none; last stage

Usage (always from the pipeline/ directory):

    python mvroc.py "1981 US22"
    python mvroc.py 1981_US22
    python mvroc.py all

One row per retained rotation solution. Object fields are repeated on every
solution of that asteroid: identifiers, observation summary, mean absolute
magnitude in each band, the orbit used, and the orbital class. The row then
carries the photometric solution and the taxonomic result.
mvroc.csv is rewritten on every run.
"""

import os
import sys
import time

import numpy as np
import pandas as pd

import mvroc_common as mv
import solutions as so
import taxonomies as tx

# ---------------------------------------------------------------------------
# Catalogue constants
# ---------------------------------------------------------------------------
OUT_DIR = "outputs/mvroc"
RESULTS_CSV = f"{OUT_DIR}/mvroc.csv"
LOG_FILE = f"{OUT_DIR}/mvroc.log"
SOLUTIONS_CSV = mv.SOLUTIONS_CSV
TAXONOMIES_CSV = "outputs/taxonomies/taxonomies.csv"
MOCS_CSV = mv.MOCS_CSV
PERIODOGRAMS_CSV = "outputs/periodograms/periodograms.csv"
ORBITS_CSV = mv.ORBITS_CSV
CLASSIFICATION_CSV = "outputs/classification/classification.csv"
CROSSMATCHES_CSV = mv.CROSSMATCHES_CSV

FILTERS = ("u", "g", "r", "i", "z", "y")
BAND_LETTER = {"Lu": "u", "Lg": "g", "Lr": "r", "Li": "i", "Lz": "z", "Ly": "y"}
N_BAND_COLUMNS = [f"n_{filt}" for filt in FILTERS]
H_COLUMNS = [f"H_{filt}" for filt in FILTERS]
ORBIT_COLUMNS = ["epoch_tdb", "a", "e", "q", "Q", "incl", "node", "peri", "M"]
SOLUTION_COLUMNS = [
    col for col in so.RESULTS_COLUMNS if col not in ("provid", "solution_id")
]
TAXONOMY_COLUMNS = [col for col in tx.RESULTS_COLUMNS if col not in ("provid", "solution_id")]

RESULTS_COLUMNS = [
    "provid",
    "solution_id",
    "provid_mpc",
    "mpc_designation",
    "permid",
    "provid_vro",
    "provids_vro",
    "match_kind",
    "match_by",
    "n_vro_for_mpc",
    "n_obs",
    "epoch_utc_ini",
    "epoch_utc_end",
    "obs_duration",
] + N_BAND_COLUMNS + H_COLUMNS + ORBIT_COLUMNS + [
    "orbit_class",
    "n_solutions",
    "selection",
    "p_rot_dem_h",
    "votes_dem",
    "n_series_dem",
    "bands_dem",
] + SOLUTION_COLUMNS + TAXONOMY_COLUMNS

UPSTREAM_FILES = [
    SOLUTIONS_CSV,
    TAXONOMIES_CSV,
    MOCS_CSV,
    PERIODOGRAMS_CSV,
    ORBITS_CSV,
    CLASSIFICATION_CSV,
    CROSSMATCHES_CSV,
    mv.MOIS_PARQUET,
    mv.STATES_PARQUET,
]

# ---------------------------------------------------------------------------
# Object fields
# ---------------------------------------------------------------------------
def alias_names(crossmatches):
    """Rubin designations that share each MPC object.

    Parameters
    ----------
    crossmatches : pandas.DataFrame
        outputs/crossmatches/crossmatches.csv.

    Returns
    -------
    dict
        provid_mpc -> slash-separated provid_vro names, sorted.

    Examples
    --------
    >>> table = pd.DataFrame({"provid_vro": ["B", "A"], "provid_mpc": ["M", "M"]})
    >>> alias_names(table)["M"]
    'A/B'
    """
    names = {}
    grouped = crossmatches.dropna(subset=["provid_mpc"]).groupby("provid_mpc")
    for provid_mpc, part in grouped:
        vro = sorted(set(part["provid_vro"].astype(str)))
        names[str(provid_mpc)] = "/".join(vro)
    return names


def observation_summary(photometry):
    """Observation counts, time span and mean H of every MOI object.

    Parameters
    ----------
    photometry : pandas.DataFrame
        MOI photometry from mv.load_moi_photometry(), with provid, band,
        obstime and H.

    Returns
    -------
    pandas.DataFrame
        One row per provid with n_obs, the UTC window, obs_duration,
        n_u ... n_y and mean H_u ... H_y.

    Examples
    --------
    >>> photometry = pd.DataFrame({"provid": ["A", "A"], "band": ["Lr", "Lg"],
    ...     "obstime": pd.to_datetime(["2025-01-01", "2025-01-02"]),
    ...     "H": [10.0, 10.2]})
    >>> int(observation_summary(photometry).loc[0, "n_obs"])
    2
    """
    table = photometry.copy()
    table["filter"] = table["band"].map(BAND_LETTER)
    rows = []
    for provid, part in table.groupby("provid", sort=False):
        ini, end, duration = mv.observation_window(part)
        row = {
            "provid": provid,
            "n_obs": int(len(part)),
            "epoch_utc_ini": ini,
            "epoch_utc_end": end,
            "obs_duration": duration,
        }
        for filt in FILTERS:
            band_rows = part[part["filter"] == filt]
            row[f"n_{filt}"] = int(len(band_rows))
            row[f"H_{filt}"] = (
                float(band_rows["H"].mean()) if band_rows["H"].notna().any() else np.nan
            )
        rows.append(row)
    return pd.DataFrame(rows)


def object_table(photometry):
    """Identifiers, observations, orbit and orbital class of each solution object.

    Parameters
    ----------
    photometry : pandas.DataFrame
        MOI photometry with the canonical provid of each light curve.

    Returns
    -------
    pandas.DataFrame
        One row per provid present in solutions.csv.

    Examples
    --------
    >>> "orbit_class" in object_table(mv.load_moi_photometry()).columns
    True
    """
    solutions = pd.read_csv(SOLUTIONS_CSV, usecols=["provid"])
    provids = solutions["provid"].astype(str).drop_duplicates()

    crossmatches = pd.read_csv(
        CROSSMATCHES_CSV,
        dtype={"provid_vro": "string", "provid_mpc": "string", "permid": "Int64"},
    )
    orbits = pd.read_csv(
        ORBITS_CSV,
        dtype={"provid_vro": "string", "provid_mpc": "string", "permid": "Int64"},
    )
    classification = pd.read_csv(
        CLASSIFICATION_CSV, dtype={"provid_vro": "string"}
    )
    mocs = pd.read_csv(MOCS_CSV)
    periodograms = pd.read_csv(PERIODOGRAMS_CSV)
    aliases = alias_names(crossmatches)

    objects = pd.DataFrame({"provid": provids})
    objects = objects.merge(
        observation_summary(photometry), on="provid", how="left"
    )

    # --> Identifiers from the cross-match row of this Rubin designation.
    ids = crossmatches.rename(columns={"provid_vro": "provid"})
    objects = objects.merge(
        ids[["provid", "provid_mpc", "permid", "match_kind", "match_by", "n_vro_for_mpc"]],
        on="provid",
        how="left",
    )
    objects["provid_vro"] = objects["provid"]
    objects["mpc_designation"] = objects["provid_mpc"]
    objects["provids_vro"] = objects["provid_mpc"].map(
        lambda name: aliases.get(str(name), "") if pd.notna(name) else ""
    )
    objects.loc[objects["provids_vro"].eq(""), "provids_vro"] = objects["provid"]

    # --> Orbit and orbital class of the designation used by the solution.
    orbit = orbits.rename(columns={"provid_vro": "provid"})
    objects = objects.merge(
        orbit[["provid", "epoch_tdb", "a", "e", "q", "incl", "node", "peri", "M"]],
        on="provid",
        how="left",
    )
    elliptic = (objects["a"] > 0) & (objects["e"] >= 0) & (objects["e"] < 1)
    objects["Q"] = np.nan
    objects.loc[elliptic, "Q"] = objects.loc[elliptic, "a"] * (
        1 + objects.loc[elliptic, "e"]
    )
    objects = objects.merge(
        classification.rename(columns={"provid_vro": "provid"}),
        on="provid",
        how="left",
    )

    # --> MOC selection and the democratic period search.
    objects = objects.merge(
        mocs[["provid", "n_solutions", "selection"]],
        on="provid",
        how="left",
    )
    objects = objects.merge(
        periodograms[["provid", "p_rot_dem_h", "votes_dem", "n_series_dem", "bands_dem"]],
        on="provid",
        how="left",
    )
    return objects


def catalogue_rows(objects, provids=None):
    """Join solutions and taxonomies onto the object table.

    Parameters
    ----------
    objects : pandas.DataFrame
        One row per provid from object_table().
    provids : list of str or None
        Restrict the catalogue to these designations. None keeps every solution.

    Returns
    -------
    pandas.DataFrame
        One row per solution, columns RESULTS_COLUMNS, sorted by provid and
        solution_id.

    Examples
    --------
    >>> rows = catalogue_rows(object_table(mv.load_moi_photometry()), ["1981 US22"])
    >>> list(rows.columns) == RESULTS_COLUMNS
    True
    """
    solutions = pd.read_csv(SOLUTIONS_CSV)
    taxonomies = pd.read_csv(TAXONOMIES_CSV)
    solutions["provid"] = solutions["provid"].astype(str)
    taxonomies["provid"] = taxonomies["provid"].astype(str)
    if provids is not None:
        solutions = solutions[solutions["provid"].isin(provids)]

    catalogue = solutions.merge(objects, on="provid", how="left")
    catalogue = catalogue.merge(
        taxonomies,
        on=["provid", "solution_id"],
        how="left",
    )
    missing = [col for col in RESULTS_COLUMNS if col not in catalogue.columns]
    if missing:
        raise SystemExit(f"Catalogue is missing columns: {missing}")
    catalogue = catalogue[RESULTS_COLUMNS].sort_values(
        ["provid", "solution_id"]
    ).reset_index(drop=True)
    return catalogue


def print_catalogue(rows):
    """Print the catalogue rows of one asteroid.

    Parameters
    ----------
    rows : pandas.DataFrame
        Catalogue rows of one provid.

    Returns
    -------
    None
        Writes the identifiers, observation summary and each solution.

    Examples
    --------
    >>> from contextlib import redirect_stdout
    >>> from io import StringIO
    >>> rows = pd.DataFrame({"provid": ["TEST"], "solution_id": [1],
    ...     "provid_mpc": ["(1) Ceres"], "permid": [1], "n_obs": 10,
    ...     "epoch_utc_ini": "2025-01-01 00:00:00",
    ...     "epoch_utc_end": "2025-01-02 00:00:00", "a": [2.7],
    ...     "orbit_class": ["MBA"], "p_rot_h": [5.0],
    ...     "taxonomy_lsst": ["S"]})
    >>> output = StringIO()
    >>> with redirect_stdout(output):
    ...     print_catalogue(rows)
    >>> "orbit_class: MBA" in output.getvalue()
    True
    """
    first = rows.iloc[0]
    print()
    print("====================")
    print(f"MVROC catalogue of {first['provid']}")
    print("====================")
    print(f"  provid_mpc   : {first['provid_mpc']}")
    print(f"  permid       : {first['permid']}")
    print(f"  provids_vro  : {first['provids_vro']}")
    print(f"  n_obs        : {first['n_obs']}")
    print(f"  epoch_utc    : {first['epoch_utc_ini']} -> {first['epoch_utc_end']}")
    print(f"  a, e, incl   : {first['a']}, {first['e']}, {first['incl']}")
    print(f"  orbit_class  : {first['orbit_class']}")
    for _, row in rows.iterrows():
        print(
            f"  solution {row['solution_id']}: "
            f"p_rot_h={row['p_rot_h']}  taxonomy={row['taxonomy_lsst']}"
        )

# ---------------------------------------------------------------------------
# Catalogue driver
# ---------------------------------------------------------------------------
def mvroc_mvroc():
    """Write the MVROC catalogue from the command line.

    Must be launched from the pipeline/ directory.
    Stage: mvroc
    Upstream: solutions, taxonomies, mocs, periodograms, orbits,
    classification, crossmatches and MOI photometry
    Downstream: none; last stage

    Command-line
    ------------
    Exactly one positional argument:

    * provid - one asteroid name, e.g. "1981 US22" or 1981_US22
    * all - every solution in solutions.csv

    Examples
    --------
    python mvroc.py "1981 US22"
    python mvroc.py 1981_US22
    python mvroc.py all

    Inputs
    ------
    outputs/solutions/solutions.csv
        One row per retained photometric solution.
    outputs/taxonomies/taxonomies.csv
        Taxonomic result of each solution.
    outputs/mocs/mocs.csv, outputs/periodograms/periodograms.csv
        MOC selection and democratic period search.
    outputs/orbits/orbits.csv, outputs/classification/classification.csv
        Orbit used and orbital class.
    outputs/crossmatches/crossmatches.csv
        MPC designation, permanent number and Rubin aliases.
    outputs/mois/mois.parquet, outputs/states/states.parquet
        Observation times, band counts and absolute magnitude H.

    Outputs
    -------
    outputs/mvroc/mvroc.csv
        One row per solution. Rewritten on every run.
    outputs/mvroc/mvroc.log
        Same text printed on screen.

    Returns
    -------
    None
        Writes mvroc.csv and prints either one asteroid or the catalogue size.
    """
    # --> Check command-line arguments.
    if len(sys.argv) != 2:
        print('Usage: python mvroc.py "<provid>" | python mvroc.py all')
        raise SystemExit(2)

    # --> Get the target provid.
    target = sys.argv[1].strip()
    if target.lower() != "all":
        target = target.replace("_", " ")

    # --> Check that every upstream product exists.
    missing = [path for path in UPSTREAM_FILES if not os.path.isfile(path)]
    if missing:
        raise SystemExit("Missing upstream file: " + ", ".join(missing))

    # --> Create this stage's output directory and initialize logging.
    os.makedirs(OUT_DIR, exist_ok=True)
    log = open(LOG_FILE, "a", encoding="utf-8")
    sys.stdout = mv.LogOutput(sys.__stdout__, log)

    print(f"Output: {RESULTS_CSV}")
    print(f"Log: {LOG_FILE}")
    t0 = time.perf_counter()

    # --> Reject an unknown provid before loading the MOI photometry.
    solutions = pd.read_csv(SOLUTIONS_CSV, usecols=["provid"])
    known = set(solutions["provid"].astype(str))
    if target.lower() != "all" and target not in known:
        raise SystemExit(f"Provid not found in {SOLUTIONS_CSV}: {target}")

    # --> Load the MOI photometry used for the observation summary.
    photometry = mv.load_moi_photometry()
    objects = object_table(photometry)

    # --> Build the requested rows and rewrite mvroc.csv.
    if target.lower() == "all":
        catalogue = catalogue_rows(objects)
    else:
        fresh = catalogue_rows(objects, [target])
        if os.path.isfile(RESULTS_CSV):
            previous = pd.read_csv(RESULTS_CSV)
            previous = previous[previous["provid"].astype(str) != target]
            catalogue = pd.concat([previous, fresh], ignore_index=True)
            catalogue = catalogue[RESULTS_COLUMNS].sort_values(
                ["provid", "solution_id"]
            ).reset_index(drop=True)
        else:
            catalogue = fresh

    catalogue["permid"] = catalogue["permid"].astype("Int64")
    catalogue.to_csv(RESULTS_CSV, index=False)
    print(f"Wrote {len(catalogue):,} rows to {RESULTS_CSV}")

    if target.lower() != "all":
        print_catalogue(catalogue[catalogue["provid"].astype(str) == target])
        print(f"Done in {(time.perf_counter() - t0) / 60.0:.1f} m -> {OUT_DIR}")
        return

    print()
    print("====================")
    print("MVROC catalogue summary")
    print("====================")
    print(f"Solutions: {len(catalogue):,}")
    print(f"Asteroids: {catalogue['provid'].nunique():,}")
    print(f"Columns: {len(catalogue.columns):,}")
    print(f"With taxonomy: {int(catalogue['taxonomy_lsst'].ne('no data').sum()):,}")
    print(f"orbit_class:")
    print(catalogue.drop_duplicates("provid")["orbit_class"].value_counts().to_string())
    print(f"Done in {(time.perf_counter() - t0) / 60.0:.1f} m -> {OUT_DIR}")


if __name__ == "__main__":
    mvroc_mvroc()
