#!/usr/bin/env python3
"""MPC orbital elements and epoch of every cross-matched Rubin object.

Stage: orbits
Upstream: outputs/crossmatches/crossmatches.csv, inputs/mpcorb_extended.dat.gz
Downstream: classification

Usage (always from the pipeline/ directory):

    python orbits.py "1981 US22"
    python orbits.py 1981_US22
    python orbits.py all
    python orbits.py all force

For every provid_vro of crossmatches.csv takes the osculating elements of its
MPC designation (provid_mpc) from MPCORB: a, e, q, incl, node, peri, M and the
epoch of the elements (epoch_tdb). The mean motion norb (rad/d) and the
orbital period Porb (d) use the MPC value of mu. Objects without an orbit in
MPCORB (e.g. comets) get a row with empty elements. Rows in orbits.csv are
appended. `force` recomputes objects already in orbits.csv and replaces their
rows. `all force` rewrites orbits.csv.
"""

import gzip
import os
import sys
import time

import numpy as np
import pandas as pd

import mvroc_common as mv

# ---------------------------------------------------------------------------
# Orbits constants
# ---------------------------------------------------------------------------
# Fixed-width MPCORB columns as 0-based [start, end) slices
# (https://www.minorplanetcenter.net/iau/info/MPOrbitFormat.html).
MPCORB_COLSPECS = {
    "epoch_packed": (20, 25),  # epoch of the elements, packed (e.g. K2669)
    "M": (26, 35),  # mean anomaly [deg]
    "peri": (37, 46),  # argument of perihelion [deg]
    "node": (48, 57),  # longitude of ascending node [deg]
    "incl": (59, 68),  # inclination [deg]
    "e": (70, 79),  # eccentricity
    "a": (92, 103),  # semimajor axis [au]
    "designation": (166, 194),  # readable designation, e.g. "(1) Ceres"
}
ELEMENTS = ["a", "e", "q", "incl", "node", "peri", "M"]
# MPC Gaussian gravitational constant, au^(3/2) / day. mu = k^2.
MPC_K = 0.01720209895
MPC_MU = MPC_K ** 2
ORBIT_COLUMNS = ELEMENTS + ["norb", "Porb"]
OUT_DIR = "outputs/orbits"
RESULTS_CSV = f"{OUT_DIR}/orbits.csv"
LOG_FILE = f"{OUT_DIR}/orbits.log"
RESULTS_COLUMNS = [
    "provid_vro",
    "provid_mpc",
    "permid",
    "epoch_tdb",
] + ORBIT_COLUMNS

# ---------------------------------------------------------------------------
# MPCORB helpers
# ---------------------------------------------------------------------------
def unpack_epoch(packed):
    """Packed MPC epoch -> TDB date string at 0h.

    MPCORB epochs are 0h TT; TT and TDB differ by less than 2 ms, so the
    same date is written as TDB.

    Parameters
    ----------
    packed : str
        Packed epoch, e.g. K2669 (century letter, year, month, day).

    Returns
    -------
    str
        Epoch as YYYY-MM-DD HH:MM:SS (TDB).

    Examples
    --------
    >>> unpack_epoch("K2669")
    '2026-06-09 00:00:00'
    >>> unpack_epoch("J981A")
    '1998-01-10 00:00:00'
    """
    digit = lambda c: int(c) if c.isdigit() else ord(c) - ord("A") + 10
    year = {"I": 1800, "J": 1900, "K": 2000}[packed[0]] + int(packed[1:3])
    return f"{year}-{digit(packed[3]):02d}-{digit(packed[4]):02d} 00:00:00"

def load_mpcorb_elements(path):
    """Orbital elements of every MPCORB object, indexed by designation.

    Parameters
    ----------
    path : str
        MPCORB extended file (gzip text), e.g. inputs/mpcorb_extended.dat.gz.

    Returns
    -------
    DataFrame
        Index designation; columns epoch_tdb, a, e, q, incl, node, peri, M,
        norb and Porb (au, degrees, rad/d and day).

    Examples
    --------
    >>> mpcorb = load_mpcorb_elements("inputs/mpcorb_extended.dat.gz")
    >>> mpcorb.loc["(1) Ceres", ["epoch_tdb", "a"]].tolist()
    ['2026-06-09 00:00:00', 2.7655...]
    """
    # --> The data start after the header line of dashes.
    with gzip.open(path, "rt") as f:
        for i, line in enumerate(f):
            if line.startswith("-----"):
                header_lines = i + 1
                break

    mpcorb = pd.read_fwf(
        path,
        compression="gzip",
        skiprows=header_lines,
        header=None,
        colspecs=list(MPCORB_COLSPECS.values()),
        names=list(MPCORB_COLSPECS.keys()),
        dtype={"epoch_packed": str, "designation": str},
        skip_blank_lines=True,
    )
    mpcorb = mpcorb.dropna(subset=["designation"])

    # --> Epoch as a TDB string and perihelion distance q = a (1 - e).
    epochs = {p: unpack_epoch(p) for p in mpcorb["epoch_packed"].dropna().unique()}
    mpcorb["epoch_tdb"] = mpcorb["epoch_packed"].map(epochs)
    mpcorb["q"] = mpcorb["a"] * (1 - mpcorb["e"])
    # --> Mean motion and orbital period from the MPC mu, for a > 0.
    a = pd.to_numeric(mpcorb["a"], errors="coerce").to_numpy(float)
    elliptic = np.isfinite(a) & (a > 0)
    norb = np.full(len(mpcorb), np.nan)
    norb[elliptic] = np.sqrt(MPC_MU / a[elliptic] ** 3)
    mpcorb["norb"] = norb
    mpcorb["Porb"] = np.where(elliptic, 2.0 * np.pi / norb, np.nan)
    return mpcorb.set_index("designation")[["epoch_tdb"] + ORBIT_COLUMNS]

# ---------------------------------------------------------------------------
# Science: one asteroid
# ---------------------------------------------------------------------------
def mvroc_orbit_asteroid(match, mpcorb):
    """Orbits row for one cross-matched Rubin object.

    Parameters
    ----------
    match : dict-like
        One crossmatches.csv row (provid_vro, provid_mpc, permid).
    mpcorb : DataFrame
        Elements from load_mpcorb_elements.

    Returns
    -------
    dict
        provid_vro, provid_mpc, permid, epoch_tdb, a, e, q, incl, node,
        peri, M, norb, Porb. Epoch and elements are empty (NaN) if
        provid_mpc has no orbit in MPCORB.

    Examples
    --------
    >>> row = {"provid_vro": "2026 DO29", "provid_mpc": "2015 CY86", "permid": None}
    >>> mvroc_orbit_asteroid(row, mpcorb)["epoch_tdb"]
    '2026-06-09 00:00:00'
    """
    row = {
        "provid_vro": match["provid_vro"],
        "provid_mpc": match["provid_mpc"],
        "permid": match["permid"],
    }
    if match["provid_mpc"] in mpcorb.index:
        row.update(mpcorb.loc[match["provid_mpc"]].to_dict())
    else:
        row.update({col: np.nan for col in ["epoch_tdb"] + ORBIT_COLUMNS})
    return row

def print_orbit(row):
    """Print the orbital elements of one object.

    Parameters
    ----------
    row : dict-like
        One orbits.csv row (RESULTS_COLUMNS).

    Returns
    -------
    None

    Examples
    --------
    >>> print_orbit(mvroc_orbit_asteroid(match, mpcorb))
    ====================
    Orbit of 1981 US22
    ====================
      provid_mpc: (12215) Jessicalounsbury
      permid: 12215
      epoch: 2026-06-09 00:00:00 TDB
      a    = 2.30064950 au
      ...
    """
    units = {"a": "au", "q": "au", "e": "", "norb": "rad/d", "Porb": "d"}
    print()
    print("====================")
    print(f"Orbit of {row['provid_vro']}")
    print("====================")
    print(f"  provid_mpc: {row['provid_mpc']}")
    print(f"  permid: {row['permid'] if pd.notna(row['permid']) else '-'}")
    if pd.isna(row["a"]):
        print("  No orbit in MPCORB (empty elements)")
        return
    print(f"  epoch: {row['epoch_tdb']} TDB")
    for col in ORBIT_COLUMNS:
        print(f"  {col:<4} = {float(row[col]):.8f} {units.get(col, 'deg')}")

# ---------------------------------------------------------------------------
# Orbits driver
# ---------------------------------------------------------------------------
def mvroc_orbits():
    """Extract MPC orbital elements from the command line.

    Must be launched from the pipeline/ directory.

    Stage: orbits
    Upstream: crossmatches (outputs/crossmatches/crossmatches.csv),
    inputs/mpcorb_extended.dat.gz
    Downstream: classification

    Command-line
    ------------
    Exactly one positional argument:

    * provid - one Rubin designation (provid_vro), e.g. "1981 US22" or
      1981_US22 (underscores are turned into spaces).
    * all - every object of crossmatches.csv (skipping those already in
      orbits.csv).
    * force - recompute objects already in orbits.csv and replace their
      rows. With all, orbits.csv is rewritten.

    Examples
    --------
    python orbits.py "1981 US22"
    python orbits.py "1981 US22" force
    python orbits.py all
    python orbits.py all force

    Inputs
    ------
    outputs/crossmatches/crossmatches.csv
        provid_vro -> provid_mpc map (columns provid_vro, provid_mpc, permid).
    inputs/mpcorb_extended.dat.gz
        MPCORB: designation, epoch and osculating elements.

    Outputs
    -------
    outputs/orbits/orbits.csv
        One appended row per provid_vro (created with header if missing):
        epoch_tdb and a, e, q, incl, node, peri, M (au, deg). Objects with
        no orbit in MPCORB get empty elements.
    outputs/orbits/orbits.log
        Same text that is printed on screen (append mode).

    Returns
    -------
    None
        With all, prints a summary (with orbit / without orbit / skipped).
        With one provid, prints its epoch and orbital elements.
    """

    # --> Check command-line arguments.
    parsed = mv.read_provid_cli([arg.strip() for arg in sys.argv[1:]])
    if parsed is None:
        print(
            'Usage: python orbits.py "<provid>" | python orbits.py all | '
            "python orbits.py all force"
        )
        raise SystemExit(2)
    target, force = parsed

    # --> Get the target provid.
    if target.lower() != "all":
        target = target.replace("_", " ")

    # --> Check the upstream files.
    for path in (mv.CROSSMATCHES_CSV, mv.MPCORB_DAT):
        if not os.path.isfile(path):
            raise SystemExit(f"Missing upstream file: {path}")

    # --> Create the output directory and set up logging.
    os.makedirs(OUT_DIR, exist_ok=True)

    # --> Mirror all print() output to the log file and to the terminal.
    log = open(LOG_FILE, "a", encoding="utf-8")
    sys.stdout = mv.LogOutput(sys.__stdout__, log)

    # --> Create the results CSV, or let all force rewrite a different header.
    mv.prepare_results_csv(
        RESULTS_CSV, RESULTS_COLUMNS, rebuild=force and target.lower() == "all"
    )
    print(f"Output: {OUT_DIR}")
    print(f"Log: {LOG_FILE}")
    t0 = time.perf_counter()

    # --> Cross-matched objects (one row per provid_vro).
    print(f"Reading {mv.CROSSMATCHES_CSV} ...")
    matches = pd.read_csv(
        mv.CROSSMATCHES_CSV,
        usecols=["provid_vro", "provid_mpc", "permid"],
        dtype={"permid": "Int64"},
    )
    matches = matches.dropna(subset=["provid_vro"])
    print(f"  {len(matches):,} objects")

    # --> If not processing all objects, filter to the target.
    if target.lower() != "all":
        matches = matches[matches["provid_vro"] == target]
        if matches.empty:
            raise SystemExit(f"Provid not found in crossmatches.csv: {target}")

    # --> Skip the objects already in orbits.csv, unless force repeats them.
    done = mv.provids_in_outputs(RESULTS_CSV, "provid_vro")
    if force:
        todo = matches
    else:
        todo = matches[~matches["provid_vro"].isin(done)]
    print(f"  {len(todo):,} to process, {len(matches) - len(todo):,} already in orbits.csv")
    if force:
        print("  force: objects already in orbits.csv are recomputed")

    # --> Single object already done: show its row from orbits.csv.
    if todo.empty and target.lower() != "all":
        done_rows = pd.read_csv(RESULTS_CSV, dtype={"permid": "Int64"})
        print_orbit(done_rows[done_rows["provid_vro"] == target].iloc[0])
        print(f"  Already in {RESULTS_CSV}")
        return
    if todo.empty:
        print(f"Done in {(time.perf_counter() - t0) / 60.0:.1f} m -> {OUT_DIR}")
        return

    # --> MPCORB elements indexed by designation.
    print(f"Reading {mv.MPCORB_DAT} ...")
    mpcorb = load_mpcorb_elements(mv.MPCORB_DAT)
    print(f"  {len(mpcorb):,} MPC orbits")

    # --> Orbit of every object.
    rows = [mvroc_orbit_asteroid(match, mpcorb) for match in todo.to_dict("records")]
    table = pd.DataFrame(rows, columns=RESULTS_COLUMNS)
    table["permid"] = table["permid"].astype("Int64")
    # --> force replaces previous rows; all force rewrites the catalogue.
    if force and target.lower() == "all":
        table.to_csv(RESULTS_CSV, index=False)
        written = f"Wrote {len(table):,} rows to {RESULTS_CSV}"
    elif force:
        mv.replace_provid_rows(
            RESULTS_CSV,
            table["provid_vro"],
            table,
            RESULTS_COLUMNS,
            column="provid_vro",
            dtype={"permid": "Int64"},
        )
        written = f"Replaced {len(table):,} rows in {RESULTS_CSV}"
    else:
        table.to_csv(RESULTS_CSV, mode="a", header=False, index=False)
        written = f"Appended: {len(table):,} rows to {RESULTS_CSV}"

    # --> Single object: show its elements.
    if target.lower() != "all":
        print_orbit(table.iloc[0])
        print(f"  {written}")
        print(f"Done in {(time.perf_counter() - t0) / 60.0:.1f} m -> {OUT_DIR}")
        return

    # --> Catalogue summary.
    no_orbit = table.loc[table["a"].isna(), "provid_vro"].tolist()
    print()
    print("====================")
    print("Orbits summary")
    print("====================")
    print(f"  Objects processed: {len(table):,}")
    print(f"  With MPC orbit: {len(table) - len(no_orbit):,}")
    print(f"  Without MPC orbit (empty elements): {len(no_orbit):,}")
    print(f"  Distinct MPC objects: {table['provid_mpc'].nunique():,}")
    print(f"  Epochs: {table['epoch_tdb'].value_counts().head(3).to_dict()}")
    print(f"  {written}")
    if no_orbit:
        print(f"  Without orbit (first 20): {no_orbit[:20]}")
    print(f"Done in {(time.perf_counter() - t0) / 60.0:.1f} m -> {OUT_DIR}")

if __name__ == "__main__":
    mvroc_orbits()
