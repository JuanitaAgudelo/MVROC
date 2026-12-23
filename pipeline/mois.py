#!/usr/bin/env python3
"""Select MVROC Objects of Interest from the original observation list.

Stage: mois
Upstream: inputs/obs_sbn_X05_full.parquet, outputs/states/states.parquet
Downstream: periodograms, foldings, solutions (photometry via
mv.load_moi_photometry)

Usage (always from the pipeline/ directory):

    python mois.py "1981 US22"
    python mois.py 1981_US22
    python mois.py all

An object of the original list is a MOI when it meets the quality cuts.
For now the only cut is Nobs >= 100: at least 100 observations with that
provid in inputs/obs_sbn_X05_full.parquet. The object must also be present
in outputs/states/states.parquet. mois.parquet is rewritten on every `all`
run and keeps every original observation column of the selected objects.
"""

import os
import sys
import time

import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

import mvroc as mv

# ---------------------------------------------------------------------------
# MOI constants
# ---------------------------------------------------------------------------
MIN_NOBS = 100  # minimum observations of one provid
OUT_DIR = "outputs/mois"
RESULTS_PARQUET = f"{OUT_DIR}/mois.parquet"
LOG_FILE = f"{OUT_DIR}/mois.log"

# ---------------------------------------------------------------------------
# Selection helpers
# ---------------------------------------------------------------------------
def observation_counts(path):
    """Number of observations of every provid in the original list.

    Parameters
    ----------
    path : str
        Observation parquet, e.g. inputs/obs_sbn_X05_full.parquet.

    Returns
    -------
    DataFrame
        Columns provid, n_obs. Detections without provid are omitted.
        Sorted by n_obs, richest first.

    Examples
    --------
    >>> counts = observation_counts("inputs/obs_sbn_X05_full.parquet")
    >>> int(counts.loc[counts["provid"] == "1981 US22", "n_obs"].iloc[0])
    670
    """
    obs = pd.read_parquet(path, columns=["provid"])
    counts = (
        obs.dropna(subset=["provid"])
        .groupby("provid", sort=False)
        .size()
        .reset_index(name="n_obs")
        .sort_values(["n_obs", "provid"], ascending=[False, True])
        .reset_index(drop=True)
    )
    return counts

def states_provids(path):
    """Distinct provid_vro values already computed by the states stage.

    Parameters
    ----------
    path : str
        States parquet, e.g. outputs/states/states.parquet.

    Returns
    -------
    set of str
        Provids present in states.parquet.

    Examples
    --------
    >>> "1981 US22" in states_provids("outputs/states/states.parquet")
    True
    """
    table = pq.read_table(path, columns=["provid_vro"])
    values = pc.unique(table["provid_vro"]).to_pylist()
    return {str(v) for v in values if v is not None and str(v) != ""}

def mvroc_moi_asteroid(provid, n_obs, in_states):
    """Quality decision of one object.

    Parameters
    ----------
    provid : str
        Rubin designation.
    n_obs : int
        Observations of that provid in the original list.
    in_states : bool
        True if the object has rows in states.parquet.

    Returns
    -------
    dict
        provid, n_obs, in_states, selected. selected is True when
        n_obs >= MIN_NOBS and the object is in states.

    Examples
    --------
    >>> mvroc_moi_asteroid("1981 US22", 670, True)["selected"]
    True
    >>> mvroc_moi_asteroid("2026 DO29", 12, True)["selected"]
    False
    """
    selected = bool(in_states and n_obs >= MIN_NOBS)
    return {
        "provid": provid,
        "n_obs": int(n_obs),
        "in_states": bool(in_states),
        "selected": selected,
    }

def print_moi(row):
    """Print the MOI decision of one object.

    Parameters
    ----------
    row : dict-like
        Result of mvroc_moi_asteroid.

    Returns
    -------
    None

    Examples
    --------
    >>> print_moi({"provid": "1981 US22", "n_obs": 670, "in_states": True, "selected": True})
    ====================
    MOI of 1981 US22
    ====================
      n_obs: 670
      in states: yes
      selected: yes (Nobs >= 100)
    """
    print()
    print("====================")
    print(f"MOI of {row['provid']}")
    print("====================")
    print(f"  n_obs: {row['n_obs']}")
    print(f"  in states: {'yes' if row['in_states'] else 'no'}")
    if row["selected"]:
        print(f"  selected: yes (Nobs >= {MIN_NOBS})")
    elif not row["in_states"]:
        print("  selected: no (not in states.parquet)")
    else:
        print(f"  selected: no (Nobs < {MIN_NOBS})")

def write_mois_parquet(obs_path, provids, dest):
    """Write the original observations of the selected provids.

    Parameters
    ----------
    obs_path : str
        Original observation parquet.
    provids : sequence of str
        Selected MOI designations.
    dest : str
        Output parquet, e.g. outputs/mois/mois.parquet.

    Returns
    -------
    int
        Number of observation rows written.

    Examples
    --------
    >>> write_mois_parquet(
    ...     "inputs/obs_sbn_X05_full.parquet",
    ...     ["1981 US22"],
    ...     "outputs/mois/mois.parquet",
    ... )
    670
    """
    obs = pq.read_table(obs_path)
    selected = pa.array(list(provids), type=pa.string())
    moi = obs.filter(pc.is_in(obs["provid"], value_set=selected))
    tmp = dest + ".tmp"
    pq.write_table(moi, tmp)
    os.replace(tmp, dest)
    return moi.num_rows

# ---------------------------------------------------------------------------
# MOI driver
# ---------------------------------------------------------------------------
def mvroc_mois():
    """Select the MOI objects from the command line.

    Must be launched from the pipeline/ directory.

    Stage: mois
    Upstream: inputs/obs_sbn_X05_full.parquet, outputs/states/states.parquet
    Downstream: periodograms, foldings, solutions
    (photometry via mv.load_moi_photometry)

    Command-line
    ------------
    Exactly one positional argument:

    * provid - one Rubin designation, e.g. "1981 US22" or 1981_US22
      (underscores are turned into spaces). Prints the quality decision
      and does not rewrite mois.parquet.
    * all - every object of the original observation list. Rewrites
      outputs/mois/mois.parquet with the observations of the selected
      objects.

    Examples
    --------
    python mois.py "1981 US22"
    python mois.py all

    Inputs
    ------
    inputs/obs_sbn_X05_full.parquet
        Original Rubin observation list (provid and the other columns).
    outputs/states/states.parquet
        Objects already processed by states (provid_vro).

    Outputs
    -------
    outputs/mois/mois.parquet
        Observations of the selected objects, same columns as the
        original list. Rewritten on every `all` run.
    outputs/mois/mois.log
        Same text that is printed on screen (append mode).

    Returns
    -------
    None
        With all, prints the selection summary. With one provid, prints
        n_obs and whether the object is selected.
    """

    # --> Check command-line arguments.
    if len(sys.argv) != 2:
        print('Usage: python mois.py "<provid>" | python mois.py all')
        raise SystemExit(2)

    # --> Get the target provid.
    target = sys.argv[1].strip()
    if target.lower() != "all":
        target = target.replace("_", " ")

    # --> Check the upstream files.
    for path in (mv.OBSERVATIONS_PARQUET, mv.STATES_PARQUET):
        if not os.path.isfile(path):
            raise SystemExit(f"Missing upstream file: {path}")

    # --> Create the output directory and set up logging.
    os.makedirs(OUT_DIR, exist_ok=True)

    # --> Mirror all print() output to the log file and to the terminal.
    log = open(LOG_FILE, "a", encoding="utf-8")
    sys.stdout = mv.LogOutput(sys.__stdout__, log)

    print(f"Output: {OUT_DIR}")
    print(f"Log: {LOG_FILE}")
    t0 = time.perf_counter()

    # --> Count the observations of the original list.
    print(f"Reading {mv.OBSERVATIONS_PARQUET} ...")
    counts = observation_counts(mv.OBSERVATIONS_PARQUET)
    print(f"  {int(counts['n_obs'].sum()):,} detections, {len(counts):,} objects with provid")

    # --> Objects already present in states.
    print(f"Reading {mv.STATES_PARQUET} ...")
    in_states = states_provids(mv.STATES_PARQUET)
    print(f"  {len(in_states):,} objects in states")

    # --> Quality cut: Nobs >= MIN_NOBS, and the object is in states.
    decisions = [
        mvroc_moi_asteroid(
            row.provid,
            row.n_obs,
            row.provid in in_states,
        )
        for row in counts.itertuples(index=False)
    ]
    selected = [row for row in decisions if row["selected"]]

    # --> Single object: print its decision.
    if target.lower() != "all":
        match = [row for row in decisions if row["provid"] == target]
        if not match:
            raise SystemExit(f"Provid not found in observations: {target}")
        print_moi(match[0])
        print(f"Done in {(time.perf_counter() - t0) / 60.0:.1f} m -> {OUT_DIR}")
        return

    # --> Write the observations of the selected objects.
    print(f"Writing {RESULTS_PARQUET} ...")
    n_rows = write_mois_parquet(
        mv.OBSERVATIONS_PARQUET,
        [row["provid"] for row in selected],
        RESULTS_PARQUET,
    )
    print(f"  Wrote {n_rows:,} rows to {RESULTS_PARQUET}")

    # --> Catalogue summary.
    n_cut = sum(row["n_obs"] >= MIN_NOBS for row in decisions)
    n_no_states = sum(
        (row["n_obs"] >= MIN_NOBS) and (not row["in_states"]) for row in decisions
    )
    print()
    print("====================")
    print("MOI summary")
    print("====================")
    print(f"  Objects in the original list: {len(decisions):,}")
    print(f"  Nobs >= {MIN_NOBS}: {n_cut:,}")
    print(f"  Selected MOI: {len(selected):,}")
    print(f"  Nobs >= {MIN_NOBS} but not in states: {n_no_states:,}")
    print(f"  Observations written: {n_rows:,}")
    if selected:
        richest = selected[0]
        print(f"  Richest: {richest['provid']} (n_obs = {richest['n_obs']:,})")
    print(f"Done in {(time.perf_counter() - t0) / 60.0:.1f} m -> {OUT_DIR}")

if __name__ == "__main__":
    mvroc_mois()
