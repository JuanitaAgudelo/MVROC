#!/usr/bin/env python3
"""Classify the orbital population of every cross-matched Rubin object.

Stage: classification
Upstream: outputs/orbits/orbits.csv
Downstream: states (states.py reads the epoch and elements from orbits.csv)

Usage (always from the pipeline/ directory):

    python classification.py "1981 US22"
    python classification.py 1981_US22
    python classification.py all
    python classification.py all force

The stage assigns one orbital class to each provid_vro in orbits.csv. Objects
with missing orbital elements are retained as NO_DATA. No observation-count
cut is applied. `force` reclassifies objects already in classification.csv
and replaces their rows. `all force` rewrites classification.csv.
"""

import os
import sys
import time

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import mvroc_common as mv

# ---------------------------------------------------------------------------
# Classification constants
# ---------------------------------------------------------------------------
OUT_DIR = "outputs/classification"
FIG_DIR = f"{OUT_DIR}/classification_figures"
RESULTS_CSV = f"{OUT_DIR}/classification.csv"
LOG_FILE = f"{OUT_DIR}/classification.log"
FIGURE_FILE = f"{FIG_DIR}/orbital_distribution.webp"
UPSTREAM_CSV = mv.ORBITS_CSV

ORBIT_COLUMNS = [
    "provid_vro",
    "provid_mpc",
    "permid",
    "epoch_tdb",
    "a",
    "e",
    "q",
    "incl",
    "node",
    "peri",
    "M",
]
RESULTS_COLUMNS = ["provid_vro", "orbit_class"]

CLASS_ORDER = [
    "IEO", "ATE", "APO", "AMO", "MCA",
    "IMB", "MBA", "OMB", "TJN", "CEN", "TNO",
    "AST", "PAA", "HYA", "REVIEW",
]

# --> Use publication-friendly labels while preserving standard class codes
#     in the output CSV.
CLASS_DISPLAY = {
    "IEO": "IEO (NEAs)",
    "ATE": "ATE (NEAs)",
    "APO": "APO (NEAs)",
    "AMO": "AMO (NEAs)",
    "REVIEW": "REVIEW",
}
# ---------------------------------------------------------------------------
# Orbital classification
# ---------------------------------------------------------------------------
def classify_orbit(a, e, q):
    """Return the orbital class from the osculating elements a, e and q.

    Parameters
    ----------
    a : float
        Semimajor axis in astronomical units.
    e : float
        Orbital eccentricity.
    q : float
        Perihelion distance in astronomical units.

    Returns
    -------
    str
        Orbital class code, NO_DATA or REVIEW.

    Examples
    --------
    >>> classify_orbit(2.5, 0.1, 2.25)
    'MBA'
    >>> classify_orbit(float("nan"), float("nan"), float("nan"))
    'NO_DATA'
    >>> classify_orbit(-2.0, 1.5, 1.0)
    'HYA'
    """
    if pd.isna(a) or pd.isna(e) or pd.isna(q):
        return "NO_DATA"

    a, e, q = float(a), float(e), float(q)
    if not np.isfinite(a) or not np.isfinite(e) or not np.isfinite(q):
        return "REVIEW"

    # --> Handle non-elliptic orbits before the elliptic-orbit validity checks.
    if e < 0:
        return "REVIEW"
    if e > 1:
        return "HYA"
    if np.isclose(e, 1.0, atol=1e-10, rtol=0):
        return "PAA"

    if a <= 0 or q < 0:
        return "REVIEW"

    Q = a * (1 + e)

    # --> Apply the orbital-class boundaries used in the analysis notebook.
    if Q < 0.983:
        return "IEO"
    elif a < 1.0 and Q > 0.983:
        return "ATE"
    elif a > 1.0 and q < 1.017:
        return "APO"
    elif 1.017 < q < 1.3:
        return "AMO"
    elif 1.3 < q < 1.666 and a < 3.2:
        return "MCA"
    elif a < 2.0 and q > 1.666:
        return "IMB"
    elif 2.0 < a < 3.2 and q > 1.666:
        return "MBA"
    elif 3.2 < a < 4.6:
        return "OMB"
    elif 4.6 < a < 5.5 and e < 0.3:
        return "TJN"
    elif 5.5 < a < 30.1:
        return "CEN"
    elif a > 30.1:
        return "TNO"

    return "AST"


def classify_orbits(orbits):
    """Add aphelion distance Q and orbital class to an orbits table.

    Parameters
    ----------
    orbits : pandas.DataFrame
        Rows from outputs/orbits/orbits.csv. Must contain the columns listed
        in ORBIT_COLUMNS, including a, e and q.

    Returns
    -------
    pandas.DataFrame
        Copy of the input table with two additional columns: Q (au) and
        orbit_class. Rows with missing elements are retained as NO_DATA.
        The classification CSV stores provid_vro and orbit_class; the
        elements stay in orbits.csv.

    Examples
    --------
    >>> sample = pd.DataFrame({"a": [2.5], "e": [0.1], "q": [2.25]})
    >>> classify_orbits(sample)["orbit_class"].iloc[0]
    'MBA'
    """
    classified = orbits.copy()

    # --> Convert the three classification elements to numeric values.
    for column in ["a", "e", "q"]:
        classified[column] = pd.to_numeric(classified[column], errors="coerce")

    # --> Calculate aphelion only for elliptic orbits.
    elliptic = (
        (classified["a"] > 0)
        & (classified["e"] >= 0)
        & (classified["e"] < 1)
    )
    classified["Q"] = np.nan
    classified.loc[elliptic, "Q"] = (
        classified.loc[elliptic, "a"]
        * (1 + classified.loc[elliptic, "e"])
    )

    # --> Classify every row; apply no observation-count cut.
    classified["orbit_class"] = [
        classify_orbit(a, e, q)
        for a, e, q in zip(classified["a"], classified["e"], classified["q"])
    ]
    return classified


def unique_orbital_objects(classified):
    """Return one row per physical MPC object represented in the catalogue.

    orbits.csv is keyed by provid_vro, so two Rubin designations can refer to
    the same physical asteroid. Use the MPC designation when available,
    otherwise the permanent number; fall back to provid_vro only if both are
    missing. This prevents Rubin aliases from being counted twice in the
    population histogram while preserving every provid_vro in classification.csv.

    Parameters
    ----------
    classified : pandas.DataFrame
        Classification table containing provid_vro, provid_mpc, permid and
        orbit_class.

    Returns
    -------
    pandas.DataFrame
        Copy with one representative row per physical MPC object. Raises
        ValueError if aliases of one object have inconsistent orbital classes.

    Examples
    --------
    >>> sample = pd.DataFrame({"provid_vro": ["A", "B", "C"],
    ...     "provid_mpc": ["MPC-1", "MPC-1", "MPC-2"],
    ...     "permid": [1, 1, None], "orbit_class": ["MBA", "MBA", "IEO"]})
    >>> len(unique_orbital_objects(sample))
    2
    """
    table = classified.copy()
    physical_id = pd.Series(index=table.index, dtype="string")

    # --> Prefer the canonical MPC designation, shared by Rubin aliases.
    mpc_names = table["provid_mpc"].astype("string").str.strip()
    has_mpc = (
        mpc_names.notna()
        & mpc_names.ne("")
        & mpc_names.str.lower().ne("nan")
    )
    physical_id.loc[has_mpc] = "mpc:" + mpc_names.loc[has_mpc]

    # --> Fall back to the permanent number if the MPC designation is absent.
    numbered = physical_id.isna() & table["permid"].notna()
    physical_id.loc[numbered] = (
        "permid:" + table.loc[numbered, "permid"].astype("Int64").astype(str)
    )

    # --> Keep a VRO-specific key only if no MPC identifier is available.
    unkeyed = physical_id.isna()
    physical_id.loc[unkeyed] = "vro:" + table.loc[unkeyed, "provid_vro"].astype("string")

    # --> Do not silently merge aliases that received different orbital classes.
    classes_per_object = table.assign(_physical_id=physical_id).groupby(
        "_physical_id"
    )["orbit_class"].nunique(dropna=False)
    inconsistent = classes_per_object[classes_per_object > 1]
    if not inconsistent.empty:
        raise ValueError(
            "Different orbital classes found for aliases of the same MPC object: "
            f"{inconsistent.index.tolist()[:10]}"
        )

    return table.assign(_physical_id=physical_id).drop_duplicates(
        subset="_physical_id"
    ).drop(columns="_physical_id")


def print_classification(row):
    """Print the classification of one Rubin designation.

    Parameters
    ----------
    row : pandas.Series
        One row with the orbits.csv elements and the orbit_class.

    Returns
    -------
    None
        Writes the designation, orbital elements and class to stdout.

    Examples
    --------
    >>> from contextlib import redirect_stdout
    >>> from io import StringIO
    >>> row = pd.Series({"provid_vro": "TEST", "provid_mpc": "(1) Ceres",
    ...                   "a": 2.5, "e": 0.1, "q": 2.25, "Q": 2.75,
    ...                   "orbit_class": "MBA"})
    >>> output = StringIO()
    >>> with redirect_stdout(output):
    ...     print_classification(row)
    >>> "orbit_class: MBA" in output.getvalue()
    True
    """
    print()
    print("====================")
    print(f"Orbital classification of {row['provid_vro']}")
    print("====================")
    print(f"  provid_mpc : {row['provid_mpc']}")
    print(f"  a          : {row['a']}")
    print(f"  e          : {row['e']}")
    print(f"  q          : {row['q']}")
    print(f"  Q          : {row['Q']}")
    print(f"  orbit_class: {row['orbit_class']}")

# ---------------------------------------------------------------------------
# Plot
# ---------------------------------------------------------------------------
def mvroc_classification_plot(classified):
    """Plot the catalogue distribution of orbital classes.

    Parameters
    ----------
    classified : pandas.DataFrame
        Classification table with provid_vro, provid_mpc, permid and
        orbit_class. Rubin aliases are deduplicated by physical MPC object.

    Returns
    -------
    pandas.Series
        Number of unique physical objects in each plotted class. NO_DATA
        is left out of the figure and reported by the driver.

    Examples
    --------
    >>> sample = pd.DataFrame({"provid_vro": ["A", "B", "C"],
    ...     "provid_mpc": ["MPC-1", "MPC-1", "MPC-2"],
    ...     "permid": [1, 1, 2], "orbit_class": ["MBA", "MBA", "IEO"]})
    >>> int(mvroc_classification_plot(sample).loc["MBA"])
    1
    """
    # --> Count physical objects, not repeated Rubin aliases.
    #     NO_DATA stays in the catalogue report and out of the histogram.
    objects = unique_orbital_objects(classified)
    plotted = objects[objects["orbit_class"] != "NO_DATA"]
    counts = (
        plotted["orbit_class"]
        .value_counts()
        .reindex(CLASS_ORDER, fill_value=0)
    )
    counts_plot = counts[counts > 0]

    fig, ax = plt.subplots(figsize=(11, 6))
    x_positions = np.arange(len(counts_plot))
    bars = ax.bar(
        x_positions,
        counts_plot.values,
        color="steelblue",
        edgecolor="black",
        width=0.7,
    )

    # --> Expand NEA subclasses in the plot labels; keep CSV class codes unchanged.
    tick_labels = [CLASS_DISPLAY.get(code, code) for code in counts_plot.index]
    ax.set_xticks(x_positions)
    ax.set_xticklabels(tick_labels, rotation=45, ha="right")

    ax.set_yscale("log")
    ax.set_xlabel("Orbital class")
    ax.set_ylabel("Number of unique objects (log scale)")
    ax.set_title("Orbital Distribution of Unique MPC Objects")
    ax.grid(axis="y", which="both", linestyle="--", alpha=0.3)
    ax.set_axisbelow(True)
    ax.set_ylim(0.8, counts_plot.max() * 3)

    # --> Annotate each bar with its object count.
    for bar, value in zip(bars, counts_plot.values):
        ax.annotate(
            f"{value:,}",
            xy=(bar.get_x() + bar.get_width() / 2, value),
            xytext=(0, 4),
            textcoords="offset points",
            ha="center",
            va="bottom",
            fontsize=9,
        )

    fig.tight_layout()
    mv.save_figure(fig, FIGURE_FILE)
    return counts

# ---------------------------------------------------------------------------
# Classification driver
# ---------------------------------------------------------------------------
def mvroc_classification():
    """Classify one Rubin designation or the complete orbits catalogue.

    Must be launched from the pipeline/ directory.
    Stage: classification
    Upstream: outputs/orbits/orbits.csv
    Downstream: states (states.py reads the epoch and elements from orbits.csv)

    Command-line
    ------------
    Exactly one positional argument:

    * provid - one Rubin designation, e.g. "1981 US22" or 1981_US22
    * all - classify every provid_vro in orbits.csv
    * force - reclassify objects already in classification.csv and replace
      their rows. With all, classification.csv is rewritten.

    Examples
    --------
    python classification.py "1981 US22"
    python classification.py 1981_US22
    python classification.py "1981 US22" force
    python classification.py all
    python classification.py all force

    Inputs
    ------
    outputs/orbits/orbits.csv
        One row per provid_vro, with the MPCORB elements a, e, q and the
        remaining orbit metadata. Rows without an MPC orbit have empty
        elements and are kept as NO_DATA.

    Outputs
    -------
    outputs/classification/classification.csv
        One appended row per provid_vro: provid_vro and orbit_class.
        Orbital elements stay in outputs/orbits/orbits.csv.
    outputs/classification/classification_figures/orbital_distribution.webp
        Catalogue histogram of the orbital classes, generated with the
        all argument. NO_DATA is omitted from the figure.
    outputs/classification/classification.log
        Same text printed on screen.

    Returns
    -------
    None
        Writes the classification products and prints either one object's
        class or the catalogue-wide class counts.
    """
    # --> Check command-line arguments.
    parsed = mv.read_provid_cli([arg.strip() for arg in sys.argv[1:]])
    if parsed is None:
        print(
            'Usage: python classification.py "<provid>" | '
            "python classification.py all | python classification.py all force"
        )
        raise SystemExit(2)
    target, force = parsed

    # --> Get the target provid.
    if target.lower() != "all":
        target = target.replace("_", " ")

    # --> Check that the upstream orbit catalogue exists.
    if not os.path.isfile(UPSTREAM_CSV):
        raise SystemExit(f"Missing upstream file: {UPSTREAM_CSV}. Run orbits.py first.")

    # --> Create this stage's output directories and initialize logging.
    os.makedirs(OUT_DIR, exist_ok=True)
    os.makedirs(FIG_DIR, exist_ok=True)
    log = open(LOG_FILE, "a", encoding="utf-8")
    sys.stdout = mv.LogOutput(sys.__stdout__, log)

    # --> Create the results CSV, or let all force rewrite a different header.
    mv.prepare_results_csv(
        RESULTS_CSV, RESULTS_COLUMNS, rebuild=force and target.lower() == "all"
    )

    print(f"Input: {UPSTREAM_CSV}")
    print(f"Output: {RESULTS_CSV}")
    print(f"Log: {LOG_FILE}")
    t0 = time.perf_counter()

    # --> Read the exact upstream product from orbits.py.
    orbits = pd.read_csv(
        UPSTREAM_CSV,
        dtype={
            "provid_vro": "string",
            "provid_mpc": "string",
            "permid": "Int64",
        },
    )
    missing_columns = [column for column in ORBIT_COLUMNS if column not in orbits.columns]
    if missing_columns:
        raise SystemExit(
            f"Unexpected schema in {UPSTREAM_CSV}; missing columns: {missing_columns}"
        )

    # --> Keep one row per Rubin designation, including rows without orbit data.
    orbits = orbits.dropna(subset=["provid_vro"]).copy()
    if orbits.empty:
        raise SystemExit(f"No objects found in {UPSTREAM_CSV}")
    if orbits["provid_vro"].duplicated().any():
        raise SystemExit(
            f"Duplicate provid_vro values found in {UPSTREAM_CSV}. "
            "Resolve them before classification."
        )

    # --> Select either the requested provid or the complete upstream catalogue.
    if target.lower() != "all":
        orbits = orbits[orbits["provid_vro"] == target]
        if orbits.empty:
            raise SystemExit(f"Provid not found in {UPSTREAM_CSV}: {target}")

    # --> Skip designations already classified, unless force repeats them.
    done = mv.provids_in_outputs(RESULTS_CSV, "provid_vro")
    if force:
        todo = orbits
    else:
        todo = orbits[~orbits["provid_vro"].isin(done)]
    print(f"Objects selected: {len(orbits):,}")
    print(f"Objects to classify: {len(todo):,}")
    print(f"Already classified: {len(orbits) - len(todo):,}")
    if force:
        print("force: objects already in classification.csv are recomputed")

    # --> If a single provid was already processed, print its saved result.
    if todo.empty and target.lower() != "all":
        previous = pd.read_csv(RESULTS_CSV, dtype={"provid_vro": "string"})
        row = classify_orbits(orbits).iloc[0]
        row["orbit_class"] = previous.loc[
            previous["provid_vro"] == target, "orbit_class"
        ].iloc[0]
        print_classification(row)
        print(f"Already in {RESULTS_CSV}")
        print(f"Done in {(time.perf_counter() - t0) / 60.0:.1f} m -> {OUT_DIR}")
        return

    # --> Classify new rows. force replaces previous rows.
    if not todo.empty:
        new_rows = classify_orbits(todo)
        if force and target.lower() == "all":
            new_rows[RESULTS_COLUMNS].to_csv(RESULTS_CSV, index=False)
            print(f"Wrote {len(new_rows):,} rows to {RESULTS_CSV}")
        elif force:
            mv.replace_provid_rows(
                RESULTS_CSV,
                new_rows["provid_vro"],
                new_rows,
                RESULTS_COLUMNS,
                column="provid_vro",
            )
            print(f"Replaced {len(new_rows):,} rows in {RESULTS_CSV}")
        else:
            new_rows[RESULTS_COLUMNS].to_csv(
                RESULTS_CSV,
                mode="a",
                header=False,
                index=False,
            )
            print(f"Appended {len(new_rows):,} rows to {RESULTS_CSV}")

    # --> A single-provid run prints its row; the all run makes a catalogue plot.
    if target.lower() != "all":
        print_classification(new_rows.iloc[0])
        print(f"Done in {(time.perf_counter() - t0) / 60.0:.1f} m -> {OUT_DIR}")
        return

    # --> Build the histogram from classification.csv joined to orbits.csv.
    classified = pd.read_csv(RESULTS_CSV, dtype={"provid_vro": "string"})
    if classified.empty:
        raise SystemExit(f"No classified objects found in {RESULTS_CSV}")
    orbit_table = pd.read_csv(
        UPSTREAM_CSV,
        dtype={
            "provid_vro": "string",
            "provid_mpc": "string",
            "permid": "Int64",
        },
    )
    classified = classified.merge(
        orbit_table,
        on="provid_vro",
        how="left",
    )
    counts = mvroc_classification_plot(classified)

    print()
    print("====================")
    print("Orbital classification summary")
    print("====================")
    objects = unique_orbital_objects(classified)
    n_no_data = int((objects["orbit_class"] == "NO_DATA").sum())
    print(f"Rubin designations: {len(classified):,}")
    print(f"Unique physical objects: {len(objects):,}")
    print("\nUnique objects per class:")
    print(counts.to_string())
    print(f"\nTotal in the histogram: {counts.sum():,}")
    print(f"NO_DATA (missing orbital elements): {n_no_data:,}")
    print(f"Figure: {FIGURE_FILE}")
    print(f"Done in {(time.perf_counter() - t0) / 60.0:.1f} m -> {OUT_DIR}")


if __name__ == "__main__":
    mvroc_classification()
