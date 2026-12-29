#!/usr/bin/env python3
"""MIC list from the human folding classification.

Stage: mics
Upstream: outputs/foldings/foldings_figures/.gallapp_multi,
outputs/foldings/foldings.csv, outputs/periodograms/periodograms.csv
Downstream: solutions

Usage (always from the pipeline/ directory):

    python mics_OI.py "1981 US22"
    python mics_OI.py 1981_US22
    python mics_OI.py all
    python mics_OI.py all force

A folding figure is a MIC when gallapp marked at least one panel
select-1 ... select-5. Panel 1 is the first foldings.csv row of that
provid (the large top panel); panel 2 is the next row, and so on.
A figure marked only j, only g, or only j and g is not a MIC.
A figure that also carries j or g still enters when it has a selected
panel; j and g do not choose the solution.
mics.csv is rewritten on every all run. No figure is written.
"""

import os
import sys
import time

import pandas as pd

import mvroc_common as mv

# ---------------------------------------------------------------------------
# MIC constants
# ---------------------------------------------------------------------------
SELECT_PANELS = ("1", "2", "3", "4", "5")  # gallapp select-1 ... select-5
SELECTION = "visual_folding"
OUT_DIR = "outputs/mics"
RESULTS_CSV = f"{OUT_DIR}/mics.csv"
LOG_FILE = f"{OUT_DIR}/mics.log"
GALLAPP_MULTI = "outputs/foldings/foldings_figures/.gallapp_multi"
FOLDINGS_CSV = "outputs/foldings/foldings.csv"
PERIODOGRAMS_CSV = "outputs/periodograms/periodograms.csv"
RESULTS_COLUMNS = [
    "provid",
    "n_obs",
    "n_solutions",
    "solutions",
    "periods_h",
    "p_rot_dem_h",
    "selection",
]

# ---------------------------------------------------------------------------
# Classification helpers
# ---------------------------------------------------------------------------
def provid_from_figure(name):
    """Rubin designation stored in a folding figure name.

    Parameters
    ----------
    name : str
        Figure file name, e.g. 1981_US22_folding.webp.

    Returns
    -------
    str
        Provid with spaces, e.g. 1981 US22.

    Examples
    --------
    >>> provid_from_figure("1981_US22_folding.webp")
    '1981 US22'
    """
    stem = str(name)
    if stem.endswith("_folding.webp"):
        stem = stem[: -len("_folding.webp")]
    return stem.replace("_", " ")

def selected_panels(classes):
    """Panel numbers marked select-1 ... select-5.

    Parameters
    ----------
    classes : str
        Comma-separated gallapp class ids, e.g. "1,2,6".

    Returns
    -------
    list of int
        Selected panels, in increasing order. Literature classes 6 and 7
        are ignored. A class string with only 6, only 7, or only 6 and 7
        returns an empty list, so that object is not a MIC. A class
        string that also marks a panel keeps that panel.

    Examples
    --------
    >>> selected_panels("1,2,6")
    [1, 2]
    >>> selected_panels("6")
    []
    >>> selected_panels("7")
    []
    >>> selected_panels("6,7")
    []
    """
    panels = []
    for token in str(classes).split(","):
        token = token.strip()
        if token in SELECT_PANELS:
            panels.append(int(token))
    return sorted(set(panels))

def read_gallapp_multi(path):
    """Human classification of the folding figures.

    Parameters
    ----------
    path : str
        Sidecar file, e.g. outputs/foldings/foldings_figures/.gallapp_multi.

    Returns
    -------
    DataFrame
        Columns provid, figure, classes.

    Examples
    --------
    >>> table = read_gallapp_multi(
    ...     "outputs/foldings/foldings_figures/.gallapp_multi"
    ... )
    >>> "provid" in table.columns
    True
    """
    rows = []
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            figure, classes = line.split("\t")
            rows.append(
                {
                    "provid": provid_from_figure(figure),
                    "figure": figure,
                    "classes": classes,
                }
            )
    return pd.DataFrame(rows, columns=["provid", "figure", "classes"])

def folding_panels(foldings, provid):
    """Folding rows of one provid, in figure-panel order.

    Parameters
    ----------
    foldings : DataFrame
        foldings.csv.
    provid : str
        Rubin designation.

    Returns
    -------
    DataFrame
        Rows of that provid, in the order they were written. The first
        row is panel 1.

    Examples
    --------
    >>> foldings = pd.read_csv("outputs/foldings/foldings.csv")
    >>> len(folding_panels(foldings, "1981 US22"))
    2
    """
    rows = foldings[foldings["provid"].astype(str) == str(provid)]
    return rows.reset_index(drop=True)

def mvroc_mic_asteroid(provid, classes, panels, n_obs, p_rot_dem_h):
    """MIC row of one visually selected asteroid.

    Parameters
    ----------
    provid : str
        Rubin designation.
    classes : str
        gallapp classes of the folding figure.
    panels : DataFrame
        folding_panels() rows of the provid.
    n_obs : int
        Observation count from periodograms.csv.
    p_rot_dem_h : float
        Democratic period from periodograms.csv.

    Returns
    -------
    dict or None
        mics.csv row, or None when no marked panel exists in foldings.csv.

    Examples
    --------
    >>> panels = pd.DataFrame({"p_rot_fold_h": [2.9377, 2.7662]})
    >>> row = mvroc_mic_asteroid("1981 US22", "1,2", panels, 670, 2.93766)
    >>> row["solutions"], row["n_solutions"]
    ('1/2', 2)
    """
    chosen = []
    for panel in selected_panels(classes):
        if panel < 1 or panel > len(panels):
            print(f"  skip panel {panel}: {provid} has {len(panels)} folding panels")
            continue
        period = float(panels.loc[panel - 1, "p_rot_fold_h"])
        chosen.append((panel, period))
    if not chosen:
        return None
    solutions = "/".join(str(panel) for panel, _period in chosen)
    periods = "/".join(f"{period:.6f}" for _panel, period in chosen)
    return {
        "provid": provid,
        "n_obs": int(n_obs),
        "n_solutions": len(chosen),
        "solutions": solutions,
        "periods_h": periods,
        "p_rot_dem_h": float(p_rot_dem_h),
        "selection": SELECTION,
    }

def print_mic(row):
    """Print the MIC decision of one object.

    Parameters
    ----------
    row : dict or None
        Result of mvroc_mic_asteroid. None means the object is not a MIC.

    Returns
    -------
    None

    Examples
    --------
    >>> print_mic({"provid": "1981 US22", "n_obs": 670, "n_solutions": 2,
    ...            "solutions": "1/2", "periods_h": "2.937700/2.766200",
    ...            "p_rot_dem_h": 2.937662, "selection": "visual_folding"})
    ====================
    MIC of 1981 US22
    ====================
      n_obs: 670
      solutions: 1/2
      periods_h: 2.937700/2.766200
      p_rot_dem_h: 2.937662
      selection: visual_folding
    """
    print()
    print("====================")
    provid = row["provid"] if row is not None else ""
    print(f"MIC of {provid}")
    print("====================")
    if row is None:
        print("  selected: no")
        return
    print(f"  n_obs: {row['n_obs']}")
    print(f"  solutions: {row['solutions']}")
    print(f"  periods_h: {row['periods_h']}")
    print(f"  p_rot_dem_h: {row['p_rot_dem_h']}")
    print(f"  selection: {row['selection']}")

# ---------------------------------------------------------------------------
# MIC driver
# ---------------------------------------------------------------------------
def mvroc_mics_OI():
    """Build the MIC list from the human folding classification.

    Must be launched from the pipeline/ directory.

    Stage: mics
    Upstream: outputs/foldings/foldings_figures/.gallapp_multi,
    outputs/foldings/foldings.csv, outputs/periodograms/periodograms.csv
    Downstream: solutions

    Command-line
    ------------
    Exactly one positional argument:

    * provid - one Rubin designation, e.g. "1981 US22" or 1981_US22.
      Prints the MIC decision and does not rewrite mics.csv.
    * all - every classified folding figure. Rewrites outputs/mics/mics.csv.
    * force - accepted with one provid or with all. `all` already
      rewrites mics.csv.

    Examples
    --------
    python mics_OI.py "1981 US22"
    python mics_OI.py all
    python mics_OI.py all force

    Inputs
    ------
    outputs/foldings/foldings_figures/.gallapp_multi
        Human classes of each folding figure.
    outputs/foldings/foldings.csv
        Folded period of every plotted panel.
    outputs/periodograms/periodograms.csv
        n_obs and p_rot_dem_h of each MOI asteroid.

    Outputs
    -------
    outputs/mics/mics.csv
        One row per visually selected asteroid. Rewritten on every all run.
    outputs/mics/mics.log
        Same text that is printed on screen (append mode).

    Returns
    -------
    None
        With all, prints the selection summary. With one provid, prints
        the MIC row or that the object was not selected.
    """

    # --> Check command-line arguments.
    parsed = mv.read_provid_cli([arg.strip() for arg in sys.argv[1:]])
    if parsed is None:
        print(
            'Usage: python mics_OI.py "<provid>" | python mics_OI.py all | '
            "python mics_OI.py all force"
        )
        raise SystemExit(2)
    target, force = parsed

    # --> Get the target provid.
    if target.lower() != "all":
        target = target.replace("_", " ")

    # --> Check the upstream files.
    for path in (GALLAPP_MULTI, FOLDINGS_CSV, PERIODOGRAMS_CSV):
        if not os.path.isfile(path):
            raise SystemExit(f"Missing upstream file: {path}")

    # --> Create the output directory and set up logging.
    os.makedirs(OUT_DIR, exist_ok=True)
    log = open(LOG_FILE, "a", encoding="utf-8")
    sys.stdout = mv.LogOutput(sys.__stdout__, log)

    print(f"Output: {OUT_DIR}")
    print(f"Log: {LOG_FILE}")
    if force:
        print("force: the MIC list is recomputed")
    t0 = time.perf_counter()

    # --> Read the classification and the upstream tables.
    print(f"Reading {GALLAPP_MULTI} ...")
    classified = read_gallapp_multi(GALLAPP_MULTI)
    print(f"  {len(classified):,} classified folding figures")
    print(f"Reading {FOLDINGS_CSV} ...")
    foldings = pd.read_csv(FOLDINGS_CSV)
    foldings["provid"] = foldings["provid"].astype(str).str.strip()
    print(f"  {len(foldings):,} folding rows, {foldings['provid'].nunique():,} objects")
    print(f"Reading {PERIODOGRAMS_CSV} ...")
    periodograms = pd.read_csv(PERIODOGRAMS_CSV)
    periodograms["provid"] = periodograms["provid"].astype(str).str.strip()
    periodograms = periodograms.drop_duplicates("provid", keep="last")
    periodograms = periodograms.set_index("provid")
    print(f"  {len(periodograms):,} periodogram objects")

    # --> Single object: print its decision.
    if target.lower() != "all":
        match = classified[classified["provid"] == target]
        if match.empty:
            raise SystemExit(f"Provid not found in {GALLAPP_MULTI}: {target}")
        classes = str(match.iloc[-1]["classes"])
        panels = folding_panels(foldings, target)
        if target not in periodograms.index:
            raise SystemExit(f"Provid not found in {PERIODOGRAMS_CSV}: {target}")
        info = periodograms.loc[target]
        row = None
        if selected_panels(classes):
            row = mvroc_mic_asteroid(
                target,
                classes,
                panels,
                info["n_obs"],
                info["p_rot_dem_h"],
            )
        if row is None:
            print()
            print("====================")
            print(f"MIC of {target}")
            print("====================")
            print(f"  classes: {classes}")
            print("  selected: no")
        else:
            print_mic(row)
        print(f"Done in {(time.perf_counter() - t0) / 60.0:.1f} m -> {OUT_DIR}")
        return

    # --> Catalogue selection: at least one select-1 ... select-5 panel.
    # Figures marked only j, only g, or only j and g stay out.
    # Figures that also carry j or g still enter when a panel is selected.
    rows = []
    n_literature = 0
    n_missing = 0
    for item in classified.itertuples(index=False):
        panels_marked = selected_panels(item.classes)
        if not panels_marked:
            n_literature += 1
            continue
        if item.provid not in periodograms.index:
            print(f"  skip {item.provid}: not in periodograms.csv")
            n_missing += 1
            continue
        panels = folding_panels(foldings, item.provid)
        if panels.empty:
            print(f"  skip {item.provid}: not in foldings.csv")
            n_missing += 1
            continue
        info = periodograms.loc[item.provid]
        row = mvroc_mic_asteroid(
            item.provid,
            item.classes,
            panels,
            info["n_obs"],
            info["p_rot_dem_h"],
        )
        if row is None:
            print(f"  skip {item.provid}: no marked panel in foldings.csv")
            n_missing += 1
            continue
        rows.append(row)

    # --> Rewrite the MIC list.
    result = pd.DataFrame(rows, columns=RESULTS_COLUMNS)
    result.to_csv(RESULTS_CSV, index=False)
    print(f"  Wrote {len(result):,} rows to {RESULTS_CSV}")

    print()
    print("====================")
    print("MIC summary")
    print("====================")
    print(f"  Classified figures: {len(classified):,}")
    print(f"  Literature only (no select-1..5): {n_literature:,}")
    print(f"  Selected MIC: {len(result):,}")
    print(f"  Marked but missing folding or periodogram data: {n_missing:,}")
    if len(result):
        print(f"  Solutions kept: {int(result['n_solutions'].sum()):,}")
    print(f"Done in {(time.perf_counter() - t0) / 60.0:.1f} m -> {OUT_DIR}")

if __name__ == "__main__":
    mvroc_mics_OI()
