#!/usr/bin/env python3
"""Back-propagation of the manual solution classification.

Stage: remics
Upstream: outputs/solutions/solutions.csv,
outputs/solutions/solutions_figures/.gallapp_multi,
outputs/solutions/solutions_figures/.gallapp_classes,
outputs/mics/mics.csv, solution folding data
Downstream: taxonomies

Usage (always from the pipeline/ directory):

    python remics_OI.py all
    python remics_OI.py all force

Each solution figure was classified by hand. The class ids are stored in
outputs/solutions/solutions_figures/.gallapp_multi and the id-to-letter
map is outputs/solutions/solutions_figures/.gallapp_classes.

A solution marked excluded (e) leaves the science set:
solutions.csv loses that row, its solution figure is deleted, and its
folding data file is deleted when it exists. A shapefit figure of that
solution is deleted when it exists. If every solution of an asteroid is
excluded, the asteroid leaves mics.csv. If only some solutions are
excluded, mics.csv keeps the asteroid and drops those solution ids.
The excluded lines are then removed from .gallapp_multi, so a later run
does not exclude a different curve.

remics.csv stores the solutions that remain after the exclusion, with
the class letters, the quality score Q and the use band. A solution
marked e is left out of remics.csv. Q follows tmp/classes.md.
"""

import os
import sys
import time

import numpy as np
import pandas as pd

import mvroc_common as mv

# ---------------------------------------------------------------------------
# Remics constants
# ---------------------------------------------------------------------------
OUT_DIR = "outputs/remics"
RESULTS_CSV = f"{OUT_DIR}/remics.csv"
LOG_FILE = f"{OUT_DIR}/remics.log"
MICS_CSV = "outputs/mics/mics.csv"
SOLUTIONS_CSV = "outputs/solutions/solutions.csv"
SOLUTION_FIG_DIR = "outputs/solutions/solutions_figures"
SOLUTION_DATA_DIR = "outputs/solutions/solutions_data"
SHAPEFITS_FIG_DIR = "outputs/shapefits/shapefits_figures"
FOLDING_DATA_DIR = "outputs/foldings/foldings_data"
GALLAPP_MULTI = f"{SOLUTION_FIG_DIR}/.gallapp_multi"
GALLAPP_CLASSES = f"{SOLUTION_FIG_DIR}/.gallapp_classes"
GALLAPP_BACKUP = f"{SOLUTION_FIG_DIR}/.gallapp_multi.pre_remics"
CLASS_ORDER = ("e", "u", "r", "c", "n", "s", "d", "p", "x", "a", "h", "j", "g")
SCORING_SKIP = {"e", "j", "g", "c", "p", "r", "d"}
PHASE_BINS = 20
N_REF = 100.0
RESULTS_COLUMNS = ["provid", "solution_id", "classes", "Q", "band"]

# ---------------------------------------------------------------------------
# Classification
# ---------------------------------------------------------------------------
def read_class_map(path):
    """Gallapp id -> class letter.

    Parameters
    ----------
    path : str
        Class list, e.g. outputs/solutions/solutions_figures/.gallapp_classes.

    Returns
    -------
    dict
        Class id as text -> letter.

    Examples
    --------
    >>> read_class_map("outputs/solutions/solutions_figures/.gallapp_classes")["1"]
    'e'
    """
    mapping = {}
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            parts = line.strip().split("\t")
            if len(parts) < 3:
                continue
            mapping[parts[0].strip()] = parts[2].strip()
    return mapping


def figure_name(provid, solution_id):
    """Solution figure name of one retained solution.

    Parameters
    ----------
    provid : str
        Rubin designation.
    solution_id : int
        Solution number, the folding panel that was selected.

    Returns
    -------
    str
        File name, e.g. 1981_US22_S1_solution.webp.

    Examples
    --------
    >>> figure_name("1981 US22", 1)
    '1981_US22_S1_solution.webp'
    """
    return f"{mv.slug(provid)}_S{int(solution_id)}_solution.webp"


def read_gallapp_multi(path, class_map):
    """Manual classes of the solution figures.

    Parameters
    ----------
    path : str
        Sidecar file.
    class_map : dict
        Gallapp id -> letter.

    Returns
    -------
    dict
        Figure name -> list of class letters, in the order they were stored.

    Examples
    --------
    >>> classes = read_gallapp_multi(
    ...     "outputs/solutions/solutions_figures/.gallapp_multi",
    ...     read_class_map("outputs/solutions/solutions_figures/.gallapp_classes"),
    ... )
    >>> isinstance(classes, dict)
    True
    """
    classified = {}
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            figure, _, raw = line.partition("\t")
            letters = []
            for token in raw.split(","):
                token = token.strip()
                if not token:
                    continue
                letter = class_map.get(token, token if token in CLASS_ORDER else "")
                if letter and letter not in letters:
                    letters.append(letter)
            classified[figure] = letters
    return classified


def class_string(letters):
    """Class letters in the order of the classification table.

    Parameters
    ----------
    letters : iterable of str
        Class letters of one solution.

    Returns
    -------
    str
        Letters separated by comma and space, e.g. "s, d, p, a".
        An excluded solution is stored as "e".

    Examples
    --------
    >>> class_string(["a", "p", "s", "d"])
    's, d, p, a'
    >>> class_string(["e", "j"])
    'e'
    """
    present = set(letters)
    if "e" in present:
        return "e"
    if "u" in present and "c" in present:
        present.discard("c")
    ordered = [letter for letter in CLASS_ORDER if letter in present]
    return ", ".join(ordered)


def scoring_letters(letters):
    """Letters that enter the quality score.

    Parameters
    ----------
    letters : iterable of str
        Class letters of one solution.

    Returns
    -------
    set of str
        Scientific classes and literature marks. excluded is removed.
        clean-fold is removed when uncertain is also present.

    Examples
    --------
    >>> sorted(scoring_letters(["c", "u", "j"]))
    ['j', 'u']
    """
    present = set(letters)
    present.discard("e")
    if "u" in present and "c" in present:
        present.discard("c")
    return present


# ---------------------------------------------------------------------------
# Fold measurements and quality
# ---------------------------------------------------------------------------
def phase_path(provid, solution_id):
    """Folding table used to measure the phase coverage and the point count.

    Parameters
    ----------
    provid : str
        Rubin designation.
    solution_id : int
        Solution number.

    Returns
    -------
    str
        solutions_data path when that file exists, otherwise the folding
        panel file with the same solution number. Empty when neither exists.
    """
    slug = mv.slug(provid)
    solution_file = f"{SOLUTION_DATA_DIR}/{slug}_S{int(solution_id)}_folding.csv"
    if os.path.isfile(solution_file):
        return solution_file
    panel_file = f"{FOLDING_DATA_DIR}/{slug}_P{int(solution_id)}_folding.csv"
    if os.path.isfile(panel_file):
        return panel_file
    return ""


def fold_measurements(provid, solution_id, solution_row):
    """Point count, missing-phase fraction and amplitude ratio of one solution.

    Parameters
    ----------
    provid : str
        Rubin designation.
    solution_id : int
        Solution number.
    solution_row : pandas.Series
        solutions.csv row, with amp_ratio and the band counts.

    Returns
    -------
    tuple
        n_points, f_miss, amp_ratio. f_miss is NaN when no phase table exists.
    """
    path = phase_path(provid, solution_id)
    amp_ratio = pd.to_numeric(solution_row.get("amp_ratio"), errors="coerce")
    if path:
        table = pd.read_csv(path, usecols=["phase"])
        phase = np.mod(pd.to_numeric(table["phase"], errors="coerce").to_numpy(dtype=float), 1.0)
        phase = phase[np.isfinite(phase)]
        n_points = int(len(phase))
        if n_points == 0:
            f_miss = np.nan
        else:
            bins = np.zeros(PHASE_BINS, dtype=bool)
            index = np.minimum((phase * PHASE_BINS).astype(int), PHASE_BINS - 1)
            bins[index] = True
            f_miss = 1.0 - float(bins.mean())
        return n_points, f_miss, amp_ratio

    n_points = 0
    for column in solution_row.index:
        if str(column).startswith("n_obs_"):
            value = pd.to_numeric(solution_row[column], errors="coerce")
            if np.isfinite(value):
                n_points += int(value)
    return n_points, np.nan, amp_ratio


def quality_score(letters, f_miss, n_points, amp_ratio):
    """Quality score Q of one classified solution.

    Parameters
    ----------
    letters : iterable of str
        Class letters.
    f_miss : float
        Fraction of phase bins with no data.
    n_points : int
        Number of points in the fold.
    amp_ratio : float
        Amplitude divided by the residual scatter.

    Returns
    -------
    float
        Q in [1, 9], or NaN when the solution is excluded, unclassified,
        or missing a measurement required by its classes.

    Examples
    --------
    >>> quality_score(["c"], 0.0, 300, 8.0)
    1.25
    """
    codes = scoring_letters(letters)
    if "e" in set(letters) or not (codes - {"j", "g"}):
        return np.nan

    q = 1.0
    if "c" not in codes:
        q += 1.0
    weights = {"h": -1.0, "s": 1.0, "x": 1.0, "n": 2.0, "a": 2.0, "u": 5.0}
    for letter in codes:
        q += weights.get(letter, 0.0)

    if "p" in codes:
        if not np.isfinite(f_miss):
            return np.nan
        q += 4.0 * float(f_miss)

    w_d = 0.0
    if "d" in codes:
        if n_points <= 0:
            return np.nan
        w_d = 2.0 * N_REF / float(n_points)
    if "r" in codes and "d" in codes:
        q += max(2.0, w_d)
    elif "r" in codes:
        q += 2.0
    elif "d" in codes:
        q += w_d

    if np.isfinite(amp_ratio) and float(amp_ratio) > 0:
        q += 2.0 / float(amp_ratio)

    if "j" in codes or "g" in codes:
        q -= 2.0
    if "u" in codes and q < 7.0:
        q = 7.0
    return float(min(9.0, max(1.0, q)))


def quality_band(score):
    """Use band of one quality score.

    Parameters
    ----------
    score : float
        Quality score, or NaN.

    Returns
    -------
    str
        A, B, C, D, or empty when Q is missing.

    Examples
    --------
    >>> quality_band(1.25)
    'A'
    >>> quality_band(3.25)
    'B'
    """
    if not np.isfinite(score):
        return ""
    if score <= 2.0:
        return "A"
    if score <= 4.0:
        return "B"
    if score <= 6.0:
        return "C"
    return "D"


# ---------------------------------------------------------------------------
# Exclusion
# ---------------------------------------------------------------------------
def solution_figure_path(provid, solution_id):
    """Path of one solution figure."""
    return f"{SOLUTION_FIG_DIR}/{figure_name(provid, solution_id)}"


def solution_data_path(provid, solution_id):
    """Path of one solution folding table."""
    return f"{SOLUTION_DATA_DIR}/{mv.slug(provid)}_S{int(solution_id)}_folding.csv"


def shapefits_figure_path(provid, solution_id):
    """Path of one shapefit figure."""
    return f"{SHAPEFITS_FIG_DIR}/{mv.slug(provid)}_S{int(solution_id)}_shapefits.webp"


def remove_file(path):
    """Delete a file when it exists. Return True when a file was removed."""
    if os.path.isfile(path):
        os.remove(path)
        return True
    return False


def rewrite_mics(mics, solutions):
    """MIC list of the solutions that remain.

    Parameters
    ----------
    mics : pandas.DataFrame
        Current mics.csv.
    solutions : pandas.DataFrame
        solutions.csv after the excluded rows were removed.

    Returns
    -------
    pandas.DataFrame
        One row per asteroid that still has at least one solution.
        solutions and periods_h follow the remaining solution ids.
    """
    rows = []
    kept = solutions.copy()
    kept["provid"] = kept["provid"].astype(str)
    kept["solution_id"] = kept["solution_id"].astype(int)
    for row in mics.itertuples(index=False):
        provid = str(row.provid)
        part = kept[kept["provid"] == provid].sort_values("solution_id")
        if part.empty:
            continue
        ids = [str(int(value)) for value in part["solution_id"]]
        periods = [f"{float(value):.6f}" for value in part["p_rot_h"]]
        rows.append(
            {
                "provid": provid,
                "n_obs": row.n_obs,
                "n_solutions": len(ids),
                "solutions": "/".join(ids),
                "periods_h": "/".join(periods),
                "p_rot_dem_h": row.p_rot_dem_h,
                "selection": row.selection,
            }
        )
    return pd.DataFrame(rows, columns=list(mics.columns))


def rewrite_gallapp(path, excluded_figures):
    """Drop the excluded solution figures from the gallapp sidecar.

    Parameters
    ----------
    path : str
        .gallapp_multi path.
    excluded_figures : set of str
        Figure names marked excluded.

    Returns
    -------
    int
        Number of lines removed.
    """
    with open(path, encoding="utf-8") as handle:
        lines = handle.readlines()
    kept = []
    removed = 0
    for line in lines:
        figure = line.split("\t", 1)[0].strip()
        if figure in excluded_figures:
            removed += 1
            continue
        kept.append(line if line.endswith("\n") else line + "\n")
    tmp = path + ".tmp"
    with open(tmp, "w", encoding="utf-8") as handle:
        handle.writelines(kept)
    os.replace(tmp, path)
    return removed


def write_csv(table, path):
    """Write a CSV through a temporary file."""
    tmp = path + ".tmp"
    table.to_csv(tmp, index=False)
    os.replace(tmp, path)


# ---------------------------------------------------------------------------
# Remics driver
# ---------------------------------------------------------------------------
def mvroc_remics_OI():
    """Apply the manual solution classes and rewrite the MIC solution set.

    Must be launched from the pipeline/ directory.

    Stage: remics
    Upstream: solutions.csv, mics.csv, solution gallapp classification
    Downstream: taxonomies

    Command-line
    ------------
    python remics_OI.py all
    python remics_OI.py all force

    Returns
    -------
    None
    """
    args = [arg.strip() for arg in sys.argv[1:]]
    rest = [arg for arg in args if arg.lower() != "force"]
    if len(rest) != 1 or rest[0].lower() != "all" or len(args) - len(rest) > 1:
        print("Usage: python remics_OI.py all | python remics_OI.py all force")
        raise SystemExit(2)

    for path in (SOLUTIONS_CSV, MICS_CSV, GALLAPP_MULTI, GALLAPP_CLASSES):
        if not os.path.isfile(path):
            raise SystemExit(f"Missing upstream file: {path}")

    os.makedirs(OUT_DIR, exist_ok=True)
    log = open(LOG_FILE, "a", encoding="utf-8")
    sys.stdout = mv.LogOutput(sys.__stdout__, log)

    print(f"Output: {OUT_DIR}")
    print(f"Log: {LOG_FILE}")
    if any(arg.lower() == "force" for arg in args):
        print("force: the remics tables are rewritten")
    t0 = time.perf_counter()

    class_map = read_class_map(GALLAPP_CLASSES)
    classified = read_gallapp_multi(GALLAPP_MULTI, class_map)
    solutions = pd.read_csv(SOLUTIONS_CSV)
    solutions["provid"] = solutions["provid"].astype(str).str.strip()
    solutions["solution_id"] = solutions["solution_id"].astype(int)
    mics = pd.read_csv(MICS_CSV)
    mics["provid"] = mics["provid"].astype(str).str.strip()
    print(f"Solutions: {len(solutions):,}")
    print(f"Classified figures: {len(classified):,}")
    print(f"MIC asteroids: {len(mics):,}")

    rows = []
    excluded = []
    n_unclassified = 0
    n_unscored = 0
    for row in solutions.itertuples(index=False):
        provid = str(row.provid)
        solution_id = int(row.solution_id)
        figure = figure_name(provid, solution_id)
        letters = classified.get(figure)
        if letters is None:
            n_unclassified += 1
            print(f"  unclassified: {provid} S{solution_id}")
            letters = []
        excluded_flag = "e" in letters
        classes = class_string(letters) if letters else ""
        score = np.nan
        if not excluded_flag and letters:
            series = pd.Series(row._asdict())
            n_points, f_miss, amp_ratio = fold_measurements(provid, solution_id, series)
            score = quality_score(letters, f_miss, n_points, amp_ratio)
            if not np.isfinite(score) and (scoring_letters(letters) - {"j", "g"}):
                n_unscored += 1
                print(f"  Q not assigned: {provid} S{solution_id}")
        if excluded_flag:
            excluded.append((provid, solution_id, figure))
            continue
        rows.append(
            {
                "provid": provid,
                "solution_id": solution_id,
                "classes": classes,
                "Q": score,
                "band": quality_band(score),
            }
        )

    remics = pd.DataFrame(rows, columns=RESULTS_COLUMNS)
    write_csv(remics, RESULTS_CSV)
    print(f"Wrote {len(remics):,} rows to {RESULTS_CSV}")

    excluded_keys = {(provid, solution_id) for provid, solution_id, _figure in excluded}
    excluded_figures = {figure for _provid, _solution_id, figure in excluded}
    kept = solutions[
        ~solutions.apply(
            lambda item: (str(item["provid"]), int(item["solution_id"])) in excluded_keys,
            axis=1,
        )
    ].copy()
    write_csv(kept, SOLUTIONS_CSV)
    print(f"Excluded solutions: {len(excluded):,}")
    print(f"solutions.csv now has {len(kept):,} rows")

    new_mics = rewrite_mics(mics, kept)
    write_csv(new_mics, MICS_CSV)
    n_removed_bodies = len(mics) - len(new_mics)
    print(f"MIC asteroids removed: {n_removed_bodies:,}")
    print(f"mics.csv now has {len(new_mics):,} asteroids")

    n_figures = 0
    n_data = 0
    n_shapes = 0
    for provid, solution_id, _figure in excluded:
        n_figures += int(remove_file(solution_figure_path(provid, solution_id)))
        n_data += int(remove_file(solution_data_path(provid, solution_id)))
        n_shapes += int(remove_file(shapefits_figure_path(provid, solution_id)))
    print(f"Solution figures deleted: {n_figures:,}")
    print(f"Solution folding files deleted: {n_data:,}")
    print(f"Shapefit figures deleted: {n_shapes:,}")

    if not os.path.isfile(GALLAPP_BACKUP):
        with open(GALLAPP_MULTI, encoding="utf-8") as source:
            backup_text = source.read()
        with open(GALLAPP_BACKUP, "w", encoding="utf-8") as backup:
            backup.write(backup_text)
        print(f"Classification backup: {GALLAPP_BACKUP}")
    n_gallapp = rewrite_gallapp(GALLAPP_MULTI, excluded_figures)
    print(f"Excluded lines removed from {GALLAPP_MULTI}: {n_gallapp:,}")

    scored = remics["Q"].notna()
    print()
    print("====================")
    print("Remics summary")
    print("====================")
    print(f"  Solutions read: {len(solutions):,}")
    print(f"  Excluded: {len(excluded):,}")
    print(f"  Solutions kept: {len(kept):,}")
    print(f"  MIC asteroids kept: {len(new_mics):,}")
    print(f"  Unclassified: {n_unclassified:,}")
    print(f"  Classified without Q: {n_unscored:,}")
    print(f"  Scored solutions: {int(scored.sum()):,}")
    for band in ("A", "B", "C", "D"):
        print(f"  Band {band}: {int((remics['band'] == band).sum()):,}")
    print(f"Done in {(time.perf_counter() - t0) / 60.0:.1f} m -> {OUT_DIR}")


if __name__ == "__main__":
    mvroc_remics_OI()
