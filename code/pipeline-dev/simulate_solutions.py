#!/usr/bin/env python3
"""Append simulated rows to outputs/solutions/solutions.csv (temporary bridge).

Not a pipeline stage. Until solutions.py has run over the full catalogue,
this fills solutions.csv with the colors of the MVROC catalogue
(code/data/mvroc (1).csv, one row per solution) so that taxonomies.py has
input to classify.

Usage (from the pipeline/ directory):

    python ../code/pipeline-dev/simulate_solutions.py

Rows keep the solutions.csv schema: columns that the catalogue does not have
(n_peaks, power, amp, ...) are left empty. Provids already in solutions.csv
(real driver output) are not touched. Delete solutions.csv to start clean.
"""

import os
import sys

import pandas as pd

# --> The stage drivers live in pipeline/; this script lives in code/pipeline-dev/.
PIPELINE_DIR = os.path.abspath(
    os.path.join(os.path.dirname(__file__), "..", "..", "pipeline")
)
if PIPELINE_DIR not in sys.path:
    sys.path.insert(0, PIPELINE_DIR)

import mvroc_common as mv
import solutions as so

# ---------------------------------------------------------------------------
# Simulation constants
# ---------------------------------------------------------------------------
CATALOGUE_CSV = "../code/data/mvroc (1).csv"

# ---------------------------------------------------------------------------
# Simulation
# ---------------------------------------------------------------------------
def simulate_solutions():
    """Append the catalogue solutions missing from solutions.csv.

    Returns
    -------
    int
        Number of rows appended.

    Examples
    --------
    >>> simulate_solutions()
    1090
    """
    # --> Read the catalogue and keep the solutions.csv columns it has.
    cat = pd.read_csv(CATALOGUE_CSV)
    cat["provid"] = cat["provid"].astype(str).str.strip()
    sim = cat.reindex(columns=so.RESULTS_COLUMNS)
    sim["ref_filter"] = "r"

    # --> Initialize solutions.csv or check its header.
    os.makedirs(so.OUT_DIR, exist_ok=True)
    if os.path.isfile(so.RESULTS_CSV):
        mv.check_results_header(so.RESULTS_CSV, so.RESULTS_COLUMNS)
    else:
        pd.DataFrame(columns=so.RESULTS_COLUMNS).to_csv(so.RESULTS_CSV, index=False)

    # --> Skip provids already written (real solutions.py output wins).
    done = mv.provids_in_outputs(so.RESULTS_CSV)
    sim = sim[~sim["provid"].isin(done)]
    sim.to_csv(so.RESULTS_CSV, mode="a", header=False, index=False)
    print(f"{CATALOGUE_CSV}: {len(cat)} solutions of {cat['provid'].nunique()} asteroids")
    print(f"  kept (already in solutions.csv): {len(done)} asteroids")
    print(f"  appended: {len(sim)} solutions of {sim['provid'].nunique()} asteroids")
    print(f"  -> {so.RESULTS_CSV}")
    return len(sim)

if __name__ == "__main__":
    simulate_solutions()
