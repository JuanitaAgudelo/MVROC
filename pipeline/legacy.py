#!/usr/bin/env python3
"""Collect literature properties of the MOI from SBDB and Greenstreet.

Stage: legacy
Upstream: outputs/mois/mois.parquet, outputs/crossmatches/crossmatches.csv,
inputs/greenstreet_et_al-2026.csv
Downstream: none yet; later stages may join legacy.csv

Usage (always from the pipeline/ directory):

    python legacy.py "1981 US22"
    python legacy.py 1981_US22
    python legacy.py all
    python legacy.py all force

One row of legacy.csv is one property of one MOI object. SBDB supplies
every physical parameter returned by the query API. Greenstreet et al.
(2026) supplies period_lsm_hr, period_fourier_hr and axial_elongation.
A property with no value is left out. legacy.csv is rewritten on every
`all` run.
"""

import json
import os
import re
import sys
import time
import urllib.parse
import urllib.request

import pandas as pd

import mvroc_common as mv

# ---------------------------------------------------------------------------
# Legacy constants
# ---------------------------------------------------------------------------
OUT_DIR = "outputs/legacy"
RESULTS_CSV = f"{OUT_DIR}/legacy.csv"
LOG_FILE = f"{OUT_DIR}/legacy.log"
GREENSTREET_CSV = "inputs/greenstreet_et_al-2026.csv"
CROSSMATCHES_CSV = mv.CROSSMATCHES_CSV
MOIS_PARQUET = mv.MOIS_PARQUET
SBDB_API = "https://ssd-api.jpl.nasa.gov/sbdb_query.api"
SBDB_BATCH = 50000
SBDB_PAUSE_S = 1.0
SBDB_RETRIES = 3
SBDB_USER_AGENT = "medellin-workshop-solarsystem research"
SBDB_PHYS_FIELDS = [
    "H",
    "G",
    "diameter",
    "extent",
    "GM",
    "density",
    "rot_per",
    "pole",
    "albedo",
    "BV",
    "UB",
    "IR",
    "spec_T",
    "spec_B",
]
SBDB_SIGMA_FIELDS = {
    "H": "H_sigma",
    "diameter": "diameter_sigma",
}
SBDB_QUERY_FIELDS = (
    ["pdes", "full_name", "name"]
    + SBDB_PHYS_FIELDS
    + list(SBDB_SIGMA_FIELDS.values())
)
GREENSTREET_FIELDS = ["period_lsm_hr", "period_fourier_hr", "axial_elongation"]
GREENSTREET_SOURCE = "g2026"
GREENSTREET_REFERENCE = "Greenstreet et al. 2026"
RESULTS_COLUMNS = [
    "source",
    "provid",
    "fullname",
    "parameter",
    "value",
    "sigma",
    "reference",
    "note",
]
PARENS = re.compile(r"\(([^)]+)\)")

# ---------------------------------------------------------------------------
# MOI names used to match the literature
# ---------------------------------------------------------------------------
def moi_name_index():
    """MOI designations and the literature names that identify them.

    Returns
    -------
    tuple
        moi_provids: sorted MOI designations.
        names: literature name -> list of MOI designations.
        mpc_of: MOI designation -> MPC designation.

    Examples
    --------
    >>> provids, names, mpc_of = moi_name_index()
    >>> "1981 US22" in provids
    True
    """
    mois = pd.read_parquet(MOIS_PARQUET, columns=["provid"])
    moi_provids = sorted(set(mois["provid"].dropna().astype(str).str.strip()))
    crossmatches = pd.read_csv(CROSSMATCHES_CSV, dtype=str)
    crossmatches["provid_vro"] = crossmatches["provid_vro"].astype(str).str.strip()
    crossmatches = crossmatches[crossmatches["provid_vro"].isin(set(moi_provids))]

    names = {}
    mpc_of = {}
    for provid in moi_provids:
        names.setdefault(provid, [])
        if provid not in names[provid]:
            names[provid].append(provid)
        mpc_of[provid] = ""

    for row in crossmatches.itertuples(index=False):
        provid = str(row.provid_vro).strip()
        mpc = "" if pd.isna(row.provid_mpc) else str(row.provid_mpc).strip()
        permid = "" if pd.isna(row.permid) else str(row.permid).strip()
        mpc_of[provid] = mpc
        for name in (mpc, permid):
            if not name:
                continue
            names.setdefault(name, [])
            if provid not in names[name]:
                names[name].append(provid)
    return moi_provids, names, mpc_of


def matched_provids(candidates, names, wanted):
    """MOI designations reached by a set of literature names.

    Parameters
    ----------
    candidates : iterable of str
        Names written by SBDB or by Greenstreet.
    names : dict
        Literature name -> MOI designations.
    wanted : set of str
        MOI designations kept in this run.

    Returns
    -------
    list of str
        Matching MOI designations, in the order they were found.
    """
    found = []
    for candidate in candidates:
        name = "" if candidate is None else str(candidate).strip()
        if not name:
            continue
        for provid in names.get(name, []):
            if provid in wanted and provid not in found:
                found.append(provid)
    return found


# ---------------------------------------------------------------------------
# SBDB
# ---------------------------------------------------------------------------
def fetch_sbdb_batch(limit_from):
    """One page of the SBDB asteroid query.

    Parameters
    ----------
    limit_from : int
        First record of the page.

    Returns
    -------
    dict
        JSON payload with fields, data and count.
    """
    params = urllib.parse.urlencode(
        {
            "fields": ",".join(SBDB_QUERY_FIELDS),
            "sb-kind": "a",
            "full-prec": "true",
            "limit": SBDB_BATCH,
            "limit-from": limit_from,
        }
    )
    request = urllib.request.Request(
        SBDB_API + "?" + params,
        headers={"User-Agent": SBDB_USER_AGENT},
    )
    last_error = None
    for attempt in range(1, SBDB_RETRIES + 1):
        try:
            with urllib.request.urlopen(request, timeout=180) as response:
                return json.load(response)
        except Exception as exc:
            last_error = exc
            time.sleep(5 * attempt)
    raise RuntimeError(f"SBDB batch at {limit_from} failed: {last_error}")


def sbdb_rows(payload, names, wanted):
    """Literature rows of the MOI objects present in one SBDB page.

    Parameters
    ----------
    payload : dict
        One SBDB query page.
    names : dict
        Literature name -> MOI designations.
    wanted : set of str
        MOI designations kept in this run.

    Returns
    -------
    list of dict
        One row per MOI object and physical parameter that has a value.
    """
    fields = payload["fields"]
    index = {name: position for position, name in enumerate(fields)}
    rows = []
    for record in payload.get("data") or []:
        full_name = record[index["full_name"]] or ""
        fullname = " ".join(str(full_name).split())
        candidates = [record[index["pdes"]], record[index["name"]]]
        candidates.extend(PARENS.findall(str(full_name)))
        provids = matched_provids(candidates, names, wanted)
        if not provids:
            continue
        for field in SBDB_PHYS_FIELDS:
            value = record[index[field]]
            if value in (None, ""):
                continue
            sigma_field = SBDB_SIGMA_FIELDS.get(field)
            sigma = ""
            if sigma_field is not None:
                sigma_value = record[index[sigma_field]]
                if sigma_value not in (None, ""):
                    sigma = sigma_value
            for provid in provids:
                rows.append(
                    {
                        "source": "sbdb",
                        "provid": provid,
                        "fullname": fullname,
                        "parameter": field,
                        "value": value,
                        "sigma": sigma,
                        "reference": "JPL SBDB",
                        "note": "",
                    }
                )
    return rows


def download_sbdb_rows(names, wanted):
    """Physical SBDB properties of the requested MOI objects.

    Parameters
    ----------
    names : dict
        Literature name -> MOI designations.
    wanted : set of str
        MOI designations kept in this run.

    Returns
    -------
    list of dict
        SBDB rows for those objects.
    """
    rows = []
    limit_from = 0
    total = None
    t_start = time.perf_counter()
    while total is None or limit_from < total:
        payload = fetch_sbdb_batch(limit_from)
        total = int(payload["count"])
        page = payload.get("data") or []
        if not page:
            break
        rows.extend(sbdb_rows(payload, names, wanted))
        limit_from += len(page)
        print(
            f"  SBDB {limit_from:,}/{total:,} | "
            f"MOI rows so far {len(rows):,} | "
            f"{(time.perf_counter() - t_start) / 60.0:.1f} m"
        )
        if limit_from < total:
            time.sleep(SBDB_PAUSE_S)
    return rows


# ---------------------------------------------------------------------------
# Greenstreet et al. (2026)
# ---------------------------------------------------------------------------
def greenstreet_rows(names, wanted):
    """Greenstreet periods and axial elongations of the requested MOI objects.

    Parameters
    ----------
    names : dict
        Literature name -> MOI designations.
    wanted : set of str
        MOI designations kept in this run.

    Returns
    -------
    list of dict
        One row per matched MOI object and requested Greenstreet field
        that has a value.
    """
    table = pd.read_csv(GREENSTREET_CSV)
    rows = []
    for row in table.itertuples(index=False):
        candidates = []
        for column in ("provid", "alt_designation", "designation"):
            value = getattr(row, column, None)
            if pd.isna(value):
                continue
            candidates.append(str(value).strip())
        provids = matched_provids(candidates, names, wanted)
        if not provids:
            continue
        designation = getattr(row, "designation", "")
        fullname = "" if pd.isna(designation) else str(designation).strip()
        for field in GREENSTREET_FIELDS:
            value = getattr(row, field, None)
            if pd.isna(value) or str(value).strip() == "":
                continue
            for provid in provids:
                rows.append(
                    {
                        "source": GREENSTREET_SOURCE,
                        "provid": provid,
                        "fullname": fullname,
                        "parameter": field,
                        "value": value,
                        "sigma": "",
                        "reference": GREENSTREET_REFERENCE,
                        "note": "",
                    }
                )
    return rows


def write_legacy_csv(rows, path):
    """Write legacy.csv from the collected literature rows.

    Parameters
    ----------
    rows : list of dict
        Rows in RESULTS_COLUMNS order.
    path : str
        Destination CSV.

    Returns
    -------
    pandas.DataFrame
        Table written to path.
    """
    table = pd.DataFrame(rows, columns=RESULTS_COLUMNS)
    if len(table):
        table = table.drop_duplicates(
            ["source", "provid", "parameter"], keep="first"
        )
        table = table.sort_values(
            ["provid", "source", "parameter"]
        ).reset_index(drop=True)
    tmp = path + ".tmp"
    table.to_csv(tmp, index=False)
    os.replace(tmp, path)
    return table


def print_legacy(provid, table):
    """Print the literature rows of one MOI object.

    Parameters
    ----------
    provid : str
        MOI designation.
    table : pandas.DataFrame
        legacy rows of that object.
    """
    print(f"Provid: {provid}")
    print(f"Literature rows: {len(table)}")
    if table.empty:
        return
    for row in table.itertuples(index=False):
        sigma = "" if pd.isna(row.sigma) or str(row.sigma) == "" else f" +/- {row.sigma}"
        print(f"  {row.source} {row.parameter}: {row.value}{sigma}")


# ---------------------------------------------------------------------------
# Legacy driver
# ---------------------------------------------------------------------------
def mvroc_legacy():
    """Write literature properties of the MOI from the command line.

    Must be launched from the pipeline/ directory.

    Stage: legacy
    Upstream: mois, crossmatches, Greenstreet table
    Downstream: none yet

    Command-line
    ------------
    Exactly one positional argument:

    * provid - one MOI designation, e.g. "1981 US22" or 1981_US22.
      Prints the literature rows of that object and does not rewrite
      legacy.csv.
    * all - every MOI object. Rewrites outputs/legacy/legacy.csv.
    * force - accepted with one provid or with all. `all` already
      rewrites legacy.csv.

    Examples
    --------
    python legacy.py "1981 US22"
    python legacy.py all
    python legacy.py all force

    Inputs
    ------
    outputs/mois/mois.parquet
        MOI designations.
    outputs/crossmatches/crossmatches.csv
        MPC designation and permanent number used to match the literature.
    inputs/greenstreet_et_al-2026.csv
        Greenstreet et al. (2026) rotation table.
    JPL SBDB query API
        Physical parameters of the asteroids.

    Outputs
    -------
    outputs/legacy/legacy.csv
        One row per MOI object, source and property. Rewritten on every
        `all` run.
    outputs/legacy/legacy.log
        Same text that is printed on screen (append mode).

    Returns
    -------
    None
    """
    # --> Check command-line arguments.
    parsed = mv.read_provid_cli([arg.strip() for arg in sys.argv[1:]])
    if parsed is None:
        print(
            'Usage: python legacy.py "<provid>" | python legacy.py all | '
            "python legacy.py all force"
        )
        raise SystemExit(2)
    target, force = parsed

    # --> Get the target provid.
    if target.lower() != "all":
        target = target.replace("_", " ")

    # --> Check the upstream files.
    for path in (MOIS_PARQUET, CROSSMATCHES_CSV, GREENSTREET_CSV):
        if not os.path.isfile(path):
            raise SystemExit(f"Missing upstream file: {path}")

    # --> Create the output directory and set up logging.
    os.makedirs(OUT_DIR, exist_ok=True)
    log = open(LOG_FILE, "a", encoding="utf-8")
    sys.stdout = mv.LogOutput(sys.__stdout__, log)

    print(f"Output: {OUT_DIR}")
    print(f"Log: {LOG_FILE}")
    if force:
        print("force: the literature table is recomputed")
    t0 = time.perf_counter()

    # --> MOI designations and the names that identify them in the literature.
    print("Reading MOI designations ...")
    moi_provids, names, _mpc_of = moi_name_index()
    print(f"  {len(moi_provids):,} MOI objects")

    if target.lower() != "all":
        if target not in set(moi_provids):
            raise SystemExit(f"Provid not in the MOI: {target}")
        wanted = {target}
    else:
        wanted = set(moi_provids)

    # --> SBDB physical parameters of those objects.
    print("Reading SBDB physical parameters ...")
    rows = download_sbdb_rows(names, wanted)
    n_sbdb_objects = len({row["provid"] for row in rows})
    print(f"  SBDB rows: {len(rows):,} for {n_sbdb_objects:,} MOI objects")

    # --> Greenstreet periods and axial elongation.
    print(f"Reading {GREENSTREET_CSV} ...")
    greenstreet = greenstreet_rows(names, wanted)
    n_gst_objects = len({row["provid"] for row in greenstreet})
    print(
        f"  Greenstreet rows: {len(greenstreet):,} for "
        f"{n_gst_objects:,} MOI objects"
    )
    rows.extend(greenstreet)

    table = pd.DataFrame(rows, columns=RESULTS_COLUMNS)
    if len(table):
        table = table.drop_duplicates(
            ["source", "provid", "parameter"], keep="first"
        )
        table = table.sort_values(
            ["provid", "source", "parameter"]
        ).reset_index(drop=True)

    # --> Single object: print its literature rows.
    if target.lower() != "all":
        print_legacy(target, table)
        print(f"Done in {(time.perf_counter() - t0) / 60.0:.1f} m -> {OUT_DIR}")
        return

    # --> Write the literature table of the MOI.
    table = write_legacy_csv(rows, RESULTS_CSV)
    print(f"Wrote {len(table):,} rows to {RESULTS_CSV}")
    print()
    print("====================")
    print("Legacy summary")
    print("====================")
    print(f"MOI objects: {len(moi_provids):,}")
    print(f"Objects with SBDB properties: {n_sbdb_objects:,}")
    print(f"Objects with Greenstreet properties: {n_gst_objects:,}")
    print(f"Rows: {len(table):,}")
    if len(table):
        print("SBDB parameters:")
        print(
            table.loc[table["source"] == "sbdb", "parameter"]
            .value_counts()
            .to_string()
        )
        print("Greenstreet parameters:")
        print(
            table.loc[table["source"] == GREENSTREET_SOURCE, "parameter"]
            .value_counts()
            .to_string()
        )
    print(f"Done in {(time.perf_counter() - t0) / 60.0:.1f} m -> {OUT_DIR}")


if __name__ == "__main__":
    mvroc_legacy()
