#!/usr/bin/env python3
"""Size of every MIC asteroid from H_V and a taxonomic albedo.

Stage: sizes
Upstream: shapefits (outputs/shapefits/shapefits.csv),
taxonomies (outputs/taxonomies/taxonomies.csv),
photometry (mois, states, crossmatches) and
inputs/taxclass-albedos.csv
Downstream: mvroc

Usage (always from the pipeline/ directory):

    python sizes.py "1981 US22"
    python sizes.py 1981_US22
    python sizes.py all
    python sizes.py all quiet
    python sizes.py "1981 US22" force
    python sizes.py all force

The procedure follows Vavilov et al. (2026). The absolute magnitude H_V
is the weighted mean of the band absolute magnitudes of the MIC asteroid,
converted to V with the solar colours of Willmer (2018). The geometric
albedo comes from the colour taxonomy when every solution with colours
shares one class, using the class statistics in
inputs/taxclass-albedos.csv and the 90 percent rule of Vavilov et al.
(2026). An asteroid without a taxonomic class is classified with classy
in the Mahlke taxonomy, and the same albedo rule is applied. When no
albedo can be estimated, the albedo is placed between the smallest 16th
percentile and the largest 84th percentile of the class table, and the
diameter is computed across that interval.

Writes outputs/sizes/sizes.csv, one row per MIC asteroid, and
outputs/sizes/sizes.log. `force` repeats an asteroid already listed in
sizes.csv and replaces its row.
"""

import os
import sys
import time

import numpy as np
import pandas as pd

import mvroc_common as mv
import taxonomies as tx

# ---------------------------------------------------------------------------
# Size constants
# ---------------------------------------------------------------------------
OUT_DIR = "outputs/sizes"
RESULTS_CSV = f"{OUT_DIR}/sizes.csv"
LOG_FILE = f"{OUT_DIR}/sizes.log"
SHAPEFITS_CSV = "outputs/shapefits/shapefits.csv"
TAXONOMIES_CSV = "outputs/taxonomies/taxonomies.csv"
ALBEDO_CSV = "inputs/taxclass-albedos.csv"

FILTERS = ("u", "g", "r", "i", "z", "y")
BAND_LETTER = {"Lu": "u", "Lg": "g", "Lr": "r", "Li": "i", "Lz": "z", "Ly": "y"}

# Solar absolute magnitudes and effective wavelengths. LSST values are the
# AB absolute magnitudes of Willmer (2018). Johnson V is 4.80 in the same
# system. Wavelengths are in nanometres.
M_SUN = {"u": 6.27, "g": 5.06, "r": 4.64, "i": 4.52, "z": 4.51, "y": 4.50}
M_SUN_V = 4.80
LAM_NM = {"u": 367.1, "g": 480.7, "r": 622.1, "i": 755.9, "z": 868.3, "y": 970.4}

# Diameter constant of the H-albedo relation used by Vavilov et al. (2026).
D_KM_AT_HV0 = 1329.0
P_ALBEDO = 0.90
H_ERR_FLOOR = 0.02
MIN_CLASSY_BANDS = 3

COLOR_CLASSES = tuple(tx.CLASSES)

RESULTS_COLUMNS = [
    "provid",
    "H_V",
    "H_V_err",
    "n_H",
    "bands_HV",
    "taxonomy_size",
    "p_taxonomy",
    "taxonomy_source",
    "albedo_source",
    "classes_albedo",
    "p_V",
    "p_V_min",
    "p_V_max",
    "D_km",
    "D_km_min",
    "D_km_max",
]

QUIET = False
_CLASSY = None


# ---------------------------------------------------------------------------
# Small helpers
# ---------------------------------------------------------------------------
def read_sizes_cli(args):
    """Target, quiet flag and force flag from the command line.

    Parameters
    ----------
    args : list of str
        Arguments after the script name.

    Returns
    -------
    tuple or None
        (target, quiet, force), or None when the arguments are not one
        target with the optional flags quiet and force.

    Examples
    --------
    >>> read_sizes_cli(["all", "quiet"])
    ('all', True, False)
    >>> read_sizes_cli(["1981_US22", "force"])
    ('1981_US22', False, True)
    """
    quiet = False
    force = False
    rest = []
    for arg in args:
        low = arg.lower()
        if low == "force":
            force = True
        elif low == "quiet":
            quiet = True
        else:
            rest.append(arg)
    if len(rest) != 1:
        return None
    return rest[0], quiet, force


def load_albedo_table(path):
    """Class albedo statistics used by the diameter estimate.

    Parameters
    ----------
    path : str
        CSV written from the SsODNet asteroid table.

    Returns
    -------
    dict
        taxclass -> median, 16th percentile and 84th percentile.

    Examples
    --------
    >>> table = load_albedo_table(ALBEDO_CSV)
    >>> table["S"]["albedo_median"] > table["C"]["albedo_median"]
    True
    """
    raw = pd.read_csv(path)
    needed = {"taxclass", "albedo_median", "albedo_p16", "albedo_p84"}
    if not needed.issubset(raw.columns):
        raise SystemExit(f"{path} must have columns {sorted(needed)}")
    table = {}
    for _, row in raw.iterrows():
        name = str(row["taxclass"]).strip()
        median = float(row["albedo_median"])
        p16 = float(row["albedo_p16"])
        p84 = float(row["albedo_p84"])
        if not name or not np.isfinite(median) or median <= 0:
            continue
        if not np.isfinite(p16) or p16 <= 0 or not np.isfinite(p84) or p84 <= 0:
            continue
        table[name] = {
            "albedo_median": median,
            "albedo_p16": p16,
            "albedo_p84": p84,
        }
    if not table:
        raise SystemExit(f"{path} has no usable albedo rows")
    return table


def band_means(part):
    """Mean absolute magnitude and its error in each LSST band.

    Parameters
    ----------
    part : pandas.DataFrame
        MOI photometry of one asteroid, with band and H.

    Returns
    -------
    dict
        band -> (H, H_err, n). Bands without a finite H are omitted.

    Examples
    --------
    >>> part = pd.DataFrame({"band": ["Lr", "Lr", "Lg"], "H": [17.0, 17.2, 17.4]})
    >>> band_means(part)["r"][2]
    2
    """
    table = part.copy()
    table["filter"] = table["band"].map(BAND_LETTER)
    means = {}
    for filt in FILTERS:
        values = pd.to_numeric(table.loc[table["filter"] == filt, "H"], errors="coerce")
        values = values[np.isfinite(values)]
        n = int(len(values))
        if n == 0:
            continue
        mean = float(values.mean())
        if n == 1:
            err = H_ERR_FLOOR
        else:
            err = float(values.std(ddof=1) / np.sqrt(n))
            if not np.isfinite(err) or err < H_ERR_FLOOR:
                err = H_ERR_FLOOR
        means[filt] = (mean, err, n)
    return means


def absolute_magnitude_v(means):
    """H_V from the band means, following Vavilov et al. (2026).

    Each band magnitude is converted to V with the solar colour
    M_b - M_V. The converted values are averaged with weights 1/err**2.

    Parameters
    ----------
    means : dict
        Output of band_means().

    Returns
    -------
    H_V, H_V_err, n_H, bands : float, float, int, str
        Weighted V magnitude, its error, the number of measurements and
        the bands used. All values are missing when no band has H.

    Examples
    --------
    >>> H_V, err, n_H, bands = absolute_magnitude_v({"r": (17.0, 0.02, 4)})
    >>> bands
    'r'
    """
    hv = []
    weights = []
    n_H = 0
    bands = []
    for filt in FILTERS:
        if filt not in means:
            continue
        mean, err, n = means[filt]
        hv.append(mean - (M_SUN[filt] - M_SUN_V))
        weights.append(1.0 / err ** 2)
        n_H += n
        bands.append(filt)
    if not hv:
        return np.nan, np.nan, 0, ""
    hv = np.asarray(hv, dtype=float)
    weights = np.asarray(weights, dtype=float)
    weight_sum = float(weights.sum())
    H_V = float(np.sum(weights * hv) / weight_sum)
    H_V_err = float(1.0 / np.sqrt(weight_sum))
    return H_V, H_V_err, n_H, "".join(bands)


def albedo_from_probabilities(probs, table):
    """Albedo and bounds from class probabilities, following Vavilov et al. (2026).

    If one class has probability at least 0.90, the albedo is the median
    of that class and the bounds are its 16th and 84th percentiles.
    Otherwise the most probable classes are added until the probabilities
    reach 0.90. The albedo is then the probability-weighted mean of the
    medians, and the bounds are the extreme percentiles of that set.

    Parameters
    ----------
    probs : dict
        Class name -> probability.
    table : dict
        Output of load_albedo_table().

    Returns
    -------
    dict or None
        albedo, albedo_min, albedo_max, classes and p_class.
        None when no probability belongs to a class in the table.

    Examples
    --------
    >>> table = {"S": {"albedo_median": 0.2, "albedo_p16": 0.1, "albedo_p84": 0.3}}
    >>> albedo_from_probabilities({"S": 0.95}, table)["classes"]
    'S'
    """
    usable = []
    for name, prob in probs.items():
        if name not in table:
            continue
        if not np.isfinite(prob) or prob <= 0:
            continue
        usable.append((name, float(prob)))
    if not usable:
        return None
    usable.sort(key=lambda item: item[1], reverse=True)
    if usable[0][1] >= P_ALBEDO:
        chosen = [usable[0]]
    else:
        chosen = []
        total = 0.0
        for item in usable:
            chosen.append(item)
            total += item[1]
            if total >= P_ALBEDO:
                break
    weight_sum = sum(prob for _, prob in chosen)
    if weight_sum <= 0:
        return None
    albedo = 0.0
    for name, prob in chosen:
        albedo += (prob / weight_sum) * table[name]["albedo_median"]
    albedo_min = min(table[name]["albedo_p16"] for name, _ in chosen)
    albedo_max = max(table[name]["albedo_p84"] for name, _ in chosen)
    return {
        "albedo": float(albedo),
        "albedo_min": float(albedo_min),
        "albedo_max": float(albedo_max),
        "classes": ",".join(name for name, _ in chosen),
        "p_class": float(chosen[0][1]),
    }


def albedo_range(table):
    """Albedo interval when no taxonomic albedo can be estimated.

    The lower bound is the smallest 16th percentile of the class table
    and the upper bound is the largest 84th percentile. The nominal
    albedo is the geometric mean of those bounds, so the nominal
    diameter sits between the two extremes of D proportional to
    1/sqrt(p_V).

    Parameters
    ----------
    table : dict
        Output of load_albedo_table().

    Returns
    -------
    dict
        albedo, albedo_min and albedo_max.

    Examples
    --------
    >>> table = load_albedo_table(ALBEDO_CSV)
    >>> bounds = albedo_range(table)
    >>> bounds["albedo_min"] < bounds["albedo"] < bounds["albedo_max"]
    True
    """
    albedo_min = min(row["albedo_p16"] for row in table.values())
    albedo_max = max(row["albedo_p84"] for row in table.values())
    albedo = float(np.sqrt(albedo_min * albedo_max))
    return {
        "albedo": albedo,
        "albedo_min": float(albedo_min),
        "albedo_max": float(albedo_max),
        "classes": "",
        "p_class": np.nan,
    }


def diameter_km(H_V, albedo):
    """Diameter in km from H_V and the geometric albedo.

    D = 1329 km * 10**(-H_V/5) / sqrt(p_V), the relation used by
    Vavilov et al. (2026).

    Parameters
    ----------
    H_V : float
        Absolute magnitude in V.
    albedo : float
        Geometric albedo p_V.

    Returns
    -------
    float
        Diameter in km, or NaN when either input is missing.

    Examples
    --------
    >>> round(diameter_km(0.0, 1.0), 1)
    1329.0
    """
    if not np.isfinite(H_V) or not np.isfinite(albedo) or albedo <= 0:
        return np.nan
    return float(D_KM_AT_HV0 * 10 ** (-H_V / 5.0) / np.sqrt(albedo))


def color_probabilities(tax_rows):
    """Mean colour-class probabilities of one asteroid.

    Parameters
    ----------
    tax_rows : pandas.DataFrame
        taxonomies.csv rows of one provid.

    Returns
    -------
    label, probs : str, dict
        object_class of the solutions, and the mean of P_A ... P_X over
        the solutions that have colours. probs is empty when no solution
        has colours.

    Examples
    --------
    >>> rows = pd.DataFrame({"taxonomy_lsst": ["no data"], "P_S": [np.nan]})
    >>> color_probabilities(rows)[0]
    'no data'
    """
    if tax_rows is None or tax_rows.empty:
        return tx.NO_DATA, {}
    labels = [str(value) for value in tax_rows["taxonomy_lsst"].tolist()]
    label, _ = tx.object_class(labels)
    colored = tax_rows[tax_rows["taxonomy_lsst"].astype(str) != tx.NO_DATA]
    probs = {}
    if colored.empty:
        return label, probs
    for name in COLOR_CLASSES:
        values = pd.to_numeric(colored[f"P_{name}"], errors="coerce")
        values = values[np.isfinite(values)]
        if len(values):
            probs[name] = float(values.mean())
    return label, probs


def reflectance_spectrum(means):
    """Solar-normalised reflectances of the available bands.

    The reference band is g when it is present, otherwise the band with
    the most measurements. Reflectance and its error follow the colour
    conversion used for the taxonomy.

    Parameters
    ----------
    means : dict
        Output of band_means().

    Returns
    -------
    wave, refl, err : ndarray
        Wavelength in microns, reflectance and reflectance error.
        Empty arrays when fewer than MIN_CLASSY_BANDS bands are present.

    Examples
    --------
    >>> means = {"g": (17.0, 0.02, 5), "r": (16.6, 0.02, 5), "i": (16.5, 0.02, 5)}
    >>> wave, refl, err = reflectance_spectrum(means)
    >>> len(wave)
    3
    """
    bands = [filt for filt in FILTERS if filt in means]
    if len(bands) < MIN_CLASSY_BANDS:
        return np.array([]), np.array([]), np.array([])
    if "g" in means:
        ref = "g"
    else:
        ref = max(bands, key=lambda filt: means[filt][2])
    H_ref, err_ref, _ = means[ref]
    wave = []
    refl = []
    err = []
    for filt in bands:
        H_b, err_b, _ = means[filt]
        color = (H_b - H_ref) - (M_SUN[filt] - M_SUN[ref])
        R = 10 ** (-0.4 * color)
        if not np.isfinite(R) or R <= 0:
            continue
        if filt == ref:
            R_err = 0.0
        else:
            sigma = np.sqrt(err_b ** 2 + err_ref ** 2)
            R_err = float(R * 0.4 * np.log(10.0) * sigma)
        wave.append(LAM_NM[filt] / 1000.0)
        refl.append(float(R))
        err.append(R_err)
    if len(wave) < MIN_CLASSY_BANDS:
        return np.array([]), np.array([]), np.array([])
    order = np.argsort(wave)
    return (
        np.asarray(wave, dtype=float)[order],
        np.asarray(refl, dtype=float)[order],
        np.asarray(err, dtype=float)[order],
    )


def classy_module():
    """Import classy once, on the first asteroid that needs it.

    Returns
    -------
    module
        The classy package.

    Examples
    --------
    >>> classy_module().__name__
    'classy'
    """
    global _CLASSY
    if _CLASSY is None:
        import classy

        classy.set_log_level("WARNING")
        _CLASSY = classy
    return _CLASSY


def classy_probabilities(means):
    """Mahlke class probabilities from the band reflectances.

    Parameters
    ----------
    means : dict
        Output of band_means().

    Returns
    -------
    label, probs : str, dict
        Most probable Mahlke class and the probability of every class
        returned by classy. label is empty when the spectrum cannot be
        classified.

    Examples
    --------
    >>> label, probs = classy_probabilities({})
    >>> label
    ''
    """
    wave, refl, err = reflectance_spectrum(means)
    if len(wave) < MIN_CLASSY_BANDS:
        return "", {}
    classy = classy_module()
    try:
        spec = classy.Spectrum(wave, refl, refl_err=err)
        if not spec.is_classifiable(taxonomy="mahlke"):
            return "", {}
        spec.classify(taxonomy="mahlke")
    except Exception as exc:
        print(f"  classy failed: {exc}")
        return "", {}
    label = str(getattr(spec, "class_mahlke", "") or "").strip()
    probs = {}
    for name in (
        "A", "B", "C", "Ch", "D", "E", "K", "L", "M", "O", "P", "Q", "R",
        "S", "V", "X", "Z",
    ):
        value = getattr(spec, f"class_{name}", np.nan)
        try:
            prob = float(value)
        except (TypeError, ValueError):
            continue
        if np.isfinite(prob):
            probs[name] = prob
    if not label and probs:
        label = max(probs, key=probs.get)
    return label, probs


def size_row(provid, means, tax_rows, table):
    """One sizes.csv row for a MIC asteroid.

    Parameters
    ----------
    provid : str
        Asteroid designation.
    means : dict
        Output of band_means().
    tax_rows : pandas.DataFrame
        taxonomies.csv rows of this asteroid.
    table : dict
        Output of load_albedo_table().

    Returns
    -------
    dict
        Columns RESULTS_COLUMNS.

    Examples
    --------
    >>> row = size_row("TEST", {"r": (17.0, 0.02, 4)}, None, load_albedo_table(ALBEDO_CSV))
    >>> row["albedo_source"]
    'range'
    """
    H_V, H_V_err, n_H, bands = absolute_magnitude_v(means)
    label, probs = color_probabilities(tax_rows)
    taxonomy_source = "none"
    albedo_source = "range"
    taxonomy_size = ""
    p_taxonomy = np.nan
    estimate = None

    # --> Colour taxonomy, when every solution with colours shares one class.
    if label in COLOR_CLASSES and probs:
        estimate = albedo_from_probabilities(probs, table)
        if estimate is not None:
            taxonomy_source = "colors"
            albedo_source = "colors"
            taxonomy_size = label
            p_taxonomy = float(probs.get(label, estimate["p_class"]))

    # --> No colour class: approximate taxonomy from classy.
    if estimate is None:
        classy_label, classy_probs = classy_probabilities(means)
        estimate = albedo_from_probabilities(classy_probs, table)
        if estimate is not None:
            taxonomy_source = "classy"
            albedo_source = "classy"
            taxonomy_size = classy_label
            p_taxonomy = float(classy_probs.get(classy_label, estimate["p_class"]))

    # --> No albedo: place it between the extreme class percentiles.
    if estimate is None:
        estimate = albedo_range(table)
        taxonomy_source = "none"
        albedo_source = "range"
        taxonomy_size = ""
        p_taxonomy = np.nan

    p_V = estimate["albedo"]
    p_V_min = estimate["albedo_min"]
    p_V_max = estimate["albedo_max"]
    H_hi = H_V + H_V_err if np.isfinite(H_V) and np.isfinite(H_V_err) else H_V
    H_lo = H_V - H_V_err if np.isfinite(H_V) and np.isfinite(H_V_err) else H_V
    return {
        "provid": provid,
        "H_V": H_V,
        "H_V_err": H_V_err,
        "n_H": n_H,
        "bands_HV": bands,
        "taxonomy_size": taxonomy_size,
        "p_taxonomy": p_taxonomy,
        "taxonomy_source": taxonomy_source,
        "albedo_source": albedo_source,
        "classes_albedo": estimate["classes"],
        "p_V": p_V,
        "p_V_min": p_V_min,
        "p_V_max": p_V_max,
        "D_km": diameter_km(H_V, p_V),
        "D_km_min": diameter_km(H_hi, p_V_max),
        "D_km_max": diameter_km(H_lo, p_V_min),
    }


def print_size(row):
    """Print the size estimate of one asteroid.

    Parameters
    ----------
    row : dict
        Output of size_row().

    Returns
    -------
    None

    Examples
    --------
    >>> print_size({"provid": "TEST", "H_V": 17.0, "H_V_err": 0.02,
    ...     "bands_HV": "gri", "taxonomy_size": "S", "taxonomy_source": "colors",
    ...     "albedo_source": "colors", "classes_albedo": "S", "p_V": 0.19,
    ...     "p_V_min": 0.09, "p_V_max": 0.26, "D_km": 1.2,
    ...     "D_km_min": 1.0, "D_km_max": 1.6})
    TEST: H_V = 17.000 +/- 0.020 (gri)
      taxonomy S from colors; albedo from colors, classes S
      p_V = 0.190 (0.090 to 0.260)
      D = 1.200 km (1.000 to 1.600)
    """
    H_V = row["H_V"]
    H_err = row["H_V_err"]
    if np.isfinite(H_V):
        print(
            f"{row['provid']}: H_V = {H_V:.3f} +/- {H_err:.3f} "
            f"({row['bands_HV']})"
        )
    else:
        print(f"{row['provid']}: no absolute magnitude")
    tax = row["taxonomy_size"] or "--"
    print(
        f"  taxonomy {tax} from {row['taxonomy_source']}; "
        f"albedo from {row['albedo_source']}, classes {row['classes_albedo'] or '--'}"
    )
    if np.isfinite(row["p_V"]):
        print(
            f"  p_V = {row['p_V']:.3f} "
            f"({row['p_V_min']:.3f} to {row['p_V_max']:.3f})"
        )
    if np.isfinite(row["D_km"]):
        print(
            f"  D = {row['D_km']:.3f} km "
            f"({row['D_km_min']:.3f} to {row['D_km_max']:.3f})"
        )
    else:
        print("  D = --")


def mvroc_sizes():
    """Estimate the size of every MIC asteroid from the command line.

    Must be launched from the pipeline/ directory.

    Stage: sizes
    Upstream: shapefits, taxonomies, photometry, taxclass-albedos.csv
    Downstream: mvroc

    Command-line
    ------------
    Exactly one positional argument:

    * provid - one asteroid name, e.g. "1981 US22" or 1981_US22
    * all - process every asteroid listed in shapefits.csv

    Optional flags: quiet, force.

    Inputs
    ------
    outputs/shapefits/shapefits.csv
        MIC asteroids that already have a shape fit.
    outputs/taxonomies/taxonomies.csv
        Colour taxonomy and class probabilities of each solution.
    outputs/mois/mois.parquet, outputs/states/states.parquet,
    outputs/crossmatches/crossmatches.csv
        MOI photometry with H.
    inputs/taxclass-albedos.csv
        Median albedo and percentiles of each taxonomic complex.

    Outputs
    -------
    outputs/sizes/sizes.csv
        One row per MIC asteroid.
    outputs/sizes/sizes.log
        Full run text (append mode).

    Returns
    -------
    None
    """
    global QUIET

    parsed = read_sizes_cli([arg.strip() for arg in sys.argv[1:]])
    if parsed is None:
        print(
            'Usage: python sizes.py "<provid>" | python sizes.py all | '
            "python sizes.py all quiet | "
            'python sizes.py "<provid>" force | python sizes.py all force'
        )
        raise SystemExit(2)
    target, quiet, force = parsed
    QUIET = quiet

    if target.lower() != "all":
        target = target.replace("_", " ")

    os.makedirs(OUT_DIR, exist_ok=True)
    log = open(LOG_FILE, "a", encoding="utf-8")
    screen_and_log = mv.LogOutput(sys.__stdout__, log)
    sys.stdout = screen_and_log

    if not os.path.isfile(SHAPEFITS_CSV):
        raise SystemExit(
            f"Missing upstream shapefits CSV: {SHAPEFITS_CSV}\n"
            "Run the shapefits stage first (outputs/shapefits/shapefits.csv)."
        )
    if not os.path.isfile(TAXONOMIES_CSV):
        raise SystemExit(
            f"Missing upstream taxonomies CSV: {TAXONOMIES_CSV}\n"
            "Run the taxonomies stage first (outputs/taxonomies/taxonomies.csv)."
        )
    if not os.path.isfile(ALBEDO_CSV):
        raise SystemExit(
            f"Missing albedo table: {ALBEDO_CSV}\n"
            "Build it with python3 .bin/taxclass_albedos.py after the "
            "SsODNet table is in inputs/."
        )

    rebuild = force and target.lower() == "all"
    mv.prepare_results_csv(RESULTS_CSV, RESULTS_COLUMNS, rebuild=rebuild)
    print(f"Output: {OUT_DIR}")
    print(f"Log: {LOG_FILE}")
    print(f"Upstream: {SHAPEFITS_CSV}")

    shapefits = pd.read_csv(SHAPEFITS_CSV, usecols=["provid"])
    shapefits["provid"] = shapefits["provid"].astype(str).str.strip()
    provids = list(dict.fromkeys(shapefits["provid"].tolist()))
    if target.lower() != "all":
        if target not in set(provids):
            raise SystemExit(f"Provid not found in {SHAPEFITS_CSV}: {target}")
        provids = [target]

    taxonomies = pd.read_csv(TAXONOMIES_CSV)
    taxonomies["provid"] = taxonomies["provid"].astype(str).str.strip()
    table = load_albedo_table(ALBEDO_CSV)
    print(f"{len(provids)} asteroids to size")
    photometry = mv.load_moi_photometry()
    photometry["provid"] = photometry["provid"].astype(str).str.strip()
    grouped = {
        provid: part
        for provid, part in photometry.groupby("provid", sort=False)
    }
    tax_grouped = {
        provid: part
        for provid, part in taxonomies.groupby("provid", sort=False)
    }

    t0 = time.perf_counter()
    succeeded = []
    failed = []
    skipped = []
    done = set() if rebuild else mv.provids_in_outputs(RESULTS_CSV)

    for i, provid in enumerate(provids, start=1):
        if quiet:
            print("=" * 20 + "\n" + provid + "\n" + "=" * 20)
            sys.stdout = log
        if provid in done and not force:
            print(f"{provid}: already in sizes.csv, skip")
            skipped.append(provid)
            if quiet:
                sys.stdout = screen_and_log
                elapsed = time.perf_counter() - t0
                print(
                    f"  elapsed: {elapsed / 60.0:.1f} m ({i}/{len(provids)}), "
                    f"ok={len(succeeded)}, fail={len(failed)}"
                )
            continue
        if force and provid in done:
            print(f"{provid}: force, repeating the size estimate")
        part = grouped.get(provid)
        if part is None or part.empty:
            print(f"{provid}: no MOI photometry")
            failed.append(provid)
            row = None
        else:
            means = band_means(part)
            row = size_row(provid, means, tax_grouped.get(provid), table)
            print_size(row)
            if np.isfinite(row["D_km"]):
                succeeded.append(provid)
            else:
                failed.append(provid)
        if row is not None and force:
            mv.replace_provid_rows(RESULTS_CSV, [provid], [row], RESULTS_COLUMNS)
        elif row is not None:
            pd.DataFrame([row], columns=RESULTS_COLUMNS).to_csv(
                RESULTS_CSV, mode="a", header=False, index=False
            )
        if quiet:
            sys.stdout = screen_and_log
        elapsed = time.perf_counter() - t0
        print(
            f"  elapsed: {elapsed / 60.0:.1f} m ({i}/{len(provids)}), "
            f"ok={len(succeeded)}, fail={len(failed)}"
        )

    print()
    print(f"Succeeded: {len(succeeded)}")
    print(f"Skipped: {len(skipped)}")
    print(f"Failed: {len(failed)}")
    if failed:
        print(failed[:20])
    if os.path.isfile(RESULTS_CSV):
        written = pd.read_csv(RESULTS_CSV)
        if not written.empty and "albedo_source" in written.columns:
            counts = written["albedo_source"].value_counts()
            for source in ("colors", "classy", "range"):
                print(f"Albedo from {source}: {int(counts.get(source, 0))}")
    print(f"Done in {(time.perf_counter() - t0) / 60.0:.1f} m -> {OUT_DIR}")
    sys.stdout = sys.__stdout__
    log.close()


if __name__ == "__main__":
    mvroc_sizes()
