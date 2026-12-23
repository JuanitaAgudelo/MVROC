#!/usr/bin/env python3
"""Taxonomic class of every MVROC solution from its LSST colors.

Stage: taxonomies
Upstream: solutions (outputs/solutions/solutions.csv)
Downstream: none (last stage of the pipeline)

Usage (always from the pipeline/ directory):

    python taxonomies.py "1972 TC2"
    python taxonomies.py 1972_TC2
    python taxonomies.py all

Reads the colors g-r, r-i, i-z and their errors of each solution from
outputs/solutions/solutions.csv. For every solution: reflectances R_g, R_r,
R_i normalised to g with the LSST AB solar magnitudes, gri slope from a
weighted straight-line fit anchored at R_g = 1, (i-z)' = (i-z)_ast -
(i-z)_sun, and class from the boxes of Carruba et al. (2026) with Monte
Carlo probabilities (method of code/taxonomies_classification.ipynb).
Writes outputs/taxonomies/: taxonomies.csv,
taxonomies_figures/*_taxonomy.webp, taxonomies_figures/taxonomies_overview.webp
and taxonomies.log. One CSV row per solution.
"""

import os
import sys
import time

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import to_rgba
from matplotlib.patches import Rectangle
from scipy.optimize import curve_fit
from scipy.stats import chi2 as chi2_dist

import mvroc as mv

# ---------------------------------------------------------------------------
# Taxonomies constants
# ---------------------------------------------------------------------------
OUT_DIR = "outputs/taxonomies"
FIG_DIR = f"{OUT_DIR}/taxonomies_figures"
RESULTS_CSV = f"{OUT_DIR}/taxonomies.csv"
LOG_FILE = f"{OUT_DIR}/taxonomies.log"
OVERVIEW_FIG = f"{FIG_DIR}/taxonomies_overview.webp"
UPSTREAM_CSV = mv.SOLUTIONS_CSV
UPSTREAM_COLUMNS = [
    "provid",
    "solution_id",
    "g-r",
    "g-r_err",
    "r-i",
    "r-i_err",
    "i-z",
    "i-z_err",
]

# Effective wavelengths (nm) and solar absolute magnitudes, LSST AB.
LAM_LSST = {"g": 480.7, "r": 622.1, "i": 755.9}
M_SUN_LSST = {"g": -26.52, "r": -26.93, "i": -27.05, "z": -27.07}
IZ_SUN_LSST = M_SUN_LSST["i"] - M_SUN_LSST["z"]  # solar i-z, 0.02 mag
K_MAG = 0.4 * np.log(10)  # d(10^(-0.4 x))/dx = -K_MAG 10^(-0.4 x)

# Class boxes of Carruba et al. (2026) in the plane (gri slope [%/100nm],
# (i-z)' [mag]): (slope_min, slope_max, iz_min, iz_max), edges included.
TAXO_BOXES = {
    "A": (21.5, 28.0, -0.265, -0.115),
    "B": (-5.0, 0.0, -0.200, 0.000),
    "C": (-5.0, 6.0, -0.200, 0.180),
    "D": (6.0, 25.0, 0.080, 0.330),
    "L": (9.0, 25.0, 0.000, 0.085),
    "Q": (5.0, 9.5, -0.265, -0.165),
    "S": (6.0, 25.0, -0.265, 0.000),
    "V": (5.0, 25.0, -0.665, -0.265),
    "X": (2.5, 9.0, 0.000, 0.180),
}
CLASSES = list(TAXO_BOXES)
# Overlapping boxes: a point inside a parent box takes the first child box
# that contains it, else the parent class (C -> B -> X, D -> X -> L,
# S -> Q -> A). Points outside C, D and S take the box in OTHER_BOXES order.
DECISION_TREE = [("C", ("B", "X")), ("D", ("X", "L")), ("S", ("Q", "A"))]
OTHER_BOXES = ["X", "L", "V", "B", "Q", "A"]

# Monte Carlo classification.
SYS_SLOPE = 0.25  # %/100nm, systematic floor on the slope
SYS_IZ = 0.01  # mag, systematic floor on (i-z)'
P_MIN = 0.60  # minimum probability to assign the most likely class
P_CANDIDATE = 0.05  # minimum probability to list a class as candidate
N_MC = 20000  # random draws per solution
MC_SEED = 0

INDETERMINATE = "indeterminate"  # no class reaches P_MIN
UNCLASSIFIED = "unclassified"  # most of the probability outside every box
NO_DATA = "no data"  # g-r, r-i or i-z missing

# Plot colors.
CLASS_COLORS = {
    "C": "#0072B2",
    "B": "#E6AB02",
    "X": "#009E73",
    "D": "#8C564B",
    "L": "#CC79A7",
    "S": "#D55E00",
    "Q": "#999933",
    "A": "#117733",
    "V": "#882255",
}
LABEL_POS = {
    "A": (21.8, -0.17),
    "B": (-4.5, -0.06),
    "C": (-4.5, 0.12),
    "D": (6.5, 0.27),
    "L": (10.0, 0.01),
    "Q": (8.0, -0.24),
    "S": (6.5, -0.06),
    "V": (5.5, -0.33),
    "X": (3.0, 0.12),
}
SOL_COLORS = ["#C0392B", "#1F5FA8", "#117733", "#E69F00"]
NOCLASS_COLORS = {INDETERMINATE: "#7B3294", UNCLASSIFIED: "#111111"}
IZ_LABEL = r"$(i-z)' = (i-z)_{ast} - (i-z)_\odot$ [mag] (LSST)"

RESULTS_COLUMNS = [
    "provid",
    "solution_id",
    "R_g",
    "R_g_err",
    "R_r",
    "R_r_err",
    "R_i",
    "R_i_err",
    "R_ri_cov",
    "slope_lsst",
    "slope_lsst_err",
    "intercept",
    "intercept_err",
    "cov_ab",
    "chi2",
    "ndof",
    "p_value",
    "i_z_ast",
    "i_z",
    "i_z_err",
    "g_i_err",
    "taxonomy_lsst",
    "p_class_lsst",
    "candidates_lsst",
] + [f"P_{cls}" for cls in CLASSES]

# ---------------------------------------------------------------------------
# Small helpers
# ---------------------------------------------------------------------------
def band_errors(gr_err, ri_err, iz_err):
    """Per-band magnitude errors from the color errors.

    Each color variance is shared equally by its two bands; a band in two
    colors takes the mean of both shares.

    Parameters
    ----------
    gr_err, ri_err, iz_err : float
        Errors of the colors g-r, r-i and i-z (mag).

    Returns
    -------
    sigma_g, sigma_r, sigma_i : float
        sigma_g^2 = sigma_gr^2 / 2, sigma_r^2 = (sigma_gr^2 + sigma_ri^2) / 4,
        sigma_i^2 = (sigma_ri^2 + sigma_iz^2) / 4.

    Examples
    --------
    >>> [round(s, 4) for s in band_errors(0.02, 0.02, 0.04)]
    [0.0141, 0.0141, 0.0224]
    """
    v_gr, v_ri, v_iz = gr_err**2, ri_err**2, iz_err**2
    return (
        float(np.sqrt(v_gr / 2)),
        float(np.sqrt((v_gr + v_ri) / 4)),
        float(np.sqrt((v_ri + v_iz) / 4)),
    )

def reflectance(color_fg, band):
    """Reflectance of a band normalised to g, with the LSST AB Sun.

    R_f = 10^(-0.4 [(m_f - m_g) - (M_f_sun - M_g_sun)])

    Parameters
    ----------
    color_fg : float
        m_f - m_g of the asteroid, e.g. -(g-r) for f = r.
    band : str
        Band f ("r" or "i").

    Returns
    -------
    float
        Reflectance R_f (R_g = 1).

    Examples
    --------
    >>> round(reflectance(-0.41, "r"), 6)
    1.0
    """
    dm_sun = M_SUN_LSST[band] - M_SUN_LSST["g"]
    return float(10 ** (-0.4 * (color_fg - dm_sun)))

def gri_reflectances(gr, ri, gr_err, gi_err, sigma_g):
    """Reflectances R_g, R_r, R_i with their errors and the R_r-R_i covariance.

    R_f depends on the color f - g, so its error is that of the color:
    sigma_R_f = 0.4 ln10 R_f sigma_(f-g). R_g = 1 exactly (no error). R_r and
    R_i share g, so Cov(R_r, R_i) = (0.4 ln10)^2 R_r R_i sigma_g^2.

    Parameters
    ----------
    gr, ri : float
        Colors g-r and r-i (mag).
    gr_err, gi_err : float
        Errors of the colors g-r and g-i (mag).
    sigma_g : float
        Magnitude error of the g band (from band_errors).

    Returns
    -------
    dict
        R_g, R_g_err, R_r, R_r_err, R_i, R_i_err, R_ri_cov.

    Examples
    --------
    >>> refl = gri_reflectances(0.41, 0.12, 0.01, 0.01, 0.007)
    >>> round(refl["R_r"], 4), round(refl["R_r_err"], 5)
    (1.0, 0.00921)
    """
    R_r = reflectance(-gr, "r")
    R_i = reflectance(-(gr + ri), "i")
    return {
        "R_g": 1.0,
        "R_g_err": 0.0,
        "R_r": R_r,
        "R_r_err": float(K_MAG * abs(R_r) * gr_err),
        "R_i": R_i,
        "R_i_err": float(K_MAG * abs(R_i) * gi_err),
        "R_ri_cov": float(K_MAG**2 * R_r * R_i * sigma_g**2),
    }

def gri_slope_fit(refl):
    """Weighted straight-line fit R(lam) = a + b lam through (lam_g, 1).

    Only b is fitted, from R_f - 1 = b (lam_f - lam_g) for f = r, i, with
    the full 2x2 covariance of R_r and R_i (scipy curve_fit,
    absolute_sigma=True; wavelengths exact). Then a = 1 - b lam_g and
    chi2 = r^T C^-1 r with 2 - 1 = 1 degree of freedom.

    Parameters
    ----------
    refl : dict
        Output of gri_reflectances.

    Returns
    -------
    dict
        slope, slope_err (1e4 b, %/100nm), intercept, intercept_err (a),
        cov_ab (b in %/100nm), chi2, ndof, p_value = P(chi2_1 >= chi2).
        NaN values if an input is missing or an error is not positive.

    Examples
    --------
    >>> refl = gri_reflectances(0.64, 0.23, 0.002, 0.002, 0.0014)
    >>> round(gri_slope_fit(refl)["slope"], 2)
    13.56
    """
    fit = {
        "slope": np.nan,
        "slope_err": np.nan,
        "intercept": np.nan,
        "intercept_err": np.nan,
        "cov_ab": np.nan,
        "chi2": np.nan,
        "ndof": 1,
        "p_value": np.nan,
    }
    dys = np.array([refl["R_r"] - 1.0, refl["R_i"] - 1.0])
    errs = np.array([refl["R_r_err"], refl["R_i_err"]])
    cov_ri = refl["R_ri_cov"]
    if not (np.all(np.isfinite(dys)) and np.all(np.isfinite(errs))
            and np.isfinite(cov_ri) and np.all(errs > 0)):
        return fit
    lam_g = LAM_LSST["g"]
    dxs = np.array([LAM_LSST["r"] - lam_g, LAM_LSST["i"] - lam_g])
    cov = np.array([[errs[0] ** 2, cov_ri], [cov_ri, errs[1] ** 2]])
    p0 = [np.sum(dxs * dys) / np.sum(dxs * dxs)]
    popt, pcov = curve_fit(
        lambda x, b: b * x, dxs, dys, p0=p0, sigma=cov, absolute_sigma=True
    )
    b, var_b = float(popt[0]), float(pcov[0, 0])
    res = dys - b * dxs
    chi2 = float(res @ np.linalg.solve(cov, res))
    fit.update(
        slope=1e4 * b,
        slope_err=1e4 * np.sqrt(var_b),
        intercept=1.0 - b * lam_g,
        intercept_err=lam_g * np.sqrt(var_b),
        cov_ab=-1e4 * lam_g * var_b,
        chi2=chi2,
        p_value=float(chi2_dist.sf(chi2, 1)),
    )
    return fit

def in_box(cls, slope, iz):
    """True where (slope, iz) is inside the box of a class (edges included).

    Parameters
    ----------
    cls : str
        Class letter, a key of TAXO_BOXES.
    slope, iz : float or array
        gri slope (%/100nm) and (i-z)' (mag).

    Returns
    -------
    bool or array of bool

    Examples
    --------
    >>> bool(in_box("S", 10.0, -0.1))
    True
    """
    x0, x1, y0, y1 = TAXO_BOXES[cls]
    return (x0 <= slope) & (slope <= x1) & (y0 <= iz) & (iz <= y1)

def region_index(slope, iz):
    """Class index (into CLASSES) of each point from the decision tree.

    Parameters
    ----------
    slope, iz : float or array
        gri slope (%/100nm) and (i-z)' (mag), broadcastable.

    Returns
    -------
    array of int
        Index into CLASSES, -1 outside every box.

    Examples
    --------
    >>> CLASSES[int(region_index(5.5, -0.18))]
    'C'
    """
    slope = np.asarray(slope, dtype=float)
    iz = np.asarray(iz, dtype=float)
    shape = np.broadcast(slope, iz).shape
    out = np.full(shape, -1, dtype=int)
    free = np.ones(shape, dtype=bool)
    for parent, children in DECISION_TREE:
        in_parent = free & in_box(parent, slope, iz)
        cls = np.full(shape, CLASSES.index(parent))
        # Reversed: the first child in the list wins.
        for child in reversed(children):
            cls[in_box(child, slope, iz)] = CLASSES.index(child)
        out[in_parent] = cls[in_parent]
        free &= ~in_parent
    for child in OTHER_BOXES:
        sel = free & in_box(child, slope, iz)
        out[sel] = CLASSES.index(child)
        free &= ~sel
    return out

def class_probabilities(slope, iz, slope_err, iz_err):
    """Probability of each class from Monte Carlo draws of (slope, iz).

    The true position is drawn N_MC times from a Gaussian with
    sigma_slope = sqrt(slope_err^2 + SYS_SLOPE^2) and
    sigma_iz = sqrt(iz_err^2 + SYS_IZ^2); each draw votes for the class of
    its region (region_index) or for none outside every box.

    Parameters
    ----------
    slope, iz : float
        gri slope (%/100nm) and (i-z)' (mag).
    slope_err, iz_err : float
        Their 1-sigma errors (NaN is taken as 0).

    Returns
    -------
    probs : dict
        {class: probability}.
    p_none : float
        Probability of falling outside every box. All values add up to 1.

    Examples
    --------
    >>> probs, p_none = class_probabilities(15.0, -0.1, 0.5, 0.01)
    >>> round(probs["S"], 2), p_none
    (1.0, 0.0)
    """
    rng = np.random.default_rng(MC_SEED)
    slope_err = float(slope_err) if np.isfinite(slope_err) else 0.0
    iz_err = float(iz_err) if np.isfinite(iz_err) else 0.0
    xs = slope + np.hypot(slope_err, SYS_SLOPE) * rng.standard_normal(N_MC)
    ys = iz + np.hypot(iz_err, SYS_IZ) * rng.standard_normal(N_MC)
    ks = region_index(xs, ys)
    counts = np.bincount(ks[ks >= 0], minlength=len(CLASSES)) / N_MC
    probs = {cls: float(counts[k]) for k, cls in enumerate(CLASSES)}
    return probs, float((ks < 0).mean())

def classify(slope, iz, slope_err, iz_err):
    """Class of one solution from its class probabilities.

    Most likely class with P >= P_MIN -> that class; probability outside
    every box the largest and >= P_MIN -> unclassified; otherwise
    indeterminate.

    Parameters
    ----------
    slope, iz : float
        gri slope (%/100nm) and (i-z)' (mag).
    slope_err, iz_err : float
        Their 1-sigma errors.

    Returns
    -------
    taxonomy : str
        Class letter, indeterminate, unclassified or no data.
    p_class : float
        Probability of the assigned outcome.
    candidates : str
        Classes with P >= P_CANDIDATE, most likely first, e.g. "L 0.55 / S 0.40".
    probs : dict
        {class: probability} (empty with no data).

    Examples
    --------
    >>> classify(15.0, -0.1, 0.5, 0.01)[:3]
    ('S', 1.0, 'S 1.00')
    """
    if not (np.isfinite(slope) and np.isfinite(iz)):
        return NO_DATA, np.nan, "", {}
    probs, p_none = class_probabilities(slope, iz, slope_err, iz_err)
    best = max(probs, key=probs.get)
    ranked = sorted(
        ((p, cls) for cls, p in probs.items() if p >= P_CANDIDATE), reverse=True
    )
    candidates = " / ".join(f"{cls} {p:.2f}" for p, cls in ranked)
    if p_none > probs[best]:
        taxonomy = UNCLASSIFIED if p_none >= P_MIN else INDETERMINATE
        return taxonomy, p_none, candidates, probs
    taxonomy = best if probs[best] >= P_MIN else INDETERMINATE
    return taxonomy, probs[best], candidates, probs

def object_class(classes):
    """Class of an asteroid from the classes of its solutions.

    Parameters
    ----------
    classes : list of str
        taxonomy_lsst of every solution (no data entries are ignored).

    Returns
    -------
    label : str
        The common class if every solution has the same box class,
        indeterminate if all are indeterminate, no data if no solution has
        colors, mixed otherwise.
    consistent : bool
        True if every solution has the same box class.

    Examples
    --------
    >>> object_class(["S", "S", "no data"])
    ('S', True)
    >>> object_class(["S", "L"])
    ('mixed', False)
    """
    classes = [cls for cls in classes if cls != NO_DATA]
    if not classes:
        return NO_DATA, False
    if len(set(classes)) == 1 and classes[0] in TAXO_BOXES:
        return classes[0], True
    if set(classes) == {INDETERMINATE}:
        return INDETERMINATE, False
    return "mixed", False

# ---------------------------------------------------------------------------
# Science: one solution
# ---------------------------------------------------------------------------
def mvroc_taxonomy_solution(sol):
    """Slope, (i-z)' and class of one solution from its colors.

    Parameters
    ----------
    sol : Series or dict
        One solutions.csv row with g-r, r-i, i-z and their errors.

    Returns
    -------
    dict
        Row for taxonomies.csv without provid / solution_id. With a missing
        color, every value is NaN and taxonomy_lsst is no data.

    Examples
    --------
    >>> sol = {"g-r": 0.64, "g-r_err": 0.002, "r-i": 0.23, "r-i_err": 0.002,
    ...        "i-z": -0.05, "i-z_err": 0.003}
    >>> mvroc_taxonomy_solution(sol)["taxonomy_lsst"]
    'S'
    """
    row = {col: np.nan for col in RESULTS_COLUMNS[2:]}
    row["candidates_lsst"] = ""
    gr, ri, iz = (float(sol[col]) for col in ("g-r", "r-i", "i-z"))
    gr_err, ri_err, iz_err = (
        float(sol[col]) for col in ("g-r_err", "r-i_err", "i-z_err")
    )
    if not np.all(np.isfinite([gr, ri, iz])):
        row["taxonomy_lsst"] = NO_DATA
        return row

    # --> Per-band errors and the error of g-i = (g-r) + (r-i), Cov = -sigma_r^2.
    sigma_g, sigma_r, _ = band_errors(gr_err, ri_err, iz_err)
    gi_err = float(np.sqrt(gr_err**2 + ri_err**2 - 2 * sigma_r**2))

    # --> Reflectances normalised to g and weighted gri slope.
    refl = gri_reflectances(gr, ri, gr_err, gi_err, sigma_g)
    fit = gri_slope_fit(refl)

    # --> (i-z)' = (i-z)_ast - (i-z)_sun; solar color exact, same error.
    i_z = iz - IZ_SUN_LSST

    # --> Class from Monte Carlo draws inside the Carruba boxes.
    taxonomy, p_class, candidates, probs = classify(
        fit["slope"], i_z, fit["slope_err"], iz_err
    )
    row.update(refl)
    row.update({
        "slope_lsst": fit["slope"],
        "slope_lsst_err": fit["slope_err"],
        "intercept": fit["intercept"],
        "intercept_err": fit["intercept_err"],
        "cov_ab": fit["cov_ab"],
        "chi2": fit["chi2"],
        "ndof": fit["ndof"],
        "p_value": fit["p_value"],
        "i_z_ast": iz,
        "i_z": i_z,
        "i_z_err": iz_err,
        "g_i_err": gi_err,
        "taxonomy_lsst": taxonomy,
        "p_class_lsst": p_class,
        "candidates_lsst": candidates,
    })
    for cls in CLASSES:
        row[f"P_{cls}"] = probs.get(cls, np.nan)
    return row

# ---------------------------------------------------------------------------
# Plot
# ---------------------------------------------------------------------------
def taxonomy_plane(ax, slopes=(), izs=()):
    """Draw the class regions and boxes on the (gri slope, (i-z)') plane.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        Axes to draw on.
    slopes, izs : array-like, optional
        Points that will be drawn, to widen the default limits.

    Returns
    -------
    matplotlib.axes.Axes

    Examples
    --------
    >>> fig, ax = plt.subplots()
    >>> ax = taxonomy_plane(ax, [15.0], [-0.1])
    >>> [float(x) for x in ax.get_xlim()]
    [-10.0, 30.0]
    """
    # --> Shade each class region as assigned by the decision tree.
    xs = np.linspace(-5.0, 28.0, 1321)
    ys = np.linspace(-0.665, 0.330, 996)
    ks = region_index(xs[None, :], ys[:, None])
    rgba = np.zeros(ks.shape + (4,))
    for k, cls in enumerate(CLASSES):
        rgba[ks == k] = to_rgba(CLASS_COLORS[cls], alpha=0.22)
    ax.imshow(
        rgba,
        extent=(xs[0], xs[-1], ys[0], ys[-1]),
        origin="lower",
        aspect="auto",
        interpolation="nearest",
        zorder=0,
    )
    for cls, (x0, x1, y0, y1) in TAXO_BOXES.items():
        ax.add_patch(
            Rectangle(
                (x0, y0),
                x1 - x0,
                y1 - y0,
                fill=False,
                edgecolor=CLASS_COLORS[cls],
                lw=2.5,
            )
        )
        lx, ly = LABEL_POS[cls]
        ax.text(lx, ly, cls, color=CLASS_COLORS[cls], fontsize=15, fontweight="bold")
    slopes = [s for s in slopes if np.isfinite(s)]
    izs = [z for z in izs if np.isfinite(z)]
    ax.set_xlim(min([-10] + [s - 3 for s in slopes]), max([30] + [s + 3 for s in slopes]))
    ax.set_ylim(min([-0.8] + [z - 0.1 for z in izs]), max([0.4] + [z + 0.1 for z in izs]))
    ax.set_xlabel("gri slope [%/100nm] (LSST)", fontsize=14)
    ax.set_ylabel(IZ_LABEL, fontsize=14)
    ax.tick_params(labelsize=12)
    ax.minorticks_on()
    ax.grid(True, which="major", alpha=0.4)
    ax.grid(True, which="minor", alpha=0.15)
    return ax

def mvroc_taxonomy_plot(provid, rows, label):
    """Taxonomy plane and reflectance fit of every solution of one asteroid.

    Top: slope and (i-z)' of each solution with 1-sigma error bars on the
    class regions. Bottom: R_g, R_r, R_i at the LSST wavelengths with the
    weighted linear fit of each solution (one color per solution).

    Parameters
    ----------
    provid : str
        Asteroid name.
    rows : list of dict
        taxonomies.csv rows of the asteroid with taxonomy_lsst != no data.
    label : str
        Class of the asteroid (object_class).

    Returns
    -------
    str
        Path of the saved WebP figure.

    Examples
    --------
    >>> sols = pd.read_csv(mv.SOLUTIONS_CSV)
    >>> sol = sols[sols["provid"] == "1972 TC2"].iloc[0]
    >>> row = {"provid": "1972 TC2", "solution_id": 1, **mvroc_taxonomy_solution(sol)}
    >>> mvroc_taxonomy_plot("1972 TC2", [row], "indeterminate")
      taxonomy: outputs/taxonomies/taxonomies_figures/1972_TC2_taxonomy.webp
    'outputs/taxonomies/taxonomies_figures/1972_TC2_taxonomy.webp'
    """
    fig, (ax, axf) = plt.subplots(2, 1, figsize=(12, 13), layout="constrained")
    taxonomy_plane(
        ax,
        [row["slope_lsst"] for row in rows],
        [row["i_z"] for row in rows],
    )
    lams = np.array([LAM_LSST[b] for b in "gri"])
    lam_line = np.linspace(lams.min() - 25, lams.max() + 25, 50)
    n_sol = len(rows)
    for k, row in enumerate(rows):
        color = SOL_COLORS[k % len(SOL_COLORS)]
        cls = row["taxonomy_lsst"]
        if cls == INDETERMINATE:
            cls = f"indet. ({row['candidates_lsst']})"
        # --> Top: position on the taxonomy plane.
        se = row["slope_lsst_err"] if np.isfinite(row["slope_lsst_err"]) else 0.0
        ax.errorbar(
            row["slope_lsst"],
            row["i_z"],
            xerr=se,
            yerr=row["i_z_err"],
            fmt="none",
            ecolor=color,
            elinewidth=1.8,
            capsize=5,
            capthick=1.8,
            zorder=4,
        )
        ax.scatter(
            row["slope_lsst"],
            row["i_z"],
            marker="*",
            s=350,
            c=color,
            edgecolors="white",
            linewidths=1,
            zorder=5,
            label=(
                rf"sol {row['solution_id']}: S = {row['slope_lsst']:.2f} $\pm$ "
                rf"{row['slope_lsst_err']:.2f}, (i-z)' = {row['i_z']:.3f} $\pm$ "
                rf"{row['i_z_err']:.3f} -> {cls}"
            ),
        )
        # --> Bottom: reflectances and the weighted fit (shifted in lambda).
        dx = (k - (n_sol - 1) / 2) * 4.0
        refl = np.array([row[f"R_{b}"] for b in "gri"])
        errs = np.array([row[f"R_{b}_err"] for b in "gri"])
        axf.errorbar(
            lams + dx,
            refl,
            yerr=errs,
            fmt="o",
            ms=7,
            color=color,
            mec="k",
            mew=0.6,
            elinewidth=1.5,
            capsize=4,
            zorder=5,
        )
        if np.isfinite(row["slope_lsst"]):
            axf.plot(
                lam_line,
                row["intercept"] + row["slope_lsst"] / 1e4 * lam_line,
                "-",
                color=color,
                lw=1.8,
                label=(
                    rf"sol {row['solution_id']}: S = {row['slope_lsst']:.2f} "
                    rf"$\pm$ {row['slope_lsst_err']:.2f} %/100nm, "
                    rf"$\chi^2$ = {row['chi2']:.2f} ({int(row['ndof'])} dof), "
                    rf"p = {row['p_value']:.2g}"
                ),
            )
    ax.legend(loc="lower left", fontsize=9.5, framealpha=0.9)
    ax.set_title(
        "taxonomy plane (LSST slope and (i-z)', 1-sigma error bars)", fontsize=13
    )
    for b, lam in zip("gri", lams):
        axf.axvline(lam, color="0.85", lw=0.8, zorder=0)
        axf.text(
            lam,
            0.02,
            b,
            transform=axf.get_xaxis_transform(),
            ha="center",
            fontsize=12,
            color="0.4",
        )
    axf.set_xlabel("wavelength [nm] (LSST)", fontsize=14)
    axf.set_ylabel("reflectance (normalised to g)", fontsize=14)
    axf.tick_params(labelsize=12)
    axf.grid(alpha=0.3)
    axf.legend(loc="upper left", fontsize=9.5, framealpha=0.9)
    axf.set_title(r"weighted linear fit R($\lambda$) = a + b$\lambda$", fontsize=13)

    if n_sol == 1:
        status = f"1 solution: {label}"
    elif label in TAXO_BOXES:
        status = f"same class in all {n_sol} solutions: {label}"
    else:
        status = "classes differ (" + " / ".join(
            f"{row['solution_id']}:{row['taxonomy_lsst']}" for row in rows
        ) + ")"
    fig.suptitle(f"Taxonomy of {provid} - {status}", fontsize=15)

    path = f"{FIG_DIR}/{mv.slug(provid)}_taxonomy.webp"
    mv.save_figure(fig, path)
    print(f"  taxonomy: {path}")
    return path

def mvroc_taxonomy_overview_plot(df):
    """Overview of every classified solution in taxonomies.csv.

    Top: solutions of the asteroids with the same class in every solution,
    colored by class. Bottom: indeterminate and unclassified solutions.

    Parameters
    ----------
    df : DataFrame
        taxonomies.csv rows with taxonomy_lsst != no data and an object_class
        column (class of the asteroid).

    Returns
    -------
    str
        Path of the saved WebP figure.

    Examples
    --------
    >>> data = print_taxonomies_summary(pd.read_csv(RESULTS_CSV))
    >>> mvroc_taxonomy_overview_plot(data)
    Overview: outputs/taxonomies/taxonomies_figures/taxonomies_overview.webp
    'outputs/taxonomies/taxonomies_figures/taxonomies_overview.webp'
    """
    fig, (ax, axn) = plt.subplots(2, 1, figsize=(12, 14), layout="constrained")

    # --> Top: asteroids with one class in every solution.
    cons = df[df["object_class"].isin(CLASSES)]
    taxonomy_plane(ax, cons["slope_lsst"], cons["i_z"])
    for cls in sorted(cons["taxonomy_lsst"].unique()):
        part = cons[cons["taxonomy_lsst"] == cls]
        ax.errorbar(
            part["slope_lsst"],
            part["i_z"],
            xerr=part["slope_lsst_err"],
            yerr=part["i_z_err"],
            fmt="o",
            ms=8,
            color=CLASS_COLORS[cls],
            mec="k",
            mew=0.6,
            elinewidth=0.8,
            alpha=0.9,
            zorder=4,
            label=f"{cls} ({part['provid'].nunique()} asteroids, {len(part)} solutions)",
        )
    ax.set_title(
        "MVROC: same class in every solution "
        f"({cons['provid'].nunique()} asteroids)",
        fontsize=14,
    )
    ax.legend(loc="lower left", fontsize=11, framealpha=0.9)

    # --> Bottom: solutions with no class.
    noclass = df[df["taxonomy_lsst"].isin(NOCLASS_COLORS)]
    taxonomy_plane(axn, noclass["slope_lsst"], noclass["i_z"])
    for cls, color in NOCLASS_COLORS.items():
        part = noclass[noclass["taxonomy_lsst"] == cls]
        axn.errorbar(
            part["slope_lsst"],
            part["i_z"],
            xerr=part["slope_lsst_err"],
            yerr=part["i_z_err"],
            fmt="o",
            ms=8,
            color=color,
            mec="k",
            mew=0.6,
            elinewidth=0.8,
            alpha=0.85,
            zorder=4,
            label=f"{cls} ({part['provid'].nunique()} asteroids, {len(part)} solutions)",
        )
    axn.set_title(
        f"MVROC: indeterminate and unclassified solutions ({len(noclass)} of {len(df)})",
        fontsize=14,
    )
    axn.legend(loc="lower left", fontsize=11, framealpha=0.9)
    fig.suptitle("MVROC taxonomies (Carruba et al. 2026 boxes, LSST)", fontsize=15)

    mv.save_figure(fig, OVERVIEW_FIG)
    print(f"Overview: {OVERVIEW_FIG}")
    return OVERVIEW_FIG

# ---------------------------------------------------------------------------
# Science: one asteroid
# ---------------------------------------------------------------------------
def mvroc_taxonomy_asteroid(sols, provid, qplot=True):
    """Classify every solution of one asteroid and append them to the CSV.

    Parameters
    ----------
    sols : DataFrame
        solutions.csv rows of the asteroid.
    provid : str
        Asteroid name.
    qplot : bool, optional
        If True (default), write the taxonomy figure when at least one
        solution has g-r, r-i and i-z.

    Returns
    -------
    list of dict
        Rows written to taxonomies.csv (one per solution).

    Examples
    --------
    >>> sols = pd.read_csv(mv.SOLUTIONS_CSV)
    >>> rows = mvroc_taxonomy_asteroid(sols[sols["provid"] == "1972 TC2"], "1972 TC2")
    """
    print("=" * 20 + "\n" + provid + "\n" + "=" * 20)
    print(f"  N = {len(sols)} solutions")

    # --> Slope, (i-z)' and class of each solution.
    rows = []
    for _, sol in sols.iterrows():
        row = {"provid": provid, "solution_id": sol["solution_id"]}
        row.update(mvroc_taxonomy_solution(sol))
        rows.append(row)
        if row["taxonomy_lsst"] == NO_DATA:
            print(f"  solution {row['solution_id']}: no data (needs g-r, r-i and i-z)")
            continue
        print(
            f"  solution {row['solution_id']}: "
            f"S = {row['slope_lsst']:.2f} +/- {row['slope_lsst_err']:.2f} %/100nm, "
            f"(i-z)' = {row['i_z']:.3f} +/- {row['i_z_err']:.3f}, "
            f"chi2 = {row['chi2']:.2f} -> {row['taxonomy_lsst']} "
            f"(P = {row['p_class_lsst']:.2f}; {row['candidates_lsst'] or '-'})"
        )

    # --> Class of the asteroid from its classified solutions.
    label, _ = object_class([row["taxonomy_lsst"] for row in rows])
    print(f"  class: {label}")
    with_data = [row for row in rows if row["taxonomy_lsst"] != NO_DATA]
    if qplot and with_data:
        mvroc_taxonomy_plot(provid, with_data, label)

    # --> One CSV row per solution (no data rows included).
    pd.DataFrame(rows, columns=RESULTS_COLUMNS).to_csv(
        RESULTS_CSV, mode="a", header=False, index=False
    )
    return rows

# ---------------------------------------------------------------------------
# Taxonomies driver
# ---------------------------------------------------------------------------
def print_taxonomies_summary(df):
    """Print the catalogue summary of taxonomies.csv.

    Parameters
    ----------
    df : DataFrame
        Full taxonomies.csv.

    Returns
    -------
    DataFrame
        Solutions with g-r, r-i and i-z, plus an object_class column (class
        of the asteroid); empty if there are none.

    Examples
    --------
    >>> data = print_taxonomies_summary(pd.read_csv(RESULTS_CSV))
    """
    print()
    print(f"{RESULTS_CSV}: {len(df)} solutions of {df['provid'].nunique()} asteroids")
    data = df[df["taxonomy_lsst"] != NO_DATA].copy()
    if data.empty:
        print("  no solution with g-r, r-i and i-z")
        return data
    print(
        f"  with g-r, r-i and i-z: {len(data)} solutions of "
        f"{data['provid'].nunique()} asteroids"
    )
    classes = data.groupby("provid")["taxonomy_lsst"].apply(list)
    summary = classes.apply(object_class)
    consistent = summary.apply(lambda item: item[1])
    multi = classes.apply(len) > 1
    print(
        f"  consistent (same class in every solution): {int(consistent.sum())} "
        f"({int(consistent[multi].sum())} of {int(multi.sum())} with more than one solution)"
    )
    print(f"  not consistent: {int((~consistent).sum())}")
    chi2s = data["chi2"].dropna()
    print(
        f"  chi2 (1 dof): median {chi2s.median():.2f}; chi2 > 3.84 (p < 0.05): "
        f"{(chi2s > 3.84).mean():.0%} of the solutions"
    )
    print("  classes (solutions):")
    for cls, n in data["taxonomy_lsst"].value_counts().items():
        print(f"    {cls:<14s} {n}")
    data["object_class"] = data["provid"].map(summary.apply(lambda item: item[0]))
    return data

def mvroc_taxonomies():
    """Run the taxonomic classification from the command line.

    Must be launched from the pipeline/ directory.

    Stage: taxonomies
    Upstream: solutions
    Downstream: none (last stage)

    Command-line
    ------------
    Exactly one positional argument:

    * provid - one asteroid name, e.g. "1972 TC2" or 1972_TC2
    * all - process every asteroid listed in solutions.csv and write the
      catalogue summary and overview figure

    Examples
    --------
    python taxonomies.py "1972 TC2"
    python taxonomies.py 1972_TC2
    python taxonomies.py all

    Inputs
    ------
    outputs/solutions/solutions.csv
        One row per solution; columns provid, solution_id, g-r, g-r_err,
        r-i, r-i_err, i-z, i-z_err.

    Outputs
    -------
    outputs/taxonomies/taxonomies.csv
        One row per solution: reflectances, gri slope fit, (i-z)', class and
        class probabilities (no data when a color is missing).
    outputs/taxonomies/taxonomies_figures/<provid>_taxonomy.webp
        Taxonomy plane and reflectance fit of every solution.
    outputs/taxonomies/taxonomies_figures/taxonomies_overview.webp
        Classified solutions of the whole catalogue (written with all).
    outputs/taxonomies/taxonomies.log
        Same text as the terminal.

    Returns
    -------
    None
    """
    # --> Check command-line arguments.
    if len(sys.argv) != 2:
        print('Usage: python taxonomies.py "<provid>" | python taxonomies.py all')
        raise SystemExit(2)

    # --> Get the target provid.
    target = sys.argv[1].strip()
    if target.lower() != "all":
        target = target.replace("_", " ")

    # --> Create the output directory and set up logging.
    os.makedirs(FIG_DIR, exist_ok=True)
    log = open(LOG_FILE, "a", encoding="utf-8")
    # --> Mirror all print() output to the log file and to the terminal.
    sys.stdout = mv.LogOutput(sys.__stdout__, log)

    if not os.path.isfile(UPSTREAM_CSV):
        raise SystemExit(
            f"Missing upstream solutions CSV: {UPSTREAM_CSV}\n"
            "Run the solutions stage first (python solutions.py all)."
        )
    # --> Initialize the results CSV if it doesn't exist, else check its header.
    if os.path.isfile(RESULTS_CSV):
        mv.check_results_header(RESULTS_CSV, RESULTS_COLUMNS)
    else:
        pd.DataFrame(columns=RESULTS_COLUMNS).to_csv(RESULTS_CSV, index=False)
        print(f"Created {RESULTS_CSV}")
    print(f"Output: {OUT_DIR}")
    print(f"Log: {LOG_FILE}")
    print(f"Upstream: {UPSTREAM_CSV}")

    # --> Solutions to classify = those listed in solutions.csv.
    upstream = pd.read_csv(UPSTREAM_CSV)
    missing = [col for col in UPSTREAM_COLUMNS if col not in upstream.columns]
    if missing:
        raise SystemExit(f"{UPSTREAM_CSV} lacks columns {missing}")
    upstream["provid"] = upstream["provid"].astype(str).str.strip()

    # --> If not processing all asteroids, filter to the target.
    if target.lower() != "all":
        upstream = upstream[upstream["provid"] == target].reset_index(drop=True)
        if upstream.empty:
            raise SystemExit(f"Provid not found in {UPSTREAM_CSV}: {target}")

    groups = list(upstream.groupby("provid", sort=False))
    print(f"{len(groups)} asteroids ({len(upstream)} solutions) to classify")
    done = mv.provids_in_outputs(RESULTS_CSV)
    t0 = time.perf_counter()
    classified = []
    no_data = []
    skipped = []

    for i, (provid, sols) in enumerate(groups, start=1):
        if provid in done:
            print(f"{provid}: already in taxonomies.csv, skip")
            skipped.append(provid)
            continue
        # --> Classify every solution of this asteroid.
        rows = mvroc_taxonomy_asteroid(sols, provid)
        done.add(provid)
        if any(row["taxonomy_lsst"] != NO_DATA for row in rows):
            classified.append(provid)
        else:
            no_data.append(provid)
        elapsed = time.perf_counter() - t0
        print(
            f"  elapsed: {elapsed / 60.0:.1f} m ({i}/{len(groups)}), "
            f"classified={len(classified)}, no data={len(no_data)}"
        )

    print()
    print(f"Classified: {len(classified)}")
    print(f"No data: {len(no_data)}")
    print(f"Skipped: {len(skipped)}")

    # --> Catalogue summary and overview figure over the whole CSV.
    if target.lower() == "all":
        data = print_taxonomies_summary(pd.read_csv(RESULTS_CSV))
        if not data.empty:
            mvroc_taxonomy_overview_plot(data)
    print(f"Done in {(time.perf_counter() - t0) / 60.0:.1f} m -> {OUT_DIR}")

if __name__ == "__main__":
    mvroc_taxonomies()
