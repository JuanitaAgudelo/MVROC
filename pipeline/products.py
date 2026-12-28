#!/usr/bin/env python3
"""Write the public MVROC products from the catalogue stage.

Stage: products
Upstream: mvroc (outputs/mvroc/mvroc.csv), classification, mois, mics,
dynamics, foldings figures and solutions figures
Downstream: none; last stage

Usage (always from the pipeline/ directory):

    python products.py all
    python products.py all force

Reads the catalogue and the classification figures already written by the
pipeline. Writes the public products under ../products/: the orbital-class
histogram in gallery/, the LaTeX reports and their markdown versions in
reports/, the folding and solution figures used for public classification,
the literature-period figure against Greenstreet et al., Vavilov et al.
and SBDB, the taxonomy overview, the period-diameter figure with the
cohesion curves of Vavilov et al. (2026), a dated catalogue release,
mvroc_latest.csv,
RELEASE.md and mvroc_quickstart.ipynb. The stage log is
outputs/products/products.log.
"""

import datetime
import json
import os
import re
import shutil
import sys
import time

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter

import classification as cl
import mvroc as mc
import mvroc_common as mv
import taxonomies as tx

# ---------------------------------------------------------------------------
# Products constants
# ---------------------------------------------------------------------------
OUT_DIR = "outputs/products"
LOG_FILE = f"{OUT_DIR}/products.log"
PRODUCTS_DIR = "../products"
GALLERY_DIR = f"{PRODUCTS_DIR}/gallery"
FIGURES_DIR = f"{PRODUCTS_DIR}/figures"
RELEASES_DIR = f"{PRODUCTS_DIR}/releases"
REPORTS_DIR = f"{PRODUCTS_DIR}/reports"
HISTOGRAM_PNG = f"{GALLERY_DIR}/orbital_distribution.png"
LITERATURE_PNG = f"{GALLERY_DIR}/mvroc_vs_literature_periods.png"
TAXONOMY_PNG = f"{GALLERY_DIR}/mic_taxonomies.png"
PERIOD_DIAMETER_PNG = f"{GALLERY_DIR}/period_vs_diameter.png"
PAPER_FIGS = "../paper/figs"
PAPER_TAXONOMY_PNG = f"{PAPER_FIGS}/mic_tax.png"
PAPER_PERIOD_DIAMETER_PNG = f"{PAPER_FIGS}/period_vs_diameter.png"
VAVILOV_CSV = "inputs/vavilov_et_al_2026.csv"
COUNTS_TEX = f"{REPORTS_DIR}/tab_pipeline.tex"
FAST_ROTATORS_TEX = f"{REPORTS_DIR}/tab_fastrotators.tex"
FAST_ROTATORS_TEX_B = f"{REPORTS_DIR}/tab_fastrotators_b.tex"
FAST_ROTATOR_PAGE = 36
PIPELINE_MD = f"{REPORTS_DIR}/pipeline.md"
FAST_ROTATORS_MD = f"{REPORTS_DIR}/fastrotators.md"
FAST_ROTATOR_H = 1.0
GALLAPP_MULTI = "outputs/foldings/foldings_figures/.gallapp_multi"
SELECT_PANELS = {"1", "2", "3", "4", "5"}
SBDB_CLASS = "6"
GREENSTREET_CLASS = "7"
TAXONOMY_LETTERS = {"A", "B", "C", "D", "L", "Q", "S", "V", "X"}
SOLUTIONS_CSV = mv.SOLUTIONS_CSV
TAXONOMIES_CSV = "outputs/taxonomies/taxonomies.csv"
CROSSMATCHES_CSV = mv.CROSSMATCHES_CSV
STATES_PARQUET = mv.STATES_PARQUET

# --> Values the current pipeline cannot compute: the linked-object count of
#     the example (current unique provid is one lower), earlier catalogue
#     yields, the sparse-observation threshold, and the earlier Trojan and
#     Hilda counts of the dynamical review.
COUNT_CONSTANTS = {
    "NumSSObjects": "300,993\\xspace",
    "NumDense": "5,030\\xspace",
    "NumMVROC": "508\\xspace",
    "NumShapes": "508\\xspace",
    "NumResonant": "8\\xspace",
    "NumSparse": "20\\xspace",
    "NumMOITrojans": "147\\xspace",
    "NumMOIHildas": "40\\xspace",
    "NumMICHildas": "3\\xspace",
    "EccTrojans": "0.2",
    "IncTrojans": "32",
    "EccHildas": "0.33",
}
NOTEBOOK_FILE = f"{PRODUCTS_DIR}/mvroc_quickstart.ipynb"
RELEASE_MD = f"{PRODUCTS_DIR}/RELEASE.md"
LATEST_LINK = f"{PRODUCTS_DIR}/mvroc_latest.csv"
STALE_PRODUCTS = [
    f"{RELEASES_DIR}/mvroc_latest.csv",
    f"{RELEASES_DIR}/read_mvroc.ipynb",
]
MVROC_CSV = mc.RESULTS_CSV
MOIS_PARQUET = mv.MOIS_PARQUET
MICS_CSV = mv.MICS_CSV
DYNAMICS_MOIS_CSV = "outputs/dynamics/dynamics_mois.csv"
DYNAMICS_MICS_CSV = "outputs/dynamics/dynamics_mics.csv"
FOLDING_FIGURES = "outputs/foldings/foldings_figures"
SOLUTION_FIGURES = "outputs/solutions/solutions_figures"
PUBLIC_FOLDING_FIGURES = f"{FIGURES_DIR}/folding_figures"
PUBLIC_SOLUTION_FIGURES = f"{FIGURES_DIR}/solution_figures"
UPSTREAM_FILES = [
    MVROC_CSV,
    mc.CLASSIFICATION_CSV,
    mc.ORBITS_CSV,
    MOIS_PARQUET,
    MICS_CSV,
    DYNAMICS_MOIS_CSV,
    DYNAMICS_MICS_CSV,
    SOLUTIONS_CSV,
    TAXONOMIES_CSV,
    CROSSMATCHES_CSV,
    STATES_PARQUET,
    mv.OBSERVATIONS_PARQUET,
    GALLAPP_MULTI,
]
RELEASE_TABLE = [
    ("Observation rows", "NumObsRows"),
    ("Rubin designations matched to the MPC", "NumRubin"),
    ("Distinct MPC objects", "NumMPC"),
    ("MOI Rubin designations (at least 100 observations)", "NumMOIs"),
    ("MOI observations", "NumMOIObs"),
    ("MIC asteroids (visual selection)", "NumMICs"),
    ("Rotation solutions", "NumSols"),
    ("MIC with a Greenstreet flag", "NumGreenstreet"),
    ("MIC with an SBDB flag", "NumSBDB"),
    ("MIC with either literature flag", "NumLit"),
    ("MIC without a literature flag", "NumNoLit"),
]
UPSTREAM_DIRS = [FOLDING_FIGURES, SOLUTION_FIGURES]

# ---------------------------------------------------------------------------
# Orbital-class histogram
# ---------------------------------------------------------------------------
def shared_class_order(panel_counts):
    """Orbital classes present in at least one histogram panel.

    Parameters
    ----------
    panel_counts : list of pandas.Series
        Class counts of each panel, indexed by CLASS_ORDER.

    Returns
    -------
    list of str
        Classes in CLASS_ORDER that have a positive count in any panel.

    Examples
    --------
    >>> shared_class_order([pd.Series({"ATE": 1, "MBA": 3}), pd.Series({"ATE": 0, "MBA": 2})])
    ['ATE', 'MBA']
    """
    present = pd.Series(0, index=cl.CLASS_ORDER, dtype=int)
    for counts in panel_counts:
        present = present.add(counts.reindex(cl.CLASS_ORDER, fill_value=0), fill_value=0)
    return list(present[present > 0].index)


def percent_label(value, total):
    """Percentage of a class count, with two significant digits.

    Parameters
    ----------
    value : int
        Objects in the class.
    total : int
        Objects in the panel.

    Returns
    -------
    str
        Percentage followed by %. A zero count or an empty panel is 0%.

    Examples
    --------
    >>> percent_label(278156, 297959)
    '93%'
    >>> percent_label(39, 297959)
    '0.013%'
    >>> percent_label(0, 739)
    '0%'
    """
    if total <= 0 or value <= 0:
        return "0%"
    return f"{100.0 * float(value) / float(total):.2g}%"


def draw_class_panel(ax, counts, title, show_xlabel):
    """Draw one orbital-class histogram panel.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        Panel that receives the bars.
    counts : pandas.Series
        Class counts on the shared class axis. A zero count is drawn
        as an empty bar and labelled with 0 and 0%.
    title : str
        Panel title.
    show_xlabel : bool
        Write the class labels and the axis title. False on the upper
        panels of the shared x-axis.

    Returns
    -------
    None
        Draws the bars, labels and log axis on ax.

    Examples
    --------
    >>> fig, ax = plt.subplots()
    >>> draw_class_panel(ax, pd.Series({"MBA": 3, "ATE": 0}), "All", True)
    >>> plt.close(fig)
    """
    x_positions = np.arange(len(counts))
    values = counts.to_numpy()
    total = int(values.sum())
    # --> A log axis cannot show a bar of height zero. Keep the class on
    #     the shared axis and mark the empty count with a null bar.
    bars = ax.bar(
        x_positions,
        np.where(values > 0, values, np.nan),
        color="steelblue",
        edgecolor="black",
        width=0.7,
    )
    tick_labels = [cl.CLASS_DISPLAY.get(code, code) for code in counts.index]
    ax.set_xticks(x_positions)
    ax.set_xticklabels(tick_labels, rotation=45, ha="right")
    ax.set_yscale("log")
    ax.set_ylabel("Number")
    ax.set_title(title)
    ax.grid(axis="y", which="both", linestyle="--", alpha=0.3)
    ax.set_axisbelow(True)
    positive = values[values > 0]
    if len(positive):
        ax.set_ylim(0.8, positive.max() * 5)
    if show_xlabel:
        ax.set_xlabel("Orbital class")
    else:
        ax.tick_params(labelbottom=False)
    baseline = ax.get_ylim()[0]
    for bar, value in zip(bars, values):
        label = f"{int(value):,}\n{percent_label(value, total)}"
        if value > 0:
            ax.annotate(
                label,
                xy=(bar.get_x() + bar.get_width() / 2, value),
                xytext=(0, 3),
                textcoords="offset points",
                ha="center",
                va="bottom",
                fontsize=7,
            )
        else:
            ax.annotate(
                label,
                xy=(bar.get_x() + bar.get_width() / 2, baseline),
                xytext=(0, 3),
                textcoords="offset points",
                ha="center",
                va="bottom",
                fontsize=7,
                color="0.35",
            )


def save_png(fig, path, skip_watermark=()):
    """Write a PNG with the MVROC watermark on every main axes.

    Parameters
    ----------
    fig : matplotlib.figure.Figure
        Figure to save (closed after writing).
    path : str
        Output path (.png).
    skip_watermark : sequence of matplotlib.axes.Axes
        Main axes that keep the figure free of the watermark.

    Returns
    -------
    str
        Path written.

    Examples
    --------
    >>> fig, ax = plt.subplots()
    >>> ax.plot([0, 1], [0, 1])
    >>> save_png(fig, "../products/gallery/_tmp_demo.png")
    '../products/gallery/_tmp_demo.png'
    """
    fig.canvas.draw()
    inset_ids = {
        id(child) for ax in fig.axes for child in getattr(ax, "child_axes", ())
    }
    skip_ids = {id(ax) for ax in skip_watermark}
    for ax in fig.axes:
        is_colorbar = (
            ax.get_label() == "<colorbar>"
            or getattr(ax, "_colorbar", None) is not None
        )
        if id(ax) in inset_ids or id(ax) in skip_ids or is_colorbar:
            continue
        ax.text(
            1,
            1,
            "MVROC",
            rotation=270,
            ha="left",
            va="top",
            transform=ax.transAxes,
            color="pink",
            alpha=0.55,
            fontsize=12,
            zorder=100,
        )
    fig.savefig(path, dpi=mv.DPI)
    plt.close(fig)
    return path


def literature_name_key(value):
    """Designation used to match a literature row to the catalogue.

    Parameters
    ----------
    value : object
        Provid, MPC designation, permanent number or literature name.

    Returns
    -------
    str
        Stripped name. A trailing .0 is removed from an integer read as float.

    Examples
    --------
    >>> literature_name_key(110253.0)
    '110253'
    """
    if value is None or (isinstance(value, float) and np.isnan(value)):
        return ""
    text = str(value).strip()
    if not text or text.lower() == "nan":
        return ""
    if text.endswith(".0") and text[:-2].isdigit():
        text = text[:-2]
    return text


def catalogue_name_index(catalogue):
    """Catalogue provids reached by each designation carried in mvroc.csv.

    Parameters
    ----------
    catalogue : pandas.DataFrame
        mvroc.csv, with provid and the MPC names of each solution.

    Returns
    -------
    dict
        Designation -> list of catalogue provids.

    Examples
    --------
    >>> "2025 MN25" in catalogue_name_index(pd.read_csv(MVROC_CSV))
    True
    """
    index = {}
    name_columns = [
        column
        for column in ("provid", "provid_mpc", "mpc_designation", "permid")
        if column in catalogue.columns
    ]
    for row in catalogue.drop_duplicates("provid").itertuples(index=False):
        provid = literature_name_key(row.provid)
        if not provid:
            continue
        for column in name_columns:
            key = literature_name_key(getattr(row, column))
            if not key:
                continue
            keys = [key]
            if key.startswith("(") and ")" in key:
                number = key[1:key.index(")")].strip()
                if number:
                    keys.append(number)
            for name in keys:
                index.setdefault(name, [])
                if provid not in index[name]:
                    index[name].append(provid)
    return index


def vavilov_period_pairs(catalogue):
    """Catalogue solutions matched to a Vavilov et al. (2026) period.

    Parameters
    ----------
    catalogue : pandas.DataFrame
        mvroc.csv, with p_rot_h, H_r and the designation columns.

    Returns
    -------
    pandas.DataFrame
        One row per matched solution. Columns provid, solution_id,
        p_rot_h, H_r, p_literature_h and literature_catalog.

    Examples
    --------
    >>> vavilov_period_pairs(pd.read_csv(MVROC_CSV)).provid.nunique() >= 1
    True
    """
    columns = ["provid", "solution_id", "p_rot_h", "H_r", "p_literature_h", "literature_catalog"]
    if not os.path.isfile(VAVILOV_CSV):
        raise SystemExit(f"Missing Vavilov table: {VAVILOV_CSV}")
    table = pd.read_csv(VAVILOV_CSV)
    index = catalogue_name_index(catalogue)
    rows = []
    provids = catalogue["provid"].map(literature_name_key)
    for record in table.itertuples(index=False):
        key = literature_name_key(record.designation)
        period = pd.to_numeric(record.period_h, errors="coerce")
        if not key or pd.isna(period) or float(period) <= 0:
            continue
        for provid in index.get(key, []):
            part = catalogue.loc[
                provids == provid, ["provid", "solution_id", "p_rot_h", "H_r"]
            ].copy()
            if part.empty:
                continue
            part["p_literature_h"] = float(period)
            part["literature_catalog"] = "vavilov"
            rows.append(part)
    if not rows:
        return pd.DataFrame(columns=columns)
    return pd.concat(rows, ignore_index=True)


def literature_period_pairs(catalogue):
    """Catalogue solutions that have a published rotation period.

    Parameters
    ----------
    catalogue : pandas.DataFrame
        mvroc.csv, with p_rot_h, H_r and the literature period columns.

    Returns
    -------
    pandas.DataFrame
        One row per solution and literature source. Columns provid,
        solution_id, p_rot_h, p_literature_h, H_r and literature_catalog.

    Examples
    --------
    >>> literature_period_pairs(pd.read_csv(MVROC_CSV)).literature_catalog.nunique() >= 1
    True
    """
    rows = []
    sources = (
        ("g2026", "g2026_period_lsm_hr", "g2026_period_fourier_hr"),
        ("sbdb", "sbdb_rot_per", None),
    )
    keep = ["provid", "solution_id", "p_rot_h", "H_r"]
    for catalog, primary, fallback in sources:
        period = pd.to_numeric(catalogue[primary], errors="coerce")
        if fallback is not None:
            period = period.fillna(pd.to_numeric(catalogue[fallback], errors="coerce"))
        part = catalogue.loc[period.notna() & (period > 0), keep].copy()
        part["p_literature_h"] = period.loc[part.index]
        part["literature_catalog"] = catalog
        rows.append(part)
    rows.append(vavilov_period_pairs(catalogue))
    rows = [part for part in rows if len(part)]
    if not rows:
        return pd.DataFrame(
            columns=keep + ["p_literature_h", "literature_catalog"]
        )
    return pd.concat(rows, ignore_index=True)


def literature_periods_plot(catalogue):
    """Plot catalogue periods against Greenstreet et al., Vavilov et al. and SBDB.

    Parameters
    ----------
    catalogue : pandas.DataFrame
        mvroc.csv of the current release.

    Returns
    -------
    str
        Path of the written PNG.

    Examples
    --------
    >>> literature_periods_plot(pd.read_csv(MVROC_CSV))
    '../products/gallery/mvroc_vs_literature_periods.png'
    """
    pairs = literature_period_pairs(catalogue)
    if pairs.empty:
        raise SystemExit("No literature rotation periods in the catalogue.")

    x_all = pairs["p_literature_h"].to_numpy(dtype=float)
    y_all = pairs["p_rot_h"].to_numpy(dtype=float)
    h_all = pd.to_numeric(pairs["H_r"], errors="coerce").to_numpy(dtype=float)
    lo = max(float(min(x_all.min(), y_all.min()) * 0.7), 0.1)
    hi = float(max(x_all.max(), y_all.max()) * 1.4)
    line = np.array([lo, hi])
    panels = (
        (
            "Literature",
            (
                ("g2026", "D", "Greenstreet et al."),
                ("vavilov", "^", "Vavilov et al."),
            ),
        ),
        (
            "SBDB",
            (("sbdb", "s", "SBDB"),),
        ),
    )
    h_finite = h_all[np.isfinite(h_all)]
    if len(h_finite) == 0:
        h_vmin, h_vmax = 14.0, 20.0
    else:
        h_vmin = float(np.nanpercentile(h_finite, 5))
        h_vmax = float(np.nanpercentile(h_finite, 95))
        if h_vmax <= h_vmin:
            h_vmax = h_vmin + 1.0

    fig = plt.figure(figsize=(12.4, 6.4))
    axes = [
        fig.add_subplot(1, 2, 1),
        fig.add_subplot(1, 2, 2),
    ]
    axes[1].sharex(axes[0])
    axes[1].sharey(axes[0])
    scatters = []
    for ax, (title, series) in zip(axes, panels):
        panel = pairs[pairs["literature_catalog"].isin([item[0] for item in series])]
        n_obj = int(panel["provid"].nunique()) if len(panel) else 0
        n_sol = int(panel.drop_duplicates(["provid", "solution_id"]).shape[0]) if len(panel) else 0
        legend_handles = []
        for catalog, marker, label in series:
            part = pairs[pairs["literature_catalog"] == catalog]
            x = part["p_literature_h"].to_numpy(dtype=float)
            y = part["p_rot_h"].to_numpy(dtype=float)
            h = pd.to_numeric(part["H_r"], errors="coerce").to_numpy(dtype=float)
            n_ref_obj = int(part["provid"].nunique()) if len(part) else 0
            n_ref_sol = int(part.drop_duplicates(["provid", "solution_id"]).shape[0]) if len(part) else 0
            for _, group in part.groupby("provid", sort=False):
                if len(group) < 2:
                    continue
                ordered = group.sort_values("p_rot_h")
                ax.plot(
                    ordered["p_literature_h"].to_numpy(dtype=float),
                    ordered["p_rot_h"].to_numpy(dtype=float),
                    color="0.55",
                    lw=0.8,
                    alpha=0.45,
                    zorder=2.5,
                )
            has_h = np.isfinite(h)
            if np.any(has_h):
                scatter = ax.scatter(
                    x[has_h],
                    y[has_h],
                    s=46.0,
                    c=h[has_h],
                    cmap=plt.cm.viridis_r,
                    vmin=h_vmin,
                    vmax=h_vmax,
                    marker=marker,
                    zorder=3,
                    edgecolors="0.15",
                    linewidths=0.45,
                    alpha=0.9,
                )
                scatters.append(scatter)
            if np.any(~has_h):
                ax.scatter(
                    x[~has_h],
                    y[~has_h],
                    s=46.0,
                    color="0.65",
                    marker=marker,
                    zorder=2.8,
                    edgecolors="0.15",
                    linewidths=0.45,
                    alpha=0.85,
                )
            legend_handles.append(
                Line2D(
                    [0],
                    [0],
                    linestyle="none",
                    marker=marker,
                    markersize=6.5,
                    markerfacecolor="0.45",
                    markeredgecolor="0.15",
                    markeredgewidth=0.45,
                    label=f"{label} ({n_ref_obj} asteroids, {n_ref_sol} solutions)",
                )
            )
        ax.plot(line, line, color="0.45", lw=1.2, zorder=2)
        ax.plot(line, 2.0 * line, color="C1", lw=1, ls="--", zorder=2)
        ax.plot(line, 0.5 * line, color="C2", lw=1, ls="--", zorder=2)
        legend_handles.extend(
            [
                Line2D([0], [0], color="0.45", lw=1.2, label="1:1"),
                Line2D([0], [0], color="C1", lw=1, ls="--", label="2:1"),
                Line2D([0], [0], color="C2", lw=1, ls="--", label="1:2"),
            ]
        )
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(lo, hi)
        ax.set_ylim(lo, hi)
        ax.set_xlabel(r"Literature $P_{\mathrm{rot}}$ [h]")
        ax.grid(True, which="both", alpha=0.3)
        ax.set_box_aspect(1)
        ax.legend(handles=legend_handles, loc="upper left", frameon=True, fontsize=7.0)
        ax.set_title(f"{title} ({n_obj} asteroids, {n_sol} solutions)")

    axes[0].set_ylabel(r"MVROC folding solution $P_{\mathrm{rot}}$ [h]")
    plt.setp(axes[1].get_yticklabels(), visible=False)
    fig.subplots_adjust(left=0.08, right=0.90, top=0.90, bottom=0.12, wspace=0.06)
    if scatters and np.any(np.isfinite(h_all)):
        cax = fig.add_axes([0.92, 0.18, 0.015, 0.62])
        cbar = fig.colorbar(scatters[0], cax=cax)
        cbar.set_label(r"$H_r$ [mag]")
    return save_png(fig, LITERATURE_PNG, skip_watermark=(axes[0],))


# Cohesion curves of Vavilov et al. (2026), Figure 4. The disruption
# criterion is that of Sánchez and Scheeres. The density is 1.5 g/cm3,
# and the friction angle is pi/2.
G_SI = 6.67430e-11
RHO_COHESION = 1500.0
PHI_COHESION = np.pi / 2.0
COHESION_CURVES = (
    (1.0, "1 Pa"),
    (100.0, "1 hPa"),
    (1.0e3, "1 kPa"),
    (1.0e4, "10 kPa"),
    (1.0e5, "100 kPa"),
    (1.0e6, "1 MPa"),
    (1.0e7, "10 MPa"),
)
COHESION_LABEL_BOX = {
    "boxstyle": "square,pad=0.35",
    "facecolor": "white",
    "edgecolor": "black",
    "linewidth": 0.6,
}


def taxonomy_overview_table(taxonomies):
    """Solutions of the asteroids that keep one letter class.

    Parameters
    ----------
    taxonomies : pandas.DataFrame
        taxonomies.csv rows.

    Returns
    -------
    pandas.DataFrame
        Solutions with colours whose asteroid has the same letter class
        in every solution that has colours.
    """
    data = taxonomies[taxonomies["taxonomy_lsst"].astype(str) != tx.NO_DATA].copy()
    if data.empty:
        return data
    summary = data.groupby("provid")["taxonomy_lsst"].apply(
        lambda classes: tx.object_class(list(classes))[0]
    )
    data["object_class"] = data["provid"].map(summary)
    return data[data["object_class"].isin(tx.CLASSES)].copy()


def taxonomy_overview_plot(taxonomies):
    """Taxonomy plane of the MIC solutions with one class.

    The indeterminate and unclassified solutions are left out. The
    figure is the public overview previously written by taxonomies.py.

    Parameters
    ----------
    taxonomies : pandas.DataFrame
        taxonomies.csv rows.

    Returns
    -------
    str
        Path of the written PNG.
    """
    cons = taxonomy_overview_table(taxonomies)
    if cons.empty:
        raise SystemExit("No asteroid with one taxonomic class.")
    fig, ax = plt.subplots(figsize=(12, 7.2), layout="constrained")
    tx.taxonomy_plane(ax, cons["slope_lsst"], cons["i_z"])
    for cls in sorted(cons["taxonomy_lsst"].unique()):
        part = cons[cons["taxonomy_lsst"] == cls]
        ax.errorbar(
            part["slope_lsst"],
            part["i_z"],
            xerr=part["slope_lsst_err"],
            yerr=part["i_z_err"],
            fmt="o",
            ms=8,
            color=tx.CLASS_COLORS[cls],
            mec="k",
            mew=0.6,
            elinewidth=0.8,
            alpha=0.9,
            zorder=4,
            label=(
                f"{cls} ({part['provid'].nunique()} asteroids, "
                f"{len(part)} solutions)"
            ),
        )
    ax.set_title(
        "MVROC: same class in every solution "
        f"({cons['provid'].nunique()} asteroids)",
        fontsize=14,
    )
    ax.legend(loc="lower left", fontsize=11, framealpha=0.9)
    fig.suptitle("MVROC taxonomies (Carruba et al. 2026 boxes, LSST)", fontsize=15)
    return save_png(fig, TAXONOMY_PNG)


NO_CLASS = "no class."
NO_CLASS_COLOR = "#9A9A9A"
# Class colours for the size taxonomy in mvroc.csv. Letter classes
# shared with the colour taxonomy keep the colours of the taxonomy
# plane. M and K appear only in the classy classification.
SIZE_CLASS_COLORS = dict(tx.CLASS_COLORS)
SIZE_CLASS_COLORS.update({"M": "#E69F00", "K": "#56B4E9"})
HPA_COHESION = 100.0
KPA_COHESION = 1000.0
TEN_KPA_COHESION = 10000.0
SPIN_LIMIT_H = 2.2


def taxonomy_plot_label(label):
    """Legend label of one calculated taxonomy.

    Letter classes keep their letter. Solutions without a letter
    class share the label no class.

    Parameters
    ----------
    label : str
        taxonomy_size of the solution.

    Returns
    -------
    str
    """
    label = str(label)
    if label in SIZE_CLASS_COLORS:
        return label
    return NO_CLASS


def taxonomy_color(label):
    """Colour of one calculated taxonomy.

    Letter classes shared with the colour taxonomy keep the colours
    of the taxonomy plane. M and K use the size-class colours.
    Solutions without a letter class share one grey.

    Parameters
    ----------
    label : str
        taxonomy_size of the solution, or the no-class label.

    Returns
    -------
    str
    """
    label = taxonomy_plot_label(label)
    if label in SIZE_CLASS_COLORS:
        return SIZE_CLASS_COLORS[label]
    return NO_CLASS_COLOR


def taxonomy_plot_order(labels):
    """Taxonomy labels in legend order.

    Parameters
    ----------
    labels : iterable of str
        taxonomy_size values.

    Returns
    -------
    list of str
    """
    present = set(taxonomy_plot_label(label) for label in labels)
    order = list(SIZE_CLASS_COLORS) + [NO_CLASS]
    return [label for label in order if label in present]


def float_tick(value, _position):
    """Log-axis tick written as a decimal number.

    Parameters
    ----------
    value : float
        Tick position.
    _position : int
        Tick index, unused.

    Returns
    -------
    str
        Empty when the value is not positive, otherwise the number
        without scientific notation.

    Examples
    --------
    >>> float_tick(0.1, 0)
    '0.1'
    >>> float_tick(1.0, 0)
    '1'
    """
    if not np.isfinite(value) or value <= 0:
        return ""
    return f"{value:g}"


def cohesion_period_h(diameter_km, cohesion_pa):
    """Shortest rotation period held by a given cohesion.

    The curve follows Vavilov et al. (2026). For a sphere the
    gravitational term is 4 pi G rho / 3. With the friction angle
    pi/2 the cohesion term is half the yield strength divided by
    rho R^2. The period is returned in hours.

    Parameters
    ----------
    diameter_km : array-like
        Diameter in km.
    cohesion_pa : float
        Cohesive strength in pascal.

    Returns
    -------
    numpy.ndarray
        Critical rotation period in hours.
    """
    radius_m = 0.5 * np.asarray(diameter_km, dtype=float) * 1000.0
    omega_g2 = (4.0 / 3.0) * np.pi * G_SI * RHO_COHESION
    factor = (3.0 - np.sin(PHI_COHESION)) / (3.0 + np.sin(PHI_COHESION))
    omega2 = omega_g2 + factor * float(cohesion_pa) / (
        RHO_COHESION * radius_m ** 2
    )
    return 2.0 * np.pi / np.sqrt(omega2) / 3600.0


def required_cohesion_pa(diameter_km, period_h):
    """Cohesion required to keep the observed spin bound.

    The inverse of the spherical form of the Vavilov et al. (2026)
    curves. A non-positive value means that self-gravity alone is
    enough.

    Parameters
    ----------
    diameter_km, period_h : array-like
        Diameter in km and rotation period in hours.

    Returns
    -------
    numpy.ndarray
        Required cohesion in pascal.
    """
    radius_m = 0.5 * np.asarray(diameter_km, dtype=float) * 1000.0
    period_h = np.asarray(period_h, dtype=float)
    omega = 2.0 * np.pi / (period_h * 3600.0)
    omega_g2 = (4.0 / 3.0) * np.pi * G_SI * RHO_COHESION
    factor = (3.0 - np.sin(PHI_COHESION)) / (3.0 + np.sin(PHI_COHESION))
    return (omega ** 2 - omega_g2) * RHO_COHESION * radius_m ** 2 / factor


def spin_marker(period_h, cohesion_pa):
    """Marker of one solution from its period and required cohesion.

    Parameters
    ----------
    period_h : float
        Rotation period in hours.
    cohesion_pa : float
        Required cohesion in pascal.

    Returns
    -------
    str
        square, pentagon, triangle, diamond or star.
    """
    if cohesion_pa > TEN_KPA_COHESION:
        return "star"
    if cohesion_pa > KPA_COHESION:
        return "diamond"
    if period_h < FAST_ROTATOR_H:
        return "triangle"
    if period_h < SPIN_LIMIT_H and cohesion_pa > HPA_COHESION:
        return "pentagon"
    return "square"


def cohesion_label_anchor(diameters, periods, obstacles, occupied, limits):
    """Point on a cohesion curve where its label stays off the data.

    The label is centred on the curve. The chosen point keeps a margin
    from the axes and from the plotted solutions, and it stays apart
    from the labels already placed on the same panel.

    Parameters
    ----------
    diameters, periods : numpy.ndarray
        Curve samples, diameter in km and period in hours.
    obstacles : numpy.ndarray
        Plotted points, shape (n, 2), diameter and period.
    occupied : list of tuple
        Label anchors already placed on this panel.
    limits : tuple
        xmin, xmax, ymin, ymax of the panel.

    Returns
    -------
    tuple or None
        Diameter and period of the label, or None if the curve is
        outside the panel.
    """
    xmin, xmax, ymin, ymax = limits
    # Keep the white label box off the lower axis. A curve that stays
    # below that floor is labelled at its highest point inside the panel.
    floor = ymin * (1.9 if ymin < 0.08 else 1.75)
    visible = (
        (diameters >= xmin * 10 ** 0.05)
        & (diameters <= xmax / 10 ** 0.05)
        & (periods >= ymin)
        & (periods <= ymax / 10 ** 0.06)
    )
    index = np.flatnonzero(visible)
    if index.size == 0:
        return None
    if obstacles.size:
        obs = np.log10(obstacles)

    def gaps(pick):
        x = float(diameters[pick])
        y = float(periods[pick])
        point = np.log10([x, y])
        clearance = 1.0
        if obstacles.size:
            clearance = float(
                np.min(np.hypot(obs[:, 0] - point[0], obs[:, 1] - point[1]))
            )
        separation = 1.0
        if occupied:
            other = np.log10(np.asarray(occupied, dtype=float))
            separation = float(
                np.min(np.hypot(other[:, 0] - point[0], other[:, 1] - point[1]))
            )
        return x, y, clearance, separation

    clear = []
    fallback = None
    fallback_score = -np.inf
    for pick in index:
        x, y, clearance, separation = gaps(pick)
        score = clearance + 0.4 * separation
        if score > fallback_score:
            fallback_score = score
            fallback = (x, y)
        if y >= floor and clearance >= 0.13 and separation >= 0.16:
            clear.append((y, x))
    if clear:
        y, x = min(clear)
        return (x, y)
    return fallback


# Label anchors for the fast rotators on the period-diameter figure.
# Each name sits near its point, off the diameter bar and the other names.
FAST_ROTATOR_LABELS = {
    "2025 HZ6": (0.016, 0.42),
    "2025 ME68": (0.070, 1.12),
    "2025 MU15": (0.095, 0.36),
    "2025 HH67": (0.070, 0.255),
    "2025 KQ25": (0.115, 0.50),
    "2025 MN25": (0.28, 0.33),
    "2026 DJ38": (0.22, 0.70),
    "2025 HL54": (0.28, 0.58),
    "2025 HF75": (0.095, 0.82),
    "2025 MU8": (0.95, 0.98),
    "2014 UZ235": (3.15, 0.66),
    "2006 VO46": (2.15, 0.50),
    "2015 DO280": (1.70, 0.40),
    "2021 RF115": (0.28, 0.28),
    "2025 MG56": (0.62, 0.24),
    "2025 MV71": (0.55, 0.185),
    "2025 MN74": (3.20, 0.175),
    "2016 UO174": (3.40, 0.88),
}


def place_fr_labels(panel, targets, limits, obstacles):
    """Place one asteroid name beside each fast rotator.

    Candidate positions are tried in log diameter and log period.
    A label is kept only if its box stays inside the panel and does
    not cover a point or a label already placed.

    Parameters
    ----------
    panel : matplotlib.axes.Axes
        Period-diameter panel, already in logarithmic scales.
    targets : list of tuple
        provid, diameter in km and period in hours.
    limits : tuple
        xmin, xmax, ymin, ymax of the panel.
    obstacles : numpy.ndarray
        Diameter and period samples that the label must not cover.
    """
    xmin, xmax, ymin, ymax = limits
    log_limits = np.log10([xmin, xmax, ymin, ymax])
    # Half-size of an asteroid name, in decades, on this panel.
    half_x = 0.155
    half_y = 0.036
    offsets = [
        (0.22, 0.050),
        (0.22, -0.055),
        (-0.23, 0.050),
        (-0.23, -0.055),
        (0.22, 0.100),
        (0.22, -0.105),
        (-0.23, 0.100),
        (-0.23, -0.105),
        (0.28, 0.000),
        (-0.29, 0.000),
        (0.00, 0.095),
        (0.00, -0.100),
        (0.28, 0.080),
        (-0.29, -0.085),
        (0.34, 0.045),
        (-0.35, -0.050),
        (0.34, -0.090),
        (-0.35, 0.095),
    ]
    placed = []
    if obstacles.size:
        points = np.log10(obstacles)
    else:
        points = np.log10([[x, y] for _, _, x, y in targets])
    for provid, x, y in targets:
        if provid in FAST_ROTATOR_LABELS:
            label_x, label_y = FAST_ROTATOR_LABELS[provid]
            panel.text(
                label_x,
                label_y,
                provid,
                color="#B00020",
                fontsize=6.5,
                ha="center",
                va="center",
                zorder=5,
                clip_on=True,
            )
            continue
        origin = np.log10([x, y])
        chosen = None
        fallback = None
        fallback_hits = None
        for dx, dy in offsets:
            centre = origin + [dx, dy]
            if (
                centre[0] - half_x < log_limits[0]
                or centre[0] + half_x > log_limits[1]
                or centre[1] - half_y < log_limits[2]
                or centre[1] + half_y > log_limits[3]
            ):
                continue
            point_hits = int(
                np.count_nonzero(
                    (np.abs(points[:, 0] - centre[0]) < half_x + 0.025)
                    & (np.abs(points[:, 1] - centre[1]) < half_y + 0.020)
                )
            )
            label_hits = sum(
                abs(centre[0] - other[0]) < 2 * half_x
                and abs(centre[1] - other[1]) < 2 * half_y
                for other in placed
            )
            hits = point_hits + 3 * label_hits
            if fallback_hits is None or hits < fallback_hits:
                fallback = centre
                fallback_hits = hits
            if hits == 0:
                chosen = centre
                break
        if chosen is None:
            chosen = fallback if fallback is not None else origin + offsets[0]
        placed.append(chosen)
        panel.text(
            10 ** chosen[0],
            10 ** chosen[1],
            provid,
            color="#B00020",
            fontsize=6.5,
            ha="center",
            va="center",
            zorder=5,
            clip_on=True,
        )


def period_diameter_obstacles(rest, fast, limits, zoom=False):
    """Solutions and fast-rotator error bars inside one panel.

    Parameters
    ----------
    rest, fast : pandas.DataFrame
        Solutions drawn on the period-diameter figure.
    limits : tuple
        xmin, xmax, ymin, ymax of the panel.

    Returns
    -------
    numpy.ndarray
        Diameter and period samples used to keep the cohesion labels
        off the data.
    """
    xmin, xmax, ymin, ymax = limits
    samples = []
    for frame in (rest, fast):
        if frame.empty:
            continue
        samples.append(
            np.column_stack(
                [
                    frame["D_km"].to_numpy(dtype=float),
                    frame["p_rot_h"].to_numpy(dtype=float),
                ]
            )
        )
    if not fast.empty:
        for _, row in fast.iterrows():
            low = float(row["D_km_min"])
            high = float(row["D_km_max"])
            if not (np.isfinite(low) and np.isfinite(high) and high > low > 0):
                continue
            bar = np.geomspace(low, high, 7)
            samples.append(
                np.column_stack([bar, np.full(bar.shape, float(row["p_rot_h"]))])
            )
        for _, group in fast.groupby("provid", sort=False):
            row = group.loc[group["p_rot_h"].idxmin()]
            name_x = float(row["D_km"]) * np.array([1.08, 1.18, 1.30])
            samples.append(
                np.column_stack(
                    [name_x, np.full(name_x.shape, float(row["p_rot_h"]))]
                )
            )
    if not samples:
        return np.empty((0, 2))
    points = np.vstack(samples)
    inside = (
        np.isfinite(points[:, 0])
        & np.isfinite(points[:, 1])
        & (points[:, 0] >= xmin)
        & (points[:, 0] <= xmax)
        & (points[:, 1] >= ymin)
        & (points[:, 1] <= ymax)
    )
    return points[inside]


def period_diameter_plot(catalogue):
    """Rotation period against estimated diameter, with cohesion curves.

    Every MIC solution is drawn at its own period. The diameter and
    its range belong to the asteroid. Normal rotators are small
    squares. Solutions shorter than 2.2 h that require more than
    1 hPa are pentagons, the rapid rotators, of the same size as the
    normal rotators. Solutions shorter than 1 h are triangles, the
    fast rotators. Solutions that require more than 1 kPa and at most
    10 kPa are diamonds, the super fast rotators. Solutions that
    require more than 10 kPa are stars, the ultra fast rotators.
    Fast rotators, super fast rotators and ultra fast rotators carry
    the diameter error. The density is 1.5 g/cm3. Points are coloured
    by taxonomy_size, the class stored for the size estimate.
    Solutions of the same asteroid are joined by a vertical line.

    Parameters
    ----------
    catalogue : pandas.DataFrame
        mvroc.csv, with p_rot_h, D_km, D_km_min and D_km_max.

    Returns
    -------
    str
        Path of the written PNG.
    """
    table = catalogue.copy()
    table["provid"] = table["provid"].astype(str)
    table["p_rot_h"] = pd.to_numeric(table["p_rot_h"], errors="coerce")
    table["D_km"] = pd.to_numeric(table["D_km"], errors="coerce")
    table["D_km_min"] = pd.to_numeric(table["D_km_min"], errors="coerce")
    table["D_km_max"] = pd.to_numeric(table["D_km_max"], errors="coerce")
    table = table[
        np.isfinite(table["p_rot_h"])
        & np.isfinite(table["D_km"])
        & (table["p_rot_h"] > 0)
        & (table["D_km"] > 0)
    ]
    if table.empty:
        raise SystemExit("No MIC solution with a period and a diameter.")

    table["taxonomy_size"] = table["taxonomy_size"].fillna("").astype(str)
    table["cohesion_pa"] = required_cohesion_pa(table["D_km"], table["p_rot_h"])
    table["marker"] = [
        spin_marker(period, cohesion)
        for period, cohesion in zip(table["p_rot_h"], table["cohesion_pa"])
    ]
    fast_names = set(table.loc[table["p_rot_h"] < FAST_ROTATOR_H, "provid"])
    barred_names = set(
        table.loc[table["marker"].isin(["triangle", "diamond", "star"]), "provid"]
    )
    rest = table[~table["provid"].isin(barred_names)]
    fast = table[table["provid"].isin(fast_names)]
    barred = table[table["marker"].isin(["triangle", "diamond", "star"])]

    diameters = np.logspace(-2.3, 1.4, 700)
    fig, ax = plt.subplots(figsize=(8.4, 6.6), layout="constrained")
    ax.set_xlim(0.01, 10.0)
    ax.set_ylim(0.1, 48.0)
    for panel, zoom in ((ax, False),):
        limits = (0.01, 10.0, 0.1, 48.0)
        label_period = 0.135
        curves = []
        for cohesion, label in COHESION_CURVES:
            periods = cohesion_period_h(diameters, cohesion)
            curves.append((cohesion, diameters, periods, label))
        # Bands between successive curves. The first band, between
        # 1 Pa and 1 hPa, is the lightest; each following band is
        # darker by 0.1 in alpha.
        for band, ((_, _, upper, _), (_, _, lower, _)) in enumerate(
            zip(curves[:-1], curves[1:])
        ):
            panel.fill_between(
                diameters,
                lower,
                upper,
                color="k",
                alpha=0.1 * (band + 1),
                linewidth=0,
                zorder=0,
            )
        for _, curve_d, periods, _ in curves:
            panel.plot(
                curve_d,
                periods,
                color="k",
                lw=1.2,
                zorder=1,
            )
        normal = table[table["marker"] == "square"]
        normal_tax = normal["taxonomy_size"].map(taxonomy_plot_label)
        for cls in taxonomy_plot_order(normal["taxonomy_size"]):
            part = normal[normal_tax == cls]
            panel.scatter(
                part["D_km"],
                part["p_rot_h"],
                s=8,
                marker="s",
                color=taxonomy_color(cls),
                alpha=1.0,
                linewidths=0,
                zorder=2,
            )
        period_label_box = {
            "boxstyle": "square,pad=0.25",
            "facecolor": "white",
            "edgecolor": "none",
        }
        for period_line, label in ((2.2, "2.2 h"), (1.0, "1 h")):
            panel.axhline(
                period_line,
                color="0.25",
                ls="--",
                lw=1.0,
                zorder=1,
            )
            panel.text(
                0.0128,
                period_line,
                label,
                color="k",
                fontsize=7,
                ha="left",
                va="center",
                zorder=6,
                clip_on=True,
                bbox=period_label_box,
            )
        xmin, xmax, ymin, ymax = limits
        for _, group in table.groupby("provid", sort=False):
            if len(group) < 2:
                continue
            periods = group["p_rot_h"].to_numpy(dtype=float)
            diameter = float(group["D_km"].iloc[0])
            panel.plot(
                [diameter, diameter],
                [float(periods.min()), float(periods.max())],
                color=taxonomy_color(group["taxonomy_size"].iloc[0]),
                lw=0.8,
                alpha=0.2,
                zorder=2.5,
                solid_capstyle="butt",
            )
        rapid = table[table["marker"] == "pentagon"]
        rapid_tax = rapid["taxonomy_size"].map(taxonomy_plot_label)
        for cls in taxonomy_plot_order(rapid["taxonomy_size"]):
            part = rapid[rapid_tax == cls]
            panel.scatter(
                part["D_km"],
                part["p_rot_h"],
                s=8,
                marker="p",
                color=taxonomy_color(cls),
                alpha=1.0,
                linewidths=0,
                zorder=2,
            )
        marker_style = {
            "triangle": ("^", 36),
            "diamond": ("D", 42),
            "star": ("*", 110),
        }
        for provid, group in barred.groupby("provid", sort=False):
            ordered = group.sort_values("solution_id")
            x = ordered["D_km"].to_numpy(dtype=float)
            y = ordered["p_rot_h"].to_numpy(dtype=float)
            xerr = np.vstack(
                [
                    np.clip(x - ordered["D_km_min"].to_numpy(dtype=float), 0, None),
                    np.clip(ordered["D_km_max"].to_numpy(dtype=float) - x, 0, None),
                ]
            )
            panel.errorbar(
                x,
                y,
                xerr=xerr,
                fmt="none",
                ecolor="#B00020",
                elinewidth=0.9,
                capsize=2.0,
                zorder=4,
            )
            for marker, part in ordered.groupby("marker", sort=False):
                style, size = marker_style[marker]
                panel.scatter(
                    part["D_km"],
                    part["p_rot_h"],
                    s=size,
                    marker=style,
                    c=[taxonomy_color(value) for value in part["taxonomy_size"]],
                    alpha=1.0,
                    edgecolors="white",
                    linewidths=0.7,
                    zorder=5,
                )
        panel.set_xscale("log")
        panel.set_yscale("log")
        panel.set_xlabel("Diameter [km]")
        panel.grid(True, which="both", linestyle=":", color="k", alpha=0.1)
        panel.xaxis.set_major_formatter(FuncFormatter(float_tick))
        panel.yaxis.set_major_formatter(FuncFormatter(float_tick))
        targets = []
        for provid, group in fast.groupby("provid", sort=False):
            label_row = group.loc[group["p_rot_h"].idxmin()]
            x_label = float(label_row["D_km"])
            y_label = float(label_row["p_rot_h"])
            if xmin <= x_label <= xmax and ymin <= y_label <= ymax:
                targets.append((provid, x_label, y_label))
        targets.sort(key=lambda item: item[2])
        place_fr_labels(
            panel,
            targets,
            limits,
            period_diameter_obstacles(rest, barred, limits, zoom=zoom),
        )
        obstacles = period_diameter_obstacles(rest, barred, limits, zoom=zoom)
        occupied = []
        for cohesion, curve_d, curve_p, label in curves:
            if label == "1 Pa":
                x_label = 0.02
                y_label = float(np.interp(x_label, curve_d, curve_p))
            else:
                inside = (curve_d >= xmin) & (curve_d <= xmax)
                reaches_label = bool(
                    np.any(inside)
                    and curve_p[inside].min() <= label_period
                    and curve_p[inside].max() >= label_period
                )
                near_bottom = bool(
                    np.any(inside) and curve_p[inside].min() < 1.4 * label_period
                )
                if reaches_label and near_bottom and ymin < label_period < ymax:
                    x_label = float(np.interp(label_period, curve_p, curve_d))
                    y_label = label_period
                else:
                    anchor = cohesion_label_anchor(
                        curve_d, curve_p, obstacles, occupied, limits
                    )
                    if anchor is None:
                        continue
                    x_label, y_label = anchor
            occupied.append((x_label, y_label))
            ha = "center"
            if x_label > 0.78 * xmax:
                ha = "right"
            panel.text(
                x_label,
                y_label,
                label,
                color="k",
                fontsize=7,
                ha=ha,
                va="center",
                zorder=6,
                clip_on=True,
                bbox=COHESION_LABEL_BOX,
            )

    ax.set_ylabel("Rotation period [h]")
    ax.set_title(
        f"MVROC {table['provid'].nunique()} asteroids, {len(table)} solutions"
    )
    handles = []
    tax = table["taxonomy_size"].astype(str)
    for cls in taxonomy_plot_order(tax):
        handles.append(
            Line2D(
                [0], [0], linestyle="none", marker="o", markersize=4.5,
                markerfacecolor=taxonomy_color(cls),
                markeredgecolor=taxonomy_color(cls),
                label=cls,
            )
        )
    tax_legend = ax.legend(
        handles=handles,
        loc="upper left",
        ncol=4,
        fontsize=7,
        framealpha=0.92,
    )
    ax.add_artist(tax_legend)
    marker_handles = [
        Line2D(
            [0], [0], linestyle="none", marker="s", markersize=4,
            markerfacecolor="0.35", markeredgecolor="0.35",
            label="Normal rotators",
        ),
        Line2D(
            [0], [0], linestyle="none", marker="p", markersize=4,
            markerfacecolor="0.35", markeredgecolor="0.35",
            label="Rapid rotators",
        ),
        Line2D(
            [0], [0], linestyle="none", marker="^", markersize=6,
            markerfacecolor="0.35", markeredgecolor="white",
            label="Fast rotators",
        ),
        Line2D(
            [0], [0], linestyle="none", marker="D", markersize=5.5,
            markerfacecolor="0.35", markeredgecolor="white",
            label="Super fast rotators",
        ),
        Line2D(
            [0], [0], linestyle="none", marker="*", markersize=11,
            markerfacecolor="0.35", markeredgecolor="white",
            label="Ultra fast rotators",
        ),
    ]
    fig.canvas.draw()
    tax_box = tax_legend.get_window_extent().transformed(ax.transAxes.inverted())
    ax.legend(
        handles=marker_handles,
        loc="upper left",
        bbox_to_anchor=(0.0, tax_box.y0),
        bbox_transform=ax.transAxes,
        fontsize=7,
        framealpha=0.92,
        borderaxespad=0.2,
    )
    return save_png(fig, PERIOD_DIAMETER_PNG)


def copy_paper_figure(source, destination):
    """Copy a gallery figure into the paper figure directory.

    Parameters
    ----------
    source : str
        PNG written under ../products/gallery/.
    destination : str
        Path under ../paper/figs/.

    Returns
    -------
    str
        Destination path.
    """
    os.makedirs(os.path.dirname(destination), exist_ok=True)
    shutil.copy2(source, destination)
    return destination


def orbital_distribution_plot(classified, moi_provids, mic_provids):
    """Plot orbital classes for all objects, the MOI and the MIC.

    Parameters
    ----------
    classified : pandas.DataFrame
        Output of mvroc.classified_objects().
    moi_provids, mic_provids : set of str
        Rubin designations in the MOI and in the MIC.

    Returns
    -------
    str
        Path of the written PNG.

    Examples
    --------
    >>> orbital_distribution_plot(mc.classified_objects(), {"1981 US22"}, {"1981 US22"})
    '../products/gallery/orbital_distribution.png'
    """
    panels = [
        (mc.sample_class_counts(classified), "All objects"),
        (mc.sample_class_counts(classified, moi_provids), "MVROC Objects of Interest (MOI)"),
        (mc.sample_class_counts(classified, mic_provids), "MVROC Objects in Catalog (MIC)"),
    ]
    classes = shared_class_order([counts for counts, _title in panels])
    fig, axes = plt.subplots(3, 1, figsize=(11, 12), sharex=True)
    for index, (ax, (counts, title)) in enumerate(zip(axes, panels)):
        n_objects = int(counts.sum())
        if title.endswith(")"):
            title = f"{title[:-1]}, $N = {n_objects}$)"
        else:
            title = f"{title} ($N = {n_objects}$)"
        draw_class_panel(
            ax,
            counts.reindex(classes, fill_value=0),
            title,
            show_xlabel=(index == len(panels) - 1),
        )
    fig.tight_layout()
    return save_png(fig, HISTOGRAM_PNG)

# ---------------------------------------------------------------------------
# Public copies and catalogue release
# ---------------------------------------------------------------------------
def copy_figure_dir(source, destination):
    """Replace a public figure folder with the current pipeline folder.

    Parameters
    ----------
    source : str
        Pipeline figure directory, including the gallapp class files.
    destination : str
        Public directory under ../products/figures/.

    Returns
    -------
    int
        Number of figure files copied, hidden gallapp files excluded.

    Examples
    --------
    >>> copy_figure_dir(FOLDING_FIGURES, PUBLIC_FOLDING_FIGURES) > 0
    True
    """
    if os.path.isdir(destination):
        shutil.rmtree(destination)
    shutil.copytree(source, destination)
    return sum(
        1
        for name in os.listdir(destination)
        if not name.startswith(".")
    )


def release_catalogue(release_date):
    """Copy mvroc.csv to a dated release and point mvroc_latest.csv at it.

    Parameters
    ----------
    release_date : str
        Release day as YYYYMMDD.

    Returns
    -------
    str
        Path of the dated catalogue file.

    Examples
    --------
    >>> release_catalogue("20261223")
    '../products/releases/mvroc_20261223.csv'
    """
    release_name = f"mvroc_{release_date}.csv"
    release_path = f"{RELEASES_DIR}/{release_name}"
    shutil.copy2(MVROC_CSV, release_path)
    if os.path.lexists(LATEST_LINK):
        os.remove(LATEST_LINK)
    os.symlink(f"releases/{release_name}", LATEST_LINK)
    return release_path


def tex_int(value):
    """Format an integer count for a LaTeX macro.

    Parameters
    ----------
    value : int
        Count written into tab_pipeline.tex.

    Returns
    -------
    str
        Count with thousands separators and \\xspace.

    Examples
    --------
    >>> tex_int(300992)
    '300,992\\\\xspace'
    """
    return f"{int(value):,}\\xspace"


def gallapp_table(path):
    """Read the folding-figure classification sidecar.

    Parameters
    ----------
    path : str
        outputs/foldings/foldings_figures/.gallapp_multi.

    Returns
    -------
    pandas.DataFrame
        Columns provid, classes. Class 6 is SBDB and class 7 is Greenstreet.

    Examples
    --------
    >>> "provid" in gallapp_table(GALLAPP_MULTI).columns
    True
    """
    rows = []
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            figure, classes = line.split("\t")
            provid = figure.replace("_folding.webp", "").replace("_", " ")
            rows.append({"provid": provid, "classes": classes})
    return pd.DataFrame(rows, columns=["provid", "classes"])


def class_tokens(classes):
    """Split one gallapp class string into a set of class ids.

    Parameters
    ----------
    classes : str
        Comma-separated gallapp class ids.

    Returns
    -------
    set of str
        Class ids present on the figure.

    Examples
    --------
    >>> sorted(class_tokens("1,2,6"))
    ['1', '2', '6']
    """
    return {token.strip() for token in str(classes).split(",") if token.strip()}


def dynamics_counts(path):
    """Count asteroids inside a resonance window and those that librate.

    Parameters
    ----------
    path : str
        dynamics_mois.csv or dynamics_mics.csv.

    Returns
    -------
    tuple of int
        Asteroids with a resonance window, and asteroids whose critical
        argument librates.

    Examples
    --------
    >>> dynamics_counts(DYNAMICS_MICS_CSV)[1] <= dynamics_counts(DYNAMICS_MICS_CSV)[0]
    True
    """
    table = pd.read_csv(path)
    resonance = table["resonance"].astype("string").str.strip()
    in_window = resonance.notna() & ~resonance.isin(["", "nan", "None", "no_resonance"])
    librating = table["state"].astype(str).str.strip() == "librating"
    return int(in_window.sum()), int(librating.sum())


def pipeline_counts(photometry):
    """Collect the LaTeX count macros of the current reduction.

    Parameters
    ----------
    photometry : pandas.DataFrame
        MOI photometry after the dual-provid merge.

    Returns
    -------
    dict
        Macro name -> LaTeX value, in the order of tab_pipeline.tex.

    Examples
    --------
    >>> pipeline_counts(mv.load_moi_photometry())["NumMICs"]
    '739\\\\xspace'
    """
    obs = pd.read_parquet(mv.OBSERVATIONS_PARQUET, columns=["provid"])
    provid = obs["provid"].astype("string").str.strip()
    missing_provid = provid.isna() | provid.isin(["", "nan", "None"])
    designated = provid[~missing_provid]

    crossmatches = pd.read_csv(CROSSMATCHES_CSV, dtype={"provid_vro": "string"})
    orbits = pd.read_csv(mc.ORBITS_CSV)
    states = pd.read_parquet(STATES_PARQUET, columns=["provid_vro", "H"])
    mois = pd.read_parquet(MOIS_PARQUET, columns=["provid", "ra", "dec"])
    mics = pd.read_csv(MICS_CSV)
    solutions = pd.read_csv(SOLUTIONS_CSV)
    taxonomies = pd.read_csv(TAXONOMIES_CSV)
    gallapp = gallapp_table(GALLAPP_MULTI)
    classified = mc.classified_objects()

    dense = designated.value_counts()
    dense_provids = set(dense[dense >= 100].index.astype(str))
    state_provids = set(states["provid_vro"].astype(str))
    moi_provids = set(mois["provid"].astype(str))
    mic_provids = set(mics["provid"].astype(str))

    tokens = gallapp["classes"].map(class_tokens)
    selected = tokens.map(lambda item: bool(item & SELECT_PANELS))
    mic_flags = gallapp[gallapp["provid"].isin(mic_provids)].copy()
    mic_tokens = mic_flags["classes"].map(class_tokens)
    greenstreet = set(
        mic_flags.loc[mic_tokens.map(lambda item: GREENSTREET_CLASS in item), "provid"]
    )
    sbdb = set(mic_flags.loc[mic_tokens.map(lambda item: SBDB_CLASS in item), "provid"])
    literature = greenstreet | sbdb

    solution_counts = solutions.groupby("provid").size()
    mic_classes = mc.sample_class_counts(classified, mic_provids)
    n_mic = len(mic_provids)
    n_mba = int(mic_classes.get("MBA", 0))
    n_moi_resonant, n_moi_librating = dynamics_counts(DYNAMICS_MOIS_CSV)
    n_mic_resonant, n_mic_librating = dynamics_counts(DYNAMICS_MICS_CSV)

    mic_sky = mois[mois["provid"].astype(str).isin(mic_provids)].copy()
    mic_sky["ra"] = pd.to_numeric(mic_sky["ra"], errors="coerce")
    mic_sky["dec"] = pd.to_numeric(mic_sky["dec"], errors="coerce")
    mean_ra = mic_sky.groupby(mic_sky["provid"].astype(str))["ra"].mean()
    mean_dec = mic_sky.groupby(mic_sky["provid"].astype(str))["dec"].mean()
    ra_sky = int(round(float(mean_ra.median())))
    dec_sky = int(round(float(mean_dec.median())))
    dec_text = f"{dec_sky:+d}"

    today = datetime.date.today()
    matched_rows = int(
        (~missing_provid & provid.isin(set(crossmatches["provid_vro"].astype(str)))).sum()
    )

    return {
        "NumSSObjects": COUNT_CONSTANTS["NumSSObjects"],
        "NumDense": COUNT_CONSTANTS["NumDense"],
        "NumMVROC": COUNT_CONSTANTS["NumMVROC"],
        "NumShapes": COUNT_CONSTANTS["NumShapes"],
        "NumResonant": COUNT_CONSTANTS["NumResonant"],
        "NumSparse": COUNT_CONSTANTS["NumSparse"],
        "FracCrossMatch": f"{100.0 * matched_rows / len(obs):.2f}",
        "RASky": str(ra_sky),
        "DecSky": dec_text,
        "ReductionDate": f"{today.day}~{today.strftime('%B')}~{today.year}\\xspace",
        "NumObsRows": tex_int(len(obs)),
        "NumNoProvID": tex_int(int(missing_provid.sum())),
        "NumRubin": tex_int(len(crossmatches)),
        "NumMPC": tex_int(crossmatches["provid_mpc"].nunique()),
        "NumMatchPerm": tex_int(int((crossmatches["match_by"] == "permid").sum())),
        "NumMatchProv": tex_int(int((crossmatches["match_by"] == "provid").sum())),
        "NumMatchAlt": tex_int(int((crossmatches["match_by"] == "other_desig").sum())),
        "NumMatchAPI": tex_int(int((crossmatches["match_by"] == "mpc_api").sum())),
        "NumDual": tex_int(int((crossmatches.groupby("provid_mpc").size() > 1).sum())),
        "NumOrbits": tex_int(int(orbits["a"].notna().sum())),
        "NumNoOrbit": tex_int(int(orbits["a"].isna().sum())),
        "NumStates": tex_int(len(states)),
        "NumStatesH": tex_int(int(states["H"].notna().sum())),
        "NumDenseCut": tex_int(len(dense_provids & state_provids)),
        "NumMOIs": tex_int(len(moi_provids)),
        "NumMOIMPC": tex_int(photometry["provid"].nunique()),
        "NumMOIObs": tex_int(len(mois)),
        "NumFigures": tex_int(len(gallapp)),
        "NumLitOnly": tex_int(int((~selected).sum())),
        "NumMICs": tex_int(n_mic),
        "NumSols": tex_int(len(solutions)),
        "NumSolOne": tex_int(int((solution_counts == 1).sum())),
        "NumSolTwo": tex_int(int((solution_counts == 2).sum())),
        "NumSolThree": tex_int(int((solution_counts == 3).sum())),
        "NumSolFour": tex_int(int((solution_counts == 4).sum())),
        "NumSolFive": tex_int(int((solution_counts == 5).sum())),
        "NumTaxCol": tex_int(int((taxonomies["taxonomy_lsst"] != "no data").sum())),
        "NumTaxClass": tex_int(int(taxonomies["taxonomy_lsst"].isin(TAXONOMY_LETTERS).sum())),
        "NumGreenstreet": tex_int(len(greenstreet)),
        "NumGreenstreetSols": tex_int(int(solutions["provid"].isin(greenstreet).sum())),
        "NumSBDB": tex_int(len(sbdb)),
        "NumSBDBSols": tex_int(int(solutions["provid"].isin(sbdb).sum())),
        "NumLit": tex_int(len(literature)),
        "NumNoLit": tex_int(n_mic - len(literature)),
        "NumOrbClass": tex_int(n_mic),
        "NumMBA": tex_int(n_mba),
        "FracMBA": f"{100.0 * n_mba / n_mic:.1f}",
        "NumOMB": tex_int(int(mic_classes.get("OMB", 0))),
        "NumIMB": tex_int(int(mic_classes.get("IMB", 0))),
        "NumAmor": tex_int(int(mic_classes.get("AMO", 0))),
        "NumMCA": tex_int(int(mic_classes.get("MCA", 0))),
        "NumTNO": tex_int(int(mic_classes.get("TNO", 0))),
        "NumTJN": tex_int(int(mic_classes.get("TJN", 0))),
        "NumMOIResonant": tex_int(n_moi_resonant),
        "NumMOILibrating": tex_int(n_moi_librating),
        "NumMICResonant": tex_int(n_mic_resonant),
        "NumMICLibrating": tex_int(n_mic_librating),
        "NumMOITrojans": COUNT_CONSTANTS["NumMOITrojans"],
        "NumMOIHildas": COUNT_CONSTANTS["NumMOIHildas"],
        "NumMICHildas": COUNT_CONSTANTS["NumMICHildas"],
        "EccTrojans": COUNT_CONSTANTS["EccTrojans"],
        "IncTrojans": COUNT_CONSTANTS["IncTrojans"],
        "EccHildas": COUNT_CONSTANTS["EccHildas"],
    }


def diameter_range_m(h_v):
    """Diameter range in metres from the mean V-band absolute magnitude.

    D = 1.329e6 m * 10**(-H_V / 5) / sqrt(p_V), with p_V from 0.25 to 0.05.
    The smaller diameter uses the higher albedo.

    Parameters
    ----------
    h_v : float
        Absolute magnitude H_V.

    Returns
    -------
    tuple of int
        Smaller and larger diameter, in metres.
    """
    scale = 1.329e6 * 10 ** (-float(h_v) / 5.0)
    small = int(round(scale / np.sqrt(0.25)))
    large = int(round(scale / np.sqrt(0.05)))
    return small, large


def format_amplitude(value):
    """Light-curve amplitude for the fast-rotator table.

    Two decimals, or three when the amplitude is below 0.1 mag.

    Parameters
    ----------
    value : float
        Mean peak-to-peak amplitude of the fitted curve.

    Returns
    -------
    str
    """
    if abs(value) < 0.1:
        return f"{value:.3f}"
    return f"{value:.2f}"


def fast_rotator_rows(catalogue):
    """One summary row per asteroid that requires more than 1 hPa.

    The required cohesion uses the shortest period of the asteroid
    and its nominal diameter, at a density of 1.5 g/cm3. FR means
    more than 1 hPa and at most 1 kPa. SFR means more than 1 kPa
    and at most 10 kPa. UFR means more than 10 kPa. The rows are
    ordered by increasing mean period.

    Parameters
    ----------
    catalogue : pandas.DataFrame
        mvroc.csv rows.

    Returns
    -------
    list of dict
        Mean period, magnitude, amplitude, axis ratio, quality score,
        category and literature flags.
    """
    table = catalogue.copy()
    table["provid"] = table["provid"].astype(str)
    table["p_rot_h"] = pd.to_numeric(table["p_rot_h"], errors="coerce")
    table["D_km"] = pd.to_numeric(table["D_km"], errors="coerce")
    table["H_V"] = pd.to_numeric(table["H_V"], errors="coerce")
    vavilov = set(vavilov_period_pairs(table)["provid"].astype(str))
    rows = []
    for provid, group in table.groupby("provid", sort=False):
        finite = group[np.isfinite(group["p_rot_h"]) & np.isfinite(group["D_km"])]
        if finite.empty:
            continue
        shortest = finite.loc[finite["p_rot_h"].idxmin()]
        cohesion = float(
            required_cohesion_pa(float(shortest["D_km"]), float(shortest["p_rot_h"]))
        )
        if not np.isfinite(cohesion) or cohesion <= HPA_COHESION:
            continue
        greenstreet = bool(np.isfinite(group["g2026_period_lsm_hr"]).any())
        in_vavilov = provid in vavilov
        if cohesion > TEN_KPA_COHESION:
            category = "UFR"
        elif cohesion > KPA_COHESION:
            category = "SFR"
        else:
            category = "FR"
        tax = str(group["taxonomy_size"].dropna().astype(str).iloc[0]) if group["taxonomy_size"].notna().any() else ""
        source = str(group["taxonomy_source"].dropna().astype(str).iloc[0]) if group["taxonomy_source"].notna().any() else ""
        rows.append(
            {
                "provid": provid,
                "category": category,
                "cohesion_pa": cohesion,
                "p_min": float(group["p_rot_h"].mean()) * 60.0,
                "h_v": float(group["H_V"].mean()),
                "amp": float(group["amp"].mean()),
                "a_over_b": float(group["a_over_b"].mean()),
                "q_quality": float(group["Q_quality"].mean()),
                "taxonomy": tax if tax not in ("", "nan", "None") else "--",
                "source": source if source not in ("", "nan", "None", "none") else "--",
                "greenstreet": greenstreet,
                "vavilov": in_vavilov,
                "literature": greenstreet or in_vavilov,
            }
        )
    rows.sort(key=lambda row: (row["p_min"], row["provid"]))
    return rows


def taxonomy_source_cell(source, latex=False):
    """Source label of the taxonomic class.

    Parameters
    ----------
    source : str
        taxonomy_source, or a dash when no class was assigned.
    latex : bool
        Write the LaTeX form used in the paper table.

    Returns
    -------
    str
    """
    if source == "classy":
        return r"\texttt{classy}" if latex else "classy"
    if source == "colors":
        return "MVROC colors"
    return source


def fast_rotator_cells(row, latex=False):
    """Formatted cells of one fast-rotator row.

    Parameters
    ----------
    row : dict
        One item of fast_rotator_rows().
    latex : bool
        Write LaTeX source labels.

    Returns
    -------
    list of str
    """
    if np.isfinite(row["h_v"]):
        h_text = f"{row['h_v']:.2f}"
        small, large = diameter_range_m(row["h_v"])
        d_text = f"{small}--{large}"
    else:
        h_text = "--"
        d_text = "--"
    amp_text = format_amplitude(row["amp"]) if np.isfinite(row["amp"]) else "--"
    ba_text = f"{row['a_over_b']:.2f}" if np.isfinite(row["a_over_b"]) else "--"
    q_text = f"{row['q_quality']:.2f}" if np.isfinite(row["q_quality"]) else "--"
    refs = []
    if row["greenstreet"]:
        refs.append("1")
    if row["vavilov"]:
        refs.append("2")
    lit_text = "[" + ",".join(refs) + "]" if refs else "--"
    return [
        row["provid"],
        f"{row['p_min']:.2f}",
        h_text,
        d_text,
        amp_text,
        ba_text,
        q_text,
        row["taxonomy"],
        taxonomy_source_cell(row["source"], latex=latex),
        row["category"],
        lit_text,
    ]


def fast_rotator_table(catalogue):
    """LaTeX body of the fast-rotator table.

    One row per asteroid whose shortest period and nominal diameter
    require more than 1 hPa, at a density of 1.5 g/cm3. The body is
    a longtable fragment, so the table can continue on the next page.
    Period, H_V, amplitude, a/b and Q are means over the solutions
    of that asteroid. Rows are ordered by increasing mean period. FR
    means at most 1 kPa, SFR means more than 1 kPa and at most
    10 kPa, and UFR means more than 10 kPa. Literature [1] is
    Greenstreet et al. (2026) and [2] is Vavilov et al. (2026).

    Parameters
    ----------
    catalogue : pandas.DataFrame
        mvroc.csv rows.

    Returns
    -------
    str
        Table body, from \\begin{tabular*} through \\end{tabular*}.
    """
    header = (
        r"Asteroid & $\langle P_{\mathrm{rot}}\rangle$ (min) & $\langle H_V\rangle$ & "
        r"$D$ (m) & $\langle\Delta m\rangle$ (mag) & $\langle a/b\rangle$ & $\langle Q\rangle$ & "
        r"Tax. & Source & Cat. & Literature \\"
    )
    caption = (
        r"MIC asteroids whose shortest period and nominal diameter require a "
        r"cohesion larger than $1$~hPa. The cohesion is computed with a density "
        r"of $1.5\,\mathrm{g\,cm^{-3}}$. The rows are ordered by increasing period. "
        r"$\langle P_{\mathrm{rot}}\rangle$ is the rotation period in minutes; when "
        r"an asteroid has more than one solution, it is the mean of those periods. "
        r"$\langle H_V\rangle$ is the mean absolute magnitude in the $V$ band. The "
        r"diameter is $D = 1.329\times 10^{6}\,\mathrm{m}\,10^{-\langle H_V\rangle/5}"
        r"/\sqrt{p_V}$, with the geometric albedo $p_V$ taken from 0.25 to 0.05; "
        r"the smaller diameter assumes the higher albedo. $\langle\Delta m\rangle$ "
        r"is the peak-to-peak range of the fitted light curve, and $\langle a/b\rangle$ "
        r"is the axis ratio of the equator-on ellipsoid. $\langle Q\rangle$ is the "
        r"quality score of the period. These three quantities are means over the "
        r"solutions of the asteroid. Literature: [1] \citet{Greenstreet_2026}; [2] "
        r"\citet{vavilov2026discovery}. Tax. is the taxonomic class stored for the "
        r"size estimate, and Source is MVROC colors or \texttt{classy}. Cat. is "
        r"FR when the required cohesion is at most $1$~kPa, SFR when it is larger "
        r"and at most $10$~kPa, and UFR when it is larger than $10$~kPa. A dash "
        r"means that the quantity is not available, or that the asteroid has no "
        r"period in the literature sources."
    )
    lines = [
        r"\begingroup",
        r"\scriptsize",
        r"\setlength{\LTcapwidth}{\linewidth}",
        r"\setlength{\tabcolsep}{3pt}",
        r"\begin{longtable}{@{}lcccccccccc@{}}",
        r"\caption{" + caption + r"}",
        r"\label{tab:fastrot}\\",
        r"\toprule",
        header,
        r"\midrule",
        r"\endfirsthead",
        r"\multicolumn{11}{l}{Table~\ref{tab:fastrot} continued} \\",
        r"\toprule",
        header,
        r"\midrule",
        r"\endhead",
        r"\bottomrule",
        r"\endfoot",
    ]
    for row in fast_rotator_rows(catalogue):
        lines.append(" & ".join(fast_rotator_cells(row, latex=True)) + r" \\")
    lines.extend([r"\end{longtable}", r"\endgroup"])
    return "\n".join(lines) + "\n"


def fast_rotator_table_part(catalogue, start, stop):
    """One page of the cohesion table.

    Parameters
    ----------
    catalogue : pandas.DataFrame
        mvroc.csv rows.
    start, stop : int
        Slice of fast_rotator_rows(), stop excluded.

    Returns
    -------
    str
        Table body for that slice.
    """
    lines = [
        r"\begin{tabular*}{\tblwidth}{@{}LCCCCCCRC@{}}",
        r"\toprule",
        r"Asteroid & $\langle P_{\mathrm{rot}}\rangle$ (min) & $\langle H_r\rangle$ & $D$ (m) & $\langle\Delta m\rangle$ (mag) & $\langle a/b\rangle$ & $\langle Q\rangle$ & Literature & Cat. \\",
        r"\midrule",
    ]
    for row in fast_rotator_rows(catalogue)[start:stop]:
        lines.append(" & ".join(fast_rotator_cells(row, latex=True)) + r" \\")
    lines.extend([r"\bottomrule", r"\end{tabular*}"])
    return "\n".join(lines) + "\n"


def fast_rotator_markdown(catalogue):
    """Markdown version of the fast-rotator table.

    Parameters
    ----------
    catalogue : pandas.DataFrame
        mvroc.csv rows.

    Returns
    -------
    str
    """
    lines = [
        "# Fast rotators",
        "",
        "| Asteroid | ⟨P_rot⟩ (min) | ⟨H_V⟩ | D (m) | ⟨Δm⟩ (mag) | ⟨a/b⟩ | ⟨Q⟩ | Tax. | Source | Cat. | Literature |",
        "|---|---:|---:|---:|---:|---:|---:|---|---|---|---|",
    ]
    for row in fast_rotator_rows(catalogue):
        lines.append("| " + " | ".join(fast_rotator_cells(row)) + " |")
    lines.extend(
        [
            "",
            "Literature: [1] Greenstreet et al. (2026); [2] Vavilov et al. (2026).",
        ]
    )
    return "\n".join(lines) + "\n"


def plain_count(value):
    """Count text without the LaTeX spacing used in tab_pipeline.tex.

    Parameters
    ----------
    value : str
        Macro value.

    Returns
    -------
    str
    """
    return str(value).replace(r"\xspace", "").replace("~", " ").strip()


def pipeline_markdown(counts):
    """Markdown version of the pipeline count macros.

    Parameters
    ----------
    counts : dict
        Macro name -> LaTeX value.

    Returns
    -------
    str
    """
    lines = [
        "# Pipeline counts",
        "",
        "| Macro | Value |",
        "|---|---|",
    ]
    for name, value in counts.items():
        lines.append(f"| {name} | {plain_count(value)} |")
    return "\n".join(lines) + "\n"


def write_text(path, text):
    """Write one report file.

    Parameters
    ----------
    path : str
        Destination path.
    text : str
        File contents.

    Returns
    -------
    str
        Path written.
    """
    with open(path, "w", encoding="utf-8") as handle:
        handle.write(text)
    return path


def write_reports(catalogue, counts):
    """Write the LaTeX reports and their markdown versions.

    Parameters
    ----------
    catalogue : pandas.DataFrame
        mvroc.csv rows.
    counts : dict
        Macro name -> LaTeX value.

    Returns
    -------
    list of str
        Paths written.
    """
    os.makedirs(REPORTS_DIR, exist_ok=True)
    lines = ["% Pipeline counts"]
    for name, value in counts.items():
        lines.append(f"\\newcommand{{\\{name}}}{{{value}}}")
    return [
        write_text(COUNTS_TEX, "\n".join(lines) + "\n"),
        write_text(PIPELINE_MD, pipeline_markdown(counts)),
        write_text(FAST_ROTATORS_TEX, fast_rotator_table(catalogue)),
        write_text(FAST_ROTATORS_MD, fast_rotator_markdown(catalogue)),
    ]


def read_pipeline_counts(path):
    """Read the reduction counts written for the paper.

    Parameters
    ----------
    path : str
        tab_pipeline.tex written by products.py all.

    Returns
    -------
    dict
        Macro name -> value, with LaTeX spacing removed.

    Examples
    --------
    >>> read_pipeline_counts(COUNTS_TEX)["NumMICs"]
    '739'
    """
    counts = {}
    pattern = re.compile(r"\\newcommand\{\\([A-Za-z]+)\}\{(.+)\}$")
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            match = pattern.match(line.strip())
            if match is None:
                continue
            value = match.group(2).replace(r"\xspace", "").replace("~", " ")
            counts[match.group(1)] = value.strip()
    return counts


def comma_int(value):
    """Integer with thousands separators.

    Parameters
    ----------
    value : int or float
        Count to format.

    Returns
    -------
    str
        Decimal text with a comma every three digits.

    Examples
    --------
    >>> comma_int(1148)
    '1,148'
    """
    return f"{int(value):,}"


def compact_number(value):
    """Catalogue range value with the decimals used in the release summary.

    Parameters
    ----------
    value : float
        Minimum, median or maximum of a catalogue quantity.

    Returns
    -------
    str
        Three decimals below 1, two decimals from 1 to 100, and one
        decimal from 100 upward.

    Examples
    --------
    >>> compact_number(0.08678)
    '0.087'
    >>> compact_number(8.985)
    '8.99'
    >>> compact_number(234.32)
    '234.3'
    """
    value = float(value)
    if abs(value) >= 100:
        return f"{value:.1f}"
    if abs(value) >= 1:
        return f"{value:.2f}"
    return f"{value:.3f}"


def period_number(value):
    """Rotation period with the decimals used in the release summary.

    Parameters
    ----------
    value : float
        Period in hours.

    Returns
    -------
    str
        Three decimals below 1 h, otherwise two decimals with a trailing
        zero kept when the hundredths digit is zero.

    Examples
    --------
    >>> period_number(0.0825)
    '0.083'
    >>> period_number(48.0)
    '48.0'
    """
    value = float(value)
    if abs(value) < 1:
        return f"{value:.3f}"
    text = f"{value:.2f}"
    if text.endswith("0") and not text.endswith(".00"):
        return text[:-1]
    if text.endswith(".00"):
        return text[:-1]
    return text


def sample_lines(release_path):
    """Sample statistics of one catalogue release.

    Parameters
    ----------
    release_path : str
        Dated catalogue CSV.

    Returns
    -------
    list of str
        Markdown lines of the Sample section.

    Examples
    --------
    >>> sample_lines("../products/releases/mvroc_20261223.csv")[0]
    '## Sample'
    """
    table = pd.read_csv(release_path)
    objects = table.drop_duplicates("provid")
    n_solutions = len(table)
    n_asteroids = table["provid"].nunique()
    n_columns = len(table.columns)
    epoch_ini = str(table["epoch_utc_ini"].min())[:10]
    epoch_end = str(table["epoch_utc_end"].max())[:10]
    n_obs = objects["n_obs"]
    numbered = int(objects["permid"].notna().sum())
    n_orbit = int(objects["a"].notna().sum())
    n_period = int(table["p_rot_h"].notna().sum())
    n_hr = int(objects["H_r"].notna().sum())
    n_gr = int(table["g-r"].notna().sum())
    n_tax = int((table["taxonomy_lsst"] != "no data").sum())
    solution_counts = table.groupby("provid").size().value_counts()

    lines = [
        "## Sample",
        "",
        f"The current release contains {comma_int(n_solutions)} solutions of "
        f"{comma_int(n_asteroids)} asteroids and {n_columns} columns. "
        f"The measurements run from {epoch_ini} to {epoch_end}. "
        f"Each asteroid has between {int(n_obs.min())} and {int(n_obs.max())} "
        f"measurements (median {int(round(float(n_obs.median())))}). "
        f"The sample contains {comma_int(n_obs.sum())} measurements in all. "
        f"{comma_int(numbered)} asteroids are numbered. "
        + (
            "An orbit and a rotation period are filled for every asteroid. "
            if n_orbit == n_asteroids and n_period == n_solutions
            else (
                f"An orbit is filled for {comma_int(n_orbit)} asteroids. "
                f"A rotation period is filled for {comma_int(n_period)} solutions. "
            )
        )
        + f"`H_r` is filled for {comma_int(n_hr)} asteroids. "
        f"`g-r` is filled for {comma_int(n_gr)} solutions. "
        f"A taxonomic class other than `no data` is filled for "
        f"{comma_int(n_tax)} solutions.",
        "",
        "The mean in each band is the average number of measurements among "
        "asteroids with at least one measurement in that band. The last row "
        "is the mean of `n_obs`.",
        "",
        "| Band | Asteroids with observations | Mean observations per asteroid |",
        "|---|---:|---:|",
    ]
    for band in "ugrizy":
        column = f"n_{band}"
        observed = objects[objects[column] > 0]
        lines.append(
            f"| {band} | {comma_int(len(observed))} | {observed[column].mean():.1f} |"
        )
    lines.append(
        f"| all | {comma_int(len(objects))} | {n_obs.mean():.1f} |"
    )

    ranges = [
        ("Measurements", n_obs, "int"),
        ("Observation span [d]", objects["obs_duration"], "compact"),
        ("Semimajor axis [au]", objects["a"], "compact"),
        ("Eccentricity", objects["e"], "e"),
        ("Inclination [deg]", objects["incl"], "incl"),
        ("$H_r$ [mag]", objects["H_r"], "mag"),
        ("Rotation period [h]", table["p_rot_h"], "period"),
    ]
    lines.extend(
        [
            "",
            "| Quantity | Minimum | Median | Maximum |",
            "|---|---:|---:|---:|",
        ]
    )
    for label, series, kind in ranges:
        values = [series.min(), series.median(), series.max()]
        if kind == "int":
            cells = [str(int(round(float(value)))) for value in values]
        elif kind == "e":
            cells = [f"{float(value):.3f}" for value in values]
        elif kind in ("incl", "mag"):
            cells = [f"{float(value):.2f}" for value in values]
        elif kind == "period":
            cells = [period_number(value) for value in values]
        else:
            cells = [compact_number(value) for value in values]
        lines.append(f"| {label} | " + " | ".join(cells) + " |")

    words = {1: "one", 2: "two", 3: "three", 4: "four", 5: "five"}
    clauses = []
    for n_sol in sorted(int(value) for value in solution_counts.index):
        count = comma_int(int(solution_counts.loc[n_sol]))
        word = words.get(n_sol, str(n_sol))
        if n_sol == 1:
            clauses.append(f"{count} asteroids have one solution")
        else:
            clauses.append(f"{count} have {word}")
    if len(clauses) == 1:
        sentence = clauses[0]
    else:
        sentence = ", ".join(clauses[:-1]) + " and " + clauses[-1]
    lines.extend(["", sentence + ".", ""])
    return lines


def write_release_md(release_path, counts):
    """Write the public summary of the latest catalogue release.

    The yield table follows the catalogue paper. The Sample section
    holds the catalogue statistics of this release. README.md stays a
    static column guide and does not repeat these counts.

    Parameters
    ----------
    release_path : str
        Dated catalogue file under ../products/releases/.
    counts : dict
        Macro name -> value, from read_pipeline_counts().

    Returns
    -------
    str
        Path of RELEASE.md.

    Examples
    --------
    >>> write_release_md("../products/releases/mvroc_20261223.csv", read_pipeline_counts(COUNTS_TEX))
    '../products/RELEASE.md'
    """
    release_name = os.path.basename(release_path)
    reduction_date = counts["ReductionDate"]
    lines = [
        "# MVROC release",
        "",
        f"The latest catalogue release is [`releases/{release_name}`](releases/{release_name}), "
        f"also reached as [`mvroc_latest.csv`](mvroc_latest.csv). "
        f"This file summarises the reduction of {reduction_date}.",
        "",
        "## Yields",
        "",
        "MOI is the sample of asteroids with at least 100 observations. "
        "MIC is the MVROC Objects in Catalog, the visually selected set. "
        "The literature rows count MIC asteroids whose folding figure carries "
        "a Greenstreet or SBDB flag.",
        "",
        "| Quantity | N |",
        "|---|---:|",
    ]
    for label, macro in RELEASE_TABLE:
        lines.append(f"| {label} | {counts[macro]} |")
    lines.extend(
        [
            "",
            f"The catalogue table has {counts['NumSols']} rows, one per rotation solution, "
            f"covering the {counts['NumMICs']} MIC asteroids. "
            f"Of the {counts['NumSols']} solutions, {counts['NumTaxCol']} have the colours "
            f"required for taxonomy, and {counts['NumTaxClass']} of those receive a letter class.",
            "",
        ]
    )
    lines.extend(sample_lines(release_path))
    lines.extend(
        [
            "Column meanings are in [`README.md`](README.md).",
            "",
        ]
    )
    with open(RELEASE_MD, "w", encoding="utf-8") as handle:
        handle.write("\n".join(lines))
    return RELEASE_MD


def write_read_notebook():
    """Write the quickstart notebook that reads the latest catalogue.

    The notebook lives in ../products/, next to mvroc_latest.csv, so the
    reader opens that file by name. It keeps the catalogue read and the
    sample summary that the earlier quickstart used, without a literature
    period comparison: the current table has no published-period columns.

    Returns
    -------
    str
        Path of the notebook.

    Examples
    --------
    >>> write_read_notebook()
    '../products/mvroc_quickstart.ipynb'
    """
    notebook = {
        "nbformat": 4,
        "nbformat_minor": 5,
        "metadata": {
            "kernelspec": {
                "display_name": "Python 3",
                "language": "python",
                "name": "python3",
            },
            "language_info": {"name": "python", "pygments_lexer": "ipython3"},
        },
        "cells": [
            {
                "cell_type": "markdown",
                "metadata": {},
                "source": [
                    "# MVROC quickstart\n",
                    "\n",
                    "Open this notebook from `products/`. "
                    "`mvroc_latest.csv` is the current catalogue release. "
                    "Each row is one retained rotation solution. "
                    "Column meanings are in `README.md`.\n",
                ],
            },
            {
                "cell_type": "code",
                "metadata": {},
                "execution_count": None,
                "outputs": [],
                "source": [
                    "import pandas as pd\n",
                    "\n",
                    "mvroc = pd.read_csv(\"mvroc_latest.csv\")\n",
                    "print(len(mvroc), \"solutions\")\n",
                    "print(mvroc[\"provid\"].nunique(), \"asteroids\")\n",
                    "mvroc.head()\n",
                ],
            },
            {
                "cell_type": "code",
                "metadata": {},
                "execution_count": None,
                "outputs": [],
                "source": [
                    "mvroc[[\"provid\", \"solution_id\", \"p_rot_h\", \"orbit_class\", \"taxonomy_lsst\"]].head()\n",
                ],
            },
            {
                "cell_type": "markdown",
                "metadata": {},
                "source": [
                    "## Sample\n",
                    "\n",
                    "One asteroid can contribute more than one solution. "
                    "The orbital class is counted once per asteroid.\n",
                ],
            },
            {
                "cell_type": "code",
                "metadata": {},
                "execution_count": None,
                "outputs": [],
                "source": [
                    "objects = mvroc.drop_duplicates(\"provid\")\n",
                    "print(\"period [h]:\", mvroc[\"p_rot_h\"].min(), \"to\", mvroc[\"p_rot_h\"].max())\n",
                    "objects[\"orbit_class\"].value_counts()\n",
                ],
            },
        ],
    }
    with open(NOTEBOOK_FILE, "w", encoding="utf-8") as handle:
        json.dump(notebook, handle, indent=1)
        handle.write("\n")
    return NOTEBOOK_FILE

# ---------------------------------------------------------------------------
# Products driver
# ---------------------------------------------------------------------------
def mvroc_products():
    """Write the public pipeline products from the command line.

    Must be launched from the pipeline/ directory.

    Stage: products
    Upstream: mvroc
    Downstream: none; last stage

    Command-line
    ------------
    Exactly one positional argument:

    * all - write every public product of the current catalogue

    Examples
    --------
    python products.py all

    Inputs
    ------
    outputs/mvroc/mvroc.csv
        Catalogue table, one row per retained solution.
    outputs/classification/classification.csv, outputs/orbits/orbits.csv
        Orbital class of every matched object.
    outputs/mois/mois.parquet, outputs/mics/mics.csv
        MOI and MIC designations used by the histogram.
    outputs/dynamics/dynamics_mois.csv, outputs/dynamics/dynamics_mics.csv
        Resonance windows and libration states counted in the pipeline report.
    outputs/foldings/foldings_figures/
        Folding figures and their gallapp classification files.
    outputs/solutions/solutions_figures/
        Solution figures and their gallapp classification files.
    outputs/solutions/solutions.csv, outputs/taxonomies/taxonomies.csv
        Solutions and taxonomic classes counted in the pipeline report.
    outputs/crossmatches/crossmatches.csv, outputs/states/states.parquet
        Match and state tables counted in the pipeline report.
    inputs/obs_sbn_X05_full.parquet
        Observation rows counted in the pipeline report.
    inputs/vavilov_et_al_2026.csv
        Vavilov et al. (2026) rotation periods used by the literature figure.
    outputs/foldings/foldings_figures/.gallapp_multi
        Visual classes used for the literature flags.

    Outputs
    -------
    ../products/gallery/orbital_distribution.png
        Orbital-class histograms of all objects, the MOI and the MIC.
    ../products/reports/tab_pipeline.tex, ../products/reports/pipeline.md
        Reduction counts, in LaTeX and in markdown.
    ../products/reports/tab_fastrotators.tex, ../products/reports/fastrotators.md
        Asteroids that require more than 1 hPa, in LaTeX and in markdown.
    ../products/gallery/mvroc_vs_literature_periods.png
        Catalogue periods against Greenstreet et al., Vavilov et al. and SBDB.
    ../products/gallery/mic_taxonomies.png
        Taxonomy plane of the MIC asteroids with one letter class.
    ../products/gallery/period_vs_diameter.png
        Rotation period against estimated diameter, with the cohesion
        curves of Vavilov et al. (2026). Markers distinguish normal
        rotators, rapid rotators, fast rotators, super fast rotators
        and ultra fast rotators, at a density of 1.5 g/cm3. Fast,
        super fast and ultra fast rotators carry the diameter error,
        and each solution is drawn separately.
    ../products/figures/folding_figures/
        Public copy of the folding figures.
    ../products/figures/solution_figures/
        Public copy of the solution figures.
    ../products/releases/mvroc_YYYYMMDD.csv
        Catalogue release dated with the day of this run.
    ../products/mvroc_latest.csv
        Symbolic link to the latest dated release.
    ../products/RELEASE.md
        Yields of the latest release, in the form of the paper table.
    ../products/mvroc_quickstart.ipynb
        Notebook that reads mvroc_latest.csv.
    outputs/products/products.log
        Same text as the terminal.

    Returns
    -------
    None
    """
    # --> Check command-line arguments. force is accepted; all already rewrites.
    args = [arg.strip() for arg in sys.argv[1:]]
    rest = [arg for arg in args if arg.lower() != "force"]
    if len(rest) != 1 or rest[0].lower() != "all" or len(args) - len(rest) > 1:
        print("Usage: python products.py all | python products.py all force")
        raise SystemExit(2)

    # --> Check that every upstream product exists.
    missing = [path for path in UPSTREAM_FILES if not os.path.isfile(path)]
    missing += [path for path in UPSTREAM_DIRS if not os.path.isdir(path)]
    if missing:
        raise SystemExit("Missing upstream product: " + ", ".join(missing))

    # --> Create the stage log and the public product directories.
    os.makedirs(OUT_DIR, exist_ok=True)
    os.makedirs(GALLERY_DIR, exist_ok=True)
    os.makedirs(FIGURES_DIR, exist_ok=True)
    os.makedirs(RELEASES_DIR, exist_ok=True)
    os.makedirs(REPORTS_DIR, exist_ok=True)
    log = open(LOG_FILE, "a", encoding="utf-8")
    sys.stdout = mv.LogOutput(sys.__stdout__, log)

    print(f"Output: {PRODUCTS_DIR}")
    print(f"Log: {LOG_FILE}")
    if any(arg.lower() == "force" for arg in args):
        print("force: the public products are rewritten")
    t0 = time.perf_counter()

    # --> Orbital-class histogram of all objects, the MOI and the MIC.
    classified = mc.classified_objects()
    moi_provids = set(
        pd.read_parquet(MOIS_PARQUET, columns=["provid"])["provid"].astype(str)
    )
    mic_provids = set(pd.read_csv(MICS_CSV, usecols=["provid"])["provid"].astype(str))
    figure = orbital_distribution_plot(classified, moi_provids, mic_provids)
    print(f"Histogram: {figure}")

    # --> Catalogue periods against Greenstreet et al., Vavilov et al. and SBDB.
    catalogue = pd.read_csv(MVROC_CSV)
    literature_figure = literature_periods_plot(catalogue)
    print(f"Literature periods: {literature_figure}")

    # --> Taxonomy overview and period against estimated diameter.
    taxonomies = pd.read_csv(TAXONOMIES_CSV)
    taxonomy_figure = taxonomy_overview_plot(taxonomies)
    print(f"Taxonomies: {taxonomy_figure}")
    print(f"Paper taxonomy: {copy_paper_figure(taxonomy_figure, PAPER_TAXONOMY_PNG)}")
    diameter_figure = period_diameter_plot(catalogue)
    print(f"Period and diameter: {diameter_figure}")
    print(
        "Paper period-diameter: "
        + copy_paper_figure(diameter_figure, PAPER_PERIOD_DIAMETER_PNG)
    )

    # --> Public copies of the figures used for classification.
    print("Copying folding figures ...")
    n_folding = copy_figure_dir(FOLDING_FIGURES, PUBLIC_FOLDING_FIGURES)
    print("Copying solution figures ...")
    n_solution = copy_figure_dir(SOLUTION_FIGURES, PUBLIC_SOLUTION_FIGURES)
    print(f"Folding figures: {n_folding} -> {PUBLIC_FOLDING_FIGURES}")
    print(f"Solution figures: {n_solution} -> {PUBLIC_SOLUTION_FIGURES}")

    # --> Dated catalogue release and the link to the latest file.
    for stale in STALE_PRODUCTS:
        if os.path.lexists(stale):
            os.remove(stale)
    release_date = datetime.date.today().strftime("%Y%m%d")
    release_path = release_catalogue(release_date)
    print(f"Release: {release_path}")
    print(f"Latest: {LATEST_LINK} -> {os.readlink(LATEST_LINK)}")

    counts = pipeline_counts(mv.load_moi_photometry())
    for path in write_reports(catalogue, counts):
        print(f"Report: {path}")

    release_md = write_release_md(release_path, read_pipeline_counts(COUNTS_TEX))
    print(f"Release summary: {release_md}")

    notebook = write_read_notebook()
    print(f"Notebook: {notebook}")
    print(f"Done in {(time.perf_counter() - t0) / 60.0:.1f} m -> {PRODUCTS_DIR}")


if __name__ == "__main__":
    mvroc_products()
