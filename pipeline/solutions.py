#!/usr/bin/env python3
"""Folded light curves for mics-retained rotation solutions.

Stage: solutions
Upstream: mics (outputs/mics/mics.csv) + photometry (mois, states, crossmatches)
Downstream: taxonomies

Usage (always from the pipeline/ directory):

    python solutions.py "1981 US22"
    python solutions.py 1981_US22
    python solutions.py all
    python solutions.py all force

Reads retained periods from outputs/mics/mics.csv, the semi-major axis from
outputs/orbits/orbits.csv and photometry via mv.load_moi_photometry().
Writes outputs/solutions/: solutions.csv,
solutions_figures/<provid>_S<solution_id>_solution.webp,
solutions_data/<provid>_S<n>_folding.csv and solutions.log.
One CSV row and one folding figure per MVROC solution. Each retained folding
panel is copied from foldings_data. The first retained panel is S1, even when
that panel is not P1. `force` repeats an asteroid already listed in
solutions.csv and replaces its rows and figures.
"""

import os
import shutil
import sys
import time

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from astropy.timeseries import LombScargleMultiband

import foldings as fd
import mvroc_common as mv

# ---------------------------------------------------------------------------
# Solutions constants
# ---------------------------------------------------------------------------
OUT_DIR = "outputs/solutions"
FIG_DIR = f"{OUT_DIR}/solutions_figures"
DATA_DIR = f"{OUT_DIR}/solutions_data"
FOLDING_DATA_DIR = "outputs/foldings/foldings_data"
RESULTS_CSV = f"{OUT_DIR}/solutions.csv"
LOG_FILE = f"{OUT_DIR}/solutions.log"
UPSTREAM_CSV = mv.MICS_CSV
GALLAPP_CLASSES = f"{FIG_DIR}/.gallapp_classes"
GALLAPP_CLASSES_SOURCE = ".bin/gallapp_classes_solutions"

HARMONIC_ORDER = fd.HARMONIC_ORDER
FILT_ORDER = fd.FILT_ORDER
REF_FILT = fd.REF_FILT
BAND_ALIAS = fd.BAND_ALIAS
BAND_COLORS = fd.BAND_COLORS
COLOR_COLUMNS = fd.COLOR_COLUMNS
DAYS_PER_YEAR = 365.25

N_OBS_COLUMNS = [f"n_obs_{filt}" for filt in ("u", "g", "r", "i", "z", "y")]

RESULTS_COLUMNS = [
    "provid",
    "solution_id",
    "p_rot_h",
    "baseline_d",
    "baseline_porb",
    "chi2_nu",
    "n_peaks",
    "power",
    "amp",
    "amp_ratio",
    "amp_data",
    "scatter",
    "span_alias",
    "alias_label",
    "filters",
    "n_filters",
    "ref_filter",
] + N_OBS_COLUMNS + COLOR_COLUMNS

# ---------------------------------------------------------------------------
# Small helpers
# ---------------------------------------------------------------------------
def solution_periods(solutions, periods_h):
    """Expand slash-separated mics solution ids and periods.

    Parameters
    ----------
    solutions : str
        Slash-separated solution ids, e.g. "1/2".
    periods_h : str
        Slash-separated rotation periods in hours, e.g. "2.94/2.77".

    Returns
    -------
    list of (str, float)
        Pairs (solution_id, p_rot_h).

    Examples
    --------
    >>> solution_periods("1/2", "2.94/2.77")
    [('1', 2.94), ('2', 2.77)]
    """
    ids = [part.strip() for part in str(solutions).split("/") if part.strip()]
    periods = [
        float(part)
        for part in str(periods_h).split("/")
        if str(part).strip()
    ]
    if len(ids) != len(periods):
        raise ValueError(
            f"solutions/periods length mismatch: {ids} vs {periods}"
        )
    return list(zip(ids, periods))

def campaign_alias_for_period(p_rot_h, ts, tol=0.1):
    """Return (is_alias, label) if P_rot lands on a campaign-duration alias.

    Parameters
    ----------
    p_rot_h : float
        Rotation period in hours.
    ts : array-like
        Observation times in days.
    tol : float, optional
        Absolute frequency match in cycles/day.

    Returns
    -------
    is_alias : bool
    label : str
        Alias label, or "" when not an alias.

    Examples
    --------
    >>> campaign_alias_for_period(6.0, [0.0, 1.0])[0] in (True, False)
    True
    """
    freq = 48.0 / float(p_rot_h)
    for alias_freq, label in fd.baseline_alias_items(ts):
        if abs(freq - float(alias_freq)) <= tol:
            return True, str(label)
    return False, ""

def orbital_period_d(a_au):
    """Orbital period of a bound orbit, in days.

    Parameters
    ----------
    a_au : float
        Semi-major axis in AU.

    Returns
    -------
    float
        Keplerian period, a**(3/2) years, with one year equal to 365.25 d.
        NaN if the semi-major axis is missing or not positive.

    Examples
    --------
    >>> round(orbital_period_d(1.0), 2)
    365.25
    """
    axis = float(a_au)
    if not np.isfinite(axis) or axis <= 0:
        return float("nan")
    return DAYS_PER_YEAR * axis ** 1.5


def folding_baseline(ts, p_orb_d):
    """Baseline of one fold, in days and in orbital periods.

    Parameters
    ----------
    ts : array-like
        Times, in days, of the observations that enter the fold.
    p_orb_d : float
        Orbital period in days.

    Returns
    -------
    baseline_d : float
        Last minus first observation time, in days. NaN if fewer than two
        finite times.
    baseline_porb : float
        baseline_d divided by the orbital period. NaN if the period is
        not positive.

    Examples
    --------
    >>> folding_baseline([0.0, 2.0], 4.0)
    (2.0, 0.5)
    """
    times = np.asarray(ts, dtype=float)
    times = times[np.isfinite(times)]
    if times.size < 2:
        return float("nan"), float("nan")
    baseline_d = float(np.ptp(times))
    period_d = float(p_orb_d)
    if not np.isfinite(period_d) or period_d <= 0:
        return baseline_d, float("nan")
    return baseline_d, baseline_d / period_d

def prepare_twopeak_frame(df_obj):
    """Build the multiband arrays for a two-peak harmonic fold.

    Parameters
    ----------
    df_obj : DataFrame
        Asteroid photometry from mv.prepare_asteroid.

    Returns
    -------
    dict or None
        Fit arrays and reference filter, or None if fewer than two filters.
    """
    # --> Drop Lu, reject magnitude outliers, choose the reference filter.
    df_fit = df_obj.dropna(subset=["H", "band"]).copy()
    df_fit["filt"] = df_fit["band"].map(lambda b: BAND_ALIAS.get(b, b))
    rms = pd.to_numeric(df_fit["rmsmag"], errors="coerce").to_numpy(float)
    df_fit["rmsmag"] = np.where(
        np.isfinite(rms) & (rms > 0), rms, mv.MIN_MAG_ERROR
    )
    df_fit = df_fit[df_fit["filt"].isin(FILT_ORDER)]
    kept = []
    n_rejected = 0
    for _, part in df_fit.groupby("filt", sort=False):
        good = fd.magnitude_inliers(part["H"].to_numpy())
        n_rejected += int((~good).sum())
        kept.append(part.loc[good])
    if kept:
        df_fit = pd.concat(kept, ignore_index=True)
    if n_rejected:
        print(f"  solutions: rejected {n_rejected} magnitude outlier(s)")
    present = [f for f in FILT_ORDER if (df_fit["filt"] == f).any()]
    if len(present) < 2:
        return None
    ref = REF_FILT
    if ref not in present:
        counts = {f: int((df_fit["filt"] == f).sum()) for f in present}
        ref = max(counts, key=counts.get)
    ts = df_fit["t_days"].to_numpy(float)
    ys = df_fit["H"].to_numpy(float)
    ss = np.maximum(df_fit["rmsmag"].to_numpy(float), 1e-4)
    filts = df_fit["filt"].to_numpy()
    return {
        "present": present,
        "ref": ref,
        "ts": ts,
        "ys": ys,
        "ss": ss,
        "filts": filts,
        "t0": float(np.min(ts)),
        "mask": np.ones(len(ys), bool),
        "ls_power": LombScargleMultiband(ts, ys, filts, ss),
    }

def score_twopeak_frequency(frame, freq, labels):
    """Fit the shared two-peak multiband model at one photometric frequency.

    Parameters
    ----------
    frame : dict
        Output of prepare_twopeak_frame.
    freq : float
        Photometric frequency in cycles/day.
    labels : list of str
        Labels attached to this candidate.

    Returns
    -------
    dict
        Scored model (chi2_nu, amp, colors inputs, folded curve, ...).
    """
    ts = frame["ts"]
    ys = frame["ys"]
    ss = frame["ss"]
    filts = frame["filts"]
    present = frame["present"]
    ref = frame["ref"]
    t0 = frame["t0"]
    mask = frame["mask"]
    K = HARMONIC_ORDER
    freq = float(freq)
    f_rot = freq / 2.0
    chi2, kpar = fd.chi2_fixed(
        ts, ys, ss, filts, present, ref, f_rot, K, mask, 0.0
    )
    X, names = fd.design_matrix(ts, filts, f_rot, K, present, ref)
    beta, _ = fd.wls_fit(X, ys, ss, mask)
    phase_grid = np.linspace(0, 1, 400, endpoint=False)
    Xg, _ = fd.design_matrix(
        t0 + phase_grid / f_rot,
        np.full(len(phase_grid), ref),
        f_rot,
        K,
        present,
        ref,
    )
    y_model = Xg @ beta
    offset = {ref: 0.0}
    for name, value in zip(names, beta):
        if name.startswith("c_"):
            offset[name[2:]] = float(value)
    y_on_ref = ys - np.array([offset.get(f, 0.0) for f in filts])
    y_curve = (
        fd.design_matrix(
            ts, np.full(len(ts), ref), f_rot, K, present, ref
        )[0]
        @ beta
    )
    amp = float(np.ptp(y_model))
    scatter = fd.scatter_about_curve(y_on_ref, y_curve, ss)
    ratio = amp / scatter if scatter > 0 else np.nan
    power = float(
        np.asarray(frame["ls_power"].power([freq]), dtype=float).ravel()[0]
    )
    return {
        "freq": freq,
        "f_rot": f_rot,
        "p_rot_h": 48.0 / freq,
        "labels": list(labels),
        "chi2": float(chi2),
        "chi2_nu": float(chi2) / max(int(mask.sum()) - kpar, 1),
        "n_peaks": fd.brightness_peaks(y_model),
        "power": power,
        "amp": amp,
        "scatter": scatter,
        "amp_ratio": ratio,
        "span_alias": int(fd.is_baseline_alias(labels)),
        "offset": offset,
        "beta": beta,
        "names": names,
        "cov": np.linalg.pinv(
            (X[mask] / ss[mask, None]).T @ (X[mask] / ss[mask, None])
        ),
        "y_model": y_model,
        "y_on_ref": y_on_ref,
        "phase_grid": phase_grid,
    }

# ---------------------------------------------------------------------------
# Plot
# ---------------------------------------------------------------------------
def solution_figure_path(provid, solution_id):
    """WebP path of one retained solution.

    Parameters
    ----------
    provid : str
        Asteroid name.
    solution_id : str or int
        Solution id from mics.csv.

    Returns
    -------
    str
        Path such as outputs/solutions/solutions_figures/1981_US22_S1_solution.webp.

    Examples
    --------
    >>> solution_figure_path("1981 US22", 1)
    'outputs/solutions/solutions_figures/1981_US22_S1_solution.webp'
    """
    return f"{FIG_DIR}/{mv.slug(provid)}_S{solution_id}_solution.webp"


def mvroc_solution_plot(provid, frame, item, filter_counts):
    """Folded two-peak figure of one retained solution.

    Parameters
    ----------
    provid : str
        Asteroid name.
    frame : dict
        Multiband fit frame from prepare_twopeak_frame.
    item : dict
        Scored solution to draw.
    filter_counts : dict
        Number of points per filter.

    Returns
    -------
    str
        Path of the saved WebP figure.
    """
    # --> One folding figure per retained MVROC solution.
    fig, ax = plt.subplots(figsize=(10.5, 5.2), layout="constrained")
    present = frame["present"]
    ref = frame["ref"]
    ts = frame["ts"]
    ss = frame["ss"]
    filts = frame["filts"]
    t0 = frame["t0"]
    filters_text = ", ".join(
        f"{filt} (N={filter_counts[filt]})" for filt in present
    )

    photometry = np.asarray(item["y_on_ref"], dtype=float)
    photometry = photometry[np.isfinite(photometry)]
    bright = float(np.min(photometry))
    faint = float(np.max(photometry))
    span = max(faint - bright, 0.05)
    pad = max(0.05, 0.15 * span)
    y_lo, y_hi = faint + pad, bright - pad

    # --> Fold on the rotation period and overlay the order-2 model.
    phase = np.mod((ts - t0) * item["f_rot"], 1.0)
    y_on_ref = item["y_on_ref"]
    beta_of = dict(zip(item["names"], item["beta"]))
    err_of = dict(
        zip(
            item["names"],
            np.sqrt(np.clip(np.diag(item["cov"]), 0.0, None)),
        )
    )
    for filt in present:
        sel = filts == filt
        if filt == ref:
            filt_label = rf"{filt}, $c_{{{filt}}} = 0$"
        else:
            filt_label = (
                rf"{filt}, $c_{{{filt}}} = {float(beta_of[f'c_{filt}']):+.3f}"
                rf" \pm {float(err_of[f'c_{filt}']):.3f}$"
            )
        ax.errorbar(
            phase[sel],
            y_on_ref[sel],
            yerr=ss[sel],
            fmt="o",
            ms=5.5,
            alpha=0.85,
            color=BAND_COLORS.get(f"L{filt}", BAND_COLORS.get(filt, "k")),
            ecolor="0.75",
            label=filt_label,
        )
    ax.plot(
        item["phase_grid"],
        item["y_model"],
        color="0.1",
        lw=2.2,
        label="2-peak harmonic model",
    )
    _, lo, hi = fd.data_amplitude(y_on_ref)
    if np.isfinite(lo) and np.isfinite(hi):
        ax.axhline(lo, color="0.25", ls=":", lw=1.2, label="data 2.5-97.5%")
        ax.axhline(hi, color="0.25", ls=":", lw=1.2)

    color_bits = []
    for key in (f"{a}-{b}" for a, b in fd.color_pairs()):
        if key in item["colors"] and f"{key}_err" in item["colors"]:
            color_bits.append(
                rf"${key}$ = ${item['colors'][key]:+.3f}"
                rf" \pm {item['colors'][key + '_err']:.3f}$"
            )
    color_line = "; ".join(color_bits[:4])
    alias_txt = (
        f", campaign alias ({item['alias_label']})"
        if item["span_alias"]
        else ""
    )
    title_color = "red" if item["span_alias"] else "black"
    ax.set_title(
        rf"{provid}: MVROC sol. {item['solution_id']}: {filters_text}"
        "\n"
        rf"$P_{{\mathrm{{rot}}}}$ = {item['p_rot_h']:.4f} h, "
        rf"baseline = {item['baseline_d']:.3f} d "
        rf"({item['baseline_porb']:.4f} $P_{{\mathrm{{orb}}}}$), "
        rf"$\chi^{{2}}_{{\nu}}$ = {item['chi2_nu']:.2f}, "
        rf"$A$ = {item['amp']:.3f}, $A/s$ = {item['amp_ratio']:.2f}"
        f"{alias_txt}"
        + (f"\n{color_line}" if color_line else ""),
        fontsize=10,
        color=title_color,
    )
    ax.set_ylim(y_lo, y_hi)
    ax.set_xlim(0, 1)
    ax.set_xlabel("Phase at the rotation period (2P)")
    ax.set_ylabel("Absolute magnitude, H")
    ax.legend(loc="best", frameon=True, fontsize=7)
    ax.grid(True, alpha=0.3)

    path = solution_figure_path(provid, item["solution_id"])
    mv.save_figure(fig, path)
    print(f"  solution: {path}")
    return path

# ---------------------------------------------------------------------------
# Science: one asteroid
# ---------------------------------------------------------------------------
def mvroc_solution_asteroid(
    df, provid, solutions, periods_h, p_orb_d, qplot=True, write_csv=True
):
    """Fold every mics-retained period for one asteroid.

    Parameters
    ----------
    df : DataFrame
        Full MOI photometry from mv.load_moi_photometry.
    provid : str
        Asteroid name.
    solutions : str
        Slash-separated solution ids from mics.csv.
    periods_h : str
        Slash-separated periods in hours from mics.csv.
    p_orb_d : float
        Orbital period in days, from the semi-major axis.
    qplot : bool, optional
        If True (default), write one folding figure per solution.
    write_csv : bool, optional
        If True (default), append the result rows to solutions.csv.
        force passes False and replaces the previous rows afterwards.

    Returns
    -------
    list of dict or None
        Result rows for solutions.csv, or None on failure.

    Examples
    --------
    >>> df = mv.load_moi_photometry()
    >>> rows = mvroc_solution_asteroid(df, "1981 US22", "1/2", "2.94/2.77", 1274.0)
    """
    print("=" * 20 + "\n" + provid + "\n" + "=" * 20)
    df_obj = mv.prepare_asteroid(df, provid)
    if df_obj.empty:
        print("  skip: no photometric observations in MOI photometry")
        return None
    print(f"  N = {len(df_obj)} observations")

    # --> Expand the retained solution list from mics.csv.
    try:
        specs = solution_periods(solutions, periods_h)
    except ValueError as exc:
        print(f"  skip: {exc}")
        return None
    if not specs:
        print("  skip: no periods to fold")
        return None

    frame = prepare_twopeak_frame(df_obj)
    if frame is None:
        print("  skip: fewer than 2 filters for multiband fold")
        return None
    present = frame["present"]
    ref = frame["ref"]
    filter_counts = {filt: int((frame["filts"] == filt).sum()) for filt in present}
    baseline_d, baseline_porb = folding_baseline(frame["ts"], p_orb_d)
    print(
        f"  baseline = {baseline_d:.3f} d "
        f"({baseline_porb:.4f} P_orb)"
    )

    # --> Score each retained period with the joint two-peak model.
    panels = []
    for sol_id, p_rot_h in specs:
        freq = 48.0 / float(p_rot_h)
        is_alias, alias_label = campaign_alias_for_period(p_rot_h, frame["ts"])
        labels = [f"MVROC solution {sol_id}"]
        if is_alias and alias_label:
            labels.append(alias_label)
        item = score_twopeak_frequency(frame, freq, labels)
        item["p_rot_h"] = float(p_rot_h)
        item["baseline_d"], item["baseline_porb"] = folding_baseline(
            frame["ts"], p_orb_d
        )
        item["span_alias"] = int(is_alias)
        item["alias_label"] = alias_label if is_alias else ""
        item["solution_id"] = str(sol_id)
        item["colors"] = fd.compare_colors(df_obj, item, present, ref)
        panels.append(item)
        alias_mark = f", campaign alias ({alias_label})" if is_alias else ""
        print(
            f"  solution {sol_id}: P_rot = {p_rot_h:.6f} h, "
            f"baseline = {item['baseline_d']:.3f} d = "
            f"{item['baseline_porb']:.4f} P_orb, "
            f"chi2_nu = {item['chi2_nu']:.2f}, A = {item['amp']:.3f}, "
            f"A/s = {item['amp_ratio']:.2f}{alias_mark}"
        )

    if qplot:
        for item in panels:
            mvroc_solution_plot(provid, frame, item, filter_counts)

    # --> One CSV row per retained MVROC solution.
    rows = []
    for item in panels:
        amp_data, _lo, _hi = fd.data_amplitude(item["y_on_ref"])
        row = {
            "provid": provid,
            "solution_id": item["solution_id"],
            "p_rot_h": float(item["p_rot_h"]),
            "baseline_d": float(item["baseline_d"]),
            "baseline_porb": float(item["baseline_porb"]),
            "chi2_nu": float(item["chi2_nu"]),
            "n_peaks": int(item["n_peaks"]),
            "power": float(item["power"]),
            "amp": float(item["amp"]),
            "amp_ratio": float(item["amp_ratio"]),
            "amp_data": float(amp_data),
            "scatter": float(item["scatter"]),
            "span_alias": int(item["span_alias"]),
            "alias_label": item["alias_label"],
            "filters": ",".join(present),
            "n_filters": len(present),
            "ref_filter": ref,
        }
        for filt in ("u", "g", "r", "i", "z", "y"):
            row[f"n_obs_{filt}"] = int(filter_counts.get(filt, 0))
        for col in COLOR_COLUMNS:
            row[col] = item["colors"].get(col, np.nan)
        rows.append(row)
    if write_csv:
        pd.DataFrame(rows, columns=RESULTS_COLUMNS).to_csv(
            RESULTS_CSV, mode="a", header=False, index=False
        )
    return rows

def folding_data_path(provid, panel):
    """Path of the folding-data file of one folding panel.

    Parameters
    ----------
    provid : str
        Asteroid name.
    panel : str or int
        Folding panel number. Panel 1 is P1.

    Returns
    -------
    str
        CSV path under outputs/foldings/foldings_data.
    """
    return f"{FOLDING_DATA_DIR}/{mv.slug(provid)}_P{int(panel)}_folding.csv"

def solution_data_path(provid, rank):
    """Path of the copied folding data of one retained solution.

    Parameters
    ----------
    provid : str
        Asteroid name.
    rank : int
        Position of the retained solution. The first retained panel is 1.

    Returns
    -------
    str
        CSV path under outputs/solutions/solutions_data.
    """
    return f"{DATA_DIR}/{mv.slug(provid)}_S{int(rank)}_folding.csv"

def remove_solution_data(provid):
    """Delete the solution-data files already written for one asteroid.

    Parameters
    ----------
    provid : str
        Asteroid name.
    """
    if not os.path.isdir(DATA_DIR):
        return
    prefix = f"{mv.slug(provid)}_S"
    for name in os.listdir(DATA_DIR):
        if name.startswith(prefix) and name.endswith("_folding.csv"):
            os.remove(os.path.join(DATA_DIR, name))

def copy_solution_data(provid, solutions):
    """Copy the retained folding panels into solutions_data.

    The folding files are named by panel, P1, P2, and so on. The copies
    are named by retained-solution order: the first selected panel is S1,
    the second is S2. A single selected panel P3 is therefore copied as S1.

    Parameters
    ----------
    provid : str
        Asteroid name.
    solutions : str
        Slash-separated folding panels from mics.csv, e.g. "3" or "2/3".

    Returns
    -------
    list of str
        Paths of the copied files.

    Examples
    --------
    >>> copy_solution_data("2008 EX119", "3")
    ['outputs/solutions/solutions_data/2008_EX119_S1_folding.csv']
    """
    remove_solution_data(provid)
    os.makedirs(DATA_DIR, exist_ok=True)
    panels = [part.strip() for part in str(solutions).split("/") if part.strip()]
    copied = []
    for rank, panel in enumerate(panels, start=1):
        source = folding_data_path(provid, panel)
        dest = solution_data_path(provid, rank)
        if not os.path.isfile(source):
            print(f"  missing folding data: {source}")
            continue
        shutil.copy2(source, dest)
        print(f"  solution data: {os.path.basename(source)} -> {dest}")
        copied.append(dest)
    return copied

def remove_solution_figures(provid):
    """Delete the solution figures already written for one asteroid.

    Parameters
    ----------
    provid : str
        Asteroid name.

    Returns
    -------
    int
        Number of figures removed.
    """
    removed = 0
    if not os.path.isdir(FIG_DIR):
        return removed
    prefix = f"{mv.slug(provid)}_S"
    suffix = "_solution.webp"
    for name in os.listdir(FIG_DIR):
        if name.startswith(prefix) and name.endswith(suffix):
            os.remove(os.path.join(FIG_DIR, name))
            removed += 1
    return removed

# ---------------------------------------------------------------------------
# Solutions driver
# ---------------------------------------------------------------------------
def mvroc_solutions():
    """Run folded mics solutions from the command line.

    Must be launched from the pipeline/ directory.

    Stage: solutions
    Upstream: mics
    Downstream: taxonomies

    Command-line
    ------------
    Exactly one positional argument:

    * provid - one asteroid name, e.g. "1981 US22" or 1981_US22
    * all - process every asteroid listed in mics.csv
    * force - repeat an asteroid already listed in solutions.csv.
      The previous rows and figures of that asteroid are replaced.

    Examples
    --------
    python solutions.py "1981 US22"
    python solutions.py 1981_US22
    python solutions.py "1981 US22" force
    python solutions.py all
    python solutions.py all force

    Inputs
    ------
    outputs/mics/mics.csv
        Retained solution ids and periods (solutions, periods_h).
    outputs/orbits/orbits.csv
        Semi-major axis used for the orbital period of the baseline.
    outputs/mois/mois.parquet, outputs/states/states.parquet,
    outputs/crossmatches/crossmatches.csv
        MOI photometry with H (via mv.load_moi_photometry).

    Outputs
    -------
    outputs/solutions/solutions.csv
        One row per retained MVROC solution, with fold metrics and colors.
    outputs/solutions/solutions_figures/<provid>_S<solution_id>_solution.webp
        One folded figure per retained solution.
    outputs/solutions/solutions_data/<provid>_S<n>_folding.csv
        Copy of the folding-data file of each retained panel. The first
        retained panel is S1, even when that panel is not P1.
    outputs/solutions/solutions.log
        Same text as the terminal.

    Returns
    -------
    None
    """
    # --> Check command-line arguments.
    parsed = mv.read_provid_cli([arg.strip() for arg in sys.argv[1:]])
    if parsed is None:
        print(
            'Usage: python solutions.py "<provid>" | python solutions.py all | '
            "python solutions.py all force"
        )
        raise SystemExit(2)
    target, force = parsed

    # --> Get the target provid.
    if target.lower() != "all":
        target = target.replace("_", " ")

    # --> Create the output directories and keep the gallapp class list.
    os.makedirs(FIG_DIR, exist_ok=True)
    os.makedirs(DATA_DIR, exist_ok=True)
    if not os.path.isfile(GALLAPP_CLASSES) and os.path.isfile(GALLAPP_CLASSES_SOURCE):
        with open(GALLAPP_CLASSES_SOURCE, encoding="utf-8") as source:
            classes = source.read()
        with open(GALLAPP_CLASSES, "w", encoding="utf-8") as target_file:
            target_file.write(classes)
    log = open(LOG_FILE, "a", encoding="utf-8")
    # --> Mirror all print() output to the log file and to the terminal.
    sys.stdout = mv.LogOutput(sys.__stdout__, log)

    if not os.path.isfile(UPSTREAM_CSV):
        raise SystemExit(
            f"Missing upstream mics CSV: {UPSTREAM_CSV}\n"
            "Run the mics stage first (outputs/mics/mics.csv)."
        )
    if not os.path.isfile(mv.ORBITS_CSV):
        raise SystemExit(
            f"Missing upstream orbits CSV: {mv.ORBITS_CSV}\n"
            "Run the orbits stage first (outputs/orbits/orbits.csv)."
        )
    # --> Initialize the results CSV if it doesn't exist.
    if not os.path.isfile(RESULTS_CSV):
        pd.DataFrame(columns=RESULTS_COLUMNS).to_csv(RESULTS_CSV, index=False)
        print(f"Created {RESULTS_CSV}")
    # --> Never append to a CSV written with other columns (e.g. an old file).
    mv.check_results_header(RESULTS_CSV, RESULTS_COLUMNS)
    print(f"Output: {OUT_DIR}")
    print(f"Log: {LOG_FILE}")
    print(f"Upstream: {UPSTREAM_CSV}")
    if force:
        print("force: asteroids already in solutions.csv are recomputed")

    # --> Asteroids to fold = those listed in mics.csv.
    upstream = pd.read_csv(UPSTREAM_CSV)
    needed = {"provid", "solutions", "periods_h"}
    if not needed.issubset(upstream.columns):
        raise SystemExit(
            f"{UPSTREAM_CSV} must have columns provid, solutions, periods_h"
        )
    upstream["provid"] = upstream["provid"].astype(str).str.strip()
    upstream = upstream.drop_duplicates("provid", keep="last").reset_index(drop=True)

    # --> If not processing all asteroids, filter to the target.
    if target.lower() != "all":
        upstream = upstream[upstream["provid"] == target].reset_index(drop=True)
        if upstream.empty:
            raise SystemExit(f"Provid not found in {UPSTREAM_CSV}: {target}")

    print(f"{len(upstream)} asteroids to fold")
    # --> Orbital period of each Rubin designation, from the semi-major axis.
    orbits = pd.read_csv(mv.ORBITS_CSV, usecols=["provid_vro", "a"])
    orbits["provid_vro"] = orbits["provid_vro"].astype(str).str.strip()
    orbits = orbits.drop_duplicates("provid_vro", keep="last")
    orbital_period = {
        str(provid): orbital_period_d(axis)
        for provid, axis in zip(orbits["provid_vro"], orbits["a"])
    }
    # --> Load the MOI photometry once for the whole run.
    df = mv.load_moi_photometry()
    t0 = time.perf_counter()
    succeeded = []
    failed = []
    skipped = []

    for i, (_, row_up) in enumerate(upstream.iterrows(), start=1):
        provid = str(row_up["provid"])
        already = mv.already_in_outputs(provid, RESULTS_CSV)
        if already and not force:
            print(f"{provid}: already in solutions.csv, skip")
            # --> The fold is kept; the retained panels are still copied.
            copy_solution_data(provid, row_up["solutions"])
            skipped.append(provid)
            continue
        # --> Fold every retained period for this asteroid.
        if force and already:
            print(f"{provid}: force, repeating the solutions")
            remove_solution_figures(provid)
        rows = mvroc_solution_asteroid(
            df,
            provid,
            row_up["solutions"],
            row_up["periods_h"],
            orbital_period.get(provid, float("nan")),
            write_csv=not (force and already),
        )
        if force and already and rows:
            mv.replace_provid_rows(RESULTS_CSV, [provid], rows, RESULTS_COLUMNS)
        if rows is not None:
            copy_solution_data(provid, row_up["solutions"])
            succeeded.append(provid)
        else:
            failed.append(provid)
        elapsed = time.perf_counter() - t0
        print(
            f"  elapsed: {elapsed / 60.0:.1f} m ({i}/{len(upstream)}), "
            f"ok={len(succeeded)}, fail={len(failed)}"
        )

    print()
    print(f"Succeeded: {len(succeeded)}")
    print(f"Skipped: {len(skipped)}")
    print(f"Failed: {len(failed)}")
    if failed:
        print(failed[:20])
    print(f"Done in {(time.perf_counter() - t0) / 60.0:.1f} m -> {OUT_DIR}")

if __name__ == "__main__":
    mvroc_solutions()
