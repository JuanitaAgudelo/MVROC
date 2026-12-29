#!/usr/bin/env python3
"""Shape fits of every retained MVROC solution.

Stage: shapefits
Upstream: taxonomies (outputs/taxonomies/taxonomies.csv),
solutions (outputs/solutions/solutions.csv) and photometry
(mois, states, crossmatches)
Downstream: sizes

Usage (always from the pipeline/ directory):

    python shapefits.py "1981 US22"
    python shapefits.py 1981_US22
    python shapefits.py all
    python shapefits.py all quiet
    python shapefits.py all nproc=4
    python shapefits.py all quiet nproc=4
    python shapefits.py "1997 NN1" force
    python shapefits.py all force

Reads retained periods from outputs/solutions/solutions.csv and photometry
via mv.load_moi_photometry(). For every solution the color-corrected folded
curve is fitted with a contact-binary model of two touching spheres and with
an equator-on triaxial ellipsoid, following code/catalogue_pipeline.py.
Writes outputs/shapefits/: shapefits.csv,
shapefits_figures/<provid>_S<solution_id>_shapefits.webp and shapefits.log.
One CSV row and one figure per solution. With `all quiet` the terminal
shows only the asteroid name and the elapsed line; the log keeps the full
text. `nproc=4` runs four asteroids at a time; the parent process is the
only one that appends shapefits.csv. `force` repeats the fit of an asteroid
already listed in shapefits.csv and replaces its rows and figures.
"""

import io
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import least_squares

import foldings as fd
import mvroc_common as mv
import solutions as so

# ---------------------------------------------------------------------------
# Shapefits constants
# ---------------------------------------------------------------------------
OUT_DIR = "outputs/shapefits"
FIG_DIR = f"{OUT_DIR}/shapefits_figures"
RESULTS_CSV = f"{OUT_DIR}/shapefits.csv"
LOG_FILE = f"{OUT_DIR}/shapefits.log"
QUIET = False  # all quiet: terminal shows only name and elapsed
WORKER_DF = None  # photometry loaded once in each worker process
WORKER_SOLUTIONS = None  # solutions loaded once in each worker process
UPSTREAM_CSV = "outputs/taxonomies/taxonomies.csv"
SOLUTIONS_CSV = mv.SOLUTIONS_CSV
BAND_COLORS = fd.BAND_COLORS
# A point farther than this many light-curve amplitudes from the curve
# is left out of the shape fit and of the reduced chi-square.
OUTLIER_AMP_FACTOR = 2.0

SHAPE_COLUMNS = [
    "chi_r_sph",
    "absr_deltam_sph",
    "q_sph",
    "q_sph_err",
    "phi_sph_deg",
    "phi_sph_err_deg",
    "amp_sph",
    "m_mid_sph",
    "m_sep",
    "p_rot_sph_h",
    "chi_r_ell",
    "absr_deltam_ell",
    "a_over_b",
    "a_over_b_err",
    "amp_ell",
    "m_mid_ell",
    "m_ab",
    "p_rot_ell_h",
]
RESULTS_COLUMNS = ["provid", "solution_id", "p_rot_h"] + SHAPE_COLUMNS

# ---------------------------------------------------------------------------
# Shape models
# ---------------------------------------------------------------------------
def touching_spheres_area(theta, q, phi):
    """Projected area of two touching spheres, with r1 = 1 and r2 = q.

    Parameters
    ----------
    theta : array-like
        Rotation angle in radians.
    q : float
        Radius ratio r2 / r1.
    phi : float
        Aspect angle in radians.

    Returns
    -------
    ndarray
        Projected area at each angle.
    """
    r1, r2 = 1.0, q
    d = (r1 + r2) * np.sqrt(np.cos(theta) ** 2 + np.sin(theta) ** 2 * np.cos(phi) ** 2)
    d = np.maximum(d, 1e-9)
    xi1 = np.arccos(np.clip((d**2 + r1**2 - r2**2) / (2 * d * r1), -1, 1))
    xi2 = np.arccos(np.clip((d**2 + r2**2 - r1**2) / (2 * d * r2), -1, 1))
    return r1**2 * (np.pi - xi1 + np.sin(xi1) * np.cos(xi1)) + r2**2 * (
        np.pi - xi2 + np.sin(xi2) * np.cos(xi2)
    )


def touching_spheres_mag(phase, m_sep, q, cos2phi, theta0):
    """Magnitude of the contact-binary model versus rotational phase.

    Parameters
    ----------
    phase : array-like
        Rotational phase from 0 to 1.
    m_sep : float
        Magnitude when the two spheres are fully separated.
    q, cos2phi, theta0 : float
        Radius ratio, squared cosine of the aspect angle, and phase origin.

    Returns
    -------
    ndarray
        Model magnitude.
    """
    phi = np.arccos(np.sqrt(np.clip(cos2phi, 0, 1)))
    area = touching_spheres_area(2 * np.pi * phase + theta0, q, phi)
    return m_sep - 2.5 * np.log10(area / (np.pi * (1.0 + q**2)))


def ellipsoid_area(theta, b, c, phi, a=1.0):
    """Projected area of a triaxial ellipsoid rotating about c.

    Parameters
    ----------
    theta : array-like
        Rotation angle in radians.
    b, c, a : float
        Semi-axes. The default long axis is a = 1.
    phi : float
        Aspect angle in radians.

    Returns
    -------
    ndarray
        Projected area at each angle.
    """
    sphi, cphi = np.sin(phi), np.cos(phi)
    return np.pi * np.sqrt(
        (a * c * np.cos(theta) * sphi) ** 2
        + (b * c * np.sin(theta) * sphi) ** 2
        + (a * b * cphi) ** 2
    )


def ellipsoid_mag(phase, m_ab, b, c_over_b, cos2phi, theta0):
    """Magnitude of the ellipsoid model versus rotational phase.

    Parameters
    ----------
    phase : array-like
        Rotational phase from 0 to 1.
    m_ab : float
        Magnitude of the a-b face, with a = 1.
    b, c_over_b, cos2phi, theta0 : float
        Axis ratio b/a, c/b, squared cosine of the aspect angle, and phase
        origin.

    Returns
    -------
    ndarray
        Model magnitude.
    """
    phi = np.arccos(np.sqrt(np.clip(cos2phi, 0, 1)))
    area = ellipsoid_area(2 * np.pi * phase + theta0, b, c_over_b * b, phi)
    return m_ab - 2.5 * np.log10(area / (np.pi * b))


def shape_inliers(frame, item, y, freq):
    """Mask of color-corrected points that stay within the light curve.

    A point is an outlier when it lies more than OUTLIER_AMP_FACTOR times
    the curve amplitude above or below the two-peak model of the solution.

    Parameters
    ----------
    frame : dict
        Output of solutions.prepare_twopeak_frame.
    item : dict
        Output of solutions.score_twopeak_frequency, with the model curve
        and its amplitude.
    y : array-like
        Color-corrected magnitudes.
    freq : float
        Photometric frequency of the solution, in cycles/day.

    Returns
    -------
    ndarray of bool
        True for points kept in the shape fit.
    """
    y = np.asarray(y, dtype=float)
    phase = rotational_phase(frame["ts"], frame["t0"], freq)
    curve = np.interp(
        phase,
        np.asarray(item["phase_grid"], dtype=float),
        np.asarray(item["y_model"], dtype=float),
        period=1.0,
    )
    amp = float(item["amp"])
    if not np.isfinite(amp) or amp <= 0:
        amp, _bright, _faint = fd.data_amplitude(y)
    if not np.isfinite(amp) or amp <= 0:
        return np.isfinite(y)
    return np.isfinite(y) & (np.abs(y - curve) <= OUTLIER_AMP_FACTOR * amp)


def rotational_phase(t, t0, freq):
    """Rotational phase of a two-peak fold.

    Parameters
    ----------
    t : array-like
        Times in days.
    t0 : float
        Time origin in days.
    freq : float
        Photometric frequency in cycles/day.

    Returns
    -------
    ndarray
        Phase from 0 to 1.
    """
    return np.mod((np.asarray(t, dtype=float) - t0) * freq / 2.0, 1.0)


def best_least_squares(residuals, lower, upper, starts):
    """Least-squares fit from several starts, keeping the lowest cost.

    Parameters
    ----------
    residuals : callable
        Residual vector of the parameter array.
    lower, upper : sequence of float
        Parameter bounds.
    starts : sequence of sequence of float
        Initial parameter vectors.

    Returns
    -------
    OptimizeResult
        Fit with the smallest cost.
    """
    lower = np.asarray(lower, dtype=float)
    upper = np.asarray(upper, dtype=float)
    best = None
    for p0 in starts:
        p0 = np.clip(np.asarray(p0, dtype=float), lower + 1e-10, upper - 1e-10)
        sol = least_squares(residuals, p0, bounds=(lower, upper))
        if best is None or sol.cost < best.cost:
            best = sol
    return best


def fit_scale(cost, jac, n_data, n_param):
    """Reduced chi-square and parameter errors of one least-squares fit.

    Parameters
    ----------
    cost : float
        Half the sum of squared residuals, as returned by least_squares.
    jac : ndarray
        Jacobian at the solution.
    n_data, n_param : int
        Number of points and number of fitted parameters.

    Returns
    -------
    chi_r : float
        Reduced chi-square. NaN if there is no degree of freedom.
    err : ndarray
        One-sigma errors of the fitted parameters.
    """
    ndof = n_data - n_param
    chi_r = 2 * cost / ndof if ndof > 0 else np.nan
    cov = np.linalg.pinv(jac.T @ jac) * chi_r
    err = np.sqrt(np.clip(np.diag(cov), 0, None))
    return chi_r, err


def absr_deltam(y, model, deltam):
    """Mean absolute residual divided by the light-curve amplitude.

    Parameters
    ----------
    y, model : array-like
        Magnitudes and model magnitudes.
    deltam : float
        Peak-to-peak amplitude of the model, in magnitudes.

    Returns
    -------
    float
        Mean of |y - model| divided by deltam. NaN when the amplitude
        is missing or not positive.
    """
    amp = float(deltam)
    residual = np.asarray(y, dtype=float) - np.asarray(model, dtype=float)
    residual = residual[np.isfinite(residual)]
    if len(residual) == 0 or not np.isfinite(amp) or amp <= 0:
        return np.nan
    return float(np.mean(np.abs(residual)) / amp)


def fit_touching_spheres(t, y, dy, freq0, t0):
    """Fit the contact-binary light curve.

    Parameters
    ----------
    t, y, dy : array-like
        Times in days, color-corrected magnitudes, and magnitude errors.
    freq0 : float
        Starting photometric frequency in cycles/day.
    t0 : float
        Time origin in days.

    Returns
    -------
    dict
        Fitted contact-binary parameters and the model curve.
    """

    def residuals(p):
        m_sep, q, cos2phi, theta0, freq = p
        model = touching_spheres_mag(
            rotational_phase(t, t0, freq), m_sep, q, cos2phi, theta0
        )
        return (y - model) / dy

    lower = [y.min() - 2, 0.05, 0.0, -2 * np.pi, freq0 * 0.98]
    upper = [y.max() + 2, 20.0, 1.0, 4 * np.pi, freq0 * 1.02]
    rng = np.random.default_rng(42)
    starts = [
        [
            np.median(y) + rng.normal(0, 0.3),
            rng.uniform(0.2, 3.0),
            rng.uniform(0, 1),
            rng.uniform(0, 2 * np.pi),
            freq0 * (1 + rng.normal(0, 5e-4)),
        ]
        for _ in range(100)
    ]
    best = best_least_squares(residuals, lower, upper, starts)
    m_sep, q_fit, cos2phi, theta0, freq = best.x
    chi_r, err = fit_scale(best.cost, best.jac, len(t), len(best.x))
    q_can = min(q_fit, 1 / q_fit)
    q_err = err[1] * (1 if q_fit <= 1 else 1 / q_fit**2)
    phi = np.arccos(np.sqrt(np.clip(cos2phi, 0, 1)))
    phi_err = err[2] / max(2 * np.sqrt(max(cos2phi, 0)) * np.sin(phi), 1e-3)
    phi_is_limit = cos2phi < 2 * err[2]
    ph_grid = np.linspace(0, 1, 2000)
    m_grid = touching_spheres_mag(ph_grid, m_sep, q_fit, cos2phi, theta0)
    m_bright, m_faint = float(m_grid.min()), float(m_grid.max())
    amp_sph = m_faint - m_bright
    model = touching_spheres_mag(
        rotational_phase(t, t0, freq), m_sep, q_fit, cos2phi, theta0
    )
    return {
        "m_sep": float(m_sep),
        "q_fit": float(q_fit),
        "q_sph": float(q_can),
        "q_sph_err": float(q_err),
        "cos2phi": float(cos2phi),
        "theta0": float(theta0),
        "freq": float(freq),
        "chi_r_sph": float(chi_r),
        "absr_deltam_sph": absr_deltam(y, model, amp_sph),
        "phi_sph_deg": float(np.rad2deg(phi)),
        "phi_sph_err_deg": np.nan if phi_is_limit else float(np.rad2deg(phi_err)),
        "amp_sph": amp_sph,
        "m_mid_sph": 0.5 * (m_bright + m_faint),
        "p_rot_sph_h": float(48 / freq),
        "ph_grid": ph_grid,
        "m_grid": m_grid,
    }


def fit_ellipsoid(t, y, dy, freq0, t0):
    """Fit the equator-on triaxial-ellipsoid light curve.

    Parameters
    ----------
    t, y, dy : array-like
        Times in days, color-corrected magnitudes, and magnitude errors.
    freq0 : float
        Starting photometric frequency in cycles/day.
    t0 : float
        Time origin in days.

    Returns
    -------
    dict
        Fitted ellipsoid parameters and the model curve.
    """

    def residuals(p):
        m_ab, b, theta0, freq = p
        model = ellipsoid_mag(rotational_phase(t, t0, freq), m_ab, b, 1.0, 0.0, theta0)
        return (y - model) / dy

    lower = [y.min() - 2, 0.05, -2 * np.pi, freq0 * 0.98]
    upper = [y.max() + 2, 1.0, 4 * np.pi, freq0 * 1.02]
    rng = np.random.default_rng(7)
    starts = [
        [
            np.median(y) + rng.normal(0, 0.2),
            rng.uniform(0.3, 0.95),
            rng.uniform(0, 2 * np.pi),
            freq0 * (1 + rng.normal(0, 5e-4)),
        ]
        for _ in range(60)
    ]
    best = best_least_squares(residuals, lower, upper, starts)
    m_ab, b, theta0, freq = best.x
    chi_r, err = fit_scale(best.cost, best.jac, len(t), len(best.x))
    ph_grid = np.linspace(0, 1, 2000)
    m_grid = ellipsoid_mag(ph_grid, m_ab, b, 1.0, 0.0, theta0)
    m_bright, m_faint = float(m_grid.min()), float(m_grid.max())
    amp_ell = m_faint - m_bright
    model = ellipsoid_mag(rotational_phase(t, t0, freq), m_ab, b, 1.0, 0.0, theta0)
    b = float(b)
    b_err = float(err[1])
    # The fit uses b/a. The reported axis ratio is the elongation a/b.
    a_over_b = 1.0 / b
    a_over_b_err = b_err / (b * b)
    return {
        "m_ab": float(m_ab),
        "b_over_a": b,
        "a_over_b": float(a_over_b),
        "a_over_b_err": float(a_over_b_err),
        "theta0": float(theta0),
        "freq": float(freq),
        "chi_r_ell": float(chi_r),
        "absr_deltam_ell": absr_deltam(y, model, amp_ell),
        "amp_ell": amp_ell,
        "m_mid_ell": 0.5 * (m_bright + m_faint),
        "p_rot_ell_h": float(48 / freq),
        "ph_grid": ph_grid,
        "m_grid": m_grid,
    }

# ---------------------------------------------------------------------------
# Plot
# ---------------------------------------------------------------------------
def shapefits_figure_path(provid, solution_id):
    """WebP path of one shape-fit figure.

    Parameters
    ----------
    provid : str
        Asteroid name.
    solution_id : str or int
        Solution id.

    Returns
    -------
    str
        Path such as outputs/shapefits/shapefits_figures/1981_US22_S1_shapefits.webp.

    Examples
    --------
    >>> shapefits_figure_path("1981 US22", 1)
    'outputs/shapefits/shapefits_figures/1981_US22_S1_shapefits.webp'
    """
    slug = str(provid).replace(" ", "_")
    return f"{FIG_DIR}/{slug}_S{solution_id}_shapefits.webp"


def draw_sphere_inset(ax, q_can, box=None, phi_deg=None):
    """Draw the two fitted lobes inside ax.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        Axes that receive the inset.
    q_can : float
        Canonical radius ratio, at most 1.
    box : sequence of float or None
        Inset box in axes coordinates.
    phi_deg : float or None
        Aspect angle in degrees, drawn above the lobes when finite.
    """
    alpha, beta = np.deg2rad(18), np.deg2rad(12)
    r1_s, r2_s = 1.0, q_can
    view = np.array([np.sin(alpha), np.cos(alpha) * np.cos(beta), np.sin(beta)])
    view /= np.linalg.norm(view)
    right = np.cross(np.array([0.0, 0.0, 1.0]), -view)
    right /= np.linalg.norm(right)
    up = np.cross(-view, right)

    def sphere_face(color, n=200):
        g = np.linspace(-1, 1, n)
        u, v = np.meshgrid(g, g)
        rho2 = u**2 + v**2
        nz = np.sqrt(np.clip(1 - rho2, 0, None))
        light = np.array([-0.30, 0.48, 0.82])
        light /= np.linalg.norm(light)
        shade = np.clip(u * light[0] + v * light[1] + nz * light[2], 0, 1)
        rgb = np.array(plt.matplotlib.colors.to_rgb(color))
        img = np.zeros((n, n, 4))
        intensity = (0.20 + 0.80 * shade) * (0.45 + 0.55 * nz)
        img[..., :3] = np.clip(
            rgb * intensity[..., None] + 0.40 * (shade**24)[..., None], 0, 1
        )
        img[..., 3] = np.clip((1 - rho2) * (n / 3.5), 0, 1)
        return img

    lobes = [
        {"center": np.array([-r2_s, 0.0, 0.0]), "radius": r1_s},
        {"center": np.array([r1_s, 0.0, 0.0]), "radius": r2_s},
    ]
    lobes.sort(key=lambda item: np.dot(item["center"], view))
    if box is None:
        box = [0.02, 0.02, 0.96, 0.96]
    axins = ax.inset_axes(box)
    axins.set_xticks([])
    axins.set_yticks([])
    for spine in axins.spines.values():
        spine.set_linewidth(0.6)
        spine.set_color("0.45")
    axins.set_facecolor("white")
    placed = []
    for lobe in lobes:
        point = np.array([np.dot(lobe["center"], right), np.dot(lobe["center"], up)])
        radius = lobe["radius"]
        axins.imshow(
            sphere_face("#8a8a8a"),
            origin="lower",
            aspect="equal",
            interpolation="bilinear",
            extent=[
                point[0] - radius,
                point[0] + radius,
                point[1] - radius,
                point[1] + radius,
            ],
            zorder=2,
        )
        axins.add_patch(
            plt.Circle((point[0], point[1]), radius, fill=False, ec="0.12", lw=0.6, zorder=3)
        )
        placed.append((point, radius))
    y_lab = min(point[1] - radius for point, radius in placed) - 0.08
    x_mid = float(np.mean([point[0] for point, _ in placed]))
    axins.text(
        x_mid,
        y_lab - 0.28,
        rf"$q = {q_can:.2f}$",
        ha="center",
        va="top",
        fontsize=7,
        color="0.15",
    )
    y_floor = y_lab - 0.7
    y_ceil_extra = 0.18
    if phi_deg is not None and np.isfinite(phi_deg):
        y_top = max(point[1] + radius for point, radius in placed) + 0.10
        axins.text(
            x_mid,
            y_top,
            rf"$\phi = {float(phi_deg):.0f}^\circ$",
            ha="center",
            va="bottom",
            fontsize=7,
            color="0.15",
        )
        y_ceil_extra = 0.42
    xs = np.concatenate([[point[0] - radius, point[0] + radius] for point, radius in placed])
    ys = np.concatenate([[point[1] - radius, point[1] + radius] for point, radius in placed])
    axins.set_xlim(xs.min() - 0.22, xs.max() + 0.22)
    axins.set_ylim(y_floor, ys.max() + y_ceil_extra)
    axins.set_aspect("equal", adjustable="box")


def draw_ellipsoid_inset(ax, a_over_b, box=None):
    """Draw the fitted equator-on ellipsoid inside ax.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        Axes that receive the inset.
    a_over_b : float
        Reported axis ratio a/b.
    box : sequence of float or None
        Inset box in axes coordinates.
    """
    a_over_b = float(a_over_b)
    b_over_a = 1.0 / a_over_b
    a_ax, b_ax, c_ax = 1.0, b_over_a, b_over_a
    alpha, beta = np.deg2rad(18), np.deg2rad(12)
    view = np.array([np.sin(alpha), np.cos(alpha) * np.cos(beta), np.sin(beta)])
    view /= np.linalg.norm(view)
    right = np.cross(np.array([0.0, 0.0, 1.0]), -view)
    right /= np.linalg.norm(right)
    up = np.cross(-view, right)
    n = 200
    span = 1.2 * max(a_ax, b_ax, c_ax)
    g = np.linspace(-span, span, n)
    uu, vv = np.meshgrid(g, g)
    origin = uu[..., None] * right + vv[..., None] * up + 4.0 * view
    direction = np.broadcast_to(-view, origin.shape)
    qdiag = np.array([1 / a_ax**2, 1 / b_ax**2, 1 / c_ax**2])
    quad_a = np.sum(direction**2 * qdiag, axis=-1)
    quad_b = 2 * np.sum(origin * direction * qdiag, axis=-1)
    quad_c = np.sum(origin**2 * qdiag, axis=-1) - 1.0
    disc = quad_b**2 - 4 * quad_a * quad_c
    hit = disc > 0
    sqrt_disc = np.sqrt(np.clip(disc, 0, None))
    travel = np.where(hit, (-quad_b - sqrt_disc) / (2 * quad_a), np.nan)
    point = origin + travel[..., None] * direction
    normal = point * qdiag
    normal /= np.linalg.norm(normal, axis=-1, keepdims=True)
    light = np.array([-0.30, 0.48, 0.82])
    light /= np.linalg.norm(light)
    shade = np.clip(np.sum(normal * light, axis=-1), 0, 1)
    facing = np.clip(np.sum(normal * (-view), axis=-1), 0, 1)
    rgb = np.array(plt.matplotlib.colors.to_rgb("#8a8a8a"))
    image = np.zeros((n, n, 4))
    intensity = (0.20 + 0.80 * shade) * (0.45 + 0.55 * facing)
    image[..., :3] = np.clip(
        rgb * intensity[..., None] + 0.40 * (shade**24)[..., None], 0, 1
    )
    image[..., 3] = np.where(hit, 1.0, 0.0)
    camera = np.column_stack([right, up])
    quadric = camera.T @ np.diag([a_ax**2, b_ax**2, c_ax**2]) @ camera
    evals, evecs = np.linalg.eigh(quadric)
    order = np.argsort(evals)[::-1]
    evals, evecs = evals[order], evecs[:, order]
    ell_w, ell_h = 2 * np.sqrt(np.clip(evals, 0, None))
    ell_ang = np.degrees(np.arctan2(evecs[1, 0], evecs[0, 0]))
    if box is None:
        box = [0.02, 0.02, 0.96, 0.96]
    axins = ax.inset_axes(box)
    axins.set_xticks([])
    axins.set_yticks([])
    for spine in axins.spines.values():
        spine.set_linewidth(0.6)
        spine.set_color("0.45")
    axins.set_facecolor("white")
    axins.imshow(
        image,
        origin="lower",
        aspect="equal",
        interpolation="bilinear",
        extent=[g.min(), g.max(), g.min(), g.max()],
        zorder=2,
    )
    axins.add_patch(
        plt.matplotlib.patches.Ellipse(
            (0, 0), ell_w, ell_h, angle=ell_ang, fill=False, ec="0.12", lw=0.6, zorder=3
        )
    )
    hit_y, hit_x = np.nonzero(hit)
    step = (g[-1] - g[0]) / max(n - 1, 1)
    if hit_x.size:
        x_min = float(g[0] + hit_x.min() * step)
        x_max = float(g[0] + hit_x.max() * step)
        y_min = float(g[0] + hit_y.min() * step)
        y_max = float(g[0] + hit_y.max() * step)
    else:
        x_min, x_max, y_min, y_max = -1.0, 1.0, -1.0, 1.0
    pad = 0.12
    label_y = y_min - 0.08
    axins.text(
        0.5 * (x_min + x_max),
        label_y,
        rf"$a/b = {a_over_b:.2f}$",
        ha="center",
        va="top",
        fontsize=7,
        color="0.15",
    )
    # Limits follow the rendered silhouette, so the body and the label
    # stay inside the preview box for both round and flat ellipsoids.
    axins.set_xlim(x_min - pad, x_max + pad)
    axins.set_ylim(label_y - 0.34, y_max + pad)
    axins.set_aspect("equal", adjustable="box")


def shapefits_plot(provid, solution_id, p_rot_h, frame, y, dy, freq0, spheres, ellipsoid):
    """Plot the folded curve, both shape models, residuals and drawings.

    Parameters
    ----------
    provid : str
        Asteroid name.
    solution_id : str or int
        Solution id.
    p_rot_h : float
        Rotation period of the solution, in hours.
    frame : dict
        Output of solutions.prepare_twopeak_frame.
    y, dy : ndarray
        Color-corrected magnitudes and errors.
    freq0 : float
        Photometric frequency of the solution, in cycles/day.
    spheres, ellipsoid : dict
        Fitted models.

    Returns
    -------
    str
        Path of the written figure.
    """
    t = frame["ts"]
    t0 = frame["t0"]
    filts = frame["filts"]
    present = frame["present"]
    ref = frame["ref"]
    fig = plt.figure(figsize=(11.5, 9.2))
    grid = fig.add_gridspec(
        3,
        2,
        height_ratios=[3.2, 1.15, 1.15],
        width_ratios=[4.0, 1.15],
        hspace=0.12,
        wspace=0.08,
    )
    ax = fig.add_subplot(grid[0, 0])
    ax_sph = fig.add_subplot(grid[1, 0], sharex=ax)
    ax_ell = fig.add_subplot(grid[2, 0], sharex=ax)
    ax_sph_draw = fig.add_subplot(grid[1, 1])
    ax_ell_draw = fig.add_subplot(grid[2, 1])

    # The fitted frequency can differ from the solution frequency, and the
    # phase drift grows with the observing baseline. Fold at the fitted
    # contact-binary frequency so the curve and the points share one phase.
    ph_show = rotational_phase(t, t0, spheres["freq"])
    ph_grid = spheres["ph_grid"]
    t_show = t0 + ph_grid * 2.0 / spheres["freq"]
    m_sph_show = spheres["m_grid"]
    m_ell_show = ellipsoid_mag(
        rotational_phase(t_show, t0, ellipsoid["freq"]),
        ellipsoid["m_ab"],
        ellipsoid["b_over_a"],
        1.0,
        0.0,
        ellipsoid["theta0"],
    )
    for filt in present:
        sel = filts == filt
        if not np.any(sel):
            continue
        ax.errorbar(
            ph_show[sel],
            y[sel],
            yerr=dy[sel],
            fmt="o",
            ms=4,
            alpha=0.75,
            color=BAND_COLORS.get(f"L{filt}", "k"),
            ecolor="0.75",
            label=f"L{filt}",
            zorder=3,
        )
    ax.plot(ph_grid, m_sph_show, "k", lw=2.2, label=rf"Contact: $\Delta m={spheres['amp_sph']:.2f}$")
    ax.plot(
        ph_grid,
        m_ell_show,
        color="C3",
        lw=2.0,
        label=rf"Ellipsoid: $\Delta m={ellipsoid['amp_ell']:.2f}$",
    )
    ax.set_ylabel(rf"$H$ (color-corrected to ${ref}$)")
    ax.invert_yaxis()
    ax.grid(True, alpha=0.3)
    ax.legend(loc="best", frameon=True, fontsize=7)
    ax.set_title(
        f"Shape fits to {provid} (on ${ref}$), "
        rf"$P_{{\mathrm{{rot}}}}$ = {p_rot_h:.6f} h (sol. {solution_id}), "
        rf"$P_{{\mathrm{{sph}}}}$ = {spheres['p_rot_sph_h']:.4f} h"
    )
    plt.setp(ax.get_xticklabels(), visible=False)

    ph_sph = rotational_phase(t, t0, spheres["freq"])
    res_sph = y - touching_spheres_mag(
        ph_sph, spheres["m_sep"], spheres["q_fit"], spheres["cos2phi"], spheres["theta0"]
    )
    ph_ell = rotational_phase(t, t0, ellipsoid["freq"])
    res_ell = y - ellipsoid_mag(
        ph_ell, ellipsoid["m_ab"], ellipsoid["b_over_a"], 1.0, 0.0, ellipsoid["theta0"]
    )
    for axis, residual, ylabel, chi_r, stat in (
        (ax_sph, res_sph, "r = Data $-$ spheres", spheres["chi_r_sph"], spheres["absr_deltam_sph"]),
        (ax_ell, res_ell, "r = Data $-$ ellipsoid", ellipsoid["chi_r_ell"], ellipsoid["absr_deltam_ell"]),
    ):
        for filt in present:
            sel = filts == filt
            if not np.any(sel):
                continue
            phase = ph_sph if axis is ax_sph else ph_ell
            axis.errorbar(
                phase[sel],
                residual[sel],
                yerr=dy[sel],
                fmt="o",
                ms=3,
                alpha=0.75,
                color=BAND_COLORS.get(f"L{filt}", "k"),
                ecolor="0.75",
            )
        axis.axhline(0, color="k", lw=1)
        axis.set_ylabel(ylabel)
        axis.invert_yaxis()
        axis.grid(True, alpha=0.3)
        axis.text(
            0.98,
            0.92,
            rf"$\chi^2_\nu = {chi_r:.1f}$   "
            rf"$\langle |r| \rangle/\Delta m = {stat:.3f}$",
            transform=axis.transAxes,
            ha="right",
            va="top",
            fontsize=9,
        )
    plt.setp(ax_sph.get_xticklabels(), visible=False)
    ax_ell.set_xlabel("Phase at the rotation period ($2P$)")
    ax_ell.set_xlim(0, 1)

    for ax_draw in (ax_sph_draw, ax_ell_draw):
        ax_draw.set_xticks([])
        ax_draw.set_yticks([])
        for spine in ax_draw.spines.values():
            spine.set_visible(False)
    draw_sphere_inset(ax_sph_draw, spheres["q_sph"], phi_deg=float(spheres["phi_sph_deg"]))
    draw_ellipsoid_inset(ax_ell_draw, ellipsoid["a_over_b"])
    fig.subplots_adjust(left=0.08, right=0.97, top=0.94, bottom=0.07)
    path = shapefits_figure_path(provid, solution_id)
    mv.save_figure(fig, path, watermark_axes=(ax,))
    print(f"  shapefits: {path}")
    return path

# ---------------------------------------------------------------------------
# Science: one asteroid
# ---------------------------------------------------------------------------
def empty_shape_row(provid, solution_id, p_rot_h):
    """CSV row with the shape columns left empty.

    Parameters
    ----------
    provid : str
        Asteroid name.
    solution_id : str or int
        Solution id.
    p_rot_h : float
        Rotation period in hours.

    Returns
    -------
    dict
        Row with NaN shape parameters.
    """
    row = {"provid": provid, "solution_id": str(solution_id), "p_rot_h": float(p_rot_h)}
    for column in SHAPE_COLUMNS:
        row[column] = np.nan
    return row


def mvroc_shapefits_asteroid(df, provid, solutions, qplot=True, write_csv=True):
    """Fit both shape models to every retained solution of one asteroid.

    Parameters
    ----------
    df : DataFrame
        Full MOI photometry from mv.load_moi_photometry.
    provid : str
        Asteroid name.
    solutions : DataFrame
        Rows of solutions.csv for this asteroid.
    qplot : bool, optional
        If True (default), write one figure per solution.
    write_csv : bool, optional
        If True (default), append the rows to shapefits.csv. Workers pass
        False so only the parent process writes the catalogue file.

    Returns
    -------
    list of dict
        Result rows for shapefits.csv.
    """
    print("=" * 20 + "\n" + provid + "\n" + "=" * 20)
    df_obj = mv.prepare_asteroid(df, provid)
    rows = []
    if df_obj.empty:
        print("  skip: no photometric observations in MOI photometry")
        for _, sol in solutions.iterrows():
            rows.append(empty_shape_row(provid, sol["solution_id"], sol["p_rot_h"]))
        return rows

    frame = so.prepare_twopeak_frame(df_obj)
    if frame is None:
        print("  skip: fewer than 2 filters for multiband fold")
        for _, sol in solutions.iterrows():
            rows.append(empty_shape_row(provid, sol["solution_id"], sol["p_rot_h"]))
        return rows

    dy = np.maximum(np.asarray(frame["ss"], dtype=float), 1e-4)
    for _, sol in solutions.iterrows():
        solution_id = sol["solution_id"]
        p_rot_h = float(sol["p_rot_h"])
        freq = 48.0 / p_rot_h
        try:
            item = so.score_twopeak_frequency(frame, freq, [f"MVROC solution {solution_id}"])
            y = np.asarray(item["y_on_ref"], dtype=float)
            keep = shape_inliers(frame, item, y, freq)
            n_out = int((~keep).sum())
            if n_out:
                print(
                    f"  solution {solution_id}: rejected {n_out} outlier(s) "
                    f"beyond {OUTLIER_AMP_FACTOR:.0f} light-curve amplitudes"
                )
            frame_fit = dict(frame)
            frame_fit["ts"] = np.asarray(frame["ts"])[keep]
            frame_fit["filts"] = np.asarray(frame["filts"])[keep]
            frame_fit["ss"] = np.asarray(frame["ss"])[keep]
            frame_fit["present"] = [
                filt for filt in frame["present"] if np.any(frame_fit["filts"] == filt)
            ]
            y = y[keep]
            dy_fit = dy[keep]
            spheres = fit_touching_spheres(
                frame_fit["ts"], y, dy_fit, freq, frame["t0"]
            )
            ellipsoid = fit_ellipsoid(frame_fit["ts"], y, dy_fit, freq, frame["t0"])
        except Exception as exc:
            print(f"  solution {solution_id}: fit failed ({exc})")
            rows.append(empty_shape_row(provid, solution_id, p_rot_h))
            continue
        if qplot:
            shapefits_plot(
                provid, solution_id, p_rot_h, frame_fit, y, dy_fit, freq, spheres, ellipsoid
            )
        row = {
            "provid": provid,
            "solution_id": str(solution_id),
            "p_rot_h": p_rot_h,
        }
        for column in SHAPE_COLUMNS:
            source = spheres if column in spheres else ellipsoid
            row[column] = source[column]
        rows.append(row)
        print(
            f"  solution {solution_id}: P_rot = {p_rot_h:.6f} h, "
            f"chi_r_sph = {spheres['chi_r_sph']:.2f}, "
            f"absr_deltam_sph = {spheres['absr_deltam_sph']:.3f}, "
            f"q = {spheres['q_sph']:.3f}, "
            f"P_sph = {spheres['p_rot_sph_h']:.4f} h; "
            f"chi_r_ell = {ellipsoid['chi_r_ell']:.2f}, "
            f"absr_deltam_ell = {ellipsoid['absr_deltam_ell']:.3f}, "
            f"a/b = {ellipsoid['a_over_b']:.3f}, "
            f"P_ell = {ellipsoid['p_rot_ell_h']:.4f} h"
        )

    if write_csv:
        pd.DataFrame(rows, columns=RESULTS_COLUMNS).to_csv(
            RESULTS_CSV, mode="a", header=False, index=False
        )
    return rows

def read_shapefits_cli(args):
    """Target, quiet flag, process count and force flag from the command line.

    Parameters
    ----------
    args : list of str
        Arguments after the script name.

    Returns
    -------
    target : str
        Provid, or "all".
    quiet : bool
        True for a catalogue run that prints only the banner and elapsed line.
    nproc : int
        Worker processes. 1 keeps the sequential loop.
    force : bool
        True repeats asteroids already listed in shapefits.csv.

    Examples
    --------
    >>> read_shapefits_cli(["all", "nproc=4"])
    ('all', False, 4, False)
    >>> read_shapefits_cli(["all", "quiet", "nproc=4"])
    ('all', True, 4, False)
    >>> read_shapefits_cli(["1997_NN1"])
    ('1997_NN1', False, 1, False)
    >>> read_shapefits_cli(["1997 NN1", "force"])
    ('1997 NN1', False, 1, True)
    """
    quiet = False
    force = False
    nproc = 1
    rest = []
    for arg in args:
        low = arg.lower()
        if low == "quiet":
            quiet = True
        elif low == "force":
            force = True
        elif low == "all quiet":
            rest.append("all")
            quiet = True
        elif low.startswith("nproc="):
            try:
                nproc = int(arg.split("=", 1)[1])
            except ValueError:
                nproc = 0
        else:
            rest.append(arg)
    if len(rest) != 1 or nproc < 1:
        return None
    target = rest[0]
    if (quiet or nproc != 1) and target.lower() != "all":
        return None
    return target, quiet, nproc, force

def start_shapefits_worker(quiet):
    """Load photometry and solutions once in a worker process.

    Parameters
    ----------
    quiet : bool
        Same quiet flag as the parent. Worker text is captured either way.

    Returns
    -------
    None
    """
    global QUIET, WORKER_DF, WORKER_SOLUTIONS
    QUIET = quiet
    import matplotlib

    matplotlib.use("Agg", force=True)
    plt.switch_backend("Agg")
    # --> Each worker loads its own copy; spawn does not share the parent tables.
    silent = io.StringIO()
    parent_stdout = sys.stdout
    sys.stdout = silent
    try:
        WORKER_DF = mv.load_moi_photometry()
        WORKER_SOLUTIONS = pd.read_csv(SOLUTIONS_CSV)
        WORKER_SOLUTIONS["provid"] = WORKER_SOLUTIONS["provid"].astype(str).str.strip()
    finally:
        sys.stdout = parent_stdout

def run_shapefits_worker(provid):
    """Shape fits of one asteroid inside a worker.

    Parameters
    ----------
    provid : str
        Asteroid name.

    Returns
    -------
    provid : str
        Same asteroid name.
    rows : list of dict
        Result rows, empty on failure.
    text : str
        Printed detail of this asteroid, for the parent log.
    """
    buf = io.StringIO()
    parent_stdout = sys.stdout
    sys.stdout = buf
    try:
        sols = WORKER_SOLUTIONS[WORKER_SOLUTIONS["provid"] == provid]
        rows = mvroc_shapefits_asteroid(
            WORKER_DF, provid, sols, write_csv=False
        )
    except Exception as exc:
        rows = []
        print(f"  error: {provid}: {exc}")
    finally:
        sys.stdout = parent_stdout
    return provid, rows, buf.getvalue()

def shapefits_succeeded(rows):
    """True when at least one solution of the asteroid was fitted.

    Parameters
    ----------
    rows : list of dict
        Result rows of one asteroid.

    Returns
    -------
    bool
        True if any row has a finite contact-binary chi-square.
    """
    return bool(rows) and any(np.isfinite(row["chi_r_sph"]) for row in rows)

def remove_shapefits_figures(provid):
    """Delete the shape-fit figures already written for one asteroid.

    Parameters
    ----------
    provid : str
        Asteroid name.

    Returns
    -------
    int
        Number of figures removed.
    """
    slug = str(provid).replace(" ", "_")
    removed = 0
    if not os.path.isdir(FIG_DIR):
        return removed
    prefix = f"{slug}_S"
    suffix = "_shapefits.webp"
    for name in os.listdir(FIG_DIR):
        if name.startswith(prefix) and name.endswith(suffix):
            os.remove(os.path.join(FIG_DIR, name))
            removed += 1
    return removed

def upgrade_shapefits_csv():
    """Rewrite shapefits.csv when only retired columns changed.

    Returns
    -------
    None
    """
    if not os.path.isfile(RESULTS_CSV):
        return
    header = list(pd.read_csv(RESULTS_CSV, nrows=0).columns)
    if header == list(RESULTS_COLUMNS):
        return
    retired = {
        "sqrt_chi2_over_deltam2_sph",
        "sqrt_chi2_over_deltam2_ell",
        "r_deltam_sph",
        "r_deltam_ell",
        "b_over_a",
        "b_over_a_err",
    }
    renamed = {
        "r_deltam_sph": "absr_deltam_sph",
        "r_deltam_ell": "absr_deltam_ell",
    }
    extra = [column for column in header if column not in RESULTS_COLUMNS]
    missing = [column for column in RESULTS_COLUMNS if column not in header]
    kept = [column for column in header if column not in retired]
    expected_kept = [column for column in RESULTS_COLUMNS if column not in missing]
    if extra and not set(extra) <= retired:
        return
    if kept != expected_kept:
        return
    table = pd.read_csv(RESULTS_CSV)
    for old, new in renamed.items():
        if old in table.columns and new not in table.columns:
            table[new] = table[old]
    if "b_over_a" in table.columns and "a_over_b" not in table.columns:
        b_over_a = pd.to_numeric(table["b_over_a"], errors="coerce")
        table["a_over_b"] = 1.0 / b_over_a
        if "b_over_a_err" in table.columns:
            b_err = pd.to_numeric(table["b_over_a_err"], errors="coerce")
            table["a_over_b_err"] = b_err / (b_over_a * b_over_a)
    for column in RESULTS_COLUMNS:
        if column not in table.columns:
            table[column] = np.nan
    table[RESULTS_COLUMNS].to_csv(RESULTS_CSV, index=False)
    print(f"Updated columns of {RESULTS_CSV}")


def replace_shapefits_rows(provid, rows):
    """Replace the shapefits.csv rows of one asteroid.

    Parameters
    ----------
    provid : str
        Asteroid name.
    rows : list of dict
        New result rows for that asteroid.

    Returns
    -------
    None
    """
    if os.path.isfile(RESULTS_CSV):
        old = pd.read_csv(RESULTS_CSV)
        old["provid"] = old["provid"].astype(str).str.strip()
        old = old[old["provid"] != str(provid)]
    else:
        old = pd.DataFrame(columns=RESULTS_COLUMNS)
    new = pd.DataFrame(rows, columns=RESULTS_COLUMNS)
    pd.concat([old, new], ignore_index=True).to_csv(RESULTS_CSV, index=False)

# ---------------------------------------------------------------------------
# Shapefits driver
# ---------------------------------------------------------------------------
def mvroc_shapefits():
    """Fit the shape models from the command line.

    Must be launched from the pipeline/ directory.

    Stage: shapefits
    Upstream: taxonomies, solutions
    Downstream: sizes

    Command-line
    ------------
    One target, and optionally quiet with all:

    * provid - one asteroid name, e.g. "1981 US22" or 1981_US22
    * all - process every asteroid listed in solutions.csv
    * all quiet - same catalogue run; the terminal prints only the
      asteroid name and the elapsed line. The log keeps the full text.
    * all nproc=4 - same catalogue run, four asteroids at a time.
      quiet and nproc can be combined.
    * force - repeat an asteroid already listed in shapefits.csv.
      The previous rows and figures of that asteroid are replaced.
      force works with one provid or with all.

    Examples
    --------
    python shapefits.py "1981 US22"
    python shapefits.py 1981_US22
    python shapefits.py "1997 NN1" force
    python shapefits.py all force
    python shapefits.py all
    python shapefits.py all quiet
    python shapefits.py all nproc=4
    python shapefits.py all quiet nproc=4

    Inputs
    ------
    outputs/taxonomies/taxonomies.csv
        Taxonomy stage marker. The fit itself uses the solution periods.
    outputs/solutions/solutions.csv
        Retained solution ids and rotation periods.
    outputs/mois/mois.parquet, outputs/states/states.parquet,
    outputs/crossmatches/crossmatches.csv
        MOI photometry with H (via mv.load_moi_photometry).

    Outputs
    -------
    outputs/shapefits/shapefits.csv
        One row per retained solution, with contact-binary and ellipsoid
        parameters. The parent process is the only writer when nproc > 1.
    outputs/shapefits/shapefits_figures/<provid>_S<solution_id>_shapefits.webp
        Folded curve, both models, residuals and shape drawings.
    outputs/shapefits/shapefits.log
        Full run text (append mode). With all quiet the terminal is shorter.

    Returns
    -------
    None
    """
    # --> Check command-line arguments.
    parsed = read_shapefits_cli([arg.strip() for arg in sys.argv[1:]])
    if parsed is None:
        print(
            'Usage: python shapefits.py "<provid>" | '
            "python shapefits.py all | python shapefits.py all quiet | "
            "python shapefits.py all nproc=4 | "
            'python shapefits.py "<provid>" force | '
            "python shapefits.py all force"
        )
        raise SystemExit(2)
    target, quiet, nproc, force = parsed

    # --> Get the target provid.
    if target.lower() != "all":
        target = target.replace("_", " ")

    global QUIET
    QUIET = quiet

    # --> Create the output directory and the stage log.
    os.makedirs(FIG_DIR, exist_ok=True)
    log = open(LOG_FILE, "a", encoding="utf-8")
    screen_and_log = mv.LogOutput(sys.__stdout__, log)
    sys.stdout = screen_and_log

    if not os.path.isfile(UPSTREAM_CSV):
        raise SystemExit(
            f"Missing upstream taxonomies CSV: {UPSTREAM_CSV}\n"
            "Run the taxonomies stage first (outputs/taxonomies/taxonomies.csv)."
        )
    if not os.path.isfile(SOLUTIONS_CSV):
        raise SystemExit(
            f"Missing upstream solutions CSV: {SOLUTIONS_CSV}\n"
            "Run the solutions stage first (outputs/solutions/solutions.csv)."
        )
    if not os.path.isfile(RESULTS_CSV):
        pd.DataFrame(columns=RESULTS_COLUMNS).to_csv(RESULTS_CSV, index=False)
        print(f"Created {RESULTS_CSV}")
    upgrade_shapefits_csv()
    mv.check_results_header(RESULTS_CSV, RESULTS_COLUMNS)
    print(f"Output: {OUT_DIR}")
    print(f"Log: {LOG_FILE}")
    print(f"Upstream: {UPSTREAM_CSV}")

    # --> Solutions to fit = those listed in solutions.csv.
    upstream = pd.read_csv(SOLUTIONS_CSV)
    needed = {"provid", "solution_id", "p_rot_h"}
    if not needed.issubset(upstream.columns):
        raise SystemExit(f"{SOLUTIONS_CSV} must have columns provid, solution_id, p_rot_h")
    upstream["provid"] = upstream["provid"].astype(str).str.strip()

    # --> If not processing all asteroids, filter to the target.
    if target.lower() != "all":
        upstream = upstream[upstream["provid"] == target].reset_index(drop=True)
        if upstream.empty:
            raise SystemExit(f"Provid not found in {SOLUTIONS_CSV}: {target}")

    groups = list(upstream.groupby("provid", sort=False))
    print(f"{len(groups)} asteroids ({len(upstream)} solutions) to fit")
    print(f"Processes: {nproc}")
    # --> Load the MOI photometry once for the whole run.
    df = mv.load_moi_photometry()
    t0 = time.perf_counter()
    succeeded = []
    failed = []
    skipped = []

    # --> Several processes: workers compute, the parent writes the CSV.
    if nproc > 1 and target.lower() == "all":
        done = mv.provids_in_outputs(RESULTS_CSV)
        todo = []
        for provid, _sols in groups:
            if provid in done and not force:
                if quiet:
                    log.write(f"{provid}: already in shapefits.csv, skip\n")
                else:
                    print(f"{provid}: already in shapefits.csv, skip")
                skipped.append(provid)
            else:
                if force and provid in done:
                    remove_shapefits_figures(provid)
                todo.append(provid)
        if quiet and skipped:
            log.flush()
        n_done = len(skipped)
        with ProcessPoolExecutor(
            max_workers=nproc,
            initializer=start_shapefits_worker,
            initargs=(quiet,),
        ) as pool:
            futures = [pool.submit(run_shapefits_worker, provid) for provid in todo]
            for future in as_completed(futures):
                provid, rows, text = future.result()
                n_done += 1
                if quiet:
                    print("=" * 20 + "\n" + provid + "\n" + "=" * 20)
                    log.write(text)
                    log.flush()
                else:
                    print(text, end="")
                if rows and force:
                    replace_shapefits_rows(provid, rows)
                elif rows:
                    pd.DataFrame(rows, columns=RESULTS_COLUMNS).to_csv(
                        RESULTS_CSV, mode="a", header=False, index=False
                    )
                if shapefits_succeeded(rows):
                    succeeded.append(provid)
                else:
                    failed.append(provid)
                elapsed = time.perf_counter() - t0
                print(
                    f"  elapsed: {elapsed / 60.0:.1f} m ({n_done}/{len(groups)}), "
                    f"ok={len(succeeded)}, fail={len(failed)}"
                )
        print()
        print(f"Succeeded: {len(succeeded)}")
        print(f"Skipped: {len(skipped)}")
        print(f"Failed: {len(failed)}")
        if failed:
            print(failed[:20])
        print(f"Done in {(time.perf_counter() - t0) / 60.0:.1f} m -> {OUT_DIR}")
        return

    for i, (provid, sols) in enumerate(groups, start=1):
        if quiet:
            print("=" * 20 + "\n" + provid + "\n" + "=" * 20)
            sys.stdout = log
        already = mv.already_in_outputs(provid, RESULTS_CSV)
        if already and not force:
            print(f"{provid}: already in shapefits.csv, skip")
            skipped.append(provid)
            if quiet:
                sys.stdout = screen_and_log
                elapsed = time.perf_counter() - t0
                print(
                    f"  elapsed: {elapsed / 60.0:.1f} m ({i}/{len(groups)}), "
                    f"ok={len(succeeded)}, fail={len(failed)}"
                )
            continue
        if force and already:
            print(f"{provid}: force, repeating the fit")
            remove_shapefits_figures(provid)
        rows = mvroc_shapefits_asteroid(df, provid, sols, write_csv=not force)
        if force and rows:
            replace_shapefits_rows(provid, rows)
        if shapefits_succeeded(rows):
            succeeded.append(provid)
        else:
            failed.append(provid)
        if quiet:
            sys.stdout = screen_and_log
        elapsed = time.perf_counter() - t0
        print(
            f"  elapsed: {elapsed / 60.0:.1f} m ({i}/{len(groups)}), "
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
    mvroc_shapefits()
