#!/usr/bin/env python3
"""Mean-motion resonance state of the MOI or the MIC asteroids.

Stage: dynamics
Upstream: mois (outputs/mois/mois.parquet), mics (outputs/mics/mics.csv),
orbits (outputs/orbits/orbits.csv)
Downstream: mvroc (flag_resonant is not joined into mvroc.csv yet)

Usage (always from the pipeline/ directory):

    python dynamics.py mois
    python dynamics.py mics
    python dynamics.py mois force
    python dynamics.py mics force
    python dynamics.py "1981 US22"
    python dynamics.py 1981_US22
    python dynamics.py all
    python dynamics.py "1981 US22" force
    python dynamics.py all force

`mois` reads every MOI. `mics` and `all` read every MIC.

An asteroid is integrated when its semimajor axis falls inside one of the
windows of RESONANCES. The asteroids (test particles) start from the MPC
elements of orbits.csv. The Sun and the planets of that window start from JPL
Horizons states at the epoch of those elements. REBOUND IAS15 integrates the
system, and the critical argument

    sigma = D*lambda - N*lambda_pla + (N - D)*varpi

librates when it never visits some arc wider than GAP_MIN_DEG, and
circulates otherwise. A circulation slower than the integration time is
therefore also reported as librating.

Writes outputs/dynamics/dynamics_mois.csv or
outputs/dynamics/dynamics_mics.csv (one row per asteroid, with
flag_resonant), the matching libration_states_<sample>/<resonance>.csv, one
sigma figure per integrated asteroid and outputs/dynamics/dynamics.log.
Needs a network connection to JPL Horizons for the planets.
"""

import os
import sys
import time

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import rebound

import mvroc_common as mv

# ---------------------------------------------------------------------------
# Dynamics parameters
# ---------------------------------------------------------------------------
OUT_DIR = "outputs/dynamics"
RESULTS_CSV = f"{OUT_DIR}/dynamics_mics.csv"
LOG_FILE = f"{OUT_DIR}/dynamics.log"
STATES_DIR = f"{OUT_DIR}/libration_states_mics"
FIG_DIR = f"{OUT_DIR}/dynamics_figures"
MICS_CSV = mv.MICS_CSV  # MIC objects
MOIS_PARQUET = mv.MOIS_PARQUET  # MOI objects
ORBITS_CSV = mv.ORBITS_CSV  # their elements (au, deg, TDB epoch)
ORBIT_COLUMNS = ["epoch_tdb", "a", "e", "incl", "node", "peri", "M"]

RESULTS_COLUMNS = [
    "provid",
    "a",
    "resonance",
    "state",
    "max_gap_deg",
    "flag_resonant",
    "t_max_yr",
    "epoch_tdb",
]

INTEGRATOR = "ias15"
N_OUT = 2000  # sampled times of every integration
GAP_MIN_DEG = 10.0  # larger empty arc in sigma => librating
ELEMENTS = ("a", "e", "inc", "Omega", "omega", "M")
FIG_SIZE = (10, 4)

ALL8 = ["Mercury", "Venus", "Earth", "Mars", "Jupiter", "Saturn", "Uranus", "Neptune"]
GIANTS = ["Jupiter", "Saturn", "Uranus", "Neptune"]
BELT = ["Venus", "Earth", "Mars"] + GIANTS

# N:D = n_asteroid : n_planet. a_min and a_max in au, t_max in years.
# An entry may add sigma=f, with f(ast, pla) in radians, to replace the default
# critical argument.
RESONANCES = {
    "venus_coorbitals": dict(planet="Venus",   N=1, D=1, a_min= 0.720812, a_max= 0.725848, planets=ALL8,   t_max=  1000),
    "earth_coorbitals": dict(planet="Earth",   N=1, D=1, a_min= 0.995996, a_max= 1.004004, planets=ALL8,   t_max=  1000),
    "mars_coorbitals":  dict(planet="Mars",    N=1, D=1, a_min= 1.520884, a_max= 1.526536, planets=ALL8,   t_max=  3000),
    "jupiter_4_1":      dict(planet="Jupiter", N=4, D=1, a_min= 2.062564, a_max= 2.066981, planets=BELT,   t_max= 10000),
    "jupiter_3_1":      dict(planet="Jupiter", N=3, D=1, a_min= 2.492126, a_max= 2.510461, planets=BELT,   t_max= 10000),
    "jupiter_5_2":      dict(planet="Jupiter", N=5, D=2, a_min= 2.816981, a_max= 2.832157, planets=BELT,   t_max= 10000),
    "jupiter_7_3":      dict(planet="Jupiter", N=7, D=3, a_min= 2.953133, a_max= 2.961907, planets=BELT,   t_max= 10000),
    "jupiter_2_1":      dict(planet="Jupiter", N=2, D=1, a_min= 3.191078, a_max= 3.364165, planets=BELT,   t_max= 10000),
    "hildas_3_2":       dict(planet="Jupiter", N=3, D=2, a_min= 3.859762, a_max= 4.081349, planets=GIANTS, t_max=  5000),
    "thule_4_3":        dict(planet="Jupiter", N=4, D=3, a_min= 4.182701, a_max= 4.407097, planets=GIANTS, t_max=  5000),
    "jupiter_trojans":  dict(planet="Jupiter", N=1, D=1, a_min= 4.919372, a_max= 5.486428, planets=GIANTS, t_max=  2000),
    "neptune_trojans":  dict(planet="Neptune", N=1, D=1, a_min=29.585678, a_max=30.554122, planets=GIANTS, t_max= 50000),
    "plutinos_2_3":     dict(planet="Neptune", N=2, D=3, a_min=38.870279, a_max=39.935153, planets=GIANTS, t_max=100000),
    "neptune_3_5":      dict(planet="Neptune", N=3, D=5, a_min=41.943797, a_max=42.595989, planets=GIANTS, t_max=100000),
    "neptune_4_7":      dict(planet="Neptune", N=4, D=7, a_min=43.444049, a_max=43.890754, planets=GIANTS, t_max=100000),
    "twotinos_1_2":     dict(planet="Neptune", N=1, D=2, a_min=47.364133, a_max=48.101849, planets=GIANTS, t_max=100000),
    "neptune_2_5":      dict(planet="Neptune", N=2, D=5, a_min=55.212735, a_max=55.565724, planets=GIANTS, t_max=150000),
    "neptune_1_3":      dict(planet="Neptune", N=1, D=3, a_min=62.408983, a_max=62.686842, planets=GIANTS, t_max=150000),
}


# ---------------------------------------------------------------------------
# Small helpers
# ---------------------------------------------------------------------------
def find_resonance(a):
    """Resonance window that contains a semimajor axis.

    Parameters
    ----------
    a : float
        Semimajor axis in au.

    Returns
    -------
    str or None
        Key of RESONANCES, or None outside every window.

    Examples
    --------
    >>> find_resonance(5.2)
    'jupiter_trojans'
    >>> find_resonance(2.3) is None
    True
    """
    for key, cfg in RESONANCES.items():
        if cfg["a_min"] < a < cfg["a_max"]:
            return key
    return None


def critical_angle(ast, pla, cfg):
    """Critical argument of the resonance.

    Parameters
    ----------
    ast, pla : dict of ndarray
        Orbital elements of the asteroid and the planet, angles in radians.
    cfg : dict
        Entry of RESONANCES.

    Returns
    -------
    ndarray
        sigma in degrees, in [0, 360).

    Examples
    --------
    >>> ast = {"lam": np.array([2.0]), "varpi": np.array([0.0])}
    >>> pla = {"lam": np.array([1.0])}
    >>> critical_angle(ast, pla, RESONANCES["jupiter_trojans"]).round(3)
    array([57.296])
    """
    if "sigma" in cfg:
        sig = cfg["sigma"](ast, pla)
    else:
        N, D = cfg["N"], cfg["D"]
        sig = D * ast["lam"] - N * pla["lam"] + (N - D) * ast["varpi"]
    return np.degrees(sig) % 360


def largest_gap(sig):
    """Widest arc that an angle never visits.

    Parameters
    ----------
    sig : ndarray
        Angles in degrees, in [0, 360).

    Returns
    -------
    float
        Largest gap between consecutive angles on the circle, in degrees.

    Examples
    --------
    >>> float(largest_gap(np.array([350.0, 0.0, 10.0])))
    340.0
    """
    s = np.sort(sig)
    return np.diff(np.append(s, s[0] + 360)).max()


def make_row(provid, orbit, key, state, gap=np.nan):
    """One dynamics.csv row.

    Parameters
    ----------
    provid : str
        Asteroid name.
    orbit : Series or dict
        Elements of the asteroid; a and epoch_tdb are used.
    key : str or None
        Resonance window, None outside every window.
    state : str
        librating, circulating or no_window.
    gap : float, optional
        Widest empty arc of sigma in degrees.

    Returns
    -------
    dict
        Row with the keys of RESULTS_COLUMNS.

    Examples
    --------
    >>> orbit = {"a": 2.3, "epoch_tdb": "2026-06-09 00:00:00"}
    >>> make_row("1981 US22", orbit, None, "no_window")["flag_resonant"]
    0
    """
    return {
        "provid": provid,
        "a": orbit["a"],
        "resonance": key,
        "state": state,
        "max_gap_deg": round(float(gap), 3),
        "flag_resonant": int(state == "librating"),
        "t_max_yr": RESONANCES[key]["t_max"] if key else np.nan,
        "epoch_tdb": orbit["epoch_tdb"],
    }


def save_rows(rows, replace):
    """Write rows to the dynamics table of the current sample.

    Parameters
    ----------
    rows : list of dict
        Rows with the keys of RESULTS_COLUMNS.
    replace : bool
        Replace the previous rows of those asteroids instead of appending.

    Returns
    -------
    None
    """
    if replace and rows:
        names = [row["provid"] for row in rows]
        mv.replace_provid_rows(RESULTS_CSV, names, rows, RESULTS_COLUMNS)
        return
    pd.DataFrame(rows, columns=RESULTS_COLUMNS).to_csv(
        RESULTS_CSV, mode="a", header=False, index=False
    )


def write_libration_states(key):
    """Rewrite the libration table of one resonance from the current sample.

    Parameters
    ----------
    key : str
        Key of RESONANCES.

    Returns
    -------
    None
    """
    table = pd.read_csv(RESULTS_CSV)
    table = table.loc[table["resonance"] == key, ["provid", "state"]]
    table.to_csv(f"{STATES_DIR}/{key}.csv", index=False)


# ---------------------------------------------------------------------------
# Plot
# ---------------------------------------------------------------------------
def mvroc_dynamics_plot(times, sig, provid, key, state):
    """Save the time series of the critical argument.

    Parameters
    ----------
    times : ndarray
        Times in years from the epoch of the elements.
    sig : ndarray
        Critical argument in degrees.
    provid : str
        Asteroid name.
    key : str
        Resonance key.
    state : str
        librating or circulating.

    Returns
    -------
    str
        Path written.
    """
    fig, ax = plt.subplots(figsize=FIG_SIZE)
    ax.plot(times, sig, ".", ms=2)
    ax.set_ylim(0, 360)
    ax.set_yticks(range(0, 361, 60))
    ax.set_xlabel("time [yr]")
    ax.set_ylabel(r"$\sigma$ [deg]")
    ax.set_title(f"{provid} - {key}: {state}")
    fig.tight_layout()
    return mv.save_figure(fig, f"{FIG_DIR}/{mv.slug(provid)}_dynamics.webp")


# ---------------------------------------------------------------------------
# Science: one resonance
# ---------------------------------------------------------------------------
def build_simulation(planets, asteroids):
    """Sun, planets and asteroids (test particles) at one epoch.

    Parameters
    ----------
    planets : list of str
        Planet names known to Horizons.
    asteroids : DataFrame
        ORBIT_COLUMNS of orbits.csv indexed by provid, all with the same
        epoch_tdb.

    Returns
    -------
    rebound.Simulation
        Simulation in au, solar masses and years. The asteroids are the last
        particles, in the order of the table.
    """
    sim = rebound.Simulation()
    sim.integrator = INTEGRATOR
    sim.units = ("AU", "Msun", "yr")
    epoch = asteroids["epoch_tdb"].iloc[0]
    for body in ["Sun"] + planets:
        sim.add(body, date=epoch)
    sim.N_active = sim.N  # everything added after this is massless

    for ast in asteroids.itertuples():
        # MPC elements are heliocentric, J2000 ecliptic, angles in degrees.
        sim.add(
            primary=sim.particles[0],
            a=ast.a,
            e=ast.e,
            inc=np.radians(ast.incl),
            Omega=np.radians(ast.node),
            omega=np.radians(ast.peri),
            M=np.radians(ast.M),
        )
    sim.move_to_com()
    return sim


def integrate(sim, t_max, n_out):
    """Heliocentric orbital elements of every particle along the integration.

    Parameters
    ----------
    sim : rebound.Simulation
        Simulation with the Sun as particle 0.
    t_max : float
        Integration time in years.
    n_out : int
        Number of sampled times.

    Returns
    -------
    times : ndarray
        Sampled times in years.
    data : dict of ndarray
        Elements, varpi and lam, each of shape (n_out, sim.N).
    """
    times = np.linspace(0, t_max, n_out)
    data = {k: np.full((n_out, sim.N), np.nan) for k in ELEMENTS}

    for i, t in enumerate(times):
        sim.integrate(t)
        sun = sim.particles[0]
        for j in range(1, sim.N):
            orbit = sim.particles[j].orbit(primary=sun)
            for k in ELEMENTS:
                data[k][i, j] = getattr(orbit, k)
        if i % max(1, n_out // 10) == 0:
            print(f"  t = {t:.0f} / {t_max} yr")

    data["varpi"] = data["Omega"] + data["omega"]
    data["lam"] = data["varpi"] + data["M"]
    return times, data


def mvroc_dynamics_resonance(key, asteroids, qplot=True):
    """Integrate the asteroids of one resonance and classify each one.

    Parameters
    ----------
    key : str
        Key of RESONANCES.
    asteroids : DataFrame
        ORBIT_COLUMNS of orbits.csv indexed by provid, all with the same
        epoch_tdb.
    qplot : bool, optional
        Save the sigma figure of each asteroid.

    Returns
    -------
    list of dict
        Rows of the dynamics table of the current sample.
    """
    cfg = RESONANCES[key]
    sim = build_simulation(cfg["planets"], asteroids)
    times, data = integrate(sim, cfg["t_max"], N_OUT)

    i_pla = 1 + cfg["planets"].index(cfg["planet"])
    pla = {k: v[:, i_pla] for k, v in data.items()}
    first = 1 + len(cfg["planets"])

    rows = []
    for j, (provid, orbit) in enumerate(asteroids.iterrows(), start=first):
        ast = {k: v[:, j] for k, v in data.items()}
        sig = critical_angle(ast, pla, cfg)
        gap = largest_gap(sig)
        state = "librating" if gap > GAP_MIN_DEG else "circulating"
        rows.append(make_row(provid, orbit, key, state, gap))
        print(f"  {provid}: {state} (largest gap {gap:.1f} deg)")
        if qplot:
            mvroc_dynamics_plot(times, sig, provid, key, state)
    return rows


# ---------------------------------------------------------------------------
# Dynamics driver
# ---------------------------------------------------------------------------
def read_dynamics_cli(args):
    """Sample, optional provid and force flag from the command line.

    Parameters
    ----------
    args : list of str
        Arguments after the script name.

    Returns
    -------
    tuple or None
        (sample, provid, force). sample is mois or mics. provid is None
        for a full sample. all selects the MIC sample. None when the
        arguments are not one target with an optional force flag.

    Examples
    --------
    >>> read_dynamics_cli(["mois"])
    ('mois', None, False)
    >>> read_dynamics_cli(["mics", "force"])
    ('mics', None, True)
    >>> read_dynamics_cli(["all"])
    ('mics', None, False)
    """
    force = False
    rest = []
    for arg in args:
        if arg.lower() == "force":
            force = True
        else:
            rest.append(arg)
    if len(rest) != 1:
        return None
    target = rest[0]
    low = target.lower()
    if low in ("mois", "mics"):
        return low, None, force
    if low == "all":
        return "mics", None, force
    return "mics", target.replace("_", " "), force


def mvroc_dynamics():
    """Classify the resonance state of catalogue asteroids.

    Must be launched from the pipeline/ directory.

    Stage: dynamics
    Upstream: mvroc
    Downstream: mvroc

    Command-line
    ------------
    Exactly one positional argument:

    * mois - every asteroid of mois.parquet, written to dynamics_mois.csv
    * mics - every asteroid of mics.csv, written to dynamics_mics.csv
    * all - same sample and table as mics
    * provid - one MIC name, e.g. "1981 US22" or 1981_US22

    Optional flag: force. Without it, asteroids already in the sample table
    are skipped; mois force or mics force starts that table again.

    Inputs
    ------
    outputs/mois/mois.parquet
        MOI objects (column provid), for the mois sample.
    outputs/mics/mics.csv
        MIC objects (column provid), for the mics sample.
    outputs/orbits/orbits.csv
        Elements of each object, joined by provid_vro.

    Outputs
    -------
    outputs/dynamics/dynamics_mois.csv
        One row per MOI. flag_resonant is 1 when sigma librates.
    outputs/dynamics/dynamics_mics.csv
        One row per MIC.
    outputs/dynamics/libration_states_mois/<resonance>.csv
    outputs/dynamics/libration_states_mics/<resonance>.csv
        provid and state of the asteroids of each window.
    outputs/dynamics/dynamics_figures/<provid>_dynamics.webp
        sigma against time of each integrated asteroid.
    outputs/dynamics/dynamics.log
        Full run text (append mode).

    Returns
    -------
    None
    """
    parsed = read_dynamics_cli([arg.strip() for arg in sys.argv[1:]])
    if parsed is None:
        print(
            "Usage: python dynamics.py mois | python dynamics.py mics | "
            'python dynamics.py "<provid>"'
        )
        raise SystemExit(2)
    sample, provid, force = parsed
    whole = provid is None

    global RESULTS_CSV, STATES_DIR
    RESULTS_CSV = f"{OUT_DIR}/dynamics_{sample}.csv"
    STATES_DIR = f"{OUT_DIR}/libration_states_{sample}"

    os.makedirs(STATES_DIR, exist_ok=True)
    os.makedirs(FIG_DIR, exist_ok=True)
    log = open(LOG_FILE, "a", encoding="utf-8")
    sys.stdout = mv.LogOutput(sys.__stdout__, log)

    upstream = MOIS_PARQUET if sample == "mois" else MICS_CSV
    if not os.path.isfile(upstream):
        stage = "mois" if sample == "mois" else "mics"
        raise SystemExit(
            f"Missing upstream {stage} table: {upstream}\n"
            f"Run the {stage} stage first."
        )
    if not os.path.isfile(ORBITS_CSV):
        raise SystemExit(
            f"Missing upstream orbits CSV: {ORBITS_CSV}\n"
            "Run the orbits stage first (python orbits.py all)."
        )

    rebuild = force and whole
    replace = force and not rebuild
    if rebuild:
        pd.DataFrame(columns=RESULTS_COLUMNS).to_csv(RESULTS_CSV, index=False)
    mv.prepare_results_csv(RESULTS_CSV, RESULTS_COLUMNS)
    print(f"Output: {RESULTS_CSV}")
    print(f"Log: {LOG_FILE}")
    print(f"Upstream: {upstream}, {ORBITS_CSV}")

    if sample == "mois":
        provids = pd.read_parquet(MOIS_PARQUET, columns=["provid"])["provid"]
    else:
        provids = pd.read_csv(MICS_CSV, usecols=["provid"])["provid"]
    provids = provids.astype(str).drop_duplicates().tolist()
    if not whole:
        if provid not in provids:
            raise SystemExit(f"Provid not found in {upstream}: {provid}")
        provids = [provid]

    done = mv.provids_in_outputs(RESULTS_CSV)
    pending = [p for p in provids if force or p not in done]

    orbits = pd.read_csv(ORBITS_CSV, usecols=["provid_vro"] + ORBIT_COLUMNS)
    orbits = orbits.set_index("provid_vro").reindex(pending)
    complete = orbits[ORBIT_COLUMNS].notna().all(axis=1)
    failed = orbits.index[~complete].tolist()
    orbits = orbits[complete]
    keys = orbits["a"].map(find_resonance)
    outside = orbits[keys.isna()]
    print(f"{len(provids)} asteroids, "
          f"{len(provids) - len(pending)} already in {os.path.basename(RESULTS_CSV)}")
    print(f"{len(orbits) - len(outside)} to integrate, "
          f"{len(outside)} outside every resonance window")

    t0 = time.perf_counter()
    rows = [make_row(p, orbit, None, "no_window") for p, orbit in outside.iterrows()]
    save_rows(rows, replace)
    if not whole:
        for row in rows:
            print(f"{row['provid']}: a = {row['a']:.4f} au, no resonance window")

    for key in RESONANCES:
        asteroids = orbits[keys == key]
        if len(asteroids):
            print("=" * 20 + f"\n{key}: {len(asteroids)} asteroids\n" + "=" * 20)
            # One simulation per epoch: its particles start at the same date.
            for _, batch in asteroids.groupby("epoch_tdb"):
                # Saved right away, so a later failure keeps finished work.
                save_rows(mvroc_dynamics_resonance(key, batch), replace)
            print(f"  elapsed: {(time.perf_counter() - t0) / 60.0:.1f} m")
        if whole or len(asteroids):
            write_libration_states(key)

    results = pd.read_csv(RESULTS_CSV)
    print()
    print(f"Failed (no orbital elements): {len(failed)}")
    if failed:
        print(failed[:20])
    print(f"In {os.path.basename(RESULTS_CSV)}: {len(results)} asteroids, "
          f"{int(results['flag_resonant'].sum())} in resonance")
    print(f"Done in {(time.perf_counter() - t0) / 60.0:.1f} m -> {OUT_DIR}")
    sys.stdout = sys.__stdout__
    log.close()


if __name__ == "__main__":
    mvroc_dynamics()
