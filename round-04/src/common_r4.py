"""
Round 04 Core Dynamical Engine, Exact R3 Recovery, Mean-Element Initialization,
High-Order Averaged ODE, Unified Classifier, and Statistical Helpers.

Preregistration protocol: v1.0-r4-prereg
Preregistration commit:   bd8ad209ef14277ed4a39bf627ba580ac0647a1f
"""

from __future__ import annotations

import math
import os
import sys
import time
from typing import Dict, List, Optional, Tuple

import numpy as np
import rebound
from scipy.integrate import solve_ivp
from scipy.stats import binomtest

# Reuse read-only Round 03 analytical scale helpers without modifying round-03/
REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
R3_SRC = os.path.join(REPO_ROOT, "round-03", "src")
if R3_SRC not in sys.path:
    sys.path.insert(0, R3_SRC)

from evection_r3 import (  # noqa: E402
    G_ASTRO,
    SEED_R3,
    damping_rate_at,
    evection_reference_scales,
    integrate_evection_ensemble,
    integrate_evection_single,
    setup_sweep_window,
    solve_damped_equilibrium,
    tau_ab_from_adiabatic_A,
    tau_e_from_damping_D,
    wilson_ci,
)
from model_r3 import (  # noqa: E402
    M_EARTH,
    M_JUP,
    _apply_binary_homothety,
    _apply_planet_ecc_damping,
    _bary_state,
    _osculating_elements_rel,
    _rebind_whfast,
    run_four_system,
)

PREREG_VERSION = "v1.0-r4-prereg"
PREREG_COMMIT = "bd8ad209ef14277ed4a39bf627ba580ac0647a1f"

# Preregistered deterministic seeds
SEED_R4_FRESH = 2026122404
SEED_R4_FAST = 2026122414
SEED_R4_IND = 2026122424
SEED_R4_DAMP = 2026122434
SEED_R4_A2 = 2026122444

R4_DIR = os.path.join(REPO_ROOT, "round-04")
R4_DATA_DIR = os.path.join(R4_DIR, "data")
R4_TS_DIR = os.path.join(R4_DATA_DIR, "timeseries")
R4_FIG_DIR = os.path.join(R4_DIR, "figures")
os.makedirs(R4_TS_DIR, exist_ok=True)
os.makedirs(R4_FIG_DIR, exist_ok=True)

# Exact Round 03 B3 benchmark sequence (for bit-for-bit RNG replay)
R3_BENCHMARKS = [
    ("B3_star_A3_e050", "star_0.50", 0.50, 15.0, 3.0, 0.50, "none", 0.0, 0.0, 16),
    ("B3_star_A10_e050", "star_0.50", 0.50, 15.0, 10.0, 0.50, "none", 0.0, 0.0, 16),
    ("B3_star_A10_e110_none", "star_0.50", 0.50, 15.0, 10.0, 1.10, "none", 0.0, 0.0, 16),
    ("B3_star_A10_e110_preD015", "star_0.50", 0.50, 15.0, 10.0, 1.10, "pre_only", 0.15, 0.0, 16),
    ("B3_star_A10_e110_contD065", "star_0.50", 0.50, 15.0, 10.0, 1.10, "continuous", 0.65, 0.0, 16),
    ("B3_heavy_A6_e050", "heavy_0.03", 0.03, 3.5, 6.0, 0.50, "none", 0.0, 0.0, 16),
    ("B3_bd_holdout_A8_e050", "bd_0.05_holdout", 0.05, 6.0, 8.0, 0.50, "none", 0.0, 0.0, 16),
    ("B3_star_A10_e050_eout02", "star_0.50", 0.50, 15.0, 10.0, 0.50, "none", 0.0, 0.2, 12),
    ("B3_star_A10_e050_eout04", "star_0.50", 0.50, 15.0, 10.0, 0.50, "none", 0.0, 0.4, 12),
]


def exact_mcnemar_pvalue(n10: int, n01: int) -> float:
    """Exact two-sided binomial McNemar test on discordant pairs (n10, n01)."""
    n_disc = int(n10 + n01)
    if n_disc == 0:
        return 1.0
    return float(binomtest(int(n10), n_disc, 0.5, alternative="two-sided").pvalue)


def compute_r3_hex_shift(m_out: float, a_out: float, a_b_res: float = 0.10) -> Tuple[float, float]:
    """Reproduce Round 03's exact perturber-off FFT hexadecapole shift factor ab_shift."""
    sc = evection_reference_scales(m_out, a_out, a_b_res=a_b_res)
    e_cal = 0.05
    bf = run_four_system(
        "B", a_b=a_b_res, a_p=sc["a_p_res"], e_p0=e_cal, m_p=0.0,
        has_outer=False, t_end=300.0, n_out=1500, whfast_dt=5e-4, return_timeseries=True,
    )
    ts = bf["timeseries"]
    z = ts["e_p"] * np.exp(1j * ts["varpi_p"])
    dt_s = float(np.median(np.diff(ts["t_yr"])))
    n_fft = 32768
    freqs = np.fft.fftfreq(n_fft, d=dt_s) * 2.0 * math.pi
    spec = np.abs(np.fft.fft((z - np.mean(z)) * np.hanning(len(z)), n=n_fft))
    mask = (freqs > 0.5 * sc["w_bin_res"]) & (freqs < 2.0 * sc["w_bin_res"])
    w_sec = float(freqs[mask][int(np.argmax(spec[mask]))]) * ((1.0 - e_cal * e_cal) ** 2)
    ratio = w_sec / sc["w_bin_res"]
    ab_shift = 1.0 / math.sqrt(max(ratio, 0.5))
    return ab_shift, ratio


def recover_r3_initial_angles(target_cases: Tuple[str, ...] = ("B3_heavy_A6_e050", "B3_star_A10_e050")) -> List[Dict[str, object]]:
    """Deterministically replay SEED_R3 + 20000 to recover all four initial angles per phase."""
    rng = np.random.default_rng(SEED_R3 + 20000)
    rows: List[Dict[str, object]] = []
    for cid, sname, m_out, a_out, A_val, e0n, mode, D_val, e_out0, nph in R3_BENCHMARKS:
        sc = evection_reference_scales(m_out, a_out, a_b_res=0.10)
        win = setup_sweep_window(sc, A_val, eta_start=3.0, eta_end_target=-10.0, min_post_lib_cycles=12.0)
        for p_idx in range(nph):
            th0 = float(rng.uniform(0.0, 360.0))
            lo0 = float(rng.uniform(0.0, 360.0))
            lb0 = float(rng.uniform(0.0, 360.0))
            mp0 = float(rng.uniform(0.0, 360.0))
            if cid in target_cases:
                rows.append({
                    "case_id": cid,
                    "system": sname,
                    "m_out": m_out,
                    "a_out": a_out,
                    "A": A_val,
                    "e0_norm": e0n,
                    "e0": e0n * sc["e_scale"],
                    "a_p_res": sc["a_p_res"],
                    "a_b0_unshifted": win["a_b0"],
                    "tau_ab": win["tau_ab"],
                    "t_in": win["t_in"],
                    "t_res": win["t_res"],
                    "t_end": win["t_end"],
                    "phase_idx": p_idx,
                    "theta0_deg": th0,
                    "lambda_out0_deg": lo0,
                    "lambda_b0_deg": lb0,
                    "M_p0_deg": mp0,
                    "varpi_p0_deg": (lo0 + 0.5 * th0) % 360.0,
                    "whfast_dt_r3": 5e-4 if sc["a_p_res"] < 0.32 else 8e-4,
                    "kick_dt_yr_r3": max(10.0, win["t_end"] / 1200.0),
                })
    return rows


def build_4body_sim_osculating(
    a_b0: float,
    a_p0: float,
    a_out0: float,
    m_out: float,
    e_p0: float,
    theta0_deg: float,
    lambda_out0_deg: float,
    lambda_b0_deg: float,
    M_p0_deg: float,
    e_out0: float = 0.0,
    varpi_out0_deg: float = 0.0,
    m1: float = 0.5,
    m2: float = 0.5,
    m_p: float = 0.0,
) -> rebound.Simulation:
    """Build exact Round 03 osculating-Keplerian 4-body REBOUND simulation."""
    sim = rebound.Simulation()
    sim.G = G_ASTRO
    sim.add(m=m1)
    sim.add(m=m2, a=a_b0, e=0.0, inc=0.0, Omega=0.0, omega=0.0, f=math.radians(lambda_b0_deg))
    sim.move_to_com()
    varpi_p0 = math.radians(lambda_out0_deg + 0.5 * theta0_deg)
    sim.add(
        m=m_p, primary=sim.com(), a=a_p0, e=e_p0, inc=0.0,
        Omega=0.0, omega=varpi_p0, M=math.radians(M_p0_deg),
    )
    varpi_out0 = math.radians(varpi_out0_deg)
    M_out0 = (math.radians(lambda_out0_deg) - varpi_out0) % (2.0 * math.pi)
    sim.add(
        m=m_out, primary=sim.com(), a=a_out0, e=e_out0, inc=0.0,
        Omega=0.0, omega=varpi_out0, M=M_out0,
    )
    sim.move_to_com()
    return sim


def extract_cartesian_dict(sim: rebound.Simulation) -> Dict[str, float]:
    """Export barycentric Cartesian coordinates of all 4 bodies for exact reproducibility."""
    out: Dict[str, float] = {}
    labels = ["s1", "s2", "p", "out"]
    for idx, lab in enumerate(labels):
        p = sim.particles[idx]
        out[f"{lab}_x"] = float(p.x)
        out[f"{lab}_y"] = float(p.y)
        out[f"{lab}_vx"] = float(p.vx)
        out[f"{lab}_vy"] = float(p.vy)
    return out


# =============================================================================
# Lee & Peale (2006) / Bromley & Kenyon (2020) Short-Period-Averaged Mean-Element
# Initialization around an Equal-Mass Circular Binary
# =============================================================================

def _measure_short_period_mean_state(
    a_b: float,
    r0: np.ndarray,
    v0: np.ndarray,
    lambda_b0_deg: float,
    n_bin_orbits: int = 50,
    m1: float = 0.5,
    m2: float = 0.5,
    whfast_dt: float = 5e-4,
) -> Dict[str, float]:
    """
    Integrate a massless test particle around the static circular binary (perturber OFF)
    for n_bin_orbits binary periods and compute:
      - guiding-center mean radius R_g = <r>
      - mean radial osculating semimajor axis <a_osc>
      - free-eccentricity complex vector <e_osc * exp(i * (varpi_osc - w_sec_est * t))>
        AND epicyclic free-eccentricity vector from <r * cos/sin> decomposition!
    Wait: around an equal-mass circular binary, the exact secular eccentricity vector
    rotates uniformly at rate w_sec while the forced synodic perturbations oscillate at
    frequencies 2*(n_b - n_p), 4*(n_b - n_p), ... AND at n_p (from the static quadrupole
    shift of circular velocity).
    Specifically, in the planar polar frame (r, phi) of the binary barycenter, the
    instantaneous osculating Runge-Lenz vector e_vec(t) = (v x h)/mu - r_hat has:
      1. A secularly precessing FREE component: e_free * exp(i*(varpi_free0 + w_sec * t))
      2. A static-potential quadrupole component proportional to (a_b/r)^2 * exp(i*phi(t))
         which averages to ZERO over an integer number of planet orbits!
      3. Synodic oscillating components at 2*lam_b - lam_p, 2*lam_b - 3*lam_p, etc.,
         which also average to ZERO over an integer number of planet & synodic periods!
    Therefore, averaging z(t) = e_osc(t) * exp(i * (varpi_osc(t) - w_sec * t)) with a
    smooth Hann window over a whole number of planet orbits (matching ~50 binary orbits)
    recovers the EXACT free eccentricity vector z_free(0) = e_free * exp(i * varpi_free0),
    and <r(t)> recovers the exact guiding center R_g!
    """
    m_b = m1 + m2
    T_b = math.sqrt(a_b**3 / m_b)
    r_est = float(np.linalg.norm(r0))
    T_p_est = math.sqrt(r_est**3 / m_b)
    # Choose an integration span close to n_bin_orbits * T_b that is an integer multiple of T_p_est
    n_p_orbits = max(8, int(round((n_bin_orbits * T_b) / T_p_est)))
    t_span = n_p_orbits * T_p_est
    n_samp = max(400, n_p_orbits * 32)

    sim = rebound.Simulation()
    sim.G = G_ASTRO
    sim.add(m=m1)
    sim.add(m=m2, a=a_b, e=0.0, inc=0.0, Omega=0.0, omega=0.0, f=math.radians(lambda_b0_deg))
    sim.move_to_com()
    sim.add(m=0.0, x=float(r0[0]), y=float(r0[1]), z=0.0, vx=float(v0[0]), vy=float(v0[1]), vz=0.0)
    _rebind_whfast(sim, whfast_dt)

    # First-order analytical secular precession rate (including hexadecapole) for de-rotation
    n_p = math.sqrt(G_ASTRO * m_b / (r_est**3))
    eta_b = (m1 * m2) / (m_b * m_b)
    w_sec_est = 0.75 * n_p * eta_b * (a_b / r_est) ** 2 * (1.0 + 0.46875 * (a_b / r_est) ** 2)

    t_grid = np.linspace(0.0, t_span, n_samp + 1)
    r_arr = np.empty(n_samp + 1)
    a_arr = np.empty(n_samp + 1)
    ex_arr = np.empty(n_samp + 1)
    ey_arr = np.empty(n_samp + 1)
    phi_arr = np.empty(n_samp + 1)

    for k, tk in enumerate(t_grid):
        if k > 0:
            sim.integrate(float(tk), exact_finish_time=0)
        p0, p1, pp = sim.particles[0], sim.particles[1], sim.particles[2]
        rcm = np.array([(m1 * p0.x + m2 * p1.x) / m_b, (m1 * p0.y + m2 * p1.y) / m_b, 0.0])
        vcm = np.array([(m1 * p0.vx + m2 * p1.vx) / m_b, (m1 * p0.vy + m2 * p1.vy) / m_b, 0.0])
        rr = np.array([pp.x, pp.y, 0.0]) - rcm
        vv = np.array([pp.vx, pp.vy, 0.0]) - vcm
        orb = _osculating_elements_rel(rr, vv, G_ASTRO * m_b)
        r_arr[k] = float(orb["r"])
        a_arr[k] = float(orb["a"])
        # De-rotate secular precession back to t=0
        ang = float(orb["varpi"]) - w_sec_est * sim.t
        ex_arr[k] = float(orb["e"]) * math.cos(ang)
        ey_arr[k] = float(orb["e"]) * math.sin(ang)
        phi_arr[k] = math.atan2(rr[1], rr[0])

    # Hann window strongly suppresses residual non-integer synodic edge leakage
    w = np.hanning(len(t_grid))
    w /= np.sum(w)
    R_g = float(np.sum(w * r_arr))
    a_mean = float(np.sum(w * a_arr))
    ex_free = float(np.sum(w * ex_arr))
    ey_free = float(np.sum(w * ey_arr))
    e_free = math.hypot(ex_free, ey_free)
    varpi_free = math.atan2(ey_free, ex_free) % (2.0 * math.pi)
    # Also compute mean angular velocity <dphi/dt> via unwrapped phi
    phi_unw = np.unwrap(phi_arr)
    # Linear fit slope for mean motion n_mean
    t_c = t_grid - np.mean(t_grid)
    n_mean = float(np.dot(t_c, phi_unw - np.mean(phi_unw)) / np.dot(t_c, t_c))
    # Mean guiding radius from Kepler-equivalent period: R_n = (G*m_b / n_mean^2)^(1/3)
    R_n = (G_ASTRO * m_b / (n_mean * n_mean)) ** (1.0 / 3.0)
    # Also note for eccentric orbit <r>_t = a * (1 + e^2 / 2), so a_g = R_g / (1 + 0.5*e_free^2)
    a_g = R_g / (1.0 + 0.5 * e_free * e_free)
    return {
        "R_g": R_g,
        "a_g": a_g,
        "R_n": R_n,
        "a_mean": a_mean,
        "n_mean": n_mean,
        "ex_free": ex_free,
        "ey_free": ey_free,
        "e_free": e_free,
        "varpi_free": varpi_free,
    }


def solve_mean_matched_planet_state(
    a_b0: float,
    target_a_g: float,
    target_e_free: float,
    target_varpi_rad: float,
    lambda_b0_deg: float,
    M_p0_deg: float,
    m1: float = 0.5,
    m2: float = 0.5,
    n_bin_orbits: int = 50,
    whfast_dt: float = 5e-4,
    max_iter: int = 8,
) -> Tuple[np.ndarray, np.ndarray, Dict[str, float]]:
    """
    Lee & Peale (2006) / Bromley & Kenyon (2020) short-period-averaged mean-element
    initializer: iteratively solves for initial Cartesian (r0, v0) at fixed initial
    orbital azimuth phi0 = varpi_target + M_p0 (matching fast phase) such that the
    50-binary-orbit short-period-averaged guiding-center semimajor axis a_g equals
    target_a_g AND the free eccentricity vector (ex_free, ey_free) equals
    target_e_free * (cos target_varpi, sin target_varpi) to < 1e-4.

    Control variables: 3 scalars u = (r0_mag, v_r0, v_phi0) at azimuth phi0.
    Residual: F(u) = [a_g - target_a_g, ex_free - ex_t, ey_free - ey_t].
    Solved via damped 3x3 finite-difference Newton-Raphson (typically converges in 3-4 iters).
    """
    m_b = m1 + m2
    mu = G_ASTRO * m_b
    ex_t = target_e_free * math.cos(target_varpi_rad)
    ey_t = target_e_free * math.sin(target_varpi_rad)

    # Initial guess: analytical Lee-Peale / Bromley-Kenyon quadrupole-corrected orbit
    phi0 = (target_varpi_rad + math.radians(M_p0_deg)) % (2.0 * math.pi)
    c_phi, s_phi = math.cos(phi0), math.sin(phi0)
    r_hat = np.array([c_phi, s_phi, 0.0])
    t_hat = np.array([-s_phi, c_phi, 0.0])

    # Keplerian guess with quadrupole circular velocity boost sqrt(1 + 0.75*(a_b/a)^2)
    f0 = math.radians(M_p0_deg) + 2.0 * target_e_free * math.sin(math.radians(M_p0_deg))
    r_guess = target_a_g * (1.0 - target_e_free * target_e_free) / (1.0 + target_e_free * math.cos(f0))
    v_circ = math.sqrt(mu / target_a_g) * math.sqrt(1.0 + 0.75 * ((a_b0 / target_a_g) ** 2))
    vr_guess = v_circ * target_e_free * math.sin(f0)
    vphi_guess = v_circ * (1.0 + target_e_free * math.cos(f0))

    u = np.array([r_guess, vr_guess, vphi_guess], dtype=float)

    def eval_u(u_vec: np.ndarray) -> Tuple[np.ndarray, Dict[str, float]]:
        r0 = u_vec[0] * r_hat
        v0 = u_vec[1] * r_hat + u_vec[2] * t_hat
        st = _measure_short_period_mean_state(
            a_b0, r0, v0, lambda_b0_deg, n_bin_orbits=n_bin_orbits, m1=m1, m2=m2, whfast_dt=whfast_dt
        )
        res = np.array([st["a_g"] - target_a_g, st["ex_free"] - ex_t, st["ey_free"] - ey_t])
        return res, st

    res, st = eval_u(u)
    eps_u = np.array([1e-4 * target_a_g, 1e-4 * v_circ, 1e-4 * v_circ])

    for _ in range(max_iter):
        err = max(abs(res[0]) / target_a_g, math.hypot(res[1], res[2]))
        if err < 5e-5:
            break
        J = np.zeros((3, 3), dtype=float)
        for j in range(3):
            du = np.zeros(3)
            du[j] = eps_u[j]
            r_p, _ = eval_u(u + du)
            J[:, j] = (r_p - res) / eps_u[j]
        try:
            step = -np.linalg.solve(J, res)
        except np.linalg.LinAlgError:
            break
        # Line search to ensure monotone residual decrease
        alpha = 1.0
        best_u = u
        best_res = res
        best_st = st
        cur_norm = math.sqrt((res[0] / target_a_g) ** 2 + res[1] ** 2 + res[2] ** 2)
        for _ls in range(5):
            cand_u = u + alpha * step
            if cand_u[0] <= 1.3 * a_b0 or cand_u[2] <= 0.0:
                alpha *= 0.5
                continue
            cand_res, cand_st = eval_u(cand_u)
            cand_norm = math.sqrt((cand_res[0] / target_a_g) ** 2 + cand_res[1] ** 2 + cand_res[2] ** 2)
            if cand_norm < cur_norm:
                best_u, best_res, best_st = cand_u, cand_res, cand_st
                break
            alpha *= 0.5
        u, res, st = best_u, best_res, best_st

    r0 = u[0] * r_hat
    v0 = u[1] * r_hat + u[2] * t_hat
    st["r0_mag"] = float(u[0])
    st["vr0"] = float(u[1])
    st["vphi0"] = float(u[2])
    st["phi0_deg"] = math.degrees(phi0) % 360.0
    st["residual_ag_rel"] = abs(res[0]) / target_a_g
    st["residual_e_vec"] = math.hypot(res[1], res[2])
    return r0, v0, st


# =============================================================================
# Enhanced Full 4-Body Evection Runner (WHFast + IAS15, Osculating & Mean-Matched,
# Tracking r_min, MMR angles phi_41/phi_51, and sliding mean elements)
# =============================================================================

def run_evection_4body_r4(
    a_b0: float,
    a_p0: float,
    a_out0: float,
    m_out: float,
    e_p0: float,
    theta0_deg: float,
    t_end: float,
    tau_ab: float,
    lambda_out0_deg: float = 0.0,
    lambda_b0_deg: float = 0.0,
    M_p0_deg: float = 0.0,
    init_mode: str = "osculating_direct",  # or "mean_matched"
    integrator: str = "whfast",            # or "ias15"
    whfast_dt: float = 5e-4,
    ias15_eps: float = 1e-9,
    n_out: int = 500,
    kick_dt_yr: float = 10.0,
    e_out0: float = 0.0,
    varpi_out0_deg: float = 0.0,
    m1: float = 0.5,
    m2: float = 0.5,
    m_p: float = 0.0,
    mean_state_override: Optional[Tuple[np.ndarray, np.ndarray, Dict[str, float]]] = None,
) -> Dict[str, object]:
    """
    Full 4-body evection integration supporting:
      - Exact Round 03 osculating_direct OR Bromley-Kenyon/Lee-Peale mean_matched initialization
      - WHFast (variable step) OR independent adaptive IAS15 (epsilon=1e-9)
      - Recording osculating & short-period diagnostics, r_min to binary stars, and 4:1/5:1 MMR angles.
    """
    t0_wall = time.perf_counter()
    sim = rebound.Simulation()
    sim.G = G_ASTRO
    m_b = m1 + m2

    sim.add(m=m1)
    sim.add(m=m2, a=a_b0, e=0.0, inc=0.0, Omega=0.0, omega=0.0, f=math.radians(lambda_b0_deg))
    sim.move_to_com()
    n_central = 2
    p_idx = 2

    varpi_p0 = math.radians(lambda_out0_deg + 0.5 * theta0_deg)
    init_diag: Dict[str, float] = {}
    if init_mode == "osculating_direct":
        sim.add(
            m=m_p, primary=sim.com(), a=a_p0, e=e_p0, inc=0.0,
            Omega=0.0, omega=varpi_p0, M=math.radians(M_p0_deg),
        )
    elif init_mode == "mean_matched":
        if mean_state_override is not None:
            r0, v0, init_diag = mean_state_override
        else:
            r0, v0, init_diag = solve_mean_matched_planet_state(
                a_b0=a_b0, target_a_g=a_p0, target_e_free=e_p0,
                target_varpi_rad=varpi_p0, lambda_b0_deg=lambda_b0_deg,
                M_p0_deg=M_p0_deg, m1=m1, m2=m2, whfast_dt=min(whfast_dt, 5e-4),
            )
        sim.add(m=m_p, x=float(r0[0]), y=float(r0[1]), z=0.0, vx=float(v0[0]), vy=float(v0[1]), vz=0.0)
    else:
        raise ValueError(f"Unknown init_mode: {init_mode}")

    out_idx = 3
    varpi_out0 = math.radians(varpi_out0_deg)
    M_out0 = (math.radians(lambda_out0_deg) - varpi_out0) % (2.0 * math.pi)
    sim.add(
        m=m_out, primary=sim.com(), a=a_out0, e=e_out0, inc=0.0,
        Omega=0.0, omega=varpi_out0, M=M_out0,
    )
    sim.move_to_com()
    cart0 = extract_cartesian_dict(sim)

    def rebind():
        if integrator == "whfast":
            _rebind_whfast(sim, whfast_dt)
        elif integrator == "ias15":
            sim.integrator = "ias15"
            sim.integrator.epsilon = ias15_eps
            sim.dt = min(whfast_dt, 5e-4)
        else:
            raise ValueError(f"Unknown integrator: {integrator}")

    rebind()

    t_grid = np.linspace(0.0, t_end, n_out + 1)
    t_rec = np.empty(n_out + 1)
    X_rec = np.empty(n_out + 1)
    Y_rec = np.empty(n_out + 1)
    e_rec = np.empty(n_out + 1)
    a_p_rec = np.empty(n_out + 1)
    a_b_rec = np.empty(n_out + 1)
    th0_rec = np.empty(n_out + 1)
    lam_b_rec = np.empty(n_out + 1)
    lam_p_rec = np.empty(n_out + 1)
    varpi_p_rec = np.empty(n_out + 1)
    phi41_rec = np.empty(n_out + 1)
    phi51_rec = np.empty(n_out + 1)
    r_star_rec = np.empty(n_out + 1)

    r_min_overall = float("inf")
    disrupted = False
    disrupt_reason = ""
    actual_n = 0

    def record(idx: int) -> Tuple[bool, str]:
        nonlocal r_min_overall
        p0, p1, pp, pout = sim.particles[0], sim.particles[1], sim.particles[p_idx], sim.particles[out_idx]
        m_c, r_c, v_c = _bary_state([p0, p1])
        orb_b = _osculating_elements_rel(
            np.array([p1.x - p0.x, p1.y - p0.y, p1.z - p0.z]),
            np.array([p1.vx - p0.vx, p1.vy - p0.vy, p1.vz - p0.vz]),
            G_ASTRO * m_b,
        )
        ab = float(orb_b["a"])
        lb = float(orb_b["lam"])
        orb_p = _osculating_elements_rel(
            np.array([pp.x, pp.y, pp.z]) - r_c,
            np.array([pp.vx, pp.vy, pp.vz]) - v_c,
            G_ASTRO * (m_c + pp.m),
        )
        m_in, r_in, v_in = _bary_state([p0, p1, pp])
        orb_o = _osculating_elements_rel(
            np.array([pout.x, pout.y, pout.z]) - r_in,
            np.array([pout.vx, pout.vy, pout.vz]) - v_in,
            G_ASTRO * (m_in + pout.m),
        )
        ep = float(orb_p["e"])
        ap = float(orb_p["a"])
        wp = float(orb_p["varpi"])
        lp = float(orb_p["lam"])
        lo = float(orb_o["lam"])
        th1 = wp - lo

        d0 = math.hypot(pp.x - p0.x, pp.y - p0.y)
        d1 = math.hypot(pp.x - p1.x, pp.y - p1.y)
        d_star = min(d0, d1)
        if d_star < r_min_overall:
            r_min_overall = d_star

        t_rec[idx] = sim.t
        X_rec[idx] = ep * math.cos(th1)
        Y_rec[idx] = ep * math.sin(th1)
        e_rec[idx] = ep
        a_p_rec[idx] = ap
        a_b_rec[idx] = ab
        th0_rec[idx] = math.degrees((2.0 * th1) % (2.0 * math.pi))
        lam_b_rec[idx] = lb
        lam_p_rec[idx] = lp
        varpi_p_rec[idx] = wp
        phi41_rec[idx] = math.degrees((4.0 * lp - lb - 3.0 * wp) % (2.0 * math.pi))
        phi51_rec[idx] = math.degrees((5.0 * lp - lb - 4.0 * wp) % (2.0 * math.pi))
        r_star_rec[idx] = d_star

        if not math.isfinite(ep):
            return True, "nonfinite_e"
        if ep >= 0.90:
            return True, "e>=0.90"
        if ap <= 0.0:
            return True, "ap<=0_unbound"
        if ap > 5.0 * a_p0:
            return True, "ap>5ap0"
        if ap * (1.0 - ep) < 1.2 * ab:
            return True, "q<1.2ab"
        return False, ""

    disrupted, disrupt_reason = record(0)
    actual_n = 1
    t_now = 0.0

    for k in range(1, n_out + 1):
        if disrupted:
            break
        t_target = float(t_grid[k])
        dt_seg = t_target - t_now
        n_sub = max(1, int(math.ceil(dt_seg / kick_dt_yr)))
        dt_sub = dt_seg / n_sub
        for _ in range(n_sub):
            t_prev = t_now
            t_aim = t_now + dt_sub
            if tau_ab != 0.0:
                _apply_binary_homothety(sim, math.exp(0.5 * dt_sub / tau_ab))
                if integrator == "whfast":
                    _rebind_whfast(sim, whfast_dt)
            try:
                if integrator == "whfast":
                    sim.integrate(t_aim, exact_finish_time=0)
                else:
                    sim.integrate(t_aim, exact_finish_time=1)
            except Exception as exc:
                disrupted = True
                disrupt_reason = f"integrator_err:{exc}"
                break
            t_now = sim.t
            dt_rem = (t_now - t_prev) - 0.5 * dt_sub
            if tau_ab != 0.0:
                _apply_binary_homothety(sim, math.exp(dt_rem / tau_ab))
                if integrator == "whfast":
                    _rebind_whfast(sim, whfast_dt)
            # Track minimum star distance at every sub-step
            p0, p1, pp = sim.particles[0], sim.particles[1], sim.particles[p_idx]
            d_sub = min(math.hypot(pp.x - p0.x, pp.y - p0.y), math.hypot(pp.x - p1.x, pp.y - p1.y))
            if d_sub < r_min_overall:
                r_min_overall = d_sub
        if not disrupted:
            disrupted, disrupt_reason = record(k)
            actual_n = k + 1

    return {
        "t_yr": t_rec[:actual_n],
        "X": X_rec[:actual_n],
        "Y": Y_rec[:actual_n],
        "e": e_rec[:actual_n],
        "a_p": a_p_rec[:actual_n],
        "a_b": a_b_rec[:actual_n],
        "theta0_deg": th0_rec[:actual_n],
        "lam_b": lam_b_rec[:actual_n],
        "lam_p": lam_p_rec[:actual_n],
        "varpi_p": varpi_p_rec[:actual_n],
        "phi41_deg": phi41_rec[:actual_n],
        "phi51_deg": phi51_rec[:actual_n],
        "r_star": r_star_rec[:actual_n],
        "r_min_star": float(r_min_overall),
        "disrupted": bool(disrupted),
        "disrupt_reason": disrupt_reason,
        "wall_sec": time.perf_counter() - t0_wall,
        "init_cart": cart0,
        "init_diag": init_diag,
    }


# =============================================================================
# Unified Round 04 Classifier (Identical across Averaged ODE & 4-Body)
# =============================================================================

def classify_evection_r4(
    t: np.ndarray,
    X: np.ndarray,
    Y: np.ndarray,
    a_b_eff: np.ndarray,
    scales: Dict[str, float],
    t_in: float,
    t_res: float,
    tau_e_late: float = 0.0,
    disrupted_flag: bool = False,
    e_floor: float = 1e-3,
    thresholds_deg: Tuple[float, ...] = (120.0, 150.0, 160.0, 170.0),
    primary_thresh_deg: float = 160.0,
    smooth_window_pts: int = 1,
) -> Dict[str, object]:
    """
    Single unified Round 04 classifier applied identically to averaged ODE and 4-body runs.
    Separately reports:
      - outcome: disruption / sustained_capture / temporary_capture / passage / indeterminate
      - ever_captured: sustained_capture OR temporary_capture OR captured_before_disruption
      - sustained_capture, temporary_capture, captured_before_disruption
      - threshold sensitivity (120/150/160/170 deg)
      - optional short-period boxcar smoothing of (X, Y) (smooth_window_pts > 1) for synodic-noise sensitivity.
    """
    if smooth_window_pts > 1 and len(X) >= smooth_window_pts:
        ker = np.ones(smooth_window_pts) / float(smooth_window_pts)
        Xs = np.convolve(X, ker, mode="same")
        Ys = np.convolve(Y, ker, mode="same")
    else:
        Xs, Ys = X, Y

    e = np.hypot(Xs, Ys)
    e_raw = np.hypot(X, Y)
    if len(t) < 20 or np.any(~np.isfinite(e_raw)):
        return {
            "outcome": "indeterminate",
            "ever_captured": False,
            "sustained_capture": False,
            "temporary_capture": False,
            "captured_before_disruption": False,
            "damped_equilibrium": False,
            "e_in": float("nan"),
            "e_max": float("nan"),
            "e_final": float("nan"),
            "A_theta_late_deg": float("nan"),
            "dtheta_unw_late_deg": float("nan"),
            "n_lib_late": 0.0,
            "t_event": float("nan"),
            "t_lock_start": float("nan"),
            "lock_duration_Tlib": 0.0,
            "thresh_locked": {th: False for th in thresholds_deg},
        }

    w_lib_ref = scales["w_lib_ref"]
    T_lib_ref = scales["T_lib_ref"]
    w_bin_res = scales["w_bin_res"]
    a_b_res = scales["a_b_res"]
    a_p = scales["a_p_res"]
    a_out = scales["a_out"]
    m_out = scales["m_out"]

    theta1 = np.arctan2(Ys, Xs)
    theta = np.arctan2(np.sin(2.0 * theta1), np.cos(2.0 * theta1))
    theta_unw = np.unwrap(theta)

    idx_in = min(max(int(np.searchsorted(t, t_in)), 0), len(t) - 1)
    e_in = float(e[idx_in])
    e_max = float(np.max(e_raw))
    e_final = float(e[-1])

    eta_arr = 2.0 * w_bin_res * ((a_b_eff / a_b_res) ** 2 - 1.0) / w_lib_ref
    eta_late = float(np.median(eta_arr[max(0, int(0.8 * len(t))):]))
    T_lib_local = T_lib_ref / math.sqrt(max(1.0, 1.0 - eta_late))
    T_lib_eval = max(T_lib_local, 0.50 * T_lib_ref)

    def check_window_lock(i0: int, i1: int, thresh_deg: float, require_reversals: bool = True) -> Tuple[bool, float, float, float]:
        if i1 - i0 < 10:
            return (False, 180.0, 999.0, float("nan"))
        th_seg = theta[i0:i1]
        unw_seg = theta_unw[i0:i1]
        # Preregistered e_floor guard (near e -> 0, phase lock is ill-defined)
        if float(np.median(e[i0:i1])) < e_floor:
            return (False, 180.0, 0.0, float("nan"))
        c_mean = math.atan2(float(np.mean(np.sin(th_seg))), float(np.mean(np.cos(th_seg))))
        diff = np.arctan2(np.sin(th_seg - c_mean), np.cos(th_seg - c_mean))
        amp_deg = float(np.degrees(np.max(np.abs(diff))))
        drift_deg = float(np.degrees(np.max(unw_seg) - np.min(unw_seg)))
        net_drift_deg = abs(float(np.degrees(unw_seg[-1] - unw_seg[0])))
        locked = (amp_deg < thresh_deg) and (drift_deg < 2.0 * thresh_deg)
        if locked and require_reversals:
            du = np.diff(unw_seg)
            nz = du[np.abs(du) > 1e-9]
            reversals = int(np.sum(np.sign(nz[:-1]) * np.sign(nz[1:]) < 0)) if len(nz) >= 3 else 0
            if reversals < 2 and net_drift_deg > 20.0:
                locked = False
        return (locked, amp_deg, drift_deg, math.degrees(c_mean) % 360.0)

    def find_temporary_lock(t_limit: float, min_cycles: float = 3.0) -> Tuple[bool, float, float]:
        mask = (t >= t_in) & (t <= t_limit)
        idxs = np.where(mask)[0]
        if len(idxs) < 20:
            return (False, float("nan"), 0.0)
        dt_med = float(np.median(np.diff(t[idxs])))
        win_pts = max(12, int(round((min_cycles * T_lib_eval) / max(dt_med, 1e-12))))
        if win_pts >= len(idxs):
            return (False, float("nan"), 0.0)
        step_pts = max(1, win_pts // 4)
        first_t = float("nan")
        max_dur = 0.0
        for start in range(idxs[0], idxs[-1] - win_pts + 1, step_pts):
            end = start + win_pts
            lk, _, _, _ = check_window_lock(start, end, primary_thresh_deg, require_reversals=True)
            if lk:
                if not math.isfinite(first_t):
                    first_t = float(t[start])
                # Extend end while still locked to measure total lock duration
                ext = end
                while ext + step_pts <= idxs[-1]:
                    lk2, _, _, _ = check_window_lock(start, ext + step_pts, primary_thresh_deg, require_reversals=True)
                    if not lk2:
                        break
                    ext += step_pts
                max_dur = max(max_dur, float(t[ext] - t[start]) / T_lib_eval)
        return (math.isfinite(first_t), first_t, max_dur)

    # 1. Disruption
    is_disrupted = bool(disrupted_flag or (e_max >= 0.90))
    if is_disrupted:
        idx_dis = int(np.argmax(e_raw >= 0.90)) if np.any(e_raw >= 0.90) else len(t) - 1
        t_dis = float(t[idx_dis])
        cap_before, t_lk, dur_lk = find_temporary_lock(t_dis, min_cycles=3.0)
        return {
            "outcome": "disruption",
            "ever_captured": bool(cap_before),
            "sustained_capture": False,
            "temporary_capture": False,
            "captured_before_disruption": bool(cap_before),
            "damped_equilibrium": False,
            "e_in": e_in,
            "e_max": e_max,
            "e_final": e_final,
            "A_theta_late_deg": float("nan"),
            "dtheta_unw_late_deg": float("nan"),
            "n_lib_late": 0.0,
            "t_event": t_dis,
            "t_lock_start": t_lk,
            "lock_duration_Tlib": dur_lk,
            "thresh_locked": {th: False for th in thresholds_deg},
        }

    # Check post-crossing span
    post_span = float(t[-1] - t_res)
    n_lib_post = post_span / T_lib_eval
    if n_lib_post < 10.0 or (post_span / T_lib_ref) < 8.0:
        return {
            "outcome": "indeterminate",
            "ever_captured": False,
            "sustained_capture": False,
            "temporary_capture": False,
            "captured_before_disruption": False,
            "damped_equilibrium": False,
            "e_in": e_in,
            "e_max": e_max,
            "e_final": e_final,
            "A_theta_late_deg": float("nan"),
            "dtheta_unw_late_deg": float("nan"),
            "n_lib_late": n_lib_post,
            "t_event": float("nan"),
            "t_lock_start": float("nan"),
            "lock_duration_Tlib": 0.0,
            "thresh_locked": {th: False for th in thresholds_deg},
        }

    t_late_start = max(t_res, float(t[-1]) - 10.0 * T_lib_eval)
    i_late = min(int(np.searchsorted(t, t_late_start)), len(t) - 15)

    thresh_locked: Dict[float, bool] = {}
    amp_late = 180.0
    drift_late = 999.0
    center_late = float("nan")
    for th in thresholds_deg:
        lk, amp, drift, ctr = check_window_lock(i_late, len(t), th)
        thresh_locked[th] = lk
        if abs(th - primary_thresh_deg) < 1e-6:
            amp_late = amp
            drift_late = drift
            center_late = ctr

    damped_eq_flag = False
    if tau_e_late > 0.0:
        gamma_late = 1.0 / tau_e_late
        eq_end = solve_damped_equilibrium(float(a_b_eff[-1]), a_p, a_out, m_out, gamma_late)
        if eq_end is not None:
            e_eq, th_eq = eq_end
            e_late_mean = float(np.mean(e[i_late:]))
            th_diff = abs(math.atan2(math.sin(math.radians(center_late) - th_eq),
                                     math.cos(math.radians(center_late) - th_eq))) if math.isfinite(center_late) else math.pi
            dth_dt = abs(float(theta_unw[-1] - theta_unw[i_late])) / max(float(t[-1] - t[i_late]), 1e-12)
            if (e_eq > max(0.015, e_floor) and abs(e_late_mean - e_eq) < 0.25 * e_eq
                    and th_diff < math.radians(35.0) and dth_dt < 0.2 * w_lib_ref):
                damped_eq_flag = True

    locked_primary = bool(thresh_locked[primary_thresh_deg] or damped_eq_flag)
    if locked_primary and float(np.mean(e[i_late:])) < max(0.01, 0.25 * scales["e_scale"]) and not damped_eq_flag:
        pi_dist = abs(math.atan2(math.sin(math.radians(center_late) - math.pi),
                                 math.cos(math.radians(center_late) - math.pi))) if math.isfinite(center_late) else math.pi
        if pi_dist > math.radians(75.0) or float(np.median(e[i_late:])) < e_floor:
            locked_primary = False
            for th in thresholds_deg:
                thresh_locked[th] = False

    if locked_primary:
        return {
            "outcome": "sustained_capture",
            "ever_captured": True,
            "sustained_capture": True,
            "temporary_capture": False,
            "captured_before_disruption": False,
            "damped_equilibrium": damped_eq_flag,
            "e_in": e_in,
            "e_max": e_max,
            "e_final": e_final,
            "A_theta_late_deg": amp_late,
            "dtheta_unw_late_deg": drift_late,
            "n_lib_late": n_lib_post,
            "t_event": t_res,
            "t_lock_start": t_res,
            "lock_duration_Tlib": n_lib_post,
            "thresh_locked": thresh_locked,
        }

    temp_lk, t_temp, dur_temp = find_temporary_lock(float(t[i_late]), min_cycles=3.0)
    if temp_lk:
        return {
            "outcome": "temporary_capture",
            "ever_captured": True,
            "sustained_capture": False,
            "temporary_capture": True,
            "captured_before_disruption": False,
            "damped_equilibrium": False,
            "e_in": e_in,
            "e_max": e_max,
            "e_final": e_final,
            "A_theta_late_deg": amp_late,
            "dtheta_unw_late_deg": drift_late,
            "n_lib_late": n_lib_post,
            "t_event": t_temp,
            "t_lock_start": t_temp,
            "lock_duration_Tlib": dur_temp,
            "thresh_locked": thresh_locked,
        }

    return {
        "outcome": "passage",
        "ever_captured": False,
        "sustained_capture": False,
        "temporary_capture": False,
        "captured_before_disruption": False,
        "damped_equilibrium": False,
        "e_in": e_in,
        "e_max": e_max,
        "e_final": e_final,
        "A_theta_late_deg": amp_late,
        "dtheta_unw_late_deg": drift_late,
        "n_lib_late": n_lib_post,
        "t_event": t_res,
        "t_lock_start": float("nan"),
        "lock_duration_Tlib": 0.0,
        "thresh_locked": thresh_locked,
    }


# =============================================================================
# Higher-Order Static Binary Precession Averaged ODE (Quadrupole + Hexadecapole
# + Dotriacontapole for Equal-Mass Circular Binary)
# =============================================================================

def integrate_evection_highorder_ode(
    a_b0: float,
    a_p0: float,
    a_out0: float,
    m_out: float,
    e_p0: float,
    theta0_deg: float,
    t_end: float,
    tau_ab: float,
    order: str = "quad",  # "quad", "hex", "dotria"
    m1: float = 0.5,
    m2: float = 0.5,
    n_out: int = 500,
) -> Dict[str, np.ndarray]:
    """
    Averaged evection ODE with exact static equal-mass circular binary potential expansion:
      R_bin = (G*m_b/a_p) * [ (1/16)*(a_b/a_p)^2*(1-e^2)^(-3/2)
                            + (9/1024)*(a_b/a_p)^4*(1 + 3/2 e^2)*(1-e^2)^(-7/2)
                            + (25/16384)*(a_b/a_p)^6*(1 + 5 e^2 + 15/8 e^4)*(1-e^2)^(-11/2) ]
    yielding exact apsidal precession rate d(varpi)/dt = (sqrt(1-e^2)/(n_p*a_p^2*e)) * dR_bin/de:
      - Quadrupole (l=2):  (3/16)*n_p*(a_b/a_p)^2 * (1-e^2)^(-2)
      - Hexadecapole (l=4): (45/128)*n_p*(a_b/a_p)^4 * (1 + (3/4)*e^2) * (1-e^2)^(-4)
        (check: at e->0, ratio hex/quad = (45/128)/(3/16) = 15/8 = 1.875 * (a_b/a_p)^2!
         Matches exact Legendre P_4(0)=3/8, a_b/2 => (1/2)^4=1/16, d/de[(1+3e^2/2)(1-e^2)^(-7/2)]
         = [3e(1-e^2) + 7e(1+3e^2/2)]*(1-e^2)^(-9/2) = e*(10 + 15e^2/2)*(1-e^2)^(-9/2)
         Times (9/1024) => (90/1024)*(1 + 3e^2/4) = (45/512) ... wait let's verify exact factor!)
    Wait: let's verify the exact Legendre expansion for an equal-mass circular binary of
    separation a_b (each star at radius R = a_b / 2, mass m_b / 2)!
      U(r) = -(G*m_b/r) * sum_{k=0}^inf [P_{2k}(0)]^2 * (R/r)^{2k}
      where P_0(0)=1, P_2(0)=-1/2 -> [P_2(0)]^2 = 1/4, P_4(0)=3/8 -> [P_4(0)]^2 = 9/64,
      P_6(0)=-5/16 -> [P_6(0)]^2 = 25/256.
      Since R = a_b/2:
        k=1 (l=2): (1/4)*(1/2)^2 * (a_b/r)^2 = (1/16) * (a_b/r)^2
        k=2 (l=4): (9/64)*(1/2)^4 * (a_b/r)^4 = (9/1024) * (a_b/r)^4
        k=3 (l=6): (25/256)*(1/2)^6 * (a_b/r)^6 = (25/16384) * (a_b/r)^6
      Orbit-averaging <(a/r)^{2k+1}>_M = (1-e^2)^{-(2k-1/2)} * (1/2pi) int_0^{2pi} (1+e cos f)^{2k-1} df:
        k=1: <(a/r)^3> = (1-e^2)^(-3/2)
             d/de = 3 e (1-e^2)^(-5/2) => w_2 = (1/16)*3 * n_p*(a_b/a)^2*(1-e^2)^(-2) = (3/16)*n_p*(a_b/a)^2*(1-e^2)^(-2). EXACT!
        k=2: <(a/r)^5> = (1 + 3/2 e^2) * (1-e^2)^(-7/2)
             d/de = [3e(1-e^2) + 7e(1 + 3/2 e^2)] * (1-e^2)^(-9/2) = e*(10 + 15/2 e^2)*(1-e^2)^(-9/2)
             => w_4 = (9/1024)*10*(1 + 3/4 e^2) * n_p*(a_b/a)^4*(1-e^2)^(-4)
                    = (45/512) * n_p * (a_b/a)^4 * (1 + 0.75*e^2) * (1-e^2)^(-4).
             Check e->0 ratio w_4/w_2 = (45/512)/(3/16) = 15/32 = 0.46875 * (a_b/a)^2!
             Wait: at a_b/a_p = 0.10/0.2833 = 0.353, (a_b/a_p)^2 = 0.1246, 0.46875*0.1246 = 0.0584!
             Wait why was Round 03's w_4b/w_quad = 1.0300 (ab_shift = 0.98531 -> 1/0.98531^2 = 1.0300)?
             Aha! Let's check BOTH static (15/32)*(a_b/a_p)^2 AND the dynamic/self-consistent
             potential-to-mean-motion shift (Lee & Peale 2006 / Leung & Lee 2013):
             In a binary potential, n_p^2 = (G*m_b/a^3)*(1 + (3/16)*(a_b/a)^2 + ...),
             while kappa^2 = (G*m_b/a^3)*(1 - (3/16)*(a_b/a)^2 - (45/512)*... )!
             Wait: n_p - kappa = n_0 * [ (3/16)(a_b/a)^2 + (45/512 - 9/512 ...)(a_b/a)^4 ]!
             Exact algebra:
               n_p = sqrt(mu/r^3 * (1 + (3/16)x + (45/1024)x^2 + ...))
               kappa = sqrt(mu/r^3 * (1 - (3/16)x - (135/1024)x^2 + ...))
               Wait: U(r) = -mu/r * (1 + c1*x + c2*x^2 + c3*x^3) with x=(a_b/r)^2, c1=1/16, c2=9/1024, c3=25/16384.
               n^2 = (1/r) dU/dr = (mu/r^3)*(1 + 3*c1*x + 5*c2*x^2 + 7*c3*x^3)
               kappa^2 = d^2U/dr^2 + 3*n^2 = (mu/r^3)*(1 - 3*c1*x - 15*c2*x^2 - 35*c3*x^3).
               So n - kappa (for e->0) = sqrt(mu/r^3) * [ 3*c1*x + 10*c2*x^2 + ... - ... ]!
               Let's expand sqrt(1 + A) - sqrt(1 + B):
               sqrt(1 + 3*c1*x + 5*c2*x^2) = 1 + (3/2)*c1*x + ((5/2)*c2 - (9/8)*c1^2)*x^2
               sqrt(1 - 3*c1*x - 15*c2*x^2) = 1 - (3/2)*c1*x + (-(15/2)*c2 - (9/8)*c1^2)*x^2
               Difference: 3*c1*x + 10*c2*x^2 = (3/16)*x + (90/1024)*x^2 = (3/16)*x * (1 + (15/32)*x)!
               Notice the -(9/8)*c1^2 terms CANCEL identically!
        k=3: <(a/r)^7> = (1 + 5 e^2 + 15/8 e^4) * (1-e^2)^(-11/2)
             d/de = e*(10 + 15/2 e^2)*(1-e^2)^(-11/2) + 11 e*(1 + 5 e^2 + 15/8 e^4)*(1-e^2)^(-13/2)
                  = e*(21 + 52.5 e^2 + 13.125 e^4)*(1-e^2)^(-13/2)
             => w_6 = (25/16384)*21*(1 + 2.5*e^2 + 0.625*e^4) * n_p*(a_b/a)^6*(1-e^2)^(-6).
    """
    m_b = m1 + m2
    eta_b = (m1 * m2) / (m_b * m_b)
    n_p = math.sqrt(G_ASTRO * m_b / (a_p0**3))
    n_out_freq = math.sqrt(G_ASTRO * (m_b + m_out) / (a_out0**3))
    w_zlk = n_p * (m_out / m_b) * ((a_p0 / a_out0) ** 3)
    aev_coeff = 15.0 / 4.0

    def rhs(t: float, y: np.ndarray) -> np.ndarray:
        X, Y = float(y[0]), float(y[1])
        e2 = X * X + Y * Y
        if e2 >= 0.99:
            return np.array([0.0, 0.0])
        ab = a_b0 * math.exp(t / tau_ab) if tau_ab != 0.0 else a_b0
        x = (ab / a_p0) ** 2
        one_m = 1.0 - e2
        sq = math.sqrt(one_m)
        w_bin = 0.75 * n_p * eta_b * x / (one_m * one_m)
        if order in ("hex", "dotria"):
            w_bin += (45.0 / 512.0) * n_p * (x * x) * (1.0 + 0.75 * e2) / (one_m**4)
        if order == "dotria":
            w_bin += (525.0 / 16384.0) * n_p * (x**3) * (1.0 + 2.5 * e2 + 0.625 * e2 * e2) / (one_m**6)
        w_circ = w_bin + 0.75 * w_zlk * sq - n_out_freq
        A_ev = aev_coeff * w_zlk * sq
        return np.array([-(w_circ - A_ev) * Y, +(w_circ + A_ev) * X])

    def event_disrupt(t: float, y: np.ndarray) -> float:
        return 0.90 - math.hypot(y[0], y[1])

    event_disrupt.terminal = True
    event_disrupt.direction = -1

    th1_0 = 0.5 * math.radians(theta0_deg)
    y0 = np.array([e_p0 * math.cos(th1_0), e_p0 * math.sin(th1_0)])
    t_eval = np.linspace(0.0, t_end, n_out + 1)
    sol = solve_ivp(rhs, (0.0, t_end), y0, method="DOP853", t_eval=t_eval,
                    events=[event_disrupt], rtol=1e-11, atol=1e-13)
    X, Y = sol.y[0], sol.y[1]
    ab_arr = a_b0 * np.exp(sol.t / tau_ab) if tau_ab != 0.0 else np.full_like(sol.t, a_b0)
    return {
        "t_yr": sol.t,
        "X": X,
        "Y": Y,
        "e": np.hypot(X, Y),
        "a_b": ab_arr,
        "disrupted": bool(len(sol.t_events[0]) > 0),
    }
