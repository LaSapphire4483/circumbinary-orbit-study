"""
Round 03 Full N-Body Dynamical Engine (REBOUND 5.2.5):
  1. Full 4-body evection resonance migration (barycentric Keplerian homothety split-step
     for binary shrinkage + exact Keplerian split-step eccentricity damping with smooth switch),
     tracking primary (2*varpi_p - 2*lambda_out) and eccentric-outer harmonics.
  2. Direction A Four-System Comparison Engine (System A / B / C / D) with perturber-off
     free-precession calibration, FFT spectral diagnostics, and MMR/secular angle tracking.
  3. Module M Engines: REBOUND MEGNO chaos mapping, 300 kyr inner-edge extensions,
     dynamic Laplace-crossing 4-body inclination threshold scanner, and continuous e_out scanner
     with explicit reference-axis orbital-flip diagnostics (z, L_out, L_tot).
"""

from __future__ import annotations

import math
import time
from typing import Dict, List, Optional, Tuple

import numpy as np
import rebound

from evection_r3 import G_ASTRO, damping_rate_at

M_EARTH = 3.00348959632e-6
M_JUP = 9.54791938424e-4


def _unit(v: np.ndarray) -> np.ndarray:
    n = float(np.linalg.norm(v))
    return v / n if n > 0.0 else np.array([0.0, 0.0, 1.0])


def _bary_state(particles: List[rebound.Particle]) -> Tuple[float, np.ndarray, np.ndarray]:
    m_tot = sum(p.m for p in particles)
    r_cm = sum(p.m * np.array([p.x, p.y, p.z]) for p in particles) / m_tot
    v_cm = sum(p.m * np.array([p.vx, p.vy, p.vz]) for p in particles) / m_tot
    return m_tot, r_cm, v_cm


def _osculating_elements_rel(
    r: np.ndarray,
    v: np.ndarray,
    mu: float,
) -> Dict[str, object]:
    """Compute osculating Keplerian elements and unit angular-momentum/eccentricity vectors."""
    rmag = float(np.linalg.norm(r))
    v2 = float(np.dot(v, v))
    h = np.cross(r, v)
    hmag = float(np.linalg.norm(h))
    e_vec = np.cross(v, h) / mu - r / max(rmag, 1e-15)
    e = float(np.linalg.norm(e_vec))
    eps = 0.5 * v2 - mu / max(rmag, 1e-15)
    a = -mu / (2.0 * eps) if abs(eps) > 1e-15 else float("inf")
    h_hat = _unit(h)
    inc = math.acos(max(-1.0, min(1.0, float(h_hat[2]))))

    # Longitude of ascending node Omega and longitude of pericenter varpi
    n_vec = np.cross(np.array([0.0, 0.0, 1.0]), h)
    nmag = float(np.linalg.norm(n_vec))
    if nmag > 1e-12:
        Omega = math.atan2(float(n_vec[1]), float(n_vec[0])) % (2.0 * math.pi)
    else:
        Omega = 0.0
    if e > 1e-12:
        if nmag > 1e-12:
            cos_w = max(-1.0, min(1.0, float(np.dot(n_vec, e_vec)) / (nmag * e)))
            w = math.acos(cos_w)
            if e_vec[2] < 0.0:
                w = 2.0 * math.pi - w
            varpi = (Omega + w) % (2.0 * math.pi)
        else:
            varpi = math.atan2(float(e_vec[1]), float(e_vec[0])) % (2.0 * math.pi)
            if h_hat[2] < 0.0:
                varpi = (-varpi) % (2.0 * math.pi)
    else:
        varpi = 0.0

    # True longitude / mean longitude (for coplanar / low-i resonant angles)
    if e > 1e-12 and rmag > 1e-15:
        cos_f = max(-1.0, min(1.0, float(np.dot(e_vec, r)) / (e * rmag)))
        f = math.acos(cos_f)
        if float(np.dot(r, v)) < 0.0:
            f = 2.0 * math.pi - f
        if e < 1.0:
            tan_E2 = math.sqrt((1.0 - e) / (1.0 + e)) * math.tan(0.5 * f)
            E = 2.0 * math.atan(tan_E2)
            M = (E - e * math.sin(E)) % (2.0 * math.pi)
        else:
            M = 0.0
        lam = (varpi + M) % (2.0 * math.pi)
    else:
        lam = math.atan2(float(r[1]), float(r[0])) % (2.0 * math.pi)
        M = (lam - varpi) % (2.0 * math.pi)

    return {
        "a": a,
        "e": e,
        "q": a * (1.0 - e) if a > 0.0 else rmag,
        "r": rmag,
        "inc": inc,
        "Omega": Omega,
        "varpi": varpi,
        "M": M,
        "lam": lam,
        "h_hat": h_hat,
        "e_vec": e_vec,
    }


def _rebind_whfast(sim: rebound.Simulation, dt: float) -> None:
    """Flush WHFast cached Jacobi coordinates cleanly after an external split-step kick."""
    sim.integrator = "whfast"
    sim.integrator.safe_mode = 0
    sim.integrator.corrector = 11
    sim.dt = dt


def _apply_binary_homothety(sim: rebound.Simulation, scale_s: float) -> None:
    """Exact barycentric Keplerian homothety scaling of inner binary (particles 0 and 1)."""
    p0, p1 = sim.particles[0], sim.particles[1]
    m_b = p0.m + p1.m
    rcm = np.array([
        (p0.m * p0.x + p1.m * p1.x) / m_b,
        (p0.m * p0.y + p1.m * p1.y) / m_b,
        (p0.m * p0.z + p1.m * p1.z) / m_b,
    ])
    vcm = np.array([
        (p0.m * p0.vx + p1.m * p1.vx) / m_b,
        (p0.m * p0.vy + p1.m * p1.vy) / m_b,
        (p0.m * p0.vz + p1.m * p1.vz) / m_b,
    ])
    inv_sqrt_s = 1.0 / math.sqrt(scale_s)
    for p in (p0, p1):
        dr = np.array([p.x, p.y, p.z]) - rcm
        dv = np.array([p.vx, p.vy, p.vz]) - vcm
        r_new = rcm + scale_s * dr
        v_new = vcm + inv_sqrt_s * dv
        p.x, p.y, p.z = float(r_new[0]), float(r_new[1]), float(r_new[2])
        p.vx, p.vy, p.vz = float(v_new[0]), float(v_new[1]), float(v_new[2])


def _apply_planet_ecc_damping(
    sim: rebound.Simulation,
    p_idx: int,
    n_central: int,
    damp_factor: float,
) -> None:
    """
    Exact Keplerian split-step eccentricity damping e -> e * damp_factor at constant
    (a, inc, Omega, omega, M) relative to the central host barycenter.
    Preserves total barycenter momentum when m_p > 0.
    """
    if damp_factor >= 1.0 or damp_factor <= 0.0:
        return
    central = [sim.particles[i] for i in range(n_central)]
    m_c, r_c, v_c = _bary_state(central)
    pp = sim.particles[p_idx]
    r_rel = np.array([pp.x, pp.y, pp.z]) - r_c
    v_rel = np.array([pp.vx, pp.vy, pp.vz]) - v_c
    mu = G_ASTRO * (m_c + pp.m)
    orb = _osculating_elements_rel(r_rel, v_rel, mu)
    a = float(orb["a"])
    e = float(orb["e"])
    if not (a > 0.0 and 1e-10 < e < 0.98):
        return
    e_new = e * damp_factor
    inc = float(orb["inc"])
    Omega = float(orb["Omega"])
    varpi = float(orb["varpi"])
    omega = (varpi - Omega) % (2.0 * math.pi)
    M = float(orb["M"])

    # Rebuild exact relative Cartesian state using a lightweight 2-body REBOUND helper
    tmp = rebound.Simulation()
    tmp.G = G_ASTRO
    tmp.add(m=m_c)
    tmp.add(m=pp.m, a=a, e=e_new, inc=inc, Omega=Omega, omega=omega, M=M)
    r_new_rel = np.array([tmp.particles[1].x - tmp.particles[0].x,
                          tmp.particles[1].y - tmp.particles[0].y,
                          tmp.particles[1].z - tmp.particles[0].z])
    v_new_rel = np.array([tmp.particles[1].vx - tmp.particles[0].vx,
                          tmp.particles[1].vy - tmp.particles[0].vy,
                          tmp.particles[1].z * 0.0 + tmp.particles[1].vz - tmp.particles[0].vz])

    if pp.m == 0.0:
        r_new = r_c + r_new_rel
        v_new = v_c + v_new_rel
        pp.x, pp.y, pp.z = float(r_new[0]), float(r_new[1]), float(r_new[2])
        pp.vx, pp.vy, pp.vz = float(v_new[0]), float(v_new[1]), float(v_new[2])
    else:
        # Preserve barycenter of (central + planet)
        m_sub = m_c + pp.m
        rcm_sub = (m_c * r_c + pp.m * np.array([pp.x, pp.y, pp.z])) / m_sub
        vcm_sub = (m_c * v_c + pp.m * np.array([pp.vx, pp.vy, pp.vz])) / m_sub
        r_c_new = rcm_sub - (pp.m / m_sub) * r_new_rel
        v_c_new = vcm_sub - (pp.m / m_sub) * v_new_rel
        dr_c = r_c_new - r_c
        dv_c = v_c_new - v_c
        for c in central:
            c.x += float(dr_c[0]); c.y += float(dr_c[1]); c.z += float(dr_c[2])
            c.vx += float(dv_c[0]); c.vy += float(dv_c[1]); c.vz += float(dv_c[2])
        r_p_new = r_c_new + r_new_rel
        v_p_new = v_c_new + v_new_rel
        pp.x, pp.y, pp.z = float(r_p_new[0]), float(r_p_new[1]), float(r_p_new[2])
        pp.vx, pp.vy, pp.vz = float(v_p_new[0]), float(v_p_new[1]), float(v_p_new[2])


def run_evection_4body(
    a_b0: float,
    a_p0: float,
    a_out0: float,
    m_out: float,
    e_p0: float,
    theta0_deg: float,
    t_end: float,
    tau_ab: float,
    tau_e: float = 0.0,
    damp_mode: str = "none",
    t_sw: float = 0.0,
    w_sw: float = 1.0,
    e_out0: float = 0.0,
    varpi_out0_deg: float = 0.0,
    lambda_out0_deg: float = 0.0,
    lambda_b0_deg: float = 0.0,
    M_p0_deg: float = 0.0,
    m1: float = 0.5,
    m2: float = 0.5,
    m_p: float = 0.0,
    whfast_dt: float = 5e-4,
    n_out: int = 800,
    kick_dt_yr: float = 5.0,
) -> Dict[str, object]:
    """
    Full 4-body WHFast evection simulation with exact barycentric binary shrinkage
    and optional smooth-switched Keplerian eccentricity damping.
    Initial theta = 2*(varpi_p - lambda_out) = theta0_deg.
    """
    t0_wall = time.perf_counter()
    sim = rebound.Simulation()
    sim.G = G_ASTRO
    m_b = m1 + m2

    # Inner binary (particles 0, 1) or single star if a_b0 <= 0
    is_binary = a_b0 > 0.0
    if is_binary:
        sim.add(m=m1)
        sim.add(m=m2, a=a_b0, e=0.0, inc=0.0, Omega=0.0, omega=0.0, f=math.radians(lambda_b0_deg))
        sim.move_to_com()
        n_central = 2
        p_idx = 2
    else:
        sim.add(m=m_b)
        n_central = 1
        p_idx = 1

    # Inner planet with varpi_p0 = lambda_out0 + theta0/2
    varpi_p0 = math.radians(lambda_out0_deg + 0.5 * theta0_deg)
    sim.add(
        m=m_p,
        primary=sim.com(),
        a=a_p0,
        e=e_p0,
        inc=0.0,
        Omega=0.0,
        omega=varpi_p0,
        M=math.radians(M_p0_deg),
    )

    # Outer perturber
    out_idx = sim.N
    varpi_out0 = math.radians(varpi_out0_deg)
    M_out0 = (math.radians(lambda_out0_deg) - varpi_out0) % (2.0 * math.pi)
    sim.add(
        m=m_out,
        primary=sim.com(),
        a=a_out0,
        e=e_out0,
        inc=0.0,
        Omega=0.0,
        omega=varpi_out0,
        M=M_out0,
    )
    sim.move_to_com()
    _rebind_whfast(sim, whfast_dt)

    t_grid = np.linspace(0.0, t_end, n_out + 1)
    t_rec = np.empty(n_out + 1)
    X_rec = np.empty(n_out + 1)
    Y_rec = np.empty(n_out + 1)
    e_rec = np.empty(n_out + 1)
    a_p_rec = np.empty(n_out + 1)
    a_b_rec = np.empty(n_out + 1)
    th0_rec = np.empty(n_out + 1)
    thm1_rec = np.empty(n_out + 1)
    thp1_rec = np.empty(n_out + 1)

    disrupted = False
    actual_n = 0

    def record(idx: int) -> bool:
        m_c, r_c, v_c = _bary_state([sim.particles[i] for i in range(n_central)])
        pp = sim.particles[p_idx]
        pout = sim.particles[out_idx]
        if is_binary:
            p0, p1 = sim.particles[0], sim.particles[1]
            orb_b = _osculating_elements_rel(
                np.array([p1.x - p0.x, p1.y - p0.y, p1.z - p0.z]),
                np.array([p1.vx - p0.vx, p1.vy - p0.vy, p1.vz - p0.vz]),
                G_ASTRO * m_b,
            )
            ab = float(orb_b["a"])
        else:
            ab = 0.0
        orb_p = _osculating_elements_rel(
            np.array([pp.x, pp.y, pp.z]) - r_c,
            np.array([pp.vx, pp.vy, pp.vz]) - v_c,
            G_ASTRO * (m_c + pp.m),
        )
        m_in, r_in, v_in = _bary_state([sim.particles[i] for i in range(out_idx)])
        orb_o = _osculating_elements_rel(
            np.array([pout.x, pout.y, pout.z]) - r_in,
            np.array([pout.vx, pout.vy, pout.vz]) - v_in,
            G_ASTRO * (m_in + pout.m),
        )
        ep = float(orb_p["e"])
        ap = float(orb_p["a"])
        wp = float(orb_p["varpi"])
        lo = float(orb_o["lam"])
        wo = float(orb_o["varpi"])
        th1 = wp - lo

        t_rec[idx] = sim.t
        X_rec[idx] = ep * math.cos(th1)
        Y_rec[idx] = ep * math.sin(th1)
        e_rec[idx] = ep
        a_p_rec[idx] = ap
        a_b_rec[idx] = ab
        th0_rec[idx] = math.degrees((2.0 * (wp - lo)) % (2.0 * math.pi))
        thm1_rec[idx] = math.degrees((2.0 * wp - lo - wo) % (2.0 * math.pi))
        thp1_rec[idx] = math.degrees((2.0 * wp - 3.0 * lo + wo) % (2.0 * math.pi))

        if (not math.isfinite(ep)) or ep >= 0.90 or ap <= 0.0 or ap > 5.0 * a_p0 or (is_binary and ap * (1.0 - ep) < 1.2 * ab):
            return True
        return False

    disrupted = record(0)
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
            # Integrate first to know exact discrete WHFast step elapsed time dt_real
            t_mid = 0.5 * (t_prev + t_aim)
            g_mid = damping_rate_at(t_mid, tau_e, damp_mode, t_sw, w_sw)
            if is_binary and tau_ab != 0.0:
                _apply_binary_homothety(sim, math.exp(0.5 * dt_sub / tau_ab))
            if g_mid > 0.0:
                _apply_planet_ecc_damping(sim, p_idx, n_central, math.exp(-0.5 * dt_sub * g_mid))
            if (is_binary and tau_ab != 0.0) or g_mid > 0.0:
                _rebind_whfast(sim, whfast_dt)

            sim.integrate(t_aim, exact_finish_time=0)
            t_now = sim.t
            dt_rem = (t_now - t_prev) - 0.5 * dt_sub

            if is_binary and tau_ab != 0.0:
                _apply_binary_homothety(sim, math.exp(dt_rem / tau_ab))
            if g_mid > 0.0 and dt_rem > 0.0:
                _apply_planet_ecc_damping(sim, p_idx, n_central, math.exp(-dt_rem * g_mid))
            if (is_binary and tau_ab != 0.0) or g_mid > 0.0:
                _rebind_whfast(sim, whfast_dt)

        disrupted = record(k)
        actual_n = k + 1

    return {
        "t_yr": t_rec[:actual_n],
        "X": X_rec[:actual_n],
        "Y": Y_rec[:actual_n],
        "e": e_rec[:actual_n],
        "a_p": a_p_rec[:actual_n],
        "a_b": a_b_rec[:actual_n],
        "theta0_deg": th0_rec[:actual_n],
        "theta_m1_deg": thm1_rec[:actual_n],
        "theta_p1_deg": thp1_rec[:actual_n],
        "disrupted": disrupted,
        "wall_sec": time.perf_counter() - t0_wall,
    }


def run_four_system(
    system_type: str,  # 'A', 'B', 'C', 'D'
    a_b: float = 0.10,
    a_c: float = 0.50,
    m_c: float = 0.005813,
    e_c0: float = 0.01,
    a_p: float = 1.0,
    e_p0: float = 0.02,
    m_p: float = 0.0,
    has_outer: bool = True,
    m_out: float = 0.01,
    a_out: float = 6.0,
    e_out0: float = 0.0,
    i_out_deg: float = 65.0,
    phase_deg: float = 0.0,
    t_end: float = 60000.0,
    n_out: int = 1200,
    whfast_dt: float = 5e-4,
    use_ias15_for_single: bool = True,
    return_timeseries: bool = False,
) -> Dict[str, object]:
    """
    Direction A Four-System Engine:
      A: Single star (1 Msun) + target p (+ outer)
      B: Equal circular binary (0.5+0.5 Msun, a_b) + target p (+ outer)
      C: Single star (1 Msun) + interior companion c + target p (+ outer)
      D: Equal circular binary (0.5+0.5 Msun, a_b) + interior companion c + target p (+ outer)
    """
    t0_wall = time.perf_counter()
    sim = rebound.Simulation()
    sim.G = G_ASTRO

    is_binary = system_type in ("B", "D")
    has_comp = system_type in ("C", "D")

    if is_binary:
        sim.add(m=0.5)
        sim.add(m=0.5, a=a_b, e=0.0, inc=0.0, Omega=0.0, omega=0.0, f=math.radians(phase_deg))
        sim.move_to_com()
        n_central = 2
    else:
        sim.add(m=1.0)
        n_central = 1

    c_idx = None
    if has_comp:
        c_idx = sim.N
        sim.add(
            m=m_c,
            primary=sim.com(),
            a=a_c,
            e=e_c0,
            inc=0.0,
            Omega=0.0,
            omega=math.radians(phase_deg + 37.0),
            M=math.radians(phase_deg + 113.0),
        )

    p_idx = sim.N
    sim.add(
        m=m_p,
        primary=sim.com(),
        a=a_p,
        e=e_p0,
        inc=0.0,
        Omega=0.0,
        omega=math.radians(phase_deg),
        M=math.radians(phase_deg + 29.0),
    )

    out_idx = None
    if has_outer:
        out_idx = sim.N
        sim.add(
            m=m_out,
            primary=sim.com(),
            a=a_out,
            e=e_out0,
            inc=math.radians(i_out_deg),
            Omega=0.0,
            omega=math.radians(phase_deg + 19.0),
            M=math.radians(phase_deg + 71.0),
        )

    sim.move_to_com()
    sim.exit_min_distance = 0.005
    sim.exit_max_distance = 35.0

    if (not is_binary) and use_ias15_for_single:
        sim.integrator = "mercurius"
        sim.dt = 0.0035
    else:
        _rebind_whfast(sim, whfast_dt)

    E0 = sim.energy()
    L0 = np.array(sim.angular_momentum())
    L0_norm = float(np.linalg.norm(L0))
    L_tot_hat = _unit(L0)

    t_grid = np.linspace(0.0, t_end, n_out + 1)
    t_rec = np.empty(n_out + 1)
    ep_rec = np.empty(n_out + 1)
    ap_rec = np.empty(n_out + 1)
    qp_rec = np.empty(n_out + 1)
    wp_rec = np.empty(n_out + 1)
    lp_rec = np.empty(n_out + 1)
    ip_ref_rec = np.empty(n_out + 1)
    ip_tot_rec = np.empty(n_out + 1)
    ip_mut_rec = np.empty(n_out + 1)
    ec_rec = np.full(n_out + 1, np.nan)
    ac_rec = np.full(n_out + 1, np.nan)
    wc_rec = np.full(n_out + 1, np.nan)
    lc_rec = np.full(n_out + 1, np.nan)
    ic_mut_rec = np.full(n_out + 1, np.nan)

    max_dE = 0.0
    max_dL = 0.0
    escaped = False
    t_escape = float("nan")
    disrupt_reason = ""
    actual_n = 0

    for k, tk in enumerate(t_grid):
        if k > 0:
            try:
                sim.integrate(float(tk), exact_finish_time=0)
            except Exception as exc:
                escaped = True
                t_escape = sim.t
                disrupt_reason = f"integrator_error:{exc}"
                break

        E_now = sim.energy()
        L_now = np.array(sim.angular_momentum())
        if abs(E0) > 0:
            max_dE = max(max_dE, abs(E_now - E0) / abs(E0))
        if L0_norm > 0:
            max_dL = max(max_dL, float(np.linalg.norm(L_now - L0)) / L0_norm)

        m_cent, r_cent, v_cent = _bary_state([sim.particles[i] for i in range(n_central)])
        pp = sim.particles[p_idx]
        orb_p = _osculating_elements_rel(
            np.array([pp.x, pp.y, pp.z]) - r_cent,
            np.array([pp.vx, pp.vy, pp.vz]) - v_cent,
            G_ASTRO * (m_cent + pp.m),
        )

        ep = float(orb_p["e"])
        ap = float(orb_p["a"])
        qp = float(orb_p["q"])
        hp_hat = orb_p["h_hat"]
        t_rec[k] = sim.t
        ep_rec[k] = ep
        ap_rec[k] = ap
        qp_rec[k] = qp
        wp_rec[k] = float(orb_p["varpi"])
        lp_rec[k] = float(orb_p["lam"])
        ip_ref_rec[k] = math.degrees(float(orb_p["inc"]))
        ip_tot_rec[k] = math.degrees(math.acos(max(-1.0, min(1.0, float(np.dot(hp_hat, L_tot_hat))))))

        if out_idx is not None:
            pout = sim.particles[out_idx]
            inner_list = [sim.particles[i] for i in range(out_idx)]
            m_in, r_in, v_in = _bary_state(inner_list)
            orb_o = _osculating_elements_rel(
                np.array([pout.x, pout.y, pout.z]) - r_in,
                np.array([pout.vx, pout.vy, pout.vz]) - v_in,
                G_ASTRO * (m_in + pout.m),
            )
            ho_hat = orb_o["h_hat"]
            ip_mut_rec[k] = math.degrees(math.acos(max(-1.0, min(1.0, float(np.dot(hp_hat, ho_hat))))))
        else:
            ho_hat = np.array([0.0, 0.0, 1.0])
            ip_mut_rec[k] = ip_ref_rec[k]

        if c_idx is not None:
            pc = sim.particles[c_idx]
            orb_c = _osculating_elements_rel(
                np.array([pc.x, pc.y, pc.z]) - r_cent,
                np.array([pc.vx, pc.vy, pc.vz]) - v_cent,
                G_ASTRO * (m_cent + pc.m),
            )
            ec_rec[k] = float(orb_c["e"])
            ac_rec[k] = float(orb_c["a"])
            wc_rec[k] = float(orb_c["varpi"])
            lc_rec[k] = float(orb_c["lam"])
            hc_hat = orb_c["h_hat"]
            ic_mut_rec[k] = math.degrees(math.acos(max(-1.0, min(1.0, float(np.dot(hc_hat, ho_hat))))))

        actual_n = k + 1

        # Escape / disruption stop criteria
        bad_p = (not math.isfinite(ep)) or ep >= 0.99 or ap <= 0.0 or ap > 20.0 * a_p or qp < (1.2 * a_b if is_binary else 0.01)
        bad_c = False
        if c_idx is not None:
            ec = ec_rec[k]
            ac = ac_rec[k]
            bad_c = (not math.isfinite(ec)) or ec >= 0.99 or ac <= 0.0 or ac > 10.0 * a_p
        if bad_p or bad_c:
            escaped = True
            t_escape = sim.t
            disrupt_reason = "target_disrupted" if bad_p else "companion_disrupted"
            break

    t_rec = t_rec[:actual_n]
    ep_rec = ep_rec[:actual_n]
    ap_rec = ap_rec[:actual_n]
    qp_rec = qp_rec[:actual_n]
    wp_rec = wp_rec[:actual_n]
    lp_rec = lp_rec[:actual_n]
    ip_ref_rec = ip_ref_rec[:actual_n]
    ip_tot_rec = ip_tot_rec[:actual_n]
    ip_mut_rec = ip_mut_rec[:actual_n]
    ec_rec = ec_rec[:actual_n]
    ac_rec = ac_rec[:actual_n]
    wc_rec = wc_rec[:actual_n]
    lc_rec = lc_rec[:actual_n]
    ic_mut_rec = ic_mut_rec[:actual_n]

    # Measure secular apsidal precession rate via zero-padded Hann-windowed FFT of nonsingular e_p*exp(i*varpi_p)
    if actual_n >= 10:
        wp_unw = np.unwrap(wp_rec)
        wdot_p_meas = float(np.polyfit(t_rec, wp_unw, 1)[0])
        z_p = ep_rec * np.exp(1j * wp_rec)
        dt_s = float(np.median(np.diff(t_rec)))
        win_h = np.hanning(len(z_p))
        n_fft = max(16384, 16 * len(z_p))
        freqs = np.fft.fftfreq(n_fft, d=dt_s) * 2.0 * math.pi
        spec = np.abs(np.fft.fft((z_p - np.mean(z_p)) * win_h, n=n_fft))
        dom_freq_p = float(freqs[int(np.argmax(spec))])
    else:
        wdot_p_meas = float("nan")
        dom_freq_p = float("nan")

    # Secular / MMR angle diagnostics when companion is present
    dvarpi_amp_deg = float("nan")
    phi21_amp_deg = float("nan")
    phi31_amp_deg = float("nan")
    if has_comp and actual_n >= 20:
        dw = np.arctan2(np.sin(wp_rec - wc_rec), np.cos(wp_rec - wc_rec))
        c_dw = math.atan2(float(np.mean(np.sin(dw))), float(np.mean(np.cos(dw))))
        dvarpi_amp_deg = float(np.degrees(np.max(np.abs(np.arctan2(np.sin(dw - c_dw), np.cos(dw - c_dw))))))
        p21 = 2.0 * lp_rec - lc_rec - wp_rec
        c21 = math.atan2(float(np.mean(np.sin(p21))), float(np.mean(np.cos(p21))))
        phi21_amp_deg = float(np.degrees(np.max(np.abs(np.arctan2(np.sin(p21 - c21), np.cos(p21 - c21))))))
        p31 = 3.0 * lp_rec - lc_rec - 2.0 * wp_rec
        c31 = math.atan2(float(np.mean(np.sin(p31))), float(np.mean(np.cos(p31))))
        phi31_amp_deg = float(np.degrees(np.max(np.abs(np.arctan2(np.sin(p31 - c31), np.cos(p31 - c31))))))

    # Angular momentum ratios (near-circular nominal)
    L_c = m_c * math.sqrt(a_c) if has_comp else 0.0
    L_p = m_p * math.sqrt(a_p) if m_p > 0 else 0.0
    L_out = m_out * math.sqrt(a_out * (1.0 - e_out0**2)) if has_outer else 0.0

    res = {
        "system_type": system_type,
        "a_b": a_b if is_binary else 0.0,
        "a_c": a_c if has_comp else 0.0,
        "m_c": m_c if has_comp else 0.0,
        "m_p": m_p,
        "has_outer": has_outer,
        "e_out0": e_out0,
        "i_out_deg": i_out_deg,
        "phase_deg": phase_deg,
        "t_end_target": t_end,
        "t_end_actual": float(t_rec[-1]) if actual_n > 0 else 0.0,
        "e_p_max": float(np.max(ep_rec)) if actual_n > 0 else float("nan"),
        "e_p_final": float(ep_rec[-1]) if actual_n > 0 else float("nan"),
        "q_p_min": float(np.min(qp_rec)) if actual_n > 0 else float("nan"),
        "max_da_p_frac": float(np.max(np.abs(ap_rec - a_p) / a_p)) if actual_n > 0 else float("nan"),
        "i_p_ref_max_deg": float(np.max(ip_ref_rec)) if actual_n > 0 else float("nan"),
        "i_p_tot_max_deg": float(np.max(ip_tot_rec)) if actual_n > 0 else float("nan"),
        "i_p_mut_max_deg": float(np.max(ip_mut_rec)) if actual_n > 0 else float("nan"),
        "flipped_ref": bool(np.any(ip_ref_rec > 90.0)),
        "flipped_Ltot": bool(np.any(ip_tot_rec > 90.0)),
        "flipped_Lout": bool(np.any(ip_mut_rec > 90.0)),
        "e_c_max": float(np.nanmax(ec_rec)) if has_comp and actual_n > 0 else float("nan"),
        "i_c_mut_max_deg": float(np.nanmax(ic_mut_rec)) if has_comp and actual_n > 0 else float("nan"),
        "wdot_p_meas": wdot_p_meas,
        "dom_freq_p": dom_freq_p,
        "dvarpi_amp_deg": dvarpi_amp_deg,
        "phi21_amp_deg": phi21_amp_deg,
        "phi31_amp_deg": phi31_amp_deg,
        "Lc_over_Lp": (L_c / L_p) if (has_comp and L_p > 0) else float("nan"),
        "Lc_over_Lout": (L_c / L_out) if (has_comp and L_out > 0) else float("nan"),
        "escaped": escaped,
        "t_escape": t_escape,
        "disrupt_reason": disrupt_reason,
        "near_circular_005": bool((not escaped) and float(np.max(ep_rec)) < 0.05),
        "near_circular_010": bool((not escaped) and float(np.max(ep_rec)) < 0.10),
        "remains_bound": bool(not escaped),
        "finite_time_survived": bool((not escaped) and (float(np.max(np.abs(ap_rec - a_p) / a_p)) < 0.20)),
        "max_dE_rel": max_dE,
        "max_dL_rel": max_dL,
        "wall_sec": time.perf_counter() - t0_wall,
    }
    if return_timeseries:
        res["timeseries"] = {
            "t_yr": t_rec, "e_p": ep_rec, "a_p": ap_rec, "q_p": qp_rec,
            "varpi_p": wp_rec, "i_p_ref": ip_ref_rec, "i_p_tot": ip_tot_rec, "i_p_mut": ip_mut_rec,
            "e_c": ec_rec, "a_c": ac_rec, "varpi_c": wc_rec, "i_c_mut": ic_mut_rec,
        }
    return res


def run_megno_point(
    group: str,  # 'single' or 'binary'
    a_b: float,
    e_b: float = 0.0,
    m1: float = 0.5,
    m2: float = 0.5,
    a_p: float = 1.0,
    e_p0: float = 0.02,
    m_p: float = 0.0,
    has_outer: bool = True,
    m_out: float = 0.01,
    a_out: float = 6.0,
    e_out0: float = 0.0,
    i_out_deg: float = 65.0,
    t_end: float = 60000.0,
    whfast_dt: float = 1e-3,
    n_check: int = 300,
    megno_seed: int = 12345,
) -> Dict[str, object]:
    """
    Compute REBOUND MEGNO chaos indicator <Y> alongside near-circularity, binding,
    and finite-time survival. Uses WHFast variational equations (for binary) or IAS15 (single).
    """
    t0_wall = time.perf_counter()
    sim = rebound.Simulation()
    sim.G = G_ASTRO
    is_binary = (group == "binary")

    if is_binary:
        sim.add(m=m1)
        sim.add(m=m2, a=a_b, e=e_b, inc=0.0, Omega=0.0, omega=0.0, f=0.0)
        sim.move_to_com()
        n_central = 2
    else:
        sim.add(m=m1 + m2)
        n_central = 1

    p_idx = sim.N
    sim.add(m=m_p, primary=sim.com(), a=a_p, e=e_p0, inc=0.0, Omega=0.0, omega=0.0, M=0.0)
    if has_outer:
        sim.add(m=m_out, primary=sim.com(), a=a_out, e=e_out0,
                inc=math.radians(i_out_deg), Omega=0.0, omega=0.0, M=0.0)
    sim.move_to_com()

    if is_binary:
        sim.integrator = "whfast"
        sim.integrator.safe_mode = 1
        sim.integrator.corrector = 0
        sim.dt = whfast_dt
    else:
        sim.integrator = "ias15"
        sim.integrator.epsilon = 1e-9

    sim.init_megno(seed=megno_seed)

    t_grid = np.linspace(0.0, t_end, n_check + 1)
    e_max = e_p0
    q_min = a_p * (1.0 - e_p0)
    max_da = 0.0
    escaped = False
    t_esc = float("nan")
    megno_val = 2.0

    for k in range(1, n_check + 1):
        try:
            sim.integrate(float(t_grid[k]), exact_finish_time=0)
        except Exception:
            escaped = True
            t_esc = sim.t
            megno_val = float("inf")
            break
        m_c, r_c, v_c = _bary_state([sim.particles[i] for i in range(n_central)])
        pp = sim.particles[p_idx]
        orb = _osculating_elements_rel(
            np.array([pp.x, pp.y, pp.z]) - r_c,
            np.array([pp.vx, pp.vy, pp.vz]) - v_c,
            G_ASTRO * (m_c + pp.m),
        )
        ep = float(orb["e"])
        ap = float(orb["a"])
        qp = float(orb["q"])
        if math.isfinite(ep):
            e_max = max(e_max, ep)
        if math.isfinite(qp):
            q_min = min(q_min, qp)
        if math.isfinite(ap) and ap > 0:
            max_da = max(max_da, abs(ap - a_p) / a_p)
        if (not math.isfinite(ep)) or ep >= 0.99 or ap <= 0.0 or ap > 20.0 * a_p or (is_binary and qp < 1.1 * a_b):
            escaped = True
            t_esc = sim.t
            try:
                megno_val = float(sim.megno())
            except Exception:
                megno_val = float("inf")
            break
        megno_val = float(sim.megno())

    return {
        "group": group,
        "a_b": a_b if is_binary else 0.0,
        "e_b": e_b,
        "i_out_deg": i_out_deg,
        "t_end_target": t_end,
        "t_end_actual": sim.t,
        "e_max": e_max,
        "q_min": q_min,
        "max_da_frac": max_da,
        "megno": megno_val,
        "chaotic_megno": bool(escaped or (not math.isfinite(megno_val)) or megno_val > 5.0),
        "near_circular_005": bool((not escaped) and e_max < 0.05),
        "near_circular_010": bool((not escaped) and e_max < 0.10),
        "remains_bound": bool(not escaped),
        "finite_time_survived": bool((not escaped) and max_da < 0.20),
        "escaped": escaped,
        "t_escape": t_esc,
        "wall_sec": time.perf_counter() - t0_wall,
    }


def run_dynamic_laplace_4body(
    a_b0: float,
    a_b_end: float,
    t_shrink: float,
    i_out_deg: float,
    m_p: float = 0.0,
    e_b0: float = 0.0,
    m1: float = 0.5,
    m2: float = 0.5,
    a_p0: float = 1.0,
    e_p0: float = 0.02,
    m_out: float = 0.01,
    a_out0: float = 6.0,
    whfast_dt: float = 5e-4,
    n_out: int = 400,
    kick_dt_yr: float = 20.0,
) -> Dict[str, object]:
    """Full 4-body dynamic binary shrinkage across Laplace transition (Module M2)."""
    t0_wall = time.perf_counter()
    tau_ab = t_shrink / math.log(a_b_end / a_b0)
    sim = rebound.Simulation()
    sim.G = G_ASTRO
    sim.add(m=m1)
    sim.add(m=m2, a=a_b0, e=e_b0, inc=0.0, Omega=0.0, omega=0.0, f=0.0)
    sim.move_to_com()
    sim.add(m=m_p, primary=sim.com(), a=a_p0, e=e_p0, inc=0.0, Omega=0.0, omega=0.0, M=0.0)
    sim.add(m=m_out, primary=sim.com(), a=a_out0, e=0.0, inc=math.radians(i_out_deg), Omega=0.0, omega=0.0, M=0.0)
    sim.move_to_com()
    _rebind_whfast(sim, whfast_dt)

    t_grid = np.linspace(0.0, t_shrink, n_out + 1)
    e_max = e_p0
    e_final = e_p0
    i_mut_min = i_out_deg
    i_mut_final = i_out_deg
    eb_max = e_b0
    escaped = False
    t_now = 0.0

    for k in range(1, n_out + 1):
        t_target = float(t_grid[k])
        n_sub = max(1, int(math.ceil((t_target - t_now) / kick_dt_yr)))
        dt_sub = (t_target - t_now) / n_sub
        for _ in range(n_sub):
            ab_now = a_b0 * math.exp(t_now / tau_ab)
            dt_now = min(whfast_dt, max(1.5e-4, 0.20 * (ab_now ** 1.5)))
            _apply_binary_homothety(sim, math.exp(0.5 * dt_sub / tau_ab))
            _rebind_whfast(sim, dt_now)
            sim.integrate(t_now + dt_sub, exact_finish_time=0)
            t_now = sim.t
            _apply_binary_homothety(sim, math.exp(0.5 * dt_sub / tau_ab))
            _rebind_whfast(sim, dt_now)

        p0, p1, pp, pout = sim.particles[0], sim.particles[1], sim.particles[2], sim.particles[3]
        m_c, r_c, v_c = _bary_state([p0, p1])
        orb_b = _osculating_elements_rel(
            np.array([p1.x - p0.x, p1.y - p0.y, p1.z - p0.z]),
            np.array([p1.vx - p0.vx, p1.vy - p0.vy, p1.vz - p0.vz]),
            G_ASTRO * (m1 + m2),
        )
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
        eb_max = max(eb_max, float(orb_b["e"]))
        imut = math.degrees(math.acos(max(-1.0, min(1.0, float(np.dot(orb_p["h_hat"], orb_o["h_hat"]))))))
        if (not math.isfinite(ep)) or ep >= 0.99 or ap <= 0.0 or ap > 10.0 * a_p0:
            escaped = True
            e_max = max(e_max, 0.99)
            break
        e_max = max(e_max, ep)
        e_final = ep
        i_mut_min = min(i_mut_min, imut)
        i_mut_final = imut

    return {
        "t_shrink_yr": t_shrink,
        "i_out_deg": i_out_deg,
        "m_p": m_p,
        "e_b0": e_b0,
        "e_max": e_max,
        "e_final": e_final,
        "eb_max": eb_max,
        "i_mut_min_deg": i_mut_min,
        "i_mut_final_deg": i_mut_final,
        "escaped": escaped,
        "wall_sec": time.perf_counter() - t0_wall,
    }
