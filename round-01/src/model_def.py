"""
Unified physical model, reference frame, orbital element conversion,
and conserved-quantity diagnostics for the Circumbinary Orbit Study (Round 01).

Supported host models (group):
  - "single"    : Single central star (M = m_total)
  - "binary"    : Full resolved 2-star binary (m1, m2, a_b, e_b, lambda_b)
  - "binary_j2" : Hybrid N-body model replacing only the fast inner circular binary
                  with its exact time-averaged quadrupole (J2) potential
                  (J2 * R_ref^2 = 0.5 * eta * a_b^2), while integrating the inner
                  test planet and outer giant planet with full direct N-body (IAS15).

Units:
  Distance : AU
  Time     : yr
  Mass     : M_sun
  G        : 4 * pi^2 AU^3 yr^-2 M_sun^-1
"""

from __future__ import annotations

import math
from dataclasses import dataclass, asdict
from typing import Optional, Dict, Any, Tuple

import numpy as np
import rebound

G_ASTRO = 4.0 * np.pi**2  # AU^3 yr^-2 M_sun^-1


@dataclass
class RunConfig:
    run_id: str
    group: str  # "single", "binary", or "binary_j2"
    suite: str  # "baseline", "phase_pair", "binary_phase", "ab_sweep", "inc_sweep", "counterexample", "validation"
    # Central host parameters
    m_total: float = 1.0
    m1: float = 0.5
    m2: float = 0.5
    a_b: float = 0.1
    e_b: float = 0.0
    varpi_b_deg: float = 0.0
    lambda_b_deg: float = 0.0
    # Inner test planet (massless)
    a_p: float = 1.0
    e_p: float = 0.02
    i_p_deg: float = 0.0
    Omega_p_deg: float = 0.0
    varpi_p_deg: float = 0.0
    M_p_deg: float = 0.0
    # Outer giant planet
    has_outer: bool = True
    m_out: float = 0.01
    a_out: float = 6.0
    e_out: float = 0.0
    i_out_deg: float = 65.0
    Omega_out_deg: float = 0.0
    omega_out_deg: float = 0.0
    u_out_deg: float = 0.0
    # Integration control
    t_end: float = 60000.0
    n_out: int = 2400
    integrator: str = "ias15"  # "ias15" or "whfast"
    ias15_eps: float = 1e-9
    whfast_dt: float = 1e-3
    save_timeseries: bool = False
    high_cadence_end: float = 0.0
    high_cadence_n: int = 0
    note: str = ""

    def to_dict(self) -> Dict[str, Any]:
        return asdict(self)


def solve_kepler(M: float, e: float, tol: float = 1e-14, max_iter: int = 50) -> float:
    """Solve Kepler's equation E - e*sin(E) = M for eccentric anomaly E."""
    M = math.fmod(M, 2.0 * math.pi)
    if M < 0.0:
        M += 2.0 * math.pi
    E = M if e < 0.8 else math.pi
    for _ in range(max_iter):
        f = E - e * math.sin(E) - M
        fp = 1.0 - e * math.cos(E)
        dE = -f / fp
        E += dE
        if abs(dE) < tol:
            break
    return E


def elements_to_rv(
    mu: float,
    a: float,
    e: float,
    inc: float,
    Omega: float,
    omega: float,
    M: float,
) -> Tuple[np.ndarray, np.ndarray]:
    """
    Convert Keplerian elements (a, e, inc, Omega, omega, M) [radians]
    to relative Cartesian (r, v) in AU, AU/yr.
    For circular orbits (e == 0), set omega = 0 and M = argument of latitude u.
    """
    E = solve_kepler(M, e) if e > 0.0 else M
    cosE = math.cos(E)
    sinE = math.sin(E)
    sqrt1me2 = math.sqrt(max(0.0, 1.0 - e * e))

    x_pf = a * (cosE - e)
    y_pf = a * sqrt1me2 * sinE
    n = math.sqrt(mu / (a**3))
    edot = n / (1.0 - e * cosE)
    vx_pf = -a * sinE * edot
    vy_pf = a * sqrt1me2 * cosE * edot

    cO, sO = math.cos(Omega), math.sin(Omega)
    co, so = math.cos(omega), math.sin(omega)
    ci, si = math.cos(inc), math.sin(inc)

    Px = cO * co - sO * so * ci
    Py = sO * co + cO * so * ci
    Pz = so * si

    Qx = -cO * so - sO * co * ci
    Qy = -sO * so + cO * co * ci
    Qz = co * si

    r = np.array([x_pf * Px + y_pf * Qx, x_pf * Py + y_pf * Qy, x_pf * Pz + y_pf * Qz], dtype=float)
    v = np.array([vx_pf * Px + vy_pf * Qx, vx_pf * Py + vy_pf * Qy, vx_pf * Pz + vy_pf * Qz], dtype=float)
    return r, v


def rv_to_elements(r: np.ndarray, v: np.ndarray, mu: float) -> Dict[str, float]:
    """Compute barycentric osculating Keplerian elements from relative (r, v) and mu."""
    rmag = float(np.linalg.norm(r))
    v2 = float(np.dot(v, v))
    h_vec = np.cross(r, v)
    h_mag = float(np.linalg.norm(h_vec))
    energy = 0.5 * v2 - mu / rmag

    e_vec = np.cross(v, h_vec) / mu - r / rmag
    e = float(np.linalg.norm(e_vec))

    a = -mu / (2.0 * energy) if abs(energy) > 1e-15 else np.inf
    if a > 0.0 and e < 1.0:
        q = a * (1.0 - e)
    else:
        q = h_mag**2 / (mu * (1.0 + e))

    cos_i = np.clip(h_vec[2] / h_mag, -1.0, 1.0) if h_mag > 0 else 1.0
    inc = float(math.acos(cos_i))

    n_vec = np.array([-h_vec[1], h_vec[0], 0.0])
    n_mag = float(np.linalg.norm(n_vec))
    Omega = math.atan2(n_vec[1], n_vec[0]) % (2.0 * math.pi) if n_mag > 1e-14 else 0.0

    if e > 1e-14:
        if n_mag > 1e-14:
            cos_w = np.clip(np.dot(n_vec, e_vec) / (n_mag * e), -1.0, 1.0)
            omega = math.acos(cos_w)
            if e_vec[2] < 0.0:
                omega = 2.0 * math.pi - omega
        else:
            omega = math.atan2(e_vec[1], e_vec[0]) % (2.0 * math.pi)
        varpi = (Omega + omega) % (2.0 * math.pi)
    else:
        omega = 0.0
        varpi = 0.0

    return {
        "a": a,
        "e": e,
        "inc": inc,
        "Omega": Omega,
        "omega": omega,
        "varpi": varpi,
        "q": q,
        "r": rmag,
        "energy": energy,
        "h_mag": h_mag,
        "hx": float(h_vec[0]),
        "hy": float(h_vec[1]),
        "hz": float(h_vec[2]),
    }


def build_simulation(cfg: RunConfig) -> Tuple[rebound.Simulation, Dict[str, Any]]:
    """
    Construct a REBOUND simulation in unified inertial barycentric coordinates.

    Particles are ordered in strict hierarchical Jacobi order:
      - single / binary_j2: [central_star (0), test_planet m=0 (1), outer_planet (2, optional)]
      - binary            : [star1 (0), star2 (1), test_planet m=0 (2), outer_planet (3, optional)]
    Because test_planet has m = 0, it exerts zero gravitational force on all massive bodies
    while preserving exact hierarchical Jacobi coordinates for WHFast!
    """
    sim = rebound.Simulation()
    sim.G = G_ASTRO
    sim.units = ("yr", "AU", "Msun")
    sim.G = G_ASTRO

    idx: Dict[str, Any] = {}

    if cfg.group in ("single", "binary_j2"):
        m_central = cfg.m_total if cfg.group == "single" else (cfg.m1 + cfg.m2)
        sim.add(m=m_central, x=0.0, y=0.0, z=0.0, vx=0.0, vy=0.0, vz=0.0)
        idx["stars"] = [0]
    elif cfg.group == "binary":
        m_central = cfg.m1 + cfg.m2
        mu_bin = G_ASTRO * m_central
        omega_b = math.radians(cfg.varpi_b_deg) if cfg.e_b > 0.0 else 0.0
        M_b = math.radians(cfg.lambda_b_deg)
        r_rel, v_rel = elements_to_rv(mu_bin, cfg.a_b, cfg.e_b, 0.0, 0.0, omega_b, M_b)
        f1 = cfg.m2 / m_central
        f2 = cfg.m1 / m_central
        r1, v1 = f1 * r_rel, f1 * v_rel
        r2, v2 = -f2 * r_rel, -f2 * v_rel
        sim.add(m=cfg.m1, x=r1[0], y=r1[1], z=r1[2], vx=v1[0], vy=v1[1], vz=v1[2])
        sim.add(m=cfg.m2, x=r2[0], y=r2[1], z=r2[2], vx=v2[0], vy=v2[1], vz=v2[2])
        idx["stars"] = [0, 1]
    else:
        raise ValueError(f"Unknown group: {cfg.group}")

    # Add massless test planet in hierarchical Jacobi order (before outer planet)
    inc_p = math.radians(cfg.i_p_deg)
    Omega_p = math.radians(cfg.Omega_p_deg) if cfg.i_p_deg > 0.0 else 0.0
    omega_p = (math.radians(cfg.varpi_p_deg) - Omega_p) if cfg.e_p > 0.0 else 0.0
    M_p = math.radians(cfg.M_p_deg)
    rp, vp = elements_to_rv(G_ASTRO * m_central, cfg.a_p, cfg.e_p, inc_p, Omega_p, omega_p, M_p)
    sim.add(m=0.0, x=rp[0], y=rp[1], z=rp[2], vx=vp[0], vy=vp[1], vz=vp[2])
    idx["planet"] = len(sim.particles) - 1

    # Add outer giant planet
    if cfg.has_outer:
        mu_out = G_ASTRO * (m_central + cfg.m_out)
        inc_out = math.radians(cfg.i_out_deg)
        Omega_out = math.radians(cfg.Omega_out_deg)
        omega_out = math.radians(cfg.omega_out_deg) if cfg.e_out > 0.0 else 0.0
        M_out = math.radians(cfg.u_out_deg)
        rout, vout = elements_to_rv(mu_out, cfg.a_out, cfg.e_out, inc_out, Omega_out, omega_out, M_out)
        sim.add(m=cfg.m_out, x=rout[0], y=rout[1], z=rout[2], vx=vout[0], vy=vout[1], vz=vout[2])
        idx["outer"] = len(sim.particles) - 1
    else:
        idx["outer"] = None

    sim.move_to_com()

    # Optional exact time-averaged inner-binary quadrupole (J2) via native C reboundx
    if cfg.group == "binary_j2" and cfg.a_b > 0.0:
        import reboundx
        eta = (cfg.m1 * cfg.m2) / (m_central**2)
        # Equivalent oblate quadrupole moment of a circular binary: J2 * R_eq^2 = 0.5 * eta * a_b^2
        rebx = reboundx.Extras(sim)
        gh = rebx.load_force("gravitational_harmonics")
        rebx.add_force(gh)
        sim.particles[0].params["J2"] = 0.5 * eta * (cfg.a_b**2)
        sim.particles[0].params["R_eq"] = 1.0
        # Keep reference to rebx in idx dict to prevent garbage collection
        idx["rebx"] = rebx
        idx["j2_val"] = 0.5 * eta * (cfg.a_b**2)
    else:
        idx["j2_val"] = 0.0

    # Configure integrator (REBOUND 5.x API)
    if cfg.integrator == "ias15":
        sim.integrator = "ias15"
        sim.integrator.epsilon = cfg.ias15_eps
    elif cfg.integrator == "whfast":
        sim.integrator = "whfast"
        sim.dt = cfg.whfast_dt
        sim.integrator.safe_mode = 0
        sim.integrator.corrector = 11
    else:
        raise ValueError(f"Unsupported integrator: {cfg.integrator}")

    return sim, idx


def get_central_com(sim: rebound.Simulation, star_indices: list[int]) -> Tuple[np.ndarray, np.ndarray, float]:
    """Return position, velocity, and total mass of central star(s)."""
    m_tot = 0.0
    r_com = np.zeros(3)
    v_com = np.zeros(3)
    for k in star_indices:
        p = sim.particles[k]
        m_tot += p.m
        r_com += p.m * np.array([p.x, p.y, p.z])
        v_com += p.m * np.array([p.vx, p.vy, p.vz])
    return r_com / m_tot, v_com / m_tot, m_tot


def test_particle_jacobi_binary(sim: rebound.Simulation, idx: Dict[str, Any], n_b: float) -> float:
    """Exact Jacobi energy for circular binary + massless test particle (no outer planet)."""
    r_com, v_com, _ = get_central_com(sim, idx["stars"])
    pp = sim.particles[idx["planet"]]
    r = np.array([pp.x, pp.y, pp.z]) - r_com
    v = np.array([pp.vx, pp.vy, pp.vz]) - v_com
    s0 = sim.particles[idx["stars"][0]]
    s1 = sim.particles[idx["stars"][1]]
    r1 = np.linalg.norm(np.array([pp.x - s0.x, pp.y - s0.y, pp.z - s0.z]))
    r2 = np.linalg.norm(np.array([pp.x - s1.x, pp.y - s1.y, pp.z - s1.z]))
    hz = r[0] * v[1] - r[1] * v[0]
    return float(0.5 * np.dot(v, v) - n_b * hz - G_ASTRO * s0.m / r1 - G_ASTRO * s1.m / r2)


def test_particle_jacobi_outer(sim: rebound.Simulation, idx: Dict[str, Any]) -> float:
    """Exact 3D Jacobi energy for single star + circular outer planet + massless test particle."""
    s0 = sim.particles[idx["stars"][0]]
    po = sim.particles[idx["outer"]]
    pp = sim.particles[idx["planet"]]

    r_rel_out = np.array([po.x - s0.x, po.y - s0.y, po.z - s0.z])
    v_rel_out = np.array([po.vx - s0.vx, po.vy - s0.vy, po.vz - s0.vz])
    h_out = np.cross(r_rel_out, v_rel_out)
    r_out_mag = np.linalg.norm(r_rel_out)
    omega_vec = h_out / (r_out_mag**2)

    m_sys = s0.m + po.m
    r_sys = (s0.m * np.array([s0.x, s0.y, s0.z]) + po.m * np.array([po.x, po.y, po.z])) / m_sys
    v_sys = (s0.m * np.array([s0.vx, s0.vy, s0.vz]) + po.m * np.array([po.vx, po.vy, po.vz])) / m_sys

    r_p = np.array([pp.x, pp.y, pp.z]) - r_sys
    v_p = np.array([pp.vx, pp.vy, pp.vz]) - v_sys
    d_star = np.linalg.norm(np.array([pp.x - s0.x, pp.y - s0.y, pp.z - s0.z]))
    d_out = np.linalg.norm(np.array([pp.x - po.x, pp.y - po.y, pp.z - po.z]))

    return float(
        0.5 * np.dot(v_p, v_p)
        - np.dot(omega_vec, np.cross(r_p, v_p))
        - G_ASTRO * s0.m / d_star
        - G_ASTRO * po.m / d_out
    )


def compute_analytical_scales(cfg: RunConfig) -> Dict[str, float]:
    """Compute analytical timescales, Laplace radius, and Holman-Wiegert boundary."""
    M_b = cfg.m_total if cfg.group == "single" else (cfg.m1 + cfg.m2)
    eta = 0.0 if cfg.group == "single" else (cfg.m1 * cfg.m2) / (M_b**2)
    n_p = 2.0 * math.pi * math.sqrt(M_b / (cfg.a_p**3))
    P_p = 2.0 * math.pi / n_p

    if cfg.group in ("binary", "binary_j2") and cfg.a_b > 0:
        P_b = math.sqrt(cfg.a_b**3 / M_b)
        omega_bin = n_p * eta * (cfg.a_b / cfg.a_p) ** 2
        T_aps_bin = (2.0 * math.pi) / (0.75 * omega_bin) if omega_bin > 0 else np.inf
        mu_hw = min(cfg.m1, cfg.m2) / M_b
        eb = cfg.e_b
        ac_over_ab = (
            1.60
            + 5.10 * eb
            - 2.22 * eb**2
            + 4.12 * mu_hw
            - 4.27 * eb * mu_hw
            - 5.09 * mu_hw**2
            + 4.61 * eb**2 * mu_hw**2
        )
        a_crit_hw = ac_over_ab * cfg.a_b
    else:
        P_b = 0.0
        omega_bin = 0.0
        T_aps_bin = np.inf
        a_crit_hw = 0.0

    if cfg.has_outer:
        P_out = math.sqrt(cfg.a_out**3 / (M_b + cfg.m_out))
        omega_zlk = (
            n_p
            * (cfg.m_out / M_b)
            * (cfg.a_p / cfg.a_out) ** 3
            * (1.0 - cfg.e_out**2) ** (-1.5)
        )
        t_zlk = 1.0 / omega_zlk
        T_sec_out = (2.0 * math.pi) / (0.75 * omega_zlk)
        R_hill_out = cfg.a_out * (cfg.m_out / (3.0 * M_b)) ** (1.0 / 3.0)
        ratio_R = omega_bin / omega_zlk if omega_zlk > 0 else np.inf
        if cfg.group in ("binary", "binary_j2") and eta > 0 and cfg.a_b > 0:
            a_laplace = (
                (eta * M_b / cfg.m_out)
                * (cfg.a_b**2)
                * (cfg.a_out**3)
                * (1.0 - cfg.e_out**2) ** 1.5
            ) ** 0.2
        else:
            a_laplace = 0.0
    else:
        P_out = np.inf
        omega_zlk = 0.0
        t_zlk = np.inf
        T_sec_out = np.inf
        R_hill_out = 0.0
        ratio_R = np.inf if omega_bin > 0 else 0.0
        a_laplace = np.inf if omega_bin > 0 else 0.0

    return {
        "P_b_yr": P_b,
        "P_p_yr": P_p,
        "P_out_yr": P_out,
        "T_aps_bin_yr": T_aps_bin,
        "t_zlk_yr": t_zlk,
        "T_sec_out_yr": T_sec_out,
        "ratio_R": ratio_R,
        "a_laplace_au": a_laplace,
        "a_crit_hw_au": a_crit_hw,
        "R_hill_out_au": R_hill_out,
    }


def run_nbody(cfg: RunConfig) -> Tuple[Dict[str, Any], Optional[Dict[str, np.ndarray]]]:
    """Execute a single direct N-body integration and return summary + optional timeseries."""
    sim, idx = build_simulation(cfg)
    scales = compute_analytical_scales(cfg)
    M_c = cfg.m_total if cfg.group == "single" else (cfg.m1 + cfg.m2)
    mu_c = G_ASTRO * M_c

    E0_sys = sim.energy()
    L0_sys = np.array(sim.angular_momentum())
    L0_norm = float(np.linalg.norm(L0_sys))

    n_b = 2.0 * math.pi / scales["P_b_yr"] if scales["P_b_yr"] > 0 else 0.0
    use_binary_jacobi = (cfg.group == "binary") and (not cfg.has_outer) and (cfg.e_b == 0.0)
    use_outer_jacobi = (cfg.group == "single") and cfg.has_outer and (cfg.e_out == 0.0)
    use_kepler_inv = (cfg.group == "single") and (not cfg.has_outer)

    CJ0 = None
    if use_binary_jacobi:
        CJ0 = test_particle_jacobi_binary(sim, idx, n_b)
    elif use_outer_jacobi:
        CJ0 = test_particle_jacobi_outer(sim, idx)

    t_main = np.linspace(0.0, cfg.t_end, cfg.n_out + 1)
    if cfg.high_cadence_end > 0.0 and cfg.high_cadence_n > 0:
        t_hi = np.linspace(0.0, min(cfg.high_cadence_end, cfg.t_end), cfg.high_cadence_n + 1)
        times = np.unique(np.concatenate([t_hi, t_main]))
    else:
        times = t_main

    n_samples = len(times)
    ts_t = np.empty(n_samples)
    ts_a = np.empty(n_samples)
    ts_e = np.empty(n_samples)
    ts_q = np.empty(n_samples)
    ts_r = np.empty(n_samples)
    ts_i_ref = np.empty(n_samples)
    ts_i_bin = np.empty(n_samples)
    ts_i_mut = np.empty(n_samples)
    ts_d_star = np.empty(n_samples)
    ts_d_out = np.empty(n_samples)
    ts_tp_inv_err = np.zeros(n_samples)

    r_com0, v_com0, _ = get_central_com(sim, idx["stars"])
    pp0 = sim.particles[idx["planet"]]
    el0 = rv_to_elements(
        np.array([pp0.x, pp0.y, pp0.z]) - r_com0,
        np.array([pp0.vx, pp0.vy, pp0.vz]) - v_com0,
        mu_c,
    )
    Ep0 = el0["energy"]
    hp0 = el0["h_mag"]

    escaped = False
    t_escape = np.nan
    close_enc_star = False
    close_enc_outer = False
    status = "completed"
    actual_n = 0

    r_star_thresh = max(0.02, 1.5 * cfg.a_b) if cfg.group in ("binary", "binary_j2") else 0.02
    R_hill_out = scales["R_hill_out_au"]

    max_sys_dE = 0.0
    max_sys_dL = 0.0
    is_whfast = cfg.integrator == "whfast"

    for i, t_target in enumerate(times):
        if i > 0:
            try:
                if is_whfast:
                    sim.integrate(float(t_target), exact_finish_time=0)
                    sim.synchronize()
                else:
                    sim.integrate(float(t_target), exact_finish_time=1)
            except Exception as exc:
                status = f"integrator_error:{type(exc).__name__}"
                break

        r_com, v_com, _ = get_central_com(sim, idx["stars"])
        pp = sim.particles[idx["planet"]]
        r_rel = np.array([pp.x, pp.y, pp.z]) - r_com
        v_rel = np.array([pp.vx, pp.vy, pp.vz]) - v_com
        el = rv_to_elements(r_rel, v_rel, mu_c)

        d_stars = [
            float(
                np.linalg.norm(
                    np.array([pp.x - sim.particles[k].x, pp.y - sim.particles[k].y, pp.z - sim.particles[k].z])
                )
            )
            for k in idx["stars"]
        ]
        d_star_min_now = min(d_stars)

        if cfg.group == "binary":
            s0, s1 = sim.particles[idx["stars"][0]], sim.particles[idx["stars"][1]]
            rb = np.array([s0.x - s1.x, s0.y - s1.y, s0.z - s1.z])
            vb = np.array([s0.vx - s1.vx, s0.vy - s1.vy, s0.vz - s1.vz])
            hb = np.cross(rb, vb)
            hb_hat = hb / np.linalg.norm(hb)
        else:
            hb_hat = np.array([0.0, 0.0, 1.0])

        hp_vec = np.array([el["hx"], el["hy"], el["hz"]])
        hp_hat = hp_vec / el["h_mag"] if el["h_mag"] > 0 else np.array([0.0, 0.0, 1.0])
        i_bin_now = math.degrees(math.acos(float(np.clip(np.dot(hp_hat, hb_hat), -1.0, 1.0))))

        if cfg.has_outer:
            po = sim.particles[idx["outer"]]
            d_out_now = float(np.linalg.norm(np.array([pp.x - po.x, pp.y - po.y, pp.z - po.z])))
            ro_rel = np.array([po.x, po.y, po.z]) - r_com
            vo_rel = np.array([po.vx, po.vy, po.vz]) - v_com
            ho = np.cross(ro_rel, vo_rel)
            ho_hat = ho / np.linalg.norm(ho)
            i_mut_now = math.degrees(math.acos(float(np.clip(np.dot(hp_hat, ho_hat), -1.0, 1.0))))
        else:
            d_out_now = np.inf
            i_mut_now = np.nan

        if abs(E0_sys) > 0 and cfg.group != "binary_j2":
            max_sys_dE = max(max_sys_dE, abs((sim.energy() - E0_sys) / E0_sys))
        if L0_norm > 0 and cfg.group != "binary_j2":
            L_now = np.array(sim.angular_momentum())
            max_sys_dL = max(max_sys_dL, float(np.linalg.norm(L_now - L0_sys) / L0_norm))

        if use_kepler_inv:
            ts_tp_inv_err[i] = max(
                abs((el["energy"] - Ep0) / Ep0),
                abs((el["h_mag"] - hp0) / hp0),
            )
        elif use_binary_jacobi and CJ0 is not None:
            cj_now = test_particle_jacobi_binary(sim, idx, n_b)
            ts_tp_inv_err[i] = abs((cj_now - CJ0) / CJ0)
        elif use_outer_jacobi and CJ0 is not None:
            cj_now = test_particle_jacobi_outer(sim, idx)
            ts_tp_inv_err[i] = abs((cj_now - CJ0) / CJ0)
        else:
            ts_tp_inv_err[i] = np.nan

        ts_t[i] = sim.t
        ts_a[i] = el["a"]
        ts_e[i] = el["e"]
        ts_q[i] = el["q"]
        ts_r[i] = el["r"]
        ts_i_ref[i] = math.degrees(el["inc"])
        ts_i_bin[i] = i_bin_now
        ts_i_mut[i] = i_mut_now
        ts_d_star[i] = d_star_min_now
        ts_d_out[i] = d_out_now
        actual_n = i + 1

        if d_star_min_now < r_star_thresh:
            close_enc_star = True
        if cfg.has_outer and d_out_now < R_hill_out:
            close_enc_outer = True

        if el["energy"] >= 0.0 or el["e"] >= 1.0 or el["r"] > 50.0:
            escaped = True
            t_escape = float(sim.t)
            status = "escaped"
            break

    ts_t = ts_t[:actual_n]
    ts_a = ts_a[:actual_n]
    ts_e = ts_e[:actual_n]
    ts_q = ts_q[:actual_n]
    ts_r = ts_r[:actual_n]
    ts_i_ref = ts_i_ref[:actual_n]
    ts_i_bin = ts_i_bin[:actual_n]
    ts_i_mut = ts_i_mut[:actual_n]
    ts_d_star = ts_d_star[:actual_n]
    ts_d_out = ts_d_out[:actual_n]
    ts_tp_inv_err = ts_tp_inv_err[:actual_n]

    if actual_n >= 10 and ts_t[-1] > 200.0:
        dt_unif = min(25.0, ts_t[-1] / 200.0)
        t_unif = np.arange(0.0, ts_t[-1] + 1e-9, dt_unif)
        e_unif = np.interp(t_unif, ts_t, ts_e)
        win = max(3, int(round(100.0 / dt_unif)))
        if win % 2 == 0:
            win += 1
        kernel = np.ones(win) / win
        pad = win // 2
        e_pad = np.pad(e_unif, (pad, pad), mode="edge")
        e_smooth_unif = np.convolve(e_pad, kernel, mode="valid")
        e_smooth_on_ts = np.interp(ts_t, t_unif, e_smooth_unif)
        short_resid = ts_e - e_smooth_on_ts
        e_smooth_max = float(np.max(e_smooth_unif))
        short_rms = float(np.sqrt(np.mean(short_resid**2)))
        short_peak = float(np.max(np.abs(short_resid)))
    else:
        e_smooth_on_ts = ts_e.copy()
        e_smooth_max = float(np.max(ts_e))
        short_rms = 0.0
        short_peak = 0.0

    bound_all = (not escaped) and (status == "completed")
    max_da_frac = float(np.max(np.abs(ts_a - cfg.a_p) / cfg.a_p)) if bound_all else np.inf
    e_max = float(np.max(ts_e))
    e_med = float(np.median(ts_e))
    e_mean = float(np.mean(ts_e))
    q_min_osc = float(np.min(ts_q))
    r_min_phys = float(np.min(ts_r))
    d_star_min = float(np.min(ts_d_star))
    d_out_min = float(np.min(ts_d_out)) if cfg.has_outer else np.inf

    is_near_circular_010 = bound_all and (e_max < 0.10)
    is_near_circular_005 = bound_all and (e_max < 0.05)
    is_bound = bound_all
    is_dynamically_stable = (
        bound_all
        and (not close_enc_star)
        and (not close_enc_outer)
        and (max_da_frac < 0.05)
    )

    tp_inv_max_err = (
        float(np.nanmax(ts_tp_inv_err))
        if np.any(np.isfinite(ts_tp_inv_err))
        else np.nan
    )

    summary = {
        "run_id": cfg.run_id,
        "group": cfg.group,
        "suite": cfg.suite,
        "a_b": cfg.a_b if cfg.group in ("binary", "binary_j2") else 0.0,
        "e_b": cfg.e_b if cfg.group in ("binary", "binary_j2") else 0.0,
        "m1": cfg.m1 if cfg.group in ("binary", "binary_j2") else cfg.m_total,
        "m2": cfg.m2 if cfg.group in ("binary", "binary_j2") else 0.0,
        "lambda_b_deg": cfg.lambda_b_deg if cfg.group == "binary" else np.nan,
        "a_p": cfg.a_p,
        "e_p0": cfg.e_p,
        "i_p0_deg": cfg.i_p_deg,
        "varpi_p0_deg": cfg.varpi_p_deg,
        "M_p0_deg": cfg.M_p_deg,
        "has_outer": cfg.has_outer,
        "m_out": cfg.m_out if cfg.has_outer else 0.0,
        "a_out": cfg.a_out if cfg.has_outer else np.nan,
        "e_out0": cfg.e_out if cfg.has_outer else np.nan,
        "i_out0_deg": cfg.i_out_deg if cfg.has_outer else np.nan,
        "u_out0_deg": cfg.u_out_deg if cfg.has_outer else np.nan,
        "t_end_target": cfg.t_end,
        "t_end_actual": float(ts_t[-1]),
        "integrator": cfg.integrator,
        "ias15_eps": cfg.ias15_eps if cfg.integrator == "ias15" else np.nan,
        "whfast_dt": cfg.whfast_dt if cfg.integrator == "whfast" else np.nan,
        "status": status,
        "e_max": e_max,
        "e_smooth_max": e_smooth_max,
        "e_median": e_med,
        "e_mean": e_mean,
        "e_short_rms": short_rms,
        "e_short_peak": short_peak,
        "q_min_osc_au": q_min_osc,
        "r_min_phys_au": r_min_phys,
        "d_star_min_au": d_star_min,
        "d_out_min_au": d_out_min,
        "i_ref_max_deg": float(np.max(ts_i_ref)),
        "i_bin_max_deg": float(np.max(ts_i_bin)),
        "i_mut_min_deg": float(np.nanmin(ts_i_mut)) if cfg.has_outer else np.nan,
        "i_mut_max_deg": float(np.nanmax(ts_i_mut)) if cfg.has_outer else np.nan,
        "max_da_frac": max_da_frac,
        "escaped": escaped,
        "t_escape_yr": t_escape,
        "close_enc_star": close_enc_star,
        "close_enc_outer": close_enc_outer,
        "near_circular_005": is_near_circular_005,
        "near_circular_010": is_near_circular_010,
        "remains_bound": is_bound,
        "dynamically_stable": is_dynamically_stable,
        "max_sys_dE_rel": max_sys_dE if cfg.group != "binary_j2" else np.nan,
        "max_sys_dL_rel": max_sys_dL if cfg.group != "binary_j2" else np.nan,
        "max_tp_inv_err_rel": tp_inv_max_err,
        "ratio_R_analytic": scales["ratio_R"],
        "a_laplace_au": scales["a_laplace_au"],
        "a_crit_hw_au": scales["a_crit_hw_au"],
        "note": cfg.note,
    }

    ts_data = None
    if cfg.save_timeseries:
        ts_data = {
            "t_yr": ts_t,
            "a_au": ts_a,
            "e_osc": ts_e,
            "e_smooth": e_smooth_on_ts,
            "q_osc_au": ts_q,
            "r_au": ts_r,
            "i_ref_deg": ts_i_ref,
            "i_bin_deg": ts_i_bin,
            "i_mut_deg": ts_i_mut,
            "d_star_au": ts_d_star,
            "d_out_au": ts_d_out,
            "tp_inv_err_rel": ts_tp_inv_err,
        }

    return summary, ts_data
