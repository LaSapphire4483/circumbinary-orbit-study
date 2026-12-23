"""
Unified N-body physical model for Round 02: Circumbinary Orbit Study.

Extends Round 01 (model_def.py) with:
  1. Arbitrary finite inner-planet mass m_p >= 0 (exact barycentric reduced-mass
     osculating elements, outer-planet and inner-binary eccentricity tracking,
     and total energy / angular momentum conservation).
  2. Smooth orbital migration (pure semi-major axis evolution without artificial
     eccentricity/inclination damping):
       - "planet": inner planet migration (tau_a < 0 inward, > 0 outward)
       - "outer" : outer companion migration (tau_a < 0 inward)
       - "binary": inner binary shrinkage (a_b(t) = a_b0 * exp(t / tau_ab))
     Implemented via native REBOUNDx `modify_orbits_forces` for IAS15 single/binary_j2,
     smooth J2(t) scaling for shrinking binary_j2, and exact barycentric Keplerian
     split-step homothety (r -> s*r, v -> s^(-1/2)*v) for full 4-body WHFast.
  3. Optional 1PN General Relativity effective potential (`gr_potential`, c = 63241.077 AU/yr).
  4. Evection-resonance critical angle tracking: theta_ev = 2*(varpi_p - lambda_out).

Units: AU, yr, M_sun, G = 4 * pi^2.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, asdict
from typing import Optional, Dict, Any, Tuple

import numpy as np
import rebound

G_ASTRO = 4.0 * np.pi**2  # AU^3 yr^-2 M_sun^-1
C_LIGHT_AU_YR = 63241.077  # speed of light in AU/yr


@dataclass
class RunConfigR2:
    run_id: str
    group: str  # "single", "binary", or "binary_j2"
    suite: str  # "finite_mass", "evection_mig", "laplace_mig", "ecc_binary", "gr_1pn", "long_300kyr", "validation"
    # Central host
    m_total: float = 1.0
    m1: float = 0.5
    m2: float = 0.5
    a_b: float = 0.10
    e_b: float = 0.0
    varpi_b_deg: float = 0.0
    lambda_b_deg: float = 0.0
    # Inner planet (massless or finite mass m_p >= 0)
    m_p: float = 0.0
    a_p: float = 1.0
    e_p: float = 0.02
    i_p_deg: float = 0.0
    Omega_p_deg: float = 0.0
    varpi_p_deg: float = 0.0
    M_p_deg: float = 0.0
    # Outer companion (planet, brown dwarf, or star)
    has_outer: bool = True
    m_out: float = 0.01
    a_out: float = 6.0
    e_out: float = 0.0
    i_out_deg: float = 65.0
    Omega_out_deg: float = 0.0
    omega_out_deg: float = 0.0
    u_out_deg: float = 0.0
    # Migration & GR controls
    mig_target: str = "none"   # "none", "planet", "outer", "binary"
    mig_tau_yr: float = 0.0    # exponential e-folding timescale (yr); <0 inward/shrink, >0 outward
    mig_dt_step: float = 2.0   # split-step interval (yr) for WHFast / J2(t) updates
    enable_gr: bool = False    # 1PN GR effective potential
    # Integration control
    t_end: float = 60000.0
    n_out: int = 2400
    integrator: str = "ias15"  # "ias15" or "whfast"
    ias15_eps: float = 1e-9
    whfast_dt: float = 1e-3
    save_timeseries: bool = False
    note: str = ""

    def to_dict(self) -> Dict[str, Any]:
        return asdict(self)


def solve_kepler(M: float, e: float, tol: float = 1e-14, max_iter: int = 50) -> float:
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

    # Mean longitude lambda = atan2(y, x) approximately for circular outer orbit,
    # or exact varpi + M for general orbit. For circular coplanar outer planet, atan2(y,x) == u!
    lon_xy = math.atan2(r[1], r[0]) % (2.0 * math.pi)

    return {
        "a": a,
        "e": e,
        "inc": inc,
        "Omega": Omega,
        "omega": omega,
        "varpi": varpi,
        "lon_xy": lon_xy,
        "q": q,
        "r": rmag,
        "energy": energy,
        "h_mag": h_mag,
        "hx": float(h_vec[0]),
        "hy": float(h_vec[1]),
        "hz": float(h_vec[2]),
    }


def get_group_com(sim: rebound.Simulation, indices: list[int]) -> Tuple[np.ndarray, np.ndarray, float]:
    m_tot = 0.0
    r_com = np.zeros(3)
    v_com = np.zeros(3)
    for k in indices:
        p = sim.particles[k]
        m_tot += p.m
        r_com += p.m * np.array([p.x, p.y, p.z])
        v_com += p.m * np.array([p.vx, p.vy, p.vz])
    return r_com / m_tot, v_com / m_tot, m_tot


def build_simulation_r2(cfg: RunConfigR2) -> Tuple[rebound.Simulation, Dict[str, Any]]:
    """
    Build REBOUND simulation in strict hierarchical Jacobi order:
      - single / binary_j2: [central_star (0), inner_planet (1), outer_companion (2, optional)]
      - binary            : [star1 (0), star2 (1), inner_planet (2), outer_companion (3, optional)]
    For finite m_p > 0:
      - Inner planet is placed on its exact two-body orbit relative to the central host COM
        (mu = G*(M_c + m_p)), then the inner subsystem [host + inner_planet] is shifted to its
        own COM before placing the outer companion relative to the [host + inner_planet] COM
        (mu = G*(M_c + m_p + m_out)). Finally sim.move_to_com() centers the whole system.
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

    # Add inner planet (m_p >= 0) relative to central host COM
    inc_p = math.radians(cfg.i_p_deg)
    Omega_p = math.radians(cfg.Omega_p_deg) if cfg.i_p_deg > 0.0 else 0.0
    omega_p = (math.radians(cfg.varpi_p_deg) - Omega_p) if cfg.e_p > 0.0 else 0.0
    M_p = math.radians(cfg.M_p_deg)
    mu_p = G_ASTRO * (m_central + cfg.m_p)
    rp, vp = elements_to_rv(mu_p, cfg.a_p, cfg.e_p, inc_p, Omega_p, omega_p, M_p)
    sim.add(m=cfg.m_p, x=rp[0], y=rp[1], z=rp[2], vx=vp[0], vy=vp[1], vz=vp[2])
    idx["planet"] = len(sim.particles) - 1

    # Shift inner subsystem [host + inner_planet] to its COM before adding outer companion
    sim.move_to_com()

    # Add outer companion relative to inner-subsystem COM (exact Jacobi hierarchy!)
    if cfg.has_outer:
        m_inner_tot = m_central + cfg.m_p
        mu_out = G_ASTRO * (m_inner_tot + cfg.m_out)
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

    # Configure REBOUNDx extensions (J2, GR, and/or IAS15 migration force)
    need_rebx = (
        (cfg.group == "binary_j2" and cfg.a_b > 0.0)
        or cfg.enable_gr
        or (cfg.mig_target in ("planet", "outer") and cfg.integrator == "ias15" and cfg.group in ("single", "binary_j2"))
    )
    if need_rebx:
        import reboundx
        rebx = reboundx.Extras(sim)
        idx["rebx"] = rebx

        if cfg.group == "binary_j2" and cfg.a_b > 0.0:
            eta = (cfg.m1 * cfg.m2) / (m_central**2)
            gh = rebx.load_force("gravitational_harmonics")
            rebx.add_force(gh)
            sim.particles[0].params["J2"] = 0.5 * eta * (cfg.a_b**2)
            sim.particles[0].params["R_eq"] = 1.0
            idx["eta"] = eta
            idx["j2_val"] = 0.5 * eta * (cfg.a_b**2)
        else:
            idx["eta"] = (cfg.m1 * cfg.m2) / (m_central**2) if cfg.group == "binary" else 0.0
            idx["j2_val"] = 0.0

        if cfg.enable_gr:
            gr = rebx.load_force("gr_potential")
            rebx.add_force(gr)
            gr.params["c"] = C_LIGHT_AU_YR

        # Use native C modify_orbits_forces when running IAS15 on single/binary_j2
        if cfg.mig_target in ("planet", "outer") and cfg.integrator == "ias15" and cfg.group in ("single", "binary_j2"):
            mof = rebx.load_force("modify_orbits_forces")
            rebx.add_force(mof)
            target_idx = idx["planet"] if cfg.mig_target == "planet" else idx["outer"]
            sim.particles[target_idx].params["tau_a"] = cfg.mig_tau_yr
            idx["mig_mode"] = "reboundx_force"
        else:
            idx["mig_mode"] = "split_step" if cfg.mig_target != "none" else "none"
    else:
        idx["eta"] = (cfg.m1 * cfg.m2) / (m_central**2) if cfg.group == "binary" else 0.0
        idx["j2_val"] = 0.0
        idx["mig_mode"] = "split_step" if cfg.mig_target != "none" else "none"

    # Configure integrator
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


def _apply_split_migration_step(
    sim: rebound.Simulation,
    idx: Dict[str, Any],
    cfg: RunConfigR2,
    dt_step: float,
    t_now: float,
) -> None:
    """
    Apply one exact split-step orbital scaling of duration dt_step:
      - binary_j2 + mig_target=="binary": update J2(t) = 0.5*eta*(a_b0*exp(t/tau))^2
      - binary + mig_target=="binary"   : exact Keplerian homothety on binary relative vector (r1-r2, v1-v2)
      - mig_target=="planet"            : exact Keplerian homothety on inner planet relative to host COM
      - mig_target=="outer"             : exact Keplerian homothety on outer companion relative to inner COM
    Keplerian homothety (r -> s*r, v -> s^(-1/2)*v) preserves e, i, Omega, omega, f identically!
    """
    if cfg.mig_tau_yr == 0.0:
        return

    if cfg.group == "binary_j2" and cfg.mig_target == "binary":
        ab_now = cfg.a_b * math.exp(t_now / cfg.mig_tau_yr)
        sim.particles[0].params["J2"] = 0.5 * idx["eta"] * (ab_now**2)
        return

    scale = math.exp(dt_step / cfg.mig_tau_yr)
    inv_sqrt = 1.0 / math.sqrt(scale)

    if cfg.mig_target == "binary" and cfg.group == "binary":
        p0, p1 = sim.particles[0], sim.particles[1]
        mt = p0.m + p1.m
        xc = (p0.m * p0.x + p1.m * p1.x) / mt
        yc = (p0.m * p0.y + p1.m * p1.y) / mt
        zc = (p0.m * p0.z + p1.m * p1.z) / mt
        vxc = (p0.m * p0.vx + p1.m * p1.vx) / mt
        vyc = (p0.m * p0.vy + p1.m * p1.vy) / mt
        vzc = (p0.m * p0.vz + p1.m * p1.vz) / mt
        for p in (p0, p1):
            p.x = xc + (p.x - xc) * scale
            p.y = yc + (p.y - yc) * scale
            p.z = zc + (p.z - zc) * scale
            p.vx = vxc + (p.vx - vxc) * inv_sqrt
            p.vy = vyc + (p.vy - vyc) * inv_sqrt
            p.vz = vzc + (p.vz - vzc) * inv_sqrt
    elif cfg.mig_target == "planet":
        rc, vc, _ = get_group_com(sim, idx["stars"])
        pp = sim.particles[idx["planet"]]
        pp.x = rc[0] + (pp.x - rc[0]) * scale
        pp.y = rc[1] + (pp.y - rc[1]) * scale
        pp.z = rc[2] + (pp.z - rc[2]) * scale
        pp.vx = vc[0] + (pp.vx - vc[0]) * inv_sqrt
        pp.vy = vc[1] + (pp.vy - vc[1]) * inv_sqrt
        pp.vz = vc[2] + (pp.vz - vc[2]) * inv_sqrt
    elif cfg.mig_target == "outer" and idx["outer"] is not None:
        inner_ids = idx["stars"] + [idx["planet"]]
        rc, vc, _ = get_group_com(sim, inner_ids)
        po = sim.particles[idx["outer"]]
        po.x = rc[0] + (po.x - rc[0]) * scale
        po.y = rc[1] + (po.y - rc[1]) * scale
        po.z = rc[2] + (po.z - rc[2]) * scale
        po.vx = vc[0] + (po.vx - vc[0]) * inv_sqrt
        po.vy = vc[1] + (po.vy - vc[1]) * inv_sqrt
        po.vz = vc[2] + (po.vz - vc[2]) * inv_sqrt

    sim.move_to_com()
    if cfg.integrator == "whfast":
        sim.integrator = "whfast"
        sim.integrator.safe_mode = 0
        sim.integrator.corrector = 11


def compute_smooth_ecc(t_arr: np.ndarray, e_arr: np.ndarray, window_yr: float = 100.0) -> Tuple[np.ndarray, float, float]:
    if len(t_arr) < 5:
        return e_arr.copy(), 0.0, 0.0
    dt_grid = float(np.median(np.diff(t_arr)))
    if dt_grid <= 0:
        return e_arr.copy(), 0.0, 0.0
    win_pts = max(3, int(round(window_yr / dt_grid)))
    if win_pts % 2 == 0:
        win_pts += 1
    if win_pts >= len(e_arr):
        smooth = np.full_like(e_arr, float(np.mean(e_arr)))
    else:
        pad = win_pts // 2
        padded = np.pad(e_arr, (pad, pad), mode="edge")
        kernel = np.ones(win_pts, dtype=float) / win_pts
        smooth = np.convolve(padded, kernel, mode="valid")
    resid = e_arr - smooth
    return smooth, float(np.sqrt(np.mean(resid**2))), float(np.max(np.abs(resid)))


def run_simulation_r2(cfg: RunConfigR2) -> Tuple[Dict[str, Any], Optional[Dict[str, np.ndarray]]]:
    import time
    t_wall0 = time.perf_counter()

    sim, idx = build_simulation_r2(cfg)
    times = np.linspace(0.0, cfg.t_end, cfg.n_out + 1)

    E0 = float(sim.energy())
    L0 = np.array(sim.angular_momentum(), dtype=float)
    L0_mag = float(np.linalg.norm(L0))

    m_central = cfg.m_total if cfg.group == "single" else (cfg.m1 + cfg.m2)
    mu_p_eff = G_ASTRO * (m_central + cfg.m_p)
    mu_out_eff = G_ASTRO * (m_central + cfg.m_p + cfg.m_out) if cfg.has_outer else 0.0
    mu_bin = G_ASTRO * m_central
    star_ids = idx["stars"]
    p_idx = idx["planet"]
    o_idx = idx["outer"]

    # Close encounter thresholds (same as Round 01)
    r_close_star = max(0.02, 1.5 * cfg.a_b) if cfg.group == "binary" else 0.02
    r_hill_out = cfg.a_out * (cfg.m_out / (3.0 * m_central)) ** (1.0 / 3.0) if cfg.has_outer else 0.0

    # Preallocate sample arrays
    n_pts = len(times)
    t_rec = np.empty(n_pts)
    a_rec = np.empty(n_pts)
    e_rec = np.empty(n_pts)
    q_rec = np.empty(n_pts)
    r_rec = np.empty(n_pts)
    iref_rec = np.empty(n_pts)
    ibin_rec = np.empty(n_pts)
    imut_rec = np.empty(n_pts)
    ab_rec = np.empty(n_pts)
    eb_rec = np.empty(n_pts)
    aout_rec = np.empty(n_pts)
    eout_rec = np.empty(n_pts)
    theta_ev_rec = np.empty(n_pts)

    max_sys_dE = 0.0
    max_sys_dL = 0.0
    d_star_min = np.inf
    d_out_min = np.inf
    escaped = False
    t_escape = np.nan
    close_enc_star = False
    close_enc_outer = False
    actual_n = 0

    use_split = (idx["mig_mode"] == "split_step")
    dt_mig = cfg.mig_dt_step if cfg.mig_dt_step > 0 else 2.0

    def sample_state(k: int) -> bool:
        nonlocal max_sys_dE, max_sys_dL, d_star_min, d_out_min
        nonlocal escaped, t_escape, close_enc_star, close_enc_outer
        if cfg.integrator == "whfast":
            sim.synchronize()

        r_com, v_com, _ = get_group_com(sim, star_ids)
        pp = sim.particles[p_idx]
        rp = np.array([pp.x, pp.y, pp.z]) - r_com
        vp = np.array([pp.vx, pp.vy, pp.vz]) - v_com
        el = rv_to_elements(rp, vp, mu_p_eff)

        t_rec[k] = sim.t
        a_rec[k] = el["a"]
        e_rec[k] = el["e"]
        q_rec[k] = el["q"]
        r_rec[k] = el["r"]
        iref_rec[k] = math.degrees(el["inc"])

        # Inner binary tracking
        if cfg.group == "binary":
            s0, s1 = sim.particles[0], sim.particles[1]
            rb = np.array([s0.x - s1.x, s0.y - s1.y, s0.z - s1.z])
            vb = np.array([s0.vx - s1.vx, s0.vy - s1.vy, s0.vz - s1.vz])
            elb = rv_to_elements(rb, vb, mu_bin)
            ab_rec[k] = elb["a"]
            eb_rec[k] = elb["e"]
            hb = np.array([elb["hx"], elb["hy"], elb["hz"]])
            hb_mag = elb["h_mag"]
            hp = np.array([el["hx"], el["hy"], el["hz"]])
            cos_ib = np.clip(np.dot(hp, hb) / (el["h_mag"] * hb_mag), -1.0, 1.0) if (el["h_mag"] > 0 and hb_mag > 0) else 1.0
            ibin_rec[k] = math.degrees(math.acos(cos_ib))
            # Min star distance
            for s in (s0, s1):
                ds = math.sqrt((pp.x - s.x)**2 + (pp.y - s.y)**2 + (pp.z - s.z)**2)
                if ds < d_star_min:
                    d_star_min = ds
        elif cfg.group == "binary_j2":
            ab_now = cfg.a_b * math.exp(sim.t / cfg.mig_tau_yr) if (cfg.mig_target == "binary" and cfg.mig_tau_yr != 0.0) else cfg.a_b
            ab_rec[k] = ab_now
            eb_rec[k] = 0.0
            ibin_rec[k] = iref_rec[k]
            if el["r"] < d_star_min:
                d_star_min = el["r"]
        else:
            ab_rec[k] = 0.0
            eb_rec[k] = 0.0
            ibin_rec[k] = iref_rec[k]
            if el["r"] < d_star_min:
                d_star_min = el["r"]

        # Outer companion tracking
        if o_idx is not None:
            po = sim.particles[o_idx]
            r_in_com, v_in_com, _ = get_group_com(sim, star_ids + [p_idx])
            ro = np.array([po.x, po.y, po.z]) - r_in_com
            vo = np.array([po.vx, po.vy, po.vz]) - v_in_com
            elo = rv_to_elements(ro, vo, mu_out_eff)
            aout_rec[k] = elo["a"]
            eout_rec[k] = elo["e"]
            ho = np.array([elo["hx"], elo["hy"], elo["hz"]])
            hp = np.array([el["hx"], el["hy"], el["hz"]])
            cos_im = np.clip(np.dot(hp, ho) / (el["h_mag"] * elo["h_mag"]), -1.0, 1.0) if (el["h_mag"] > 0 and elo["h_mag"] > 0) else 1.0
            imut_rec[k] = math.degrees(math.acos(cos_im))
            dout = math.sqrt((pp.x - po.x)**2 + (pp.y - po.y)**2 + (pp.z - po.z)**2)
            if dout < d_out_min:
                d_out_min = dout
            # Evection critical angle 2*(varpi_p - lambda_out) wrapped to [-180, 180]
            th = (2.0 * (el["varpi"] - elo["lon_xy"])) % (2.0 * math.pi)
            if th > math.pi:
                th -= 2.0 * math.pi
            theta_ev_rec[k] = math.degrees(th)
        else:
            aout_rec[k] = np.nan
            eout_rec[k] = np.nan
            imut_rec[k] = np.nan
            theta_ev_rec[k] = np.nan

        # Conserved quantities (meaningful when no external migration force)
        if cfg.mig_target == "none" and not cfg.enable_gr and cfg.group != "binary_j2":
            if abs(E0) > 1e-15:
                dE = abs((sim.energy() - E0) / E0)
                if dE > max_sys_dE:
                    max_sys_dE = dE
            if L0_mag > 1e-15:
                L_now = np.array(sim.angular_momentum(), dtype=float)
                dL = float(np.linalg.norm(L_now - L0)) / L0_mag
                if dL > max_sys_dL:
                    max_sys_dL = dL

        # Close encounter / escape checks
        r_close_now = max(0.02, 1.5 * ab_rec[k]) if cfg.group == "binary" else 0.02
        if d_star_min < r_close_now:
            close_enc_star = True
        if o_idx is not None:
            r_hill_now = aout_rec[k] * (cfg.m_out / (3.0 * m_central)) ** (1.0 / 3.0) if aout_rec[k] > 0 else r_hill_out
            if d_out_min < r_hill_now:
                close_enc_outer = True

        if (el["energy"] >= 0.0) or (el["e"] >= 1.0) or (el["r"] > 50.0):
            escaped = True
            t_escape = sim.t
            return True
        return False

    # Initial sample
    sample_state(0)
    actual_n = 1

    t_cur = 0.0
    for k in range(1, n_pts):
        t_target = float(times[k])
        if use_split:
            # Sub-step with split migration
            while t_cur < t_target - 1e-12:
                t_next = min(t_target, t_cur + dt_mig)
                dt_sub = t_next - t_cur
                if cfg.integrator == "whfast":
                    sim.integrate(t_next, exact_finish_time=0)
                    sim.synchronize()
                else:
                    sim.integrate(t_next)
                _apply_split_migration_step(sim, idx, cfg, dt_sub, sim.t)
                t_cur = t_next
        else:
            if cfg.integrator == "whfast":
                sim.integrate(t_target, exact_finish_time=0)
            else:
                sim.integrate(t_target)
            t_cur = t_target

        did_esc = sample_state(k)
        actual_n = k + 1
        if did_esc:
            break

    # Slice valid range
    t_rec = t_rec[:actual_n]
    a_rec = a_rec[:actual_n]
    e_rec = e_rec[:actual_n]
    q_rec = q_rec[:actual_n]
    r_rec = r_rec[:actual_n]
    iref_rec = iref_rec[:actual_n]
    ibin_rec = ibin_rec[:actual_n]
    imut_rec = imut_rec[:actual_n]
    ab_rec = ab_rec[:actual_n]
    eb_rec = eb_rec[:actual_n]
    aout_rec = aout_rec[:actual_n]
    eout_rec = eout_rec[:actual_n]
    theta_ev_rec = theta_ev_rec[:actual_n]

    e_smooth, e_short_rms, e_short_peak = compute_smooth_ecc(t_rec, e_rec, window_yr=100.0)
    e_max = float(np.max(e_rec))
    e_smooth_max = float(np.max(e_smooth))
    e_final = float(e_smooth[-1]) if len(e_smooth) > 0 else float(e_rec[-1])
    e_net_delta = e_final - cfg.e_p

    # Semi-major axis drift (meaningful for static planet; for migrating planet compare vs expected a_p(t))
    if cfg.mig_target == "planet" and cfg.mig_tau_yr != 0.0:
        a_expected = cfg.a_p * np.exp(t_rec / cfg.mig_tau_yr)
        max_da_frac = float(np.max(np.abs(a_rec - a_expected) / a_expected)) if not escaped else np.inf
    else:
        max_da_frac = float(np.max(np.abs(a_rec - cfg.a_p) / cfg.a_p)) if not escaped else np.inf

    # Evection capture diagnostic: significant net eccentricity growth (>0.08) + final e > 0.10
    evection_trapped = bool((cfg.suite == "evection_mig") and (not escaped) and (e_final > 0.10) and (e_net_delta > 0.08))

    remains_bound = not escaped
    near_circular_005 = bool(remains_bound and (e_max < 0.05))
    near_circular_010 = bool(remains_bound and (e_max < 0.10))
    dynamically_stable = bool(
        remains_bound
        and (not close_enc_star)
        and (not close_enc_outer)
        and (max_da_frac < 0.05)
    )

    eta = (cfg.m1 * cfg.m2) / (m_central**2) if cfg.group in ("binary", "binary_j2") else 0.0
    R_init = (eta * m_central / cfg.m_out) * (cfg.a_b**2 * cfg.a_out**3) / (cfg.a_p**5) if (cfg.has_outer and cfg.a_b > 0) else 0.0

    summary = {
        "run_id": cfg.run_id,
        "group": cfg.group,
        "suite": cfg.suite,
        "m1": cfg.m1,
        "m2": cfg.m2,
        "a_b0": cfg.a_b if cfg.group != "single" else 0.0,
        "e_b0": cfg.e_b if cfg.group == "binary" else 0.0,
        "m_p": cfg.m_p,
        "a_p0": cfg.a_p,
        "e_p0": cfg.e_p,
        "has_outer": cfg.has_outer,
        "m_out": cfg.m_out if cfg.has_outer else 0.0,
        "a_out0": cfg.a_out if cfg.has_outer else np.nan,
        "i_out0_deg": cfg.i_out_deg if cfg.has_outer else np.nan,
        "mig_target": cfg.mig_target,
        "mig_tau_yr": cfg.mig_tau_yr,
        "enable_gr": cfg.enable_gr,
        "t_end_target": cfg.t_end,
        "t_end_actual": float(t_rec[-1]),
        "integrator": cfg.integrator,
        "status": "escaped" if escaped else "completed",
        "e_max": e_max,
        "e_smooth_max": e_smooth_max,
        "e_final": e_final,
        "e_net_delta": e_net_delta,
        "e_short_rms": e_short_rms,
        "e_short_peak": e_short_peak,
        "q_min_osc_au": float(np.min(q_rec)),
        "r_min_phys_au": float(np.min(r_rec)),
        "d_star_min_au": float(d_star_min),
        "d_out_min_au": float(d_out_min),
        "i_ref_max_deg": float(np.max(iref_rec)),
        "i_bin_max_deg": float(np.max(ibin_rec)),
        "i_mut_min_deg": float(np.nanmin(imut_rec)) if cfg.has_outer else np.nan,
        "i_mut_max_deg": float(np.nanmax(imut_rec)) if cfg.has_outer else np.nan,
        "a_p_final": float(a_rec[-1]),
        "a_b_final": float(ab_rec[-1]),
        "a_out_final": float(aout_rec[-1]) if cfg.has_outer else np.nan,
        "e_bin_max": float(np.max(eb_rec)),
        "e_out_max": float(np.nanmax(eout_rec)) if cfg.has_outer else np.nan,
        "max_da_frac": max_da_frac,
        "R_init": R_init,
        "escaped": escaped,
        "t_escape_yr": t_escape,
        "close_enc_star": close_enc_star,
        "close_enc_outer": close_enc_outer,
        "evection_trapped": evection_trapped,
        "near_circular_005": near_circular_005,
        "near_circular_010": near_circular_010,
        "remains_bound": remains_bound,
        "dynamically_stable": dynamically_stable,
        "max_sys_dE_rel": max_sys_dE,
        "max_sys_dL_rel": max_sys_dL,
        "note": cfg.note,
        "wall_sec": time.perf_counter() - t_wall0,
    }

    ts = None
    if cfg.save_timeseries:
        ts = {
            "t_yr": t_rec,
            "a_osc": a_rec,
            "e_osc": e_rec,
            "e_smooth": e_smooth,
            "q_osc": q_rec,
            "r_phys": r_rec,
            "i_ref_deg": iref_rec,
            "i_bin_deg": ibin_rec,
            "i_mut_deg": imut_rec,
            "a_b": ab_rec,
            "e_b": eb_rec,
            "a_out": aout_rec,
            "e_out": eout_rec,
            "theta_ev_deg": theta_ev_rec,
        }

    return summary, ts
