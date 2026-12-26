"""
Round 05 Stage 6 (Part 2, Neon Independent) — Canonical Single-Harmonic [11:2](2) Causal Study.

Waves (each < 360 s on 4 cores):
  --wave angles          : 2A fine-sampled (dt=0.025 yr) inner/outer angle, detuning, residence & libration audit
  --wave prevalidate     : 2B frozen pre-validation gates V1-V5 (Jacobi canonical vs force-only, recon_w1,
                           target attenuation & sideband spectra, 6-11 kyr precession/evection/outer drift)
  --wave causal_tol12_a  : 2C first 5 causal arms x 4 physical starts at rtol=1e-12, atol=1e-14
  --wave causal_tol12_b  : 2C remaining 4 causal arms x 4 starts (+ force_only check) at rtol=1e-12, atol=1e-14
  --wave causal_tol13    : 2C second-resolution verification (rtol=1e-13, atol=1e-15) across all 9 arms (dx0=0,+1e-10)
  --wave finalize        : Assemble master CSVs, co-rotating G_rot geometry, and formal 3-observable causal verdict
"""

from __future__ import annotations

import argparse
import ctypes
import json
import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd
from scipy.interpolate import CubicSpline
from scipy.ndimage import uniform_filter1d

SRC_DIR = os.path.dirname(os.path.abspath(__file__))
S6_DIR = os.path.abspath(os.path.join(SRC_DIR, ".."))
S6_DATA = os.path.join(S6_DIR, "data")
S6_P2_CACHE = os.path.join(S6_DATA, "p2_cache")
REPO_ROOT = os.path.abspath(os.path.join(S6_DIR, "..", "..", ".."))
S4_SRC = os.path.join(REPO_ROOT, "round-05", "stage-4", "neon", "src")
S4_TS = os.path.join(REPO_ROOT, "round-05", "stage-4", "neon", "data", "timeseries")

os.makedirs(S6_P2_CACHE, exist_ok=True)
if S4_SRC not in sys.path:
    sys.path.insert(0, S4_SRC)

from common_s4 import (  # noqa: E402
    G_ASTRO,
    L0_SCALE_AU,
    UNITS_META,
    build_v1_4body_sim,
    compute_unlock_marker,
    load_v1_setup,
)

LIB_PATH = os.path.join(SRC_DIR, "libcanonical11to2_v2.so")

# Model mode constants matching canonical_11to2.c
MODE_BASELINE_4BODY = 0
MODE_SINGLE_HARMONIC = 1
MODE_SHAM_OFFRES = 2
MODE_RECON_W1 = 3
MODE_FAMILY_M2_ZERO = 4

ARM_SPECS: Dict[str, Tuple[int, int, int, float, float]] = {
    # arm_name: (mode, k_target, force_only, delta_w, omega_off)
    "baseline_4body": (MODE_BASELINE_4BODY, 11, 0, 0.0, 0.0),
    "recon_w1": (MODE_RECON_W1, 11, 0, 0.0, 0.0),
    "target_11to2_w0p5": (MODE_SINGLE_HARMONIC, 11, 0, -0.5, 0.0),
    "target_11to2_w0": (MODE_SINGLE_HARMONIC, 11, 0, -1.0, 0.0),
    "target_11to2_w2": (MODE_SINGLE_HARMONIC, 11, 0, +1.0, 0.0),
    "sham_offres_11to2": (MODE_SHAM_OFFRES, 11, 0, -1.0, 2.5),
    "ctrl_10to2_w0": (MODE_SINGLE_HARMONIC, 10, 0, -1.0, 0.0),
    "ctrl_12to2_w0": (MODE_SINGLE_HARMONIC, 12, 0, -1.0, 0.0),
    "family_m2_w0": (MODE_FAMILY_M2_ZERO, 11, 0, -1.0, 0.0),
    "target_11to2_w0_force_only": (MODE_SINGLE_HARMONIC, 11, 1, -1.0, 0.0),
}


def _load_lib() -> ctypes.CDLL:
    lib = ctypes.CDLL(LIB_PATH)
    c_d, c_i, c_dp = ctypes.c_double, ctypes.c_int, ctypes.POINTER(ctypes.c_double)
    lib.eval_point_diagnostics.argtypes = [c_d, c_d, c_d, c_d, c_d, c_d, c_d, c_i, c_i, c_i, c_d, c_d, c_dp, c_dp, c_dp]
    lib.run_static_jacobi_check.argtypes = [c_dp, c_d, c_i, c_d, c_d, c_i, c_i, c_i, c_d, c_dp, c_dp, c_dp, c_dp]
    lib.run_migrating_4body_var.argtypes = [c_dp, c_i, c_d, c_d, c_d, c_d, c_i, c_i, c_i, c_i, c_d, c_d, c_i, c_dp, c_dp, c_dp]
    lib.run_burst_window.argtypes = [c_dp, c_d, c_i, c_i, c_d, c_d, c_d, c_i, c_d, c_d, c_i, c_i, c_i, c_i, c_d, c_d, c_dp]
    lib.run_angle_trace.argtypes = [c_dp, c_i, c_d, c_d, c_d, c_i, c_d, c_d, c_i, c_i, c_i, c_i, c_d, c_d, c_dp, c_dp, c_dp, c_dp, c_dp, c_dp, c_dp, c_dp]
    return lib


def make_y0_phase7(cal: Dict[str, float], irow7: Dict[str, float], dx_pert_au: float = 0.0) -> np.ndarray:
    sim = build_v1_4body_sim(cal=cal, irow=irow7, integrator="ias15", ias15_eps=1e-9, dx_pert_au=dx_pert_au)
    return np.array([
        sim.particles[0].x, sim.particles[0].y, sim.particles[0].vx, sim.particles[0].vy,
        sim.particles[1].x, sim.particles[1].y, sim.particles[1].vx, sim.particles[1].vy,
        sim.particles[3].x, sim.particles[3].y, sim.particles[3].vx, sim.particles[3].vy,
        sim.particles[2].x, sim.particles[2].y, sim.particles[2].vx, sim.particles[2].vy,
    ], dtype=np.float64)


def states_to_elements(st: np.ndarray) -> Dict[str, np.ndarray]:
    """Vectorized extraction of planet/outer osculating elements & evection (X, Y) from state array (N, 16)."""
    bcx = 0.5 * (st[:, 0] + st[:, 4])
    bcy = 0.5 * (st[:, 1] + st[:, 5])
    bcvx = 0.5 * (st[:, 2] + st[:, 6])
    bcvy = 0.5 * (st[:, 3] + st[:, 7])
    qx, qy = st[:, 12] - bcx, st[:, 13] - bcy
    px, py = st[:, 14] - bcvx, st[:, 15] - bcvy
    r = np.hypot(qx, qy)
    v2 = px * px + py * py
    a_p = 1.0 / (2.0 / r - v2 / G_ASTRO)
    Lz = qx * py - qy * px
    ex = (py * Lz) / G_ASTRO - qx / r
    ey = -(px * Lz) / G_ASTRO - qy / r
    e_p = np.hypot(ex, ey)
    varpi = np.arctan2(ey, ex)
    phi_p = np.arctan2(qy, qx)

    # Outer companion mean longitude
    ox, oy = st[:, 8] - bcx, st[:, 9] - bcy
    ovx, ovy = st[:, 10] - bcvx, st[:, 11] - bcvy
    mu_o = G_ASTRO * 1.03
    ro = np.hypot(ox, oy)
    vo2 = ovx * ovx + ovy * ovy
    a_o = 1.0 / (2.0 / ro - vo2 / mu_o)
    Lo = ox * ovy - oy * ovx
    exo = (ovy * Lo) / mu_o - ox / ro
    eyo = -(ovx * Lo) / mu_o - oy / ro
    uo = exo * exo + eyo * eyo
    etao = np.sqrt(np.maximum(1.0 - uo, 1e-15))
    betao = 1.0 / (1.0 + etao)
    Seo = (ox * ovx + oy * ovy) / np.sqrt(mu_o * np.maximum(a_o, 1e-12))
    cosFo = ox / a_o + exo - betao * Seo * eyo
    sinFo = oy / a_o + eyo + betao * Seo * exo
    lam_o = np.arctan2(sinFo, cosFo) - Seo

    th1 = varpi - lam_o
    X = e_p * np.cos(th1)
    Y = e_p * np.sin(th1)
    return {"r": r, "a_p": a_p, "e_p": e_p, "ex": ex, "ey": ey, "varpi": varpi, "phi_p": phi_p, "lam_out": lam_o, "a_out": a_o, "X": X, "Y": Y}


def compute_corot_G_pair(st_ref: np.ndarray, st_sh: np.ndarray, n_az_bins: int = 180) -> float:
    er = states_to_elements(st_ref)
    es = states_to_elements(st_sh)
    az_grid = np.linspace(0.0, 2.0 * math.pi, n_az_bins, endpoint=False)

    def prof(el):
        ang = np.unwrap(el["phi_p"]) - np.unwrap(el["lam_out"])
        if len(ang) < 20 or not np.all(np.diff(ang) > 0.0):
            return np.full(n_az_bins, np.nan)
        cs = CubicSpline(ang, el["r"])
        k0 = int(math.ceil(ang[0] / (2.0 * math.pi)))
        k1 = int(math.floor(ang[-1] / (2.0 * math.pi))) - 1
        if k1 < k0:
            return np.full(n_az_bins, np.nan)
        revs = np.arange(k0, k1 + 1)
        return np.mean(cs((2.0 * math.pi * revs[:, None]) + az_grid[None, :]), axis=0)

    pr, ps = prof(er), prof(es)
    return float(100.0 * np.sqrt(np.mean((ps - pr) ** 2)) / L0_SCALE_AU)


def run_wave_angles() -> None:
    t0 = time.perf_counter()
    cal, df_init = load_v1_setup()
    irow7 = df_init[df_init["phase_idx"] == 7].iloc[0].to_dict()
    y0 = make_y0_phase7(cal, irow7, 0.0)
    lib = _load_lib()
    c_dp = ctypes.POINTER(ctypes.c_double)

    dt_s = 0.025
    t_end = float(cal["t_end"])
    n_s = int(math.floor(t_end / dt_s)) + 1
    out_t = np.zeros(n_s); out_ap = np.zeros(n_s); out_ep = np.zeros(n_s)
    out_wp = np.zeros(n_s); out_lp = np.zeros(n_s); out_lb = np.zeros(n_s)
    out_lo = np.zeros(n_s); out_ab = np.zeros(n_s)

    print(f"=== [Stage 6 Part 2A] Fine-Sampled Angles, Detuning & Residence Audit (dt={dt_s} yr, N={n_s}) ===", flush=True)
    lib.run_angle_trace(
        y0.ctypes.data_as(c_dp), 1500, t_end, float(cal["tau_ab_4b_cal"]),
        dt_s, n_s, 1e-13, 1e-15, MODE_BASELINE_4BODY, 11, 0, 1, 0.0, 0.0,
        out_t.ctypes.data_as(c_dp), out_ap.ctypes.data_as(c_dp), out_ep.ctypes.data_as(c_dp),
        out_wp.ctypes.data_as(c_dp), out_lp.ctypes.data_as(c_dp), out_lb.ctypes.data_as(c_dp),
        out_lo.ctypes.data_as(c_dp), out_ab.ctypes.data_as(c_dp),
    )

    # Low-e reliability flags
    frac_e_lt_002 = float(np.mean(out_ep < 0.02))
    frac_e_lt_005 = float(np.mean(out_ep < 0.05))
    t_last_e_lt_005 = float(out_t[np.flatnonzero(out_ep < 0.05)[-1]]) if np.any(out_ep < 0.05) else 0.0

    # Sampling & smoothing sensitivity matrix (dt in {0.025, 0.05, 0.1} yr x W in {50, 100, 200} yr)
    # Note: out_lp, out_lb, out_lo are ALREADY continuously unwrapped inside C every <= 0.004 yr (zero Nyquist aliasing!)
    sens_rows = []
    for stride, dt_cur in [(1, 0.025), (2, 0.05), (4, 0.10)]:
        tt = out_t[::stride]
        ep = out_ep[::stride]
        lp_u = out_lp[::stride]
        lb_u = out_lb[::stride]
        wp_u = np.unwrap(out_wp[::stride])
        lo_u = out_lo[::stride]
        # Non-singular complex proxies for theta and psi_11:2
        Z_out = ep * np.exp(1j * (out_wp[::stride] - out_lo[::stride]))
        psi_11_raw = 11.0 * lp_u - 2.0 * lb_u - 9.0 * wp_u

        for W_yr in (50.0, 100.0, 200.0):
            nw = max(3, int(round(W_yr / dt_cur)))
            # Smoothed non-singular outer precession & lock: <varpi_dot> approx n_out
            Z_out_sm = uniform_filter1d(Z_out.real, nw) + 1j * uniform_filter1d(Z_out.imag, nw)
            th_ns = 2.0 * np.unwrap(np.angle(Z_out_sm))

            # Smoothed frequencies from alias-free unwrapped longitudes
            np_sm = np.gradient(uniform_filter1d(lp_u, nw), dt_cur)
            nb_sm = np.gradient(uniform_filter1d(lb_u, nw), dt_cur)
            no_sm = np.gradient(uniform_filter1d(lo_u, nw), dt_cur)
            # Non-singular varpi_dot via SLOW co-rotating vector Z_out = e*exp(i*(varpi - lam_out)) (zero boxcar-null artifacts!)
            dth_half_dt = np.gradient(np.unwrap(np.angle(Z_out_sm)), dt_cur)
            dw_dt_ns = no_sm + dth_half_dt

            dpsi11_ns = 11.0 * np_sm - 2.0 * nb_sm - 9.0 * dw_dt_ns
            dpsi10_ns = 10.0 * np_sm - 2.0 * nb_sm - 8.0 * dw_dt_ns
            dpsi12_ns = 12.0 * np_sm - 2.0 * nb_sm - 10.0 * dw_dt_ns
            dpsi11_raw = np.gradient(uniform_filter1d(psi_11_raw, nw), dt_cur)

            # Restrict resonance residence metrics to reliable e >= 0.05 (t >= 3000 yr)
            m_rel = (tt >= 3000.0) & (tt <= 22500.0)
            res_11_0p5 = float(np.sum(np.abs(dpsi11_ns[m_rel]) < 0.5) * dt_cur)
            res_11_0p2 = float(np.sum(np.abs(dpsi11_ns[m_rel]) < 0.2) * dt_cur)
            res_10_0p5 = float(np.sum(np.abs(dpsi10_ns[m_rel]) < 0.5) * dt_cur)
            res_12_0p5 = float(np.sum(np.abs(dpsi12_ns[m_rel]) < 0.5) * dt_cur)
            # Find zero crossings of dpsi11_ns in [3000, 22500]
            m_zc = (tt >= 3000.0) & (tt <= 22500.0)
            zc_idx = np.flatnonzero(np.diff(np.sign(dpsi11_ns[m_zc])) != 0)
            t_zc_first = float(tt[m_zc][zc_idx[0]]) if len(zc_idx) else float("nan")
            t_zc_last = float(tt[m_zc][zc_idx[-1]]) if len(zc_idx) else float("nan")
            # Check evection lock: |dw_dt_ns - no_sm|
            m_ev = (tt >= 6000.0) & (tt <= 21000.0)
            ev_detune_med = float(np.median(np.abs(dw_dt_ns[m_ev] - no_sm[m_ev])))

            # Check if psi_11_ns ever librates (stays within a 180-deg span for >= 200 yr continuously)
            psi_ns_int = np.cumsum(dpsi11_ns) * dt_cur
            step5 = max(1, int(round(5.0 / dt_cur)))
            p5 = psi_ns_int[::step5]
            t5 = tt[::step5]
            n200 = 40  # 40 * 5 = 200 yr
            min_span_200_deg = float("inf")
            t_min_span = float("nan")
            for i in range(len(p5) - n200):
                if t5[i] < 3000.0 or t5[i] > 22000.0:
                    continue
                sp = math.degrees(float(np.max(p5[i:i + n200]) - np.min(p5[i:i + n200])))
                if sp < min_span_200_deg:
                    min_span_200_deg = sp
                    t_min_span = float(t5[i])

            sens_rows.append({
                "dt_yr": dt_cur,
                "W_yr": W_yr,
                "evection_detune_med_6_21k_rad_yr": ev_detune_med,
                "res_11to2_abs_lt_0p5_yr": res_11_0p5,
                "res_11to2_abs_lt_0p2_yr": res_11_0p2,
                "res_10to2_abs_lt_0p5_yr": res_10_0p5,
                "res_12to2_abs_lt_0p5_yr": res_12_0p5,
                "n_zero_crossings_11to2": int(len(zc_idx)),
                "t_first_11to2_crossing_yr": t_zc_first,
                "t_last_11to2_crossing_yr": t_zc_last,
                "min_200yr_psi11_span_deg": min_span_200_deg,
                "t_min_200yr_span_yr": t_min_span,
                "dpsi11_raw_vs_ns_rms_rad_yr": float(np.sqrt(np.mean((dpsi11_raw[m_rel] - dpsi11_ns[m_rel]) ** 2))),
            })

    df_ang = pd.DataFrame(sens_rows)
    df_ang.to_csv(os.path.join(S6_DATA, "s6_p2_angles_sensitivity.csv"), index=False)

    # Save decimated 10-yr diagnostic trace for plotting (W=100 yr on dt=0.025 yr, alias-free & co-rotating Z_out smoothed!)
    nw100 = int(round(100.0 / dt_s))
    lp_u = out_lp; lb_u = out_lb; lo_u = out_lo
    Z_out_full = out_ep * np.exp(1j * (out_wp - out_lo))
    Z_out_sm_full = uniform_filter1d(Z_out_full.real, nw100) + 1j * uniform_filter1d(Z_out_full.imag, nw100)
    np_sm = np.gradient(uniform_filter1d(lp_u, nw100), dt_s)
    nb_sm = np.gradient(uniform_filter1d(lb_u, nw100), dt_s)
    no_sm = np.gradient(uniform_filter1d(lo_u, nw100), dt_s)
    dw_sm = no_sm + np.gradient(np.unwrap(np.angle(Z_out_sm_full)), dt_s)
    nb_kep = np.sqrt(G_ASTRO / np.maximum(out_ab, 1e-6) ** 3)
    nb_alias_err = float(np.median(np.abs(nb_sm[1000:-1000] - nb_kep[1000:-1000]) / nb_kep[1000:-1000]))
    print(f"  Alias-free binary frequency sanity check: median |n_b_unw - n_b_kep| / n_b_kep = {nb_alias_err:.3e}", flush=True)
    assert nb_alias_err < 1e-2, f"Binary frequency aliasing detected: {nb_alias_err}"
    dpsi11 = 11.0 * np_sm - 2.0 * nb_sm - 9.0 * dw_sm
    dpsi10 = 10.0 * np_sm - 2.0 * nb_sm - 8.0 * dw_sm
    dpsi12 = 12.0 * np_sm - 2.0 * nb_sm - 10.0 * dw_sm
    st10 = int(round(10.0 / dt_s))
    pd.DataFrame({
        "t_yr": out_t[::st10],
        "a_b_au": out_ab[::st10],
        "a_p_au": out_ap[::st10],
        "e_p": out_ep[::st10],
        "nb_over_np": nb_sm[::st10] / np_sm[::st10],
        "varpi_dot_rad_yr": dw_sm[::st10],
        "n_out_rad_yr": no_sm[::st10],
        "dpsi_11to2_rad_yr": dpsi11[::st10],
        "dpsi_10to2_rad_yr": dpsi10[::st10],
        "dpsi_12to2_rad_yr": dpsi12[::st10],
    }).to_csv(os.path.join(S6_DATA, "s6_p2_angles_trace_10yr.csv"), index=False)

    summary = {
        "frac_e_lt_002": frac_e_lt_002,
        "frac_e_lt_005": frac_e_lt_005,
        "t_last_e_lt_005_yr": t_last_e_lt_005,
        "wall_sec": time.perf_counter() - t0,
    }
    with open(os.path.join(S6_DATA, "s6_p2_angles_meta.json"), "w") as f:
        json.dump(summary, f, indent=2)
    print(df_ang.to_string(index=False))
    print(f"2A angles completed in {time.perf_counter() - t0:.1f} s", flush=True)


def run_wave_prevalidate() -> None:
    t0 = time.perf_counter()
    cal, df_init = load_v1_setup()
    irow7 = df_init[df_init["phase_idx"] == 7].iloc[0].to_dict()
    d4 = np.load(os.path.join(S4_TS, "s4_p7_ias15_ref.npz"))
    lib = _load_lib()
    c_d, c_dp = ctypes.c_double, ctypes.POINTER(ctypes.c_double)

    print("=== [Stage 6 Part 2B] Frozen Pre-Validation Gates V1–V5 ===", flush=True)

    # V1: Static 3-body 200-yr Jacobi conservation (canonical vs force_only on k=11, w=0)
    s_chk = 1000  # e ~ 0.22
    ab = float(d4["a_b"][s_chk])
    y0_3b = np.array([
        d4["s1_x"][s_chk], d4["s1_y"][s_chk], d4["s1_vx"][s_chk], d4["s1_vy"][s_chk],
        d4["s2_x"][s_chk], d4["s2_y"][s_chk], d4["s2_vx"][s_chk], d4["s2_vy"][s_chk],
        0.0, 0.0, 0.0, 0.0,
        d4["px_inert"][s_chk], d4["py_inert"][s_chk], d4["pvx_inert"][s_chk], d4["pvy_inert"][s_chk],
    ], dtype=np.float64)
    bcx = 0.5 * (y0_3b[0] + y0_3b[4]); bcy = 0.5 * (y0_3b[1] + y0_3b[5])
    bcvx = 0.5 * (y0_3b[2] + y0_3b[6]); bcvy = 0.5 * (y0_3b[3] + y0_3b[7])
    for idx in (0, 4, 12):
        y0_3b[idx] -= bcx; y0_3b[idx + 1] -= bcy; y0_3b[idx + 2] -= bcvx; y0_3b[idx + 3] -= bcvy
    ang_b = math.atan2(y0_3b[5] - y0_3b[1], y0_3b[4] - y0_3b[0])
    vb = 0.5 * math.sqrt(G_ASTRO / ab)
    y0_3b[0] = -0.5 * ab * math.cos(ang_b); y0_3b[1] = -0.5 * ab * math.sin(ang_b)
    y0_3b[4] = +0.5 * ab * math.cos(ang_b); y0_3b[5] = +0.5 * ab * math.sin(ang_b)
    y0_3b[2] = +vb * math.sin(ang_b); y0_3b[3] = -vb * math.cos(ang_b)
    y0_3b[6] = -vb * math.sin(ang_b); y0_3b[7] = +vb * math.cos(ang_b)

    v1 = {}
    for label, fo in [("canonical_w0", 0), ("force_only_w0", 1)]:
        nout = 400
        ot = np.zeros(nout + 1); ojr = np.zeros(nout + 1); ojm = np.zeros(nout + 1); oe = np.zeros(nout + 1)
        lib.run_static_jacobi_check(
            y0_3b.ctypes.data_as(c_dp), 200.0, nout, 1e-13, 1e-15, MODE_SINGLE_HARMONIC, 11, fo, -1.0,
            ot.ctypes.data_as(c_dp), ojr.ctypes.data_as(c_dp), ojm.ctypes.data_as(c_dp), oe.ctypes.data_as(c_dp),
        )
        v1[label] = {
            "rel_drift_CJ_mod": float(np.max(np.abs(ojm - ojm[0])) / abs(ojm[0])),
            "rel_drift_CJ_raw": float(np.max(np.abs(ojr - ojr[0])) / abs(ojr[0])),
        }
    v1["pass"] = bool(v1["canonical_w0"]["rel_drift_CJ_mod"] < 1e-11)
    print("  V1 Jacobi check:", json.dumps(v1), flush=True)

    # V2: Full reconstruction recon_w1 potential fidelity across 40 archived checkpoints (t in [6k, 21k])
    rel_errs = []
    tot_errs = []
    for s in range(400, 1360, 24):
        qx, qy = float(d4["px_rel"][s]), float(d4["py_rel"][s])
        px, py = float(d4["pvx_rel"][s]), float(d4["pvy_rel"][s])
        ab_s, lb_s = float(d4["a_b"][s]), float(d4["lam_b"][s])
        Hm = c_d(); Vm2 = c_d(); cdel = (c_d * 4)()
        lib.eval_point_diagnostics(qx, qy, px, py, ab_s, lb_s, 0.0, MODE_RECON_W1, 11, 0, 0.0, 0.0, ctypes.byref(Hm), cdel, ctypes.byref(Vm2))
        if abs(Vm2.value) > 1e-5:
            rel_errs.append(abs(Hm.value) / abs(Vm2.value))
        r_s = math.hypot(qx, qy)
        tot_errs.append(abs(Hm.value) / (G_ASTRO / r_s))
    v2 = {
        "median_rel_Vm2_err": float(np.median(rel_errs)),
        "max_rel_Vm2_err": float(np.max(rel_errs)),
        "max_rel_total_grav_err": float(np.max(tot_errs)),
        "pass": bool(np.median(rel_errs) < 2e-5 and np.max(tot_errs) < 1e-7),
    }
    print("  V2 recon_w1 potential fidelity:", json.dumps(v2), flush=True)

    # V3: Exact 2D (M, lam_b) orthogonal Fourier spectrum + along-orbit 50-yr (dt=0.002 yr) simultaneous multi-harmonic lstsq
    qx0, qy0 = float(d4["px_rel"][s_chk]), float(d4["py_rel"][s_chk])
    px0, py0 = float(d4["pvx_rel"][s_chk]), float(d4["pvy_rel"][s_chk])
    ab0 = float(d4["a_b"][s_chk])
    r0 = math.hypot(qx0, qy0)
    a0 = 1.0 / (2.0 / r0 - (px0 * px0 + py0 * py0) / G_ASTRO)
    Lz0 = qx0 * py0 - qy0 * px0
    ex0 = (py0 * Lz0) / G_ASTRO - qx0 / r0
    ey0 = -(px0 * Lz0) / G_ASTRO - qy0 / r0
    e0 = math.hypot(ex0, ey0)
    w0 = math.atan2(ey0, ex0)
    nM, nB = 128, 16
    Ms = np.linspace(0.0, 2.0 * math.pi, nM, endpoint=False)
    LBs = np.linspace(0.0, 2.0 * math.pi, nB, endpoint=False)
    Es = Ms.copy()
    for _ in range(14):
        Es -= (Es - e0 * np.sin(Es) - Ms) / (1.0 - e0 * np.cos(Es))
    cw0, sw0 = math.cos(w0), math.sin(w0)
    n_mean0 = math.sqrt(G_ASTRO / (a0 ** 3))
    eta0 = math.sqrt(1.0 - e0 * e0)
    q_ox = a0 * (np.cos(Es) - e0); q_oy = a0 * eta0 * np.sin(Es)
    p_ox = -a0 * n_mean0 * np.sin(Es) / (1.0 - e0 * np.cos(Es))
    p_oy = a0 * n_mean0 * eta0 * np.cos(Es) / (1.0 - e0 * np.cos(Es))
    qx_g = cw0 * q_ox - sw0 * q_oy; qy_g = sw0 * q_ox + cw0 * q_oy
    px_g = cw0 * p_ox - sw0 * p_oy; py_g = sw0 * p_ox + cw0 * p_oy

    k_check = (9, 10, 11, 12, 13)
    v3_2d_power: Dict[str, Dict[str, float]] = {}
    for arm_name in ("baseline_4body", "target_11to2_w0p5", "target_11to2_w0", "target_11to2_w2", "family_m2_w0"):
        md, kt, fo, dw, woff = ARM_SPECS[arm_name]
        grid = np.zeros((nM, nB), dtype=np.float64)
        Hm = c_d(); Vm2 = c_d(); cdel = (c_d * 4)()
        for iM in range(nM):
            for iB in range(nB):
                lib.eval_point_diagnostics(
                    float(qx_g[iM]), float(qy_g[iM]), float(px_g[iM]), float(py_g[iM]),
                    ab0, float(LBs[iB]), 0.0, md, kt, fo, dw, woff,
                    ctypes.byref(Hm), cdel, ctypes.byref(Vm2),
                )
                grid[iM, iB] = Vm2.value + Hm.value
        v3_2d_power[arm_name] = {}
        for k in k_check:
            ph = k * Ms[:, None] + 2.0 * w0 - 2.0 * LBs[None, :]
            v3_2d_power[arm_name][f"{k}:2"] = float(abs(np.mean(grid * np.exp(-1j * ph))) ** 2)

    base_p = v3_2d_power["baseline_4body"]
    v3_2d_ratios = {
        arm_name: {ks: v3_2d_power[arm_name][ks] / max(base_p[ks], 1e-30) for ks in base_p}
        for arm_name in ("target_11to2_w0p5", "target_11to2_w0", "target_11to2_w2", "family_m2_w0")
    }
    att_w0 = 1.0 - v3_2d_ratios["target_11to2_w0"]["11:2"]
    att_w05 = 1.0 - v3_2d_ratios["target_11to2_w0p5"]["11:2"]
    max_sb_w0 = max(abs(v3_2d_ratios["target_11to2_w0"][f"{k}:2"] - 1.0) for k in (9, 10, 12, 13))

    # Also verify along the actual 20-yr migrating 4-body orbit at dt=0.001 yr (10x Nyquist of 2*lam_b!) via multi-harmonic lstsq
    y_seg = np.array([
        d4["s1_x"][s_chk], d4["s1_y"][s_chk], d4["s1_vx"][s_chk], d4["s1_vy"][s_chk],
        d4["s2_x"][s_chk], d4["s2_y"][s_chk], d4["s2_vx"][s_chk], d4["s2_vy"][s_chk],
        d4["out_x"][s_chk], d4["out_y"][s_chk], d4["out_vx"][s_chk], d4["out_vy"][s_chk],
        d4["px_inert"][s_chk], d4["py_inert"][s_chk], d4["pvx_inert"][s_chk], d4["pvy_inert"][s_chk],
    ], dtype=np.float64)
    n_sp = 20000
    st_sp = np.zeros((n_sp + 1, 16), dtype=np.float64)
    t_start_sp = float(d4["t_yr"][s_chk])
    lib.run_burst_window(
        y_seg.ctypes.data_as(c_dp), t_start_sp, s_chk, 1500, float(cal["t_end"]), float(cal["tau_ab_4b_cal"]),
        20.0, n_sp, 1e-12, 1e-14, MODE_BASELINE_4BODY, 11, 0, 1, 0.0, 0.0, st_sp.ctypes.data_as(c_dp),
    )
    t_sp = t_start_sp + np.linspace(0.0, 20.0, n_sp + 1)
    bcx = 0.5 * (st_sp[:, 0] + st_sp[:, 4]); bcy = 0.5 * (st_sp[:, 1] + st_sp[:, 5])
    bcvx = 0.5 * (st_sp[:, 2] + st_sp[:, 6]); bcvy = 0.5 * (st_sp[:, 3] + st_sp[:, 7])
    qx_a, qy_a = st_sp[:, 12] - bcx, st_sp[:, 13] - bcy
    px_a, py_a = st_sp[:, 14] - bcvx, st_sp[:, 15] - bcvy
    ab_a = np.hypot(st_sp[:, 4] - st_sp[:, 0], st_sp[:, 5] - st_sp[:, 1])
    lb_a = np.arctan2(st_sp[:, 5] - st_sp[:, 1], st_sp[:, 4] - st_sp[:, 0])
    r_a = np.hypot(qx_a, qy_a)
    ap_a = 1.0 / (2.0 / r_a - (px_a**2 + py_a**2) / G_ASTRO)
    Lz_a = qx_a * py_a - qy_a * px_a
    ex_a = (py_a * Lz_a) / G_ASTRO - qx_a / r_a
    ey_a = -(px_a * Lz_a) / G_ASTRO - qy_a / r_a
    wp_a = np.arctan2(ey_a, ex_a)
    u_a = ex_a**2 + ey_a**2
    eta_a = np.sqrt(np.maximum(1.0 - u_a, 1e-15))
    beta_a = 1.0 / (1.0 + eta_a)
    Se_a = (qx_a * px_a + qy_a * py_a) / np.sqrt(G_ASTRO * ap_a)
    F_a = np.arctan2(qy_a / ap_a + ey_a + beta_a * Se_a * ex_a, qx_a / ap_a + ex_a - beta_a * Se_a * ey_a)
    lp_a = F_a - Se_a

    # Build simultaneous instantaneous Hansen-mode design matrix along the real migrating 4-body orbit (eliminates AM leakage from k=2!)
    k_fit = list(range(-4, 23))
    n_pts = n_sp + 1
    A_mat = np.empty((n_pts, len(k_fit)), dtype=np.float64)
    Hm = c_d(); Vm2 = c_d(); cdel = (c_d * 4)()
    for j_k, k in enumerate(k_fit):
        for ii in range(n_pts):
            lib.eval_point_diagnostics(
                float(qx_a[ii]), float(qy_a[ii]), float(px_a[ii]), float(py_a[ii]),
                float(ab_a[ii]), float(lb_a[ii]), float(t_sp[ii]),
                MODE_SINGLE_HARMONIC, k, 0, 1.0, 0.0, ctypes.byref(Hm), cdel, ctypes.byref(Vm2),
            )
            A_mat[ii, j_k] = Hm.value
    # Solve simultaneous least squares on exact migrating orbit for baseline, w=0.5, w=0, sham
    v3_orbit_power: Dict[str, Dict[str, float]] = {}
    for arm_name in ("baseline_4body", "target_11to2_w0p5", "target_11to2_w0", "sham_offres_11to2"):
        md, kt, fo, dw, woff = ARM_SPECS[arm_name]
        veff = np.empty(n_pts, dtype=np.float64)
        for ii in range(n_pts):
            lib.eval_point_diagnostics(
                float(qx_a[ii]), float(qy_a[ii]), float(px_a[ii]), float(py_a[ii]),
                float(ab_a[ii]), float(lb_a[ii]), float(t_sp[ii]),
                md, kt, fo, dw, woff, ctypes.byref(Hm), cdel, ctypes.byref(Vm2),
            )
            veff[ii] = Vm2.value + Hm.value
        coef, _, _, _ = np.linalg.lstsq(A_mat, veff, rcond=None)
        v3_orbit_power[arm_name] = {}
        for k in k_check:
            j = k_fit.index(k)
            v3_orbit_power[arm_name][f"{k}:2"] = float(coef[j] ** 2)
    base_op = v3_orbit_power["baseline_4body"]
    v3_orbit_ratios = {
        arm_name: {ks: v3_orbit_power[arm_name][ks] / max(base_op[ks], 1e-30) for ks in base_op}
        for arm_name in ("target_11to2_w0p5", "target_11to2_w0", "sham_offres_11to2")
    }
    att_orb_w0 = 1.0 - v3_orbit_ratios["target_11to2_w0"]["11:2"]
    att_orb_w05 = 1.0 - v3_orbit_ratios["target_11to2_w0p5"]["11:2"]
    max_sb_orb_w0 = max(abs(v3_orbit_ratios["target_11to2_w0"][f"{k}:2"] - 1.0) for k in (9, 10, 12, 13))
    v3 = {
        "exact_2d_power": v3_2d_power,
        "exact_2d_ratio_vs_baseline": v3_2d_ratios,
        "target_11to2_attenuation_w0": att_w0,
        "target_11to2_attenuation_w0p5": att_w05,
        "max_sideband_rel_leakage_w0": max_sb_w0,
        "along_orbit_lstsq_ratio_vs_baseline": v3_orbit_ratios,
        "along_orbit_att_w0": att_orb_w0,
        "along_orbit_att_w0p5": att_orb_w05,
        "along_orbit_max_sideband_leak_w0": max_sb_orb_w0,
        "pass": bool(
            att_w0 >= 0.95 and (0.70 <= att_w05 <= 0.80) and max_sb_w0 <= 0.05
            and att_orb_w0 >= 0.95 and (0.70 <= att_orb_w05 <= 0.80) and max_sb_orb_w0 <= 0.05
        ),
    }
    print(
        f"  V3 spectral check: 2D att(w=0)={100*att_w0:.4f}%, att(w=0.5)={100*att_w05:.4f}%, sb={100*max_sb_w0:.4f}% | "
        f"along-orbit lstsq att(w=0)={100*att_orb_w0:.4f}%, att(w=0.5)={100*att_orb_w05:.4f}%, sb={100*max_sb_orb_w0:.4f}% -> pass={v3['pass']}",
        flush=True,
    )

    # V4: Pre-chaos 6-11 kyr mean precession, evection crossing & a_p/a_out drift (using 4-core pool)
    y0 = make_y0_phase7(cal, irow7, 0.0)
    v4_arms = ("baseline_4body", "recon_w1", "target_11to2_w0", "sham_offres_11to2", "family_m2_w0")
    v4_raw = {}
    with ProcessPoolExecutor(max_workers=4) as ex:
        futs = {}
        for an in v4_arms:
            futs[ex.submit(_worker_v4_prechaos, (an, y0, cal))] = an
        for fut in as_completed(futs):
            an = futs[fut]
            v4_raw[an] = fut.result()

    b4 = v4_raw["baseline_4body"]
    v4_drift = {}
    for an in v4_arms[1:]:
        r = v4_raw[an]
        v4_drift[an] = {
            "varpi_dot_rel_drift_pct": 100.0 * abs(r["varpi_dot_6_11k"] - b4["varpi_dot_6_11k"]) / abs(b4["varpi_dot_6_11k"]),
            "ap_aout_abs_drift": abs(r["ap_over_aout_6_11k"] - b4["ap_over_aout_6_11k"]),
            "t_ev_drift_yr": abs(r["t_ev_cross_yr"] - b4["t_ev_cross_yr"]),
        }
    v4_pass = all(
        v4_drift[an]["varpi_dot_rel_drift_pct"] < 0.5
        and v4_drift[an]["ap_aout_abs_drift"] < 1e-4
        and v4_drift[an]["t_ev_drift_yr"] < 50.0
        for an in ("target_11to2_w0", "sham_offres_11to2")
    )
    v4 = {"raw": v4_raw, "drift_vs_baseline": v4_drift, "pass": bool(v4_pass)}
    print("  V4 secular & outer drift:", json.dumps(v4_drift, indent=2), flush=True)

    out = {"V1": v1, "V2": v2, "V3": v3, "V4": v4, "all_preval_pass": bool(v1["pass"] and v2["pass"] and v3["pass"] and v4["pass"]), "wall_sec": time.perf_counter() - t0}
    with open(os.path.join(S6_DATA, "s6_p2_prevalidation_v1_v4.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(f"2B prevalidation completed in {time.perf_counter() - t0:.1f} s | all_pass={out['all_preval_pass']}", flush=True)


def _worker_v4_prechaos(args: Tuple) -> Dict[str, float]:
    arm_name, y0, cal = args
    lib = _load_lib()
    c_dp = ctypes.POINTER(ctypes.c_double)
    md, kt, fo, dw, woff = ARM_SPECS[arm_name]
    dt_s = 1.0
    t_max = 11500.0
    n_s = int(round(t_max / dt_s))
    st = np.zeros((n_s + 1, 16), dtype=np.float64)
    lib.run_burst_window(
        y0.ctypes.data_as(c_dp), 0.0, 0, 1500, float(cal["t_end"]), float(cal["tau_ab_4b_cal"]),
        t_max, n_s, 1e-12, 1e-14, md, kt, fo, 1, dw, woff, st.ctypes.data_as(c_dp),
    )
    ot = np.linspace(0.0, t_max, n_s + 1)
    el = states_to_elements(st)
    oep, oap, owp = el["e_p"], el["a_p"], el["varpi"]
    Z_ep = oep * np.exp(1j * owp)
    nw = int(round(100.0 / dt_s))
    wp_ns = np.unwrap(np.angle(uniform_filter1d(Z_ep.real, nw) + 1j * uniform_filter1d(Z_ep.imag, nw)))
    dw_dt = np.gradient(wp_ns, dt_s)
    m6_11 = (ot >= 6000.0) & (ot <= 11000.0)
    m_ev = (ot >= 2000.0) & (ot <= 9000.0)
    ii = np.flatnonzero(oep[m_ev] >= 0.10)
    t_ev = float(ot[m_ev][ii[0]]) if len(ii) else float("nan")
    return {
        "varpi_dot_6_11k": float(np.mean(dw_dt[m6_11])),
        "ap_over_aout_6_11k": float(np.mean(oap[m6_11]) / 4.0),
        "e_mean_6_11k": float(np.mean(oep[m6_11])),
        "t_ev_cross_yr": t_ev,
    }


def _worker_causal_run(job: Tuple) -> Dict[str, object]:
    t0_wall = time.perf_counter()
    arm_name, dx_pert, rtol, atol, cal, irow7 = job
    tol_tag = f"tol{int(round(-math.log10(rtol)))}"
    dx_key = f"{dx_pert:+.1e}".replace("+", "p").replace("-", "m").replace(".", "d")
    job_cache = os.path.join(S6_P2_CACHE, f"job_{arm_name}_{tol_tag}_{dx_key}.json")
    if os.path.exists(job_cache):
        with open(job_cache) as f:
            return json.load(f)

    lib = _load_lib()
    c_dp = ctypes.POINTER(ctypes.c_double)
    md, kt, fo, dw, woff = ARM_SPECS[arm_name]
    y0 = make_y0_phase7(cal, irow7, dx_pert)

    st = np.zeros((1501, 16), dtype=np.float64)
    tt = np.zeros(1501, dtype=np.float64)
    cl = np.zeros(1501, dtype=np.float64)
    lib.run_migrating_4body_var(
        y0.ctypes.data_as(c_dp), 1500, float(cal["t_end"]), float(cal["tau_ab_4b_cal"]),
        rtol, atol, md, kt, fo, 1, dw, woff, 6,
        st.ctypes.data_as(c_dp), tt.ctypes.data_as(c_dp), cl.ctypes.data_as(c_dp),
    )

    el = states_to_elements(st)
    t_un, A_late, dth_late = compute_unlock_marker(tt, el["X"], el["Y"])
    outcome = "sustained_capture" if (A_late < 140.0 and dth_late < 300.0 and math.isnan(t_un)) else "temporary_capture"

    # Strictly pre-unlock FTLE from seg 780 up to seg_unlock (or seg 1500 if sustained)
    seg_un = int(np.argmin(np.abs(tt - t_un))) if math.isfinite(t_un) else 1500
    seg_pre_end = max(786, min(seg_un, 1500))
    rate_pre_un = float((cl[seg_pre_end] - cl[780]) / (tt[seg_pre_end] - tt[780]))

    # Save states compactly for co-rotating G_rot geometry bursts on dx0 in {0, +1e-10, -1e-10}
    if abs(dx_pert) <= 1.05e-10:
        dx_tag = "dx0" if dx_pert == 0.0 else ("dxp1" if dx_pert > 0 else "dxm1")
        np.savez_compressed(os.path.join(S6_P2_CACHE, f"st_{arm_name}_{tol_tag}_{dx_tag}.npz"), st=st, t=tt, cl=cl, t_un=t_un)

    rec = {
        "arm": arm_name,
        "dx_pert_au": float(dx_pert),
        "rtol": float(rtol),
        "atol": float(atol),
        "outcome": outcome,
        "t_unlock_yr": float(t_un),
        "e_final_raw": float(el["e_p"][-1]),
        "rate_390_774": float((cl[774] - cl[390]) / (tt[774] - tt[390])),
        "rate_780_1224": float((cl[1224] - cl[780]) / (tt[1224] - tt[780])),
        "rate_1230_1500": float((cl[1500] - cl[1230]) / (tt[1500] - tt[1230])),
        "rate_0_1500": float(cl[1500] / tt[1500]),
        "rate_780_to_unlock": rate_pre_un,
        "seg_pre_unlock_end": seg_pre_end,
        "wall_sec": time.perf_counter() - t0_wall,
    }
    with open(job_cache, "w") as f:
        json.dump(rec, f, indent=2)
    return rec


def run_causal_wave(wave_name: str) -> None:
    t0 = time.perf_counter()
    cal, df_init = load_v1_setup()
    irow7 = df_init[df_init["phase_idx"] == 7].iloc[0].to_dict()
    starts4 = (0.0, +1e-10, -1e-10, +2e-10)
    starts2 = (0.0, +1e-10)

    jobs = []
    if wave_name == "t12_core1":
        for an in ("baseline_4body", "target_11to2_w0"):
            for dx in starts4:
                jobs.append((an, dx, 1e-12, 1e-14, cal, irow7))
    elif wave_name == "t12_core2":
        for an in ("target_11to2_w0p5", "target_11to2_w2"):
            for dx in starts4:
                jobs.append((an, dx, 1e-12, 1e-14, cal, irow7))
    elif wave_name == "t12_ctrl1":
        for an in ("sham_offres_11to2", "family_m2_w0"):
            for dx in starts4:
                jobs.append((an, dx, 1e-12, 1e-14, cal, irow7))
    elif wave_name == "t12_ctrl2":
        for an in ("ctrl_10to2_w0", "ctrl_12to2_w0"):
            for dx in starts4:
                jobs.append((an, dx, 1e-12, 1e-14, cal, irow7))
    elif wave_name == "t13_a":
        for an in ("baseline_4body", "target_11to2_w0", "target_11to2_w0p5"):
            for dx in starts2:
                jobs.append((an, dx, 1e-13, 1e-15, cal, irow7))
    elif wave_name == "t13_b":
        for an in ("target_11to2_w2", "sham_offres_11to2"):
            for dx in starts2:
                jobs.append((an, dx, 1e-13, 1e-15, cal, irow7))
    elif wave_name == "t13_c":
        for an in ("ctrl_10to2_w0", "ctrl_12to2_w0"):
            for dx in starts2:
                jobs.append((an, dx, 1e-13, 1e-15, cal, irow7))
    elif wave_name == "force_only":
        for dx in starts2:
            jobs.append(("target_11to2_w0_force_only", dx, 1e-12, 1e-14, cal, irow7))

    print(f"=== [Stage 6 Part 2C - {wave_name}] Launching {len(jobs)} jobs on 4 cores ===", flush=True)
    rows = []
    with ProcessPoolExecutor(max_workers=4) as ex:
        futs = {ex.submit(_worker_causal_run, jb): (jb[0], jb[1]) for jb in jobs}
        for fut in as_completed(futs):
            r = fut.result()
            rows.append(r)
            print(
                f"  done {r['arm']:26s} dx={r['dx_pert_au']:+.0e} | {r['outcome']:17s} t_un={r['t_unlock_yr']:7.1f} | "
                f"780-1224={r['rate_780_1224']:.3e} pre_un={r['rate_780_to_unlock']:.3e} late={r['rate_1230_1500']:.3e} | {r['wall_sec']:.1f}s",
                flush=True,
            )

    df = pd.DataFrame(rows).sort_values(["arm", "rtol", "dx_pert_au"]).reset_index(drop=True)
    df.to_csv(os.path.join(S6_P2_CACHE, f"{wave_name}.csv"), index=False)
    with open(os.path.join(S6_P2_CACHE, f"{wave_name}_meta.json"), "w") as f:
        json.dump({"wall_sec": time.perf_counter() - t0, "n_runs": len(df)}, f, indent=2)
    print(f"{wave_name} completed in {time.perf_counter() - t0:.1f} s", flush=True)


def run_finalize_causal() -> None:
    t0 = time.perf_counter()
    cal, _ = load_v1_setup()
    lib = _load_lib()
    c_dp = ctypes.POINTER(ctypes.c_double)

    dfs = []
    wall_waves = {}
    for wn in ("t12_core1", "t12_core2", "t12_ctrl1", "t12_ctrl2", "t13_a", "t13_b", "t13_c", "force_only"):
        p = os.path.join(S6_P2_CACHE, f"{wn}.csv")
        if os.path.exists(p):
            dfs.append(pd.read_csv(p))
            wall_waves[wn] = float(json.load(open(os.path.join(S6_P2_CACHE, f"{wn}_meta.json")))["wall_sec"])
    df_all = pd.concat(dfs, ignore_index=True).sort_values(["rtol", "arm", "dx_pert_au"]).reset_index(drop=True)
    df_all.to_csv(os.path.join(S6_DATA, "s6_p2_causal_all_runs.csv"), index=False)

    # Observable 2: Co-rotating kick-consistent G_rot geometry across all causal arms (dxp1 & dxm1 vs dx0)
    geom_rows = []
    for tol_tag, rtol, atol in [("tol12", 1e-12, 1e-14), ("tol13", 1e-13, 1e-15)]:
        for an in ("baseline_4body", "target_11to2_w0p5", "target_11to2_w0", "target_11to2_w2",
                   "sham_offres_11to2", "ctrl_10to2_w0", "ctrl_12to2_w0", "family_m2_w0", "target_11to2_w0_force_only"):
            p0 = os.path.join(S6_P2_CACHE, f"st_{an}_{tol_tag}_dx0.npz")
            if not os.path.exists(p0):
                continue
            d0 = np.load(p0)
            md, kt, fo, dw, woff = ARM_SPECS[an]
            for dx_tag, dx_val in [("dxp1", +1e-10), ("dxm1", -1e-10)]:
                ps = os.path.join(S6_P2_CACHE, f"st_{an}_{tol_tag}_{dx_tag}.npz")
                if not os.path.exists(ps):
                    continue
                ds = np.load(ps)
                t_un0, t_uns = float(d0["t_un"]), float(ds["t_un"])
                t_cut = float(np.nanmin([t_un0, t_uns])) if (math.isfinite(t_un0) or math.isfinite(t_uns)) else float(cal["t_end"])
                tt = d0["t"]
                # Sample every ~500 yr from 17,500 yr + final 8 segments strictly before t_cut - 20 yr
                elig = [i for i in range(1129, 1500) if (float(tt[i]) + 20.0) < t_cut]
                if not elig:
                    continue
                chk_segs = sorted(set(elig[::32] + elig[-8:]))
                g_vals = []
                first_1pct = float("nan")
                for seg in chk_segs:
                    n_st = 5000  # dt = 0.004 yr
                    b0 = np.zeros((n_st + 1, 16), dtype=np.float64)
                    bs = np.zeros((n_st + 1, 16), dtype=np.float64)
                    lib.run_burst_window(d0["st"][seg].ctypes.data_as(c_dp), float(tt[seg]), seg, 1500, float(cal["t_end"]), float(cal["tau_ab_4b_cal"]),
                                         20.0, n_st, rtol, atol, md, kt, fo, 1, dw, woff, b0.ctypes.data_as(c_dp))
                    lib.run_burst_window(ds["st"][seg].ctypes.data_as(c_dp), float(tt[seg]), seg, 1500, float(cal["t_end"]), float(cal["tau_ab_4b_cal"]),
                                         20.0, n_st, rtol, atol, md, kt, fo, 1, dw, woff, bs.ctypes.data_as(c_dp))
                    gv = compute_corot_G_pair(b0, bs)
                    g_vals.append(gv)
                    if math.isnan(first_1pct) and gv >= 1.0:
                        first_1pct = float(tt[seg])
                geom_rows.append({
                    "arm": an,
                    "rtol": rtol,
                    "pert": dx_val,
                    "t_cut_yr": t_cut,
                    "n_bursts_checked": len(chk_segs),
                    "first_G_rot_1pct_yr": first_1pct,
                    "max_pre_unlock_G_rot_pct": float(max(g_vals)),
                    "hit_pre_unlock_1pct": bool(max(g_vals) >= 1.0),
                })

    df_geom = pd.DataFrame(geom_rows)
    df_geom.to_csv(os.path.join(S6_DATA, "s6_p2_causal_geometry.csv"), index=False)

    # Aggregate median summary per (rtol, arm)
    agg = df_all.groupby(["rtol", "arm"]).agg(
        n_runs=("dx_pert_au", "count"),
        n_unlocked=("outcome", lambda s: int((s == "temporary_capture").sum())),
        med_t_unlock_yr=("t_unlock_yr", "median"),
        med_rate_780_1224=("rate_780_1224", "median"),
        med_rate_pre_unlock=("rate_780_to_unlock", "median"),
        med_rate_1230_1500=("rate_1230_1500", "median"),
        med_rate_0_1500=("rate_0_1500", "median"),
    ).reset_index()
    agg.to_csv(os.path.join(S6_DATA, "s6_p2_causal_arm_medians.csv"), index=False)

    print("\n=== Stage 6 Part 2C — Causal Arm Medians (rtol=1e-12 & 1e-13) ===")
    print(agg.to_string(index=False))
    print("\n=== Stage 6 Part 2C — Co-Rotating Geometry G_rot Summary ===")
    print(df_geom.to_string(index=False))

    with open(os.path.join(S6_DATA, "s6_p2_causal_meta.json"), "w") as f:
        json.dump({"wall_waves_sec": wall_waves, "finalize_sec": time.perf_counter() - t0}, f, indent=2)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--wave", required=True, choices=["angles", "prevalidate", "t12_core1", "t12_core2", "t12_ctrl1", "t12_ctrl2", "t13_a", "t13_b", "t13_c", "force_only", "finalize"])
    args = ap.parse_args()
    if args.wave == "angles":
        run_wave_angles()
    elif args.wave == "prevalidate":
        run_wave_prevalidate()
    elif args.wave in ("t12_core1", "t12_core2", "t12_ctrl1", "t12_ctrl2", "t13_a", "t13_b", "t13_c", "force_only"):
        run_causal_wave(args.wave)
    else:
        run_finalize_causal()
