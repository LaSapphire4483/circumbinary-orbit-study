"""
Round 03 Direction A (A1, A2) and Module M (M1, M2, M3) Experiment Driver:
  - A1: Matched-precession four-system comparison (A/B/C/D) across strong (S1) to weak
        moderate-Lc/Lp (S3, S4) regimes, m_p in {0, 1, 10} M_earth, e_out in {0, 0.3},
        with perturber-off free-precession calibration.
  - A2: Systematic combined-instability search (I_e and paired E_B,E_C<0.05 & E_D>0.20),
        mandatory perturber-off System D intrinsic-instability control, 4-phase repeatability,
        and FFT / MMR / secular angle diagnostics.
  - M1: Inner-edge 300 kyr direct WHFast runs (a_b = 0.022, 0.025, 0.030 AU) + full-window
        REBOUND MEGNO chaos map (60 kyr + 150 kyr boundary check).
  - M2: Dynamic Laplace critical inclination i_crit shifts (non-adiabatic shrinkage rate,
        finite planet mass, eccentric binary, 4-body mutual precession vs averaged ODE).
  - M3: Continuous outer eccentricity e_out in [0, 0.5] + double-eccentric binary coupling
        with explicit reference-axis orbital-flip diagnostics (z, L_out, L_tot).
"""

from __future__ import annotations

import argparse
import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd

# Allow importing Round 02 dynamic Laplace averaged ODE for M2 baseline comparison
BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
R2_SRC = os.path.join(BASE_DIR, "..", "round-02", "src")
if R2_SRC not in sys.path:
    sys.path.append(R2_SRC)

from evection_model import integrate_dynamic_laplace_secular  # noqa: E402
from model_r3 import (  # noqa: E402
    M_EARTH,
    M_JUP,
    run_dynamic_laplace_4body,
    run_four_system,
    run_megno_point,
)

DATA_DIR = os.path.join(BASE_DIR, "data")
TS_DIR = os.path.join(DATA_DIR, "timeseries")
os.makedirs(TS_DIR, exist_ok=True)

A1_REGIMES = [
    ("S1_strong", 0.100, 0.50, 0.0058129),
    ("S2_mid", 0.050, 0.50, 0.0014532),
    ("S3_weak_modL", 0.035, 0.60, 0.0003658),
    ("S4_edge_lowL", 0.025, 0.60, 0.0001866),
]


def _run_four_job(job: Dict[str, object]) -> Dict[str, object]:
    save_ts_name = job.pop("save_ts", None)
    meta = job.pop("meta", {})
    res = run_four_system(**job, return_timeseries=(save_ts_name is not None))
    if save_ts_name is not None and "timeseries" in res:
        ts = res.pop("timeseries")
        pd.DataFrame(ts).to_csv(os.path.join(TS_DIR, f"{save_ts_name}.csv"), index=False)
    res.update(meta)
    return res


def _binary_dt(a_b: float) -> float:
    """Symplectic WHFast timestep scaled to <= P_b/20 (with 11th-order corrector, dE < 1e-10)."""
    if a_b <= 0.0:
        return 5e-4
    pb = a_b ** 1.5
    return max(5e-4, min(pb / 20.0, 3.0e-3))


def run_a1() -> None:
    """A1: Perturber-off free precession calibration + matched-precession A/B/C/D comparison."""
    print("\n=== [Stage A1] Matched-precession calibration & four-system comparison ===", flush=True)
    t0 = time.perf_counter()

    # 1. Perturber-off calibration for B and C across S1..S4 and m_p in {0, 1, 10} M_earth
    cal_csv = os.path.join(DATA_DIR, "a1_precession_calibration.csv")
    if os.path.exists(cal_csv):
        df_cal = pd.read_csv(cal_csv)
        print(f"  Loaded existing {len(df_cal)} calibration rows from {cal_csv}.", flush=True)
    else:
        cal_jobs = []
        for rname, ab, ac, mc in A1_REGIMES:
            for mp_me in (0.0, 1.0, 10.0):
                t_cal = 10000.0 if ab >= 0.05 else 25000.0
                for st in ("B", "C"):
                    cal_jobs.append({
                        "system_type": st, "a_b": ab, "a_c": ac, "m_c": mc,
                        "m_p": mp_me * M_EARTH, "has_outer": False, "t_end": t_cal,
                        "n_out": 600, "whfast_dt": 5e-4,
                        "meta": {"regime": rname, "mp_Me": mp_me},
                    })
        cal_rows = []
        with ProcessPoolExecutor(max_workers=4) as ex:
            for fut in as_completed([ex.submit(_run_four_job, j) for j in cal_jobs]):
                cal_rows.append(fut.result())
        df_cal = pd.DataFrame(cal_rows).sort_values(["regime", "mp_Me", "system_type"]).reset_index(drop=True)
        df_cal.to_csv(cal_csv, index=False)

    print("  Perturber-off free-precession calibration (B vs C dom_freq_p):", flush=True)
    for rname, _, _, _ in A1_REGIMES:
        sub = df_cal[(df_cal["regime"] == rname) & (df_cal["mp_Me"] == 1.0)]
        wb = float(sub[sub["system_type"] == "B"]["dom_freq_p"].iloc[0])
        wc = float(sub[sub["system_type"] == "C"]["dom_freq_p"].iloc[0])
        mis = abs(wc - wb) / abs(wb)
        print(f"    {rname:14s}: B={wb:.5e}, C={wc:.5e}, mismatch={mis*100:.2f}%", flush=True)

    # 2. Full A/B/C/D comparison with outer perturber (e_out in {0.0, 0.3}, i_out=65 deg, 60 kyr)
    out_csv = os.path.join(DATA_DIR, "a1_four_system_matched.csv")
    existing_rows = []
    done_keys = set()
    if os.path.exists(out_csv):
        df_prev = pd.read_csv(out_csv)
        existing_rows = df_prev.to_dict("records")
        for r in existing_rows:
            done_keys.add((str(r["regime"]), float(r["e_out0"]), float(r["mp_Me"]), str(r["system_type"])))
        print(f"  Resuming A1: {len(done_keys)} runs already completed.", flush=True)

    jobs = []
    for mp_me in (0.0, 1.0, 10.0):
        for eout in (0.0, 0.3):
            if ("ALL_A", float(eout), float(mp_me), "A") in done_keys:
                continue
            jobs.append({
                "system_type": "A", "a_b": 0.0, "a_c": 0.0, "m_c": 0.0,
                "m_p": mp_me * M_EARTH, "has_outer": True, "e_out0": eout, "i_out_deg": 65.0,
                "t_end": 60000.0, "n_out": 800,
                "save_ts": f"A1_sysA_mp{int(mp_me)}_eout{eout}" if mp_me == 10.0 else None,
                "meta": {"regime": "ALL_A", "mp_Me": mp_me},
            })
    for rname, ab, ac, mc in A1_REGIMES:
        for mp_me in (0.0, 1.0, 10.0):
            for eout in (0.0, 0.3):
                for st in ("B", "C", "D"):
                    if (rname, float(eout), float(mp_me), st) in done_keys:
                        continue
                    save_ts = f"A1_{rname}_sys{st}_mp{int(mp_me)}_eout{eout}" if (mp_me == 10.0 and rname in ("S1_strong", "S3_weak_modL", "S4_edge_lowL")) else None
                    jobs.append({
                        "system_type": st, "a_b": ab, "a_c": ac, "m_c": mc,
                        "m_p": mp_me * M_EARTH, "has_outer": True, "e_out0": eout, "i_out_deg": 65.0,
                        "t_end": 60000.0, "n_out": 800, "whfast_dt": _binary_dt(ab),
                        "save_ts": save_ts,
                        "meta": {"regime": rname, "mp_Me": mp_me},
                    })
    rows = list(existing_rows)
    if jobs:
        print(f"  Running {len(jobs)} A1 four-system integrations across 4 workers...", flush=True)
        done = 0
        with ProcessPoolExecutor(max_workers=4) as ex:
            for fut in as_completed([ex.submit(_run_four_job, j) for j in jobs]):
                rows.append(fut.result())
                done += 1
                if done % 10 == 0 or done == len(jobs):
                    df_tmp = pd.DataFrame(rows).sort_values(["regime", "e_out0", "mp_Me", "system_type"]).reset_index(drop=True)
                    df_tmp.to_csv(out_csv, index=False)
                    print(f"    A1 progress: {done}/{len(jobs)} ({time.perf_counter()-t0:.1f}s)", flush=True)
    df_a1 = pd.DataFrame(rows).sort_values(["regime", "e_out0", "mp_Me", "system_type"]).reset_index(drop=True)
    df_a1.to_csv(out_csv, index=False)
    print(f"  Completed {len(df_a1)} A1 runs in {time.perf_counter()-t0:.1f}s", flush=True)

    # Print compact A1 comparison table
    for eout in (0.0, 0.3):
        print(f"\n  --- A1 Summary (e_out={eout}, i_out=65 deg, 60 kyr) ---", flush=True)
        for rname, _, _, _ in A1_REGIMES:
            for mp_me in (0.0, 1.0, 10.0):
                ea = float(df_a1[(df_a1["regime"] == "ALL_A") & (df_a1["e_out0"] == eout) & (df_a1["mp_Me"] == mp_me)]["e_p_max"].iloc[0])
                sub = df_a1[(df_a1["regime"] == rname) & (df_a1["e_out0"] == eout) & (df_a1["mp_Me"] == mp_me)]
                eb = float(sub[sub["system_type"] == "B"]["e_p_max"].iloc[0])
                ec = float(sub[sub["system_type"] == "C"]["e_p_max"].iloc[0])
                ed = float(sub[sub["system_type"] == "D"]["e_p_max"].iloc[0])
                ie = ed - eb - ec + ea
                print(f"    {rname:12s} mp={mp_me:2.0f}Me: E_A={ea:.4f} E_B={eb:.4f} E_C={ec:.4f} E_D={ed:.4f} | E_C-E_B={ec-eb:+.4f} | I_e={ie:+.4f}", flush=True)


def run_a2(do_scan: bool = True, do_verify: bool = True) -> None:
    """A2: Combined-instability grid search + mandatory perturber-off D & 4-phase verification."""
    print(f"\n=== [Stage A2] Combined-instability (scan={do_scan}, verify={do_verify}) ===", flush=True)
    t0 = time.perf_counter()
    scan_csv = os.path.join(DATA_DIR, "a2_combined_instability_scan.csv")

    ab_list = [0.06, 0.10, 0.14, 0.18]
    ac_list = [0.42, 0.48, 0.54, 0.60, 0.63, 0.68, 0.72]
    mc_mj_list = [0.3, 1.0, 3.0]

    unique_jobs = []
    for eout in (0.0, 0.3):
        unique_jobs.append({
            "system_type": "A", "a_b": 0.0, "a_c": 0.0, "m_c": 0.0,
            "m_p": 1.0 * M_EARTH, "has_outer": True, "e_out0": eout, "i_out_deg": 65.0,
            "t_end": 60000.0, "n_out": 600,
            "meta": {"key": f"A_eout{eout}", "mc_Mj": 0.0},
        })
    for ab in ab_list:
        for eout in ([0.0, 0.3] if ab == 0.10 else [0.0]):
            unique_jobs.append({
                "system_type": "B", "a_b": ab, "a_c": 0.0, "m_c": 0.0,
                "m_p": 1.0 * M_EARTH, "has_outer": True, "e_out0": eout, "i_out_deg": 65.0,
                "t_end": 60000.0, "n_out": 600, "whfast_dt": _binary_dt(ab),
                "meta": {"key": f"B_ab{ab}_eout{eout}", "mc_Mj": 0.0},
            })
    for ac in ac_list:
        for mc_mj in mc_mj_list:
            for eout in ([0.0, 0.3] if mc_mj == 1.0 else [0.0]):
                unique_jobs.append({
                    "system_type": "C", "a_b": 0.0, "a_c": ac, "m_c": mc_mj * M_JUP,
                    "m_p": 1.0 * M_EARTH, "has_outer": True, "e_out0": eout, "i_out_deg": 65.0,
                    "t_end": 60000.0, "n_out": 600,
                    "meta": {"key": f"C_ac{ac}_mc{mc_mj}_eout{eout}", "mc_Mj": mc_mj},
                })
    d_grid = []
    for ab in ab_list:
        for ac in ac_list:
            if ac <= 3.2 * ab:
                continue
            for mc_mj in mc_mj_list:
                eout_vals = [0.0, 0.3] if (ab == 0.10 and mc_mj == 1.0) else [0.0]
                for eout in eout_vals:
                    d_grid.append((ab, ac, mc_mj, eout))
                    unique_jobs.append({
                        "system_type": "D", "a_b": ab, "a_c": ac, "m_c": mc_mj * M_JUP,
                        "m_p": 1.0 * M_EARTH, "has_outer": True, "e_out0": eout, "i_out_deg": 65.0,
                        "t_end": 60000.0, "n_out": 600, "whfast_dt": _binary_dt(ab),
                        "meta": {"key": f"D_ab{ab}_ac{ac}_mc{mc_mj}_eout{eout}", "mc_Mj": mc_mj},
                    })

    if os.path.exists(scan_csv):
        df_scan = pd.read_csv(scan_csv)
        print(f"  Loaded existing A2 scan ({len(df_scan)} rows) from {scan_csv}.", flush=True)
    elif do_scan:
        raw_csv = os.path.join(DATA_DIR, "a2_raw_jobs.csv")
        res_map = {}
        if os.path.exists(raw_csv):
            df_raw_prev = pd.read_csv(raw_csv)
            for r in df_raw_prev.to_dict("records"):
                res_map[str(r["key"])] = r
            print(f"  Resuming A2 scan: {len(res_map)}/{len(unique_jobs)} raw runs loaded.", flush=True)
        todo_jobs = [j for j in unique_jobs if j["meta"]["key"] not in res_map]
        if todo_jobs:
            print(f"  Running {len(todo_jobs)} remaining A/B/C/D integrations for {len(d_grid)} paired grid points...", flush=True)
            with ProcessPoolExecutor(max_workers=4) as ex:
                futs = [ex.submit(_run_four_job, j) for j in todo_jobs]
                done = 0
                for fut in as_completed(futs):
                    r = fut.result()
                    res_map[str(r["key"])] = r
                    done += 1
                    if done % 10 == 0 or done == len(todo_jobs):
                        pd.DataFrame(list(res_map.values())).to_csv(raw_csv, index=False)
                        print(f"    A2 scan progress: {len(res_map)}/{len(unique_jobs)} ({time.perf_counter()-t0:.1f}s)", flush=True)

        pair_rows = []
        for ab, ac, mc_mj, eout in d_grid:
            ra = res_map[f"A_eout{eout}"]
            rb = res_map[f"B_ab{ab}_eout{eout}"]
            rc = res_map[f"C_ac{ac}_mc{mc_mj}_eout{eout}"]
            rd = res_map[f"D_ab{ab}_ac{ac}_mc{mc_mj}_eout{eout}"]
            ea, eb, ec, ed = ra["e_p_max"], rb["e_p_max"], rc["e_p_max"], rd["e_p_max"]
            ie = ed - eb - ec + ea
            strict_hit = bool((not rb["escaped"]) and (not rc["escaped"]) and eb < 0.05 and ec < 0.05 and (ed > 0.20 or rd["escaped"]))
            cand_hit = bool((not rb["escaped"]) and (not rc["escaped"]) and eb < 0.05 and ec < 0.05 and (ed > 0.12 or rd["escaped"]))
            pair_rows.append({
                "a_b": ab, "a_c": ac, "mc_Mj": mc_mj, "e_out0": eout,
                "E_A": ea, "E_B": eb, "E_C": ec, "E_D": ed, "I_e": ie,
                "D_escaped": rd["escaped"], "D_t_escape": rd["t_escape"],
                "C_escaped": rc["escaped"], "D_ec_max": rd["e_c_max"],
                "D_dvarpi_amp_deg": rd["dvarpi_amp_deg"],
                "D_phi21_amp_deg": rd["phi21_amp_deg"],
                "D_phi31_amp_deg": rd["phi31_amp_deg"],
                "strict_combined_hit": strict_hit,
                "candidate_hit": cand_hit,
            })
        df_scan = pd.DataFrame(pair_rows).sort_values(["strict_combined_hit", "E_D"], ascending=[False, False]).reset_index(drop=True)
        df_scan.to_csv(scan_csv, index=False)
    else:
        raise FileNotFoundError(f"Cannot run a2_verify before {scan_csv} exists.")

    n_strict = int(df_scan["strict_combined_hit"].sum())
    n_cand = int(df_scan["candidate_hit"].sum())
    print(f"  A2 scan complete: {n_strict} strict hits (E_B,E_C<0.05 & E_D>0.20), {n_cand} candidates (>0.12).", flush=True)
    print(df_scan.head(12)[["a_b", "a_c", "mc_Mj", "e_out0", "E_B", "E_C", "E_D", "I_e", "D_escaped", "strict_combined_hit"]].to_string(index=False), flush=True)

    if not do_verify:
        return

    cands = df_scan[df_scan["candidate_hit"]].head(6)
    if len(cands) == 0:
        cands = df_scan[(df_scan["E_B"] < 0.05) & (df_scan["E_C"] < 0.05)].sort_values("E_D", ascending=False).head(4)
    if len(cands) == 0:
        cands = df_scan.sort_values("I_e", ascending=False).head(4)

    ver_csv = os.path.join(DATA_DIR, "a2_candidates_verified.csv")
    existing_v = []
    done_v = set()
    if os.path.exists(ver_csv):
        df_vp = pd.read_csv(ver_csv)
        existing_v = df_vp.to_dict("records")
        for r in existing_v:
            done_v.add((str(r["cand_id"]), str(r["variant"]), float(r["phase_deg"])))
        print(f"  Resuming A2 verify: {len(done_v)} runs already completed.", flush=True)

    ver_jobs = []
    for idx, row in cands.iterrows():
        ab, ac, mc_mj, eout = float(row["a_b"]), float(row["a_c"]), float(row["mc_Mj"]), float(row["e_out0"])
        cid = f"cand{idx}_ab{ab}_ac{ac}_mc{mc_mj}_eout{eout}"
        dt_b = _binary_dt(ab)
        for ph in (0.0, 90.0, 180.0, 270.0):
            for st, ho, vtag in [
                ("D", False, "D_no_outer"),
                ("D", True, "D_with_outer"),
                ("B", True, "B_with_outer"),
                ("C", True, "C_with_outer"),
            ]:
                if (cid, vtag, float(ph)) in done_v:
                    continue
                save_ts = f"A2_{cid}_{vtag}_ph{int(ph)}" if (ph == 0.0 and st == "D") else None
                ver_jobs.append({
                    "system_type": st, "a_b": ab, "a_c": ac, "m_c": mc_mj * M_JUP,
                    "m_p": 1.0 * M_EARTH, "has_outer": ho, "e_out0": eout, "i_out_deg": 65.0,
                    "phase_deg": ph, "t_end": 60000.0, "n_out": 800, "whfast_dt": dt_b,
                    "save_ts": save_ts,
                    "meta": {"cand_id": cid, "variant": vtag, "mc_Mj": mc_mj},
                })
        for ho, vtag in [(True, "D_mp10_with_outer"), (False, "D_mp10_no_outer")]:
            if (cid, vtag, 0.0) in done_v:
                continue
            ver_jobs.append({
                "system_type": "D", "a_b": ab, "a_c": ac, "m_c": mc_mj * M_JUP,
                "m_p": 10.0 * M_EARTH, "has_outer": ho, "e_out0": eout, "i_out_deg": 65.0,
                "phase_deg": 0.0, "t_end": 60000.0, "n_out": 800, "whfast_dt": dt_b,
                "meta": {"cand_id": cid, "variant": vtag, "mc_Mj": mc_mj},
            })

    vrows = list(existing_v)
    if ver_jobs:
        print(f"  Running {len(ver_jobs)} candidate verification & perturber-off controls...", flush=True)
        done = 0
        with ProcessPoolExecutor(max_workers=4) as ex:
            for fut in as_completed([ex.submit(_run_four_job, j) for j in ver_jobs]):
                vrows.append(fut.result())
                done += 1
                if done % 12 == 0 or done == len(ver_jobs):
                    df_ver = pd.DataFrame(vrows).sort_values(["cand_id", "variant", "phase_deg"]).reset_index(drop=True)
                    df_ver.to_csv(ver_csv, index=False)
                    print(f"    A2 verify progress: {done}/{len(ver_jobs)} ({time.perf_counter()-t0:.1f}s)", flush=True)
    df_ver = pd.DataFrame(vrows).sort_values(["cand_id", "variant", "phase_deg"]).reset_index(drop=True)
    df_ver.to_csv(ver_csv, index=False)
    print("  Saved candidate verifications to a2_candidates_verified.csv", flush=True)


def _run_megno_job(job: Dict[str, object]) -> Dict[str, object]:
    meta = job.pop("meta", {})
    res = run_megno_point(**job)
    res.update(meta)
    return res


def run_m1(do_inner: bool = True, do_megno60: bool = True, do_megno150: bool = True) -> None:
    """M1: Inner-edge 300 kyr direct WHFast runs + full-window REBOUND MEGNO map."""
    print(f"\n=== [Stage M1] inner={do_inner}, megno60={do_megno60}, megno150={do_megno150} ===", flush=True)
    t0 = time.perf_counter()

    if do_inner:
        ie_csv = os.path.join(DATA_DIR, "m1_inner_edge_300kyr.csv")
        if os.path.exists(ie_csv):
            df_ie = pd.read_csv(ie_csv)
            print(f"  Loaded existing {len(df_ie)} inner-edge 300 kyr rows from {ie_csv}.", flush=True)
        else:
            ie_jobs = []
            for ab in (0.022, 0.025, 0.030):
                ie_jobs.append({
                    "system_type": "B", "a_b": ab, "m_p": 0.0, "has_outer": True,
                    "m_out": 0.01, "a_out": 6.0, "e_out0": 0.0, "i_out_deg": 65.0,
                    "t_end": 300000.0, "n_out": 1500, "whfast_dt": 5e-4,
                    "save_ts": f"M1_inner_edge_ab{ab:.3f}_300kyr",
                    "meta": {"run_id": f"M1_binary_ab{ab:.3f}_300kyr"},
                })
            ie_rows = []
            with ProcessPoolExecutor(max_workers=3) as ex:
                for fut in as_completed([ex.submit(_run_four_job, j) for j in ie_jobs]):
                    ie_rows.append(fut.result())
            df_ie = pd.DataFrame(ie_rows).sort_values("a_b").reset_index(drop=True)
            df_ie.to_csv(ie_csv, index=False)
            print("  Inner-edge 300 kyr results:", flush=True)
            print(df_ie[["run_id", "a_b", "e_p_max", "q_p_min", "near_circular_005", "near_circular_010", "remains_bound", "finite_time_survived", "max_dE_rel"]].to_string(index=False), flush=True)

    if not (do_megno60 or do_megno150):
        return

    meg_csv = os.path.join(DATA_DIR, "m1_megno_window_map.csv")
    existing_m = []
    done_m = set()
    if os.path.exists(meg_csv):
        df_mp = pd.read_csv(meg_csv)
        existing_m = df_mp.to_dict("records")
        for r in existing_m:
            done_m.add((str(r["horizon"]), str(r["group"]), round(float(r["a_b"]), 4)))
        print(f"  Resuming M1 MEGNO: {len(done_m)} points already completed.", flush=True)

    ab_megno = [0.005, 0.010, 0.015, 0.020, 0.022, 0.025, 0.030, 0.040, 0.050, 0.075,
                0.100, 0.150, 0.200, 0.250, 0.300, 0.340, 0.380, 0.400, 0.420, 0.440,
                0.450, 0.460, 0.470, 0.480, 0.490, 0.500]
    m_jobs = []
    if do_megno60:
        if ("60kyr", "single", 0.0) not in done_m:
            m_jobs.append({"group": "single", "a_b": 0.0, "i_out_deg": 65.0, "t_end": 60000.0, "n_check": 300, "meta": {"horizon": "60kyr"}})
        for ab in ab_megno:
            if ("60kyr", "binary", round(ab, 4)) in done_m:
                continue
            dt_w = 5e-4 if ab <= 0.04 else _binary_dt(ab)
            m_jobs.append({"group": "binary", "a_b": ab, "i_out_deg": 65.0, "t_end": 60000.0,
                           "whfast_dt": dt_w, "n_check": 300, "meta": {"horizon": "60kyr"}})
    if do_megno150:
        for ab in (0.022, 0.025, 0.030, 0.100, 0.380, 0.450):
            if ("150kyr", "binary", round(ab, 4)) in done_m:
                continue
            dt_w = 5e-4 if ab <= 0.04 else _binary_dt(ab)
            m_jobs.append({"group": "binary", "a_b": ab, "i_out_deg": 65.0, "t_end": 150000.0,
                           "whfast_dt": dt_w, "n_check": 500, "meta": {"horizon": "150kyr"}})

    m_rows = list(existing_m)
    if m_jobs:
        print(f"  Running {len(m_jobs)} MEGNO points across 4 workers...", flush=True)
        done = 0
        with ProcessPoolExecutor(max_workers=4) as ex:
            for fut in as_completed([ex.submit(_run_megno_job, j) for j in m_jobs]):
                m_rows.append(fut.result())
                done += 1
                if done % 6 == 0 or done == len(m_jobs):
                    df_m = pd.DataFrame(m_rows).sort_values(["horizon", "group", "a_b"]).reset_index(drop=True)
                    df_m.to_csv(meg_csv, index=False)
                    print(f"    M1 MEGNO progress: {done}/{len(m_jobs)} ({time.perf_counter()-t0:.1f}s)", flush=True)
    df_m = pd.DataFrame(m_rows).sort_values(["horizon", "group", "a_b"]).reset_index(drop=True)
    df_m.to_csv(meg_csv, index=False)
    print(f"  Saved {len(df_m)} MEGNO points in {time.perf_counter()-t0:.1f}s", flush=True)


def _run_m2_4body(job: Dict[str, object]) -> Dict[str, object]:
    meta = job.pop("meta", {})
    res = run_dynamic_laplace_4body(**job)
    res.update(meta)
    return res


def run_m2(variants_filter: List[str] | None = None) -> None:
    """M2: Dynamic Laplace critical inclination i_crit shifts (non-adiabatic, massive, eccentric binary, 4-body)."""
    print(f"\n=== [Stage M2] Dynamic Laplace i_crit shifts (filter={variants_filter}) ===", flush=True)
    t0 = time.perf_counter()
    inc_grid = [56.0, 60.0, 64.0, 66.0, 68.0, 70.0, 72.0, 74.0, 76.0, 80.0]
    m2_csv = os.path.join(DATA_DIR, "m2_laplace_icrit_shifts.csv")

    rows = []
    done_keys = set()
    if os.path.exists(m2_csv):
        df_prev = pd.read_csv(m2_csv)
        rows = df_prev.to_dict("records")
        for r in rows:
            done_keys.add((str(r["variant"]), round(float(r["i_out_deg"]), 1)))
        print(f"  Resuming M2: {len(done_keys)} rows already completed.", flush=True)

    # 1. Averaged dynamic Laplace ODE across 4 shrinkage durations (20, 50, 100, 200 kyr)
    for t_sh in (20000.0, 50000.0, 100000.0, 200000.0):
        vname = f"ode_T{int(t_sh//1000)}kyr"
        if variants_filter is not None and vname not in variants_filter:
            continue
        tau_ab = t_sh / math.log(0.01 / 0.05)
        for inc in inc_grid:
            if (vname, round(inc, 1)) in done_keys:
                continue
            sol = integrate_dynamic_laplace_secular(
                a_b0=0.05, a_p0=1.0, a_out0=6.0, m_out=0.01, i_out_deg=inc,
                e_p0=0.02, t_end=t_sh, tau_ab=tau_ab, n_out=1000,
            )
            rows.append({
                "model": "averaged_ode", "variant": vname,
                "t_shrink_yr": t_sh, "i_out_deg": inc, "m_p": 0.0, "e_b0": 0.0,
                "e_max": float(np.max(sol["e_sec"])), "e_final": float(sol["e_sec"][-1]),
                "eb_max": 0.0, "i_mut_min_deg": float(np.min(np.abs(inc - np.asarray(sol["i_bin_deg"])))),
                "i_mut_final_deg": float(abs(inc - sol["i_bin_deg"][-1])), "escaped": False,
            })

    # 2. Full 4-body WHFast tests
    fb_jobs = []
    fb_variants = [
        ("4body_base_100kyr", 100000.0, 0.0, 0.0),
        ("4body_fast_20kyr", 20000.0, 0.0, 0.0),
        ("4body_mp3MJ_100kyr", 100000.0, 3.0 * M_JUP, 0.0),
        ("4body_eb02_100kyr", 100000.0, 0.0, 0.2),
        ("4body_eb04_100kyr", 100000.0, 0.0, 0.4),
    ]
    for vname, t_sh, mp_val, eb_val in fb_variants:
        if variants_filter is not None and vname not in variants_filter:
            continue
        for inc in inc_grid:
            if (vname, round(inc, 1)) in done_keys:
                continue
            fb_jobs.append({
                "a_b0": 0.05, "a_b_end": 0.01, "t_shrink": t_sh, "i_out_deg": inc,
                "m_p": mp_val, "e_b0": eb_val, "whfast_dt": 6e-4, "n_out": 400, "kick_dt_yr": 25.0,
                "meta": {"model": "4body_whfast", "variant": vname},
            })
    if fb_jobs:
        print(f"  Running {len(fb_jobs)} 4-body dynamic Laplace crossing integrations...", flush=True)
        done = 0
        with ProcessPoolExecutor(max_workers=4) as ex:
            for fut in as_completed([ex.submit(_run_m2_4body, j) for j in fb_jobs]):
                rows.append(fut.result())
                done += 1
                if done % 6 == 0 or done == len(fb_jobs):
                    df_m2 = pd.DataFrame(rows).sort_values(["variant", "i_out_deg"]).reset_index(drop=True)
                    df_m2.to_csv(m2_csv, index=False)
                    print(f"    M2 progress: {done}/{len(fb_jobs)} ({time.perf_counter()-t0:.1f}s)", flush=True)

    df_m2 = pd.DataFrame(rows).sort_values(["variant", "i_out_deg"]).reset_index(drop=True)
    df_m2.to_csv(m2_csv, index=False)
    print(f"  Saved {len(df_m2)} M2 runs in {time.perf_counter()-t0:.1f}s", flush=True)
    for vname in df_m2["variant"].unique():
        sub = df_m2[df_m2["variant"] == vname].sort_values("i_out_deg")
        hits = sub[sub["e_max"] > 0.15]
        ic = float(hits["i_out_deg"].iloc[0]) if len(hits) > 0 else float("nan")
        e64 = sub[sub["i_out_deg"] == 64]["e_max"].iloc[0] if (sub["i_out_deg"] == 64).any() else float("nan")
        e70 = sub[sub["i_out_deg"] == 70]["e_max"].iloc[0] if (sub["i_out_deg"] == 70).any() else float("nan")
        e80 = sub[sub["i_out_deg"] == 80]["e_max"].iloc[0] if (sub["i_out_deg"] == 80).any() else float("nan")
        print(f"    {vname:20s}: i_crit(e_max>0.15) ~ {ic:.1f} deg (e@64={e64:.3f}, @70={e70:.3f}, @80={e80:.3f})", flush=True)


def _run_m3_job(job: Dict[str, object]) -> Dict[str, object]:
    """Custom unequal/eccentric binary or single star runner for continuous e_out scan."""
    import rebound
    from model_r3 import G_ASTRO, _bary_state, _osculating_elements_rel, _rebind_whfast, _unit

    t0_wall = time.perf_counter()
    host = job["host"]
    m1, m2 = job["m1"], job["m2"]
    a_b, e_b = job["a_b"], job["e_b"]
    e_out = job["e_out0"]
    i_out_deg = job["i_out_deg"]
    t_end = job["t_end"]
    is_bin = host != "single"

    sim = rebound.Simulation()
    sim.G = G_ASTRO
    if is_bin:
        sim.add(m=m1)
        sim.add(m=m2, a=a_b, e=e_b, inc=0.0, Omega=0.0, omega=0.0, f=0.0)
        sim.move_to_com()
        n_central = 2
    else:
        sim.add(m=1.0)
        n_central = 1

    p_idx = sim.N
    sim.add(m=0.0, primary=sim.com(), a=1.0, e=0.02, inc=0.0, Omega=0.0, omega=0.0, M=0.0)
    out_idx = sim.N
    sim.add(m=0.01, primary=sim.com(), a=6.0, e=e_out, inc=math.radians(i_out_deg), Omega=0.0, omega=0.0, M=0.0)
    sim.move_to_com()
    sim.exit_min_distance = 0.005
    sim.exit_max_distance = 35.0

    if is_bin:
        _rebind_whfast(sim, _binary_dt(a_b))
    else:
        sim.integrator = "mercurius"
        sim.dt = 0.0035

    L0 = np.array(sim.angular_momentum())
    L_tot_hat = _unit(L0)
    t_grid = np.linspace(0.0, t_end, 1201)
    ep_max = 0.02
    qp_min = 0.98
    eb_max = e_b
    iref_max = 0.0
    itot_max = 0.0
    imut_max = 0.0
    escaped = False

    for k in range(1, len(t_grid)):
        try:
            sim.integrate(float(t_grid[k]), exact_finish_time=0)
        except Exception:
            escaped = True
            break
        m_c, r_c, v_c = _bary_state([sim.particles[i] for i in range(n_central)])
        pp = sim.particles[p_idx]
        pout = sim.particles[out_idx]
        orb_p = _osculating_elements_rel(
            np.array([pp.x, pp.y, pp.z]) - r_c,
            np.array([pp.vx, pp.vy, pp.vz]) - v_c,
            G_ASTRO * m_c,
        )
        m_in, r_in, v_in = _bary_state([sim.particles[i] for i in range(out_idx)])
        orb_o = _osculating_elements_rel(
            np.array([pout.x, pout.y, pout.z]) - r_in,
            np.array([pout.vx, pout.vy, pout.vz]) - v_in,
            G_ASTRO * (m_in + pout.m),
        )
        if is_bin:
            p0, p1 = sim.particles[0], sim.particles[1]
            orb_b = _osculating_elements_rel(
                np.array([p1.x - p0.x, p1.y - p0.y, p1.z - p0.z]),
                np.array([p1.vx - p0.vx, p1.vy - p0.vy, p1.vz - p0.vz]),
                G_ASTRO * (m1 + m2),
            )
            eb_max = max(eb_max, float(orb_b["e"]))
        ep = float(orb_p["e"])
        ap = float(orb_p["a"])
        qp = float(orb_p["q"])
        hp = orb_p["h_hat"]
        ho = orb_o["h_hat"]
        iref = math.degrees(float(orb_p["inc"]))
        itot = math.degrees(math.acos(max(-1.0, min(1.0, float(np.dot(hp, L_tot_hat))))))
        imut = math.degrees(math.acos(max(-1.0, min(1.0, float(np.dot(hp, ho))))))
        if (not math.isfinite(ep)) or ep >= 0.999 or ap <= 0.0 or ap > 20.0 or (is_bin and qp < 1.1 * a_b):
            escaped = True
            ep_max = max(ep_max, min(ep, 1.0) if math.isfinite(ep) else 1.0)
            break
        ep_max = max(ep_max, ep)
        qp_min = min(qp_min, qp)
        iref_max = max(iref_max, iref)
        itot_max = max(itot_max, itot)
        imut_max = max(imut_max, imut)

    return {
        "host": host, "m1": m1, "m2": m2, "a_b": a_b, "e_b0": e_b,
        "e_out0": e_out, "i_out_deg": i_out_deg, "t_end": t_end,
        "e_p_max": ep_max, "q_p_min": qp_min, "eb_max": eb_max,
        "i_p_ref_max_deg": iref_max, "i_p_tot_max_deg": itot_max, "i_p_mut_max_deg": imut_max,
        "flipped_ref_z": bool(iref_max > 90.0),
        "flipped_Ltot": bool(itot_max > 90.0),
        "flipped_Lout": bool(imut_max > 90.0),
        "escaped": escaped,
        "near_circular_005": bool((not escaped) and ep_max < 0.05),
        "near_circular_010": bool((not escaped) and ep_max < 0.10),
        "wall_sec": time.perf_counter() - t0_wall,
    }


def run_m3() -> None:
    """M3: Continuous e_out in [0, 0.5] + double-eccentric binary coupling + explicit flip diagnostics."""
    print("\n=== [Stage M3] Continuous e_out scan & explicit orbital-flip axis check ===", flush=True)
    t0 = time.perf_counter()
    hosts = [
        ("single", 1.0, 0.0, 0.0, 0.0),
        ("binary_eq_ab010_eb00", 0.5, 0.5, 0.10, 0.0),
        ("binary_eq_ab010_eb03", 0.5, 0.5, 0.10, 0.3),
        ("binary_uneq_ab010_eb03", 0.7, 0.3, 0.10, 0.3),
        ("binary_uneq_ab020_eb03", 0.7, 0.3, 0.20, 0.3),
    ]
    jobs = []
    for hname, m1, m2, ab, eb in hosts:
        for eout in (0.0, 0.1, 0.2, 0.3, 0.4, 0.5):
            jobs.append({
                "host": hname, "m1": m1, "m2": m2, "a_b": ab, "e_b": eb,
                "e_out0": eout, "i_out_deg": 65.0, "t_end": 60000.0,
            })
    rows = []
    with ProcessPoolExecutor(max_workers=4) as ex:
        for fut in as_completed([ex.submit(_run_m3_job, j) for j in jobs]):
            rows.append(fut.result())
    df_m3 = pd.DataFrame(rows).sort_values(["host", "e_out0"]).reset_index(drop=True)
    df_m3.to_csv(os.path.join(DATA_DIR, "m3_continuous_eout.csv"), index=False)
    print(f"  Completed {len(df_m3)} M3 runs in {time.perf_counter()-t0:.1f}s", flush=True)
    print(df_m3[["host", "e_out0", "e_p_max", "eb_max", "i_p_ref_max_deg", "i_p_tot_max_deg", "i_p_mut_max_deg", "flipped_Ltot", "escaped"]].to_string(index=False), flush=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--stage",
        choices=[
            "all", "a1", "a2", "a2_scan", "a2_verify",
            "m1", "m1_inner", "m1_megno60", "m1_megno150",
            "m2", "m2_part1", "m2_part2", "m3",
        ],
        default="all",
    )
    args = parser.parse_args()
    if args.stage in ("all", "a1"):
        run_a1()
    if args.stage in ("all", "a2"):
        run_a2(True, True)
    elif args.stage == "a2_scan":
        run_a2(True, False)
    elif args.stage == "a2_verify":
        run_a2(False, True)
    if args.stage in ("all", "m1"):
        run_m1(True, True, True)
    elif args.stage == "m1_inner":
        run_m1(True, False, False)
    elif args.stage == "m1_megno60":
        run_m1(False, True, False)
    elif args.stage == "m1_megno150":
        run_m1(False, False, True)
    if args.stage in ("all", "m2"):
        run_m2(None)
    elif args.stage == "m2_part1":
        run_m2(["ode_T20kyr", "ode_T50kyr", "ode_T100kyr", "ode_T200kyr",
                "4body_base_100kyr", "4body_fast_20kyr", "4body_mp3MJ_100kyr"])
    elif args.stage == "m2_part2":
        run_m2(["4body_eb02_100kyr", "4body_eb04_100kyr"])
    if args.stage in ("all", "m3"):
        run_m3()


if __name__ == "__main__":
    main()
