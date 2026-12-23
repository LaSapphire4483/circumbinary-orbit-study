"""
Main Experiment Suite for Round 01: Circumbinary Orbit Study.

Supports incremental checkpointing & resumption via --batch or automatic skipping
of already-completed run_ids in round-01/data/experiment_results.csv.
"""

from __future__ import annotations

import argparse
import os
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from typing import List, Tuple, Dict, Any

import numpy as np
import pandas as pd

from model_def import RunConfig, run_nbody
from secular_model import integrate_secular_quadrupole

ROOT_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA_DIR = os.path.join(ROOT_DIR, "data")
TS_DIR = os.path.join(DATA_DIR, "timeseries")
os.makedirs(TS_DIR, exist_ok=True)


def build_experiment_configs() -> List[RunConfig]:
    configs: List[RunConfig] = []

    # 1. BASELINE SUITE (6 canonical runs, 60,000 yr, high-cadence early [0, 5 yr])
    baseline_specs = [
        ("B01_single_no_outer", "single", False, 0.0, "ias15", 1e-9, 1e-3),
        ("B02_binary_no_outer", "binary", False, 0.0, "whfast", 1e-9, 1e-3),
        ("B03_single_inc0", "single", True, 0.0, "ias15", 1e-9, 1e-3),
        ("B04_binary_inc0", "binary", True, 0.0, "whfast", 1e-9, 1e-3),
        ("B05_single_inc65", "single", True, 65.0, "ias15", 1e-9, 1e-3),
        ("B06_binary_inc65", "binary", True, 65.0, "whfast", 1e-9, 1e-3),
    ]
    for rid, grp, has_out, inc_out, integ, eps, dt in baseline_specs:
        configs.append(RunConfig(
            run_id=rid, group=grp, suite="baseline",
            a_b=(0.1 if grp == "binary" else 0.0),
            has_outer=has_out, i_out_deg=inc_out,
            t_end=60000.0, n_out=2400,
            integrator=integ, ias15_eps=eps, whfast_dt=dt,
            save_timeseries=True, high_cadence_end=5.0, high_cadence_n=500,
            note="Canonical baseline run",
        ))

    # 2. PAIRED PHASE & PERICENTER ORIENTATION ENSEMBLE
    phase_cases = [
        ("w45", 45.0, 0.0, 0.0),
        ("w90", 90.0, 0.0, 0.0),
        ("w135", 135.0, 0.0, 0.0),
        ("ph1", 0.0, 90.0, 60.0),
        ("ph2", 90.0, 180.0, 120.0),
        ("ph3", 45.0, 270.0, 240.0),
    ]
    for inc_out in [0.0, 65.0]:
        inc_tag = f"inc{int(inc_out)}"
        for tag, wp, mp, uo in phase_cases:
            for grp, integ in [("single", "ias15"), ("binary", "whfast")]:
                configs.append(RunConfig(
                    run_id=f"P_{grp}_{inc_tag}_{tag}",
                    group=grp, suite="phase_pair",
                    a_b=(0.1 if grp == "binary" else 0.0),
                    has_outer=True, i_out_deg=inc_out,
                    varpi_p_deg=wp, M_p_deg=mp, u_out_deg=uo,
                    t_end=60000.0, n_out=2400,
                    integrator=integ, ias15_eps=1e-9, whfast_dt=1e-3,
                    save_timeseries=(inc_out == 65.0 and tag == "w90"),
                    note=f"Paired phase/pericenter test: varpi_p={wp}, M_p={mp}, u_out={uo}",
                ))

    # 3. BINARY EXTRA PHASE ENSEMBLE (lambda_b in {45, 90, 135}; 0 is baseline)
    for inc_out in [0.0, 65.0]:
        inc_tag = f"inc{int(inc_out)}"
        for lb in [45.0, 90.0, 135.0]:
            configs.append(RunConfig(
                run_id=f"BP_binary_{inc_tag}_lb{int(lb)}",
                group="binary", suite="binary_phase",
                a_b=0.1, lambda_b_deg=lb,
                has_outer=True, i_out_deg=inc_out,
                t_end=60000.0, n_out=2400,
                integrator="whfast", whfast_dt=1e-3,
                save_timeseries=False,
                note=f"Binary extra initial phase lambda_b={lb} deg",
            ))

    # 4. BINARY SEPARATION SWEEP (a_b from 0.005 to 0.53 AU at i_out=65 deg)
    ab_j2_list = [
        0.005, 0.008, 0.010, 0.012, 0.014, 0.016, 0.018, 0.020, 0.022,
        0.025, 0.030, 0.040, 0.050, 0.075, 0.100, 0.150, 0.200, 0.300,
    ]
    for ab in ab_j2_list:
        configs.append(RunConfig(
            run_id=f"AB_j2_ab{ab:.3f}_inc65",
            group="binary_j2", suite="ab_sweep",
            a_b=ab, has_outer=True, i_out_deg=65.0,
            t_end=60000.0, n_out=2400,
            integrator="ias15", ias15_eps=1e-9,
            save_timeseries=(ab in (0.005, 0.010, 0.014, 0.018, 0.022, 0.030, 0.100)),
            note=f"Hybrid N-body+J2 sweep at a_b={ab} AU",
        ))

    # 4b. Full 4-body N-body sweep (overlapping bridge 0.05-0.30 AU + HW cliff 0.34-0.53 AU)
    ab_4body_specs = [
        (0.050, "whfast", 4.0e-4, True),
        (0.075, "whfast", 6.25e-4, False),
        (0.150, "whfast", 1.25e-3, False),
        (0.200, "whfast", 2.0e-3, True),
        (0.250, "whfast", 2.5e-3, False),
        (0.300, "whfast", 2.5e-3, True),
        (0.340, "ias15", 1e-3, False),
        (0.380, "ias15", 1e-3, False),
        (0.420, "ias15", 1e-3, True),
        (0.450, "ias15", 1e-3, True),
        (0.470, "ias15", 1e-3, True),
        (0.490, "ias15", 1e-3, True),
        (0.510, "ias15", 1e-3, True),
        (0.530, "ias15", 1e-3, True),
    ]
    for ab, integ, dt, save_ts in ab_4body_specs:
        configs.append(RunConfig(
            run_id=f"AB_4body_ab{ab:.3f}_inc65",
            group="binary", suite="ab_sweep",
            a_b=ab, has_outer=True, i_out_deg=65.0,
            t_end=60000.0, n_out=2400,
            integrator=integ, ias15_eps=1e-9, whfast_dt=dt,
            save_timeseries=save_ts,
            note=f"Full 4-body N-body sweep at a_b={ab} AU, i_out=65 deg",
        ))

    # 4c. Matched no-outer binary controls near HW boundary
    for ab in [0.380, 0.420, 0.450, 0.470, 0.490, 0.510, 0.530]:
        configs.append(RunConfig(
            run_id=f"AB_4body_ab{ab:.3f}_no_outer",
            group="binary", suite="ab_sweep_control",
            a_b=ab, has_outer=False, i_out_deg=0.0,
            t_end=60000.0, n_out=2400,
            integrator="ias15", ias15_eps=1e-9,
            save_timeseries=(ab in (0.450, 0.490, 0.510)),
            note=f"No-outer binary control at a_b={ab} AU",
        ))

    # 5. MUTUAL INCLINATION SWEEP (Single vs Binary a_b=0.1 AU)
    for inc_out in [20.0, 35.0, 42.0, 50.0, 60.0, 75.0, 82.0, 85.0]:
        for grp, integ in [("single", "ias15"), ("binary", "whfast")]:
            configs.append(RunConfig(
                run_id=f"INC_{grp}_inc{int(inc_out)}",
                group=grp, suite="inc_sweep",
                a_b=(0.1 if grp == "binary" else 0.0),
                has_outer=True, i_out_deg=inc_out,
                t_end=60000.0, n_out=2400,
                integrator=integ, ias15_eps=1e-9, whfast_dt=1e-3,
                save_timeseries=(inc_out in (42.0, 85.0)),
                note=f"Paired inclination sweep i_out={inc_out} deg",
            ))

    # Laplace-surface instability probe at i_out=80 deg (>68.875 deg)
    configs.append(RunConfig(
        run_id="INC_single_inc80_laplace_ref",
        group="single", suite="inc_sweep",
        a_b=0.0, has_outer=True, i_out_deg=80.0,
        t_end=60000.0, n_out=2400, integrator="ias15", ias15_eps=1e-9,
        save_timeseries=True, note="Single reference at i_out=80 deg",
    ))
    for ab in [0.015, 0.020, 0.030, 0.050]:
        configs.append(RunConfig(
            run_id=f"INC_j2_ab{ab:.3f}_inc80_laplace",
            group="binary_j2", suite="inc_sweep",
            a_b=ab, has_outer=True, i_out_deg=80.0,
            t_end=60000.0, n_out=2400, integrator="ias15", ias15_eps=1e-9,
            save_timeseries=(ab in (0.015, 0.020, 0.030)),
            note=f"Laplace-surface instability probe at i_out=80 deg, a_b={ab} AU",
        ))

    # 6. STRONG COUNTEREXAMPLES & PHYSICAL EXTENSIONS
    # F1: Eccentric unequal-mass binary (m1=0.7, m2=0.3, e_b=0.3)
    for ab, integ, dt in [(0.10, "whfast", 5e-4), (0.25, "ias15", 1e-3)]:
        for has_out, inc_out, tag in [(False, 0.0, "no_outer"), (True, 0.0, "inc0"), (True, 65.0, "inc65")]:
            configs.append(RunConfig(
                run_id=f"CE_eccbin_ab{ab:.2f}_eb0.3_{tag}",
                group="binary", suite="counterexample",
                m1=0.7, m2=0.3, a_b=ab, e_b=0.3,
                has_outer=has_out, i_out_deg=inc_out,
                t_end=60000.0, n_out=2400,
                integrator=integ, ias15_eps=1e-9, whfast_dt=dt,
                save_timeseries=(inc_out in (0.0, 65.0)),
                note=f"Counterexample F1: eccentric unequal binary m1=0.7,m2=0.3,eb=0.3,ab={ab}",
            ))

    # F2: Eccentric outer giant planet (e_out=0.3) at i_out=0 deg and 65 deg
    for inc_out in [0.0, 65.0]:
        for grp, integ in [("single", "ias15"), ("binary", "whfast")]:
            configs.append(RunConfig(
                run_id=f"CE_eccout_{grp}_inc{int(inc_out)}_eout0.3",
                group=grp, suite="counterexample",
                a_b=(0.1 if grp == "binary" else 0.0),
                has_outer=True, e_out=0.3, i_out_deg=inc_out,
                t_end=60000.0, n_out=2400,
                integrator=integ, ias15_eps=1e-9, whfast_dt=1e-3,
                save_timeseries=True,
                note=f"Extension F2: eccentric outer planet e_out=0.3, i_out={inc_out} deg",
            ))

    # F3: Evection-resonance probe (a_b=0.1, a_out=6.0 -> evection at a_p ~ 0.358 AU)
    for ap in [0.350, 0.358, 0.366, 0.500]:
        for grp in ["single", "binary"]:
            configs.append(RunConfig(
                run_id=f"CE_evection_{grp}_ap{ap:.3f}_inc0",
                group=grp, suite="counterexample",
                a_b=(0.1 if grp == "binary" else 0.0),
                a_p=ap, e_p=0.02,
                has_outer=True, i_out_deg=0.0,
                t_end=20000.0, n_out=2000,
                integrator=("ias15" if grp == "single" else "whfast"),
                ias15_eps=1e-9, whfast_dt=5e-4,
                save_timeseries=(ap in (0.358, 0.500)),
                note=f"Counterexample F3: evection resonance probe at a_p={ap} AU, i_out=0 deg",
            ))

    # F4: Initially misaligned inner planet (i_p0=65 deg relative to binary, i_out=0 deg)
    for grp, integ in [("single", "ias15"), ("binary", "whfast")]:
        configs.append(RunConfig(
            run_id=f"CE_tilted_planet_{grp}_ip65_iout0",
            group=grp, suite="counterexample",
            a_b=(0.1 if grp == "binary" else 0.0),
            i_p_deg=65.0,
            has_outer=True, i_out_deg=0.0,
            t_end=60000.0, n_out=2400,
            integrator=integ, ias15_eps=1e-9, whfast_dt=1e-3,
            save_timeseries=True,
            note="Extension F4: planet initially tilted 65 deg to coplanar binary+outer system",
        ))

    return configs


def _worker(cfg: RunConfig) -> Tuple[Dict[str, Any], float]:
    t0 = time.perf_counter()
    summary, ts_data = run_nbody(cfg)
    wall = time.perf_counter() - t0
    summary["wall_sec"] = wall
    if ts_data is not None:
        ts_path = os.path.join(TS_DIR, f"{cfg.run_id}.csv")
        pd.DataFrame(ts_data).to_csv(ts_path, index=False)
    return summary, wall


def _secular_ab_worker(args: Tuple[float, float, bool]) -> Dict[str, Any]:
    ab, inc_out, prec = args
    sec = integrate_secular_quadrupole(
        a_p=1.0, e_p0=0.02, i_p0_deg=0.0, Omega_p0_deg=0.0, varpi_p0_deg=0.0,
        t_end=60000.0, n_out=1200, is_binary=True, a_b=float(ab),
        has_outer=True, i_out_deg=inc_out, include_bin_out_precession=prec,
        rtol=1e-9, atol=1e-11,
    )
    ratio_R = 54.0 * (ab / 0.1) ** 2
    return {
        "a_b": float(ab),
        "ratio_R": float(ratio_R),
        "i_out_deg": inc_out,
        "include_bin_out_prec": prec,
        "t_end_yr": 60000.0,
        "e_max_sec": float(np.max(sec["e_sec"])),
        "i_ref_max_deg": float(np.max(sec["i_ref_deg"])),
        "constraint_err": sec["constraint_err"],
    }


def _secular_lt_worker(args: Tuple[str, bool, float, bool]) -> Tuple[str, Dict[str, np.ndarray]]:
    label, is_bin, ab, prec = args
    sec = integrate_secular_quadrupole(
        a_p=1.0, e_p0=0.02, i_p0_deg=0.0, Omega_p0_deg=0.0, varpi_p0_deg=0.0,
        t_end=500000.0, n_out=2500, is_binary=is_bin, a_b=ab,
        has_outer=True, i_out_deg=65.0, include_bin_out_precession=prec,
        rtol=1e-9, atol=1e-11,
    )
    return label, sec


def run_secular_sweeps(force: bool = False) -> None:
    ab_path = os.path.join(DATA_DIR, "secular_ab_scan.csv")
    lt_path = os.path.join(DATA_DIR, "secular_longterm_500kyr.csv")
    if (not force) and os.path.exists(ab_path) and os.path.exists(lt_path):
        print("Secular sweep CSVs already exist; skipping recomputation (use --force-secular to rerun).", flush=True)
        return

    t0 = time.perf_counter()
    print("\n=== Running Dense Secular Quadrupole Sweeps (Parallel) ===", flush=True)
    ab_grid = np.unique(np.concatenate([
        np.geomspace(0.003, 0.010, 8),
        np.linspace(0.010, 0.035, 18),
        np.geomspace(0.035, 0.35, 12),
    ]))
    tasks = []
    for ab in ab_grid:
        tasks.append((float(ab), 65.0, False))
        tasks.append((float(ab), 80.0, False))

    n_workers = min(4, os.cpu_count() or 1)
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        rows = list(ex.map(_secular_ab_worker, tasks))
    pd.DataFrame(rows).to_csv(ab_path, index=False)
    print(f"  Completed {len(rows)} secular a_b scan points in {time.perf_counter()-t0:.1f}s", flush=True)

    t1 = time.perf_counter()
    lt_specs = [
        ("single_65", False, 0.0, False),
        ("bin_ab0.10_fixed", True, 0.10, False),
        ("bin_ab0.10_prec", True, 0.10, True),
        ("bin_ab0.02_fixed", True, 0.02, False),
        ("bin_ab0.02_prec", True, 0.02, True),
    ]
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        lt_out = list(ex.map(_secular_lt_worker, lt_specs))
    lt_rows = {}
    for label, sec in lt_out:
        if "t_yr" not in lt_rows:
            lt_rows["t_yr"] = sec["t_yr"]
        lt_rows[f"e_{label}"] = sec["e_sec"]
        lt_rows[f"iref_{label}"] = sec["i_ref_deg"]
    pd.DataFrame(lt_rows).to_csv(lt_path, index=False)
    print(f"  Completed 500 kyr secular checks in {time.perf_counter()-t1:.1f}s", flush=True)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--suites", nargs="*", default=None, help="Optional subset of suites to run")
    parser.add_argument("--force-secular", action="store_true")
    parser.add_argument("--force-nbody", action="store_true")
    args = parser.parse_args()

    configs = build_experiment_configs()
    print(f"=== Built {len(configs)} N-body Experiment Configurations ===", flush=True)

    ic_df = pd.DataFrame([c.to_dict() for c in configs])
    ic_path = os.path.join(DATA_DIR, "initial_conditions.csv")
    ic_df.to_csv(ic_path, index=False)

    run_secular_sweeps(force=args.force_secular)

    res_path = os.path.join(DATA_DIR, "experiment_results.csv")
    results_map: Dict[str, Dict[str, Any]] = {}
    if (not args.force_nbody) and os.path.exists(res_path):
        prev_df = pd.read_csv(res_path)
        for row in prev_df.to_dict(orient="records"):
            results_map[row["run_id"]] = row
        print(f"Loaded {len(results_map)} previously checkpointed runs from {res_path}", flush=True)

    target_configs = [
        c for c in configs
        if (args.suites is None or c.suite in args.suites)
        and (args.force_nbody or c.run_id not in results_map)
    ]

    if not target_configs:
        print("All requested runs are already completed!", flush=True)
    else:
        t_start = time.perf_counter()
        n_workers = min(4, os.cpu_count() or 1)
        print(f"\n=== Launching {len(target_configs)} N-body Runs on {n_workers} Workers ===", flush=True)
        done = 0
        with ProcessPoolExecutor(max_workers=n_workers) as ex:
            fut_to_id = {ex.submit(_worker, c): c.run_id for c in target_configs}
            for fut in as_completed(fut_to_id):
                rid = fut_to_id[fut]
                done += 1
                try:
                    summary, wall = fut.result()
                    results_map[rid] = summary
                    print(
                        f"[{done:03d}/{len(target_configs)}] {rid:35s} | {summary['status']:9s} | "
                        f"e_max={summary['e_max']:.4f} (sm={summary['e_smooth_max']:.4f}) | "
                        f"q_min={summary['q_min_osc_au']:.3f} | {wall:.1f}s",
                        flush=True,
                    )
                except Exception as exc:
                    print(f"[{done:03d}/{len(target_configs)}] {rid:35s} | FAILED: {exc}", flush=True)
                    results_map[rid] = {"run_id": rid, "status": f"exception:{exc}"}

                # Incremental checkpoint save every 4 completions
                if done % 4 == 0 or done == len(target_configs):
                    ordered_rows = [results_map[c.run_id] for c in configs if c.run_id in results_map]
                    pd.DataFrame(ordered_rows).to_csv(res_path, index=False)

        print(f"Batch finished in {time.perf_counter()-t_start:.1f}s", flush=True)

    ordered_rows = [results_map[c.run_id] for c in configs if c.run_id in results_map]
    pd.DataFrame(ordered_rows).to_csv(res_path, index=False)
    print(f"Total saved runs in {res_path}: {len(ordered_rows)}/{len(configs)}", flush=True)


if __name__ == "__main__":
    main()
