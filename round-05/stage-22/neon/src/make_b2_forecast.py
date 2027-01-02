#!/usr/bin/env python3
"""
Round 05 Stage 22 Part B2 (Neon Independent):
  Generate and freeze the pre-integration B2 forecast table strictly BEFORE any
  new-offset integration.

Model (per TASK-05-22.md Section B2):
  - Use ONLY Neon's own Stage 21 zero-shift (j1_ref, j3_ref) variational matrices
    M(r00) and M(r32) (verified reused Stage 20 archives) and zero-shift original
    basis (t_ref, n_ref).
  - Match history (j1 = C128 . N, j3 = N96 . N), step grid (96000, 128000), and
    observation window (1740, late, 1730, full).
  - Substitute ONLY the new offset's beta_i = float.fromhex(beta_hex) from
    round-05/stage-22/shared/starts.csv:
      A_pred(beta_i) = sqrt(1 - beta_i^2) * M_ref * t_ref
      B_pred(beta_i) = beta_i * M_ref * n_ref
      D_pred(beta_i) = A_pred + B_pred
  - Freeze predicted Delta_rho and normalized gain contrast (G1-G0)/(G1+G0) signs
    (both-grid resolved gate: same sign & |128k| > max(1e-6, 5*|128k-96k|)),
    alongside the unchanged reference-direction baseline (beta = alpha).
  - Held-out new phases: i in {-3, -2, -1, +1, +2, +3} (6 per history).
  - Known controls: i in {-4, 0, +4} (flagged separately; never mixed into held-out scores).
"""

from __future__ import annotations

import csv
import hashlib
import math
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[4]
S20_NEON = REPO / "round-05" / "stage-20" / "neon"
S22_SH = REPO / "round-05" / "stage-22" / "shared"
S22_NEON = REPO / "round-05" / "stage-22" / "neon"
DATA_DIR = S22_NEON / "data"

WINDOWS: Dict[str, slice] = {
    "1740": slice(5120, 5121),
    "late": slice(3841, 5121),
    "1730": slice(2560, 2561),
    "full": slice(1, 5121),
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def resolved_sign(x96: float, x128: float) -> Tuple[bool, int]:
    if not (math.isfinite(x96) and math.isfinite(x128)):
        return False, 0
    if x96 * x128 > 0.0 and abs(x128) > max(1e-6, 5.0 * abs(x128 - x96)):
        return True, 1 if x128 > 0.0 else -1
    return False, 0


def eval_from_M(M_all: np.ndarray, t_ref: np.ndarray, n_ref: np.ndarray, h_w: float, sl: slice) -> Tuple[float, float, float]:
    s_h = math.sqrt(1.0 - h_w * h_w)
    A = s_h * (M_all[sl] @ t_ref)
    B = h_w * (M_all[sl] @ n_ref)
    npts = len(A)
    la = float(np.linalg.norm(A.ravel()))
    lb = float(np.linalg.norm(B.ravel()))
    ld = float(np.linalg.norm((A + B).ravel()))
    q = math.log(la / lb)
    rho = ld / (la + lb)
    G = ld / math.sqrt(npts)
    return q, rho, G


def main() -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    raw_bin = (S22_SH / "starts.bin").read_bytes()
    assert len(raw_bin) == 18 * 256
    arr_all = np.frombuffer(raw_bin, dtype="<f8").reshape(18, 8, 4)

    with open(S22_SH / "starts.csv", newline="") as f:
        srows = list(csv.DictReader(f))
    assert len(srows) == 18

    # Extract zero-shift original t_ref, n_ref, alpha_ref for j1 and j3 from starts.bin
    ref_basis: Dict[int, Dict[str, Any]] = {}
    for idx, r in enumerate(srows):
        if int(r["tick"]) == 0:
            c = int(r["center"])
            ref_basis[c] = {
                "history": r["history"],
                "n_ref": arr_all[idx, 1].copy(),
                "t_ref": arr_all[idx, 2].copy(),
                "alpha": float.fromhex(r["alpha_hex"]),
                "alpha_hex": r["alpha_hex"],
            }

    # Load Neon's own Stage 21 zero-shift matrices (verified Stage 20 reuse archives L0 & L1)
    M_ref: Dict[Tuple[int, str, int], np.ndarray] = {}
    for c, hist in ((1, "C128"), (3, "N96")):
        for arm, tag in (("r00", "L0"), ("r32", "L1")):
            for n_steps in (96000, 128000):
                p = S20_NEON / "data" / "states" / f"{tag}_{hist}_N_{n_steps}.npz"
                with np.load(p) as z:
                    assert int(z["completed_segs"]) == 20 and int(z["total_guards"]) == 0
                    M_ref[(c, arm, n_steps)] = np.concatenate(
                        [z["M_edges"][0:1], z["M_dense"].reshape(-1, 4, 4)], axis=0
                    )

    forecast_rows: List[Dict[str, Any]] = []
    for idx, r in enumerate(srows):
        sid = r["id"]
        c = int(r["center"])
        hist = r["history"]
        tick = int(r["tick"])
        dM_deg = float(r["dM_deg"])
        is_held_out = int(tick not in (-4, 0, 4))
        beta = float.fromhex(r["beta_hex"])
        alpha = ref_basis[c]["alpha"]
        t_ref = ref_basis[c]["t_ref"]
        n_ref = ref_basis[c]["n_ref"]
        s_beta = (beta / math.sqrt(1.0 - beta * beta)) / (alpha / math.sqrt(1.0 - alpha * alpha))

        for wname, sl in WINDOWS.items():
            # Frozen zero-shift weight-substitution forecast (F prediction using beta_i)
            q0_96, r0_96, g0_96 = eval_from_M(M_ref[(c, "r00", 96000)], t_ref, n_ref, beta, sl)
            q1_96, r1_96, g1_96 = eval_from_M(M_ref[(c, "r32", 96000)], t_ref, n_ref, beta, sl)
            q0_128, r0_128, g0_128 = eval_from_M(M_ref[(c, "r00", 128000)], t_ref, n_ref, beta, sl)
            q1_128, r1_128, g1_128 = eval_from_M(M_ref[(c, "r32", 128000)], t_ref, n_ref, beta, sl)

            drho_96 = r1_96 - r0_96
            drho_128 = r1_128 - r0_128
            ng_96 = (g1_96 - g0_96) / (g1_96 + g0_96)
            ng_128 = (g1_128 - g0_128) / (g1_128 + g0_128)
            res_dr, s_dr = resolved_sign(drho_96, drho_128)
            res_ng, s_ng = resolved_sign(ng_96, ng_128)

            # Unchanged reference-direction baseline (always using alpha)
            _, br0_96, bg0_96 = eval_from_M(M_ref[(c, "r00", 96000)], t_ref, n_ref, alpha, sl)
            _, br1_96, bg1_96 = eval_from_M(M_ref[(c, "r32", 96000)], t_ref, n_ref, alpha, sl)
            _, br0_128, bg0_128 = eval_from_M(M_ref[(c, "r00", 128000)], t_ref, n_ref, alpha, sl)
            _, br1_128, bg1_128 = eval_from_M(M_ref[(c, "r32", 128000)], t_ref, n_ref, alpha, sl)
            _, base_s_dr = resolved_sign(br1_96 - br0_96, br1_128 - br0_128)
            _, base_s_ng = resolved_sign((bg1_96 - bg0_96) / (bg1_96 + bg0_96), (bg1_128 - bg0_128) / (bg1_128 + bg0_128))

            forecast_rows.append({
                "id": sid,
                "center": c,
                "history": hist,
                "tick": tick,
                "dM_deg": dM_deg,
                "is_held_out": is_held_out,
                "window": wname,
                "is_primary": int(wname in ("1740", "late")),
                "alpha_hex": ref_basis[c]["alpha_hex"],
                "beta_hex": r["beta_hex"],
                "s_beta": s_beta,
                "pred_rho0_96": r0_96,
                "pred_rho1_96": r1_96,
                "pred_rho0_128": r0_128,
                "pred_rho1_128": r1_128,
                "pred_drho_96": drho_96,
                "pred_drho_128": drho_128,
                "pred_drho_resolved": int(res_dr),
                "pred_drho_sign": s_dr,
                "pred_G0_96": g0_96,
                "pred_G1_96": g1_96,
                "pred_G0_128": g0_128,
                "pred_G1_128": g1_128,
                "pred_normG_96": ng_96,
                "pred_normG_128": ng_128,
                "pred_normG_resolved": int(res_ng),
                "pred_normG_sign": s_ng,
                "baseline_drho_sign": base_s_dr,
                "baseline_normG_sign": base_s_ng,
            })

    df_fc = pd.DataFrame(forecast_rows)
    fc_path = DATA_DIR / "b2_frozen_forecast.csv"
    df_fc.to_csv(fc_path, index=False)

    # Compact summary for held-out points on primary windows
    sum_rows = []
    for hist in ("C128", "N96"):
        for wname in ("1740", "late"):
            sub = df_fc[(df_fc["history"] == hist) & (df_fc["window"] == wname) & (df_fc["is_held_out"] == 1)]
            sum_rows.append({
                "history": hist,
                "window": wname,
                "held_out_count": int(len(sub)),
                "pred_drho_pos": int((sub["pred_drho_sign"] == 1).sum()),
                "pred_drho_neg": int((sub["pred_drho_sign"] == -1).sum()),
                "pred_drho_unres": int((sub["pred_drho_sign"] == 0).sum()),
                "pred_normG_pos": int((sub["pred_normG_sign"] == 1).sum()),
                "pred_normG_neg": int((sub["pred_normG_sign"] == -1).sum()),
                "pred_normG_unres": int((sub["pred_normG_sign"] == 0).sum()),
                "baseline_drho_sign": int(sub["baseline_drho_sign"].iloc[0]),
                "baseline_normG_sign": int(sub["baseline_normG_sign"].iloc[0]),
            })
    df_sum = pd.DataFrame(sum_rows)
    sum_path = DATA_DIR / "b2_frozen_forecast_summary.csv"
    df_sum.to_csv(sum_path, index=False)

    # Write root-relative digest file
    sha_lines = [
        f"{sha256_file(fc_path)}  {fc_path.relative_to(REPO)}",
        f"{sha256_file(sum_path)}  {sum_path.relative_to(REPO)}",
    ]
    (DATA_DIR / "b2_frozen_forecast.sha256").write_text("\n".join(sha_lines) + "\n", encoding="utf-8")

    print("=== Frozen B2 Forecast Summary (Held-out 6 points/history, Primary Windows) ===")
    print(df_sum.to_string(index=False))
    print("\n=== Primary Window Details (All 18 starts, 128k) ===")
    p_sub = df_fc[df_fc["is_primary"] == 1][["id", "tick", "is_held_out", "window", "s_beta", "pred_drho_128", "pred_drho_sign", "pred_normG_128", "pred_normG_sign"]]
    print(p_sub.to_string(index=False))


if __name__ == "__main__":
    main()
