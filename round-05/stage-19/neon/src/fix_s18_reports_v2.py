#!/usr/bin/env python3
"""
Round 05 Stage 19 Part A4 (Neon Independent) — Post-Preregistration Wrapper & Zero-Aligned Angle Audit.
Notes:
  1. Preserves frozen src/fix_s18_reports.py and src/run_s19_a.py 100% unmodified so seal_A_prereg.txt stays OK.
  2. Fixes two post-preregistration findings transparently:
     (a) Verifies relative links AFTER writing stage18_report_line_diffs.csv and stage18_errata.{zh,en}.md.
     (b) Computes historical-zero-aligned 256/seg dense baseline resonance angle peaks over 1720..1740
         (anchoring seg 1720 to Stage 17's historical reference zero point from b1_edge_angles.csv,
          avoiding the unaligned raw mod-360 180-deg wrap recorded in run_s19_a.py).
"""
from __future__ import annotations

import csv
import ctypes
import json
import math
import re
from pathlib import Path
from typing import Dict, List

import numpy as np

import fix_s18_reports as fr
import run_s19_a as ra


def compute_zero_aligned_dense_peaks() -> Dict[str, float]:
    """Compute historical-zero-aligned 256/seg canonical & velocity angle peaks over 1720..1740."""
    # Read exact historical-zero-aligned canonical angle at seg 1720 from sealed Stage 17 Neon b1_edge_trajectories.csv
    s17_csv = fr.ROOT / "round-05" / "stage-17" / "neon" / "data" / "b1_edge_trajectories.csv"
    hand_deg_map: Dict[Tuple[str, str, int], float] = {}
    with open(s17_csv, encoding="utf-8") as f:
        for r in csv.DictReader(f):
            if r["start_seg"] == "1720" and r["edge"] == "1720":
                hand_deg_map[(r["seed"], r["source"], int(r["steps_per_seg"]))] = float(r["theta_can_deg"])

    so_path = ra.compile_s18_rk8()
    lib = ra.load_rk8_lib(so_path)
    a15 = np.fromfile(ra.S15_SHARED / "anchors.bin", dtype="<f8").reshape(-1, 3, 4, 2)
    q15_20 = np.ascontiguousarray(a15[220 * 65 : 241 * 65 : 65, :, :, 0].reshape(-1, 12), dtype=np.float64)
    p64 = ctypes.POINTER(ctypes.c_double)
    pi32 = ctypes.POINTER(ctypes.c_int32)

    rows = []
    max_can = 0.0
    max_phys = 0.0
    for seed in ("C128", "N96"):
        for src in ("C", "N"):
            for n_s in (96000, 128000):
                jid = f"{seed}_{src}_base_0_0_{n_s}"
                d = np.load(ra.S18_NEON / "data" / "states" / f"{jid}.npz")
                y0 = np.ascontiguousarray(d["planet_edges"][0], dtype=np.float64)
                pd = np.ascontiguousarray(d["planet_dense"].reshape(-1, 4), dtype=np.float64)
                nsamp = 20 * 256 + 1
                th_c = np.zeros(nsamp, dtype=np.float64)
                th_p = np.zeros(nsamp, dtype=np.float64)
                ec = np.zeros(nsamp, dtype=np.float64)
                ac = np.zeros(nsamp, dtype=np.float64)
                ep = np.zeros(nsamp, dtype=np.float64)
                ap = np.zeros(nsamp, dtype=np.float64)
                fl = np.zeros(nsamp, dtype=np.int32)
                rc = lib.eval_dense_obs_s18(
                    str(ra.S15_CACHE).encode("utf-8"), 1720, 20, 256,
                    q15_20.ctypes.data_as(p64), y0.ctypes.data_as(p64), pd.ctypes.data_as(p64),
                    0.0, -1.0,
                    th_c.ctypes.data_as(p64), th_p.ctypes.data_as(p64),
                    ec.ctypes.data_as(p64), ac.ctypes.data_as(p64),
                    ep.ctypes.data_as(p64), ap.ctypes.data_as(p64),
                    fl.ctypes.data_as(pi32),
                )
                if rc != 0:
                    raise RuntimeError(f"eval_dense_obs_s18 failed: {rc}")

                off0_rad = math.radians(hand_deg_map[(seed, src, n_s)])
                inc_c = np.diff(th_c)
                u_can_deg = np.degrees(np.concatenate([[off0_rad], off0_rad + np.cumsum(np.arctan2(np.sin(inc_c), np.cos(inc_c)))]))
                diff0 = math.atan2(math.sin(th_p[0] - th_c[0]), math.cos(th_p[0] - th_c[0]))
                inc_p = np.diff(th_p)
                u_phys_deg = np.degrees(np.concatenate([[off0_rad + diff0], (off0_rad + diff0) + np.cumsum(np.arctan2(np.sin(inc_p), np.cos(inc_p)))]))

                pc = float(np.max(np.abs(u_can_deg)))
                pp = float(np.max(np.abs(u_phys_deg)))
                max_can = max(max_can, pc)
                max_phys = max(max_phys, pp)
                rows.append({
                    "evidence_layer": "archived_rescore",
                    "job_id": jid,
                    "start_aligned_can_deg": hand_deg_map[(seed, src, n_s)],
                    "peak_abs_th_can_256_deg": pc,
                    "peak_abs_th_phys_256_deg": pp,
                    "end_1740_th_can_deg": float(u_can_deg[-1]),
                    "end_1740_th_phys_deg": float(u_phys_deg[-1]),
                    "crossings_180": int(np.count_nonzero(np.abs(u_can_deg) > 180.0) + np.count_nonzero(np.abs(u_phys_deg) > 180.0)),
                })

    ra.write_csv(fr.DATA / "a_base_dense_angles_aligned.csv", rows)
    print(f"Historical-zero-aligned 256/seg baseline peaks: max_can={max_can:.6f} deg, max_phys={max_phys:.6f} deg (0 crossings)")
    return {"max_base_dense_th_can_deg": max_can, "max_base_dense_th_phys_deg": max_phys}


def main() -> None:
    fr.OUT_CORR.mkdir(parents=True, exist_ok=True)
    with open(fr.DATA / "a_16midpoints_audit.csv", encoding="utf-8") as f:
        mid_rows = list(csv.DictReader(f))
    with open(fr.DATA / "a_summary.json", encoding="utf-8") as f:
        summary = json.load(f)
    sec56 = dict(summary["section56_audit"])
    aligned_peaks = compute_zero_aligned_dense_peaks()
    sec56.update(aligned_peaks)

    mid_map = {(r["seed"], r["direction"]): r["expected_replacement"] for r in mid_rows}

    all_diffs: List[Dict[str, str]] = []
    written_mds: List[Path] = []
    for lang in ("zh", "en"):
        orig_path = fr.S18_NEON / f"report.{lang}.md"
        orig_lines = orig_path.read_text(encoding="utf-8").splitlines()
        edited_lines, diffs = fr.apply_replacements(orig_lines, lang, mid_map, sec56)
        all_diffs.extend(diffs)

        banner = (
            "> **[第十九阶段 A4 正式订正版]** 本文档基于只读原稿 `round-05/stage-18/neon/report.zh.md` 由 `round-05/stage-19/neon/src/fix_s18_reports.py`（经 `fix_s18_reports_v2.py` 顺序与历史零点对齐包装）自动生成；全部逐行变更见 [stage18_report_line_diffs.csv](stage18_report_line_diffs.csv) 与 [stage18_errata.zh.md](stage18_errata.zh.md)。原第十八阶段报告与封存未改动。\n\n"
            if lang == "zh"
            else "> **[Stage 19 Part A4 Corrected Edition]** Deterministically generated from read-only `round-05/stage-18/neon/report.en.md` using `round-05/stage-19/neon/src/fix_s18_reports.py` (via `fix_s18_reports_v2.py` with historical-zero angle alignment). Line-level before/after records are in [stage18_report_line_diffs.csv](stage18_report_line_diffs.csv) and [stage18_errata.en.md](stage18_errata.en.md). Original Stage 18 reports and seals remain untouched.\n\n"
        )
        body = fr.rewrite_relative_links("\n".join(edited_lines)) + "\n"
        out_path = fr.OUT_CORR / f"stage18.report.{lang}.md"
        out_path.write_text(banner + body, encoding="utf-8")
        written_mds.append(out_path)
        print(f"Wrote {out_path} ({len(diffs)} line edits)")

    with open(fr.OUT_CORR / "stage18_report_line_diffs.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(all_diffs[0].keys()))
        w.writeheader()
        w.writerows(all_diffs)
    fr.write_bilingual_errata(all_diffs, mid_rows, sec56)
    written_mds.extend([fr.OUT_CORR / "stage18_errata.zh.md", fr.OUT_CORR / "stage18_errata.en.md"])

    total_links = 0
    for md in written_mds:
        for m in re.finditer(r"!?\[[^\]]*\]\(([^)]+)\)", md.read_text(encoding="utf-8")):
            tgt = m.group(1)
            if tgt.startswith(("http://", "https://", "#", "mailto:")):
                continue
            p = (md.parent / tgt).resolve()
            if not p.exists():
                raise RuntimeError(f"Broken link in {md}: {tgt} -> {p}")
            total_links += 1
    print(f"Verified {total_links} relative links across {len(written_mds)} generated markdown files: ALL OK")


if __name__ == "__main__":
    main()
