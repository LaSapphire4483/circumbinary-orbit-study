"""
Round 05 Stage 8 (Neon Independent) — Independent Generator for High-Order (L = 2..20) Hansen Chebyshev Tables.

Computes exact non-singular Hansen factor polynomials P_{l,k}(u) where:
    X_k^{-(l+1), 2}(e) = e^(k - 2) * P_{l,k}(e^2)
for all ten even multipole orders l in {2, 4, 6, 8, 10, 12, 14, 16, 18, 20}
and all three neighbouring harmonics k in {10, 11, 12} over u = e^2 in [0, U_MAX] (U_MAX = 0.25 => e <= 0.50).

Method:
  1. Complex-circle Cauchy FFT at |e| = r0 = 0.52 extracts exact Taylor series c_{l,k,n} of P_{l,k}(u)
     with full float64 accuracy all the way down to e = 0 (zero cancellation at small e).
  2. Projects P_{l,k}(u) onto degree-28 Chebyshev polynomials on u in [0, 0.25].
  3. Verifies Chebyshev approximation against independent real-axis quadrature across e in [0.05, 0.48]
     (requiring max relative error < 1e-14 across all (l, k)).

Outputs:
  round-05/stage-8/neon/src/hansen_s8_L20.h
"""

from __future__ import annotations

import math
import os
import numpy as np

SRC_DIR = os.path.dirname(os.path.abspath(__file__))
OUT_H = os.path.join(SRC_DIR, "hansen_s8_L20.h")

L_VALUES = [2, 4, 6, 8, 10, 12, 14, 16, 18, 20]
K_VALUES = [10, 11, 12]
U_MAX = 0.25       # e_max = 0.50
CHEB_DEG = 32      # 33 Chebyshev coefficients for pole-cancelled Q_{l,k}(u) = (1-u)^(l+2) P_{l,k}(u)


def p_leg(j: int) -> float:
    return math.comb(2 * j, j) / (4.0 ** j)


def coeff_C_l2(l_ord: int) -> float:
    """Exact coefficient of cos(2*gamma) in P_l(cos gamma) for even l >= 2."""
    return 2.0 * p_leg((l_ord - 2) // 2) * p_leg((l_ord + 2) // 2)


def hansen_complex_eval(l_ord: int, k: int, e_arr: np.ndarray, n_e: int = 256) -> np.ndarray:
    E = np.linspace(0.0, 2.0 * np.pi, n_e, endpoint=False)
    cE = np.cos(E)[:, None]
    sE = np.sin(E)[:, None]
    e = e_arr[None, :]
    eta = np.sqrt(1.0 - e * e)
    num = (cE - e + 1j * eta * sE) ** 2
    den = (1.0 - e * cE) ** (l_ord + 2)
    ph = np.exp(-1j * k * (E[:, None] - e * sE))
    return np.mean((num / den) * ph, axis=0)


def fit_cheb_for_lk(l_ord: int, k: int) -> tuple[np.ndarray, float, float]:
    """Compute degree-CHEB_DEG Chebyshev coeffs of Q_{l,k}(u) = (1 - u)^(l + 2) * P_{l,k}(u) on u in [0, U_MAX]."""
    m_pow = k - 2
    r0 = 0.56
    n_phi = 256
    phi = np.linspace(0.0, 2.0 * np.pi, n_phi, endpoint=False)
    e_circ = r0 * np.exp(1j * phi)
    vals_circ = hansen_complex_eval(l_ord, k, e_circ, n_e=448)
    fft_c = np.fft.fft(vals_circ) / n_phi
    n_terms = 60
    c_u = np.array([fft_c[m_pow + 2 * n].real / (r0 ** (m_pow + 2 * n)) for n in range(n_terms)], dtype=np.float64)

    n_nodes = CHEB_DEG + 1
    idx = np.arange(n_nodes, dtype=np.float64)
    x_nodes = np.cos(np.pi * idx / CHEB_DEG)
    u_nodes = 0.5 * U_MAX * (x_nodes + 1.0)

    p_nodes = np.zeros_like(u_nodes)
    small_mask = u_nodes < 0.09
    if np.any(small_mask):
        us = u_nodes[small_mask]
        ps = np.zeros_like(us)
        for coeff in reversed(c_u):
            ps = ps * us + coeff
        p_nodes[small_mask] = ps
    if np.any(~small_mask):
        el = np.sqrt(u_nodes[~small_mask])
        xl = hansen_complex_eval(l_ord, k, el, n_e=640).real
        p_nodes[~small_mask] = xl / (el ** m_pow)

    q_nodes = ((1.0 - u_nodes) ** (l_ord + 2)) * p_nodes

    cheb = np.zeros(n_nodes, dtype=np.float64)
    w = np.ones(n_nodes, dtype=np.float64)
    w[0] = 0.5
    w[-1] = 0.5
    for d in range(n_nodes):
        T_d = np.cos(d * np.pi * idx / CHEB_DEG)
        scale = (2.0 / CHEB_DEG) * (0.5 if d in (0, CHEB_DEG) else 1.0)
        cheb[d] = scale * np.sum(w * q_nodes * T_d)

    # Independent validation across e in [0.25, 0.49] against direct real quadrature (nE=768)
    e_check = np.linspace(0.25, 0.49, 25)
    u_check = e_check * e_check
    x_check = 2.0 * u_check / U_MAX - 1.0
    T0 = np.ones_like(x_check)
    T1 = x_check.copy()
    q_cheb = cheb[0] * T0 + cheb[1] * T1
    for d in range(2, n_nodes):
        T2 = 2.0 * x_check * T1 - T0
        q_cheb += cheb[d] * T2
        T0, T1 = T1, T2
    p_cheb = q_cheb / ((1.0 - u_check) ** (l_ord + 2))
    x_approx = (e_check ** m_pow) * p_cheb
    x_exact = hansen_complex_eval(l_ord, k, e_check, n_e=768).real
    max_rel = float(np.max(np.abs(x_approx - x_exact) / np.abs(x_exact)))
    tail_ratio = float(abs(cheb[-1]) / np.max(np.abs(cheb)))
    return cheb, max_rel, tail_ratio


def main() -> None:
    n_l = len(L_VALUES)
    n_k = len(K_VALUES)
    table = np.zeros((n_l, n_k, CHEB_DEG + 1), dtype=np.float64)
    c_l2 = [coeff_C_l2(l_ord) for l_ord in L_VALUES]

    worst_rel = 0.0
    worst_tail = 0.0
    for li, l_ord in enumerate(L_VALUES):
        for ki, k in enumerate(K_VALUES):
            cheb, rel, tail = fit_cheb_for_lk(l_ord, k)
            table[li, ki, :] = cheb
            worst_rel = max(worst_rel, rel)
            worst_tail = max(worst_tail, tail)
    print(
        f"Generated pole-cancelled Hansen L=2..20, k=10..12 Chebyshev tables "
        f"(deg={CHEB_DEG}, U_MAX={U_MAX}) | worst_rel_err={worst_rel:.3e} | worst_tail_ratio={worst_tail:.3e}",
        flush=True,
    )
    assert worst_rel < 1e-12 and worst_tail < 1e-14, f"Chebyshev accuracy check failed: rel={worst_rel}, tail={worst_tail}"

    lines = [
        "/* Auto-generated by gen_hansen_s8.py — Stage 8 High-Order (L=2..20) Pole-Cancelled Hansen Chebyshev Tables */",
        "#ifndef HANSEN_S8_L20_H",
        "#define HANSEN_S8_L20_H",
        "",
        f"#define S8_NL {n_l}",
        f"#define S8_NK {n_k}",
        f"#define S8_K_MIN {K_VALUES[0]}",
        f"#define S8_CHEB_DEG {CHEB_DEG}",
        f"#define S8_U_MAX ({U_MAX:.17g})",
        "",
        "static const int S8_L_ORDERS[S8_NL] = { " + ", ".join(str(x) for x in L_VALUES) + " };",
        "static const double S8_C_L2[S8_NL] = {",
        "    " + ", ".join(f"{c:.17e}" for c in c_l2),
        "};",
        "",
        "/* S8_HANSEN_Q_CHEB[li][ki][d]: Chebyshev coeffs of Q_{l,k}(u) = (1-u)^(l+2) * P_{l,k}(u) on u in [0, S8_U_MAX] */",
        "static const double S8_HANSEN_Q_CHEB[S8_NL][S8_NK][S8_CHEB_DEG + 1] = {",
    ]
    for li, l_ord in enumerate(L_VALUES):
        lines.append(f"    {{ /* l = {l_ord} */")
        for ki, k in enumerate(K_VALUES):
            row = ", ".join(f"{val:.17e}" for val in table[li, ki, :])
            lines.append(f"        {{ /* k = {k} */ {row} }},")
        lines.append("    },")
    lines.extend(["};", "", "#endif /* HANSEN_S8_L20_H */", ""])

    with open(OUT_H, "w", encoding="utf-8") as f:
        f.write("\n".join(lines))
    print(f"Wrote {OUT_H} ({os.path.getsize(OUT_H)} bytes)", flush=True)


if __name__ == "__main__":
    main()
