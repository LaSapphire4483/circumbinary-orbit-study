/*
 * Round 05 Stage 14 Part B (Neon Independent) — Compensated 10:2 x 11:2 Factorial Propagator
 *
 * Implements Neon's original explicit 13-stage Cooper-Verner RK8 (binary64) on the shared
 * prescribed massive-body ephemeris (round-05/stage-12/shared, commit 0001785):
 *   - Starts from original gravity edge 1300 (states[70]) and integrates 200 segments (1300 -> 1500).
 *   - Uses official ep_double at every internal RK stage; no extra binary contraction.
 *   - Synchronous smooth ramp in segment 1300 from 0.45 H to 0.55 H:
 *       left = 9*N/20, span = N/10, u = ((double)(i - left) + c[s]) / (double)span,
 *       removed fraction = 0 before, (1 - cos(pi*u))/2 during, 1 after.
 *   - Canonical L=20 Hansen perturbation for k=10 (m=8) and k=11 (m=9):
 *       full   : dw10 =  0.0, dw11 =  0.0
 *       drop10 : dw10 = -1.0, dw11 =  0.0
 *       drop11 : dw10 =  0.0, dw11 = -1.0
 *       both   : dw10 = -1.0, dw11 = -1.0  (both gradients evaluated at identical stage state & summed)
 *   - Kahan compensation applied ONLY to the final 4-component state update at every step
 *     for ALL four arms (including full), with compensation cleared at the start of every segment.
 *   - Uniform orbital & finiteness guards evaluated identically across ALL four arms:
 *       reason bit 1: non-finite planet state
 *       reason bit 2: inv_a <= 0.2 (a >= 5 AU or unbound)
 *       reason bit 4: u = e^2 >= S8_U_MAX (0.25, i.e., e >= 0.5)
 *     If a guard fires inside a segment, propagation stops cleanly at the last complete segment
 *     boundary before the guard (never resetting the planet).
 *
 * Compile (strictly no fast-math, no FP contraction):
 *   gcc -std=c11 -O3 -march=native -fno-math-errno -ffp-contract=off -fno-fast-math \
 *       -Wall -Wextra -shared -fPIC factorial_rk8_s14b.c -lm -o libfactorial_rk8_s14b.so
 */

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "../../../stage-12/shared/ephem.h"
#include "../../../stage-8/neon/src/hansen_s8_L20.h"

#define G_ASTRO_D   (0x1.3bd3cc9be45dep+5) /* exact ep_mu.hi == 4*pi^2 in binary64 */
#define M_STAR_D    (0.5)
#define M_OUT_D     (0x1.eb851eb851eb8p-6) /* exact ep_m.hi == 0.03 in binary64 */
#define PI_D        (3.1415926535897932384626433832795)

#define GUARD_NONFINITE (1)
#define GUARD_INV_A     (2)
#define GUARD_U_MAX     (4)

void probe_ep_double(const Cell *grid, int i, double c, int n, double out[12]) {
    ep_double(grid, i, (long double)c, n, out);
}

size_t get_cells_nbytes(void) {
    return (size_t)CELLS * sizeof(Cell);
}

/* ============================================================================
 * General k:2 (k in {10, 11}) Canonical L=20 Hansen Gradient (exact match to Stage 8/12)
 * ============================================================================ */

static inline void cmul_d(double ar, double ai, double br, double bi, double *rr, double *ri) {
    *rr = ar * br - ai * bi;
    *ri = ar * bi + ai * br;
}

static inline void cpow_d(double br, double bi, int p, double *rr, double *ri) {
    double tr = 1.0, ti = 0.0;
    int e = p;
    while (e > 0) {
        if (e & 1) {
            double nr = tr * br - ti * bi;
            ti = tr * bi + ti * br;
            tr = nr;
        }
        double nr = br * br - bi * bi;
        bi = 2.0 * br * bi;
        br = nr;
        e >>= 1;
    }
    *rr = tr;
    *ri = ti;
}

static inline void precompute_cheb_d(double u, double T[S8_CHEB_DEG + 1], double dTdu[S8_CHEB_DEG + 1]) {
    const double scale = 2.0 / (double)S8_U_MAX;
    const double x = scale * u - 1.0;
    const double two_x = 2.0 * x;
    T[0] = 1.0;
    T[1] = x;
    double dTx[S8_CHEB_DEG + 1];
    dTx[0] = 0.0;
    dTx[1] = 1.0;
    for (int d = 2; d <= S8_CHEB_DEG; ++d) {
        T[d] = two_x * T[d - 1] - T[d - 2];
        dTx[d] = 2.0 * T[d - 1] + two_x * dTx[d - 1] - dTx[d - 2];
    }
    for (int d = 0; d <= S8_CHEB_DEG; ++d) dTdu[d] = scale * dTx[d];
}

static inline void eval_P_lk_d(
    int li, int ki, double inv_1mu, double inv_1mu_pow_lp2,
    const double T[S8_CHEB_DEG + 1], const double dTdu[S8_CHEB_DEG + 1],
    double *out_P, double *out_dPdu
) {
    const double *c = S8_HANSEN_Q_CHEB[li][ki];
    double q = 0.0, dq = 0.0;
    for (int d = 0; d <= S8_CHEB_DEG; ++d) {
        q += c[d] * T[d];
        dq += c[d] * dTdu[d];
    }
    const double lp2 = (double)(S8_L_ORDERS[li] + 2);
    *out_P = q * inv_1mu_pow_lp2;
    *out_dPdu = (dq + lp2 * q * inv_1mu) * inv_1mu_pow_lp2;
}

static inline int check_uniform_guard_d(const double bg[12], const double yp[4]) {
    if (!isfinite(yp[0]) || !isfinite(yp[1]) || !isfinite(yp[2]) || !isfinite(yp[3])) {
        return GUARD_NONFINITE;
    }
    const double bcx = 0.5 * (bg[0] + bg[4]);
    const double bcy = 0.5 * (bg[1] + bg[5]);
    const double bcvx = 0.5 * (bg[2] + bg[6]);
    const double bcvy = 0.5 * (bg[3] + bg[7]);
    const double qx = yp[0] - bcx, qy = yp[1] - bcy;
    const double px = yp[2] - bcvx, py = yp[3] - bcvy;
    const double MU = (double)G_ASTRO_D;
    double r2 = qx * qx + qy * qy;
    if (!(r2 > 0.0) || !isfinite(r2)) return GUARD_NONFINITE;
    double r = sqrt(r2);
    double rho = 1.0 / r;
    double v2 = px * px + py * py;
    double inv_a = 2.0 * rho - v2 / MU;
    if (!(inv_a > 0.2) || !isfinite(inv_a)) return GUARD_INV_A;
    double h = qx * py - qy * px;
    double ex = (py * h) / MU - qx * rho;
    double ey = -(px * h) / MU - qy * rho;
    double u = ex * ex + ey * ey;
    if (!(u < (double)S8_U_MAX) || !isfinite(u)) return GUARD_U_MAX;
    return 0;
}

static double eval_Hk_grad_d(
    double qx, double qy, double px, double py, double a_b, double lam_b,
    int k, double dwk_eff, int64_t *guard_hits, int *guard_reason,
    double *out_env, double *out_phi, double grad[4]
) {
    if (dwk_eff == 0.0 && out_env == NULL && out_phi == NULL) {
        grad[0] = grad[1] = grad[2] = grad[3] = 0.0;
        return 0.0;
    }
    const double MU = (double)G_ASTRO_D;
    double r2 = qx * qx + qy * qy;
    double r = sqrt(r2);
    double rho = 1.0 / r;
    double v2 = px * px + py * py;
    double inv_a = 2.0 * rho - v2 / MU;
    if (!(inv_a > 0.2) || !isfinite(inv_a)) {
        if (guard_hits) (*guard_hits)++;
        if (guard_reason) (*guard_reason) |= GUARD_INV_A;
        if (out_env) *out_env = NAN;
        if (out_phi) *out_phi = NAN;
        grad[0] = grad[1] = grad[2] = grad[3] = 0.0;
        return 0.0;
    }
    double a = 1.0 / inv_a;
    double h = qx * py - qy * px;
    double ex = (py * h) / MU - qx * rho;
    double ey = -(px * h) / MU - qy * rho;
    double u = ex * ex + ey * ey;
    if (!(u < (double)S8_U_MAX) || !isfinite(u)) {
        if (guard_hits) (*guard_hits)++;
        if (guard_reason) (*guard_reason) |= GUARD_U_MAX;
        if (out_env) *out_env = NAN;
        if (out_phi) *out_phi = NAN;
        grad[0] = grad[1] = grad[2] = grad[3] = 0.0;
        return 0.0;
    }
    double eta = sqrt(1.0 - u);
    double beta = 1.0 / (1.0 + eta);
    double D = qx * px + qy * py;
    double s_a = sqrt(MU * a);
    double Se = D / s_a;
    double bS = beta * Se;
    double cF = qx * inv_a + ex - bS * ey;
    double sF = qy * inv_a + ey + bS * ex;
    double cS = cos(Se), sS = sin(Se);
    double lr = cF * cS + sF * sS;
    double li = sF * cS - cF * sS;
    double alpha = 0.5 * a_b * inv_a;
    double alpha2 = alpha * alpha;
    double inv_1mu = 1.0 / (1.0 - u);
    double T[S8_CHEB_DEG + 1], dTdu[S8_CHEB_DEG + 1];
    precompute_cheb_d(u, T, dTdu);
    const int ki = k - S8_K_MIN;
    const int m = k - 2; /* m = 8 for k=10; m = 9 for k=11 */
    double amp = 0.0, dAmp_du = 0.0, sum_lp1_t = 0.0;
    double alpha_pow = alpha2;
    double inv_1mu_2 = inv_1mu * inv_1mu;
    double inv_1mu_pow = inv_1mu_2 * inv_1mu_2;
    for (int idx_l = 0; idx_l < S8_NL; ++idx_l) {
        int l_ord = S8_L_ORDERS[idx_l];
        if (l_ord > 20) break;
        double P, dP;
        eval_P_lk_d(idx_l, ki, inv_1mu, inv_1mu_pow, T, dTdu, &P, &dP);
        double fac = S8_C_L2[idx_l] * alpha_pow;
        double tl = fac * P;
        amp += tl;
        dAmp_du += fac * dP;
        sum_lp1_t += (double)(l_ord + 1) * tl;
        alpha_pow *= alpha2;
        inv_1mu_pow *= inv_1mu_2;
    }
    double ebr = cos(-2.0 * lam_b), ebi = sin(-2.0 * lam_b);
    double lkm1_r, lkm1_i, lk_r, lk_i;
    cpow_d(lr, li, k - 1, &lkm1_r, &lkm1_i);
    cmul_d(lkm1_r, lkm1_i, lr, li, &lk_r, &lk_i);
    double zm1_r, zm1_i, z_r, z_i;
    cpow_d(ex, -ey, m - 1, &zm1_r, &zm1_i);
    cmul_d(zm1_r, zm1_i, ex, -ey, &z_r, &z_i);
    double Rr, Ri, Qr, Qi, Wr, Wi;
    cmul_d(lk_r, lk_i, ebr, ebi, &Rr, &Ri);
    cmul_d(ebr, ebi, z_r, z_i, &Qr, &Qi);
    cmul_d(Rr, Ri, z_r, z_i, &Wr, &Wi);
    if (out_env) {
        *out_env = MU * inv_a * fabs(amp) * hypot(Wr, Wi);
    }
    if (out_phi) {
        *out_phi = atan2(Wi, Wr);
    }
    if (dwk_eff == 0.0) {
        grad[0] = grad[1] = grad[2] = grad[3] = 0.0;
        return 0.0;
    }
    const double pref = -dwk_eff * MU;
    const double H_val = pref * inv_a * amp * Wr;
    double g_inva = pref * sum_lp1_t * Wr;
    double g_u = pref * inv_a * dAmp_du * Wr;
    const double g_Wr = pref * inv_a * amp;
    double dWl_r, dWl_i, dWz_r, dWz_i;
    cmul_d(lkm1_r, lkm1_i, Qr, Qi, &dWl_r, &dWl_i);
    double g_lr = g_Wr * (double)k * dWl_r;
    double g_li = -g_Wr * (double)k * dWl_i;
    cmul_d(Rr, Ri, zm1_r, zm1_i, &dWz_r, &dWz_i);
    double g_ex = g_Wr * (double)m * dWz_r;
    double g_ey = g_Wr * (double)m * dWz_i;
    double g_cF = g_lr * cS - g_li * sS;
    double g_sF = g_lr * sS + g_li * cS;
    double g_Se = g_lr * li - g_li * lr;
    double g_qx = g_cF * inv_a, g_qy = g_sF * inv_a;
    g_inva += g_cF * qx + g_sF * qy;
    g_ex += g_cF + g_sF * bS;
    g_ey += g_sF - g_cF * bS;
    double g_bS = -g_cF * ey + g_sF * ex;
    double g_beta = g_bS * Se;
    g_Se += g_bS * beta;
    double g_D = g_Se / s_a;
    g_inva += g_Se * (0.5 * Se * a);
    g_qx += g_D * px;
    g_qy += g_D * py;
    double g_px = g_D * qx, g_py = g_D * qy;
    g_u += g_beta * (0.5 * beta * beta / eta);
    g_ex += 2.0 * g_u * ex;
    g_ey += 2.0 * g_u * ey;
    double g_h = (g_ex * py - g_ey * px) / MU;
    g_py += g_ex * (h / MU);
    g_px -= g_ey * (h / MU);
    g_qx -= g_ex * rho;
    g_qy -= g_ey * rho;
    double g_rho = -(g_ex * qx + g_ey * qy);
    g_qx += g_h * py;
    g_qy += -g_h * px;
    g_px += -g_h * qy;
    g_py += g_h * qx;
    g_rho += 2.0 * g_inva;
    double g_v2 = -g_inva / MU;
    g_px += 2.0 * g_v2 * px;
    g_py += 2.0 * g_v2 * py;
    double inv_r3 = rho * rho * rho;
    g_qx += -g_rho * qx * inv_r3;
    g_qy += -g_rho * qy * inv_r3;
    grad[0] = g_qx;
    grad[1] = g_qy;
    grad[2] = g_px;
    grad[3] = g_py;
    return H_val;
}

static inline double eval_ramp_frac_d(int64_t gstep, double c_stage, int left, int span) {
    if (left < 0) return 0.0;
    if (span <= 0) return (gstep >= (int64_t)left) ? 1.0 : 0.0;
    if (gstep < (int64_t)left) return 0.0;
    if (gstep >= (int64_t)(left + span)) return 1.0;
    double u = ((double)(gstep - (int64_t)left) + c_stage) / (double)span;
    return 0.5 * (1.0 - cos(PI_D * u));
}

static inline void rhs_planet_s14b_d(
    const double bg[12], const double yp[4],
    double dw10_eff, double dw11_eff,
    int64_t *guard_hits, int *guard_reason, double dydt[4]
) {
    /* Uniform guard check across ALL four arms (including full) */
    int gr = check_uniform_guard_d(bg, yp);
    if (gr != 0) {
        if (guard_hits) (*guard_hits)++;
        if (guard_reason) (*guard_reason) |= gr;
        dydt[0] = dydt[1] = dydt[2] = dydt[3] = 0.0;
        return;
    }

    const double x1 = bg[0], y1 = bg[1], vx1 = bg[2], vy1 = bg[3];
    const double x2 = bg[4], y2 = bg[5], vx2 = bg[6], vy2 = bg[7];
    const double xo = bg[8], yo = bg[9];
    const double xp = yp[0], yp_ = yp[1], vxp = yp[2], vyp = yp[3];
    const double gm_star = (double)G_ASTRO_D * (double)M_STAR_D;
    const double gm_out  = (double)G_ASTRO_D * (double)M_OUT_D;
    double dx1p = xp - x1, dy1p = yp_ - y1;
    double r1p_2 = dx1p * dx1p + dy1p * dy1p;
    double inv_r1p_3 = 1.0 / (r1p_2 * sqrt(r1p_2));
    double dx2p = xp - x2, dy2p = yp_ - y2;
    double r2p_2 = dx2p * dx2p + dy2p * dy2p;
    double inv_r2p_3 = 1.0 / (r2p_2 * sqrt(r2p_2));
    double dxop = xp - xo, dyop = yp_ - yo;
    double rop_2 = dxop * dxop + dyop * dyop;
    double inv_rop_3 = 1.0 / (rop_2 * sqrt(rop_2));
    double axp = -gm_star * dx1p * inv_r1p_3 - gm_star * dx2p * inv_r2p_3 - gm_out * dxop * inv_rop_3;
    double ayp = -gm_star * dy1p * inv_r1p_3 - gm_star * dy2p * inv_r2p_3 - gm_out * dyop * inv_rop_3;

    if (dw10_eff != 0.0 || dw11_eff != 0.0) {
        double bcx = 0.5 * (x1 + x2), bcy = 0.5 * (y1 + y2);
        double bcvx = 0.5 * (vx1 + vx2), bcvy = 0.5 * (vy1 + vy2);
        double dx12 = x2 - x1, dy12 = y2 - y1;
        double r12 = sqrt(dx12 * dx12 + dy12 * dy12);
        double lam_b = atan2(dy12, dx12);
        double qx = xp - bcx, qy = yp_ - bcy;
        double px = vxp - bcvx, py = vyp - bcvy;
        double g10[4] = {0.0, 0.0, 0.0, 0.0};
        double g11[4] = {0.0, 0.0, 0.0, 0.0};
        if (dw10_eff != 0.0) {
            eval_Hk_grad_d(qx, qy, px, py, r12, lam_b, 10, dw10_eff, guard_hits, guard_reason, NULL, NULL, g10);
        }
        if (dw11_eff != 0.0) {
            eval_Hk_grad_d(qx, qy, px, py, r12, lam_b, 11, dw11_eff, guard_hits, guard_reason, NULL, NULL, g11);
        }
        /* Keep exact drop10 FP order when dw11_eff == 0.0 for bitwise S12 agreement */
        if (dw11_eff == 0.0) {
            dydt[0] = vxp + g10[2];
            dydt[1] = vyp + g10[3];
            dydt[2] = axp - g10[0];
            dydt[3] = ayp - g10[1];
        } else if (dw10_eff == 0.0) {
            dydt[0] = vxp + g11[2];
            dydt[1] = vyp + g11[3];
            dydt[2] = axp - g11[0];
            dydt[3] = ayp - g11[1];
        } else {
            dydt[0] = vxp + (g10[2] + g11[2]);
            dydt[1] = vyp + (g10[3] + g11[3]);
            dydt[2] = axp - (g10[0] + g11[0]);
            dydt[3] = ayp - (g10[1] + g11[1]);
        }
    } else {
        dydt[0] = vxp;
        dydt[1] = vyp;
        dydt[2] = axp;
        dydt[3] = ayp;
    }
}

/* Exposed diagnostic & unit-test entry points */
void eval_harm_s14b_d(
    double qx, double qy, double px, double py,
    double a_b, double lam_b, int k, double dwk_eff,
    double *out_H_mod, double *out_env, double *out_phi, double out_grad[4]
) {
    *out_H_mod = eval_Hk_grad_d(qx, qy, px, py, a_b, lam_b, k, dwk_eff, NULL, NULL, out_env, out_phi, out_grad);
}

void eval_rhs_s14b_d(
    const double bg[12], const double yp[4],
    double dw10_eff, double dw11_eff,
    double out_dydt[4], int *out_guard_reason
) {
    int64_t gh = 0;
    int gr = 0;
    rhs_planet_s14b_d(bg, yp, dw10_eff, dw11_eff, &gh, &gr, out_dydt);
    if (out_guard_reason) *out_guard_reason = gr;
}

/* ============================================================================
 * Explicit 13-stage Cooper-Verner RK8 (binary64, per-segment Kahan on final update)
 * ============================================================================ */
static void step_rk8_kahan_s14b(
    const Cell *grid, int local_i, int64_t gstep, int n_steps, double hs,
    int left, int span, double dw10, double dw11,
    double yp[4], double kerr[4], int64_t *guard_hits, int *guard_reason
) {
    static const double c[13] = {
        0.0, 2.0/27.0, 1.0/9.0, 1.0/6.0, 5.0/12.0, 0.5, 5.0/6.0,
        1.0/6.0, 2.0/3.0, 1.0/3.0, 1.0, 0.0, 1.0
    };
    static const double a[13][12] = {
        {0},
        {2.0/27.0},
        {1.0/36.0, 1.0/12.0},
        {1.0/24.0, 0.0, 1.0/8.0},
        {5.0/12.0, 0.0, -25.0/16.0, 25.0/16.0},
        {1.0/20.0, 0.0, 0.0, 0.25, 0.2},
        {-25.0/108.0, 0.0, 0.0, 125.0/108.0, -65.0/27.0, 125.0/54.0},
        {31.0/300.0, 0.0, 0.0, 0.0, 61.0/225.0, -2.0/9.0, 13.0/900.0},
        {2.0, 0.0, 0.0, -53.0/6.0, 704.0/45.0, -107.0/9.0, 67.0/90.0, 3.0},
        {-91.0/108.0, 0.0, 0.0, 23.0/108.0, -976.0/135.0, 311.0/54.0, -19.0/60.0, 17.0/6.0, -1.0/12.0},
        {2383.0/4100.0, 0.0, 0.0, -341.0/164.0, 4496.0/1025.0, -301.0/82.0, 2133.0/4100.0, 45.0/82.0, 45.0/164.0, 18.0/41.0},
        {3.0/205.0, 0.0, 0.0, 0.0, 0.0, -6.0/41.0, -3.0/205.0, -3.0/41.0, 3.0/41.0, 6.0/41.0, 0.0},
        {-1777.0/4100.0, 0.0, 0.0, -341.0/164.0, 4496.0/1025.0, -289.0/82.0, 2193.0/4100.0, 51.0/82.0, 33.0/164.0, 12.0/41.0, 0.0, 1.0}
    };
    static const double b8[13] = {
        0.0, 0.0, 0.0, 0.0, 0.0, 34.0/105.0, 9.0/35.0, 9.0/35.0,
        9.0/280.0, 9.0/280.0, 0.0, 41.0/840.0, 41.0/840.0
    };

    double k[13][4], yt[4], bg[12];
    double frac0 = eval_ramp_frac_d(gstep, c[0], left, span);
    ep_double(grid, local_i, (long double)c[0], n_steps, bg);
    rhs_planet_s14b_d(bg, yp, dw10 * frac0, dw11 * frac0, guard_hits, guard_reason, k[0]);
    if (*guard_reason != 0) return;

    for (int s = 1; s < 13; ++s) {
        for (int j = 0; j < 4; ++j) {
            double sum = 0.0;
            for (int l = 0; l < s; ++l) {
                if (a[s][l] != 0.0) sum += a[s][l] * k[l][j];
            }
            yt[j] = yp[j] + hs * sum;
        }
        double fracs = eval_ramp_frac_d(gstep, c[s], left, span);
        ep_double(grid, local_i, (long double)c[s], n_steps, bg);
        rhs_planet_s14b_d(bg, yt, dw10 * fracs, dw11 * fracs, guard_hits, guard_reason, k[s]);
        if (*guard_reason != 0) return;
    }

    for (int j = 0; j < 4; ++j) {
        double inc = hs * (
            b8[5] * k[5][j] + b8[6] * k[6][j] + b8[7] * k[7][j]
          + b8[8] * k[8][j] + b8[9] * k[9][j] + b8[11] * k[11][j] + b8[12] * k[12][j]
        );
        /* Kahan compensation on final 4-component update only (all arms including full) */
        double d = inc - kerr[j];
        double snew = yp[j] + d;
        kerr[j] = (snew - yp[j]) - d;
        yp[j] = snew;
    }
}

int run_factorial_rk8_s14b(
    const char *cache_dir,
    const double yp0[4],
    int n_segs,               /* 200: 1300 -> 1500 */
    int steps_per_seg,        /* 96000 or 128000 */
    double dw10,              /* 0.0 or -1.0 */
    double dw11,              /* 0.0 or -1.0 */
    int left_step,            /* 9*N/20 */
    int span_steps,           /* N/10 */
    int dense_per_seg,        /* 64 */
    double *out_edges,        /* (n_segs + 1) * 4 */
    double *out_dense,        /* n_segs * dense_per_seg * 4 */
    int64_t *out_seg_guards,  /* n_segs */
    int32_t *out_seg_reasons, /* n_segs */
    int64_t *out_seg_steps,   /* n_segs */
    int32_t *out_completed_segs,
    int64_t *out_total_guards,
    int32_t *out_guard_reason,
    int64_t *out_total_steps
) {
    if (n_segs < 1 || steps_per_seg < 1) return -2;
    if (dense_per_seg > 0 && (steps_per_seg % dense_per_seg != 0)) return -3;

    const size_t nbytes = (size_t)CELLS * sizeof(Cell);
    Cell *grid = (Cell *)malloc(nbytes);
    if (!grid) return -1;

    double yp[4];
    for (int j = 0; j < 4; ++j) {
        yp[j] = yp0[j];
        out_edges[j] = yp0[j];
    }

    const double hs = ep_H.hi / (double)steps_per_seg;
    const int dense_stride = (dense_per_seg > 0) ? (steps_per_seg / dense_per_seg) : 0;

    int64_t gh = 0, nst = 0;
    int32_t completed = 0;
    int32_t global_reason = 0;
    char path[1024];

    for (int s = 0; s < n_segs; ++s) {
        snprintf(path, sizeof(path), "%s/%d.cells", cache_dir, 1300 + s);
        FILE *fp = fopen(path, "rb");
        if (!fp) { free(grid); return -(100 + s); }
        size_t got = fread(grid, 1, nbytes, fp);
        fclose(fp);
        if (got != nbytes) { free(grid); return -(1000 + s); }

        int64_t gh0 = gh;
        int64_t st0 = nst;
        int seg_reason = 0;
        double kerr[4] = {0.0, 0.0, 0.0, 0.0}; /* Clear compensation at every segment start */
        size_t dense_base = (size_t)s * (size_t)dense_per_seg;
        size_t sub_idx = 0;

        for (int i = 0; i < steps_per_seg; ++i) {
            int64_t gstep = (int64_t)s * (int64_t)steps_per_seg + (int64_t)i;
            step_rk8_kahan_s14b(
                grid, i, gstep, steps_per_seg, hs, left_step, span_steps,
                dw10, dw11, yp, kerr, &gh, &seg_reason
            );
            nst++;
            if (seg_reason != 0) {
                global_reason |= seg_reason;
                break;
            }
            if (out_dense && dense_stride > 0 && ((i + 1) % dense_stride == 0)) {
                memcpy(out_dense + (dense_base + sub_idx) * 4, yp, 4 * sizeof(double));
                sub_idx++;
            }
        }

        if (out_seg_guards) out_seg_guards[s] = gh - gh0;
        if (out_seg_reasons) out_seg_reasons[s] = seg_reason;
        if (out_seg_steps) out_seg_steps[s] = nst - st0;

        if (seg_reason != 0) {
            /* Stop at the last complete segment boundary before the guard */
            break;
        }

        memcpy(out_edges + (size_t)(s + 1) * 4, yp, 4 * sizeof(double));
        completed = s + 1;
    }

    free(grid);
    if (out_completed_segs) *out_completed_segs = completed;
    if (out_total_guards) *out_total_guards = gh;
    if (out_guard_reason) *out_guard_reason = global_reason;
    if (out_total_steps) *out_total_steps = nst;
    return 0;
}
