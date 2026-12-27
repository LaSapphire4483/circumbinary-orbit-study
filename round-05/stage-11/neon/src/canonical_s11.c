/*
 * Round 05 Stage 10 (Neon Independent) — Exact Step-Boundary Switch, C1 Smooth Ramp & Fast Batch Width Engine
 *
 * Implements:
 *   1. Exact 16D inertial 4-body (S1, S2, Outer, massless Planet) equations of motion with exact
 *      split-step binary homothety contraction schedule.
 *   2. Exact pole-cancelled non-singular Hansen Chebyshev Hamiltonian H_{k, L}(q, p; d, lam_b)
 *      for ANY spatial multipole truncation order L in {2, 4, 6, 8, 10, 12, 14, 16, 18, 20} and
 *      arbitrary linear combination of harmonics k in {10, 11, 12}:
 *        H_mod = dw10 * H_{10, L} + dw11 * H_{11, L} + dw12 * H_{12, L}
 *              + dw_sham * H_{k_sham, L}(psi + omega_sham * t)
 *      valid cleanly on e in [0, 0.50] (u = e^2 <= 0.25) with exact analytic Reverse-Mode AD for
 *      BOTH canonical position & momentum corrections:
 *        dq/dt = p + dH_mod/dp,   dp/dt = a_4body - dH_mod/dq.
 *   3. Dual exact integrators:
 *        - Adaptive 8th-order Fehlberg RKF7(8) (rtol, atol)
 *        - Fixed-step 8th-order RK8 with exact integer `steps_per_seg` per segment, guaranteeing
 *          bit-identical massive-body trajectories (S1, S2, Outer) across all L and intervention arms.
 *
 * Compile:
 *   gcc -O3 -march=native -Wall -Wextra -shared -fPIC canonical_s10.c -lm -o libcanonical_s10.so
 */

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "../../../stage-8/neon/src/hansen_s8_L20.h"

#define G_ASTRO (39.478417604357434475337963999505) /* 4 * pi^2 */
#define M_STAR  (0.5)
#define M_BIN   (1.0)
#define MU_BIN  (G_ASTRO * M_BIN)

typedef struct {
    int max_L;             /* Even spatial truncation order in {2, 4, ..., 20} */
    int has_outer;         /* 1 = 4-body (m_out=0.03), 0 = static 3-body Jacobi test */
    int do_kicks;          /* 1 = migrating binary homothety contraction, 0 = static */
    double m_out;          /* 0.03 for 4-body, 0.0 for static 3-body */
    double dw10;           /* w10 - 1 */
    double dw11;           /* w11 - 1 */
    double dw12;           /* w12 - 1 */
    double dw_sham;        /* optional detuned sham coefficient (0.0 if inactive) */
    int k_sham;            /* harmonic index in {10, 11, 12} for sham */
    double omega_sham;     /* rad/yr detuning for sham */
    double t_ramp_start;   /* ramp or step start time (yr) */
    double t_ramp_dur;     /* ramp duration (yr); <=0 means abrupt step switch at t_ramp_start */
    int step_active;       /* for abrupt switches (t_ramp_dur <= 0): 0 before t_ramp_start, 1 at/after */
    int fixed_steps_seg;   /* 0 = adaptive RKF7(8); > 0 = exact fixed-step RK8 with N steps per segment */
    int64_t *guard_hits;   /* optional out-of-domain guard hit counter */
    int64_t *n_accept;     /* optional accepted step counter */
    int64_t *n_reject;     /* optional rejected step counter */
} S10Cfg;

static inline void cmul(double ar, double ai, double br, double bi, double *rr, double *ri) {
    *rr = ar * br - ai * bi;
    *ri = ar * bi + ai * br;
}

static inline void cpow_int_pos(double br, double bi, int p, double *rr, double *ri) {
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

static inline void precompute_cheb_basis(double u, double T[S8_CHEB_DEG + 1], double dTdu[S8_CHEB_DEG + 1]) {
    const double scale = 2.0 / S8_U_MAX;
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
    for (int d = 0; d <= S8_CHEB_DEG; ++d) {
        dTdu[d] = scale * dTx[d];
    }
}

/* Evaluate pole-cancelled P_{l,k}(u) = Q_{l,k}(u) / (1 - u)^(l+2) and dP/du */
static inline void eval_P_lk(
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

/* Accumulate a single harmonic k in {10, 11, 12} summed over even l = 2..max_L */
static double accum_harmonic_s10(
    int k, double w_scale, int max_L, double inv_a, double alpha2, double inv_1mu,
    const double T[S8_CHEB_DEG + 1], const double dTdu[S8_CHEB_DEG + 1],
    double lr, double li, double ex, double ey, double ebr, double ebi,
    double *g_inva, double *g_u, double *g_lr, double *g_li, double *g_ex, double *g_ey
) {
    if (w_scale == 0.0) return 0.0;
    const int ki = k - S8_K_MIN;
    const int m = k - 2; /* in {8, 9, 10} */

    /* Sum even multipoles l = 2, 4, ..., max_L */
    double amp = 0.0;       /* sum_l C_{l,2} alpha^l P_{l,k}(u) */
    double dAmp_du = 0.0;   /* d(amp)/du */
    double sum_lp1_t = 0.0; /* sum_l (l + 1) * t_l = d(inv_a * amp)/d(inv_a) */

    double alpha_pow = alpha2; /* alpha^2 for li=0 (l=2) */
    double inv_1mu_2 = inv_1mu * inv_1mu;
    double inv_1mu_pow = inv_1mu_2 * inv_1mu_2; /* (1-u)^{-4} for li=0 (l=2) */

    for (int idx_l = 0; idx_l < S8_NL; ++idx_l) {
        int l_ord = S8_L_ORDERS[idx_l];
        if (l_ord > max_L) break;
        double P, dP;
        eval_P_lk(idx_l, ki, inv_1mu, inv_1mu_pow, T, dTdu, &P, &dP);
        double fac = S8_C_L2[idx_l] * alpha_pow;
        double tl = fac * P;
        amp += tl;
        dAmp_du += fac * dP;
        sum_lp1_t += (double)(l_ord + 1) * tl;

        alpha_pow *= alpha2;
        inv_1mu_pow *= inv_1mu_2;
    }

    /* Complex angular/eccentricity powers:
     *   l^k = (lr + i*li)^k,  Z = (ex - i*ey)^m,  eb = exp(i*ang_b)
     *   R = l^k * eb,  Q = eb * Z,  W = R * Z
     */
    double lkm1_r, lkm1_i, lk_r, lk_i;
    cpow_int_pos(lr, li, k - 1, &lkm1_r, &lkm1_i);
    cmul(lkm1_r, lkm1_i, lr, li, &lk_r, &lk_i);

    double zm1_r, zm1_i, z_r, z_i;
    cpow_int_pos(ex, -ey, m - 1, &zm1_r, &zm1_i);
    cmul(zm1_r, zm1_i, ex, -ey, &z_r, &z_i);

    double Rr, Ri, Qr, Qi, Wr, Wi;
    cmul(lk_r, lk_i, ebr, ebi, &Rr, &Ri);
    cmul(ebr, ebi, z_r, z_i, &Qr, &Qi);
    cmul(Rr, Ri, z_r, z_i, &Wr, &Wi);

    const double pref = -w_scale * MU_BIN;
    const double val = pref * inv_a * amp * Wr;

    *g_inva += pref * sum_lp1_t * Wr;
    *g_u    += pref * inv_a * dAmp_du * Wr;

    const double g_Wr = pref * inv_a * amp;

    /* d(Wr)/d(lr, li) */
    double dWl_r, dWl_i;
    cmul(lkm1_r, lkm1_i, Qr, Qi, &dWl_r, &dWl_i);
    *g_lr +=  g_Wr * (double)k * dWl_r;
    *g_li += -g_Wr * (double)k * dWl_i;

    /* d(Wr)/d(ex, ey) where Z = (ex - i*ey)^m */
    double dWz_r, dWz_i;
    cmul(Rr, Ri, zm1_r, zm1_i, &dWz_r, &dWz_i);
    *g_ex += g_Wr * (double)m * dWz_r;
    *g_ey += g_Wr * (double)m * dWz_i;

    return val;
}

static inline double eval_ramp_factor_s10(double t, const S10Cfg *cfg) {
    if (cfg->t_ramp_dur <= 0.0) {
        return cfg->step_active ? 1.0 : 0.0;
    }
    double s = (t - cfg->t_ramp_start) / cfg->t_ramp_dur;
    if (s <= 0.0) return 0.0;
    if (s >= 1.0) return 1.0;
    return 0.5 * (1.0 - cos(3.14159265358979323846 * s));
}

static double eval_H_mod_grad_s10(
    double qx, double qy, double px, double py,
    double a_b, double lam_b, double t, const S10Cfg *cfg,
    double grad[4]
) {
    if (cfg->dw10 == 0.0 && cfg->dw11 == 0.0 && cfg->dw12 == 0.0 && cfg->dw_sham == 0.0) {
        grad[0] = grad[1] = grad[2] = grad[3] = 0.0;
        return 0.0;
    }
    double f_ramp = eval_ramp_factor_s10(t, cfg);
    if (f_ramp <= 0.0) {
        grad[0] = grad[1] = grad[2] = grad[3] = 0.0;
        return 0.0;
    }
    double dw10_eff = f_ramp * cfg->dw10;
    double dw11_eff = f_ramp * cfg->dw11;
    double dw12_eff = f_ramp * cfg->dw12;
    double dwsh_eff = f_ramp * cfg->dw_sham;

    double r2 = qx * qx + qy * qy;
    double r = sqrt(r2);
    double rho = 1.0 / r;
    double v2 = px * px + py * py;
    double inv_a = 2.0 * rho - v2 / MU_BIN;
    if (!(inv_a > 0.2) || !isfinite(inv_a)) {
        if (cfg->guard_hits) (*(cfg->guard_hits))++;
        grad[0] = grad[1] = grad[2] = grad[3] = 0.0;
        return 0.0;
    }
    double a = 1.0 / inv_a;

    double h = qx * py - qy * px;
    double ex = (py * h) / MU_BIN - qx * rho;
    double ey = -(px * h) / MU_BIN - qy * rho;
    double u = ex * ex + ey * ey;
    if (!(u < S8_U_MAX) || !isfinite(u)) {
        if (cfg->guard_hits) (*(cfg->guard_hits))++;
        grad[0] = grad[1] = grad[2] = grad[3] = 0.0;
        return 0.0;
    }

    double eta = sqrt(1.0 - u);
    double beta = 1.0 / (1.0 + eta);
    double D = qx * px + qy * py;
    double s_a = sqrt(MU_BIN * a);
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

    double T_cheb[S8_CHEB_DEG + 1], dT_cheb[S8_CHEB_DEG + 1];
    precompute_cheb_basis(u, T_cheb, dT_cheb);

    double val = 0.0;
    double g_inva = 0.0, g_u = 0.0, g_lr = 0.0, g_li = 0.0, g_ex = 0.0, g_ey = 0.0;

    double ang_b0 = -2.0 * lam_b;
    double ebr0 = cos(ang_b0), ebi0 = sin(ang_b0);

    if (dw10_eff != 0.0) {
        val += accum_harmonic_s10(
            10, dw10_eff, cfg->max_L, inv_a, alpha2, inv_1mu, T_cheb, dT_cheb,
            lr, li, ex, ey, ebr0, ebi0, &g_inva, &g_u, &g_lr, &g_li, &g_ex, &g_ey
        );
    }
    if (dw11_eff != 0.0) {
        val += accum_harmonic_s10(
            11, dw11_eff, cfg->max_L, inv_a, alpha2, inv_1mu, T_cheb, dT_cheb,
            lr, li, ex, ey, ebr0, ebi0, &g_inva, &g_u, &g_lr, &g_li, &g_ex, &g_ey
        );
    }
    if (dw12_eff != 0.0) {
        val += accum_harmonic_s10(
            12, dw12_eff, cfg->max_L, inv_a, alpha2, inv_1mu, T_cheb, dT_cheb,
            lr, li, ex, ey, ebr0, ebi0, &g_inva, &g_u, &g_lr, &g_li, &g_ex, &g_ey
        );
    }
    if (dwsh_eff != 0.0) {
        double ang_sh = -2.0 * lam_b + cfg->omega_sham * t;
        val += accum_harmonic_s10(
            cfg->k_sham, dwsh_eff, cfg->max_L, inv_a, alpha2, inv_1mu, T_cheb, dT_cheb,
            lr, li, ex, ey, cos(ang_sh), sin(ang_sh), &g_inva, &g_u, &g_lr, &g_li, &g_ex, &g_ey
        );
    }

    /* Exact Reverse-Mode AD backprop to (qx, qy, px, py) */
    double g_cF = g_lr * cS - g_li * sS;
    double g_sF = g_lr * sS + g_li * cS;
    double g_cS = g_lr * cF + g_li * sF;
    double g_sS = g_lr * sF - g_li * cF;
    double g_Se = g_sS * cS - g_cS * sS;

    double g_qx = g_cF * inv_a;
    double g_qy = g_sF * inv_a;
    g_inva += g_cF * qx + g_sF * qy;
    g_ex   += g_cF + g_sF * bS;
    g_ey   += g_sF - g_cF * bS;
    double g_bS = g_sF * ex - g_cF * ey;

    double g_beta = g_bS * Se;
    g_Se += g_bS * beta;

    double g_D = g_Se / s_a;
    g_inva += g_Se * (0.5 * Se * a);
    g_qx += g_D * px;
    g_qy += g_D * py;
    double g_px = g_D * qx;
    double g_py = g_D * qy;

    double g_eta = -g_beta * beta * beta;
    g_u += -0.5 * g_eta / eta;
    g_ex += 2.0 * g_u * ex;
    g_ey += 2.0 * g_u * ey;

    double g_h = (g_ex * py - g_ey * px) / MU_BIN;
    g_px += -g_ey * h / MU_BIN;
    g_py +=  g_ex * h / MU_BIN;
    g_qx += -g_ex * rho;
    g_qy += -g_ey * rho;
    double g_rho = -(g_ex * qx + g_ey * qy);

    g_qx +=  g_h * py;
    g_qy += -g_h * px;
    g_px += -g_h * qy;
    g_py +=  g_h * qx;

    g_rho += 2.0 * g_inva;
    g_px  += -2.0 * g_inva * px / MU_BIN;
    g_py  += -2.0 * g_inva * py / MU_BIN;

    double fac_r = -g_rho * rho * rho * rho;
    g_qx += fac_r * qx;
    g_qy += fac_r * qy;

    grad[0] = g_qx;
    grad[1] = g_qy;
    grad[2] = g_px;
    grad[3] = g_py;
    return val;
}

static void rhs_16d_s10(double t, const double y[16], double dy[16], const S10Cfg *cfg) {
    const double x1 = y[0], y1 = y[1], vx1 = y[2], vy1 = y[3];
    const double x2 = y[4], y2 = y[5], vx2 = y[6], vy2 = y[7];
    const double xo = y[8], yo = y[9], vxo = y[10], vyo = y[11];
    const double xp = y[12], yp = y[13], vxp = y[14], vyp = y[15];

    double dx12 = x2 - x1, dy12 = y2 - y1;
    double r12_2 = dx12 * dx12 + dy12 * dy12;
    double inv_r12_3 = 1.0 / (r12_2 * sqrt(r12_2));

    double ax1 = G_ASTRO * M_STAR * dx12 * inv_r12_3;
    double ay1 = G_ASTRO * M_STAR * dy12 * inv_r12_3;
    double ax2 = -ax1;
    double ay2 = -ay1;
    double axo = 0.0, ayo = 0.0;

    if (cfg->has_outer && cfg->m_out > 0.0) {
        double dx1o = xo - x1, dy1o = yo - y1;
        double r1o_2 = dx1o * dx1o + dy1o * dy1o;
        double inv1o = 1.0 / (r1o_2 * sqrt(r1o_2));

        double dx2o = xo - x2, dy2o = yo - y2;
        double r2o_2 = dx2o * dx2o + dy2o * dy2o;
        double inv2o = 1.0 / (r2o_2 * sqrt(r2o_2));

        ax1 += G_ASTRO * cfg->m_out * dx1o * inv1o;
        ay1 += G_ASTRO * cfg->m_out * dy1o * inv1o;
        ax2 += G_ASTRO * cfg->m_out * dx2o * inv2o;
        ay2 += G_ASTRO * cfg->m_out * dy2o * inv2o;
        axo = -G_ASTRO * M_STAR * (dx1o * inv1o + dx2o * inv2o);
        ayo = -G_ASTRO * M_STAR * (dy1o * inv1o + dy2o * inv2o);
    }

    dy[0] = vx1; dy[1] = vy1; dy[2] = ax1; dy[3] = ay1;
    dy[4] = vx2; dy[5] = vy2; dy[6] = ax2; dy[7] = ay2;
    dy[8] = vxo; dy[9] = vyo; dy[10] = axo; dy[11] = ayo;

    double d1x = xp - x1, d1y = yp - y1;
    double r1_2 = d1x * d1x + d1y * d1y;
    double inv1_3 = 1.0 / (r1_2 * sqrt(r1_2));

    double d2x = xp - x2, d2y = yp - y2;
    double r2_2 = d2x * d2x + d2y * d2y;
    double inv2_3 = 1.0 / (r2_2 * sqrt(r2_2));

    double axp = -G_ASTRO * M_STAR * (d1x * inv1_3 + d2x * inv2_3);
    double ayp = -G_ASTRO * M_STAR * (d1y * inv1_3 + d2y * inv2_3);

    if (cfg->has_outer && cfg->m_out > 0.0) {
        double dox = xp - xo, doy = yp - yo;
        double ro_2 = dox * dox + doy * doy;
        double invo_3 = 1.0 / (ro_2 * sqrt(ro_2));
        axp -= G_ASTRO * cfg->m_out * dox * invo_3;
        ayp -= G_ASTRO * cfg->m_out * doy * invo_3;
    }

    double bcx = 0.5 * (x1 + x2), bcy = 0.5 * (y1 + y2);
    double bcvx = 0.5 * (vx1 + vx2), bcvy = 0.5 * (vy1 + vy2);
    double qx = xp - bcx, qy = yp - bcy;
    double px = vxp - bcvx, py = vyp - bcvy;
    double a_b = sqrt(r12_2);
    double lam_b = atan2(dy12, dx12);

    double grad[4];
    eval_H_mod_grad_s10(qx, qy, px, py, a_b, lam_b, t, cfg, grad);

    /* Exact canonical Hamilton equations: dq/dt = p + dH_mod/dp, dp/dt = a_4body - dH_mod/dq */
    dy[12] = vxp + grad[2];
    dy[13] = vyp + grad[3];
    dy[14] = axp - grad[0];
    dy[15] = ayp - grad[1];
}

static void apply_binary_homothety(double y[16], double scale) {
    double inv_sqrt = 1.0 / sqrt(scale);
    double bcx = 0.5 * (y[0] + y[4]), bcy = 0.5 * (y[1] + y[5]);
    double bcvx = 0.5 * (y[2] + y[6]), bcvy = 0.5 * (y[3] + y[7]);
    double dx = y[4] - y[0], dy = y[5] - y[1];
    double dvx = y[6] - y[2], dvy = y[7] - y[3];

    y[0] = bcx - 0.5 * scale * dx;
    y[1] = bcy - 0.5 * scale * dy;
    y[4] = bcx + 0.5 * scale * dx;
    y[5] = bcy + 0.5 * scale * dy;
    y[2] = bcvx - 0.5 * inv_sqrt * dvx;
    y[3] = bcvy - 0.5 * inv_sqrt * dvy;
    y[6] = bcvx + 0.5 * inv_sqrt * dvx;
    y[7] = bcvy + 0.5 * inv_sqrt * dvy;
}

/* Fehlberg RKF7(8) (adaptive) AND exact-N fixed-step RK8 (common massive-body driver) */
static void rk8_step_raw(double t, double hs, double y[16], double ynew[16], double k[13][16], const S10Cfg *cfg) {
    static const double c[13] = {
        0.0, 2.0/27.0, 1.0/9.0, 1.0/6.0, 5.0/12.0, 0.5,
        5.0/6.0, 1.0/6.0, 2.0/3.0, 1.0/3.0, 1.0, 0.0, 1.0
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
    double yt[16];
    rhs_16d_s10(t, y, k[0], cfg);
    for (int s = 1; s < 13; ++s) {
        for (int i = 0; i < 16; ++i) {
            double sum = 0.0;
            for (int j = 0; j < s; ++j) {
                if (a[s][j] != 0.0) sum += a[s][j] * k[j][i];
            }
            yt[i] = y[i] + hs * sum;
        }
        rhs_16d_s10(t + c[s] * hs, yt, k[s], cfg);
    }
    for (int i = 0; i < 16; ++i) {
        ynew[i] = y[i] + hs * (
            b8[5] * k[5][i] + b8[6] * k[6][i] + b8[7] * k[7][i]
          + b8[8] * k[8][i] + b8[9] * k[9][i] + b8[11] * k[11][i] + b8[12] * k[12][i]
        );
    }
}

static void integrate_interval_s10(
    double *t_ptr, double t_target, double y[16], double *h_ptr,
    double rtol, double atol, int n_fixed_steps, const S10Cfg *cfg
) {
    static const double e_w0 = -41.0 / 840.0;
    double k[13][16], ynew[16];
    double t = *t_ptr;

    if (n_fixed_steps > 0) {
        double t0 = t;
        double dt_tot = t_target - t0;
        double hs = dt_tot / (double)n_fixed_steps;
        for (int n = 0; n < n_fixed_steps; ++n) {
            double tn = t0 + hs * (double)n;
            rk8_step_raw(tn, hs, y, ynew, k, cfg);
            memcpy(y, ynew, 16 * sizeof(double));
            if (cfg->n_accept) (*(cfg->n_accept))++;
        }
        *t_ptr = t_target;
        return;
    }

    double h = *h_ptr;
    if (!(h > 0.0 && h <= 5e-3)) h = 5e-4;
    int n_iter = 0;
    while (t < t_target - 1e-13) {
        if (++n_iter > 20000000) break;
        double hs = h;
        int is_last = 0;
        if (t + hs >= t_target) {
            hs = t_target - t;
            is_last = 1;
        }
        rk8_step_raw(t, hs, y, ynew, k, cfg);
        double err_sq = 0.0;
        for (int i = 0; i < 16; ++i) {
            double ei = hs * (e_w0 * (k[0][i] + k[10][i] - k[11][i] - k[12][i]));
            double sc = atol + rtol * fmax(fabs(y[i]), fabs(ynew[i]));
            double ratio = ei / sc;
            err_sq += ratio * ratio;
        }
        double err = sqrt(err_sq / 16.0);
        if (err <= 1.0 || hs <= 1e-12) {
            t += hs;
            memcpy(y, ynew, 16 * sizeof(double));
            if (cfg->n_accept) (*(cfg->n_accept))++;
            if (!is_last) {
                double fac = (err < 1e-16) ? 2.5 : 0.9 * pow(err, -0.125);
                if (fac > 2.5) fac = 2.5;
                if (fac < 0.2) fac = 0.2;
                h = hs * fac;
                if (h > 5e-3) h = 5e-3;
            }
        } else {
            if (cfg->n_reject) (*(cfg->n_reject))++;
            double fac = 0.9 * pow(err, -1.0 / 7.0);
            if (fac < 0.1) fac = 0.1;
            if (fac > 0.5) fac = 0.5;
            h = hs * fac;
            if (h < 1e-12) h = 1e-12;
        }
    }
    *t_ptr = t;
    *h_ptr = h;
}

/* --- Exported C API --- */

/* 1. Single-point Hamiltonian, canonical delta, and scalar amplitude A_{k,L}(e, alpha) */
void eval_point_s10(
    double qx, double qy, double px, double py,
    double a_b, double lam_b, double t,
    int max_L, double dw10, double dw11, double dw12,
    double dw_sham, int k_sham, double omega_sham,
    double *out_H_mod, double out_grad[4]
) {
    S10Cfg cfg = {max_L, 1, 0, 0.03, dw10, dw11, dw12, dw_sham, k_sham, omega_sham, 0.0, 0.0, 1, 0, NULL, NULL, NULL};
    *out_H_mod = eval_H_mod_grad_s10(qx, qy, px, py, a_b, lam_b, t, &cfg, out_grad);
}

/* 2. Exact scalar real cosine amplitude A_{k,L}(e, alpha) = sum_{l=2..L} C_{l,2} alpha^l X_k^{-(l+1),2}(e) */
double eval_amp_s10(int k, int max_L, double e, double alpha) {
    if (k < S8_K_MIN || k >= S8_K_MIN + S8_NK) return 0.0;
    double u = e * e;
    if (u >= S8_U_MAX) return NAN;
    double T[S8_CHEB_DEG + 1], dT[S8_CHEB_DEG + 1];
    precompute_cheb_basis(u, T, dT);

    int ki = k - S8_K_MIN;
    int m = k - 2;
    double e_pow = pow(e, (double)m);
    double alpha2 = alpha * alpha;
    double alpha_pow = alpha2;
    double inv_1mu = 1.0 / (1.0 - u);
    double inv_1mu_2 = inv_1mu * inv_1mu;
    double inv_1mu_pow = inv_1mu_2 * inv_1mu_2;

    double sum_P = 0.0;
    for (int idx_l = 0; idx_l < S8_NL; ++idx_l) {
        int l_ord = S8_L_ORDERS[idx_l];
        if (l_ord > max_L) break;
        double P, dP;
        eval_P_lk(idx_l, ki, inv_1mu, inv_1mu_pow, T, dT, &P, &dP);
        sum_P += S8_C_L2[idx_l] * alpha_pow * P;
        alpha_pow *= alpha2;
        inv_1mu_pow *= inv_1mu_2;
    }
    return e_pow * sum_P;
}

/* 3. Static 3-body Jacobi-constant conservation audit (m_out=0, do_kicks=0) */
void run_static_jacobi_s10(
    const double y0[16], double t_end, int n_out, double rtol, double atol,
    int max_L, double dw10, double dw11, double dw12,
    double *out_t, double *out_CJ_raw, double *out_CJ_mod, double *out_e
) {
    S10Cfg cfg = {max_L, 0, 0, 0.0, dw10, dw11, dw12, 0.0, 11, 0.0, 0.0, 0.0, 1, 0, NULL, NULL, NULL};
    double y[16];
    memcpy(y, y0, 16 * sizeof(double));
    double a_b0 = hypot(y[4] - y[0], y[5] - y[1]);
    double n_b = sqrt(MU_BIN / (a_b0 * a_b0 * a_b0));

    double t = 0.0, h = 5e-4;
    for (int i = 0; i <= n_out; ++i) {
        double ti = (t_end * i) / (double)n_out;
        if (i > 0) integrate_interval_s10(&t, ti, y, &h, rtol, atol, 0, &cfg);
        double bcx = 0.5 * (y[0] + y[4]), bcy = 0.5 * (y[1] + y[5]);
        double bcvx = 0.5 * (y[2] + y[6]), bcvy = 0.5 * (y[3] + y[7]);
        double qx = y[12] - bcx, qy = y[13] - bcy;
        double px = y[14] - bcvx, py = y[15] - bcvy;
        double r1 = hypot(y[12] - y[0], y[13] - y[1]);
        double r2 = hypot(y[12] - y[4], y[13] - y[5]);
        double H3 = 0.5 * (px * px + py * py) - G_ASTRO * M_STAR * (1.0 / r1 + 1.0 / r2);
        double Lz = qx * py - qy * px;
        double a_b = hypot(y[4] - y[0], y[5] - y[1]);
        double lam_b = atan2(y[5] - y[1], y[4] - y[0]);
        double gtmp[4];
        double Hmod = eval_H_mod_grad_s10(qx, qy, px, py, a_b, lam_b, t, &cfg, gtmp);
        double r = hypot(qx, qy);
        double ex = (py * Lz) / MU_BIN - qx / r;
        double ey = -(px * Lz) / MU_BIN - qy / r;

        out_t[i] = t;
        out_CJ_raw[i] = H3 - n_b * Lz;
        out_CJ_mod[i] = (H3 + Hmod) - n_b * Lz;
        out_e[i] = hypot(ex, ey);
    }
}

/* 4. Segment-boundary 16D propagator (adaptive RKF7(8) OR exact-N fixed-step RK8 common driver)
 *    Also supports optional sub-segment dense output (`sub_per_seg >= 1`, e.g., 1600 for Hann smoothing).
 */
/* 4. Vectorized fast nominal bare half-width evaluator da_k/a = sqrt((16/3)*|A_{k,L}(e, alpha)|) */
void eval_widths_batch_s10(
    int n, const double *e_arr, const double *alpha_arr, int max_L,
    double *hw10, double *hw11, double *hw12
) {
    const double c163 = 16.0 / 3.0;
    for (int i = 0; i < n; ++i) {
        double e = e_arr[i];
        double al = alpha_arr[i];
        if (!(e >= 0.0) || e >= 0.499999999) {
            hw10[i] = NAN; hw11[i] = NAN; hw12[i] = NAN;
            continue;
        }
        double u = e * e;
        double T[S8_CHEB_DEG + 1], dT[S8_CHEB_DEG + 1];
        precompute_cheb_basis(u, T, dT);
        double alpha2 = al * al;
        double inv_1mu = 1.0 / (1.0 - u);
        double inv_1mu_2 = inv_1mu * inv_1mu;
        double e8 = u * u * u * u;
        double e_pows[3] = {e8, e8 * e, e8 * u};
        double sums[3] = {0.0, 0.0, 0.0};
        double alpha_pow = alpha2;
        double inv_1mu_pow = inv_1mu_2 * inv_1mu_2;
        for (int idx_l = 0; idx_l < S8_NL; ++idx_l) {
            int l_ord = S8_L_ORDERS[idx_l];
            if (l_ord > max_L) break;
            double c_al = S8_C_L2[idx_l] * alpha_pow;
            for (int ki = 0; ki < 3; ++ki) {
                double P, dP;
                eval_P_lk(idx_l, ki, inv_1mu, inv_1mu_pow, T, dT, &P, &dP);
                sums[ki] += c_al * P;
            }
            alpha_pow *= alpha2;
            inv_1mu_pow *= inv_1mu_2;
        }
        hw10[i] = sqrt(c163 * fabs(e_pows[0] * sums[0]));
        hw11[i] = sqrt(c163 * fabs(e_pows[1] * sums[1]));
        hw12[i] = sqrt(c163 * fabs(e_pows[2] * sums[2]));
    }
}

/* Helper: integrate [t, t_aim] while aligning any internal event knot (t_ramp_start or t_ramp_end)
 * strictly onto exact RK step boundaries without applying any extra binary homothety kick.
 */
static void integrate_with_knots_s10(
    double *t, double t_aim, double y[16], double *h,
    double rtol, double atol, int fixed_steps_sub, S10Cfg *cfg
) {
    const double eps = 1e-13 * (1.0 + fabs(t_aim));
    double knots[2];
    int nk = 0;
    if (cfg->t_ramp_dur <= 0.0) {
        if (cfg->t_ramp_start > *t + eps && cfg->t_ramp_start < t_aim - eps) {
            knots[nk++] = cfg->t_ramp_start;
        }
    } else {
        double t_e1 = cfg->t_ramp_start;
        double t_e2 = cfg->t_ramp_start + cfg->t_ramp_dur;
        if (t_e1 > *t + eps && t_e1 < t_aim - eps) knots[nk++] = t_e1;
        if (t_e2 > *t + eps && t_e2 < t_aim - eps) knots[nk++] = t_e2;
    }

    double t_start_sub = *t;
    double dt_sub_tot = t_aim - t_start_sub;
    int steps_rem = fixed_steps_sub;

    for (int i = 0; i <= nk; ++i) {
        double t_target = (i < nk) ? knots[i] : t_aim;
        if (cfg->t_ramp_dur <= 0.0) {
            cfg->step_active = (*t >= cfg->t_ramp_start - eps) ? 1 : 0;
        } else {
            cfg->step_active = 1;
        }
        int n_st = 0;
        if (fixed_steps_sub > 0) {
            if (i == nk) {
                n_st = (steps_rem > 0) ? steps_rem : 1;
            } else {
                double frac = (t_target - *t) / dt_sub_tot;
                n_st = (int)llround(frac * (double)fixed_steps_sub);
                if (n_st < 1) n_st = 1;
                if (n_st >= steps_rem) n_st = (steps_rem > 1) ? (steps_rem - 1) : 1;
                steps_rem -= n_st;
            }
        }
        integrate_interval_s10(t, t_target, y, h, rtol, atol, n_st, cfg);
    }
    if (cfg->t_ramp_dur <= 0.0) {
        cfg->step_active = (*t >= cfg->t_ramp_start - eps) ? 1 : 0;
    }
}

/* 5. Segment-boundary 16D propagator (adaptive RKF7(8) OR exact-N fixed-step RK8)
 *    with exact within-segment switch knot alignment and zero extra homothety kicks.
 */
void run_segments_s10(
    const double y0[16], double t0, int n_segs_run, double seg_dt, double tau_ab,
    double rtol, double atol, int max_L,
    double dw10, double dw11, double dw12,
    double dw_sham, int k_sham, double omega_sham,
    double t_ramp_start, double t_ramp_dur,
    int fixed_steps_seg, int sub_per_seg,
    double *out_states,   /* shape (n_segs_run * sub_per_seg + 1) * 16 */
    double *out_t,        /* shape (n_segs_run * sub_per_seg + 1) */
    int64_t *out_guard_hits, int64_t *out_n_accept, int64_t *out_n_reject
) {
    if (sub_per_seg < 1) sub_per_seg = 1;
    int64_t gh = 0, na = 0, nr = 0;
    const double eps = 1e-13 * (1.0 + fabs(t0));
    int init_active = (t_ramp_dur <= 0.0) ? ((t0 >= t_ramp_start - eps) ? 1 : 0) : 1;
    S10Cfg cfg = {
        max_L, 1, 1, 0.03,
        dw10, dw11, dw12, dw_sham, k_sham, omega_sham,
        t_ramp_start, t_ramp_dur, init_active,
        fixed_steps_seg, &gh, &na, &nr
    };
    double y[16];
    memcpy(y, y0, 16 * sizeof(double));
    double t = t0, h = 5e-4;
    memcpy(out_states, y, 16 * sizeof(double));
    out_t[0] = t;

    size_t out_idx = 0;
    for (int s = 0; s < n_segs_run; ++s) {
        double t_prev = t;
        double t_seg_end = t0 + seg_dt * (double)(s + 1);
        double dt_seg = t_seg_end - t_prev;
        apply_binary_homothety(y, exp(0.5 * dt_seg / tau_ab));

        int steps_per_sub = (fixed_steps_seg > 0) ? (fixed_steps_seg / sub_per_seg) : 0;
        if (fixed_steps_seg > 0 && steps_per_sub < 1) steps_per_sub = 1;

        for (int sub = 1; sub <= sub_per_seg; ++sub) {
            double t_sub_aim = (sub == sub_per_seg)
                ? t_seg_end
                : (t_prev + dt_seg * ((double)sub / (double)sub_per_seg));
            integrate_with_knots_s10(&t, t_sub_aim, y, &h, rtol, atol, steps_per_sub, &cfg);
            if (sub == sub_per_seg) {
                double dt_rem = (t - t_prev) - 0.5 * dt_seg;
                apply_binary_homothety(y, exp(dt_rem / tau_ab));
            }
            out_idx++;
            memcpy(out_states + out_idx * 16, y, 16 * sizeof(double));
            out_t[out_idx] = t;
        }
    }

    *out_guard_hits = gh;
    *out_n_accept = na;
    *out_n_reject = nr;
}

/* 6. Stage 11 telemetry propagator: identical physics & knot alignment to run_segments_s10,
 *    additionally recording per-segment accepted/rejected steps, guard hits, and total homothety kicks.
 */
void run_segments_s11(
    const double y0[16], double t0, int n_segs_run, double seg_dt, double tau_ab,
    double rtol, double atol, int max_L,
    double dw10, double dw11, double dw12,
    double dw_sham, int k_sham, double omega_sham,
    double t_ramp_start, double t_ramp_dur,
    int fixed_steps_seg, int sub_per_seg,
    double *out_states,       /* shape (n_segs_run * sub_per_seg + 1) * 16 */
    double *out_t,            /* shape (n_segs_run * sub_per_seg + 1) */
    int64_t *out_seg_accept,  /* shape n_segs_run */
    int64_t *out_seg_reject,  /* shape n_segs_run */
    int64_t *out_seg_guards,  /* shape n_segs_run */
    int64_t *out_homothety_kicks,
    int64_t *out_guard_hits, int64_t *out_n_accept, int64_t *out_n_reject
) {
    if (sub_per_seg < 1) sub_per_seg = 1;
    int64_t gh = 0, na = 0, nr = 0, hk = 0;
    const double eps = 1e-13 * (1.0 + fabs(t0));
    int init_active = (t_ramp_dur <= 0.0) ? ((t0 >= t_ramp_start - eps) ? 1 : 0) : 1;
    S10Cfg cfg = {
        max_L, 1, 1, 0.03,
        dw10, dw11, dw12, dw_sham, k_sham, omega_sham,
        t_ramp_start, t_ramp_dur, init_active,
        fixed_steps_seg, &gh, &na, &nr
    };
    double y[16];
    memcpy(y, y0, 16 * sizeof(double));
    double t = t0, h = 5e-4;
    memcpy(out_states, y, 16 * sizeof(double));
    out_t[0] = t;

    size_t out_idx = 0;
    for (int s = 0; s < n_segs_run; ++s) {
        int64_t na0 = na, nr0 = nr, gh0 = gh;
        double t_prev = t;
        double t_seg_end = t0 + seg_dt * (double)(s + 1);
        double dt_seg = t_seg_end - t_prev;
        apply_binary_homothety(y, exp(0.5 * dt_seg / tau_ab));
        hk++;

        int steps_per_sub = (fixed_steps_seg > 0) ? (fixed_steps_seg / sub_per_seg) : 0;
        if (fixed_steps_seg > 0 && steps_per_sub < 1) steps_per_sub = 1;

        for (int sub = 1; sub <= sub_per_seg; ++sub) {
            double t_sub_aim = (sub == sub_per_seg)
                ? t_seg_end
                : (t_prev + dt_seg * ((double)sub / (double)sub_per_seg));
            integrate_with_knots_s10(&t, t_sub_aim, y, &h, rtol, atol, steps_per_sub, &cfg);
            if (sub == sub_per_seg) {
                double dt_rem = (t - t_prev) - 0.5 * dt_seg;
                apply_binary_homothety(y, exp(dt_rem / tau_ab));
                hk++;
            }
            out_idx++;
            memcpy(out_states + out_idx * 16, y, 16 * sizeof(double));
            out_t[out_idx] = t;
        }
        if (out_seg_accept) out_seg_accept[s] = na - na0;
        if (out_seg_reject) out_seg_reject[s] = nr - nr0;
        if (out_seg_guards) out_seg_guards[s] = gh - gh0;
    }

    if (out_homothety_kicks) *out_homothety_kicks = hk;
    *out_guard_hits = gh;
    *out_n_accept = na;
    *out_n_reject = nr;
}
