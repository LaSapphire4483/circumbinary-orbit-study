/*
 * Round 05 Stage 12 Part A (Neon Independent)
 *   - Independent 13-stage 8th-order Cooper-Verner RK8 propagator under Stage 11 conditions
 *     (4-body inertial states, split-step binary homothety contraction, L20 canonical 10:2 removal).
 *   - Exact integer local-step switch knot alignment (left, span) for both A1 and A2.
 *   - A1: Four final-update Kahan compensated summation modes (reset per segment):
 *       0 = ordinary (no compensation)
 *       1 = mass-only (bodies 0,1,2 -> state indices 0..11)
 *       2 = planet-only (body 3 -> state indices 12..15)
 *       3 = both (all 4 bodies -> state indices 0..15)
 *   - A2: Matched-area, matched-max-slope ramp shape family:
 *       F_eps(u) = x + eps * x * (1 - x) * (2*x - 1)^3,  x = 0.5*(1 - cos(pi*u))
 *       for u in (0, 1), 0 for u <= 0, 1 for u >= 1.
 *   - Records all segment edges (n_segs + 1), dense within-segment samples (64/seg),
 *     and fine segment-0 samples (3200 + 1) for bitwise massive-body verification.
 *   - Strictly does NOT use the Stage 12 shared ephemeris.
 *
 * Compile:
 *   gcc -O3 -march=native -fno-math-errno -ffp-contract=off -Wall -Wextra -shared -fPIC \
 *       canonical_s12_a.c -lm -o libcanonical_s12_a.so
 */

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "../../../stage-8/neon/src/hansen_s8_L20.h"

#define G_ASTRO (39.478417604357434475337963999505) /* 4 * pi^2 */
#define M_STAR  (0.5)
#define M_OUT   (0.03)
#define M_BIN   (1.0)
#define MU_BIN  (G_ASTRO * M_BIN)
#define PI_VAL  (3.1415926535897932384626433832795)

typedef struct {
    int max_L;
    double dw10;
    double shape_eps;
    int left_step;
    int span_steps;
    int kahan_mode;        /* 0=ordinary, 1=mass, 2=planet, 3=both */
    int64_t *guard_hits;
} S12ACfg;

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

double eval_shape_u(double u, double eps) {
    if (u <= 0.0) return 0.0;
    if (u >= 1.0) return 1.0;
    double x = 0.5 * (1.0 - cos(PI_VAL * u));
    if (eps == 0.0) return x;
    double y = 2.0 * x - 1.0;
    return x + eps * x * (1.0 - x) * y * y * y;
}

static inline double eval_ramp_step(int64_t global_step, double c_stage, const S12ACfg *cfg) {
    if (cfg->dw10 == 0.0 || cfg->left_step < 0) return 0.0;
    if (cfg->span_steps <= 0) {
        return (global_step >= (int64_t)cfg->left_step) ? 1.0 : 0.0;
    }
    if (global_step < (int64_t)cfg->left_step) return 0.0;
    if (global_step >= (int64_t)(cfg->left_step + cfg->span_steps)) return 1.0;
    double u = ((double)(global_step - (int64_t)cfg->left_step) + c_stage) / (double)cfg->span_steps;
    return eval_shape_u(u, cfg->shape_eps);
}

static double eval_H10_grad(
    double qx, double qy, double px, double py,
    double a_b, double lam_b, double dw10_eff, int max_L,
    int64_t *guard_hits, double grad[4]
) {
    if (dw10_eff == 0.0) {
        grad[0] = grad[1] = grad[2] = grad[3] = 0.0;
        return 0.0;
    }
    double r2 = qx * qx + qy * qy;
    double r = sqrt(r2);
    double rho = 1.0 / r;
    double v2 = px * px + py * py;
    double inv_a = 2.0 * rho - v2 / MU_BIN;
    if (!(inv_a > 0.2) || !isfinite(inv_a)) {
        if (guard_hits) (*guard_hits)++;
        grad[0] = grad[1] = grad[2] = grad[3] = 0.0;
        return 0.0;
    }
    double a = 1.0 / inv_a;

    double h = qx * py - qy * px;
    double ex = (py * h) / MU_BIN - qx * rho;
    double ey = -(px * h) / MU_BIN - qy * rho;
    double u = ex * ex + ey * ey;
    if (!(u < S8_U_MAX) || !isfinite(u)) {
        if (guard_hits) (*guard_hits)++;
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

    double T[S8_CHEB_DEG + 1], dTdu[S8_CHEB_DEG + 1];
    precompute_cheb_basis(u, T, dTdu);

    const int k = 10;
    const int ki = k - S8_K_MIN;
    const int m = k - 2; /* 8 */

    double amp = 0.0, dAmp_du = 0.0, sum_lp1_t = 0.0;
    double alpha_pow = alpha2;
    double inv_1mu_2 = inv_1mu * inv_1mu;
    double inv_1mu_pow = inv_1mu_2 * inv_1mu_2;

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

    double ebr = cos(-2.0 * lam_b), ebi = sin(-2.0 * lam_b);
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

    const double pref = -dw10_eff * MU_BIN;
    const double H_val = pref * inv_a * amp * Wr;

    double g_inva = pref * sum_lp1_t * Wr;
    double g_u    = pref * inv_a * dAmp_du * Wr;
    const double g_Wr = pref * inv_a * amp;

    double dWl_r, dWl_i;
    cmul(lkm1_r, lkm1_i, Qr, Qi, &dWl_r, &dWl_i);
    double g_lr =  g_Wr * (double)k * dWl_r;
    double g_li = -g_Wr * (double)k * dWl_i;

    double dWz_r, dWz_i;
    cmul(Rr, Ri, zm1_r, zm1_i, &dWz_r, &dWz_i);
    double g_ex = g_Wr * (double)m * dWz_r;
    double g_ey = g_Wr * (double)m * dWz_i;

    /* Reverse-mode AD through equinoctial / eccentric anomaly */
    double g_cF = g_lr * cS - g_li * sS;
    double g_sF = g_lr * sS + g_li * cS;
    double g_Se = g_lr * li - g_li * lr;

    double g_qx = g_cF * inv_a;
    double g_qy = g_sF * inv_a;
    g_inva     += g_cF * qx + g_sF * qy;
    g_ex       += g_cF + g_sF * bS;
    g_ey       += g_sF - g_cF * bS;
    double g_bS = -g_cF * ey + g_sF * ex;

    double g_beta = g_bS * Se;
    g_Se         += g_bS * beta;

    double g_D = g_Se / s_a;
    g_inva    += g_Se * (0.5 * Se * a);
    g_qx      += g_D * px;
    g_qy      += g_D * py;
    double g_px = g_D * qx;
    double g_py = g_D * qy;

    g_u += g_beta * (0.5 * beta * beta / eta);
    g_ex += 2.0 * g_u * ex;
    g_ey += 2.0 * g_u * ey;

    double g_h = (g_ex * py - g_ey * px) / MU_BIN;
    g_py += g_ex * (h / MU_BIN);
    g_px -= g_ey * (h / MU_BIN);
    g_qx -= g_ex * rho;
    g_qy -= g_ey * rho;
    double g_rho = -(g_ex * qx + g_ey * qy);

    g_qx +=  g_h * py;
    g_qy += -g_h * px;
    g_px += -g_h * qy;
    g_py +=  g_h * qx;

    g_rho += 2.0 * g_inva;
    double g_v2 = -g_inva / MU_BIN;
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

static inline void rhs_16d_s12a(int64_t global_step, double c_stage, const double y[16], double dydt[16], const S12ACfg *cfg) {
    const double x1 = y[0],  y1 = y[1],  vx1 = y[2],  vy1 = y[3];
    const double x2 = y[4],  y2 = y[5],  vx2 = y[6],  vy2 = y[7];
    const double xo = y[8],  yo = y[9],  vxo = y[10], vyo = y[11];
    const double xp = y[12], yp = y[13], vxp = y[14], vyp = y[15];

    double dx12 = x2 - x1, dy12 = y2 - y1;
    double r12_2 = dx12 * dx12 + dy12 * dy12;
    double r12 = sqrt(r12_2);
    double inv_r12_3 = 1.0 / (r12_2 * r12);

    double dx1o = xo - x1, dy1o = yo - y1;
    double r1o_2 = dx1o * dx1o + dy1o * dy1o;
    double inv_r1o_3 = 1.0 / (r1o_2 * sqrt(r1o_2));

    double dx2o = xo - x2, dy2o = yo - y2;
    double r2o_2 = dx2o * dx2o + dy2o * dy2o;
    double inv_r2o_3 = 1.0 / (r2o_2 * sqrt(r2o_2));

    const double gm_star = G_ASTRO * M_STAR;
    const double gm_out  = G_ASTRO * M_OUT;

    dydt[0] = vx1; dydt[1] = vy1;
    dydt[2] = gm_star * dx12 * inv_r12_3 + gm_out * dx1o * inv_r1o_3;
    dydt[3] = gm_star * dy12 * inv_r12_3 + gm_out * dy1o * inv_r1o_3;

    dydt[4] = vx2; dydt[5] = vy2;
    dydt[6] = -gm_star * dx12 * inv_r12_3 + gm_out * dx2o * inv_r2o_3;
    dydt[7] = -gm_star * dy12 * inv_r12_3 + gm_out * dy2o * inv_r2o_3;

    dydt[8] = vxo; dydt[9] = vyo;
    dydt[10] = -gm_star * dx1o * inv_r1o_3 - gm_star * dx2o * inv_r2o_3;
    dydt[11] = -gm_star * dy1o * inv_r1o_3 - gm_star * dy2o * inv_r2o_3;

    double dx1p = xp - x1, dy1p = yp - y1;
    double r1p_2 = dx1p * dx1p + dy1p * dy1p;
    double inv_r1p_3 = 1.0 / (r1p_2 * sqrt(r1p_2));

    double dx2p = xp - x2, dy2p = yp - y2;
    double r2p_2 = dx2p * dx2p + dy2p * dy2p;
    double inv_r2p_3 = 1.0 / (r2p_2 * sqrt(r2p_2));

    double dxop = xp - xo, dyop = yp - yo;
    double rop_2 = dxop * dxop + dyop * dyop;
    double inv_rop_3 = 1.0 / (rop_2 * sqrt(rop_2));

    double axp = -gm_star * dx1p * inv_r1p_3 - gm_star * dx2p * inv_r2p_3 - gm_out * dxop * inv_rop_3;
    double ayp = -gm_star * dy1p * inv_r1p_3 - gm_star * dy2p * inv_r2p_3 - gm_out * dyop * inv_rop_3;

    double f_ramp = eval_ramp_step(global_step, c_stage, cfg);
    double dw10_eff = f_ramp * cfg->dw10;
    if (dw10_eff != 0.0) {
        double bcx = 0.5 * (x1 + x2), bcy = 0.5 * (y1 + y2);
        double bcvx = 0.5 * (vx1 + vx2), bcvy = 0.5 * (vy1 + vy2);
        double qx = xp - bcx, qy = yp - bcy;
        double px = vxp - bcvx, py = vyp - bcvy;
        double lam_b = atan2(dy12, dx12);
        double grad[4];
        eval_H10_grad(qx, qy, px, py, r12, lam_b, dw10_eff, cfg->max_L, cfg->guard_hits, grad);
        dydt[12] = vxp + grad[2];
        dydt[13] = vyp + grad[3];
        dydt[14] = axp - grad[0];
        dydt[15] = ayp - grad[1];
    } else {
        dydt[12] = vxp;
        dydt[13] = vyp;
        dydt[14] = axp;
        dydt[15] = ayp;
    }
}

static inline void apply_binary_homothety(double y[16], double factor) {
    double bcx = 0.5 * (y[0] + y[4]);
    double bcy = 0.5 * (y[1] + y[5]);
    double bcvx = 0.5 * (y[2] + y[6]);
    double bcvy = 0.5 * (y[3] + y[7]);
    double vfac = 1.0 / sqrt(factor);

    y[0] = bcx + factor * (y[0] - bcx);
    y[1] = bcy + factor * (y[1] - bcy);
    y[2] = bcvx + vfac * (y[2] - bcvx);
    y[3] = bcvy + vfac * (y[3] - bcvy);

    y[4] = bcx + factor * (y[4] - bcx);
    y[5] = bcy + factor * (y[5] - bcy);
    y[6] = bcvx + vfac * (y[6] - bcvx);
    y[7] = bcvy + vfac * (y[7] - bcvy);
}

static inline void rk8_step_s12a(
    int64_t global_step, double hs, double y[16], double kahan_err[16], const S12ACfg *cfg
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

    double k[13][16], yt[16];
    rhs_16d_s12a(global_step, c[0], y, k[0], cfg);
    for (int s = 1; s < 13; ++s) {
        for (int i = 0; i < 16; ++i) {
            double sum = 0.0;
            for (int j = 0; j < s; ++j) {
                if (a[s][j] != 0.0) sum += a[s][j] * k[j][i];
            }
            yt[i] = y[i] + hs * sum;
        }
        rhs_16d_s12a(global_step, c[s], yt, k[s], cfg);
    }

    const int km = cfg->kahan_mode;
    for (int i = 0; i < 16; ++i) {
        double inc = hs * (
            b8[5] * k[5][i] + b8[6] * k[6][i] + b8[7] * k[7][i]
          + b8[8] * k[8][i] + b8[9] * k[9][i] + b8[11] * k[11][i] + b8[12] * k[12][i]
        );
        int use_kahan = (km == 3) || (km == 1 && i < 12) || (km == 2 && i >= 12);
        if (use_kahan) {
            double d = inc - kahan_err[i];
            double snew = y[i] + d;
            kahan_err[i] = (snew - y[i]) - d;
            y[i] = snew;
        } else {
            y[i] = y[i] + inc;
        }
    }
}

void eval_point_s12a(
    double qx, double qy, double px, double py,
    double a_b, double lam_b, double dw10_eff, int max_L,
    double *out_H_mod, double out_grad[4]
) {
    *out_H_mod = eval_H10_grad(qx, qy, px, py, a_b, lam_b, dw10_eff, max_L, NULL, out_grad);
}

/* Main Stage 12 Part A propagator:
 *   Exact N fixed steps per segment, integer local-step switch alignment,
 *   per-segment Kahan reset, optional dense (dense_per_seg) and seg-0 fine (fine_seg0) snapshots.
 */
void run_segments_s12a(
    const double y0[16], int n_segs, double seg_dt, double tau_ab,
    int steps_per_seg, int max_L, double dw10, double shape_eps,
    int left_step, int span_steps, int kahan_mode,
    int dense_per_seg, int fine_seg0,
    double *out_edges,       /* (n_segs + 1) * 16 */
    double *out_dense,       /* optional: n_segs * dense_per_seg * 16 */
    double *out_fine0,       /* optional: (fine_seg0 + 1) * 16 */
    int64_t *out_seg_guards, /* optional: n_segs */
    int64_t *out_total_guards,
    int64_t *out_total_steps,
    int64_t *out_homothety_kicks
) {
    int64_t gh = 0, nst = 0, hk = 0;
    S12ACfg cfg = {max_L, dw10, shape_eps, left_step, span_steps, kahan_mode, &gh};
    double y[16];
    memcpy(y, y0, 16 * sizeof(double));
    memcpy(out_edges, y, 16 * sizeof(double));

    const double hs = seg_dt / (double)steps_per_seg;
    const double half_fac = exp(0.5 * seg_dt / tau_ab);
    const int dense_stride = (dense_per_seg > 0) ? (steps_per_seg / dense_per_seg) : 0;
    const int fine_stride  = (fine_seg0 > 0) ? (steps_per_seg / fine_seg0) : 0;

    size_t dense_idx = 0;
    for (int s = 0; s < n_segs; ++s) {
        int64_t gh0 = gh;
        apply_binary_homothety(y, half_fac);
        hk++;

        if (s == 0 && out_fine0 && fine_seg0 > 0) {
            memcpy(out_fine0, y, 16 * sizeof(double));
        }

        double kahan_err[16] = {0.0};
        for (int i = 0; i < steps_per_seg; ++i) {
            int64_t gstep = (int64_t)s * (int64_t)steps_per_seg + (int64_t)i;
            rk8_step_s12a(gstep, hs, y, kahan_err, &cfg);
            nst++;

            int step_done = i + 1;
            if (out_dense && dense_stride > 0 && (step_done % dense_stride == 0)) {
                memcpy(out_dense + dense_idx * 16, y, 16 * sizeof(double));
                dense_idx++;
            }
            if (s == 0 && out_fine0 && fine_stride > 0 && (step_done % fine_stride == 0)) {
                size_t fidx = (size_t)(step_done / fine_stride);
                memcpy(out_fine0 + fidx * 16, y, 16 * sizeof(double));
            }
        }

        apply_binary_homothety(y, half_fac);
        hk++;
        memcpy(out_edges + (size_t)(s + 1) * 16, y, 16 * sizeof(double));
        if (out_seg_guards) out_seg_guards[s] = gh - gh0;
    }

    if (out_total_guards) *out_total_guards = gh;
    if (out_total_steps) *out_total_steps = nst;
    if (out_homothety_kicks) *out_homothety_kicks = hk;
}
