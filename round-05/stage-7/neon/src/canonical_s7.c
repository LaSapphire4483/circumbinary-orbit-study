/*
 * Round 05 Stage 6 (Part 2, Neon Independent) — Canonical Single-Harmonic [11:2](2) Isolation Engine
 *
 * Implements:
 *   1. Exact 4-body (S1, S2, Outer, massless Planet) equations of motion in inertial COM frame
 *      with exact split-step binary homothety contraction schedule (1,500 segments).
 *   2. Exact non-singular Hansen-coefficient Hamiltonian H_{k:2}(q, p; a_b, lam_b) for l in {2,4,6},
 *      k in [-4, 22] using equinoctial (cos F, sin F) -> (cos lam, sin lam) and (e_x, e_y) pairs
 *      with zero singularity at e = 0.
 *   3. Exact canonical Hamilton's equations via C99 complex-step differentiation (h = 1e-30i) keeping
 *      the geometric complex pair (re, im) strictly separated from the complex-step imaginary unit:
 *        dq/dt = p + dH_mod/dp,   dp/dt = a_4body - dH_mod/dq
 *      (plus optional `force_only` mode omitting dH_mod/dp for canonical validation).
 *   4. Exact 4D tangent variational equations (analytic Newton tidal tensor + O(1e-7) central diff
 *      on the tiny O(1e-6) H_mod vector field) renormalized cleanly at exact segment boundaries.
 *   5. Adaptive 8th-order Fehlberg RKF7(8) integrator (Fehlberg 1968, NASA TR R-287).
 *
 * Compile:
 *   gcc -O3 -march=native -shared -fPIC canonical_11to2.c -lm -o libcanonical11to2.so
 */

#include <complex.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "hansen_coeffs_v2.h"

#define G_ASTRO (39.478417604357434475337963999505) /* 4 * pi^2 */
#define M_STAR  (0.5)
#define M_BIN   (1.0)
#define MU_BIN  (G_ASTRO * M_BIN)
#define L0_AU   (0.2999893524657287)
#define V0_AUYR (11.471981373270296) /* sqrt(G_ASTRO * 1.0 / L0_AU) */

/* Model modes */
#define MODE_BASELINE_4BODY   0  /* Unmodified exact 4-body */
#define MODE_SINGLE_HARMONIC  1  /* H_4body + delta_w * H_{k_target:2} */
#define MODE_SHAM_OFFRES      2  /* H_4body + delta_w * H_{k_target:2}(psi + omega_off * t) */
#define MODE_RECON_W1         3  /* H_4body - V_{m=2, exact}(l=2,4,6) + sum_{k=-4..22} H_{k:2} */
#define MODE_FAMILY_M2_ZERO   4  /* H_4body - V_{m=2, exact}(l=2,4,6) (entire m=2 azimuthal mode removed) */

typedef struct {
    int mode;
    int k_target;
    int force_only;       /* 0 = exact canonical (dq/dt + dp/dt), 1 = non-canonical force-only */
    int has_outer;        /* 1 = 4-body (m_out=0.03), 0 = static 3-body Jacobi check (m_out=0) */
    int do_kicks;         /* 1 = migrating binary contraction, 0 = static */
    double delta_w;       /* w - 1 (e.g. -1.0 removes target, -0.5 halves, +1.0 doubles) */
    double omega_off;     /* rad/yr detuning for off-resonant sham */
    double m_out;         /* 0.03 for 4-body, 0.0 for 3-body */
    double t_ramp0;       /* start time of smooth ramp (only used if ramp_dur > 0) */
    double ramp_dur;      /* 0.0 = immediate switch; > 0 = smooth cosine ramp duration (yr) */
    int fixed_step;       /* 0 = adaptive RKF7(8); 1 = fixed-step RK8 (identical massive-body driver) */
    double h_fixed;       /* fixed RK8 timestep when fixed_step == 1 */
    int64_t *guard_hits;  /* optional counter for out-of-domain guard triggers */
    int64_t *n_accept;    /* optional counter for accepted RK steps */
    int64_t *n_reject;    /* optional counter for rejected RK steps */
} ModelCfg;

/* --- Pure-scalar exact Reverse-Mode AD for H_{k:2}, recon_w1, and V_{m=2} --- */
static inline void precompute_cheb_basis(double u, double T[HANSEN_DEG + 1], double dTdu[HANSEN_DEG + 1]) {
    const double scale = 2.0 / HANSEN_U_MAX;
    const double x = scale * u - 1.0;
    const double two_x = 2.0 * x;
    T[0] = 1.0;
    T[1] = x;
    double dTx[HANSEN_DEG + 1];
    dTx[0] = 0.0;
    dTx[1] = 1.0;
    for (int d = 2; d <= HANSEN_DEG; ++d) {
        T[d] = two_x * T[d - 1] - T[d - 2];
        dTx[d] = 2.0 * T[d - 1] + two_x * dTx[d - 1] - dTx[d - 2];
    }
    for (int d = 0; d <= HANSEN_DEG; ++d) {
        dTdu[d] = scale * dTx[d];
    }
}

static inline void eval_cheb_from_basis(
    int li, int ki, const double T[HANSEN_DEG + 1], const double dTdu[HANSEN_DEG + 1],
    double *out_P, double *out_dPdu
) {
    const double *c = HANSEN_CHEB[li][ki];
    double p = 0.0, dp = 0.0;
    for (int d = 0; d <= HANSEN_DEG; ++d) {
        p += c[d] * T[d];
        dp += c[d] * dTdu[d];
    }
    *out_P = p;
    *out_dPdu = dp;
}

static inline void cmul(double ar, double ai, double br, double bi, double *rr, double *ri) {
    *rr = ar * br - ai * bi;
    *ri = ar * bi + ai * br;
}

static inline void cpow_int(double br, double bi, int p, double *rr, double *ri) {
    double tr = 1.0, ti = 0.0;
    int e = p < 0 ? -p : p;
    if (p < 0) bi = -bi;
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
    *rr = tr; *ri = ti;
}

/* Exact V_{m=2}(q; a_b, lam_b) value and exact gradient wrt (qx, qy) */
static double eval_Vm2_grad(double qx, double qy, double a_b, double lam_b, double grad_q[2]) {
    double r2 = qx * qx + qy * qy;
    double inv_r2 = 1.0 / r2;
    double inv_r = sqrt(inv_r2);
    double c2p = (qx * qx - qy * qy) * inv_r2;
    double s2p = (2.0 * qx * qy) * inv_r2;
    double c2b = cos(2.0 * lam_b), s2b = sin(2.0 * lam_b);
    double cos2u = c2p * c2b + s2p * s2b;
    double sin2u = s2p * c2b - c2p * s2b;

    double rat2 = (a_b * a_b) * inv_r2;
    double rat4 = rat2 * rat2;
    double rat6 = rat4 * rat2;
    double t2 = (3.0 / 16.0) * rat2;
    double t4 = (5.0 / 256.0) * rat4;
    double t6 = (105.0 / 32768.0) * rat6;
    double amp = t2 + t4 + t6;
    double val = -(MU_BIN * inv_r) * amp * cos2u;

    /* d(val)/dr = +MU_BIN * inv_r^2 * (3*t2 + 5*t4 + 7*t6) * cos2u; d(val)/dphi = +2 * MU_BIN * inv_r * amp * sin2u */
    double dV_dr_over_r = (MU_BIN * inv_r * inv_r2) * (3.0 * t2 + 5.0 * t4 + 7.0 * t6) * cos2u;
    double dV_dphi_over_r2 = (2.0 * MU_BIN * inv_r * inv_r2) * amp * sin2u;
    grad_q[0] = dV_dr_over_r * qx - dV_dphi_over_r2 * qy;
    grad_q[1] = dV_dr_over_r * qy + dV_dphi_over_r2 * qx;
    return val;
}

/* Shared helper: accumulate single harmonic k (using precomputed Chebyshev basis T, dTdu) */
static inline double accum_harmonic_k(
    int k, double w_scale, double inv_a, const double T[HANSEN_DEG + 1], const double dTdu[HANSEN_DEG + 1],
    double c2, double c4, double c6,
    double lr, double li, double ex, double ey,
    double lkm1_r, double lkm1_i, double lk_r, double lk_i,
    double ebm1_r, double ebm1_i, double ef_r, double ef_i,
    double ebr, double ebi,
    double *g_inva, double *g_u, double *g_lr, double *g_li, double *g_ex, double *g_ey
) {
    (void)lr; (void)li; (void)ex; (void)ey;
    const int ki = k - HANSEN_K_MIN;
    double P2, dP2, P4, dP4, P6, dP6;
    eval_cheb_from_basis(0, ki, T, dTdu, &P2, &dP2);
    eval_cheb_from_basis(1, ki, T, dTdu, &P4, &dP4);
    eval_cheb_from_basis(2, ki, T, dTdu, &P6, &dP6);

    double t2 = c2 * P2, t4 = c4 * P4, t6 = c6 * P6;
    double amp = t2 + t4 + t6;
    double dAmp_du = c2 * dP2 + c4 * dP4 + c6 * dP6;

    /* R = l^k * eb, Q = eb * ef, W = R * ef */
    double Rr, Ri, Qr, Qi, Wr, Wi;
    cmul(lk_r, lk_i, ebr, ebi, &Rr, &Ri);
    cmul(ebr, ebi, ef_r, ef_i, &Qr, &Qi);
    cmul(Rr, Ri, ef_r, ef_i, &Wr, &Wi);

    double pref = -w_scale * MU_BIN;
    double val = pref * inv_a * amp * Wr;

    *g_inva += pref * (3.0 * t2 + 5.0 * t4 + 7.0 * t6) * Wr;
    *g_u    += pref * inv_a * dAmp_du * Wr;

    double g_Wr = pref * inv_a * amp;
    if (k > 0) {
        double dWr_r, dWr_i;
        cmul(lkm1_r, lkm1_i, Qr, Qi, &dWr_r, &dWr_i);
        *g_lr += g_Wr * k * dWr_r;
        *g_li += -g_Wr * k * dWr_i;
    } else if (k < 0) {
        double dWr_r, dWr_i;
        cmul(lkm1_r, lkm1_i, Qr, Qi, &dWr_r, &dWr_i);
        double ak = (double)(-k);
        *g_lr += g_Wr * ak * dWr_r;
        *g_li += g_Wr * ak * dWr_i;
    }

    if (k > 2) {
        double m = (double)(k - 2);
        double Tr, Ti;
        cmul(Rr, Ri, ebm1_r, ebm1_i, &Tr, &Ti);
        *g_ex += g_Wr * m * Tr;
        *g_ey += g_Wr * m * Ti;
    } else if (k < 2) {
        double m = (double)(2 - k);
        double Tr, Ti;
        cmul(Rr, Ri, ebm1_r, ebm1_i, &Tr, &Ti);
        *g_ex += g_Wr * m * Tr;
        *g_ey += -g_Wr * m * Ti;
    }
    return val;
}

/* Pure-scalar forward + exact Reverse-Mode backprop for H_mod and grad_{(q,p)} H_mod */
static double eval_H_mod_grad(
    double qx, double qy, double px, double py,
    double a_b, double lam_b, double t, const ModelCfg *cfg,
    double grad[4] /* dH/dqx, dH/dqy, dH/dpx, dH/dpy */
) {
    if (cfg->mode == MODE_BASELINE_4BODY) {
        grad[0] = grad[1] = grad[2] = grad[3] = 0.0;
        return 0.0;
    }
    if (cfg->mode == MODE_FAMILY_M2_ZERO) {
        double gq[2];
        double vm2 = eval_Vm2_grad(qx, qy, a_b, lam_b, gq);
        grad[0] = -gq[0];
        grad[1] = -gq[1];
        grad[2] = 0.0;
        grad[3] = 0.0;
        return -vm2;
    }

    /* Scalar forward pass for orbital elements */
    double r2 = qx * qx + qy * qy;
    double rho = 1.0 / sqrt(r2);
    double v2 = px * px + py * py;
    double inv_a = 2.0 * rho - v2 / MU_BIN;
    double a = 1.0 / inv_a;
    double h = qx * py - qy * px;

    double ex = (py * h) / MU_BIN - qx * rho;
    double ey = -(px * h) / MU_BIN - qy * rho;
    double u = ex * ex + ey * ey;
    if (inv_a <= 0.2 || u >= 0.1936) {
        /* Guard strictly outside bound circumbinary Hansen domain (e >= 0.44 or a >= 5 AU / hyperbolic post-unlock ejection) */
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

    double rat = a_b * inv_a;
    double rat2 = rat * rat;
    double rat4 = rat2 * rat2;
    double rat6 = rat4 * rat2;
    double c2 = (3.0 / 16.0) * rat2;
    double c4 = (5.0 / 256.0) * rat4;
    double c6 = (105.0 / 32768.0) * rat6;

    double val = 0.0;
    double g_inva = 0.0, g_u = 0.0, g_lr = 0.0, g_li = 0.0, g_ex = 0.0, g_ey = 0.0;
    double T_cheb[HANSEN_DEG + 1], dT_cheb[HANSEN_DEG + 1];
    precompute_cheb_basis(u, T_cheb, dT_cheb);

    if (cfg->mode == MODE_SINGLE_HARMONIC || cfg->mode == MODE_SHAM_OFFRES) {
        double eff_dw = cfg->delta_w;
        if (cfg->ramp_dur > 0.0) {
            double s = (t - cfg->t_ramp0) / cfg->ramp_dur;
            if (s <= 0.0) {
                grad[0] = grad[1] = grad[2] = grad[3] = 0.0;
                return 0.0;
            } else if (s < 1.0) {
                eff_dw *= 0.5 * (1.0 - cos(M_PI * s));
            }
        }
        int k = cfg->k_target;
        double ang_b = -2.0 * lam_b + ((cfg->mode == MODE_SHAM_OFFRES) ? (cfg->omega_off * t) : 0.0);
        double ebr = cos(ang_b), ebi = sin(ang_b);

        double lkm1_r = 1.0, lkm1_i = 0.0, lk_r = 1.0, lk_i = 0.0;
        if (k > 0) {
            cpow_int(lr, li, k - 1, &lkm1_r, &lkm1_i);
            cmul(lkm1_r, lkm1_i, lr, li, &lk_r, &lk_i);
        } else if (k < 0) {
            cpow_int(lr, -li, (-k) - 1, &lkm1_r, &lkm1_i);
            cmul(lkm1_r, lkm1_i, lr, -li, &lk_r, &lk_i);
        }

        double ebm1_r = 1.0, ebm1_i = 0.0, ef_r = 1.0, ef_i = 0.0;
        if (k > 2) {
            cpow_int(ex, -ey, k - 3, &ebm1_r, &ebm1_i);
            cmul(ebm1_r, ebm1_i, ex, -ey, &ef_r, &ef_i);
        } else if (k < 2) {
            cpow_int(ex, ey, 1 - k, &ebm1_r, &ebm1_i);
            cmul(ebm1_r, ebm1_i, ex, ey, &ef_r, &ef_i);
        }

        val = accum_harmonic_k(
            k, eff_dw, inv_a, T_cheb, dT_cheb, c2, c4, c6, lr, li, ex, ey,
            lkm1_r, lkm1_i, lk_r, lk_i, ebm1_r, ebm1_i, ef_r, ef_i, ebr, ebi,
            &g_inva, &g_u, &g_lr, &g_li, &g_ex, &g_ey
        );
    } else if (cfg->mode == MODE_RECON_W1) {
        double ang_b = -2.0 * lam_b;
        double ebr = cos(ang_b), ebi = sin(ang_b);
        double l2_r, l2_i;
        cmul(lr, li, lr, li, &l2_r, &l2_i);

        /* k = 2 */
        val += accum_harmonic_k(
            2, 1.0, inv_a, T_cheb, dT_cheb, c2, c4, c6, lr, li, ex, ey,
            lr, li, l2_r, l2_i, 1.0, 0.0, 1.0, 0.0, ebr, ebi,
            &g_inva, &g_u, &g_lr, &g_li, &g_ex, &g_ey
        );
        /* k = 3 .. HANSEN_K_MAX */
        {
            double lkm1_r = l2_r, lkm1_i = l2_i;
            double ebm1_r = 1.0, ebm1_i = 0.0;
            for (int k = 3; k <= HANSEN_K_MAX; ++k) {
                double lk_r, lk_i, ef_r, ef_i;
                cmul(lkm1_r, lkm1_i, lr, li, &lk_r, &lk_i);
                cmul(ebm1_r, ebm1_i, ex, -ey, &ef_r, &ef_i);
                val += accum_harmonic_k(
                    k, 1.0, inv_a, T_cheb, dT_cheb, c2, c4, c6, lr, li, ex, ey,
                    lkm1_r, lkm1_i, lk_r, lk_i, ebm1_r, ebm1_i, ef_r, ef_i, ebr, ebi,
                    &g_inva, &g_u, &g_lr, &g_li, &g_ex, &g_ey
                );
                lkm1_r = lk_r; lkm1_i = lk_i;
                ebm1_r = ef_r; ebm1_i = ef_i;
            }
        }
        /* k = 1, 0, -1 .. HANSEN_K_MIN */
        {
            double ebm1_r = 1.0, ebm1_i = 0.0;
            /* k = 1 */
            {
                double ef_r = ex, ef_i = ey;
                val += accum_harmonic_k(
                    1, 1.0, inv_a, T_cheb, dT_cheb, c2, c4, c6, lr, li, ex, ey,
                    1.0, 0.0, lr, li, ebm1_r, ebm1_i, ef_r, ef_i, ebr, ebi,
                    &g_inva, &g_u, &g_lr, &g_li, &g_ex, &g_ey
                );
                ebm1_r = ef_r; ebm1_i = ef_i;
            }
            /* k = 0 */
            {
                double ef_r, ef_i;
                cmul(ebm1_r, ebm1_i, ex, ey, &ef_r, &ef_i);
                val += accum_harmonic_k(
                    0, 1.0, inv_a, T_cheb, dT_cheb, c2, c4, c6, lr, li, ex, ey,
                    1.0, 0.0, 1.0, 0.0, ebm1_r, ebm1_i, ef_r, ef_i, ebr, ebi,
                    &g_inva, &g_u, &g_lr, &g_li, &g_ex, &g_ey
                );
                ebm1_r = ef_r; ebm1_i = ef_i;
            }
            /* k = -1 down to HANSEN_K_MIN */
            double lkm1_r = 1.0, lkm1_i = 0.0;
            for (int k = -1; k >= HANSEN_K_MIN; --k) {
                double lk_r, lk_i, ef_r, ef_i;
                cmul(lkm1_r, lkm1_i, lr, -li, &lk_r, &lk_i);
                cmul(ebm1_r, ebm1_i, ex, ey, &ef_r, &ef_i);
                val += accum_harmonic_k(
                    k, 1.0, inv_a, T_cheb, dT_cheb, c2, c4, c6, lr, li, ex, ey,
                    lkm1_r, lkm1_i, lk_r, lk_i, ebm1_r, ebm1_i, ef_r, ef_i, ebr, ebi,
                    &g_inva, &g_u, &g_lr, &g_li, &g_ex, &g_ey
                );
                lkm1_r = lk_r; lkm1_i = lk_i;
                ebm1_r = ef_r; ebm1_i = ef_i;
            }
        }
    }

    /* Exact 18-line Reverse-Mode backprop from (g_inva, g_u, g_lr, g_li, g_ex, g_ey) to (qx, qy, px, py) */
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

    if (cfg->mode == MODE_RECON_W1) {
        double gq[2];
        double vm2 = eval_Vm2_grad(qx, qy, a_b, lam_b, gq);
        val -= vm2;
        g_qx -= gq[0];
        g_qy -= gq[1];
    }

    grad[0] = g_qx;
    grad[1] = g_qy;
    grad[2] = g_px;
    grad[3] = g_py;
    return val;
}

/* Compute exact canonical vector field (dqx, dqy, dpx, dpy) = (dH_mod/dp, -dH_mod/dq) via Reverse-Mode AD */
static void eval_canonical_delta(
    double qx, double qy, double px, double py,
    double a_b, double lam_b, double t, const ModelCfg *cfg,
    double out[4]
) {
    if (cfg->mode == MODE_BASELINE_4BODY) {
        out[0] = out[1] = out[2] = out[3] = 0.0;
        return;
    }
    double grad[4];
    eval_H_mod_grad(qx, qy, px, py, a_b, lam_b, t, cfg, grad);
    out[2] = -grad[0];
    out[3] = -grad[1];
    if (cfg->force_only || cfg->mode == MODE_FAMILY_M2_ZERO) {
        out[0] = 0.0;
        out[1] = 0.0;
    } else {
        out[0] = grad[2];
        out[1] = grad[3];
    }
}

/* Full 4-body + canonical H_mod (+ optional 4D tangent vector) RHS */
static void rhs_system(double t, const double *y, double *dy, int n_dim, const ModelCfg *cfg) {
    const double x1 = y[0], y1 = y[1], vx1 = y[2], vy1 = y[3];
    const double x2 = y[4], y2 = y[5], vx2 = y[6], vy2 = y[7];
    const double xo = y[8], yo = y[9], vxo = y[10], vyo = y[11];
    const double xp = y[12], yp = y[13], vxp = y[14], vyp = y[15];

    /* Massive 3-body exact accelerations (unmodified across all arms!) */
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

    /* Planet exact 4-body gravitational acceleration */
    double d1x = xp - x1, d1y = yp - y1;
    double r1_2 = d1x * d1x + d1y * d1y;
    double inv1_3 = 1.0 / (r1_2 * sqrt(r1_2));

    double d2x = xp - x2, d2y = yp - y2;
    double r2_2 = d2x * d2x + d2y * d2y;
    double inv2_3 = 1.0 / (r2_2 * sqrt(r2_2));

    double axp = -G_ASTRO * M_STAR * (d1x * inv1_3 + d2x * inv2_3);
    double ayp = -G_ASTRO * M_STAR * (d1y * inv1_3 + d2y * inv2_3);

    double dox = 0.0, doy = 0.0, ro_2 = 1.0, invo_3 = 0.0;
    if (cfg->has_outer && cfg->m_out > 0.0) {
        dox = xp - xo; doy = yp - yo;
        ro_2 = dox * dox + doy * doy;
        invo_3 = 1.0 / (ro_2 * sqrt(ro_2));
        axp -= G_ASTRO * cfg->m_out * dox * invo_3;
        ayp -= G_ASTRO * cfg->m_out * doy * invo_3;
    }

    /* Binary barycentric planet state (q, p) and binary (a_b, lam_b) */
    double bcx = 0.5 * (x1 + x2), bcy = 0.5 * (y1 + y2);
    double bcvx = 0.5 * (vx1 + vx2), bcvy = 0.5 * (vy1 + vy2);
    double qx = xp - bcx, qy = yp - bcy;
    double px = vxp - bcvx, py = vyp - bcvy;
    double a_b = sqrt(r12_2);
    double lam_b = atan2(dy12, dx12);

    double cdel[4];
    eval_canonical_delta(qx, qy, px, py, a_b, lam_b, t, cfg, cdel);

    dy[12] = vxp + cdel[0];
    dy[13] = vyp + cdel[1];
    dy[14] = axp + cdel[2];
    dy[15] = ayp + cdel[3];

    /* Optional exact 4D tangent variational vector w = (wx, wy, wvx, wvy) */
    if (n_dim == 20) {
        const double wx = y[16], wy = y[17], wvx = y[18], wvy = y[19];

        /* Analytic Newton tidal tensor for S1, S2, Outer */
        double inv1_5 = inv1_3 / r1_2;
        double dot1 = d1x * wx + d1y * wy;
        double tax = G_ASTRO * M_STAR * (3.0 * dot1 * d1x * inv1_5 - wx * inv1_3);
        double tay = G_ASTRO * M_STAR * (3.0 * dot1 * d1y * inv1_5 - wy * inv1_3);

        double inv2_5 = inv2_3 / r2_2;
        double dot2 = d2x * wx + d2y * wy;
        tax += G_ASTRO * M_STAR * (3.0 * dot2 * d2x * inv2_5 - wx * inv2_3);
        tay += G_ASTRO * M_STAR * (3.0 * dot2 * d2y * inv2_5 - wy * inv2_3);

        if (cfg->has_outer && cfg->m_out > 0.0) {
            double invo_5 = invo_3 / ro_2;
            double doto = dox * wx + doy * wy;
            tax += G_ASTRO * cfg->m_out * (3.0 * doto * dox * invo_5 - wx * invo_3);
            tay += G_ASTRO * cfg->m_out * (3.0 * doto * doy * invo_5 - wy * invo_3);
        }

        double dw_mod[4] = {0.0, 0.0, 0.0, 0.0};
        if (cfg->mode != MODE_BASELINE_4BODY) {
            /* Directional derivative of cdel along normalized w via central difference (eps = 1e-7) */
            double wn = sqrt((wx / L0_AU) * (wx / L0_AU) + (wy / L0_AU) * (wy / L0_AU)
                           + (wvx / V0_AUYR) * (wvx / V0_AUYR) + (wvy / V0_AUYR) * (wvy / V0_AUYR));
            if (wn > 1e-300) {
                double eps = 1e-7 / wn;
                double cp[4];
                eval_canonical_delta(qx + eps * wx, qy + eps * wy, px + eps * wvx, py + eps * wvy, a_b, lam_b, t, cfg, cp);
                double inv_e = 1.0 / eps;
                for (int j = 0; j < 4; ++j) dw_mod[j] = (cp[j] - cdel[j]) * inv_e;
            }
        }

        dy[16] = wvx + dw_mod[0];
        dy[17] = wvy + dw_mod[1];
        dy[18] = tax + dw_mod[2];
        dy[19] = tay + dw_mod[3];
    }
}

/* Exact binary homothety contraction (identical to REBOUND _apply_binary_homothety) */
static void apply_binary_homothety(double *y, double scale) {
    double inv_sqrt = 1.0 / sqrt(scale);
    double bcx = 0.5 * (y[0] + y[4]);
    double bcy = 0.5 * (y[1] + y[5]);
    double bcvx = 0.5 * (y[2] + y[6]);
    double bcvy = 0.5 * (y[3] + y[7]);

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

/* --- Fehlberg RKF7(8) Adaptive Integrator (Fehlberg 1968, NASA TR R-287) --- */
static void rkf78_integrate(
    double *t_ptr, double t_target, double *y, int n_dim,
    double *h_ptr, double rtol, double atol, const ModelCfg *cfg
) {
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
    /* 8th-order weights b8 and error weights (b8 - b7) */
    static const double b8[13] = {
        0.0, 0.0, 0.0, 0.0, 0.0, 34.0/105.0, 9.0/35.0, 9.0/35.0,
        9.0/280.0, 9.0/280.0, 0.0, 41.0/840.0, 41.0/840.0
    };
    static const double e_w[13] = {
        -41.0/840.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
        0.0, 0.0, -41.0/840.0, 41.0/840.0, 41.0/840.0
    };

    double t = *t_ptr;
    double h = (cfg->fixed_step && cfg->h_fixed > 0.0) ? cfg->h_fixed : *h_ptr;
    if (!cfg->fixed_step && !(h > 0.0 && h <= 5e-3)) h = 5e-4;
    double k[13][20], yt[20], ynew[20];
    int n_iter = 0;

    while (t < t_target - 1e-13) {
        if (++n_iter > 20000000) break;
        int is_last = (t + h >= t_target);
        double hs = is_last ? (t_target - t) : h;
        if (hs <= 0.0) break;

        rhs_system(t, y, k[0], n_dim, cfg);
        for (int s = 1; s < 13; ++s) {
            for (int i = 0; i < n_dim; ++i) {
                double sum = 0.0;
                for (int j = 0; j < s; ++j) {
                    if (a[s][j] != 0.0) sum += a[s][j] * k[j][i];
                }
                yt[i] = y[i] + hs * sum;
            }
            rhs_system(t + c[s] * hs, yt, k[s], n_dim, cfg);
        }

        if (cfg->fixed_step) {
            for (int i = 0; i < n_dim; ++i) {
                double dy8 = b8[5]*k[5][i] + b8[6]*k[6][i] + b8[7]*k[7][i]
                           + b8[8]*k[8][i] + b8[9]*k[9][i] + b8[11]*k[11][i] + b8[12]*k[12][i];
                y[i] += hs * dy8;
            }
            t += hs;
            if (cfg->n_accept) (*(cfg->n_accept))++;
            continue;
        }

        double err2 = 0.0;
        for (int i = 0; i < n_dim; ++i) {
            double dy8 = b8[5]*k[5][i] + b8[6]*k[6][i] + b8[7]*k[7][i]
                       + b8[8]*k[8][i] + b8[9]*k[9][i] + b8[11]*k[11][i] + b8[12]*k[12][i];
            ynew[i] = y[i] + hs * dy8;
            double er = hs * (e_w[0]*k[0][i] + e_w[10]*k[10][i] + e_w[11]*k[11][i] + e_w[12]*k[12][i]);
            double sc = atol + rtol * fmax(fabs(y[i]), fabs(ynew[i]));
            double r = er / sc;
            err2 += r * r;
        }
        double err = sqrt(err2 / n_dim);

        if (!isfinite(err)) {
            if (cfg->n_reject) (*(cfg->n_reject))++;
            h = 0.25 * hs;
            if (h < 1e-12) break;
            continue;
        }

        if (err <= 1.0 || hs <= 1e-11) {
            t += hs;
            memcpy(y, ynew, (size_t)n_dim * sizeof(double));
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

/* --- Exported C API for ctypes --- */

/* 1. Evaluate scalar H_mod and exact canonical delta (dq/dt, dp/dt) at a single state (for unit tests) */
void eval_point_diagnostics(
    double qx, double qy, double px, double py,
    double a_b, double lam_b, double t,
    int mode, int k_target, int force_only, double delta_w, double omega_off,
    double *out_H_mod, double out_cdel[4], double *out_Vm2_exact
) {
    ModelCfg cfg = {mode, k_target, force_only, 1, 0, delta_w, omega_off, 0.03, 0.0, 0.0, 0, 0.0, NULL, NULL, NULL};
    double grad[4], gq[2];
    *out_H_mod = eval_H_mod_grad(qx, qy, px, py, a_b, lam_b, t, &cfg, grad);
    *out_Vm2_exact = eval_Vm2_grad(qx, qy, a_b, lam_b, gq);
    out_cdel[2] = -grad[0];
    out_cdel[3] = -grad[1];
    if (cfg.force_only || cfg.mode == MODE_FAMILY_M2_ZERO || cfg.mode == MODE_BASELINE_4BODY) {
        out_cdel[0] = 0.0;
        out_cdel[1] = 0.0;
    } else {
        out_cdel[0] = grad[2];
        out_cdel[1] = grad[3];
    }
}

/* 2. Run static 3-body Jacobi-constant conservation check (canonical vs force-only) */
void run_static_jacobi_check(
    const double y0[16], double t_end, int n_out, double rtol, double atol,
    int mode, int k_target, int force_only, double delta_w,
    double *out_t, double *out_CJ_raw, double *out_CJ_mod, double *out_e
) {
    ModelCfg cfg = {mode, k_target, force_only, 0, 0, delta_w, 0.0, 0.0, 0.0, 0.0, 0, 0.0, NULL, NULL, NULL};
    double y[16];
    memcpy(y, y0, 16 * sizeof(double));
    double a_b0 = hypot(y[4] - y[0], y[5] - y[1]);
    double n_b = sqrt(MU_BIN / (a_b0 * a_b0 * a_b0));

    double t = 0.0, h = 5e-4;
    for (int i = 0; i <= n_out; ++i) {
        double ti = (t_end * i) / n_out;
        if (i > 0) rkf78_integrate(&t, ti, y, 16, &h, rtol, atol, &cfg);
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
        double grad_tmp[4];
        double Hmod = eval_H_mod_grad(qx, qy, px, py, a_b, lam_b, t, &cfg, grad_tmp);
        double r = hypot(qx, qy);
        double ex = (py * Lz) / MU_BIN - qx / r;
        double ey = -(px * Lz) / MU_BIN - qy / r;

        out_t[i] = t;
        out_CJ_raw[i] = H3 - n_b * Lz;
        out_CJ_mod[i] = (H3 + Hmod) - n_b * Lz;
        out_e[i] = hypot(ex, ey);
    }
}

/* 3. Run full 1,500-segment migrating 4-body trajectory + exact 4D variational FTLE (s6 reset)
 *    Saves full 1,501 segment-boundary states AND exact cumulative log stretch at every 6-seg reset!
 */
void run_migrating_4body_var(
    const double y0[16], int n_segments, double t_end, double tau_ab,
    double rtol, double atol,
    int mode, int k_target, int force_only, int do_kicks, double delta_w, double omega_off,
    int reset_segs,
    double *out_states,    /* shape (n_segments + 1) * 16 */
    double *out_t_seg,     /* shape (n_segments + 1) */
    double *out_cl_seg     /* exact instantaneous cumulative log stretch at EVERY segment 0..n_segments! */
) {
    ModelCfg cfg = {mode, k_target, force_only, 1, do_kicks, delta_w, omega_off, 0.03, 0.0, 0.0, 0, 0.0, NULL, NULL, NULL};
    double y[20];
    memcpy(y, y0, 16 * sizeof(double));
    /* Initial tangent vector along pure x: (L0, 0, 0, 0) */
    y[16] = L0_AU; y[17] = 0.0; y[18] = 0.0; y[19] = 0.0;

    double cum_log = 0.0;
    double t = 0.0, h = 5e-4;
    memcpy(out_states, y, 16 * sizeof(double));
    out_t_seg[0] = 0.0;
    out_cl_seg[0] = 0.0;

    for (int s = 0; s < n_segments; ++s) {
        double t_prev = t;
        double t_aim = (t_end * (s + 1)) / n_segments;
        double dt_sub = t_aim - t_prev;
        if (do_kicks) apply_binary_homothety(y, exp(0.5 * dt_sub / tau_ab));

        rkf78_integrate(&t, t_aim, y, 20, &h, rtol, atol, &cfg);

        if (do_kicks) {
            double dt_rem = (t - t_prev) - 0.5 * dt_sub;
            apply_binary_homothety(y, exp(dt_rem / tau_ab));
        }

        int seg_num = s + 1;
        memcpy(out_states + (size_t)seg_num * 16, y, 16 * sizeof(double));
        out_t_seg[seg_num] = t;

        double wn = sqrt((y[16] / L0_AU) * (y[16] / L0_AU) + (y[17] / L0_AU) * (y[17] / L0_AU)
                       + (y[18] / V0_AUYR) * (y[18] / V0_AUYR) + (y[19] / V0_AUYR) * (y[19] / V0_AUYR));
        double inst_cl = cum_log + log(wn > 1e-300 ? wn : 1e-300);
        out_cl_seg[seg_num] = inst_cl;

        if ((seg_num % reset_segs == 0) || (seg_num == n_segments)) {
            cum_log = inst_cl;
            y[16] /= wn; y[17] /= wn; y[18] /= wn; y[19] /= wn;
        }
    }
}

/* 4. Run a 20-yr kick-consistent burst window starting from state y0 at seg_idx (for co-rotating G_rot) */
void run_burst_window(
    const double y0[16], double t0, int seg_idx, int n_segments, double t_end, double tau_ab,
    double window_yr, int n_steps, double rtol, double atol,
    int mode, int k_target, int force_only, int do_kicks, double delta_w, double omega_off,
    double *out_states /* shape (n_steps + 1) * 16 */
) {
    ModelCfg cfg = {mode, k_target, force_only, 1, do_kicks, delta_w, omega_off, 0.03, 0.0, 0.0, 0, 0.0, NULL, NULL, NULL};
    double y[16];
    memcpy(y, y0, 16 * sizeof(double));
    double t = t0, h = 4e-4;
    memcpy(out_states, y, 16 * sizeof(double));

    int cur_seg = seg_idx;
    int seg_started = 0;
    double t_seg_prev = t0;
    double dt_cur_seg = 0.0;

    for (int k = 1; k <= n_steps; ++k) {
        double tk = t0 + (window_yr * k) / n_steps;
        if (!do_kicks) {
            rkf78_integrate(&t, tk, y, 16, &h, rtol, atol, &cfg);
        } else {
            while (t < tk - 1e-11) {
                if (!seg_started) {
                    if (cur_seg >= n_segments) {
                        rkf78_integrate(&t, tk, y, 16, &h, rtol, atol, &cfg);
                        break;
                    }
                    t_seg_prev = t;
                    double t_seg_aim = (t_end * (cur_seg + 1)) / n_segments;
                    dt_cur_seg = t_seg_aim - t_seg_prev;
                    apply_binary_homothety(y, exp(0.5 * dt_cur_seg / tau_ab));
                    seg_started = 1;
                }
                double t_seg_aim = (t_end * (cur_seg + 1)) / n_segments;
                if (tk < t_seg_aim - 1e-10) {
                    rkf78_integrate(&t, tk, y, 16, &h, rtol, atol, &cfg);
                    break;
                } else {
                    if (t < t_seg_aim - 1e-12) {
                        rkf78_integrate(&t, t_seg_aim, y, 16, &h, rtol, atol, &cfg);
                    }
                    double dt_rem = (t - t_seg_prev) - 0.5 * dt_cur_seg;
                    apply_binary_homothety(y, exp(dt_rem / tau_ab));
                    cur_seg += 1;
                    seg_started = 0;
                    if (tk <= t + 1e-11) break;
                }
            }
        }
        memcpy(out_states + (size_t)k * 16, y, 16 * sizeof(double));
    }
}

/* Helper: extract osculating angles (wrapped in (-pi, pi]) and elements */
static inline void extract_angles_16(
    const double y[16], double m_out,
    double *a_p, double *e_p, double *varpi_p, double *lam_p,
    double *a_b, double *lam_b, double *lam_o
) {
    double bcx = 0.5 * (y[0] + y[4]), bcy = 0.5 * (y[1] + y[5]);
    double bcvx = 0.5 * (y[2] + y[6]), bcvy = 0.5 * (y[3] + y[7]);
    double qx = y[12] - bcx, qy = y[13] - bcy;
    double px = y[14] - bcvx, py = y[15] - bcvy;
    double r = hypot(qx, qy);
    double v2 = px * px + py * py;
    double a = 1.0 / (2.0 / r - v2 / MU_BIN);
    double Lz = qx * py - qy * px;
    double ex = (py * Lz) / MU_BIN - qx / r;
    double ey = -(px * Lz) / MU_BIN - qy / r;
    double e = hypot(ex, ey);
    double varpi = atan2(ey, ex);
    double u = ex * ex + ey * ey;
    double eta = sqrt(fmax(1.0 - u, 1e-15));
    double beta = 1.0 / (1.0 + eta);
    double Se = (qx * px + qy * py) / sqrt(MU_BIN * fmax(a, 1e-12));
    double cosF = qx / a + ex - beta * Se * ey;
    double sinF = qy / a + ey + beta * Se * ex;
    double F = atan2(sinF, cosF);
    double lp = F - Se;

    double dbx = y[4] - y[0], dby = y[5] - y[1];
    double ab = hypot(dbx, dby);
    double lb = atan2(dby, dbx);

    double ox = y[8] - bcx, oy = y[9] - bcy;
    double ovx = y[10] - bcvx, ovy = y[11] - bcvy;
    double mu_o = G_ASTRO * (M_BIN + m_out);
    double ro = hypot(ox, oy);
    double vo2 = ovx * ovx + ovy * ovy;
    double ao = 1.0 / (2.0 / ro - vo2 / mu_o);
    double Lo = ox * ovy - oy * ovx;
    double exo = (ovy * Lo) / mu_o - ox / ro;
    double eyo = -(ovx * Lo) / mu_o - oy / ro;
    double uo = exo * exo + eyo * eyo;
    double etao = sqrt(fmax(1.0 - uo, 1e-15));
    double betao = 1.0 / (1.0 + etao);
    double Seo = (ox * ovx + oy * ovy) / sqrt(mu_o * fmax(ao, 1e-12));
    double cosFo = ox / ao + exo - betao * Seo * eyo;
    double sinFo = oy / ao + eyo + betao * Seo * exo;
    double lo = atan2(sinFo, cosFo) - Seo;

    *a_p = a; *e_p = e; *varpi_p = varpi; *lam_p = lp;
    *a_b = ab; *lam_b = lb; *lam_o = lo;
}

static inline double unwrap_step(double prev_unw, double cur_raw) {
    double d = remainder(cur_raw - prev_unw, 2.0 * M_PI);
    return prev_unw + d;
}

static void rkf78_integrate_unwrap(
    double *t, double t_target, double y[16], double *h, double rtol, double atol,
    const ModelCfg *cfg, double *lp_unw, double *lb_unw, double *lo_unw
) {
    const double dt_max_unw = 0.004; /* < P_b / 4.5 everywhere => guaranteed alias-free */
    while (*t < t_target - 1e-12) {
        double t_next = *t + dt_max_unw;
        if (t_next > t_target) t_next = t_target;
        rkf78_integrate(t, t_next, y, 16, h, rtol, atol, cfg);
        double ap, ep, wp, lp, ab, lb, lo;
        extract_angles_16(y, cfg->m_out, &ap, &ep, &wp, &lp, &ab, &lb, &lo);
        *lp_unw = unwrap_step(*lp_unw, lp);
        *lb_unw = unwrap_step(*lb_unw, lb);
        *lo_unw = unwrap_step(*lo_unw, lo);
    }
}

/* 5. Fast alias-free uniform-cadence full-run angle & element trace (outputs continuously unwrapped lam_p, lam_b, lam_out) */
void run_angle_trace(
    const double y0[16], int n_segments, double t_end, double tau_ab,
    double dt_sample, int n_samples, double rtol, double atol,
    int mode, int k_target, int force_only, int do_kicks, double delta_w, double omega_off,
    double *out_t, double *out_a_p, double *out_e_p, double *out_varpi_p,
    double *out_lam_p, double *out_lam_b, double *out_lam_out, double *out_a_b
) {
    ModelCfg cfg = {mode, k_target, force_only, 1, do_kicks, delta_w, omega_off, 0.03, 0.0, 0.0, 0, 0.0, NULL, NULL, NULL};
    double y[16];
    memcpy(y, y0, 16 * sizeof(double));
    double t = 0.0, h = 4e-4;
    int cur_seg = 0, seg_started = 0;
    double t_seg_prev = 0.0, dt_cur_seg = 0.0;

    double ap0, ep0, wp0, lp_unw, ab0, lb_unw, lo_unw;
    extract_angles_16(y, cfg.m_out, &ap0, &ep0, &wp0, &lp_unw, &ab0, &lb_unw, &lo_unw);

    for (int idx = 0; idx < n_samples; ++idx) {
        double tk = idx * dt_sample;
        if (tk > t_end) tk = t_end;
        if (idx > 0) {
            if (!do_kicks) {
                rkf78_integrate_unwrap(&t, tk, y, &h, rtol, atol, &cfg, &lp_unw, &lb_unw, &lo_unw);
            } else {
                while (t < tk - 1e-11) {
                    if (!seg_started) {
                        if (cur_seg >= n_segments) {
                            rkf78_integrate_unwrap(&t, tk, y, &h, rtol, atol, &cfg, &lp_unw, &lb_unw, &lo_unw);
                            break;
                        }
                        t_seg_prev = t;
                        double t_seg_aim = (t_end * (cur_seg + 1)) / n_segments;
                        dt_cur_seg = t_seg_aim - t_seg_prev;
                        apply_binary_homothety(y, exp(0.5 * dt_cur_seg / tau_ab));
                        seg_started = 1;
                    }
                    double t_seg_aim = (t_end * (cur_seg + 1)) / n_segments;
                    if (tk < t_seg_aim - 1e-10) {
                        rkf78_integrate_unwrap(&t, tk, y, &h, rtol, atol, &cfg, &lp_unw, &lb_unw, &lo_unw);
                        break;
                    } else {
                        if (t < t_seg_aim - 1e-12) {
                            rkf78_integrate_unwrap(&t, t_seg_aim, y, &h, rtol, atol, &cfg, &lp_unw, &lb_unw, &lo_unw);
                        }
                        double dt_rem = (t - t_seg_prev) - 0.5 * dt_cur_seg;
                        apply_binary_homothety(y, exp(dt_rem / tau_ab));
                        cur_seg += 1;
                        seg_started = 0;
                        if (tk <= t + 1e-11) break;
                    }
                }
            }
        }
        double ap, ep, wp, lp, ab, lb, lo;
        extract_angles_16(y, cfg.m_out, &ap, &ep, &wp, &lp, &ab, &lb, &lo);
        lp_unw = unwrap_step(lp_unw, lp);
        lb_unw = unwrap_step(lb_unw, lb);
        lo_unw = unwrap_step(lo_unw, lo);

        out_t[idx] = t;
        out_a_p[idx] = ap;
        out_e_p[idx] = ep;
        out_varpi_p[idx] = wp;
        out_lam_p[idx] = lp_unw;
        out_lam_b[idx] = lb_unw;
        out_lam_out[idx] = lo_unw;
        out_a_b[idx] = ab;
    }
}

/* 6. Stage 7 audit propagator: 16D or 20D, arbitrary start segment, smooth ramp, fixed-step driver, guard/step counters */
void run_segment_audit(
    const double y0[16], double t0, int n_segs_run, double seg_dt, double tau_ab,
    double rtol, double atol, int mode, int k_target, int force_only, int do_kicks,
    double delta_w, double omega_off, int use_var_20d, int reset_segs,
    double ramp_dur, int fixed_step, double h_fixed,
    double *out_states, double *out_t_seg, double *out_cl_seg,
    int64_t *out_guard_hits, int64_t *out_n_accept, int64_t *out_n_reject
) {
    int64_t gh = 0, na = 0, nr = 0;
    ModelCfg cfg = {
        mode, k_target, force_only, 1, do_kicks, delta_w, omega_off, 0.03,
        t0, ramp_dur, fixed_step, h_fixed, &gh, &na, &nr
    };
    double y[20];
    memcpy(y, y0, 16 * sizeof(double));
    y[16] = L0_AU; y[17] = 0.0; y[18] = 0.0; y[19] = 0.0;
    int n_dim = use_var_20d ? 20 : 16;

    double t = t0, h = fixed_step ? h_fixed : 5e-4;
    double cum_log = 0.0;
    memcpy(out_states, y, 16 * sizeof(double));
    out_t_seg[0] = t;
    out_cl_seg[0] = 0.0;

    for (int s = 0; s < n_segs_run; ++s) {
        double t_prev = t;
        double t_aim = t0 + seg_dt * (s + 1);
        double dt_sub = t_aim - t_prev;
        if (do_kicks) apply_binary_homothety(y, exp(0.5 * dt_sub / tau_ab));
        rkf78_integrate(&t, t_aim, y, n_dim, &h, rtol, atol, &cfg);
        if (do_kicks) {
            double dt_rem = (t - t_prev) - 0.5 * dt_sub;
            apply_binary_homothety(y, exp(dt_rem / tau_ab));
        }
        int seg_num = s + 1;
        memcpy(out_states + (size_t)seg_num * 16, y, 16 * sizeof(double));
        out_t_seg[seg_num] = t;
        if (use_var_20d) {
            double wn = sqrt((y[16] / L0_AU) * (y[16] / L0_AU) + (y[17] / L0_AU) * (y[17] / L0_AU)
                           + (y[18] / V0_AUYR) * (y[18] / V0_AUYR) + (y[19] / V0_AUYR) * (y[19] / V0_AUYR));
            double inst_cl = cum_log + log(wn > 1e-300 ? wn : 1e-300);
            out_cl_seg[seg_num] = inst_cl;
            if ((reset_segs > 0 && seg_num % reset_segs == 0) || (seg_num == n_segs_run)) {
                cum_log = inst_cl;
                y[16] /= wn; y[17] /= wn; y[18] /= wn; y[19] /= wn;
            }
        } else {
            out_cl_seg[seg_num] = 0.0;
        }
    }
    *out_guard_hits = gh;
    *out_n_accept = na;
    *out_n_reject = nr;
}

/* 7. Stage 7 dense local burst window with explicit guard & step counters */
void run_burst_audit(
    const double y0[16], double t0, int seg_idx, int n_segments, double t_end, double tau_ab,
    double window_yr, int n_steps, double rtol, double atol,
    int mode, int k_target, int force_only, int do_kicks, double delta_w, double omega_off,
    double *out_states, int64_t *out_guard_hits, int64_t *out_n_accept, int64_t *out_n_reject
) {
    int64_t gh = 0, na = 0, nr = 0;
    ModelCfg cfg = {
        mode, k_target, force_only, 1, do_kicks, delta_w, omega_off, 0.03,
        0.0, 0.0, 0, 0.0, &gh, &na, &nr
    };
    double y[16];
    memcpy(y, y0, 16 * sizeof(double));
    double t = t0, h = 4e-4;
    memcpy(out_states, y, 16 * sizeof(double));

    int cur_seg = seg_idx;
    int seg_started = 0;
    double t_seg_prev = t0;
    double dt_cur_seg = 0.0;

    for (int k = 1; k <= n_steps; ++k) {
        double tk = t0 + (window_yr * k) / n_steps;
        if (!do_kicks) {
            rkf78_integrate(&t, tk, y, 16, &h, rtol, atol, &cfg);
        } else {
            while (t < tk - 1e-11) {
                if (!seg_started) {
                    if (cur_seg >= n_segments) {
                        rkf78_integrate(&t, tk, y, 16, &h, rtol, atol, &cfg);
                        break;
                    }
                    t_seg_prev = t;
                    double t_seg_aim = (t_end * (cur_seg + 1)) / n_segments;
                    dt_cur_seg = t_seg_aim - t_seg_prev;
                    apply_binary_homothety(y, exp(0.5 * dt_cur_seg / tau_ab));
                    seg_started = 1;
                }
                double t_seg_aim = (t_end * (cur_seg + 1)) / n_segments;
                if (tk < t_seg_aim - 1e-10) {
                    rkf78_integrate(&t, tk, y, 16, &h, rtol, atol, &cfg);
                    break;
                } else {
                    if (t < t_seg_aim - 1e-12) {
                        rkf78_integrate(&t, t_seg_aim, y, 16, &h, rtol, atol, &cfg);
                    }
                    double dt_rem = (t - t_seg_prev) - 0.5 * dt_cur_seg;
                    apply_binary_homothety(y, exp(dt_rem / tau_ab));
                    cur_seg += 1;
                    seg_started = 0;
                    if (tk <= t + 1e-11) break;
                }
            }
        }
        memcpy(out_states + (size_t)k * 16, y, 16 * sizeof(double));
    }
    *out_guard_hits = gh;
    *out_n_accept = na;
    *out_n_reject = nr;
}



