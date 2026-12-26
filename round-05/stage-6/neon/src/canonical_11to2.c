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

#include "hansen_coeffs.h"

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
} ModelCfg;

/* --- Holomorphic pair arithmetic (a, b) with double complex components (never mixing i_geom & i_cs) --- */
typedef struct {
    double complex re;
    double complex im;
} CPair;

static inline CPair cpair_mul(CPair a, CPair b) {
    CPair r;
    r.re = a.re * b.re - a.im * b.im;
    r.im = a.re * b.im + a.im * b.re;
    return r;
}

static inline CPair cpair_pow_int(CPair base, int p) {
    CPair res = {1.0 + 0.0 * I, 0.0 + 0.0 * I};
    int e = p < 0 ? -p : p;
    CPair b = base;
    if (p < 0) b.im = -b.im; /* unit-circle or conjugate inverse for unit phasors */
    while (e > 0) {
        if (e & 1) res = cpair_mul(res, b);
        b = cpair_mul(b, b);
        e >>= 1;
    }
    return res;
}

/* Evaluate Clenshaw Chebyshev polynomial P_{l_idx, k_idx}(u) in double complex */
static inline double complex eval_cheb_c(int li, int ki, double complex u) {
    double complex x = (2.0 * u / HANSEN_U_MAX) - 1.0;
    double complex b_k1 = 0.0, b_k2 = 0.0;
    const double *c = HANSEN_CHEB[li][ki];
    for (int d = HANSEN_DEG; d >= 1; --d) {
        double complex b_k = 2.0 * x * b_k1 - b_k2 + c[d];
        b_k2 = b_k1;
        b_k1 = b_k;
    }
    return x * b_k1 - b_k2 + c[0];
}

/* Exact non-singular Hansen single-harmonic scalar Hamiltonian H_{k:2}(q, p; a_b, lam_b, phase_shift) */
static double complex eval_H_k2_c(
    double complex qx, double complex qy,
    double complex px, double complex py,
    double a_b, double lam_b, int k, double phase_shift
) {
    const int ki = k - HANSEN_K_MIN;
    if (ki < 0 || ki >= HANSEN_N_K) return 0.0;

    double complex r = csqrt(qx * qx + qy * qy);
    double complex v2 = px * px + py * py;
    double complex a = 1.0 / (2.0 / r - v2 / MU_BIN);
    double complex h = qx * py - qy * px;

    double complex ex = (py * h) / MU_BIN - qx / r;
    double complex ey = -(px * h) / MU_BIN - qy / r;
    double complex u = ex * ex + ey * ey;
    double complex eta = csqrt(1.0 - u);
    double complex beta = 1.0 / (1.0 + eta);

    double complex Se = (qx * px + qy * py) / csqrt(MU_BIN * a);
    double complex cosF = qx / a + ex - beta * Se * ey;
    double complex sinF = qy / a + ey + beta * Se * ex;

    /* e^{i lambda} = e^{i F} * e^{-i Se} */
    double complex cS = ccos(Se), sS = csin(Se);
    CPair elam;
    elam.re = cosF * cS + sinF * sS;
    elam.im = sinF * cS - cosF * sS;

    /* (e^{i lam})^k * e^{i(-2 lam_b + phase_shift)} */
    CPair elam_k = cpair_pow_int(elam, k);
    double ang_b = -2.0 * lam_b + phase_shift;
    CPair eb = {cos(ang_b) + 0.0 * I, sin(ang_b) + 0.0 * I};
    CPair ang_term = cpair_mul(elam_k, eb);

    /* Eccentricity factor: if k >= 2 -> (ex - i ey)^{k-2}; if k < 2 -> (ex + i ey)^{2-k} */
    CPair ef = {1.0 + 0.0 * I, 0.0 + 0.0 * I};
    if (k > 2) {
        CPair zconj = {ex, -ey};
        ef = cpair_pow_int(zconj, k - 2);
    } else if (k < 2) {
        CPair zpos = {ex, ey};
        ef = cpair_pow_int(zpos, 2 - k);
    }
    CPair full_ang = cpair_mul(ang_term, ef);

    /* Radial multipole sum over l = 2, 4, 6 */
    double complex rat = a_b / a;
    double complex rat2 = rat * rat;
    double complex rat4 = rat2 * rat2;
    double complex rat6 = rat4 * rat2;

    double complex P2 = eval_cheb_c(0, ki, u);
    double complex P4 = eval_cheb_c(1, ki, u);
    double complex P6 = eval_cheb_c(2, ki, u);

    double complex amp = (3.0 / 16.0) * rat2 * P2
                       + (5.0 / 256.0) * rat4 * P4
                       + (105.0 / 32768.0) * rat6 * P6;

    return -(MU_BIN / a) * amp * full_ang.re;
}

/* Exact binary m=2 multipole potential (l = 2, 4, 6) in position space: depends ONLY on q */
static double complex eval_Vm2_exact_c(
    double complex qx, double complex qy, double a_b, double lam_b
) {
    double complex r2 = qx * qx + qy * qy;
    double complex r = csqrt(r2);
    double complex cphi = qx / r;
    double complex sphi = qy / r;
    /* cos(2(phi - lam_b)) = cos(2phi)cos(2lb) + sin(2phi)sin(2lb) */
    double complex c2p = cphi * cphi - sphi * sphi;
    double complex s2p = 2.0 * cphi * sphi;
    double c2b = cos(2.0 * lam_b), s2b = sin(2.0 * lam_b);
    double complex cos2u = c2p * c2b + s2p * s2b;

    double complex rat2 = (a_b * a_b) / r2;
    double complex rat4 = rat2 * rat2;
    double complex rat6 = rat4 * rat2;
    double complex amp = (3.0 / 16.0) * rat2
                       + (5.0 / 256.0) * rat4
                       + (105.0 / 32768.0) * rat6;
    return -(MU_BIN / r) * amp * cos2u;
}

/* Scalar modifying Hamiltonian H_mod(q, p; a_b, lam_b, t) according to cfg */
static double complex eval_H_mod_c(
    double complex qx, double complex qy,
    double complex px, double complex py,
    double a_b, double lam_b, double t, const ModelCfg *cfg
) {
    if (cfg->mode == MODE_BASELINE_4BODY) {
        return 0.0;
    } else if (cfg->mode == MODE_SINGLE_HARMONIC) {
        return cfg->delta_w * eval_H_k2_c(qx, qy, px, py, a_b, lam_b, cfg->k_target, 0.0);
    } else if (cfg->mode == MODE_SHAM_OFFRES) {
        return cfg->delta_w * eval_H_k2_c(qx, qy, px, py, a_b, lam_b, cfg->k_target, cfg->omega_off * t);
    } else if (cfg->mode == MODE_FAMILY_M2_ZERO) {
        return -eval_Vm2_exact_c(qx, qy, a_b, lam_b);
    } else if (cfg->mode == MODE_RECON_W1) {
        double complex sum_k = 0.0;
        for (int k = HANSEN_K_MIN; k <= HANSEN_K_MAX; ++k) {
            sum_k += eval_H_k2_c(qx, qy, px, py, a_b, lam_b, k, 0.0);
        }
        return sum_k - eval_Vm2_exact_c(qx, qy, a_b, lam_b);
    }
    return 0.0;
}

/* Compute exact canonical vector field (dqx, dqy, dpx, dpy) = (dH_mod/dp, -dH_mod/dq) via complex step */
static void eval_canonical_delta(
    double qx, double qy, double px, double py,
    double a_b, double lam_b, double t, const ModelCfg *cfg,
    double out[4]
) {
    if (cfg->mode == MODE_BASELINE_4BODY) {
        out[0] = out[1] = out[2] = out[3] = 0.0;
        return;
    }
    const double h = 1e-30;
    double complex Hqx = eval_H_mod_c(qx + I * h, qy, px, py, a_b, lam_b, t, cfg);
    double complex Hqy = eval_H_mod_c(qx, qy + I * h, px, py, a_b, lam_b, t, cfg);
    out[2] = -cimag(Hqx) / h; /* dp_x/dt += -dH_mod/dq_x */
    out[3] = -cimag(Hqy) / h; /* dp_y/dt += -dH_mod/dq_y */

    if (cfg->force_only || cfg->mode == MODE_FAMILY_M2_ZERO) {
        out[0] = 0.0;
        out[1] = 0.0;
    } else {
        double complex Hpx = eval_H_mod_c(qx, qy, px + I * h, py, a_b, lam_b, t, cfg);
        double complex Hpy = eval_H_mod_c(qx, qy, px, py + I * h, a_b, lam_b, t, cfg);
        out[0] = cimag(Hpx) / h; /* dq_x/dt += +dH_mod/dp_x */
        out[1] = cimag(Hpy) / h; /* dq_y/dt += +dH_mod/dp_y */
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
                double cp[4], cm[4];
                eval_canonical_delta(qx + eps * wx, qy + eps * wy, px + eps * wvx, py + eps * wvy, a_b, lam_b, t, cfg, cp);
                eval_canonical_delta(qx - eps * wx, qy - eps * wy, px - eps * wvx, py - eps * wvy, a_b, lam_b, t, cfg, cm);
                double inv2e = 0.5 / eps;
                for (int j = 0; j < 4; ++j) dw_mod[j] = (cp[j] - cm[j]) * inv2e;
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
    double h = *h_ptr;
    if (!(h > 0.0 && h <= 5e-3)) h = 5e-4;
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
            h = 0.25 * hs;
            if (h < 1e-12) break;
            continue;
        }

        if (err <= 1.0 || hs <= 1e-11) {
            t += hs;
            memcpy(y, ynew, (size_t)n_dim * sizeof(double));
            if (!is_last) {
                double fac = (err < 1e-16) ? 2.5 : 0.9 * pow(err, -0.125);
                if (fac > 2.5) fac = 2.5;
                if (fac < 0.2) fac = 0.2;
                h = hs * fac;
                if (h > 5e-3) h = 5e-3;
            }
        } else {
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
    ModelCfg cfg = {mode, k_target, force_only, 1, 0, delta_w, omega_off, 0.03};
    *out_H_mod = creal(eval_H_mod_c(qx, qy, px, py, a_b, lam_b, t, &cfg));
    *out_Vm2_exact = creal(eval_Vm2_exact_c(qx, qy, a_b, lam_b));
    eval_canonical_delta(qx, qy, px, py, a_b, lam_b, t, &cfg, out_cdel);
}

/* 2. Run static 3-body Jacobi-constant conservation check (canonical vs force-only) */
void run_static_jacobi_check(
    const double y0[16], double t_end, int n_out, double rtol, double atol,
    int mode, int k_target, int force_only, double delta_w,
    double *out_t, double *out_CJ_raw, double *out_CJ_mod, double *out_e
) {
    ModelCfg cfg = {mode, k_target, force_only, 0, 0, delta_w, 0.0, 0.0};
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
        double Hmod = creal(eval_H_mod_c(qx, qy, px, py, a_b, lam_b, t, &cfg));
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
    ModelCfg cfg = {mode, k_target, force_only, 1, do_kicks, delta_w, omega_off, 0.03};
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
    ModelCfg cfg = {mode, k_target, force_only, 1, do_kicks, delta_w, omega_off, 0.03};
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

/* 5. Fast uniform-cadence full-run angle & element trace (e.g., dt = 0.02 yr over 0..23,245 yr) */
void run_angle_trace(
    const double y0[16], int n_segments, double t_end, double tau_ab,
    double dt_sample, int n_samples, double rtol, double atol,
    int mode, int k_target, int force_only, int do_kicks, double delta_w, double omega_off,
    double *out_t, double *out_a_p, double *out_e_p, double *out_varpi_p,
    double *out_lam_p, double *out_lam_b, double *out_lam_out, double *out_a_b
) {
    ModelCfg cfg = {mode, k_target, force_only, 1, do_kicks, delta_w, omega_off, 0.03};
    double y[16];
    memcpy(y, y0, 16 * sizeof(double));
    double t = 0.0, h = 4e-4;
    int cur_seg = 0, seg_started = 0;
    double t_seg_prev = 0.0, dt_cur_seg = 0.0;

    for (int idx = 0; idx < n_samples; ++idx) {
        double tk = idx * dt_sample;
        if (tk > t_end) tk = t_end;
        if (idx > 0) {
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
        }
        /* Compute binary barycentric osculating elements cleanly */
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
        double lam_p = F - Se;

        double dbx = y[4] - y[0], dby = y[5] - y[1];
        double a_b = hypot(dbx, dby);
        double lam_b = atan2(dby, dbx);

        /* Outer companion mean longitude relative to binary COM */
        double ox = y[8] - bcx, oy = y[9] - bcy;
        double ovx = y[10] - bcvx, ovy = y[11] - bcvy;
        double mu_o = G_ASTRO * (M_BIN + cfg.m_out);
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
        double lam_o = atan2(sinFo, cosFo) - Seo;

        out_t[idx] = t;
        out_a_p[idx] = a;
        out_e_p[idx] = e;
        out_varpi_p[idx] = varpi;
        out_lam_p[idx] = lam_p;
        out_lam_b[idx] = lam_b;
        out_lam_out[idx] = lam_o;
        out_a_b[idx] = a_b;
    }
}

