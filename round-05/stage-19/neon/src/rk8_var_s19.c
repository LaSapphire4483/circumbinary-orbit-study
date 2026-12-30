/*
 * Round 05 Stage 19 Part B (Neon Independent) — RK8+Kahan Variational Engine
 *
 * Simultaneously integrates:
 *   - Base planet trajectory yp[4] in physical coordinates using exact Stage 18 binary64 RHS
 *     (bitwise identical to archived Stage 18 Y baselines when model_id == 0).
 *   - Normalized canonical state transition matrix M[4x4] (dM/dt = J_norm * M, M(1720) = I_4).
 *   - Independent tangent column xi[4] (dxi/dt = J_norm * xi, xi(1720) = v_init).
 *
 * Exact local Jacobian J_phys = df/dy is computed with:
 *   - Closed-form analytic Hessian for the 3-body gravity (star 1, star 2, outer planet).
 *   - Exact 4-tangent forward-mode Automatic Differentiation (Dual4) of eval_Hk_grad_d
 *     for the canonical L20 resonant removal terms (k=10 and k=11), giving exact symmetric
 *     Hessians (analytically symplectic variational flow) to machine precision (~1e-15).
 *
 * Models:
 *   model_id == 0 (Y):    dw10 = 0, dw11 = -1 at all stages.
 *   model_id == 1 (Y-10): dw11 = -1 always; on first segment (s == 0), at each RK stage phase
 *                         u = (i + c_s)/n, r(u) ramps smoothly from 0 to 1 over u in [0.45, 0.55]
 *                         via 0.5*(1 - cos(pi*(u - 0.45)/0.10)), dw10 = -r(u); dw10 = -1 for s >= 1.
 *
 * Compile (strictly no fast-math, no FMA contraction):
 *   gcc -std=c11 -O3 -march=native -fno-math-errno -ffp-contract=off -fno-fast-math \
 *       -Wall -Wextra -Werror -shared -fPIC rk8_var_s19.c -lm -o librk8_var_s19.so
 */

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "../../../stage-12/shared/ephem.h"
#include "../../../stage-8/neon/src/hansen_s8_L20.h"

#define G_ASTRO_D   (0x1.3bd3cc9be45dep+5)
#define M_STAR_D    (0.5)
#define M_OUT_D     (0x1.eb851eb851eb8p-6)
#define PI_D        (3.141592653589793238462643383279502884)

#define GUARD_NONFINITE (1)
#define GUARD_INV_A     (2)
#define GUARD_U_MAX     (4)

/* ============================================================================
 * 4-tangent Forward-Mode Automatic Differentiation (Dual4)
 * ============================================================================ */
typedef struct {
    double v;
    double d[4];
} Dual4;

static inline Dual4 d4_const(double x) {
    Dual4 r = {x, {0.0, 0.0, 0.0, 0.0}};
    return r;
}

static inline Dual4 d4_var(double x, int idx) {
    Dual4 r = {x, {0.0, 0.0, 0.0, 0.0}};
    r.d[idx] = 1.0;
    return r;
}

static inline Dual4 d4_add(Dual4 a, Dual4 b) {
    Dual4 r;
    r.v = a.v + b.v;
    r.d[0] = a.d[0] + b.d[0]; r.d[1] = a.d[1] + b.d[1];
    r.d[2] = a.d[2] + b.d[2]; r.d[3] = a.d[3] + b.d[3];
    return r;
}

static inline Dual4 d4_sub(Dual4 a, Dual4 b) {
    Dual4 r;
    r.v = a.v - b.v;
    r.d[0] = a.d[0] - b.d[0]; r.d[1] = a.d[1] - b.d[1];
    r.d[2] = a.d[2] - b.d[2]; r.d[3] = a.d[3] - b.d[3];
    return r;
}

static inline Dual4 d4_neg(Dual4 a) {
    Dual4 r;
    r.v = -a.v;
    r.d[0] = -a.d[0]; r.d[1] = -a.d[1]; r.d[2] = -a.d[2]; r.d[3] = -a.d[3];
    return r;
}

static inline Dual4 d4_scale(Dual4 a, double c) {
    Dual4 r;
    r.v = a.v * c;
    r.d[0] = a.d[0] * c; r.d[1] = a.d[1] * c;
    r.d[2] = a.d[2] * c; r.d[3] = a.d[3] * c;
    return r;
}

static inline Dual4 d4_add_c(Dual4 a, double c) {
    Dual4 r = a;
    r.v += c;
    return r;
}

static inline Dual4 d4_mul(Dual4 a, Dual4 b) {
    Dual4 r;
    r.v = a.v * b.v;
    r.d[0] = a.d[0] * b.v + a.v * b.d[0];
    r.d[1] = a.d[1] * b.v + a.v * b.d[1];
    r.d[2] = a.d[2] * b.v + a.v * b.d[2];
    r.d[3] = a.d[3] * b.v + a.v * b.d[3];
    return r;
}

static inline Dual4 d4_inv(Dual4 a) {
    Dual4 r;
    double inv = 1.0 / a.v;
    double ninv2 = -inv * inv;
    r.v = inv;
    r.d[0] = a.d[0] * ninv2; r.d[1] = a.d[1] * ninv2;
    r.d[2] = a.d[2] * ninv2; r.d[3] = a.d[3] * ninv2;
    return r;
}

static inline Dual4 d4_div(Dual4 a, Dual4 b) {
    return d4_mul(a, d4_inv(b));
}

static inline Dual4 d4_sqrt(Dual4 a) {
    Dual4 r;
    double s = sqrt(a.v);
    double fac = 0.5 / s;
    r.v = s;
    r.d[0] = a.d[0] * fac; r.d[1] = a.d[1] * fac;
    r.d[2] = a.d[2] * fac; r.d[3] = a.d[3] * fac;
    return r;
}

static inline void d4_sincos(Dual4 a, Dual4 *out_s, Dual4 *out_c) {
    double sv = sin(a.v), cv = cos(a.v);
    out_s->v = sv;
    out_c->v = cv;
    for (int i = 0; i < 4; ++i) {
        out_s->d[i] = cv * a.d[i];
        out_c->d[i] = -sv * a.d[i];
    }
}

static inline void cmul_d4(Dual4 ar, Dual4 ai, Dual4 br, Dual4 bi, Dual4 *rr, Dual4 *ri) {
    *rr = d4_sub(d4_mul(ar, br), d4_mul(ai, bi));
    *ri = d4_add(d4_mul(ar, bi), d4_mul(ai, br));
}

static inline void cpow_d4(Dual4 br, Dual4 bi, int p, Dual4 *rr, Dual4 *ri) {
    Dual4 tr = d4_const(1.0), ti = d4_const(0.0);
    int e = p;
    while (e > 0) {
        if (e & 1) {
            Dual4 nr = d4_sub(d4_mul(tr, br), d4_mul(ti, bi));
            ti = d4_add(d4_mul(tr, bi), d4_mul(ti, br));
            tr = nr;
        }
        Dual4 nr = d4_sub(d4_mul(br, br), d4_mul(bi, bi));
        bi = d4_scale(d4_mul(br, bi), 2.0);
        br = nr;
        e >>= 1;
    }
    *rr = tr;
    *ri = ti;
}

static inline void precompute_cheb_d4(Dual4 u, Dual4 T[S8_CHEB_DEG + 1], Dual4 dTdu[S8_CHEB_DEG + 1]) {
    const double scale = 2.0 / (double)S8_U_MAX;
    Dual4 x = d4_add_c(d4_scale(u, scale), -1.0);
    Dual4 two_x = d4_scale(x, 2.0);
    T[0] = d4_const(1.0);
    T[1] = x;
    Dual4 dTx[S8_CHEB_DEG + 1];
    dTx[0] = d4_const(0.0);
    dTx[1] = d4_const(1.0);
    for (int d = 2; d <= S8_CHEB_DEG; ++d) {
        T[d] = d4_sub(d4_mul(two_x, T[d - 1]), T[d - 2]);
        dTx[d] = d4_sub(d4_add(d4_scale(T[d - 1], 2.0), d4_mul(two_x, dTx[d - 1])), dTx[d - 2]);
    }
    for (int d = 0; d <= S8_CHEB_DEG; ++d) dTdu[d] = d4_scale(dTx[d], scale);
}

static inline void eval_P_lk_d4(
    int li, int ki, Dual4 inv_1mu, Dual4 inv_1mu_pow_lp2,
    const Dual4 T[S8_CHEB_DEG + 1], const Dual4 dTdu[S8_CHEB_DEG + 1],
    Dual4 *out_P, Dual4 *out_dPdu
) {
    const double *c = S8_HANSEN_Q_CHEB[li][ki];
    Dual4 q = d4_const(0.0), dq = d4_const(0.0);
    for (int d = 0; d <= S8_CHEB_DEG; ++d) {
        q = d4_add(q, d4_scale(T[d], c[d]));
        dq = d4_add(dq, d4_scale(dTdu[d], c[d]));
    }
    const double lp2 = (double)(S8_L_ORDERS[li] + 2);
    *out_P = d4_mul(q, inv_1mu_pow_lp2);
    *out_dPdu = d4_mul(d4_add(dq, d4_scale(d4_mul(q, inv_1mu), lp2)), inv_1mu_pow_lp2);
}

/* Exact forward-mode AD of eval_Hk_grad_d -> returns grad_d4[a].d[b] = d^2 H_k / (dz_a dz_b) */
static void eval_Hk_hess_ad(
    double qx0, double qy0, double px0, double py0,
    double a_b, double lam_b, int k, double dwk_eff,
    double hess[4][4]
) {
    if (dwk_eff == 0.0) {
        memset(hess, 0, 16 * sizeof(double));
        return;
    }
    const double MU = (double)G_ASTRO_D;
    const double inv_MU = 1.0 / MU;

    Dual4 qx = d4_var(qx0, 0), qy = d4_var(qy0, 1);
    Dual4 px = d4_var(px0, 2), py = d4_var(py0, 3);

    Dual4 r2 = d4_add(d4_mul(qx, qx), d4_mul(qy, qy));
    Dual4 r = d4_sqrt(r2);
    Dual4 rho = d4_inv(r);
    Dual4 v2 = d4_add(d4_mul(px, px), d4_mul(py, py));
    Dual4 inv_a = d4_sub(d4_scale(rho, 2.0), d4_scale(v2, inv_MU));
    if (!(inv_a.v > 0.2) || !isfinite(inv_a.v)) {
        memset(hess, 0, 16 * sizeof(double));
        return;
    }
    Dual4 a = d4_inv(inv_a);
    Dual4 h = d4_sub(d4_mul(qx, py), d4_mul(qy, px));
    Dual4 ex = d4_sub(d4_scale(d4_mul(py, h), inv_MU), d4_mul(qx, rho));
    Dual4 ey = d4_sub(d4_neg(d4_scale(d4_mul(px, h), inv_MU)), d4_mul(qy, rho));
    Dual4 u = d4_add(d4_mul(ex, ex), d4_mul(ey, ey));
    if (!(u.v < (double)S8_U_MAX) || !isfinite(u.v)) {
        memset(hess, 0, 16 * sizeof(double));
        return;
    }

    Dual4 one_m_u = d4_add_c(d4_neg(u), 1.0);
    Dual4 eta = d4_sqrt(one_m_u);
    Dual4 beta = d4_inv(d4_add_c(eta, 1.0));
    Dual4 D = d4_add(d4_mul(qx, px), d4_mul(qy, py));
    Dual4 s_a = d4_sqrt(d4_scale(a, MU));
    Dual4 Se = d4_div(D, s_a);
    Dual4 bS = d4_mul(beta, Se);
    Dual4 cF = d4_sub(d4_add(d4_mul(qx, inv_a), ex), d4_mul(bS, ey));
    Dual4 sF = d4_add(d4_add(d4_mul(qy, inv_a), ey), d4_mul(bS, ex));
    Dual4 sS, cS;
    d4_sincos(Se, &sS, &cS);
    Dual4 lr = d4_add(d4_mul(cF, cS), d4_mul(sF, sS));
    Dual4 li = d4_sub(d4_mul(sF, cS), d4_mul(cF, sS));

    Dual4 alpha = d4_scale(inv_a, 0.5 * a_b);
    Dual4 alpha2 = d4_mul(alpha, alpha);
    Dual4 inv_1mu = d4_inv(one_m_u);
    Dual4 T[S8_CHEB_DEG + 1], dTdu[S8_CHEB_DEG + 1];
    precompute_cheb_d4(u, T, dTdu);

    const int ki = k - S8_K_MIN;
    const int m = k - 2;
    Dual4 amp = d4_const(0.0), dAmp_du = d4_const(0.0), sum_lp1_t = d4_const(0.0);
    Dual4 alpha_pow = alpha2;
    Dual4 inv_1mu_2 = d4_mul(inv_1mu, inv_1mu);
    Dual4 inv_1mu_pow = d4_mul(inv_1mu_2, inv_1mu_2);
    for (int idx_l = 0; idx_l < S8_NL; ++idx_l) {
        int l_ord = S8_L_ORDERS[idx_l];
        if (l_ord > 20) break;
        Dual4 P, dP;
        eval_P_lk_d4(idx_l, ki, inv_1mu, inv_1mu_pow, T, dTdu, &P, &dP);
        Dual4 fac = d4_scale(alpha_pow, S8_C_L2[idx_l]);
        Dual4 tl = d4_mul(fac, P);
        amp = d4_add(amp, tl);
        dAmp_du = d4_add(dAmp_du, d4_mul(fac, dP));
        sum_lp1_t = d4_add(sum_lp1_t, d4_scale(tl, (double)(l_ord + 1)));
        alpha_pow = d4_mul(alpha_pow, alpha2);
        inv_1mu_pow = d4_mul(inv_1mu_pow, inv_1mu_2);
    }

    Dual4 ebr = d4_const(cos(-2.0 * lam_b)), ebi = d4_const(sin(-2.0 * lam_b));
    Dual4 lkm1_r, lkm1_i, lk_r, lk_i;
    cpow_d4(lr, li, k - 1, &lkm1_r, &lkm1_i);
    cmul_d4(lkm1_r, lkm1_i, lr, li, &lk_r, &lk_i);

    Dual4 neg_ey = d4_neg(ey);
    Dual4 zm1_r, zm1_i, z_r, z_i;
    cpow_d4(ex, neg_ey, m - 1, &zm1_r, &zm1_i);
    cmul_d4(zm1_r, zm1_i, ex, neg_ey, &z_r, &z_i);

    Dual4 Rr, Ri, Qr, Qi, Wr, Wi;
    cmul_d4(lk_r, lk_i, ebr, ebi, &Rr, &Ri);
    cmul_d4(ebr, ebi, z_r, z_i, &Qr, &Qi);
    cmul_d4(Rr, Ri, z_r, z_i, &Wr, &Wi);

    const double pref = -dwk_eff * MU;
    Dual4 g_inva = d4_scale(d4_mul(sum_lp1_t, Wr), pref);
    Dual4 g_u = d4_scale(d4_mul(d4_mul(inv_a, dAmp_du), Wr), pref);
    Dual4 g_Wr = d4_scale(d4_mul(inv_a, amp), pref);

    Dual4 dWl_r, dWl_i, dWz_r, dWz_i;
    cmul_d4(lkm1_r, lkm1_i, Qr, Qi, &dWl_r, &dWl_i);
    Dual4 g_lr = d4_scale(d4_mul(g_Wr, dWl_r), (double)k);
    Dual4 g_li = d4_scale(d4_mul(g_Wr, dWl_i), -(double)k);

    cmul_d4(Rr, Ri, zm1_r, zm1_i, &dWz_r, &dWz_i);
    Dual4 g_ex = d4_scale(d4_mul(g_Wr, dWz_r), (double)m);
    Dual4 g_ey = d4_scale(d4_mul(g_Wr, dWz_i), (double)m);

    Dual4 g_cF = d4_sub(d4_mul(g_lr, cS), d4_mul(g_li, sS));
    Dual4 g_sF = d4_add(d4_mul(g_lr, sS), d4_mul(g_li, cS));
    Dual4 g_Se = d4_sub(d4_mul(g_lr, li), d4_mul(g_li, lr));

    Dual4 g_qx = d4_mul(g_cF, inv_a);
    Dual4 g_qy = d4_mul(g_sF, inv_a);
    g_inva = d4_add(g_inva, d4_add(d4_mul(g_cF, qx), d4_mul(g_sF, qy)));
    g_ex = d4_add(g_ex, d4_add(g_cF, d4_mul(g_sF, bS)));
    g_ey = d4_add(g_ey, d4_sub(g_sF, d4_mul(g_cF, bS)));

    Dual4 g_bS = d4_sub(d4_mul(g_sF, ex), d4_mul(g_cF, ey));
    Dual4 g_beta = d4_mul(g_bS, Se);
    g_Se = d4_add(g_Se, d4_mul(g_bS, beta));

    Dual4 g_D = d4_div(g_Se, s_a);
    g_inva = d4_add(g_inva, d4_scale(d4_mul(d4_mul(g_Se, Se), a), 0.5));
    g_qx = d4_add(g_qx, d4_mul(g_D, px));
    g_qy = d4_add(g_qy, d4_mul(g_D, py));
    Dual4 g_px = d4_mul(g_D, qx);
    Dual4 g_py = d4_mul(g_D, qy);

    g_u = d4_add(g_u, d4_scale(d4_div(d4_mul(g_beta, d4_mul(beta, beta)), eta), 0.5));
    g_ex = d4_add(g_ex, d4_scale(d4_mul(g_u, ex), 2.0));
    g_ey = d4_add(g_ey, d4_scale(d4_mul(g_u, ey), 2.0));

    Dual4 g_h = d4_scale(d4_sub(d4_mul(g_ex, py), d4_mul(g_ey, px)), inv_MU);
    Dual4 h_over_MU = d4_scale(h, inv_MU);
    g_py = d4_add(g_py, d4_mul(g_ex, h_over_MU));
    g_px = d4_sub(g_px, d4_mul(g_ey, h_over_MU));
    g_qx = d4_sub(g_qx, d4_mul(g_ex, rho));
    g_qy = d4_sub(g_qy, d4_mul(g_ey, rho));
    Dual4 g_rho = d4_neg(d4_add(d4_mul(g_ex, qx), d4_mul(g_ey, qy)));

    g_qx = d4_add(g_qx, d4_mul(g_h, py));
    g_qy = d4_sub(g_qy, d4_mul(g_h, px));
    g_px = d4_sub(g_px, d4_mul(g_h, qy));
    g_py = d4_add(g_py, d4_mul(g_h, qx));

    g_rho = d4_add(g_rho, d4_scale(g_inva, 2.0));
    Dual4 g_v2 = d4_scale(g_inva, -inv_MU);
    g_px = d4_add(g_px, d4_scale(d4_mul(g_v2, px), 2.0));
    g_py = d4_add(g_py, d4_scale(d4_mul(g_v2, py), 2.0));

    Dual4 inv_r3 = d4_mul(rho, d4_mul(rho, rho));
    g_qx = d4_sub(g_qx, d4_mul(d4_mul(g_rho, qx), inv_r3));
    g_qy = d4_sub(g_qy, d4_mul(d4_mul(g_rho, qy), inv_r3));

    for (int b = 0; b < 4; ++b) {
        hess[0][b] = g_qx.d[b];
        hess[1][b] = g_qy.d[b];
        hess[2][b] = g_px.d[b];
        hess[3][b] = g_py.d[b];
    }
}

/* ============================================================================
 * Exact Stage 18 binary64 RHS (preserves 100% bitwise agreement on Y baselines)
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
    int k, double dwk_eff, int64_t *guard_hits, int *guard_reason, double grad[4]
) {
    if (dwk_eff == 0.0) {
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
    const int m = k - 2;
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
    grad[0] = g_qx; grad[1] = g_qy; grad[2] = g_px; grad[3] = g_py;
    return H_val;
}

static inline void rhs_and_jac_s19_d(
    const double bg[12], const double yp[4],
    double dw10_eff, double dw11_eff, const double sc[4],
    int64_t *guard_hits, int *guard_reason,
    double dydt[4], double J_norm[4][4]
) {
    int gr = check_uniform_guard_d(bg, yp);
    if (gr != 0) {
        if (guard_hits) (*guard_hits)++;
        if (guard_reason) (*guard_reason) |= gr;
        dydt[0] = dydt[1] = dydt[2] = dydt[3] = 0.0;
        memset(J_norm, 0, 16 * sizeof(double));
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
    double inv_r1p_5 = inv_r1p_3 / r1p_2;

    double dx2p = xp - x2, dy2p = yp_ - y2;
    double r2p_2 = dx2p * dx2p + dy2p * dy2p;
    double inv_r2p_3 = 1.0 / (r2p_2 * sqrt(r2p_2));
    double inv_r2p_5 = inv_r2p_3 / r2p_2;

    double dxop = xp - xo, dyop = yp_ - yo;
    double rop_2 = dxop * dxop + dyop * dyop;
    double inv_rop_3 = 1.0 / (rop_2 * sqrt(rop_2));
    double inv_rop_5 = inv_rop_3 / rop_2;

    double axp = -gm_star * dx1p * inv_r1p_3 - gm_star * dx2p * inv_r2p_3 - gm_out * dxop * inv_rop_3;
    double ayp = -gm_star * dy1p * inv_r1p_3 - gm_star * dy2p * inv_r2p_3 - gm_out * dyop * inv_rop_3;

    /* 3-body gravity Jacobian in physical coordinates */
    double Jp[4][4];
    memset(Jp, 0, sizeof(Jp));
    Jp[0][2] = 1.0;
    Jp[1][3] = 1.0;
    Jp[2][0] = -gm_star * (inv_r1p_3 - 3.0 * dx1p * dx1p * inv_r1p_5)
               -gm_star * (inv_r2p_3 - 3.0 * dx2p * dx2p * inv_r2p_5)
               -gm_out  * (inv_rop_3 - 3.0 * dxop * dxop * inv_rop_5);
    double hxy = gm_star * (3.0 * dx1p * dy1p * inv_r1p_5)
               + gm_star * (3.0 * dx2p * dy2p * inv_r2p_5)
               + gm_out  * (3.0 * dxop * dyop * inv_rop_5);
    Jp[2][1] = hxy;
    Jp[3][0] = hxy;
    Jp[3][1] = -gm_star * (inv_r1p_3 - 3.0 * dy1p * dy1p * inv_r1p_5)
               -gm_star * (inv_r2p_3 - 3.0 * dy2p * dy2p * inv_r2p_5)
               -gm_out  * (inv_rop_3 - 3.0 * dyop * dyop * inv_rop_5);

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
        double H10[4][4], H11[4][4];
        if (dw10_eff != 0.0) {
            eval_Hk_grad_d(qx, qy, px, py, r12, lam_b, 10, dw10_eff, guard_hits, guard_reason, g10);
            eval_Hk_hess_ad(qx, qy, px, py, r12, lam_b, 10, dw10_eff, H10);
            for (int b = 0; b < 4; ++b) {
                Jp[0][b] += H10[2][b];
                Jp[1][b] += H10[3][b];
                Jp[2][b] -= H10[0][b];
                Jp[3][b] -= H10[1][b];
            }
        }
        if (dw11_eff != 0.0) {
            eval_Hk_grad_d(qx, qy, px, py, r12, lam_b, 11, dw11_eff, guard_hits, guard_reason, g11);
            eval_Hk_hess_ad(qx, qy, px, py, r12, lam_b, 11, dw11_eff, H11);
            for (int b = 0; b < 4; ++b) {
                Jp[0][b] += H11[2][b];
                Jp[1][b] += H11[3][b];
                Jp[2][b] -= H11[0][b];
                Jp[3][b] -= H11[1][b];
            }
        }
        if (dw11_eff == 0.0) {
            dydt[0] = vxp + g10[2]; dydt[1] = vyp + g10[3];
            dydt[2] = axp - g10[0]; dydt[3] = ayp - g10[1];
        } else if (dw10_eff == 0.0) {
            dydt[0] = vxp + g11[2]; dydt[1] = vyp + g11[3];
            dydt[2] = axp - g11[0]; dydt[3] = ayp - g11[1];
        } else {
            dydt[0] = vxp + (g10[2] + g11[2]); dydt[1] = vyp + (g10[3] + g11[3]);
            dydt[2] = axp - (g10[0] + g11[0]); dydt[3] = ayp - (g10[1] + g11[1]);
        }
    } else {
        dydt[0] = vxp; dydt[1] = vyp; dydt[2] = axp; dydt[3] = ayp;
    }

    /* Similarity transform to normalized canonical coordinates: J_norm = S^{-1} J_phys S */
    for (int a = 0; a < 4; ++a) {
        double inv_sa = 1.0 / sc[a];
        for (int b = 0; b < 4; ++b) {
            J_norm[a][b] = Jp[a][b] * (sc[b] * inv_sa);
        }
    }
}

static inline double eval_dw10_stage(int model_id, int seg_idx, int local_i, double c_s, int n_steps) {
    if (model_id == 0) return 0.0;
    if (seg_idx > 0) return -1.0;
    double u = ((double)local_i + c_s) / (double)n_steps;
    if (u <= 0.45) return 0.0;
    if (u >= 0.55) return -1.0;
    return -0.5 * (1.0 - cos(PI_D * (u - 0.45) / 0.10));
}

/* ============================================================================
 * Exported Pre-Flight Probes
 * ============================================================================ */
void probe_ep_double_s19(const Cell *grid, int i, double c, int n, double out[12]) {
    ep_double(grid, i, (long double)c, n, out);
}

size_t get_cells_nbytes_s19(void) {
    return (size_t)CELLS * sizeof(Cell);
}

void probe_rhs_jac_s19(
    const double bg[12], const double yp[4],
    double dw10_eff, double dw11_eff, const double sc[4],
    double out_dydt[4], double out_J_norm[16]
) {
    int64_t gh = 0;
    int gr = 0;
    double Jn[4][4];
    rhs_and_jac_s19_d(bg, yp, dw10_eff, dw11_eff, sc, &gh, &gr, out_dydt, Jn);
    for (int a = 0; a < 4; ++a)
        for (int b = 0; b < 4; ++b)
            out_J_norm[a * 4 + b] = Jn[a][b];
}

/* ============================================================================
 * Pure 2-Body Kepler Variational RK8 Verification Kernel (for pre-flight test)
 * ============================================================================ */
int run_kepler_var_rk8_s19(
    const double q0[4],
    const double sc[4],
    int n_segs,
    int steps_per_seg,
    double *out_y_edges,   /* (n_segs + 1) * 4 */
    double *out_M_edges    /* (n_segs + 1) * 16 */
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
    (void)c;

    double state[20], kerr[20], k[13][20], yt[20];
    memcpy(state, q0, 4 * sizeof(double));
    memset(state + 4, 0, 16 * sizeof(double));
    state[4] = state[9] = state[14] = state[19] = 1.0;

    memcpy(out_y_edges, state, 4 * sizeof(double));
    memcpy(out_M_edges, state + 4, 16 * sizeof(double));
    const double hs = ep_H.hi / (double)steps_per_seg;
    const double MU = (double)G_ASTRO_D;

    for (int seg = 0; seg < n_segs; ++seg) {
        memset(kerr, 0, sizeof(kerr));
        for (int i = 0; i < steps_per_seg; ++i) {
            for (int s = 0; s < 13; ++s) {
                if (s == 0) {
                    memcpy(yt, state, sizeof(yt));
                } else {
                    for (int j = 0; j < 20; ++j) {
                        double sum = 0.0;
                        for (int l = 0; l < s; ++l)
                            if (a[s][l] != 0.0) sum += a[s][l] * k[l][j];
                        yt[j] = state[j] + hs * sum;
                    }
                }
                double x = yt[0], y = yt[1], vx = yt[2], vy = yt[3];
                double r2 = x * x + y * y;
                double inv_r3 = 1.0 / (r2 * sqrt(r2));
                double inv_r5 = inv_r3 / r2;
                k[s][0] = vx; k[s][1] = vy;
                k[s][2] = -MU * x * inv_r3;
                k[s][3] = -MU * y * inv_r3;

                double Jp[4][4] = {{0}};
                Jp[0][2] = 1.0; Jp[1][3] = 1.0;
                Jp[2][0] = -MU * (inv_r3 - 3.0 * x * x * inv_r5);
                Jp[2][1] = MU * 3.0 * x * y * inv_r5;
                Jp[3][0] = Jp[2][1];
                Jp[3][1] = -MU * (inv_r3 - 3.0 * y * y * inv_r5);
                double Jn[4][4];
                for (int r = 0; r < 4; ++r)
                    for (int q = 0; q < 4; ++q)
                        Jn[r][q] = Jp[r][q] * (sc[q] / sc[r]);
                for (int r = 0; r < 4; ++r) {
                    for (int col = 0; col < 4; ++col) {
                        double acc = 0.0;
                        for (int q = 0; q < 4; ++q) acc += Jn[r][q] * yt[4 + q * 4 + col];
                        k[s][4 + r * 4 + col] = acc;
                    }
                }
            }
            for (int j = 0; j < 20; ++j) {
                double inc = hs * (
                    b8[5] * k[5][j] + b8[6] * k[6][j] + b8[7] * k[7][j]
                  + b8[8] * k[8][j] + b8[9] * k[9][j] + b8[11] * k[11][j] + b8[12] * k[12][j]
                );
                double d = inc - kerr[j];
                double snew = state[j] + d;
                kerr[j] = (snew - state[j]) - d;
                state[j] = snew;
            }
        }
        memcpy(out_y_edges + (size_t)(seg + 1) * 4, state, 4 * sizeof(double));
        memcpy(out_M_edges + (size_t)(seg + 1) * 16, state + 4, 16 * sizeof(double));
    }
    return 0;
}

/* ============================================================================
 * Main 24-ODE RK8+Kahan Variational Propagator (yp[4], M[16], xi[4])
 * ============================================================================ */
static void step_rk8_var_kahan_s19(
    const Cell *grid, int seg_idx, int local_i, int n_steps, double hs,
    int model_id, const double sc[4],
    double state[24], double kerr[24], int64_t *guard_hits, int *guard_reason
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

    double k[13][24], yt[24], bg[12], Jn[4][4];

    for (int s = 0; s < 13; ++s) {
        if (s == 0) {
            memcpy(yt, state, sizeof(yt));
        } else {
            for (int j = 0; j < 24; ++j) {
                double sum = 0.0;
                for (int l = 0; l < s; ++l) {
                    if (a[s][l] != 0.0) sum += a[s][l] * k[l][j];
                }
                yt[j] = state[j] + hs * sum;
            }
        }
        ep_double(grid, local_i, (long double)c[s], n_steps, bg);
        double dw10_s = eval_dw10_stage(model_id, seg_idx, local_i, c[s], n_steps);
        rhs_and_jac_s19_d(bg, yt, dw10_s, -1.0, sc, guard_hits, guard_reason, k[s], Jn);
        if (*guard_reason != 0) return;

        /* dM/dt = Jn * M (columns 0..3) and dxi/dt = Jn * xi (column 4) */
        for (int r = 0; r < 4; ++r) {
            double j0 = Jn[r][0], j1 = Jn[r][1], j2 = Jn[r][2], j3 = Jn[r][3];
            for (int col = 0; col < 4; ++col) {
                k[s][4 + r * 4 + col] = j0 * yt[4 + col]
                                      + j1 * yt[8 + col]
                                      + j2 * yt[12 + col]
                                      + j3 * yt[16 + col];
            }
            k[s][20 + r] = j0 * yt[20] + j1 * yt[21] + j2 * yt[22] + j3 * yt[23];
        }
    }

    for (int j = 0; j < 24; ++j) {
        double inc = hs * (
            b8[5] * k[5][j] + b8[6] * k[6][j] + b8[7] * k[7][j]
          + b8[8] * k[8][j] + b8[9] * k[9][j] + b8[11] * k[11][j] + b8[12] * k[12][j]
        );
        double d = inc - kerr[j];
        double snew = state[j] + d;
        kerr[j] = (snew - state[j]) - d;
        state[j] = snew;
    }
}

int run_var_rk8_s19(
    const char *cache_dir,
    const double yp_init[4],
    const double xi_init[4],
    const double sc[4],
    int start_seg,
    int n_segs,
    int steps_per_seg,
    int model_id,              /* 0 = Y, 1 = Y-10 */
    int dense_per_seg,         /* 256 */
    int fine_seg_start,        /* e.g. 1729, or -1 if disabled */
    int fine_n_segs,           /* e.g. 2 (1729..1731) */
    int fine_per_seg,          /* e.g. 6400 */
    double *out_y_edges,       /* (n_segs + 1) * 4 */
    double *out_M_edges,       /* (n_segs + 1) * 16 */
    double *out_xi_edges,      /* (n_segs + 1) * 4 */
    double *out_y_dense,       /* n_segs * dense_per_seg * 4 */
    double *out_M_dense,       /* n_segs * dense_per_seg * 16 */
    double *out_xi_dense,      /* n_segs * dense_per_seg * 4 */
    double *out_y_fine,        /* optional: fine_n_segs * fine_per_seg * 4 */
    double *out_M_fine,        /* optional: fine_n_segs * fine_per_seg * 16 */
    double *out_xi_fine,       /* optional: fine_n_segs * fine_per_seg * 4 */
    int32_t *out_completed_segs,
    int64_t *out_total_guards,
    int32_t *out_guard_reason,
    int64_t *out_total_steps
) {
    if (n_segs < 1 || steps_per_seg < 1) return -2;
    if (dense_per_seg > 0 && (steps_per_seg % dense_per_seg != 0)) return -3;
    if (fine_seg_start >= 0 && fine_per_seg > 0 && (steps_per_seg % fine_per_seg != 0)) return -4;

    const size_t nbytes = (size_t)CELLS * sizeof(Cell);
    Cell *grid = (Cell *)malloc(nbytes);
    if (!grid) return -1;

    double state[24];
    memcpy(state, yp_init, 4 * sizeof(double));
    memset(state + 4, 0, 16 * sizeof(double));
    state[4] = state[9] = state[14] = state[19] = 1.0;
    memcpy(state + 20, xi_init, 4 * sizeof(double));

    memcpy(out_y_edges, state, 4 * sizeof(double));
    memcpy(out_M_edges, state + 4, 16 * sizeof(double));
    memcpy(out_xi_edges, state + 20, 4 * sizeof(double));

    const double hs = ep_H.hi / (double)steps_per_seg;
    const int dense_stride = (dense_per_seg > 0) ? (steps_per_seg / dense_per_seg) : 0;
    const int fine_stride = (fine_seg_start >= 0 && fine_per_seg > 0) ? (steps_per_seg / fine_per_seg) : 0;

    int64_t gh = 0, nst = 0;
    int32_t completed = 0, global_reason = 0;
    char path[1024];

    for (int s = 0; s < n_segs; ++s) {
        int abs_seg = start_seg + s;
        snprintf(path, sizeof(path), "%s/%d.cells", cache_dir, abs_seg);
        FILE *fp = fopen(path, "rb");
        if (!fp) { free(grid); return -(100 + s); }
        size_t got = fread(grid, 1, nbytes, fp);
        fclose(fp);
        if (got != nbytes) { free(grid); return -(1000 + s); }

        int seg_reason = 0;
        double kerr[24];
        memset(kerr, 0, sizeof(kerr));
        size_t dense_base = (size_t)s * (size_t)dense_per_seg;
        size_t sub_idx = 0;

        int in_fine = (fine_seg_start >= 0 && abs_seg >= fine_seg_start && abs_seg < fine_seg_start + fine_n_segs);
        size_t fine_base = in_fine ? (size_t)(abs_seg - fine_seg_start) * (size_t)fine_per_seg : 0;
        size_t fine_idx = 0;

        for (int i = 0; i < steps_per_seg; ++i) {
            step_rk8_var_kahan_s19(grid, s, i, steps_per_seg, hs, model_id, sc, state, kerr, &gh, &seg_reason);
            nst++;
            if (seg_reason != 0) {
                global_reason |= seg_reason;
                break;
            }
            if (dense_stride > 0 && ((i + 1) % dense_stride == 0)) {
                size_t pos = dense_base + sub_idx;
                memcpy(out_y_dense + pos * 4, state, 4 * sizeof(double));
                memcpy(out_M_dense + pos * 16, state + 4, 16 * sizeof(double));
                memcpy(out_xi_dense + pos * 4, state + 20, 4 * sizeof(double));
                sub_idx++;
            }
            if (in_fine && fine_stride > 0 && ((i + 1) % fine_stride == 0)) {
                size_t fpos = fine_base + fine_idx;
                memcpy(out_y_fine + fpos * 4, state, 4 * sizeof(double));
                memcpy(out_M_fine + fpos * 16, state + 4, 16 * sizeof(double));
                memcpy(out_xi_fine + fpos * 4, state + 20, 4 * sizeof(double));
                fine_idx++;
            }
        }

        if (seg_reason != 0) break;

        memcpy(out_y_edges + (size_t)(s + 1) * 4, state, 4 * sizeof(double));
        memcpy(out_M_edges + (size_t)(s + 1) * 16, state + 4, 16 * sizeof(double));
        memcpy(out_xi_edges + (size_t)(s + 1) * 4, state + 20, 4 * sizeof(double));
        completed = s + 1;
    }

    free(grid);
    if (out_completed_segs) *out_completed_segs = completed;
    if (out_total_guards) *out_total_guards = gh;
    if (out_guard_reason) *out_guard_reason = global_reason;
    if (out_total_steps) *out_total_steps = nst;
    return 0;
}
