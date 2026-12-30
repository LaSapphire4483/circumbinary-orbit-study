/*
 * Round 05 Stage 21 Part B (Neon Independent) — 13-Stage Fehlberg 7/8-Type RK8+Kahan
 * Variational Engine with General Strength/Timing Schedules (r00..r32, early, late)
 * and Single-Pass Shared-Element Dual4 AD for Combined H_10 + H_11 Gradient & Hessian.
 *
 * Method:
 *   - 13-stage explicit 8th-order Fehlberg 7/8-type Runge-Kutta tableau.
 *   - Single-pass Dual4 forward-mode AD sharing orbital elements, Chebyshev tables,
 *     harmonic powers (l^9..l^11, z^7..z^9), and reverse-mode pullback across k=10 & k=11,
 *     returning exact combined gradient (.v) and exact combined Hessian (.d[0..3]).
 *   - Kahan compensated step updates, compensation cleared at start of every segment.
 *   - Ephemeris read via ep_double at every RK stage.
 *   - ALL 5 public safety guards enforced at EVERY RK stage:
 *       (1) finite state & background
 *       (2) prograde canonical angular momentum h > 0
 *       (3) 0 < a < 5 AU (inv_a > 0.2)
 *       (4) e <= 0.44 (u <= 0.1936 < S8_U_MAX)
 *       (5) r_bin / (2a) <= 0.21
 *
 * Schedule modes (s = seg_idx + (local_i + c_s) / n_steps, seg_idx = abs_seg - 1720):
 *   - sched_mode == 0 (strength): dw10 = -lam * g(s)
 *   - sched_mode == 1 (early):    dw10 = -(g(s) - g(s - 10))
 *   - sched_mode == 2 (late):     dw10 = -g(s - 10)
 * where g(x) = 0 (x <= 0.45), 1 (x >= 0.55), 0.5*(1 - cos(pi*(x-0.45)/0.10)) otherwise.
 *
 * Compile (strictly no fast-math, no implicit FMA contraction):
 *   gcc -std=c11 -O3 -march=native -fno-math-errno -ffp-contract=off -fno-fast-math \
 *       -Wall -Wextra -Werror -shared -fPIC rk8_s21.c -lm -o librk8_s21.so
 */

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "../../../stage-12/shared/ephem.h"
#include "../../../stage-8/neon/src/hansen_s8_L20.h"

#define G_ASTRO_D       (0x1.3bd3cc9be45dep+5)
#define M_STAR_D        (0.5)
#define M_OUT_D         (0x1.eb851eb851eb8p-6)
#define PI_D            (3.141592653589793238462643383279502884)

#define GUARD_NONFINITE  (1)
#define GUARD_PROGRADE   (2)
#define GUARD_SEMI_MAJOR (4)
#define GUARD_ECC        (8)
#define GUARD_BIN_RATIO  (16)

#define SCHED_STRENGTH (0)
#define SCHED_EARLY    (1)
#define SCHED_LATE     (2)

/* 13-stage explicit 8th-order Fehlberg 7/8-type Runge-Kutta tableau */
static const double RK8_C[13] = {
    0.0, 2.0/27.0, 1.0/9.0, 1.0/6.0, 5.0/12.0, 0.5, 5.0/6.0,
    1.0/6.0, 2.0/3.0, 1.0/3.0, 1.0, 0.0, 1.0
};
static const double RK8_A[13][12] = {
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
static const double RK8_B[13] = {
    0.0, 0.0, 0.0, 0.0, 0.0, 34.0/105.0, 9.0/35.0, 9.0/35.0,
    9.0/280.0, 9.0/280.0, 0.0, 41.0/840.0, 41.0/840.0
};

/* ============================================================================
 * 4-Tangent Forward-Mode Automatic Differentiation (Dual4)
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

/* Single-pass combined H_10 (weight dw10_eff) + H_11 (weight dw11_eff) gradient & Hessian */
static void eval_H10_H11_grad_hess_ad(
    double qx0, double qy0, double px0, double py0,
    double a_b, double lam_b,
    double dw10_eff, double dw11_eff,
    double grad[4], double hess[4][4]
) {
    if (dw10_eff == 0.0 && dw11_eff == 0.0) {
        grad[0] = grad[1] = grad[2] = grad[3] = 0.0;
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
        grad[0] = grad[1] = grad[2] = grad[3] = 0.0;
        memset(hess, 0, 16 * sizeof(double));
        return;
    }
    Dual4 a = d4_inv(inv_a);
    Dual4 h = d4_sub(d4_mul(qx, py), d4_mul(qy, px));
    Dual4 ex = d4_sub(d4_scale(d4_mul(py, h), inv_MU), d4_mul(qx, rho));
    Dual4 ey = d4_sub(d4_neg(d4_scale(d4_mul(px, h), inv_MU)), d4_mul(qy, rho));
    Dual4 u = d4_add(d4_mul(ex, ex), d4_mul(ey, ey));
    if (!(u.v < (double)S8_U_MAX) || !isfinite(u.v)) {
        grad[0] = grad[1] = grad[2] = grad[3] = 0.0;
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

    Dual4 ebr = d4_const(cos(-2.0 * lam_b)), ebi = d4_const(sin(-2.0 * lam_b));
    Dual4 neg_ey = d4_neg(ey);

    /* Shared harmonic powers: l^9, l^10, l^11 and z^7, z^8, z^9 */
    Dual4 l9_r, l9_i, l10_r, l10_i;
    Dual4 l11_r = d4_const(0.0), l11_i = d4_const(0.0);
    cpow_d4(lr, li, 9, &l9_r, &l9_i);
    cmul_d4(l9_r, l9_i, lr, li, &l10_r, &l10_i);
    if (dw11_eff != 0.0) {
        cmul_d4(l10_r, l10_i, lr, li, &l11_r, &l11_i);
    }

    Dual4 z7_r, z7_i, z8_r, z8_i;
    Dual4 z9_r = d4_const(0.0), z9_i = d4_const(0.0);
    cpow_d4(ex, neg_ey, 7, &z7_r, &z7_i);
    cmul_d4(z7_r, z7_i, ex, neg_ey, &z8_r, &z8_i);
    if (dw11_eff != 0.0) {
        cmul_d4(z8_r, z8_i, ex, neg_ey, &z9_r, &z9_i);
    }

    Dual4 amp10 = d4_const(0.0), dAmp10 = d4_const(0.0), slp10 = d4_const(0.0);
    Dual4 amp11 = d4_const(0.0), dAmp11 = d4_const(0.0), slp11 = d4_const(0.0);
    Dual4 alpha_pow = alpha2;
    Dual4 inv_1mu_2 = d4_mul(inv_1mu, inv_1mu);
    Dual4 inv_1mu_pow = d4_mul(inv_1mu_2, inv_1mu_2);
    const int ki10 = 10 - S8_K_MIN;
    const int ki11 = 11 - S8_K_MIN;

    for (int idx_l = 0; idx_l < S8_NL; ++idx_l) {
        int l_ord = S8_L_ORDERS[idx_l];
        if (l_ord > 20) break;
        Dual4 fac = d4_scale(alpha_pow, S8_C_L2[idx_l]);
        const double lp1 = (double)(l_ord + 1);
        if (dw10_eff != 0.0) {
            Dual4 P, dP;
            eval_P_lk_d4(idx_l, ki10, inv_1mu, inv_1mu_pow, T, dTdu, &P, &dP);
            Dual4 tl = d4_mul(fac, P);
            amp10 = d4_add(amp10, tl);
            dAmp10 = d4_add(dAmp10, d4_mul(fac, dP));
            slp10 = d4_add(slp10, d4_scale(tl, lp1));
        }
        if (dw11_eff != 0.0) {
            Dual4 P, dP;
            eval_P_lk_d4(idx_l, ki11, inv_1mu, inv_1mu_pow, T, dTdu, &P, &dP);
            Dual4 tl = d4_mul(fac, P);
            amp11 = d4_add(amp11, tl);
            dAmp11 = d4_add(dAmp11, d4_mul(fac, dP));
            slp11 = d4_add(slp11, d4_scale(tl, lp1));
        }
        alpha_pow = d4_mul(alpha_pow, alpha2);
        inv_1mu_pow = d4_mul(inv_1mu_pow, inv_1mu_2);
    }

    Dual4 g_inva = d4_const(0.0), g_u = d4_const(0.0);
    Dual4 g_lr = d4_const(0.0), g_li = d4_const(0.0);
    Dual4 g_ex = d4_const(0.0), g_ey = d4_const(0.0);

    if (dw10_eff != 0.0) {
        Dual4 Rr, Ri, Qr, Qi, Wr, Wi;
        cmul_d4(l10_r, l10_i, ebr, ebi, &Rr, &Ri);
        cmul_d4(ebr, ebi, z8_r, z8_i, &Qr, &Qi);
        cmul_d4(Rr, Ri, z8_r, z8_i, &Wr, &Wi);
        const double pref = -dw10_eff * MU;
        g_inva = d4_add(g_inva, d4_scale(d4_mul(slp10, Wr), pref));
        g_u = d4_add(g_u, d4_scale(d4_mul(d4_mul(inv_a, dAmp10), Wr), pref));
        Dual4 g_Wr = d4_scale(d4_mul(inv_a, amp10), pref);

        Dual4 dWl_r, dWl_i, dWz_r, dWz_i;
        cmul_d4(l9_r, l9_i, Qr, Qi, &dWl_r, &dWl_i);
        g_lr = d4_add(g_lr, d4_scale(d4_mul(g_Wr, dWl_r), 10.0));
        g_li = d4_add(g_li, d4_scale(d4_mul(g_Wr, dWl_i), -10.0));

        cmul_d4(Rr, Ri, z7_r, z7_i, &dWz_r, &dWz_i);
        g_ex = d4_add(g_ex, d4_scale(d4_mul(g_Wr, dWz_r), 8.0));
        g_ey = d4_add(g_ey, d4_scale(d4_mul(g_Wr, dWz_i), 8.0));
    }

    if (dw11_eff != 0.0) {
        Dual4 Rr, Ri, Qr, Qi, Wr, Wi;
        cmul_d4(l11_r, l11_i, ebr, ebi, &Rr, &Ri);
        cmul_d4(ebr, ebi, z9_r, z9_i, &Qr, &Qi);
        cmul_d4(Rr, Ri, z9_r, z9_i, &Wr, &Wi);
        const double pref = -dw11_eff * MU;
        g_inva = d4_add(g_inva, d4_scale(d4_mul(slp11, Wr), pref));
        g_u = d4_add(g_u, d4_scale(d4_mul(d4_mul(inv_a, dAmp11), Wr), pref));
        Dual4 g_Wr = d4_scale(d4_mul(inv_a, amp11), pref);

        Dual4 dWl_r, dWl_i, dWz_r, dWz_i;
        cmul_d4(l10_r, l10_i, Qr, Qi, &dWl_r, &dWl_i);
        g_lr = d4_add(g_lr, d4_scale(d4_mul(g_Wr, dWl_r), 11.0));
        g_li = d4_add(g_li, d4_scale(d4_mul(g_Wr, dWl_i), -11.0));

        cmul_d4(Rr, Ri, z8_r, z8_i, &dWz_r, &dWz_i);
        g_ex = d4_add(g_ex, d4_scale(d4_mul(g_Wr, dWz_r), 9.0));
        g_ey = d4_add(g_ey, d4_scale(d4_mul(g_Wr, dWz_i), 9.0));
    }

    /* Single shared reverse-mode pullback (linear in adjoint seeds) */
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

    grad[0] = g_qx.v;
    grad[1] = g_qy.v;
    grad[2] = g_px.v;
    grad[3] = g_py.v;
    for (int b = 0; b < 4; ++b) {
        hess[0][b] = g_qx.d[b];
        hess[1][b] = g_qy.d[b];
        hess[2][b] = g_px.d[b];
        hess[3][b] = g_py.d[b];
    }
}

/* ============================================================================
 * All 5 Public Safety Guards (Enforced at Every RK Stage)
 * ============================================================================ */
static inline int check_all5_guards_s21(const double bg[12], const double yp[4]) {
    int reason = 0;
    for (int i = 0; i < 12; ++i) {
        if (!isfinite(bg[i])) return GUARD_NONFINITE;
    }
    for (int i = 0; i < 4; ++i) {
        if (!isfinite(yp[i])) return GUARD_NONFINITE;
    }
    const double x1 = bg[0], y1 = bg[1], vx1 = bg[2], vy1 = bg[3];
    const double x2 = bg[4], y2 = bg[5], vx2 = bg[6], vy2 = bg[7];
    double bcx = 0.5 * (x1 + x2), bcy = 0.5 * (y1 + y2);
    double bcvx = 0.5 * (vx1 + vx2), bcvy = 0.5 * (vy1 + vy2);
    double dx12 = x2 - x1, dy12 = y2 - y1;
    double r12 = sqrt(dx12 * dx12 + dy12 * dy12);
    double qx = yp[0] - bcx, qy = yp[1] - bcy;
    double px = yp[2] - bcvx, py = yp[3] - bcvy;
    double r2 = qx * qx + qy * qy;
    if (!(r2 > 0.0)) return GUARD_NONFINITE;
    double r = sqrt(r2);
    double v2 = px * px + py * py;
    double inv_a = 2.0 / r - v2 / (double)G_ASTRO_D;
    double h = qx * py - qy * px;
    if (!(h > 0.0)) reason |= GUARD_PROGRADE;
    if (!(inv_a > 0.2)) reason |= GUARD_SEMI_MAJOR;
    double ex = (py * h) / (double)G_ASTRO_D - qx / r;
    double ey = -(px * h) / (double)G_ASTRO_D - qy / r;
    double u = ex * ex + ey * ey;
    if (!(u <= 0.44 * 0.44)) reason |= GUARD_ECC;
    if (!(0.5 * r12 * inv_a <= 0.21)) reason |= GUARD_BIN_RATIO;
    return reason;
}

/* ============================================================================
 * Switching Schedules & RHS + Normalized Jacobian
 * ============================================================================ */
static inline double ramp_g_s21(double x) {
    if (x <= 0.45) return 0.0;
    if (x >= 0.55) return 1.0;
    return 0.5 * (1.0 - cos(PI_D * (x - 0.45) / 0.10));
}

static inline double eval_dw10_stage_s21(
    int sched_mode, double lam, int seg_idx, int local_i, double c_s, int n_steps
) {
    double u = ((double)local_i + c_s) / (double)n_steps;
    if (sched_mode == SCHED_STRENGTH) {
        if (lam == 0.0) return 0.0;
        if (seg_idx > 0) return -lam;
        double g = ramp_g_s21(u);
        return (g == 0.0) ? 0.0 : (-lam * g);
    } else if (sched_mode == SCHED_EARLY) {
        if (seg_idx == 0) {
            double g = ramp_g_s21(u);
            return (g == 0.0) ? 0.0 : (-g);
        } else if (seg_idx < 10) {
            return -1.0;
        } else if (seg_idx == 10) {
            double g = 1.0 - ramp_g_s21(u);
            return (g == 0.0) ? 0.0 : (-g);
        } else {
            return 0.0;
        }
    } else { /* SCHED_LATE */
        if (seg_idx < 10) {
            return 0.0;
        } else if (seg_idx == 10) {
            double g = ramp_g_s21(u);
            return (g == 0.0) ? 0.0 : (-g);
        } else {
            return -1.0;
        }
    }
}

static inline void rhs_and_jac_s21_d(
    const double bg[12], const double yp[4],
    double dw10_eff, double dw11_eff, const double sc[4],
    int64_t *guard_hits, int *guard_reason,
    double dydt[4], double J_norm[4][4]
) {
    int gr = check_all5_guards_s21(bg, yp);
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
        double g_res[4], H_res[4][4];
        eval_H10_H11_grad_hess_ad(qx, qy, px, py, r12, lam_b, dw10_eff, dw11_eff, g_res, H_res);
        dydt[0] = vxp + g_res[2];
        dydt[1] = vyp + g_res[3];
        dydt[2] = axp - g_res[0];
        dydt[3] = ayp - g_res[1];
        for (int b = 0; b < 4; ++b) {
            Jp[0][b] += H_res[2][b];
            Jp[1][b] += H_res[3][b];
            Jp[2][b] -= H_res[0][b];
            Jp[3][b] -= H_res[1][b];
        }
    } else {
        dydt[0] = vxp; dydt[1] = vyp; dydt[2] = axp; dydt[3] = ayp;
    }

    for (int a = 0; a < 4; ++a) {
        double inv_sa = 1.0 / sc[a];
        for (int b = 0; b < 4; ++b) {
            J_norm[a][b] = Jp[a][b] * (sc[b] * inv_sa);
        }
    }
}

/* ============================================================================
 * Exported Pre-Flight Probes
 * ============================================================================ */
void probe_ep_double_s21(const Cell *grid, int i, double c, int n, double out[12]) {
    ep_double(grid, i, (long double)c, n, out);
}

size_t get_cells_nbytes_s21(void) {
    return (size_t)CELLS * sizeof(Cell);
}

double probe_schedule_dw10_s21(int sched_mode, double lam, int seg_idx, int local_i, double c_s, int n_steps) {
    return eval_dw10_stage_s21(sched_mode, lam, seg_idx, local_i, c_s, n_steps);
}

void probe_rhs_jac_s21(
    const double bg[12], const double yp[4],
    double dw10_eff, double dw11_eff, const double sc[4],
    double out_dydt[4], double out_J_norm[16]
) {
    int64_t gh = 0;
    int gr = 0;
    double Jn[4][4];
    rhs_and_jac_s21_d(bg, yp, dw10_eff, dw11_eff, sc, &gh, &gr, out_dydt, Jn);
    for (int a = 0; a < 4; ++a)
        for (int b = 0; b < 4; ++b)
            out_J_norm[a * 4 + b] = Jn[a][b];
}

int run_kepler_var_rk8_s21(
    const double q0[4],
    const double sc[4],
    int n_segs,
    int steps_per_seg,
    double *out_y_edges,
    double *out_M_edges
) {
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
                            if (RK8_A[s][l] != 0.0) sum += RK8_A[s][l] * k[l][j];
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
                Jp[2][1] =  MU * (3.0 * x * y * inv_r5);
                Jp[3][0] =  Jp[2][1];
                Jp[3][1] = -MU * (inv_r3 - 3.0 * y * y * inv_r5);
                double Jn[4][4];
                for (int a = 0; a < 4; ++a)
                    for (int b = 0; b < 4; ++b)
                        Jn[a][b] = Jp[a][b] * (sc[b] / sc[a]);
                for (int r = 0; r < 4; ++r) {
                    for (int col = 0; col < 4; ++col) {
                        k[s][4 + r * 4 + col] =
                            Jn[r][0] * yt[4 + col] + Jn[r][1] * yt[8 + col]
                          + Jn[r][2] * yt[12 + col] + Jn[r][3] * yt[16 + col];
                    }
                }
            }
            for (int j = 0; j < 20; ++j) {
                double inc = hs * (
                    RK8_B[5] * k[5][j] + RK8_B[6] * k[6][j] + RK8_B[7] * k[7][j]
                  + RK8_B[8] * k[8][j] + RK8_B[9] * k[9][j] + RK8_B[11] * k[11][j] + RK8_B[12] * k[12][j]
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
 * 24-ODE Variational Propagator (y(4), M(16), xi(4))
 * ============================================================================ */
static void step_rk8_var_kahan_s21(
    const Cell *grid, int seg_idx, int local_i, int n_steps, double hs,
    int sched_mode, double lam, const double sc[4],
    double state[24], double kerr[24], int64_t *guard_hits, int *guard_reason
) {
    double k[13][24], yt[24], bg[12], Jn[4][4];

    for (int s = 0; s < 13; ++s) {
        if (s == 0) {
            memcpy(yt, state, sizeof(yt));
        } else {
            for (int j = 0; j < 24; ++j) {
                double sum = 0.0;
                for (int l = 0; l < s; ++l) {
                    if (RK8_A[s][l] != 0.0) sum += RK8_A[s][l] * k[l][j];
                }
                yt[j] = state[j] + hs * sum;
            }
        }
        ep_double(grid, local_i, (long double)RK8_C[s], n_steps, bg);
        double dw10_s = eval_dw10_stage_s21(sched_mode, lam, seg_idx, local_i, RK8_C[s], n_steps);
        rhs_and_jac_s21_d(bg, yt, dw10_s, -1.0, sc, guard_hits, guard_reason, k[s], Jn);
        if (*guard_reason != 0) return;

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
            RK8_B[5] * k[5][j] + RK8_B[6] * k[6][j] + RK8_B[7] * k[7][j]
          + RK8_B[8] * k[8][j] + RK8_B[9] * k[9][j] + RK8_B[11] * k[11][j] + RK8_B[12] * k[12][j]
        );
        double d = inc - kerr[j];
        double snew = state[j] + d;
        kerr[j] = (snew - state[j]) - d;
        state[j] = snew;
    }
}

int run_var_rk8_s21(
    const char *cache_dir,
    const double yp_init[4],
    const double xi_init[4],
    const double sc[4],
    int start_seg,
    int n_segs,
    int steps_per_seg,
    int sched_mode,
    double lam,
    int dense_per_seg,         /* 256 */
    double *out_y_edges,       /* (n_segs + 1) * 4 */
    double *out_M_edges,       /* (n_segs + 1) * 16 */
    double *out_xi_edges,      /* (n_segs + 1) * 4 */
    double *out_y_dense,       /* n_segs * dense_per_seg * 4 */
    double *out_M_dense,       /* n_segs * dense_per_seg * 16 */
    double *out_xi_dense,      /* n_segs * dense_per_seg * 4 */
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

        for (int i = 0; i < steps_per_seg; ++i) {
            step_rk8_var_kahan_s21(
                grid, s, i, steps_per_seg, hs, sched_mode, lam, sc,
                state, kerr, &gh, &seg_reason
            );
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
