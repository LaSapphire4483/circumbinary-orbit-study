/*
 * Round 05 Stage 12 Part B (Neon Independent) — Planet-Only Propagator on Shared High-Precision Ephemeris
 *
 * Strictly follows round-05/stage-12/shared/README.md:
 *   - NEVER integrates the three massive bodies; reads pre-verified 1300.cells .. 1499.cells directly.
 *   - NEVER applies binary contraction (already embedded in the shared ephemeris).
 *   - Default background evaluation uses official ep_double(grid, i, c, N, bg) at every internal stage.
 *   - Strictly segregated control option (bg_mode == 1) uses official ep_extended(grid, i, c, N, bg_ld).
 *   - Four independent planet-only solvers:
 *       solver_id = 0 : rk8_d   (IEEE-754 binary64, 13-stage Cooper-Verner RK8, ordinary or per-seg Kahan)
 *       solver_id = 1 : gl6_d   (IEEE-754 binary64, 3-stage 6th-order Symplectic Implicit Gauss-Legendre IRK6,
 *                                iterated to convergence per Hairer et al. 2008, ordinary or per-seg Kahan)
 *       solver_id = 2 : rk8_ld  (80-bit x87 long double, 64-bit mantissa, 13-stage RK8)
 *       solver_id = 3 : rk8_q128 (IEEE-754 binary128 __float128, 113-bit mantissa, 13-stage RK8 via libquadmath)
 *
 * Compile (strictly no fast-math, no implicit FMA contraction):
 *   gcc -std=c11 -O3 -march=native -fno-math-errno -ffp-contract=off -fno-fast-math \
 *       -Wall -Wextra -shared -fPIC planet_ephem_s12b.c -lquadmath -lm -o libplanet_ephem_s12b.so
 */

#include <math.h>
#include <quadmath.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "../../shared/ephem.h"
#include "../../../stage-8/neon/src/hansen_s8_L20.h"

#define G_ASTRO_D   (0x1.3bd3cc9be45dep+5) /* exact ep_mu.hi == 4*pi^2 in binary64 */
#define M_STAR_D    (0.5)
#define M_OUT_D     (0x1.eb851eb851eb8p-6) /* exact ep_m.hi == 0.03 in binary64 */
#define PI_D        (3.1415926535897932384626433832795)
#define PI_L        (3.141592653589793238462643383279502884L)
#define PI_Q        (3.14159265358979323846264338327950288419716939937510Q)

/* Exact probe wrapper to verify our compiled binary matches all 336 rows of probes.csv bit-for-bit */
void probe_ep_double(const Cell *grid, int i, double c, int n, double out[12]) {
    ep_double(grid, i, (long double)c, n, out);
}

void probe_ep_extended(const Cell *grid, int i, double c, int n, long double out[12]) {
    ep_extended(grid, i, (long double)c, n, out);
}

size_t get_cells_nbytes(void) {
    return (size_t)CELLS * sizeof(Cell);
}

/* ============================================================================
 * Template-like macros for Hansen L20 10:2 canonical gradient in double / long double / __float128
 * ============================================================================ */

#define DEFINE_H10_GRAD(SUFFIX, REAL, SQRT_F, COS_F, SIN_F, ATAN2_F, ISFIN_F, PI_C) \
static inline void cmul_##SUFFIX(REAL ar, REAL ai, REAL br, REAL bi, REAL *rr, REAL *ri) { \
    *rr = ar * br - ai * bi; \
    *ri = ar * bi + ai * br; \
} \
static inline void cpow_##SUFFIX(REAL br, REAL bi, int p, REAL *rr, REAL *ri) { \
    REAL tr = (REAL)1, ti = (REAL)0; \
    int e = p; \
    while (e > 0) { \
        if (e & 1) { \
            REAL nr = tr * br - ti * bi; \
            ti = tr * bi + ti * br; \
            tr = nr; \
        } \
        REAL nr = br * br - bi * bi; \
        bi = (REAL)2 * br * bi; \
        br = nr; \
        e >>= 1; \
    } \
    *rr = tr; *ri = ti; \
} \
static inline void precompute_cheb_##SUFFIX(REAL u, REAL T[S8_CHEB_DEG + 1], REAL dTdu[S8_CHEB_DEG + 1]) { \
    const REAL scale = (REAL)2 / (REAL)S8_U_MAX; \
    const REAL x = scale * u - (REAL)1; \
    const REAL two_x = (REAL)2 * x; \
    T[0] = (REAL)1; T[1] = x; \
    REAL dTx[S8_CHEB_DEG + 1]; \
    dTx[0] = (REAL)0; dTx[1] = (REAL)1; \
    for (int d = 2; d <= S8_CHEB_DEG; ++d) { \
        T[d] = two_x * T[d - 1] - T[d - 2]; \
        dTx[d] = (REAL)2 * T[d - 1] + two_x * dTx[d - 1] - dTx[d - 2]; \
    } \
    for (int d = 0; d <= S8_CHEB_DEG; ++d) dTdu[d] = scale * dTx[d]; \
} \
static inline void eval_P_lk_##SUFFIX( \
    int li, int ki, REAL inv_1mu, REAL inv_1mu_pow_lp2, \
    const REAL T[S8_CHEB_DEG + 1], const REAL dTdu[S8_CHEB_DEG + 1], \
    REAL *out_P, REAL *out_dPdu \
) { \
    const double *c = S8_HANSEN_Q_CHEB[li][ki]; \
    REAL q = (REAL)0, dq = (REAL)0; \
    for (int d = 0; d <= S8_CHEB_DEG; ++d) { \
        q += (REAL)c[d] * T[d]; \
        dq += (REAL)c[d] * dTdu[d]; \
    } \
    const REAL lp2 = (REAL)(S8_L_ORDERS[li] + 2); \
    *out_P = q * inv_1mu_pow_lp2; \
    *out_dPdu = (dq + lp2 * q * inv_1mu) * inv_1mu_pow_lp2; \
} \
static REAL eval_H10_grad_##SUFFIX( \
    REAL qx, REAL qy, REAL px, REAL py, REAL a_b, REAL lam_b, \
    REAL dw10_eff, int64_t *guard_hits, REAL grad[4] \
) { \
    if (dw10_eff == (REAL)0) { \
        grad[0] = grad[1] = grad[2] = grad[3] = (REAL)0; \
        return (REAL)0; \
    } \
    const REAL MU = (REAL)G_ASTRO_D; \
    REAL r2 = qx * qx + qy * qy; \
    REAL r = SQRT_F(r2); \
    REAL rho = (REAL)1 / r; \
    REAL v2 = px * px + py * py; \
    REAL inv_a = (REAL)2 * rho - v2 / MU; \
    if (!(inv_a > (REAL)0.2) || !ISFIN_F(inv_a)) { \
        if (guard_hits) (*guard_hits)++; \
        grad[0] = grad[1] = grad[2] = grad[3] = (REAL)0; \
        return (REAL)0; \
    } \
    REAL a = (REAL)1 / inv_a; \
    REAL h = qx * py - qy * px; \
    REAL ex = (py * h) / MU - qx * rho; \
    REAL ey = -(px * h) / MU - qy * rho; \
    REAL u = ex * ex + ey * ey; \
    if (!(u < (REAL)S8_U_MAX) || !ISFIN_F(u)) { \
        if (guard_hits) (*guard_hits)++; \
        grad[0] = grad[1] = grad[2] = grad[3] = (REAL)0; \
        return (REAL)0; \
    } \
    REAL eta = SQRT_F((REAL)1 - u); \
    REAL beta = (REAL)1 / ((REAL)1 + eta); \
    REAL D = qx * px + qy * py; \
    REAL s_a = SQRT_F(MU * a); \
    REAL Se = D / s_a; \
    REAL bS = beta * Se; \
    REAL cF = qx * inv_a + ex - bS * ey; \
    REAL sF = qy * inv_a + ey + bS * ex; \
    REAL cS = COS_F(Se), sS = SIN_F(Se); \
    REAL lr = cF * cS + sF * sS; \
    REAL li = sF * cS - cF * sS; \
    REAL alpha = (REAL)0.5 * a_b * inv_a; \
    REAL alpha2 = alpha * alpha; \
    REAL inv_1mu = (REAL)1 / ((REAL)1 - u); \
    REAL T[S8_CHEB_DEG + 1], dTdu[S8_CHEB_DEG + 1]; \
    precompute_cheb_##SUFFIX(u, T, dTdu); \
    const int k = 10, ki = 10 - S8_K_MIN, m = 8; \
    REAL amp = (REAL)0, dAmp_du = (REAL)0, sum_lp1_t = (REAL)0; \
    REAL alpha_pow = alpha2; \
    REAL inv_1mu_2 = inv_1mu * inv_1mu; \
    REAL inv_1mu_pow = inv_1mu_2 * inv_1mu_2; \
    for (int idx_l = 0; idx_l < S8_NL; ++idx_l) { \
        int l_ord = S8_L_ORDERS[idx_l]; \
        if (l_ord > 20) break; \
        REAL P, dP; \
        eval_P_lk_##SUFFIX(idx_l, ki, inv_1mu, inv_1mu_pow, T, dTdu, &P, &dP); \
        REAL fac = (REAL)S8_C_L2[idx_l] * alpha_pow; \
        REAL tl = fac * P; \
        amp += tl; dAmp_du += fac * dP; sum_lp1_t += (REAL)(l_ord + 1) * tl; \
        alpha_pow *= alpha2; inv_1mu_pow *= inv_1mu_2; \
    } \
    REAL ebr = COS_F((REAL)(-2) * lam_b), ebi = SIN_F((REAL)(-2) * lam_b); \
    REAL lkm1_r, lkm1_i, lk_r, lk_i; \
    cpow_##SUFFIX(lr, li, k - 1, &lkm1_r, &lkm1_i); \
    cmul_##SUFFIX(lkm1_r, lkm1_i, lr, li, &lk_r, &lk_i); \
    REAL zm1_r, zm1_i, z_r, z_i; \
    cpow_##SUFFIX(ex, -ey, m - 1, &zm1_r, &zm1_i); \
    cmul_##SUFFIX(zm1_r, zm1_i, ex, -ey, &z_r, &z_i); \
    REAL Rr, Ri, Qr, Qi, Wr, Wi; \
    cmul_##SUFFIX(lk_r, lk_i, ebr, ebi, &Rr, &Ri); \
    cmul_##SUFFIX(ebr, ebi, z_r, z_i, &Qr, &Qi); \
    cmul_##SUFFIX(Rr, Ri, z_r, z_i, &Wr, &Wi); \
    const REAL pref = -dw10_eff * MU; \
    const REAL H_val = pref * inv_a * amp * Wr; \
    REAL g_inva = pref * sum_lp1_t * Wr; \
    REAL g_u = pref * inv_a * dAmp_du * Wr; \
    const REAL g_Wr = pref * inv_a * amp; \
    REAL dWl_r, dWl_i, dWz_r, dWz_i; \
    cmul_##SUFFIX(lkm1_r, lkm1_i, Qr, Qi, &dWl_r, &dWl_i); \
    REAL g_lr = g_Wr * (REAL)k * dWl_r; \
    REAL g_li = -g_Wr * (REAL)k * dWl_i; \
    cmul_##SUFFIX(Rr, Ri, zm1_r, zm1_i, &dWz_r, &dWz_i); \
    REAL g_ex = g_Wr * (REAL)m * dWz_r; \
    REAL g_ey = g_Wr * (REAL)m * dWz_i; \
    REAL g_cF = g_lr * cS - g_li * sS; \
    REAL g_sF = g_lr * sS + g_li * cS; \
    REAL g_Se = g_lr * li - g_li * lr; \
    REAL g_qx = g_cF * inv_a, g_qy = g_sF * inv_a; \
    g_inva += g_cF * qx + g_sF * qy; \
    g_ex += g_cF + g_sF * bS; \
    g_ey += g_sF - g_cF * bS; \
    REAL g_bS = -g_cF * ey + g_sF * ex; \
    REAL g_beta = g_bS * Se; \
    g_Se += g_bS * beta; \
    REAL g_D = g_Se / s_a; \
    g_inva += g_Se * ((REAL)0.5 * Se * a); \
    g_qx += g_D * px; g_qy += g_D * py; \
    REAL g_px = g_D * qx, g_py = g_D * qy; \
    g_u += g_beta * ((REAL)0.5 * beta * beta / eta); \
    g_ex += (REAL)2 * g_u * ex; g_ey += (REAL)2 * g_u * ey; \
    REAL g_h = (g_ex * py - g_ey * px) / MU; \
    g_py += g_ex * (h / MU); g_px -= g_ey * (h / MU); \
    g_qx -= g_ex * rho; g_qy -= g_ey * rho; \
    REAL g_rho = -(g_ex * qx + g_ey * qy); \
    g_qx += g_h * py; g_qy += -g_h * px; g_px += -g_h * qy; g_py += g_h * qx; \
    g_rho += (REAL)2 * g_inva; \
    REAL g_v2 = -g_inva / MU; \
    g_px += (REAL)2 * g_v2 * px; g_py += (REAL)2 * g_v2 * py; \
    REAL inv_r3 = rho * rho * rho; \
    g_qx += -g_rho * qx * inv_r3; g_qy += -g_rho * qy * inv_r3; \
    grad[0] = g_qx; grad[1] = g_qy; grad[2] = g_px; grad[3] = g_py; \
    return H_val; \
} \
static inline REAL eval_ramp_##SUFFIX(int64_t gstep, REAL c_stage, int left, int span, REAL dw10) { \
    if (dw10 == (REAL)0 || left < 0) return (REAL)0; \
    if (span <= 0) return (gstep >= (int64_t)left) ? dw10 : (REAL)0; \
    if (gstep < (int64_t)left) return (REAL)0; \
    if (gstep >= (int64_t)(left + span)) return dw10; \
    REAL u = ((REAL)(gstep - (int64_t)left) + c_stage) / (REAL)span; \
    return dw10 * ((REAL)0.5 * ((REAL)1 - COS_F(PI_C * u))); \
} \
static inline void rhs_planet_##SUFFIX( \
    const REAL bg[12], const REAL yp[4], REAL dw10_eff, int64_t *guard_hits, REAL dydt[4] \
) { \
    const REAL x1 = bg[0], y1 = bg[1], vx1 = bg[2], vy1 = bg[3]; \
    const REAL x2 = bg[4], y2 = bg[5], vx2 = bg[6], vy2 = bg[7]; \
    const REAL xo = bg[8], yo = bg[9]; \
    const REAL xp = yp[0], yp_ = yp[1], vxp = yp[2], vyp = yp[3]; \
    const REAL gm_star = (REAL)G_ASTRO_D * (REAL)M_STAR_D; \
    const REAL gm_out  = (REAL)G_ASTRO_D * (REAL)M_OUT_D; \
    REAL dx1p = xp - x1, dy1p = yp_ - y1; \
    REAL r1p_2 = dx1p * dx1p + dy1p * dy1p; \
    REAL inv_r1p_3 = (REAL)1 / (r1p_2 * SQRT_F(r1p_2)); \
    REAL dx2p = xp - x2, dy2p = yp_ - y2; \
    REAL r2p_2 = dx2p * dx2p + dy2p * dy2p; \
    REAL inv_r2p_3 = (REAL)1 / (r2p_2 * SQRT_F(r2p_2)); \
    REAL dxop = xp - xo, dyop = yp_ - yo; \
    REAL rop_2 = dxop * dxop + dyop * dyop; \
    REAL inv_rop_3 = (REAL)1 / (rop_2 * SQRT_F(rop_2)); \
    REAL axp = -gm_star * dx1p * inv_r1p_3 - gm_star * dx2p * inv_r2p_3 - gm_out * dxop * inv_rop_3; \
    REAL ayp = -gm_star * dy1p * inv_r1p_3 - gm_star * dy2p * inv_r2p_3 - gm_out * dyop * inv_rop_3; \
    if (dw10_eff != (REAL)0) { \
        REAL bcx = (REAL)0.5 * (x1 + x2), bcy = (REAL)0.5 * (y1 + y2); \
        REAL bcvx = (REAL)0.5 * (vx1 + vx2), bcvy = (REAL)0.5 * (vy1 + vy2); \
        REAL dx12 = x2 - x1, dy12 = y2 - y1; \
        REAL r12 = SQRT_F(dx12 * dx12 + dy12 * dy12); \
        REAL lam_b = ATAN2_F(dy12, dx12); \
        REAL grad[4]; \
        eval_H10_grad_##SUFFIX(xp - bcx, yp_ - bcy, vxp - bcvx, vyp - bcvy, r12, lam_b, dw10_eff, guard_hits, grad); \
        dydt[0] = vxp + grad[2]; \
        dydt[1] = vyp + grad[3]; \
        dydt[2] = axp - grad[0]; \
        dydt[3] = ayp - grad[1]; \
    } else { \
        dydt[0] = vxp; dydt[1] = vyp; dydt[2] = axp; dydt[3] = ayp; \
    } \
}

static inline int isfin_q(__float128 x) { return finiteq(x) != 0; }

DEFINE_H10_GRAD(d, double, sqrt, cos, sin, atan2, isfinite, PI_D)
DEFINE_H10_GRAD(l, long double, sqrtl, cosl, sinl, atan2l, isfinite, PI_L)
DEFINE_H10_GRAD(q, __float128, sqrtq, cosq, sinq, atan2q, isfin_q, PI_Q)

void eval_point_s12b_d(
    double qx, double qy, double px, double py,
    double a_b, double lam_b, double dw10_eff,
    double *out_H_mod, double out_grad[4]
) {
    *out_H_mod = eval_H10_grad_d(qx, qy, px, py, a_b, lam_b, dw10_eff, NULL, out_grad);
}

/* ============================================================================
 * Solver 0: RK8 in double (ordinary or per-segment Kahan) on ep_double
 * ============================================================================ */
static void step_rk8_d(
    const Cell *grid, int local_i, int64_t gstep, int n_steps, double hs,
    int left, int span, double dw10, int use_kahan,
    double yp[4], double kerr[4], int64_t *guard_hits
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
    ep_double(grid, local_i, (long double)c[0], n_steps, bg);
    rhs_planet_d(bg, yp, eval_ramp_d(gstep, c[0], left, span, dw10), guard_hits, k[0]);
    for (int s = 1; s < 13; ++s) {
        for (int j = 0; j < 4; ++j) {
            double sum = 0.0;
            for (int l = 0; l < s; ++l) {
                if (a[s][l] != 0.0) sum += a[s][l] * k[l][j];
            }
            yt[j] = yp[j] + hs * sum;
        }
        ep_double(grid, local_i, (long double)c[s], n_steps, bg);
        rhs_planet_d(bg, yt, eval_ramp_d(gstep, c[s], left, span, dw10), guard_hits, k[s]);
    }
    for (int j = 0; j < 4; ++j) {
        double inc = hs * (
            b8[5] * k[5][j] + b8[6] * k[6][j] + b8[7] * k[7][j]
          + b8[8] * k[8][j] + b8[9] * k[9][j] + b8[11] * k[11][j] + b8[12] * k[12][j]
        );
        if (use_kahan) {
            double d = inc - kerr[j];
            double snew = yp[j] + d;
            kerr[j] = (snew - yp[j]) - d;
            yp[j] = snew;
        } else {
            yp[j] = yp[j] + inc;
        }
    }
}

/* ============================================================================
 * Solver 1: 3-stage 6th-order Symplectic Implicit Gauss-Legendre IRK6 (double)
 *           Iterated to convergence per Hairer, McLachlan & Razakarivony (2008)
 * ============================================================================ */
static void step_gl6_d(
    const Cell *grid, int local_i, int64_t gstep, int n_steps, double hs,
    int left, int span, double dw10, int use_kahan,
    double yp[4], double kerr[4], int64_t *guard_hits, int64_t *total_iters
) {
    static int inited = 0;
    static double c[3], b[3], a[3][3];
    if (!inited) {
        double sq15 = sqrt(15.0);
        c[0] = 0.5 - sq15 / 10.0;
        c[1] = 0.5;
        c[2] = 0.5 + sq15 / 10.0;
        b[0] = 5.0 / 18.0;
        b[1] = 4.0 / 9.0;
        b[2] = 5.0 / 18.0;
        a[0][0] = 5.0 / 36.0;
        a[0][1] = 2.0 / 9.0 - sq15 / 15.0;
        a[0][2] = 5.0 / 36.0 - sq15 / 30.0;
        a[1][0] = 5.0 / 36.0 + sq15 / 24.0;
        a[1][1] = 2.0 / 9.0;
        a[1][2] = 5.0 / 36.0 - sq15 / 24.0;
        a[2][0] = 5.0 / 36.0 + sq15 / 30.0;
        a[2][1] = 2.0 / 9.0 + sq15 / 15.0;
        a[2][2] = 5.0 / 36.0;
        inited = 1;
    }

    double bg[3][12], dw[3];
    for (int s = 0; s < 3; ++s) {
        ep_double(grid, local_i, (long double)c[s], n_steps, bg[s]);
        dw[s] = eval_ramp_d(gstep, c[s], left, span, dw10);
    }

    /* Initial guess: Z_s = hs * f(y_n, c_s) using midpoint-like start */
    double K[3][4], Z[3][4], Znew[3][4];
    double f0[4];
    rhs_planet_d(bg[1], yp, dw[1], guard_hits, f0);
    for (int s = 0; s < 3; ++s) {
        for (int j = 0; j < 4; ++j) Z[s][j] = hs * c[s] * f0[j];
    }

    double prev_delta = 1e300;
    for (int iter = 0; iter < 16; ++iter) {
        if (total_iters) (*total_iters)++;
        for (int s = 0; s < 3; ++s) {
            double ys[4] = {yp[0] + Z[s][0], yp[1] + Z[s][1], yp[2] + Z[s][2], yp[3] + Z[s][3]};
            rhs_planet_d(bg[s], ys, dw[s], guard_hits, K[s]);
        }
        double delta = 0.0;
        for (int s = 0; s < 3; ++s) {
            for (int j = 0; j < 4; ++j) {
                double zn = hs * (a[s][0] * K[0][j] + a[s][1] * K[1][j] + a[s][2] * K[2][j]);
                double diff = fabs(zn - Z[s][j]);
                if (diff > delta) delta = diff;
                Znew[s][j] = zn;
            }
        }
        memcpy(Z, Znew, sizeof(Z));
        if (delta <= 1e-16 || (iter >= 3 && delta >= prev_delta)) break;
        prev_delta = delta;
    }
    /* Final stage evaluation at converged Z (Hairer et al. 2008) */
    for (int s = 0; s < 3; ++s) {
        double ys[4] = {yp[0] + Z[s][0], yp[1] + Z[s][1], yp[2] + Z[s][2], yp[3] + Z[s][3]};
        rhs_planet_d(bg[s], ys, dw[s], guard_hits, K[s]);
    }
    for (int j = 0; j < 4; ++j) {
        double inc = hs * (b[0] * K[0][j] + b[1] * K[1][j] + b[2] * K[2][j]);
        if (use_kahan) {
            double d = inc - kerr[j];
            double snew = yp[j] + d;
            kerr[j] = (snew - yp[j]) - d;
            yp[j] = snew;
        } else {
            yp[j] = yp[j] + inc;
        }
    }
}

/* ============================================================================
 * Solver 2: RK8 in 80-bit long double (bg_mode=0 -> ep_double; bg_mode=1 -> ep_extended)
 * ============================================================================ */
static void step_rk8_ld(
    const Cell *grid, int local_i, int64_t gstep, int n_steps, long double hs,
    int left, int span, long double dw10, int bg_mode,
    long double yp[4], int64_t *guard_hits
) {
    static const long double c[13] = {
        0.0L, 2.0L/27.0L, 1.0L/9.0L, 1.0L/6.0L, 5.0L/12.0L, 0.5L, 5.0L/6.0L,
        1.0L/6.0L, 2.0L/3.0L, 1.0L/3.0L, 1.0L, 0.0L, 1.0L
    };
    static const long double a[13][12] = {
        {0},
        {2.0L/27.0L},
        {1.0L/36.0L, 1.0L/12.0L},
        {1.0L/24.0L, 0.0L, 1.0L/8.0L},
        {5.0L/12.0L, 0.0L, -25.0L/16.0L, 25.0L/16.0L},
        {1.0L/20.0L, 0.0L, 0.0L, 0.25L, 0.2L},
        {-25.0L/108.0L, 0.0L, 0.0L, 125.0L/108.0L, -65.0L/27.0L, 125.0L/54.0L},
        {31.0L/300.0L, 0.0L, 0.0L, 0.0L, 61.0L/225.0L, -2.0L/9.0L, 13.0L/900.0L},
        {2.0L, 0.0L, 0.0L, -53.0L/6.0L, 704.0L/45.0L, -107.0L/9.0L, 67.0L/90.0L, 3.0L},
        {-91.0L/108.0L, 0.0L, 0.0L, 23.0L/108.0L, -976.0L/135.0L, 311.0L/54.0L, -19.0L/60.0L, 17.0L/6.0L, -1.0L/12.0L},
        {2383.0L/4100.0L, 0.0L, 0.0L, -341.0L/164.0L, 4496.0L/1025.0L, -301.0L/82.0L, 2133.0L/4100.0L, 45.0L/82.0L, 45.0L/164.0L, 18.0L/41.0L},
        {3.0L/205.0L, 0.0L, 0.0L, 0.0L, 0.0L, -6.0L/41.0L, -3.0L/205.0L, -3.0L/41.0L, 3.0L/41.0L, 6.0L/41.0L, 0.0L},
        {-1777.0L/4100.0L, 0.0L, 0.0L, -341.0L/164.0L, 4496.0L/1025.0L, -289.0L/82.0L, 2193.0L/4100.0L, 51.0L/82.0L, 33.0L/164.0L, 12.0L/41.0L, 0.0L, 1.0L}
    };
    static const long double b8[13] = {
        0.0L, 0.0L, 0.0L, 0.0L, 0.0L, 34.0L/105.0L, 9.0L/35.0L, 9.0L/35.0L,
        9.0L/280.0L, 9.0L/280.0L, 0.0L, 41.0L/840.0L, 41.0L/840.0L
    };

    long double k[13][4], yt[4], bg_l[12];
    double bg_d[12];
    for (int s = 0; s < 13; ++s) {
        if (s == 0) {
            memcpy(yt, yp, sizeof(yt));
        } else {
            for (int j = 0; j < 4; ++j) {
                long double sum = 0.0L;
                for (int l = 0; l < s; ++l) {
                    if (a[s][l] != 0.0L) sum += a[s][l] * k[l][j];
                }
                yt[j] = yp[j] + hs * sum;
            }
        }
        if (bg_mode == 0) {
            ep_double(grid, local_i, c[s], n_steps, bg_d);
            for (int m = 0; m < 12; ++m) bg_l[m] = (long double)bg_d[m];
        } else {
            ep_extended(grid, local_i, c[s], n_steps, bg_l);
        }
        rhs_planet_l(bg_l, yt, eval_ramp_l(gstep, c[s], left, span, dw10), guard_hits, k[s]);
    }
    for (int j = 0; j < 4; ++j) {
        yp[j] += hs * (
            b8[5] * k[5][j] + b8[6] * k[6][j] + b8[7] * k[7][j]
          + b8[8] * k[8][j] + b8[9] * k[9][j] + b8[11] * k[11][j] + b8[12] * k[12][j]
        );
    }
}

/* ============================================================================
 * Solver 3: RK8 in IEEE-754 binary128 (__float128, 113-bit mantissa) on exact ep_double
 * ============================================================================ */
static void step_rk8_q128(
    const Cell *grid, int local_i, int64_t gstep, int n_steps, __float128 hs,
    int left, int span, __float128 dw10,
    __float128 yp[4], int64_t *guard_hits
) {
    static const __float128 c[13] = {
        0.0Q, 2.0Q/27.0Q, 1.0Q/9.0Q, 1.0Q/6.0Q, 5.0Q/12.0Q, 0.5Q, 5.0Q/6.0Q,
        1.0Q/6.0Q, 2.0Q/3.0Q, 1.0Q/3.0Q, 1.0Q, 0.0Q, 1.0Q
    };
    static const __float128 a[13][12] = {
        {0},
        {2.0Q/27.0Q},
        {1.0Q/36.0Q, 1.0Q/12.0Q},
        {1.0Q/24.0Q, 0.0Q, 1.0Q/8.0Q},
        {5.0Q/12.0Q, 0.0Q, -25.0Q/16.0Q, 25.0Q/16.0Q},
        {1.0Q/20.0Q, 0.0Q, 0.0Q, 0.25Q, 0.2Q},
        {-25.0Q/108.0Q, 0.0Q, 0.0Q, 125.0Q/108.0Q, -65.0Q/27.0Q, 125.0Q/54.0Q},
        {31.0Q/300.0Q, 0.0Q, 0.0Q, 0.0Q, 61.0Q/225.0Q, -2.0Q/9.0Q, 13.0Q/900.0Q},
        {2.0Q, 0.0Q, 0.0Q, -53.0Q/6.0Q, 704.0Q/45.0Q, -107.0Q/9.0Q, 67.0Q/90.0Q, 3.0Q},
        {-91.0Q/108.0Q, 0.0Q, 0.0Q, 23.0Q/108.0Q, -976.0Q/135.0Q, 311.0Q/54.0Q, -19.0Q/60.0Q, 17.0Q/6.0Q, -1.0Q/12.0Q},
        {2383.0Q/4100.0Q, 0.0Q, 0.0Q, -341.0Q/164.0Q, 4496.0Q/1025.0Q, -301.0Q/82.0Q, 2133.0Q/4100.0Q, 45.0Q/82.0Q, 45.0Q/164.0Q, 18.0Q/41.0Q},
        {3.0Q/205.0Q, 0.0Q, 0.0Q, 0.0Q, 0.0Q, -6.0Q/41.0Q, -3.0Q/205.0Q, -3.0Q/41.0Q, 3.0Q/41.0Q, 6.0Q/41.0Q, 0.0Q},
        {-1777.0Q/4100.0Q, 0.0Q, 0.0Q, -341.0Q/164.0Q, 4496.0Q/1025.0Q, -289.0Q/82.0Q, 2193.0Q/4100.0Q, 51.0Q/82.0Q, 33.0Q/164.0Q, 12.0Q/41.0Q, 0.0Q, 1.0Q}
    };
    static const __float128 b8[13] = {
        0.0Q, 0.0Q, 0.0Q, 0.0Q, 0.0Q, 34.0Q/105.0Q, 9.0Q/35.0Q, 9.0Q/35.0Q,
        9.0Q/280.0Q, 9.0Q/280.0Q, 0.0Q, 41.0Q/840.0Q, 41.0Q/840.0Q
    };

    __float128 k[13][4], yt[4], bg_q[12];
    double bg_d[12];
    for (int s = 0; s < 13; ++s) {
        if (s == 0) {
            memcpy(yt, yp, sizeof(yt));
        } else {
            for (int j = 0; j < 4; ++j) {
                __float128 sum = 0.0Q;
                for (int l = 0; l < s; ++l) {
                    if (a[s][l] != 0.0Q) sum += a[s][l] * k[l][j];
                }
                yt[j] = yp[j] + hs * sum;
            }
        }
        ep_double(grid, local_i, (long double)c[s], n_steps, bg_d);
        for (int m = 0; m < 12; ++m) bg_q[m] = (__float128)bg_d[m];
        rhs_planet_q(bg_q, yt, eval_ramp_q(gstep, c[s], left, span, dw10), guard_hits, k[s]);
    }
    for (int j = 0; j < 4; ++j) {
        yp[j] += hs * (
            b8[5] * k[5][j] + b8[6] * k[6][j] + b8[7] * k[7][j]
          + b8[8] * k[8][j] + b8[9] * k[9][j] + b8[11] * k[11][j] + b8[12] * k[12][j]
        );
    }
}

/* Main entry point: propagate planet from edge 1300 through 1500 reading s.cells from cache_dir */
int run_planet_ephem_s12b(
    const char *cache_dir,
    const double yp0[4],
    int n_segs,
    int steps_per_seg,
    double dw10,
    int left_step,
    int span_steps,
    int solver_id,      /* 0=rk8_d, 1=gl6_d, 2=rk8_ld, 3=rk8_q128 */
    int use_kahan,      /* 0=ordinary, 1=per-seg Kahan (for solver_id 0 or 1) */
    int bg_mode,        /* 0=ep_double (common), 1=ep_extended (segregated control, solver_id=2 only) */
    int dense_per_seg,
    int fine_seg0,
    double *out_edges,       /* (n_segs + 1) * 4 */
    double *out_dense,       /* optional: n_segs * dense_per_seg * 4 */
    double *out_fine0,       /* optional: (fine_seg0 + 1) * 4 */
    int64_t *out_seg_guards, /* n_segs */
    int64_t *out_total_guards,
    int64_t *out_total_steps,
    int64_t *out_extra_iters
) {
    const size_t nbytes = (size_t)CELLS * sizeof(Cell);
    Cell *grid = (Cell *)malloc(nbytes);
    if (!grid) return -1;

    double yp_d[4];
    long double yp_l[4];
    __float128 yp_q[4];
    for (int j = 0; j < 4; ++j) {
        yp_d[j] = yp0[j];
        yp_l[j] = (long double)yp0[j];
        yp_q[j] = (__float128)yp0[j];
        out_edges[j] = yp0[j];
    }

    const double hs_d = ep_H.hi / (double)steps_per_seg;
    const long double hs_l = ((long double)ep_H.hi + (long double)ep_H.lo) / (long double)steps_per_seg;
    const __float128 hs_q = ((__float128)ep_H.hi + (__float128)ep_H.lo) / (__float128)steps_per_seg;

    const int dense_stride = (dense_per_seg > 0) ? (steps_per_seg / dense_per_seg) : 0;
    const int fine_stride  = (fine_seg0 > 0) ? (steps_per_seg / fine_seg0) : 0;

    int64_t gh = 0, nst = 0, iters = 0;
    size_t dense_idx = 0;
    char path[1024];

    for (int s = 0; s < n_segs; ++s) {
        snprintf(path, sizeof(path), "%s/%d.cells", cache_dir, 1300 + s);
        FILE *fp = fopen(path, "rb");
        if (!fp) { free(grid); return -(100 + s); }
        size_t got = fread(grid, 1, nbytes, fp);
        fclose(fp);
        if (got != nbytes) { free(grid); return -(1000 + s); }

        int64_t gh0 = gh;
        if (s == 0 && out_fine0 && fine_seg0 > 0) {
            for (int j = 0; j < 4; ++j) out_fine0[j] = yp0[j];
        }

        double kerr[4] = {0.0, 0.0, 0.0, 0.0};
        for (int i = 0; i < steps_per_seg; ++i) {
            int64_t gstep = (int64_t)s * (int64_t)steps_per_seg + (int64_t)i;
            if (solver_id == 0) {
                step_rk8_d(grid, i, gstep, steps_per_seg, hs_d, left_step, span_steps, dw10, use_kahan, yp_d, kerr, &gh);
            } else if (solver_id == 1) {
                step_gl6_d(grid, i, gstep, steps_per_seg, hs_d, left_step, span_steps, dw10, use_kahan, yp_d, kerr, &gh, &iters);
            } else if (solver_id == 2) {
                step_rk8_ld(grid, i, gstep, steps_per_seg, hs_l, left_step, span_steps, (long double)dw10, bg_mode, yp_l, &gh);
            } else if (solver_id == 3) {
                step_rk8_q128(grid, i, gstep, steps_per_seg, hs_q, left_step, span_steps, (__float128)dw10, yp_q, &gh);
            } else {
                free(grid);
                return -2;
            }
            nst++;

            int step_done = i + 1;
            int need_d = (out_dense && dense_stride > 0 && (step_done % dense_stride == 0));
            int need_f = (s == 0 && out_fine0 && fine_stride > 0 && (step_done % fine_stride == 0));
            if (need_d || need_f) {
                double cur[4];
                if (solver_id <= 1) {
                    for (int j = 0; j < 4; ++j) cur[j] = yp_d[j];
                } else if (solver_id == 2) {
                    for (int j = 0; j < 4; ++j) cur[j] = (double)yp_l[j];
                } else {
                    for (int j = 0; j < 4; ++j) cur[j] = (double)yp_q[j];
                }
                if (need_d) {
                    memcpy(out_dense + dense_idx * 4, cur, 4 * sizeof(double));
                    dense_idx++;
                }
                if (need_f) {
                    size_t fidx = (size_t)(step_done / fine_stride);
                    memcpy(out_fine0 + fidx * 4, cur, 4 * sizeof(double));
                }
            }
        }

        double edge_cur[4];
        if (solver_id <= 1) {
            for (int j = 0; j < 4; ++j) edge_cur[j] = yp_d[j];
        } else if (solver_id == 2) {
            for (int j = 0; j < 4; ++j) edge_cur[j] = (double)yp_l[j];
        } else {
            for (int j = 0; j < 4; ++j) edge_cur[j] = (double)yp_q[j];
        }
        memcpy(out_edges + (size_t)(s + 1) * 4, edge_cur, 4 * sizeof(double));
        if (out_seg_guards) out_seg_guards[s] = gh - gh0;
    }

    free(grid);
    if (out_total_guards) *out_total_guards = gh;
    if (out_total_steps) *out_total_steps = nst;
    if (out_extra_iters) *out_extra_iters = iters;
    return 0;
}
