/*
 * Round 05 Stage 13 Part B (Neon Independent) — Edge-1301 Crossover Continuation Engine
 *
 * Strictly implements Neon's original Stage 12 explicit 13-stage Cooper-Verner RK8 (binary64)
 * starting from an exact handoff planet state at edge 1301 (canonical x, y, px, py):
 *   - Starts at 1301.cells (segment offset 1 from 1300) and propagates 199 segments (1301 -> 1500).
 *   - Uses official ep_double(grid, i, (long double)c[s], n_steps, bg) at every internal stage.
 *   - Ramp is already complete at edge 1301: 10:2 L=20 harmonic fully removed (dw10 = -1.0 constant).
 *   - Binary contraction is already embedded in the shared ephemeris; no extra contraction applied.
 *   - Supports ordinary summation (use_kahan = 0) and per-segment Kahan compensation (use_kahan = 1,
 *     compensation state reset to 0 at every segment start).
 *   - Saves all 200 edges (1301..1500, first new output 1302), 199 x 64 interior samples,
 *     exact step counts, and per-segment guard counts.
 *
 * Compile (exact Stage 12 flags, zero implicit FMA contraction, zero fast-math):
 *   gcc -std=c11 -O3 -march=native -fno-math-errno -ffp-contract=off -fno-fast-math \
 *       -Wall -Wextra -shared -fPIC restart_rk8_s13b.c -lm -o librestart_rk8_s13b.so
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

/* Probe wrapper for bit-for-bit verification of all 336 rows in stage-12/shared/probes.csv */
void probe_ep_double(const Cell *grid, int i, double c, int n, double out[12]) {
    ep_double(grid, i, (long double)c, n, out);
}

size_t get_cells_nbytes(void) {
    return (size_t)CELLS * sizeof(Cell);
}

/* ============================================================================
 * Hansen L=20 10:2 canonical gradient (exact bit-for-bit match to Stage 12 planet_ephem_s12b.c)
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

static double eval_H10_grad_d(
    double qx, double qy, double px, double py, double a_b, double lam_b,
    double dw10_eff, int64_t *guard_hits, double grad[4]
) {
    if (dw10_eff == 0.0) {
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
    const int k = 10, ki = 10 - S8_K_MIN, m = 8;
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
    const double pref = -dw10_eff * MU;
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

static inline void rhs_planet_d(
    const double bg[12], const double yp[4], double dw10_eff, int64_t *guard_hits, double dydt[4]
) {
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
    if (dw10_eff != 0.0) {
        double bcx = 0.5 * (x1 + x2), bcy = 0.5 * (y1 + y2);
        double bcvx = 0.5 * (vx1 + vx2), bcvy = 0.5 * (vy1 + vy2);
        double dx12 = x2 - x1, dy12 = y2 - y1;
        double r12 = sqrt(dx12 * dx12 + dy12 * dy12);
        double lam_b = atan2(dy12, dx12);
        double grad[4];
        eval_H10_grad_d(xp - bcx, yp_ - bcy, vxp - bcvx, vyp - bcvy, r12, lam_b, dw10_eff, guard_hits, grad);
        dydt[0] = vxp + grad[2];
        dydt[1] = vyp + grad[3];
        dydt[2] = axp - grad[0];
        dydt[3] = ayp - grad[1];
    } else {
        dydt[0] = vxp;
        dydt[1] = vyp;
        dydt[2] = axp;
        dydt[3] = ayp;
    }
}

void eval_point_s13b_d(
    double qx, double qy, double px, double py,
    double a_b, double lam_b, double dw10_eff,
    double *out_H_mod, double out_grad[4]
) {
    *out_H_mod = eval_H10_grad_d(qx, qy, px, py, a_b, lam_b, dw10_eff, NULL, out_grad);
}

/* ============================================================================
 * Explicit 13-stage Cooper-Verner RK8 (binary64, ordinary or per-segment Kahan)
 * ============================================================================ */
static void step_rk8_d(
    const Cell *grid, int local_i, int n_steps, double hs,
    double dw10_const, int use_kahan,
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
    rhs_planet_d(bg, yp, dw10_const, guard_hits, k[0]);
    for (int s = 1; s < 13; ++s) {
        for (int j = 0; j < 4; ++j) {
            double sum = 0.0;
            for (int l = 0; l < s; ++l) {
                if (a[s][l] != 0.0) sum += a[s][l] * k[l][j];
            }
            yt[j] = yp[j] + hs * sum;
        }
        ep_double(grid, local_i, (long double)c[s], n_steps, bg);
        rhs_planet_d(bg, yt, dw10_const, guard_hits, k[s]);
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

/*
 * Main restart propagator:
 *   Starts at edge (1300 + start_offset), default start_offset = 1 -> edge 1301 (reads 1301.cells).
 *   Propagates n_segs segments (default 199 -> edges 1301..1500, first new output 1302).
 *   10:2 L=20 harmonic is held strictly constant at dw10_const = -1.0 (ramp already completed).
 */
int run_restart_rk8_s13b(
    const char *cache_dir,
    const double yp_init[4],
    int start_offset,         /* 1 for edge 1301 (reads 1301.cells) */
    int n_segs,               /* 199 for 1301 -> 1500 */
    int steps_per_seg,        /* 96000 or 128000 */
    double dw10_const,        /* -1.0 */
    int use_kahan,            /* 0 = plain/ordinary, 1 = per-segment Kahan (reset each H) */
    int dense_per_seg,        /* 64 */
    double *out_edges,        /* (n_segs + 1) * 4: edges 1301..1500 */
    double *out_dense,        /* optional: n_segs * dense_per_seg * 4 */
    int64_t *out_seg_guards,  /* n_segs */
    int64_t *out_seg_steps,   /* n_segs */
    int64_t *out_total_guards,
    int64_t *out_total_steps
) {
    if (start_offset < 1 || n_segs < 1 || steps_per_seg < 1) return -2;
    if (dense_per_seg > 0 && (steps_per_seg % dense_per_seg != 0)) return -3;

    const size_t nbytes = (size_t)CELLS * sizeof(Cell);
    Cell *grid = (Cell *)malloc(nbytes);
    if (!grid) return -1;

    double yp[4];
    for (int j = 0; j < 4; ++j) {
        yp[j] = yp_init[j];
        out_edges[j] = yp_init[j];
    }

    const double hs = ep_H.hi / (double)steps_per_seg;
    const int dense_stride = (dense_per_seg > 0) ? (steps_per_seg / dense_per_seg) : 0;

    int64_t gh = 0, nst = 0;
    size_t dense_idx = 0;
    char path[1024];

    for (int s = 0; s < n_segs; ++s) {
        const int seg_num = 1300 + start_offset + s;
        snprintf(path, sizeof(path), "%s/%d.cells", cache_dir, seg_num);
        FILE *fp = fopen(path, "rb");
        if (!fp) { free(grid); return -(100 + s); }
        size_t got = fread(grid, 1, nbytes, fp);
        fclose(fp);
        if (got != nbytes) { free(grid); return -(1000 + s); }

        int64_t gh0 = gh;
        int64_t st0 = nst;
        double kerr[4] = {0.0, 0.0, 0.0, 0.0}; /* Kahan compensation reset at every segment start */

        for (int i = 0; i < steps_per_seg; ++i) {
            step_rk8_d(grid, i, steps_per_seg, hs, dw10_const, use_kahan, yp, kerr, &gh);
            nst++;
            if (out_dense && dense_stride > 0 && ((i + 1) % dense_stride == 0)) {
                memcpy(out_dense + dense_idx * 4, yp, 4 * sizeof(double));
                dense_idx++;
            }
        }

        memcpy(out_edges + (size_t)(s + 1) * 4, yp, 4 * sizeof(double));
        if (out_seg_guards) out_seg_guards[s] = gh - gh0;
        if (out_seg_steps) out_seg_steps[s] = nst - st0;
    }

    free(grid);
    if (out_total_guards) *out_total_guards = gh;
    if (out_total_steps) *out_total_steps = nst;
    return 0;
}
