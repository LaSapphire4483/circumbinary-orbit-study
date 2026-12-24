/*
 * Fast C RK4 kernel for Round 03 coplanar evection resonance ensembles.
 * Exact mathematical twin of evection_r3.py integrate_evection_ensemble().
 * Compiled automatically via: gcc -O3 -shared -fPIC evection_kernel.c -lm -o libevection_r3.so
 */
#include <math.h>
#include <stdlib.h>

static inline double damping_rate_c(double t, double tau_e, int mode, double t_sw, double w_sw) {
    if (tau_e <= 0.0 || mode == 0) return 0.0;
    double g0 = 1.0 / tau_e;
    if (mode == 3) return g0; /* continuous */
    double arg = (t - t_sw) / (w_sw > 1e-12 ? w_sw : 1e-12);
    if (arg > 40.0) arg = 40.0;
    if (arg < -40.0) arg = -40.0;
    double s_pre = 0.5 * (1.0 - tanh(arg));
    if (mode == 1) return g0 * s_pre;        /* pre_only */
    if (mode == 2) return g0 * (1.0 - s_pre); /* in_res_only */
    return 0.0;
}

static inline void deriv_one(
    double t, double x, double y,
    double a_b0, double a_p0, double inv_tau_ab,
    double c_wbin, double w_zlk, double n_out_freq, double aev_coeff,
    double tau_e, int damp_mode, double t_sw, double w_sw,
    double *dx, double *dy
) {
    double ab = (inv_tau_ab != 0.0) ? a_b0 * exp(t * inv_tau_ab) : a_b0;
    double r_ab = ab / a_p0;
    double w_bin = c_wbin * r_ab * r_ab;
    double gamma = damping_rate_c(t, tau_e, damp_mode, t_sw, w_sw);
    double e2 = x * x + y * y;
    if (e2 > 0.98) e2 = 0.98;
    double one_m = 1.0 - e2;
    double sq = sqrt(one_m);
    double w_circ = w_bin / (one_m * one_m) + 0.75 * w_zlk * sq - n_out_freq;
    double A_ev = aev_coeff * w_zlk * sq;
    *dx = -(w_circ - A_ev) * y - gamma * x;
    *dy = +(w_circ + A_ev) * x - gamma * y;
}

void integrate_evection_c(
    int N,
    int n_out,
    const double *t_grid,
    const double *X0,
    const double *Y0,
    double a_b0,
    double a_p0,
    double tau_ab,
    double c_wbin,
    double w_zlk,
    double n_out_freq,
    double aev_coeff,
    double tau_e,
    int damp_mode,
    double t_sw,
    double w_sw,
    double dt_max_base,
    double dt_freq_coeff,
    double *X_hist,
    double *Y_hist,
    int *disrupted_out,
    double *t_disrupt_out
) {
    double inv_tau_ab = (tau_ab != 0.0) ? (1.0 / tau_ab) : 0.0;
    double inv_tau_e = (tau_e > 0.0) ? (1.0 / tau_e) : 0.0;

    for (int j = 0; j < N; ++j) {
        double x = X0[j];
        double y = Y0[j];
        int dis = 0;
        double t_dis = NAN;
        X_hist[j] = x;
        Y_hist[j] = y;

        for (int k = 0; k < n_out; ++k) {
            double t = t_grid[k];
            double t1 = t_grid[k + 1];
            if (!dis) {
                while (t < t1 - 1e-12 * (t1 > 1.0 ? t1 : 1.0)) {
                    double ab_now = (inv_tau_ab != 0.0) ? a_b0 * exp(t * inv_tau_ab) : a_b0;
                    double r_ab = ab_now / a_p0;
                    double w_bin_now = c_wbin * r_ab * r_ab;
                    double e2 = x * x + y * y;
                    if (e2 > 0.95) e2 = 0.95;
                    double one_m = 1.0 - e2;
                    if (one_m < 0.05) one_m = 0.05;
                    double w_max = fabs(w_bin_now / (one_m * one_m) - n_out_freq) + 4.0 * w_zlk + inv_tau_e;
                    if (w_max < 1e-12) w_max = 1e-12;
                    double dt = t1 - t;
                    if (dt_max_base < dt) dt = dt_max_base;
                    double dt_f = dt_freq_coeff / w_max;
                    if (dt_f < dt) dt = dt_f;

                    double k1x, k1y, k2x, k2y, k3x, k3y, k4x, k4y;
                    deriv_one(t, x, y, a_b0, a_p0, inv_tau_ab, c_wbin, w_zlk, n_out_freq, aev_coeff, tau_e, damp_mode, t_sw, w_sw, &k1x, &k1y);
                    deriv_one(t + 0.5 * dt, x + 0.5 * dt * k1x, y + 0.5 * dt * k1y, a_b0, a_p0, inv_tau_ab, c_wbin, w_zlk, n_out_freq, aev_coeff, tau_e, damp_mode, t_sw, w_sw, &k2x, &k2y);
                    deriv_one(t + 0.5 * dt, x + 0.5 * dt * k2x, y + 0.5 * dt * k2y, a_b0, a_p0, inv_tau_ab, c_wbin, w_zlk, n_out_freq, aev_coeff, tau_e, damp_mode, t_sw, w_sw, &k3x, &k3y);
                    deriv_one(t + dt, x + dt * k3x, y + dt * k3y, a_b0, a_p0, inv_tau_ab, c_wbin, w_zlk, n_out_freq, aev_coeff, tau_e, damp_mode, t_sw, w_sw, &k4x, &k4y);

                    x += (dt / 6.0) * (k1x + 2.0 * k2x + 2.0 * k3x + k4x);
                    y += (dt / 6.0) * (k1y + 2.0 * k2y + 2.0 * k3y + k4y);
                    t += dt;

                    if (x * x + y * y >= 0.81) {
                        dis = 1;
                        t_dis = t;
                        break;
                    }
                }
            }
            X_hist[(k + 1) * N + j] = x;
            Y_hist[(k + 1) * N + j] = y;
        }
        disrupted_out[j] = dis;
        t_disrupt_out[j] = t_dis;
    }
}
