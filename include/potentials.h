#ifndef ACTN4_POTENTIALS_H
#define ACTN4_POTENTIALS_H

#include "state.h"

/* Thread-independent per-polymer xoshiro256** + Box-Muller Gaussian RNG */
int    rng_init(SimRng *rng, unsigned int seed, const int n_pol[NUM_TYPES]);
void   rng_free(SimRng *rng);
dblv3d rng_gauss3(SimRng *rng, int typ, int pol);

/* Scalar potential force kernels (exposed for direct C unit testing) */

/* FENE bond radial force magnitude F(l): negative for l > a (restoring) */
static inline double pot_fene_force(double k, double l, double a) {
    double delta_l = l - a;
    if (delta_l == 0.0) return 0.0;
    double delta_l_max = a * 0.2;
    double ratio = (delta_l * delta_l) / (delta_l_max * delta_l_max);
    if (ratio >= 1.0) {
        return -k * delta_l / (1.0 - (0.999 * 0.999));
    }
    return -k * delta_l / (1.0 - ratio);
}

/* WCA repulsive force/r = 24*|eps|*(2*(sig/r)^12 - (sig/r)^6)/r^2 for r < 2^(1/6)*sig */
static inline double pot_wca_force_over_r(double r2, double sigma2, double wca_cut2, double wca_eps24) {
    if (r2 >= wca_cut2 || r2 <= 0.0) return 0.0;
    double inv_r2 = 1.0 / r2;
    double s2 = sigma2 * inv_r2;
    double s6 = s2 * s2 * s2;
    double s12 = s6 * s6;
    return wca_eps24 * (2.0 * s12 - s6) * inv_r2;
}

/* Quartic attractive cross-link force/r = -4*k*(r - r_c)^2*(r - r_eq)/r for r < r_c */
static inline double pot_quad_force_over_r(double r2, double attr_cut2, double attr_rc,
                                           double attr_req, double attr_4k) {
    if (r2 >= attr_cut2 || r2 <= 0.0) return 0.0;
    double dist = sqrt(r2);
    if (dist >= attr_rc) return 0.0;
    double dr_c = dist - attr_rc;
    return (-attr_4k * dr_c * dr_c * (dist - attr_req)) / dist;
}

/* Bending potential dU/d(cos theta):
 *   straight equilibrium (theta0 = pi, cos_theta0 = -1): WLC U = k_theta * (1 + cos_theta)
 *   bent equilibrium (e.g. pi/2, 2*pi/3): harmonic U = 0.5 * k_theta * (cos_theta - cos_theta0)^2 */
static inline double pot_bend_dU_dcostheta(double cos_theta, double cos_theta0, double k_theta) {
    return (cos_theta0 <= -0.999999) ? k_theta : (k_theta * (cos_theta - cos_theta0));
}

#endif /* ACTN4_POTENTIALS_H */
