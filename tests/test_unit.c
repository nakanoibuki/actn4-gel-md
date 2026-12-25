#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

#include "config.h"
#include "forces.h"
#include "init.h"
#include "integrator.h"
#include "lce.h"
#include "pbc.h"
#include "potentials.h"
#include "state.h"
#include "vect3d.h"

#define CHECK(cond, msg) do { \
    if (!(cond)) { \
        fprintf(stderr, "FAIL [%s:%d]: %s\n", __FILE__, __LINE__, (msg)); \
        exit(EXIT_FAILURE); \
    } \
} while (0)

#define CHECK_NEAR(a, b, tol, msg) do { \
    double _a = (a), _b = (b), _d = fabs(_a - _b); \
    if (_d > (tol) || isnan(_a) || isnan(_b)) { \
        fprintf(stderr, "FAIL [%s:%d]: %s (got %.12g, expected %.12g, diff %.3e > %.3e)\n", \
                __FILE__, __LINE__, (msg), _a, _b, _d, (tol)); \
        exit(EXIT_FAILURE); \
    } \
} while (0)

static void test_vect3d(void) {
    dblv3d a = {1.0, 2.0, 3.0};
    dblv3d b = {4.0, -5.0, 6.0};
    dblv3d s = vsum(a, b);
    CHECK_NEAR(s.x, 5.0, 1e-14, "vsum.x");
    CHECK_NEAR(s.y, -3.0, 1e-14, "vsum.y");
    CHECK_NEAR(s.z, 9.0, 1e-14, "vsum.z");
    CHECK_NEAR(vdot(a, b), 12.0, 1e-14, "vdot");
    CHECK_NEAR(vnorm(vunit(a)), 1.0, 1e-14, "vunit norm");

    tensor33 outer = tensor33_outer(a, b);
    CHECK_NEAR(tensor33_trace(outer), vdot(a, b), 1e-14, "trace(outer) == dot");
    dblv3d mv = tensor33_vect3(outer, a);
    CHECK_NEAR(mv.x, a.x * vdot(b, a), 1e-13, "outer*v x");
    CHECK_NEAR(mv.y, a.y * vdot(b, a), 1e-13, "outer*v y");
    CHECK_NEAR(mv.z, a.z * vdot(b, a), 1e-13, "outer*v z");
    printf("  [PASS] test_vect3d\n");
}

static void test_pbc_lees_edwards(void) {
    const double L = 20.0;
    const double invL = 1.0 / L;
    const double gamma = 0.35;
    const double shear_box = gamma * L; /* 7.0 */

    /* Particle j at y=0.2, x=1.0; particle i at y=19.8, x=14.0 -> ny=-1, dx += 7.0 -> wrapped dx = -6.0 -> wait:
     * r_j - r_i = (-13.0, -19.6, 0). ny = round(-19.6/20) = -1 -> dy = +0.4,
     * dx = -13.0 - (-1)*7.0 = -6.0 -> round(-6/20)=0 -> dx = -6.0 */
    dblv3d ri = {14.0, 19.8, 0.5};
    dblv3d rj = {1.0, 0.2, 19.7};
    dblv3d dr = pbc_min_image(rj, ri, L, invL, shear_box);
    CHECK_NEAR(dr.x, -6.0, 1e-13, "LE min_image dx");
    CHECK_NEAR(dr.y,  0.4, 1e-13, "LE min_image dy");
    CHECK_NEAR(dr.z, -0.8, 1e-13, "LE min_image dz");

    /* Anti-symmetry: pbc_min_image(ri, rj) == -pbc_min_image(rj, ri) */
    dblv3d dr_rev = pbc_min_image(ri, rj, L, invL, shear_box);
    CHECK_NEAR(dr_rev.x, -dr.x, 1e-13, "LE antisym x");
    CHECK_NEAR(dr_rev.y, -dr.y, 1e-13, "LE antisym y");
    CHECK_NEAR(dr_rev.z, -dr.z, 1e-13, "LE antisym z");

    /* Check pbc_mod handles negative dividends */
    CHECK(pbc_mod(-1, 10) == 9, "pbc_mod(-1, 10)");
    CHECK(pbc_mod(-23, 10) == 7, "pbc_mod(-23, 10)");
    CHECK(pbc_mod(13, 10) == 3, "pbc_mod(13, 10)");
    printf("  [PASS] test_pbc_lees_edwards\n");
}

static double u_fene(double k, double l, double a) {
    double dl = l - a;
    double dlmax = 0.2 * a;
    return -0.5 * k * dlmax * dlmax * log(1.0 - (dl * dl) / (dlmax * dlmax));
}

static double u_wca(double r, double eps, double sig) {
    double rc = sig * pow(2.0, 1.0 / 6.0);
    if (r >= rc) return 0.0;
    double s2 = (sig * sig) / (r * r);
    double s6 = s2 * s2 * s2;
    return 4.0 * eps * (s6 * s6 - s6) + eps;
}

static double u_quad(double r, double eps, double sig) {
    double req = sig, rc = 1.5 * sig;
    if (r >= rc) return 0.0;
    double u = (r - req) / (rc - req);
    return -eps * (1.0 - (6.0 * u * u - 8.0 * u * u * u + 3.0 * u * u * u * u));
}

static void test_potentials_finite_diff(void) {
    const double h = 1e-6;

    /* 1. FENE radial force F(l) == -dU/dl */
    for (int i = 0; i < 5; i++) {
        double l = 0.92 + 0.04 * i;
        double f_ana = pot_fene_force(1500.0, l, 1.0);
        double f_num = -(u_fene(1500.0, l + h, 1.0) - u_fene(1500.0, l - h, 1.0)) / (2.0 * h);
        CHECK_NEAR(f_ana, f_num, 1e-4, "FENE finite-difference force");
    }

    /* 2. WCA radial force/r == -(1/r) dU/dr */
    double wcut = pow(2.0, 1.0 / 6.0);
    for (int i = 0; i < 5; i++) {
        double r = 0.85 + 0.05 * i;
        double f_ana = pot_wca_force_over_r(r * r, 1.0, wcut * wcut, 24.0) * r;
        double f_num = -(u_wca(r + h, 1.0, 1.0) - u_wca(r - h, 1.0, 1.0)) / (2.0 * h);
        CHECK_NEAR(f_ana, f_num, 1e-5, "WCA finite-difference force");
    }
    CHECK_NEAR(pot_wca_force_over_r(1.2 * 1.2, 1.0, wcut * wcut, 24.0), 0.0, 1e-15, "WCA zero beyond cutoff");

    /* 3. Quartic attractive cross-link force/r == -(1/r) dU/dr */
    double eps = 12.0, sig = 1.0, rc = 1.5, dr_c = rc - sig;
    double attr_4k = 4.0 * (3.0 * eps / (dr_c * dr_c * dr_c * dr_c));
    for (int i = 0; i < 5; i++) {
        double r = 0.95 + 0.11 * i;
        double f_ana = pot_quad_force_over_r(r * r, rc * rc, rc, sig, attr_4k) * r;
        double f_num = -(u_quad(r + h, eps, sig) - u_quad(r - h, eps, sig)) / (2.0 * h);
        CHECK_NEAR(f_ana, f_num, 1e-5, "Quad attractive finite-difference force");
    }

    /* 4. Full 3-body bending + FENE Newton's 3rd law & WLC gradient via forces_compute */
    SimConfig cfg;
    config_init_defaults(&cfg);
    cfg.n_pol_actin = 1;
    cfg.n_mon_actin = 3;
    cfg.n_pol_cl    = 0;
    cfg.boxlength   = 30.0;
    cfg.k_theta     = 80.0;
    cfg.enable_display = 0;
    cfg.no_restart  = 1;

    SimState st;
    CHECK(state_init(&st, &cfg) == 0, "state_init 3-bead actin");
    st.pos[0] = (dblv3d){10.0, 10.0, 10.0};
    st.pos[1] = (dblv3d){11.02, 10.1, 10.0};
    st.pos[2] = (dblv3d){11.85, 10.65, 10.2};
    pbc_rebuild_cell_list(&st);
    forces_compute(&st, 0, 1);

    dblv3d fsum = vsum(vsum(st.force[0], st.force[1]), st.force[2]);
    CHECK_NEAR(fsum.x, 0.0, 1e-11, "Newton 3rd law Fx");
    CHECK_NEAR(fsum.y, 0.0, 1e-11, "Newton 3rd law Fy");
    CHECK_NEAR(fsum.z, 0.0, 1e-11, "Newton 3rd law Fz");

    /* Verify exact WLC + FENE energy gradient on bead 2 (well outside WCA cutoff from bead 0) */
    double f2_save_y = st.force[2].y;
    double e_plus = 0.0, e_minus = 0.0;
    for (int sgn = -1; sgn <= 1; sgn += 2) {
        dblv3d p0 = st.pos[0], p1 = st.pos[1], p2 = st.pos[2];
        p2.y += sgn * h;
        dblv3d r01 = vdif(p1, p0), r12 = vdif(p2, p1);
        double l01 = vnorm(r01), l12 = vnorm(r12);
        double cos_th = -vdot(r01, r12) / (l01 * l12);
        double e = u_fene(1500.0, l01, 1.0) + u_fene(1500.0, l12, 1.0)
                 + cfg.k_theta * (1.0 + cos_th)
                 + u_wca(vnorm(vdif(p2, p0)), 1.0, 1.0);
        if (sgn > 0) e_plus = e; else e_minus = e;
    }
    double f2_num_y = -(e_plus - e_minus) / (2.0 * h);
    CHECK_NEAR(f2_save_y, f2_num_y, 1e-4, "3-body WLC+FENE force matches -dU/dy");

    state_free(&st);
    printf("  [PASS] test_potentials_finite_diff\n");
}

static void test_rng_gaussian(void) {
    SimRng rng;
    int np[NUM_TYPES] = {4, 2};
    CHECK(rng_init(&rng, 12345u, np) == 0, "rng_init");

    const int N = 100000;
    double sum = 0.0, sum2 = 0.0;
    for (int i = 0; i < N; i++) {
        dblv3d g = rng_gauss3(&rng, 0, i % 4);
        sum  += g.x + g.y + g.z;
        sum2 += g.x * g.x + g.y * g.y + g.z * g.z;
    }
    double mean = sum / (3.0 * N);
    double var  = sum2 / (3.0 * N) - mean * mean;
    CHECK_NEAR(mean, 0.0, 0.01, "Gaussian RNG mean");
    CHECK_NEAR(var,  1.0, 0.02, "Gaussian RNG variance");

    /* Re-seed determinism */
    SimRng rng2;
    CHECK(rng_init(&rng2, 12345u, np) == 0, "rng_init 2");
    rng_free(&rng);
    CHECK(rng_init(&rng, 12345u, np) == 0, "rng_init 1b");
    for (int i = 0; i < 10; i++) {
        dblv3d a = rng_gauss3(&rng, 1, 1);
        dblv3d b = rng_gauss3(&rng2, 1, 1);
        CHECK_NEAR(a.x, b.x, 0.0, "RNG deterministic x");
        CHECK_NEAR(a.y, b.y, 0.0, "RNG deterministic y");
        CHECK_NEAR(a.z, b.z, 0.0, "RNG deterministic z");
    }
    rng_free(&rng);
    rng_free(&rng2);
    printf("  [PASS] test_rng_gaussian\n");
}

static void test_config_and_restart(void) {
    SimConfig cfg;
    config_init_defaults(&cfg);
    CHECK(cfg.crosslink_form == CL_FORM_H, "Default crosslink_form must be CL_FORM_H (1)");
    CHECK(cfg.integrator_mode == INTEGRATOR_BAOAB, "Default integrator must be BAOAB (1)");
    CHECK(config_site_mask_from_preset(SITE_PRESET_OUTER4) == ((1u<<0)|(1u<<6)|(1u<<12)|(1u<<18)), "OUTER4 mask");
    CHECK(config_site_mask_from_preset(SITE_PRESET_CENTER2) == ((1u<<3)|(1u<<15)), "CENTER2 mask");

    cfg.n_pol_actin = 8;
    cfg.n_mon_actin = 15;
    cfg.n_pol_cl    = 6;
    cfg.boxlength   = 30.0;
    cfg.t_tot       = 1.0;
    cfg.dt          = 0.01;
    cfg.enable_display = 0;
    cfg.no_restart  = 1;

    init_nlce_random(4711u);
    SimState st;
    CHECK(state_init(&st, &cfg) == 0, "state_init restart test");
    CHECK(init_system(&st) == 0, "init_system restart test");

    /* Verify cell list visits every particle exactly once */
    int *seen = (int *)calloc((size_t)st.n_particles, sizeof(int));
    int nc = st.num_cells;
    int total_visited = 0;
    for (int c = 0; c < nc * nc * nc; c++) {
        for (int p = st.cell_head[c]; p >= 0; p = st.cell_next[p]) {
            CHECK(p >= 0 && p < st.n_particles, "cell pid range");
            seen[p]++;
            total_visited++;
        }
    }
    CHECK(total_visited == st.n_particles, "cell list total count");
    for (int p = 0; p < st.n_particles; p++) {
        CHECK(seen[p] == 1, "each particle in cell list exactly once");
    }
    free(seen);

    /* Run 10 steps, save restart, reload into fresh state, verify exact equality */
    st.nvt_mode = 1;
    for (int step = 0; step < 10; step++) {
        st.t = step * st.dt;
        integrator_step(&st);
    }
    const char *rpath = "/tmp/actn4_unit_restart.dat";
    CHECK(state_save_restart(&st, rpath) == 0, "state_save_restart");

    SimState st2;
    CHECK(state_init(&st2, &cfg) == 0, "state_init reload");
    CHECK(state_load_restart(&st2, rpath) == 0, "state_load_restart");
    CHECK_NEAR(st2.t, st.t, 0.0, "restart t exact");
    for (int p = 0; p < st.n_particles; p++) {
        CHECK_NEAR(st2.pos[p].x, st.pos[p].x, 0.0, "restart pos.x exact");
        CHECK_NEAR(st2.vel[p].y, st.vel[p].y, 0.0, "restart vel.y exact");
        CHECK_NEAR(st2.acc[p].z, st.acc[p].z, 0.0, "restart acc.z exact");
    }

    /* Verify size-mismatch guard rejects incompatible restart */
    SimConfig cfg_bad = cfg;
    cfg_bad.n_pol_actin = 9;
    SimState st_bad;
    CHECK(state_init(&st_bad, &cfg_bad) == 0, "state_init mismatch");
    CHECK(state_load_restart(&st_bad, rpath) != 0, "restart size mismatch must fail");

    unlink(rpath);
    state_free(&st_bad);
    state_free(&st2);
    state_free(&st);
    printf("  [PASS] test_config_and_restart\n");
}

int main(void) {
    printf("Running C unit tests...\n");
    test_vect3d();
    test_pbc_lees_edwards();
    test_potentials_finite_diff();
    test_rng_gaussian();
    test_config_and_restart();
    printf("All C unit tests PASSED.\n");
    return EXIT_SUCCESS;
}
