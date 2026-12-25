#include <math.h>
#include <omp.h>

#include "forces.h"
#include "integrator.h"
#include "pbc.h"
#include "potentials.h"

static void step_baoab(SimState *st) {
    const double dt = st->dt;
    const int nvt = st->nvt_mode;

    double dV = 0.0;
    if (nvt == 0) {
        dV = st->v_V_box * dt + 0.5 * st->a_V_box * dt * dt;
        pbc_update_box_geometry(st, st->V_box + dV);
    }

    const double half_dt       = 0.5 * dt;
    const double half_shear_dt = 0.5 * st->shear_rate * dt;
    const double half_box_scale = (nvt == 0) ? (0.5 * dV / (3.0 * st->V_box)) : 0.0;

    /* Fused B (half kick) -> A (half drift) -> O (exact OU thermostat) -> A (half drift) */
    #pragma omp parallel
    {
        for (int ityp = 0; ityp < NUM_TYPES; ityp++) {
            const double mass_p  = st->coef[ityp][ityp].mass;
            const double gamma_p = st->coef[ityp][ityp].zeta / mass_p;
            const double c1      = exp(-gamma_p * dt);
            const double c2      = sqrt((1.0 - c1 * c1) / (st->beta * mass_p));
            const int    nmon    = state_pol_nmon(st, ityp);

            #pragma omp for nowait
            for (int ipol = 0; ipol < st->n_pol[ityp]; ipol++) {
                const int base = state_pol_base(st, ityp, ipol);
                for (int imon = 0; imon < nmon; imon++) {
                    int pid = base + imon;
                    dblv3d ri = st->pos[pid];
                    dblv3d vi = st->vel[pid];
                    dblv3d ai = st->acc[pid];

                    /* B: half kick + SLLOD shear coupling */
                    double vy_b = vi.y + half_dt * ai.y;
                    double vz_b = vi.z + half_dt * ai.z;
                    double vx_b = vi.x + half_dt * ai.x - half_shear_dt * vi.y;
                    if (nvt == 0) {
                        vx_b -= vi.x * half_box_scale;
                        vy_b -= vi.y * half_box_scale;
                        vz_b -= vi.z * half_box_scale;
                    }

                    /* A: first half drift + SLLOD shear advection */
                    double rx1 = ri.x + half_dt * vx_b + half_shear_dt * ri.y;
                    double ry1 = ri.y + half_dt * vy_b;
                    double rz1 = ri.z + half_dt * vz_b;
                    if (nvt == 0) {
                        rx1 += ri.x * half_box_scale;
                        ry1 += ri.y * half_box_scale;
                        rz1 += ri.z * half_box_scale;
                    }

                    /* O: exact Ornstein-Uhlenbeck thermostat update */
                    dblv3d xi = rng_gauss3(&st->rng, ityp, ipol);
                    double vx_o = c1 * vx_b + c2 * xi.x;
                    double vy_o = c1 * vy_b + c2 * xi.y;
                    double vz_o = c1 * vz_b + c2 * xi.z;

                    /* A: second half drift + SLLOD shear advection */
                    double rx2 = rx1 + half_dt * vx_o + half_shear_dt * ry1;
                    double ry2 = ry1 + half_dt * vy_o;
                    double rz2 = rz1 + half_dt * vz_o;
                    if (nvt == 0) {
                        rx2 += rx1 * half_box_scale;
                        ry2 += ry1 * half_box_scale;
                        rz2 += rz1 * half_box_scale;
                    }

                    st->pos[pid] = (dblv3d){rx2, ry2, rz2};
                    st->vel[pid] = (dblv3d){vx_o, vy_o, vz_o};
                    pbc_wrap_particle(st, pid);
                }
            }
        }
    }

    pbc_rebuild_cell_list(st);
    forces_compute(st, 0, 0);

    /* Second B (half kick) */
    #pragma omp parallel
    {
        for (int ityp = 0; ityp < NUM_TYPES; ityp++) {
            const double inv_mass = 1.0 / st->coef[ityp][ityp].mass;
            const int    nmon     = state_pol_nmon(st, ityp);

            #pragma omp for nowait
            for (int ipol = 0; ipol < st->n_pol[ityp]; ipol++) {
                const int base = state_pol_base(st, ityp, ipol);
                for (int imon = 0; imon < nmon; imon++) {
                    int pid = base + imon;
                    dblv3d fi = st->force[pid];
                    dblv3d vi = st->vel[pid];

                    dblv3d an = {fi.x * inv_mass, fi.y * inv_mass, fi.z * inv_mass};
                    double vy_new = vi.y + half_dt * an.y;
                    double vz_new = vi.z + half_dt * an.z;
                    double vx_new = vi.x + half_dt * an.x - half_shear_dt * vy_new;
                    if (nvt == 0) {
                        vx_new -= vi.x * half_box_scale;
                        vy_new -= vi.y * half_box_scale;
                        vz_new -= vi.z * half_box_scale;
                    }

                    st->vel[pid] = (dblv3d){vx_new, vy_new, vz_new};
                    st->acc[pid] = an;
                }
            }
        }
    }

    /* Deterministic particle-order kinetic tensor / E_kin reduction */
    tensor33 total_kinetic = TENSOR33_ZERO;
    double   total_E_kin   = 0.0;
    const int n_all = st->n_particles;
    for (int p = 0; p < n_all; p++) {
        double mass_p = st->coef[st->p_typ[p]][st->p_typ[p]].mass;
        dblv3d vn = st->vel[p];
        total_kinetic.xx -= mass_p * vn.x * vn.x;
        total_kinetic.xy -= mass_p * vn.x * vn.y;
        total_kinetic.xz -= mass_p * vn.x * vn.z;
        total_kinetic.yx -= mass_p * vn.y * vn.x;
        total_kinetic.yy -= mass_p * vn.y * vn.y;
        total_kinetic.yz -= mass_p * vn.y * vn.z;
        total_kinetic.zx -= mass_p * vn.z * vn.x;
        total_kinetic.zy -= mass_p * vn.z * vn.y;
        total_kinetic.zz -= mass_p * vn.z * vn.z;
        total_E_kin += 0.5 * mass_p * vnorm2(vn);
    }

    st->E_kin          = total_E_kin;
    st->kinetic_tensor = tensor33_scale(1.0 / st->V_box, total_kinetic);
    st->stress_tensor  = tensor33_add(st->kinetic_tensor, st->virial_tensor);
    st->P_in           = -tensor33_trace(st->stress_tensor) / 3.0;
    st->f_V_box        = st->P_in - st->P_ext;

    if (nvt == 0) {
        double a_V_new = st->f_V_box / st->mass_V_box;
        st->v_V_box += 0.5 * (st->a_V_box + a_V_new) * dt;
        st->a_V_box  = a_V_new;
    }
}

static void step_legacy_vv(SimState *st) {
    const double dt  = st->dt;
    const int    nvt = st->nvt_mode;

    double dV = 0.0;
    if (nvt == 0) {
        dV = st->v_V_box * dt + 0.5 * st->a_V_box * dt * dt;
        pbc_update_box_geometry(st, st->V_box + dV);
    }

    const double half_dt2  = 0.5 * dt * dt;
    const double shear_dt  = st->shear_rate * dt;
    const double box_scale = (nvt == 0) ? (dV / (3.0 * st->V_box)) : 0.0;

    #pragma omp parallel
    {
        for (int ityp = 0; ityp < NUM_TYPES; ityp++) {
            const int nmon = state_pol_nmon(st, ityp);
            #pragma omp for nowait
            for (int ipol = 0; ipol < st->n_pol[ityp]; ipol++) {
                const int base = state_pol_base(st, ityp, ipol);
                for (int imon = 0; imon < nmon; imon++) {
                    int pid = base + imon;
                    dblv3d ri = st->pos[pid];
                    dblv3d vi = st->vel[pid];
                    dblv3d ai = st->acc[pid];

                    double dx = vi.x * dt + ai.x * half_dt2;
                    double dy = vi.y * dt + ai.y * half_dt2;
                    double dz = vi.z * dt + ai.z * half_dt2;
                    if (nvt == 0) {
                        dx += ri.x * box_scale;
                        dy += ri.y * box_scale;
                        dz += ri.z * box_scale;
                    }
                    dx += shear_dt * ri.y;

                    st->pos[pid] = (dblv3d){ri.x + dx, ri.y + dy, ri.z + dz};
                    pbc_wrap_particle(st, pid);
                }
            }
        }
    }

    pbc_rebuild_cell_list(st);
    forces_compute(st, 1, 1);

    double a_V_new = (nvt == 0) ? (st->f_V_box / st->mass_V_box) : 0.0;
    const double half_dt = 0.5 * dt;

    #pragma omp parallel
    {
        for (int ityp = 0; ityp < NUM_TYPES; ityp++) {
            const double inv_mass = 1.0 / st->coef[ityp][ityp].mass;
            const int    nmon     = state_pol_nmon(st, ityp);
            #pragma omp for nowait
            for (int ipol = 0; ipol < st->n_pol[ityp]; ipol++) {
                const int base = state_pol_base(st, ityp, ipol);
                for (int imon = 0; imon < nmon; imon++) {
                    int pid = base + imon;
                    dblv3d fi = st->force[pid];
                    dblv3d ai = st->acc[pid];
                    dblv3d vi = st->vel[pid];

                    dblv3d an = {fi.x * inv_mass, fi.y * inv_mass, fi.z * inv_mass};
                    double dvx = half_dt * (an.x + ai.x);
                    double dvy = half_dt * (an.y + ai.y);
                    double dvz = half_dt * (an.z + ai.z);
                    if (nvt == 0) {
                        dvx -= vi.x * box_scale;
                        dvy -= vi.y * box_scale;
                        dvz -= vi.z * box_scale;
                    }
                    dvx -= shear_dt * vi.y;

                    st->vel[pid] = (dblv3d){vi.x + dvx, vi.y + dvy, vi.z + dvz};
                    st->acc[pid] = an;
                }
            }
        }
    }

    if (nvt == 0) {
        st->v_V_box += 0.5 * (st->a_V_box + a_V_new) * dt;
        st->a_V_box  = a_V_new;
    }
}

void integrator_step(SimState *st) {
    if (st->cfg.integrator_mode == INTEGRATOR_BAOAB) {
        step_baoab(st);
    } else {
        step_legacy_vv(st);
    }
}
