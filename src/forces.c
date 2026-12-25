#include <math.h>
#include <omp.h>

#include "forces.h"
#include "pbc.h"
#include "potentials.h"

typedef struct {
    const SimState *st;
    double sigma2[NUM_TYPES][NUM_TYPES];
    double wca_cut2[NUM_TYPES][NUM_TYPES];
    double wca_eps24[NUM_TYPES][NUM_TYPES];
    double attr_cut2;
    double attr_rc;
    double attr_req;
    double attr_4k;
    double boxlen;
    double inv_boxlen;
    double shear_box;
    int    ncells;
    int    x_shift;
    uint32_t cl_mask;
} NonbondContext;

static inline void accumulate_bend_triplet(SimState *st, int pi, int pj, int pk,
                                           double cos_theta0, double k_theta,
                                           double boxlen, double inv_boxlen,
                                           double shear_box) {
    dblv3d ri = st->pos[pi];
    dblv3d rj = st->pos[pj];
    dblv3d rk = st->pos[pk];

    dblv3d r_ij = pbc_min_image(rj, ri, boxlen, inv_boxlen, shear_box);
    dblv3d r_jk = pbc_min_image(rk, rj, boxlen, inv_boxlen, shear_box);
    dblv3d r_ki = pbc_min_image(ri, rk, boxlen, inv_boxlen, shear_box);

    double l_ij2 = vnorm2(r_ij);
    double l_jk2 = vnorm2(r_jk);
    double l_ki2 = vnorm2(r_ki);
    if (l_ij2 == 0.0 || l_jk2 == 0.0 || l_ki2 == 0.0) return;

    double inv_l_ij = 1.0 / sqrt(l_ij2);
    double inv_l_jk = 1.0 / sqrt(l_jk2);

    double dot_ij_jk = vdot(r_ij, r_jk);
    double cos_theta = -dot_ij_jk * (inv_l_ij * inv_l_jk);
    double dU = pot_bend_dU_dcostheta(cos_theta, cos_theta0, k_theta);

    double s_ij = -dU * (inv_l_jk - cos_theta * inv_l_ij) * inv_l_ij;
    dblv3d f_ij = {s_ij * r_ij.x, s_ij * r_ij.y, s_ij * r_ij.z};

    double s_jk = -dU * (inv_l_ij - cos_theta * inv_l_jk) * inv_l_jk;
    dblv3d f_jk = {s_jk * r_jk.x, s_jk * r_jk.y, s_jk * r_jk.z};

    double dU_base;
    if (cos_theta0 <= -0.999999) {
        dU_base = k_theta;
    } else {
        double cos_theta_base = (l_ij2 + l_jk2 - l_ki2) * (0.5 * inv_l_ij * inv_l_jk);
        dU_base = k_theta * (cos_theta_base - cos_theta0);
    }
    double s_ki = dU_base * (inv_l_ij * inv_l_jk);
    dblv3d f_ki = {s_ki * r_ki.x, s_ki * r_ki.y, s_ki * r_ki.z};

    tensor33 vir_ij = tensor33_outer(r_ij, f_ij);
    tensor33 vir_jk = tensor33_outer(r_jk, f_jk);
    tensor33 vir_ki = tensor33_outer(r_ki, f_ki);

    st->virial_i[pi] = tensor33_dif(st->virial_i[pi], tensor33_add(vir_ij, vir_ki));
    st->virial_i[pj] = tensor33_dif(st->virial_i[pj], tensor33_add(vir_ij, vir_jk));
    st->virial_i[pk] = tensor33_dif(st->virial_i[pk], tensor33_add(vir_ki, vir_jk));

    st->force[pi].x += f_ki.x - f_ij.x;
    st->force[pi].y += f_ki.y - f_ij.y;
    st->force[pi].z += f_ki.z - f_ij.z;

    st->force[pj].x += f_ij.x - f_jk.x;
    st->force[pj].y += f_ij.y - f_jk.y;
    st->force[pj].z += f_ij.z - f_jk.z;

    st->force[pk].x += f_jk.x - f_ki.x;
    st->force[pk].y += f_jk.y - f_ki.y;
    st->force[pk].z += f_jk.z - f_ki.z;
}

static inline void accumulate_nonbond_cell(
    const NonbondContext *nb,
    int ityp, int ipol, int imon, dblv3d r_i,
    uint32_t my_bond_mask, int i_is_cl,
    int cx, int cy, int cz,
    dblv3d *force_acc, tensor33 *virial_acc)
{
    const SimState *st = nb->st;
    int p = st->cell_head[state_cell_flat_idx(cx, cy, cz, nb->ncells)];
    if (p < 0) return;

    const dblv3d  *pos   = st->pos;
    const uint8_t *p_typ = st->p_typ;
    const int     *p_pol = st->p_pol;
    const int     *p_mon = st->p_mon;
    const int     *next  = st->cell_next;

    for (; p >= 0; p = next[p]) {
        int jtyp = (int)p_typ[p];
        int jpol = p_pol[p];
        int jmon = p_mon[p];

        if (jtyp == ityp && jpol == ipol) {
            if (jmon == imon) continue;
            if (ityp == TYPE_ACTIN) {
                int dm = imon - jmon;
                if (dm == 1 || dm == -1) continue;
            } else {
                if ((my_bond_mask >> jmon) & 1u) continue;
            }
        }

        dblv3d r_ij = pbc_min_image(pos[p], r_i, nb->boxlen, nb->inv_boxlen, nb->shear_box);
        double r2 = vnorm2(r_ij);
        if (r2 == 0.0) continue;

        double f_over_r;
        if (ityp != jtyp && ((ityp == TYPE_CROSSLINKER) ? i_is_cl : (int)((nb->cl_mask >> jmon) & 1u))) {
            f_over_r = pot_quad_force_over_r(r2, nb->attr_cut2, nb->attr_rc, nb->attr_req, nb->attr_4k);
        } else {
            f_over_r = pot_wca_force_over_r(r2, nb->sigma2[ityp][jtyp], nb->wca_cut2[ityp][jtyp], nb->wca_eps24[ityp][jtyp]);
        }

        if (f_over_r != 0.0) {
            double fx = f_over_r * r_ij.x;
            double fy = f_over_r * r_ij.y;
            double fz = f_over_r * r_ij.z;

            virial_acc->xx -= r_ij.x * fx;
            virial_acc->xy -= r_ij.x * fy;
            virial_acc->xz -= r_ij.x * fz;
            virial_acc->yx -= r_ij.y * fx;
            virial_acc->yy -= r_ij.y * fy;
            virial_acc->yz -= r_ij.y * fz;
            virial_acc->zx -= r_ij.z * fx;
            virial_acc->zy -= r_ij.z * fy;
            virial_acc->zz -= r_ij.z * fz;

            force_acc->x -= fx;
            force_acc->y -= fy;
            force_acc->z -= fz;
        }
    }
}

static inline void accumulate_nonbond_neighbors(
    const NonbondContext *nb,
    int ityp, int ipol, int imon, dblv3d r_i, intv3d nu,
    dblv3d *force_acc, tensor33 *virial_acc)
{
    const int nc = nb->ncells;
    const uint32_t my_bond_mask = (ityp == TYPE_CROSSLINKER) ? nb->st->cl_bond_mask[imon] : 0u;
    const int i_is_cl = (ityp == TYPE_CROSSLINKER) && (((nb->cl_mask >> imon) & 1u) != 0u);

    /* Non-boundary dy range (handles y=0, y=nc-1, and interior uniformly) */
    const int dy_min = (nu.y == 0) ? 0 : -1;
    const int dy_max = (nu.y == nc - 1) ? 0 : 1;

    for (int dx = -1; dx <= 1; dx++) {
        int cx = nu.x + dx;
        if (cx < 0) cx += nc; else if (cx >= nc) cx -= nc;
        for (int dy = dy_min; dy <= dy_max; dy++) {
            int cy = nu.y + dy;
            for (int dz = -1; dz <= 1; dz++) {
                int cz = nu.z + dz;
                if (cz < 0) cz += nc; else if (cz >= nc) cz -= nc;
                accumulate_nonbond_cell(nb, ityp, ipol, imon, r_i, my_bond_mask, i_is_cl,
                                        cx, cy, cz, force_acc, virial_acc);
            }
        }
    }

    /* Lees-Edwards shifted y-boundary slab (dx in [-2, 2] accounts for fractional cell shear) */
    if (nu.y == 0 || nu.y == nc - 1) {
        const int cy_wrap = (nu.y == 0) ? (nc - 1) : 0;
        const int shift   = (nu.y == 0) ? nb->x_shift : -nb->x_shift;
        for (int dx = -2; dx <= 2; dx++) {
            int cx = pbc_mod(nu.x + dx + shift, nc);
            for (int dz = -1; dz <= 1; dz++) {
                int cz = nu.z + dz;
                if (cz < 0) cz += nc; else if (cz >= nc) cz -= nc;
                accumulate_nonbond_cell(nb, ityp, ipol, imon, r_i, my_bond_mask, i_is_cl,
                                        cx, cy_wrap, cz, force_acc, virial_acc);
            }
        }
    }
}

void forces_compute(SimState *st, int include_langevin, int compute_kinetic) {
    static const int cl_bonds[CL_NUM_BONDS][2]     = CL_BONDED_PAIRS;
    static const int pi_h[CL_NUM_PI_H][3]          = CL_TRIPLETS_PI_H;
    static const int pi2_h[CL_NUM_PI2_H][3]        = CL_TRIPLETS_PI2_H;
    static const int pi_wy[CL_NUM_PI_WY][3]        = CL_TRIPLETS_PI_WY;
    static const int t2pi3_wy[CL_NUM_2PI3_WY][3]   = CL_TRIPLETS_2PI3_WY;

    const int is_h = (st->cfg.crosslink_form == CL_FORM_H);
    const int (*theta_pi)[3]  = is_h ? pi_h   : pi_wy;
    const int (*theta_alt)[3] = is_h ? pi2_h  : t2pi3_wy;
    const int n_theta_pi      = is_h ? CL_NUM_PI_H  : CL_NUM_PI_WY;
    const int n_theta_alt     = is_h ? CL_NUM_PI2_H : CL_NUM_2PI3_WY;
    const double cos_alt      = is_h ? 0.0 : -0.5;

    NonbondContext nb;
    nb.st         = st;
    nb.boxlen     = st->boxlength;
    nb.inv_boxlen = 1.0 / st->boxlength;
    nb.shear_box  = st->shear_strain * st->boxlength;
    nb.ncells     = st->num_cells;
    nb.x_shift    = (int)round(st->shear_strain * st->num_cells);
    nb.cl_mask    = st->cfg.crosslink_site_mask;

    const double wca_factor = pow(2.0, 1.0 / 6.0);
    for (int it = 0; it < NUM_TYPES; it++) {
        for (int jt = 0; jt < NUM_TYPES; jt++) {
            double sig = st->coef[it][jt].sigma;
            double eps = (it == jt) ? st->coef[it][jt].epsilon : st->coef[0][1].epsilon;
            double wcut = sig * wca_factor;
            nb.sigma2[it][jt]    = sig * sig;
            nb.wca_cut2[it][jt]  = wcut * wcut;
            nb.wca_eps24[it][jt] = 24.0 * fabs(eps);
        }
    }

    const double attr_sig = st->coef[0][1].sigma;
    const double attr_cut = st->coef[0][1].cutoff;
    nb.attr_cut2 = attr_cut * attr_cut;
    nb.attr_req  = attr_sig;
    nb.attr_rc   = 1.5 * attr_sig;
    const double dr_eq_c = nb.attr_rc - nb.attr_req;
    nb.attr_4k   = 4.0 * (3.0 * st->epsilon_crosslink / (dr_eq_c * dr_eq_c * dr_eq_c * dr_eq_c));

    st->virial_tensor = TENSOR33_ZERO;
    if (compute_kinetic) {
        st->E_kin          = 0.0;
        st->kinetic_tensor = TENSOR33_ZERO;
        st->stress_tensor  = TENSOR33_ZERO;
    }

    #pragma omp parallel
    {
        for (int ityp = 0; ityp < NUM_TYPES; ityp++) {
            const double zeta_p    = st->coef[ityp][ityp].zeta;
            const double fl_str    = st->coef[ityp][ityp].fluct_strength;
            const double k_bond    = st->coef[ityp][ityp].k;
            const double a_bond    = st->coef[ityp][ityp].sigma;
            const double k_theta_p = st->coef[ityp][ityp].k_theta;
            const int    nmon      = state_pol_nmon(st, ityp);

            #pragma omp for nowait
            for (int ipol = 0; ipol < st->n_pol[ityp]; ipol++) {
                const int base = state_pol_base(st, ityp, ipol);

                /* 1. Initialize virial and forces (optional legacy Langevin terms) */
                if (include_langevin) {
                    for (int imon = 0; imon < nmon; imon++) {
                        int pid = base + imon;
                        st->virial_i[pid] = TENSOR33_ZERO;
                        dblv3d g  = rng_gauss3(&st->rng, ityp, ipol);
                        dblv3d vp = st->vel[pid];
                        st->force[pid].x = fl_str * g.x - zeta_p * vp.x;
                        st->force[pid].y = fl_str * g.y - zeta_p * vp.y;
                        st->force[pid].z = fl_str * g.z - zeta_p * vp.z;
                    }
                } else {
                    for (int imon = 0; imon < nmon; imon++) {
                        int pid = base + imon;
                        st->virial_i[pid] = TENSOR33_ZERO;
                        st->force[pid]    = DBLV3D_ZERO;
                    }
                }

                /* 2. Bonded FENE forces */
                if (ityp == TYPE_ACTIN) {
                    for (int imon = 0; imon < nmon - 1; imon++) {
                        int p0 = base + imon;
                        int p1 = p0 + 1;
                        dblv3d r_ij = pbc_min_image(st->pos[p1], st->pos[p0], nb.boxlen, nb.inv_boxlen, nb.shear_box);
                        double l2 = vnorm2(r_ij);
                        if (l2 > 0.0) {
                            double l = sqrt(l2);
                            double s = pot_fene_force(k_bond, l, a_bond) / l;
                            dblv3d f_ij = {s * r_ij.x, s * r_ij.y, s * r_ij.z};
                            tensor33 vij = tensor33_outer(r_ij, f_ij);
                            st->virial_i[p0] = tensor33_dif(st->virial_i[p0], vij);
                            st->virial_i[p1] = tensor33_dif(st->virial_i[p1], vij);
                            st->force[p0].x -= f_ij.x; st->force[p0].y -= f_ij.y; st->force[p0].z -= f_ij.z;
                            st->force[p1].x += f_ij.x; st->force[p1].y += f_ij.y; st->force[p1].z += f_ij.z;
                        }
                    }
                } else {
                    for (int n = 0; n < CL_NUM_BONDS; n++) {
                        int p0 = base + cl_bonds[n][0];
                        int p1 = base + cl_bonds[n][1];
                        dblv3d r_ij = pbc_min_image(st->pos[p1], st->pos[p0], nb.boxlen, nb.inv_boxlen, nb.shear_box);
                        double l2 = vnorm2(r_ij);
                        if (l2 > 0.0) {
                            double l = sqrt(l2);
                            double s = pot_fene_force(k_bond, l, a_bond) / l;
                            dblv3d f_ij = {s * r_ij.x, s * r_ij.y, s * r_ij.z};
                            tensor33 vij = tensor33_outer(r_ij, f_ij);
                            st->virial_i[p0] = tensor33_dif(st->virial_i[p0], vij);
                            st->virial_i[p1] = tensor33_dif(st->virial_i[p1], vij);
                            st->force[p0].x -= f_ij.x; st->force[p0].y -= f_ij.y; st->force[p0].z -= f_ij.z;
                            st->force[p1].x += f_ij.x; st->force[p1].y += f_ij.y; st->force[p1].z += f_ij.z;
                        }
                    }
                }

                /* 3. Bending forces (WLC for straight, harmonic in cos_theta for bent) */
                if (ityp == TYPE_ACTIN) {
                    for (int imon = 1; imon < nmon - 1; imon++) {
                        accumulate_bend_triplet(st, base + imon - 1, base + imon, base + imon + 1,
                                                -1.0, k_theta_p, nb.boxlen, nb.inv_boxlen, nb.shear_box);
                    }
                } else {
                    for (int n = 0; n < n_theta_pi; n++) {
                        accumulate_bend_triplet(st,
                                                base + theta_pi[n][0],
                                                base + theta_pi[n][1],
                                                base + theta_pi[n][2],
                                                -1.0, k_theta_p, nb.boxlen, nb.inv_boxlen, nb.shear_box);
                    }
                    for (int n = 0; n < n_theta_alt; n++) {
                        accumulate_bend_triplet(st,
                                                base + theta_alt[n][0],
                                                base + theta_alt[n][1],
                                                base + theta_alt[n][2],
                                                cos_alt, k_theta_p, nb.boxlen, nb.inv_boxlen, nb.shear_box);
                    }
                }

                /* 4. Nonbonded linked-list cell traversal */
                for (int imon = 0; imon < nmon; imon++) {
                    int pid = base + imon;
                    dblv3d force_nb = DBLV3D_ZERO;
                    tensor33 vir_i  = st->virial_i[pid];

                    accumulate_nonbond_neighbors(&nb, ityp, ipol, imon,
                                                 st->pos[pid], st->cell[pid],
                                                 &force_nb, &vir_i);

                    st->force[pid].x += force_nb.x;
                    st->force[pid].y += force_nb.y;
                    st->force[pid].z += force_nb.z;
                    st->virial_i[pid] = vir_i;
                }
            }
        }
    }

    /* Deterministic particle-order reduction (bit-exact across any OMP_NUM_THREADS, including Mode 3) */
    tensor33 total_virial  = TENSOR33_ZERO;
    tensor33 total_kinetic = TENSOR33_ZERO;
    double   total_E_kin   = 0.0;
    const int n_all = st->n_particles;
    for (int p = 0; p < n_all; p++) {
        total_virial = tensor33_add(total_virial, st->virial_i[p]);
    }
    st->virial_tensor = tensor33_scale(0.5 / st->V_box, total_virial);

    if (compute_kinetic) {
        for (int p = 0; p < n_all; p++) {
            double mass_p = st->coef[st->p_typ[p]][st->p_typ[p]].mass;
            dblv3d vp = st->vel[p];
            total_kinetic.xx -= mass_p * vp.x * vp.x;
            total_kinetic.xy -= mass_p * vp.x * vp.y;
            total_kinetic.xz -= mass_p * vp.x * vp.z;
            total_kinetic.yx -= mass_p * vp.y * vp.x;
            total_kinetic.yy -= mass_p * vp.y * vp.y;
            total_kinetic.yz -= mass_p * vp.y * vp.z;
            total_kinetic.zx -= mass_p * vp.z * vp.x;
            total_kinetic.zy -= mass_p * vp.z * vp.y;
            total_kinetic.zz -= mass_p * vp.z * vp.z;
            total_E_kin += 0.5 * mass_p * vnorm2(vp);
        }
        st->E_kin          = total_E_kin;
        st->kinetic_tensor = tensor33_scale(1.0 / st->V_box, total_kinetic);
        st->stress_tensor  = tensor33_add(st->kinetic_tensor, st->virial_tensor);
        st->P_in           = -tensor33_trace(st->stress_tensor) / 3.0;
        st->f_V_box        = st->P_in - st->P_ext;
    }
}
