#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "init.h"
#include "lce.h"
#include "pbc.h"

static inline double dist2_pbc_zero_shear(dblv3d a, dblv3d b, double L, double invL) {
    double dx = b.x - a.x; dx -= L * round(dx * invL);
    double dy = b.y - a.y; dy -= L * round(dy * invL);
    double dz = b.z - a.z; dz -= L * round(dz * invL);
    return dx * dx + dy * dy + dz * dz;
}

static int check_collision_cell_list(const SimState *st, dblv3d ri,
                                     double L, double invL, double inv_cl,
                                     int nc, double min_r2) {
    int cx0 = (int)(ri.x * inv_cl);
    int cy0 = (int)(ri.y * inv_cl);
    int cz0 = (int)(ri.z * inv_cl);
    if (cx0 < 0) cx0 = 0; else if (cx0 >= nc) cx0 = nc - 1;
    if (cy0 < 0) cy0 = 0; else if (cy0 >= nc) cy0 = nc - 1;
    if (cz0 < 0) cz0 = 0; else if (cz0 >= nc) cz0 = nc - 1;

    for (int dx = -1; dx <= 1; dx++) {
        int cx = cx0 + dx;
        if (cx < 0) cx += nc; else if (cx >= nc) cx -= nc;
        for (int dy = -1; dy <= 1; dy++) {
            int cy = cy0 + dy;
            if (cy < 0) cy += nc; else if (cy >= nc) cy -= nc;
            for (int dz = -1; dz <= 1; dz++) {
                int cz = cz0 + dz;
                if (cz < 0) cz += nc; else if (cz >= nc) cz -= nc;
                int p = st->cell_head[state_cell_flat_idx(cx, cy, cz, nc)];
                while (p >= 0) {
                    if (dist2_pbc_zero_shear(ri, st->pos[p], L, invL) < min_r2) {
                        return 1;
                    }
                    p = st->cell_next[p];
                }
            }
        }
    }
    return 0;
}

static void insert_polymer_into_cell_list(SimState *st, int ityp, int ipol,
                                          double inv_cl, int nc) {
    int base = state_pol_base(st, ityp, ipol);
    int nm   = state_pol_nmon(st, ityp);
    for (int imon = 0; imon < nm; imon++) {
        int pid = base + imon;
        dblv3d ri = st->pos[pid];
        int cx = (int)(ri.x * inv_cl);
        int cy = (int)(ri.y * inv_cl);
        int cz = (int)(ri.z * inv_cl);
        if (cx < 0) cx = 0; else if (cx >= nc) cx = nc - 1;
        if (cy < 0) cy = 0; else if (cy >= nc) cy = nc - 1;
        if (cz < 0) cz = 0; else if (cz >= nc) cz = nc - 1;
        int cid = state_cell_flat_idx(cx, cy, cz, nc);
        st->cell_next[pid] = st->cell_head[cid];
        st->cell_head[cid] = pid;
    }
}

static void build_crosslinker_mold(dblv3d mold[CL_N_MON], CrosslinkForm form, double sigma) {
    if (form == CL_FORM_H) {
        for (int n = 0; n < 7; n++) {
            mold[n] = (dblv3d){(double)n * sigma, 0.0, 0.0};
        }
        for (int n = 7; n < 12; n++) {
            mold[n] = (dblv3d){3.0 * sigma, (double)(n - 6) * sigma, 0.0};
        }
        for (int n = 12; n <= 18; n++) {
            mold[n] = (dblv3d){(double)(n - 12) * sigma, 6.0 * sigma, 0.0};
        }
    } else {
        const double s3_2 = sqrt(3.0) * 0.5;
        for (int n = 0; n < 4; n++) {
            mold[n] = (dblv3d){(double)(n - 3) * s3_2 * sigma, (-(double)(n - 3) * 0.5 + 3.0) * sigma, 0.0};
        }
        for (int n = 4; n < 7; n++) {
            mold[n] = (dblv3d){(double)(n - 3) * s3_2 * sigma, ((double)(n - 3) * 0.5 + 3.0) * sigma, 0.0};
        }
        for (int n = 7; n < 12; n++) {
            mold[n] = (dblv3d){0.0, -(double)(n - 9) * sigma, 0.0};
        }
        for (int n = 12; n < 16; n++) {
            mold[n] = (dblv3d){(double)(n - 15) * s3_2 * sigma, ((double)(n - 15) * 0.5 - 3.0) * sigma, 0.0};
        }
        for (int n = 16; n < 19; n++) {
            mold[n] = (dblv3d){(double)(n - 15) * s3_2 * sigma, (-(double)(n - 15) * 0.5 - 3.0) * sigma, 0.0};
        }
    }
}

int init_system(SimState *st) {
    const double L      = st->boxlength;
    const double invL   = 1.0 / L;
    const double inv_cl = 1.0 / st->cell_length;
    const int    nc     = st->num_cells;
    const double min_r2 = 1.15; /* r > 1.07 sigma: avoids WCA blowup while allowing dense packing */
    const int    max_tries = 100000;

    int max_nm = st->n_mon_per_pol[TYPE_ACTIN];
    if (CL_N_MON > max_nm) max_nm = CL_N_MON;

    dblv3d *mold     = (dblv3d *)malloc((size_t)max_nm * sizeof(dblv3d));
    dblv3d *cand_pos = (dblv3d *)malloc((size_t)max_nm * sizeof(dblv3d));
    if (!mold || !cand_pos) {
        free(mold);
        free(cand_pos);
        fprintf(stderr, "Error: out of memory in init_system.\n");
        return -1;
    }

    memset(st->cell_head, -1, (size_t)(nc * nc * nc) * sizeof(int));

    /* 1. Place straight actin filaments (arbitrary length, PBC self-overlap guarded) */
    const int nm_a = st->n_mon_per_pol[TYPE_ACTIN];
    const double sig_a = st->coef[0][0].sigma;
    for (int n = 0; n < nm_a; n++) {
        mold[n] = (dblv3d){(double)n * sig_a, 0.0, 0.0};
    }

    for (int ipol = 0; ipol < st->n_pol[TYPE_ACTIN]; ipol++) {
        int placed = 0;
        int tries = 0;
        while (!placed) {
            if (++tries > max_tries) {
                fprintf(stderr, "Error: failed to place actin polymer %d (L=%.2f, N_mon=%d too dense)\n",
                        ipol, L, nm_a);
                free(mold);
                free(cand_pos);
                return -1;
            }
            double cur_min_r2 = (tries > 20000) ? 1.02 : min_r2;
            placed = 1;
            tensor33 rot = pbc_random_rotation_matrix();
            dblv3d slide = {nlce_random() * L, nlce_random() * L, nlce_random() * L};

            for (int imon = 0; imon < nm_a && placed; imon++) {
                dblv3d pos = vsum(tensor33_vect3(rot, mold[imon]), slide);
                pos.x -= floor(pos.x * invL) * L;
                pos.y -= floor(pos.y * invL) * L;
                pos.z -= floor(pos.z * invL) * L;
                cand_pos[imon] = pos;

                if (nm_a >= (int)L) {
                    for (int prev = 0; prev < imon - 1; prev++) {
                        if (dist2_pbc_zero_shear(pos, cand_pos[prev], L, invL) < cur_min_r2) {
                            placed = 0;
                            break;
                        }
                    }
                }
                if (placed && check_collision_cell_list(st, pos, L, invL, inv_cl, nc, cur_min_r2)) {
                    placed = 0;
                }
            }
            if (placed) {
                int base = state_pol_base(st, TYPE_ACTIN, ipol);
                for (int imon = 0; imon < nm_a; imon++) {
                    st->pos[base + imon] = cand_pos[imon];
                }
                insert_polymer_into_cell_list(st, TYPE_ACTIN, ipol, inv_cl, nc);
            }
        }
    }

    /* 2. Place cross-linkers (WY_FORM or H_FORM) */
    build_crosslinker_mold(mold, st->cfg.crosslink_form, st->coef[1][1].sigma);

    for (int ipol = 0; ipol < st->n_pol[TYPE_CROSSLINKER]; ipol++) {
        int placed = 0;
        int tries = 0;
        while (!placed) {
            if (++tries > max_tries) {
                fprintf(stderr, "Error: failed to place cross-linker %d (boxlength=%.2f too dense)\n",
                        ipol, L);
                free(mold);
                free(cand_pos);
                return -1;
            }
            placed = 1;
            tensor33 rot = pbc_random_rotation_matrix();
            dblv3d slide = {nlce_random() * L, nlce_random() * L, nlce_random() * L};

            for (int imon = 0; imon < CL_N_MON && placed; imon++) {
                dblv3d pos = vsum(tensor33_vect3(rot, mold[imon]), slide);
                pos.x -= floor(pos.x * invL) * L;
                pos.y -= floor(pos.y * invL) * L;
                pos.z -= floor(pos.z * invL) * L;
                cand_pos[imon] = pos;
                if (check_collision_cell_list(st, pos, L, invL, inv_cl, nc, min_r2)) {
                    placed = 0;
                }
            }
            if (placed) {
                int base = state_pol_base(st, TYPE_CROSSLINKER, ipol);
                for (int imon = 0; imon < CL_N_MON; imon++) {
                    st->pos[base + imon] = cand_pos[imon];
                }
                insert_polymer_into_cell_list(st, TYPE_CROSSLINKER, ipol, inv_cl, nc);
            }
        }
    }

    free(mold);
    free(cand_pos);

    /* 3. Zero dynamical vectors and build final cell list */
    memset(st->vel,    0, (size_t)st->n_particles * sizeof(dblv3d));
    memset(st->acc,    0, (size_t)st->n_particles * sizeof(dblv3d));
    memset(st->force,  0, (size_t)st->n_particles * sizeof(dblv3d));
    memset(st->nu_box, 0, (size_t)st->n_particles * sizeof(intv3d));

    pbc_rebuild_cell_list(st);
    return 0;
}
