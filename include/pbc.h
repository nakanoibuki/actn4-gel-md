#ifndef ACTN4_PBC_H
#define ACTN4_PBC_H

#include "state.h"

static inline int pbc_mod(int a, int b) {
    int r = a % b;
    return (r < 0) ? (r + b) : r;
}

static inline dblv3d pbc_min_image(dblv3d r_j, dblv3d r_i,
                                   double boxlen, double inv_boxlen,
                                   double shear_box) {
    dblv3d dr = {
        r_j.x - r_i.x,
        r_j.y - r_i.y,
        r_j.z - r_i.z
    };
    dr.z -= boxlen * round(dr.z * inv_boxlen);
    double ny = round(dr.y * inv_boxlen);
    dr.y -= boxlen * ny;
    dr.x -= ny * shear_box;
    dr.x -= boxlen * round(dr.x * inv_boxlen);
    return dr;
}

static inline void pbc_wrap_particle(SimState *st, int pid) {
    const double L = st->boxlength;
    dblv3d *ri = &st->pos[pid];
    intv3d *nu = &st->nu_box[pid];

    if (!isfinite(ri->x) || !isfinite(ri->y) || !isfinite(ri->z)) {
        return;
    }

    double ny = floor(ri->y / L);
    nu->y += (int)ny;
    ri->y -= ny * L;

    /* Lees-Edwards x-shift on y-boundary wrap (peculiar velocity stays continuous) */
    if (ny != 0.0) {
        ri->x -= ny * st->shear_strain * L;
    }

    double nx = floor(ri->x / L);
    nu->x += (int)nx;
    ri->x -= nx * L;

    double nz = floor(ri->z / L);
    nu->z += (int)nz;
    ri->z -= nz * L;
}

void     pbc_update_box_geometry(SimState *st, double new_V_box);
void     pbc_rebuild_cell_list(SimState *st);
tensor33 pbc_random_rotation_matrix(void);

int state_save_restart(const SimState *st, const char *filename);
int state_load_restart(SimState *st, const char *filename);

#endif /* ACTN4_PBC_H */
