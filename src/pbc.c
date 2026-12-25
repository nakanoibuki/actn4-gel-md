#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "lce.h"
#include "pbc.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

typedef struct {
    char     magic[8];      /* "POLSYS02" */
    int32_t  version;       /* 2 */
    int32_t  n_typ;
    int32_t  n_pol[NUM_TYPES];
    int32_t  n_mon_actin;
    int32_t  n_mon_cl;
    int32_t  n_mon_all;
    int32_t  crosslink_form;
    uint32_t crosslink_site_mask;
    double   t;
    double   V_box;
    double   boxlength;
    double   boxhalf;
    int32_t  num_cells;
    double   cell_length;
    double   v_V_box;
    double   a_V_box;
} RestartHeaderV2;

void pbc_update_box_geometry(SimState *st, double new_V_box) {
    st->V_box     = new_V_box;
    st->boxlength = pow(st->V_box, 1.0 / 3.0);
    st->boxhalf   = st->boxlength * 0.5;
    st->num_cells = (int)floor(st->boxlength / st->cutoff_all);
    if (st->num_cells > NUM_CELLS_MAX) st->num_cells = NUM_CELLS_MAX;
    if (st->num_cells < 3) st->num_cells = 3;
    st->cell_length = st->boxlength / st->num_cells;
}

void pbc_rebuild_cell_list(SimState *st) {
    const int nc = st->num_cells;
    const int total_cells = nc * nc * nc;
    memset(st->cell_head, -1, (size_t)total_cells * sizeof(int));

    const double inv_cl = 1.0 / st->cell_length;
    const int n_all = st->n_particles;
    for (int p = 0; p < n_all; p++) {
        dblv3d ri = st->pos[p];
        int cx = isfinite(ri.x) ? (int)(ri.x * inv_cl) : 0;
        int cy = isfinite(ri.y) ? (int)(ri.y * inv_cl) : 0;
        int cz = isfinite(ri.z) ? (int)(ri.z * inv_cl) : 0;
        if (cx < 0) cx = 0; else if (cx >= nc) cx = nc - 1;
        if (cy < 0) cy = 0; else if (cy >= nc) cy = nc - 1;
        if (cz < 0) cz = 0; else if (cz >= nc) cz = nc - 1;
        st->cell[p] = (intv3d){cx, cy, cz};
        int cid = state_cell_flat_idx(cx, cy, cz, nc);
        st->cell_next[p] = st->cell_head[cid];
        st->cell_head[cid] = p;
    }
}

tensor33 pbc_random_rotation_matrix(void) {
    double u1 = nlce_random();
    double u2 = nlce_random();
    double u3 = nlce_random();

    double q0 = sqrt(1.0 - u1) * sin(2.0 * M_PI * u2);
    double q1 = sqrt(1.0 - u1) * cos(2.0 * M_PI * u2);
    double q2 = sqrt(u1)       * sin(2.0 * M_PI * u3);
    double q3 = sqrt(u1)       * cos(2.0 * M_PI * u3);

    tensor33 rot;
    rot.xx = 1.0 - 2.0 * (q2 * q2 + q3 * q3);
    rot.xy = 2.0 * (q1 * q2 - q0 * q3);
    rot.xz = 2.0 * (q1 * q3 + q0 * q2);

    rot.yx = 2.0 * (q1 * q2 + q0 * q3);
    rot.yy = 1.0 - 2.0 * (q1 * q1 + q3 * q3);
    rot.yz = 2.0 * (q2 * q3 - q0 * q1);

    rot.zx = 2.0 * (q1 * q3 - q0 * q2);
    rot.zy = 2.0 * (q2 * q3 + q0 * q1);
    rot.zz = 1.0 - 2.0 * (q1 * q1 + q2 * q2);
    return rot;
}

int state_save_restart(const SimState *st, const char *filename) {
    FILE *fp = fopen(filename, "wb");
    if (!fp) {
        perror("Error opening file for saving state");
        return -1;
    }

    RestartHeaderV2 hdr;
    memset(&hdr, 0, sizeof(hdr));
    memcpy(hdr.magic, "POLSYS02", 8);
    hdr.version             = 2;
    hdr.n_typ               = NUM_TYPES;
    hdr.n_pol[0]            = st->n_pol[0];
    hdr.n_pol[1]            = st->n_pol[1];
    hdr.n_mon_actin         = st->n_mon_per_pol[TYPE_ACTIN];
    hdr.n_mon_cl            = st->n_mon_per_pol[TYPE_CROSSLINKER];
    hdr.n_mon_all           = st->n_particles;
    hdr.crosslink_form      = (int32_t)st->cfg.crosslink_form;
    hdr.crosslink_site_mask = st->cfg.crosslink_site_mask;
    hdr.t                   = st->t;
    hdr.V_box               = st->V_box;
    hdr.boxlength           = st->boxlength;
    hdr.boxhalf             = st->boxhalf;
    hdr.num_cells           = st->num_cells;
    hdr.cell_length         = st->cell_length;
    hdr.v_V_box             = st->v_V_box;
    hdr.a_V_box             = st->a_V_box;

    if (fwrite(&hdr, sizeof(hdr), 1, fp) != 1) {
        perror("Error writing restart header");
        fclose(fp);
        return -1;
    }

    for (int p = 0; p < st->n_particles; p++) {
        if (fwrite(&st->pos[p], sizeof(dblv3d), 1, fp) != 1 ||
            fwrite(&st->vel[p], sizeof(dblv3d), 1, fp) != 1 ||
            fwrite(&st->acc[p], sizeof(dblv3d), 1, fp) != 1 ||
            fwrite(&st->nu_box[p], sizeof(intv3d), 1, fp) != 1) {
            perror("Error writing restart particle data");
            fclose(fp);
            return -1;
        }
    }

    fclose(fp);
    printf("--- System state saved to %s at t=%.4f (v2 compact, %d particles) ---\n",
           filename, st->t, st->n_particles);
    return 0;
}

int state_load_restart(SimState *st, const char *filename) {
    FILE *fp = fopen(filename, "rb");
    if (!fp) {
        perror("Error opening file for loading state");
        return -1;
    }

    RestartHeaderV2 hdr;
    if (fread(&hdr, sizeof(hdr), 1, fp) != 1 ||
        memcmp(hdr.magic, "POLSYS02", 8) != 0 ||
        hdr.version != 2) {
        fprintf(stderr, "Error: %s is not a valid POLSYS02 restart file (old format or corrupted).\n", filename);
        fprintf(stderr, "Remove %s or pass -R to start a fresh simulation.\n", filename);
        fclose(fp);
        return -1;
    }

    if (hdr.n_typ != NUM_TYPES ||
        hdr.n_pol[0] != st->n_pol[0] ||
        hdr.n_pol[1] != st->n_pol[1] ||
        hdr.n_mon_actin != st->n_mon_per_pol[TYPE_ACTIN] ||
        hdr.n_mon_all != st->n_particles) {
        fprintf(stderr, "Error: %s system size mismatch (file: A=%d x %d, C=%d, N=%d; current: A=%d x %d, C=%d, N=%d).\n",
                filename, hdr.n_pol[0], hdr.n_mon_actin, hdr.n_pol[1], hdr.n_mon_all,
                st->n_pol[0], st->n_mon_per_pol[TYPE_ACTIN], st->n_pol[1], st->n_particles);
        fprintf(stderr, "Remove %s or pass -R to start a fresh simulation.\n", filename);
        fclose(fp);
        return -1;
    }

    st->t           = hdr.t;
    st->V_box       = hdr.V_box;
    st->boxlength   = hdr.boxlength;
    st->boxhalf     = hdr.boxhalf;
    st->num_cells   = hdr.num_cells;
    st->cell_length = hdr.cell_length;
    st->v_V_box     = hdr.v_V_box;
    st->a_V_box     = hdr.a_V_box;

    for (int p = 0; p < st->n_particles; p++) {
        if (fread(&st->pos[p], sizeof(dblv3d), 1, fp) != 1 ||
            fread(&st->vel[p], sizeof(dblv3d), 1, fp) != 1 ||
            fread(&st->acc[p], sizeof(dblv3d), 1, fp) != 1 ||
            fread(&st->nu_box[p], sizeof(intv3d), 1, fp) != 1) {
            fprintf(stderr, "Error: truncated restart file %s at particle %d.\n", filename, p);
            fclose(fp);
            return -1;
        }
    }

    fclose(fp);
    pbc_rebuild_cell_list(st);
    printf("--- System state loaded from %s at t=%.4f (v2 compact, %d particles) ---\n",
           filename, st->t, st->n_particles);
    return 0;
}
