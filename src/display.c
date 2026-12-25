#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <stdio.h>
#include <unistd.h>

#include "display.h"
#include "lce.h"

typedef struct {
    int red;
    int green;
    int blue;
} RgbColor;

void display_init(const SimState *st) {
#ifndef NO_X11
    if (!st->cfg.enable_display) return;
    glce_init(1, 1);
#else
    (void)st;
#endif
}

void display_render(const SimState *st) {
#ifndef NO_X11
    if (!st->cfg.enable_display) return;

    const dblv3d r_half = {10.0, 10.0, 10.0};
    const double scale  = 20.0 / st->boxlength;
    printf("#Time: %.2f\n", st->t);

    glce_color(0, 0, 255);
    for (int ityp = 0; ityp < NUM_TYPES; ityp++) {
        const int np   = st->n_pol[ityp];
        const int nmon = state_pol_nmon(st, ityp);
        for (int ipol = 0; ipol < np; ipol++) {
            const int base = state_pol_base(st, ityp, ipol);
            const int blue = (np > 0) ? (int)floor(256.0 * pow((double)ipol / (double)np, 1.2)) : 0;
            for (int imon = 0; imon < nmon; imon++) {
                dblv3d pos = vdif(vscale(scale, st->pos[base + imon]), r_half);
                RgbColor rgb;
                if (ityp == TYPE_ACTIN) {
                    rgb = (RgbColor){255, 0, blue};
                } else if ((st->cfg.crosslink_site_mask >> imon) & 1u) {
                    rgb = (RgbColor){100, 100, blue};
                } else {
                    rgb = (RgbColor){0, 255, blue};
                }
                glce_color(rgb.red, rgb.green, rgb.blue);
                glce_sphere((float)pos.x, (float)pos.y, (float)pos.z, (float)(0.5 * scale));
            }
        }
    }

    glce_color(200, 100, 100);
    glce_cylinder(-10.0f, -10.0f, -10.0f,  10.0f, -10.0f, -10.0f, 0.1f);
    glce_color(100, 200, 100);
    glce_cylinder(-10.0f, -10.0f, -10.0f, -10.0f,  10.0f, -10.0f, 0.1f);
    glce_color(100, 100, 200);
    glce_cylinder(-10.0f, -10.0f, -10.0f, -10.0f, -10.0f,  10.0f, 0.1f);
    glce_display();
#else
    (void)st;
#endif
}

void display_close(const SimState *st) {
#ifndef NO_X11
    if (!st->cfg.enable_display) return;
    glce_end();
#else
    (void)st;
#endif
}

void display_dump_state(const SimState *st) {
    printf("Time: %.2f\n", st->t);
    for (int p = 0; p < st->n_particles; p++) {
        printf("Particle [%u][%d][%d]: Pos(%.2f, %.2f, %.2f) Vel(%.2f, %.2f, %.2f) Force(%.2f, %.2f, %.2f) Cell(%d,%d,%d)\n",
               (unsigned)st->p_typ[p], st->p_pol[p], st->p_mon[p],
               st->pos[p].x, st->pos[p].y, st->pos[p].z,
               st->vel[p].x, st->vel[p].y, st->vel[p].z,
               st->force[p].x, st->force[p].y, st->force[p].z,
               st->cell[p].x, st->cell[p].y, st->cell[p].z);
    }
}
