#ifndef ACTN4_PROTOCOL_H
#define ACTN4_PROTOCOL_H

#include <stdio.h>
#include "state.h"

typedef struct {
    FILE *stress_fp;
    FILE *traj_fp;
    int   traj_is_xyz;

    double t_relax_1;
    double t_relax_2;
    double t_relax_3;
    double t_pre_ramp_start;
    double t_stress_ramp_start;
    double t_stress_hold_start;

    int production_phase;
    int ruptured;

    double relax_sxy_sum;
    int    relax_sxy_count;
    double prod_sxy_sum;
    double prod_teff_sum;
    int    prod_count;
} ProtocolContext;

int  protocol_init(ProtocolContext *ctx, SimState *st);
/* Returns 1 to continue simulation, 0 if network ruptured (mode 3) */
int  protocol_update_shear(ProtocolContext *ctx, SimState *st, int step);
void protocol_record_after_step(ProtocolContext *ctx, const SimState *st, int step, int total_steps);
void protocol_finalize(ProtocolContext *ctx, const SimState *st);

#endif /* ACTN4_PROTOCOL_H */
