#ifndef ACTN4_INTEGRATOR_H
#define ACTN4_INTEGRATOR_H

#include "state.h"

/* Advance system by one timestep dt using either BAOAB Langevin + SLLOD (default)
 * or legacy Velocity Verlet + Langevin force according to st->cfg.integrator_mode. */
void integrator_step(SimState *st);

#endif /* ACTN4_INTEGRATOR_H */
