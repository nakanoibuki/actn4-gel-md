#ifndef ACTN4_FORCES_H
#define ACTN4_FORCES_H

#include "state.h"

/* Compute all bonded (FENE + bending), nonbonded (WCA + cross-link), and optional
 * Langevin forces in a fused OpenMP parallel pass, updating virial_tensor (and
 * optionally kinetic_tensor, stress_tensor, E_kin, P_in, f_V_box). */
void forces_compute(SimState *st, int include_langevin, int compute_kinetic);

#endif /* ACTN4_FORCES_H */
