#ifndef ACTN4_INIT_H
#define ACTN4_INIT_H

#include "state.h"

/* Place non-overlapping actin filaments and cross-linkers, zero velocities/forces,
 * and build the initial spatial cell list. Returns 0 on success, -1 on failure. */
int init_system(SimState *st);

#endif /* ACTN4_INIT_H */
