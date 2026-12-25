#ifndef ACTN4_STATE_H
#define ACTN4_STATE_H

#include <stdint.h>
#include "vect3d.h"
#include "config.h"

typedef struct {
    uint64_t s[4];
    double spare;
    int has_spare;
} __attribute__((aligned(64))) PolymerRngState;

typedef struct {
    PolymerRngState *streams[NUM_TYPES];
    int n_pol[NUM_TYPES];
} SimRng;

typedef struct {
    SimConfig cfg;

    /* Composition */
    int n_pol[NUM_TYPES];
    int n_mon_per_pol[NUM_TYPES];
    int n_actin_beads;
    int n_particles;

    /* Pair interaction parameters */
    PairCoef coef[NUM_TYPES][NUM_TYPES];
    double epsilon_crosslink;
    double beta;

    /* Flat contiguous particle arrays (size = n_particles) */
    dblv3d   *pos;
    dblv3d   *vel;
    dblv3d   *acc;
    dblv3d   *force;
    tensor33 *virial_i;
    intv3d   *nu_box;
    intv3d   *cell;
    uint8_t  *p_typ;
    int      *p_pol;
    int      *p_mon;

    /* Linked-list spatial cell structure */
    int *cell_head;
    int *cell_next;
    int  cell_head_cap;

    /* Cross-linker bonded adjacency bitmask (monomer 0..18) */
    uint32_t cl_bond_mask[32];

    /* Simulation box & cell geometry */
    double boxlength;
    double boxhalf;
    double V_box;
    double v_V_box;
    double a_V_box;
    double f_V_box;
    double mass_V_box;
    double P_ext;
    double P_in;
    double cutoff_all;
    int    num_cells;
    double cell_length;

    /* Thermodynamics & stress */
    tensor33 virial_tensor;
    tensor33 kinetic_tensor;
    tensor33 stress_tensor;
    double   E_kin;

    /* Time & shear kinematics */
    double t;
    double dt;
    double t_tot;
    double annealing_time;
    double shear_amp;
    double shear_amp_production;
    double shear_freq;
    double shear_strain;
    double shear_rate;
    double shear_strain_0;
    int    nvt_mode;

    /* Thread-independent per-polymer Langevin RNG */
    SimRng rng;
} SimState;

static inline int state_pol_base(const SimState *st, int typ, int pol) {
    return (typ == TYPE_ACTIN)
         ? (pol * st->n_mon_per_pol[TYPE_ACTIN])
         : (st->n_actin_beads + pol * CL_N_MON);
}

static inline int state_pol_nmon(const SimState *st, int typ) {
    return st->n_mon_per_pol[typ];
}

static inline int state_cell_flat_idx(int cx, int cy, int cz, int ncells) {
    return (cx * ncells + cy) * ncells + cz;
}

int  state_init(SimState *st, const SimConfig *cfg);
void state_free(SimState *st);

#endif /* ACTN4_STATE_H */
