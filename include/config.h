#ifndef ACTN4_CONFIG_H
#define ACTN4_CONFIG_H

#include <stdint.h>

#define NUM_TYPES              2
#define TYPE_ACTIN             0
#define TYPE_CROSSLINKER       1
#define CL_N_MON               19
#define NUM_CELLS_MAX          100
#define DEFAULT_DISPLAY_INT    10
#define LEGACY_RNG_POL_STRIDE  1000

/* Cross-linker 19-bead bonded topology (18 FENE bonds) */
#define CL_NUM_BONDS 18
#define CL_BONDED_PAIRS { \
    {0,1},{1,2},{2,3},{3,4},{4,5},{5,6}, \
    {7,8},{8,9},{9,10},{10,11}, \
    {12,13},{13,14},{14,15},{15,16},{16,17},{17,18}, \
    {3,7},{11,15} \
}

/* H_FORM bending triplets: 15 straight (pi) + 4 right-angle (pi/2) */
#define CL_NUM_PI_H   15
#define CL_TRIPLETS_PI_H { \
    {0,1,2},{1,2,3},{2,3,4},{3,4,5},{4,5,6}, \
    {7,8,9},{8,9,10},{9,10,11}, \
    {12,13,14},{13,14,15},{14,15,16},{15,16,17},{16,17,18}, \
    {3,7,8},{10,11,15} \
}
#define CL_NUM_PI2_H  4
#define CL_TRIPLETS_PI2_H { \
    {2,3,7},{4,3,7},{11,15,14},{11,15,16} \
}

/* WY_FORM bending triplets: 13 straight (pi) + 6 120-deg (2*pi/3) */
#define CL_NUM_PI_WY  13
#define CL_TRIPLETS_PI_WY { \
    {0,1,2},{1,2,3},{3,4,5},{4,5,6}, \
    {7,8,9},{8,9,10},{9,10,11}, \
    {12,13,14},{13,14,15},{15,16,17},{16,17,18}, \
    {3,7,8},{10,11,15} \
}
#define CL_NUM_2PI3_WY 6
#define CL_TRIPLETS_2PI3_WY { \
    {2,3,4},{2,3,7},{4,3,7},{11,15,14},{11,15,16},{14,15,16} \
}

typedef enum {
    SIM_MODE_RELAX_OSC    = 0,  /* 4-phase relax + oscillatory shear */
    SIM_MODE_RAMP         = 1,  /* Zero-shear relax + constant-rate shear ramp */
    SIM_MODE_PRESTRAIN    = 2,  /* Fast prestrain ramp + small oscillatory shear */
    SIM_MODE_STRESS_CTRL  = 3   /* Stress-controlled prestress + oscillatory stress */
} SimMode;

typedef enum {
    INTEGRATOR_LEGACY_VV = 0,   /* Legacy Velocity Verlet + Langevin force */
    INTEGRATOR_BAOAB     = 1    /* Symmetric SLLOD + BAOAB Langevin (default) */
} IntegratorMode;

typedef enum {
    CL_FORM_WY = 0,             /* 120-deg V-cleft arms (closed-conformation geometry) */
    CL_FORM_H  = 1              /* 180-deg collinear arms (open-conformation geometry, default) */
} CrosslinkForm;

typedef enum {
    SITE_PRESET_ALL6    = 0,    /* {0, 3, 6, 12, 15, 18} */
    SITE_PRESET_OUTER4  = 1,    /* {0, 6, 12, 18} */
    SITE_PRESET_CENTER2 = 2,    /* {3, 15} */
    SITE_PRESET_PAIR2   = 3     /* {0, 12} */
} SitePreset;

typedef struct {
    double sigma;
    double epsilon;
    double mass;
    double k;
    double k_theta;
    double zeta;
    double cutoff;
    double fluct_strength;
} PairCoef;

typedef struct {
    /* Physical & system-size parameters */
    double k_theta;
    double epsilon_crosslink;
    double boxlength;
    double t_tot;
    double dt;
    double shear_strain_0;      /* Baseline prestrain (modes 0-2) or target prestress (mode 3) */
    double shear_freq;
    double shear_amp;           /* Strain amplitude (modes 0,2) or stress amplitude (mode 3) */
    double plate_inertia;       /* Virtual rheometer plate inertia W for mode 3 */

    int n_pol_actin;
    int n_mon_actin;
    int n_pol_cl;
    int seed;

    SimMode sim_mode;
    IntegratorMode integrator_mode;
    CrosslinkForm crosslink_form;
    SitePreset site_preset;
    uint32_t crosslink_site_mask;

    /* Runtime I/O & visualization flags */
    int enable_display;
    int display_interval;
    int no_restart;
    const char *traj_path;
    int traj_interval;
} SimConfig;

uint32_t config_site_mask_from_preset(SitePreset preset);
void config_init_defaults(SimConfig *cfg);
int  config_parse_args(SimConfig *cfg, int argc, char *argv[]);
void config_print_usage(const char *prog_name);

#endif /* ACTN4_CONFIG_H */
