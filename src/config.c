#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

#include "config.h"
#include "potentials.h"
#include "state.h"

uint32_t config_site_mask_from_preset(SitePreset preset) {
    switch (preset) {
        case SITE_PRESET_OUTER4:
            return (1u << 0) | (1u << 6) | (1u << 12) | (1u << 18);
        case SITE_PRESET_CENTER2:
            return (1u << 3) | (1u << 15);
        case SITE_PRESET_PAIR2:
            return (1u << 0) | (1u << 12);
        case SITE_PRESET_ALL6:
        default:
            return (1u << 0) | (1u << 3) | (1u << 6) | (1u << 12) | (1u << 15) | (1u << 18);
    }
}

void config_init_defaults(SimConfig *cfg) {
    memset(cfg, 0, sizeof(*cfg));
    cfg->k_theta            = 100.0;
    cfg->epsilon_crosslink  = 10.0;
    cfg->boxlength          = 100.0;
    cfg->t_tot              = 1000.0;
    cfg->dt                 = 0.01;
    cfg->shear_strain_0     = 0.1;
    cfg->shear_freq         = 0.01;
    cfg->shear_amp          = 0.05;
    cfg->plate_inertia      = 0.2;

    cfg->n_pol_actin        = 200;
    cfg->n_mon_actin        = 50;
    cfg->n_pol_cl           = 100;
    cfg->seed               = 4711;

    cfg->sim_mode           = SIM_MODE_RELAX_OSC;
    cfg->integrator_mode    = INTEGRATOR_BAOAB;
    cfg->crosslink_form     = CL_FORM_H;
    cfg->site_preset        = SITE_PRESET_ALL6;
    cfg->crosslink_site_mask = config_site_mask_from_preset(cfg->site_preset);

    cfg->enable_display     = 1;
    cfg->display_interval   = DEFAULT_DISPLAY_INT;
    cfg->no_restart         = 0;
    cfg->traj_path          = NULL;
    cfg->traj_interval      = 100;
}

void config_print_usage(const char *prog_name) {
    fprintf(stderr,
        "Usage: %s [-k k_theta] [-e eps_cl] [-s seed] [-S shear_strain_0_or_sigma0] "
        "[-f freq] [-a amp] [-T t_tot] [-t dt] [-L boxL] [-A N_actin] [-N N_mon_actin] [-C N_cl] "
        "[-m 0|1|2|3] [-W plate_inertia] [-I 0|1] [-F 0|1] [-B 0|1|2|3] [-D disp_int] "
        "[-o traj_file] [-O traj_int] [-n] [-R]\n",
        prog_name);
}

int config_parse_args(SimConfig *cfg, int argc, char *argv[]) {
    int opt;
    optind = 1;
    while ((opt = getopt(argc, argv, "k:e:s:S:f:a:T:t:L:A:N:C:m:W:I:F:B:D:o:O:nR")) != -1) {
        switch (opt) {
            case 'k': cfg->k_theta = atof(optarg); break;
            case 'e': cfg->epsilon_crosslink = atof(optarg); break;
            case 's': cfg->seed = atoi(optarg); break;
            case 'S': cfg->shear_strain_0 = atof(optarg); break;
            case 'f': cfg->shear_freq = atof(optarg); break;
            case 'a': cfg->shear_amp = atof(optarg); break;
            case 'T': cfg->t_tot = atof(optarg); break;
            case 't': cfg->dt = atof(optarg); break;
            case 'L': cfg->boxlength = atof(optarg); break;
            case 'A': cfg->n_pol_actin = atoi(optarg); break;
            case 'N': cfg->n_mon_actin = atoi(optarg); break;
            case 'C': cfg->n_pol_cl = atoi(optarg); break;
            case 'm': {
                int m = atoi(optarg);
                if (m < 0 || m > 3) {
                    fprintf(stderr, "Error: invalid simulation mode -m %d (expected 0..3)\n", m);
                    return -1;
                }
                cfg->sim_mode = (SimMode)m;
                break;
            }
            case 'W':
                cfg->plate_inertia = atof(optarg);
                if (cfg->plate_inertia <= 0.0) cfg->plate_inertia = 0.2;
                break;
            case 'I': {
                int im = atoi(optarg);
                if (im != 0 && im != 1) {
                    fprintf(stderr, "Error: invalid integrator -I %d (expected 0 or 1)\n", im);
                    return -1;
                }
                cfg->integrator_mode = (IntegratorMode)im;
                break;
            }
            case 'F': {
                int fm = atoi(optarg);
                if (fm != 0 && fm != 1) {
                    fprintf(stderr, "Error: invalid cross-linker form -F %d (expected 0:WY or 1:H)\n", fm);
                    return -1;
                }
                cfg->crosslink_form = (CrosslinkForm)fm;
                break;
            }
            case 'B': {
                int sp = atoi(optarg);
                if (sp < 0 || sp > 3) {
                    fprintf(stderr, "Error: invalid site preset -B %d (expected 0..3)\n", sp);
                    return -1;
                }
                cfg->site_preset = (SitePreset)sp;
                break;
            }
            case 'D':
                cfg->display_interval = atoi(optarg);
                if (cfg->display_interval < 1) cfg->display_interval = 1;
                break;
            case 'o': cfg->traj_path = optarg; break;
            case 'O':
                cfg->traj_interval = atoi(optarg);
                if (cfg->traj_interval < 1) cfg->traj_interval = 1;
                break;
            case 'n': cfg->enable_display = 0; break;
            case 'R': cfg->no_restart = 1; break;
            default:
                config_print_usage(argv[0]);
                return -1;
        }
    }

    if (cfg->n_pol_actin < 1) {
        fprintf(stderr, "Error: -A N_actin must be >= 1 (got %d)\n", cfg->n_pol_actin);
        return -1;
    }
    if (cfg->n_mon_actin < 3) {
        fprintf(stderr, "Error: -N N_mon_actin must be >= 3 (got %d)\n", cfg->n_mon_actin);
        return -1;
    }
    if (cfg->n_pol_cl < 0) {
        fprintf(stderr, "Error: -C N_cl must be >= 0 (got %d)\n", cfg->n_pol_cl);
        return -1;
    }
    if (cfg->boxlength <= 0.0 || cfg->t_tot <= 0.0 || cfg->dt <= 0.0) {
        fprintf(stderr, "Error: boxlength (-L), t_tot (-T), and dt (-t) must be positive.\n");
        return -1;
    }
    if (cfg->shear_freq <= 0.0) cfg->shear_freq = 0.01;
    if (cfg->shear_amp <= 0.0) cfg->shear_amp = 0.05;

    cfg->crosslink_site_mask = config_site_mask_from_preset(cfg->site_preset);
    return 0;
}

int state_init(SimState *st, const SimConfig *cfg) {
    memset(st, 0, sizeof(*st));
    st->cfg = *cfg;

    st->n_pol[TYPE_ACTIN]       = cfg->n_pol_actin;
    st->n_pol[TYPE_CROSSLINKER] = cfg->n_pol_cl;
    st->n_mon_per_pol[TYPE_ACTIN]       = cfg->n_mon_actin;
    st->n_mon_per_pol[TYPE_CROSSLINKER] = CL_N_MON;

    st->n_actin_beads = st->n_pol[TYPE_ACTIN] * st->n_mon_per_pol[TYPE_ACTIN];
    st->n_particles   = st->n_actin_beads + st->n_pol[TYPE_CROSSLINKER] * CL_N_MON;

    st->beta = 1.0;
    st->t_tot = cfg->t_tot;
    st->dt = cfg->dt;
    st->annealing_time = st->t_tot * 0.5;
    st->epsilon_crosslink = cfg->epsilon_crosslink;

    /* Actin-actin parameters */
    const double wca_factor = pow(2.0, 1.0 / 6.0);
    st->coef[0][0].sigma          = 1.0;
    st->coef[0][0].epsilon        = 1.0;
    st->coef[0][0].mass           = 1.0;
    st->coef[0][0].k              = 1500.0;
    st->coef[0][0].k_theta        = cfg->k_theta;
    st->coef[0][0].zeta           = 0.5;
    st->coef[0][0].cutoff         = st->coef[0][0].sigma * wca_factor;
    st->coef[0][0].fluct_strength = sqrt(2.0 * st->coef[0][0].zeta / st->beta / st->dt);

    /* Cross-linker self parameters */
    st->coef[1][1] = st->coef[0][0];

    /* Actin - cross-linker cross parameters */
    st->coef[0][1].sigma          = st->coef[0][0].sigma;
    st->coef[0][1].epsilon        = st->coef[0][0].epsilon;
    st->coef[0][1].mass           = st->coef[0][0].mass;
    st->coef[0][1].k              = 0.0;
    st->coef[0][1].k_theta        = 0.0;
    st->coef[0][1].zeta           = st->coef[0][0].zeta;
    st->coef[0][1].cutoff         = st->coef[0][1].sigma * 1.5;
    st->coef[0][1].fluct_strength = st->coef[0][0].fluct_strength;
    st->coef[1][0] = st->coef[0][1];

    /* Box and spatial cell grid */
    st->boxlength = cfg->boxlength;
    st->boxhalf   = st->boxlength * 0.5;
    st->V_box     = st->boxlength * st->boxlength * st->boxlength;
    st->mass_V_box = 0.01;
    st->P_ext      = 2.3;

    st->cutoff_all = 0.0;
    for (int it = 0; it < NUM_TYPES; it++) {
        for (int jt = 0; jt < NUM_TYPES; jt++) {
            if (st->cutoff_all < st->coef[it][jt].cutoff) {
                st->cutoff_all = st->coef[it][jt].cutoff;
            }
        }
    }
    st->num_cells = (int)floor(st->boxlength / st->cutoff_all);
    if (st->num_cells > NUM_CELLS_MAX) st->num_cells = NUM_CELLS_MAX;
    if (st->num_cells < 3) st->num_cells = 3;
    st->cell_length = st->boxlength / st->num_cells;

    /* Shear kinematics */
    st->shear_amp            = 0.0;
    st->shear_amp_production = cfg->shear_amp;
    st->shear_freq           = cfg->shear_freq;
    st->shear_strain_0       = cfg->shear_strain_0;
    st->shear_strain         = 0.0;
    st->shear_rate           = 0.0;
    st->nvt_mode             = 0;

    /* Precompute cross-linker bonded adjacency bitmask */
    static const int cl_bonds[CL_NUM_BONDS][2] = CL_BONDED_PAIRS;
    for (int n = 0; n < CL_NUM_BONDS; n++) {
        int a = cl_bonds[n][0];
        int b = cl_bonds[n][1];
        st->cl_bond_mask[a] |= (1u << b);
        st->cl_bond_mask[b] |= (1u << a);
    }

    /* Allocate flat contiguous particle arrays */
    size_t np = (size_t)st->n_particles;
    st->pos       = (dblv3d *)calloc(np, sizeof(dblv3d));
    st->vel       = (dblv3d *)calloc(np, sizeof(dblv3d));
    st->acc       = (dblv3d *)calloc(np, sizeof(dblv3d));
    st->force     = (dblv3d *)calloc(np, sizeof(dblv3d));
    st->virial_i  = (tensor33 *)calloc(np, sizeof(tensor33));
    st->nu_box    = (intv3d *)calloc(np, sizeof(intv3d));
    st->cell      = (intv3d *)calloc(np, sizeof(intv3d));
    st->p_typ     = (uint8_t *)calloc(np, sizeof(uint8_t));
    st->p_pol     = (int *)calloc(np, sizeof(int));
    st->p_mon     = (int *)calloc(np, sizeof(int));
    st->cell_next = (int *)calloc(np, sizeof(int));

    int total_cells = NUM_CELLS_MAX * NUM_CELLS_MAX * NUM_CELLS_MAX;
    st->cell_head_cap = total_cells;
    st->cell_head = (int *)malloc((size_t)total_cells * sizeof(int));

    if (!st->pos || !st->vel || !st->acc || !st->force || !st->virial_i ||
        !st->nu_box || !st->cell || !st->p_typ || !st->p_pol || !st->p_mon ||
        !st->cell_next || !st->cell_head) {
        fprintf(stderr, "Error: failed to allocate particle/cell arrays for %d particles.\n", st->n_particles);
        state_free(st);
        return -1;
    }

    memset(st->cell_head, -1, (size_t)total_cells * sizeof(int));

    /* Populate flat particle identity arrays */
    int pid = 0;
    for (int it = 0; it < NUM_TYPES; it++) {
        int nm = st->n_mon_per_pol[it];
        for (int ip = 0; ip < st->n_pol[it]; ip++) {
            for (int im = 0; im < nm; im++) {
                st->p_typ[pid] = (uint8_t)it;
                st->p_pol[pid] = ip;
                st->p_mon[pid] = im;
                pid++;
            }
        }
    }

    if (rng_init(&st->rng, (unsigned int)cfg->seed, st->n_pol) != 0) {
        state_free(st);
        return -1;
    }

    printf("N_pol[0]=%d (N_mon=%d), N_pol[1]=%d (N_mon=%d), N_mon_all=%d\n",
           st->n_pol[0], st->n_mon_per_pol[0], st->n_pol[1], st->n_mon_per_pol[1], st->n_particles);
    return 0;
}

void state_free(SimState *st) {
    if (!st) return;
    free(st->pos);
    free(st->vel);
    free(st->acc);
    free(st->force);
    free(st->virial_i);
    free(st->nu_box);
    free(st->cell);
    free(st->p_typ);
    free(st->p_pol);
    free(st->p_mon);
    free(st->cell_head);
    free(st->cell_next);
    rng_free(&st->rng);
    memset(st, 0, sizeof(*st));
}
