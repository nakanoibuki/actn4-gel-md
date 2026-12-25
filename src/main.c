#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <unistd.h>

#include "config.h"
#include "display.h"
#include "init.h"
#include "integrator.h"
#include "lce.h"
#include "pbc.h"
#include "protocol.h"
#include "state.h"

int main(int argc, char *argv[]) {
    SimConfig cfg;
    config_init_defaults(&cfg);
    if (config_parse_args(&cfg, argc, argv) != 0) {
        return EXIT_FAILURE;
    }

    init_nlce_random((unsigned int)cfg.seed);

    SimState st;
    if (state_init(&st, &cfg) != 0) {
        return EXIT_FAILURE;
    }

    display_init(&st);

    const char *restart_file = "restart.dat";
    int start_step = 0;
    if (!cfg.no_restart && access(restart_file, F_OK) == 0) {
        if (state_load_restart(&st, restart_file) != 0) {
            display_close(&st);
            state_free(&st);
            return EXIT_FAILURE;
        }
        start_step = (int)round(st.t / st.dt);
        printf("Resuming simulation from t=%.2f, step %d\n", st.t, start_step);
    } else {
        if (init_system(&st) != 0) {
            display_close(&st);
            state_free(&st);
            return EXIT_FAILURE;
        }
        printf("Starting new simulation from t=0 (integrator=%s, form=%s, site_preset=%d, dt=%.4f)\n",
               (cfg.integrator_mode == INTEGRATOR_BAOAB) ? "BAOAB" : "legacy-VV",
               (cfg.crosslink_form == CL_FORM_H) ? "H_FORM" : "WY_FORM",
               (int)cfg.site_preset, st.dt);
    }

    ProtocolContext proto;
    if (protocol_init(&proto, &st) != 0) {
        display_close(&st);
        state_free(&st);
        return EXIT_FAILURE;
    }

    if (cfg.enable_display) {
        display_render(&st);
        display_render(&st);
        sleep(1);
    }

    const int total_steps     = (int)round(st.t_tot / st.dt);
    const int annealing_steps = (int)round(st.annealing_time / st.dt);

    for (int step = start_step; step < total_steps; step++) {
        st.t = step * st.dt;

        if (!cfg.no_restart && step == annealing_steps) {
            state_save_restart(&st, restart_file);
        }

        if (!protocol_update_shear(&proto, &st, step)) {
            break;
        }

        integrator_step(&st);
        protocol_record_after_step(&proto, &st, step, total_steps);

        if (cfg.enable_display && (step % cfg.display_interval == 0)) {
            display_render(&st);
        }
    }

    display_close(&st);
    protocol_finalize(&proto, &st);
    state_free(&st);
    return EXIT_SUCCESS;
}
