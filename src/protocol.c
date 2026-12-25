#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#include "protocol.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

typedef struct {
    char     magic[4];  /* "TRJ1" */
    int32_t  n_pol0;
    int32_t  n_mon0;
    int32_t  n_pol1;
    int32_t  n_mon1;
    int32_t  crosslink_form;
    uint32_t crosslink_site_mask;
} TrajFileHeader;

static int ends_with(const char *str, const char *suffix) {
    if (!str || !suffix) return 0;
    size_t ls = strlen(str);
    size_t lf = strlen(suffix);
    if (lf > ls) return 0;
    return strcmp(str + ls - lf, suffix) == 0;
}

static void write_traj_frame(FILE *fp, int is_xyz, const SimState *st) {
    if (!fp) return;
    if (is_xyz) {
        fprintf(fp, "%d\n", st->n_particles);
        fprintf(fp, "t=%.4f shear_strain=%.6f s_xy=%.6f box=%.4f\n",
                st->t, st->shear_strain, st->stress_tensor.xy, st->boxlength);
        for (int p = 0; p < st->n_particles; p++) {
            const char *elem = (st->p_typ[p] == TYPE_ACTIN)
                             ? "A"
                             : (((st->cfg.crosslink_site_mask >> st->p_mon[p]) & 1u) ? "S" : "C");
            dblv3d ri = st->pos[p];
            fprintf(fp, "%s %.4f %.4f %.4f\n", elem, ri.x, ri.y, ri.z);
        }
    } else {
        float hdr[4] = {
            (float)st->t,
            (float)st->shear_strain,
            (float)st->stress_tensor.xy,
            (float)st->boxlength
        };
        fwrite(hdr, sizeof(float), 4, fp);
        for (int p = 0; p < st->n_particles; p++) {
            float xyz[3] = {(float)st->pos[p].x, (float)st->pos[p].y, (float)st->pos[p].z};
            fwrite(xyz, sizeof(float), 3, fp);
        }
    }
}

int protocol_init(ProtocolContext *ctx, SimState *st) {
    memset(ctx, 0, sizeof(*ctx));
    ctx->t_relax_1           = st->annealing_time * 0.25;
    ctx->t_relax_2           = st->annealing_time * 0.50;
    ctx->t_relax_3           = st->annealing_time * 0.75;
    ctx->t_pre_ramp_start    = st->annealing_time * 0.90;
    ctx->t_stress_ramp_start = st->annealing_time * 0.75;
    ctx->t_stress_hold_start = st->annealing_time * 0.85;

    ctx->stress_fp = fopen("stress.txt", "w");
    if (!ctx->stress_fp) {
        perror("Error opening stress log file");
        return -1;
    }

    if (st->cfg.traj_path != NULL) {
        ctx->traj_is_xyz = ends_with(st->cfg.traj_path, ".xyz");
        ctx->traj_fp = fopen(st->cfg.traj_path, ctx->traj_is_xyz ? "w" : "wb");
        if (!ctx->traj_fp) {
            perror("Error opening trajectory file");
            fclose(ctx->stress_fp);
            ctx->stress_fp = NULL;
            return -1;
        }
        if (!ctx->traj_is_xyz) {
            TrajFileHeader thdr;
            memcpy(thdr.magic, "TRJ1", 4);
            thdr.n_pol0              = st->n_pol[TYPE_ACTIN];
            thdr.n_mon0              = st->n_mon_per_pol[TYPE_ACTIN];
            thdr.n_pol1              = st->n_pol[TYPE_CROSSLINKER];
            thdr.n_mon1              = st->n_mon_per_pol[TYPE_CROSSLINKER];
            thdr.crosslink_form      = (int32_t)st->cfg.crosslink_form;
            thdr.crosslink_site_mask = st->cfg.crosslink_site_mask;
            fwrite(&thdr, sizeof(thdr), 1, ctx->traj_fp);
        }
    }
    return 0;
}

int protocol_update_shear(ProtocolContext *ctx, SimState *st, int step) {
    const double t = st->t;
    const double t_ann = st->annealing_time;

    switch (st->cfg.sim_mode) {
        case SIM_MODE_RAMP:
            st->nvt_mode = 1;
            if (t < t_ann) {
                st->shear_strain = 0.0;
                st->shear_rate   = 0.0;
            } else {
                if (!ctx->production_phase) {
                    printf("--- Switching to constant-rate shear ramp (gamma: 0 -> %.3f) ---\n",
                           st->shear_strain_0);
                    ctx->production_phase = 1;
                    fprintf(ctx->stress_fp, "# mode: ramp\n");
                    fprintf(ctx->stress_fp, "# shear_amp: %f\n", st->shear_strain_0);
                    fprintf(ctx->stress_fp, "# shear_freq: %f\n", st->shear_freq);
                    fprintf(ctx->stress_fp, "t, shear_strain, s_xx, s_xy, s_xz, s_yx, s_yy, s_yz, s_zx, s_zy, s_zz, sin_wt, cos_wt\n");
                }
                double ramp_dur = st->t_tot - t_ann;
                st->shear_rate   = st->shear_strain_0 / ramp_dur;
                st->shear_strain = st->shear_rate * (t - t_ann);
            }
            return 1;

        case SIM_MODE_PRESTRAIN:
            st->nvt_mode = 1;
            if (t < ctx->t_pre_ramp_start) {
                st->shear_strain = 0.0;
                st->shear_rate   = 0.0;
            } else if (t < t_ann) {
                double rate = st->shear_strain_0 / (t_ann - ctx->t_pre_ramp_start);
                st->shear_rate   = rate;
                st->shear_strain = rate * (t - ctx->t_pre_ramp_start);
            } else {
                if (!ctx->production_phase) {
                    printf("--- Switching to differential prestress oscillation (gamma_0=%.3f, amp=%.4f, f=%.4f) ---\n",
                           st->shear_strain_0, st->shear_amp_production, st->shear_freq);
                    st->shear_amp = st->shear_amp_production;
                    ctx->production_phase = 1;
                    fprintf(ctx->stress_fp, "# mode: prestress_osc\n");
                    fprintf(ctx->stress_fp, "# shear_strain_0: %f\n", st->shear_strain_0);
                    fprintf(ctx->stress_fp, "# shear_amp: %f\n", st->shear_amp);
                    fprintf(ctx->stress_fp, "# shear_freq: %f\n", st->shear_freq);
                    fprintf(ctx->stress_fp, "t, shear_strain, s_xx, s_xy, s_xz, s_yx, s_yy, s_yz, s_zx, s_zy, s_zz, sin_wt, cos_wt\n");
                }
                double omega = 2.0 * M_PI * st->shear_freq;
                st->shear_strain = st->shear_strain_0 + st->shear_amp * sin(omega * (t - t_ann));
                st->shear_rate   = st->shear_amp * omega * cos(omega * (t - t_ann));
            }
            return 1;

        case SIM_MODE_STRESS_CTRL:
            st->nvt_mode = 1;
            if (t < ctx->t_stress_ramp_start) {
                st->shear_strain = 0.0;
                st->shear_rate   = 0.0;
            } else {
                double target_stress = st->shear_strain_0;
                if (t < ctx->t_stress_hold_start) {
                    double frac = (t - ctx->t_stress_ramp_start) /
                                  (ctx->t_stress_hold_start - ctx->t_stress_ramp_start);
                    target_stress = st->shear_strain_0 * frac;
                } else if (t >= t_ann) {
                    if (!ctx->production_phase) {
                        printf("--- Switching to stress-controlled prestress oscillation (sigma_0=%.4f, d_sigma=%.4f, f=%.4f, W=%.3f) ---\n",
                               st->shear_strain_0, st->shear_amp_production, st->shear_freq, st->cfg.plate_inertia);
                        st->shear_amp = st->shear_amp_production;
                        ctx->production_phase = 1;
                        fprintf(ctx->stress_fp, "# mode: stress_ctrl_osc\n");
                        fprintf(ctx->stress_fp, "# target_prestress: %f\n", st->shear_strain_0);
                        fprintf(ctx->stress_fp, "# shear_amp: %f\n", st->shear_amp);
                        fprintf(ctx->stress_fp, "# shear_freq: %f\n", st->shear_freq);
                        fprintf(ctx->stress_fp, "# plate_inertia: %f\n", st->cfg.plate_inertia);
                        fprintf(ctx->stress_fp, "t, shear_strain, s_xx, s_xy, s_xz, s_yx, s_yy, s_yz, s_zx, s_zy, s_zz, sin_wt, cos_wt\n");
                    }
                    target_stress = st->shear_strain_0 + st->shear_amp * sin(2.0 * M_PI * st->shear_freq * (t - t_ann));
                }

                double d_rate = ((target_stress - st->stress_tensor.xy) / st->cfg.plate_inertia) * st->dt;
                st->shear_rate += d_rate;
                if (st->shear_rate > 0.5) st->shear_rate = 0.5;
                else if (st->shear_rate < -0.5) st->shear_rate = -0.5;
                st->shear_strain += st->shear_rate * st->dt;

                if (fabs(st->shear_strain) > 8.0) {
                    printf("--- Network ruptured (|shear_strain| = %.3f > 8.0) at t=%.2f ---\n",
                           fabs(st->shear_strain), t);
                    fprintf(ctx->stress_fp, "# ruptured: 1\n");
                    ctx->ruptured = 1;
                    return 0;
                }
            }
            return 1;

        case SIM_MODE_RELAX_OSC:
        default:
            if (t < t_ann) {
                st->nvt_mode = 1;
                if (t < ctx->t_relax_1) {
                    st->shear_strain = 0.0;
                    st->shear_rate   = 0.0;
                } else if (t < ctx->t_relax_2) {
                    double rate = st->shear_strain_0 / (ctx->t_relax_2 - ctx->t_relax_1);
                    st->shear_rate   = rate;
                    st->shear_strain = rate * (t - ctx->t_relax_1);
                } else if (t < ctx->t_relax_3) {
                    st->shear_strain = st->shear_strain_0;
                    st->shear_rate   = 0.0;
                } else {
                    st->shear_strain = st->shear_strain_0;
                    st->shear_rate   = 0.0;
                    ctx->relax_sxy_sum += st->stress_tensor.xy;
                    if (step % st->cfg.display_interval == 0) {
                        printf("stress = %f\n", st->stress_tensor.xy);
                    }
                    ctx->relax_sxy_count++;
                }
            } else {
                if (!ctx->production_phase) {
                    if (ctx->relax_sxy_count > 0) {
                        double s0 = ctx->relax_sxy_sum / ctx->relax_sxy_count;
                        printf("shear_stress_0 (t=%.2f to %.2f): %f\n", ctx->t_relax_3, t_ann, s0);
                        FILE *fp = fopen("avg_stress.txt", "w");
                        if (fp) {
                            fprintf(fp, "Average shear stress from t=%.2f to t=%.2f: %f\n", ctx->t_relax_3, t_ann, s0);
                            fclose(fp);
                        }
                    }
                    printf("--- Switching to NVT production phase ---\n");
                    st->nvt_mode  = 1;
                    st->shear_amp = st->shear_amp_production;
                    ctx->production_phase = 1;
                    fprintf(ctx->stress_fp, "# shear_amp: %f\n", st->shear_amp);
                    fprintf(ctx->stress_fp, "# shear_freq: %f\n", st->shear_freq);
                    fprintf(ctx->stress_fp, "t, shear_strain, s_xx, s_xy, s_xz, s_yx, s_yy, s_yz, s_zx, s_zy, s_zz, sin_wt, cos_wt\n");
                }
                double omega = 2.0 * M_PI * st->shear_freq;
                st->shear_strain = st->shear_strain_0 + st->shear_amp * sin(omega * (t - t_ann));
                st->shear_rate   = st->shear_amp * omega * cos(omega * (t - t_ann));
            }
            return 1;
    }
}

void protocol_record_after_step(ProtocolContext *ctx, const SimState *st, int step, int total_steps) {
    if (ctx->traj_fp && (step % st->cfg.traj_interval == 0 || step == total_steps - 1)) {
        write_traj_frame(ctx->traj_fp, ctx->traj_is_xyz, st);
    }

    if (ctx->production_phase) {
        double omega_t = 2.0 * M_PI * st->shear_freq * (st->t - st->annealing_time);
        double sin_wt  = sin(omega_t);
        double cos_wt  = cos(omega_t);
        const tensor33 *s = &st->stress_tensor;
        fprintf(ctx->stress_fp, "%f, %f, %f, %f, %f, %f, %f, %f, %f, %f, %f, %f, %f\n",
                st->t, st->shear_strain,
                s->xx, s->xy, s->xz,
                s->yx, s->yy, s->yz,
                s->zx, s->zy, s->zz,
                sin_wt, cos_wt);
        ctx->prod_sxy_sum  += s->xy;
        ctx->prod_teff_sum += (2.0 * st->E_kin) / (3.0 * st->n_particles);
        ctx->prod_count++;
    }
}

void protocol_finalize(ProtocolContext *ctx, const SimState *st) {
    if (ctx->traj_fp) {
        fclose(ctx->traj_fp);
        ctx->traj_fp = NULL;
    }
    if (ctx->stress_fp) {
        fclose(ctx->stress_fp);
        ctx->stress_fp = NULL;
    }

    if (ctx->prod_count > 0) {
        printf("Production Mean T_eff = %.4f (target 1/beta = %.4f)\n",
               ctx->prod_teff_sum / ctx->prod_count, 1.0 / st->beta);
        if (st->cfg.sim_mode == SIM_MODE_PRESTRAIN || st->cfg.sim_mode == SIM_MODE_STRESS_CTRL) {
            double mean_prestress = ctx->prod_sxy_sum / ctx->prod_count;
            printf("shear_stress_0 (production mean): %f\n", mean_prestress);
            if (st->cfg.sim_mode == SIM_MODE_STRESS_CTRL) {
                printf("Final shear_strain = %.4f (ruptured=%d)\n", st->shear_strain, ctx->ruptured);
            }
            FILE *fp = fopen("avg_stress.txt", "w");
            if (fp) {
                fprintf(fp, "Production mean shear stress: %f\n", mean_prestress);
                fclose(fp);
            }
        }
    }
    printf("Final T_eff = %.4f (target 1/beta = %.4f)\n",
           (2.0 * st->E_kin) / (3.0 * st->n_particles), 1.0 / st->beta);
    printf("Simulation completed successfully.\n");
    printf("Results saved to log.txt and stress.txt.\n");
}
