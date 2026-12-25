#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

typedef struct {
    double *data;
    size_t size;
    size_t capacity;
} DoubleVec;

static void vec_init(DoubleVec *v, size_t capacity) {
    v->data = (double *)malloc(capacity * sizeof(double));
    if (!v->data) {
        perror("Failed to allocate memory");
        exit(EXIT_FAILURE);
    }
    v->size = 0;
    v->capacity = capacity;
}

static void vec_push(DoubleVec *v, double value) {
    if (v->size >= v->capacity) {
        size_t new_cap = (v->capacity == 0) ? 1024 : v->capacity * 2;
        double *tmp = (double *)realloc(v->data, new_cap * sizeof(double));
        if (!tmp) {
            perror("Failed to reallocate memory");
            free(v->data);
            exit(EXIT_FAILURE);
        }
        v->data = tmp;
        v->capacity = new_cap;
    }
    v->data[v->size++] = value;
}

static void vec_free(DoubleVec *v) {
    free(v->data);
    v->data = NULL;
    v->size = 0;
    v->capacity = 0;
}

/* Parse comma-separated doubles in-place without heap allocation */
static int parse_csv_row(const char *line, double out[13]) {
    const char *p = line;
    int count = 0;
    while (*p != '\0' && count < 13) {
        char *end = NULL;
        double val = strtod(p, &end);
        if (end == p) break;
        out[count++] = val;
        p = end;
        while (*p == ' ' || *p == '\t') p++;
        if (*p == ',') p++;
        else break;
    }
    return count;
}

/* Solve 4x4 linear system M * x = b using Gaussian elimination with partial pivoting */
static int solve_4x4(const double M[4][4], const double b[4], double x[4]) {
    double A[4][5];
    for (int i = 0; i < 4; i++) {
        for (int j = 0; j < 4; j++) A[i][j] = M[i][j];
        A[i][4] = b[i];
    }
    for (int col = 0; col < 4; col++) {
        int piv = col;
        double max_val = fabs(A[col][col]);
        for (int row = col + 1; row < 4; row++) {
            double v = fabs(A[row][col]);
            if (v > max_val) {
                max_val = v;
                piv = row;
            }
        }
        if (max_val < 1e-18) return -1;
        if (piv != col) {
            for (int j = col; j < 5; j++) {
                double tmp = A[col][j];
                A[col][j] = A[piv][j];
                A[piv][j] = tmp;
            }
        }
        double diag = A[col][col];
        for (int row = col + 1; row < 4; row++) {
            double factor = A[row][col] / diag;
            for (int j = col; j < 5; j++) {
                A[row][j] -= factor * A[col][j];
            }
        }
    }
    for (int i = 3; i >= 0; i--) {
        double sum = A[i][4];
        for (int j = i + 1; j < 4; j++) sum -= A[i][j] * x[j];
        x[i] = sum / A[i][i];
    }
    return 0;
}

static void print_usage(const char *prog) {
    fprintf(stderr, "Usage: %s [stress.txt] [--trim <0..0.9>] [--json]\n", prog);
}

int main(int argc, char *argv[]) {
    const char *filepath = "stress.txt";
    double trim_fraction = 0.2;
    int json_mode = 0;

    for (int i = 1; i < argc; i++) {
        if (strcmp(argv[i], "--json") == 0) {
            json_mode = 1;
        } else if (strcmp(argv[i], "--trim") == 0 && i + 1 < argc) {
            trim_fraction = atof(argv[++i]);
            if (trim_fraction < 0.0 || trim_fraction >= 0.95) {
                fprintf(stderr, "Error: --trim must be in [0.0, 0.95).\n");
                return EXIT_FAILURE;
            }
        } else if (strcmp(argv[i], "-h") == 0 || strcmp(argv[i], "--help") == 0) {
            print_usage(argv[0]);
            return EXIT_SUCCESS;
        } else if (argv[i][0] != '-') {
            filepath = argv[i];
        } else {
            print_usage(argv[0]);
            return EXIT_FAILURE;
        }
    }

    double shear_amp        = -1.0;
    double shear_freq       = -1.0;
    double shear_strain_0   = 0.0;
    double target_prestress = 0.0;
    int is_prestress_osc    = 0;
    int is_stress_ctrl_osc  = 0;
    int is_ramp             = 0;
    int is_ruptured         = 0;

    FILE *file = fopen(filepath, "r");
    if (!file) {
        perror("Error opening stress file");
        return EXIT_FAILURE;
    }

    DoubleVec t, gamma, s_xy, sin_wt, cos_wt;
    vec_init(&t, 1024);
    vec_init(&gamma, 1024);
    vec_init(&s_xy, 1024);
    vec_init(&sin_wt, 1024);
    vec_init(&cos_wt, 1024);

    char line[512];
    int data_started = 0;

    while (fgets(line, sizeof(line), file)) {
        if (line[0] == '#') {
            if (strstr(line, "# mode: stress_ctrl_osc") != NULL) {
                is_stress_ctrl_osc = 1;
            } else if (strstr(line, "# mode: prestress_osc") != NULL) {
                is_prestress_osc = 1;
            } else if (strstr(line, "# mode: ramp") != NULL) {
                is_ramp = 1;
            } else if (strstr(line, "# ruptured: 1") != NULL) {
                is_ruptured = 1;
            } else if (sscanf(line, "# target_prestress: %lf", &target_prestress) == 1) {
                /* parsed */
            } else if (sscanf(line, "# shear_strain_0: %lf", &shear_strain_0) == 1) {
                /* parsed */
            } else if (sscanf(line, "# shear_amp: %lf", &shear_amp) == 1) {
                /* parsed */
            } else if (sscanf(line, "# shear_freq: %lf", &shear_freq) == 1) {
                /* parsed */
            }
        } else {
            if (!data_started && strstr(line, "t, shear_strain, s_xx, s_xy") != NULL) {
                data_started = 1;
                continue;
            }
            double values[13];
            if (parse_csv_row(line, values) == 13) {
                vec_push(&t, values[0]);
                vec_push(&gamma, values[1]);
                vec_push(&s_xy, values[3]);
                vec_push(&sin_wt, values[11]);
                vec_push(&cos_wt, values[12]);
            }
        }
    }
    fclose(file);

    if (t.size < 2) {
        fprintf(stderr, "Error: Not enough data to analyze.\n");
        goto fail;
    }

    if (is_ramp) {
        enum { N_BINS = 20 };
        double g_max = gamma.data[t.size - 1];
        double bin_sum[N_BINS]  = {0.0};
        double bin_mean[N_BINS] = {0.0};
        int    bin_cnt[N_BINS]  = {0};

        for (size_t i = 0; i < t.size; i++) {
            int b = (g_max > 0.0) ? (int)(gamma.data[i] / g_max * N_BINS) : 0;
            if (b < 0) b = 0;
            if (b >= N_BINS) b = N_BINS - 1;
            bin_sum[b] += s_xy.data[i];
            bin_cnt[b]++;
        }

        double peak_s = -1e30, peak_g = 0.0, max_slope = -1e30;
        for (int b = 0; b < N_BINS; b++) {
            if (bin_cnt[b] > 0) {
                bin_mean[b] = bin_sum[b] / bin_cnt[b];
                double gc = (b + 0.5) * g_max / N_BINS;
                if (bin_mean[b] > peak_s) {
                    peak_s = bin_mean[b];
                    peak_g = gc;
                }
            }
        }
        double dg = g_max / N_BINS;
        for (int b = 1; b < N_BINS - 1; b++) {
            if (bin_cnt[b - 1] > 0 && bin_cnt[b + 1] > 0 && dg > 0.0) {
                double slope = (bin_mean[b + 1] - bin_mean[b - 1]) / (2.0 * dg);
                if (slope > max_slope) max_slope = slope;
            }
        }

        if (json_mode) {
            printf("{\"mode\":\"ramp\",\"n_points\":%zu,\"peak_stress\":%.9g,\"peak_gamma\":%.9g,\"max_tangent_slope\":%.9g}\n",
                   t.size, peak_s, peak_g, max_slope);
        } else {
            printf("Detected mode: constant-rate shear ramp (%zu data points from %s)\n", t.size, filepath);
            printf("Note: Ramp slope d(s_xy)/d(gamma) is a tangent slope, not the oscillatory differential modulus K'.\n");
            printf("      Use '-m 2' or '-m 3' (prestress + superimposed small oscillation) to measure K'(sigma_0).\n");
            printf("\n--- Constant-Rate Ramp Summary ---\n");
            printf("Peak Shear Stress (s_xy_max): %f (at gamma ~ %.3f)\n", peak_s, peak_g);
            printf("Max Tangent Slope (d s_xy / d gamma): %f\n", max_slope);
            printf("----------------------------------\n");
        }
        goto ok;
    }

    if (shear_amp <= 0.0 || shear_freq <= 0.0) {
        fprintf(stderr, "Error: Could not find positive shear_amp and shear_freq in the file header.\n");
        goto fail;
    }

    size_t start_index = (size_t)((double)t.size * trim_fraction);
    if (t.size <= start_index + 3) {
        fprintf(stderr, "Error: Not enough data left to analyze after ignoring transient part.\n");
        goto fail;
    }

    double T_period = 1.0 / shear_freq;
    double t_start  = t.data[start_index];
    double t_end    = t.data[t.size - 1];
    double num_periods = floor((t_end - t_start) / T_period);
    size_t integration_end_index = t.size;

    if (num_periods >= 1.0) {
        double integration_time_end = t_start + num_periods * T_period;
        for (size_t i = start_index; i < t.size; ++i) {
            if (t.data[i] > integration_time_end) {
                integration_end_index = i;
                break;
            }
        }
    }

    double t_win_end = t.data[integration_end_index - 1];
    double t_mid     = 0.5 * (t_start + t_win_end);

    if (!json_mode) {
        printf("Read parameters from file: shear_amp=%f, shear_freq=%f", shear_amp, shear_freq);
        if (is_stress_ctrl_osc) {
            printf(", mode=stress_ctrl_osc, target_prestress=%f, ruptured=%d", target_prestress, is_ruptured);
        } else if (is_prestress_osc) {
            printf(", mode=prestress_osc, shear_strain_0=%f", shear_strain_0);
        }
        printf("\nSuccessfully loaded %zu data points from %s\n", t.size, filepath);
        printf("Analyzing last %zu data points...\n", t.size - start_index);
        if (num_periods < 1.0) {
            printf("Warning: Data does not span a full period. Results may be inaccurate.\n");
        }
        printf("Fitting harmonic response with linear baseline detrending over %.1f periods (from t=%.2f to t=%.2f).\n",
               num_periods, t_start, t_win_end);
    }

    /* 4-parameter linear least-squares fit:
     *   y(t) = c0 + c1*(t - t_mid) + A*sin(wt) + B*cos(wt) */
    double M[4][4]  = {{0.0}};
    double rhs_s[4] = {0.0};
    double rhs_g[4] = {0.0};
    for (size_t i = start_index; i < integration_end_index; ++i) {
        double phi[4] = {1.0, t.data[i] - t_mid, sin_wt.data[i], cos_wt.data[i]};
        double ys = s_xy.data[i];
        double yg = gamma.data[i];
        for (int p = 0; p < 4; p++) {
            rhs_s[p] += phi[p] * ys;
            rhs_g[p] += phi[p] * yg;
            for (int q = 0; q < 4; q++) {
                M[p][q] += phi[p] * phi[q];
            }
        }
    }

    double coef_s[4] = {0.0};
    double coef_g[4] = {0.0};
    if (solve_4x4(M, rhs_s, coef_s) != 0 || solve_4x4(M, rhs_g, coef_g) != 0) {
        fprintf(stderr, "Error: Singular design matrix in harmonic least-squares fit.\n");
        goto fail;
    }

    double mean_s_xy = coef_s[0];
    double drift_s   = coef_s[1];
    double A_s       = coef_s[2];
    double B_s       = coef_s[3];

    if (is_stress_ctrl_osc) {
        double mean_gamma = coef_g[0];
        double creep_rate = coef_g[1];
        double A_g        = coef_g[2];
        double B_g        = coef_g[3];
        double stress_amp = hypot(A_s, B_s);
        double strain_amp = hypot(A_g, B_g);
        double denom      = A_g * A_g + B_g * B_g;
        if (denom < 1e-18) {
            fprintf(stderr, "Error: Oscillatory strain response amplitude is effectively zero.\n");
            goto fail;
        }
        double Kp        = (A_s * A_g + B_s * B_g) / denom;
        double Kpp       = (B_s * A_g - A_s * B_g) / denom;
        double phase_rad = atan2(Kpp, Kp);
        double phase_deg = phase_rad * (180.0 / M_PI);

        if (json_mode) {
            printf("{\"mode\":\"stress_ctrl_osc\",\"ruptured\":%d,\"target_prestress\":%.9g,\"sigma_0\":%.9g,"
                   "\"drift_s\":%.9g,\"mean_gamma\":%.9g,\"creep_rate\":%.9g,\"stress_amp\":%.9g,"
                   "\"strain_amp\":%.9g,\"phase_deg\":%.9g,\"K_prime\":%.9g,\"K_double_prime\":%.9g,\"periods\":%.6g}\n",
                   is_ruptured, target_prestress, mean_s_xy, drift_s, mean_gamma, creep_rate,
                   stress_amp, strain_amp, phase_deg, Kp, Kpp, num_periods);
        } else {
            printf("\n--- Stress-Controlled Differential Moduli (K* = d_sigma* / d_gamma*) ---\n");
            printf("Ruptured:                           %s\n", is_ruptured ? "YES" : "NO");
            printf("Target Prestress (sigma_0_target):  %f\n", target_prestress);
            printf("Mean Prestress (sigma_0):           %f\n", mean_s_xy);
            printf("Prestress Drift (d sigma_0 / dt):   %e\n", drift_s);
            printf("Mean Strain (<gamma>):              %f\n", mean_gamma);
            printf("Creep Rate (d gamma / dt):          %e\n", creep_rate);
            printf("Stress Osc Amplitude (|d_sigma|):   %f\n", stress_amp);
            printf("Strain Osc Amplitude (|d_gamma|):   %f\n", strain_amp);
            printf("Phase Angle (phi):                  %.2f deg (%.4f rad)\n", phase_deg, phase_rad);
            printf("Differential Storage Modulus (K'):  %f\n", Kp);
            printf("Differential Loss Modulus    (K\"):  %f\n", Kpp);
            printf("------------------------------------------------------------------------\n");
        }
    } else {
        double mod_storage = A_s / shear_amp;
        double mod_loss    = B_s / shear_amp;
        double stress_amp  = hypot(A_s, B_s);
        double phase_rad   = atan2(B_s, A_s);
        double phase_deg   = phase_rad * (180.0 / M_PI);

        if (json_mode) {
            const char *mstr = is_prestress_osc ? "prestress_osc" : "osc";
            printf("{\"mode\":\"%s\",\"prestrain\":%.9g,\"sigma_0\":%.9g,\"drift_s\":%.9g,"
                   "\"stress_amp\":%.9g,\"phase_deg\":%.9g,\"storage\":%.9g,\"loss\":%.9g,\"periods\":%.6g}\n",
                   mstr, shear_strain_0, mean_s_xy, drift_s, stress_amp, phase_deg, mod_storage, mod_loss, num_periods);
        } else if (is_prestress_osc) {
            printf("\n--- Differential Viscoelastic Moduli (K' = |d_sigma/d_gamma| cos(phi)) ---\n");
            printf("Prestrain (gamma_0):              %f\n", shear_strain_0);
            printf("Mean Prestress (sigma_0):         %f\n", mean_s_xy);
            printf("Prestress Drift (d sigma_0 / dt): %e\n", drift_s);
            printf("Stress Osc Amplitude (|d_sigma|): %f\n", stress_amp);
            printf("Phase Angle (phi):                %.2f deg (%.4f rad)\n", phase_deg, phase_rad);
            printf("Differential Storage Modulus (K'):  %f\n", mod_storage);
            printf("Differential Loss Modulus    (K\"):  %f\n", mod_loss);
            printf("--------------------------------------------------------------------------\n");
        } else {
            printf("\n--- Viscoelastic Moduli ---\n");
            printf("Mean Shear Stress (<s_xy>): %f\n", mean_s_xy);
            printf("Stress Drift (d s_xy / dt): %e\n", drift_s);
            printf("Phase Angle (phi):          %.2f deg\n", phase_deg);
            printf("Storage Modulus (G'): %f\n", mod_storage);
            printf("Loss Modulus    (G\"): %f\n", mod_loss);
            printf("---------------------------\n");
        }
    }

ok:
    vec_free(&t);
    vec_free(&gamma);
    vec_free(&s_xy);
    vec_free(&sin_wt);
    vec_free(&cos_wt);
    return EXIT_SUCCESS;

fail:
    vec_free(&t);
    vec_free(&gamma);
    vec_free(&s_xy);
    vec_free(&sin_wt);
    vec_free(&cos_wt);
    return EXIT_FAILURE;
}
