#!/usr/bin/env bash
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "$0")/.." && pwd)"
cd "${ROOT_DIR}"

# Define parameter ranges
EPSILON_CROSSLINK_VALUES="10.0 0.0 5.0"
SHEAR_STRAIN_0_VALUES="0.0 0.2 0.4 0.6"
SEED_VALUES="4711 3978 9103 8839 9245 578"

LOG_FILE="log.txt"
echo "epsilon_crosslink_input,shear_strain_0_input,seed,shear_stress_0,G_prime,G_double_prime" > "${LOG_FILE}"

make all

for epsilon in ${EPSILON_CROSSLINK_VALUES}; do
    for shear_strain_0 in ${SHEAR_STRAIN_0_VALUES}; do
        for seed in ${SEED_VALUES}; do
            echo "Running simulation with epsilon_crosslink=${epsilon}, shear_strain_0=${shear_strain_0}, seed=${seed}"
            rm -f restart.dat

            if ! POLSYS_OUTPUT=$(./polsys -n -R -e "${epsilon}" -S "${shear_strain_0}" -s "${seed}" 2>&1); then
                echo "Error running polsys. Skipping this combination."
                echo "${epsilon},${shear_strain_0},${seed},ERROR,ERROR,ERROR" >> "${LOG_FILE}"
                continue
            fi

            SHEAR_STRESS_0=$(echo "${POLSYS_OUTPUT}" | grep "shear_stress_0 (t=" | awk '{print $NF}' || true)
            SHEAR_STRESS_0="${SHEAR_STRESS_0:-ERROR}"

            if ! ANALYSIS_OUTPUT=$(./analysis 2>&1); then
                echo "Error running analysis. Skipping this combination."
                echo "${epsilon},${shear_strain_0},${seed},${SHEAR_STRESS_0},ERROR,ERROR" >> "${LOG_FILE}"
                continue
            fi

            G_PRIME=$(echo "${ANALYSIS_OUTPUT}" | grep "Storage Modulus (G'):" | awk '{print $NF}' || true)
            G_DOUBLE_PRIME=$(echo "${ANALYSIS_OUTPUT}" | grep "Loss Modulus    (G\"):" | awk '{print $NF}' || true)
            G_PRIME="${G_PRIME:-ERROR}"
            G_DOUBLE_PRIME="${G_DOUBLE_PRIME:-ERROR}"

            echo "${epsilon},${shear_strain_0},${seed},${SHEAR_STRESS_0},${G_PRIME},${G_DOUBLE_PRIME}" >> "${LOG_FILE}"
        done
    done
done

echo "Simulation batch completed. Results logged in ${LOG_FILE}"
