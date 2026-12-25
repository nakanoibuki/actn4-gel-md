#!/usr/bin/env bash
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "$0")/.." && pwd)"
cd "${ROOT_DIR}"

EPSILON_VALUES="10.0 15.0 20.0 30.0"
K_THETA_VALUES="800.0 1600.0 2000.0 3000.0"
SEED_VALUES="4711 3978 9103 8839 9245"

make all

for epsilon in ${EPSILON_VALUES}; do
    for k_theta in ${K_THETA_VALUES}; do
        for seed in ${SEED_VALUES}; do
            echo "Running with epsilon=${epsilon}, k_theta=${k_theta}, seed=${seed}"
            ./polsys -n -R -e "${epsilon}" -k "${k_theta}" -s "${seed}" \
                || echo "Warning: run failed for epsilon=${epsilon}, k_theta=${k_theta}, seed=${seed}. Continuing."
        done
    done
done

echo "All simulation runs are complete."
