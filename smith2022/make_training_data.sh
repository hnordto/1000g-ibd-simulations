#!/bin/bash

set -euo pipefail

PROJECT_DIR="${HOME}/1000g-ibd-simulations"

INPUT_DEF_DIR="${PROJECT_DIR}/smith2022/def"
INPUT_DEF_DRYRUN="${PROJECT_DIR}/smith2022/def/all_nop.def"
INPUT_MAP="${PROJECT_DIR}/data/processed/genetic_maps/refined_mf.simmap"
INPUT_INTF="${HOME}/ped-sim/interfere/nu_p_campbell.tsv"
OUTPUT_DIR="${PROJECT_DIR}/smith2022/pedsim"
OUTPUT_DIR_DRYRUN="${OUTPUT_DIR}/dryrun"

mkdir -p "${OUTPUT_DIR}"
mkdir -p "${OUTPUT_DIR_DRYRUN}"

# Dry-run

"${HOME}/ped-sim/ped-sim" \
    -d "${INPUT_DEF_DRYRUN}" \
    -m "${INPUT_MAP}" \
    -o "${OUTPUT_DIR_DRYRUN}/relationships" \
    --pois \
    --dry_run

"${HOME}/ped-sim/plot-fam.R" "${OUTPUT_DIR_DRYRUN}/relationships-everyone"

for INPUT_DEF in "${INPUT_DEF_DIR}"/*.def; do

    DEF=$(basename "${INPUT_DEF}" .def)

    "${HOME}/ped-sim/ped-sim" \
        -d "${INPUT_DEF}" \
        -m "${INPUT_MAP}" \
        -o "${OUTPUT_DIR}/${DEF}" \
        --intf "${INPUT_INTF}" \
        --seed 202610611
done