#!/bin/bash

set -euo pipefail

# Requires PLINK v1.9
# Requires that IBIS is downloaded to the $HOME directory and compiled.

PROJECT_DIR="${HOME}/1000g-ibd-simulations"

INPUT_VCF_DIR_TEST="${PROJECT_DIR}/data/simulations/pedsim/test/"
INPUT_VCF_DIR_VALIDATION="${PROJECT_DIR}/data/simulations/pedsim/validation/"
INPUT_MAP_DIR="${PROJECT_DIR}/data/raw/genetic_maps/hapmap2_grch37"
OUTPUT_DIR_PLINK_TEST="${PROJECT_DIR}/data/simulations/plink/test/"
OUTPUT_DIR_PLINK_VALIDATION="${PROJECT_DIR}/data/simulations/plink/validation/"
OUTPUT_DIR_TEST="${PROJECT_DIR}/data/simulations/ibis/test/"
OUTPUT_DIR_VALIDATION="${PROJECT_DIR}/data/simulations/ibis/validation/"

mkdir -p "${OUTPUT_DIR_PLINK_TEST}"
mkdir -p "${OUTPUT_DIR_PLINK_VALIDATION}"
mkdir -p "${OUTPUT_DIR_TEST}"
mkdir -p "${OUTPUT_DIR_VALIDATION}"

for vcf_batch in "${INPUT_VCF_DIR_TEST}"/batch_*.vcf.gz; do
    [[ -f "${vcf_batch}" ]] || continue

    BATCH=$(basename "${vcf_batch}" .vcf.gz)

    plink1.9 \
        --vcf "${vcf_batch}" \
        --make-bed \
        --out "${OUTPUT_DIR_PLINK_TEST}/${BATCH}"

    "${HOME}/ibis/add-map-plink.pl" \
        "${OUTPUT_DIR_PLINK_TEST}/${BATCH}.bim" \
        "${INPUT_MAP_DIR}"/genetic_map_GRCh37_chr{1..22}.txt \
        > "${OUTPUT_DIR_PLINK_TEST}/${BATCH}_fi.bim"

    "${HOME}/ibis/ibis" \
        "${OUTPUT_DIR_PLINK_TEST}/${BATCH}.bed" \
        "${OUTPUT_DIR_PLINK_TEST}/${BATCH}_fi.bim" \
        "${OUTPUT_DIR_PLINK_TEST}/${BATCH}.fam" \
        -f "${OUTPUT_DIR_TEST}/${BATCH}"
done

for vcf_batch in "${INPUT_VCF_DIR_VALIDATION}"/batch_*.vcf.gz; do
    [[ -f "${vcf_batch}" ]] || continue

    BATCH=$(basename "${vcf_batch}" .vcf.gz)

    plink1.9 \
        --vcf "${vcf_batch}" \
        --make-bed \
        --out "${OUTPUT_DIR_PLINK_VALIDATION}/${BATCH}"

    "${HOME}/ibis/add-map-plink.pl" \
        "${OUTPUT_DIR_PLINK_VALIDATION}/${BATCH}.bim" \
        "${INPUT_MAP_DIR}"/genetic_map_GRCh37_chr{1..22}.txt \
        > "${OUTPUT_DIR_PLINK_VALIDATION}/${BATCH}_fi.bim"

    "${HOME}/ibis/ibis" \
        "${OUTPUT_DIR_PLINK_VALIDATION}/${BATCH}.bed" \
        "${OUTPUT_DIR_PLINK_VALIDATION}/${BATCH}_fi.bim" \
        "${OUTPUT_DIR_PLINK_VALIDATION}/${BATCH}.fam" \
        -f "${OUTPUT_DIR_VALIDATION}/${BATCH}"
done