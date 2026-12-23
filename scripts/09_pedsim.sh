#!/bin/bash

set -euo pipefail

# Requires that ped-sim is downloaded and compiled in the $HOME directory.

PROJECT_DIR="${HOME}/1000g-ibd-simulations"

INPUT_VCF_TEST="${PROJECT_DIR}/data/processed/founder_vcf/GSA_founders_chromosomes_1-22_test.vcf.gz"
INPUT_VCF_VALIDATION="${PROJECT_DIR}/data/processed/founder_vcf/GSA_founders_chromosomes_1-22_validation.vcf.gz"
INPUT_DEF="${PROJECT_DIR}/data/relationships.def"
INPUT_DEF_DRYRUN="${PROJECT_DIR}/data/relationships_no_po.def"
INPUT_MAP="${PROJECT_DIR}/data/processed/genetic_maps/refined_mf.simmap"
INPUT_INTF="${HOME}/ped-sim/interfere/nu_p_campbell.tsv"
OUTPUT_DIR_TEST="${PROJECT_DIR}/data/simulations/pedsim/test/"
OUTPUT_DIR_VALIDATION="${PROJECT_DIR}/data/simulations/pedsim/validation/"
OUTPUT_DIR_DRYRUN="${PROJECT_DIR}/data/simulations/pedsim/dryrun"
N=10

mkdir -p "${OUTPUT_DIR_TEST}"
mkdir -p "${OUTPUT_DIR_DRYRUN}"
mkdir -p "${OUTPUT_DIR_VALIDATION}"

# Dry-run

"${HOME}/ped-sim/ped-sim" \
    -d "${INPUT_DEF_DRYRUN}" \
    -m "${INPUT_MAP}" \
    -o "${OUTPUT_DIR_DRYRUN}/relationships" \
    --pois \
    --dry_run

"${HOME}/ped-sim/plot-fam.R" "${OUTPUT_DIR_DRYRUN}/relationships-everyone"


for ((batch=1; batch<=N; batch++)); do
    "${HOME}/ped-sim/ped-sim" \
        -d "${INPUT_DEF}" \
        -m "${INPUT_MAP}" \
        -i "${INPUT_VCF_TEST}" \
        -o "${OUTPUT_DIR_TEST}/batch_temp_${batch}" \
        --intf "${INPUT_INTF}" \
        --seed $((20261011+batch))

    bcftools query -l "${OUTPUT_DIR_TEST}/batch_temp_${batch}.vcf.gz" |
    awk '/^(parent|maternal-grandparent|paternal-grandparent)[0-9]+_g1-b1-s1$/ {next} {print}' > "${OUTPUT_DIR_TEST}/keep_samples.txt"
    
    bcftools view \
        -S "${OUTPUT_DIR_TEST}/keep_samples.txt" \
        -Oz \
        -o "${OUTPUT_DIR_TEST}/batch_${batch}.vcf.gz" \
        "${OUTPUT_DIR_TEST}/batch_temp_${batch}.vcf.gz"
done

for ((batch=1; batch<=N; batch++)); do
    "${HOME}/ped-sim/ped-sim" \
        -d "${INPUT_DEF}" \
        -m "${INPUT_MAP}" \
        -i "${INPUT_VCF_VALIDATION}" \
        -o "${OUTPUT_DIR_VALIDATION}/batch_temp_${batch}" \
        --intf "${INPUT_INTF}" \
        --seed $((05122026+batch))

    bcftools query -l "${OUTPUT_DIR_VALIDATION}/batch_temp_${batch}.vcf.gz" |
    awk '/^(parent|maternal-grandparent|paternal-grandparent)[0-9]+_g1-b1-s1$/ {next} {print}' > "${OUTPUT_DIR_VALIDATION}/keep_samples.txt"
    
    bcftools view \
        -S "${OUTPUT_DIR_VALIDATION}/keep_samples.txt" \
        -Oz \
        -o "${OUTPUT_DIR_VALIDATION}/batch_${batch}.vcf.gz" \
        "${OUTPUT_DIR_VALIDATION}/batch_temp_${batch}.vcf.gz"
done
