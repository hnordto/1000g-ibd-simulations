#!/bin/bash

set -euo pipefail

PROJECT_DIR="${HOME}/1000g-ibd-simulations"

INPUT_VCF="${PROJECT_DIR}/data/processed/founder_vcf/GSA_founders_chromosomes_1-22.vcf.gz"
OUTPUT_DIR="${PROJECT_DIR}/data/processed/founder_vcf/"
OUTPUT_DIR_SAMPLES="${PROJECT_DIR}/data"
N=980
SEED=05122026

# Get sample IDs
bcftools query -l "${INPUT_VCF}" > "${OUTPUT_DIR}/all_samples.txt"

python3 - "$N" "$SEED" << 'PY'
import random
import sys
import os

n = int(sys.argv[1])
seed = int(sys.argv[2])

with open(os.path.expanduser("~/1000g-ibd-simulations/data/processed/founder_vcf/all_samples.txt")) as f:
    samples = [line.strip() for line in f]

if len(samples) < n:
    sys.exit("Error")

rng = random.Random(seed)
selected = set(rng.sample(samples,n))

with open(os.path.expanduser("~/1000g-ibd-simulations/data/processed/founder_vcf/selected_980.txt"), "w") as f:
    f.write("\n".join(s for s in samples if s in selected) + "\n")

with open(os.path.expanduser("~/1000g-ibd-simulations/data/processed/founder_vcf/remaining.txt"), "w") as f:
    f.write("\n".join(s for s in samples if not s in selected) + "\n")
PY

bcftools view \
    -S "${OUTPUT_DIR}/selected_980.txt" \
    -Oz \
    -o "${OUTPUT_DIR}/GSA_founders_chromosomes_1-22_validation.vcf.gz" \
    "${INPUT_VCF}"

bcftools view \
    -S "${OUTPUT_DIR}/remaining.txt" \
    -Oz \
    -o "${OUTPUT_DIR}/GSA_founders_chromosomes_1-22_test.vcf.gz" \
    "${INPUT_VCF}"

bcftools index -f -t "${OUTPUT_DIR}/GSA_founders_chromosomes_1-22_validation.vcf.gz"
bcftools index -f -t "${OUTPUT_DIR}/GSA_founders_chromosomes_1-22_test.vcf.gz"

echo "Selected samples:"
bcftools query -l "${OUTPUT_DIR}/GSA_founders_chromosomes_1-22_validation.vcf.gz" | wc -l

echo "Remaining samples:"
bcftools query -l  "${OUTPUT_DIR}/GSA_founders_chromosomes_1-22_test.vcf.gz" | wc -l
