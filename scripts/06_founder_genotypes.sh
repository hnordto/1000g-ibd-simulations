#!/bin/bash

set -euo pipefail

cd ~/1000g-ibd-simulations

VCF_DIR="data/raw/1000Genomes_VCF"
POSITION_DIR="data/processed/founder_vcf/positions"
SAMPLE_FILE="data/processed/founder_vcf/founder_samples.txt"
OUTPUT_DIR="data/processed/founder_vcf"

for CHR in {1..22}; do

    echo "Extracting chromosome $CHR"
    
     VCF="${VCF_DIR}/ALL.chr${CHR}.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz"
     
     POSITIONS="${POSITION_DIR}/GSA_chr${CHR}_final_positions.tsv"
     
     OUTPUT="${OUTPUT_DIR}/GSA_chr${CHR}_founders.vcf.gz"
      
      bcftools view \
        --regions-overlap 0 \
        -R "$POSITIONS" \
        -q 0.001:minor \
        -Ou "$VCF" |
    bcftools view \
        -S "$SAMPLE_FILE" \
        -Oz \
        -o "$OUTPUT"
        
      bcftools index -t "$OUTPUT"
      
      echo "Finished chromosome $CHR"
done

VCF_DIR="data/processed/founder_vcf"
OUTPUT="${VCF_DIR}/GSA_founders_chromosomes_1-22.vcf.gz"

VCF_FILES=()

for CHR in {1..22}; do
    VCF="${VCF_DIR}/GSA_chr${CHR}_founders.vcf.gz"
    if [[ ! -f "$VCF" ]]; then
        echo "ERROR: missing VCF: $VCF"
    fi
    
    if [[ ! -f "${VCF}.tbi" ]]; then
        echo "ERROR: Missing index: ${VCF}.tbi"
    fi
    
    VCF_FILES+=("$VCF")
done

echo "All 22 chromosome VCF found."
echo "Starting concatenation..."

bcftools concat \
  -Oz \
  -o "$OUTPUT" \
  "${VCF_FILES[@]}"

echo "Creating genome-wide VCF index..."

bcftools index -f -t "$OUTPUT"

echo "Concatenation completed successfully".
echo "Output: $OUTPUT"

#echo "Filter MAF>0.01"

#bcftools view -q 0.01:minor "${OUTPUT}" \
#-Oz -o "${OUTPUT_DIR}/GSA_founders_chromosome_1-22_maf001.vcf.gz"

#bcftools index -f -t ${OUTPUT_DIR}/GSA_founders_chromosome_1-22_maf001.vcf.gz"