#!/bin/bash

set -euo pipefail

cd ~/1000g-ibd-simulations

INPUT_DIR="data/processed/manifest"
VCF_DIR="data/raw/1000Genomes_VCF"

MAF=0.001

for CHR in {1..22}; do
    echo "Extracting chromosome ${CHR}"
    
    VCF="${VCF_DIR}/ALL.chr${CHR}.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz"
  
    POSITIONS="${INPUT_DIR}/GSA_chr${CHR}_positions.tsv"
    
    OUTPUT="${INPUT_DIR}/GSA_chr${CHR}_variants.tsv"
    
    bcftools view \
        -R "$POSITIONS" \
        -q "${MAF}:minor" \
        -Ou "$VCF" |
    bcftools query \
        -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\n' \
        > "$OUTPUT"
done

echo "Extraction completed for chromosomes 1-22."