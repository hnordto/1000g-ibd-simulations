#!/bin/bash

set -euo pipefail

cd ~/1000g-ibd-simulations

OUTPUT_DIR="data/raw/1000Genomes_VCF"

mkdir -p ${OUTPUT_DIR}

BASE="https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502"

for CHR in {1..22}; do
    FILE="${OUTPUT_DIR}/ALL.chr${CHR}.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz"
    
    echo "Downloading chromsome ${CHR}..."
    
    wget -c "${BASE}/${FILE}"
    wget -c "${BASE}/${FILE}.tbi"
done

echo "All chromsome VCF files and indexes downloaded."