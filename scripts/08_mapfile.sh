cd ~/1000g-ibd-simulations

RAW_DIR="data/raw/genetic_maps"
OUTPUT_DIR="data/processed/genetic_maps"

mkdir -p "$RAW_DIR" "$OUTPUT_DIR"

# Download genetic maps
wget -O "$RAW_DIR/Refined_genetic_map_b37.tar.gz" \
  https://github.com/cbherer/Bherer_etal_SexualDimorphismRecombination/raw/master/Refined_genetic_map_b37.tar.gz

# Extract archive
tar -xvzf "$RAW_DIR/Refined_genetic_map_b37.tar.gz" -C "$RAW_DIR"

# Create combined male/female map
OUTPUT="${OUTPUT_DIR}/refined_mf.simmap"

printf "#chr\tpos\tmale_cM\tfemale_cM\n" > "$OUTPUT"

for chr in {1..22}; do
  paste \
    "$RAW_DIR/Refined_genetic_map_b37/male_chr${chr}.txt" \
    "$RAW_DIR/Refined_genetic_map_b37/female_chr${chr}.txt" \
    | awk -v OFS="\t" 'NR > 1 && $2 == $6 {print $1,$2,$4,$8}' \
    | sed 's/^chr//' >> "$OUTPUT"
done

echo "Genetic map created: $OUTPUT"
