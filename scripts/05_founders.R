library(data.table)

# Identify relatives in VCF

project_dir <- path.expand("~/1000g-ibd-simulations")
setwd(project_dir)

related_file <- "data/raw/20140625_related_individuals.txt"
vcf_dir <- "data/raw/1000Genomes_VCF"
output_dir <- "data/processed/samples"

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Check presence of related samples

related <- fread(
  related_file,
  sep = "\t",
  header = TRUE
)

related_samples <- unique(related$Sample)
related_samples <- related_samples[!is.na(related_samples) & related_samples != ""]

fwrite(
  related,
  file.path(output_dir, "1000G_related_samples.csv")
)

# VCF for arbitrary chromosome to check if related samples are present
vcf_file <- file.path(vcf_dir, "ALL.chr1.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz")

sample_ids <- system2(
  "bcftools",
  args = c("query", "-l", vcf_file),
  stdout = TRUE
)

related_present <- intersect(
  related_samples,
  sample_ids
)


related_absent <- setdiff(
  related_samples,
  sample_ids
)

founder_samples <- setdiff(
  sample_ids,
  related_samples
)

if (length(intersect(founder_samples, related_samples)) > 0) {
  stop("Related individuals remain in the founder sample list.")
}

if (length(founder_samples) + length(related_present) != length(sample_ids)) {
  stop("Sample counts do not reconcile.")
}


fwrite(
  data.table(Sample = founder_samples),
  file.path(output_dir, "1000G_founder_samples.txt"),
  sep = "\t",
  col.names = FALSE
)

# Prepare extraction of founder samples
# Retain variants from 04_match.R (mapped to GSA)
# Retain unrelated samples
marker_file <- "data/processed/manifest/GSA_autosomal_harmonized_matched_variants.tsv"
sample_file <- "data/processed/samples/1000G_founder_samples.txt"
output_dir <- "data/processed/founder_vcf/positions"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

markers <- fread(marker_file)
markers[, CHR := as.integer(CHR)]
markers[, POS := as.integer(POS)]

if (anyNA(markers$CHR) || anyNA(markers$POS)) {
  stop("Missing or invalid chromosome/position values.")
}

if (any(!markers$CHR %in% 1:22)) {
  stop("Unexpected chromosome values.")
}

if (any(markers$POS <= 0)) {
  stop("Invalid genomic positions.")
}

if (anyDuplicated(markers[, .(CHR, POS)])) {
  stop("Duplicate marker positions detected.")
}

samples <- fread(
  sample_file,
  header = FALSE,
  col.names = "Sample"
)

# File to be used by bcftools to filter samples
writeLines(
  samples$Sample,
  "data/processed/founder_vcf/founder_samples.txt"
)

# Files to be used by bcftools to filter positions

for (chr in 1:22) {
  chr_markers <- markers[CHR == chr]
  
  positions <- unique(chr_markers[,.(CHR,POS)])
  setorder(positions, POS)
  
  positions_out <- positions[
    ,
    .(
      CHR,
      FROM = POS,
      TO = POS
    )
  ]
  
  output_file <- file.path(
    output_dir,
    sprintf("GSA_chr%d_final_positions.tsv",chr)
  )
  
  fwrite(positions_out,
         output_file,
         sep = "\t",
         col.names = FALSE)
  
}

