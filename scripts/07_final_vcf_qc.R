library(data.table)

project_dir <- "~/1000g-ibd-simulations"
setwd(project_dir)

# Input files
vcf <- "data/processed/founder_vcf/GSA_founders_chromosomes_1-22.vcf.gz"
marker_file <- "data/processed/manifest/GSA_autosomal_harmonized_matched_variants.tsv"
sample_file <- "data/processed/founder_vcf/founder_samples.txt"
output_dir <- "data/processed/founder_vcf/QC"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# Check input files
if (!file.exists(vcf)) stop("Genome-wide VCF not found.")
if (!file.exists(paste0(vcf, ".tbi"))) stop("VCF index not found.")

# Read expected markers and founders
markers <- fread(marker_file)
founders <- readLines(sample_file)

markers[, CHR := as.integer(CHR)]
markers[, POS := as.integer(POS)]

# Validate expected founder samples
if (
  length(founders) == 0L ||
  anyNA(founders) ||
  any(founders == "") ||
  anyDuplicated(founders)
) {
  stop("Invalid or duplicated founder sample IDs.")
}

# Validate expected marker positions
if (
  anyNA(markers$CHR) ||
  anyNA(markers$POS) ||
  any(!markers$CHR %in% 1:22) ||
  any(markers$POS <= 0)
) {
  stop("Invalid expected marker positions.")
}

if (anyDuplicated(markers[, .(CHR, POS)])) {
  stop("Duplicate positions in harmonized marker panel.")
}

if (!setequal(markers$CHR, 1:22)) {
  stop("Expected marker panel does not contain all 22 autosomes.")
}

cat("\nExpected markers:", nrow(markers), "\n")
cat("Expected founder samples:", length(founders), "\n")

# Variant metadata

# Extract variant information from concatenated VCF
variant_info <- system2(
  "bcftools",
  args = c(
    "query",
    "-f",
    shQuote("%CHROM\t%POS\t%REF\t%ALT\n"),
    shQuote(vcf)
  ),
  stdout = TRUE
)

if (
  length(variant_info) == 0L ||
  !is.null(attr(variant_info, "status"))
) {
  stop("Could not read variant information from VCF.")
}

variant_dt <- fread(
  text = variant_info,
  sep = "\t",
  header = FALSE,
  col.names = c("CHR", "POS", "REF", "ALT")
)

rm(variant_info)

variant_dt[, CHR := as.integer(CHR)]
variant_dt[, POS := as.integer(POS)]

if (
  anyNA(variant_dt$CHR) ||
  anyNA(variant_dt$POS) ||
  any(variant_dt$POS <= 0)
) {
  stop("Invalid chromosome or position values in VCF.")
}

# Expected and extracted marker positions
expected_positions <- markers[, .(CHR, POS)]
extracted_positions <- variant_dt[, .(CHR, POS)]

# Missing positions
missing_positions <- fsetdiff(
  expected_positions,
  extracted_positions
)

# Unexpected positions
unexpected_positions <- fsetdiff(
  extracted_positions,
  expected_positions
)

# Duplicate positions
duplicate_positions <- variant_dt[
  duplicated(variant_dt, by = c("CHR", "POS")) |
    duplicated(
      variant_dt,
      by = c("CHR", "POS"),
      fromLast = TRUE
    )
]

# Check variant count
correct_variant_count <- (
  nrow(variant_dt) == nrow(markers)
)

# Check ordinary biallelic SNPs
valid_biallelic_SNPs <- (
  all(variant_dt$REF %chin% c("A", "C", "G", "T")) &&
    all(variant_dt$ALT %chin% c("A", "C", "G", "T")) &&
    all(variant_dt$REF != variant_dt$ALT)
)

# Compare REF and ALT alleles
allele_check <- merge(
  markers[, .(CHR, POS, REF, ALT)],
  variant_dt[, .(CHR, POS, REF, ALT)],
  by = c("CHR", "POS"),
  suffixes = c("_expected", "_extracted")
)

ref_match <- (
  nrow(allele_check) == nrow(markers) &&
    all(allele_check$REF_expected == allele_check$REF_extracted)
)

alt_match <- (
  nrow(allele_check) == nrow(markers) &&
    all(allele_check$ALT_expected == allele_check$ALT_extracted)
)

# Identify allele mismatches
allele_mismatches <- allele_check[
  is.na(REF_expected) |
    is.na(REF_extracted) |
    is.na(ALT_expected) |
    is.na(ALT_extracted) |
    REF_expected != REF_extracted |
    ALT_expected != ALT_extracted
]

# Sample QC

samples <- system2(
  "bcftools",
  args = c(
    "query",
    "-l",
    shQuote(vcf)
  ),
  stdout = TRUE
)

if (
  length(samples) == 0L ||
  !is.null(attr(samples, "status"))
) {
  stop("Could not read sample IDs from VCF.")
}

correct_sample_count <- (
  length(samples) == length(founders)
)

correct_sample_identity <- setequal(
  samples,
  founders
)

correct_sample_order <- identical(
  samples,
  founders
)

unique_samples <- !anyDuplicated(samples)

missing_samples <- setdiff(
  founders,
  samples
)

unexpected_samples <- setdiff(
  samples,
  founders
)

# Chromosome-specific variant counts

expected_counts <- markers[
  ,
  .(Expected_variants = .N),
  by = CHR
]

extracted_counts <- variant_dt[
  ,
  .(Extracted_variants = .N),
  by = CHR
]

chromosome_counts <- merge(
  expected_counts,
  extracted_counts,
  by = "CHR",
  all = TRUE
)

chromosome_counts[
  is.na(Expected_variants),
  Expected_variants := 0L
]

chromosome_counts[
  is.na(Extracted_variants),
  Extracted_variants := 0L
]

chromosome_counts[, Difference :=
                    Extracted_variants - Expected_variants
]

chromosome_counts[, Count_correct :=
                    Expected_variants == Extracted_variants
]

setorder(chromosome_counts, CHR)

correct_chromosome_counts <- all(
  chromosome_counts$Count_correct
)

correct_chromosomes <- setequal(
  variant_dt$CHR,
  1:22
)

# Summary

metadata_checks <- c(
  Variant_count = correct_variant_count,
  No_missing_positions = nrow(missing_positions) == 0L,
  No_unexpected_positions = nrow(unexpected_positions) == 0L,
  Unique_positions = nrow(duplicate_positions) == 0L,
  REF_match = ref_match,
  ALT_match = alt_match,
  Valid_biallelic_SNPs = valid_biallelic_SNPs,
  All_autosomes_present = correct_chromosomes,
  Chromosome_counts_correct = correct_chromosome_counts,
  Sample_count_correct = correct_sample_count,
  Sample_identity_correct = correct_sample_identity,
  Sample_order_correct = correct_sample_order,
  Unique_samples = unique_samples
)

metadata_checks[is.na(metadata_checks)] <- FALSE

metadata_passed <- all(metadata_checks)

metadata_check_table <- data.table(
  Check = names(metadata_checks),
  Result = ifelse(metadata_checks, "PASS", "FAIL")
)

metadata_qc_summary <- data.table(
  Expected_variants = nrow(markers),
  Extracted_variants = nrow(variant_dt),
  Expected_samples = length(founders),
  Extracted_samples = length(samples),
  Missing_positions = nrow(missing_positions),
  Unexpected_positions = nrow(unexpected_positions),
  Duplicate_positions = uniqueN(
    duplicate_positions[, .(CHR, POS)]
  ),
  Allele_mismatches = nrow(allele_mismatches),
  Missing_samples = length(missing_samples),
  Unexpected_samples = length(unexpected_samples),
  REF_match = ref_match,
  ALT_match = alt_match,
  Valid_biallelic_SNPs = valid_biallelic_SNPs,
  All_autosomes_present = correct_chromosomes,
  Chromosome_counts_correct = correct_chromosome_counts,
  Sample_count_correct = correct_sample_count,
  Sample_identity_correct = correct_sample_identity,
  Sample_order_correct = correct_sample_order,
  Unique_samples = unique_samples,
  All_checks_passed = metadata_passed
)

# Print metadata QC results
cat("\n========================================\n")
cat("METADATA AND SAMPLE QC SUMMARY\n")
cat("========================================\n")

print(metadata_check_table)
print(metadata_qc_summary)
print(chromosome_counts)

# Stop before genotype QC if metadata QC fails
if (!metadata_passed) {
  stop(
    "Metadata or sample QC failed. Investigate before proceeding."
  )
}

cat("\nAll metadata and sample QC checks passed.\n")

# Genotype QC
genotype_file <- file.path(
  output_dir,
  "founder_genotype_counts.tsv"
)

# Get genotype counts
command <- sprintf(
  paste0(
    "set -o pipefail; ",
    "bcftools query -f %s %s | ",
    "awk '{for (i=1; i<=NF; i++) counts[$i]++} ",
    "END {for (gt in counts) ",
    "printf \"%%s\\t%%.0f\\n\", gt, counts[gt]}' > %s"
  ),
  shQuote("[%GT\t]\n"),
  shQuote(vcf),
  shQuote(genotype_file)
)

exit_status <- system2(
  "bash",
  args = c("-c", shQuote(command))
)

if (exit_status != 0L) {
  stop("Failed to extract genotype counts.")
}

if (
  !file.exists(genotype_file) ||
  file.info(genotype_file)$size == 0
) {
  stop("Genotype count file is missing or empty.")
}

# Read aggregated genotype counts
genotype_counts <- fread(
  genotype_file,
  header = FALSE,
  sep = "\t",
  col.names = c("Genotype", "Count"),
  colClasses = c("character", "numeric")
)

if (
  anyNA(genotype_counts$Count) ||
  any(genotype_counts$Count <= 0) ||
  anyDuplicated(genotype_counts$Genotype)
) {
  stop("Invalid aggregated genotype counts.")
}

genotype_counts[, Percentage :=
                  100 * Count / sum(Count)
]

setorder(genotype_counts, -Count)

# Genotype encodings

phased_genotypes <- c(
  "0|0",
  "0|1",
  "1|0",
  "1|1"
)

unphased_genotypes <- c(
  "0/0",
  "0/1",
  "1/0",
  "1/1"
)

genotype_counts[, Status := fcase(
  Genotype %chin% phased_genotypes,
  "phased",

  Genotype %chin% unphased_genotypes,
  "unphased",

  grepl(
    "^([01.]\\|[01.]|[01.]/[01.]|\\.)$",
    Genotype
  ) & grepl("\\.", Genotype),
  "missing_or_partially_missing",

  default = "invalid"
)]

# Genotype counts by status
genotype_summary <- genotype_counts[
  ,
  .(Count = sum(Count)),
  by = Status
]

genotype_summary[, Percentage :=
                   100 * Count / sum(Count)
]

# count consistency
expected_genotypes <-
  as.numeric(nrow(markers)) * length(founders)

observed_genotypes <- sum(genotype_counts$Count)

correct_genotype_count <- (
  expected_genotypes == observed_genotypes
)

# Phasing, missingness, genotype validity

n_phased <- genotype_counts[
  Status == "phased",
  sum(Count)
]

n_unphased <- genotype_counts[
  Status == "unphased",
  sum(Count)
]

n_missing <- genotype_counts[
  Status == "missing_or_partially_missing",
  sum(Count)
]

n_invalid <- genotype_counts[
  Status == "invalid",
  sum(Count)
]

missingness_rate <- n_missing / observed_genotypes

phased_rate <- n_phased / observed_genotypes

# Genotype summary

genotype_checks <- c(
  Genotype_count_correct = correct_genotype_count,
  No_unphased_genotypes = n_unphased == 0,
  No_missing_genotypes = n_missing == 0,
  No_invalid_genotypes = n_invalid == 0
)

genotype_checks[is.na(genotype_checks)] <- FALSE

genotype_passed <- all(genotype_checks)

genotype_check_table <- data.table(
  Check = names(genotype_checks),
  Result = ifelse(genotype_checks, "PASS", "FAIL")
)

genotype_qc_summary <- data.table(
  Expected_genotypes = expected_genotypes,
  Observed_genotypes = observed_genotypes,
  Genotype_count_correct = correct_genotype_count,
  Phased_genotypes = n_phased,
  Unphased_genotypes = n_unphased,
  Missing_genotypes = n_missing,
  Invalid_genotypes = n_invalid,
  Missingness_rate = missingness_rate,
  Phased_rate = phased_rate,
  All_checks_passed = genotype_passed
)

cat("\nObserved genotype encodings:\n")
print(genotype_counts)

cat("\nGenotype status summary:\n")
print(genotype_summary)

cat("\nGenotype QC checks:\n")
print(genotype_check_table)

cat("\nGenotype QC summary:\n")
print(genotype_qc_summary)


# Final summary

all_passed <- metadata_passed && genotype_passed

final_qc_summary <- data.table(
  Total_variants = nrow(variant_dt),
  Total_founders = length(samples),
  Total_genotypes = observed_genotypes,
  Missingness_rate = missingness_rate,
  Phased_rate = phased_rate,
  Metadata_QC_passed = metadata_passed,
  Genotype_QC_passed = genotype_passed,
  All_QC_passed = all_passed
)

print(final_qc_summary)

cat("\nTotal retained variants:",
    nrow(variant_dt), "\n")

cat("Total founder samples:",
    length(samples), "\n")

cat("Total genotype calls:",
    format(observed_genotypes, scientific = FALSE), "\n")

cat("Missingness rate:",
    missingness_rate, "\n")

cat("Phased genotype rate:",
    phased_rate, "\n")

cat("\nQC reports saved in:",
    output_dir, "\n")

if (!all_passed) {
  stop(
    "QC FAILURE: Founder VCF did not pass all QC checks."
  )
}
