library(data.table)

setwd("~/1000g-ibd-simulations")

input_dir <- "data/processed/manifest"
output_dir <- input_dir

# Define allele complement function
complement <- function(allele) {
  chartr("ACGT", "TGCA", allele)
}

# "Good" allele matching statuses when comparing manifest and VCF variants for compability
good_statuses <- c(
  "direct_allele_match",
  "complementary_allele_match",
  "palindromic_match_orientation_ambiguous"
)

for (chr in 1:22) {
  manifest_file <- sprintf(
    "%s/GSA_chr%d_manifest.csv", input_dir, chr
  )
  
  variants_file <- sprintf(
    "%s/GSA_chr%d_variants.tsv", input_dir, chr
  )
  
  # Read manifest (GSA) and variants matched to its corresponding positions
  manifest = fread(manifest_file)
  variants <- fread(
    variants_file,
    header = FALSE, 
    sep = "\t",
    col.names = c("CHR", "POS", "ID", "REF", "ALT")
  )
  
  # Transform manifest file to format suitable for matching to VCF
  manifest[, `:=`(
    CHR = as.character(Chr),
    POS = as.integer(MapInfo),
    GSA_A1 = substr(SNP, 2, 2),
    GSA_A2 = substr(SNP, 4, 4)
  )]
  
  manifest <- manifest[
    GSA_A1 %chin% c("A", "C", "G", "T") &
      GSA_A2 %chin% c("A", "C", "G", "T") &
      GSA_A1 != GSA_A2
  ]
  
  # Minor structural changes to VCF
  variants[, `:=` (
    CHR = as.character(CHR),
    POS = as.integer(POS),
    REF = toupper(REF),
    ALT = toupper(ALT)
  )]
  
  # Identity ordinary biallelic alleles in VCF
  # Since matching is done on position, non-SNP entries are present
  variants[, is_biallelic_SNP :=
             REF %chin% c("A", "C", "G", "T") &
             ALT %chin% c("A", "C", "G", "T") &
             nchar(REF) == 1 &
             nchar(ALT) == 1 &
             REF != ALT
  ]
  
  # Join manifest and variants per position (match)
  comparison <- merge(
    manifest,
    variants,
    by = c("CHR", "POS"),
    all.x = TRUE,
    allow.cartesian = TRUE
  )
  
  # HARMONIZATION
  
  # Variable for the status of allele
  comparison[, allele_status := NA_character_]
  
  # Identify palindromic SNPs
  # I.e. that the two possible alleles are complementary base pairs
  comparison[, is_palindromic :=
               (GSA_A1 == "A" & GSA_A2 == "T") |
               (GSA_A1 == "T" & GSA_A2 == "A") |
               (GSA_A1 == "C" & GSA_A2 == "G") |
               (GSA_A1 == "G" & GSA_A2 == "C")
  ]
  
  # Checking whether GSA alleles are compatible with VCF files
  # Status updated according to compatibility status
  comparison[
    is_biallelic_SNP == TRUE,
    allele_status := {
      gsa_pair <- paste(sort(c(GSA_A1, GSA_A2)), collapse = "")
      vcf_pair <- paste(sort(c(REF, ALT)), collapse = "")
      
      complement_pair <- paste(
        sort(complement(c(GSA_A1,GSA_A2))),
        collapse = ""
      )
      
      if (is_palindromic[1] && gsa_pair == vcf_pair) {
        "palindromic_match_orientation_ambiguous"
      } else if (gsa_pair == vcf_pair) {
        "direct_allele_match"
      } else if (complement_pair == vcf_pair) {
        "complementary_allele_match"
      } else {
        "incompatible_alleles"
      }
    },
    by = .I
  ]
  
  marker_summary <- comparison[
    ,
    {
      n_records <- sum(!is.na(REF))
      n_biallelic <- sum(is_biallelic_SNP %in% TRUE)
      matching <- allele_status[allele_status %chin% good_statuses]
      
      final_status <- if(n_records > 1) {
        "multiple_VCF_records_requires_review"
      } else if (n_records == 0) {
        "no_1000G_record"
      } else if (n_biallelic == 0) {
        "no_compatible_biallelic_SNP"
      } else if (length(matching) == 1) {
        matching
      } else {
        "incompatible_alleles"
      }
      
      .(
        Number_of_VCF_records = n_records,
        Number_of_biallelic_SNPs = n_biallelic,
        Matching_status = final_status
      )
      
    },
    
    by = .(IlmnID, Name, CHR, POS, SNP, GSA_A1, GSA_A2)
    
  ]
  
  fwrite(comparison, file.path(output_dir, sprintf("GSA_chr%d_allele_comparison.csv",chr)))
  fwrite(marker_summary, file.path(output_dir, sprintf("GSA_chr%d_harmonization_report.csv",chr)))
  
  # Final markers to retain
  confirmed_markers <- marker_summary[
    Matching_status %chin% good_statuses
  ]
  
  # Uncomfirmed markers
  unconfirmed_markers <- marker_summary[
    !Matching_status %chin% good_statuses
  ]
  
  # Matched variants (to keep)
  matched_variants <- comparison[
    confirmed_markers,
    on = .(IlmnID, CHR, POS),
    nomatch = 0
  ]
  
  # Unmatched variants (to discard/investigate further)
  unmatched_variants <- comparison[
    unconfirmed_markers,
    on = .(IlmnID, CHR, POS),
    nomatch = 0
  ]
  
  stopifnot(
    nrow(marker_summary) == nrow(manifest),
    
    nrow(confirmed_markers) + 
      nrow(unconfirmed_markers) == nrow(manifest),
    
    nrow(matched_variants) == nrow(confirmed_markers),
    
    anyDuplicated(
      matched_variants,
      by = c("CHR", "POS")
    ) == 0L
  )
  
  fwrite(
    matched_variants,
    file.path(output_dir, sprintf("GSA_chr%d_matched_variants.tsv",chr)),
    sep = "\t"
  )
  
  fwrite(
    unmatched_variants,
    file.path(output_dir, sprintf("GSA_chr%d_unmatched_variants.tsv",chr)),
    sep = "\t"
  )
  
  cat("\nHARMONIZATION SUMMARY\n")
  print(marker_summary[, .N, by = Matching_status][order(-N)])
  
  cat("\nTotal GSA markers:", nrow(marker_summary), "\n")
  cat("Retained markers:", nrow(confirmed_markers), "\n")
  cat("Other unmatched markers:", nrow(unconfirmed_markers), "\n")
  cat("\nReports saved in:", output_dir, "\n")
  
  
} 

# QC

all_statuses <- c(
  good_statuses,
  "no_1000G_record",
  "no_compatible_biallelic_SNP",
  "incompatible_alleles",
  "multiple_VCF_records_requires_review"
)

qc_results <- list()
combined_matched <- list()
all_passed <- TRUE
for (chr in 1:22) {
  cat("\n========================================\n")
  cat("QC CHROMOSOME", chr, "\n")
  cat("========================================\n")
  
  # Input files
  manifest_file <- sprintf(
    "%s/GSA_chr%d_manifest.csv", input_dir, chr
  )
  
  report_file <- sprintf(
    "%s/GSA_chr%d_harmonization_report.csv", input_dir, chr
  )
  
  matched_file <- sprintf(
    "%s/GSA_chr%d_matched_variants.tsv", input_dir, chr
  )
  
  # Check file existence
  required_files <- c(
    manifest_file,
    report_file,
    matched_file
  )
  
  if (!all(file.exists(required_files))) {
    missing_files <- required_files[!file.exists(required_files)]
    
    print(missing_files)
    
    stop(
      paste("Missing required files for chromosome", chr)
    )
  }
  
  manifest <- fread(manifest_file)
  report <- fread(report_file)
  matched <- fread(matched_file)
  
  n_manifest <- nrow(manifest)
  n_report <- nrow(report)
  n_matched <- nrow(matched)
  
  check_marker_count <- n_manifest == n_report
  
  check_statuses <- (
    !anyNA(report$Matching_status) &&
      all(report$Matching_status %chin% all_statuses)
  )
  
  
  retained_report <- report[
    Matching_status %chin% good_statuses
  ]

  
  check_retained_count <- nrow(retained_report) == n_matched
  
  check_biallelic <- (
    "is_biallelic_SNP" %in% names(matched) &&
      all(!is.na(matched$is_biallelic_SNP)) &&
      all(as.logical(matched$is_biallelic_SNP))
  )
  
  check_valid_alleles <- (
    all(!is.na(matched$REF)) &&
      all(!is.na(matched$ALT)) &&
      all(matched$REF %chin% c("A", "C", "G", "T")) &&
      all(matched$ALT %chin% c("A", "C", "G", "T")) &&
      all(matched$REF != matched$ALT)
  )
  
  check_one_record <- (
    "Number_of_VCF_records" %in% names(retained_report) &&
      all(retained_report$Number_of_VCF_records == 1)
  )
  
  check_unique_ids <- (
    !anyDuplicated(matched$IlmnID)
  )
  
  check_unique_positions <- (
    !anyDuplicated(matched[, .(CHR, POS)])
  )
  
  check_chromosome <- (
    all(as.character(matched$CHR) == as.character(chr)) &&
      all(as.character(report$CHR) == as.character(chr))
  )
  
  check_matched_status <- (
    "allele_status" %in% names(matched) &&
      all(matched$allele_status %chin% good_statuses)
  )
  
  check_manifest_identity <- (
    !anyDuplicated(manifest$IlmnID) &&
      !anyDuplicated(report$IlmnID) &&
      setequal(manifest$IlmnID, report$IlmnID)
  )
  
  check_retained_identity <- (
    fsetequal(
      retained_report[, .(IlmnID, CHR, POS)],
      matched[, .(IlmnID, CHR, POS)]
    )
  )
  
  check_allele_compatibility <- all(
    with(matched, 
         (
           (GSA_A1 == REF & GSA_A2 == ALT) |
             (GSA_A1 == ALT & GSA_A2 == REF)
         ) |
           (
             (chartr("ACGT", "TGCA", GSA_A1) == REF &
                chartr("ACGT", "TGCA", GSA_A2) == ALT) |
               (chartr("ACGT", "TGCA", GSA_A1) == ALT &
                  chartr("ACGT", "TGCA", GSA_A2) == REF)
           )
    )
  )
  
  checks <- c(
    marker_count = check_marker_count,
    valid_statuses = check_statuses,
    retained_count = check_retained_count,
    biallelic_SNPs = check_biallelic,
    valid_alleles = check_valid_alleles,
    one_VCF_record = check_one_record,
    unique_marker_IDs = check_unique_ids,
    unique_positions = check_unique_positions,
    chromosome_consistency = check_chromosome,
    matched_statuses = check_matched_status,
    manifest_identity = check_manifest_identity,
    retained_identity = check_retained_identity,
    allele_compatibility = check_allele_compatibility
    
  )
  
  checks[is.na(checks)] <- FALSE
  
  print(data.table(
    Check = names(checks),
    Result = ifelse(checks, "PASS", "FAIL")
  ))
  
  cat("\nGSA markers:", n_manifest, "\n")
  cat("Retained markers:", n_matched, "\n")
  cat("Excluded or unresolved markers:",
      n_manifest - n_matched, "\n")
  
  # Store results
  qc_results[[chr]] <- data.table(
    Chromosome = chr,
    GSA_markers = n_manifest,
    Retained_markers = n_matched,
    Excluded_markers = n_manifest - n_matched,
    All_checks_passed = all(checks)
  )
  
  combined_matched[[chr]] <- matched
  
  if (!all(checks)) {
    all_passed <- FALSE
  }
}

qc_summary <- rbindlist(qc_results)

cat("\n========================================\n")
cat("GENOME-WIDE QC SUMMARY\n")
cat("========================================\n")

print(qc_summary)

cat("\nTotal GSA markers:",
    sum(qc_summary$GSA_markers), "\n")

cat("Total retained markers:",
    sum(qc_summary$Retained_markers), "\n")

cat("Total excluded or unresolved markers:",
    sum(qc_summary$Excluded_markers), "\n")

if (all_passed) {
  
  combined <- rbindlist(combined_matched)
  
  genome_unique_ids <- !anyDuplicated(combined$IlmnID)
  
  genome_unique_positions <- !anyDuplicated(
    combined[, .(CHR, POS)]
  )
  
  cat("\nGenome-wide unique marker IDs:",
      genome_unique_ids, "\n")
  
  cat("Genome-wide unique positions:",
      genome_unique_positions, "\n")
  
  if (!genome_unique_ids || !genome_unique_positions) {
    all_passed <- FALSE
  }
}

fwrite(
  qc_summary,
  sprintf("%s/GSA_harmonization_QC_summary.csv", output_dir)
)

if (all_passed) {
  
  cat("\n========================================\n")
  cat("ALL GENOME-WIDE QC CHECKS PASSED\n")
  cat("========================================\n")
  
} else {
  
  cat("\n========================================\n")
  cat("QC FAILED: REVIEW THE CHECKS ABOVE\n")
  cat("========================================\n")
  
  stop("Genome-wide harmonization QC did not pass.")
}

# Combine markers to a single genome-wide file

matched_files <- sprintf(
  "%s/GSA_chr%d_matched_variants.tsv",
  input_dir,
  1:22
)

matched_list <- lapply(matched_files, fread)

combined <- rbindlist(matched_list)

stopifnot(
  all(combined$allele_status %chin% good_statuses)
)

stopifnot(
  all(combined$is_biallelic_SNP == TRUE)
)

stopifnot(
  !anyDuplicated(combined$IlmnID)
)

stopifnot(
  !anyDuplicated(combined[, .(CHR, POS)])
)

stopifnot(
  setequal(unique(as.integer(combined$CHR)), 1:22)
)

qc_summary <- fread(
  file.path(input_dir, "GSA_harmonization_QC_summary.csv")
)

expected_total <- sum(qc_summary$Retained_markers)

stopifnot(nrow(combined) == expected_total)

combined[, CHR := as.integer(CHR)]

setorder(combined, CHR, POS)

output_file <- file.path(output_dir, "GSA_autosomal_harmonized_matched_variants.tsv")

fwrite(combined, output_file, sep = "\t")
