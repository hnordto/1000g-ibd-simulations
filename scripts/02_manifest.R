# Prepare GSA v4.0 SNP manifest
# Genome build: GrC

library(data.table)

# Read raw manifest file for GSA v4.0
project_dir <- path.expand("~/1000g-ibd-simulations")

manifest_file <- file.path(
  project_dir, "data/raw/GSA-48v4-0_20085471_D1.csv"
)

output_dir <- file.path(
  project_dir, "data/processed/manifest"
)

dir.create(output_dir, recursive = TRUE, showWarnings = TRUE)

manifest <- fread(
  manifest_file,
  skip = "IlmnID",
  header = TRUE,
  fill = TRUE
)

required <- c("IlmnID", "Name", "GenomeBuild", "Chr", "MapInfo", "SNP")

if (!all(required %in% names(manifest))) {
  stop("Required manifest columns are missing.")
}

# Keep autosomal markers and verify chromosome build
manifest[, Chr := as.character(Chr)]
manifest[, MapInfo := as.integer(MapInfo)]

autosomal <- manifest[
  Chr %in% as.character(1:22) &
    GenomeBuild == 37 &
    !is.na(MapInfo) &
    MapInfo > 0
]

# Keep ordinary biallelic SNPs only
# Exclude CNVs and other non-SNP assay entries
autosomal[, valid_alleles :=
            grepl("^\\[[ACGT]/[ACGT]\\]$", SNP) &
            substr(SNP, 2, 2) != substr(SNP, 4, 4)
]
biallelic <- autosomal[valid_alleles == TRUE]

# Duplicate chromosome-position pairs
# Keep only unique allele definitions
duplicate_positions <- biallelic[
  duplicated(biallelic, by = c("Chr", "MapInfo")) |
    duplicated(biallelic, by = c("Chr", "MapInfo"), fromLast = TRUE)
]
duplicate_alleles <- duplicate_positions[
  ,
  .(
    Number_of_probes = .N,
    Number_of_allele_definitions = uniqueN(SNP)
  ),
  by = .(Chr, MapInfo)
]
identical_positions <- duplicate_alleles[
  Number_of_allele_definitions == 1,
  .(Chr, MapInfo)
]
different_positions <- duplicate_alleles[
  Number_of_allele_definitions > 1,
  .(Chr, MapInfo)
]
identical_probes <- biallelic[
  identical_positions,
  on = .(Chr, MapInfo),
  mult = "first"
]

nonduplicate_probes <- biallelic[
  !duplicated(biallelic, by = c("Chr", "MapInfo")) &
  !duplicated(biallelic, by = c("Chr", "MapInfo"), fromLast = TRUE)
]

autosomal_snps <- rbindlist(
  list(nonduplicate_probes, identical_probes),
  use.names = TRUE
)

duplicate_positions[, valid_alleles := NULL]

# Store SNPS and positions
setorder(autosomal_snps, Chr, MapInfo)

fwrite(autosomal_snps,
       file.path(output_dir, "GSA_autosomal_SNP_manifest.csv"))

positions <- unique(
  autosomal_snps[, .(Chr, MapInfo)]
)

setorder(positions, Chr, MapInfo)

fwrite(positions,
       file.path(output_dir, "GSA_autosomal_SNP_positions.tsv"),
       sep = "\t",
       col.names = FALSE)
cat("Autosomal SNP markers:", nrow(autosomal_snps), "\n")

# Manifest QC
manifest <- autosomal_snps

valid_chr <- manifest$Chr %in% as.character(1:22)
valid_build <- !is.na(manifest$GenomeBuild) & manifest$GenomeBuild == 37
valid_position <- !is.na(manifest$MapInfo) &
  manifest$MapInfo > 0
valid_alleles <- grepl(
  "^\\[[ACGT]/[ACGT]\\]$",
  manifest$SNP,
) &
  substr(manifest$SNP, 2, 2) != substr(manifest$SNP, 4, 4)
duplicate_positions <- manifest[
  duplicated(manifest, by = c("Chr", "MapInfo")) |
    duplicated(manifest, by = c("Chr", "MapInfo"), fromLast = TRUE)
]
unique_positions <- unique(
  manifest[,.(Chr,MapInfo)]
)
qc_summary <- data.table(
  Check = c(
    "Total probes",
    "Invalid chromosomes entries",
    "Invalid genome build entries",
    "Missing or invalid positions",
    "Invalid biallelic SNP entries",
    "Probes at duplicated positions",
    "Unique chromosome-position pairs"
  ),
  Count = c(
    nrow(manifest),
    sum(!valid_chr),
    sum(!valid_build),
    sum(!valid_position),
    sum(!valid_alleles),
    nrow(duplicate_positions),
    nrow(unique_positions)
  )
)

print(qc_summary)

# Split manifest per chromosome

for (chr in 1:22) {
  chr_manifest <- manifest[Chr == chr]
  
  chr_positions <- unique(
    chr_manifest[, .(Chr, MapInfo)]
  )
  
  setorder(chr_positions, Chr, MapInfo)
  
  fwrite(
    chr_manifest,
    sprintf(
      "data/processed/manifest/GSA_chr%d_manifest.csv",
      chr
    )
  )
  
  fwrite(
    chr_positions[, .(Chr, MapInfo, MapInfo)],
    sprintf(
      "data/processed/manifest/GSA_chr%d_positions.tsv",
      chr
    ),  
    sep = "\t",
    col.names = FALSE
  )
  
  cat(
    "Chromosome", chr,
    ":", nrow(chr_manifest), "markers;",
    nrow(chr_positions), "unique positions\n"
  )
}


