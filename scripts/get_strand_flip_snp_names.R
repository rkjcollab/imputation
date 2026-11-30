#!/usr/bin/env Rscript

# Script is called by create_initial_input.sh. First trailing arg should be
# pre_qc directory path. Second trailing arg should be post_qc directory path
# This _updated version fixes both strand flips and strand flip and allele
# switch. But, in the case of duplicate variants, or duplicate chr:pos
# locations where one has an allele mismatch, both variants are removed due
# to inability to identify which of the pair is correct.

# The following INFO entries are handled:
# 1. Strand flip and Allele switch: Reference Panel: X/X
# 2. Strand flip. Reference Panel: X/X
# 3. Allele switch. Reference Panel: X/X

# The following INFO entries are not handled:
# 1. Monomorphic
# 2. Invalid Alleles
# 3. Allele mismatch. Reference Panel: X/X

library(argparse)

get_strand_flip_snp_names <- function(pre_qc_dir, post_qc_dir) {
  # Load snp-excluded.txt
  snp_excl <- read.delim(paste0(pre_qc_dir, "/snps-excluded.txt"),
    stringsAsFactors = FALSE
  )

  # Add column with chr:pos for all variants
  snp_excl$chr_pos <- paste0(snp_excl$CHROM, ":", snp_excl$POS)

  # Load bim so can get actual varID names
  bim <- read.table(paste0(pre_qc_dir, "/pre_qc.bim"),
    stringsAsFactors = FALSE
  )
  bim$chr_pos <- paste0(bim$V1, ":", bim$V4)

  # Make sure presence/absence of chr matches bim file
  if (any(grepl("^chr", bim$V1))) {
    snp_excl$chr_pos <- ifelse(
      any(grepl("^chr", snp_excl$chr_pos)),
      snp_excl$chr_pos,
      paste0("chr", snp_excl$chr_pos)
    )
  } else {
    snp_excl$chr_pos <- gsub("^chr", "", snp_excl$chr_pos)
  }

  # Add varID names to snp_excl by chr:pos
  merged <- merge(snp_excl, bim, by = c("chr_pos"))

  # Get strand flips & strand flip and allele switch
  snp_frame_flip_as <- merged[grep("Strand flip", merged$INFO), ]

  # Remove strand flip & strand flip and allele switch from from snp_excl
  merged_to_excl <-
    merged[!merged$INFO %in% snp_frame_flip_as$INFO, ]

  # Get allele switch only snps
  snp_frame_as <-
    merged_to_excl[grep("Allele switch", merged_to_excl$INFO), ]

  ### Handle strand flips & strand flip and allele switches
  # For both strand flip & strand flip and allele switch, flip strand
  # Only do if strand flips were found, otherwise create empty list
  if (nrow(snp_frame_flip_as) > 0) {
    # Get varIDs from .bim by chr:pos for strand flip & strand flip and
    # allele switch
    snps <- bim$V2[bim$chr_pos %in% snp_frame_flip_as$chr_pos]

    # Get ref alleles for strand flip and allele switch
    snp_frame_flip_as_both <-
      snp_frame_flip_as[
        grep("Strand flip and Allele switch", snp_frame_flip_as$INFO),
      ]
    snp_frame_flip_as_both$REF <- gsub(
      "/[[:alpha:]]", "",
      gsub(".*:", "", snp_frame_flip_as_both$INFO)
    )

    # Get varID name with reference a2 allele for PLINK --a2-allele
    snp_frame_flip_as_both <- snp_frame_flip_as_both[, c("V2", "REF")]
  } else {
    snps <- character()
    snp_frame_flip_as_both <- character()
    print("No strand flip SNPs were found in the excluded SNPs.")
  }

  # Write out SNPs for input into PLINK --flip, will flip both strand
  # flip & strand flip and allele switch
  write.table(snps, paste0(post_qc_dir, "/tmp_flip.txt"),
    sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE
  )

  # Write out SNPs for input into PLINK --a2-allele, will allele switch
  # strand flip and allele switch alleles after --flip
  write.table(
    snp_frame_flip_as_both, paste0(post_qc_dir, "/tmp_a2-allele.txt"),
    sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE
  )

  ### Handle allele switches only
  # Get ref alleles for allele switch only
  snp_frame_as$REF <- gsub(
    "/[[:alpha:]]", "",
    gsub(".*:", "", snp_frame_as$INFO)
  )

  # Get varID name with reference a2 allele for PLINK --a2-allele
  snp_frame_as <- snp_frame_as[, c("V2", "REF")]

  # Write out SNPs for input into PLINK --a2-allele, will allele switch
  # alleles switches only
  write.table(
    snp_frame_as, paste0(post_qc_dir, "/tmp_a2-allele_switch_only.txt"),
    sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE
  )
}

main <- function() {
  parser <- ArgumentParser(
    description =
      "Rscript get_strand_flip_snp_names.R run by create_initial_input.sh."
  )

  parser$add_argument(
    "-p", "--pre-qc-dir",
    help = "Path to pre_qc directory (required)", required = TRUE
  )
  parser$add_argument(
    "-o", "--post-qc-dir",
    help = "Path to post_qc directory (required)", required = TRUE
  )

  args <- parser$parse_args()

  get_strand_flip_snp_names(
    args$pre_qc_dir, args$post_qc_dir
  )
}

if (sys.nframe() == 0) {
  main()
}
