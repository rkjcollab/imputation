#!/usr/bin/env Rscript

# Script is called by create_initial_input.sh. It deduplicates SNPs with the
# same chromosome, position, reference allele, and alternate allele by removing
# the SNP with the highest missingness. If all duplicate SNPs have the same
# missingness, none in the group is marked for removal by this script. Requires
# PLINK2 .vmiss and .pvar files. Writes new file tmp_dedup_rm.txt and appends
# to log file.

library(argparse)

dedup_miss <- function(vmiss_file, pvar_file, log_file) {
  # Throw error if .vmiss or .pvar file is empty
  if (file.size(vmiss_file) == 0) {
    stop("Error: PLINK2 .vmiss file is empty.")
  }
  if (file.size(pvar_file) == 0) {
    stop("Error: PLINK2 .pvar file is empty.")
  }

  vmiss <- read.delim(vmiss_file)
  pvar <- read.delim(pvar_file)

  # Merge pvar to vmiss to access position and alleles
  pvar$row_id <- seq_len(nrow(pvar))
  merged <- merge(pvar, vmiss, by = c("X.CHROM", "ID"), sort = FALSE)
  merged <- merged[order(merged$row_id), ]
  merged$row_id <- NULL

  # Make chr:pos:ref:alt column to identify duplicates
  merged$chrpos <- paste0(
    merged$X.CHROM, ":", merged$POS, ":", merged$REF, ":", merged$ALT
  )
  merge_dup_list <- merged$chrpos[duplicated(merged$chrpos)]
  merge_dups <- merged[merged$chrpos %in% merge_dup_list, ]

  merge_dups_filt <- NULL
  if (nrow(merge_dups) > 0) {
    merge_dups_filt <- do.call(
      rbind,
      lapply(split(merge_dups, merge_dups$chrpos), function(df) {
        if (any(df$F_MISS > 0) && length(unique(df$F_MISS)) > 1) {
          df
        }
      })
    )
  }

  if (!is.null(merge_dups_filt)) {
    merge_dups_keep <- do.call(
      rbind,
      lapply(split(merge_dups_filt, merge_dups_filt$chrpos), function(df) {
        df[which.min(df$F_MISS), , drop = FALSE]
      })
    )

    merge_dups_remove <-
      merge_dups_filt[!merge_dups_filt$ID %in% merge_dups_keep$ID, ]
    merge_dups_remove_ct <- length(unique(merge_dups_remove$ID))
    merge_dups_remove_exp <- merge_dups_remove$ID
  } else {
    merge_dups_remove_ct <- 0
    merge_dups_remove_exp <- data.frame()
  }

  log_entry <- data.frame(
    Category = "SNP-Dedup",
    Description = "Remove duplicate SNPs by missingness",
    Samples = "()",
    SNPs = paste0("(", merge_dups_remove_ct, ")"),
    stringsAsFactors = FALSE
  )

  out_path <- paste0(gsub("\\.vmiss", "", vmiss_file), "_rm.txt")
  write.table(
    merge_dups_remove_exp,
    file = out_path,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    col.names = FALSE
  )

  write.table(
    log_entry,
    file = log_file,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    col.names = FALSE,
    append = TRUE
  )
}

main <- function() {
  parser <- ArgumentParser(
    description = "Rscript dedup_miss.R run by create_initial_input.sh."
  )

  parser$add_argument(
    "-v", "--vmiss",
    help = "PLINK2 .vmiss file path (required)", required = TRUE
  )
  parser$add_argument(
    "-p", "--pvar",
    help = "PLINK2 .pvar file path (required)", required = TRUE
  )
  parser$add_argument(
    "-l", "--log",
    help = "Create initial input log file (required)", required = TRUE
  )

  args <- parser$parse_args()

  dedup_miss(args$vmiss, args$pvar, args$log)
}

if (sys.nframe() == 0) {
  main()
}
