#!/usr/bin/env Rscript

# Script is called by create_initial_input.sh. It checks chrX heterozygosity
# using PLINK1.9's .hh file, which is produced automatically when the input
# data contains heterozygous calls where they shouldn't be possible (haploid
# chromosomes, male X/Y), or there are nonmissing calls for nonmales on the Y
# chromosome. A text file with one line per error (sorted primarily by variant
# ID, secondarily by sample ID) with the following three fields: FID, IID,
# variant ID.

library(argparse)

filt_chrx_het <- function(hh_file, n_male, perc_het, log_file) {
  # TODO: PLINK1.9 only writes a .hh file if there are male chrX het calls, so
  # input with none (e.g. after the first het filter pass) errors here. Should
  # instead log 0 SNPs removed and write an empty removal list.

  # Throw error if .hh file does not exist
  if (!file.exists(hh_file)) {
    stop("Error: PLINK1.9 .hh file does not exist.")
  }

  # Throw error if .hh file is empty
  if (file.size(hh_file) == 0) {
    stop("Error: PLINK1.9 .hh file is empty.")
  }

  hh <- read.delim(hh_file, header = FALSE, col.names = c("FID", "IID", "ID"))
  n_male <- as.numeric(n_male)
  perc_het <- as.numeric(perc_het)

  id_count <- as.data.frame(table(hh$ID), stringsAsFactors = FALSE)
  names(id_count) <- c("ID", "ID_count")
  id_count$ID_count <- as.integer(id_count$ID_count)

  hh_summ <- data.frame(
    ID = id_count$ID,
    ID_count = id_count$ID_count,
    het_perc = id_count$ID_count / n_male,
    stringsAsFactors = FALSE
  )

  hh_summ_rm <- hh_summ[hh_summ$het_perc > (perc_het / 100), , drop = FALSE]
  hh_summ_rm_ct <- length(unique(hh_summ_rm$ID))

  log_entry <- data.frame(
    Category = "Sex-Specific",
    Description = paste0(
      "Remove X-chr SNPs with heterozygosity >", perc_het, "% in males"
    ),
    Samples = "()",
    SNPs = paste0("(", hh_summ_rm_ct, ")"),
    stringsAsFactors = FALSE
  )

  out_path <- paste0(gsub("\\.hh", "", hh_file), ".txt")
  write.table(
    hh_summ_rm$ID,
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
    description = "Rscript filt_chrX_het.R run by create_initial_input.sh."
  )

  parser$add_argument(
    "-i", "--hh",
    help = "PLINK1.9 .hh file path (required)", required = TRUE
  )
  parser$add_argument(
    "-m", "--n-male",
    help = "Number males in dataset (required)", required = TRUE
  )
  parser$add_argument(
    "-p", "--perc-het",
    help = "Percent (0-100) heterozygosity threshold (required)",
    required = TRUE
  )
  parser$add_argument(
    "-l", "--log",
    help = "Create initial input log file (required)", required = TRUE
  )

  args <- parser$parse_args()

  filt_chrx_het(args$hh, args$n_male, args$perc_het, args$log)
}

if (sys.nframe() == 0) {
  main()
}
