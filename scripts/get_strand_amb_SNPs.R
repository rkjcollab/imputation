#!/usr/bin/env Rscript

# Script is called by create_initial_input.sh. First trailing
# arg should be file path to .bim after crossover (if done) or
# after removal of SNPs with duplicate positions. Writes new
# file tmp_strand_remove_snps.txt.

library(argparse)

get_strand_amb_SNPs <- function(bim_file) { # nolint: object_name_linter
  # Throw error if bim file is empty
  if (file.size(bim_file) == 0) {
    stop("Error: BIM file is empty.")
  }

  bim <- read.table(bim_file, stringsAsFactors = FALSE)
  snps <- bim$V2[
    ((bim$V5 == "A") & (bim$V6 == "T")) |
      ((bim$V5 == "T") & (bim$V6 == "A")) |
      ((bim$V5 == "C") & (bim$V6 == "G")) |
      ((bim$V5 == "G") & (bim$V6 == "C"))
  ]
  path <- dirname(bim_file)
  write.table(
    x = snps, file = paste0(path, "/tmp_strand_remove_snps.txt"),
    sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE
  )
}

main <- function() {
  parser <- ArgumentParser(
    description = "Rscript update_pos.R run by create_initial_input.sh."
  )

  parser$add_argument(
    "-b", "--bim",
    help = "PLINK1.9 .bim file path (required)", required = TRUE
  )

  args <- parser$parse_args()
  get_strand_amb_SNPs(args$bim)
}

if (sys.nframe() == 0) {
  main()
}
