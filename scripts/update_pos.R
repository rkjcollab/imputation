#!/usr/bin/env Rscript

# Script is called by create_initial_input.sh. First trailing
# arg should be file path to tmp_out.bed created by CrossMap.
# Second trailing arg should be file path to tmp_gwas.bim with
# only SNPs successfully crossovered. Writes new tmp_gwas.bim,
# or equivalent file name that was passed in.

library(argparse)

update_pos <- function(in_bed, in_bim) {
  # Throw error if in_bed or in_bim are empty
  if (file.size(in_bed) == 0) {
    stop("Error: CrossMap .bed file is empty.")
  }
  if (file.size(in_bim) == 0) {
    stop("Error: .bim file is empty.")
  }

  # Read in CrossMap output .bed file position and ID columns
  in_bed <- read.table(in_bed)[, c(2, 4)]
  names(in_bed)[1] <- "NEW_POS"

  # Read in .bim file chr, id, a1, and a2 columns
  out_path <- in_bim
  in_bim <- read.table(in_bim)[, c(1, 2, 5, 6)]
  in_bim$ORDER <- seq(1, length(in_bim$V1))

  # Merge by unchanged ID column
  merged <- merge(in_bim, in_bed, by.x = "V2", by.y = "V4")
  merged <- merged[order(merged$ORDER), ]
  out_bim <- data.frame(
    V1 = merged$V1,
    V2 = merged$V2,
    V3 = rep(0, length(in_bim$V1)),
    V4 = merged$NEW_POS,
    V5 = merged$V5,
    V6 = merged$V6
  )
  write.table(out_bim, out_path,
    sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE
  )
}

main <- function() {
  parser <- ArgumentParser(
    description = "Rscript update_pos.R run by create_initial_input.sh."
  )

  parser$add_argument(
    "-c", "--crossmap-bed",
    help = "CrossMap .bed file path (required)", required = TRUE
  )
  parser$add_argument(
    "-s", "--success-bim",
    help = "Successfully crossovered .bim file path (required)", required = TRUE
  )

  args <- parser$parse_args()
  update_pos(args$crossmap_bed, args$success_bim)
}

if (sys.nframe() == 0) {
  main()
}
