library(testthat)

# Make test .bed file output by CrossMap
make_crossmap_bed <- function(path, ids, pos) {
  bed <- data.frame(
    chr = rep(1, length(ids)),
    pos = pos, # new pos for each SNP
    pos2 = pos, # new pos for each SNP
    id = ids # original ID for each SNP
  )
  write.table(
    bed, path,
    sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE
  )
}

# Make test .bim file with only SNPs in .bed output by CrossMap
make_lifted_bim <- function(path, ids, pos) {
  bim <- data.frame(
    chr = rep(1, length(ids)),
    id = ids, # original ID for each SNP
    cm = rep(0),
    pos = pos, # original pos for each SNP
    a1 = rep("A", length(ids)),
    a2 = rep("G", length(ids))
  )
  write.table(
    bim, path,
    sep = "\t",
    quote = FALSE, row.names = FALSE, col.names = FALSE
  )
}

# Make test .bed and .bim files
make_test_files <- function(test_dir, ids, old_pos, new_pos) {
  crossmap_bed <- file.path(test_dir, "tmp_out.bed")
  lifted_bim <- file.path(test_dir, "tmp_gwas.bim")
  make_crossmap_bed(crossmap_bed, ids, new_pos)
  make_lifted_bim(lifted_bim, ids, old_pos)
  list(crossmap_bed = crossmap_bed, lifted_bim = lifted_bim)
}

test_that(
  "update_pos updates .bim file with new positions from CrossMap .bed file",
  {
    test_dir <- tempfile("update_pos_")
    dir.create(test_dir, recursive = TRUE)
    on.exit(unlink(test_dir, recursive = TRUE))

    # Make test .bed and .bim files
    ids <- c("snp1", "snp2", "snp3")
    old_pos <- c(1000, 2000, 3000)
    new_pos <- old_pos + 110
    files <- make_test_files(test_dir, ids, old_pos, new_pos)
    crossmap_bed <- files$crossmap_bed
    lifted_bim <- files$lifted_bim

    # Run update_pos
    update_pos(crossmap_bed, lifted_bim)

    # Check that the .bim file has been updated with new positions
    updated_bim <- read.table(lifted_bim)
    expect_equal(updated_bim$V4, new_pos)
  }
)

test_that("update_pos throws an error when .bed file is empty", {
  test_dir <- tempfile("empty_bed_")
  dir.create(test_dir, recursive = TRUE)
  on.exit(unlink(test_dir, recursive = TRUE))

  # Make empty .bed file
  crossmap_bed <- file.path(test_dir, "tmp_out.bed")
  write.table(data.frame(), crossmap_bed,
    sep = "\t", quote = FALSE,
    row.names = FALSE, col.names = FALSE
  )

  # Make test .bim file
  lifted_bim <- file.path(test_dir, "tmp_gwas.bim")
  ids <- c("snp1", "snp2", "snp3")
  pos <- c(1000, 2000, 3000)
  make_lifted_bim(lifted_bim, ids, pos)

  # Expect an error when running update_pos with empty .bed file
  expect_error(update_pos(crossmap_bed, lifted_bim))
})

test_that("update_pos throws an error when .bim file is empty", {
  test_dir <- tempfile("empty_bim_")
  dir.create(test_dir, recursive = TRUE)
  on.exit(unlink(test_dir, recursive = TRUE))

  # Make test .bed file
  crossmap_bed <- file.path(test_dir, "tmp_out.bed")
  ids <- c("snp1", "snp2", "snp3")
  pos <- c(1110, 2110, 3110)
  make_crossmap_bed(crossmap_bed, ids, pos)

  # Make empty .bim file
  lifted_bim <- file.path(test_dir, "tmp_gwas.bim")
  write.table(data.frame(), lifted_bim,
    sep = "\t", quote = FALSE,
    row.names = FALSE, col.names = FALSE
  )

  # Expect an error when running update_pos with empty .bim file
  expect_error(update_pos(crossmap_bed, lifted_bim))
})
