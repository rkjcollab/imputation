library(testthat)

# Make test .vmiss file
make_test_vmiss <- function(path, ids, f_miss) {
  vmiss <- data.frame(
    `#CHROM` = rep(1, length(ids)),
    ID = ids,
    MISSING_CT = round(f_miss * 1000), # sample size 1000
    OBS_CT = 1000 - round(f_miss * 1000),
    F_MISS = f_miss
  )
  write.table(
    vmiss, path,
    sep = "\t",
    quote = FALSE, row.names = FALSE, col.names = TRUE
  )
}

# Make test .pvar file
make_test_pvar <- function(path, ids, pos) {
  pvar <- data.frame(
    `#CHROM` = rep(1, length(ids)), # all same chr
    POS = pos, # chr:pos:ref:alt duplicates can be created by same pos
    ID = ids,
    REF = rep("A", length(ids)), # all same ref
    ALT = rep("G", length(ids)) # all same alt
  )
  write.table(
    pvar, path,
    sep = "\t",
    quote = FALSE, row.names = FALSE, col.names = TRUE
  )
}

test_that("dedup_miss removes duplicate SNP with more missingness", {
  test_dir <- tempfile("dedup_miss_")
  dir.create(test_dir, recursive = TRUE)
  on.exit(unlink(test_dir, recursive = TRUE))

  vmiss_file <- file.path(test_dir, "tmp.vmiss")
  pvar_file <- file.path(test_dir, "tmp.pvar")
  log_file <- file.path(test_dir, "log.txt")
  file.create(log_file)

  make_test_vmiss(
    vmiss_file,
    c("rs1", "rs2", "rs3", "rs4"),
    c(0.1, 0.2, 0.1, 0.3)
  )
  make_test_pvar(
    pvar_file,
    c("rs1", "rs2", "rs3", "rs4"),
    c(100, 100, 200, 300)
  )

  # Run dedup_miss function
  dedup_miss(vmiss_file, pvar_file, log_file)

  # Check that the output file exists
  remove_file <- paste0(gsub("\\.vmiss", "", vmiss_file), "_rm.txt")
  expect_true(file.exists(remove_file))

  # Check that correct SNP was removed (rs2)
  removed_snps <- read.table(remove_file, stringsAsFactors = FALSE)$V1
  expect_length(removed_snps, 1)
  expect_equal(removed_snps, "rs2")

  # Check that the log file was appended with the correct count
  log_lines <- readLines(log_file)
  expect_true(any(grepl("SNP-Dedup", log_lines)))
  expect_true(any(grepl("\\(1\\)$", log_lines)))
})

test_that("dedup_miss keeps duplicate SNPs with identical missingness", {
  test_dir <- tempfile("dedup_miss_tie_")
  dir.create(test_dir, recursive = TRUE)
  on.exit(unlink(test_dir, recursive = TRUE))

  vmiss_file <- file.path(test_dir, "tmp.vmiss")
  pvar_file <- file.path(test_dir, "tmp.pvar")
  log_file <- file.path(test_dir, "log.txt")
  file.create(log_file)

  # Duplicate SNPs (same chr:pos:ref:alt) with the same F_MISS can't be
  # ranked, so neither is removed
  make_test_vmiss(vmiss_file, c("rs1", "rs2"), c(0.1, 0.1))
  make_test_pvar(pvar_file, c("rs1", "rs2"), c(100, 100))

  expect_no_error(dedup_miss(vmiss_file, pvar_file, log_file))

  remove_file <- paste0(gsub("\\.vmiss", "", vmiss_file), "_rm.txt")
  expect_true(file.exists(remove_file))
  expect_equal(file.size(remove_file), 0)
})

test_that("dedup_miss throws an error when .vmiss file is empty", {
  test_dir <- tempfile("dedup_miss_empty_vmiss_")
  dir.create(test_dir, recursive = TRUE)
  on.exit(unlink(test_dir, recursive = TRUE))

  vmiss_file <- file.path(test_dir, "tmp.vmiss")
  pvar_file <- file.path(test_dir, "tmp.pvar")
  log_file <- file.path(test_dir, "log.txt")

  file.create(vmiss_file)
  make_test_pvar(pvar_file, c("rs1", "rs2"), c(100, 200))

  expect_error(dedup_miss(vmiss_file, pvar_file, log_file))
})

test_that("dedup_miss throws an error when .pvar file is empty", {
  test_dir <- tempfile("dedup_miss_empty_pvar_")
  dir.create(test_dir, recursive = TRUE)
  on.exit(unlink(test_dir, recursive = TRUE))

  vmiss_file <- file.path(test_dir, "tmp.vmiss")
  pvar_file <- file.path(test_dir, "tmp.pvar")
  log_file <- file.path(test_dir, "log.txt")

  make_test_vmiss(vmiss_file, c("rs1", "rs2"), c(0.1, 0.2))
  file.create(pvar_file)

  expect_error(dedup_miss(vmiss_file, pvar_file, log_file))
})
