library(testthat)

# Set parameters for filt_chrX_het
n_male <- 100
perc_het <- 5 # need >5 heterozygous calls to be removed with n_male = 100

# Make test PLINK1.9 .hh file
# One row per heterozygous genotype
make_test_hh <- function(path) {
  set.seed(123)
  hh_flag <- data.frame(
    # Select random 6 IDs (>5 threshold) from 1-100, no replacement, with seed
    FID = sample(1:100, 6, replace = FALSE),
    IID = sample(1:100, 6, replace = FALSE),
    ID = rep("rs1", 6)
  )
  set.seed(456)
  hh_okay_1 <- data.frame(
    FID = sample(1:100, 5, replace = FALSE),
    IID = sample(1:100, 5, replace = FALSE),
    ID = rep("rs2", 5)
  )
  set.seed(789)
  hh_okay_2 <- data.frame(
    FID = sample(1:100, 2, replace = FALSE),
    IID = sample(1:100, 2, replace = FALSE),
    ID = rep("rs3", 2)
  )
  hh <- rbind(hh_flag, hh_okay_1, hh_okay_2)

  write.table(
    hh, path,
    sep = "\t",
    quote = FALSE, row.names = FALSE, col.names = FALSE
  )
}

test_that(
  "filt_chrX_het removes SNPs with heterozygosity > perc_het in males",
  {
    test_dir <- tempfile("filt_chrX_het_")
    dir.create(test_dir, recursive = TRUE)
    on.exit(unlink(test_dir, recursive = TRUE))

    hh_file <- file.path(test_dir, "tmp.hh")
    log_file <- file.path(test_dir, "log.txt")
    file.create(log_file)

    make_test_hh(hh_file)

    filt_chrx_het(hh_file, n_male, perc_het, log_file)

    # Check that the output file exists
    remove_file <- paste0(gsub("\\.hh", "", hh_file), ".txt")
    expect_true(file.exists(remove_file))

    # Check that correct SNP was removed (var1)
    removed_snps <- read.table(remove_file, stringsAsFactors = FALSE)$V1
    expect_length(removed_snps, 1)
    expect_equal(removed_snps, "rs1")

    # Check that other SNPs were not removed
    expect_false("rs2" %in% removed_snps)
    expect_false("rs3" %in% removed_snps)

    # Check that log file was appended with the correct count
    log_lines <- readLines(log_file)
    expect_true(any(grepl("Sex-Specific", log_lines)))
    expect_true(any(grepl("\\(1\\)$", log_lines)))
  }
)

test_that(
  "filt_chrX_het throws error if .hh file is empty",
  {
    test_dir <- tempfile("filt_chrX_het_empty_")
    dir.create(test_dir, recursive = TRUE)
    on.exit(unlink(test_dir, recursive = TRUE))

    hh_file <- file.path(test_dir, "tmp_empty.hh")
    log_file <- file.path(test_dir, "log.txt")
    file.create(log_file)
    file.create(hh_file)

    expect_error(
      filt_chrx_het(hh_file, n_male, perc_het, log_file),
      "Error: PLINK1.9 .hh file is empty."
    )
  }
)

test_that(
  "filt_chrX_het throws error if .hh file does not exist",
  {
    test_dir <- tempfile("filt_chrX_het_missing_")
    dir.create(test_dir, recursive = TRUE)
    on.exit(unlink(test_dir, recursive = TRUE))

    hh_file <- file.path(test_dir, "tmp_missing.hh")
    log_file <- file.path(test_dir, "log.txt")
    file.create(log_file)

    expect_error(
      filt_chrx_het(hh_file, n_male, perc_het, log_file),
      "Error: PLINK1.9 .hh file does not exist."
    )
  }
)
