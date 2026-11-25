library(testthat)

# Make test snps-excluded.txt file
make_test_snps_excluded <- function(path) {
  snps_excluded <- data.frame(
    ID = c("1:123:C:A", "1:456:A:G", "1:789:A:C", "1:101112:G:A"),
    CHROM = c("1", "1", "1", "1"),
    POS = c(123, 456, 789, 101112),
    REF = c("C", "A", "A", "G"),
    ALT = c("A", "G", "C", "A"),
    INFO = c(
      "Strand flip and Allele switch: Reference Panel: T/G",
      "Strand flip. Reference Panel: T/C",
      "Allele switch. Reference Panel: C/A",
      "Allele mismatch. Reference Panel: G/T"
    )
  )
  write.table(
    snps_excluded, path,
    sep = "\t",
    quote = FALSE, row.names = FALSE, col.names = TRUE
  )
}

# Make test pre_qc.bim file with a varID for each snp in snps-excluded.txt
make_test_bim <- function(path) {
  bim <- data.frame(
    V1 = c("1", "1", "1", "1"),
    V2 = c("1:123:C:A", "1:456:A:G", "1:789:A:C", "1:101112:G:A"),
    V3 = c(0, 0, 0, 0),
    V4 = c(123, 456, 789, 101112),
    V5 = c("A", "G", "C", "A"),
    V6 = c("C", "A", "A", "G")
  )
  write.table(
    bim, path,
    sep = "\t",
    quote = FALSE, row.names = FALSE, col.names = FALSE
  )
}

# Set up pre_qc/post_qc dirs with snps-excluded.txt and pre_qc.bim, then run
# get_strand_flip_snp_names and return the post_qc dir
run_get_strand_flip_snp_names <- function() {
  test_dir <- tempfile("get_strand_flip_snp_names_")
  pre_qc_dir <- file.path(test_dir, "pre_qc")
  post_qc_dir <- file.path(test_dir, "post_qc")
  dir.create(pre_qc_dir, recursive = TRUE)
  dir.create(post_qc_dir, recursive = TRUE)

  make_test_snps_excluded(file.path(pre_qc_dir, "snps-excluded.txt"))
  make_test_bim(file.path(pre_qc_dir, "pre_qc.bim"))

  get_strand_flip_snp_names(pre_qc_dir, post_qc_dir)

  post_qc_dir
}

test_that("get_strand_flip_snp_names handles strand flip and allele switch", {
  post_qc_dir <- run_get_strand_flip_snp_names()
  on.exit(unlink(dirname(post_qc_dir), recursive = TRUE))

  # 1:123:C:A (Strand flip and Allele switch) is flipped
  flip <- read.table(file.path(post_qc_dir, "tmp_flip.txt"))$V1
  expect_true("1:123:C:A" %in% flip)

  # ALT is written out for the post-flip allele switch
  a2 <- read.table(
    file.path(post_qc_dir, "tmp_a2-allele.txt"),
    colClasses = "character"
  )
  expect_equal(a2$V2[a2$V1 == "1:123:C:A"], "T")
})

test_that("get_strand_flip_snp_names handles strand flip only", {
  post_qc_dir <- run_get_strand_flip_snp_names()
  on.exit(unlink(dirname(post_qc_dir), recursive = TRUE))

  # 1:456:A:G (Strand flip only) is flipped
  flip <- read.table(file.path(post_qc_dir, "tmp_flip.txt"))$V1
  expect_true("1:456:A:G" %in% flip)

  # But has no allele switch, so isn't in the a2-allele file
  a2 <- read.table(
    file.path(post_qc_dir, "tmp_a2-allele.txt"),
    colClasses = "character"
  )
  expect_false("1:456:A:G" %in% a2$V1)
})

test_that("get_strand_flip_snp_names handles allele switch only", {
  post_qc_dir <- run_get_strand_flip_snp_names()
  on.exit(unlink(dirname(post_qc_dir), recursive = TRUE))

  # 1:789:A:C (Allele switch only) is not flipped
  flip <- read.table(file.path(post_qc_dir, "tmp_flip.txt"))$V1
  expect_false("1:789:A:C" %in% flip)

  # ALT is written out to the switch-only file
  a2_switch_only <- read.table(
    file.path(post_qc_dir, "tmp_a2-allele_switch_only.txt"),
    colClasses = "character"
  )
  expect_true("1:789:A:C" %in% a2_switch_only$V1)
  expect_equal(a2_switch_only$V2[a2_switch_only$V1 == "1:789:A:C"], "C")
})

test_that(
  "get_strand_flip_snp_names excludes allele mismatch from all outputs",
  {
    post_qc_dir <- run_get_strand_flip_snp_names()
    on.exit(unlink(dirname(post_qc_dir), recursive = TRUE))

    # 1:101112:G:A (Allele mismatch) no handled, so not written to any file
    flip <- read.table(file.path(post_qc_dir, "tmp_flip.txt"))$V1
    a2 <- read.table(
      file.path(post_qc_dir, "tmp_a2-allele.txt"),
      colClasses = "character"
    )
    a2_switch_only <- read.table(
      file.path(post_qc_dir, "tmp_a2-allele_switch_only.txt"),
      colClasses = "character"
    )

    expect_false("1:101112:G:A" %in% flip)
    expect_false("1:101112:G:A" %in% a2$V1)
    expect_false("1:101112:G:A" %in% a2_switch_only$V1)
  }
)
