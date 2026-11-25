library(testthat)

# End-to-end tests of current create_initial_input.sh behavior, using the
# synthetic datasets from helper_make_test_plink.R. Two runs:
# - base: chr list "1 6", orig_build = to_build = hg19 (no liftover), no
#   chrX/Y (no sex checks), and no ID or HWE lists.
# - extended: chr list "1 6 X Y", hg19 to hg38 (liftover), sex checks, an ID
#   list leaving out S101, and an HWE list of the core samples.
# Expected counts come from the removed_at column of the helper's SNP table.
# Requires the conda environment tools, so skips if they are not on PATH.

required_tools <- c(
  "plink", "plink2", "Rscript", "vcf-sort", "bgzip", "CrossMap"
)

# Run script once per dataset and cache the result, since all tests for a
# dataset share the same run
cii_cache <- new.env()

write_id_list <- function(ids, path) {
  writeLines(paste(ids, ids, sep = "\t"), path)
  path
}

run_create_initial_input <- function(dataset = "base") {
  if (!is.null(cii_cache[[dataset]])) {
    return(cii_cache[[dataset]])
  }

  test_dir <- tempfile(paste0("create_initial_input_", dataset, "_"))
  in_dir <- file.path(test_dir, "input")
  out_dir <- file.path(test_dir, "pre_qc")
  dir.create(in_dir, recursive = TRUE)
  dir.create(out_dir, recursive = TRUE)

  data <- make_test_plink(in_dir, dataset = dataset)
  log_file <- file.path(out_dir, "summary_pre_qc.txt")
  script_out <- file.path(test_dir, "script_output.txt")

  if (dataset == "extended") {
    samples <- data$samples
    id_keep_list <- write_id_list(
      samples$id[samples$role != "not_in_id_list"],
      file.path(in_dir, "id_keep_list.txt")
    )
    hwe_filt_list <- write_id_list(
      samples$id[samples$role == "core"],
      file.path(in_dir, "hwe_filt_list.txt")
    )
    run_args <- c(
      "-n", shQuote("1 6 X Y"),
      "-t", "hg38",
      "-k", id_keep_list,
      "-h", hwe_filt_list
    )
  } else {
    run_args <- c("-n", shQuote("1 6"), "-t", "hg19")
  }

  status <- system2(
    "bash",
    c(
      normalizePath("../../scripts/create_initial_input.sh"),
      "-p", data$prefix,
      "-o", out_dir,
      "-c", normalizePath("../.."),
      "-b", "hg19",
      "-s", shQuote("0.8 0.2"),
      "-l", log_file,
      run_args
    ),
    stdout = script_out, stderr = script_out
  )

  cii_cache[[dataset]] <- list(
    status = status,
    script_out = script_out,
    out_dir = out_dir,
    snps = data$snps,
    samples = data$samples,
    log = read.delim(log_file, colClasses = "character")
  )
  cii_cache[[dataset]]
}

skip_if_missing_tools <- function() {
  missing <- required_tools[Sys.which(required_tools) == ""]
  skip_if(
    length(missing) > 0,
    paste("Missing tools:", paste(missing, collapse = ", "))
  )
}

# Get SNP count from log row with given description, e.g. "(1)" -> 1
log_snps <- function(log, description) {
  row <- log[log$Description == description, ]
  expect_equal(nrow(row), 1, label = paste("log rows for:", description))
  as.integer(gsub("[()]", "", row$SNPs))
}

log_samples <- function(log, description) {
  row <- log[log$Description == description, ]
  expect_equal(nrow(row), 1, label = paste("log rows for:", description))
  as.integer(gsub("[()]", "", row$Samples))
}

n_removed_at <- function(snps, step) {
  sum(snps$removed_at == step, na.rm = TRUE)
}

read_bim <- function(path) {
  read.table(path, colClasses = "character")
}

test_that("create_initial_input.sh runs without error", {
  skip_if_missing_tools()
  run <- run_create_initial_input()

  expect_equal(
    run$status, 0,
    info = paste(readLines(run$script_out), collapse = "\n")
  )
})

test_that("summary log has expected pre-filtering counts", {
  skip_if_missing_tools()
  run <- run_create_initial_input()
  log <- run$log
  snps <- run$snps

  expect_equal(
    log_snps(log, "Remove SNPs with missingness > 20%"),
    n_removed_at(snps, "geno_0.2")
  )
  expect_equal(
    log_snps(log, "Remove monomorphic SNPs"),
    n_removed_at(snps, "mono")
  )
  expect_equal(log_samples(log, "Remove samples with missingness > 5%"), 1)
  expect_equal(
    log_snps(log, "Remove SNPs with missingness > 5%"),
    n_removed_at(snps, "geno_0.05")
  )
  expect_equal(log_snps(log, "Remove SNPs with MAF < 0.000001"), 0)
})

test_that("summary log has expected dedup, HWE, and ambiguous SNP counts", {
  skip_if_missing_tools()
  run <- run_create_initial_input()
  log <- run$log
  snps <- run$snps

  expect_equal(
    log_snps(log, "Remove duplicate SNPs by missingness"),
    n_removed_at(snps, "dedup_miss")
  )
  expect_equal(
    log_snps(log, "Remove duplicate SNPs arbitrarily"),
    n_removed_at(snps, "dedup_arb")
  )

  # hwe_strong_mhc fails 1e-20 in MHC, hwe_mod_chr6 fails 1e-6 outside MHC,
  # and hwe_strong_chr1 and hwe_mod_chr1 fail 1e-6 on chr1
  expect_equal(
    log_snps(log, "Remove chr6 MHC SNPs failing HWE (1e-20) in all"), 1
  )
  expect_equal(
    log_snps(log, "Remove chr6 non-MHC SNPs failing HWE (1e-6) in all"), 1
  )
  expect_equal(
    log_snps(log, "Remove non-chr6 SNPs failing HWE (1e-6) in all"), 2
  )
  expect_equal(n_removed_at(snps, "hwe"), 4)

  expect_equal(
    log_snps(log, "Remove ambiguous A/T C/G SNPs"),
    n_removed_at(snps, "strand_amb")
  )
})

test_that("summary log has expected data counts at each stage", {
  skip_if_missing_tools()
  run <- run_create_initial_input()
  log <- run$log
  snps <- run$snps
  summary <- log[log$Category == "Summary", ]
  get_counts <- function(description) {
    row <- summary[summary$Description == description, ]
    expect_equal(nrow(row), 1, label = paste("log rows for:", description))
    as.integer(c(row$Samples, row$SNPs))
  }

  n_snps <- nrow(snps)
  prefilt_steps <- c("geno_0.2", "mono", "geno_0.05")
  n_prefilt <- n_snps - sum(snps$removed_at %in% prefilt_steps)
  n_chr <- n_prefilt - n_removed_at(snps, "chr_subset")
  n_dedup <- n_chr -
    n_removed_at(snps, "dedup_miss") - n_removed_at(snps, "dedup_arb")
  n_hwe <- n_dedup - n_removed_at(snps, "hwe")
  n_final <- sum(is.na(snps$removed_at))

  expect_equal(get_counts("Raw data counts"), c(100, n_snps))
  expect_equal(
    get_counts("Data counts after pre-filtering"), c(99, n_prefilt)
  )
  expect_equal(
    get_counts("Data counts after subset to given chr list"), c(99, n_chr)
  )
  expect_equal(
    get_counts("Data counts after SNP deduplication"), c(99, n_dedup)
  )
  expect_equal(get_counts("Data counts after HWE"), c(99, n_hwe))
  expect_equal(get_counts("Final data counts"), c(99, n_final))
})

test_that("intermediate filesets have expected chromosomes", {
  skip_if_missing_tools()
  run <- run_create_initial_input()

  # Current behavior: pre-filtering keeps all chr in input (including chr0),
  # but the subset to the chr list happens before dedup and HWE
  prefilt <- read_bim(file.path(run$out_dir, "pre_qc_prefilt.bim"))
  expect_setequal(unique(prefilt$V1), c("0", "1", "6", "22"))

  hwe <- read_bim(file.path(run$out_dir, "pre_qc_hwe.bim"))
  expect_setequal(unique(hwe$V1), c("1", "6"))
})

test_that("final pre_qc files have expected SNPs and VCFs", {
  skip_if_missing_tools()
  run <- run_create_initial_input()
  snps <- run$snps

  # Compare by chr:pos since IDs are reset to chr:pos:ref:alt
  kept <- snps[is.na(snps$removed_at), ]
  final <- read_bim(file.path(run$out_dir, "pre_qc.bim"))
  expect_equal(
    sort(paste0(final$V1, ":", final$V4)),
    sort(paste0(kept$chr, ":", kept$pos))
  )
  expect_true(all(final$V2 == paste0(
    final$V1, ":", final$V4, ":", final$V6, ":", final$V5
  )))

  expect_true(file.exists(file.path(run$out_dir, "chr1_pre_qc.vcf.gz")))
  expect_true(file.exists(file.path(run$out_dir, "chr6_pre_qc.vcf.gz")))

  # Script removes its tmp_ files
  expect_length(list.files(run$out_dir, pattern = "^tmp_"), 0)
})

# Extended run --------------------------------------------------------------

test_that("create_initial_input.sh runs without error on extended data", {
  skip_if_missing_tools()
  run <- run_create_initial_input("extended")

  expect_equal(
    run$status, 0,
    info = paste(readLines(run$script_out), collapse = "\n")
  )
})

test_that("extended summary log has expected pre-filtering counts", {
  skip_if_missing_tools()
  run <- run_create_initial_input("extended")
  log <- run$log
  snps <- run$snps

  expect_equal(log_samples(log, "Subset based on given ID list"), 1)
  expect_equal(
    log_snps(log, "Remove SNPs with missingness > 20%"),
    n_removed_at(snps, "geno_0.2")
  )
  expect_equal(
    log_snps(log, "Remove monomorphic SNPs"),
    n_removed_at(snps, "mono")
  )
  expect_equal(log_samples(log, "Remove samples with missingness > 5%"), 1)
  expect_equal(
    log_snps(log, "Remove SNPs with missingness > 5%"),
    n_removed_at(snps, "geno_0.05")
  )
  expect_equal(log_snps(log, "Remove SNPs with MAF < 0.000001"), 0)
})

test_that("extended summary log has expected sex-specific counts", {
  skip_if_missing_tools()
  run <- run_create_initial_input("extended")
  log <- run$log
  snps <- run$snps

  expect_equal(
    log_snps(log, "Remove Y-chr SNPs with missingness >20% in males"),
    n_removed_at(snps, "ymiss_20")
  )
  expect_equal(
    log_snps(log, "Remove Y-chr SNPs with missingness >5% in males"),
    n_removed_at(snps, "ymiss_5")
  )
  expect_equal(
    log_snps(log, "Remove X-chr SNPs with heterozygosity >5% in males"),
    n_removed_at(snps, "xhet_5")
  )
  expect_equal(
    log_snps(log, "Remove X-chr SNPs with heterozygosity >1% in males"),
    n_removed_at(snps, "xhet_1")
  )
  expect_equal(
    log_snps(log, "Remove Y-chr SNPs with genotypes >10% in females"),
    n_removed_at(snps, "yfem_10")
  )
  expect_equal(
    log_snps(log, "Remove Y-chr SNPs with genotypes >2% in females"),
    n_removed_at(snps, "yfem_2")
  )

  expect_equal(log_samples(log, "Remove samples mislabeled as male"), 0)
  expect_equal(log_samples(log, "Remove samples mislabeled as female"), 1)
  expect_equal(
    log_samples(log, "Remove samples outside X-chr F thresholds"), 0
  )
  expect_equal(log_samples(log, "Remove samples with missing sex"), 1)
})

test_that("extended summary log has expected HWE and liftover counts", {
  skip_if_missing_tools()
  run <- run_create_initial_input("extended")
  log <- run$log
  snps <- run$snps

  expect_equal(
    log_snps(log, "Remove duplicate SNPs by missingness"),
    n_removed_at(snps, "dedup_miss")
  )
  expect_equal(
    log_snps(log, "Remove duplicate SNPs arbitrarily"),
    n_removed_at(snps, "dedup_arb")
  )

  # Same HWE SNPs as base run, now only in the HWE list samples (controls)
  expect_equal(
    log_snps(log, "Remove chr6 MHC SNPs failing HWE (1e-20) in controls"), 1
  )
  expect_equal(
    log_snps(log, "Remove chr6 non-MHC SNPs failing HWE (1e-6) in controls"), 1
  )
  expect_equal(
    log_snps(log, "Remove non-chr6 SNPs failing HWE (1e-6) in controls"), 2
  )

  expect_equal(
    log_snps(log, "Remove SNPs failing liftover to hg38"),
    n_removed_at(snps, "liftover")
  )
  expect_equal(
    log_snps(log, "Remove ambiguous A/T C/G SNPs"),
    n_removed_at(snps, "strand_amb")
  )
})

test_that("extended summary log has expected data counts at each stage", {
  skip_if_missing_tools()
  run <- run_create_initial_input("extended")
  log <- run$log
  snps <- run$snps
  summary <- log[log$Category == "Summary", ]
  get_counts <- function(description) {
    row <- summary[summary$Description == description, ]
    expect_equal(nrow(row), 1, label = paste("log rows for:", description))
    as.integer(c(row$Samples, row$SNPs))
  }

  n_snps <- nrow(snps)
  prefilt_steps <- c("geno_0.2", "mono", "geno_0.05")
  sex_steps <- c("ymiss_20", "xhet_5", "yfem_10", "ymiss_5", "xhet_1", "yfem_2")
  n_prefilt <- n_snps - sum(snps$removed_at %in% prefilt_steps)
  n_sexcheck <- n_prefilt - sum(snps$removed_at %in% sex_steps)
  n_chr <- n_sexcheck - n_removed_at(snps, "chr_subset")
  n_dedup <- n_chr -
    n_removed_at(snps, "dedup_miss") - n_removed_at(snps, "dedup_arb")
  n_hwe <- n_dedup - n_removed_at(snps, "hwe")
  n_final <- sum(is.na(snps$removed_at))

  # 103 raw, S101 not in ID list, S1 all missing, S102 and S103 fail sex check
  expect_equal(get_counts("Raw data counts"), c(103, n_snps))
  expect_equal(
    get_counts("Data counts after pre-filtering"), c(101, n_prefilt)
  )
  expect_equal(
    get_counts("Data counts after sex-specific checks"), c(99, n_sexcheck)
  )
  expect_equal(
    get_counts("Data counts after subset to given chr list"), c(99, n_chr)
  )
  expect_equal(
    get_counts("Data counts after SNP deduplication"), c(99, n_dedup)
  )
  expect_equal(get_counts("Data counts after HWE"), c(99, n_hwe))
  expect_equal(get_counts("Final data counts"), c(99, n_final))
})

test_that("extended pre_qc_hwe has expected SNPs and samples", {
  skip_if_missing_tools()
  run <- run_create_initial_input("extended")
  snps <- run$snps
  samples <- run$samples

  # Before liftover, so compare by hg19 chr:pos
  kept <- snps[
    is.na(snps$removed_at) | snps$removed_at %in% c("liftover", "strand_amb"),
  ]
  hwe <- read_bim(file.path(run$out_dir, "pre_qc_hwe.bim"))
  expect_equal(
    sort(paste0(hwe$V1, ":", hwe$V4)),
    sort(paste0(kept$chr, ":", kept$pos))
  )

  fam <- read.table(file.path(run$out_dir, "pre_qc_hwe.fam"))
  expect_setequal(fam$V2, samples$id[samples$role == "core"])
})

test_that("extended final pre_qc files have expected SNPs and VCFs", {
  skip_if_missing_tools()
  run <- run_create_initial_input("extended")
  snps <- run$snps

  # Positions are now hg38, so compare counts by chr rather than chr:pos
  kept <- snps[is.na(snps$removed_at), ]
  final <- read_bim(file.path(run$out_dir, "pre_qc.bim"))
  expect_equal(
    as.list(table(final$V1)),
    as.list(table(kept$chr))
  )

  for (c in c("1", "6", "X", "Y")) {
    expect_true(
      file.exists(file.path(run$out_dir, paste0("chr", c, "_pre_qc.vcf.gz"))),
      label = paste0("chr", c, "_pre_qc.vcf.gz exists")
    )
  }
  expect_true(file.exists(file.path(run$out_dir, "sexcheck_plot.png")))

  # Script removes its tmp_ files
  expect_length(list.files(run$out_dir, pattern = "^tmp_"), 0)
})
