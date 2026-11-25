library(testthat)

# Set parameters for sex_check
min_male_xf <- 0.8
max_female_xf <- 0.2

# Make test PLINK2 .sexcheck file
# PEDSEX/SNPSEX: 1 = male, 2 = female
# PEDSEX NA = missing sex in input, SNPSEX NA = F between thresholds
make_test_sexcheck <- function(path, all_ok = FALSE) {
  sexcheck <- data.frame(
    FID = c("fam1", "fam2", "fam3", "fam4", "fam5", "fam6", "fam7"),
    IID = c(
      "ok_male", "ok_female", "mislab_male", "mislab_female", "mid_f",
      "missing_sex", "missing_sex_mid_f"
    ),
    PEDSEX = c(1, 2, 1, 2, 1, NA, NA),
    SNPSEX = c(1, 2, 2, 1, NA, 1, NA),
    STATUS = c("OK", "OK", rep("PROBLEM", 5)),
    F = c(0.95, 0.05, 0.05, 0.95, 0.5, 0.95, 0.5)
  )
  if (all_ok) {
    sexcheck <- sexcheck[sexcheck$STATUS == "OK", ]
  }
  names(sexcheck)[1] <- "#FID"

  write.table(
    sexcheck, path,
    sep = "\t",
    quote = FALSE, row.names = FALSE, col.names = TRUE
  )
}

test_that(
  "sex_check removes mislabeled samples and samples outside F thresholds",
  {
    test_dir <- tempfile("sex_check_")
    dir.create(test_dir, recursive = TRUE)
    on.exit(unlink(test_dir, recursive = TRUE))

    sexcheck_file <- file.path(test_dir, "tmp_sexcheck.sexcheck")
    log_file <- file.path(test_dir, "log.txt")
    file.create(log_file)

    make_test_sexcheck(sexcheck_file)

    sex_check(sexcheck_file, min_male_xf, max_female_xf, log_file)

    # Check that the plot was made
    expect_true(file.exists(file.path(test_dir, "sexcheck_plot.png")))

    # Check that the 5 problem samples were written to the remove file
    rm_file <- file.path(test_dir, "tmp_sexcheck_rm.txt")
    removed <- read.table(rm_file, stringsAsFactors = FALSE)$V2
    expect_setequal(
      removed,
      c(
        "mislab_male", "mislab_female", "mid_f", "missing_sex",
        "missing_sex_mid_f"
      )
    )

    # Check that log file was appended with the correct count for each case.
    # missing_sex_mid_f is counted as outside F thresholds, not missing sex
    log_lines <- readLines(log_file)
    expect_length(log_lines, 4)
    expect_true(all(grepl("Sex-Specific", log_lines)))
    expect_match(
      grep("outside X-chr F thresholds", log_lines, value = TRUE),
      "\\(2\\)\t\\(\\)$"
    )
    expect_equal(sum(grepl("\\(1\\)\t\\(\\)$", log_lines)), 3)
  }
)

test_that(
  "sex_check removes no samples if all pass",
  {
    test_dir <- tempfile("sex_check_ok_")
    dir.create(test_dir, recursive = TRUE)
    on.exit(unlink(test_dir, recursive = TRUE))

    sexcheck_file <- file.path(test_dir, "tmp_sexcheck.sexcheck")
    log_file <- file.path(test_dir, "log.txt")
    file.create(log_file)

    make_test_sexcheck(sexcheck_file, all_ok = TRUE)

    sex_check(sexcheck_file, min_male_xf, max_female_xf, log_file)

    # Check that the remove file is empty
    rm_file <- file.path(test_dir, "tmp_sexcheck_rm.txt")
    expect_length(readLines(rm_file), 0)

    # Check that log file was appended with empty counts
    log_lines <- readLines(log_file)
    expect_length(log_lines, 4)
    expect_true(all(grepl("\\(\\)\t\\(\\)$", log_lines)))
  }
)
