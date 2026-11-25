# Helper for create_initial_input.sh tests

# Builds a small synthetic PLINK1.9 dataset with some normal SNPs/samples and
# some designed to be removed by exactly one QC step, so tests can check the
# summary log counts and output files.

# TODO: Fix in create_initial_input.sh, then update tests to match
# - chrY male missingness filters are redundant, since PLINK2 counts chrY
#   missingness in males only, so pre-filtering --geno already removes
#   ymiss_20 and ymiss_5 (pre-filtering and male missingness tests fail
#   until fixed)
# - chrY female filters remove nothing, since PLINK2 ignores female chrY
#   calls, so yfem_10 and yfem_2 tests fail until fixed
# - filt_chrX_het.R errors if PLINK1.9 writes no .hh file (no male chrX hets),
#   so xhet_1 is needed to keep the second pass from erroring
# - "Chr in file" log line prints the requested chr list, not the chr in the
#   file, so it is left untested

# Base dataset
# Samples: 100 founders
# SNPs kept: normal SNPs on chr1 (20), on chr6 outside the MHC (10) and inside
#   the MHC (10).
# Chromosomes: 0 (1), 1, 6, 22 (5)
# One SNP per QC step:
#   high_miss (>20% missing) and mid_miss (5–20% missing)
#   mono (monomorphic)
#   dup_miss_a/dup_miss_b (duplicates where one has more missingness)
#   dup_arb_a/dup_arb_b (exact duplicates, so one is dropped arbitrarily)
#   strand_amb (an A/T SNP)
# HWE SNPs:
#   (0, 99, 0), p = 2.8e-29: fails everywhere
#   (25, 74, 0), p = 1.2e-10: fails unless inside the MHC

# Extended dataset (adds to base):
# Samples: S101 (left out of ID list), S102 (labelled female but male chrX
#   genotypes), S103 (missing sex).
# chrX: normal SNPs (20) where males are hom and females het on half of SNPs,
#   xhet_5 (first pass removes), xhet_1 (second pass removes)
# chrY: normal SNPs (2) called in males only, ymiss_20 (first male
#   missingness pass removes), ymiss_5 (second male missingness pass removes),
#   yfem_10 (first female pass removes), yfem_2 (second female pass removes)
# chr1: liftover_fail at 122000000 (liftover removes)

n_samp <- 100
normal_counts <- c(49, 41, 9)

# Sex of the 99 non-S1 samples: S2 female, S3 male, ... (49 males, 50 females)
core_sex <- rep(c(2, 1), length.out = n_samp - 1)

# Make genotype strings (e.g. "A G") for the 99 non-S1 samples, rotated by
# shift so samples differ across SNPs. Indices in miss_idx are set missing.
make_genotypes <- function(counts, a1, a2, shift, miss_idx) {
  geno <- rep(
    c(paste(a1, a1), paste(a1, a2), paste(a2, a2)),
    times = counts
  )
  shift <- shift %% length(geno)
  if (shift > 0) {
    geno <- c(tail(geno, -shift), head(geno, shift))
  }
  geno[miss_idx] <- "0 0"
  geno
}

# chrX genotypes for the 99 non-S1 samples. Within each sex, sample j
# alternates by SNP index k, so allele freq is ~0.5, males are hom on all SNPs
# (F ~1) and females are het on half of SNPs (F ~0). Males at within-male
# indices het_males are set het.
make_x_genotypes <- function(k, het_males = integer(0)) {
  geno <- character(length(core_sex))
  males <- which(core_sex == 1)
  females <- which(core_sex == 2)

  j <- seq_along(males)
  geno[males] <- ifelse((j + k) %% 2 == 0, "A A", "G G")
  geno[males[het_males]] <- "A G"

  r <- (seq_along(females) + k) %% 4
  geno[females] <- ifelse(
    r %in% c(0, 2), "A G", ifelse(r == 1, "A A", "G G")
  )
  geno
}

# chrY genotypes for the 99 non-S1 samples. Males are called (hom) except at
# within-male indices miss_males, and females are missing except at
# within-female indices called_females.
make_y_genotypes <- function(k, miss_males = integer(0),
                             called_females = integer(0)) {
  geno <- rep("0 0", length(core_sex))
  males <- which(core_sex == 1)
  females <- which(core_sex == 2)

  j <- seq_along(males)
  geno[males] <- ifelse((j + k) %% 2 == 0, "A A", "G G")
  geno[males[miss_males]] <- "0 0"
  geno[females[called_females]] <- "A A"
  geno
}

# Genotypes are made from counts unless geno is given (for chrX/Y SNPs)
make_snp <- function(id, chr, pos, counts = normal_counts, a1 = "A",
                     a2 = "G", miss_idx = integer(0), removed_at = NA,
                     geno = NULL) {
  pos <- as.integer(pos)
  if (is.null(geno)) {
    geno <- make_genotypes(counts, a1, a2, pos, miss_idx)
  }
  list(
    info = data.frame(
      id = id, chr = chr, pos = pos, removed_at = removed_at,
      stringsAsFactors = FALSE
    ),
    geno = geno
  )
}

make_normal_snps <- function(prefix, chr, start, n, removed_at = NA) {
  lapply(seq_len(n), function(k) {
    make_snp(
      paste0(prefix, k), chr, start + k * 1e4,
      removed_at = removed_at
    )
  })
}

make_extended_snps <- function() {
  x_snps <- lapply(seq_len(20), function(k) {
    make_snp(
      paste0("chrX_norm", k), "X", 10e6 + k * 1e4,
      geno = make_x_genotypes(k)
    )
  })
  y_snps <- lapply(seq_len(2), function(k) {
    make_snp(
      paste0("chrY_norm", k), "Y", 14e6 + k * 1e4,
      geno = make_y_genotypes(k)
    )
  })
  c(
    x_snps,
    y_snps,
    list(
      # 4/49 males het (8%), removed by >5% pass
      make_snp(
        "xhet_5", "X", 11e6,
        removed_at = "xhet_5", geno = make_x_genotypes(21, het_males = 1:4)
      ),
      # 1/49 males het (2%), removed by >1% pass
      make_snp(
        "xhet_1", "X", 11.1e6,
        removed_at = "xhet_1", geno = make_x_genotypes(22, het_males = 5)
      ),
      # 15/49 males missing (16/50 = 32% with S1)
      make_snp(
        "ymiss_20", "Y", 14.1e6,
        removed_at = "ymiss_20", geno = make_y_genotypes(3, miss_males = 1:15)
      ),
      # 4/49 males missing (5/50 = 10% with S1, 8% after S1 removed)
      make_snp(
        "ymiss_5", "Y", 14.2e6,
        removed_at = "ymiss_5",
        geno = make_y_genotypes(4, miss_males = 16:19)
      ),
      # Called in 10/50 females (20%), removed by >10% pass
      make_snp(
        "yfem_10", "Y", 14.3e6,
        removed_at = "yfem_10",
        geno = make_y_genotypes(5, called_females = 1:10)
      ),
      # Called in 2/50 females (4%), removed by >2% pass
      make_snp(
        "yfem_2", "Y", 14.4e6,
        removed_at = "yfem_2",
        geno = make_y_genotypes(6, called_females = 11:12)
      ),
      make_snp("liftover_fail", 1, 122e6, removed_at = "liftover")
    )
  )
}

# Genotypes for extended dataset samples S101-S103 (rows), given SNP table
make_extra_genotypes <- function(info) {
  is_x <- info$chr == "X"
  is_y <- info$chr == "Y"
  r <- cumsum(is_x) %% 4
  female_x <- ifelse(r %in% c(0, 2), "A G", ifelse(r == 1, "A A", "G G"))

  s101 <- rep("A A", nrow(info))
  s102 <- ifelse(is_y, "0 0", "A A")
  s103 <- ifelse(is_y, "0 0", ifelse(is_x, female_x, "A A"))
  rbind(s101, s102, s103)
}

make_test_snps <- function(dataset = "base") {
  snps <- make_base_snps()
  if (dataset == "extended") {
    snps <- c(snps, make_extended_snps())
  }
  snps
}

make_base_snps <- function() {
  c(
    # Normal SNPs, kept (chr6 both outside and inside MHC region)
    make_normal_snps("chr1_norm", 1, 1e6, 20),
    make_normal_snps("chr6_norm", 6, 1e6, 10),
    make_normal_snps("mhc_norm", 6, 29e6, 10),
    # Chr not in chr list
    make_normal_snps("chr22_norm", 22, 20e6, 5, removed_at = "chr_subset"),
    list(
      make_snp("chr0_snp", 0, 0, removed_at = "chr_subset"),
      # 30/99 missing (31% with S1)
      make_snp("high_miss", 1, 2e6, miss_idx = 1:30, removed_at = "geno_0.2"),
      make_snp("mono", 1, 2.1e6, counts = c(99, 0, 0), removed_at = "mono"),
      # 10/99 missing (11% with S1, 10% after S1 removed)
      make_snp(
        "mid_miss", 1, 2.2e6,
        miss_idx = 11:20, removed_at = "geno_0.05"
      ),
      # Same chr:pos:ref:alt, a has more missingness
      make_snp(
        "dup_miss_a", 1, 2.3e6,
        miss_idx = 1:2, removed_at = "dedup_miss"
      ),
      make_snp("dup_miss_b", 1, 2.3e6),
      # Same chr:pos:ref:alt and missingness, first kept
      make_snp("dup_arb_a", 1, 2.4e6),
      make_snp("dup_arb_b", 1, 2.4e6, removed_at = "dedup_arb"),
      make_snp(
        "hwe_strong_chr1", 1, 2.5e6,
        counts = c(0, 99, 0), removed_at = "hwe"
      ),
      make_snp(
        "hwe_mod_chr1", 1, 2.6e6,
        counts = c(25, 74, 0), removed_at = "hwe"
      ),
      make_snp(
        "hwe_mod_chr6", 6, 2e6,
        counts = c(25, 74, 0), removed_at = "hwe"
      ),
      make_snp(
        "hwe_strong_mhc", 6, 30e6,
        counts = c(0, 99, 0), removed_at = "hwe"
      ),
      make_snp("hwe_mod_mhc", 6, 30.1e6, counts = c(25, 74, 0)),
      make_snp("strand_amb", 1, 2.7e6, a2 = "T", removed_at = "strand_amb")
    )
  )
}

# Write dataset ("base" or "extended") to dir as PLINK1.9 .bed/.bim/.fam with
# given prefix. Returns list with the full file prefix, the SNP table (in file
# order), and the sample table.
make_test_plink <- function(dir, prefix = "test", dataset = "base") {
  snps <- make_test_snps(dataset)
  info <- do.call(rbind, lapply(snps, `[[`, "info"))
  geno <- do.call(cbind, lapply(snps, `[[`, "geno"))

  # Sort by chr and pos (stable, so duplicate pairs keep a before b)
  ord <- order(info$chr, info$pos)
  info <- info[ord, ]
  rownames(info) <- NULL
  geno <- geno[, ord]

  # Add S1 with all genotypes missing
  geno <- rbind(rep("0 0", ncol(geno)), geno)
  samples <- data.frame(
    id = paste0("S", seq_len(n_samp)),
    sex = c(1, core_sex),
    role = c("all_missing", rep("core", n_samp - 1)),
    stringsAsFactors = FALSE
  )

  if (dataset == "extended") {
    geno <- rbind(geno, make_extra_genotypes(info))
    samples <- rbind(samples, data.frame(
      id = c("S101", "S102", "S103"),
      sex = c(1, 2, 0),
      role = c("not_in_id_list", "mislab_female", "missing_sex"),
      stringsAsFactors = FALSE
    ))
  }

  ped_lines <- paste(
    samples$id, samples$id, 0, 0, samples$sex, -9,
    apply(geno, 1, paste, collapse = " ")
  )

  path <- file.path(dir, prefix)
  writeLines(ped_lines, paste0(path, ".ped"))
  write.table(
    data.frame(info$chr, info$id, 0, info$pos),
    paste0(path, ".map"),
    sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE
  )

  status <- system2(
    "plink",
    c("--file", path, "--make-bed", "--out", path),
    stdout = FALSE, stderr = FALSE
  )
  if (status != 0) {
    stop("plink failed to make test .bed from .ped/.map")
  }

  list(prefix = path, snps = info, samples = samples)
}
