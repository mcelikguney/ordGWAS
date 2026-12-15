test_that("JT statistic gives half credit to tied genotypes", {
  # Groups 1 vs 2: pairs are (0,0)=1/2, (0,2)=1, (1,0)=0, (1,2)=1.
  r <- jt_test(c(0L, 1L, 0L, 2L), c(1, 1, 2, 2), B = 99)
  expect_equal(r$J, 2.5)
})

test_that("two genotype classes are testable", {
  g <- rep(c(1, 2, 3), each = 100)
  x <- rep(c(0L, 1L), 150)
  r <- jt_test(x, g, B = 99)
  expect_true(is.finite(r$z))
  expect_true(r$p_perm >= 0 && r$p_perm <= 1)
})

test_that("monomorphic SNP returns no trend rather than NaN", {
  r <- jt_test(rep(1L, 30), rep(1:3, each = 10), B = 99)
  expect_true(is.na(r$z))
  expect_equal(r$p_perm, 1)
  expect_equal(r$direction, "no_trend")
})

test_that("jt_test finds a planted increasing signal", {
  set.seed(1)
  n <- 800
  groups <- rep(c(10, 20, 30), length.out = n)
  gi <- as.integer(factor(groups))
  genos <- pmin(2L, stats::rbinom(n, 2, (gi - 1) / 3 + 0.1))
  r <- jt_test(genos, groups, B = 500)
  expect_lt(r$p_perm, 0.05)
  expect_equal(r$direction, "increasing")
})

test_that("jt_test null p-value is not systematically extreme", {
  set.seed(2)
  genos <- sample(0:2, 800, replace = TRUE)
  groups <- sample(c(10, 20, 30), 800, replace = TRUE)
  r <- jt_test(genos, groups, B = 500)
  expect_gt(r$p_perm, 0.01)
})

test_that("binary format round-trips missing genotypes", {
  set.seed(3)
  geno <- matrix(sample(c(0:2, NA), 200 * 50, TRUE), 200, 50)
  tmp <- tempfile(fileext = ".bin")
  on.exit(unlink(tmp), add = TRUE)
  write_geno_bin(geno, tmp)
  rt <- read_geno_bin(tmp)
  expect_equal(rt$n, 200L)
  expect_equal(rt$M, 50L)
  expect_equal(rt$geno, unname(geno))
})

test_that("binary writer rejects non-dosage values instead of truncating", {
  tmp <- tempfile(fileext = ".bin")
  expect_error(write_geno_bin(matrix(c(0, 1.8, 2), nrow = 3), tmp),
               "exactly 0, 1, 2, or NA")
})

test_that("screening does not claim genome-wide multiplicity control", {
  set.seed(4)
  n <- 300; M <- 20
  geno <- matrix(sample(0:2, n * M, TRUE), n, M)
  groups <- rep(c(10, 20, 30), length.out = n)
  gi <- as.integer(factor(groups))
  geno[, 1] <- pmin(2L, stats::rbinom(n, 2, (gi - 1) / 3 + 0.1))
  expect_warning(
    res <- jt_gwas(geno, groups, B = 99, screen = 2.0, ncores = 1L, verbose = FALSE),
    "selection bias"
  )
  expect_s3_class(res, "ordgwas")
  expect_equal(res$n_snps, M)
  expect_true(1L %in% res$results$snp)
  expect_true(all(is.na(res$results$p_fdr)))
  expect_true(is.na(res$p_fwer))
})

test_that("screen=0 enables full test-family multiplicity adjustment", {
  set.seed(5)
  geno <- matrix(sample(0:2, 120 * 8, TRUE), 120, 8)
  groups <- rep(1:3, length.out = 120)
  res <- jt_gwas(geno, groups, B = 99, screen = 0,
                 ncores = 1L, verbose = FALSE)
  expect_true(is.finite(res$p_fwer))
  expect_true(all(is.finite(res$results$p_fdr)))
})


test_that("GWAS scan retains SNPs with missing genotypes", {
  set.seed(6)
  n <- 180; M <- 6
  geno <- matrix(sample(0:2, n * M, TRUE), n, M)
  groups <- rep(1:3, length.out = n)
  geno[seq(1, n, by = 11), 1] <- NA_integer_
  res <- jt_gwas(geno, groups, B = 49, screen = 0,
                 ncores = 1L, verbose = FALSE)
  expect_true(1L %in% res$results$snp)
  expect_true(all(is.finite(res$results$p_perm)))
})


test_that("jt_test handles missing genotypes (NA)", {
  set.seed(7)
  n <- 300
  groups <- rep(c(10, 20, 30), length.out = n)
  gi <- as.integer(factor(groups))
  genos <- pmin(2L, stats::rbinom(n, 2, (gi - 1) / 3 + 0.1))
  genos[seq(1, n, by = 15)] <- NA_integer_
  r <- jt_test(genos, groups, B = 199)
  expect_true(is.finite(r$z))
  expect_lt(r$p_perm, 0.05)
})

test_that("jt_gwas streams native PLINK .bed/.bim/.fam files", {
  set.seed(8)
  n <- 10; M <- 3
  # Construct a small valid SNP-major PLINK .bed file (3 bytes per SNP for n=10)
  # PLINK 2-bit codes: 00=0 (Hom A1), 01=NA, 10=1 (Het), 11=2 (Hom A2)
  geno_mat <- matrix(c(
    0, 0, 0, 1, 1, 1, 2, 2, 2, NA,
    0, 1, 0, 1, 0, 1, 0, 1, 0, 1,
    1, 1, 1, 1, 1, 1, 1, 1, 1, 1
  ), nrow = n, ncol = M)

  prefix <- tempfile("plink_test_")
  bed_file <- paste0(prefix, ".bed")
  bim_file <- paste0(prefix, ".bim")
  fam_file <- paste0(prefix, ".fam")
  on.exit(unlink(c(bed_file, bim_file, fam_file)), add = TRUE)

  writeLines(sprintf("1 snp%d 0 %d A G", seq_len(M), seq_len(M) * 100L), bim_file)
  writeLines(sprintf("F%d I%d 0 0 1 -9", seq_len(n), seq_len(n)), fam_file)

  enc_map <- function(v) {
    if (is.na(v)) 1L else if (v == 0L) 0L else if (v == 1L) 2L else 3L
  }
  con <- file(bed_file, "wb")
  writeBin(as.raw(c(0x6c, 0x1b, 0x01)), con)
  for (s in seq_len(M)) {
    bytes <- raw(ceiling(n / 4))
    for (j in seq_len(n)) {
      bi <- ((j - 1L) %/% 4L) + 1L
      shift <- ((j - 1L) %% 4L) * 2L
      code <- enc_map(geno_mat[j, s])
      bytes[bi] <- as.raw(bitwOr(as.integer(bytes[bi]), bitwShiftL(code, shift)))
    }
    writeBin(bytes, con)
  }
  close(con)

  groups <- c(1, 1, 1, 2, 2, 2, 3, 3, 3, 3)
  res_bed <- jt_gwas(bed_file, groups, B = 99, screen = 0, ncores = 1L, seed = 42L, verbose = FALSE)
  res_mat <- jt_gwas(geno_mat, groups, B = 99, screen = 0, ncores = 1L, seed = 42L, verbose = FALSE)

  expect_equal(res_bed$n_snps, M)
  expect_equal(res_bed$n_valid, 2) # SNP 3 is monomorphic
  expect_equal(res_bed$results$J, res_mat$results$J, tolerance = 1e-12)
  expect_equal(res_bed$results$z, res_mat$results$z, tolerance = 1e-12)
  expect_equal(res_bed$results$p_perm, res_mat$results$p_perm)
  expect_equal(res_bed$results$p_fdr, res_mat$results$p_fdr)
})


test_that("seed validation rejects invalid seeds", {
  g <- c(0L, 1L, 2L, 0L, 1L, 2L)
  grp <- c(1L, 1L, 2L, 2L, 3L, 3L)
  expect_error(jt_test(g, grp, B = 19, seed = 0))
  expect_error(jt_test(g, grp, B = 19, seed = NA_real_))
  expect_error(jt_gwas(matrix(g, ncol = 1L), grp, B = 19, screen = 0, ncores = 1L, seed = -5, verbose = FALSE))
})

test_that("existing non-.bed file without .bed suffix is rejected cleanly", {
  g <- c(0L, 1L, 2L, 0L, 1L, 2L)
  grp <- c(1L, 1L, 2L, 2L, 3L, 3L)
  other_file <- tempfile(fileext = ".txt")
  writeLines("dummy", other_file)
  on.exit(unlink(other_file), add = TRUE)
  expect_error(jt_gwas(other_file, grp, B = 19, screen = 0, ncores = 1L, verbose = FALSE))
})


test_that("jt_gwas handles screen=0 BY adjustment cleanly with valid SNPs", {
  set.seed(123L)
  G <- matrix(sample(0:2, 60 * 15, replace = TRUE), nrow = 60L, ncol = 15L)
  grp <- rep(1:3, each = 20L)
  fit <- jt_gwas(G, grp, B = 49L, screen = 0, ncores = 1L, seed = 42L, verbose = FALSE)
  expect_true(is.finite(fit$p_fwer))
  expect_equal(nrow(fit$results), fit$n_valid)
  expect_true(all(is.na(fit$results$p_fdr) | (fit$results$p_fdr >= 0 & fit$results$p_fdr <= 1)))
})

test_that("jt_test and jt_gwas handle missing genotypes without crashing", {
  set.seed(456L)
  g <- c(0L, 1L, 2L, NA_integer_, 0L, 1L, 2L, NA_integer_, 1L, 0L, 2L, 1L)
  grp <- rep(1:3, each = 4L)
  r_single <- jt_test(g, grp, B = 49L, seed = 77L)
  r_gwas <- jt_gwas(matrix(g, ncol = 1L), grp, B = 49L, screen = 0, ncores = 1L, seed = 77L, verbose = FALSE)
  expect_true(is.finite(r_single$p_perm))
  expect_true(is.finite(r_gwas$results$p_perm[1]))
})


test_that("jt_gwas supports stratified permutation and covariate adjustment", {
  set.seed(99L)
  G <- matrix(sample(0:2, 60 * 6, replace = TRUE), nrow = 60L, ncol = 6L)
  grp <- rep(1:3, each = 20L)
  st <- rep(c("A", "B"), times = 30L)
  cv <- matrix(rnorm(60 * 2), nrow = 60L, ncol = 2L)

  fit_st <- jt_gwas(G, grp, B = 29L, screen = 0, ncores = 1L, seed = 42L,
                    verbose = FALSE, strata = st)
  fit_cv <- jt_gwas(G, grp, B = 29L, screen = 0, ncores = 1L, seed = 42L,
                    verbose = FALSE, covar = cv, strata = st)

  expect_equal(nrow(fit_st$results), fit_st$n_valid)
  expect_equal(nrow(fit_cv$results), fit_cv$n_valid)
  expect_true(is.finite(fit_st$p_fwer))
  expect_true(is.finite(fit_cv$p_fwer))
})


test_that("stratified JT controls Type I error under strong two-stratum confounding", {
  set.seed(2026L)
  n <- 300L
  n_rep <- 40L
  fp_unadj <- 0L
  fp_strat <- 0L
  for (r in seq_len(n_rep)) {
    anc <- rep(c(0L, 1L), each = n / 2L)
    maf <- ifelse(anc == 0L, 0.05, 0.45)
    g <- stats::rbinom(n, size = 2L, prob = maf)
    lat <- 1.6 * anc + stats::rlogis(n)
    grp <- as.integer(cut(lat, breaks = c(-Inf, -0.5, 0.5, Inf)))
    f_un <- jt_gwas(matrix(g, ncol = 1L), grp, B = 99L, screen = 0,
                    ncores = 1L, seed = 100L + r, verbose = FALSE)
    f_st <- jt_gwas(matrix(g, ncol = 1L), grp, B = 99L, screen = 0,
                    ncores = 1L, seed = 100L + r, verbose = FALSE, strata = anc)
    if (nrow(f_un$results) == 1L && f_un$results$p_perm[1] <= 0.05) fp_unadj <- fp_unadj + 1L
    if (nrow(f_st$results) == 1L && f_st$results$p_perm[1] <= 0.05) fp_strat <- fp_strat + 1L
  }
  expect_gt(fp_unadj / n_rep, 0.50)
  expect_lt(fp_strat / n_rep, 0.20)
})

test_that("large non-contiguous strata labels and truncated .bin files are handled safely", {
  set.seed(11L)
  G <- matrix(sample(0:2, 40 * 4, replace = TRUE), nrow = 40L, ncol = 4L)
  grp <- rep(1:4, each = 10L)
  big_strata <- rep(c(10L, 1000000000L), each = 20L)
  fit <- jt_gwas(G, grp, B = 19L, screen = 0, ncores = 1L, seed = 42L,
                 verbose = FALSE, strata = big_strata)
  expect_equal(nrow(fit$results), fit$n_valid)
  expect_true(all(is.finite(fit$results$p_perm)))

  # Truncated .bin should error cleanly
  bad_bin <- tempfile(fileext = ".bin")
  on.exit(unlink(bad_bin), add = TRUE)
  con <- file(bad_bin, "wb")
  writeChar("4 40
", con, eos = NULL)
  writeBin(as.raw(rep(0L, 10L)), con)
  close(con)
  expect_error(jt_gwas(bad_bin, grp, B = 19L, screen = 0, ncores = 1L, verbose = FALSE))
})


test_that("stratified JT matches hand-calculated sum of stratum moments", {
  # Stratum 0: g = (0,0,1,2), grp = (0,0,1,1) -> J0 = 4, EJ0 = 2, Var0 = 2.666667
  # Stratum 1: g = (2,2,1,0), grp = (0,0,1,1) -> J1 = 0, EJ1 = 2, Var1 = 2.666667
  # Sum: J_strat = 4, EJ_strat = 4, z_strat = 0
  g <- c(0L, 0L, 1L, 2L,  2L, 2L, 1L, 0L)
  grp <- c(0L, 0L, 1L, 1L,  0L, 0L, 1L, 1L)
  st <- c("S1", "S1", "S1", "S1",  "S2", "S2", "S2", "S2")

  r_single <- jt_test(g, grp, B = 49L, seed = 42L, strata = st)
  r_gwas   <- jt_gwas(matrix(g, ncol = 1L), grp, B = 49L, screen = 0,
                      ncores = 1L, seed = 42L, verbose = FALSE, strata = st)

  expect_equal(r_single$J, 4.0, tolerance = 1e-12)
  expect_equal(r_single$z, 0.0, tolerance = 1e-12)
  expect_equal(r_gwas$results$J[1], r_single$J, tolerance = 1e-12)
  expect_equal(r_gwas$results$z[1], r_single$z, tolerance = 1e-12)
  expect_equal(r_gwas$results$p_perm[1], r_single$p_perm, tolerance = 1e-12)
})

test_that("strata label encoding invariance (character, factor, large ints)", {
  set.seed(303L)
  G <- matrix(sample(0:2, 60 * 5, replace = TRUE), nrow = 60L, ncol = 5L)
  grp <- rep(1:3, each = 20L)
  st_chr <- rep(c("indica", "japonica"), each = 30L)
  st_fac <- factor(st_chr)
  st_int <- rep(c(500L, 999999L), each = 30L)

  f1 <- jt_gwas(G, grp, B = 29L, screen = 0, ncores = 1L, seed = 42L, verbose = FALSE, strata = st_chr)
  f2 <- jt_gwas(G, grp, B = 29L, screen = 0, ncores = 1L, seed = 42L, verbose = FALSE, strata = st_fac)
  f3 <- jt_gwas(G, grp, B = 29L, screen = 0, ncores = 1L, seed = 42L, verbose = FALSE, strata = st_int)

  expect_equal(f1$results$z, f2$results$z, tolerance = 1e-12)
  expect_equal(f1$results$z, f3$results$z, tolerance = 1e-12)
  expect_equal(f1$results$p_perm, f2$results$p_perm, tolerance = 1e-12)
  expect_equal(f1$results$p_perm, f3$results$p_perm, tolerance = 1e-12)
})

test_that("M_valid == 0 returns p_fwer = NA", {
  G_mono <- matrix(0L, nrow = 30L, ncol = 4L)
  grp <- rep(1:3, each = 10L)
  fit <- jt_gwas(G_mono, grp, B = 19L, screen = 0, ncores = 1L, seed = 42L, verbose = FALSE)
  expect_equal(fit$n_valid, 0)
  expect_true(is.na(fit$p_fwer))
  expect_equal(nrow(fit$results), 0L)
})

test_that("strict validation rejects fractional B/ncores/seed and Inf screen", {
  g <- c(0L, 1L, 2L, 0L, 1L, 2L)
  grp <- c(1L, 1L, 2L, 2L, 3L, 3L)
  G <- matrix(g, ncol = 1L)
  expect_error(jt_gwas(G, grp, B = 10.5, screen = 0, ncores = 1L, seed = 42L, verbose = FALSE))
  expect_error(jt_gwas(G, grp, B = 19L, screen = Inf, ncores = 1L, seed = 42L, verbose = FALSE))
  expect_error(jt_gwas(G, grp, B = 19L, screen = 0, ncores = 1.5, seed = 42L, verbose = FALSE))
  expect_error(jt_gwas(G, grp, B = 19L, screen = 0, ncores = 1L, seed = 42.3, verbose = FALSE))
  expect_error(jt_test(g, grp, B = 19.5, seed = 42L))
})

test_that("BED, BIN, and matrix inputs produce identical results with strata", {
  set.seed(707L)
  n <- 40L; M <- 6L
  G <- matrix(sample(c(0L, 1L, 2L, NA_integer_), n * M, replace = TRUE, prob = c(0.4, 0.3, 0.25, 0.05)),
              nrow = n, ncol = M)
  grp <- rep(1:4, each = 10L)
  st <- rep(c("A", "B"), times = 20L)

  bin_f <- tempfile(fileext = ".bin")
  bed_pre <- tempfile("plink_v3_")
  bed_f <- paste0(bed_pre, ".bed")
  on.exit(unlink(c(bin_f, paste0(bed_pre, c(".bed", ".bim", ".fam")))), add = TRUE)

  write_geno_bin(G, bin_f)
  writeLines(sprintf("1 snp%d 0 %d A G", seq_len(M), seq_len(M) * 100L), paste0(bed_pre, ".bim"))
  writeLines(sprintf("F%d I%d 0 0 1 -9", seq_len(n), seq_len(n)), paste0(bed_pre, ".fam"))
  con <- file(bed_f, "wb")
  writeBin(as.raw(c(0x6c, 0x1b, 0x01)), con)
  n_bytes <- ceiling(n / 4)
  pad <- n_bytes * 4L - n
  for (s in seq_len(M)) {
    v <- G[, s]
    code <- ifelse(is.na(v), 1L, ifelse(v == 0L, 0L, ifelse(v == 1L, 2L, 3L)))
    if (pad > 0L) code <- c(code, integer(pad))
    m4 <- matrix(code, nrow = 4L)
    writeBin(as.raw(m4[1L, ] + m4[2L, ] * 4L + m4[3L, ] * 16L + m4[4L, ] * 64L), con)
  }
  close(con)

  f_mat <- jt_gwas(G,     grp, B = 29L, screen = 0, ncores = 1L, seed = 42L, verbose = FALSE, strata = st)
  f_bin <- jt_gwas(bin_f, grp, B = 29L, screen = 0, ncores = 1L, seed = 42L, verbose = FALSE, strata = st)
  f_bed <- jt_gwas(bed_f, grp, B = 29L, screen = 0, ncores = 1L, seed = 42L, verbose = FALSE, strata = st)

  expect_equal(f_mat$results$J,      f_bin$results$J,      tolerance = 1e-12)
  expect_equal(f_mat$results$J,      f_bed$results$J,      tolerance = 1e-12)
  expect_equal(f_mat$results$p_perm, f_bed$results$p_perm, tolerance = 1e-12)
  expect_equal(f_mat$results$p_fdr,  f_bed$results$p_fdr,  tolerance = 1e-12)
})


test_that("non-atomic strata (e.g. list) is rejected", {
  g <- c(0L, 1L, 2L, 0L, 1L, 2L)
  grp <- c(1L, 1L, 2L, 2L, 3L, 3L)
  expect_error(jt_gwas(matrix(g, ncol = 1L), grp, B = 19L, screen = 0,
                       ncores = 1L, seed = 42L, verbose = FALSE,
                       strata = as.list(seq_along(g))))
})


test_that("screen > 0 emits selection-bias warning and max_mem_gb enforces RAM cap", {
  set.seed(123L)
  G <- matrix(sample(0:2, 50 * 20, replace = TRUE), nrow = 50L, ncol = 20L)
  grp <- rep(1:5, each = 10L)

  expect_warning(
    fit_scr <- jt_gwas(G, grp, B = 19L, screen = 1.5, ncores = 1L, seed = 42L, verbose = FALSE),
    "selection bias"
  )
  expect_true(is.na(fit_scr$p_fwer))

  # 50 * 20 = 1000 bytes; 1e-7 GB ~= 107 bytes -> must trigger max_mem_gb error
  expect_error(
    jt_gwas(G, grp, B = 19L, screen = 0, ncores = 1L, seed = 42L,
            verbose = FALSE, max_mem_gb = 1e-7),
    "max_mem_gb"
  )
  expect_error(
    jt_gwas(G, grp, B = 19L, screen = 0, ncores = 1L, seed = 42L,
            verbose = FALSE, max_mem_gb = -1)
  )
})


test_that("jt_gwas returns p_asymp and per-SNP single-step p_fwer matching global p_fwer", {
  set.seed(808L)
  n <- 120L; M <- 15L
  G <- matrix(stats::rbinom(n * M, 2L, 0.25), nrow = n, ncol = M)
  grp <- rep(1:4, each = 30L)
  G[, 1L] <- stats::rbinom(n, 2L, c(0.10, 0.20, 0.35, 0.50)[grp])

  fit0 <- jt_gwas(G, grp, B = 99L, screen = 0, ncores = 1L, seed = 42L, verbose = FALSE)
  expect_true(all(c("p_asymp", "p_fwer") %in% names(fit0$results)))
  expect_equal(fit0$results$p_asymp, 2 * stats::pnorm(-abs(fit0$results$z)), tolerance = 1e-12)
  expect_true(all(is.finite(fit0$results$p_fwer)))
  expect_equal(min(fit0$results$p_fwer), fit0$p_fwer, tolerance = 1e-12)
  expect_true(all(fit0$results$p_fwer >= fit0$results$p_perm - 1e-12))

  expect_warning(
    fit_scr <- jt_gwas(G, grp, B = 49L, screen = 2.0, ncores = 1L, seed = 42L, verbose = FALSE),
    "selection bias"
  )
  expect_true(all(c("p_asymp", "p_fwer") %in% names(fit_scr$results)))
  expect_true(all(is.na(fit_scr$results$p_fwer)))
  expect_true(is.na(fit_scr$p_fwer))
})


test_that("jt_gwas produces identical results across ncores = 1, 2, 4 and does not lock OpenMP state", {
  set.seed(909L)
  n <- 150L; M <- 40L
  G <- matrix(stats::rbinom(n * M, 2L, 0.25), nrow = n, ncol = M)
  grp <- rep(1:4, length.out = n)
  G[, 1L] <- stats::rbinom(n, 2L, c(0.10, 0.20, 0.35, 0.50)[grp])
  G[sample(length(G), 30L)] <- NA_integer_

  # Call ncores = 1 first to catch any regression where global OpenMP state is locked to 1
  fit1 <- jt_gwas(G, grp, B = 99L, screen = 0, ncores = 1L, seed = 123L, verbose = FALSE)
  fit4 <- jt_gwas(G, grp, B = 99L, screen = 0, ncores = 4L, seed = 123L, verbose = FALSE)
  fit2 <- jt_gwas(G, grp, B = 99L, screen = 0, ncores = 2L, seed = 123L, verbose = FALSE)

  for (ft in list(fit2, fit4)) {
    expect_equal(ft$results$snp, fit1$results$snp)
    expect_equal(ft$results$z, fit1$results$z, tolerance = 1e-12)
    expect_equal(ft$results$p_perm, fit1$results$p_perm, tolerance = 1e-12)
    expect_equal(ft$results$p_fwer, fit1$results$p_fwer, tolerance = 1e-12)
    expect_equal(ft$p_fwer, fit1$p_fwer, tolerance = 1e-12)
  }
})
