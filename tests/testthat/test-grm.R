test_that("jt_trend_stats matches C++ jt_gwas and jt_test exactly (unstratified and stratified)", {
  set.seed(401L)
  n <- 60L; M <- 10L
  G <- matrix(
    sample(c(0L, 1L, 2L, NA_integer_), n * M, replace = TRUE, prob = c(0.45, 0.30, 0.20, 0.05)),
    nrow = n, ncol = M
  )
  # Add a monomorphic SNP and a 2-class low-MAF SNP
  G[, 9L] <- 0L
  G[, 10L] <- c(rep(0L, n - 4L), rep(1L, 4L))
  grp <- ordered(rep(c("mild", "mod", "sev"), each = 20L), levels = c("mild", "mod", "sev"))
  st <- rep(c("S1", "S2"), times = 30L)

  vec_un <- jt_trend_stats(G, grp)
  cpp_un <- jt_gwas(G, grp, B = 19L, screen = 0, ncores = 1L, seed = 42L, verbose = FALSE)
  expect_false(vec_un$valid[9L])
  expect_true(vec_un$valid[10L])

  v_idx <- cpp_un$results$snp
  expect_equal(vec_un$J[v_idx], cpp_un$results$J, tolerance = 1e-12)
  expect_equal(vec_un$z[v_idx], cpp_un$results$z, tolerance = 1e-12)
  expect_equal(vec_un$direction[v_idx], cpp_un$results$direction)

  vec_st <- jt_trend_stats(G, grp, strata = st)
  cpp_st <- jt_gwas(G, grp, B = 19L, screen = 0, ncores = 1L, seed = 42L, verbose = FALSE, strata = st)
  vs_idx <- cpp_st$results$snp
  expect_equal(vec_st$J[vs_idx], cpp_st$results$J, tolerance = 1e-12)
  expect_equal(vec_st$z[vs_idx], cpp_st$results$z, tolerance = 1e-12)
})

test_that("compute_grm returns symmetric PSD matrix and handles missingness", {
  set.seed(402L)
  n <- 50L; M <- 80L
  G <- matrix(stats::rbinom(n * M, 2L, 0.25), nrow = n, ncol = M)
  G[sample.int(n * M, 40L)] <- NA_integer_
  G[, 1L] <- 0L # monomorphic column should be skipped

  K <- compute_grm(G, min_maf = 0.01, max_miss = 0.50, diag_jitter = 1e-4)
  expect_equal(dim(K), c(n, n))
  expect_equal(K, t(K), tolerance = 1e-12)
  ev <- eigen(K, symmetric = TRUE, only.values = TRUE)$values
  expect_true(min(ev) >= 0)
  expect_true(attr(K, "n_markers_used") < M)
})

test_that("fit_ordinal_logit_null orthogonalizes K against [1, X] when orth_grm = TRUE", {
  set.seed(403L)
  n <- 80L; M <- 100L
  anc <- rep(c(0L, 1L), each = n / 2L)
  p_i <- ifelse(anc == 0L, 0.10, 0.40)
  G <- matrix(stats::rbinom(n * M, 2L, rep(p_i, M)), nrow = n, ncol = M)
  K <- compute_grm(G)
  pcs <- eigen(K, symmetric = TRUE)$vectors[, 1:3, drop = FALSE]
  colnames(pcs) <- paste0("PC", 1:3)
  y <- ordered(cut(1.2 * anc + stats::rlogis(n), breaks = c(-Inf, -0.5, 0.5, Inf), labels = c("L", "M", "H")))

  nf_orth <- fit_ordinal_logit_null(y, X = pcs, K = K, orth_grm = TRUE)
  expect_true(isTRUE(nf_orth$orth_grm))
  expect_true(nf_orth$sigma_g2 >= 0 && nf_orth$sigma_g2 <= 12.0)

  # K_perp must be orthogonal to intercept and PCs
  Xm <- cbind(1.0, pcs)
  expect_lt(max(abs(crossprod(Xm, nf_orth$K))), 1e-10)
  expect_lt(nf_orth$d_bar, mean(diag(K)))

  # Reproducible null simulation
  Y1 <- simulate_ordinal_grm_null(nf_orth, X = pcs, B = 25L, seed = 99L)
  Y2 <- simulate_ordinal_grm_null(nf_orth, X = pcs, B = 25L, seed = 99L)
  expect_identical(Y1, Y2)
  expect_equal(dim(Y1), c(n, 25L))
  expect_true(all(Y1 %in% 1:3))
})

test_that("jt_grm_calibrated_test and jt_gwas(..., K = K) match across matrix, .bin, and PLINK .bed", {
  set.seed(404L)
  n <- 90L; m_bg <- 80L; m_test <- 12L
  anc <- stats::rnorm(n)
  G_bg <- matrix(0L, nrow = n, ncol = m_bg)
  for (j in seq_len(m_bg)) G_bg[, j] <- stats::rbinom(n, 2L, stats::plogis(-0.5 + 0.6 * anc))
  K <- compute_grm(G_bg)
  pcs <- eigen(K, symmetric = TRUE)$vectors[, 1:3, drop = FALSE]
  colnames(pcs) <- paste0("PC", 1:3)

  G_test <- matrix(0L, nrow = n, ncol = m_test)
  for (j in seq_len(m_test)) G_test[, j] <- stats::rbinom(n, 2L, stats::plogis(-0.5 + 0.6 * anc))
  G_test[sample.int(n * m_test, 15L)] <- NA_integer_

  # Plant a strong causal effect at SNP 1
  g1 <- G_test[, 1L]; g1[is.na(g1)] <- mean(g1, na.rm = TRUE)
  lat <- 0.8 * anc + 1.2 * as.numeric(scale(g1)) + stats::rlogis(n)
  y <- ordered(cut(lat, breaks = c(-Inf, -0.6, 0.6, Inf), labels = c("G1", "G2", "G3")))

  bin_f <- tempfile(fileext = ".bin")
  bed_pre <- tempfile("plink_grm_")
  on.exit(unlink(c(bin_f, paste0(bed_pre, c(".bed", ".bim", ".fam")))), add = TRUE)
  write_geno_bin(G_test, bin_f)
  plk <- write_plink_bed(G_test, bed_pre)

  fit_mat <- jt_grm_calibrated_test(G_test, y, K = K, X = pcs, B = 99L, seed = 77L)
  fit_bin <- jt_grm_calibrated_test(bin_f,  y, K = K, X = pcs, B = 99L, seed = 77L)
  fit_bed <- jt_grm_calibrated_test(plk$bed, y, K = K, X = pcs, B = 99L, seed = 77L)
  fit_via <- jt_gwas(G_test, y, B = 99L, seed = 77L, verbose = FALSE, covar = pcs, K = K)

  expect_s3_class(fit_mat, "ordgwas_grm")
  expect_s3_class(fit_via, "ordgwas_grm")
  expect_equal(fit_mat$results$z_grm_cal, fit_bin$results$z_grm_cal, tolerance = 1e-12)
  expect_equal(fit_mat$results$z_grm_cal, fit_bed$results$z_grm_cal, tolerance = 1e-12)
  expect_equal(fit_mat$results$p_grm_sim, fit_via$results$p_grm_sim, tolerance = 1e-12)
  expect_equal(fit_mat$p_fwer_grm, fit_via$p_fwer_grm, tolerance = 1e-12)

  # Causal SNP 1 should be strongly detected and increasing
  expect_lt(fit_mat$results$p_grm_sim[1L], 0.05)
  expect_equal(fit_mat$results$direction[1L], "increasing")

  # S3 print method runs cleanly
  out_txt <- capture.output(print(fit_mat))
  expect_true(any(grepl("GRM-calibrated", out_txt)))

  # cond_proj = TRUE also executes cleanly
  fit_cp <- jt_grm_calibrated_test(G_test, y, K = K, X = pcs, B = 99L, seed = 77L, cond_proj = TRUE)
  expect_true(is.finite(fit_cp$results$p_grm_sim[1L]))
})


test_that("compute_grm exclude (LOCO), jt_gwas(K=) default B/warnings, p_asymp_grm, and per-SNP p_fwer_grm", {
  set.seed(405L)
  n <- 60L; M <- 50L
  G <- matrix(stats::rbinom(n * M, 2L, 0.25), nrow = n, ncol = M)
  K_full <- compute_grm(G)
  K_loco_idx <- compute_grm(G, exclude = 1:10)
  K_loco_log <- compute_grm(G, exclude = seq_len(M) <= 10L)
  K_manual   <- compute_grm(G[, 11:M, drop = FALSE])

  expect_equal(K_loco_idx, K_loco_log, tolerance = 1e-12)
  expect_equal(K_loco_idx, K_manual,   tolerance = 1e-12)
  expect_lt(attr(K_loco_idx, "n_markers_used"), attr(K_full, "n_markers_used"))

  y <- ordered(rep(1:3, each = 20L))
  pcs <- eigen(K_loco_idx, symmetric = TRUE)$vectors[, 1:2, drop = FALSE]

  # Default B when K is provided should be 299L (not 10000L), and ignored args warn
  expect_warning(
    fit_def <- jt_gwas(G[, 1:10], y, K = K_loco_idx, covar = pcs,
                       screen = 2.0, ncores = 1L, seed = 11L, verbose = FALSE),
    "ignored when `K` is supplied"
  )
  expect_equal(fit_def$B, 299L)
  expect_true(all(c("p_asymp_grm", "p_fwer_grm") %in% names(fit_def$results)))
  expect_equal(
    fit_def$results$p_asymp_grm,
    2 * stats::pnorm(-abs(fit_def$results$z_grm_cal)),
    tolerance = 1e-12
  )
  expect_equal(min(fit_def$results$p_fwer_grm, na.rm = TRUE), fit_def$p_fwer_grm, tolerance = 1e-12)
})
