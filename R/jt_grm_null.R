# Kinship-aware orthogonalized-GRM cumulative-logit null calibration extension
# While the marker-level JT statistic remains nonparametric and rank-based,
# null calibration under kinship relies on the ordinal cumulative-logit GRM null model.

#' Compute a standardized genetic relationship matrix (GRM)
#'
#' Computes a VanRaden-style standardized kinship matrix
#' `K = (Z %*% t(Z)) / M_used` across polymorphic markers passing missingness
#' and minor allele frequency filters, with mean imputation of missing entries
#' and a small diagonal ridge (`diag_jitter`) for numerical stability.
#'
#' @param geno An `n x M` genotype matrix (`{0, 1, 2, NA}`), a `.bin` file path,
#'   or a PLINK `.bed`/prefix path.
#' @param min_maf Minimum allele frequency cutoff (markers with allele frequency
#'   `< min_maf` or `> 1 - min_maf` are excluded; default `0.01`).
#' @param max_miss Maximum per-marker missingness fraction allowed (default `0.50`).
#' @param diag_jitter Non-negative ridge added to the diagonal of `K` (default `1e-4`).
#' @param exclude Optional integer vector of 1-based marker indices or logical
#'   vector of length `M` specifying markers to exclude from GRM construction
#'   (for example, markers on the tested chromosome to build a leave-one-chromosome-out
#'   [LOCO] GRM). Default `NULL`.
#' @return A symmetric positive semi-definite `n x n` numeric GRM matrix with
#'   attribute `"n_markers_used"`.
#' @examples
#' set.seed(1)
#' G <- matrix(stats::rbinom(40 * 30, 2, 0.3), nrow = 40, ncol = 30)
#' K <- compute_grm(G)
#' dim(K)
#' @export
compute_grm <- function(geno, min_maf = 0.01, max_miss = 0.50, diag_jitter = 1e-4,
                        exclude = NULL) {
  G <- .resolve_geno_matrix(geno)
  n <- nrow(G)
  m <- ncol(G)
  if (!is.numeric(min_maf) || length(min_maf) != 1L || is.na(min_maf) || min_maf < 0 || min_maf >= 0.5) {
    stop("`min_maf` must be in [0, 0.5).", call. = FALSE)
  }
  if (!is.numeric(max_miss) || length(max_miss) != 1L || is.na(max_miss) || max_miss < 0 || max_miss > 1) {
    stop("`max_miss` must be in [0, 1].", call. = FALSE)
  }
  if (!is.numeric(diag_jitter) || length(diag_jitter) != 1L || is.na(diag_jitter) || diag_jitter < 0) {
    stop("`diag_jitter` must be a non-negative number.", call. = FALSE)
  }

  excl_mask <- rep(FALSE, m)
  if (!is.null(exclude)) {
    if (is.logical(exclude)) {
      if (length(exclude) != m || anyNA(exclude)) {
        stop("Logical `exclude` must have length ncol(geno) without NAs.", call. = FALSE)
      }
      excl_mask <- exclude
    } else if (is.numeric(exclude)) {
      if (anyNA(exclude) || any(!is.finite(exclude)) || any(exclude != floor(exclude)) ||
          any(exclude < 1L) || any(exclude > m)) {
        stop("Integer `exclude` indices must be valid 1-based column indices in 1..ncol(geno).", call. = FALSE)
      }
      excl_mask[as.integer(exclude)] <- TRUE
    } else {
      stop("`exclude` must be NULL, a logical vector, or an integer index vector.", call. = FALSE)
    }
  }

  Z <- matrix(0.0, nrow = n, ncol = m)
  keep <- logical(m)
  for (j in seq_len(m)) {
    if (excl_mask[j]) next
    col <- as.numeric(G[, j])
    miss_frac <- mean(is.na(col))
    if (miss_frac > max_miss) next
    mu <- mean(col, na.rm = TRUE)
    if (!is.finite(mu)) next
    col[is.na(col)] <- mu
    p_hat <- mu / 2.0
    if (p_hat < min_maf || p_hat > (1.0 - min_maf)) next
    denom <- sqrt(2.0 * p_hat * (1.0 - p_hat))
    if (!is.finite(denom) || denom <= 1e-12) next
    Z[, j] <- (col - mu) / denom
    keep[j] <- TRUE
  }

  n_used <- sum(keep)
  if (n_used < 1L) {
    stop("No polymorphic markers passed `min_maf` and `max_miss` filters for GRM computation.", call. = FALSE)
  }
  Z <- Z[, keep, drop = FALSE]
  K <- tcrossprod(Z) / n_used
  K <- 0.5 * (K + t(K))
  if (diag_jitter > 0) {
    diag(K) <- diag(K) + diag_jitter
  }
  attr(K, "n_markers_used") <- n_used
  K
}

# Exact 2x2 Method-of-Moments (Haseman-Elston / MINQUE) variance-component estimator
# orthogonal to fixed covariates X, mapped onto the cumulative-logit latent scale.
.estimate_grm_var_g <- function(y_ord, X = NULL, K = NULL) {
  if (is.null(K)) return(0.0)
  y_num <- as.numeric(y_ord)
  if (!is.finite(stats::sd(y_num)) || stats::sd(y_num) < 1e-8) return(0.0)

  n <- length(y_num)
  K_sym <- 0.5 * (as.matrix(K) + t(as.matrix(K)))

  if (!is.null(X) && ncol(as.matrix(X)) > 0L) {
    Xm <- cbind(1.0, as.matrix(X))
    qr_x <- qr(Xm)
    Q <- qr.Q(qr_x)
    M_X <- diag(n) - tcrossprod(Q)
    df_x <- n - qr_x$rank
  } else {
    M_X <- diag(n) - matrix(1.0 / n, nrow = n, ncol = n)
    df_x <- n - 1.0
  }

  if (df_x < 5.0) return(0.0)

  r_vec <- as.numeric(M_X %*% y_num)
  K_tilde <- M_X %*% K_sym %*% M_X

  # Exact MoM equations for Cov(r) = sigma_g^2 * K_tilde + sigma_e^2 * M_X:
  #   E[r^T r]     = sigma_g^2 * tr(K_tilde)   + sigma_e^2 * tr(M_X)
  #   E[r^T K_t r] = sigma_g^2 * tr(K_tilde^2) + sigma_e^2 * tr(K_tilde)
  tr_M  <- df_x
  tr_K  <- sum(diag(K_tilde))
  tr_K2 <- sum(K_tilde * K_tilde)

  q0 <- sum(r_vec * r_vec)
  q1 <- as.numeric(crossprod(r_vec, K_tilde %*% r_vec))

  det_A <- tr_K2 * tr_M - tr_K * tr_K
  if (!is.finite(det_A) || abs(det_A) < 1e-10) return(0.0)

  sg2_lin <- (q1 * tr_M - q0 * tr_K) / det_A
  se2_lin <- (tr_K2 * q0 - tr_K * q1) / det_A

  if (!is.finite(sg2_lin) || !is.finite(se2_lin) || sg2_lin <= 0.0) return(0.0)
  if (se2_lin <= 1e-8) se2_lin <- 1e-8

  h2_mom <- sg2_lin / (sg2_lin + se2_lin)
  h2_mom <- min(max(h2_mom, 0.0), 0.90)

  # Map heritability h2 onto the logistic latent variance scale (Var(logistic) = pi^2 / 3)
  var_logis <- (pi^2) / 3.0
  sigma_g2 <- (h2_mom / (1.0 - h2_mom)) * var_logis
  min(max(sigma_g2, 0.0), 12.0)
}

.normalize_X_grm <- function(X, n) {
  if (is.null(X)) return(NULL)
  if (is.data.frame(X)) X <- as.matrix(X)
  Xm <- if (is.matrix(X)) X else matrix(X, nrow = n)
  if (nrow(Xm) != n) stop("`nrow(X)` must match `length(y)`.", call. = FALSE)
  if (ncol(Xm) == 0L) return(NULL)
  if (!is.numeric(Xm) || anyNA(Xm) || any(!is.finite(Xm))) {
    stop("`X` must contain finite numeric values without NAs.", call. = FALSE)
  }
  if (is.null(colnames(Xm))) {
    colnames(Xm) <- paste0("X", seq_len(ncol(Xm)))
  }
  Xm
}

#' Fit an ordinal cumulative-logit null model with covariates and GRM random effect
#'
#' Fits the cumulative-logit null model used by [jt_grm_calibrated_test()]. When
#' fixed covariates `X` (such as top genotype PCs) are supplied alongside a GRM
#' `K`, setting `orth_grm = TRUE` (default) projects out the column space of
#' `[1, X]` (`K_perp = M_X K M_X`) so that leading ancestry axes are not
#' double-counted in both fixed effects and random genetic effects.
#'
#' @param y Length-`n` vector of ordinal phenotype labels (ordered factor,
#'   numeric, or character; unordered factors are rejected).
#' @param X Optional numeric vector, data frame, or `n x p` matrix of fixed
#'   covariates (excluding intercept).
#' @param K Optional positive semi-definite `n x n` genetic relationship matrix.
#' @param var_g Optional non-negative genetic random-effect variance
#'   (`sigma_g^2 >= 0`). If `NULL`, estimated via covariate-orthogonalized
#'   Haseman-Elston method of moments.
#' @param orth_grm Logical; if `TRUE` (default) and `X` is provided, orthogonalize
#'   `K` against `[1, X]` via `K_perp = M_X K M_X`.
#' @return A list containing `levels`, conditional threshold cutpoints `theta`,
#'   conditional covariate slopes `beta`, genetic variance `sigma_g2`,
#'   simulation kinship matrix `K` (`K_perp` when `orth_grm = TRUE`), average
#'   diagonal `d_bar`, and `orth_grm`.
#' @export
fit_ordinal_logit_null <- function(y, X = NULL, K = NULL, var_g = NULL, orth_grm = TRUE) {
  if (anyNA(y)) stop("`y` cannot contain NA values.", call. = FALSE)
  n <- length(y)
  y_int <- .normalize_groups(y)
  k <- max(y_int) + 1L
  if (k < 2L) stop("`y` must have at least two ordinal categories.", call. = FALSE)
  y_lvls <- if (is.factor(y) && is.ordered(y)) {
    levels(droplevels(y))
  } else {
    as.character(sort(unique(y)))
  }
  y_ord <- ordered(y_lvls[y_int + 1L], levels = y_lvls)

  X_mat <- .normalize_X_grm(X, n)

  if (!is.null(K)) {
    K <- as.matrix(K)
    if (!is.numeric(K) || !identical(dim(K), c(n, n)) || anyNA(K) || any(!is.finite(K))) {
      stop("`K` must be a finite numeric n x n matrix.", call. = FALSE)
    }
  }

  if (is.null(var_g)) {
    var_g <- .estimate_grm_var_g(y_ord = y_ord, X = X_mat, K = K)
  } else {
    var_g <- as.numeric(var_g)[1L]
    if (!is.finite(var_g) || var_g < 0) stop("`var_g` must be finite and >= 0.", call. = FALSE)
  }

  K_sim <- NULL
  d_bar <- 1.0
  if (!is.null(K)) {
    K_sym <- 0.5 * (K + t(K))
    if (isTRUE(orth_grm) && !is.null(X_mat)) {
      Xm <- cbind(1.0, X_mat)
      qr_x <- qr(Xm)
      Q <- qr.Q(qr_x)
      M_X <- diag(n) - tcrossprod(Q)
      K_sim <- M_X %*% K_sym %*% M_X
      K_sim <- 0.5 * (K_sim + t(K_sim))
    } else {
      K_sim <- K_sym
    }
    d_bar <- max(mean(diag(K_sim)), 0.0)
  }

  # Zeger-Liang-Albert (1988) marginal-to-conditional logistic scaling factor
  c_zla <- 16.0 * sqrt(3.0) / (15.0 * pi)
  scale_cond <- sqrt(1.0 + (c_zla^2) * var_g * d_bar)

  if (!is.null(X_mat)) {
    df_fit <- data.frame(y_ord = y_ord, X_mat, check.names = FALSE)
    fml <- stats::reformulate(colnames(df_fit)[-1L], response = "y_ord")
    fit_clm <- tryCatch(
      MASS::polr(fml, data = df_fit, method = "logistic", Hess = FALSE),
      error = function(e) NULL
    )
    if (!is.null(fit_clm)) {
      theta <- as.numeric(fit_clm$zeta) * scale_cond
      beta <- as.numeric(stats::coef(fit_clm)) * scale_cond
      return(list(
        levels = levels(y_ord),
        theta = theta,
        beta = beta,
        sigma_g2 = var_g,
        K = K_sim,
        d_bar = d_bar,
        orth_grm = isTRUE(orth_grm)
      ))
    }
  }

  tab_y <- as.numeric(table(y_ord))
  cum_p <- cumsum(tab_y[-k]) / sum(tab_y)
  cum_p <- pmin(pmax(cum_p, 1e-4), 1.0 - 1e-4)
  theta <- stats::qlogis(cum_p) * scale_cond
  beta <- if (!is.null(X_mat)) rep(0.0, ncol(X_mat)) else numeric(0)

  list(
    levels = levels(y_ord),
    theta = as.numeric(theta),
    beta = as.numeric(beta),
    sigma_g2 = var_g,
    K = K_sim,
    d_bar = d_bar,
    orth_grm = isTRUE(orth_grm)
  )
}

# Symmetric eigendecomposition factor supporting positive semi-definite K_perp
.sample_mvnorm_factor <- function(cov_mat) {
  cov_sym <- 0.5 * (cov_mat + t(cov_mat))
  eg <- eigen(cov_sym, symmetric = TRUE)
  vals <- pmax(eg$values, 0.0)
  eg$vectors %*% diag(sqrt(vals), nrow = length(vals))
}

#' Simulate shared ordinal phenotype vectors from a cumulative-logit GRM null model
#'
#' Draws `B` shared ordinal phenotype replicates from
#' `logit(P(Y_i <= c | u_i)) = theta_c - x_i^T beta - u_i`, where
#' `u ~ N(0, sigma_g^2 K_sim)`.
#'
#' @param null_fit Output list from [fit_ordinal_logit_null()].
#' @param X Optional covariate matrix (`n x p`) matching `null_fit$beta`.
#' @param B Number of null phenotype replicates (positive integer, default `299L`).
#' @param seed RNG seed (positive integer, default `42L`).
#' @return An `n x B` integer matrix of simulated category indices (`1..k`) with
#'   attribute `"levels"`.
#' @export
simulate_ordinal_grm_null <- function(null_fit, X = NULL, B = 299L, seed = 42L) {
  B <- .validate_pos_int(B, "B")
  seed_int <- .validate_pos_int(seed, "seed")
  set.seed(seed_int)

  theta <- null_fit$theta
  m_cut <- length(theta)
  k_levels <- m_cut + 1L
  n <- if (!is.null(null_fit$K)) {
    nrow(null_fit$K)
  } else if (!is.null(X)) {
    nrow(as.matrix(X))
  } else {
    stop("Cannot infer sample size `n` from `null_fit` or `X`.", call. = FALSE)
  }

  X_mat <- .normalize_X_grm(X, n)
  eta_fixed <- rep(0.0, n)
  if (!is.null(X_mat) && length(null_fit$beta) == ncol(X_mat)) {
    eta_fixed <- as.numeric(X_mat %*% null_fit$beta)
  }

  L_grm <- NULL
  if (!is.null(null_fit$sigma_g2) && null_fit$sigma_g2 > 0 && !is.null(null_fit$K)) {
    L_grm <- .sample_mvnorm_factor(null_fit$sigma_g2 * null_fit$K)
  }

  U_mat <- if (!is.null(L_grm)) {
    L_grm %*% matrix(stats::rnorm(n * B), nrow = n, ncol = B)
  } else {
    matrix(0.0, nrow = n, ncol = B)
  }

  Y_sim <- matrix(0L, nrow = n, ncol = B)
  for (b in seq_len(B)) {
    eta_tot <- eta_fixed + U_mat[, b]
    cum_probs <- matrix(0.0, nrow = n, ncol = k_levels)
    for (c_idx in seq_len(m_cut)) {
      cum_probs[, c_idx] <- stats::plogis(theta[c_idx] - eta_tot)
    }
    cum_probs[, k_levels] <- 1.0

    u_unif <- stats::runif(n)
    y_b <- rep(1L, n)
    for (c_idx in seq_len(m_cut)) {
      y_b <- y_b + as.integer(u_unif > cum_probs[, c_idx])
    }
    Y_sim[, b] <- y_b
  }

  attr(Y_sim, "levels") <- null_fit$levels
  Y_sim
}

.ridit_scores <- function(y_int) {
  r <- rank(y_int, ties.method = "average")
  s <- stats::sd(r)
  if (!is.finite(s) || s < 1e-12) return(rep(0.0, length(y_int)))
  (r - mean(r)) / s
}

#' Kinship-aware GRM-calibrated Jonckheere-Terpstra GWAS test
#'
#' Calibrates the nonparametric tie-corrected JT statistic against shared
#' ordinal phenotype simulations generated from a cumulative-logit GRM null model.
#' By default (`orth_grm = TRUE`), fixed covariates `X` (e.g., top genotype PCs)
#' are projected out of `K` (`K_perp = M_X K M_X`) so leading ancestry axes are
#' not double-counted, and marker-level empirical p-values use centered
#' standardized deviations `|Z_j^(b) - mu_j| >= |Z_j - mu_j|`.
#'
#' @param geno An `n x M` integer/numeric genotype matrix (`{0, 1, 2, NA}`),
#'   a `.bin` file path, or a PLINK `.bed`/prefix path.
#' @param groups Length-`n` vector of ordinal group labels (numeric, character,
#'   or ordered factor).
#' @param K Positive semi-definite `n x n` genetic relationship matrix (GRM),
#'   e.g. from [compute_grm()].
#' @param X Optional numeric vector, data frame, or `n x p` matrix of fixed
#'   covariates (e.g., top genotype PCs).
#' @param var_g Optional non-negative genetic variance (`sigma_g^2`). If `NULL`,
#'   estimated via Haseman-Elston method of moments.
#' @param B Number of shared null phenotype simulations (positive integer,
#'   default `299L`).
#' @param seed RNG seed (positive integer, default `42L`).
#' @param orth_grm Logical; if `TRUE` (default), orthogonalize `K` against
#'   `[1, X]` (`K_perp = M_X K M_X`) prior to null simulation.
#' @param cond_proj Logical; if `TRUE`, additionally apply Schur-complement
#'   conditional projection onto covariate rank scores `X^T ridit(Y)`. Default
#'   `FALSE` for stable conservative calibration under strong real-data structure.
#' @note This vectorized R module allocates approximately `24 * n * M` bytes for
#'   genotype indicator matrices plus `16 * B * M` bytes for null test-statistic
#'   matrices (e.g., ~2.95 GB at `B = 10000`, `M = 36900`). For exploratory or
#'   genome-wide GRM calibration, keep `B` moderate (default `299L`) or process
#'   markers in chunks.
#' @return An object of class `ordgwas_grm` (a list) containing:
#'   \itemize{
#'     \item `results`: `data.frame` with `snp`, `valid`, `J`, `exp_J`, `var_J`,
#'       `z`, `p_asymp`, `z_null_mean`, `z_null_sd`, `z_grm_cal`, `p_asymp_grm`
#'       (two-sided normal approximation on `z_grm_cal`), `p_grm_sim`
#'       (shared-simulation empirical p-value), `p_fdr` (Benjamini-Yekutieli
#'       adjusted q-value), `p_fwer_grm` (per-SNP single-step global-null
#'       max-statistic empirical p-value), and `direction`.
#'     \item `p_fwer_grm`: Global-null max-statistic empirical p-value on
#'       centered/scaled `|z_grm_cal|` (equals `min(results$p_fwer_grm)`).
#'     \item `null_fit`: Fitted null model list from [fit_ordinal_logit_null()].
#'     \item `n_snps`, `n_valid`, `B`, `orth_grm`, `cond_proj`.
#'   }
#' @examples
#' set.seed(1)
#' G <- matrix(stats::rbinom(50 * 20, 2, 0.3), nrow = 50, ncol = 20)
#' K <- compute_grm(G)
#' pheno <- ordered(rep(1:3, length.out = 50))
#' fit <- jt_grm_calibrated_test(G[, 1:5], pheno, K = K, B = 49L, seed = 1L)
#' head(fit$results)
#' @export
jt_grm_calibrated_test <- function(geno, groups, K, X = NULL, var_g = NULL,
                                   B = 299L, seed = 42L,
                                   orth_grm = TRUE, cond_proj = FALSE) {
  n <- length(groups)
  if (n < 3L) stop("`groups` must have length >= 3.", call. = FALSE)
  if (anyNA(groups)) stop("`groups` cannot contain NA values.", call. = FALSE)

  B <- .validate_pos_int(B, "B")
  seed_int <- .validate_pos_int(seed, "seed")
  geno_mat <- .resolve_geno_matrix(geno, n_expected = n)
  m <- ncol(geno_mat)

  y_obs_int <- .normalize_groups(groups)
  k_levels <- max(y_obs_int) + 1L
  if (k_levels < 2L) stop("At least two ordinal categories are required.", call. = FALSE)
  X_mat <- .normalize_X_grm(X, n)

  null_fit <- fit_ordinal_logit_null(
    y = groups, X = X_mat, K = K, var_g = var_g, orth_grm = orth_grm
  )
  Y_sim <- simulate_ordinal_grm_null(
    null_fit = null_fit, X = X_mat, B = B, seed = seed_int
  )

  G_ind <- .prep_geno_indicators(geno_mat)
  U <- .make_upper_mat(k_levels)
  obs_res <- .jt_all_snps_vec(G_ind, y_obs_int, k_levels, U, strata_list = NULL)
  obs_df <- data.frame(
    snp = seq_len(m),
    valid = obs_res$valid,
    J = ifelse(obs_res$valid, obs_res$J, NA_real_),
    exp_J = ifelse(obs_res$valid, obs_res$exp_J, NA_real_),
    var_J = ifelse(obs_res$valid, obs_res$var_J, NA_real_),
    z = obs_res$z,
    p_asymp = ifelse(obs_res$valid, 2.0 * stats::pnorm(-abs(obs_res$z)), NA_real_),
    stringsAsFactors = FALSE
  )
  valid_idx <- which(obs_df$valid)

  use_cond <- isTRUE(cond_proj) && !is.null(X_mat)
  p_cov <- if (use_cond) ncol(X_mat) else 0L
  S_null <- if (use_cond) matrix(0.0, nrow = B, ncol = p_cov) else NULL
  s_obs <- if (use_cond) as.numeric(crossprod(X_mat, .ridit_scores(y_obs_int))) else NULL

  z_null_mat <- matrix(NA_real_, nrow = B, ncol = m)
  for (b in seq_len(B)) {
    y_b_int <- as.integer(Y_sim[, b]) - 1L
    st_b <- .jt_all_snps_vec(G_ind, y_b_int, k_levels, U, strata_list = NULL)
    z_null_mat[b, ] <- ifelse(st_b$valid, st_b$z, NA_real_)
    if (use_cond) {
      S_null[b, ] <- as.numeric(crossprod(X_mat, .ridit_scores(y_b_int)))
    }
  }

  mu_vec <- rep(NA_real_, m)
  sd_vec <- rep(NA_real_, m)
  z_grm_cal <- rep(NA_real_, m)
  p_grm_sim <- rep(NA_real_, m)
  z_cal_null_mat <- matrix(NA_real_, nrow = B, ncol = m)

  if (use_cond && B > (p_cov + 5L)) {
    s_mean <- colMeans(S_null)
    S_c <- sweep(S_null, 2L, s_mean, "-")
    inv_SS <- solve(crossprod(S_c) + diag(1e-6, p_cov))
    h_diag <- rowSums((S_c %*% inv_SS) * S_c) + 1.0 / B
    scale_b <- 1.0 / sqrt(pmax(1.0 - h_diag, 0.2))
    h_obs <- 1.0 / B + as.numeric(crossprod(s_obs - s_mean, inv_SS %*% (s_obs - s_mean)))

    for (j in valid_idx) {
      zn <- z_null_mat[, j]
      fin_b <- is.finite(zn)
      nb <- sum(fin_b)
      if (nb >= (p_cov + 5L) && is.finite(obs_df$z[j])) {
        mu_j <- mean(zn[fin_b])
        zc <- zn[fin_b] - mu_j
        Sc_sub <- S_c[fin_b, , drop = FALSE]
        W_j <- as.numeric(solve(crossprod(Sc_sub) + diag(1e-6, p_cov), crossprod(Sc_sub, zc)))
        d_obs <- (obs_df$z[j] - mu_j) - sum((s_obs - s_mean) * W_j)
        d_null <- zc - as.numeric(Sc_sub %*% W_j)
        sd_j <- sqrt(sum(d_null^2) / max(nb - p_cov - 1L, 1L)) * sqrt(1.0 + h_obs)

        mu_vec[j] <- mu_j + sum((s_obs - s_mean) * W_j)
        sd_vec[j] <- sd_j

        d_null_adj <- d_null * scale_b[fin_b]
        p_grm_sim[j] <- (1.0 + sum(abs(d_null_adj) >= abs(d_obs))) / (nb + 1.0)
        if (is.finite(sd_j) && sd_j > 1e-8) {
          z_grm_cal[j] <- d_obs / sd_j
          z_cal_null_mat[fin_b, j] <- abs(d_null_adj) / sd_j
        }
      }
    }
  } else {
    for (j in valid_idx) {
      zn <- z_null_mat[, j]
      fin_b <- is.finite(zn)
      if (sum(fin_b) >= 5L && is.finite(obs_df$z[j])) {
        mu_j <- mean(zn[fin_b])
        sd_j <- stats::sd(zn[fin_b])
        mu_vec[j] <- mu_j
        sd_vec[j] <- sd_j

        dev_obs <- abs(obs_df$z[j] - mu_j)
        dev_null <- abs(zn[fin_b] - mu_j)
        p_grm_sim[j] <- (1.0 + sum(dev_null >= dev_obs)) / (sum(fin_b) + 1.0)

        if (is.finite(sd_j) && sd_j > 1e-8) {
          z_grm_cal[j] <- (obs_df$z[j] - mu_j) / sd_j
          z_cal_null_mat[fin_b, j] <- abs(zn[fin_b] - mu_j) / sd_j
        }
      }
    }
  }

  obs_df$z_null_mean <- mu_vec
  obs_df$z_null_sd <- sd_vec
  obs_df$z_grm_cal <- z_grm_cal
  obs_df$p_asymp_grm <- ifelse(is.finite(z_grm_cal), 2.0 * stats::pnorm(-abs(z_grm_cal)), NA_real_)
  obs_df$p_grm_sim <- p_grm_sim
  obs_df$p_fdr <- rep(NA_real_, m)
  fin_v <- which(obs_df$valid & is.finite(obs_df$p_grm_sim))
  if (length(fin_v) > 0L) {
    obs_df$p_fdr[fin_v] <- stats::p.adjust(obs_df$p_grm_sim[fin_v], method = "BY")
  }

  # Global-null max-statistic FWER (both per-SNP and global scalar) on |z_grm_cal|
  valid_cal <- which(is.finite(z_grm_cal))
  p_fwer_grm <- NA_real_
  p_fwer_grm_vec <- rep(NA_real_, m)
  if (length(valid_cal) > 0L) {
    obs_max_cal <- max(abs(z_grm_cal[valid_cal]), na.rm = TRUE)
    max_cal_null <- apply(z_cal_null_mat[, valid_cal, drop = FALSE], 1L, function(row) {
      if (all(!is.finite(row))) return(0.0)
      max(row, na.rm = TRUE)
    })
    p_fwer_grm <- (1.0 + sum(max_cal_null >= obs_max_cal)) / (B + 1.0)
    for (j in valid_cal) {
      p_fwer_grm_vec[j] <- (1.0 + sum(max_cal_null >= abs(z_grm_cal[j]))) / (B + 1.0)
    }
  }
  obs_df$p_fwer_grm <- p_fwer_grm_vec
  obs_df$direction <- ifelse(
    !is.finite(obs_df$z_grm_cal), "no_trend",
    ifelse(obs_df$z_grm_cal > 0, "increasing",
           ifelse(obs_df$z_grm_cal < 0, "decreasing", "no_trend"))
  )

  out <- list(
    results = obs_df,
    p_fwer_grm = p_fwer_grm,
    null_fit = null_fit,
    n_snps = as.double(m),
    n_valid = as.double(length(valid_idx)),
    B = B,
    orth_grm = isTRUE(orth_grm),
    cond_proj = isTRUE(cond_proj)
  )
  class(out) <- c("ordgwas_grm", "list")
  out
}

#' Print a kinship-aware ordgwas_grm result object
#'
#' @param x An object of class `ordgwas_grm` returned by [jt_grm_calibrated_test()]
#'   or [jt_gwas()] with `K` supplied.
#' @param ... Additional arguments (currently unused).
#' @return Invisibly returns `x`.
#' @export
print.ordgwas_grm <- function(x, ...) {
  cat(sprintf(
    "ordgwas (GRM-calibrated): %.0f SNPs (%.0f valid), B=%d, sigma_g2=%.3f (orth_grm=%s)\n",
    as.numeric(x$n_snps), as.numeric(x$n_valid), as.integer(x$B),
    as.numeric(x$null_fit$sigma_g2), as.character(x$orth_grm)
  ))
  if (is.finite(x$p_fwer_grm)) {
    cat(sprintf("Global-null max-statistic GRM p: %.4g\n", x$p_fwer_grm))
  }
  df <- x$results
  fin <- df[is.finite(df$p_grm_sim), , drop = FALSE]
  if (nrow(fin) > 0L) {
    lam_gc <- stats::median(fin$z_grm_cal^2, na.rm = TRUE) / stats::qchisq(0.5, df = 1)
    cat(sprintf("Calibrated genomic inflation (lambda_GC): %.3f\n", lam_gc))
    ord <- order(fin$p_grm_sim, -abs(fin$z_grm_cal))
    top <- utils::head(
      fin[ord, c("snp", "z", "z_grm_cal", "p_grm_sim", "p_fdr", "direction"), drop = FALSE],
      5L
    )
    cat("\nTop 5 markers by GRM-calibrated p-value:\n")
    print(top, row.names = FALSE)
  }
  invisible(x)
}
