# Vectorized BLAS-backed tie-corrected Jonckheere-Terpstra (JT) moments
# Matches the exact tie-corrected moments in src/jt_gwas.cpp (including var > 1e-15 validity).

.prep_geno_indicators <- function(geno) {
  if (!is.matrix(geno)) geno <- as.matrix(geno)
  storage.mode(geno) <- "integer"
  G0 <- matrix(0.0, nrow = nrow(geno), ncol = ncol(geno))
  G1 <- matrix(0.0, nrow = nrow(geno), ncol = ncol(geno))
  G2 <- matrix(0.0, nrow = nrow(geno), ncol = ncol(geno))
  G0[!is.na(geno) & geno == 0L] <- 1.0
  G1[!is.na(geno) & geno == 1L] <- 1.0
  G2[!is.na(geno) & geno == 2L] <- 1.0
  list(G0 = G0, G1 = G1, G2 = G2, n = nrow(geno), m = ncol(geno))
}

.make_upper_mat <- function(k) {
  U <- matrix(0.0, nrow = k, ncol = k)
  if (k >= 2L) U[upper.tri(U)] <- 1.0
  U
}

.jt_vec_moments <- function(T0, T1, T2, U) {
  n_g <- T0 + T1 + T2
  m0 <- colSums(T0)
  m1 <- colSums(T1)
  m2 <- colSums(T2)
  N <- m0 + m1 + m2

  n_pos_g <- colSums(n_g > 0)
  n_pos_a <- as.integer(m0 > 0) + as.integer(m1 > 0) + as.integer(m2 > 0)
  valid <- (N >= 3) & (n_pos_g >= 2L) & (n_pos_a >= 2L)

  U_T0 <- U %*% T0
  U_T1 <- U %*% T1
  U_T2 <- U %*% T2

  J <- colSums(
    T0 * (U_T1 + U_T2) +
    T1 * U_T2 +
    0.5 * (T0 * U_T0 + T1 * U_T1 + T2 * U_T2)
  )

  exp_J <- 0.25 * (N * N - colSums(n_g * n_g))

  sum_g_t1 <- colSums(n_g * (n_g - 1.0) * (2.0 * n_g + 5.0))
  sum_a_t1 <- m0 * (m0 - 1.0) * (2.0 * m0 + 5.0) +
              m1 * (m1 - 1.0) * (2.0 * m1 + 5.0) +
              m2 * (m2 - 1.0) * (2.0 * m2 + 5.0)
  v1 <- (N * (N - 1.0) * (2.0 * N + 5.0) - sum_g_t1 - sum_a_t1) / 72.0

  sum_g_t2 <- colSums(n_g * (n_g - 1.0) * (n_g - 2.0))
  sum_a_t2 <- m0 * (m0 - 1.0) * (m0 - 2.0) +
              m1 * (m1 - 1.0) * (m1 - 2.0) +
              m2 * (m2 - 1.0) * (m2 - 2.0)
  denom2 <- 36.0 * N * (N - 1.0) * (N - 2.0)
  v2 <- ifelse(N > 2.0 & denom2 > 0.0, (sum_g_t2 * sum_a_t2) / denom2, 0.0)

  sum_g_t3 <- colSums(n_g * (n_g - 1.0))
  sum_a_t3 <- m0 * (m0 - 1.0) + m1 * (m1 - 1.0) + m2 * (m2 - 1.0)
  denom3 <- 8.0 * N * (N - 1.0)
  v3 <- ifelse(N > 1.0 & denom3 > 0.0, (sum_g_t3 * sum_a_t3) / denom3, 0.0)

  var_J <- v1 + v2 + v3
  valid <- valid & is.finite(var_J) & (var_J > 1e-15)
  z <- ifelse(valid, (J - exp_J) / sqrt(pmax(var_J, 1e-30)), NA_real_)
  valid <- valid & is.finite(z)

  list(valid = valid, J = J, exp_J = exp_J, var_J = var_J, z = z)
}

.jt_all_snps_vec <- function(G_ind, y_int, k_levels, U, strata_list = NULL) {
  n <- G_ind$n
  m <- G_ind$m

  if (is.null(strata_list)) {
    Y_ind <- matrix(0.0, nrow = n, ncol = k_levels)
    ok_y <- !is.na(y_int)
    if (any(ok_y)) {
      Y_ind[cbind(which(ok_y), y_int[ok_y] + 1L)] <- 1.0
    }
    T0 <- crossprod(Y_ind, G_ind$G0)
    T1 <- crossprod(Y_ind, G_ind$G1)
    T2 <- crossprod(Y_ind, G_ind$G2)
    return(.jt_vec_moments(T0, T1, T2, U))
  }

  J_tot <- numeric(m)
  E_tot <- numeric(m)
  V_tot <- numeric(m)
  any_valid <- logical(m)

  for (pos in strata_list) {
    if (length(pos) < 3L) next
    y_s <- y_int[pos]
    ok_y <- !is.na(y_s)
    if (sum(ok_y) < 3L) next
    Y_s <- matrix(0.0, nrow = length(pos), ncol = k_levels)
    Y_s[cbind(which(ok_y), y_s[ok_y] + 1L)] <- 1.0

    T0 <- crossprod(Y_s, G_ind$G0[pos, , drop = FALSE])
    T1 <- crossprod(Y_s, G_ind$G1[pos, , drop = FALSE])
    T2 <- crossprod(Y_s, G_ind$G2[pos, , drop = FALSE])
    mom <- .jt_vec_moments(T0, T1, T2, U)

    v <- mom$valid
    if (any(v)) {
      any_valid[v] <- TRUE
      J_tot[v] <- J_tot[v] + mom$J[v]
      E_tot[v] <- E_tot[v] + mom$exp_J[v]
      V_tot[v] <- V_tot[v] + mom$var_J[v]
    }
  }

  valid <- any_valid & is.finite(V_tot) & (V_tot > 1e-15)
  z_tot <- ifelse(valid, (J_tot - E_tot) / sqrt(pmax(V_tot, 1e-30)), NA_real_)
  valid <- valid & is.finite(z_tot)

  list(valid = valid, J = J_tot, exp_J = E_tot, var_J = V_tot, z = z_tot)
}

#' Compute tie-corrected Jonckheere-Terpstra statistics across markers (vectorized)
#'
#' Evaluates exact tie-corrected JT moments (`J`, `exp_J`, `var_J`, `z`, and
#' two-sided asymptotic `p_asymp`) across all markers in a genotype matrix,
#' `.bin` file, or PLINK `.bed` file using BLAS-backed cross-products. Note that indicator matrices allocate approximately 24 bytes per genotype entry (three numeric `n x M` matrices) in RAM.
#'
#' @param geno An `n x M` integer/numeric genotype matrix with values in
#'   `{0, 1, 2, NA}`, a `.bin` file path, or a PLINK `.bed`/prefix path.
#' @param groups Length-`n` vector of ordinal group labels (numeric, character,
#'   or ordered factor; see [jt_gwas()]).
#' @param strata Optional discrete stratum vector of length `n` for equal-weight
#'   stratified JT moments. Default `NULL`.
#' @return A `data.frame` with columns `snp`, `valid`, `J`, `exp_J`, `var_J`,
#'   `z`, `p_asymp`, and `direction`.
#' @examples
#' set.seed(1)
#' G <- matrix(stats::rbinom(50 * 8, 2, 0.3), nrow = 50, ncol = 8)
#' pheno <- ordered(rep(1:5, each = 10))
#' jt_trend_stats(G, pheno)
#' @export
jt_trend_stats <- function(geno, groups, strata = NULL) {
  n_obs <- length(groups)
  if (n_obs < 3L) stop("`groups` must have length >= 3.", call. = FALSE)
  if (anyNA(groups)) stop("`groups` cannot contain NA values.", call. = FALSE)

  geno_mat <- .resolve_geno_matrix(geno, n_expected = n_obs)
  G_ind <- .prep_geno_indicators(geno_mat)
  m <- G_ind$m

  y_int <- .normalize_groups(groups)
  k_levels <- max(y_int) + 1L
  if (k_levels < 2L) stop("At least two ordinal categories are required.", call. = FALSE)
  U <- .make_upper_mat(k_levels)

  strata_list <- NULL
  if (!is.null(strata)) {
    strata_codes <- .normalize_strata(strata, n_obs)
    strata_list <- split(seq_len(n_obs), strata_codes)
  }

  res <- .jt_all_snps_vec(G_ind, y_int, k_levels, U, strata_list = strata_list)
  p_a <- ifelse(res$valid, 2.0 * stats::pnorm(-abs(res$z)), NA_real_)
  dir_vec <- ifelse(
    !res$valid, "no_trend",
    ifelse(res$z > 0, "increasing", ifelse(res$z < 0, "decreasing", "no_trend"))
  )

  data.frame(
    snp = seq_len(m),
    valid = res$valid,
    J = ifelse(res$valid, res$J, NA_real_),
    exp_J = ifelse(res$valid, res$exp_J, NA_real_),
    var_J = ifelse(res$valid, res$var_J, NA_real_),
    z = res$z,
    p_asymp = p_a,
    direction = dir_vec,
    stringsAsFactors = FALSE
  )
}
