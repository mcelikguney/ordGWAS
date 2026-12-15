#' Single-SNP JT test with permutation p-value
#'
#' Evaluates the tie-corrected Jonckheere-Terpstra trend test (or equal-weight
#' stratified JT test when `strata` is provided) using the same missing-genotype
#' permutation null as [jt_gwas()].
#'
#' @param genos Integer (or whole-number numeric) vector of length n,
#'   values in {0, 1, 2} or NA.
#' @param groups Ordinal group labels (see [jt_gwas()]).
#' @param B Number of permutations (single finite positive integer).
#' @param seed RNG seed (single finite positive integer).
#' @param strata Optional length-n vector of discrete stratum labels. Default `NULL`.
#' @return List with `J`, `z`, `p_perm`, `direction`, `B`.
#' @examples
#' set.seed(1)
#' geno <- stats::rbinom(60, 2, 0.3)
#' pheno <- ordered(rep(1:3, each = 20))
#' res <- jt_test(geno, pheno, B = 99L, seed = 1L)
#' res$z
#' res$p_perm
#' @export
jt_test <- function(genos, groups, B = 10000L, seed = 42L, strata = NULL) {
  if (length(genos) != length(groups)) {
    stop("`genos` and `groups` must have the same length.", call. = FALSE)
  }
  if (!is.numeric(genos)) stop("`genos` must be numeric/integer.", call. = FALSE)
  if (any(genos != floor(genos), na.rm = TRUE)) {
    stop("`genos` must contain integer values in {0, 1, 2} or NA.", call. = FALSE)
  }
  B <- .validate_pos_int(B, "B")
  seed_int <- .validate_pos_int(seed, "seed")
  if (anyNA(groups)) stop("`groups` cannot contain NA values.", call. = FALSE)

  genos <- as.integer(genos)
  if (any(genos < 0L | genos > 2L, na.rm = TRUE)) {
    stop("`genos` values must be in {0, 1, 2} or NA.", call. = FALSE)
  }
  g <- .normalize_groups(groups)
  strata_codes <- .normalize_strata(strata, length(genos))

  jt_single_cpp(genos, g, B, seed_int, strata_codes)
}
