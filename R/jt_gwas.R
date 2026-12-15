#' JT-based GWAS pipeline for ordinal phenotypes
#'
#' Runs the tie-corrected Jonckheere-Terpstra (JT) trend test across all markers
#' in a genotype matrix, 1-byte `.bin` file, or native 2-bit PLINK `.bed` file.
#' By default (`K = NULL`), uses the C++/OpenMP two-stage shared-permutation
#' engine (supporting equal-weight stratified testing via `strata`). When a
#' genetic relationship matrix `K` is supplied, automatically dispatches to the
#' kinship-aware orthogonalized-GRM cumulative-logit null calibration module
#' ([jt_grm_calibrated_test()]), treating `covar` as fixed-effect covariates `X`.
#'
#' @param geno One of:
#'   \itemize{
#'     \item Path to a PLINK `.bed` file or PLINK prefix (requires matching `.bim` and `.fam`).
#'       Genotypes are coded as A2 allele counts (0 = Hom A1, 1 = Het, 2 = Hom A2).
#'     \item Path to a `.bin` file created by [write_geno_bin()].
#'     \item An n x M integer matrix with values in {0, 1, 2, NA}.
#'   }
#' @param groups Length-n vector of ordinal group labels
#'   (e.g. 10, 20, 30). Mapped internally to 0..k-1 in order of
#'   `sort(unique(groups))`. Use an ordered factor if labels are
#'   non-numeric and their alphabetical order is wrong.
#' @param B Number of permutations or shared GRM null simulations (single finite
#'   positive integer). When `NULL` (default), uses `10000L` for permutation mode
#'   (`K = NULL`) and `299L` for kinship-aware GRM mode (`K` supplied).
#' @param screen Asymptotic |z| threshold for candidate selection
#'   (single finite non-negative number, default 4.0). Set to 0 to permute all
#'   valid SNPs and compute Benjamini-Yekutieli FDR (`p_fdr`) and global-null
#'   max-statistic `p_fwer` (both per-SNP and global). Ignored (with warning if
#'   explicitly supplied) when `K` is provided.
#' @param ncores Number of OpenMP threads (single finite positive integer;
#'   default: all cores). Ignored (with warning if explicitly supplied) when
#'   `K` is provided.
#' @param seed RNG seed (single finite positive integer).
#' @param verbose Print progress messages.
#' @param covar Optional numeric vector or n x p matrix of covariates (e.g. PCs).
#'   When `K = NULL`, performs an exploratory/heuristic linear residualization of
#'   ordinal group scores followed by rank-preserving re-quantization into k ordered
#'   groups. Note that when covariate shifts are smaller than one ordinal category
#'   (for example, a binary subpopulation indicator), rank-preserving re-quantization
#'   recovers the original ordinal labels unchanged (a no-op), and deterministic
#'   tie-breaking in `order()` depends on row order when residuals tie. Use `strata`
#'   for discrete structure or supply `K` (with `covar` passed as fixed covariates
#'   `X` into the cumulative-logit GRM null model) for continuous structure and
#'   kinship. Default `NULL`.
#' @param strata Optional length-n vector of discrete stratum labels (e.g. ancestry
#'   or PCA clusters) for `K = NULL`. When supplied, an equal-weight stratified
#'   JT statistic (unweighted sum of stratum-specific `J`, `E[J]`, and `Var(J)`
#'   across valid strata; unlike Van Elteren's `1/(n_s + 1)` weighting) is paired
#'   with within-stratum phenotype permutations so the observed statistic and null
#'   distribution share the exact same stratified null hypothesis. Ignored (with
#'   warning) when `K` is supplied. Default `NULL`.
#' @param max_mem_gb Maximum memory (in GB) allowed for storing candidate
#'   genotype rows in RAM during Stage 2 permutation (default `4.0`). Set to
#'   `Inf` or `0` to disable the memory cap. Ignored (with warning if explicitly
#'   supplied) when `K` is provided.
#' @param K Optional `n x n` positive semi-definite genetic relationship matrix
#'   (GRM) for kinship-aware null calibration via [jt_grm_calibrated_test()].
#'   Default `NULL` (uses the C++/OpenMP permutation engine).
#' @param var_g Optional non-negative genetic variance (`sigma_g^2`) passed to
#'   [jt_grm_calibrated_test()] when `K` is supplied (`NULL` estimates via
#'   Haseman-Elston method of moments).
#' @param orth_grm Logical; when `K` is supplied and `covar` is provided,
#'   project `[1, covar]` out of `K` (`K_perp = M_X K M_X`) before null simulation
#'   (default `TRUE`).
#' @param cond_proj Logical; when `K` is supplied, optionally apply conditional
#'   Schur-complement projection onto covariate rank scores (default `FALSE`).
#' @return When `K = NULL`, an object of class `ordgwas` (a list) with elements:
#'   \itemize{
#'     \item `n_snps`: Total number of markers processed.
#'     \item `n_valid`: Number of valid polymorphic markers with positive variance.
#'     \item `n_candidates`: Number of markers entering Stage 2 permutation.
#'     \item `B`: Number of shared permutations executed.
#'     \item `p_fwer`: Global-null max-statistic permutation p-value (`NA` when
#'       `screen > 0` or `n_valid == 0`).
#'     \item `results`: `data.frame` of candidate markers with columns `snp`
#'       (1-based index), `J`, `z`, `p_asymp` (two-sided normal approximation),
#'       `p_perm` (shared-permutation empirical p-value), `p_fdr`
#'       (Benjamini-Yekutieli adjusted q-value; `NA` when `screen > 0`),
#'       `p_fwer` (per-SNP single-step global-null max-statistic p-value; `NA`
#'       when `screen > 0`), and `direction` (`"increasing"`, `"decreasing"`, or
#'       `"no_trend"`).
#'   }
#'   When `K` is supplied, returns an object of class `ordgwas_grm` from
#'   [jt_grm_calibrated_test()].
#' @examples
#' set.seed(1)
#' G <- matrix(stats::rbinom(60 * 10, 2, 0.3), nrow = 60, ncol = 10)
#' pheno <- ordered(rep(1:3, each = 20))
#' fit <- jt_gwas(G, pheno, B = 99L, screen = 0, ncores = 1L,
#'                seed = 1L, verbose = FALSE)
#' head(fit$results)
#' @export
jt_gwas <- function(geno, groups, B = NULL, screen = 4.0,
                    ncores = NULL, seed = 42L, verbose = TRUE,
                    covar = NULL, strata = NULL, max_mem_gb = 4.0,
                    K = NULL, var_g = NULL, orth_grm = TRUE,
                    cond_proj = FALSE) {

  if (!is.null(K)) {
    B_use <- if (is.null(B)) 299L else B
    ignored <- character(0)
    if (!is.null(strata)) ignored <- c(ignored, "strata")
    if (!missing(screen)) ignored <- c(ignored, "screen")
    if (!missing(ncores) && !is.null(ncores)) ignored <- c(ignored, "ncores")
    if (!missing(max_mem_gb)) ignored <- c(ignored, "max_mem_gb")
    if (length(ignored) > 0L) {
      warning(
        sprintf(
          "Argument(s) %s are ignored when `K` is supplied (using kinship-aware GRM null calibration).",
          paste(sprintf("`%s`", ignored), collapse = ", ")
        ),
        call. = FALSE
      )
    }
    if (verbose) {
      message("Running kinship-aware GRM null calibration via jt_grm_calibrated_test().")
    }
    return(jt_grm_calibrated_test(
      geno = geno,
      groups = groups,
      K = K,
      X = covar,
      var_g = var_g,
      B = B_use,
      seed = seed,
      orth_grm = orth_grm,
      cond_proj = cond_proj
    ))
  }

  if (is.null(B)) B <- 10000L
  B <- .validate_pos_int(B, "B")
  seed_int <- .validate_pos_int(seed, "seed")

  if (length(screen) != 1L || !is.numeric(screen) || is.na(screen) || !is.finite(screen) || screen < 0) {
    stop("`screen` must be a single finite non-negative number.", call. = FALSE)
  }
  screen <- as.numeric(screen)

  if (length(max_mem_gb) != 1L || !is.numeric(max_mem_gb) || is.na(max_mem_gb) || max_mem_gb < 0) {
    stop("`max_mem_gb` must be a single non-negative number (or Inf for unlimited).", call. = FALSE)
  }
  max_mem_gb <- as.numeric(max_mem_gb)

  if (is.null(ncores)) {
    ncores <- parallel::detectCores(logical = TRUE)
    if (is.na(ncores) || ncores < 1L) ncores <- 1L
  }
  ncores <- .validate_pos_int(ncores, "ncores")

  n_obs <- length(groups)
  if (n_obs < 1L) stop("`groups` cannot be empty.", call. = FALSE)
  if (anyNA(groups)) stop("`groups` cannot contain NA values.", call. = FALSE)
  groups <- .normalize_groups(groups)

  if (!is.null(covar)) {
    if (verbose) {
      message("Note: `covar` (with `K = NULL`) performs exploratory heuristic residualization and does not guarantee exact covariate-adjusted Type I error control; for binary or small (<1 category) shifts, re-quantization may be a no-op.")
    }
    groups <- .adjust_groups_covar(groups, covar)
  }

  strata_codes <- .normalize_strata(strata, n_obs)

  if (is.character(geno) && length(geno) == 1L) {
    bed_path <- NULL
    has_bed_ext <- grepl("\\.bed$", geno, ignore.case = TRUE)
    if (has_bed_ext && file.exists(geno)) {
      bed_path <- geno
    } else if (!has_bed_ext && file.exists(paste0(geno, ".bed"))) {
      bed_path <- paste0(geno, ".bed")
    }

    if (!is.null(bed_path)) {
      prefix <- sub("\\.bed$", "", bed_path, ignore.case = TRUE)
      bim_path <- paste0(prefix, ".bim")
      fam_path <- paste0(prefix, ".fam")
      if (!file.exists(bim_path)) stop("Matching .bim file not found: ", bim_path, call. = FALSE)
      if (!file.exists(fam_path)) stop("Matching .fam file not found: ", fam_path, call. = FALSE)

      M <- .count_lines(bim_path)
      n_fam <- .count_lines(fam_path)
      if (n_fam != n_obs) {
        stop(sprintf(".fam individual count (%.0f) != length(groups) (%d).", n_fam, n_obs), call. = FALSE)
      }
      if (verbose) message(sprintf("Streaming PLINK .bed: %s (%.0f SNPs, %.0f samples)", bed_path, M, n_fam))
      res <- jt_gwas_bed_cpp(
        path    = normalizePath(bed_path, mustWork = TRUE),
        M_dbl   = as.double(M),
        groups  = groups,
        B       = B,
        screen  = screen,
        ncores  = ncores,
        seed    = seed_int,
        strata     = strata_codes,
        max_mem_gb = max_mem_gb
      )
    } else {
      if (!file.exists(geno)) stop("File not found: ", geno, call. = FALSE)
      if (verbose) message(sprintf("Streaming %s", geno))
      res <- jt_gwas_file_cpp(
        path    = normalizePath(geno, mustWork = TRUE),
        groups  = groups,
        B       = B,
        screen  = screen,
        ncores  = ncores,
        seed    = seed_int,
        strata     = strata_codes,
        max_mem_gb = max_mem_gb
      )
    }
  } else if (is.matrix(geno)) {
    if (nrow(geno) != n_obs) {
      stop(sprintf("Genotype matrix row count (%d) != length(groups) (%d).", nrow(geno), n_obs), call. = FALSE)
    }
    if (verbose) message("Writing matrix to temp .bin")
    tmp <- tempfile(fileext = ".bin")
    on.exit(unlink(tmp), add = TRUE)
    write_geno_bin(geno, tmp)
    res <- jt_gwas_file_cpp(
      path    = tmp,
      groups  = groups,
      B       = B,
      screen  = screen,
      ncores  = ncores,
      seed    = seed_int,
      strata     = strata_codes,
      max_mem_gb = max_mem_gb
    )
  } else {
    stop("`geno` must be a PLINK .bed/prefix, a .bin file path, or an integer matrix.", call. = FALSE)
  }

  if (nrow(res$results) > 0L) {
    res$results$direction <- ifelse(
      res$results$z > 0, "increasing",
      ifelse(res$results$z < 0, "decreasing", "no_trend")
    )
  } else {
    res$results$direction <- character(0)
  }
  if (screen > 0) {
    warning(
      "`screen > 0` performs data-dependent pre-screening: candidate `p_perm` values may suffer from selection bias and are strictly exploratory; `p_fdr` and genome-wide `p_fwer` are withheld (NA). Set `screen = 0` for valid genome-wide BY-FDR and global-null maxT calibration.",
      call. = FALSE
    )
  }
  class(res) <- c("ordgwas", "list")
  res
}

.validate_pos_int <- function(x, name) {
  if (length(x) != 1L || !is.numeric(x) || is.na(x) || !is.finite(x) ||
      x <= 0 || x != floor(x) || x > .Machine$integer.max) {
    stop(sprintf("`%s` must be a single finite positive integer.", name), call. = FALSE)
  }
  as.integer(x)
}

.normalize_strata <- function(strata, n_obs) {
  if (is.null(strata)) return(integer(0))
  if (!(is.numeric(strata) || is.character(strata) || is.factor(strata) || is.logical(strata))) {
    stop("`strata` must be a numeric, character, logical, or factor vector.", call. = FALSE)
  }
  if (length(strata) != n_obs) {
    stop(sprintf("`strata` length (%d) must match length(groups) (%d).", length(strata), n_obs), call. = FALSE)
  }
  if (anyNA(strata)) stop("`strata` cannot contain NA values.", call. = FALSE)
  as.integer(factor(strata, levels = unique(strata))) - 1L
}

.adjust_groups_covar <- function(groups_0based, covar) {
  n <- length(groups_0based)
  if (is.data.frame(covar)) {
    covar <- as.matrix(covar)
  }
  X <- if (is.matrix(covar)) covar else matrix(covar, nrow = n)
  if (nrow(X) != n) {
    stop(sprintf("`covar` row count (%d) must match length(groups) (%d).", nrow(X), n), call. = FALSE)
  }
  if (ncol(X) < 1L) stop("`covar` must have at least one column.", call. = FALSE)
  if (!is.numeric(X) || anyNA(X) || any(!is.finite(X))) {
    stop("`covar` must contain finite numeric values without NAs.", call. = FALSE)
  }
  k <- max(groups_0based) + 1L
  y_num <- as.numeric(groups_0based) + 1.0
  X_design <- cbind(1.0, X)
  fit <- stats::lm.fit(X_design, y_num)
  if (is.null(fit$residuals) || any(!is.finite(fit$residuals))) {
    stop("Linear covariate adjustment failed to produce finite residuals.", call. = FALSE)
  }
  if (fit$rank < ncol(X_design)) {
    warning("`covar` is rank-deficient or collinear with the intercept; redundant columns were dropped during residualization.", call. = FALSE)
  }
  resid_y <- as.numeric(fit$residuals)
  tab_counts <- tabulate(groups_0based + 1L, nbins = k)
  ord_r <- order(resid_y, method = "radix")
  out <- integer(n)
  pos <- 1L
  for (g_idx in seq_len(k)) {
    cnt <- tab_counts[g_idx]
    if (cnt > 0L) {
      out[ord_r[pos:(pos + cnt - 1L)]] <- g_idx - 1L
      pos <- pos + cnt
    }
  }
  out
}

.count_lines <- function(path) {
  con <- file(path, open = "rb")
  on.exit(close(con), add = TRUE)
  n_lines <- 0.0
  last_byte <- raw(0)
  total_bytes <- 0.0
  repeat {
    chunk <- readBin(con, what = "raw", n = 65536L)
    if (length(chunk) == 0L) break
    total_bytes <- total_bytes + as.numeric(length(chunk))
    n_lines <- n_lines + as.numeric(sum(chunk == as.raw(0x0a)))
    last_byte <- chunk[length(chunk)]
  }
  if (total_bytes > 0.0 && last_byte != as.raw(0x0a)) {
    n_lines <- n_lines + 1.0
  }
  n_lines
}

.normalize_groups <- function(groups) {
  if (is.factor(groups) && is.ordered(groups)) {
    as.integer(groups) - 1L
  } else if (is.numeric(groups) || is.character(groups)) {
    as.integer(factor(groups, levels = sort(unique(groups)))) - 1L
  } else if (is.factor(groups)) {
    stop("Unordered factor: use ordered factor to specify group order.", call. = FALSE)
  } else {
    stop("`groups` must be numeric, character, or ordered factor.", call. = FALSE)
  }
}

#' Print a ordgwas result object
#'
#' @param x An object of class `ordgwas` returned by [jt_gwas()].
#' @param ... Additional arguments (currently unused).
#' @return Invisibly returns `x`.
#' @export
print.ordgwas <- function(x, ...) {
  cat(sprintf("ordgwas: %.0f SNPs (%.0f valid), %.0f candidates, B=%d\n",
              as.numeric(x$n_snps), as.numeric(x$n_valid),
              as.numeric(x$n_candidates), as.integer(x$B)))
  if (is.finite(x$p_fwer)) {
    cat(sprintf("Global-null max-statistic permutation p: %.4g\n", x$p_fwer))
  } else {
    cat("Genome-wide max-statistic p: not computed (screening enabled; set screen = 0)\n")
  }
  if (nrow(x$results) > 0L) {
    if (all(is.na(x$results$p_fdr))) {
      top <- utils::head(x$results[order(x$results$p_perm), ], 5L)
      cat("\nTop 5 exploratory candidates by permutation p-value (no genome-wide FDR):\n")
    } else {
      top <- utils::head(x$results[order(x$results$p_fdr), ], 5L)
      cat("\nTop 5 candidates by BY-adjusted p-value:\n")
    }
    print(top, row.names = FALSE)
  }
  invisible(x)
}
