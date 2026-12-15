# ordgwas

**Permutation- and Kinship-Calibrated Jonckheere–Terpstra Trend Test for Genome-Wide Association Studies of Ordinal Phenotypes**

`ordgwas` is an R/C++ package for nonparametric genome-wide association studies (GWAS) of ordinal categorical phenotypes (such as clinical disease severity grades, histopathological stages, and agronomic resistance scores). It pairs exact, both-margin tie-corrected Jonckheere–Terpstra (JT) trend statistics on $k \times 3$ genotype-by-phenotype contingency tables with two complementary calibration engines under a single interface (`jt_gwas()`):

1. **C++/OpenMP two-stage permutation engine** for homogeneous and discretely structured cohorts (`K = NULL`).
2. **Kinship-aware orthogonalized-GRM null calibration** for cohorts with continuous population structure and cryptic relatedness (`K` supplied).

## Installation

```r
# Install from a local source directory or tarball
install.packages("ordgwas", repos = NULL, type = "source")

# Or install with devtools and build the tutorial vignette
devtools::install_local("ordgwas", build_vignettes = TRUE)
```

After installation, open the package vignette with:

```r
vignette("ordgwas-introduction", package = "ordgwas")
```

## Key Features

- **Exact tie-corrected ordinal testing (`jt_gwas()`, `jt_test()`, `jt_trend_stats()`):** Evaluates monotonic dosage shifts across $k \in \{2, \dots, 16\}$ ordered phenotype categories without assuming equal category spacing or proportional odds. Missing genotypes are excluded on a marker-specific basis without imputation, and polymorphic low-MAF markers with two observed genotype classes are retained.
- **Chunked binary genotype I/O (`write_plink_bed()`, `write_geno_bin()`, `read_geno_bin()`):** Reads SNP-major 2-bit PLINK 1 `.bed`/`.bim`/`.fam` files (A2 allele dosage), custom 1-byte `.bin` files, and in-memory integer matrices in chunks of 5,000 markers with OpenMP parallelization.
- **Explicit multiplicity semantics:** Reports both normal-approximation (`p_asymp`) and shared-permutation (`p_perm`) *p*-values. When screening is disabled (`screen = 0`), `jt_gwas()` computes Benjamini–Yekutieli FDR (`p_fdr`) across all valid markers and per-SNP plus global single-step global-null max-statistic calibration (`p_fwer`). Under exploratory pre-screening (`screen > 0`), `p_fdr` and `p_fwer` are withheld (`NA`).
- **Discrete population structure (`strata`):** Computes an equal-weight stratified JT statistic paired with strictly within-stratum phenotype permutations. *(Note: optional linear covariate residualization via `covar` without `K` is an exploratory heuristic that acts as a no-op when covariate shifts are smaller than one ordinal category.)*
- **Kinship-aware GRM calibration (`compute_grm()`, `fit_ordinal_logit_null()`, `simulate_ordinal_grm_null()`, `jt_grm_calibrated_test()`, or `jt_gwas(..., K = K)`):** Projects fixed covariates `X` (e.g., top genotype PCs) out of the genetic relationship matrix ($\mathbf{K}_\perp = \mathbf{M}_{\mathbf{X}}\mathbf{K}\mathbf{M}_{\mathbf{X}}$), estimates the genetic variance component via Haseman–Elston method-of-moments with Zeger–Liang–Albert conditional scaling, and calibrates the rank-based JT statistic against shared cumulative-logit GRM null simulations (returning `z_grm_cal`, `p_grm_sim`, `p_asymp_grm`, and `p_fwer_grm`). Supports leave-one-chromosome-out (LOCO) GRM construction via `compute_grm(..., exclude = ...)`.

## Package Functions

| Function | Primary Role |
| :--- | :--- |
| `jt_gwas()` | Unified genome-wide GWAS interface (dispatches to C++/OpenMP permutation when `K = NULL` or GRM calibration when `K` is supplied). |
| `jt_test()` | Single-SNP tie-corrected JT test with SNP-specific `NA` exclusion and optional within-stratum permutation. |
| `jt_trend_stats()` | Vectorized BLAS-accelerated multi-SNP tie-corrected JT statistics without permutation. |
| `compute_grm()` | Builds a VanRaden-style GRM with MAF/missingness filters, diagonal jitter, and optional LOCO marker exclusion (`exclude`). |
| `fit_ordinal_logit_null()` | Orthogonalizes `K` against fixed covariates and fits the conditional cumulative-logit GRM null model. |
| `simulate_ordinal_grm_null()` | Simulates `B` shared null ordinal phenotype vectors from the fitted GRM null model. |
| `jt_grm_calibrated_test()` | Calibrates multi-SNP JT statistics against `B` shared cumulative-logit GRM null simulations. |
| `write_plink_bed()` | Writes an integer genotype matrix (`0`/`1`/`2`/`NA`) to SNP-major PLINK 1 `.bed`/`.bim`/`.fam` files. |
| `write_geno_bin()` / `read_geno_bin()` | Writes and reads custom 1-byte `.bin` genotype files. |

## Quick Start

```r
library(ordgwas)

set.seed(42)
n <- 400; M <- 100
G <- matrix(sample(0:2, n * M, replace = TRUE), nrow = n, ncol = M)
y <- ordered(
  sample(c("mild", "moderate", "severe"), n, replace = TRUE),
  levels = c("mild", "moderate", "severe")
)

# Introduce a monotonic dosage trend at SNP 1
G[, 1] <- pmin(2L, rbinom(n, size = 2L, prob = 0.1 + 0.25 * (as.integer(y) - 1L)))

# 1. Full multiplicity-calibrated permutation scan (screen = 0)
fit <- jt_gwas(G, y, B = 999, screen = 0, ncores = 1, seed = 42)
print(fit)

# 2. Single-SNP permutation test
jt_test(G[, 1], y, B = 999, seed = 42)

# 3. Kinship-aware GRM calibration (structured / related cohorts)
K <- compute_grm(G)
pcs <- eigen(K, symmetric = TRUE)$vectors[, 1:3, drop = FALSE]
fit_grm <- jt_gwas(G, y, K = K, covar = pcs, B = 299, seed = 42)
print(fit_grm)
```

## PLINK `.bed` Input

```r
fit <- jt_gwas("cohort.bed", groups, B = 4999, screen = 0, ncores = 4)
```

PLINK 1 SNP-major `.bed` bytes are decoded directly as A2 allele counts (`00 -> 0`, `01 -> NA`, `10 -> 1`, `11 -> 2`), so positive $Z$-statistics indicate increasing A2 dosage across higher ordinal categories. The phenotype vector `groups` must match the exact sample order of the `.fam` file.

## Method Selection Guide

| Cohort Structure | Recommended Call | Notes |
| :--- | :--- | :--- |
| Homogeneous cohort | `jt_gwas(geno, groups, B = 4999, screen = 0)` | Exact shared-permutation calibration via C++/OpenMP (`B` defaults to `10000`). |
| Discrete subpopulations | `jt_gwas(geno, groups, strata = s, screen = 0)` | Equal-weight stratified JT with within-stratum permutations. |
| Continuous structure / cryptic kinship | `jt_gwas(geno, groups, K = K, covar = pcs)` | Orthogonalized-GRM cumulative-logit null calibration (`B` defaults to `299`); use `compute_grm(..., exclude = ...)` for LOCO scans. |

## License

MIT + file `LICENSE`.
