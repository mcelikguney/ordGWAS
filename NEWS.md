# ordgwas 0.1.0

Initial release of `ordgwas`, providing a nonparametric Jonckheere–Terpstra (JT)
trend-testing framework for genome-wide association studies (GWAS) of ordinal
phenotypes with both permutation-based and kinship-aware calibration.

## Core Testing & Permutation Engine
* **`jt_gwas()` and `jt_test()`:** Exact both-margin tie-corrected JT trend
  statistics computed in $O(n + k^2)$ time on marker-specific $k \times 3$
  contingency tables ($k \in \{2, \dots, 16\}$), with marker-specific exclusion
  of missing genotypes (`NA`), retention of two-class low-MAF polymorphic
  markers, and shared-permutation Monte Carlo calibration.
* **Explicit Multiplicity & Tail Semantics:** Returns two-sided asymptotic
  normal-approximation *p*-values (`p_asymp`) alongside empirical permutation
  *p*-values (`p_perm`) with a fixed $B + 1$ denominator. When screening is
  disabled (`screen = 0`), computes Benjamini–Yekutieli FDR (`p_fdr`) across
  all valid finite markers and single-step global-null max-statistic calibration
  (`p_fwer`, reported per marker and globally); under exploratory pre-screening
  (`screen > 0`), `p_fdr` and `p_fwer` are returned as `NA`.
* **Discrete Population Stratification (`strata`):** Equal-weight stratified JT
  statistic paired with strictly within-stratum phenotype permutations in both
  `jt_gwas()` and `jt_test()`. Optional linear covariate residualization
  (`covar` when `K = NULL`) is documented as an exploratory heuristic.

* **OpenMP Thread Safety:** Fixed an issue where calling `jt_gwas(..., ncores = 1)` permanently altered the process-wide OpenMP thread count via `omp_set_num_threads()`; all parallel regions now use local `num_threads(nthreads)` clauses bounded by `omp_get_num_procs()` and `omp_get_thread_limit()`.

## Kinship-Aware GRM Null Calibration Extension
* **Integrated `jt_gwas(..., K = K)` and `jt_grm_calibrated_test()`:** Retains
  the rank-based tie-corrected JT statistic while calibrating significance
  against shared null ordinal phenotypes simulated from a conditional
  cumulative-logit GRM null model with covariate orthogonalization
  ($\mathbf{K}_\perp = \mathbf{M}_{\mathbf{X}}\mathbf{K}\mathbf{M}_{\mathbf{X}}$),
  exact $2 \times 2$ Haseman–Elston method-of-moments genetic variance
  estimation, and Zeger–Liang–Albert conditional scaling.
* **Calibration Outputs & Defaults:** Returns kinship-calibrated statistics and
  *p*-values (`z_grm_cal`, `p_grm_sim`, `p_asymp_grm`, `p_fwer_grm`), sets
  `B = 299L` by default when `K` is supplied (`10000L` otherwise), and warns if
  permutation-only arguments (`screen`, `ncores`, `max_mem_gb`, `strata`) are
  explicitly passed alongside `K`.
* **Supporting GRM & Vectorized Functions:** Exported `compute_grm()` (with
  `exclude` argument for leave-one-chromosome-out GRM construction),
  `fit_ordinal_logit_null()`, `simulate_ordinal_grm_null()`, and
  BLAS-vectorized `jt_trend_stats()`.

## Binary Genotype I/O & Robustness
* **Native PLINK & Custom Binary Input:** Added chunked C++/OpenMP readers for
  SNP-major 2-bit PLINK 1 `.bed`/`.bim`/`.fam` files (A2 allele dosage) and
  custom 1-byte `.bin` files, with configurable candidate-buffer memory guards
  (`max_mem_gb`), 64-bit payload overflow checks, and strict input validation.
* **Exported I/O Utilities:** Added `write_plink_bed()`, `write_geno_bin()`,
  `read_geno_bin()`, and S3 summary methods `print.ordgwas()` and
  `print.ordgwas_grm()`.

## Documentation & Testing
* Added tutorial vignette `vignettes/ordgwas-introduction.Rmd` covering
  single-SNP testing, binary/PLINK workflows, multiplicity resolution,
  stratified testing, and kinship-aware GRM calibration.
* Added `testthat` test suites (`tests/testthat/test-jt.R` and
  `tests/testthat/test-grm.R`) verifying tie-exact moments, missing-data and
  low-MAF handling, PLINK `.bed` round-trip I/O, stratified permutation, and
  orthogonalized-GRM calibration.
  