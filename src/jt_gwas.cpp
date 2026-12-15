#include <Rcpp.h>
#include <vector>
#include <cmath>
#include <algorithm>
#include <random>
#include <numeric>
#include <cstdio>
#include <cstdint>
#include <limits>
#include <unordered_map>
#include <atomic>
#ifdef _OPENMP
#include <omp.h>
#endif

#ifdef _WIN32
#define ORDGWAS_FSEEK _fseeki64
#define ORDGWAS_FTELL _ftelli64
#else
#define ORDGWAS_FSEEK fseeko
#define ORDGWAS_FTELL ftello
#endif

using namespace Rcpp;

static constexpr int NGENO = 3;
static constexpr int MAXK  = 16;
static constexpr uint8_t MISSING_GENO = 255;

// PLINK .bed 2-bit lookup table (counts A2 alleles):
// 00 (0) -> 0 (Hom A1), 01 (1) -> 255 (Missing), 10 (2) -> 1 (Het), 11 (3) -> 2 (Hom A2)
static constexpr uint8_t BED_LUT[4] = {0, MISSING_GENO, 1, 2};

static inline bool safe_mul_int64(int64_t a, int64_t b, int64_t& out) {
    if (a < 0 || b < 0) return false;
    if (a == 0 || b == 0) {
        out = 0;
        return true;
    }
    if (a > std::numeric_limits<int64_t>::max() / b) return false;
    out = a * b;
    return true;
}

static inline bool fits_size_t(int64_t v) {
    if (v < 0) return false;
    return (uint64_t)v <= (uint64_t)std::numeric_limits<size_t>::max();
}

static inline uint64_t parse_max_mem_bytes(double max_mem_gb) {
    if (std::isnan(max_mem_gb) || max_mem_gb < 0.0) {
        stop("max_mem_gb must be >= 0 (use 0 or Inf for unlimited)");
    }
    if (!std::isfinite(max_mem_gb) || max_mem_gb == 0.0) {
        return 0ULL; // unlimited
    }
    double bytes_d = max_mem_gb * 1024.0 * 1024.0 * 1024.0;
    if (bytes_d >= (double)std::numeric_limits<uint64_t>::max()) {
        return std::numeric_limits<uint64_t>::max();
    }
    uint64_t b = (uint64_t)bytes_d;
    return (b == 0ULL) ? 1ULL : b;
}

static inline void validate_seed_cpp(int seed) {
    if (seed == NA_INTEGER || seed <= 0) {
        stop("seed must be a single finite positive integer");
    }
}

static inline int validate_groups_cpp(const IntegerVector& groups) {
    const int64_t n = (int64_t)groups.size();
    if (n <= 0) stop("groups cannot be empty");
    int k = 0;
    for (int64_t i = 0; i < n; ++i) {
        int g = groups[i];
        if (g == NA_INTEGER || g < 0) {
            stop("Missing or negative group label");
        }
        if (g >= MAXK) {
            stop("Group label exceeds maximum supported groups (max 16; expected 0..k-1)");
        }
        if (g + 1 > k) k = g + 1;
    }
    if (k < 2) stop("Need at least 2 groups");
    return k;
}

// Tie-corrected Jonckheere-Terpstra statistic
static inline double jt_stat_from_table(const int32_t* t, int k) {
    double J = 0.0;
    for (int g = 0; g < k; ++g) {
        const int32_t* rg = t + g * NGENO;
        for (int h = g + 1; h < k; ++h) {
            const int32_t* rh = t + h * NGENO;
            J += (double)rg[0] * rh[1]
               + (double)rg[0] * rh[2]
               + (double)rg[1] * rh[2]
               + 0.5 * (
                   (double)rg[0] * rh[0]
                 + (double)rg[1] * rh[1]
                 + (double)rg[2] * rh[2]
               );
        }
    }
    return J;
}

struct Moments {
    double EJ;
    double Var;
    bool valid;
};

// SAS / NIST tie-corrected JT expectation and variance
static inline Moments compute_moments(const int32_t* gs, const int32_t* as,
                                      int k, double N) {
    Moments m = {0.0, 0.0, false};

    int active_g = 0;
    for (int g = 0; g < k; ++g) {
        if (gs[g] > 0) active_g++;
    }
    int active_a = 0;
    for (int a = 0; a < NGENO; ++a) {
        if (as[a] > 0) active_a++;
    }
    if (active_g < 2 || active_a < 2 || N < 3.0) {
        return m;
    }

    double sum_ng2 = 0.0;
    double sg1 = 0.0, sg2 = 0.0, sg3 = 0.0;
    for (int g = 0; g < k; ++g) {
        double ng = (double)gs[g];
        sum_ng2 += ng * ng;
        sg1 += ng * (ng - 1.0) * (2.0 * ng + 5.0);
        sg2 += ng * (ng - 1.0) * (ng - 2.0);
        sg3 += ng * (ng - 1.0);
    }
    m.EJ = 0.25 * (N * N - sum_ng2);

    double sa1 = 0.0, sa2 = 0.0, sa3 = 0.0;
    for (int a = 0; a < NGENO; ++a) {
        double ma = (double)as[a];
        sa1 += ma * (ma - 1.0) * (2.0 * ma + 5.0);
        sa2 += ma * (ma - 1.0) * (ma - 2.0);
        sa3 += ma * (ma - 1.0);
    }

    double v1 = (N * (N - 1.0) * (2.0 * N + 5.0) - sg1 - sa1) / 72.0;
    double v2 = (sg2 * sa2) / (36.0 * N * (N - 1.0) * (N - 2.0));
    double v3 = (sg3 * sa3) / (8.0 * N * (N - 1.0));

    m.Var = v1 + v2 + v3;
    m.valid = (m.Var > 1e-15);
    return m;
}

struct StrataInfo {
    bool active;
    int S;
    std::vector<int> code;
    std::vector<std::vector<int64_t>> positions;
};

static StrataInfo parse_strata_info(IntegerVector strata, int64_t n) {
    StrataInfo st;
    st.active = false;
    st.S = 0;
    if (strata.size() == 0) return st;
    if ((int64_t)strata.size() != n) stop("strata length != n");

    std::unordered_map<int, int> remap;
    remap.reserve(64);
    st.code.resize((size_t)n);
    int next_id = 0;
    for (int64_t i = 0; i < n; ++i) {
        int val = strata[i];
        if (val == NA_INTEGER || val < 0) {
            stop("Missing or negative stratum label");
        }
        auto it = remap.find(val);
        if (it == remap.end()) {
            remap[val] = next_id;
            st.code[(size_t)i] = next_id;
            next_id++;
        } else {
            st.code[(size_t)i] = it->second;
        }
    }
    st.S = next_id;
    st.positions.resize((size_t)st.S);
    for (int64_t i = 0; i < n; ++i) {
        st.positions[(size_t)st.code[(size_t)i]].push_back(i);
    }
    // Single stratum is mathematically identical to unstratified JT
    st.active = (st.S >= 2);
    return st;
}

struct StratJTResult {
    double J;
    double EJ;
    double Var;
    bool valid;
};

// equal-weight stratified JT statistic: sum of stratum-specific J, E[J], and Var(J)
// across all strata that are individually valid under within-stratum exchangeability.
static inline StratJTResult compute_stratified_jt(
    const uint8_t* row,
    const int* Gr_vec,
    int k,
    const StrataInfo& st,
    std::vector<int32_t>& table,
    std::vector<int32_t>& gsizes,
    std::vector<int32_t>& asizes
) {
    StratJTResult out = {0.0, 0.0, 0.0, false};
    for (int s = 0; s < st.S; ++s) {
        const auto& pos = st.positions[(size_t)s];
        if (pos.size() < 3) continue;

        std::fill(table.begin(), table.begin() + k * NGENO, 0);
        std::fill(gsizes.begin(), gsizes.begin() + k, 0);
        std::fill(asizes.begin(), asizes.end(), 0);
        int64_t nv_s = 0;

        for (size_t q = 0; q < pos.size(); ++q) {
            int64_t j = pos[q];
            uint8_t a = row[j];
            if (a == MISSING_GENO) continue;
            int g = Gr_vec[j];
            table[g * NGENO + a]++;
            gsizes[g]++;
            asizes[a]++;
            nv_s++;
        }

        Moments ms = compute_moments(gsizes.data(), asizes.data(), k, (double)nv_s);
        if (ms.valid) {
            out.J   += jt_stat_from_table(table.data(), k);
            out.EJ  += ms.EJ;
            out.Var += ms.Var;
        }
    }
    out.valid = (out.Var > 1e-15);
    return out;
}

// Shared Phase 2: Permutation, BY-FDR (over M_valid), and Global-Null maxT
static List run_phase2_permutation(
    int64_t M, int64_t M_valid, int64_t n, int k,
    const int* Gr,
    const std::vector<double>& J_obs,
    const std::vector<double>& z_obs,
    std::vector<std::vector<uint8_t>>& cand_rows,
    std::vector<int64_t>& cand_idx,
    std::vector<uint8_t>& cand_miss,
    int B, bool permute_all, int nthreads, int seed,
    const StrataInfo& st
) {
    const int64_t Mc = (int64_t)cand_idx.size();

    DataFrame empty_df = DataFrame::create(
        Named("snp")      = IntegerVector(),
        Named("J")        = NumericVector(),
        Named("z")        = NumericVector(),
        Named("p_asymp")  = NumericVector(),
        Named("p_perm")   = NumericVector(),
        Named("p_fdr")    = NumericVector(),
        Named("p_fwer")   = NumericVector()
    );
    if (Mc == 0) {
        return List::create(
            Named("n_snps")       = (double)M,
            Named("n_valid")      = (double)M_valid,
            Named("n_candidates") = 0.0,
            Named("B")            = B,
            Named("p_fwer")       = NA_REAL,
            Named("results")      = empty_df
        );
    }

    std::vector<double> Jc(Mc), zc(Mc), EJc(Mc), Varc(Mc);
    std::vector<int32_t> cand_asizes(Mc * NGENO, 0);
    std::vector<int64_t> cand_nvalid(Mc, 0);

    if (!st.active) {
        for (int64_t i = 0; i < Mc; ++i) {
            const uint8_t* row = cand_rows[i].data();
            int32_t gsizes_snp[MAXK] = {0};
            int32_t* as = &cand_asizes[i * NGENO];
            int64_t nv = 0;
            for (int64_t j = 0; j < n; ++j) {
                uint8_t a = row[j];
                if (a == MISSING_GENO) continue;
                gsizes_snp[Gr[j]]++;
                as[a]++;
                nv++;
            }
            cand_nvalid[i] = nv;
            Moments mm = compute_moments(gsizes_snp, as, k, (double)nv);
            EJc[i]  = mm.EJ;
            Varc[i] = mm.Var;
            Jc[i]   = J_obs[cand_idx[i]];
            zc[i]   = z_obs[cand_idx[i]];
        }
    } else {
        for (int64_t i = 0; i < Mc; ++i) {
            Jc[i] = J_obs[cand_idx[i]];
            zc[i] = z_obs[cand_idx[i]];
        }
    }

    double max_z_obs = 0.0;
    for (int64_t i = 0; i < Mc; ++i) {
        double az = std::abs(zc[i]);
        if (az > max_z_obs) max_z_obs = az;
    }

    std::vector<std::vector<int32_t>> local(nthreads, std::vector<int32_t>(Mc, 0));
    int32_t count_max = 0;
    std::vector<double> max_z_perm;
    if (permute_all) max_z_perm.resize((size_t)B, 0.0);

    validate_seed_cpp(seed);
    std::mt19937 rng((uint32_t)seed);

    if (n > (int64_t)std::numeric_limits<int>::max() || !fits_size_t(n)) {
        stop("Sample size n exceeds supported index/memory limits");
    }
    std::vector<int> perm((size_t)n), shuf((size_t)n);
    std::iota(perm.begin(), perm.end(), 0);

    std::vector<int> sub_labels;
    if (st.active) {
        size_t max_pos_sz = 0;
        for (int s = 0; s < st.S; ++s) {
            if (st.positions[(size_t)s].size() > max_pos_sz) {
                max_pos_sz = st.positions[(size_t)s].size();
            }
        }
        sub_labels.reserve(max_pos_sz);
    }

    for (int b = 0; b < B; ++b) {
        if (!st.active) {
            std::shuffle(perm.begin(), perm.end(), rng);
        } else {
            for (int s_idx = 0; s_idx < st.S; ++s_idx) {
                const auto& pos = st.positions[(size_t)s_idx];
                if (pos.size() > 1) {
                    sub_labels.clear();
                    for (size_t q = 0; q < pos.size(); ++q) {
                        sub_labels.push_back(perm[pos[q]]);
                    }
                    std::shuffle(sub_labels.begin(), sub_labels.end(), rng);
                    for (size_t q = 0; q < pos.size(); ++q) {
                        perm[pos[q]] = sub_labels[q];
                    }
                }
            }
        }
        for (int64_t j = 0; j < n; ++j) shuf[j] = Gr[perm[j]];

        double max_z_b = 0.0;
        #pragma omp parallel num_threads(nthreads) reduction(max:max_z_b)
        {
            int tid = 0;
            #ifdef _OPENMP
            tid = omp_get_thread_num();
            #endif
            std::vector<int32_t> table(MAXK * NGENO);
            std::vector<int32_t> gsizes_b(MAXK);
            std::vector<int32_t> asizes_b(NGENO);
            auto& lloc = local[tid];

            #pragma omp for schedule(static)
            for (int64_t i = 0; i < Mc; ++i) {
                const uint8_t* row = cand_rows[i].data();
                double az = 0.0;

                if (!st.active) {
                    std::fill(table.begin(), table.begin() + k * NGENO, 0);
                    double EJ_b  = EJc[i];
                    double Var_b = Varc[i];
                    bool ok = true;

                    if (cand_miss[i]) {
                        std::fill(gsizes_b.begin(), gsizes_b.begin() + k, 0);
                        for (int64_t j = 0; j < n; ++j) {
                            uint8_t a = row[j];
                            if (a == MISSING_GENO) continue;
                            int g = shuf[j];
                            table[g * NGENO + a]++;
                            gsizes_b[g]++;
                        }
                        Moments mm_b = compute_moments(
                            gsizes_b.data(),
                            &cand_asizes[i * NGENO],
                            k,
                            (double)cand_nvalid[i]
                        );
                        if (!mm_b.valid) {
                            ok = false;
                        } else {
                            EJ_b  = mm_b.EJ;
                            Var_b = mm_b.Var;
                        }
                    } else {
                        for (int64_t j = 0; j < n; ++j) {
                            table[shuf[j] * NGENO + row[j]]++;
                        }
                    }

                    if (ok) {
                        double J = jt_stat_from_table(table.data(), k);
                        double z = (J - EJ_b) / std::sqrt(Var_b);
                        az = std::abs(z);
                    } else {
                        // Degenerate permutation (zero variance under missingness):
                        // assign az = 0.0 so denominator remains fixed at B + 1
                        az = 0.0;
                    }
                } else {
                    StratJTResult sj = compute_stratified_jt(
                        row, shuf.data(), k, st, table, gsizes_b, asizes_b
                    );
                    if (sj.valid) {
                        az = std::abs((sj.J - sj.EJ) / std::sqrt(sj.Var));
                    } else {
                        az = 0.0;
                    }
                }

                if (az >= std::abs(zc[i])) lloc[i]++;
                if (az > max_z_b) max_z_b = az;
            }
        }
        if (permute_all) {
            max_z_perm[(size_t)b] = max_z_b;
            if (max_z_b >= max_z_obs) count_max++;
        }
    }

    IntegerVector snp_out(Mc);
    NumericVector J_out(Mc), z_out(Mc), p_asymp(Mc), p_perm(Mc), p_fdr(Mc), p_fwer_vec(Mc);
    for (int64_t i = 0; i < Mc; ++i) {
        int32_t s = 0;
        for (int t = 0; t < nthreads; ++t) {
            s += local[t][i];
        }
        if (cand_idx[i] >= (int64_t)std::numeric_limits<int>::max()) {
            stop("SNP index exceeds 32-bit R integer limit");
        }
        snp_out[i] = (int)(cand_idx[i] + 1);
        J_out[i]   = Jc[i];
        z_out[i]   = zc[i];
        p_asymp[i] = R_FINITE(zc[i]) ? (2.0 * R::pnorm(-std::abs(zc[i]), 0.0, 1.0, 1, 0)) : NA_REAL;
        p_perm[i]  = (1.0 + s) / (B + 1.0);
        p_fdr[i]   = NA_REAL;
        p_fwer_vec[i] = NA_REAL;
    }

    if (permute_all && M_valid > 0) {
        // Single-step global-null max-statistic p-values per marker
        std::sort(max_z_perm.begin(), max_z_perm.end());
        for (int64_t i = 0; i < Mc; ++i) {
            if (R_FINITE(zc[i])) {
                auto it = std::lower_bound(max_z_perm.begin(), max_z_perm.end(), std::abs(zc[i]));
                int32_t cnt_ge = (int32_t)(max_z_perm.end() - it);
                p_fwer_vec[i] = (1.0 + cnt_ge) / (B + 1.0);
            }
        }

        // Benjamini-Yekutieli (BY) adjustment across the m_fin finite permutation p-values
        // (equals M_valid under screen = 0 because degenerate permutations receive |Z| = 0)
        std::vector<int64_t> ord;
        ord.reserve(Mc);
        for (int64_t i = 0; i < Mc; ++i) {
            if (R_FINITE(p_perm[i])) {
                ord.push_back(i);
            }
        }
        const int64_t m_fin = (int64_t)ord.size();
        if (m_fin > 0) {
            double harmonic = 0.0;
            for (int64_t j = 1; j <= m_fin; ++j) harmonic += 1.0 / (double)j;
            std::sort(ord.begin(), ord.end(),
                      [&](int64_t a, int64_t b){ return p_perm[a] < p_perm[b]; });
            double prev = 1.0;
            for (int64_t i = m_fin - 1; i >= 0; --i) {
                int64_t idx = ord[i];
                double raw_by = p_perm[idx] * (double)m_fin * harmonic / (double)(i + 1);
                if (raw_by > 1.0) raw_by = 1.0;
                double v = std::min(prev, raw_by);
                p_fdr[idx] = v;
                prev = v;
            }
        }
    }

    DataFrame df = DataFrame::create(
        Named("snp")     = snp_out,
        Named("J")       = J_out,
        Named("z")       = z_out,
        Named("p_asymp") = p_asymp,
        Named("p_perm")  = p_perm,
        Named("p_fdr")   = p_fdr,
        Named("p_fwer")  = p_fwer_vec
    );

    return List::create(
        Named("n_snps")       = (double)M,
        Named("n_valid")      = (double)M_valid,
        Named("n_candidates") = (double)Mc,
        Named("B")            = B,
        Named("p_fwer")       = permute_all ? ((1.0 + count_max) / (B + 1.0)) : NA_REAL,
        Named("results")      = df
    );
}

// =========================================================================
// Full pipeline: PLINK .bed (SNP-major, 2-bit streaming)
// =========================================================================
// [[Rcpp::export]]
List jt_gwas_bed_cpp(std::string path,
                     double M_dbl,
                     IntegerVector groups,
                     int B, double screen,
                     int ncores, int seed,
                     IntegerVector strata = IntegerVector(),
                     double max_mem_gb = 4.0) {

    if (B <= 0) stop("B must be a positive integer");
    if (std::isnan(screen) || screen < 0.0) stop("screen must be >= 0");
    if (ncores < 1) stop("ncores must be >= 1");
    validate_seed_cpp(seed);
    const uint64_t max_cand_bytes = parse_max_mem_bytes(max_mem_gb);
    if (!std::isfinite(M_dbl) || M_dbl < 1.0 || std::floor(M_dbl) != M_dbl || M_dbl > 9e15) {
        stop("M must be a finite positive integer");
    }

    int64_t M = (int64_t)M_dbl;
    int64_t n = (int64_t)groups.size();
    if (!fits_size_t(M) || !fits_size_t(n) || n > (int64_t)std::numeric_limits<int>::max()) {
        stop("Dimensions M or n exceed supported memory/index limits");
    }
    int k = validate_groups_cpp(groups);

    StrataInfo st = parse_strata_info(strata, n);

    FILE* f = std::fopen(path.c_str(), "rb");
    if (!f) stop("Cannot open PLINK .bed file");

    uint8_t magic[3];
    if (std::fread(magic, 1, 3, f) != 3) {
        std::fclose(f); stop("Truncated PLINK .bed file (missing 3-byte header)");
    }
    if (magic[0] != 0x6c || magic[1] != 0x1b) {
        std::fclose(f); stop("Not a valid PLINK .bed file (bad magic bytes)");
    }
    if (magic[2] != 0x01) {
        std::fclose(f); stop("Only SNP-major PLINK .bed files (mode byte 0x01) are supported");
    }

    const int64_t bytes_per_snp = (n + 3) / 4;
    int64_t payload_bytes = 0;
    if (!safe_mul_int64(M, bytes_per_snp, payload_bytes) ||
        payload_bytes > std::numeric_limits<int64_t>::max() - 3) {
        std::fclose(f); stop("PLINK .bed expected file size overflows int64");
    }
    const int64_t expected_size = 3 + payload_bytes;

    if (ORDGWAS_FSEEK(f, 0, SEEK_END) != 0) {
        std::fclose(f); stop("Failed to seek to end of PLINK .bed file");
    }
    int64_t actual_size = (int64_t)ORDGWAS_FTELL(f);
    if (actual_size < 0) {
        std::fclose(f); stop("Failed to determine PLINK .bed file size");
    }
    if (actual_size != expected_size) {
        std::fclose(f);
        stop("PLINK .bed file size mismatch (expected " +
             std::to_string(expected_size) + " bytes for M=" +
             std::to_string(M) + ", n=" + std::to_string(n) +
             ", got " + std::to_string(actual_size) + ")");
    }
    if (ORDGWAS_FSEEK(f, 3, SEEK_SET) != 0) {
        std::fclose(f); stop("Failed to rewind PLINK .bed file");
    }

    int nthreads = 1;
    #ifdef _OPENMP
    int max_p = omp_get_num_procs();
    int lim_t = omp_get_thread_limit();
    int cap_t = (lim_t > 0 && lim_t < max_p) ? lim_t : max_p;
    if (cap_t < 1) cap_t = 1;
    nthreads = std::min(ncores, cap_t);
    if (nthreads < 1) nthreads = 1;
    #endif

    const int* Gr = INTEGER(groups);
    const bool permute_all = (screen <= 0.0);

    std::vector<double> J_obs(M, 0.0), z_obs(M, 0.0);
    std::vector<uint8_t> valid(M, 0);

    std::vector<std::vector<std::vector<uint8_t>>> th_rows(nthreads);
    std::vector<std::vector<int64_t>> th_idx(nthreads);
    std::vector<std::vector<uint8_t>> th_has_miss(nthreads);

    const int64_t CHUNK = 5000;
    std::vector<uint8_t> chunkbuf;
    std::atomic<uint64_t> cand_bytes_used(0);
    std::atomic<bool> mem_exceeded(false);

    for (int64_t start = 0; start < M; start += CHUNK) {
        int64_t csize = std::min(CHUNK, M - start);
        int64_t chunk_bytes = 0;
        if (!safe_mul_int64(csize, bytes_per_snp, chunk_bytes) || !fits_size_t(chunk_bytes)) {
            std::fclose(f); stop("PLINK .bed chunk buffer size overflows memory limits");
        }
        chunkbuf.resize((size_t)chunk_bytes);
        size_t got = std::fread(chunkbuf.data(), 1, (size_t)chunk_bytes, f);
        if ((int64_t)got != chunk_bytes) {
            std::fclose(f); stop("Unexpected EOF in PLINK .bed");
        }

        #pragma omp parallel num_threads(nthreads)
        {
            int tid = 0;
            #ifdef _OPENMP
            tid = omp_get_thread_num();
            #endif
            std::vector<int32_t> table(MAXK * NGENO);
            std::vector<int32_t> gsizes_snp(MAXK);
            std::vector<int32_t> asizes(NGENO);
            std::vector<uint8_t> unpacked((size_t)n);
            auto& lrows = th_rows[tid];
            auto& lidx  = th_idx[tid];
            auto& lmiss = th_has_miss[tid];

            #pragma omp for schedule(static)
            for (int64_t cs = 0; cs < csize; ++cs) {
                int64_t snp = start + cs;
                const uint8_t* brow = chunkbuf.data() + cs * bytes_per_snp;

                bool has_miss = false;
                if (!st.active) {
                    std::fill(table.begin(), table.begin() + k * NGENO, 0);
                    std::fill(gsizes_snp.begin(), gsizes_snp.begin() + k, 0);
                    std::fill(asizes.begin(), asizes.end(), 0);
                    int64_t n_valid = 0;

                    int64_t j = 0;
                    for (int64_t bi = 0; bi < bytes_per_snp; ++bi) {
                        uint8_t byte = brow[bi];
                        for (int s = 0; s < 4 && j < n; ++s, ++j) {
                            uint8_t a = BED_LUT[(byte >> (2 * s)) & 0x03];
                            unpacked[(size_t)j] = a;
                            if (a == MISSING_GENO) {
                                has_miss = true;
                                continue;
                            }
                            int g = Gr[j];
                            table[g * NGENO + a]++;
                            gsizes_snp[g]++;
                            asizes[a]++;
                            n_valid++;
                        }
                    }

                    Moments mm = compute_moments(gsizes_snp.data(), asizes.data(), k, (double)n_valid);
                    if (!mm.valid) continue;

                    valid[snp] = 1;
                    double J = jt_stat_from_table(table.data(), k);
                    double z = (J - mm.EJ) / std::sqrt(mm.Var);
                    J_obs[snp] = J;
                    z_obs[snp] = z;

                    if (permute_all || std::abs(z) >= screen) {
                        if (max_cand_bytes > 0ULL) {
                            uint64_t prev = cand_bytes_used.fetch_add((uint64_t)n, std::memory_order_relaxed);
                            if (prev > max_cand_bytes || (uint64_t)n > max_cand_bytes - prev) {
                                mem_exceeded.store(true, std::memory_order_relaxed);
                                continue;
                            }
                        }
                        lrows.emplace_back(unpacked.begin(), unpacked.end());
                        lidx.push_back(snp);
                        lmiss.push_back(has_miss ? 1 : 0);
                    }
                } else {
                    int64_t j = 0;
                    for (int64_t bi = 0; bi < bytes_per_snp; ++bi) {
                        uint8_t byte = brow[bi];
                        for (int s = 0; s < 4 && j < n; ++s, ++j) {
                            uint8_t a = BED_LUT[(byte >> (2 * s)) & 0x03];
                            unpacked[(size_t)j] = a;
                            if (a == MISSING_GENO) has_miss = true;
                        }
                    }

                    StratJTResult sj = compute_stratified_jt(
                        unpacked.data(), Gr, k, st, table, gsizes_snp, asizes
                    );
                    if (!sj.valid) continue;

                    valid[snp] = 1;
                    double z = (sj.J - sj.EJ) / std::sqrt(sj.Var);
                    J_obs[snp] = sj.J;
                    z_obs[snp] = z;

                    if (permute_all || std::abs(z) >= screen) {
                        if (max_cand_bytes > 0ULL) {
                            uint64_t prev = cand_bytes_used.fetch_add((uint64_t)n, std::memory_order_relaxed);
                            if (prev > max_cand_bytes || (uint64_t)n > max_cand_bytes - prev) {
                                mem_exceeded.store(true, std::memory_order_relaxed);
                                continue;
                            }
                        }
                        lrows.emplace_back(unpacked.begin(), unpacked.end());
                        lidx.push_back(snp);
                        lmiss.push_back(has_miss ? 1 : 0);
                    }
                }
            }
        }
        if (mem_exceeded.load(std::memory_order_relaxed)) {
            std::fclose(f);
            stop("Candidate genotype buffer exceeded max_mem_gb limit (" +
                 std::to_string(max_mem_gb) + " GB). Increase max_mem_gb or use a higher screen threshold.");
        }
    }
    std::fclose(f);

    int64_t M_valid = 0;
    for (int64_t s = 0; s < M; ++s) {
        if (valid[s]) M_valid++;
    }

    std::vector<std::vector<uint8_t>> cand_rows;
    std::vector<int64_t> cand_idx;
    std::vector<uint8_t> cand_miss;
    {
        size_t total = 0;
        for (int t = 0; t < nthreads; ++t) total += th_idx[t].size();
        cand_rows.reserve(total);
        cand_idx.reserve(total);
        cand_miss.reserve(total);
        for (int t = 0; t < nthreads; ++t) {
            for (size_t i = 0; i < th_idx[t].size(); ++i) {
                cand_rows.push_back(std::move(th_rows[t][i]));
                cand_idx.push_back(th_idx[t][i]);
                cand_miss.push_back(th_has_miss[t][i]);
            }
        }
    }

    return run_phase2_permutation(
        M, M_valid, n, k, Gr, J_obs, z_obs,
        cand_rows, cand_idx, cand_miss,
        B, permute_all, nthreads, seed, st
    );
}

// =========================================================================
// Full pipeline: custom .bin (1-byte streaming)
// =========================================================================
// [[Rcpp::export]]
List jt_gwas_file_cpp(std::string path,
                      IntegerVector groups,
                      int B, double screen,
                      int ncores, int seed,
                      IntegerVector strata = IntegerVector(),
                      double max_mem_gb = 4.0) {

    if (B <= 0) stop("B must be a positive integer");
    if (std::isnan(screen) || screen < 0.0) stop("screen must be >= 0");
    if (ncores < 1) stop("ncores must be >= 1");
    validate_seed_cpp(seed);
    const uint64_t max_cand_bytes = parse_max_mem_bytes(max_mem_gb);

    FILE* f = std::fopen(path.c_str(), "rb");
    if (!f) stop("Cannot open file");
    long long Mll, nll;
    if (std::fscanf(f, "%lld %lld", &Mll, &nll) != 2) {
        std::fclose(f); stop("Bad header (expected 'M n')");
    }
    int hc = std::fgetc(f);
    if (hc == '\r') {
        int hc2 = std::fgetc(f);
        if (hc2 != '\n') {
            std::fclose(f); stop("Invalid header delimiter in .bin file (expected LF or CRLF)");
        }
    } else if (hc != '\n') {
        std::fclose(f); stop("Invalid header delimiter in .bin file (expected LF or CRLF)");
    }

    if (Mll <= 0 || nll <= 0) {
        std::fclose(f); stop("M and n must be positive");
    }
    int64_t M = (int64_t)Mll, n = (int64_t)nll;
    if (!fits_size_t(M) || !fits_size_t(n) || n > (int64_t)std::numeric_limits<int>::max()) {
        std::fclose(f); stop("Dimensions M or n exceed supported memory/index limits");
    }
    if ((int64_t)groups.size() != n) {
        std::fclose(f); stop("groups length != n");
    }

    int64_t data_offset = (int64_t)ORDGWAS_FTELL(f);
    if (data_offset < 0) {
        std::fclose(f); stop("Failed to determine .bin header offset");
    }
    int64_t expected_payload = 0;
    if (!safe_mul_int64(M, n, expected_payload)) {
        std::fclose(f); stop(".bin expected payload size overflows int64");
    }
    if (ORDGWAS_FSEEK(f, 0, SEEK_END) != 0) {
        std::fclose(f); stop("Failed to seek to end of .bin file");
    }
    int64_t actual_size = (int64_t)ORDGWAS_FTELL(f);
    if (actual_size < 0) {
        std::fclose(f); stop("Failed to determine .bin file size");
    }
    if (actual_size < data_offset) {
        std::fclose(f); stop("Corrupted .bin file: file size smaller than header offset");
    }
    if (actual_size - data_offset != expected_payload) {
        std::fclose(f);
        stop(".bin file size mismatch (expected " +
             std::to_string(expected_payload) + " payload bytes, got " +
             std::to_string(actual_size - data_offset) + ")");
    }
    if (ORDGWAS_FSEEK(f, data_offset, SEEK_SET) != 0) {
        std::fclose(f); stop("Failed to rewind .bin file to payload");
    }

    int k = 0;
    try {
        k = validate_groups_cpp(groups);
    } catch (...) {
        std::fclose(f);
        throw;
    }

    StrataInfo st;
    try {
        st = parse_strata_info(strata, n);
    } catch (...) {
        std::fclose(f);
        throw;
    }

    int nthreads = 1;
    #ifdef _OPENMP
    int max_p = omp_get_num_procs();
    int lim_t = omp_get_thread_limit();
    int cap_t = (lim_t > 0 && lim_t < max_p) ? lim_t : max_p;
    if (cap_t < 1) cap_t = 1;
    nthreads = std::min(ncores, cap_t);
    if (nthreads < 1) nthreads = 1;
    #endif

    const int* Gr = INTEGER(groups);
    const bool permute_all = (screen <= 0.0);

    std::vector<double> J_obs(M, 0.0), z_obs(M, 0.0);
    std::vector<uint8_t> valid(M, 0);

    std::vector<std::vector<std::vector<uint8_t>>> th_rows(nthreads);
    std::vector<std::vector<int64_t>> th_idx(nthreads);
    std::vector<std::vector<uint8_t>> th_has_miss(nthreads);

    const int64_t CHUNK = 5000;
    std::vector<uint8_t> chunkbuf;
    std::atomic<uint64_t> cand_bytes_used(0);
    std::atomic<bool> mem_exceeded(false);

    for (int64_t start = 0; start < M; start += CHUNK) {
        int64_t csize = std::min(CHUNK, M - start);
        int64_t chunk_bytes = 0;
        if (!safe_mul_int64(csize, n, chunk_bytes) || !fits_size_t(chunk_bytes)) {
            std::fclose(f); stop(".bin chunk buffer size overflows memory limits");
        }
        chunkbuf.resize((size_t)chunk_bytes);
        size_t got = std::fread(chunkbuf.data(), 1, (size_t)chunk_bytes, f);
        if ((int64_t)got != chunk_bytes) {
            std::fclose(f); stop("Unexpected EOF");
        }

        int bad_code_found = 0;
        #pragma omp parallel num_threads(nthreads) reduction(|:bad_code_found)
        {
            int tid = 0;
            #ifdef _OPENMP
            tid = omp_get_thread_num();
            #endif
            std::vector<int32_t> table(MAXK * NGENO);
            std::vector<int32_t> gsizes_snp(MAXK);
            std::vector<int32_t> asizes(NGENO);
            auto& lrows = th_rows[tid];
            auto& lidx  = th_idx[tid];
            auto& lmiss = th_has_miss[tid];

            #pragma omp for schedule(static)
            for (int64_t cs = 0; cs < csize; ++cs) {
                int64_t snp = start + cs;
                const uint8_t* row = chunkbuf.data() + cs * n;

                bool bad = false;
                bool has_miss = false;
                for (int64_t j = 0; j < n; ++j) {
                    uint8_t a = row[j];
                    if (a == MISSING_GENO) {
                        has_miss = true;
                    } else if (a >= NGENO) {
                        bad = true;
                        bad_code_found = 1;
                        break;
                    }
                }
                if (bad) continue;

                if (!st.active) {
                    std::fill(table.begin(), table.begin() + k * NGENO, 0);
                    std::fill(gsizes_snp.begin(), gsizes_snp.begin() + k, 0);
                    std::fill(asizes.begin(), asizes.end(), 0);
                    int64_t n_valid = 0;
                    for (int64_t j = 0; j < n; ++j) {
                        uint8_t a = row[j];
                        if (a == MISSING_GENO) continue;
                        int g = Gr[j];
                        table[g * NGENO + a]++;
                        gsizes_snp[g]++;
                        asizes[a]++;
                        n_valid++;
                    }
                    Moments mm = compute_moments(gsizes_snp.data(), asizes.data(), k, (double)n_valid);
                    if (!mm.valid) continue;

                    valid[snp] = 1;
                    double J = jt_stat_from_table(table.data(), k);
                    double z = (J - mm.EJ) / std::sqrt(mm.Var);
                    J_obs[snp] = J;
                    z_obs[snp] = z;

                    if (permute_all || std::abs(z) >= screen) {
                        if (max_cand_bytes > 0ULL) {
                            uint64_t prev = cand_bytes_used.fetch_add((uint64_t)n, std::memory_order_relaxed);
                            if (prev > max_cand_bytes || (uint64_t)n > max_cand_bytes - prev) {
                                mem_exceeded.store(true, std::memory_order_relaxed);
                                continue;
                            }
                        }
                        lrows.emplace_back(row, row + n);
                        lidx.push_back(snp);
                        lmiss.push_back(has_miss ? 1 : 0);
                    }
                } else {
                    StratJTResult sj = compute_stratified_jt(
                        row, Gr, k, st, table, gsizes_snp, asizes
                    );
                    if (!sj.valid) continue;

                    valid[snp] = 1;
                    double z = (sj.J - sj.EJ) / std::sqrt(sj.Var);
                    J_obs[snp] = sj.J;
                    z_obs[snp] = z;

                    if (permute_all || std::abs(z) >= screen) {
                        if (max_cand_bytes > 0ULL) {
                            uint64_t prev = cand_bytes_used.fetch_add((uint64_t)n, std::memory_order_relaxed);
                            if (prev > max_cand_bytes || (uint64_t)n > max_cand_bytes - prev) {
                                mem_exceeded.store(true, std::memory_order_relaxed);
                                continue;
                            }
                        }
                        lrows.emplace_back(row, row + n);
                        lidx.push_back(snp);
                        lmiss.push_back(has_miss ? 1 : 0);
                    }
                }
            }
        }
        if (bad_code_found) {
            std::fclose(f);
            stop("Invalid genotype byte code in .bin file (expected 0, 1, 2, or 255)");
        }
        if (mem_exceeded.load(std::memory_order_relaxed)) {
            std::fclose(f);
            stop("Candidate genotype buffer exceeded max_mem_gb limit (" +
                 std::to_string(max_mem_gb) + " GB). Increase max_mem_gb or use a higher screen threshold.");
        }
    }
    std::fclose(f);

    int64_t M_valid = 0;
    for (int64_t s = 0; s < M; ++s) {
        if (valid[s]) M_valid++;
    }

    std::vector<std::vector<uint8_t>> cand_rows;
    std::vector<int64_t> cand_idx;
    std::vector<uint8_t> cand_miss;
    {
        size_t total = 0;
        for (int t = 0; t < nthreads; ++t) total += th_idx[t].size();
        cand_rows.reserve(total);
        cand_idx.reserve(total);
        cand_miss.reserve(total);
        for (int t = 0; t < nthreads; ++t) {
            for (size_t i = 0; i < th_idx[t].size(); ++i) {
                cand_rows.push_back(std::move(th_rows[t][i]));
                cand_idx.push_back(th_idx[t][i]);
                cand_miss.push_back(th_has_miss[t][i]);
            }
        }
    }

    return run_phase2_permutation(
        M, M_valid, n, k, Gr, J_obs, z_obs,
        cand_rows, cand_idx, cand_miss,
        B, permute_all, nthreads, seed, st
    );
}

// =========================================================================
// Single-SNP test (unified with jt_gwas missingness & stratified JT model)
// =========================================================================
// [[Rcpp::export]]
List jt_single_cpp(IntegerVector genos, IntegerVector groups,
                   int B, int seed,
                   IntegerVector strata = IntegerVector()) {
    if (B <= 0) stop("B must be a positive integer");
    validate_seed_cpp(seed);
    int64_t n = (int64_t)genos.size();
    if ((int64_t)groups.size() != n) stop("length mismatch");

    int k = validate_groups_cpp(groups);
    StrataInfo st = parse_strata_info(strata, n);

    std::vector<uint8_t> row((size_t)n);
    bool has_miss = false;
    for (int64_t j = 0; j < n; ++j) {
        int a = genos[j];
        if (a == NA_INTEGER) {
            row[(size_t)j] = MISSING_GENO;
            has_miss = true;
        } else if (a < 0 || a >= NGENO) {
            stop("Genotype must be 0, 1, 2, or NA");
        } else {
            row[(size_t)j] = (uint8_t)a;
        }
    }

    const int* Gr = INTEGER(groups);
    std::vector<int32_t> table(MAXK * NGENO, 0);
    std::vector<int32_t> gsizes(MAXK, 0);
    std::vector<int32_t> asizes(NGENO, 0);

    double J_obs = 0.0, EJ_obs = 0.0, Var_obs = 0.0;
    int64_t n_valid = 0;
    bool obs_valid = false;

    if (!st.active) {
        for (int64_t j = 0; j < n; ++j) {
            uint8_t a = row[(size_t)j];
            if (a == MISSING_GENO) continue;
            int g = Gr[j];
            table[g * NGENO + a]++;
            gsizes[g]++;
            asizes[a]++;
            n_valid++;
        }
        Moments mm = compute_moments(gsizes.data(), asizes.data(), k, (double)n_valid);
        if (mm.valid) {
            J_obs   = jt_stat_from_table(table.data(), k);
            EJ_obs  = mm.EJ;
            Var_obs = mm.Var;
            obs_valid = true;
        }
    } else {
        StratJTResult sj = compute_stratified_jt(
            row.data(), Gr, k, st, table, gsizes, asizes
        );
        if (sj.valid) {
            J_obs   = sj.J;
            EJ_obs  = sj.EJ;
            Var_obs = sj.Var;
            obs_valid = true;
        }
    }

    if (!obs_valid) {
        return List::create(
            Named("J")         = NA_REAL,
            Named("z")         = NA_REAL,
            Named("p_perm")    = 1.0,
            Named("direction") = "no_trend",
            Named("B")         = B
        );
    }

    double z = (J_obs - EJ_obs) / std::sqrt(Var_obs);
    double abs_z_obs = std::abs(z);

    std::mt19937 rng((uint32_t)seed);
    std::vector<int> perm((size_t)n), shuf((size_t)n);
    std::iota(perm.begin(), perm.end(), 0);

    std::vector<int> sub_labels;
    if (st.active) {
        size_t max_pos_sz = 0;
        for (int s = 0; s < st.S; ++s) {
            if (st.positions[(size_t)s].size() > max_pos_sz) {
                max_pos_sz = st.positions[(size_t)s].size();
            }
        }
        sub_labels.reserve(max_pos_sz);
    }

    int count = 0;
    std::vector<int32_t> ptable(MAXK * NGENO);
    std::vector<int32_t> gsizes_b(MAXK);
    std::vector<int32_t> asizes_b(NGENO);

    for (int b = 0; b < B; ++b) {
        if (!st.active) {
            std::shuffle(perm.begin(), perm.end(), rng);
        } else {
            for (int s_idx = 0; s_idx < st.S; ++s_idx) {
                const auto& pos = st.positions[(size_t)s_idx];
                if (pos.size() > 1) {
                    sub_labels.clear();
                    for (size_t q = 0; q < pos.size(); ++q) {
                        sub_labels.push_back(perm[(size_t)pos[q]]);
                    }
                    std::shuffle(sub_labels.begin(), sub_labels.end(), rng);
                    for (size_t q = 0; q < pos.size(); ++q) {
                        perm[(size_t)pos[q]] = sub_labels[q];
                    }
                }
            }
        }
        for (int64_t j = 0; j < n; ++j) shuf[(size_t)j] = Gr[perm[(size_t)j]];

        double az = 0.0;
        if (!st.active) {
            std::fill(ptable.begin(), ptable.begin() + k * NGENO, 0);
            double EJ_b  = EJ_obs;
            double Var_b = Var_obs;
            bool ok = true;

            if (has_miss) {
                std::fill(gsizes_b.begin(), gsizes_b.begin() + k, 0);
                for (int64_t j = 0; j < n; ++j) {
                    uint8_t a = row[(size_t)j];
                    if (a == MISSING_GENO) continue;
                    int g = shuf[(size_t)j];
                    ptable[g * NGENO + a]++;
                    gsizes_b[g]++;
                }
                Moments mm_b = compute_moments(gsizes_b.data(), asizes.data(), k, (double)n_valid);
                if (!mm_b.valid) {
                    ok = false;
                } else {
                    EJ_b  = mm_b.EJ;
                    Var_b = mm_b.Var;
                }
            } else {
                for (int64_t j = 0; j < n; ++j) {
                    ptable[shuf[(size_t)j] * NGENO + row[(size_t)j]]++;
                }
            }

            if (ok) {
                double Jb = jt_stat_from_table(ptable.data(), k);
                az = std::abs((Jb - EJ_b) / std::sqrt(Var_b));
            } else {
                az = 0.0;
            }
        } else {
            StratJTResult sj = compute_stratified_jt(
                row.data(), shuf.data(), k, st, ptable, gsizes_b, asizes_b
            );
            if (sj.valid) {
                az = std::abs((sj.J - sj.EJ) / std::sqrt(sj.Var));
            } else {
                az = 0.0;
            }
        }

        if (az >= abs_z_obs) count++;
    }

    std::string dir = (z > 0.0) ? "increasing" : ((z < 0.0) ? "decreasing" : "no_trend");

    return List::create(
        Named("J")         = J_obs,
        Named("z")         = z,
        Named("p_perm")    = (1.0 + count) / (B + 1.0),
        Named("direction") = dir,
        Named("B")         = B
    );
}
