#' Write genotype matrix to binary file (SNP-major, uint8)
#'
#' File format: text header `"M n\n"`, then `M*n` bytes (values 0/1/2;
#' 255 denotes a missing genotype), SNP-major (all individuals for SNP 1,
#' then all individuals for SNP 2, ...).
#'
#' @param geno Numeric or integer matrix with exact values in {0,1,2,NA}.
#' @param path Output file path.
#' @param chunk Number of SNPs per write chunk (memory control).
#' @return Invisibly, `path`.
#' @examples
#' set.seed(1)
#' G <- matrix(stats::rbinom(20 * 5, 2, 0.3), nrow = 20, ncol = 5)
#' bin_path <- tempfile(fileext = ".bin")
#' write_geno_bin(G, bin_path)
#' G2 <- read_geno_bin(bin_path)
#' identical(unname(G), unname(G2))
#' unlink(bin_path)
#' @export
write_geno_bin <- function(geno, path, chunk = 5000L) {
  if (!is.matrix(geno) || !is.numeric(geno))
    stop("geno must be a numeric or integer matrix")
  n <- nrow(geno)
  M <- ncol(geno)
  if (n < 2L || M < 1L) stop("geno must have at least 2 rows and 1 column")
  if (any(is.nan(geno)) || any(!is.na(geno) & (!is.finite(geno) | !(geno %in% 0:2))))
    stop("geno values must be exactly 0, 1, 2, or NA")
  chunk <- as.integer(chunk)
  if (length(chunk) != 1L || is.na(chunk) || chunk < 1L)
    stop("chunk must be a positive integer")

  con <- file(path, open = "wb")
  on.exit(close(con), add = TRUE)
  writeLines(sprintf("%d %d", M, n), con, sep = "\n")
  for (start in seq(1L, M, by = chunk)) {
    end <- min(start + chunk - 1L, M)
    block <- geno[, start:end, drop = FALSE]
    block[is.na(block)] <- 255L
    writeBin(as.raw(as.vector(block)), con, size = 1L)
  }
  invisible(path)
}

#' Read binary genotype file into an integer matrix
#'
#' @param path File created by [write_geno_bin()].
#' @return List with `geno` (n x M integer matrix; missing values are NA), `n`, `M`.
#' @export
read_geno_bin <- function(path) {
  con <- file(path, open = "rb")
  on.exit(close(con), add = TRUE)
  hdr <- readLines(con, n = 1L, warn = FALSE)
  if (length(hdr) != 1L) stop("Missing genotype file header")
  parts <- strsplit(trimws(hdr), "\\s+")[[1]]
  if (length(parts) != 2L) stop("Invalid genotype header; expected 'M n'")
  M <- suppressWarnings(as.integer(parts[1]))
  n <- suppressWarnings(as.integer(parts[2]))
  if (is.na(M) || is.na(n) || M < 1L || n < 2L)
    stop("Invalid dimensions in genotype header")
  raw <- readBin(con, what = "raw", n = as.double(M) * as.double(n), size = 1L)
  if (length(raw) != as.double(M) * as.double(n))
    stop("Truncated genotype file")
  v <- as.integer(raw)
  if (any(!(v %in% c(0L, 1L, 2L, 255L))))
    stop("Invalid genotype code in binary file")
  v[v == 255L] <- NA_integer_
  geno <- matrix(v, nrow = n, ncol = M, byrow = FALSE)
  list(geno = geno, n = n, M = M)
}

#' Write genotype matrix to PLINK 1 SNP-major binary files (.bed/.bim/.fam)
#'
#' Writes an integer dosage matrix (`n x M`, with values in `{0, 1, 2, NA}`
#' counting copies of allele A2) to standard SNP-major PLINK 1 binary files.
#'
#' @param G Integer or numeric matrix (`n x M`) with exact values in `{0, 1, 2, NA}`.
#' @param prefix Output file prefix (without `.bed`/`.bim`/`.fam` extension).
#' @param iid Optional character vector of individual IDs of length `n`.
#' @param marker_ids Optional character vector of marker IDs of length `M`.
#' @param chr Optional chromosome vector of length `M` (default `1L`).
#' @param bp Optional base-pair position vector of length `M` (default `1000, 2000, ...`).
#' @param a1 Optional allele 1 character vector of length `M` (default `"A"`).
#' @param a2 Optional allele 2 character vector of length `M` (default `"G"`).
#' @return A named list with file paths `bed`, `bim`, and `fam`.
#' @examples
#' set.seed(1)
#' G <- matrix(stats::rbinom(20 * 5, 2, 0.3), nrow = 20, ncol = 5)
#' pref <- tempfile("ex_plink_")
#' files <- write_plink_bed(G, pref)
#' file.exists(files$bed)
#' unlink(unlist(files))
#' @export
write_plink_bed <- function(G, prefix, iid = NULL, marker_ids = NULL,
                            chr = NULL, bp = NULL, a1 = NULL, a2 = NULL) {
  if (!is.matrix(G) || !is.numeric(G)) {
    stop("`G` must be a numeric or integer matrix.", call. = FALSE)
  }
  n <- nrow(G)
  m <- ncol(G)
  if (n < 2L || m < 1L) {
    stop("`G` must have at least 2 rows and 1 column.", call. = FALSE)
  }
  if (any(is.nan(G)) || any(!is.na(G) & (!is.finite(G) | !(G %in% 0:2)))) {
    stop("`G` values must be exactly 0, 1, 2, or NA.", call. = FALSE)
  }
  if (is.null(iid)) iid <- paste0("IND", seq_len(n))
  if (is.null(marker_ids)) marker_ids <- paste0("SNP", seq_len(m))
  if (length(iid) != n) stop("`iid` length must match nrow(G).", call. = FALSE)
  if (length(marker_ids) != m) stop("`marker_ids` length must match ncol(G).", call. = FALSE)

  if (is.null(chr)) chr <- rep(1L, m)
  if (is.null(bp)) bp <- seq_len(m) * 1000L
  if (is.null(a1)) a1 <- rep("A", m)
  if (is.null(a2)) a2 <- rep("G", m)

  bed_path <- paste0(prefix, ".bed")
  bim_path <- paste0(prefix, ".bim")
  fam_path <- paste0(prefix, ".fam")

  n_bytes <- as.integer(ceiling(n / 4))
  pad <- n_bytes * 4L - n

  con <- file(bed_path, "wb")
  on.exit(close(con), add = TRUE)
  # PLINK 1 SNP-major magic header: 0x6c, 0x1b, 0x01
  writeBin(as.raw(c(0x6c, 0x1b, 0x01)), con)

  # Dosage -> PLINK 2-bit code (0=HomA1, 1=Missing, 2=Het, 3=HomA2)
  for (j in seq_len(m)) {
    g <- as.integer(G[, j])
    codes <- rep(1L, n)
    codes[!is.na(g) & g == 0L] <- 0L
    codes[!is.na(g) & g == 1L] <- 2L
    codes[!is.na(g) & g == 2L] <- 3L
    if (pad > 0L) codes <- c(codes, integer(pad))
    m4 <- matrix(codes, nrow = 4L)
    out_b <- m4[1L, ] + m4[2L, ] * 4L + m4[3L, ] * 16L + m4[4L, ] * 64L
    writeBin(as.raw(out_b), con)
  }

  bim_df <- data.frame(
    CHR = chr,
    SNP = marker_ids,
    CM  = rep(0L, m),
    BP  = bp,
    A1  = a1,
    A2  = a2,
    stringsAsFactors = FALSE
  )
  utils::write.table(bim_df, bim_path, sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE)

  fam_df <- data.frame(
    FID = iid,
    IID = iid,
    PAT = rep(0L, n),
    MAT = rep(0L, n),
    SEX = rep(0L, n),
    PHE = rep(-9L, n),
    stringsAsFactors = FALSE
  )
  utils::write.table(fam_df, fam_path, sep = " ", row.names = FALSE, col.names = FALSE, quote = FALSE)

  list(bed = bed_path, bim = bim_path, fam = fam_path)
}

# Internal helper: read a SNP-major PLINK 1 .bed file into an n x M integer matrix
.read_plink_bed_mat <- function(bed_path, n_expected = NULL) {
  prefix <- sub("\\.bed$", "", bed_path, ignore.case = TRUE)
  bim_path <- paste0(prefix, ".bim")
  fam_path <- paste0(prefix, ".fam")
  if (!file.exists(bed_path)) stop("PLINK .bed file not found: ", bed_path, call. = FALSE)
  if (!file.exists(bim_path)) stop("Matching .bim file not found: ", bim_path, call. = FALSE)
  if (!file.exists(fam_path)) stop("Matching .fam file not found: ", fam_path, call. = FALSE)

  M <- as.integer(.count_lines(bim_path))
  n <- as.integer(.count_lines(fam_path))
  if (!is.null(n_expected) && n != as.integer(n_expected)) {
    stop(sprintf(".fam individual count (%d) != length(groups) (%d).", n, as.integer(n_expected)), call. = FALSE)
  }
  if (M < 1L || n < 2L) stop("Invalid PLINK .bim/.fam dimensions.", call. = FALSE)

  n_bytes <- as.integer(ceiling(n / 4))
  expected_size <- 3 + as.double(M) * as.double(n_bytes)
  actual_size <- as.double(file.info(bed_path)$size)
  if (!is.finite(actual_size) || actual_size != expected_size) {
    stop(sprintf("Unexpected .bed file size (got %.0f bytes, expected %.0f).", actual_size, expected_size), call. = FALSE)
  }

  con <- file(bed_path, "rb")
  on.exit(close(con), add = TRUE)
  magic <- readBin(con, what = "raw", n = 3L)
  if (length(magic) != 3L || magic[1L] != as.raw(0x6c) ||
      magic[2L] != as.raw(0x1b) || magic[3L] != as.raw(0x01)) {
    stop("Not a valid SNP-major PLINK 1 .bed file (bad magic header).", call. = FALSE)
  }

  n_total_bytes <- as.double(M) * as.double(n_bytes)
  if (!is.finite(n_total_bytes) || n_total_bytes > .Machine$integer.max) {
    stop(
      "PLINK .bed payload exceeds R's single-vector read limit (2^31 - 1 bytes); use C++ chunked streaming via jt_gwas() with K = NULL or subset markers.",
      call. = FALSE
    )
  }
  raw_bytes <- readBin(con, what = "raw", n = as.integer(n_total_bytes))
  b_int <- as.integer(raw_bytes)
  lut <- c(0L, NA_integer_, 1L, 2L) # 00=HomA1(0), 01=Miss(NA), 10=Het(1), 11=HomA2(2)

  # Decode 4 individuals per byte across all M markers (bitw* returns 1D vectors)
  c0 <- lut[bitwAnd(b_int, 3L) + 1L]
  c1 <- lut[bitwAnd(bitwShiftR(b_int, 2L), 3L) + 1L]
  c2 <- lut[bitwAnd(bitwShiftR(b_int, 4L), 3L) + 1L]
  c3 <- lut[bitwAnd(bitwShiftR(b_int, 6L), 3L) + 1L]

  stacked <- rbind(c0, c1, c2, c3)
  G <- matrix(stacked, nrow = 4L * n_bytes, ncol = M)[seq_len(n), , drop = FALSE]
  storage.mode(G) <- "integer"
  G
}

# Internal helper: resolve matrix, .bed/prefix, or .bin path into an integer matrix
.resolve_geno_matrix <- function(geno, n_expected = NULL) {
  if (is.matrix(geno)) {
    if (!is.numeric(geno)) stop("`geno` matrix must be numeric or integer.", call. = FALSE)
    if (any(is.nan(geno)) || any(!is.na(geno) & (!is.finite(geno) | !(geno %in% 0:2)))) {
      stop("`geno` values must be exactly 0, 1, 2, or NA.", call. = FALSE)
    }
    if (!is.null(n_expected) && nrow(geno) != as.integer(n_expected)) {
      stop(sprintf("Genotype matrix row count (%d) != length(groups) (%d).", nrow(geno), as.integer(n_expected)), call. = FALSE)
    }
    storage.mode(geno) <- "integer"
    return(geno)
  }
  if (is.character(geno) && length(geno) == 1L) {
    has_bed_ext <- grepl("\\.bed$", geno, ignore.case = TRUE)
    if (has_bed_ext && file.exists(geno)) {
      return(.read_plink_bed_mat(geno, n_expected = n_expected))
    } else if (!has_bed_ext && file.exists(paste0(geno, ".bed"))) {
      return(.read_plink_bed_mat(paste0(geno, ".bed"), n_expected = n_expected))
    } else if (file.exists(geno)) {
      rt <- read_geno_bin(geno)
      if (!is.null(n_expected) && rt$n != as.integer(n_expected)) {
        stop(sprintf(".bin individual count (%d) != length(groups) (%d).", rt$n, as.integer(n_expected)), call. = FALSE)
      }
      return(rt$geno)
    } else {
      stop("Genotype file not found: ", geno, call. = FALSE)
    }
  }
  stop("`geno` must be a PLINK .bed/prefix, a .bin file path, or an integer matrix.", call. = FALSE)
}
