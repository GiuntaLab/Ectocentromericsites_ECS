# =============================================================================
# Sites_APA.R - Aggregate Peak Analysis (APA) of Hi-C contacts between pairs of 
# ectocentromeric sites, stratified by genomic distance: 
# box-only (BO) vs box-near-protein (BNP). 
# Haplotype-resolved Hi-C of RPE-1 cells, 25-kb resolution, raw counts.
# =============================================================================

# =============================================================================
# STEP 0 - SETUP, LIBRARIES AND USER CONFIGURATION (edit the paths below)
# =============================================================================

library(strawr)
library(dplyr)
library(tibble)
library(ggplot2)
library(patchwork)
library(scales)

work_dir       <- "path/to"             # CSV tables (and PDFs if make_figures)
bed_dir        <- "path/to"             # BED files with BO and BNP sites
hic_hap1       <- "path/to"
hic_hap2       <- "path/to"
chrom_map_path <- "path/to"

setwd(work_dir)

# Chromosome name map: BED name (e.g. chr1_hap1) -> Hi-C name (e.g. CM116096.1)
# (header = FALSE when reading)
chrom_map <- read.table(chrom_map_path,
                        header = FALSE, sep = "\t",
                        col.names = c("bed_name", "hic_name"),
                        stringsAsFactors = FALSE)

# =============================================================================
# STEP 1 - LOAD BED FILES AND BUILD SITE PAIRS
# =============================================================================

# --- 1.1 BNP: 8 columns (pre-defined pairs) ---
# chr1/start1/end1 and chr2/start2/end2 are the two anchors of each pair
# (CENP-B box motif and CENP-B peak); "distance" is the distance between them.
bnp_hap1_v3 <- read.table(
  file.path(bed_dir, "box-near-protein_5Mb_200kb_hap1.bed"),
  header = FALSE, sep = "\t",
  col.names = c("chr1", "start1", "end1",
                "chr2", "start2", "end2",
                "strand", "distance"),
  stringsAsFactors = FALSE)
bnp_hap2_v3 <- read.table(
  file.path(bed_dir, "box-near-protein_5Mb_200kb_hap2.bed"),
  header = FALSE, sep = "\t",
  col.names = c("chr1", "start1", "end1",
                "chr2", "start2", "end2",
                "strand", "distance"),
  stringsAsFactors = FALSE)

# Add the Hi-C chromosome name and drop pairs on chromosomes missing from the map
bnp_hap1_v3 <- bnp_hap1_v3 %>%
  dplyr::left_join(chrom_map, by = c("chr1" = "bed_name")) %>%
  dplyr::rename(chr_hic = hic_name) %>%
  dplyr::filter(!is.na(chr_hic))
bnp_hap2_v3 <- bnp_hap2_v3 %>%
  dplyr::left_join(chrom_map, by = c("chr1" = "bed_name")) %>%
  dplyr::rename(chr_hic = hic_name) %>%
  dplyr::filter(!is.na(chr_hic))

# --- 1.2 BO: 4 columns (single sites) ---
bo_hap1_v3 <- read.table(
  file.path(bed_dir, "box-only_5Mb_hap1.bed"),
  header = FALSE, sep = "\t",
  col.names = c("chr", "start", "end", "strand"),
  stringsAsFactors = FALSE)
bo_hap2_v3 <- read.table(
  file.path(bed_dir, "box-only_5Mb_hap2.bed"),
  header = FALSE, sep = "\t",
  col.names = c("chr", "start", "end", "strand"),
  stringsAsFactors = FALSE)

bo_hap1_v3 <- bo_hap1_v3 %>%
  dplyr::left_join(chrom_map, by = c("chr" = "bed_name")) %>%
  dplyr::rename(chr_hic = hic_name) %>%
  dplyr::filter(!is.na(chr_hic))
bo_hap2_v3 <- bo_hap2_v3 %>%
  dplyr::left_join(chrom_map, by = c("chr" = "bed_name")) %>%
  dplyr::rename(chr_hic = hic_name) %>%
  dplyr::filter(!is.na(chr_hic))

# --- 1.3 Build consecutive BO pairs ---
# For each chromosome, sites are ordered by position and each site is paired with
# the next one. Pairs more than 1 Mb apart are discarded.
build_consecutive_pairs_v3 <- function(df) {
  pairs_list <- list()
  for (chr in unique(df$chr_hic)) {
    df_chr <- df[df$chr_hic == chr, ]
    df_chr <- df_chr[order(df_chr$start), ]
    if (nrow(df_chr) < 2) next
    for (i in 1:(nrow(df_chr) - 1)) {
      pairs_list[[length(pairs_list) + 1]] <- data.frame(
        chr_hic  = chr,
        start1   = df_chr$start[i],
        end1     = df_chr$end[i],
        start2   = df_chr$start[i + 1],
        end2     = df_chr$end[i + 1],
        distance = df_chr$start[i + 1] - df_chr$start[i],
        stringsAsFactors = FALSE
      )
    }
  }
  do.call(rbind, pairs_list)
}

bo_pairs_h1_v3 <- build_consecutive_pairs_v3(bo_hap1_v3)
bo_pairs_h2_v3 <- build_consecutive_pairs_v3(bo_hap2_v3)
bo_pairs_h1_v3_filt <- bo_pairs_h1_v3[bo_pairs_h1_v3$distance <= 1000000, ]
bo_pairs_h2_v3_filt <- bo_pairs_h2_v3[bo_pairs_h2_v3$distance <= 1000000, ]

# =============================================================================
# STEP 2 - RANDOM CONTROL PAIRS AND APA MATRIX EXTRACTION
# =============================================================================

# --- 2.1 Chromosome sizes (from the .hic header) ---
get_chr_sizes_v3 <- function(hic_file) {
  tryCatch({
    props <- strawr::readBasicProperties(hic_file)
    return(setNames(as.numeric(props$length), props$name))
  }, error = function(e1) {
    chrs <- strawr::readHicChroms(hic_file)
    return(setNames(as.numeric(chrs$length), chrs$name))
  })
}

chr_sizes_h1_v3 <- get_chr_sizes_v3(hic_hap1)
chr_sizes_h2_v3 <- get_chr_sizes_v3(hic_hap2)

# --- 2.2 Generate N distance-matched random control pairs per real pair ---
# For each real pair, n_random pairs are drawn on the same chromosome with the
# same distance and a random start position (at least 250 kb from the ends).
# The seed is set per pair (seed_base + pair index) for reproducibility.
generate_random_pairs_v3 <- function(real_pairs, n_random = 5,
                                     chr_sizes, seed_base = 42) {
  random_list <- list()
  for (i in 1:nrow(real_pairs)) {
    set.seed(seed_base + i)
    chr  <- real_pairs$chr_hic[i]
    dist <- real_pairs$distance[i]
    chr_size <- chr_sizes[[chr]]
    if (is.null(chr_size) || dist >= chr_size) next
    for (j in 1:n_random) {
      max_pos <- chr_size - dist - 250000
      if (max_pos <= 250000) next
      pos1 <- sample(250000:max_pos, 1)
      pos2 <- pos1 + dist
      random_list[[length(random_list) + 1]] <- data.frame(
        chr_hic  = chr,
        start1   = pos1,    end1     = pos1 + 17,
        start2   = pos2,    end2     = pos2 + 17,
        distance = dist,    real_idx = i,
        stringsAsFactors = FALSE
      )
    }
  }
  do.call(rbind, random_list)
}

# --- 2.3 Extract the 11 x 11 APA matrix of one pair (+/-125 kb, 25-kb bins) ---
# Raw (NONE-normalized) contacts between the 11 bins around anchor 1 and the 11
# bins around anchor 2; the central pixel [6, 6] is the contact between the
# two anchor bins.
get_pair_matrix_v3 <- function(chr_hic, pos1, pos2, hic_file,
                               resolution = 25000, window = 5,
                               norm = "NONE") {
  bin1 <- floor(pos1 / resolution) * resolution
  bin2 <- floor(pos2 / resolution) * resolution
  if (bin1 > bin2) { tmp <- bin1; bin1 <- bin2; bin2 <- tmp }
  
  region1_start <- max(0, bin1 - window * resolution)
  region1_end   <- bin1 + window * resolution
  region2_start <- max(0, bin2 - window * resolution)
  region2_end   <- bin2 + window * resolution
  
  tryCatch({
    mat <- straw(
      norm, hic_file,
      paste0(chr_hic, ":", region1_start, ":", region1_end),
      paste0(chr_hic, ":", region2_start, ":", region2_end),
      "BP", resolution
    )
    if (nrow(mat) == 0) return(NULL)
    n_bins <- (2 * window) + 1
    mat_full <- matrix(0, nrow = n_bins, ncol = n_bins)
    for (k in 1:nrow(mat)) {
      row_idx <- (mat$x[k] - region1_start) / resolution + 1
      col_idx <- (mat$y[k] - region2_start) / resolution + 1
      if (row_idx >= 1 & row_idx <= n_bins &
          col_idx >= 1 & col_idx <= n_bins) {
        mat_full[row_idx, col_idx] <- mat$counts[k]
      }
    }
    mat_full
  }, error = function(e) NULL)
}

# --- 2.4 Extract the matrices of all pairs in a table ---
# Pairs whose matrix cannot be extracted (no contacts, error) are skipped.
extract_all_matrices <- function(pairs_df, hic_file, label) {
  matrices <- list()
  for (i in 1:nrow(pairs_df)) {
    m <- get_pair_matrix_v3(
      pairs_df$chr_hic[i],
      pairs_df$start1[i],
      pairs_df$start2[i],
      hic_file
    )
    if (!is.null(m)) {
      matrices[[length(matrices) + 1]] <- list(
        matrix   = m,
        distance = pairs_df$distance[i],
        idx      = i
      )
    }
  }
  matrices
}

# Generate random control pairs
random_bo_h1_v3   <- generate_random_pairs_v3(bo_pairs_h1_v3_filt, n_random = 5,
                                              chr_sizes = chr_sizes_h1_v3)
random_bo_h2_v3   <- generate_random_pairs_v3(bo_pairs_h2_v3_filt, n_random = 5,
                                              chr_sizes = chr_sizes_h2_v3)
random_bnp_h1_v3  <- generate_random_pairs_v3(bnp_hap1_v3, n_random = 5,
                                              chr_sizes = chr_sizes_h1_v3)
random_bnp_h2_v3  <- generate_random_pairs_v3(bnp_hap2_v3, n_random = 5,
                                              chr_sizes = chr_sizes_h2_v3)

# Extract APA matrices (real and random pairs, both haplotypes)
mat_real_bo_h1_v3   <- extract_all_matrices(bo_pairs_h1_v3_filt, hic_hap1, "BO real h1")
mat_real_bo_h2_v3   <- extract_all_matrices(bo_pairs_h2_v3_filt, hic_hap2, "BO real h2")
mat_random_bo_h1_v3 <- extract_all_matrices(random_bo_h1_v3, hic_hap1, "BO rand h1")
mat_random_bo_h2_v3 <- extract_all_matrices(random_bo_h2_v3, hic_hap2, "BO rand h2")
mat_real_bnp_h1_v3   <- extract_all_matrices(bnp_hap1_v3, hic_hap1, "BNP real h1")
mat_real_bnp_h2_v3   <- extract_all_matrices(bnp_hap2_v3, hic_hap2, "BNP real h2")
mat_random_bnp_h1_v3 <- extract_all_matrices(random_bnp_h1_v3, hic_hap1, "BNP rand h1")
mat_random_bnp_h2_v3 <- extract_all_matrices(random_bnp_h2_v3, hic_hap2, "BNP rand h2")

# =============================================================================
# STEP 3 - AGGREGATION BY DISTANCE BIN AND STATISTICS
#   Real and random pairs of both haplotypes are pooled within each 100-kb
#   distance bin. For each bin: Wilcoxon rank-sum test on the central-pixel
#   counts, fold-change (median real / median random) and Cohen's d.
# =============================================================================

distance_bins_v3 <- list(
  "0-100 kb"    = c(0,        100000),
  "100-200 kb"  = c(100000,   200000),
  "200-300 kb"  = c(200000,   300000),
  "300-400 kb"  = c(300000,   400000),
  "400-500 kb"  = c(400000,   500000),
  "500-600 kb"  = c(500000,   600000),
  "600-700 kb"  = c(600000,   700000),
  "700-800 kb"  = c(700000,   800000),
  "800-900 kb"  = c(800000,   900000),
  "900-1000 kb" = c(900000,  1000000)
)

# Central-pixel [6, 6] counts of the pairs whose distance falls in [dist_min, dist_max)
extract_center_values <- function(matrices_list, dist_min, dist_max) {
  vals <- c()
  for (m in matrices_list) {
    if (m$distance >= dist_min & m$distance < dist_max) {
      vals <- c(vals, m$matrix[6, 6])
    }
  }
  vals
}


# Cohen's d: difference of means divided by the pooled standard deviation
cohens_d_v3 <- function(x, y) {
  nx <- length(x); ny <- length(y)
  if (nx < 2 || ny < 2) return(NA)
  pooled_sd <- sqrt(((nx-1)*var(x) + (ny-1)*var(y)) / (nx+ny-2))
  if (pooled_sd == 0) return(NA)
  (mean(x) - mean(y)) / pooled_sd
}

# Test real vs random pairs in every distance bin (haplotypes pooled).
# Bins with fewer than 3 real or random values are reported as NA.
test_strat <- function(real_h1, real_h2, rand_h1, rand_h2,
                       alternative = "two.sided") {
  res <- data.frame()
  for (bin_name in names(distance_bins_v3)) {
    bounds <- distance_bins_v3[[bin_name]]
    d_min <- bounds[1]; d_max <- bounds[2]
    
    real_vals <- c(extract_center_values(real_h1, d_min, d_max),
                   extract_center_values(real_h2, d_min, d_max))
    rand_vals <- c(extract_center_values(rand_h1, d_min, d_max),
                   extract_center_values(rand_h2, d_min, d_max))
    
    n_real <- length(real_vals); n_rand <- length(rand_vals)
    if (n_real < 3 || n_rand < 3) {
      res <- rbind(res, data.frame(
        bin = bin_name, n_real = n_real, n_rand = n_rand,
        median_real = NA, median_rand = NA, fold_change = NA,
        wilcoxon_p = NA, cohens_d = NA))
      next
    }
    
    wt <- wilcox.test(real_vals, rand_vals, alternative = alternative)
    d  <- cohens_d_v3(real_vals, rand_vals)
    med_real <- median(real_vals, na.rm = TRUE)
    med_rand <- median(rand_vals, na.rm = TRUE)
    fc <- if (med_rand > 0) med_real / med_rand else NA
    
    res <- rbind(res, data.frame(
      bin = bin_name, n_real = n_real, n_rand = n_rand,
      median_real = med_real, median_rand = med_rand,
      fold_change = fc, wilcoxon_p = wt$p.value, cohens_d = d))
  }
  res
}

# BO: two-sided. BNP: one-sided 'greater'
strat_results_bo_v3 <- test_strat(
  mat_real_bo_h1_v3, mat_real_bo_h2_v3,
  mat_random_bo_h1_v3, mat_random_bo_h2_v3,
  alternative = "two.sided")

strat_results_bnp_v3 <- test_strat(
  mat_real_bnp_h1_v3, mat_real_bnp_h2_v3,
  mat_random_bnp_h1_v3, mat_random_bnp_h2_v3,
  alternative = "greater")

# =============================================================================
# STEP 4 - REPLICATION IN EACH HAPLOTYPE SEPARATELY (supplementary figure)
#   Same test applied to haplotype 1 and haplotype 2 separately, for the two
#   key bins: BO 0-100 kb and BNP 100-200 kb.
# =============================================================================


test_single_haplotype <- function(real_mats, rand_mats,
                                  d_min, d_max,
                                  alternative = "two.sided") {
  real_vals <- extract_center_values(real_mats, d_min, d_max)
  rand_vals <- extract_center_values(rand_mats, d_min, d_max)
  n_real <- length(real_vals); n_rand <- length(rand_vals)
  if (n_real < 3 || n_rand < 3) {
    return(list(n_real = n_real, n_rand = n_rand,
                median_real = NA, median_rand = NA,
                fold_change = NA, wilcoxon_p = NA, cohens_d = NA))
  }
  wt <- wilcox.test(real_vals, rand_vals, alternative = alternative)
  d  <- cohens_d_v3(real_vals, rand_vals)
  med_real <- median(real_vals, na.rm = TRUE)
  med_rand <- median(rand_vals, na.rm = TRUE)
  fc <- if (med_rand > 0) med_real / med_rand else NA
  list(n_real = n_real, n_rand = n_rand,
       median_real = med_real, median_rand = med_rand,
       fold_change = fc, wilcoxon_p = wt$p.value, cohens_d = d)
}


# BO 0-100 kb, each haplotype
bo_h1_key <- test_single_haplotype(mat_real_bo_h1_v3, mat_random_bo_h1_v3,
                                   0, 100000, "two.sided")
bo_h2_key <- test_single_haplotype(mat_real_bo_h2_v3, mat_random_bo_h2_v3,
                                   0, 100000, "two.sided")

# BNP 100-200 kb, each haplotype
bnp_h1_key <- test_single_haplotype(mat_real_bnp_h1_v3, mat_random_bnp_h1_v3,
                                    100000, 200000, "greater")
bnp_h2_key <- test_single_haplotype(mat_real_bnp_h2_v3, mat_random_bnp_h2_v3,
                                    100000, 200000, "greater")

# Summary table
repl_table_v3 <- data.frame(
  Category    = c("BO 0-100 kb", "BO 0-100 kb",
                  "BNP 100-200 kb", "BNP 100-200 kb"),
  Haplotype   = c("Hap1", "Hap2", "Hap1", "Hap2"),
  n_real      = c(bo_h1_key$n_real,  bo_h2_key$n_real,
                  bnp_h1_key$n_real, bnp_h2_key$n_real),
  fold_change = c(bo_h1_key$fold_change,  bo_h2_key$fold_change,
                  bnp_h1_key$fold_change, bnp_h2_key$fold_change),
  Wilcoxon_p  = c(bo_h1_key$wilcoxon_p,  bo_h2_key$wilcoxon_p,
                  bnp_h1_key$wilcoxon_p, bnp_h2_key$wilcoxon_p),
  Cohen_d     = c(bo_h1_key$cohens_d,  bo_h2_key$cohens_d,
                  bnp_h1_key$cohens_d, bnp_h2_key$cohens_d),
  stringsAsFactors = FALSE
)

# =============================================================================
# STEP 4b - SAVE RESULTS AS CSV TABLES
# =============================================================================

write.csv(strat_results_bo_v3,  "APA_BO_by_distance_bin.csv",       row.names = FALSE)
write.csv(strat_results_bnp_v3, "APA_BNP_by_distance_bin.csv",      row.names = FALSE)
write.csv(repl_table_v3,        "APA_replication_by_haplotype.csv", row.names = FALSE)

# =============================================================================
# END OF SCRIPT
# =============================================================================