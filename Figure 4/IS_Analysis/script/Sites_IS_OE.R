# =============================================================================
# Sites_IS_OE.R
# Insulation score (IS-O/E) at ectocentromeric site classes.
# =============================================================================

# =============================================================================
# STEP 0 - USER CONFIGURATION: edit the paths below
# =============================================================================

work_dir       <- "path/to/output_directory"            # outputs and .rds cache

# Haplotype-resolved Hi-C maps (.hic), one per haplotype
hic_hap1       <- "path/to/hapl_1_inter30.hic"
hic_hap2       <- "path/to/hapl_2_inter30.hic"

# Two-column tab-separated file: BED chromosome name <tab> Hi-C chromosome name
chrom_map_path <- "path/to/chrom_map_substituted.txt"

# Directory with the category BED files (see STEP 4 for file names and formats)
cat_dir        <- "path/to/EC_sites_Categories"

# Directory with the scrambled-control BED files RPE1_Hap{1,2}_Sc{1,2,3}_<pattern>.bed
scr_dir        <- "path/to/Box_Simulation/Input"

# =============================================================================
# STEP 1 - Libraries and working directory
# =============================================================================

library(dplyr)
library(strawr)

setwd(work_dir)

# Chromosome name map: BED name -> Hi-C name
chrom_map <- read.table(chrom_map_path, header = FALSE, sep = "\t",
                        col.names = c("bed_name", "hic_name"), stringsAsFactors = FALSE)

# =============================================================================
# STEP 2 - Expected contact profile (for O/E normalization)
#   For each chromosome and haplotype: median contact count at each genomic
#   distance (0-2 Mb, in 25-kb bins). Note: straw returns only non-zero pixels,
#   so the medians are computed over non-zero contacts. Contacts are read from
#   the first 100 Mb of each chromosome.
# =============================================================================

resolution    <- 25000    # 25 kb
max_dist_bp   <- 2e6      # 2 Mb (well above the 250 kb half-window used for IS)
max_dist_bins <- max_dist_bp / resolution   # 80 bins

# Expected profile for one chromosome: vector indexed by distance in bins (0..80)
compute_expected_profile <- function(chr_hic, hic_file,
                                     resolution = 25000,
                                     max_dist_bins = 80) {
  
  tryCatch({
    region <- paste0(chr_hic, ":0:100000000")
    
    mat <- straw("NONE", hic_file, region, region, "BP", resolution)
    
    if (is.null(mat) || nrow(mat) == 0) return(NULL)
    
    # Distance in bins for each contact
    mat$dist_bin <- abs(mat$y - mat$x) / resolution
    
    # Keep distances <= max_dist_bins
    mat <- mat[mat$dist_bin <= max_dist_bins, ]
    
    # Expected = median count at each distance
    expected <- tapply(mat$counts, mat$dist_bin, median)
    
    # Vector expected[0], expected[1], ..., expected[max_dist_bins]
    exp_vec <- rep(NA_real_, max_dist_bins + 1)
    names(exp_vec) <- as.character(0:max_dist_bins)
    exp_vec[names(expected)] <- as.numeric(expected)
    
    exp_vec
  }, error = function(e) NULL)
}

if (file.exists("expected_h1.rds") && file.exists("expected_h2.rds")) {
  expected_h1 <- readRDS("expected_h1.rds")
  expected_h2 <- readRDS("expected_h2.rds")
} else {
  chrs_hic <- chrom_map$hic_name
  expected_h1 <- list()
  for (chr in chrs_hic) {
    cat("  Hap1", chr, "...\n")
    exp <- compute_expected_profile(chr, hic_hap1, resolution, max_dist_bins)
    if (!is.null(exp)) expected_h1[[chr]] <- exp
  }
  expected_h2 <- list()
  for (chr in chrs_hic) {
    cat("  Hap2", chr, "...\n")
    exp <- compute_expected_profile(chr, hic_hap2, resolution, max_dist_bins)
    if (!is.null(exp)) expected_h2[[chr]] <- exp
  }
  saveRDS(expected_h1, "expected_h1.rds")
  saveRDS(expected_h2, "expected_h2.rds")
}
cat("Expected profiles: Hap1", length(expected_h1), "chromosomes | Hap2",
    length(expected_h2), "chromosomes (23 and 23 expected)\n")

# =============================================================================
# STEP 3 - IS-O/E functions
#   Window: 21 x 21 bins (+/-250 kb around the site's 25-kb bin). Each contact
#   is divided by the expected count at the same distance (O/E). Excluding the
#   central bin, O/E values are summed in three regions:
#     left  = upstream square   (10 x 10 bins)
#     right = downstream square (10 x 10 bins)
#     cross = square between the two flanks (upstream x downstream)
#   IS = log2( cross / sqrt(left * right) ). Returns NA if the chromosome has no
#   expected profile, there are no contacts in the window, or left/right is 0.
# =============================================================================

get_insulation_score_OE <- function(chr_hic, pos, hic_file,
                                    expected_profile,
                                    resolution = 25000,
                                    window = 10) {
  # The chromosome must have an expected profile
  if (!chr_hic %in% names(expected_profile)) return(NA)
  
  exp_vec <- expected_profile[[chr_hic]]
  
  bin          <- floor(pos / resolution) * resolution
  region_start <- max(0, bin - window * resolution)
  region_end   <- bin + window * resolution
  
  tryCatch({
    mat <- straw(
      "NONE", hic_file,
      paste0(chr_hic, ":",
             formatC(region_start, format="d"), ":",
             formatC(region_end, format="d")),
      paste0(chr_hic, ":",
             formatC(region_start, format="d"), ":",
             formatC(region_end, format="d")),
      "BP", resolution
    )
    
    if (is.null(mat) || nrow(mat) == 0) return(NA)
    
    n_bins   <- (2 * window) + 1
    mat_OE   <- matrix(0, nrow=n_bins, ncol=n_bins)
    
    # Fill the (symmetric) matrix with O/E values
    for (i in 1:nrow(mat)) {
      row_idx <- (mat$x[i] - region_start) / resolution + 1
      col_idx <- (mat$y[i] - region_start) / resolution + 1
      
      if (row_idx >= 1 & row_idx <= n_bins &
          col_idx >= 1 & col_idx <= n_bins) {
        
        # Distance (in bins) of this contact
        dist_bin <- abs(col_idx - row_idx)
        exp_val <- exp_vec[as.character(dist_bin)]
        
        if (!is.na(exp_val) && exp_val > 0) {
          oe_val <- mat$counts[i] / exp_val
          mat_OE[row_idx, col_idx] <- oe_val
          mat_OE[col_idx, row_idx] <- oe_val
        }
      }
    }
    
    # The three regions
    mid       <- window + 1
    left_sum  <- sum(mat_OE[1:(mid-1), 1:(mid-1)], na.rm=TRUE)
    right_sum <- sum(mat_OE[(mid+1):n_bins, (mid+1):n_bins], na.rm=TRUE)
    cross_sum <- sum(mat_OE[1:(mid-1), (mid+1):n_bins], na.rm=TRUE)
    
    if (left_sum == 0 | right_sum == 0) return(NA)
    return(log2(cross_sum / sqrt(left_sum * right_sum)))
    
  }, error = function(e) NA)
}


# Wrapper: adds an IS_OE column to a data frame of sites (columns hic_name, start)
compute_IS_for_df <- function(df, hic_file, expected_profile,
                              pos_col = "start", label = "") {
  cat("Computing IS for", label, "(n =", nrow(df), ")...\n")
  df$IS_OE <- mapply(
    get_insulation_score_OE,
    chr_hic = df$hic_name,
    pos = df[[pos_col]],
    MoreArgs = list(hic_file = hic_file,
                    expected_profile = expected_profile)
  )
  n_valid <- sum(is.finite(df$IS_OE))
  cat("  Valid:", n_valid, "/", nrow(df), "\n")
  df
}

# =============================================================================
# STEP 3b - Helpers for the scrambled control sites
#   load_scr()      reads a scrambled-control BED file (chr, start, end, strand)
#   subsample_scr() random subsample to n_target sites with a fixed seed
# =============================================================================

load_scr <- function(path) {
  scr <- read.table(path, header = FALSE, sep = "\t",
                    col.names = c("chr_assembly", "start", "end", "strand"),
                    stringsAsFactors = FALSE)
  # Add the Hi-C chromosome name
  scr <- scr %>% left_join(chrom_map, by = c("chr_assembly" = "bed_name"))
  scr
}

subsample_scr <- function(scr, n_target, seed_val = 42) {
  set.seed(seed_val)
  if (nrow(scr) <= n_target) return(scr)
  scr[sample(1:nrow(scr), n_target), ]
}

# =============================================================================
# STEP 4 - Sites per category, read directly from the category BED files
#   File names and columns (hap = 1 or 2):
#     box-only_5Mb_hap{hap}.bed                   chr, start, end, strand
#     box-near-protein_5Mb_200kb_hap{hap}.bed     chr1, start1, end1 (CENP-B peak),
#                                                 chr2, start2, end2 (motif), strand, dist
#     box-protein_5Mb_hap{hap}.bed                chr, start, end, strand
#     protein_only_filtered_5Mb_hap{hap}.bed      chr, start, end
#   For BNP the site position is the motif (chr2/start2), not the CENP-B peak.
# =============================================================================

read4 <- function(f) read.table(f, header = FALSE, sep = "\t",
                                col.names = c("chr_assembly", "start", "end", "strand"),
                                stringsAsFactors = FALSE)
read3 <- function(f) read.table(f, header = FALSE, sep = "\t",
                                col.names = c("chr_assembly", "start", "end"),
                                stringsAsFactors = FALSE)
read8 <- function(f) read.table(f, header = FALSE, sep = "\t",
                                col.names = c("chr1","start1","end1","chr2","start2","end2","strand","dist"),
                                stringsAsFactors = FALSE)

build_sites <- function(hap) {
  bo  <- read4(file.path(cat_dir, paste0("box-only_5Mb_hap", hap, ".bed")))
  bnp <- read8(file.path(cat_dir, paste0("box-near-protein_5Mb_200kb_hap", hap, ".bed")))
  bp  <- read4(file.path(cat_dir, paste0("box-protein_5Mb_hap", hap, ".bed")))
  po  <- read3(file.path(cat_dir, paste0("protein_only_filtered_5Mb_hap", hap, ".bed")))
  sites <- rbind(
    data.frame(category = "BO",  chr_assembly = bo$chr_assembly,  start = bo$start,  stringsAsFactors = FALSE),
    data.frame(category = "BNP", chr_assembly = bnp$chr2,         start = bnp$start2, stringsAsFactors = FALSE),  # motif
    data.frame(category = "BP",  chr_assembly = bp$chr_assembly,  start = bp$start,  stringsAsFactors = FALSE),
    data.frame(category = "PO",  chr_assembly = po$chr_assembly,  start = po$start,  stringsAsFactors = FALSE)
  )
  sites <- sites %>% distinct(category, chr_assembly, start) %>%
    left_join(chrom_map, by = c("chr_assembly" = "bed_name"))
  sites
}

sites_h1 <- build_sites(1)
sites_h2 <- build_sites(2)

cat("Hap1:\n"); print(table(sites_h1$category))
cat("Hap2:\n"); print(table(sites_h2$category))

# Sanity check: the number of sites per category must match the analysis
# reported in the manuscript; otherwise the script stops.
ref_h1 <- c(BO = 802, BNP = 39, BP = 14, PO = 176)
ref_h2 <- c(BO = 780, BNP = 38, BP = 18, PO = 174)
chk <- function(sites, ref, lab) {
  obs <- table(sites$category)[names(ref)]
  if (!all(as.integer(obs) == as.integer(ref)))
    stop("Hap", lab, ": number of sites differs from the reported analysis. Observed: ",
         paste(names(ref), as.integer(obs), collapse = ", "),
         " | expected: ", paste(names(ref), ref, collapse = ", "))
}
chk(sites_h1, ref_h1, 1); chk(sites_h2, ref_h2, 2)
if (any(is.na(sites_h1$hic_name)) || any(is.na(sites_h2$hic_name)))
  warning("Some sites have no Hi-C chromosome name in chrom_map")

# =============================================================================
# STEP 5 - IS-O/E at the sites of each category
# =============================================================================

sites_h1 <- compute_IS_for_df(sites_h1, hic_hap1, expected_h1, "start", "category sites Hap1")
sites_h2 <- compute_IS_for_df(sites_h2, hic_hap2, expected_h2, "start", "category sites Hap2")

# =============================================================================
# STEP 6 - IS-O/E at the scrambled control sites
#   Three scrambled sets (Sc1-Sc3) per haplotype, each randomly subsampled (seeds
#   42, 43, 44) to the number of motif-containing ECS (BO + BNP + BP: 855 in
#   Hap1, 836 in Hap2) so that sample size does not drive the comparison.
# =============================================================================

if (file.exists("scrambled_with_IS.rds")) {
  scr <- readRDS("scrambled_with_IS.rds")
  scr1_h1_sub <- scr$scr1_h1; scr2_h1_sub <- scr$scr2_h1; scr3_h1_sub <- scr$scr3_h1
  scr1_h2_sub <- scr$scr1_h2; scr2_h2_sub <- scr$scr2_h2; scr3_h2_sub <- scr$scr3_h2
} else {
  n_target_h1 <- 855; n_target_h2 <- 836   # = BO + BNP + BP in each haplotype
  scr_files <- c("Sc1_NCAGTNNNNGNNTACAN", "Sc2_NGGGCNNNNANNGTTCN", "Sc3_TNCTNGNNANNCNGGNG")
  get_scr <- function(hap, k, n, seed, hic, expd) {
    f <- file.path(scr_dir, paste0("RPE1_Hap", hap, "_", scr_files[k], ".bed"))
    s <- subsample_scr(load_scr(f), n, seed)
    compute_IS_for_df(s, hic, expd, "start", paste("Scrambled", k, "Hap", hap))
  }
  scr1_h1_sub <- get_scr(1, 1, n_target_h1, 42, hic_hap1, expected_h1)
  scr2_h1_sub <- get_scr(1, 2, n_target_h1, 43, hic_hap1, expected_h1)
  scr3_h1_sub <- get_scr(1, 3, n_target_h1, 44, hic_hap1, expected_h1)
  scr1_h2_sub <- get_scr(2, 1, n_target_h2, 42, hic_hap2, expected_h2)
  scr2_h2_sub <- get_scr(2, 2, n_target_h2, 43, hic_hap2, expected_h2)
  scr3_h2_sub <- get_scr(2, 3, n_target_h2, 44, hic_hap2, expected_h2)
  saveRDS(list(scr1_h1 = scr1_h1_sub, scr2_h1 = scr2_h1_sub, scr3_h1 = scr3_h1_sub,
               scr1_h2 = scr1_h2_sub, scr2_h2 = scr2_h2_sub, scr3_h2 = scr3_h2_sub),
          "scrambled_with_IS.rds")
}

# =============================================================================
# STEP 7 - Statistics
#   (a) each category vs each scrambled set: two-sided Wilcoxon rank-sum test
#   (b) pairwise comparisons between categories: two-sided Wilcoxon rank-sum
#       test, Benjamini-Hochberg adjustment over the 6 pairs within each haplotype
#   Only finite IS values are used (n = number of valid sites).
# =============================================================================

clean <- function(x) x[is.finite(x)]
v <- function(df, cat) clean(df$IS_OE[df$category == cat])

is_bo_h1  <- v(sites_h1, "BO");  is_bnp_h1 <- v(sites_h1, "BNP")
is_bp_h1  <- v(sites_h1, "BP");  is_po_h1  <- v(sites_h1, "PO")
is_bo_h2  <- v(sites_h2, "BO");  is_bnp_h2 <- v(sites_h2, "BNP")
is_bp_h2  <- v(sites_h2, "BP");  is_po_h2  <- v(sites_h2, "PO")

scr1_h1_v <- clean(scr1_h1_sub$IS_OE); scr2_h1_v <- clean(scr2_h1_sub$IS_OE); scr3_h1_v <- clean(scr3_h1_sub$IS_OE)
scr1_h2_v <- clean(scr1_h2_sub$IS_OE); scr2_h2_v <- clean(scr2_h2_sub$IS_OE); scr3_h2_v <- clean(scr3_h2_sub$IS_OE)

# (a) category vs scrambled sets
test_vs_scrambled <- function(x, scr1, scr2, scr3) {
  if (length(x) < 3) return(c(NA, NA, NA))
  c(wilcox.test(x, scr1)$p.value, wilcox.test(x, scr2)$p.value, wilcox.test(x, scr3)$p.value)
}

lst <- list(
  Hap1 = list("box-only" = is_bo_h1, "box-near-protein" = is_bnp_h1, "box-protein" = is_bp_h1, "protein-only" = is_po_h1),
  Hap2 = list("box-only" = is_bo_h2, "box-near-protein" = is_bnp_h2, "box-protein" = is_bp_h2, "protein-only" = is_po_h2))
scr_lst <- list(Hap1 = list(scr1_h1_v, scr2_h1_v, scr3_h1_v), Hap2 = list(scr1_h2_v, scr2_h2_v, scr3_h2_v))

is_summary <- do.call(rbind, lapply(names(lst), function(h) {
  do.call(rbind, lapply(names(lst[[h]]), function(cn) {
    x <- lst[[h]][[cn]]
    p <- test_vs_scrambled(x, scr_lst[[h]][[1]], scr_lst[[h]][[2]], scr_lst[[h]][[3]])
    data.frame(haplotype = h, category = cn, n = length(x), median_IS = median(x),
               p_vs_Scr1 = p[1], p_vs_Scr2 = p[2], p_vs_Scr3 = p[3])
  }))
}))
print(is_summary)

# (b) pairwise comparisons between categories
run_pairwise_is <- function(cats_list, hap_label) {
  combs <- combn(names(cats_list), 2)
  res <- data.frame()
  for (i in 1:ncol(combs)) {
    a <- combs[1, i]; b <- combs[2, i]
    x <- cats_list[[a]]; y <- cats_list[[b]]
    p <- if (length(x) < 3 || length(y) < 3) NA else wilcox.test(x, y)$p.value
    res <- rbind(res, data.frame(haplotype = hap_label, comparison = paste(a, "vs", b), p_value = p))
  }
  res$p_adj_BH <- p.adjust(res$p_value, method = "BH")
  res
}
is_pairwise <- rbind(run_pairwise_is(lst$Hap1, "Hap1"), run_pairwise_is(lst$Hap2, "Hap2"))
print(is_pairwise)

# =============================================================================
# STEP 8 - Save results
# =============================================================================

write.csv(is_summary,  "IS_by_category_summary.csv",  row.names = FALSE)
write.csv(is_pairwise, "IS_by_category_pairwise.csv", row.names = FALSE)
saveRDS(list(is_bo_h1=is_bo_h1, is_bnp_h1=is_bnp_h1, is_bp_h1=is_bp_h1, is_po_h1=is_po_h1,
             is_bo_h2=is_bo_h2, is_bnp_h2=is_bnp_h2, is_bp_h2=is_bp_h2, is_po_h2=is_po_h2),
        "IS_by_category_raw_values.rds")
cat("\n=== DONE ===\n")