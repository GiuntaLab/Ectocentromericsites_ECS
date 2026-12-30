# =============================================================================
# Proximity to TAD boundaries x 4 functional categories (box-only, box-near-
# protein, box-protein, protein-only) - arm-matched permutation test.
# =============================================================================

library(dplyr)

# Set these paths before running (relative to the working directory)
data_dir <- "path/to"    # site files; results are also saved here
tad_dir  <- "path/to"    # TAD domains, chromosome map, centromeres

# Applied only to random positions: input sites are already filtered (5 Mb).
# The null model must sample from the same regions as the observed sites.
pericentromeric_filter <- 5e6

# =============================================================================
# STEP1 - Build TAD boundaries and chromosome information
# =============================================================================
# TAD domains (Hi-C sequence ID, start, end) are renamed to chromosome names
# with the chromosome map; sequences not in the map are dropped. A boundary is
# the midpoint of the gap between two consecutive domains, and max_pos is the
# last boundary of each chromosome. The centromere file has three columns:
# chromosome name, centromere start, centromere end.

prepare_tad_inputs <- function(hap) {
  domains <- read.table(file.path(tad_dir, sprintf("domains.k=001_hapl%d.bed", hap)),
                        col.names = c("chr_hic", "start", "end"))
  cmap <- read.table(file.path(tad_dir, "chrom_map_substituted.txt"),
                     col.names = c("chr_assembly", "chr_hic"))
  cent <- read.table(file.path(tad_dir, sprintf("Centromere_lenght_RPE1_hap%d.bed", hap)),
                     col.names = c("chr_assembly", "cent_start", "cent_end"))

  domains <- merge(domains, cmap, by = "chr_hic")
  domains <- domains[order(domains$chr_assembly, domains$start), ]

  boundaries <- do.call(rbind, lapply(split(domains, domains$chr_assembly), function(d) {
    n <- nrow(d)
    if (n < 2) return(NULL)
    data.frame(chr_assembly = d$chr_assembly[-n],
               boundary_pos = (d$end[-n] + d$start[-1]) / 2)
  }))
  rownames(boundaries) <- NULL

  chr_info <- aggregate(boundary_pos ~ chr_assembly, data = boundaries, FUN = max)
  names(chr_info)[2] <- "max_pos"
  chr_info <- merge(chr_info, cent, by = "chr_assembly")

  list(boundaries = boundaries, chr_info = chr_info)
}

tad_h1 <- prepare_tad_inputs(1)
tad_h2 <- prepare_tad_inputs(2)
boundaries_h1 <- tad_h1$boundaries
boundaries_h2 <- tad_h2$boundaries
chr_info_h1   <- tad_h1$chr_info
chr_info_h2   <- tad_h2$chr_info

# =============================================================================
# STEP 2 - Functions
# =============================================================================
# Draws one random position for each site, on the same chromosome and arm,
# outside the centromere +/- 5 Mb (p arm sampling starts at 1 Mb).
generate_arm_matched_random <- function(ecs_df, chr_info_df, seed_val = 42) {
  set.seed(seed_val)
  random_positions <- rep(NA_real_, nrow(ecs_df))
  for (i in 1:nrow(ecs_df)) {
    chr <- ecs_df$chr_assembly[i]
    arm <- ecs_df$arm[i]
    if (length(arm) == 0 || is.na(chr) || is.na(arm)) next
    info <- chr_info_df[chr_info_df$chr_assembly == chr, ]
    if (nrow(info) == 0) next
    if (arm == "p") {
      arm_min <- 1e6
      arm_max <- info$cent_start[1] - pericentromeric_filter
    } else if (arm == "q") {
      arm_min <- info$cent_end[1] + pericentromeric_filter
      arm_max <- info$max_pos[1]
    } else next
    if (is.na(arm_min) || is.na(arm_max) || arm_max <= arm_min) next
    random_positions[i] <- sample(arm_min:arm_max, 1)
  }
  random_positions
}

# Adds the distance (bp) from each site to the nearest TAD boundary on the
# same chromosome.
compute_min_distance_to_boundary <- function(ecs_df, boundaries_df) {
  if (nrow(ecs_df) == 0) { ecs_df$dist_to_boundary <- numeric(0); return(ecs_df) }
  ecs_df$dist_to_boundary <- NA_real_
  for (i in 1:nrow(ecs_df)) {
    chr <- ecs_df$chr_assembly[i]
    pos <- ecs_df$start[i]
    chr_boundaries <- boundaries_df$boundary_pos[boundaries_df$chr_assembly == chr]
    if (length(chr_boundaries) > 0) ecs_df$dist_to_boundary[i] <- min(abs(pos - chr_boundaries))
  }
  ecs_df
}

# Repeats the random draw n_perm times and returns the median distance to the
# boundaries of each iteration (null distribution).
run_permutations <- function(ecs_df, boundaries_df, chr_info_df, n_perm = 1000) {
  perm_medians <- numeric(n_perm)
  for (p in 1:n_perm) {
    random_pos <- generate_arm_matched_random(ecs_df, chr_info_df, seed_val = p)
    rand_df <- ecs_df
    rand_df$start <- random_pos
    rand_df <- rand_df[!is.na(rand_df$start), ]
    if (nrow(rand_df) == 0) { perm_medians[p] <- NA } else {
      rand_df <- compute_min_distance_to_boundary(rand_df, boundaries_df)
      perm_medians[p] <- median(rand_df$dist_to_boundary, na.rm = TRUE)
    }
  }
  perm_medians
}

# =============================================================================
# STEP 3 - Load the 4 categories
# =============================================================================
# Each loader returns chromosome, 1-based start, category and haplotype.

# Box-only and box-protein files: chromosome and start in columns 1-2.
load_bed_gr <- function(path, category, hap) {
  dt <- read.table(path, header = FALSE, sep = "\t", stringsAsFactors = FALSE)
  strand_col <- which(sapply(dt, function(col) all(col %in% c("+", "-"))))[1]
  data.frame(chr_assembly = dt[[1]], start = dt[[2]] + 1L, category = category, haplotype = hap)
}

# Protein-only files (3-column BED): chromosome and start in columns 1-2.
load_bed3_gr <- function(path, category, hap) {
  dt <- read.table(path, header = FALSE, sep = "\t", stringsAsFactors = FALSE)
  data.frame(chr_assembly = dt[[1]], start = dt[[2]] + 1L, category = category, haplotype = hap)
}

# Box-near-protein files: chromosome and start are taken from columns 4-5.
load_bnp_gr <- function(path, category, hap) {
  dt <- read.table(path, header = FALSE, sep = "\t", stringsAsFactors = FALSE)
  data.frame(chr_assembly = dt[[4]], start = dt[[5]] + 1L, category = category, haplotype = hap)
}

# Combine the four categories and both haplotypes into a single table.
cat_data <- bind_rows(
  load_bed_gr (file.path(data_dir, "box-only_5Mb_hap1.bed"),                  "box-only",         "Hap1"),
  load_bnp_gr (file.path(data_dir, "box-near-protein_5Mb_200kb_hap1.bed"),    "box-near-protein", "Hap1"),
  load_bed_gr (file.path(data_dir, "box-protein_5Mb_hap1.bed"),               "box-protein",      "Hap1"),
  load_bed3_gr(file.path(data_dir, "protein_only_5Mb_hap1.bed"),              "protein-only",     "Hap1"),
  load_bed_gr (file.path(data_dir, "box-only_5Mb_hap2.bed"),                  "box-only",         "Hap2"),
  load_bnp_gr (file.path(data_dir, "box-near-protein_5Mb_200kb_hap2.bed"),    "box-near-protein", "Hap2"),
  load_bed_gr (file.path(data_dir, "box-protein_5Mb_hap2.bed"),               "box-protein",      "Hap2"),
  load_bed3_gr(file.path(data_dir, "protein_only_5Mb_hap2.bed"),              "protein-only",     "Hap2")
)

# =============================================================================
# STEP 4 - Assign the chromosome arm using chr_info
# =============================================================================                             
# "p" before the centromere start, "q" after the centromere end, NA inside it.
assign_arm <- function(df, chr_info_df) {
  df <- left_join(df, chr_info_df[, c("chr_assembly","cent_start","cent_end")], by = "chr_assembly")
  df$arm <- ifelse(df$start < df$cent_start, "p",
                   ifelse(df$start > df$cent_end, "q", NA_character_))
  df$cent_start <- NULL; df$cent_end <- NULL
  df
}

cat_h1 <- assign_arm(cat_data[cat_data$haplotype == "Hap1", ], chr_info_h1)
cat_h2 <- assign_arm(cat_data[cat_data$haplotype == "Hap2", ], chr_info_h2)

cat("Rows with unassigned arm (expected ~0, given the 5 Mb filter already applied):\n")
cat("Hap1:", sum(is.na(cat_h1$arm)), "| Hap2:", sum(is.na(cat_h2$arm)), "\n")

# =============================================================================
# STEP 5 - Per-category analysis function 
# =============================================================================
# For one category: observed median distance, permutation test and one-sided
# empirical p-value (closer to boundaries than random). Needs at least 5 sites.
analyze_category <- function(ecs_df, cat_val, boundaries_df, chr_info_df, n_perm = 1000) {
  group_ecs <- ecs_df[ecs_df$category == cat_val & !is.na(ecs_df$arm), ]
  n_ecs <- nrow(group_ecs)
  if (n_ecs < 5) {
    cat(sprintf("%-20s n=%d too small for the permutation test, skipped.\n", cat_val, n_ecs))
    return(list(category = cat_val, n = n_ecs, median_obs = NA, perm_medians = NA,
                p_empirical = NA, obs_distances = NA))
  }
  group_ecs <- compute_min_distance_to_boundary(group_ecs, boundaries_df)
  obs_median <- median(group_ecs$dist_to_boundary, na.rm = TRUE)
  cat(sprintf("%-20s n=%-4d observed median = %.1f kb\n", cat_val, n_ecs, obs_median/1000))
  perm_medians <- run_permutations(group_ecs, boundaries_df, chr_info_df, n_perm)
  p_emp <- (sum(perm_medians <= obs_median, na.rm = TRUE) + 1) / (n_perm + 1)
  list(category = cat_val, n = n_ecs, median_obs = obs_median, perm_medians = perm_medians,
       p_empirical = p_emp, obs_distances = group_ecs$dist_to_boundary)
}

# Run the analysis for the four categories in each haplotype.
cats <- c("box-only", "box-near-protein", "box-protein", "protein-only")

cat("\n=== HAP1 ===\n")
res_h1 <- setNames(lapply(cats, function(c) analyze_category(cat_h1, c, boundaries_h1, chr_info_h1)), cats)
cat("\n=== HAP2 ===\n")
res_h2 <- setNames(lapply(cats, function(c) analyze_category(cat_h2, c, boundaries_h2, chr_info_h2)), cats)

# =============================================================================                          
# STEP 6 - Summary table 
# =============================================================================                          
# One row per haplotype and category: n, observed median, median of the random
# medians and empirical p-value.

summary_dt <- do.call(rbind, lapply(c("Hap1","Hap2"), function(h) {
  res <- if (h == "Hap1") res_h1 else res_h2
  do.call(rbind, lapply(cats, function(c) {
    r <- res[[c]]
    data.frame(haplotype = h, category = c, n = r$n,
               median_obs_kb = round(r$median_obs/1000, 1),
               median_null_kb = if (length(r$perm_medians) > 1) round(median(r$perm_medians, na.rm=TRUE)/1000, 1) else NA,
               p_empirical = r$p_empirical)
  }))
}))
cat("\n=== SUMMARY TABLE ===\n")
print(summary_dt)

# ---- Direct comparison box-only vs box-protein (and all pairs, Wilcoxon + BH) ----
# Two-sided Wilcoxon test on the distances for each pair of categories, with
# Benjamini-Hochberg correction within each haplotype.

cat("\n=== Pairwise comparisons between categories (Wilcoxon rank-sum, BH-corrected) ===\n")
pairs <- combn(cats, 2, simplify = FALSE)
pairwise_res <- list()
for (h in c("Hap1","Hap2")) {
  df_h <- if (h=="Hap1") cat_h1 else cat_h2
  bnd  <- if (h=="Hap1") boundaries_h1 else boundaries_h2
  df_h <- compute_min_distance_to_boundary(df_h[!is.na(df_h$arm),], bnd)
  pvals <- sapply(pairs, function(pr) {
    x <- df_h$dist_to_boundary[df_h$category == pr[1]]
    y <- df_h$dist_to_boundary[df_h$category == pr[2]]
    if (length(x) < 3 || length(y) < 3) return(NA)
    wilcox.test(x, y)$p.value
  })
  padj <- p.adjust(pvals, method = "BH")
  res <- data.frame(haplotype = h, comparison = sapply(pairs, paste, collapse=" vs "),
                    p_value = pvals, p_adj_BH = padj)
  pairwise_res[[h]] <- res
  cat(sprintf("--- %s ---\n", h)); print(res)
}
pairwise_dt <- do.call(rbind, pairwise_res)

# =============================================================================  
# STEP 7 - Save results
# =============================================================================  
# Full results (.rds) and the two summary tables (.csv), written to data_dir.

saveRDS(list(res_h1=res_h1, res_h2=res_h2, summary_dt=summary_dt, pairwise_dt=pairwise_dt),
        file.path(data_dir, "TAD_boundary_by_category_results.rds"))
write.csv(summary_dt, file.path(data_dir, "TAD_boundary_by_category_summary.csv"), row.names = FALSE)
write.csv(pairwise_dt, file.path(data_dir, "TAD_boundary_by_category_pairwise.csv"), row.names = FALSE)

cat("\nDone. Saved: TAD_boundary_by_category_results.rds, _summary.csv, _pairwise.csv\n")
