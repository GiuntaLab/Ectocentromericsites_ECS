# =============================================================================
# ECS remapping and frequency analysis across HPRC and HGSVC assemblies
# =============================================================================

library(data.table)

# =============================================================================
# CONFIGURATION - 
# =============================================================================
MASHOUT_FILE <- "path/to/HPRC_HGSVC_box_annotation_mash_out.txt"   # input 1
COV_FILE     <- "path/to/HPRC_HGSVC_mash_out.txt"                  # input 2
CHM13_BOX    <- "path/to/ECSs_out_of_AS_HOR_CHM13.bed"             # input 3
CEN_FILE     <- "path/to/AS_HOR_CHM13_merged.bed"                  # input 4
OUTPUT_DIR   <- "output"                                           # created if missing

# Maximum distance (bp) between an ECS and the nearest box of an assembly for
# the ECS to be counted as present in that assembly.
DIST_THRESHOLD_BP <- 2.5  # 2.5 Mb

dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

# =============================================================================
# SECTION 1 - Load the assembly box annotations (input 1)
# =============================================================================
message("[INFO] Loading assembly box file...")
dt_raw <- fread(file = MASHOUT_FILE, header = FALSE, sep = "\t", quote = "")
colnames(dt_raw) <- c("identificator","contig","start_cont","end_cont",
                      "length_motif","orient_cont","motif","dot","individual",
                      "cont_name","query_start_to_ref","query_end_to_ref",
                      "orient_to_ref","chr_assign","ref_start_to_query",
                      "ref_end_to_query","identity","filename","cont_length")
dt_raw[, new_start := ref_start_to_query + (start_cont - 1L)]
dt_raw[, chrom     := paste0("chr", chr_assign)]
dt_raw[, consortium := ifelse(grepl("vrk-ps-sseq", individual), "HGSVC", "HPRC")]

# cont_name is kept so that boxes can be matched to the contig that covers the ECS
dt_asm <- dt_raw[, .(individual, cont_name, chrom, new_start, orient_cont, consortium)]
rm(dt_raw); gc()
message(sprintf("[INFO] Assembly boxes: %s rows | %d individuals",
                format(nrow(dt_asm), big.mark = ","),
                uniqueN(dt_asm$individual)))

# =============================================================================
# SECTION 2 - Load the coverage file (input 2)
# =============================================================================
message("[INFO] Loading coverage file (HPRC_HGSVC_mash_out.txt)...")
dt_cov_raw <- fread(file = COV_FILE, header = FALSE, sep = " ")
# 10 fields: cont_name cont_len query_start query_end orient chrom chrom_len ref_start ref_end pct_id+tab+individual
dt_cov_raw[, c("pct_id", "individual") := tstrsplit(V10, "\t", fixed = TRUE)]
dt_cov_raw[, V10 := NULL]
setnames(dt_cov_raw,
         c("V1","V2","V3","V4","V5","V6","V7","V8","V9"),
         c("cont_name","cont_len","query_start","query_end","orient",
           "chrom","chrom_len","ref_start","ref_end"))
dt_cov_raw[, consortium := ifelse(grepl("vrk-ps-sseq", individual), "HGSVC", "HPRC")]

# cont_name is kept so that coverage can be matched to the contig carrying the boxes
dt_cov_raw <- dt_cov_raw[, .(individual, cont_name, chrom, ref_start, ref_end, consortium)]
message(sprintf("[INFO] Coverage segments: %s | %d individuals | HGSVC: %d | HPRC: %d",
                format(nrow(dt_cov_raw), big.mark = ","),
                uniqueN(dt_cov_raw$individual),
                uniqueN(dt_cov_raw[consortium == "HGSVC", individual]),
                uniqueN(dt_cov_raw[consortium == "HPRC",  individual])))

# =============================================================================
# SECTION 3 - Restrict coverage to annotated assemblies
# =============================================================================
annotated_individuals <- unique(dt_asm$individual)
dt_cov_raw   <- dt_cov_raw[individual %in% annotated_individuals]
message(sprintf("[INFO] Coverage after annotated-assembly filter: %s | HGSVC: %d | HPRC: %d",
                format(nrow(dt_cov_raw), big.mark = ","),
                uniqueN(dt_cov_raw[consortium == "HGSVC", individual]),
                uniqueN(dt_cov_raw[consortium == "HPRC",  individual])))

# ==========================================================================================
# SECTION 4 - Load the CHM13 ECS positions (input 3) and the centromere intervals (input 4)
# ==========================================================================================
message("[INFO] Loading CHM13 boxes...")
chm13_all <- fread(file = CHM13_BOX, header = FALSE, quote = "")
setnames(chm13_all, c("chrom", "start", "end", "strand"))
message(sprintf("[INFO] CHM13 positions: %d", nrow(chm13_all)))

message("[INFO] Loading centromere file...")
cen_dt <- fread(file = CEN_FILE, header = FALSE)
setnames(cen_dt, c("chrom", "cen_start", "cen_end"))

# =============================================================================
# SECTION 5 - Main loop, one chromosome at a time (chr1-chr22, chrX, chrY)
#   Then, for each chromosome:
#     5a  select the ECS positions and the boxes outside the centromere
#     5b  select the coverage segments
#     5c  count the assemblies per consortium
#     5d  compute presence with Function 1 (all assemblies with boxes)
#     5e  compute presence with Function 2 (coverage-aware)
#     5f  merge everything into one table and compute the percentages
#   Notes:
#     - Boxes inside the centromere interval are discarded. A contig whose
#       boxes all fall inside the centromere therefore counts as having no
#       box, and does not enter n_covered.
#     - A chromosome with no ECS position, or with no box outside the
#       centromere, is skipped and its ECS are absent from the output.
# =============================================================================
# ---- FUNCTION 1 - calc_presence(): presence among assemblies that have boxes (used at step 5d)
#   For each ECS and strand, counts the assemblies that have at least one box
#   (same orientation as the ECS) within threshold_bp, using the nearest box on
#   the left and on the right of the ECS position. Used for n_present and the
#   HPRC/HGSVC variants. It does NOT check that a contig physically covers the
#   ECS position.
#   Returns a table (pos_chm13, strand, n_present), or NULL if nothing matches.
calc_presence <- function(chm13_ok, asm_group, threshold_bp) {
  presence_cr <- list()
  for (st in c("+", "-")) {
    chm13_s <- chm13_ok[strand == st, .(pos_chm13 = start)]
    asm_s   <- asm_group[orient_cont == st, .(individual, new_start)]
    if (nrow(chm13_s) == 0 || nrow(asm_s) == 0) next
    chm13_pos <- chm13_s$pos_chm13
    asm_ids   <- unique(asm_s$individual)
    matched_list <- lapply(asm_ids, function(ind) {
      boxes <- sort(asm_s[individual == ind, new_start])
      if (length(boxes) == 0) return(NULL)
      idx    <- findInterval(chm13_pos, boxes)
      pos_sx <- ifelse(idx >= 1,            boxes[idx],     NA_real_)
      pos_dx <- ifelse(idx < length(boxes), boxes[idx + 1], NA_real_)
      dist_min <- pmin(abs(chm13_pos - pos_sx), abs(chm13_pos - pos_dx), na.rm = TRUE)
      data.table(pos_chm13 = chm13_pos, individual = ind, dist_min = dist_min)
    })
    matched <- rbindlist(matched_list)
    matched <- matched[dist_min <= threshold_bp]
    if (nrow(matched) == 0) next
    pres_s <- matched[, .(n_present = uniqueN(individual)), by = .(pos_chm13)]
    pres_s[, strand := st]
    presence_cr[[st]] <- pres_s
  }
  if (length(presence_cr) == 0) return(NULL)
  rbindlist(presence_cr)
}

# ---- FUNCTION 2 - calc_covered_presence(): coverage-aware presence, main metric (used at step 5e)
#   For each ECS at position `pos` (CHM13 coordinate) with strand `st`:
#
#   DENOMINATOR (n_covered): assemblies with at least one contig such that
#     ref_start <= pos <= ref_end (the contig physically covers the position)
#     AND the contig carries at least one annotated box (any strand).
#     Assemblies whose covering contigs have no box are excluded.
#
#   NUMERATOR (n_present_cov): among those assemblies, count the ones with a
#     box within threshold_bp of `pos`, looking ONLY at the contigs that cover
#     `pos` and only at boxes with orient_cont == st. Boxes on other contigs
#     are ignored.
#
#   Arguments
#     chm13_ok  ECS positions of one chromosome (columns start, strand)
#     asm_group boxes: individual, cont_name, new_start, orient_cont, consortium
#     cov_group coverage segments: individual, cont_name, ref_start, ref_end,
#               consortium
#   Returns a table (pos_chm13, strand, n_covered, n_present_cov), or NULL.
calc_covered_presence <- function(chm13_ok, asm_group, cov_group, threshold_bp) {
  chm13_pos    <- chm13_ok$start
  chm13_strand <- chm13_ok$strand
  if (length(chm13_pos) == 0) return(NULL)
  if (nrow(cov_group) == 0)   return(NULL)
  
  # Contigs ("individual" + "cont_name") that carry at least one annotated box,
  # on any strand. Only these contigs are allowed to enter the denominator.
  contig_con_box <- unique(asm_group[, .(individual, cont_name)])
  setkey(contig_con_box, individual, cont_name)
  
  setkey(cov_group, individual, cont_name, ref_start, ref_end)
  
  result_list <- lapply(seq_along(chm13_pos), function(i) {
    pos <- chm13_pos[i]
    st  <- chm13_strand[i]
    
    # Step 1: contigs that physically cover the ECS position
    covering <- cov_group[ref_start <= pos & ref_end >= pos,
                          .(individual, cont_name)]
    if (nrow(covering) == 0)
      return(data.table(pos_chm13 = pos, strand = st,
                        n_covered = 0L, n_present_cov = 0L))
    
    # Step 2: keep only covering contigs that carry at least one box
    covering <- covering[contig_con_box, on = .(individual, cont_name), nomatch = 0L]
    if (nrow(covering) == 0)
      return(data.table(pos_chm13 = pos, strand = st,
                        n_covered = 0L, n_present_cov = 0L))
    
    # Denominator: number of distinct assemblies left
    covered_ind <- unique(covering$individual)
    nc <- length(covered_ind)
    
    # Step 3: for each assembly, look for a box within threshold_bp on its
    # covering contigs only, with the same orientation as the ECS
    np <- 0L
    for (ind in covered_ind) {
      ctgs_covering <- covering[individual == ind, cont_name]
      
      asm_sub <- asm_group[individual == ind &
                             cont_name  %in% ctgs_covering &
                             orient_cont == st]
      if (nrow(asm_sub) == 0) next
      
      boxes    <- sort(asm_sub$new_start)
      idx      <- findInterval(pos, boxes)
      pos_sx   <- if (idx >= 1)            boxes[idx]     else NA_real_
      pos_dx   <- if (idx < length(boxes)) boxes[idx + 1] else NA_real_
      dist_min <- min(abs(pos - pos_sx), abs(pos - pos_dx), na.rm = TRUE)
      if (!is.infinite(dist_min) && dist_min <= threshold_bp) np <- np + 1L
    }
    
    data.table(pos_chm13 = pos, strand = st, n_covered = nc, n_present_cov = np)
  })
  rbindlist(result_list)
}


chr_order   <- c(paste0("chr", 1:22), "chrX", "chrY")
results_all <- vector("list", length(chr_order))

for (ci in seq_along(chr_order)) {
  cr <- chr_order[ci]
  
  # ---- 5a. ECS positions and boxes of this chromosome ------------------------
  chm13_cr <- chm13_all[chrom == cr]
  if (nrow(chm13_cr) == 0) {
    message(sprintf("  [SKIP] %s - no CHM13 positions", cr)); next
  }
  
  asm_cr  <- dt_asm[chrom == cr]
  cen_row <- cen_dt[chrom == cr]
  if (nrow(cen_row) > 0) {
    cen_s  <- cen_row$cen_start[1]
    cen_e  <- cen_row$cen_end[1]
    asm_cr <- asm_cr[new_start < cen_s | new_start > cen_e]
  }
  
  if (nrow(asm_cr) == 0) {
    message(sprintf("  [SKIP] %s - no assembly boxes outside the centromere", cr)); next
  }
  
  # ---- 5b. Coverage segments of this chromosome ------------------------------
  # All annotated assemblies are kept here, including those with no box; the
  # "carries a box" condition is applied later, inside Function 2.
  cov_cr_all <- dt_cov_raw[chrom == cr]
  # Segments lying entirely inside the centromere are removed
  if (nrow(cen_row) > 0) {
    cov_cr_all <- cov_cr_all[!(ref_start >= cen_s & ref_end <= cen_e)]
  }
  
  # Split by consortium; the combined set is HPRC + HGSVC
  cov_hprc  <- cov_cr_all[consortium == "HPRC"]
  cov_hgsvc <- cov_cr_all[consortium == "HGSVC"]
  cov_tot   <- cov_cr_all
  
  asm_hprc  <- asm_cr[consortium == "HPRC"]
  asm_hgsvc <- asm_cr[consortium == "HGSVC"]
  
  # ---- 5c. n_samples: assemblies with at least one box on the chromosome -----
  n_tot   <- uniqueN(asm_cr$individual)
  n_hprc  <- uniqueN(asm_hprc$individual)
  n_hgsvc <- uniqueN(asm_hgsvc$individual)
  
  # ---- 5d. Presence among assemblies with boxes (Function 1) -----------------
  pres_tot   <- calc_presence(chm13_cr, asm_cr,    DIST_THRESHOLD_BP)
  pres_hprc  <- calc_presence(chm13_cr, asm_hprc,  DIST_THRESHOLD_BP)
  pres_hgsvc <- calc_presence(chm13_cr, asm_hgsvc, DIST_THRESHOLD_BP)
  
  # ---- 5e. Coverage-aware presence (Function 2) ------------------------------
  message(sprintf("  [COV] %s ...", cr))
  cov_pres_tot   <- calc_covered_presence(chm13_cr, asm_cr,    cov_tot,   DIST_THRESHOLD_BP)
  cov_pres_hprc  <- calc_covered_presence(chm13_cr, asm_hprc,  cov_hprc,  DIST_THRESHOLD_BP)
  cov_pres_hgsvc <- calc_covered_presence(chm13_cr, asm_hgsvc, cov_hgsvc, DIST_THRESHOLD_BP)
  
  # ---- 5f. Merge the results onto the ECS table ------------------------------
  # Missing counts become 0; pct = n_present / n_samples * 100
  result_cr <- copy(chm13_cr)
  
  if (!is.null(pres_tot)) {
    result_cr <- merge(result_cr, pres_tot,
                       by.x = c("start","strand"), by.y = c("pos_chm13","strand"), all.x = TRUE)
  } else { result_cr[, n_present := NA_integer_] }
  result_cr[is.na(n_present), n_present := 0L]
  result_cr[, n_samples := n_tot]
  result_cr[, pct := round(n_present / n_samples * 100, 2)]
  
  if (!is.null(pres_hprc)) {
    result_cr <- merge(result_cr, pres_hprc,
                       by.x = c("start","strand"), by.y = c("pos_chm13","strand"),
                       all.x = TRUE, suffixes = c("","_HPRC_tmp"))
    if ("n_present_HPRC_tmp" %in% names(result_cr))
      setnames(result_cr, "n_present_HPRC_tmp", "n_present_HPRC")
    else if (!"n_present_HPRC" %in% names(result_cr))
      result_cr[, n_present_HPRC := 0L]
  } else { result_cr[, n_present_HPRC := 0L] }
  result_cr[is.na(n_present_HPRC), n_present_HPRC := 0L]
  result_cr[, n_samples_HPRC := n_hprc]
  result_cr[, pct_HPRC := round(n_present_HPRC / max(n_hprc,1) * 100, 2)]
  
  if (!is.null(pres_hgsvc)) {
    result_cr <- merge(result_cr, pres_hgsvc,
                       by.x = c("start","strand"), by.y = c("pos_chm13","strand"),
                       all.x = TRUE, suffixes = c("","_HGSVC_tmp"))
    if ("n_present_HGSVC_tmp" %in% names(result_cr))
      setnames(result_cr, "n_present_HGSVC_tmp", "n_present_HGSVC")
    else if (!"n_present_HGSVC" %in% names(result_cr))
      result_cr[, n_present_HGSVC := 0L]
  } else { result_cr[, n_present_HGSVC := 0L] }
  result_cr[is.na(n_present_HGSVC), n_present_HGSVC := 0L]
  result_cr[, n_samples_HGSVC := n_hgsvc]
  result_cr[, pct_HGSVC := round(n_present_HGSVC / max(n_hgsvc,1) * 100, 2)]
  
  # Coverage-aware counts (n_covered, n_present_cov): same merge, three times
  # (combined, HPRC, HGSVC). If no coverage exists the counts are set to 0.
  merge_cov <- function(res, cov_dt, suffix) {
    nc_col <- paste0("n_covered",     suffix)
    np_col <- paste0("n_present_cov", suffix)
    if (is.null(cov_dt) || nrow(cov_dt) == 0) {
      res[, (nc_col) := 0L]
      res[, (np_col) := 0L]
      return(res)
    }
    tmp <- cov_dt[, .(pos_chm13, strand,
                      nc = n_covered,
                      np = n_present_cov)]
    setnames(tmp, c("nc","np"), c(nc_col, np_col))
    res <- merge(res, tmp,
                 by.x = c("start","strand"), by.y = c("pos_chm13","strand"),
                 all.x = TRUE)
    res[is.na(get(nc_col)), (nc_col) := 0L]
    res[is.na(get(np_col)), (np_col) := 0L]
    res
  }
  
  result_cr <- merge_cov(result_cr, cov_pres_tot,   "")
  result_cr <- merge_cov(result_cr, cov_pres_hprc,  "_HPRC")
  result_cr <- merge_cov(result_cr, cov_pres_hgsvc, "_HGSVC")
  
  # pct_covered = n_present_cov / n_covered * 100; NA when n_covered = 0
  result_cr[, pct_covered       := ifelse(n_covered       > 0,
                                          round(n_present_cov       / n_covered       * 100, 2), NA_real_)]
  result_cr[, pct_covered_HPRC  := ifelse(n_covered_HPRC  > 0,
                                          round(n_present_cov_HPRC  / n_covered_HPRC  * 100, 2), NA_real_)]
  result_cr[, pct_covered_HGSVC := ifelse(n_covered_HGSVC > 0,
                                          round(n_present_cov_HGSVC / n_covered_HGSVC * 100, 2), NA_real_)]
  
  results_all[[ci]] <- result_cr[order(start),
                                 .(chrom, start, end, strand,
                                   n_samples,       n_present,           pct,
                                   n_samples_HPRC,  n_present_HPRC,      pct_HPRC,
                                   n_samples_HGSVC, n_present_HGSVC,     pct_HGSVC,
                                   n_covered,       n_present_cov,       pct_covered,
                                   n_covered_HPRC,  n_present_cov_HPRC,  pct_covered_HPRC,
                                   n_covered_HGSVC, n_present_cov_HGSVC, pct_covered_HGSVC)]
  
  message(sprintf("  [OK] %-6s | CHM13: %d | asm: %d (HPRC:%d HGSVC:%d) | cov_segments_total: %d (HPRC:%d HGSVC:%d)",
                  cr, nrow(chm13_cr), n_tot, n_hprc, n_hgsvc,
                  nrow(cov_tot), nrow(cov_hprc), nrow(cov_hgsvc)))
}

# =============================================================================
# SECTION 6 - Assemble and write the output table
# =============================================================================
ecs_out <- rbindlist(results_all)
ecs_out[, mid    := as.integer(round((start + end) / 2))]
ecs_out[, ECS_ID := paste0("ECS_", seq_len(.N))]

chrom_len_map <- chm13_all[, .(chrom_len = max(end)), by = chrom]
ecs_out <- merge(ecs_out, chrom_len_map, by = "chrom", all.x = TRUE)

out_main <- file.path(OUTPUT_DIR, "ECS_frequency_table.tsv")
fwrite(ecs_out[order(chrom, start),
               .(ECS_ID, chrom, mid, start, end, strand, chrom_len, n_samples,
                 n_covered_HPRC,  n_present_cov_HPRC,  pct_covered_HPRC,
                 n_covered_HGSVC, n_present_cov_HGSVC, pct_covered_HGSVC)],
       out_main, sep = "\t", quote = FALSE, na = "NA")
message(sprintf("\n[OK] Saved: %s (%d ECS)", out_main, nrow(ecs_out)))

# =============================================================================
# SECTION 7 - Summary printed to the console
#   For the combined set and for each consortium, reports how many ECS have
#   coverage (n_covered > 0 / = 0) and how the ECS fall into the frequency
#   classes, based on pct_covered:
#       >75%   high frequency
#       1-75%  polymorphic
#       <1%    rare
#       NA     not covered by any assembly (n_covered = 0)
# =============================================================================
classify <- function(pct) {
  ifelse(is.na(pct), "NA",
         ifelse(pct > 75,  ">75%",
                ifelse(pct >= 1,  "1-75%", "<1%")))
}

cat(sprintf("\n%s\n  SUMMARY\n%s\n", strrep("=",60), strrep("=",60)))
cat(sprintf("  Total ECS                         : %d\n", nrow(ecs_out)))

for (col_pct in c("pct_covered", "pct_covered_HPRC", "pct_covered_HGSVC")) {
  col_nc <- sub("pct_covered", "n_covered", col_pct)
  col_nc <- ifelse(col_nc == "n_covered", "n_covered", col_nc)
  cat(sprintf("\n  --- %s ---\n", col_pct))
  cat(sprintf("    n_covered > 0  : %d\n", sum(ecs_out[[col_nc]] > 0, na.rm=TRUE)))
  cat(sprintf("    n_covered = 0  : %d\n", sum(ecs_out[[col_nc]] == 0, na.rm=TRUE)))
  cats <- classify(ecs_out[[col_pct]])
  cat(sprintf("    >75%%           : %d\n", sum(cats == ">75%")))
  cat(sprintf("    1-75%%          : %d\n", sum(cats == "1-75%")))
  cat(sprintf("    <1%%            : %d\n", sum(cats == "<1%")))
  cat(sprintf("    NA             : %d\n", sum(cats == "NA")))
}
cat(sprintf("%s\n", strrep("=",60)))