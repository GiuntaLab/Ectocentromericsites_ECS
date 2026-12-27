# =============================================================================
# ECS_T2T_frequencies.R
# =============================================================================

(library(GenomicRanges))

# ---- STEP 0. CONFIGURATION / CONFIGURAZIONE --------------------------------
# EN: Set the input folder, the output folder and the 10 haplotypes. For each
#     haplotype we also record which sex chromosome it carries (X or Y).

BASE_PATH <- "path/to"
OUT_DIR   <- "path/to"

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

AS_HOR_FILE    <- file.path(BASE_PATH, "AS_HOR-C_NoGap_CHM13_merged_v2.bed")
CHM13_ECS_FILE <- file.path(BASE_PATH, "ECSs_out_of_AS_HOR-C_CHM13_1359.bed")

# haplotype -> sex chromosome carried / aplotipo -> cromosoma sessuale presente
haplotypes <- data.frame(
  name = c("HG002_maternal", "HG002_paternal", "YAO_maternal", "YAO_paternal",
           "RPE1_hap1", "RPE1_hap2", "H9_hap1", "H9_hap2",
           "I002_maternal", "I002_paternal"),
  sex_chrom = c("chrX", "chrY", "chrX", "chrY",
                "chrX", "chrX", "chrX", "chrX",
                "chrX", "chrY"),
  stringsAsFactors = FALSE
)
haplotypes$file <- paste0("ECS_", haplotypes$name, "_onCHM13.bed")

# EN: stop early if an input file is missing / IT: ferma subito se manca un file
all_files <- c(AS_HOR_FILE, CHM13_ECS_FILE, file.path(BASE_PATH, haplotypes$file))
missing <- all_files[!file.exists(all_files)]
if (length(missing) > 0) stop("Missing input files / File mancanti:\n  ", paste(missing, collapse = "\n  "))

# ---- STEP 1. AS-HOR ANNOTATION / ANNOTAZIONE AS-HOR -------------------------
# EN: Load the alpha-satellite HOR (AS-HOR) regions of CHM13. ECS falling inside
#     them are not considered (only ECS outside the centromere are analysed).
as_hor <- read.table(AS_HOR_FILE, sep = "\t", header = FALSE, stringsAsFactors = FALSE)
gr_as_hor <- GRanges(seqnames = as_hor$V1,
                     ranges = IRanges(start = as_hor$V2 + 1, end = as_hor$V3))

# ---- STEP 2. CHM13 ECS / ECS DI CHM13 ---------------------------------------
# EN: Load the 1,359 ECS of CHM13: this is the reference set. Every frequency
#     refers to these sites.
ecs_chm13 <- read.table(CHM13_ECS_FILE, sep = "\t", header = FALSE,
                        stringsAsFactors = FALSE,
                        col.names = c("chr", "start", "end", "strand"))
gr_chm13 <- GRanges(seqnames = ecs_chm13$chr,
                    ranges = IRanges(start = ecs_chm13$start + 1, end = ecs_chm13$end),
                    strand = ecs_chm13$strand)
stopifnot(length(gr_chm13) == 1359)

# ---- STEP 3. HAPLOTYPE ECS + AS-HOR FILTER / ECS DEGLI APLOTIPI + FILTRO ----
# EN: For each haplotype, load its ECS (already in CHM13 coordinates) and remove
#     those overlapping AS-HOR. A summary table (printed on screen only) reports the counts. 1-bp
#     intervals are counted as a quality check (possible liftover artefacts).
load_and_filter_AShor <- function(bed_filename, base_path, gr_as_hor) {
  ecs_df <- read.table(file.path(base_path, bed_filename),
                       sep = "\t", header = FALSE, stringsAsFactors = FALSE,
                       col.names = c("chr", "start", "end", "name", "score", "strand"))
  gr_ecs <- GRanges(seqnames = ecs_df$chr,
                    ranges = IRanges(start = ecs_df$start + 1, end = ecs_df$end),
                    strand = ecs_df$strand)

  idx_in_AShor <- unique(queryHits(findOverlaps(gr_ecs, gr_as_hor, ignore.strand = TRUE)))
  keep <- if (length(idx_in_AShor) > 0) -idx_in_AShor else seq_along(gr_ecs)

  list(df_raw = ecs_df, gr_raw = gr_ecs,
       df_filtered = ecs_df[keep, ], gr_filtered = gr_ecs[keep],
       n_total = length(gr_ecs), n_filtered = length(gr_ecs[keep]))
}

results_step1 <- list()
for (i in seq_len(nrow(haplotypes))) {
  nm <- haplotypes$name[i]
  cat("Processing:", nm, "\n")
  results_step1[[nm]] <- load_and_filter_AShor(haplotypes$file[i], BASE_PATH, gr_as_hor)
}

step1_summary <- data.frame(
  haplotype      = haplotypes$name,
  n_lifted       = sapply(results_step1, `[[`, "n_total"),
  n_after_AShor  = sapply(results_step1, `[[`, "n_filtered"),
  n_1bp          = sapply(results_step1, function(x) sum(width(x$gr_filtered) == 1)),
  row.names = NULL
)
step1_summary$n_removed_AShor <- step1_summary$n_lifted - step1_summary$n_after_AShor
print(step1_summary)
# n_1bp: 1-bp intervals (possible nearest-neighbour liftover artefacts); if > 0
# check them, since findOverlaps counts them as "present".

# ---- STEP 4. PRESENCE MATRIX / MATRICE DI PRESENZA --------------------------
# EN: A CHM13 ECS is "present" (1) in a haplotype if it overlaps an ECS of that
#     haplotype (strand ignored), otherwise "absent" (0). chrX is evaluated only
#     in haplotypes with X (7), chrY only in haplotypes with Y (3); elsewhere NA.
n_chm13 <- length(gr_chm13)
chm13_chr <- as.character(seqnames(gr_chm13))
presence_matrix <- matrix(NA_real_, nrow = n_chm13, ncol = nrow(haplotypes),
                          dimnames = list(NULL, haplotypes$name))

for (i in seq_len(nrow(haplotypes))) {
  nm <- haplotypes$name[i]
  gr_query <- results_step1[[nm]]$gr_filtered

  present_idx <- unique(queryHits(findOverlaps(gr_chm13, gr_query, ignore.strand = TRUE)))

  # evaluable: autosomes always; chrX/chrY only if the haplotype carries it
  chrom_ok <- (chm13_chr != "chrX" | haplotypes$sex_chrom[i] == "chrX") &
              (chm13_chr != "chrY" | haplotypes$sex_chrom[i] == "chrY")

  col_values <- rep(NA_real_, n_chm13)
  col_values[chrom_ok] <- 0
  col_values[present_idx] <- 1
  presence_matrix[, nm] <- col_values
}

# ---- STEP 5. FREQUENCIES AND CATEGORIES / FREQUENZE E CATEGORIE -------------
# EN: For each ECS: n_present = haplotypes where it is present, n_evaluable =
#     haplotypes where it can be evaluated, pct_conserved = n_present / n_evaluable
#     x 100. Sanity checks verify n_evaluable (10 autosomes, 7 chrX, 3 chrY).
n_present   <- rowSums(presence_matrix, na.rm = TRUE)
n_evaluable <- rowSums(!is.na(presence_matrix))

freq_df <- data.frame(
  chr   = chm13_chr,
  start = start(gr_chm13),     # 1-based (start BED + 1)
  end   = end(gr_chm13),
  n_present     = n_present,
  n_evaluable   = n_evaluable,
  pct_conserved = round(n_present / n_evaluable * 100, 1)
)

# sanity checks / controlli di coerenza
stopifnot(nrow(freq_df) == 1359,
          all(freq_df$n_evaluable[freq_df$chr == "chrX"] == 7),
          all(freq_df$n_evaluable[freq_df$chr == "chrY"] == 3),
          all(freq_df$n_evaluable[!freq_df$chr %in% c("chrX", "chrY")] == 10))

cat("\nECS per n. di aplotipi in cui sono presenti:\n")
print(table(freq_df$n_present))

# EN: category counts (console summary) / IT: conteggio categorie (riepilogo)
cat_tmp <- ifelse(freq_df$pct_conserved > 75, "High (>75%)",
           ifelse(freq_df$pct_conserved < 1,  "Rare (<1%)", "Polymorphic (1-75%)"))
cat("\nRiepilogo categorie:\n")
print(table(cat_tmp))
print(round(prop.table(table(cat_tmp)) * 100, 1))

# ---- STEP 6. SAVE / SALVATAGGIO ---------------------------------------------
# EN: Write the two output tables to OUT_DIR.
write.csv(freq_df, file.path(OUT_DIR, "ECS_freq_10haplotypes.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")
write.csv(cbind(freq_df[, c("chr", "start", "end")], presence_matrix),
          file.path(OUT_DIR, "ECS_presence_matrix_10haplotypes.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")

cat("\nSaved in / Salvati in:", OUT_DIR, "\n")
