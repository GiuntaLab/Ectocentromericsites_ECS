# =============================================================================
# gtf_features_extraction.R
# Extracts genomic features (exon, transcript, intron, intergenic, TSS,
# promoter) from a GTF file for RPE1v1.1 (hap1 and hap2) and exports them as
# BED files.
# =============================================================================

library(rtracklayer)
library(GenomicRanges)
library(data.table)

# =============================================================================
# Step 1. Paths and parameters 
# =============================================================================
data_dir <- "H:/My Drive/Article_ECSs/Data/Box_Counts/Chromosome lenght"   # chromosome length files (input)
gtf_path <- "E:/5_BackUP_PC_Sapienza/Giunta_Lab_Projects/FASTA/filtered_RPE1v1.1_lifted_genes_hg38.gff.gtf"
out_dir  <- "C:/Users/Pask/Documents"                    # output folder
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

PROMOTER_UPSTREAM   <- 1000L  # bp upstream of the TSS
PROMOTER_DOWNSTREAM <- 100L   # bp downstream of the TSS

# =============================================================================
# Step 2. Function: read chromosome lengths 
# =============================================================================
# Returns a vector of lengths named by chromosome.
load_chrom_lengths_vec <- function(path) {
  dt <- fread(file = path, header = FALSE, sep = "\t", col.names = c("chrom", "length"))
  setNames(dt$length, dt$chrom)
}

# =============================================================================
# Step 3. Function: extract the features from the GTF 
# =============================================================================
extract_gtf_features <- function(gtf_path, chrom_lengths) {

  # 3a. Import the GTF and set the real chromosome lengths (needed by gaps()
  #     and trim()); only chromosomes present in both files are kept.
  gtf <- import(gtf_path, format = "gtf")
  common_chroms <- intersect(seqlevels(gtf), names(chrom_lengths))
  seqlevels(gtf) <- common_chroms
  seqlengths(gtf) <- chrom_lengths[common_chroms]

  # 3b. Transcripts and exons, as annotated in the GTF
  transcripts <- gtf[gtf$type == "transcript"]
  exons       <- gtf[gtf$type == "exon"]

  cat(sprintf("Transcripts: %d | Exons: %d\n", length(transcripts), length(exons)))

  # 3c. Introns: gaps between consecutive exons of the same transcript.
  #     Grouped by chromosome AND transcript_id, because the lifted GTF uses the
  #     same transcript_id on hap1 and hap2.
  exon_dt <- data.table(
    chrom  = as.character(seqnames(exons)),
    start  = start(exons),
    end    = end(exons),
    strand = as.character(strand(exons)),
    tid    = exons$transcript_id
  )
  setorder(exon_dt, chrom, tid, start)
  exon_dt[, prev_end := shift(end, 1), by = .(chrom, tid)]
  introns_dt <- exon_dt[!is.na(prev_end) & start > prev_end + 1L,
                         .(chrom, start = prev_end + 1L, end = start - 1L, strand)]

  introns <- GRanges(
    seqnames = introns_dt$chrom,
    ranges   = IRanges(start = introns_dt$start, end = introns_dt$end),
    strand   = introns_dt$strand
  )
  seqlevels(introns) <- common_chroms
  seqlengths(introns) <- chrom_lengths[common_chroms]
  cat(sprintf("Introns: %d\n", length(introns)))

  # 3d. Intergenic regions: the genome minus the merged transcripts (both strands)
  tx_unstranded <- transcripts
  strand(tx_unstranded) <- "*"
  tx_reduced <- reduce(tx_unstranded)
  intergenic <- gaps(tx_reduced)
  intergenic <- intergenic[strand(intergenic) == "*"]
  cat(sprintf("Intergenic regions: %d\n", length(intergenic)))

  # 3e. TSS: 1 bp, strand-aware (transcript start on "+", end on "-")
  tss <- transcripts
  tss_pos <- ifelse(as.character(strand(transcripts)) == "+",
                     start(transcripts), end(transcripts))
  ranges(tss) <- IRanges(start = tss_pos, width = 1L)
  cat(sprintf("TSS: %d\n", length(tss)))

  # 3f. Promoters: -1000/+100 bp around the TSS, strand-aware, trimmed at
  #     chromosome ends
  promoter <- trim(promoters(transcripts, upstream = PROMOTER_UPSTREAM, downstream = PROMOTER_DOWNSTREAM))
  cat(sprintf("Promoters: %d\n", length(promoter)))

  list(
    exon = exons, transcript = transcripts, intron = introns,
    intergenic = intergenic, tss = tss, promoter = promoter
  )
}

# =============================================================================
# Step 4. Run the extraction
# =============================================================================
RPE1_hap1_chrom_lengths <- load_chrom_lengths_vec(file.path(data_dir, "RPE1_hap1_chromosome_lenght.bed"))
RPE1_hap2_chrom_lengths <- load_chrom_lengths_vec(file.path(data_dir, "RPE1_hap2_chromosome_lenght.bed"))
RPE1_chrom_lengths      <- c(RPE1_hap1_chrom_lengths, RPE1_hap2_chrom_lengths)

RPE1_features <- extract_gtf_features(
  gtf_path      = gtf_path,
  chrom_lengths = RPE1_chrom_lengths
)

# =============================================================================
# Step 5. Export the features as BED files
# =============================================================================
# export.bed() converts the 1-based GRanges into 0-based BED coordinates.
export_features_bed <- function(features, out_dir, prefix) {
  for (nm in names(features)) {
    gr <- features[[nm]]
    # BED needs a numeric score: missing values are set to 0 in the exported
    # file only (the objects in memory are not modified).
    score(gr) <- 0
    export.bed(gr, file.path(out_dir, sprintf("%s_%s.bed", prefix, nm)))
  }
}

export_features_bed(RPE1_features, out_dir, "RPE1")

cat("\nDone. BED files (RPE1_*.bed) saved in:", out_dir, "\n")
