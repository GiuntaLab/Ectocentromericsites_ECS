# CENP-B CUT&RUN broad peaks in RPE-1 cells

MACS3 broad peak files from CUT&RUN experiments targeting **CENP-B**, **H3K4me3** and **rabbit IgG (negative control)** in hTERT RPE-1 cells, in two conditions:

| Condition (file prefix) | Description |
|---|---|
| `siCTR` | cells treated with control siRNA (siCTRL in the paper) |
| `siPool` | cells treated with a pool of siRNAs against CENP-B |

> **Raw data.** Sequencing reads (FASTQ) will be deposited in GEO.
> Normalized signal tracks (bigWig) are not included here because of file size.

## Files

One file per condition and target, named `<condition>_<target>_peaks.broadPeak`
(`CB` = CENP-B, `K4me3` = H3K4me3, `IgG` = IgG control).

| File | Peaks |
|---|---:|
| `siCTR_CB_peaks.broadPeak` | 25,152 |
| `siPool_CB_peaks.broadPeak` | 22,129 |
| `siCTR_K4me3_peaks.broadPeak` | 34,351 |
| `siPool_K4me3_peaks.broadPeak` | 24,421 |
| `siCTR_IgG_peaks.broadPeak` | 42,060 |
| `siPool_IgG_peaks.broadPeak` | 18,624 |

## File format

Tab-separated, no header, standard ENCODE broadPeak format (BED6+3):

| Column | Content |
|---:|---|
| 1 | chromosome (see *Reference genome*) |
| 2 | start, **0-based** |
| 3 | end (exclusive) |
| 4 | peak name, `<condition>_<target>_peak_<n>` |
| 5 | score (MACS3 integer score, `10 * -log10(q-value)`) |
| 6 | strand (`.`) |
| 7 | fold enrichment at peak (signalValue) |
| 8 | `-log10(p-value)` |
| 9 | `-log10(q-value)` |

## Reference genome

Reads were aligned to the **diploid RPE-1v1.1 assembly** (Volpe E, Colantoni A, Corda L, et al. The reference genome of the human diploid cell line RPE-1. *Nat Commun* 2025; 16(1):7751. https://doi.org/10.1038/s41467-025-62428-z). Chromosome names carry the haplotype, e.g. `chr1_hap1` and `chr1_hap2`, so each file contains peaks on both haplotypes (46 sequences).

## Methods summary

- **Cells and experiment:** fresh hTERT RPE-1 cells (0.5 × 10⁶ per reaction), CUT&RUN with the Active Motif kit (Cat. No. 53180) with minor modifications. Antibodies: CENP-B (Abcam, ab25734), H3K4me3 (Active Motif, 39916), rabbit IgG (Active Motif). *Drosophila* nuclei (Active Motif, 53183; 1:100) were added as spike-in. **One biological replicate per condition.**
- **Sequencing:** Novogene NGS DNA Library Prep Set (PT004), Illumina NovaSeq X Plus, 150-bp paired-end. Two lanes per library, treated as technical replicates and merged after alignment.
- **Processing:** FastQC v0.12.1; Trim Galore v0.6.10 / Cutadapt v5 (Phred ≥ 20, minimum length 20 bp); Bowtie2 v2.5.5 (`--end-to-end --sensitive --no-mixed`) against the diploid RPE-1v1.1 assembly; SAMtools v1.25; MultiQC v1.35.
- **Peak calling:** MACS3 v3.0.4 (Zhang et al., 2008) in broad mode, paired-end (`-f BAMPE`), effective genome size 6.0 × 10⁹ bp (diploid), q-value threshold 0.05, using for each condition the IgG library of the same condition as control.
- **Signal tracks (not included here):** scaled to signal per million reads (`--SPMR`); fold-enrichment tracks generated with `macs3 bdgcmp -m FE`, scaling by the size (in millions of fragments) of the smaller of the treatment and control libraries.
- Peaks are provided as called, **without any additional filtering** (no blacklist, no IgG subtraction, no centromere/HOR exclusion).

## Usage

```r
cols <- c("chrom", "start", "end", "name", "score", "strand",
          "signalValue", "pValue", "qValue")
d  <- read.table("siCTR_CB_peaks.broadPeak", sep = "\t", col.names = cols)
gr <- GenomicRanges::GRanges(d$chrom, IRanges::IRanges(d$start + 1, d$end))  # 0-based -> 1-based
```
