# Aggregate Peak Analysis (APA) of Hi-C contacts between ectocentromeric sites (ECS): box-only vs box-near-protein

This repository contains the R script used for the Aggregate Peak Analysis (APA) of Hi-C contacts between pairs of ectocentromeric sites (ECS), stratified by genomic distance, as reported in the manuscript *[title and reference to be completed]*.

## Overview

Aggregate Peak Analysis (APA) of haplotype-resolved Hi-C data of RPE-1 cells (25-kb resolution, raw counts) is applied to pairs of ECS of two categories:

* **box-only (BO) pairs**: consecutive CENP-B box-only sites on the same chromosome (pairs up to 1 Mb apart are analysed).
* **box-near-protein (BNP) pairs**: pre-defined pairs formed by a CENP-B box motif and a nearby CENP-B peak.

For every real pair, 5 random control pairs with the same distance and on the same chromosome are generated. For each pair, an 11 × 11 matrix (25-kb bins, ±125 kb around the two anchors) is extracted, and the contact count in the central pixel is compared between real and control pairs in 100-kb distance bins (Wilcoxon rank-sum test; fold-change = ratio of medians; Cohen's d). BO is tested two-sided; BNP is tested one-sided ("greater", i.e. enrichment).

## What the script does

| Step | Description |
|---|---|
| 0 | Setup, libraries and user configuration (paths, `make_figures` switch). Reads the chromosome name map. |
| 1 | Reads the BO and BNP BED files, adds the Hi-C chromosome names, and builds the BO pairs (each site paired with the next one on the same chromosome; pairs > 1 Mb apart are discarded). |
| 2 | Generates 5 distance-matched random control pairs for each real pair, and extracts the 11 × 11 APA matrix (raw counts, `strawr`) of every real and random pair. |
| 3 | Pools the two haplotypes and, in each 100-kb distance bin (0–1000 kb), compares the central-pixel counts of real vs random pairs: Wilcoxon rank-sum test, fold-change, Cohen's d. |
| 4 | Repeats the test in each haplotype separately for the two key bins (BO 0–100 kb, BNP 100–200 kb). |
| 4b | Saves the results as CSV tables. |
| 5 | Optional (`make_figures <- TRUE`): Figure 5 as three PDFs (APA matrices; fold-change; Cohen's d). |

### Details

* **BO pairs.** Sites are ordered by position on each chromosome; each site is paired with the next one. Distance = difference between the start coordinates.
* **Random control pairs.** For each real pair, 5 pairs are drawn on the same chromosome with the same distance and a random start position (at least 250 kb from the chromosome ends). The random seed is set for each real pair (42 + pair index).
* **APA matrix.** Raw (NONE-normalized) contacts between the 11 bins around anchor 1 and the 11 bins around anchor 2 (25-kb bins, ±125 kb). The central pixel is the contact between the two anchor bins. Pairs for which the matrix cannot be extracted (no contacts or error) are skipped.
* **Statistics per distance bin.** Real and control values of both haplotypes are pooled. Wilcoxon rank-sum test on the central-pixel counts (BO two-sided; BNP one-sided "greater"); fold-change = median(real) / median(random); Cohen's d = difference of means / pooled standard deviation. Bins with fewer than 3 real or control values are reported as NA.
* **Haplotypes separately.** Step 4 applies the same tests to each haplotype for BO 0–100 kb (two-sided) and BNP 100–200 kb (one-sided).

## Requirements

* R *[version to be completed]*
* R packages: `strawr`, `dplyr`, `tibble`, `ggplot2`, `patchwork`, `scales`

## Input files

| File | Format | Notes |
|---|---|---|
| `hapl_1_inter30.hic`, `hapl_2_inter30.hic` | .hic | Hi-C maps of haplotype 1 and 2 *[data availability to be completed]* |
| `chrom_map_substituted.txt` | tab-separated, 2 columns | BED chromosome name (e.g. `chr1_hap1`), Hi-C chromosome name (e.g. `CM116096.1`); no header |
| `box-only_5Mb_hap1.bed.txt`, `box-only_5Mb_hap2.bed.txt` | BED, 4 columns | chr, start, end, strand. 748 sites in haplotype 1 and 725 in haplotype 2 |
| `box-near-protein_5Mb_hap1.bed`, `box-near-protein_5Mb_hap2.bed` | 8 columns | chr1, start1, end1, chr2, start2, end2, strand, distance: the two anchors of each pair (CENP-B box motif and CENP-B peak) and their distance. 93 pairs per haplotype |

The BNP files contain pairs at distances up to about 1 Mb; all pairs are used, and the 100–200 kb bin (key bin) contains only pairs within 200 kb.

## Usage

1. Open `APA_by_ECS_category.R` and edit the paths in **Step 0** (`work_dir`, `bed_dir`, `hic_hap1`, `hic_hap2`, `chrom_map_path`).
2. Set `make_figures` to `TRUE` to also write the PDF figures, or `FALSE` to write only the CSV tables.
3. Run the script in R, line by line or with `source("APA_by_ECS_category.R")`.

## Output files (written to `work_dir`)

| File | Content |
|---|---|
| `APA_BO_by_distance_bin.csv` | BO, one row per 100-kb distance bin: `bin`, `n_real`, `n_rand`, `median_real`, `median_rand`, `fold_change`, `wilcoxon_p`, `cohens_d` |
| `APA_BNP_by_distance_bin.csv` | BNP, same columns |
| `APA_replication_by_haplotype.csv` | BO 0–100 kb and BNP 100–200 kb in each haplotype: `Category`, `Haplotype`, `n_real`, `fold_change`, `Wilcoxon_p`, `Cohen_d` |
| `Figure_5_v3_panel_A_apa.pdf` | mean APA matrices of real and random pairs (only if `make_figures <- TRUE`) |
| `Figure_5_v3_panel_BC_foldchange.pdf` | fold-change by distance bin (only if `make_figures <- TRUE`) |
| `Figure_5_v3_panel_DE_effectsize.pdf` | Cohen's d by distance bin (only if `make_figures <- TRUE`) |

## Expected results

Running the script on the data used in the manuscript gives:

| Bin (haplotypes pooled) | n real pairs | Fold-change | Wilcoxon p | Cohen's d |
|---|---|---|---|---|
| BO 0–100 kb | 209 | 0.040 | 3.14e-27 | −0.81 |
| BNP 100–200 kb | 29 | 1.88 | 1.48e-04 | +0.99 |

| Haplotype | Bin | n real pairs | Fold-change | Wilcoxon p | Cohen's d |
|---|---|---|---|---|---|
| Hap1 | BO 0–100 kb | 103 | 0.040 | 2.16e-14 | −0.81 |
| Hap2 | BO 0–100 kb | 106 | 0.057 | 2.21e-14 | −0.80 |
| Hap1 | BNP 100–200 kb | 15 | 2.05 | 7.70e-03 | +0.87 |
| Hap2 | BNP 100–200 kb | 14 | 1.65 | 4.16e-03 | +1.12 |

## Notes

* Consecutive BO pairs share sites, and each real pair has 5 control pairs, so observations are not fully independent; p-values should be interpreted together with the effect sizes. The BNP key bin is based on a small number of pairs (29 in total, 15 and 14 per haplotype).
* The fold-change is a ratio of medians of low raw counts and can be unstable when the median is close to zero; Cohen's d is reported alongside it.
* Random control pairs are generated with fixed seeds, so results are reproducible with the same input files.

## Citation

*[to be completed]*

## License

*[to be completed]*

## Contact

Giunta Lab *[contact to be completed]*
