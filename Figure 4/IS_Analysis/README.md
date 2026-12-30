# Insulation score (IS-O/E) at ectocentromeric sites.

## What the script does
`Sites_IS_OE.R` analyzes observed-to-expected insulation scores (IS O/E) across the four ectocentromeric site classes in the haplotype-resolved RPE-1 genome.

For every site the script computes an observed/expected insulation score
(IS-O/E) from haplotype-resolved Hi-C (25-kb resolution, raw counts), compares
each category with three sets of scrambled control sites (Wilcoxon rank-sum
test) and compares the categories with each other (Wilcoxon rank-sum test,
Benjamini-Hochberg correction within each haplotype). More negative IS values
indicate stronger insulation.

| Category | Abbreviation | Definition | Site position used |
|---|---|---|---|
| box-only | BO | CENP-B box motif, no CENP-B peak | motif |
| box-near-protein | BNP | motif within 200 kb of a CENP-B peak, without overlap | motif |
| box-protein | BP | motif overlapping a CENP-B peak | motif |
| protein-only | PO | CENP-B peak without motif | peak start |

Sites within 5 Mb of the centromere are excluded (already applied in the input files).

For each site, `Sites_IS_OE.R` computes an IS-O/E from haplotype-resolved Hi-C data, compares each category with scrambled control sites, and compares the categories with each other. More negative values indicate stronger local insulation.

| Step | Description |
|---|---|
| 0 | User configuration: paths to the Hi-C maps, chromosome map and input BED files. |
| 1 | Loads the libraries, sets the working (output) directory and reads the chromosome name map. |
| 2 | Builds, for each chromosome and haplotype, the expected contact profile: median contact count at each distance (0–2 Mb, 25-kb bins). Saved as `expected_h1.rds` / `expected_h2.rds` and reused if present. |
| 3 | Defines the IS-O/E function (see below). |
| 3b | Defines helper functions to read and randomly subsample scrambled control sites. |
| 4 | Reads the sites of each category from the category BED files and checks that the number of sites per category matches the analysis reported in the manuscript (the script stops otherwise). |
| 5 | Computes IS-O/E at every site. |
| 6 | Computes IS-O/E at the scrambled control sites (3 sets per haplotype). Saved as `scrambled_with_IS.rds` and reused if present. |
| 7 | Statistics: each category vs each scrambled set, and pairwise comparisons between categories. |
| 8 | Saves the results. |

### IS-O/E definition

* Hi-C resolution: 25 kb, raw (NONE-normalized) contacts, read with `strawr`.
* Window: 21 × 21 bins (±250 kb around the 25-kb bin containing the site).
* Each contact is divided by the expected count at the same distance (O/E).
* Excluding the central bin, O/E values are summed in three regions: the upstream square (*left*, 10 × 10 bins), the downstream square (*right*, 10 × 10 bins) and the square between the two flanks (*cross*).
* IS = log2( cross / √(left × right) ).
* The score is undefined (NA, site excluded) if the chromosome has no expected profile, there are no contacts in the window, or *left* or *right* equals 0.

### Statistics

* Category vs scrambled control: two-sided Wilcoxon rank-sum test against each of the three scrambled sets (Sc1–Sc3).
* Category vs category: two-sided Wilcoxon rank-sum test; Benjamini–Hochberg adjustment over the 6 pairs within each haplotype.
* Only finite IS values are used; `n` in the output is the number of valid sites.
* The BP category consists of only three independent genomic loci per haplotype (14 and 18 sites); sites within a locus are not independent, so BP results are descriptive.

### Scrambled controls

Three sets of scrambled control sites (Sc1–Sc3) per haplotype, provided as BED files `RPE1_Hap{1,2}_Sc{1,2,3}_<pattern>.bed`. Each set is randomly subsampled (seeds 42, 43, 44, respectively) to the number of motif-containing ECS (BO + BNP + BP): 855 in haplotype 1 and 836 in haplotype 2.

## Requirements

* R
* R packages: `dplyr`, `strawr`

## Input files

| File | Format | Notes |
|---|---|---|
| `hapl_1_inter30.hic`, `hapl_2_inter30.hic` | .hic | Hi-C maps of haplotype 1 and 2 *[data availability to be completed]* |
| `chrom_map_substituted.txt` | tab-separated, 2 columns | BED chromosome name (e.g. `chr10_hap1`), Hi-C chromosome name (e.g. `CM116096.1`) |
| `box-only_5Mb_hap{1,2}.bed` | BED, 4 columns | chr, start, end, strand |
| `box-near-protein_5Mb_200kb_hap{1,2}.bed` | 8 columns | chr1, start1, end1 (CENP-B peak); chr2, start2, end2 (motif); strand; distance. The site position is the motif (chr2/start2) |
| `box-protein_5Mb_hap{1,2}.bed` | BED, 4 columns | chr, start, end, strand |
| `protein_only_filtered_5Mb_hap{1,2}.bed` | BED, 3 columns | chr, start, end |
| `RPE1_Hap{1,2}_Sc{1,2,3}_<pattern>.bed` | BED, 4 columns | scrambled control sites |

## Output files (written to `work_dir`)

| File | Content |
|---|---|
| `IS_by_category_summary.csv` | per haplotype and category: number of valid sites `n`, `median_IS`, and Wilcoxon p-values against Sc1, Sc2, Sc3 |
| `IS_by_category_pairwise.csv` | pairwise comparisons between categories: raw p-value and BH-adjusted p-value |
| `IS_by_category_raw_values.rds` | list with the IS-O/E values of each category and haplotype |
| `expected_h1.rds`, `expected_h2.rds` | expected contact profiles (cache) |
| `scrambled_with_IS.rds` | scrambled control sites with IS-O/E (cache) |