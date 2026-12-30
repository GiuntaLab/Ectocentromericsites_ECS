# Proximity of ECS categories to TAD boundaries

This analysis tests whether four site categories in RPE-1 (box-only,
box-near-protein, box-protein and protein-only) lie closer to TAD boundaries
than expected by chance. Haplotype 1 and haplotype 2 are analyzed separately.

Script: `TAD_boundary_proximity_4_categories.R`

## Requirements

R with the `dplyr` package.

## Input files (one per haplotype, `hapN` = `hap1` or `hap2`)

| File | Content |
|---|---|
| `box-only_5Mb_hapN_new.txt` | box-only sites (chromosome, start in columns 1-2) |
| `box-near-protein_5Mb_200kb_hapN.bed` | box-near-protein pairs (the site used is in columns 4-5) |
| `box-protein_5Mb_hapN.txt` | box-protein sites (columns 1-2) |
| `protein_only_filtered_5Mb_hapN.bed` | protein-only peaks (columns 1-2) |
| `domains.k_001_haplN.bed` | TAD domains (sequence ID, start, end) |
| `chrom_map_substituted.txt` | chromosome name and sequence ID (one file for both haplotypes) |
| `Centromere_lenght_RPE1_hapN.bed` | chromosome name, centromere start, centromere end |

Input files are tab-separated, without header. By default, the site files
are read from `data/EC_sites_categories` and the TAD and centromere files from `data/TAD`;
change `data_dir` and `tad_dir` at the top of the script if needed.

## TAD calling

Topologically associating domains (TADs) were identified from ICE-normalized
contact matrices at 20-kb resolution using HiC-Bench (Lazaris et al., *BMC
Genomics* 2017, 18:22, https://doi.org/10.1186/s12864-016-3387-6).

## TAD boundaries

The script builds the boundaries from the domain coordinates: chromosome names
are assigned with the chromosome map (unlisted sequences, such as unplaced
scaffolds, are excluded), each boundary is the midpoint of the gap between two
consecutive domains, and `max_pos` is the last boundary of each chromosome.

## Method

1. **Site position:** the start coordinate of each site (converted to 1-based).
2. **Chromosome arm:** p if the site lies before the centromere start, q if it
   lies after the centromere end.
3. **Distance:** absolute distance from the site to the nearest TAD boundary on
   the same chromosome. Each category is summarized by its median.
4. **Permutation test (1,000 iterations):** each site is replaced by a random
   position on the same chromosome and arm, excluding 5 Mb on each side of the
   centromere (on the p arm, sampling starts at 1 Mb). The median distance is
   recomputed at each iteration. Seeds 1 to 1,000 make the test reproducible.
5. **Empirical p-value:** (number of random medians <= observed median + 1) /
   1,001. The test is one-sided (closer to boundaries than expected).
   Categories with fewer than 5 sites are not tested.
6. **Pairwise comparisons:** two-sided Wilcoxon rank-sum tests between
   categories, with Benjamini-Hochberg correction across the six comparisons
   within each haplotype.

## Usage

```bash
Rscript TAD_boundary_proximity_4_categories.R
```

## Output (written to `data_dir`)

| File | Content |
|---|---|
| `TAD_boundary_by_category_summary.csv` | n, observed median, random median and empirical p-value |
| `TAD_boundary_by_category_pairwise.csv` | pairwise p-values, raw and adjusted |
| `TAD_boundary_by_category_results.rds` | full results, including random medians and observed distances |
