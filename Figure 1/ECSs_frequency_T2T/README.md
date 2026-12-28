# ECS conservation across human T2T haplotypes

### What this does
`ECS_T2T_frequencies.R` measures how often each of the 1,359 CHM13 ectocentromeric sequences (ECS) is found in 10 human T2T haplotypes (HG002, YAO, RPE-1, H9, I002).

### Steps
0. **Configuration.** Set the input folder (`BASE_PATH`), the output folder (`OUT_DIR`) and the 10 haplotypes, each with the sex chromosome it carries (X or Y). The script stops if an input file is missing.
1. **AS-HOR annotation.** Load the alpha-satellite HOR regions of CHM13, used to leave out the centromeric core.
2. **CHM13 ECS.** Load the 1,359 CHM13 ECS: the reference set. All frequencies refer to these sites.
3. **Haplotype ECS and filter.** For each haplotype, load its ECS (already in CHM13 coordinates) and remove those overlapping AS-HOR. A summary table printed on screen gives the counts before and after the filter, plus the number of 1-bp intervals as a quality check.
4. **Presence matrix.** A CHM13 ECS is *present* (1) in a haplotype if it overlaps an ECS of that haplotype (strand ignored), otherwise *absent* (0). chrX is evaluated only in the 7 haplotypes with X and chrY only in the 3 with Y; elsewhere the value is `NA`.
5. **Frequencies.** For each ECS: `n_present`, `n_evaluable` (10 for autosomes, 7 for chrX, 3 for chrY) and `pct_conserved = n_present / n_evaluable × 100`.
6. **Save** the two output tables.

### Categories (used in downstream figures and tables)
- **High**: conserved in > 75% of evaluable haplotypes
- **Polymorphic**: 1–75%
- **Rare**: < 1% (with 10 haplotypes: absent from all)

### Preparing the haplotype files (before the R script)
The `ECS_<haplotype>_onCHM13.bed` files are made with minimap2 and `paftools.js` (same commands for all 10 haplotypes; shown here for HG002 maternal).

1. **Find the ECS in the haplotype.** CENP-B boxes (motif `NTTCGNNNNANNCGGGN`, 17 bp) are identified genome-wide in the haplotype assembly with `fuzznuc` (EMBOSS v6.6.0.0), as implemented in the GCP pipeline (Corda and Giunta, 2025; doi:10.1126/science.ads3484). Output: `<assembly>.fasta_NTTCGNNNNANNCGGGN.bed`.
2. **Align the haplotype to CHM13.** The haplotype is the query, CHM13 the reference:
   ```bash
   minimap2 -cx asm5 --cs -t32 chm13v2.0.fasta HG002_maternal.fasta > HG002_maternal_aln.paf 2> HG002_maternal_aln.log
   ```
3. **Lift the ECS over to CHM13.** Only alignments with MAPQ ≥ 30 and blocks ≥ 10 kb are used:
   ```bash
   paftools.js liftover -q 30 -l 10000 HG002_maternal_aln.paf hg002v1.0_maternal.fasta_NTTCGNNNNANNCGGGN.bed > ECS_HG002_maternal_onCHM13.bed
   ```
   For YAO the contig names in the ECS file were first renamed to match the assembly, e.g. `sed -E 's/^chr([0-9XY]+)_pat_yao/chr\1_PATERNAL/' YAO_PAT_.final.name.bed > YAO_PAT_renamed.bed`.

Then run the R script below.

### Input files
| File | Content |
|---|---|
| `AS_HOR-C_NoGap_CHM13_merged_v2.bed` | AS-HOR regions of CHM13 (BED3) |
| `ECSs_out_of_AS_HOR-C_CHM13_1359.bed` | The 1,359 CHM13 ECS: chr, start, end, strand |
| `ECS_<haplotype>_onCHM13.bed` (×10) | ECS of each haplotype lifted over to CHM13: chr, start, end, name, score, strand |

### Output files
| File | Content |
|---|---|
| `ECS_freq_10haplotypes.csv` | One row per CHM13 ECS: `chr`, `start` (1-based), `end`, `n_present`, `n_evaluable`, `pct_conserved` |
| `ECS_presence_matrix_10haplotypes.csv` | 1 / 0 / `NA` for each ECS and haplotype |

### Requirements and usage
R with the Bioconductor package `GenomicRanges`. Edit `BASE_PATH` and `OUT_DIR` at the top of the script, then run it.
