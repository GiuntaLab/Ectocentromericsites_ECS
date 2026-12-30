# Genomic feature annotation of CENP-B sites

Each site of the four categories (box-only, box-near-protein, box-protein,
protein-only) in RPE-1 hap1 and hap2 is assigned to one genomic feature, with
the priority TSS > Promoter > Exon > Intron > Intergenic. A site overlapping a
feature by 1 bp or more is assigned to the first matching one; sites matching
none are intergenic.

## Step 1. Extract the genomic regions (R)

`gtf_feature_extraction.R` extracts the regions from the GTF of the genes lifted
onto RPE1v1.1. Set `data_dir`, `gtf_path` and `out_dir` at the top of the script,
then run:

```bash
Rscript gtf_feature_extraction.R
```

Requirements: R packages rtracklayer, GenomicRanges, data.table.

| Input | Content |
|---|---|
| `filtered_RPE1v1.1_lifted_genes_hg38.gff.gtf` | gene annotation (both haplotypes) |
| `RPE1_hapN_chromosome_lenght.bed` | chromosome name, length |

The output is one BED file per region, with both haplotypes:
`RPE1_tss.bed` (1 bp), `RPE1_promoter.bed` (-1000/+100 bp from the TSS),
`RPE1_exon.bed`, `RPE1_intron.bed`, `RPE1_intergenic.bed` and
`RPE1_transcript.bed`.

## Step 2. Classify the sites (bash)

Requirements: bedtools, awk. Use the `RPE1_tss.bed`, `RPE1_promoter.bed`,
`RPE1_exon.bed` and `RPE1_intron.bed` files from step 1.

The commands are run once per category and haplotype. The example is box-only,
hap1.

```bash
awk 'BEGIN{FS=OFS="\t"}{sub(/\r$/,""); print $1,$2,$3}' box-only_5Mb_hap1.bed > remaining.bed
total=$(wc -l < remaining.bed)

for feature in tss promoter exon intron; do
  n=$(bedtools intersect -u -a remaining.bed -b RPE1_${feature}.bed | wc -l)
  bedtools intersect -v -a remaining.bed -b RPE1_${feature}.bed > tmp.bed && mv tmp.bed remaining.bed
  awk -v f="$feature" -v n="$n" -v t="$total" 'BEGIN{printf "%s\t%d\t%.1f%%\n", f, n, 100*n/t}'
done

n=$(wc -l < remaining.bed)
awk -v n="$n" -v t="$total" 'BEGIN{printf "intergenic\t%d\t%.1f%%\n", n, 100*n/t}'
```

The output lists, for each feature, the number and percentage of sites. Sites
assigned at one level are removed before the next one.

For the other categories, change the input file. For box-near-protein the site
is the box (columns 4-6), so also replace `print $1,$2,$3` with
`print $4,$5,$6`.
