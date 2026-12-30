# Overlap of Ectocentromeric sites with alpha-satellite HOR arrays

Percentage of sites of each class (box-only, box-near-protein, box-protein,
protein-only) overlapping the alpha-satellite higher-order repeat (AS-HOR)
arrays, computed separately for RPE-1 hap1 and hap2.

Requirements: bedtools, awk, sort.

The commands are run once per category and haplotype. The example is box-only,
hap1.

## 1. Prepare the sites (BED6, strand in column 6)

box-only and box-protein:

```bash
awk 'BEGIN{FS=OFS="\t"}{sub(/\r$/,""); for(i=4;i<=NF;i++) if($i=="+"||$i=="-"){print $1,$2,$3,".",0,$i; break}}' box-only_5Mb_hap1.bed | LC_ALL=C sort -k1,1 -k2,2n > sites.sorted.bed
```

For the other two categories, replace the `awk` program and the input file:

- box-near-protein (the site is the box, columns 4-7):
  `awk 'BEGIN{FS=OFS="\t"}{sub(/\r$/,""); print $4,$5,$6,".",0,$7}'`
- protein-only (no strand, set to `+`):
  `awk 'BEGIN{FS=OFS="\t"}{sub(/\r$/,""); print $1,$2,$3,".",0,"+"}'`

## 2. Prepare the AS-HOR arrays

Use the file of the same haplotype as the sites.

```bash
tr -d '\r' < AS_HOR_RPE1_hap1.bed | cut -f1-3 | LC_ALL=C sort -k1,1 -k2,2n > ashor.sorted.bed
```

## 3. Percentage of overlapping sites

A site overlapping at least one array by 1 bp or more is counted once.

```bash
total=$(wc -l < sites.sorted.bed)
overlap=$(bedtools intersect -u -a sites.sorted.bed -b ashor.sorted.bed | wc -l)
awk -v o="$overlap" -v t="$total" 'BEGIN{printf "overlap: %d/%d = %.1f%%\n", o, t, 100*o/t}'
```
