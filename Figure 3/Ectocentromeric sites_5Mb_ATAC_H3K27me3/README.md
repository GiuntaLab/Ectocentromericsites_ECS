# Overlap and distance of CENP-B sites to ATAC-seq and H3K27me3 peaks

For each site category, haplotype and mark, we computed the percentage of sites
overlapping a peak and, for the non-overlapping sites, the median distance to
the closest peak upstream and downstream of the site strand.

Requirements: bedtools, awk, sort.

The commands below are run once per combination. The example is box-only, hap1,
ATAC-seq; change the two input file names for the other combinations.

## Data sources

| Dataset | GEO accession |
|---|---|
| ATAC-seq | GSE209659 |
| H3K27me3 ChIP-seq | GSE184030 |

## 1. Prepare the sites (BED6, strand in column 6)

box-only and box-protein (the strand column is detected automatically):

```bash
awk 'BEGIN{FS=OFS="\t"}{sub(/\r$/,""); for(i=4;i<=NF;i++) if($i=="+"||$i=="-"){print $1,$2,$3,".",0,$i; break}}' box-only_5Mb_hap1.bed | LC_ALL=C sort -k1,1 -k2,2n > sites.sorted.bed
```

For the other two categories, replace the command above with:

- box-near-protein (the site is the box, columns 4-7):
  `awk 'BEGIN{FS=OFS="\t"}{sub(/\r$/,""); print $4,$5,$6,".",0,$7}'`
- protein-only (no strand, set to `+`):
  `awk 'BEGIN{FS=OFS="\t"}{sub(/\r$/,""); print $1,$2,$3,".",0,"+"}'`

followed by the input file and the same `sort` command.

## 2. Prepare the peaks

```bash
tr -d '\r' < RPE1_hap1_siCtrl_ATACseq_peaks.narrowPeak | cut -f1-3 | LC_ALL=C sort -k1,1 -k2,2n > peaks.sorted.bed
```

## 3. Percentage of overlapping sites

```bash
total=$(wc -l < sites.sorted.bed)
overlap=$(bedtools intersect -u -a sites.sorted.bed -b peaks.sorted.bed | wc -l)
awk -v o="$overlap" -v t="$total" 'BEGIN{printf "overlap: %d/%d = %.1f%%\n", o, t, 100*o/t}'
```

## 4. Closest peak upstream and downstream

```bash
bedtools intersect -v -a sites.sorted.bed -b peaks.sorted.bed > non_overlapping.bed

# -D a: orientation by site strand; -id keeps upstream peaks, -iu downstream peaks
bedtools closest -a non_overlapping.bed -b peaks.sorted.bed -D a -id -t first > upstream.tsv
bedtools closest -a non_overlapping.bed -b peaks.sorted.bed -D a -iu -t first > downstream.tsv
```

## 5. Median distance (kb)

```bash
for f in upstream.tsv downstream.tsv; do
  awk '$7!="."{d=$NF<0?-$NF:$NF; print d-1}' "$f" | sort -n |
    awk -v f="$f" '{a[NR]=$1} END{m=(NR%2)?a[(NR+1)/2]:(a[NR/2]+a[NR/2+1])/2; printf "%s\tn=%d\t%.2f kb\n", f, NR, m/1000}'
done
```

`n` is the number of non-overlapping sites with a peak on that side. Sites
without a peak (`.` in column 7) are excluded. bedtools counts adjacent
intervals as 1 bp apart, so 1 bp is subtracted.
