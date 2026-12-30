# Classification of ectocentromeric sites by CENP-B occupancy

ECSs in RPE-1 (haplotypes 1 and 2) were classified according to the presence
or absence of CENP-B protein at or near the CENP-B box.

## Input data

For each haplotype:

- **ECSs:** CENP-B boxes outside the alpha-satellite HOR arrays (AS_HOR) and
  more than 5 Mb from the centromeric region (chromosome, start, end, strand):
  `ECSs_out_of_AS_HOR_5Mb_RPE1_hap1.bed` and
  `ECSs_out_of_AS_HOR_5Mb_RPE1_hap2.bed`.
- **CENP-B broad peaks:** CENP-B CUT&RUN data in RPE-1 cells (three
  replicates) from Dumont et al., *EMBO J* (2020) 39:e102924,
  https://doi.org/10.15252/embj.2019102924 (GEO: GSE132193).
- **Centromeric intervals:** `AS_HOR-C_NoGap_RPE1_hap1.bed` and
  `AS_HOR-C_NoGap_RPE1_hap2.bed`, extended by 5 Mb (see below).

The six broad peak files (three replicates per haplotype) are:

| Replicate | Haplotype 1 | Haplotype 2 |
|---|---|---|
| 1 | `RPE1_CENPB_hap1_broad_rep1_peaks.broadPeak` | `RPE1_CENPB_hap2_broad_rep1_peaks.broadPeak` |
| 2 | `RPE1_CENPB_hap1_broad_rep2_peaks.broadPeak` | `RPE1_CENPB_hap2_broad_rep2_peaks.broadPeak` |
| 3 | `RPE1_CENPB_hap1_broad_rep3_peaks.broadPeak` | `RPE1_CENPB_hap2_broad_rep3_peaks.broadPeak` |

All files must use the same assembly coordinates and chromosome names.

Haplotype 1 and haplotype 2 of RPE-1 were analyzed separately.

## CENP-B broad peaks

The broad peaks from the analysis of Corda and Giunta, *Science* (2025),
doi:10.1126/science.ads3484, were used to define the site categories. The three
replicate files of each haplotype were merged:

```bash
cat RPE1_CENPB_hap1_broad_rep*_peaks.broadPeak \
  | sort -k1,1 -k2,2n \
  | bedtools merge -i - > RPE1_CENPB_hap1_broad_merged.bed
```

## Classification

Peaks within 5 Mb of the centromeric region were removed, as for the ECSs.
The remaining peaks were compared with the ECSs using bedtools. Input files
must be sorted by chromosome and start position.

File names in the commands are generic placeholders: the same commands were
applied to each corresponding file (for example, each broad peak file of each
haplotype). The AS-HOR coordinates extended by 5 Mb on each side are in
`AS_HOR-C_Gap_RPE1_hap1_±5Mb_merged.bed` and
`AS_HOR-C_Gap_RPE1_hap2_±5Mb_merged.bed`; the commands show haplotype 1.

| Category         | Definition |
|------------------|------------|
| box-protein      | ECS overlapping a CENP-B peak |
| box-near-protein | ECS not overlapping a peak, with the nearest peak within 200 kb |
| box-only         | ECS with no peak overlapping it or within 200 kb |
| protein-only     | CENP-B peak with no underlying ECS |

The three ECS categories are mutually exclusive. A protein-only peak can also
be the neighbouring peak of a box-near-protein ECS.

```bash
# 5 Mb to AS-HOR coordinates
awk 'BEGIN{OFS="\t"} {
    start = ($2 - 5000000 < 0) ? 0 : $2 - 5000000
    end = $3 + 5000000
    print $1, start, end
}' AS_HOR-C_NoGap_RPE1_hap1.bed > AS_HOR-C_Gap_RPE1_hap1_±5Mb_merged.bed

# remove pericentromeric peaks
bedtools intersect -v -a RPE1_CENPB_hap1_broad_merged.bed -b AS_HOR-C_Gap_RPE1_hap1_5Mb_merged.bed > peaks.bed

# box-protein
bedtools intersect -u -a ECSs_out_of_AS_HOR_5Mb_RPE1_hap1.bed -b peaks.bed > box_protein_5Mb_hapX.bed

# box-near-protein and box-only
bedtools intersect -v -a ECSs_out_of_AS_HOR_5Mb_RPE1_hap1.bed -b peaks.bed \
  | bedtools closest -d -t first -a stdin -b peaks.bed > closest.tsv
awk '$NF > 0 && $NF <= 200000' closest.tsv > box_near_protein_5Mb_hapX.bed
awk '$NF < 0 || $NF > 200000' closest.tsv | cut -f1-4 > box_only_5Mb_hapX.bed

# protein-only
bedtools intersect -v -a peaks.bed -b ECSs_out_of_AS_HOR_5Mb_RPE1_hap1.bed > protein_only_5Mb_hapX.bed
```
