## Distances between consecutive ECSs

For each pair of consecutive ECSs on the same chromosome, the distance was
computed as the start of the downstream ECS minus the end of the upstream one.
Pairs spanning the centromere were excluded, so that the centromeric region
and its 5 Mb flanks do not count as an inter-ECS distance.

**Input files** (no header line):

- `ecs_filtered.bed`: ECSs after the centromeric and 5 Mb filters
  (chromosome, start, end, strand)
- `centromeres.bed`: AS_HOR-C_NoGap annotation (chromosome, start, end);
  chromosome names must match those in `ecs_filtered.bed`

**Output** (`ecs_distances.tsv`, tab-separated): chromosome, end of the
upstream ECS, its strand, start of the downstream ECS, its strand, distance
in bp.

```bash
sort -k1,1 -k2,2n ecs_filtered.bed > ecs_sorted.bed

awk 'BEGIN{OFS="\t"}
NR==FNR {n[$1]++; cs[$1,n[$1]]=$2; ce[$1,n[$1]]=$3; next}
{
  if ($1 == prev_chr) {
    cross = 0
    for (i=1; i<=n[$1]; i++)
      if (cs[$1,i] < $2 && ce[$1,i] > prev_end) cross = 1
    if (!cross) print $1, prev_end, prev_strand, $2, $4, $2 - prev_end
  }
  prev_chr=$1; prev_end=$3; prev_strand=$4
}' centromeres.bed ecs_sorted.bed > ecs_distances.tsv
```

The same script was applied to the occurrences of the three scrambled motifs.