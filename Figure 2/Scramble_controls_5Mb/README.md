## Scrambled control motifs

Three scrambled 17-mers, each with 8 degenerate positions like the CENP-B
box, were used as controls:

| Control    | Query (5'-3')     |
|------------|-------------------|
| Scramble-1 | TNCTNGNNANNCNGGNG |
| Scramble-2 | NCAGTNNNNGNNTACAN |
| Scramble-3 | NGGGCNNNNANNGTTCN |

Each motif was searched genome-wide with fuzznuc (EMBOSS v6.6.0.0), as
implemented in the GCP pipeline, using the `-seq` option:

    Rscript GCP.R fuzznuc -fa <genome.fasta> -seq <query> -o <output_dir>

The occurrences were then filtered exactly as for the CENP-B box (these
filters are not part of GCP):

1. **Centromeric filter:** occurrences overlapping the centromeric
   alpha-satellite HOR regions (AS_HOR-C_NoGap annotation) were removed.
2. **5 Mb flanking filter:** each centromeric interval was extended by 5 Mb
   on both sides, [start − 5 Mb, end + 5 Mb], and occurrences overlapping
   the extended interval were excluded.