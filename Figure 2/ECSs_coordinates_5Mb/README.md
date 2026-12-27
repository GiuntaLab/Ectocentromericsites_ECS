## Identification of CENP-B boxes outside the centromere

CENP-B boxes (motif `NTTCGNNNNANNCGGGN`) were identified genome-wide with
fuzznuc (EMBOSS v6.6.0.0), as implemented in the GCP pipeline (Corda and
Giunta, 2025; doi:10.1126/science.ads3484).

The GCP output was then filtered in two steps (these filters are not part
of GCP):

1. **Centromeric filter:** boxes overlapping the centromeric alpha-satellite
   HOR regions (AS_HOR-C_NoGap annotation) were removed. The remaining boxes
   are referred to as ectopic CENP-B sites (ECSs).
2. **5 Mb pericentromeric filter:** each centromeric interval was extended by
   5 Mb on both sides, [start − 5 Mb, end + 5 Mb], and ECSs overlapping the
   extended interval were excluded.