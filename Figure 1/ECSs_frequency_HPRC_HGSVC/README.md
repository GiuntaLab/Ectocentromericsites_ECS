# ECS remapping to CHM13

`ECS_remapping_to_CHM13.R` estimates how often each ECS (CHM13 reference
positions: 1,359 ECS) is found in the HPRC and HGSVC assemblies. For every ECS
it checks, in each assembly, whether a CENP-B box with the same orientation is
found at the equivalent position, and reports the percentage of assemblies in
which the ECS is present. The method is described in the header of the script.

An Italian version of the script (`ECS_remapping_to_CHM13_IT.R`) is also
provided. The calculation is identical.

## Requirements

- R
- R package `data.table`
- Optional: R package `R.utils`, needed only to read gzip-compressed input
  files (`.gz`) directly. Otherwise decompress them first.

## Input files

The script needs four input files. Their paths are set in the CONFIGURATION
section at the top of the script (variables `MASHOUT_FILE`, `COV_FILE`,
`CHM13_BOX`, `CEN_FILE`). File names can be anything; only the content and
format matter. The exact format of each file is described in the header of the
script.

The table lists the files used in the paper.

| Variable | File used in the paper | Content | Approx. size |
|---|---|---|---|
| `MASHOUT_FILE` | `HPRC_HGSVC_box_annotation_mash_out_final_karyoname.txt` | CENP-B boxes annotated on the HPRC and HGSVC contigs, with their position on CHM13 | ~1 GB |
| `COV_FILE` | `HPRC_HGSVC_mash_out.txt` | Alignments of the HPRC and HGSVC contigs to CHM13 (which CHM13 regions each assembly covers) | ~44 MB |
| `CHM13_BOX` | `ECSs_out_of_AS_HOR_CHM13.bed` | The 1,359 ECS on CHM13 (outside the alpha-satellite HORs), with strand | small |
| `CEN_FILE` | `AS_HOR-C_NoGap_CHM13_merged_v2.bed` | Alpha-satellite HOR (centromeric) intervals on CHM13, one per chromosome | small |

### Where the input files come from

- **`COV_FILE` and `MASHOUT_FILE`** were generated for the study of Corda and
  Giunta (Science 389(6755), 3 July 2025, doi:10.1126/science.ads3484) and are
  described in its Supplementary Materials (sections S12-S32). They are not
  otherwise publicly available, so they are deposited here. In brief, the
  contigs of 225 haplotypes (95 HPRC and 130 HGSVC) were aligned to CHM13 with
  MashMap (v3.1.3) to assign each contig to a chromosome. Contigs in positive
  orientation, aligned from their first nucleotide to the chromosome and
  spanning at least 1 Mb, were kept. CENP-B boxes were then searched on these
  contigs with `fuzznuc` (EMBOSS v6.6.0.0), and their position, distance and
  orientation were mapped within each contig with the Centeny pipeline.
- **`CHM13_BOX`**: the CENP-B boxes of CHM13 were identified with `fuzznuc`
  (EMBOSS v6.6.0.0), as implemented in the GCP tool. The ECS are the boxes that
  lie outside the alpha-satellite HORs. [TO COMPLETE: link or reference of the
  GCP tool, and the `fuzznuc` motif and number of mismatches, or a pointer to
  the Methods of the article.]
- **`CEN_FILE`**: start and end of each centromere on CHM13, derived from the
  alpha-satellite HOR annotation `AS-HOR-vs-t2t-chm13-v2.0`, which was generated
  with HumAS-HMMER (https://github.com/enigene/HumAS-HMMER). The original
  annotation was modified to give the start and end of each centromere. The
  same file defines the centromeres in the analysis of the T2T haplotypes, so
  that all analyses of the study use identical limits. The results depend on
  these limits (boxes inside the interval are discarded), so use the same file
  if you want to reproduce or compare the numbers.

### Assumptions on the input files

The script does not check the following, so the input files must satisfy them:

- All contigs are in the same orientation as CHM13 (positive), and the coverage
  file contains only the alignments kept after the filtering described above.
  Reverse-oriented contigs or short alignments would give wrong results without
  any error message.
- Assembly names and contig names are spelled identically in `MASHOUT_FILE` and
  `COV_FILE`.
- Box orientation and ECS strand use the same symbols (`+` and `-`).
- An assembly counts as covering an ECS only if the coverage file says so. A box
  found in an assembly is not, by itself, taken as evidence of coverage.
- Chromosomes are named `chr1` ... `chr22`, `chrX`, `chrY`.
- An assembly whose name contains `vrk-ps-sseq` is labelled HGSVC, all the
  others HPRC. This rule is specific to the data used in the paper.

## How to run

1. Open `ECS_remapping_to_CHM13.R`.
2. In the CONFIGURATION section, set the paths of the four input files and the
   output folder (`OUTPUT_DIR`). The distance threshold (5 Mb) can also be
   changed there.
3. Run the script from top to bottom, for example with
   `Rscript ECS_remapping_to_CHM13.R`.

Progress messages and a final summary are printed in the console.

## Output

`<OUTPUT_DIR>/ECS_frequency_table.tsv`: tab-separated, one row per ECS (1,359
rows), with these columns:

| Column | Meaning |
|---|---|
| `ECS_ID`, `chrom`, `mid`, `start`, `end`, `strand`, `chrom_len` | ECS identifier and position on CHM13 (`chrom_len` is the largest ECS end on the chromosome, an approximation of its length) |
| `n_samples` | Assemblies (HPRC + HGSVC) with at least one box on the chromosome, outside the centromere |
| `n_covered_HPRC`, `n_covered_HGSVC` | Assemblies that can be checked at the ECS position (a contig covers it and carries at least one box) |
| `n_present_cov_HPRC`, `n_present_cov_HGSVC` | Among those, assemblies with a box of the same orientation within 5 Mb |
| `pct_covered_HPRC`, `pct_covered_HGSVC` | `n_present_cov / n_covered * 100` |

`NA` means that no assembly covers the position (`n_covered = 0`), so the ECS
cannot be evaluated. This mainly concerns the short arms of the acrocentric
chromosomes and some pericentromeric regions.

The ECS classes used in the study are >75% (high frequency), 1-75%
(polymorphic), <1% (rare) and NA (not covered). The script prints their counts
in the console summary.

Rows are sorted alphabetically by chromosome name (chr1, chr10, chr11, ...),
while `ECS_ID` follows the natural chromosome order. When merging this table
with other files, use `ECS_ID` or `chrom`/`start`/`end`, never the row position.

## Data availability

Input files and the output table are available at: [ZENODO DOI].
MD5 checksums of the deposited files: [TO COMPLETE].

## Citation

[TO COMPLETE: article citation and code DOI]

Input data generated for: Corda L, Giunta S. Chromosome-specific centromeric
patterns define the centeny map of the human genome. Science. 2025;389(6755).
doi:10.1126/science.ads3484

## Software versions

[TO COMPLETE: R version and `data.table` version (output of `sessionInfo()`)]
