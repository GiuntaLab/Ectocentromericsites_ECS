# ECS conservation across non-human primates (chromosome X)

**English** | [Italiano](README_IT.md)

### What this does
Tests whether the 25 extra-centromeric ECS of CHM13v2.0 on chrX are found in five non-human primate T2T assemblies. The scripts below were run in this order.

### Repository structure
```
.
├── README.md
├── README_IT.md
├── pipeline_bash_ECS_primates.sh   chrX extraction, alignment and liftover (run step by step in a terminal)
└── pipeline_R_ECS_primates.R       presence/absence matrix, tables and figures
```

### Assemblies and chrX accessions
| Species | Assembly (NCBI) | chrX accession | File prefix | minimap2 preset |
|---|---|---|---|---|
| Chimpanzee (*Pan troglodytes*) | GCF_028858775.2 | NC_072421.2 | `PanTro` | asm10 |
| Bonobo (*Pan paniscus*) | GCF_029289425.2 | NC_073272.2 | `PanPan` | asm10 |
| Gorilla (*Gorilla gorilla*) | GCF_029281585.2 | NC_073247.2 | `GorGor` | asm10 |
| Siamang (*Symphalangus syndactylus*) | GCF_028878055.3 | NC_072447.2 | `SymSyn` | asm20 |
| Sumatran orangutan (*Pongo abelii*) | GCF_028885655.2 | NC_072008.2 | `PonAbe` | asm10 |

### Step 1 — `pipeline_bash_ECS_primates.sh`
Run in a terminal, one step at a time. Commands shown for the chimpanzee; the same are repeated for each species with its own files and accession.

**1.1 Extract chrX from the assembly**
```bash
samtools faidx GCF_028858775.2_NHGRI_mPanTro3-v2.0_pri_genomic.fna
samtools faidx GCF_028858775.2_NHGRI_mPanTro3-v2.0_pri_genomic.fna NC_072421.2 > PanTro_chrX.fa
```

**1.2 Align the primate chrX to the complete CHM13v2.0** (`-cx asm20` for the siamang)
```bash
minimap2 -cx asm10 --cs -t16 chm13v2.0.fasta PanTro_chrX.fa > PanTro_chrX_vs_CHM13.paf 2> PanTro_chrX_vs_CHM13.log
```

**1.3 Rename the NCBI accession to `chrX` in the PAF**
```bash
sed 's/NC_072421\.2/chrX/g' PanTro_chrX_vs_CHM13.paf > PanTro_chrX_vs_CHM13_renamed.paf
```

**1.4 Extract the 25 CHM13 ECS on chrX**
```bash
grep "^chrX" ECSs_out_of_AS_HOR-C_CHM13.bed > ECS_CHM13_chrX.bed
```

**1.5 Liftover with paftools** (MAPQ ≥ 30, alignment block ≥ 10 kb)
```bash
paftools.js liftover -q 30 -l 10000 PanTro_chrX_vs_CHM13_renamed.paf ECS_CHM13_chrX.bed > ECS_chrX_Chimpanzee_lifted.bed
```

**1.6 ECS not lifted** (optional check, lists the ECS missing in each species): `comm -23` between the 25 CHM13 ECS and the lifted file of each species.

Output: `ECS_chrX_<species>_lifted.bed`, one per species (ECS found: 23 chimpanzee, 24 bonobo, 18 gorilla, 21 siamang, 21 Sumatran orangutan, out of 25).

### Step 2 — `pipeline_R_ECS_primates.R`
- builds the presence/absence matrix (25 ECS × 5 species): an ECS is counted as present if it appears in the lifted file of that species;
- computes the number of species that carry each ECS (0–5) and the % per species;
- produces the summary tables and the barplot.

### Input files
| File | Content |
|---|---|
| Primate assemblies (NCBI, NHGRI T2T) | One FASTA per species (table above) |
| `chm13v2.0.fasta` | CHM13v2.0 reference genome |
| `ECSs_out_of_AS_HOR-C_CHM13.bed` | The CHM13 ECS outside AS-HOR (chr, start, end, strand) |

### Requirements and usage
`samtools`, `minimap2` (with `paftools.js`), R with `dplyr`, `ggplot2`, `gt`, `gtExtras` and `tidyr`. Edit the paths at the top of both scripts before running.
