# ECS conservation across T2T primate assemblies (chromosome X)

# What this does
Analyzes the presence of the 25 non-centromeric ECSs of CHM13v2.0 on chrX are found in five non-human primate T2T assemblies: chimpanzee, bonobo, gorilla, and Sumatran orangutan.

# Repository structure
1) data - _lifted.bed (Primate genome coordinates lifted over to CHM13) 
2) script - ECS_ChrX_primates.R (ECS frequency analysis on chromosome X)
3) README.md

# Steps
# 1. Chromosome X alignment and coordinate liftover

### General bash commands:

### 1. Extract chrX from each primate assembly
samtools faidx <assembly>.fna
samtools faidx <assembly>.fna <chrX_accession> > <species>_chrX.fa

### 2. Align primate chrX to complete CHM13v2.0
minimap2 -cx asm10 --cs -t <threads> chm13v2.0.fasta <species>_chrX.fa > <species>_chrX_vs_CHM13.paf

### 3. Rename the NCBI accession to chrX in the PAF
sed 's/<chrX_accession>/chrX/g' <species>_chrX_vs_CHM13.paf > <species>_chrX_vs_CHM13_renamed.paf

### 4. Extract the CHM13 ECS on chrX (25)
grep "^chrX" <ECS_CHM13>.bed > ECS_CHM13_chrX.bed

### 5. Liftover (MAPQ >= 30, alignment block >= 10 kb)
paftools.js liftover -q 30 -l 10000 <species>_chrX_vs_CHM13_renamed.paf ECS_CHM13_chrX.bed > ECS_chrX_<species>_lifted.bed

# 2. ECS_ChrX_primates.R
- builds the presence/absence matrix: an ECS is counted as present if it appears in the lifted file of that species;
- computes the number of species that carry each ECS and the % per species;
- produces the summary tables.

# Input files
- Primate assemblies (NCBI, NHGRI T2T) | One FASTA per species |
- `chm13v2.0.fasta` | CHM13v2.0 reference genome |
- BED of the CHM13 ECS | chr, start, end, strand |

# Requirements and usage
`samtools`, `minimap2` (with `paftools.js`), R with `dplyr`, `ggplot2`, `gt`, `gtExtras` and `tidyr`.
