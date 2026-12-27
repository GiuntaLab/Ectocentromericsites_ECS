# ==============================================================================
# Conservation of human (CHM13) ECS in primates
# Analysis on chromosome X | 5 primate T2T species
# ==============================================================================

library(dplyr)
library(ggplot2)
library(gt)
library(gtExtras)
library(tidyr)

# Output folder (edit before running)
base_path <- "H:/My Drive/Article_ECSs/Data/Box_T2T/Conservation"

# Folder with the lifted files (output of the bash pipeline)
primate_dir <- "H:/My Drive/Article_ECSs/Data/Box_T2T/Conservation"

# ==============================================================================
# STEP 1 — Load the CHM13 ECS on chrX (25 in total)
# ==============================================================================

ecs_chm13_chrX <- read.table(
  file.path(base_path, "ECS_CHM13_chrX.bed"),
  sep = "\t", header = FALSE, stringsAsFactors = FALSE,
  col.names = c("chr", "start", "end", "strand"))

# Create a unique ID for each ECS: "chrX:start-end"
ecs_chm13_chrX$id <- paste0(ecs_chm13_chrX$chr, ":",
                            ecs_chm13_chrX$start, "-",
                            ecs_chm13_chrX$end)

nrow(ecs_chm13_chrX)   # must be 25

# ==============================================================================
# STEP 2 — Build the presence/absence matrix (25 ECS × 5 species)
# ==============================================================================
# For each species, check which of the 25 CHM13 ECS were successfully
# lifted over to the primate genome.
# NOTE: matching is done on CHM13 coordinates — the ECS name in the lifted file
# contains the original CHM13 coordinates (name field, column 4).

species_list <- list(
  Chimpanzee         = "ECS_chrX_Chimpanzee_lifted.bed",
  Bonobo             = "ECS_chrX_Bonobo_lifted.bed",
  Gorilla            = "ECS_chrX_Gorilla_lifted.bed",
  Sumatran_orangutan = "ECS_chrX_Sumatran_orangutan_lifted.bed"
)

presence_matrix <- data.frame(
  id    = ecs_chm13_chrX$id,
  chr   = ecs_chm13_chrX$chr,
  start = ecs_chm13_chrX$start,
  end   = ecs_chm13_chrX$end
)

for (sp in names(species_list)) {
  filepath <- file.path(base_path, species_list[[sp]])
  
  if (file.exists(filepath) && file.size(filepath) > 0) {
    lifted <- read.table(filepath, sep = "\t", header = FALSE,
                         stringsAsFactors = FALSE)
    # Extract the CHM13 coordinates from the name field (column 4): format "chrX_START_END"
    native_coords <- gsub(".*?(chrX_([0-9]+)_([0-9]+)).*", "chrX:\\2-\\3",
                          lifted[, 4])
    presence_matrix[[sp]] <- as.integer(ecs_chm13_chrX$id %in% native_coords)
  } else {
    presence_matrix[[sp]] <- 0L
  }
}

# Compute the inter-species conservation index (0-5 species)
presence_matrix$n_species_conserved <- rowSums(
  presence_matrix[, names(species_list)])
presence_matrix$pct_species_conserved <- round(
  presence_matrix$n_species_conserved / 5 * 100, 1)

print(presence_matrix)

# ==============================================================================
# STEP 3 — Summary table of conservation per species
# ==============================================================================

conservation_summary <- data.frame(
  Species         = names(species_list),
  Scientific_name = c("Pan troglodytes", "Pan paniscus",
                      "Gorilla gorilla gorilla",
                      "Pongo abelii", "Symphalangus syndactylus"),
  Divergence_Ma   = c(7, 7, 9, 17, 20),
  N_conserved     = sapply(names(species_list),
                           function(sp) sum(presence_matrix[[sp]])),
  N_total         = 25,
  Pct_conserved   = sapply(names(species_list),
                           function(sp) round(sum(presence_matrix[[sp]]) / 25 * 100, 1))
)

print(conservation_summary)

# ==============================================================================
# END OF PIPELINE R
# ==============================================================================