########################################################################
# Heatmap of bacterial and viral abundance in patient samples
#
# Steps:
# 1. Load abundance tables and select samples and taxa.
# 2. Filter bacterial and viral profiles separately for each patient:
#    - Retain sample profiles with >=150 reads across selected taxa.
#    - Retain taxa with >=10 reads across the retained samples.
# 3. Combine abundance tables and transform values using log10(TPM + 1).
# 4. Annotate samples by patient and sample type.
# 5. Generate the heatmap using ComplexHeatmap.
#
# Requirements:
# - R
# - tidyverse
# - ComplexHeatmap
# - circlize
#
# Input files:
# - soldier_class.tsv
# - hip_class.tsv
# Required columns: sample, organism, taxa, raw_count, tpm
#
# Before running:
# - Set data_dir to the directory containing the input files.
# - Verify that sample identifiers match the assigned figure labels.
#
# Output:
# - Heatmap displayed in the active R graphics device.
########################################################################

library(tidyverse)
library(ComplexHeatmap)
library(circlize)

data_dir <- "parent_direcotry/"

# ---- Settings ---------------------------------------------------------------
bacteria_of_interest <- c(
  "Geomonas", "Klebsiella/Raoultella group", "Kosakonia", "Acinetobacter",
  "Bacteroidales", "Bartonella", "Corynebacterium", "Cutibacterium",
  "Edwardsiella", "Eikenella", "Enterobacter", "Erwinia", "Escherichia",
  "Fuscovulum", "Geoalkalibacter", "Moraxella", "Morococcus",
  "Ornithinimicrobium", "Parolsenella", "Pollutimonas", "Pseudomonas",
  "Rhodococcus", "Rhodopseudomonas", "Shigella", "Staphylococcus",
  "Stenotrophomonas", "Streptococcus", "Streptomyces", "Archangiaceae",
  "Arthrobacter", "Lactococcus", "Sinomonas", "Halomonas", "Halorhodospira",
  "Ignavigranum"
)

patient_2_samples <- c(
  "Swab_0_Phage", "Tissue_0_Phage", "Drainage_1_Phage", "Blood_1_Phage",
  "Blood_2_Phage", "Blood_3_Phage", "Drainage_3_Phage", "Blood_4_Phage",
  "Swab_4_Phage", "Tissue_4_Phage"
)

# ---- Helper functions -------------------------------------------------------
# Keep samples with >= 150 total reads, then taxa with >= 10 total reads
filter_by_counts <- function(df, min_sample = 150, min_taxa = 10) {
  df %>%
    group_by(sample) %>% filter(sum(raw_count) >= min_sample) %>%
    group_by(taxa)   %>% filter(sum(raw_count) >= min_taxa) %>%
    ungroup()
}

# Split one patient's table into filtered bacteria and virus tables
prepare_taxa <- function(df, keep_samples = unique(df$sample)) {
  df <- filter(df, sample %in% keep_samples)
  list(
    bac = df %>%
      filter(organism == "Bacteria", taxa %in% bacteria_of_interest) %>%
      filter_by_counts(),
    vir = df %>%
      filter(organism == "Virus", taxa != "Unknown") %>%
      filter_by_counts()
  )
}

# ---- Load and filter --------------------------------------------------------
p1 <- read_tsv(file.path(data_dir, "soldier_class.tsv")) %>% prepare_taxa()
p2 <- read_tsv(file.path(data_dir, "hip_class.tsv")) %>%
  prepare_taxa(keep_samples = patient_2_samples)

# ---- Build heatmap matrix ---------------------------------------------------
tpm_long <- bind_rows(p1$bac, p1$vir, p2$bac, p2$vir) %>%
  group_by(sample, taxa) %>%
  summarise(tpm = sum(tpm), .groups = "drop")

heatmap_matrix <- tpm_long %>%
  pivot_wider(names_from = sample, values_from = tpm, values_fill = 0) %>%
  column_to_rownames("taxa") %>%
  as.matrix()

# Alphabetical column order (the short names below rely on it)
heatmap_matrix <- log10(heatmap_matrix[, sort(colnames(heatmap_matrix))] + 1)

short_names <- c(
  "P1_B_0", "P1_B_1", "P2_B_1", "P1_B_2", "P2_B_2", "P1_B_3", "P2_B_4", "P1_B_pre",
  "P1_D_0", "P1_D_1", "P1_D_2", "P1_D_3", "P2_D_3",
  "P2_S_0", "P2_S_4",
  "P1_T_0", "P2_T_0", "P2_T_4"
)
stopifnot(ncol(heatmap_matrix) == length(short_names))
colnames(heatmap_matrix) <- short_names

# ---- Row and column annotation ---------------------------------------------
virus_taxa <- unique(c(p1$vir$taxa, p2$vir$taxa))
taxa_order <- unique(c(p1$bac$taxa, p1$vir$taxa, p2$bac$taxa, p2$vir$taxa))
row_group  <- ifelse(rownames(heatmap_matrix) %in% virus_taxa, "Virus", "Bacteria")

sample_type <- c(B = "Blood", D = "Drainage", T = "Tissue", S = "Swab")[
  str_extract(short_names, "(?<=_)[BDTS](?=_)")
]
column_group <- factor(
  paste(str_extract(short_names, "^P\\d"), sample_type),
  levels = c("P1 Blood", "P1 Drainage", "P1 Tissue",
             "P2 Blood", "P2 Drainage", "P2 Tissue", "P2 Swab")
)

# ---- Plot -------------------------------------------------------------------
Heatmap(
  heatmap_matrix,
  name = "log10(TPM)",
  col = colorRamp2(range(heatmap_matrix), c("white", "#131842")),
  rect_gp = gpar(col = "white", lwd = 2),
  border = TRUE,
  cluster_rows = FALSE, cluster_columns = FALSE,
  row_order = taxa_order,
  row_split = row_group,   row_gap = unit(2, "mm"),
  column_split = column_group, column_gap = unit(3, "mm")
)
