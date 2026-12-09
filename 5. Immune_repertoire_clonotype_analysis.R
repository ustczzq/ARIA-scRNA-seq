###Immune_repertoire_clonotype_analysis
library(dplyr)
library(DescTools)
library(ggplot2)
library(Seurat)
library(SCP)
library(ggalluvial)
library(tidyverse)

#CD8_TCR_expansion_group_definition

sce_CD8 <- readRDS("sce_CD8.rds")
tcr_data <- read.csv("adata_tcr_annotated.csv")
CD8_barcodes <- rownames(sce_CD8@meta.data)
CD8_TCR <- tcr_data %>% filter(cell_id %in% CD8_barcodes)

CD8_sample_total <- CD8_TCR %>%
  group_by(sample) %>%
  dplyr::summarise(
    sample_total_tcr = n(),
    .groups = "drop"
  )

CD8_TCR_clone <- CD8_TCR %>%
  group_by(sample, cc_aa_identity) %>%
  dplyr::summarise(
    clone_size = n(), 
    .groups = "drop"
  ) %>%
  left_join(CD8_sample_total, by = "sample") %>%
  mutate(
    clone_frequency = clone_size / sample_total_tcr
  )

CD8_TCR_clone_map <- CD8_TCR %>%
  left_join(CD8_TCR_clone, by = c("sample", "cc_aa_identity"))
CD8_TCR_clone_map <- CD8_TCR_clone_map[, c("cell_id", "cc_aa_identity", "clone_size", "clone_frequency")]
colnames(CD8_TCR_clone_map)[colnames(CD8_TCR_clone_map) == "cc_aa_identity"] <- "clone_id"
sce_CD8$cell_id <- rownames(sce_CD8@meta.data)
sce_CD8@meta.data <- sce_CD8@meta.data %>%
  left_join(CD8_TCR_clone_map, by = "cell_id")
rownames(sce_CD8@meta.data) <- sce_CD8@meta.data$cell_id

sce_CD8@meta.data <- sce_CD8@meta.data %>%
  mutate(
    expansion_group = case_when(
      clone_frequency > 0 & clone_frequency <= 0.0001 ~ "Rare(0 < X <= 1e-04)",          # 0 < X ≤ 0.0001
      clone_frequency > 0.0001 & clone_frequency <= 0.001 ~ "Small(1e-04 < X <=0.001)",     # 0.0001 < X ≤ 0.001
      clone_frequency > 0.001 & clone_frequency <= 0.01 ~ "Medium(0.001 < X <=0.01)",      # 0.001 < X ≤ 0.01
      clone_frequency > 0.01 & clone_frequency <= 0.1 ~ "Large(0.01 < X <=0.1)",         # 0.01 < X ≤ 0.1
      clone_frequency > 0.1 & clone_frequency <= 1 ~ "Hyperexpanded(0.1 < X)",    # 0.1 < X ≤ 1
      is.na(clone_frequency) ~ "NA"
    ),
    expansion_group = factor(
      expansion_group,
      levels = c("Rare(0 < X <= 1e-04)", "Small(1e-04 < X <=0.001)", "Medium(0.001 < X <=0.01)", "Large(0.01 < X <=0.1)", "Hyperexpanded(0.1 < X)", "NA")
    )
  )

#BCR_expansion_group_definition
sce_B <- readRDS("sce_B.rds")
bcr_data <- read.csv("adata_bcr_annotated.csv")
B_barcodes <- rownames(sce_B@meta.data)
BCR <- bcr_data %>% filter(cell_id %in% B_barcodes)
B_sample_total <- BCR %>%
  group_by(sample) %>%
  dplyr::summarise(
    sample_total_bcr = n(),
    .groups = "drop"
  )

BCR_clone <- BCR %>%
  group_by(sample, clone_id_85_similarity) %>%
  dplyr::summarise(
    clone_size = n(), 
    .groups = "drop"
  ) %>%
  left_join(B_sample_total, by = "sample") %>%
  mutate(
    clone_frequency = clone_size / sample_total_bcr
  )

BCR_clone_map <- BCR %>%
  left_join(BCR_clone, by = c("sample", "clone_id_85_similarity"))
BCR_clone_map <- BCR_clone_map[, c("cell_id", "clone_size", "clone_frequency")]
sce_B$cell_id <- rownames(sce_B@meta.data)
sce_B@meta.data <- sce_B@meta.data %>%
  left_join(BCR_clone_map, by = "cell_id")
rownames(sce_B@meta.data) <- sce_B@meta.data$cell_id

sce_B@meta.data <- sce_B@meta.data %>%
  mutate(
    expansion_group = case_when(
      clone_size > 0 & clone_size <= 1 ~ "1", 
      clone_size > 1 & clone_size <= 2 ~ "2", 
      clone_size > 2 & clone_size <= 5 ~ "3:5", 
      clone_size > 5 ~ "> 5",         # 0.01 < X ≤ 0.1
      is.na(clone_frequency) ~ "NA" 
    ),
    expansion_group = factor(
      expansion_group,
      levels = c("1", "2", "3:5", "> 5", "NA")
    )
  )

#CD8+T_subpopulation_biased-clones_definition
sce_CD8 <- readRDS("sce_CD8.rds")
sce_CD8$clone_id[is.na(sce_CD8$clone_id)] <- 0
sce_CD8_tcr <- subset(sce_CD8, subset = clone_id != 0)
clone_size_df <- as.data.frame(table(sce_CD8_tcr$clone_id))
colnames(clone_size_df) <- c("clone_id", "clone_size_total")
expanded_clones <- subset(clone_size_df, subset = clone_size_total > 2)
sce_CD8_expanded <- subset(sce_CD8_tcr, subset = clone_id %in% expanded_clones$clone_id)
clone_celltype <- as.data.frame.matrix(
  table(sce_CD8_expanded$clone_id, sce_CD8_expanded$celltype)
)
clone_celltype$total <- rowSums(clone_celltype)

clone_prop <- clone_celltype[, -ncol(clone_celltype)] / clone_celltype$total
target_types <- c("CD8-CTL", "NKT-like", "CD8-Tex")

has_target <- rowSums(clone_prop[, target_types, drop = FALSE]) > 0

clone_biased <- data.frame(
  clone_id = rownames(clone_celltype),
  total = clone_celltype$total,
  max_celltype = colnames(clone_prop)[apply(clone_prop, 1, which.max)],
  max_prop = apply(clone_prop, 1, max),
  has_target = has_target
)

clone_biased$biased_type <- "Other"
clone_biased$biased_type[clone_biased$has_target & clone_biased$max_celltype %in% target_types & clone_biased$max_prop >= 0.5] <- 
  clone_biased$max_celltype[clone_biased$has_target & clone_biased$max_celltype %in% target_types & clone_biased$max_prop >= 0.5]
clone_biased$biased_type[clone_biased$has_target & !(clone_biased$max_celltype %in% target_types & clone_biased$max_prop >= 0.5)] <- 
  "Divergent"

sce_CD8$biased_type <- "Non-expanded"
sce_CD8$biased_type[sce_CD8$clone_id %in% clone_biased$clone_id] <- 
  clone_biased$biased_type[match(sce_CD8$clone_id[sce_CD8$clone_id %in% clone_biased$clone_id], 
                                 clone_biased$clone_id)]
