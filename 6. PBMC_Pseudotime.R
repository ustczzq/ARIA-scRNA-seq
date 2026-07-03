library(Seurat)
library(monocle)
library(SeuratWrappers)
library(ggplot2) 
library(patchwork) 
library(dplyr)
library(tidyr)
library(cowplot)
library(ClusterGVis) 

#CD8 T cells pseudotime
merged_sce <- readRDS("PBMC_merged_sce.rds")
CD8 <- subset(CD8, subset = bigcelltype %in% c("CD8T"))
CD8 <- subset(CD8, 
              subset = celltype != "T-proliferating" &
                celltype != "MAIT")









