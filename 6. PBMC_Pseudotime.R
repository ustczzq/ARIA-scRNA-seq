library(Seurat)
library(data.table)
library(monocle)
library(SeuratData)
library(SeuratWrappers)
library(SingleCellExperiment)
library(ggplot2)
library(patchwork)
library(magrittr)
library(dplyr)
library(scales)
library(tidyverse)
library(ggpubr)
library(cowplot)
library(viridis)
library(reshape2)
library(RColorBrewer)

#CD8 T cells pseudotime
merged_sce <- readRDS("PBMC_merged_sce.rds")
CD8 <- subset(CD8, subset = bigcelltype %in% c("CD8T"))
CD8 <- subset(CD8, 
              subset = celltype != "T-proliferating" &
                celltype != "MAIT")









