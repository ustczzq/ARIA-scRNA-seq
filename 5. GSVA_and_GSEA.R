#CD8 GSVA
library(msigdbr)
library(GSVA)
library(Seurat)
library(dplyr)
library(ggplot2)
library(pheatmap)
library(ggpubr)
library(AnnotationDbi)
library(org.Hs.eg.db)
library(clusterProfiler)
library(BiocParallel)
library(SCP)

#four group
merged_sce <- readRDS("PBMC_merged_sce.rds")
CD8 <- subset(merged_sce, subset = bigcelltype %in% c("CD8T"))
CD8 <- subset(CD8, subset = group %in% c("Baseline_ARIA","ARIA","Baseline_nonARIA","nonARIA"))
CD8$group <- factor(CD8$group, levels = c("Baseline_ARIA","ARIA","Baseline_nonARIA","nonARIA"))

























