library(Seurat)
library(scater)
library(scran)
library(dplyr)
library(patchwork)
library(SCP)
library(tidyverse)
library(ggplot2)
library(cowplot)
library(BiocManager)
library(tidyr)
library(ggraph)
library(ComplexHeatmap)
library(CellChat)

Brain_merged_sce <- readRDS("Brain_merged_sce.rds")
ENDOTHELIAL <- subset(Brain_merged_sce, subset = celltype %in% c("Endothelial Cell"))
ENDOTHELIAL$celltype <- factor(ENDOTHELIAL$celltype, levels = c("Endothelial Cell"))
merged_sce <- readRDS("PBMC_merged_sce.rds")
merged_sce <- merge(merged_sce, ENDOTHELIAL)
merged_sce$celltype <- factor(merged_sce$celltype, levels = c("CD4-Tnaive","CD4-Tcm","CD4-Tem","CD4-CTL","CD4-Th2","CD4-Th17","CD4-Treg",
                                                              "CD8-Tnaive","CD8-Tcm","CD8-Tem","CD8-CTL","CD8-Tpex","CD8-Tex","NKT-like","T-proliferating","MAIT",
                                                              "ydT-TRDV1","ydT-TRDV2",
                                                              "NK-CD56bright","NK-CD56dim",
                                                              "B-naive","B-activated","B-memory","B-plasma",
                                                              "CD16-MC","Intermed-MC","CD14-MC-S100A10","CD14-MC-IL1B","CD14-MC-LRRK2",
                                                              "cDC1","cDC2","pDC",
                                                              "Progenitor",
                                                              "Platelet",
                                                              "Endothelial Cell"))
cellchat_merged_sce <- createCellChat(object = merged_sce, 
                                      meta = merged_sce@meta.data, 
                                      group.by = "celltype")
CellChatDB <- CellChatDB.human 
CellChatDB.use <- CellChatDB
cellchat_merged_sce@DB <- CellChatDB.use
cellchat_merged_sce <- subsetData(cellchat_merged_sce)
cellchat_merged_sce <- identifyOverExpressedGenes(cellchat_merged_sce, 
                                                  thresh.pc = 0.1,
                                                  thresh.p = 0.05)
cellchat_merged_sce <- identifyOverExpressedInteractions(cellchat_merged_sce)
cellchat_merged_sce <- computeCommunProb(cellchat_merged_sce, type = "truncatedMean", trim = 0.01, raw.use = TRUE)
cellchat_merged_sce <- filterCommunication(cellchat_merged_sce, min.cells = 10)
cellchat_merged_sce <- computeCommunProbPathway(cellchat_merged_sce)
cellchat_merged_sce <- aggregateNet(cellchat_merged_sce)
cellchat_merged_sce <- netAnalysis_computeCentrality(cellchat_merged_sce, slot.name = "netP")
















