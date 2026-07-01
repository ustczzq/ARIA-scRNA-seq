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

merged_sce <- readRDS("PBMC_merged_sce.rds")

Baseline_ARIA <- subset(merged_sce, subset = group %in% c("Baseline_ARIA"))
ARIA <- subset(merged_sce, subset = group %in% c("ARIA"))
Remission <- subset(merged_sce, subset = group %in% c("Remission"))
Baseline_nonARIA <- subset(merged_sce, subset = group %in% c("Baseline_nonARIA"))
nonARIA <- subset(merged_sce, subset = group %in% c("nonARIA"))

Baseline_ARIA@meta.data$group <- factor(Baseline_ARIA@meta.data$group, levels = c("Baseline_ARIA"))
ARIA@meta.data$group <- factor(ARIA@meta.data$group, levels = c("ARIA"))
Remission@meta.data$group <- factor(Remission@meta.data$group, levels = c("Remission"))
Baseline_nonARIA@meta.data$group <- factor(Baseline_nonARIA@meta.data$group, levels = c("Baseline_nonARIA"))
nonARIA@meta.data$group <- factor(nonARIA@meta.data$group, levels = c("nonARIA"))

cellchat_Baseline_ARIA <- createCellChat(object = Baseline_ARIA, 
                                         meta = Baseline_ARIA@meta.data, 
                                         group.by = "celltype")
cellchat_ARIA <- createCellChat(object = ARIA, 
                                meta = ARIA@meta.data, 
                                group.by = "celltype")
cellchat_Remission <- createCellChat(object = Remission, 
                                     meta = Remission@meta.data, 
                                     group.by = "celltype")
cellchat_Baseline_nonARIA <- createCellChat(object = Baseline_nonARIA, 
                                            meta = Baseline_nonARIA@meta.data, 
                                            group.by = "celltype")
cellchat_nonARIA <- createCellChat(object = nonARIA, 
                                   meta = nonARIA@meta.data, 
                                   group.by = "celltype")

CellChatDB <- CellChatDB.human 
CellChatDB.use <- subsetDB(CellChatDB, search = "Secreted Signaling")
cellchat_Baseline_ARIA@DB <- CellChatDB.use
cellchat_ARIA@DB <- CellChatDB.use
cellchat_Remission@DB <- CellChatDB.use
cellchat_Baseline_nonARIA@DB <- CellChatDB.use
cellchat_nonARIA@DB <- CellChatDB.use

cellchat_Baseline_ARIA <- subsetData(cellchat_Baseline_ARIA)
cellchat_ARIA <- subsetData(cellchat_ARIA)
cellchat_Remission <- subsetData(cellchat_Remission)
cellchat_Baseline_nonARIA <- subsetData(cellchat_Baseline_nonARIA)
cellchat_nonARIA <- subsetData(cellchat_nonARIA)

cellchat_Baseline_ARIA <- identifyOverExpressedGenes(cellchat_Baseline_ARIA, 
                                                     thresh.pc = 0.1, 
                                                     thresh.p = 0.05)
cellchat_ARIA <- identifyOverExpressedGenes(cellchat_ARIA, 
                                            thresh.pc = 0.1, 
                                            thresh.p = 0.05)
cellchat_Remission <- identifyOverExpressedGenes(cellchat_Remission, 
                                                 thresh.pc = 0.1, 
                                                 thresh.p = 0.05)
cellchat_Baseline_nonARIA <- identifyOverExpressedGenes(cellchat_Baseline_nonARIA, 
                                                        thresh.pc = 0.1, 
                                                        thresh.p = 0.05)
cellchat_nonARIA <- identifyOverExpressedGenes(cellchat_nonARIA, 
                                               thresh.pc = 0.1, 
                                               thresh.p = 0.05)

cellchat_Baseline_ARIA <- identifyOverExpressedInteractions(cellchat_Baseline_ARIA)
cellchat_ARIA <- identifyOverExpressedInteractions(cellchat_ARIA)
cellchat_Remission <- identifyOverExpressedInteractions(cellchat_Remission)
cellchat_Baseline_nonARIA <- identifyOverExpressedInteractions(cellchat_Baseline_nonARIA)
cellchat_nonARIA <- identifyOverExpressedInteractions(cellchat_nonARIA)

cellchat_Baseline_ARIA <- computeCommunProb(cellchat_Baseline_ARIA, type = "truncatedMean", trim = 0.01, raw.use = TRUE)
cellchat_ARIA <- computeCommunProb(cellchat_ARIA, type = "truncatedMean", trim = 0.01, raw.use = TRUE)
cellchat_Remission <- computeCommunProb(cellchat_Remission, type = "truncatedMean", trim = 0.01, raw.use = TRUE)
cellchat_Baseline_nonARIA <- computeCommunProb(cellchat_Baseline_nonARIA, type = "truncatedMean", trim = 0.01, raw.use = TRUE)
cellchat_nonARIA <- computeCommunProb(cellchat_nonARIA, type = "truncatedMean", trim = 0.01, raw.use = TRUE)

cellchat_Baseline_ARIA <- filterCommunication(cellchat_Baseline_ARIA, min.cells = 10)
cellchat_ARIA <- filterCommunication(cellchat_ARIA, min.cells = 10)
cellchat_Remission <- filterCommunication(cellchat_Remission, min.cells = 10)
cellchat_Baseline_nonARIA <- filterCommunication(cellchat_Baseline_nonARIA, min.cells = 10)
cellchat_nonARIA <- filterCommunication(cellchat_nonARIA, min.cells = 10)

cellchat_Baseline_ARIA <- computeCommunProbPathway(cellchat_Baseline_ARIA)
cellchat_ARIA <- computeCommunProbPathway(cellchat_ARIA)
cellchat_Remission <- computeCommunProbPathway(cellchat_Remission)
cellchat_Baseline_nonARIA <- computeCommunProbPathway(cellchat_Baseline_nonARIA)
cellchat_nonARIA <- computeCommunProbPathway(cellchat_nonARIA)

cellchat_Baseline_ARIA <- aggregateNet(cellchat_Baseline_ARIA)
cellchat_ARIA <- aggregateNet(cellchat_ARIA)
cellchat_Remission <- aggregateNet(cellchat_Remission)
cellchat_Baseline_nonARIA <- aggregateNet(cellchat_Baseline_nonARIA)
cellchat_nonARIA <- aggregateNet(cellchat_nonARIA)

cellchat_Baseline_ARIA <- netAnalysis_computeCentrality(cellchat_Baseline_ARIA, slot.name = "netP")
cellchat_ARIA <- netAnalysis_computeCentrality(cellchat_ARIA, slot.name = "netP")
cellchat_Remission <- netAnalysis_computeCentrality(cellchat_Remission, slot.name = "netP")
cellchat_Baseline_nonARIA <- netAnalysis_computeCentrality(cellchat_Baseline_nonARIA, slot.name = "netP")
cellchat_nonARIA <- netAnalysis_computeCentrality(cellchat_nonARIA, slot.name = "netP")

#Baseline_ARIA vs ARIA
object.list <- list(ARIA = cellchat_ARIA, Baseline_ARIA = cellchat_Baseline_ARIA)
cellchat <- mergeCellChat(object.list, add.names = names(object.list))

rankNet(cellchat, measure = "weight", mode = "comparison", stacked = T, do.stat = TRUE) #comparative analysis of signaling pathway weights

netAnalysis_contribution(cellchat_ARIA, signaling = "IFN-II") #Ligand-receptor pair contribution analysis

netAnalysis_signalingRole_network(cellchat_ARIA, signaling = "IFN-II", width = 20, height = 6, font.size = 10) #network centrality analysis

#Baseline_nonARIA vs nonARIA
object.list <- list(nonARIA = cellchat_nonARIA, Baseline_nonARIA = cellchat_Baseline_nonARIA)
cellchat <- mergeCellChat(object.list, add.names = names(object.list))

rankNet(cellchat, measure = "weight", mode = "comparison", stacked = T, do.stat = TRUE) #comparative analysis of signaling pathway weights

#ARIA vs Remission
object.list <- list(ARIA = cellchat_ARIA, Remission = cellchat_Remission)
cellchat <- mergeCellChat(object.list, add.names = names(object.list))

rankNet(cellchat, measure = "weight", mode = "comparison", stacked = T, do.stat = TRUE) #comparative analysis of signaling pathway weights

netVisual_bubble(cellchat, sources.use = c(4,10,11,14), targets.use = c(25:29), comparison = c(1,2), 
                 signaling = c("IFN-II"), angle.x = 45, remove.isolate = F) #Dot plot showing the communication probability of the IFNG-(IFNGR1+IFNGR2) ligand-receptor pair
