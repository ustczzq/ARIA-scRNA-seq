library(Seurat)
library(CellChat)
library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)
library(RColorBrewer)

Brain_merged_sce <- readRDS("Brain_merged_sce.rds")
ENDOTHELIAL <- subset(Brain_merged_sce, subset = celltype %in% c("Endothelial Cell"))
ENDOTHELIAL$celltype <- factor(ENDOTHELIAL$celltype, levels = c("Endothelial Cell"))
merged_sce <- readRDS("PBMC_merged_sce.rds")
merged_sce <- merge(merged_sce, ENDOTHELIAL)
merged_sce$celltype <- factor(merged_sce$celltype, levels = c("CD4-Tnaive","CD4-Tcm","CD4-Tem","CD4-CTL","CD4-Th2","CD4-Th17","CD4-Treg",
                                                              "CD8-Tnaive","CD8-Tcm","CD8-Tem","CD8-CTL","NKT-like","CD8-Tpex","CD8-Tex","T-proliferating","MAIT",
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

colors <- c('#132EE4','#061584','#458EF7','#6F93E5','#8070F5','#A584F7','#9966FF',
            '#70F1FC','#459BAD','#ACF2FD','#5DCACF','#93C9ED','#3E8776','#89C1CA','#33CCFF','#4CB3FF',
            '#FAD6EA','#E797C4','#CB3289','#8E0152',
            '#FDCFA1','#FFB372','#FB9F65','#DD8B59',
            '#E4FF7A','#F5EF3A','#FFD911','#FFBC00','#FFA900',
            '#F4B7C0','#ED795D','#F7EBA7',
            '#f3a946',
            '#EF6702',
            "#EE7520")
cell_names <- levels(cellchat_merged_sce@meta$celltype)
names(colors) <- cell_names
netVisual_circle(cellchat_merged_sce@net$weight,
                 sources.use = c(1:16,35), 
                 targets.use = c(1:16,35),
                 weight.scale = T,
                 edge.weight.max = 3.1,
                 edge.width.max = 6,
                 label.edge= F,
                 remove.isolate = TRUE,
                 color.use = colors,
                 title.name = "Interaction weights/strength") #Circular plots showing the strength of bidirectional cell-cell interactions between all T-cell subpopulations and endothelial cells

#cell-cell interactions from effector T-cell subpopulations to endothelial cells across four groups (Baseline_ARIA, ARIA, Remission, Baseline_nonARIA, and nonARIA)
Brain_merged_sce <- readRDS("Brain_merged_sce.rds")
ENDOTHELIAL <- subset(Brain_merged_sce, subset = celltype %in% c("Endothelial Cell"))
ENDOTHELIAL$celltype <- factor(ENDOTHELIAL$celltype, levels = c("Endothelial Cell"))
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

Baseline_ARIA <- merge(Baseline_ARIA, ENDOTHELIAL)
ARIA <- merge(ARIA, ENDOTHELIAL)
Remission <- merge(Remission, ENDOTHELIAL)
Baseline_nonARIA <- merge(Baseline_nonARIA, ENDOTHELIAL)
nonARIA <- merge(nonARIA, ENDOTHELIAL)

Baseline_ARIA$celltype <- factor(Baseline_ARIA$celltype, levels = c("CD4-Tnaive","CD4-Tcm","CD4-Tem","CD4-CTL","CD4-Th2","CD4-Th17","CD4-Treg",
                                                                    "CD8-Tnaive","CD8-Tcm","CD8-Tem","CD8-CTL","NKT-like","CD8-Tpex","CD8-Tex","T-proliferating","MAIT",
                                                                    "ydT-TRDV1","ydT-TRDV2",
                                                                    "NK-CD56bright","NK-CD56dim",
                                                                    "B-naive","B-activated","B-memory","B-plasma",
                                                                    "CD16-MC","Intermed-MC","CD14-MC-S100A10","CD14-MC-IL1B","CD14-MC-LRRK2",
                                                                    "cDC1","cDC2","pDC",
                                                                    "Progenitor",
                                                                    "Platelet",
                                                                    "Endothelial Cell"))
ARIA$celltype <- factor(ARIA$celltype, levels = c("CD4-Tnaive","CD4-Tcm","CD4-Tem","CD4-CTL","CD4-Th2","CD4-Th17","CD4-Treg",
                                                  "CD8-Tnaive","CD8-Tcm","CD8-Tem","CD8-CTL","NKT-like","CD8-Tpex","CD8-Tex","T-proliferating","MAIT",
                                                  "ydT-TRDV1","ydT-TRDV2",
                                                  "NK-CD56bright","NK-CD56dim",
                                                  "B-naive","B-activated","B-memory","B-plasma",
                                                  "CD16-MC","Intermed-MC","CD14-MC-S100A10","CD14-MC-IL1B","CD14-MC-LRRK2",
                                                  "cDC1","cDC2","pDC",
                                                  "Progenitor",
                                                  "Platelet",
                                                  "Endothelial Cell"))
Remission$celltype <- factor(Remission$celltype, levels = c("CD4-Tnaive","CD4-Tcm","CD4-Tem","CD4-CTL","CD4-Th2","CD4-Th17","CD4-Treg",
                                                                          "CD8-Tnaive","CD8-Tcm","CD8-Tem","CD8-CTL","NKT-like","CD8-Tpex","CD8-Tex","T-proliferating","MAIT",
                                                                          "ydT-TRDV1","ydT-TRDV2",
                                                                          "NK-CD56bright","NK-CD56dim",
                                                                          "B-naive","B-activated","B-memory","B-plasma",
                                                                          "CD16-MC","Intermed-MC","CD14-MC-S100A10","CD14-MC-IL1B","CD14-MC-LRRK2",
                                                                          "cDC1","cDC2","pDC",
                                                                          "Progenitor",
                                                                          "Platelet",
                                                                          "Endothelial Cell"))
Baseline_nonARIA$celltype <- factor(Baseline_nonARIA$celltype, levels = c("CD4-Tnaive","CD4-Tcm","CD4-Tem","CD4-CTL","CD4-Th2","CD4-Th17","CD4-Treg",
                                                                          "CD8-Tnaive","CD8-Tcm","CD8-Tem","CD8-CTL","NKT-like","CD8-Tpex","CD8-Tex","T-proliferating","MAIT",
                                                                          "ydT-TRDV1","ydT-TRDV2",
                                                                          "NK-CD56bright","NK-CD56dim",
                                                                          "B-naive","B-activated","B-memory","B-plasma",
                                                                          "CD16-MC","Intermed-MC","CD14-MC-S100A10","CD14-MC-IL1B","CD14-MC-LRRK2",
                                                                          "cDC1","cDC2","pDC",
                                                                          "Progenitor",
                                                                          "Platelet",
                                                                          "Endothelial Cell"))
nonARIA$celltype <- factor(nonARIA$celltype, levels = c("CD4-Tnaive","CD4-Tcm","CD4-Tem","CD4-CTL","CD4-Th2","CD4-Th17","CD4-Treg",
                                                        "CD8-Tnaive","CD8-Tcm","CD8-Tem","CD8-CTL","NKT-like","CD8-Tpex","CD8-Tex","T-proliferating","MAIT",
                                                        "ydT-TRDV1","ydT-TRDV2",
                                                        "NK-CD56bright","NK-CD56dim",
                                                        "B-naive","B-activated","B-memory","B-plasma",
                                                        "CD16-MC","Intermed-MC","CD14-MC-S100A10","CD14-MC-IL1B","CD14-MC-LRRK2",
                                                        "cDC1","cDC2","pDC",
                                                        "Progenitor",
                                                        "Platelet",
                                                        "Endothelial Cell"))

cellchat_Baseline_ARIA <- createCellChat(object = Baseline_ARIA, 
                                         meta = Baseline_ARIA@meta.data, 
                                         group.by = "celltype")
cellchat_ARIA <- createCellChat(object = ARIA, 
                                meta = ARIA@meta.data, 
                                group.by = "celltype")
cellchat_Remission <- createCellChat(object = Remission, 
                                meta = ARIA@meta.data, 
                                group.by = "celltype")
cellchat_Baseline_nonARIA <- createCellChat(object = Baseline_nonARIA, 
                                            meta = Baseline_nonARIA@meta.data, 
                                            group.by = "celltype")
cellchat_nonARIA <- createCellChat(object = nonARIA, 
                                   meta = nonARIA@meta.data, 
                                   group.by = "celltype")

CellChatDB <- CellChatDB.human 
CellChatDB.use <- CellChatDB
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

#Circular plots of the strength of cell-cell interactions
netVisual_circle(cellchat_Baseline_ARIA@net$weight,
                 sources.use = c(4,10,11,12), 
                 targets.use = c(35),
                 weight.scale = T,
                 edge.weight.max = 0.4,
                 edge.width.max = 8,
                 label.edge= F,
                 remove.isolate = TRUE,
                 title.name = "Interaction weights")
netVisual_circle(cellchat_ARIA@net$weight,
                 sources.use = c(4,10,11,12), 
                 targets.use = c(35),
                 weight.scale = T,
                 edge.weight.max = 0.4,
                 edge.width.max = 8,
                 label.edge= F, 
                 remove.isolate = TRUE,
                 title.name = "Interaction weights")
netVisual_circle(cellchat_Remission@net$weight,
                 sources.use = c(4,10,11,12), 
                 targets.use = c(35),
                 weight.scale = T,
                 edge.weight.max = 0.4,
                 edge.width.max = 8,
                 label.edge= F, 
                 remove.isolate = TRUE,
                 title.name = "Interaction weights")
netVisual_circle(cellchat_Baseline_nonARIA@net$weight,
                 sources.use = c(4,10,11,12), 
                 targets.use = c(35),
                 weight.scale = T,
                 edge.weight.max = 0.4,
                 edge.width.max = 8,
                 label.edge= F,
                 remove.isolate = TRUE,
                 title.name = "Interaction weights")
netVisual_circle(cellchat_nonARIA@net$weight,
                 sources.use = c(4,10,11,12), 
                 targets.use = c(35),
                 weight.scale = T,
                 edge.weight.max = 0.4,
                 edge.width.max = 8,
                 label.edge= F, 
                 remove.isolate = TRUE,
                 title.name = "Interaction weights")
