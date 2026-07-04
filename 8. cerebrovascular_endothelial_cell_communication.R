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
library(RColorBrewer)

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

colors <- c('#4b6aa8','#3ca0cf','#c376a7','#ad98c3','#cea5c7',
            '#53738c','#a5a9b0','#a78982','#696a6c','#92699e',
            '#d69971','#df5734','#6c408e','#ac6894','#d4c2db',
            '#537eb7','#83ab8e','#ece399','#405993','#cc7f73',
            '#b95055','#d5bb72','#bc9a7f','#e0cfda','#d8a0c0',
            '#e6b884','#b05545','#d69a55','#64a776','#cbdaa9',
            '#efd2c9','#da6f6d','#ebb1a4','#a44e89','#9d3b62',
            '#b85292','#6d6fa0','#8d689d','#c8c7e1','#d25774',
            '#c49abc','#927c9a','#3674a2','#9f8d89','#72567a',
            '#63a3b8','#c4daec','#61bada','#b7deea','#e29eaf',
            '#4490c4','#e6e2a3','#de8b36','#c4612f','#9a70a8',
            '#76a2be','#408444','#c6adb0','#a9c2cb','#2d3462')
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

#Signaling pathways enriched in NKT-like cells, originating from endothelial cells
pathway_prob <- cellchat_merged_sce@netP$prob
endo_2d <- pathway_prob[35, , ]
keep_cells <- c("CD4-Tnaive","CD4-Tcm","CD4-Tem","CD4-CTL","CD4-Th2","CD4-Th17","CD4-Treg",
                "CD8-Tnaive","CD8-Tcm","CD8-Tem","CD8-CTL","CD8-Tpex","CD8-Tex","NKT-like","T-proliferating","MAIT")
endo_t_sub <- endo_2d[rownames(endo_2d) %in% keep_cells, ]
nkt_idx <- which(rownames(endo_t_sub) == "NKT-like")
col_max <- apply(endo_t_sub, 2, max)
valid_pathways <- col_max > 0
endo_t_sub_filtered <- endo_t_sub[, valid_pathways, drop = FALSE]
col_max_filtered <- col_max[valid_pathways]
nkt_strength <- endo_t_sub_filtered[nkt_idx, ]
keep_pathways <- names(nkt_strength)[nkt_strength > 0.7 * col_max_filtered]
endo_t_final <- endo_t_sub_filtered[, keep_pathways, drop = FALSE]
dim(endo_t_final)
endo_t_final_norm <- apply(endo_t_final, 2, function(x) {
  if (max(x) == 0) {
    return(x)
  } else {
    return(x / max(x))
  }
})
heatmap_mat <- t(endo_t_final_norm)
heatmap_colors <- colorRampPalette(c("white", brewer.pal(9, "BuGn")))(100)
cell_colors <- c('#4b6aa8','#3ca0cf','#c376a7','#ad98c3','#cea5c7',
                 '#53738c','#a5a9b0','#a78982','#696a6c','#92699e',
                 '#d69971','#df5734','#6c408e','#ac6894','#d4c2db',
                 '#537eb7')
names(cell_colors) <- keep_cells
df_long <- as.data.frame(heatmap_mat) %>%
  rownames_to_column("Pathway") %>% 
  pivot_longer(
    cols = -Pathway,
    names_to = "celltype", 
    values_to = "Relative_strength" 
  )
df_long$Pathway <- factor(df_long$Pathway, levels = rev(rownames(heatmap_mat)))
df_long$celltype <- factor(df_long$celltype, levels = colnames(heatmap_mat))
p_main <- ggplot(df_long, aes(x = celltype, y = Pathway, fill = Relative_strength)) +
  geom_tile(color = NA) +
  scale_fill_gradientn(
    colours = heatmap_colors,
    name = "Relative strength",
    limits = c(0, 1),
    breaks = c(0, 1)
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10, color = "black", face = "plain"),
    axis.text.y = element_text(size = 10, color = "black", face = "plain"),
    axis.title = element_blank(),
    panel.grid = element_blank(),
    legend.position = "right",
    panel.border = element_rect(fill = NA, color = "black", linewidth = 0.5)
  )+
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0))
df_anno <- data.frame(
  celltype = factor(keep_cells, levels = keep_cells),
  Value = 1
)
p_anno <- ggplot(df_anno, aes(x = celltype, y = 1, fill = celltype)) +
  geom_tile(color = NA) +
  scale_fill_manual(values = cell_colors) +
  theme_void() +
  theme(
    axis.text = element_blank(),
    legend.position = "none",
    plot.margin = margin(0,0,0,0)
  )
p_final <- p_anno / p_main +
  plot_layout(heights = c(1, 8))

#cell-cell interactions from effector T-cell subpopulations to endothelial cells across four groups (Baseline_ARIA, ARIA, Baseline_nonARIA, and nonARIA)
Brain_merged_sce <- readRDS("Brain_merged_sce.rds")
ENDOTHELIAL <- subset(Brain_merged_sce, subset = celltype %in% c("Endothelial Cell"))
ENDOTHELIAL$celltype <- factor(ENDOTHELIAL$celltype, levels = c("Endothelial Cell"))
merged_sce <- readRDS("PBMC_merged_sce.rds")

Baseline_ARIA <- subset(merged_sce, subset = group %in% c("Baseline_ARIA"))
ARIA <- subset(merged_sce, subset = group %in% c("ARIA"))
Baseline_nonARIA <- subset(merged_sce, subset = group %in% c("Baseline_nonARIA"))
nonARIA <- subset(merged_sce, subset = group %in% c("nonARIA"))

Baseline_ARIA@meta.data$group <- factor(Baseline_ARIA@meta.data$group, levels = c("Baseline_ARIA"))
ARIA@meta.data$group <- factor(ARIA@meta.data$group, levels = c("ARIA"))
Baseline_nonARIA@meta.data$group <- factor(Baseline_nonARIA@meta.data$group, levels = c("Baseline_nonARIA"))
nonARIA@meta.data$group <- factor(nonARIA@meta.data$group, levels = c("nonARIA"))

Baseline_ARIA <- merge(Baseline_ARIA, ENDOTHELIAL)
ARIA <- merge(ARIA, ENDOTHELIAL)
Baseline_nonARIA <- merge(Baseline_nonARIA, ENDOTHELIAL)
nonARIA <- merge(nonARIA, ENDOTHELIAL)

Baseline_ARIA$celltype <- factor(Baseline_ARIA$celltype, levels = c("CD4-Tnaive","CD4-Tcm","CD4-Tem","CD4-CTL","CD4-Th2","CD4-Th17","CD4-Treg",
                                                                    "CD8-Tnaive","CD8-Tcm","CD8-Tem","CD8-CTL","CD8-Tpex","CD8-Tex","NKT-like","T-proliferating","MAIT",
                                                                    "ydT-TRDV1","ydT-TRDV2",
                                                                    "NK-CD56bright","NK-CD56dim",
                                                                    "B-naive","B-activated","B-memory","B-plasma",
                                                                    "CD16-MC","Intermed-MC","CD14-MC-S100A10","CD14-MC-IL1B","CD14-MC-LRRK2",
                                                                    "cDC1","cDC2","pDC",
                                                                    "Progenitor",
                                                                    "Platelet",
                                                                    "Endothelial Cell"))
ARIA$celltype <- factor(ARIA$celltype, levels = c("CD4-Tnaive","CD4-Tcm","CD4-Tem","CD4-CTL","CD4-Th2","CD4-Th17","CD4-Treg",
                                                  "CD8-Tnaive","CD8-Tcm","CD8-Tem","CD8-CTL","CD8-Tpex","CD8-Tex","NKT-like","T-proliferating","MAIT",
                                                  "ydT-TRDV1","ydT-TRDV2",
                                                  "NK-CD56bright","NK-CD56dim",
                                                  "B-naive","B-activated","B-memory","B-plasma",
                                                  "CD16-MC","Intermed-MC","CD14-MC-S100A10","CD14-MC-IL1B","CD14-MC-LRRK2",
                                                  "cDC1","cDC2","pDC",
                                                  "Progenitor",
                                                  "Platelet",
                                                  "Endothelial Cell"))
Baseline_nonARIA$celltype <- factor(Baseline_nonARIA$celltype, levels = c("CD4-Tnaive","CD4-Tcm","CD4-Tem","CD4-CTL","CD4-Th2","CD4-Th17","CD4-Treg",
                                                                          "CD8-Tnaive","CD8-Tcm","CD8-Tem","CD8-CTL","CD8-Tpex","CD8-Tex","NKT-like","T-proliferating","MAIT",
                                                                          "ydT-TRDV1","ydT-TRDV2",
                                                                          "NK-CD56bright","NK-CD56dim",
                                                                          "B-naive","B-activated","B-memory","B-plasma",
                                                                          "CD16-MC","Intermed-MC","CD14-MC-S100A10","CD14-MC-IL1B","CD14-MC-LRRK2",
                                                                          "cDC1","cDC2","pDC",
                                                                          "Progenitor",
                                                                          "Platelet",
                                                                          "Endothelial Cell"))
nonARIA$celltype <- factor(nonARIA$celltype, levels = c("CD4-Tnaive","CD4-Tcm","CD4-Tem","CD4-CTL","CD4-Th2","CD4-Th17","CD4-Treg",
                                                        "CD8-Tnaive","CD8-Tcm","CD8-Tem","CD8-CTL","CD8-Tpex","CD8-Tex","NKT-like","T-proliferating","MAIT",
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
cellchat_Baseline_nonARIA@DB <- CellChatDB.use
cellchat_nonARIA@DB <- CellChatDB.use

cellchat_Baseline_ARIA <- subsetData(cellchat_Baseline_ARIA)
cellchat_ARIA <- subsetData(cellchat_ARIA)
cellchat_Baseline_nonARIA <- subsetData(cellchat_Baseline_nonARIA)
cellchat_nonARIA <- subsetData(cellchat_nonARIA)

cellchat_Baseline_ARIA <- identifyOverExpressedGenes(cellchat_Baseline_ARIA, 
                                                     thresh.pc = 0.1,
                                                     thresh.p = 0.05)
cellchat_ARIA <- identifyOverExpressedGenes(cellchat_ARIA, 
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
cellchat_Baseline_nonARIA <- identifyOverExpressedInteractions(cellchat_Baseline_nonARIA)
cellchat_nonARIA <- identifyOverExpressedInteractions(cellchat_nonARIA)

cellchat_Baseline_ARIA <- computeCommunProb(cellchat_Baseline_ARIA, type = "truncatedMean", trim = 0.01, raw.use = TRUE)
cellchat_ARIA <- computeCommunProb(cellchat_ARIA, type = "truncatedMean", trim = 0.01, raw.use = TRUE)
cellchat_Baseline_nonARIA <- computeCommunProb(cellchat_Baseline_nonARIA, type = "truncatedMean", trim = 0.01, raw.use = TRUE)
cellchat_nonARIA <- computeCommunProb(cellchat_nonARIA, type = "truncatedMean", trim = 0.01, raw.use = TRUE)

cellchat_Baseline_ARIA <- filterCommunication(cellchat_Baseline_ARIA, min.cells = 10)
cellchat_ARIA <- filterCommunication(cellchat_ARIA, min.cells = 10)
cellchat_Baseline_nonARIA <- filterCommunication(cellchat_Baseline_nonARIA, min.cells = 10)
cellchat_nonARIA <- filterCommunication(cellchat_nonARIA, min.cells = 10)

cellchat_Baseline_ARIA <- computeCommunProbPathway(cellchat_Baseline_ARIA)
cellchat_ARIA <- computeCommunProbPathway(cellchat_ARIA)
cellchat_Baseline_nonARIA <- computeCommunProbPathway(cellchat_Baseline_nonARIA)
cellchat_nonARIA <- computeCommunProbPathway(cellchat_nonARIA)

cellchat_Baseline_ARIA <- aggregateNet(cellchat_Baseline_ARIA)
cellchat_ARIA <- aggregateNet(cellchat_ARIA)
cellchat_Baseline_nonARIA <- aggregateNet(cellchat_Baseline_nonARIA)
cellchat_nonARIA <- aggregateNet(cellchat_nonARIA)

cellchat_Baseline_ARIA <- netAnalysis_computeCentrality(cellchat_Baseline_ARIA, slot.name = "netP")
cellchat_ARIA <- netAnalysis_computeCentrality(cellchat_ARIA, slot.name = "netP")
cellchat_Baseline_nonARIA <- netAnalysis_computeCentrality(cellchat_Baseline_nonARIA, slot.name = "netP")
cellchat_nonARIA <- netAnalysis_computeCentrality(cellchat_nonARIA, slot.name = "netP")

#Circular plots of the strength of cell-cell interactions
netVisual_circle(cellchat_Baseline_ARIA@net$weight,
                 sources.use = c(3,4,10,11,14), 
                 targets.use = c(35),
                 weight.scale = T,
                 edge.weight.max = 0.4,
                 edge.width.max = 8,
                 label.edge= F,
                 remove.isolate = TRUE,
                 title.name = "Interaction weights")
netVisual_circle(cellchat_ARIA@net$weight,
                 sources.use = c(3,4,10,11,14), 
                 targets.use = c(35),
                 weight.scale = T,
                 edge.weight.max = 0.4,
                 edge.width.max = 8,
                 label.edge= F, 
                 remove.isolate = TRUE,
                 title.name = "Interaction weights")
netVisual_circle(cellchat_Baseline_nonARIA@net$weight,
                 sources.use = c(3,4,10,11,14), 
                 targets.use = c(35),
                 weight.scale = T,
                 edge.weight.max = 0.4,
                 edge.width.max = 8,
                 label.edge= F,
                 remove.isolate = TRUE,
                 title.name = "Interaction weights")
netVisual_circle(cellchat_nonARIA@net$weight,
                 sources.use = c(3,4,10,11,14), 
                 targets.use = c(35),
                 weight.scale = T,
                 edge.weight.max = 0.4,
                 edge.width.max = 8,
                 label.edge= F, 
                 remove.isolate = TRUE,
                 title.name = "Interaction weights")
