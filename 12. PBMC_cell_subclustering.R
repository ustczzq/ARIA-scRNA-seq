library(Matrix)
library(patchwork)
library(cowplot)
library(harmony)
library(Seurat)
library(ggplot2)
library(tidyr)
library(dplyr)
library(SCP)

#CD4
#Manually remove doublets and debris using gene expression data. Re-cluster and annotate cell subpopulations (Omitted).
sce_CD4 <- subset(merged_sce, subset = bigcelltype %in% c("CD4T"))

sce_CD4$celltype <- factor(sce_CD4$celltype,
                           levels = c("CD4-Tnaive","CD4-Tcm","CD4-Tem","CD4-CTL","CD4-Th2","CD4-Th17","CD4-Treg"))

sce_CD4 <- Seurat::NormalizeData(sce_CD4, verbose = FALSE)
sce_CD4 <- FindVariableFeatures(sce_CD4, selection.method = "vst", nfeatures = 3000)
variable_features <- VariableFeatures(sce_CD4)
mito_genes <- rownames(sce_CD4)[grep("^MT-", rownames(sce_CD4),ignore.case = T)]
ribo_genes <- rownames(sce_CD4)[grep("^Rp[sl]", rownames(sce_CD4),ignore.case = T)]
variable_features_filtered <- setdiff(variable_features, c(mito_genes, ribo_genes))
VariableFeatures(sce_CD4) <- variable_features_filtered
sce_CD4 <- ScaleData(sce_CD4, vars.to.regress = "nCount_RNA", verbose = FALSE)
sce_CD4 <- RunPCA(sce_CD4, verbose = FALSE)
VariableFeaturePlot(sce_CD4)
sce_CD4 <- RunHarmony(sce_CD4, group.by.vars = c("orig.ident"))
sce_CD4 <- RunUMAP(sce_CD4, reduction = "harmony", dims = 1:15)

CellDimPlot(sce_CD4, group.by = "celltype", reduction = "umap")

markers_refined <- c("CCR7","SELL","TCF7","GZMK","GZMA","PRF1","GZMB","CCR4","GATA3","CCR6","RORC","FOXP3","CTLA4")
cluster_order <- c("CD4-Tnaive","CD4-Tcm","CD4-Tem","CD4-CTL","CD4-Th2","CD4-Th17","CD4-Treg")
DotPlot(sce_CD4, 
              features = markers_refined, 
              group.by = "celltype") + 
  RotatedAxis() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 12, color = "black"),
        axis.text.y = element_text(size = 12, color = "black")) +
  scale_y_discrete(limits = rev(cluster_order)) +
  scale_color_gradient2(low = "lightgrey", mid = "pink", high = "red")
saveRDS(sce_CD4, "sce_CD4.rds")

#CD8
#Manually remove doublets and debris using gene expression data. Re-cluster and annotate cell subpopulations (Omitted).
sce_CD8 <- subset(merged_sce, subset = bigcelltype %in% c("CD8T"))

sce_CD8$celltype <- factor(sce_CD8$celltype,
                           levels = c("CD8-Tnaive","CD8-Tcm","CD8-Tem","CD8-CTL","NKT-like","CD8-Tpex","CD8-Tex","T-proliferating","MAIT"))

sce_CD8 <- Seurat::NormalizeData(sce_CD8, verbose = FALSE)
sce_CD8 <- FindVariableFeatures(sce_CD8, selection.method = "vst", nfeatures = 3000)
variable_features <- VariableFeatures(sce_CD8)
mito_genes <- rownames(sce_CD8)[grep("^MT-", rownames(sce_CD8),ignore.case = T)]
ribo_genes <- rownames(sce_CD8)[grep("^Rp[sl]", rownames(sce_CD8),ignore.case = T)]
variable_features_filtered <- setdiff(variable_features, c(mito_genes, ribo_genes))
VariableFeatures(sce_CD8) <- variable_features_filtered
sce_CD8 <- ScaleData(sce_CD8, verbose = FALSE)
sce_CD8 <- RunPCA(sce_CD8, verbose = FALSE)
VariableFeaturePlot(sce_CD8)
sce_CD8 <- RunHarmony(sce_CD8, group.by.vars = c("orig.ident"))
sce_CD8 <- RunUMAP(sce_CD8, reduction = "harmony", dims = 1:20)

CellDimPlot(sce_CD8, group.by = "celltype", reduction = "umap")

markers_refined <- c("CCR7","SELL","TCF7","GZMK","GZMB","PRF1","TYROBP","KLRC2","CXCR5","HAVCR2","SLAMF6","TOX","IKZF1","MKI67","PCNA","TRAV1-2","KLRB1")
cluster_order <- c("CD8-Tnaive","CD8-Tcm","CD8-Tem","CD8-CTL","NKT-like","CD8-Tpex","CD8-Tex","T-proliferating","MAIT")
DotPlot(sce_CD8, 
              features = markers_refined, 
              group.by = "celltype") + 
  RotatedAxis() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 12, color = "black"),
        axis.text.y = element_text(size = 12, color = "black")) +
  scale_y_discrete(limits = rev(cluster_order)) +  
  scale_color_gradient2(low = "lightgrey", mid = "pink", high = "red")
saveRDS(sce_CD8, "sce_CD8.rds")

#ydT+NK
#Manually remove doublets and debris using gene expression data. Re-cluster and annotate cell subpopulations (Omitted).
sce_NKydT <- subset(merged_sce, subset = bigcelltype %in% c("ydT","NK"))

sce_NKydT$celltype <- factor(sce_NKydT$celltype,
                             levels = c("ydT-TRDV1","ydT-TRDV2","NK-CD56bright","NK-CD56dim"))

sce_NKydT <- Seurat::NormalizeData(sce_NKydT, verbose = FALSE)
sce_NKydT <- FindVariableFeatures(sce_NKydT, selection.method = "vst", nfeatures = 3000)
variable_features <- VariableFeatures(sce_NKydT)
mito_genes <- rownames(sce_NKydT)[grep("^MT-", rownames(sce_NKydT),ignore.case = T)]
ribo_genes <- rownames(sce_NKydT)[grep("^Rp[sl]", rownames(sce_NKydT),ignore.case = T)]
variable_features_filtered <- setdiff(variable_features, c(mito_genes, ribo_genes))
VariableFeatures(sce_NKydT) <- variable_features_filtered
sce_NKydT <- ScaleData(sce_NKydT, verbose = FALSE)
sce_NKydT <- RunPCA(sce_NKydT, verbose = FALSE)
VariableFeaturePlot(sce_NKydT)
sce_NKydT <- RunHarmony(sce_NKydT, group.by.vars = c("orig.ident"))
sce_NKydT <- RunUMAP(sce_NKydT, reduction = "harmony", dims = 1:6)

CellDimPlot(sce_NKydT, group.by = "celltype", reduction = "umap")

markers_refined <- c("TRDV1","TRGV3","TRDV2","TRGV9","NCAM1","FCGR3A","FGFBP2","GZMB","PRF1")
cluster_order <- c("ydT-TRDV1","ydT-TRDV2","NK-CD56bright","NK-CD56dim")
DotPlot(sce_NKydT, 
              features = markers_refined, 
              group.by = "celltype") + 
  RotatedAxis() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 12, color = "black"),
        axis.text.y = element_text(size = 12, color = "black")) +
  scale_y_discrete(limits = rev(cluster_order)) + 
  scale_color_gradient2(low = "lightgrey", mid = "pink", high = "red")
saveRDS(sce_NKydT, "sce_NKydT.rds")

#B
#Manually remove doublets and debris using gene expression data. Re-cluster and annotate cell subpopulations (Omitted).
sce_B <- subset(merged_sce, subset = bigcelltype %in% c("B"))

sce_B$celltype <- factor(sce_B$celltype,
                         levels = c("B-naive","B-activated","B-memory","B-plasma"))

sce_B <- Seurat::NormalizeData(sce_B)
sce_B <- FindVariableFeatures(sce_B, selection.method = "vst", nfeatures = 3000)
variable_features <- VariableFeatures(sce_B)
mito_genes <- rownames(sce_B)[grep("^MT-", rownames(sce_B),ignore.case = T)]
ribo_genes <- rownames(sce_B)[grep("^Rp[sl]", rownames(sce_B),ignore.case = T)]
variable_features_filtered <- setdiff(variable_features, c(mito_genes, ribo_genes))
VariableFeatures(sce_B) <- variable_features_filtered
sce_B <- ScaleData(sce_B, vars.to.regress = "nCount_RNA", verbose = FALSE)
sce_B <- RunPCA(sce_B, verbose = FALSE)
VariableFeaturePlot(sce_B)
sce_B <- RunHarmony(sce_B, group.by.vars = c("orig.ident"))
sce_B <- RunUMAP(sce_B, reduction = "harmony", dims = 1:12)

CellDimPlot(sce_B, group.by = "celltype", reduction = "umap")

markers_refined <- c("IL4R","IGHD","TCL1A","FCER2","FOS","JUN","CD69","AIM2","CRIP2","TNFRSF13B","CD27","JCHAIN","CD38","MZB1")
cluster_order <- c("B-naive","B-activated","B-memory","B-plasma")
DotPlot(sce_B, 
              features = markers_refined, 
              group.by = "celltype") + 
  RotatedAxis() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 12, color = "black"),
        axis.text.y = element_text(size = 12, color = "black")) +
  scale_y_discrete(limits = rev(cluster_order)) + 
  scale_color_gradient2(low = "lightgrey", mid = "pink", high = "red")
saveRDS(sce_B, "sce_B.rds")

#Myeloid
#Manually remove doublets and debris using gene expression data. Re-cluster and annotate cell subpopulations (Omitted).
sce_Myeloid <- subset(merged_sce, subset = bigcelltype %in% c("Monocyte", "DC"))

sce_Myeloid$celltype <- factor(sce_Myeloid$celltype, levels = c("CD16-MC","Intermed-MC","CD14-MC-S100A10","CD14-MC-IL1B","CD14-MC-LRRK2",
                                                                "cDC1","cDC2","pDC"))

sce_Myeloid <- Seurat::NormalizeData(sce_Myeloid, verbose = FALSE)
variable_features <- VariableFeatures(sce_Myeloid)
mito_genes <- rownames(sce_Myeloid)[grep("^MT-", rownames(sce_Myeloid),ignore.case = T)]
ribo_genes <- rownames(sce_Myeloid)[grep("^Rp[sl]", rownames(sce_Myeloid),ignore.case = T)]
variable_features_filtered <- setdiff(variable_features, c(mito_genes, ribo_genes))
VariableFeatures(sce_Myeloid) <- variable_features_filtered
sce_Myeloid <- ScaleData(sce_Myeloid, verbose = FALSE)
sce_Myeloid <- RunPCA(sce_Myeloid, verbose = FALSE)
VariableFeaturePlot(sce_Myeloid)
sce_Myeloid <- RunHarmony(sce_Myeloid, group.by.vars = c("orig.ident"))
sce_Myeloid <- RunUMAP(sce_Myeloid, reduction = "harmony", dims = 1:19)

CellDimPlot(sce_Myeloid, group.by = "celltype", reduction = "umap")

markers_refined <- c("FCGR3A","CX3CR1","CD14","VCAN","S100A10","LGALS2","IL1B","CXCL8","LRRK2","SORL1","CLEC9A","XCR1","CLEC10A","CD1C","CLEC4C","LILRA4")
cluster_order <- c("CD16-MC","Intermed-MC","CD14-MC-S100A10","CD14-MC-IL1B","CD14-MC-LRRK2","cDC1","cDC2","pDC")
DotPlot(sce_Myeloid, 
              features = markers_refined, 
              group.by = "celltype") + 
  RotatedAxis() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 12, color = "black"),
        axis.text.y = element_text(size = 12, color = "black")) +
  scale_y_discrete(limits = rev(cluster_order)) + 
  scale_color_gradient2(low = "lightgrey", mid = "pink", high = "red")
saveRDS(sce_Myeloid, "sce_Myeloid.rds")

merged_sce <- merge(sce_CD8, y = c(sce_CD4, sce_NKydT, sce_Platelet, sce_B, sce_Myeloid, sce_Progenitor),
                    project = "Combined_CellTypes")
merged_sce$celltype <- factor(merged_sce$celltype, levels = c("CD4-Tnaive","CD4-Tcm","CD4-Tem","CD4-CTL","CD4-Th2","CD4-Th17","CD4-Treg",
                                                              "CD8-Tnaive","CD8-Tcm","CD8-Tem","CD8-CTL","NKT-like","CD8-Tpex","CD8-Tex","T-proliferating","MAIT",
                                                              "ydT-TRDV1","ydT-TRDV2",
                                                              "NK-CD56bright","NK-CD56dim",
                                                              "B-naive","B-activated","B-memory","B-plasma",
                                                              "CD16-MC","Intermed-MC","CD14-MC-S100A10","CD14-MC-IL1B","CD14-MC-LRRK2",
                                                              "cDC1","cDC2","pDC",
                                                              "Progenitor",
                                                              "Platelet"))
saveRDS(merged_sce, "PBMC_merged_sce.rds")

#ROGUE cell purity
library(ROGUE)
library(tidyverse)
library(SeuratData)
library(Seurat)
library(ggplot2)
library(patchwork)
library(harmony)
library(reshape2)
library(ggpubr)

merged_sce <- readRDS("PBMC_merged_sce.rds")

colors <- c('#132EE4','#061584','#458EF7','#6F93E5','#8070F5','#A584F7','#9966FF',
            '#70F1FC','#459BAD','#ACF2FD','#5DCACF','#93C9ED','#3E8776','#89C1CA','#33CCFF','#4CB3FF',
            '#FAD6EA','#E797C4','#CB3289','#8E0152',
            '#FDCFA1','#FFB372','#FB9F65','#DD8B59',
            '#E4FF7A','#F5EF3A','#FFD911','#FFBC00','#FFA900',
            '#F4B7C0','#ED795D','#F7EBA7',
            '#f3a946',
            '#EF6702')

expr <- GetAssayData(merged_sce, assay = 'RNA',layer = 'counts') 
expr=as.matrix(expr)
meta <- merged_sce@meta.data
expr <- matr.filter(expr, min.cells = 10, min.genes = 10)
ent.res <- SE_fun(expr)
head(ent.res)
SEplot(ent.res)
rogue.value <- CalculateRogue(ent.res, platform = "UMI")
rogue.res.sample <- rogue(
  expr,
  labels = as.character(meta$celltype),
  samples = as.character(meta$orig.ident),
  platform = "UMI",
  span = 0.5
)

table(meta$celltype)
rogue.res_melted_data <- melt(rogue.res.sample)
df = rogue.res_melted_data
table(rogue.res_melted_data$variable)
df$variable <- factor(df$variable, levels=c("CD4-Tnaive","CD4-Tcm","CD4-Tem","CD4-CTL","CD4-Th2","CD4-Th17","CD4-Treg",
                                            "CD8-Tnaive","CD8-Tcm","CD8-Tem","CD8-CTL","NKT-like","CD8-Tpex","CD8-Tex","T-proliferating","MAIT",
                                            "ydT-TRDV1","ydT-TRDV2",
                                            "NK-CD56bright","NK-CD56dim",
                                            "B-naive","B-activated","B-memory","B-plasma",
                                            "CD16-MC","Intermed-MC","CD14-MC-S100A10","CD14-MC-IL1B","CD14-MC-LRRK2",
                                            "cDC1","cDC2","pDC",
                                            "Progenitor",
                                            "Platelet"))
ggboxplot(df, x = "variable", y = "value",
                color = "variable", palette = colors,
                add = "jitter",
                add.params = list(size = 0.5)) + 
  scale_y_continuous(
    limits = c(0, 1),          
    breaks = seq(0, 1, 0.2),   
    expand = c(0, 0.05)        
  ) +
  ggtitle(paste0('')) + 
  theme(
    legend.position = "null",
    plot.title = element_text(
      size = 16,
      face = "bold",
      hjust = 0.5
    ),
    text = element_text(size = 10),
    plot.margin = unit(c(1, 1, 1, 1), "char"),
    axis.text.x = element_text(size = 12, angle = 45, hjust = 1, color = "black", face = "plain"),
    axis.text.y = element_text(size = 12, color = "black", face = "plain"),
    axis.title = element_text(size = 15)
  )+xlab("")+ ylab("ROGUE index")+
  coord_cartesian(clip = "off") + 
  theme(
    plot.margin = unit(c(1, 1, 1, 1), "cm")
  )
