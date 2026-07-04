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
CD8 <- subset(merged_sce, subset = bigcelltype %in% c("CD8T"))
CD8 <- subset(CD8, 
              subset = celltype != "T-proliferating" &
                celltype != "MAIT")
CD8$celltype <- factor(CD8$celltype, levels = c("CD8-Tnaive","CD8-Tcm","CD8-Tem","CD8-CTL","CD8-Tpex","CD8-Tex","NKT-like"))
CD8 <- subset(CD8, subset = group %in% c("Baseline_ARIA","ARIA","Baseline_nonARIA","nonARIA"))
CD8$group <- factor(CD8$group, levels = c("Baseline_ARIA","ARIA","Baseline_nonARIA","nonARIA"))

#Randomly downsampling
meta <- CD8@meta.data
meta$cell_id <- rownames(meta)
grouped_list <- split(meta, meta$group)
sampled_list <- lapply(grouped_list, function(group_df) {
  n_keep <- 1500
  indices <- sample(nrow(group_df), n_keep)
  return(group_df$cell_id[indices])
})
cells_to_keep <- unlist(sampled_list)
CD8_monocle2 <- subset(CD8, cells = cells_to_keep)

scRNAsub <- CD8_monocle2
data <- as(as.matrix(scRNAsub@assays$RNA@counts), 'sparseMatrix')
pd <- new('AnnotatedDataFrame', data = scRNAsub@meta.data)
fData <- data.frame(gene_short_name = row.names(data), row.names = row.names(data))
fd <- new('AnnotatedDataFrame', data = fData)
mycds <- newCellDataSet(data,
                        phenoData = pd,
                        featureData = fd,
                        lowerDetectionLimit = 0.5,
                        expressionFamily = negbinomial.size())

mycds <- estimateSizeFactors(mycds)
mycds <- estimateDispersions(mycds, cores = 10, relative_expr = TRUE)
diff_test_res <- differentialGeneTest(mycds, 
                                      fullModelFormulaStr=" ~ celltype",
                                      relative_expr=TRUE, cores=10)
ordering_genes <- row.names(diff_test_res)[order(diff_test_res$qval)][1:420]
mycds <- setOrderingFilter(mycds, ordering_genes)
mycds <- monocle::reduceDimension(mycds, max_components = 2,
                                  reduction_method = 'DDRTree')
mycds <- monocle::orderCells(mycds)
colors <- c("#919ac2","#63917d","#70a4c8","#ffac98","#dbd1b4","#6e729a","#9B5B33")

plot_cell_trajectory(mycds, color_by = "celltype", cell_size = 0.1) +
  theme_cowplot(font_size = 15) +
  scale_color_manual(values = colors) +
  guides(color = guide_legend(override.aes = list(size = 3, alpha = 1))) +
  theme(legend.position = "right") #cell type visualization

plot_cell_trajectory(mycds, color_by = "Pseudotime", cell_size = 0.1) +
  theme_cowplot(font_size = 15) +
  theme(legend.position = "right") #pseudotime visualization

mycds$group <- factor(mycds$group, levels = c("Baseline_ARIA","ARIA","Baseline_nonARIA","nonARIA"))
plot_complex_cell_trajectory(mycds[, ], color_by = 'celltype',
                                          show_branch_points = TRUE, show_backbone = FALSE,
                                          cell_size = 0.1, cell_link_size = 1) +
  facet_wrap(~group, nrow = 1) +
  theme_cowplot(font_size = 15) +
  scale_color_manual(values = colors) +
  guides(color = guide_legend(override.aes = list(size = 3, alpha = 1))) +
  theme(legend.title = element_blank()) +
  labs(x = "Component 1", y = "Component 2") #Tree structure of the trajectory visualization

genes <- row.names(subset(fData(mycds),
                          gene_short_name %in% c("IFNG","TOX")))
plot_genes_branched_pseudotime(mycds[genes,],
                                     branch_point = 1,
                                     color_by = "celltype",
                                     method = "fitting",
                                     ncol = 1,
                                     cell_size = 0.1,
                                     min_expr = 0.1) +
  scale_color_manual(values = colors)+ 
  coord_cartesian(ylim = c(0.1, 1)) #Expression dynamics of genes across the two cell-fate branchs of CD8⁺ T-cell subpopulations along pseudotime

#BEAM
BEAM_res <- BEAM(mycds, 
                 branch_point = 1, 
                 cores = 10,
                 progenitor_method = "duplicate")
BEAM_res <- BEAM_res[order(BEAM_res$qval),]
sig_genes <- subset(BEAM_res, qval < 1e-3)
mycds_sub_beam <- mycds[row.names(sig_genes),]
df <- plot_genes_branched_heatmap2(mycds_sub_beam, branch_point = 1,
                                   num_clusters = 2, cores = 10,
                                   use_gene_short_name = T, show_rownames = TRUE)
visCluster(object = df,plot.type = "heatmap", show_row_names = TRUE)

#B cells pseudotime
merged_sce <- readRDS("PBMC_merged_sce.rds")
B <- subset(merged_sce, subset = bigcelltype %in% c("B"))
B <- subset(B, subset = group %in% c("Baseline_ARIA","ARIA","Baseline_nonARIA","nonARIA"))
B$group <- factor(B$group, levels = c("Baseline_ARIA","ARIA","Baseline_nonARIA","nonARIA"))
B$celltype <- factor(B$celltype, levels = c("B-naive","B-activated","B-memory","B-plasma"))

#Randomly downsampling
meta <- B@meta.data
meta$cell_id <- rownames(meta)
grouped_list <- split(meta, meta$group)
sampled_list <- lapply(grouped_list, function(group_df) {
  n_keep <- 1500
  indices <- sample(nrow(group_df), n_keep)
  return(group_df$cell_id[indices])
})
cells_to_keep <- unlist(sampled_list)
B_monocle2 <- subset(B, cells = cells_to_keep)

scRNAsub <- B_monocle2
data <- as(as.matrix(scRNAsub@assays$RNA@counts), 'sparseMatrix')
pd <- new('AnnotatedDataFrame', data = scRNAsub@meta.data)
fData <- data.frame(gene_short_name = row.names(data), row.names = row.names(data))
fd <- new('AnnotatedDataFrame', data = fData)
mycds <- newCellDataSet(data,
                        phenoData = pd,
                        featureData = fd,
                        lowerDetectionLimit = 0.5,
                        expressionFamily = negbinomial.size())
mycds <- estimateSizeFactors(mycds)
mycds <- estimateDispersions(mycds, cores = 10, relative_expr = TRUE)
diff_test_res <- differentialGeneTest(mycds, 
                                      fullModelFormulaStr=" ~ celltype",
                                      relative_expr=TRUE, cores=10)
ordering_genes <- row.names(diff_test_res)[order(diff_test_res$qval)][1:480]
mycds <- setOrderingFilter(mycds, ordering_genes)
mycds <- monocle::reduceDimension(mycds, max_components = 2,
                                  reduction_method = 'DDRTree')
mycds <- monocle::orderCells(mycds)
colors <- c("#919ac2","#63917d","#70a4c8","#ffac98") 

plot_cell_trajectory(mycds, color_by = "celltype", cell_size = 0.1) +
  theme_cowplot(font_size = 15) +
  scale_color_manual(values = colors) +
  guides(color = guide_legend(override.aes = list(size = 3, alpha = 1))) +
  theme(legend.position = "right") #cell type visualization

plot_cell_trajectory(mycds, color_by = "Pseudotime", cell_size = 0.1) +
  theme_cowplot(font_size = 15) +
  theme(legend.position = "right") #pseudotime visualization

mycds$group <- factor(mycds$group, levels = c("Baseline_ARIA","ARIA","Baseline_nonARIA","nonARIA"))
plot_complex_cell_trajectory(mycds[, ], color_by = 'celltype',
                                          show_branch_points = TRUE, show_backbone = FALSE,
                                          cell_size = 0.1, cell_link_size = 1) +
  facet_wrap(~group, nrow = 1) +
  theme_cowplot(font_size = 15) +
  scale_color_manual(values = colors) +
  guides(color = guide_legend(override.aes = list(size = 3, alpha = 1))) +
  theme(legend.title = element_blank()) +
  labs(x = "Component 1", y = "Component 2") #Tree structure of the trajectory visualization

genes <- row.names(subset(fData(mycds),
                          gene_short_name %in% c("CD69","IL6")))
plot_genes_branched_pseudotime(mycds[genes,],
                                     branch_point = 1,
                                     color_by = "celltype",
                                     method = "fitting",
                                     ncol = 1,
                                     cell_size = 0.1,
                                     min_expr = 0.01) +
  scale_color_manual(values = colors)+ 
  coord_cartesian(ylim = c(0.01, 1)) #Expression dynamics of genes across the two cell-fate branchs of CD8⁺ T-cell subpopulations along pseudotime
genes <- row.names(subset(fData(mycds),
                          gene_short_name %in% c("FOS","JUN")))
plot_genes_branched_pseudotime(mycds[genes,],
                                     branch_point = 1,
                                     color_by = "celltype",
                                     method = "fitting",
                                     ncol = 1,
                                     cell_size = 0.1,
                                     min_expr = 0.1) +
  scale_color_manual(values = colors)+ 
  coord_cartesian(ylim = c(0.1, 10)) #Expression dynamics of genes across the two cell-fate branchs of CD8⁺ T-cell subpopulations along pseudotime

#BEAM
BEAM_res <- BEAM(mycds, 
                 branch_point = 1, 
                 cores = 10,
                 progenitor_method = "duplicate")
BEAM_res <- BEAM_res[order(BEAM_res$qval),]
sig_genes <- subset(BEAM_res, qval < 1e-3)
mycds_sub_beam <- mycds[row.names(sig_genes),]
df <- plot_genes_branched_heatmap2(mycds_sub_beam, branch_point = 1,
                                   num_clusters = 3, cores = 10,
                                   use_gene_short_name = T, show_rownames = TRUE)
visCluster(object = df,plot.type = "heatmap", show_row_names = TRUE)






























