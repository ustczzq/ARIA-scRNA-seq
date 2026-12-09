library(Seurat)
library(dplyr)
library(clusterProfiler)
library(GSVA)
library(BiocParallel)

sce_CD8 <- readRDS("sce_CD8.rds")
sce_CD8$group <- factor(sce_CD8$group, levels = c("Baseline_ARIA","ARIA","Remission","Baseline_nonARIA","nonARIA"))

#1.GO BP(C5)
gobp_gmt <- read.gmt("c5.go.bp.v2026.1.Hs.symbols.gmt")
human_bp_clean <- gobp_gmt %>%
  rename(gs_name = term, gene_symbol = gene) %>%
  mutate(
    species_name = "Homo sapiens",
    gene_symbol = toupper(gene_symbol)
  ) %>%
  ungroup()
#2.BioCarta
biocarta_gmt <- read.gmt("c2.cp.biocarta.v2026.1.Hs.symbols.gmt")
human_biocarta_clean <- biocarta_gmt %>%
  rename(gs_name = term, gene_symbol = gene) %>%
  mutate(
    species_name = "Homo sapiens",
    gene_symbol = toupper(gene_symbol)
  ) %>%
  ungroup()
#3.KEGG Medicus
kegg_medicus_gmt <- read.gmt("c2.cp.kegg_medicus.v2026.1.Hs.symbols.gmt")
human_kegg_clean <- kegg_medicus_gmt %>%
  rename(gs_name = term, gene_symbol = gene) %>%
  mutate(
    species_name = "Homo sapiens",
    gene_symbol = toupper(gene_symbol)
  ) %>%
  ungroup()
#4.PID
pid_gmt <- read.gmt("c2.cp.pid.v2026.1.Hs.symbols.gmt")
human_pid_clean <- pid_gmt %>%
  rename(gs_name = term, gene_symbol = gene) %>%
  mutate(
    species_name = "Homo sapiens",
    gene_symbol = toupper(gene_symbol)
  ) %>%
  ungroup()
#5.Reactome
reactome_gmt <- read.gmt("c2.cp.reactome.v2026.1.Hs.symbols.gmt")
human_reactome_clean <- reactome_gmt %>%
  rename(gs_name = term, gene_symbol = gene) %>%
  mutate(
    species_name = "Homo sapiens",
    gene_symbol = toupper(gene_symbol)
  ) %>%
  ungroup()
#6.WikiPathways
wikipathways_gmt <- read.gmt("c2.cp.wikipathways.v2026.1.Hs.symbols.gmt")
human_wikipathways_clean <- wikipathways_gmt %>%
  rename(gs_name = term, gene_symbol = gene) %>%
  mutate(
    species_name = "Homo sapiens",
    gene_symbol = toupper(gene_symbol)
  ) %>%
  ungroup()
#7.Hallmark
hallmark_gmt <- read.gmt("h.all.v2026.1.Hs.symbols.gmt")
human_hallmark_clean <- hallmark_gmt %>%
  rename(gs_name = term, gene_symbol = gene) %>%
  mutate(
    species_name = "Homo sapiens",
    gene_symbol = toupper(gene_symbol)
  ) %>%
  ungroup()

human_combined_clean <- bind_rows(
  human_bp_clean,
  human_biocarta_clean,
  human_kegg_clean,
  human_pid_clean,
  human_reactome_clean,
  human_wikipathways_clean,
  human_hallmark_clean
)
combined_genesets <- split(human_combined_clean$gene_symbol, human_combined_clean$gs_name)

Idents(sce_CD8) <- sce_CD8$group
expr <- AverageExpression(sce_CD8, assays = "RNA", slot = "data")[[1]]
expr <- expr[rowSums(expr)>0,]
expr <- as.matrix(expr)
head(expr)

set.seed(1025)
gpar <- gsvaParam(
  exprData = expr,
  geneSets = combined_genesets,
  kcdf = "Gaussian",
  minSize = 3,
  maxSize = 5000
)

gsva.res <- gsva(gpar, BPPARAM = MulticoreParam(workers = 5, progressbar = TRUE))
gsva.df <- data.frame(Genesets=rownames(gsva.res), gsva.res, check.names = F)








