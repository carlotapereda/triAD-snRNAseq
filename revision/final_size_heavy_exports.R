#!/usr/bin/env Rscript
# Load Emouse.rds ONCE and export the small tables needed to redraw these review panels at final
# printed size (plotting is done by figures/final_size_heavy_panels.R, which never loads the object):
#   SupFig1d canonical marker dot plot      -> dotplot_canonical_markers.rds (Seurat DotPlot()$data)
#   SupFig1l UMAP coloured by sample        -> umap_by_sample.rds
#   SupFig1o PCA elbow                      -> pca_stdev.rds
#   SupFig4c high-confidence oli violin     -> oli_violin_expr.rds (per-nucleus log-normalized expr)
#   SupFig4d Fig 4c genes across cell types -> dotplot_fig4c_genes.rds (Seurat DotPlot()$data)
#   SupFig4e Fig 4c genes vs ambient        -> oli_fig4c_pct_expr.csv
# Definitions copy revision/QC_validation.Rmd, revision/subtype_and_oligo_validation.R and
# review_figures_redo.R exactly (same marker lists, same high-confidence-oli rule).
# Run headless from the repo root:  Rscript revision/final_size_heavy_exports.R

mem.maxVSize(vsize = 60000)
options(future.globals.maxSize = 1e11)
suppressPackageStartupMessages({ library(Seurat); library(dplyr); library(tidyr) })
msg <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
OUT <- "results/figures/final_size_inputs"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
t0 <- Sys.time()

msg("reading Emouse.rds ...")
obj <- readRDS("data/processed/Emouse.rds")
DefaultAssay(obj) <- "RNA"
if ("SCT" %in% Assays(obj)) obj[["SCT"]] <- NULL
gc()
if (identical(GetAssayData(obj, "RNA", "data"), GetAssayData(obj, "RNA", "counts"))) {
  msg("normalizing RNA ..."); obj <- NormalizeData(obj, verbose = FALSE)
}
gc()
have <- function(g) g[g %in% rownames(obj)]

## ---- PCA stdev (SupFig1o) -------------------------------------------------
saveRDS(Stdev(obj, reduction = "pca"), file.path(OUT, "pca_stdev.rds")); msg("pca_stdev")

## ---- UMAP by sample (SupFig1l) --------------------------------------------
um <- Embeddings(obj, "umap")
saveRDS(data.frame(UMAP_1 = um[, 1], UMAP_2 = um[, 2], orig.ident = obj$orig.ident,
                   row.names = colnames(obj)), file.path(OUT, "umap_by_sample.rds"))
rm(um); msg("umap_by_sample")

## ---- canonical marker dot plot (SupFig1d; QC_validation.Rmd annot_dotplot) -
markers <- list(
  Excitatory  = c("Snap25", "Slc17a7", "Rbfox3"),
  Inhibitory  = c("Gad1", "Gad2"),
  Astrocyte   = c("Aqp4", "Gfap", "Slc1a3"),
  Oligo       = c("Plp1", "Mbp", "Mog"),
  OPC         = c("Pdgfra", "Olig1", "Olig2"),
  Microglia   = c("Csf1r", "Ctss", "Tmem119", "P2ry12", "Cx3cr1"),
  Macrophage  = c("Mrc1", "Lyve1", "Cd163", "Ms4a7"),
  Monocyte    = c("Ly6c2", "Ccr2"),
  Endothelial = c("Cldn5", "Flt1", "Pecam1"),
  Mural       = c("Pdgfrb", "Rgs5", "Kcnj8", "Acta2"))
Idents(obj) <- "celltype"
keep_ct <- setdiff(levels(factor(obj$celltype)), c("negative", "hybrid"))
d1 <- DotPlot(obj, features = markers, idents = keep_ct, cluster.idents = TRUE)
saveRDS(d1$data, file.path(OUT, "dotplot_canonical_markers.rds")); rm(d1); gc(); msg("dotplot 1d")

## ---- Fig 4c genes across cell types (SupFig4d; oli_identity_dotplot) --------
fig4c <- have(c("Syt1","Snap25","Rims1","Erc2","Ppfia2","Cntnap2","Adgrl3","Gabrb3","Gabrb1",
                "Nbea","Kcnma1","Cacna1e","Cacnb2","Slc8a1","Grm5","Kalrn","Negr1","Lrrc7",
                "Ctnnd2","Epha5","Epha6","Lrfn5","Dlgap2","Plcb1","Pde4d","Ryr2","Robo1","Slit3",
                "Dock4","Nav3","Dcc","Dpp6","Kctd16","Hs6st3","Lingo2"))
d4 <- DotPlot(obj, features = fig4c, group.by = "celltype", idents = keep_ct)
saveRDS(d4$data, file.path(OUT, "dotplot_fig4c_genes.rds")); rm(d4); gc(); msg("dotplot 4d")

## ---- high-confidence oligodendrocytes (same rule as review_figures_redo.R) ---
oli_markers <- have(c("Plp1", "Mbp", "Mog", "Mobp", "Cnp"))
neu_markers <- have(c("Snap25", "Syt1", "Rbfox3", "Meg3"))
obj <- AddModuleScore(obj, list(oli_markers), name = "oliScore", assay = "RNA")
obj <- AddModuleScore(obj, list(neu_markers), name = "neuScore", assay = "RNA")
md  <- obj@meta.data
oli_cells <- rownames(md)[md$celltype == "oli"]
oli_thr   <- quantile(md[oli_cells, "oliScore1"], 2/3)
neu_med   <- median(md[oli_cells, "neuScore1"])
hi_oli    <- oli_cells[md[oli_cells, "oliScore1"] >= oli_thr & md[oli_cells, "neuScore1"] < neu_med]
ex_cells  <- rownames(md)[md$celltype == "ex.neu"]
in_cells  <- rownames(md)[md$celltype == "in.neu"]
msg(sprintf("ex.neu %d | in.neu %d | oli %d | hi-conf oli %d",
            length(ex_cells), length(in_cells), length(oli_cells), length(hi_oli)))

## SupFig4c violin: per-nucleus expression of 8 genes in ex/in/oli nuclei
genesA <- c(have(c("Plp1", "Slc8a1", "Nbea", "Robo1")), have(c("Syt1", "Snap25", "Gabrb3", "Grm5")))
cellsA <- c(ex_cells, in_cells, oli_cells)
exA <- as.data.frame(t(as.matrix(GetAssayData(obj, "RNA", "data")[genesA, cellsA, drop = FALSE])))
exA$celltype <- md[cellsA, "celltype"]
exA$hi_conf  <- rownames(exA) %in% hi_oli
saveRDS(exA, file.path(OUT, "oli_violin_expr.rds")); rm(exA); gc(); msg("oli violin expr")

## SupFig4e: % nuclei with >0 counts (same as subtype_and_oligo_validation.R)
pct_expr <- function(cells, genes) {
  m <- GetAssayData(obj, "RNA", "counts")[genes, cells, drop = FALSE]; Matrix::rowMeans(m > 0) * 100 }
pe <- data.frame(gene = fig4c, hi_conf_oli = pct_expr(hi_oli, fig4c),
                 all_oli = pct_expr(oli_cells, fig4c), ex_neu = pct_expr(ex_cells, fig4c))
write.csv(pe, file.path(OUT, "oli_fig4c_pct_expr.csv"), row.names = FALSE); msg("pct expr")

msg("DONE in", round(difftime(Sys.time(), t0, units = "mins"), 1), "min")
