# Final-size versions of the Extended Data Fig. 1 UMAP panels:
#   SupFig1b_{hippocampus_cell_type,sex,age,genotype}   (88 x 55 mm each)
#   (SupFig1c_{hAPOE,Apoe} are drawn by supfig1c_apoe_shared_scale_final.R, on a shared scale)
#   SupFig1a_markers_combined (12 marker FeaturePlots, 4 x 3 grid, 180 x 96 mm; rebuilt from the
#   exported expression values instead of pasting the per-gene PNGs as supfig1a_assemble.R did)
# Same data, colours and encodings as supfig1_panels.R / supfig1a_assemble.R; only size, fonts and
# layout change. Point layers are rasterized (ggrastr, 600 dpi) so the PDFs stay small.
# Inputs: results/figures/{umap_embeddings,cell_metadata,marker_expression}.rds
# Run from the repo root:  Rscript --vanilla figures/supfig1_panels_final.R

suppressPackageStartupMessages({ library(ggplot2); library(ggrastr); library(patchwork) })
source("figures/figstyle.R")

emb  <- readRDS("results/figures/umap_embeddings.rds")
meta <- readRDS("results/figures/cell_metadata.rds")
expr <- readRDS("results/figures/marker_expression.rds")
stopifnot(identical(emb$barcode, expr$barcode))
meta <- meta[emb$barcode, ]
base <- data.frame(UMAP_1 = emb$UMAP_1, UMAP_2 = emb$UMAP_2)

PT <- 0.02   # point size at final size
theme_umap <- theme_pub() +
  theme(plot.title = element_text(size = 7, face = "bold", hjust = 0.5),
        legend.key.size = unit(2.6, "mm"), legend.margin = margin(0, 0, 0, 0),
        legend.box.spacing = unit(1, "mm"))
pts <- function(...) rasterise(geom_point(size = PT, shape = 16, ...), dpi = 600, dev = "ragg")

## ---- feature plots (lightgrey -> blue, positive cells drawn on top) ---------------------
feature_panel <- function(gene, col, title_theme = NULL) {
  d <- cbind(base, e = expr[[col]]); d <- d[order(d$e), ]
  ggplot(d, aes(UMAP_1, UMAP_2, color = e)) + pts() +
    scale_color_gradient(low = "lightgrey", high = "blue", name = NULL) +
    guides(color = guide_colourbar(barwidth = unit(1.5, "mm"), barheight = unit(12, "mm"))) +
    labs(title = gene) + theme_umap
}
# SupFig1c_{hAPOE,Apoe} moved to supfig1c_apoe_shared_scale_final.R (2026-11-17): the two panels
# now share one colour scale; drawing them here with independent scales would undo that.

## ---- categorical UMAPs --------------------------------------------------------------------
cat_panel <- function(values, cols, title, keep = names(cols), label = FALSE) {
  d <- cbind(base, v = as.character(values)); d <- d[d$v %in% keep, ]
  d$v <- factor(d$v, levels = keep)
  set.seed(1); d <- d[sample(nrow(d)), ]
  p <- ggplot(d, aes(UMAP_1, UMAP_2, color = v)) + pts() +
    scale_color_manual(values = cols, name = NULL, drop = FALSE) +
    guides(color = guide_legend(override.aes = list(size = 1.8))) +
    labs(title = title) + theme_umap
  if (label) {
    cent <- aggregate(cbind(UMAP_1, UMAP_2) ~ v, d, median)
    # labels at the same cluster medians, nudged apart by ggrepel so none overlap or clip
    p <- p + ggrepel::geom_text_repel(
      data = cent, aes(UMAP_1, UMAP_2, label = v), inherit.aes = FALSE,
      size = 6 / .pt, fontface = "bold", family = "Arial", point.size = NA,
      min.segment.length = Inf, box.padding = 0.1, seed = 1, xlim = c(NA, NA))
  }
  p
}
ct_cols <- c(Astrocytes = "#EE8866", CA1.Pyramids = "#AAAA00", CA3.Pyramids = "#BBCC33",
             Choroid.Plexus = "#EEDD88", Dentate.Gyrus = "#44BB99", Interneurons = "#99DDFF",
             Microglia = "#B2182B", Oligodendrocyte.Precursor = "#FFAABB",
             Oligodendrocytes = "#9970AB", Subiculum = "#77AADD")
save_pub(cat_panel(meta$hippocampus_cell_type, ct_cols, "hippocampus_cell_type", label = TRUE),
         "SupFig1b_hippocampus_cell_type", HALF, 55)
save_pub(cat_panel(meta$age, c("06Mo" = "#666666", "12Mo" = "#FEC44F", "18Mo" = "#D95F0E"), "age"),
         "SupFig1b_age", HALF, 55)
save_pub(cat_panel(meta$sex, c(Female = "#AF8DC3", Male = "#A8D9A4"), "sex"), "SupFig1b_sex",
         HALF, 55)
save_pub(cat_panel(meta$genotype, c(E33 = "#FB9A99", E44 = "#4292C6"), "genotype"),
         "SupFig1b_genotype", HALF, 55)

## ---- SupFig1a: 12 marker FeaturePlots, cell type (bold) above gene name -------------------
panels <- list(
  c("Microglia", "Csf1r"), c("Astrocytes", "Slc1a2"), c("Oligodendrocytes", "Mbp"),
  c("Oligodendrocyte Precursor", "Vcan"), c("CA3 Pyramids", "Trhde"), c("CA1 Pyramids", "Man1a"),
  c("Dentate Gyrus", "Dgkh"), c("Interneurons", "Grik1"), c("Choroid Plexus", "Col9a3"),
  c("Subiculum", "Tshz2"), c("Ex.Neu", "Camk2a"), c("In.Neu", "Gad2"))
grid_plots <- lapply(panels, function(x) {
  feature_panel(x[2], x[2]) +
    labs(title = x[1], subtitle = x[2]) +
    theme(plot.subtitle = element_text(size = 6, face = "plain", hjust = 0.5,
                                       margin = margin(b = 1)),
          plot.title = element_text(size = 7, face = "bold", hjust = 0.5, margin = margin(b = 0.5)),
          axis.title = element_text(size = 5), axis.text = element_text(size = 5),
          legend.text = element_text(size = 5),
          plot.margin = margin(1, 3, 1, 1))
})
pa <- wrap_plots(grid_plots, ncol = 4)
save_pub(pa, "SupFig1a_markers_combined", FULL, 96)
