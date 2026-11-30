# Extended Data Fig. 1c, final size: human APOE transgene (hAPOE) and mouse Apoe FeaturePlots on ONE
# shared colour scale (0 to the maximum of both genes, 3.40 in SCT-normalized units).
# Decision CPS 2026-11-17, after Yadong Huang noted that mouse Apoe looked as high as hAPOE: the two
# panels used to be scaled independently (Apoe topped out at 1.9, hAPOE at 3.4), which made Apoe look
# brighter than it is. On the shared scale the hAPOE panel is unchanged (byte-identical PNG) and the
# Apoe panel is dimmer. Same data, colours, size and theme as before; replaces the 1c lines that
# used to live in supfig1_panels_final.R.
# Inputs:  results/figures/{umap_embeddings,marker_expression}.rds
# Outputs: manuscript/figures/figures_reviews/final_size/SupFig1c_{hAPOE,Apoe}.{pdf,png} (88 x 55 mm)
# Run from the repo root:  Rscript --vanilla figures/supfig1c_apoe_shared_scale_final.R

suppressPackageStartupMessages({ library(ggplot2); library(ggrastr) })
source("figures/figstyle.R")

emb  <- readRDS("results/figures/umap_embeddings.rds")
expr <- readRDS("results/figures/marker_expression.rds")
stopifnot(identical(emb$barcode, expr$barcode))
base <- data.frame(UMAP_1 = emb$UMAP_1, UMAP_2 = emb$UMAP_2)

PT <- 0.02   # point size at final size
theme_umap <- theme_pub() +
  theme(plot.title = element_text(size = 7, face = "bold", hjust = 0.5),
        legend.key.size = unit(2.6, "mm"), legend.margin = margin(0, 0, 0, 0),
        legend.box.spacing = unit(1, "mm"))
pts <- function(...) rasterise(geom_point(size = PT, shape = 16, ...), dpi = 600, dev = "ragg")

LIM <- c(0, max(expr$hapoE.transgene, expr$Apoe))
message(sprintf("shared colour scale: %.3f to %.3f", LIM[1], LIM[2]))

feature_panel <- function(gene, col) {
  d <- cbind(base, e = expr[[col]]); d <- d[order(d$e), ]
  ggplot(d, aes(UMAP_1, UMAP_2, color = e)) + pts() +
    scale_color_gradient(low = "lightgrey", high = "blue", name = NULL, limits = LIM) +
    guides(color = guide_colourbar(barwidth = unit(1.5, "mm"), barheight = unit(12, "mm"))) +
    labs(title = gene) + theme_umap
}
save_pub(feature_panel("hAPOE", "hapoE.transgene"), "SupFig1c_hAPOE", HALF, 55)
save_pub(feature_panel("Apoe", "Apoe"), "SupFig1c_Apoe", HALF, 55)
