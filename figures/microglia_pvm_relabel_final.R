#!/usr/bin/env Rscript
# Final-size (180 x 76 mm) version of Extended Data Fig. 1f (myeloid subclusters, PVM labelled).
# Same object, PVM selection rule, labels, colours and DotPlot as microglia_pvm_relabel.R; only size,
# fonts and layout change (6 pt text, 7 pt titles, dot radius range 0-3 mm instead of 0-6, UMAP
# point layer rasterized). Writes nothing to results/csv or results/figures.
# Input : results/figures/microglia_subcluster.rds (135 MB; the 19 GB Emouse.rds is NOT loaded)
# Output: manuscript/figures/figures_reviews/final_size/SupFig1f_microglia_subclusters.{pdf,png}
# Run from the repo root:  Rscript --vanilla figures/microglia_pvm_relabel_final.R

suppressPackageStartupMessages({
  library(Seurat); library(ggplot2); library(patchwork); library(dplyr); library(tidyr)
  library(ggrastr)
})
source("figures/figstyle.R")

mic <- readRDS("results/figures/microglia_subcluster.rds")

hom_markers <- c("P2ry12", "Tmem119", "Cx3cr1", "Csf1r")
pvm_markers <- c("Mrc1", "Lyve1", "Cd163", "Ms4a7")
mono_markers <- c("Ly6c2", "Ccr2")
genes <- c(hom_markers, pvm_markers, mono_markers)
genes <- genes[genes %in% rownames(mic)]

## ---- identify the PVM subcluster from marker evidence (unchanged rule) ----------------
pct <- DotPlot(mic, features = genes)$data |>
  select(cluster = id, gene = features.plot, pct = pct.exp) |>
  pivot_wider(names_from = gene, values_from = pct)
pvm_score <- rowMeans(pct[, intersect(pvm_markers, names(pct))], na.rm = TRUE)
cand <- which(pct$Mrc1 > 20)
stopifnot(length(cand) > 0)
pvm_cl <- as.character(pct$cluster[cand[which.max(pvm_score[cand])]])
cat("PVM subcluster:", pvm_cl, "\n")

mic$myeloid_label <- ifelse(as.character(Idents(mic)) == pvm_cl,
                            "Perivascular macrophage", "Microglia")
mic$subcluster_labeled <- ifelse(as.character(Idents(mic)) == pvm_cl,
                                 paste0(pvm_cl, " (PVM)"), as.character(Idents(mic)))

## ---- panel A: UMAP ---------------------------------------------------------------------
umap <- as.data.frame(Embeddings(mic, "umap")); names(umap) <- c("UMAP_1", "UMAP_2")
umap$class <- factor(mic$myeloid_label, levels = c("Microglia", "Perivascular macrophage"))
umap$cluster <- as.character(Idents(mic))
cent <- umap |> group_by(cluster) |>
  summarise(UMAP_1 = median(UMAP_1), UMAP_2 = median(UMAP_2), .groups = "drop")
pvm_cent <- cent[cent$cluster == pvm_cl, ]
pal <- c("Microglia" = "grey72", "Perivascular macrophage" = "#D6301D")

p1 <- ggplot(umap, aes(UMAP_1, UMAP_2, color = class)) +
  rasterise(geom_point(size = 0.1, alpha = 0.75), dpi = 600, dev = "ragg") +
  geom_text(data = cent, aes(x = UMAP_1, y = UMAP_2, label = cluster),
            color = "black", size = 6 / .pt, fontface = "bold", family = "Arial",
            inherit.aes = FALSE) +
  annotate("text", x = pvm_cent$UMAP_1, y = pvm_cent$UMAP_2 - 1.9,
           label = "PVM", color = "#D6301D", fontface = "bold", size = 7 / .pt, family = "Arial") +
  scale_color_manual(values = pal, name = NULL) +
  guides(color = guide_legend(override.aes = list(size = 1.8, alpha = 1))) +
  labs(title = "Myeloid subclusters", x = "UMAP 1", y = "UMAP 2") +
  theme_pub() +
  theme(legend.position = "bottom", plot.title = element_text(size = 7, face = "bold"),
        legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1, "mm"))

## ---- panel B: dot plot, PVM row labeled -------------------------------------------------
ord <- as.character(sort(as.numeric(levels(factor(
  gsub(" \\(PVM\\)", "", mic$subcluster_labeled))))))
ord <- ifelse(ord == pvm_cl, paste0(pvm_cl, " (PVM)"), ord)
Idents(mic) <- factor(mic$subcluster_labeled, levels = ord)
is_pvm <- levels(Idents(mic)) == paste0(pvm_cl, " (PVM)")

p2 <- DotPlot(mic, features = genes, dot.scale = 3) + RotatedAxis() +
  labs(x = NULL, y = "Myeloid subcluster",
       title = "Homeostatic microglia vs PVM vs monocyte markers") +
  theme(text = element_text(size = 6, family = "Arial"),
        plot.title = element_text(face = "bold", size = 7, hjust = 0),
        axis.title = element_text(size = 6),
        axis.text.x = element_text(size = 6, angle = 45, hjust = 1, vjust = 1),
        axis.text.y = element_text(size = 6, face = ifelse(is_pvm, "bold", "plain"),
                                   color = ifelse(is_pvm, "#D6301D", "black")),
        axis.line = element_line(linewidth = LW), axis.ticks = element_line(linewidth = LW),
        legend.title = element_text(size = 6), legend.text = element_text(size = 6),
        legend.key.size = unit(2.5, "mm"), legend.spacing.y = unit(1, "mm"),
        plot.margin = margin(2, 2, 2, 2))
p2 <- p2 + guides(color = guide_colourbar(title = "Average Expression",
                                          barwidth = unit(2, "mm"), barheight = unit(10, "mm")))

p <- (free(p1) | p2) + plot_layout(widths = c(1, 1.15))   # free(): UMAP axis title not aligned to the rotated gene labels
save_pub(p, "SupFig1f_microglia_subclusters", FULL, 76)
