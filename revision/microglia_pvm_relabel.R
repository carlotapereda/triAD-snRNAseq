#!/usr/bin/env Rscript
# Label the perivascular-macrophage (PVM) subset within the myeloid compartment.
#
# Input : results/figures/microglia_subcluster.rds   (written by subtype_and_oligo_validation.R)
# Output: results/figures/microglia_subcluster_labeled-1.png
#         manuscript/figures/figures_reviews/SuppFig1f_microglia_subclusters.png
#         results/csv/myeloid_subcluster_marker_pct.csv
#         results/csv/myeloid_pvm_cell_labels.csv   (barcode -> label, to apply to Emouse.rds)
#
# The PVM subcluster is chosen by marker evidence, not hard-coded: the subcluster with the
# highest mean percent-expression of Mrc1/Cd163/Ms4a7/Lyve1 that also exceeds 20% for Mrc1.
#
# Run headless from the repo root:  Rscript revision/microglia_pvm_relabel.R

mem.maxVSize(vsize = 60000)

suppressPackageStartupMessages({
  library(Seurat); library(ggplot2); library(patchwork); library(dplyr); library(tidyr)
})

FIG <- "results/figures/"
CSV <- "results/csv/"
REV <- "manuscript/figures/figures_reviews/"
for (d in c(FIG, CSV, REV)) dir.create(d, showWarnings = FALSE, recursive = TRUE)

msg <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")

msg("reading microglia subcluster object ...")
mic <- readRDS(file.path(FIG, "microglia_subcluster.rds"))
msg("cells:", ncol(mic), "| subclusters:", nlevels(Idents(mic)))

hom_markers <- c("P2ry12", "Tmem119", "Cx3cr1", "Csf1r")
pvm_markers <- c("Mrc1", "Lyve1", "Cd163", "Ms4a7")
mono_markers <- c("Ly6c2", "Ccr2")
genes <- c(hom_markers, pvm_markers, mono_markers)
genes <- genes[genes %in% rownames(mic)]

## ---- identify the PVM subcluster from marker evidence --------------------
pct <- DotPlot(mic, features = genes)$data |>
  select(cluster = id, gene = features.plot, pct = pct.exp) |>
  pivot_wider(names_from = gene, values_from = pct)

pvm_score <- rowMeans(pct[, intersect(pvm_markers, names(pct))], na.rm = TRUE)
cand <- which(pct$Mrc1 > 20)
stopifnot("no subcluster exceeds 20% Mrc1; inspect manually" = length(cand) > 0)
pvm_cl <- as.character(pct$cluster[cand[which.max(pvm_score[cand])]])
msg("PVM subcluster identified:", pvm_cl,
    sprintf("(Mrc1 %.1f%%, Cd163 %.1f%%, Ms4a7 %.1f%%, n = %d cells)",
            pct$Mrc1[pct$cluster == pvm_cl], pct$Cd163[pct$cluster == pvm_cl],
            pct$Ms4a7[pct$cluster == pvm_cl], sum(Idents(mic) == pvm_cl)))

write.csv(cbind(cluster = pct$cluster, round(pct[, -1], 2)),
          file.path(CSV, "myeloid_subcluster_marker_pct.csv"), row.names = FALSE)

## ---- attach the label ----------------------------------------------------
mic$myeloid_label <- ifelse(as.character(Idents(mic)) == pvm_cl,
                            "Perivascular macrophage", "Microglia")
mic$subcluster_labeled <- ifelse(as.character(Idents(mic)) == pvm_cl,
                                 paste0(pvm_cl, " (PVM)"), as.character(Idents(mic)))

write.csv(data.frame(cell = colnames(mic),
                     myeloid_subcluster = as.character(Idents(mic)),
                     myeloid_label = mic$myeloid_label),
          file.path(CSV, "myeloid_pvm_cell_labels.csv"), row.names = FALSE)

n_pvm <- sum(mic$myeloid_label == "Perivascular macrophage")
msg(sprintf("PVM: %d of %d myeloid nuclei (%.1f%%)", n_pvm, ncol(mic), 100 * n_pvm / ncol(mic)))

## ---- panel A: UMAP, colored by class, subclusters numbered ---------------
umap <- as.data.frame(Embeddings(mic, "umap"))
names(umap) <- c("UMAP_1", "UMAP_2")
umap$class <- factor(mic$myeloid_label, levels = c("Microglia", "Perivascular macrophage"))
umap$cluster <- as.character(Idents(mic))

cent <- umap |> group_by(cluster) |>
  summarise(UMAP_1 = median(UMAP_1), UMAP_2 = median(UMAP_2), .groups = "drop")
pvm_cent <- cent[cent$cluster == pvm_cl, ]

pal <- c("Microglia" = "grey72", "Perivascular macrophage" = "#D6301D")

p1 <- ggplot(umap, aes(UMAP_1, UMAP_2, color = class)) +
  geom_point(size = 0.25, alpha = 0.75) +
  geom_text(data = cent, aes(x = UMAP_1, y = UMAP_2, label = cluster),
            color = "black", size = 3.4, fontface = "bold", inherit.aes = FALSE) +
  annotate("text", x = pvm_cent$UMAP_1, y = pvm_cent$UMAP_2 - 1.9,
           label = "PVM", color = "#D6301D", fontface = "bold", size = 4.2) +
  scale_color_manual(values = pal, name = NULL) +
  guides(color = guide_legend(override.aes = list(size = 3, alpha = 1))) +
  labs(title = "Myeloid subclusters", x = "UMAP 1", y = "UMAP 2") +
  theme_classic(base_size = 12) +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold"))

## ---- panel B: dot plot, PVM row labeled ----------------------------------
# keep the original numeric subcluster order, with the PVM row named
ord <- as.character(sort(as.numeric(levels(factor(
  gsub(" \\(PVM\\)", "", mic$subcluster_labeled))))))
ord <- ifelse(ord == pvm_cl, paste0(pvm_cl, " (PVM)"), ord)
Idents(mic) <- factor(mic$subcluster_labeled, levels = ord)

p2 <- DotPlot(mic, features = genes) + RotatedAxis() +
  labs(x = NULL, y = "Myeloid subcluster",
       title = "Homeostatic microglia vs PVM vs monocyte markers") +
  theme(plot.title = element_text(face = "bold", size = 12),
        axis.text.y = element_text(
          face = ifelse(levels(Idents(mic)) == paste0(pvm_cl, " (PVM)"), "bold", "plain"),
          color = ifelse(levels(Idents(mic)) == paste0(pvm_cl, " (PVM)"), "#D6301D", "black")))

p <- (p1 | p2) + plot_layout(widths = c(1, 1.15))
ggsave(file.path(FIG, "microglia_subcluster_labeled-1.png"), p,
       width = 13, height = 5.5, dpi = 300)
ggsave(file.path(REV, "SuppFig1f_microglia_subclusters.png"), p,
       width = 13, height = 5.5, dpi = 300)
msg("saved SuppFig1f_microglia_subclusters.png")
msg("done")
