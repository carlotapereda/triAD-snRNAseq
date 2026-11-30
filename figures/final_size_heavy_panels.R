#!/usr/bin/env Rscript
# Redraw review panels at FINAL printed size (Arial, 6 pt text, 7 pt titles) from small exports.
# Never loads Emouse.rds. Inputs:
#   results/figures/final_size_inputs/*   (written by revision/final_size_heavy_exports.R)
#   results/figures/lisi_values_all_nuclei.rds, ilisi_null_all_nuclei.rds  (QC_validation.Rmd caches)
#   results/figures/resolution_sweep_labels.rds                           (resolution sweep)
# Same data, encodings and colours as the originals (QC_validation.Rmd, umap_and_elbow.R,
# stability_fig_from_labels.R, subtype_and_oligo_validation.R, review_figures_redo.R); only size,
# font sizes and layout change.
# Run from the repo root with the global library (ggrastr lives there):
#   Rscript --vanilla figures/final_size_heavy_panels.R [panel ...]   (no args = all panels)

suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(tidyr); library(patchwork) })
source("figures/figstyle.R")
# cairo_pdf cannot load on this Mac (no XQuartz), so figstyle's save_pub() fails on the PDF.
# Local override: identical sizes/paths, PDF via the Quartz device (embeds Arial), PNG via ragg.
save_pub <- function(p, name, w_mm, h_mm) {
  dir.create(FIG_OUT, showWarnings = FALSE, recursive = TRUE)
  qpdf <- function(filename, width, height, ...)
    grDevices::quartz(type = "pdf", file = filename, width = width, height = height, family = "Arial")
  ggsave(file.path(FIG_OUT, paste0(name, ".pdf")), p, width = w_mm, height = h_mm, units = "mm",
         device = qpdf)
  ggsave(file.path(FIG_OUT, paste0(name, ".png")), p, width = w_mm, height = h_mm, units = "mm",
         dpi = 600, bg = "white", device = ragg::agg_png)
  message(sprintf("saved %s  %d x %d mm", name, round(w_mm), round(h_mm)))
}
IN  <- "results/figures/final_size_inputs"
FIG <- "results/figures"
has_rast <- requireNamespace("ggrastr", quietly = TRUE)
args <- commandArgs(trailingOnly = TRUE)
want <- function(x) length(args) == 0 || x %in% args
TXT <- 6 / .pt                       # 6 pt for geom_text / annotate

## Seurat DotPlot look (lightgrey -> blue, scale_radius, avg.exp.scaled clipped at +-2.5)
dot_layers <- function(max_size) list(
  geom_point(aes(size = pct.exp, colour = avg.exp.scaled)),
  scale_colour_gradient(low = "lightgrey", high = "blue", name = "Average\nexpression"),
  scale_radius(range = c(0, max_size), name = "Percent\nexpressed"))

## ---------------------------------------------------------------------------
## SupFig1d canonical marker dot plot (180 x 72)
## ---------------------------------------------------------------------------
if (want("1d")) {
  d <- readRDS(file.path(IN, "dotplot_canonical_markers.rds"))
  p <- ggplot(d, aes(features.plot, id)) + dot_layers(2.6) +
    facet_grid(~ feature.groups, scales = "free_x", space = "free_x") +
    labs(x = NULL, y = NULL) + theme_pub() +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
          strip.background = element_blank(), strip.text = element_text(size = 6),
          panel.spacing.x = unit(0.8, "mm"),
          legend.position = "right", legend.box = "vertical",
          legend.key.height = unit(2.2, "mm"), legend.key.width = unit(2.2, "mm"),
          legend.margin = margin(0, 0, 0, 0), legend.spacing.y = unit(1, "mm")) +
    guides(size = guide_legend(order = 1), colour = guide_colourbar(order = 2,
             barheight = unit(10, "mm"), barwidth = unit(2, "mm")))
  save_pub(p, "SupFig1d_canonical_marker_dotplot", FULL, 72)
}

## ---------------------------------------------------------------------------
## iLISI panels (cached LISI values; QC_validation.Rmd chunks ilisi_boxplot / ilisi_null_compare)
## ---------------------------------------------------------------------------
if (want("1i") || want("1k")) {
  ldat <- readRDS(file.path(FIG, "lisi_values_all_nuclei.rds"))
  iLISI_null <- readRDS(file.path(FIG, "ilisi_null_all_nuclei.rds"))
  null_ceil <- median(iLISI_null)
}
if (want("1i")) {
  cdat <- rbind(data.frame(group = "observed", iLISI = ldat$iLISI),
                data.frame(group = "shuffled null", iLISI = iLISI_null))
  p <- ggplot(cdat, aes(group, iLISI, fill = group)) +
    geom_violin(trim = FALSE, alpha = 0.6, linewidth = LW) +
    geom_boxplot(width = 0.15, outlier.shape = NA, linewidth = LW) +
    geom_hline(yintercept = 1, linetype = "dotted", linewidth = LW) +
    annotate("text", x = 0.55, y = 1.9, label = "floor = 1 (no mixing)", size = TXT, hjust = 0) +
    scale_fill_manual(values = c(observed = "#0072B2", `shuffled null` = "grey70"), guide = "none") +
    theme_pub() +
    theme(plot.subtitle = element_text(size = 6, hjust = 0, margin = margin(b = 2))) +
    labs(x = NULL, y = "iLISI (effective # samples)",
         title = "Observed mixing vs achievable ceiling",
         subtitle = sprintf("observed median %.1f = %.0f%% of shuffled ceiling %.1f\n(ideal 47 is unreachable)",
                            median(ldat$iLISI), 100 * median(ldat$iLISI) / null_ceil, null_ceil))
  save_pub(p, "SupFig1i_sample_mixing_iLISI_observed_vs_null", 76, 63)
}
if (want("1k")) {
  ldat$ct <- reorder(factor(ldat$celltype), ldat$iLISI, median)
  # outliers drawn as a separate (rasterised) layer: same 1.5 x IQR rule as geom_boxplot
  outl <- ldat |> group_by(ct) |>
    mutate(q1 = quantile(iLISI, 0.25), q3 = quantile(iLISI, 0.75), iqr = q3 - q1) |>
    filter(iLISI < q1 - 1.5 * iqr | iLISI > q3 + 1.5 * iqr) |> ungroup()
  opts <- geom_point(data = outl, aes(ct, iLISI), inherit.aes = FALSE,
                     shape = 16, size = 0.3, stroke = 0)
  if (has_rast) opts <- ggrastr::rasterise(opts, dpi = 600, dev = "ragg")
  pb <- ggplot(ldat, aes(ct, iLISI, fill = celltype)) + opts +
    geom_boxplot(outlier.shape = NA, linewidth = LW) +
    geom_hline(yintercept = null_ceil, linetype = "dashed", colour = "red", linewidth = LW) +
    coord_flip() + theme_pub() + theme(legend.position = "none",
      plot.subtitle = element_text(size = 6, hjust = 0, margin = margin(b = 2))) +
    labs(x = NULL, y = "iLISI (effective # samples)",
         title = "Sample mixing per cell type",
         subtitle = sprintf("red dashed = achievable ceiling (shuffled null = %.1f); floor = 1", null_ceil))
  save_pub(pb, "SupFig1k_sample_mixing_iLISI_per_cell_type", 103, 65)
}

## ---------------------------------------------------------------------------
## SupFig1l UMAP coloured by sample (93 x 70); DimPlot(group.by = "orig.ident") look
## ---------------------------------------------------------------------------
if (want("1l")) {
  u <- readRDS(file.path(IN, "umap_by_sample.rds"))
  u$orig.ident <- factor(u$orig.ident)
  pts <- geom_point(shape = 16, size = 0.1, stroke = 0)
  if (has_rast) pts <- ggrastr::rasterise(pts, dpi = 600, dev = "ragg")
  p <- ggplot(u, aes(UMAP_1, UMAP_2, colour = orig.ident)) + pts +
    scale_colour_manual(values = scales::hue_pal()(nlevels(u$orig.ident)), guide = "none") +
    theme_pub() +
    labs(title = "Sample overlay (no condition-specific island)")
  save_pub(p, "SupFig1l_UMAP_colored_by_sample", 93, 70)
}

## ---------------------------------------------------------------------------
## SupFig1n clustering-resolution stability (180 x 57)
## ---------------------------------------------------------------------------
if (want("1n")) {
  labs_ <- readRDS(file.path(FIG, "resolution_sweep_labels.rds"))
  r_names <- c("0.3" = "res_0.3", "0.5" = "res_0.5", "0.7" = "res_0.7", "1" = "res_1")
  ARI <- function(a, b) { tab <- table(a, b); n <- sum(tab); ci <- function(x) sum(choose(x, 2))
    idx <- ci(tab); a_i <- ci(rowSums(tab)); b_j <- ci(colSums(tab))
    ex <- a_i * b_j / choose(n, 2); mx <- (a_i + b_j) / 2; (idx - ex) / (mx - ex) }
  nestedness <- function(fine, coarse) { tab <- table(fine, coarse); s <- rowSums(tab)
    sum(apply(tab, 1, max) / s * s) / sum(s) }
  summ <- data.frame(resolution = factor(names(r_names), levels = names(r_names)),
                     n_clusters = sapply(r_names, function(c) length(unique(labs_[[c]]))))
  adj <- data.frame(
    pair = factor(c("0.3 -> 0.5", "0.5 -> 0.7", "0.7 -> 1.0"),
                  levels = c("0.3 -> 0.5", "0.5 -> 0.7", "0.7 -> 1.0")),
    ARI = c(ARI(labs_$res_0.3, labs_$res_0.5), ARI(labs_$res_0.5, labs_$res_0.7),
            ARI(labs_$res_0.7, labs_$res_1)),
    nestedness = c(nestedness(labs_$res_0.5, labs_$res_0.3), nestedness(labs_$res_0.7, labs_$res_0.5),
                   nestedness(labs_$res_1, labs_$res_0.7)))
  print(adj)
  thm <- theme_pub() + theme(panel.grid.major = element_line(colour = "grey92", linewidth = LW))
  p1 <- ggplot(summ, aes(resolution, n_clusters)) +
    geom_col(fill = "grey60", width = 0.7) +
    geom_text(aes(label = n_clusters), vjust = -0.4, size = TXT) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.12))) + thm +
    labs(x = "Louvain resolution", y = "# clusters", title = "Clusters per resolution")
  p2 <- ggplot(adj, aes(pair, ARI, group = 1)) + geom_line(linewidth = LW) + geom_point(size = 1.2) +
    ylim(0, 1) + thm +
    labs(x = NULL, y = "adjacent-resolution ARI", title = "Partition stability (ARI)")
  p3 <- ggplot(adj, aes(pair, nestedness, group = 1)) +
    geom_line(colour = "steelblue", linewidth = LW) + geom_point(size = 1.2, colour = "steelblue") +
    geom_text(aes(label = sprintf("%.2f", nestedness)), vjust = -1.2, size = TXT) + ylim(0, 1) + thm +
    labs(x = NULL, y = "nestedness (finer within coarser)",
         title = "Higher resolution subdivides, not reshuffles")
  p <- (p1 | p2 | p3) & theme(plot.margin = margin(2, 4, 2, 2))
  save_pub(p, "SupFig1n_clustering_resolution_stability", FULL, 57)
}

## ---------------------------------------------------------------------------
## SupFig1o PCA elbow (88 x 58)
## ---------------------------------------------------------------------------
if (want("1o")) {
  sd <- readRDS(file.path(IN, "pca_stdev.rds"))
  varexp <- sd^2 / sum(sd^2) * 100
  edf <- data.frame(PC = seq_along(sd), pct_var = varexp)
  p <- ggplot(edf, aes(PC, pct_var)) +
    geom_line(colour = "grey40", linewidth = LW) + geom_point(size = 0.7) +
    geom_vline(xintercept = 15, linetype = "dashed", colour = "firebrick", linewidth = LW) +
    annotate("text", x = 16, y = max(varexp) * 0.9, hjust = 0, colour = "firebrick",
             label = "15 PCs used", size = TXT) +
    theme_pub() + theme(panel.grid.major = element_line(colour = "grey92", linewidth = LW)) +
    labs(x = "principal component", y = "% variance explained",
         title = "PCA elbow: variance explained plateaus by ~15 PCs")
  save_pub(p, "SupFig1o_PCA_elbow_15PCs", HALF, 58)
}

## ---------------------------------------------------------------------------
## SupFig4c high-confidence oligodendrocyte violin (117 x 64); review_figures_redo.R Figure A
## ---------------------------------------------------------------------------
if (want("4c")) {
  ex <- readRDS(file.path(IN, "oli_violin_expr.rds"))
  genesA <- c("Plp1", "Slc8a1", "Nbea", "Robo1", "Syt1", "Snap25", "Gabrb3", "Grm5")
  genesA <- genesA[genesA %in% colnames(ex)]
  long <- function(sel, label) ex[sel, genesA] |> mutate(group = label) |>
    pivot_longer(all_of(genesA), names_to = "gene", values_to = "expr")
  dfA <- bind_rows(long(ex$celltype == "ex.neu", "ex.neu"), long(ex$celltype == "in.neu", "in.neu"),
                   long(ex$celltype == "oli", "oli (all)"), long(ex$hi_conf, "oli (high-confidence)"))
  rm(ex); invisible(gc())
  dfA$group <- factor(dfA$group, levels = c("ex.neu", "in.neu", "oli (all)", "oli (high-confidence)"))
  dfA$gene  <- factor(dfA$gene, levels = genesA)
  palA <- c("ex.neu" = "#4C72B0", "in.neu" = "#55A868",
            "oli (all)" = "#C4A3D6", "oli (high-confidence)" = "#7B3294")
  pctA <- dfA |> group_by(gene, group) |>
    summarise(pct = 100 * mean(expr > 0), .groups = "drop") |> mutate(lab = sprintf("%.0f%%", pct))
  pctA <- left_join(pctA, dfA |> group_by(gene) |> summarise(y = max(expr), .groups = "drop"), by = "gene")
  pA <- ggplot(dfA, aes(group, expr, fill = group)) +
    geom_violin(scale = "width", trim = TRUE, linewidth = LW) +
    geom_text(data = pctA, aes(x = group, y = y * 1.1, label = lab),
              inherit.aes = FALSE, size = TXT, colour = "grey25") +
    facet_wrap(~ gene, ncol = 4, scales = "free_y") +
    scale_fill_manual(values = palA, name = NULL) +
    scale_y_continuous(expand = expansion(mult = c(0.03, 0.08))) +
    expand_limits(y = 0) + labs(x = NULL, y = "Expression level") + theme_pub() +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          legend.position = "bottom", legend.margin = margin(0, 0, 0, 0),
          legend.box.spacing = unit(1, "mm"),
          strip.background = element_blank(),
          strip.text = element_text(face = "bold.italic", size = 6),
          panel.spacing = unit(1.5, "mm"))
  save_pub(pA, "SupFig4c_high_confidence_oligodendrocyte_violin", 117, 64)
  rm(dfA); invisible(gc())
}

## ---------------------------------------------------------------------------
## SupFig4d Fig 4c genes across cell types (145 x 58); oli_identity_dotplot
## ---------------------------------------------------------------------------
if (want("4d")) {
  d <- readRDS(file.path(IN, "dotplot_fig4c_genes.rds"))
  p <- ggplot(d, aes(features.plot, id)) + dot_layers(2.4) +
    labs(x = NULL, y = NULL, title = "Fig 4c genes across cell types (oli vs neurons)") + theme_pub() +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
          legend.key.height = unit(2.2, "mm"), legend.key.width = unit(2.2, "mm"),
          legend.margin = margin(0, 0, 0, 0), legend.spacing.y = unit(1, "mm")) +
    guides(size = guide_legend(order = 1), colour = guide_colourbar(order = 2,
             barheight = unit(10, "mm"), barwidth = unit(2, "mm")))
  save_pub(p, "SupFig4d_Fig4c_genes_across_cell_types", 145, 58)
}

## ---------------------------------------------------------------------------
## SupFig4e Fig 4c genes vs neuronal ambient (180 x 115); oli_ambient_pct
## ---------------------------------------------------------------------------
if (want("4e")) {
  pe <- read.csv(file.path(IN, "oli_fig4c_pct_expr.csv")) |>
    pivot_longer(-gene, names_to = "group", values_to = "pct")
  p <- ggplot(pe, aes(reorder(gene, pct), pct, fill = group)) +
    geom_col(position = "dodge", width = 0.85) + coord_flip() +
    scale_y_continuous(expand = expansion(mult = c(0, 0.02))) +
    theme_pub() +
    theme(panel.grid.major.x = element_line(colour = "grey92", linewidth = LW)) +
    labs(x = NULL, y = "% nuclei expressing (>0 counts)",
         title = "Fig 4c genes: bona fide oligodendrocytes vs neuronal ambient")
  save_pub(p, "SupFig4e_oligodendrocyte_genes_vs_neuronal_ambient", FULL, 115)
}
