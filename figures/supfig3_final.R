# Purpose: Extended Data Fig. 3 (SupFig3) redrawn at FINAL printed size (Arial; 6 pt labels,
#          ticks, legends and strips; 7 pt panel titles; 5 pt only for the per-facet r / n
#          annotations and the UpSet set-size counts). Every page is <= 180 x 225 mm.
#          Same data, set construction, encodings and colors as the original panel scripts:
#            a-d  supfig3_upsets.R               (UpSetR, data/original_DEGs/sDEG.csv)
#            e, g revision/pseudobulk_interaction_DE.R    (p_counts, p_int)
#            f    revision/pseudobulk_mast_concordance.R  (MAST vs pseudobulk scatter grid)
#            h-o  revision/logfc_sex_correlation.R        (make_grid + per-cell-type figures)
#          Only size, fonts, spacing and layout change. Big titles / subtitles are moved to the
#          figure legend (listed in the final report); h-o keep a short 7 pt title because it
#          is the only thing that identifies the panel.
#          The old page 2 (f-i) no longer fits one page at readable size, so it is split:
#            page1 = a-e, page2 = f-g, page3 = h-i, page4 = j-o.
# Run:     Rscript --vanilla figures/supfig3_final.R   (from the repo root; ~2 min)
# Inputs:  data/original_DEGs/sDEG.csv
#          results/pseudobulk/{DEG_counts_MAST_vs_pseudobulk, pseudobulk_limma_summary,
#            pseudobulk_limma_all_contrasts, singleDEGs_nocutoff, MAST_vs_pseudobulk_concordance,
#            logfc_sex_correlation}.csv
# Outputs: manuscript/figures/figures_reviews/final_size/SupFig3_<letter>_<desc>.{pdf,png}
#          and SupFig3_final_page{1,2,3,4}.{pdf,png}

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(cowplot)
  library(UpSetR)
})
source("figures/figstyle.R")
# cowplot measures text on a null device when it converts plots for draw_plot(); use agg so
# Arial metrics match the ragg/Quartz output (the default pdf null device lacks Arial).
cowplot::set_null_device("agg")
theme_set(theme_gray(base_family = "Arial"))   # UpSetR builds on the default theme
TXT5 <- 5 / .pt; TXT6 <- 6 / .pt
rast <- function(layer) ggrastr::rasterise(layer, dpi = 600, dev = "ragg")

# Grob saver (PDF via Quartz so Arial embeds, PNG via ragg), same as figstyle's save_pub
save_grob <- function(g, name, w, h) {
  dir.create(FIG_OUT, showWarnings = FALSE, recursive = TRUE)
  grDevices::quartz(type = "pdf", file = file.path(FIG_OUT, paste0(name, ".pdf")),
                    width = w / 25.4, height = h / 25.4, family = "Arial")
  grid::grid.newpage(); grid::grid.draw(g); invisible(dev.off())
  ragg::agg_png(file.path(FIG_OUT, paste0(name, ".png")), width = w, height = h, units = "mm",
                res = 600, background = "white")
  grid::grid.newpage(); grid::grid.draw(g); invisible(dev.off())
  message(sprintf("saved %s  %d x %d mm", name, round(w), round(h)))
}

# Cell-type facet labels: dots become spaces and long names wrap (layout only)
ct_lab <- function(x) sub(" ", "\n", gsub(".", " ", x, fixed = TRUE))
ct_labeller <- as_labeller(function(x) ifelse(grepl("\\.", x), ct_lab(x), x))

# Shared compact theme for the theme_bw-based panels
theme_bw6 <- function() {
  theme_bw(base_size = 6, base_family = "Arial") +
    theme(text = element_text(colour = "black"),
          axis.text = element_text(size = 6, colour = "black"),
          panel.grid.minor = element_blank(),
          panel.grid.major = element_line(linewidth = LW * 0.6, colour = "grey92"),
          panel.border = element_rect(linewidth = LW, colour = "grey40"),
          axis.ticks = element_line(linewidth = LW), axis.ticks.length = unit(0.5, "mm"),
          strip.background = element_rect(fill = "grey88", colour = "grey40", linewidth = LW),
          strip.text = element_text(size = 6, margin = margin(0.8, 0.8, 0.8, 0.8),
                                    lineheight = 0.85),
          panel.spacing = unit(0.8, "mm"),
          plot.title = element_text(size = 7, hjust = 0, margin = margin(b = 1.5)),
          legend.text = element_text(size = 6), legend.title = element_text(size = 6),
          legend.key.size = unit(2.5, "mm"), legend.margin = margin(0, 0, 0, 0),
          legend.box.spacing = unit(1, "mm"),
          plot.margin = margin(1.5, 1.5, 1.5, 1.5))
}

panels <- list()   # name -> list(obj, w, h)
keep <- function(key, obj, name, w, h) {
  panels[[key]] <<- list(obj = obj, w = w, h = h)
  if (inherits(obj, "ggplot")) save_pub(obj, name, w, h) else save_grob(obj, name, w, h)
}

# =============================================================== a-d: UpSet plots
DEGall <- read.csv("data/original_DEGs/sDEG.csv")
make_lists <- function(CCA) {
  list(down.Opc    = CCA$gene[CCA$celltype == "Oligodendrocyte.Precursor" & CCA$dir == "neg"],
       down.Oli    = CCA$gene[CCA$celltype == "Oligodendrocytes" & CCA$dir == "neg"],
       down.In.Neu = CCA$gene[CCA$celltype == "Inhibitory.Neurons" & CCA$dir == "neg"],
       down.Ex.Neu = CCA$gene[CCA$celltype == "Excitatory.Neurons" & CCA$dir == "neg"],
       down.Ast    = CCA$gene[CCA$celltype == "Astrocytes" & CCA$dir == "neg"],
       down.Mic    = CCA$gene[CCA$celltype == "Microglia" & CCA$dir == "neg"],
       up.Opc      = CCA$gene[CCA$celltype == "Oligodendrocyte.Precursor" & CCA$dir == "pos"],
       up.Oli      = CCA$gene[CCA$celltype == "Oligodendrocytes" & CCA$dir == "pos"],
       up.In.Neu   = CCA$gene[CCA$celltype == "Inhibitory.Neurons" & CCA$dir == "pos"],
       up.Ex.Neu   = CCA$gene[CCA$celltype == "Excitatory.Neurons" & CCA$dir == "pos"],
       up.Ast      = CCA$gene[CCA$celltype == "Astrocytes" & CCA$dir == "pos"],
       up.Mic      = CCA$gene[CCA$celltype == "Microglia" & CCA$dir == "pos"])
}
title_expr <- function(sex, months) {
  substitute(S1 * italic("APOE4/4") * " vs " * italic("APOE3/3") * S2,
             list(S1 = paste0(sex, " "), S2 = paste0(" DEGs at ", months, " months")))
}
UW <- HALF; UH <- 62
# UpSetR 1.4.0 lays out badly under ggplot2 4.x and cannot be sized per element, so the
# intersection counts, matrix and set sizes are taken from UpSetR itself (traced inputs of its
# internal Make_matrix_plot, i.e. exactly what upset() would draw with the original arguments)
# and redrawn with ggplot2 in the UpSetR look: gray23 bars and dots, gray83 empty dots,
# gray88 alternate-row shading, set sizes as reversed bars on the left.
upset_inputs <- function(de.list1) {
  env <- new.env()
  trace("Make_matrix_plot", where = asNamespace("UpSetR"), print = FALSE,
        tracer = bquote(assign("MM", list(Mat_data = Mat_data, Set_size_data = Set_size_data,
                                          Main_bar_data = Main_bar_data, labels = labels,
                                          shading_data = shading_data), envir = .(env))))
  on.exit(untrace("Make_matrix_plot", where = asNamespace("UpSetR")))
  suppressWarnings(suppressMessages(
    upset(fromList(de.list1), order.by = "freq", sets = names(de.list1), keep.order = TRUE,
          set_size.show = TRUE, nsets = 12, mb.ratio = c(0.50, 0.50), nintersects = 30)))
  env$MM
}
draw_upset <- function(de.list1, ylab, smax, ttl) {
  M <- upset_inputs(de.list1)
  nx <- nrow(M$Main_bar_data); ny <- length(M$labels)
  xl <- c(0.5, nx + 0.5)
  bar <- ggplot(M$Main_bar_data, aes(x, freq)) +
    geom_col(fill = "gray23", width = 0.6) +
    # counts rotated 90 degrees (UpSetR's number.angles option) so neighbours never touch
    geom_text(aes(label = freq), angle = 90, hjust = -0.15, size = TXT6, family = "Arial") +
    scale_x_continuous(limits = xl, expand = c(0, 0)) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.2))) +
    labs(x = NULL, y = ylab) +
    theme_pub() +
    theme(axis.line.x = element_blank(), axis.ticks.x = element_blank(),
          axis.text.x = element_blank(), plot.margin = margin(0, 1, 0, 0))
  mat_on <- subset(M$Mat_data, value == 1)
  mat <- ggplot(M$Mat_data, aes(x, y)) +
    geom_rect(data = M$shading_data, aes(xmin = -Inf, xmax = Inf, ymin = y_min, ymax = y_max),
              fill = "gray88", alpha = 0.5, inherit.aes = FALSE) +
    geom_point(aes(colour = color, alpha = alpha), size = 0.9, stroke = 0) +
    geom_line(data = mat_on, aes(group = x), colour = "gray23", linewidth = 0.35) +
    scale_colour_identity() + scale_alpha_identity() +
    scale_x_continuous(limits = xl, expand = c(0, 0)) +
    scale_y_continuous(breaks = seq_len(ny), labels = M$labels, limits = c(0.5, ny + 0.5),
                       expand = c(0, 0)) +
    labs(x = NULL, y = NULL) +
    theme_pub() +
    theme(axis.line = element_blank(), axis.ticks = element_blank(),
          axis.text.x = element_blank(), axis.text.y = element_text(size = 6, hjust = 0.5,
                                                                    margin = margin(r = 0.5)),
          plot.margin = margin(0, 1, 0, 0))
  sz <- ggplot(M$Set_size_data, aes(x, y)) +
    geom_col(fill = "gray23", width = 0.6) +
    geom_text(aes(label = y), hjust = 1.15, size = TXT5, family = "Arial") +
    coord_flip(clip = "off") +
    scale_x_continuous(limits = c(0.5, ny + 0.5), expand = c(0, 0)) +
    scale_y_reverse(limits = c(smax, 0), breaks = seq(0, smax, 100), expand = c(0, 0)) +
    labs(x = NULL, y = "Set Size") +
    theme_pub() +
    theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(),
          axis.text.y = element_blank(), plot.margin = margin(0, 0, 0, 9))
  (patchwork::plot_spacer() + bar + sz + mat +
     patchwork::plot_layout(ncol = 2, widths = c(0.21, 0.79), heights = c(0.5, 0.5))) +
    patchwork::plot_annotation(title = ttl,
      theme = theme(plot.title = element_text(size = 7, family = "Arial", hjust = 0.5,
                                              margin = margin(0, 0, 1, 0)),
                    plot.margin = margin(1, 2, 1, 1)))
}
ups <- list(list("06Mo", "Male",   "a", "SupFig3_a_upset_male_6mo",    "M 6Mo DEG Intersects", 300, 6),
            list("06Mo", "Female", "b", "SupFig3_b_upset_female_6mo",  "F 6Mo DEGs",           200, 6),
            list("12Mo", "Male",   "c", "SupFig3_c_upset_male_12mo",   "M 12Mo DEGs",          300, 12),
            list("12Mo", "Female", "d", "SupFig3_d_upset_female_12mo", "F 12Mo DEGs",          200, 12))
for (s in ups) {
  CCA <- subset(DEGall, DEGall$age == s[[1]] & DEGall$sex == s[[2]])
  keep(s[[3]], draw_upset(make_lists(CCA), s[[5]], s[[6]], title_expr(s[[2]], s[[7]])),
       s[[4]], UW, UH)
}

# =============================================================== e: DEG counts by method
dc_long <- read.csv("results/pseudobulk/DEG_counts_MAST_vs_pseudobulk.csv") |>
  pivot_longer(c(n_DEG_MAST, n_DEG_pseudobulk), names_to = "method", values_to = "n_DEG") |>
  mutate(method = ifelse(method == "n_DEG_MAST", "MAST (cell-level)", "Pseudobulk (limma-voom)"))
pe <- ggplot(dc_long, aes(age, n_DEG, fill = method)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.7) +
  geom_text(aes(label = n_DEG), position = position_dodge(width = 0.75),
            vjust = -0.3, size = TXT5, family = "Arial") +
  facet_grid(sex ~ cell_type, scales = "free_y", labeller = ct_labeller) +
  scale_fill_manual(values = c("MAST (cell-level)" = "#E69F00",
                               "Pseudobulk (limma-voom)" = "#0072B2"), name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.18))) +
  labs(x = "Age", y = "Number of DEGs") +
  theme_bw6() + theme(legend.position = "bottom",
                      axis.title.y = element_text(margin = margin(r = 1.5)))
keep("e", pe, "SupFig3_e_DEG_counts_MAST_vs_pseudobulk", FULL, 78)

# =============================================================== f: MAST vs pseudobulk logFC
CELLTYPES <- c("Astrocytes", "Excitatory.Neurons", "Inhibitory.Neurons", "Microglia",
               "Oligodendrocyte.Precursor", "Oligodendrocytes")
AGES <- c("06Mo", "12Mo", "18Mo")
lv_all <- read.csv("results/pseudobulk/pseudobulk_limma_all_contrasts.csv",
                   stringsAsFactors = FALSE) |>
  filter(grepl("^APOE4_effect", contrast)) |>
  mutate(sex = sub("^APOE4_effect_([^_]+)_.*$", "\\1", contrast),
         age = sub("^APOE4_effect_[^_]+_", "", contrast))
pb <- lv_all |> select(cell_type, sex, age, gene, logFC_pb = logFC, fdr_pb = adj.P.Val)
mast_all <- read.csv("results/pseudobulk/singleDEGs_nocutoff.csv", stringsAsFactors = FALSE)
mast <- mast_all |> filter(cell_type %in% CELLTYPES) |>
  select(cell_type, sex, age, gene, logFC_mast = avg_log2FC, fdr_mast = p_val_adj)
j <- inner_join(mast, pb, by = c("cell_type", "sex", "age", "gene"))
lab_f <- read.csv("results/pseudobulk/MAST_vs_pseudobulk_concordance.csv") |>
  mutate(label = sprintf("r = %.2f", pearson))
pf <- ggplot(j, aes(logFC_mast, logFC_pb)) +
  geom_hline(yintercept = 0, colour = "grey75", linewidth = LW) +
  geom_vline(xintercept = 0, colour = "grey75", linewidth = LW) +
  rast(geom_point(size = 0.12, alpha = 0.25, colour = "grey35", stroke = 0)) +
  rast(geom_point(data = filter(j, fdr_mast < 0.05, fdr_pb < 0.05),
                  size = 0.25, alpha = 0.8, colour = "#D55E00", stroke = 0)) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "#0072B2", linewidth = 0.3) +
  geom_text(data = lab_f, aes(x = -Inf, y = Inf, label = label),
            hjust = -0.1, vjust = 1.3, size = TXT5, family = "Arial", inherit.aes = FALSE) +
  facet_grid(cell_type ~ sex + age, scales = "free", labeller = ct_labeller) +
  labs(x = "log2FC, MAST (cell-level)", y = "log2FC, pseudobulk (limma-voom)") +
  theme_bw6()
keep("f", pf, "SupFig3_f_MAST_vs_pseudobulk_logFC", FULL, 150)
rm(j); invisible(gc())

# =============================================================== g: interaction tests
summ <- read.csv("results/pseudobulk/pseudobulk_limma_summary.csv", stringsAsFactors = FALSE)
int_plot <- summ |>
  filter(grepl("^genotype_x", contrast)) |>
  mutate(neglog = -log10(pmax(min_FDR, 1e-12)),
         contrast = factor(contrast, levels = rev(unique(contrast))))
pg <- ggplot(int_plot, aes(neglog, contrast, fill = n_FDR05 > 0)) +
  geom_col(width = 0.7) +
  geom_vline(xintercept = -log10(0.05), linetype = "dashed", colour = "red", linewidth = 0.3) +
  geom_text(aes(label = ifelse(n_FDR05 > 0, paste0(n_FDR05, " genes"), "")),
            hjust = -0.15, size = TXT6, family = "Arial") +
  facet_wrap(~ cell_type, ncol = 3, labeller = as_labeller(function(x) gsub(".", " ", x, fixed = TRUE))) +
  scale_fill_manual(values = c("FALSE" = "grey70", "TRUE" = "#0072B2"), guide = "none") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.35))) +
  labs(x = expression(-log[10] ~ "(minimum FDR)"), y = NULL) +
  theme_bw6()
keep("g", pg, "SupFig3_g_genotype_interaction_tests", FULL, 62)

# =============================================================== h-o: female vs male logFC
read_tier <- function(df, tier) {
  df |> select(gene, cell_type, age, sex, avg_log2FC, p_val_adj) |>
    filter(cell_type %in% CELLTYPES, age %in% AGES, sex %in% c("Female", "Male"),
           !is.na(avg_log2FC)) |>
    mutate(tier = tier)
}
lv <- lv_all |> select(gene, cell_type, age, sex, avg_log2FC = logFC, p_val_adj = adj.P.Val) |>
  filter(cell_type %in% CELLTYPES, age %in% AGES) |> mutate(tier = "Pseudobulk (limma-voom)")
rm(lv_all); invisible(gc())
pair_sexes <- function(df) {
  df |> select(tier, cell_type, age, gene, sex, avg_log2FC, p_val_adj) |>
    pivot_wider(names_from = sex, values_from = c(avg_log2FC, p_val_adj)) |>
    filter(!is.na(avg_log2FC_Female), !is.na(avg_log2FC_Male))
}
paired <- bind_rows(pair_sexes(read_tier(mast_all, "MAST (cell-level)")), pair_sexes(lv)) |>
  mutate(sig_class = case_when(
           !is.na(p_val_adj_Female) & p_val_adj_Female < 0.05 &
             !is.na(p_val_adj_Male) & p_val_adj_Male < 0.05 ~ "Both sexes",
           !is.na(p_val_adj_Female) & p_val_adj_Female < 0.05 ~ "Female only",
           !is.na(p_val_adj_Male) & p_val_adj_Male < 0.05 ~ "Male only",
           TRUE ~ "Neither"),
         sig_class = factor(sig_class, levels = c("Neither", "Female only", "Male only", "Both sexes")))
rm(mast_all, lv); invisible(gc())
lab_r <- read.csv("results/pseudobulk/logfc_sex_correlation.csv") |>
  filter(gene_set == "all") |>
  mutate(label = sprintf("r = %.2f\nn = %s", pearson, format(n_genes, big.mark = ",")))
sig_cols <- c("Neither" = "grey80", "Female only" = "#C77CFF",
              "Male only" = "#00BFC4", "Both sexes" = "#F8766D")
sex_layers <- function(pt) list(
  geom_hline(yintercept = 0, colour = "grey70", linewidth = LW),
  geom_vline(xintercept = 0, colour = "grey70", linewidth = LW),
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50", linewidth = LW),
  rast(geom_point(aes(colour = sig_class), size = pt, alpha = 0.6, stroke = 0)),
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "black", linewidth = 0.3),
  scale_colour_manual(values = sig_cols, name = "FDR < 0.05 in"),
  labs(x = "log2FC female (E44 vs E33)", y = "log2FC male (E44 vs E33)"),
  guides(colour = guide_legend(override.aes = list(size = 1.6, alpha = 1), nrow = 1)),
  theme_bw6(),
  theme(legend.position = "bottom", legend.key.spacing.x = unit(1.5, "mm"),
        legend.key.width = unit(1.8, "mm")))

# h, i: all-cell-type grids (fixed scales, label at the data range corner as in the original)
make_grid <- function(tier_name, ttl) {
  d <- filter(paired, tier == tier_name) |> arrange(sig_class)
  l <- filter(lab_r, tier == tier_name)
  rng <- range(c(d$avg_log2FC_Female, d$avg_log2FC_Male), finite = TRUE)
  ggplot(d, aes(avg_log2FC_Female, avg_log2FC_Male)) + sex_layers(0.18) +
    geom_text(data = l, aes(x = rng[1], y = rng[2], label = label), hjust = 0, vjust = 1,
              size = TXT5, family = "Arial", lineheight = 0.9, inherit.aes = FALSE) +
    facet_grid(cell_type ~ age, labeller = ct_labeller) +
    labs(title = ttl)
}
keep("h", make_grid("MAST (cell-level)", "MAST (cell-level)"),
     "SupFig3_h_sex_logFC_correlation_MAST", HALF, 150)
keep("i", make_grid("Pseudobulk (limma-voom)", "Pseudobulk (limma-voom)"),
     "SupFig3_i_sex_logFC_correlation_pseudobulk", HALF, 150)

# j-o: one panel per cell type, MAST over pseudobulk (free scales), Fig. 3 cell-type order
per_ct <- list(
  list("j", "Excitatory.Neurons",        "excitatory_neurons", "Excitatory neurons"),
  list("k", "Inhibitory.Neurons",        "inhibitory_neurons", "Inhibitory neurons"),
  list("l", "Astrocytes",                "astrocytes",         "Astrocytes"),
  list("m", "Microglia",                 "microglia",          "Microglia"),
  list("n", "Oligodendrocytes",          "oligodendrocytes",   "Oligodendrocytes"),
  list("o", "Oligodendrocyte.Precursor", "OPC",                "Oligodendrocyte precursor cells"))
tier_labeller <- as_labeller(c("MAST (cell-level)" = "MAST\n(cell-level)",
                               "Pseudobulk (limma-voom)" = "Pseudobulk\n(limma-voom)"))
for (s in per_ct) {
  d <- filter(paired, cell_type == s[[2]]) |> arrange(sig_class)
  l <- filter(lab_r, cell_type == s[[2]], tier %in% unique(d$tier))
  p <- ggplot(d, aes(avg_log2FC_Female, avg_log2FC_Male)) + sex_layers(0.22) +
    geom_text(data = l, aes(x = -Inf, y = Inf, label = label), hjust = -0.08, vjust = 1.15,
              size = TXT5, family = "Arial", lineheight = 0.9, inherit.aes = FALSE) +
    facet_grid(tier ~ age, scales = "free", labeller = labeller(tier = tier_labeller)) +
    labs(title = s[[4]])
  keep(s[[1]], p, paste0("SupFig3_", s[[1]], "_sex_logFC_correlation_", s[[3]]), HALF, 70)
}

# =============================================================== pages (<= 180 x 225 mm)
LT <- 3   # mm reserved above each panel for its letter
make_page <- function(slots, H, out) {
  pg <- ggdraw(xlim = c(0, 1), ylim = c(0, 1)) +
    theme(plot.background = element_rect(fill = "white", color = NA))
  for (s in slots) {
    pn <- panels[[s$key]]
    pg <- pg +
      draw_plot(pn$obj, x = s$x / FULL, y = 1 - (s$y + LT + pn$h) / H,
                width = pn$w / FULL, height = pn$h / H) +
      draw_label(s$key, x = (s$x + 0.3) / FULL, y = 1 - (s$y + 0.2) / H, hjust = 0, vjust = 1,
                 fontface = "bold", size = 10, fontfamily = "Arial")   # panel letters 10 pt, as in the deck
  }
  stopifnot(H <= 225)
  save_pub(pg, out, FULL, H)
}
GX <- FULL - HALF   # x of the right column (92 mm; 4 mm gutter)
make_page(list(list(key = "a", x = 0, y = 0),        list(key = "b", x = GX, y = 0),
               list(key = "c", x = 0, y = UH + LT + 2), list(key = "d", x = GX, y = UH + LT + 2),
               list(key = "e", x = 0, y = 2 * (UH + LT + 2))),
          2 * (UH + LT + 2) + 78 + LT, "SupFig3_final_page1")
make_page(list(list(key = "f", x = 0, y = 0), list(key = "g", x = 0, y = 150 + LT + 3)),
          150 + 62 + 2 * LT + 3, "SupFig3_final_page2")
make_page(list(list(key = "h", x = 0, y = 0), list(key = "i", x = GX, y = 0)),
          150 + LT, "SupFig3_final_page3")
slots4 <- lapply(seq_along(per_ct), function(k) {
  list(key = per_ct[[k]][[1]], x = ((k - 1) %% 2) * GX, y = ((k - 1) %/% 2) * (70 + LT + 2))
})
make_page(slots4, 3 * (70 + LT) + 2 * 2, "SupFig3_final_page4")
