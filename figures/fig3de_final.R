# Purpose: final-size (printed) version of main Fig. 3 panels d and e, 180 x 126 mm total, all
#          text >= 6 pt (including the r values inside the panel e tiles).
#          Same data, grouping, encodings and colors as revision/fig3d_pathway_dotplot.R (compact
#          version) and fig3de_compose.R; only sizes, fonts and layout change. The big
#          in-figure titles are dropped (they belong in the legend).
# Run:     Rscript --vanilla figures/fig3de_final.R   (from the repo root)
# Inputs:  data/original_pathways/pathway_cytoscape/{Female,Male}/*.gem.txt
#          results/pseudobulk/logfc_sex_correlation.csv
# Outputs: manuscript/figures/figures_reviews/final_size/
#            Fig3d_pathway_dotplot_final   (136 x 126 mm)
#            Fig3e_sex_correlation_final   ( 44 x 126 mm)
#            Fig3de_final                  (180 x 126 mm, d left of e)

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(cowplot)
})
source("figures/figstyle.R")
# cowplot measures text on a null device when it converts plots for draw_plot(); use agg so
# Arial metrics match the ragg/Quartz output (the default pdf null device lacks Arial).
cowplot::set_null_device("agg")

# ======================= panel d: pathway dot plot (logic copied from fig3d_pathway_dotplot.R)
gem_dir <- file.path("data", "original_pathways", "pathway_cytoscape")
name_map <- c(In.Neu = "In.Neu", Mic = "Mic", NAst = "Ast", mfAst = "Ast",
              Oli = "Oli", lOli = "Oli", mEx.Neu = "Ex.Neu")
occ <- list()
for (sex in c("Male", "Female")) {
  for (fp in list.files(file.path(gem_dir, sex), pattern = "\\.gem\\.txt$", full.names = TRUE)) {
    base <- sub("\\.gem\\.txt$", "", basename(fp))
    ct_raw <- sub("_(up|down)$", "", base)
    direction <- sub(".*_", "", base)
    d <- read.delim(fp, check.names = FALSE)
    occ[[length(occ) + 1]] <- data.frame(
      sex = sex, celltype = name_map[[ct_raw]], direction = direction,
      term_id = d$GO.ID, term = d$Description, p = d$p.Val, genes = d$Genes)
  }
}
occ <- bind_rows(occ)
gene_sets <- occ |>
  group_by(term_id) |>
  summarise(term = term[1],
            genes = list(unique(toupper(trimws(unlist(strsplit(genes, ",")))))),
            best_p = min(p), .groups = "drop") |>
  arrange(best_p)
OVERLAP_MIN <- 0.5
rep_idx <- integer(0)
cluster_of <- setNames(integer(nrow(gene_sets)), gene_sets$term_id)
for (i in seq_len(nrow(gene_sets))) {
  gi <- gene_sets$genes[[i]]
  assigned <- FALSE
  for (k in seq_along(rep_idx)) {
    gk <- gene_sets$genes[[rep_idx[k]]]
    if (length(intersect(gi, gk)) / min(length(gi), length(gk)) >= OVERLAP_MIN) {
      cluster_of[i] <- k; assigned <- TRUE; break
    }
  }
  if (!assigned) { rep_idx <- c(rep_idx, i); cluster_of[i] <- length(rep_idx) }
}
gene_sets$cluster <- cluster_of
gene_sets$rep_term <- gene_sets$term[rep_idx][cluster_of]
plot_df <- occ |>
  left_join(gene_sets |> select(term_id, cluster, rep_term), by = "term_id") |>
  group_by(cluster, rep_term, sex, celltype, direction) |>
  summarise(p = min(p), .groups = "drop") |>
  mutate(logp = pmin(-log10(p), 10))
cl_genes <- lapply(split(gene_sets$genes, gene_sets$cluster), \(g) unique(unlist(g)))
n <- length(cl_genes)
dm <- matrix(0, n, n)
for (i in seq_len(n)) for (j in seq_len(n)) {
  dm[i, j] <- 1 - length(intersect(cl_genes[[i]], cl_genes[[j]])) /
                  length(union(cl_genes[[i]], cl_genes[[j]]))
}
row_order <- hclust(as.dist(dm), method = "average")$order
themes <- list(
  "Synaptic signaling and organization" = c(
    "synaptic signaling", "synapse organization",
    "high-affinity L-glutamate transmembrane transporter activity"),
  "Ion transport and calcium homeostasis" = c(
    "monoatomic ion gated channel activity", "ion channel regulator activity",
    "calcium ion homeostasis", "calcium ion binding", "regulation of sodium ion transport",
    "calmodulin binding", "regulation of transport"),
  "Signal transduction and second messengers" = c(
    "intracellular signal transduction",
    "adenylate cyclase-modulating G protein-coupled receptor signaling pathway",
    "3',5'-cyclic-AMP phosphodiesterase activity", "cellular response to epinephrine stimulus",
    "response to nerve growth factor", "kinase binding", "enzyme binding",
    "negative regulation of molecular function"),
  "Metabolic processes and stress response" = c(
    "phosphate-containing compound metabolic process", "phosphorus metabolic process",
    "response to oxygen-containing compound"),
  "Translation, RNA processing, and myelin" = c(
    "cytosolic ribosome", "structural molecule activity",
    "regulation of mRNA splicing, via spliceosome", "myelin sheath"),
  "Adhesion, morphogenesis, and development" = c(
    "cell adhesion", "cell-cell adhesion via plasma-membrane adhesion molecules",
    "axon development", "innate vocalization behavior", "basolateral plasma membrane",
    "fibroblast migration", "protein localization to cell periphery"),
  "Behavior" = c("behavior", "startle response", "locomotion")
)
theme_of <- unlist(lapply(names(themes), \(t) setNames(rep(t, length(themes[[t]])), themes[[t]])))
stopifnot(all(gene_sets$term[rep_idx] %in% names(theme_of)))

# Labels: same "(+n)" text as before; wrapped at 62 characters (was 46) so only the longest term wraps so the label column fits
wrapN <- function(x, w) vapply(strwrap(x, width = w, simplify = FALSE), paste, character(1),
                               collapse = "\n")
n_members <- as.integer(table(gene_sets$cluster))
# The one term longer than 62 characters is abbreviated instead of wrapped (a two-line label
# crowds its neighbors at this row pitch): "G protein-coupled receptor" -> "GPCR".
short_term <- sub("G protein-coupled receptor", "GPCR", gene_sets$term[rep_idx], fixed = TRUE)
rep_label_of <- wrapN(ifelse(n_members > 1,
                             sprintf("%s (+%d)", short_term, n_members - 1),
                             short_term), 62)
plot_df$rep_label <- factor(rep_label_of[match(plot_df$rep_term, gene_sets$term[rep_idx])],
                            levels = rep_label_of[row_order])
plot_df$theme <- factor(theme_of[plot_df$rep_term], levels = names(themes))
plot_df$celltype <- factor(plot_df$celltype, levels = c("Ex.Neu", "In.Neu", "Ast", "Mic", "Oli"))
plot_df$sex <- factor(plot_df$sex, levels = c("Male", "Female"))
plot_df$direction <- factor(plot_df$direction, levels = c("up", "down"),
                            labels = c("Upregulated", "Downregulated"))
SEX_FILL <- c(Male = "#C3DBAD", Female = "#DBC1DC")

pd <- ggplot(plot_df, aes(celltype, rep_label, size = logp, fill = direction)) +
  geom_point(shape = 21, color = "grey30", stroke = 0.25,
             position = position_dodge(width = 0.55)) +
  facet_grid(theme ~ sex, scales = "free_y", space = "free_y",
             labeller = labeller(theme = label_wrap_gen(20))) +
  scale_fill_manual(values = c(Upregulated = "#C0392B", Downregulated = "#2E6FBA")) +
  scale_size_continuous(range = c(0.6, 2.6), breaks = c(2, 5, 10),
                        labels = c("2", "5", "≥ 10")) +
  scale_x_discrete(drop = FALSE) +
  labs(x = NULL, y = NULL, size = expression(-log[10] ~ "adjusted" ~ italic(P)),
       fill = "DEG direction") +
  guides(fill = guide_legend(override.aes = list(size = 2.4), nrow = 1, order = 1),
         size = guide_legend(nrow = 1, order = 2)) +
  theme_bw(base_size = 6, base_family = "Arial") +
  theme(text = element_text(colour = "black"),
        panel.grid.major = element_line(color = "grey92", linewidth = LW),
        panel.grid.minor = element_blank(),
        panel.border = element_rect(linewidth = LW, colour = "grey50"),
        axis.ticks = element_line(linewidth = LW),
        axis.ticks.length = unit(0.6, "mm"),
        panel.spacing.y = unit(0.6, "mm"), panel.spacing.x = unit(1, "mm"),
        axis.text.y = element_text(size = 6, lineheight = 0.72, colour = "black"),
        axis.text.x = element_text(size = 6, angle = 45, hjust = 1, colour = "black"),
        strip.background = element_rect(fill = "grey95", linewidth = LW, colour = "grey50"),
        strip.text.x = element_text(face = "bold", size = 7, margin = margin(1.2, 1, 1.2, 1)),
        strip.text.y = element_text(size = 6, angle = 0, hjust = 0, lineheight = 0.85,
                                    margin = margin(1, 1.5, 1, 1.5)),
        legend.position = "bottom", legend.box = "horizontal",
        legend.title = element_text(size = 6), legend.text = element_text(size = 6),
        legend.key.size = unit(3, "mm"), legend.key.spacing.x = unit(0.5, "mm"),
        legend.margin = margin(0, 3, 0, 3), legend.box.margin = margin(-3, 0, 0, 0),
        legend.box.spacing = unit(1, "mm"),
        plot.margin = margin(2, 2, 1, 1))
color_strips <- function(p) {
  ragg::agg_png(tempfile(fileext = ".png")); on.exit(dev.off())
  gt <- ggplot_gtable(ggplot_build(p))
  for (k in grep("strip-t", gt$layout$name)) {
    strip <- gt$grobs[[k]]
    lab <- strip$grobs[[1]]$children[[2]]$children[[1]]$label
    strip$grobs[[1]]$children[[1]]$gp$fill <- SEX_FILL[[if (grepl("Female", lab)) "Female" else "Male"]]
    gt$grobs[[k]] <- strip
  }
  gt
}
gd <- color_strips(pd)

# ======================= panel e: female vs male logFC correlation tiles (from fig3de_compose.R)
ct_abbr <- c(Excitatory.Neurons = "Ex.Neu", Inhibitory.Neurons = "In.Neu",
             Astrocytes = "Ast", Microglia = "Mic", Oligodendrocytes = "Oli",
             Oligodendrocyte.Precursor = "OPC")
de <- read.csv("results/pseudobulk/logfc_sex_correlation.csv") |>
  filter(gene_set == "all",
         tier %in% c("MAST (cell-level)", "Pseudobulk (limma-voom)")) |>
  mutate(ct = factor(ct_abbr[cell_type],
                     levels = rev(c("Ex.Neu", "In.Neu", "Ast", "Mic", "Oli", "OPC"))),
         age_lab = factor(c("06Mo" = "6 mo", "12Mo" = "12 mo", "18Mo" = "18 mo")[age],
                          levels = c("6 mo", "12 mo", "18 mo")),
         tier_lab = factor(ifelse(grepl("MAST", tier), "MAST\n(cell-level)",
                                  "Pseudobulk\n(limma-voom)"),
                           levels = c("MAST\n(cell-level)", "Pseudobulk\n(limma-voom)")))
pe <- ggplot(de, aes(age_lab, ct, fill = pearson)) +
  geom_tile(color = "white", linewidth = 0.4) +
  geom_text(aes(label = sprintf("%.2f", pearson), color = abs(pearson) > 0.28),
            size = 6 / .pt, family = "Arial", show.legend = FALSE) +
  scale_color_manual(values = c(`TRUE` = "white", `FALSE` = "grey15")) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                       limits = c(-0.4, 0.4), breaks = c(-0.4, 0, 0.4),
                       name = "Pearson r\n(F vs M log2FC)",
                       guide = guide_colorbar(title.position = "top",
                                              barwidth = unit(20, "mm"),
                                              barheight = unit(1.8, "mm"))) +
  facet_grid(tier_lab ~ ., switch = "y") +
  coord_fixed() +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 6, base_family = "Arial") +
  theme(text = element_text(colour = "black"),
        panel.grid = element_blank(),
        axis.text.x = element_text(size = 6, angle = 45, hjust = 1, colour = "black"),
        axis.text.y = element_text(size = 6, colour = "black"),
        strip.placement = "outside",
        strip.text.y.left = element_text(size = 6, face = "bold", angle = 90, lineheight = 0.9,
                                         margin = margin(0, 1, 0, 0)),
        legend.position = "bottom", legend.direction = "horizontal",
        legend.title = element_text(size = 6, hjust = 0.5, lineheight = 0.9),
        legend.text = element_text(size = 6),
        legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1, "mm"),
        panel.spacing.y = unit(2.5, "mm"),
        plot.margin = margin(2, 2, 2, 1))

# ======================= save
WD <- 136; WE <- 44; H <- 126
# cairo_pdf cannot load on this Mac (no XQuartz): PDF via the Quartz device (embeds Arial),
# PNG via ragg. Both draw the same grob at the same mm size.
save_grob <- function(g, name, w, h) {
  dir.create(FIG_OUT, showWarnings = FALSE, recursive = TRUE)
  grDevices::quartz(type = "pdf", file = file.path(FIG_OUT, paste0(name, ".pdf")),
                    width = w / 25.4, height = h / 25.4, family = "Arial")
  grid::grid.draw(g); invisible(dev.off())   # no grid.newpage(): on quartz it adds a blank page 1
  ragg::agg_png(file.path(FIG_OUT, paste0(name, ".png")), width = w, height = h, units = "mm",
                res = 600, background = "white")
  grid::grid.newpage(); grid::grid.draw(g); invisible(dev.off())
  message(sprintf("saved %s  %d x %d mm", name, round(w), round(h)))
}
save_grob(gd, "Fig3d_pathway_dotplot_final", WD, H)
save_grob(pe, "Fig3e_sex_correlation_final", WE, H)
comp <- ggdraw(xlim = c(0, 1), ylim = c(0, 1)) +
  theme(plot.background = element_rect(fill = "white", color = NA)) +
  draw_plot(gd, x = 0, y = 0, width = WD / FULL, height = 1) +
  draw_plot(pe, x = WD / FULL, y = 0, width = WE / FULL, height = 1)
save_grob(comp, "Fig3de_final", FULL, H)
