# Purpose: regenerate Fig 3d (18-month APOE4/4 vs APOE3/3 pathway enrichment) as a readable
#          redundancy-collapsed dot plot, replacing the Cytoscape/EnrichmentMap networks
#          (reviewer: "Fig.3d is very hard to read and [has] many redundant terms").
# Inputs:  data/original_pathways/pathway_cytoscape/{Female,Male}/*.gem.txt
#          (the exact term sets behind the published Fig 3d networks; g:SCS-adjusted p in p.Val,
#          DEG memberships in Genes)
# Outputs: results/figures/Fig3d_pathway_dotplot.{pdf,png}
#          manuscript/figures/figures_reviews/Fig3d_pathway_dotplot.{pdf,png}
#          results/figures/Fig3d_pathway_term_clusters.csv (term -> representative mapping)
# Method:  terms are grouped by gene-set overlap (overlap coefficient >= 0.5, greedy, seeded by
#          the most significant term; the overlap coefficient captures parent/child GO
#          redundancy that Jaccard misses); each group is shown once, named by its most
#          significant member;
#          dot = enrichment of that pathway group in one cell type (color = DEG direction,
#          size = -log10 adjusted p, best member term per cell type). No term is dropped:
#          every input term belongs to exactly one displayed group (mapping in the CSV).

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
})

root <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "..", ".."))
gem_dir <- file.path(root, "data", "original_pathways", "pathway_cytoscape")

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
      term_id = d$GO.ID, term = d$Description, p = d$p.Val, genes = d$Genes
    )
  }
}
occ <- bind_rows(occ)

# One gene set per unique term (union across occurrences), best p per term
gene_sets <- occ |>
  group_by(term_id) |>
  summarise(term = term[1],
            genes = list(unique(toupper(trimws(unlist(strsplit(genes, ",")))))),
            best_p = min(p), .groups = "drop") |>
  arrange(best_p)

# Greedy clustering on the overlap coefficient, seeds = most significant terms
OVERLAP_MIN <- 0.5
rep_idx <- integer(0)
cluster_of <- setNames(integer(nrow(gene_sets)), gene_sets$term_id)
for (i in seq_len(nrow(gene_sets))) {
  gi <- gene_sets$genes[[i]]
  assigned <- FALSE
  for (k in seq_along(rep_idx)) {
    gk <- gene_sets$genes[[rep_idx[k]]]
    ov <- length(intersect(gi, gk)) / min(length(gi), length(gk))
    if (ov >= OVERLAP_MIN) { cluster_of[i] <- k; assigned <- TRUE; break }
  }
  if (!assigned) { rep_idx <- c(rep_idx, i); cluster_of[i] <- length(rep_idx) }
}
gene_sets$cluster <- cluster_of
gene_sets$rep_term <- gene_sets$term[rep_idx][cluster_of]
cat(sprintf("%d terms -> %d pathway groups (overlap coefficient >= %.1f)\n",
            nrow(gene_sets), length(rep_idx), OVERLAP_MIN))

# Supplementary table: one row per term, with its group, theme, and where it was enriched
enriched_in <- occ |>
  group_by(term_id) |>
  summarise(enriched_in = paste(sprintf("%s %s %s (p=%.2g)", sex, celltype,
                                        ifelse(direction == "up", "up", "down"), p),
                                collapse = "; "), .groups = "drop")

# Per cluster x sex x celltype x direction: best member p
plot_df <- occ |>
  left_join(gene_sets |> select(term_id, cluster, rep_term), by = "term_id") |>
  group_by(cluster, rep_term, sex, celltype, direction) |>
  summarise(p = min(p), .groups = "drop") |>
  mutate(logp = pmin(-log10(p), 10))

# Row order: hclust on Jaccard distance between cluster gene-set unions
cl_genes <- lapply(split(gene_sets$genes, gene_sets$cluster), \(g) unique(unlist(g)))
n <- length(cl_genes)
dm <- matrix(0, n, n)
for (i in seq_len(n)) for (j in seq_len(n)) {
  dm[i, j] <- 1 - length(intersect(cl_genes[[i]], cl_genes[[j]])) /
                  length(union(cl_genes[[i]], cl_genes[[j]]))
}
row_order <- hclust(as.dist(dm), method = "average")$order

# Biological themes (curated; every representative term must be assigned)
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
missing <- setdiff(gene_sets$term[rep_idx], names(theme_of))
if (length(missing)) stop("unassigned representative terms: ", paste(missing, collapse = "; "))

supp <- gene_sets |>
  mutate(biological_theme = theme_of[rep_term]) |>
  left_join(enriched_in, by = "term_id") |>
  arrange(factor(biological_theme, levels = names(themes)), cluster, best_p) |>
  select(biological_theme, group_representative = rep_term, term_id, term,
         best_adjusted_p = best_p, enriched_in)
for (dir in c(file.path(root, "results", "figures"),
              file.path(root, "manuscript", "figures", "figures_reviews"))) {
  write.csv(supp, file.path(dir, "Fig3d_pathway_term_clusters.csv"), row.names = FALSE)
}

wrap45 <- function(x) vapply(strwrap(x, width = 46, simplify = FALSE),
                             paste, character(1), collapse = "\n")
n_members <- as.integer(table(gene_sets$cluster))
rep_label_of <- wrap45(ifelse(n_members > 1,
                              sprintf("%s (+%d)", gene_sets$term[rep_idx], n_members - 1),
                              gene_sets$term[rep_idx]))
labs_wrapped <- rep_label_of
plot_df$rep_label <- factor(rep_label_of[match(plot_df$rep_term, gene_sets$term[rep_idx])],
                            levels = labs_wrapped[row_order])
plot_df$theme <- factor(theme_of[plot_df$rep_term], levels = names(themes))
plot_df$celltype <- factor(plot_df$celltype, levels = c("Ex.Neu", "In.Neu", "Ast", "Mic", "Oli"))
plot_df$sex <- factor(plot_df$sex, levels = c("Male", "Female"))
plot_df$direction <- factor(plot_df$direction, levels = c("up", "down"),
                            labels = c("Upregulated", "Downregulated"))

# Facet strip colors matching the published Fig 3d headers (sampled from the submitted PDF)
SEX_FILL <- c(Male = "#C3DBAD", Female = "#DBC1DC")

p <- ggplot(plot_df, aes(celltype, rep_label, size = logp, fill = direction)) +
  geom_point(shape = 21, color = "grey30", stroke = 0.3,
             position = position_dodge(width = 0.55)) +
  facet_grid(theme ~ sex, scales = "free_y", space = "free_y",
             labeller = labeller(theme = label_wrap_gen(18))) +
  scale_fill_manual(values = c(Upregulated = "#C0392B", Downregulated = "#2E6FBA")) +
  scale_size_continuous(range = c(1.5, 5), breaks = c(2, 5, 10),
                        labels = c("2", "5", ">= 10")) +
  scale_x_discrete(drop = FALSE) +
  labs(title = expression("Pathways enriched in" ~ italic("APOE4/4") ~ "versus" ~
                          italic("APOE3/3") ~ "DEGs at 18 months"),
       x = NULL, y = NULL, size = expression(-log[10] ~ "adjusted" ~ italic(p)),
       fill = "DEG direction") +
  guides(fill = guide_legend(override.aes = list(size = 4))) +
  theme_bw(base_size = 10) +
  theme(panel.grid.major = element_line(color = "grey92"),
        panel.grid.minor = element_blank(),
        panel.spacing.y = unit(2, "pt"),
        axis.text.y = element_text(size = 6.5, lineheight = 0.85),
        axis.text.x = element_text(angle = 45, hjust = 1),
        strip.background = element_rect(fill = "grey95"),
        strip.text.x = element_text(face = "bold", size = 11),
        strip.text.y = element_text(size = 7, angle = 0, lineheight = 0.9),
        plot.title = element_text(face = "bold", size = 12, hjust = 0.5,
                                  margin = margin(b = 8)),
        legend.position = "right")

# Color the Male/Female (top) strips like the original figure; theme (right) strips stay grey
gt <- ggplot_gtable(ggplot_build(p))
top_strips <- grep("strip-t", gt$layout$name)
for (k in seq_along(top_strips)) {
  strip <- gt$grobs[[top_strips[k]]]
  lab <- strip$grobs[[1]]$children[[2]]$children[[1]]$label
  fill <- SEX_FILL[[if (grepl("Male", lab)) "Male" else "Female"]]
  strip$grobs[[1]]$children[[1]]$gp$fill <- fill
  gt$grobs[[top_strips[k]]] <- strip
}

h <- max(7.8, length(rep_idx) * 0.165 + 2.3)
for (dir in c(file.path(root, "results", "figures"),
              file.path(root, "manuscript", "figures", "figures_reviews"))) {
  pdf(file.path(dir, "Fig3d_pathway_dotplot.pdf"), width = 10, height = h, useDingbats = FALSE)
  grid::grid.draw(gt); dev.off()
  png(file.path(dir, "Fig3d_pathway_dotplot.png"), width = 10, height = h,
      units = "in", res = 600)
  grid::grid.draw(gt); dev.off()
}
cat(sprintf("saved Fig3d_pathway_dotplot (%d rows, %d themes, height %.1f in)\n",
            length(rep_idx), length(themes), h))

# ---- compact version for the half-page Figure 3 slot (panel d next to panel e) ----
p2 <- p +
  labs(title = NULL) +
  scale_size_continuous(range = c(0.7, 2.6), breaks = c(2, 5, 10),
                        labels = c("2", "5", ">= 10")) +
  guides(fill = guide_legend(override.aes = list(size = 2.6), nrow = 1),
         size = guide_legend(nrow = 1)) +
  theme(axis.text.y = element_text(size = 5.1, lineheight = 0.72),
        axis.text.x = element_text(size = 6, angle = 45, hjust = 1),
        strip.text.x = element_text(face = "bold", size = 8),
        strip.text.y = element_text(size = 5.4, angle = 0, lineheight = 0.8),
        panel.spacing.y = unit(1.5, "pt"),
        legend.position = "bottom", legend.box = "horizontal",
        legend.title = element_text(size = 6.5), legend.text = element_text(size = 6),
        legend.key.size = unit(9, "pt"),
        legend.margin = margin(0, 4, 0, 4), legend.box.margin = margin(-6, 0, 0, 0),
        plot.margin = margin(2, 2, 2, 2))
gt2 <- ggplot_gtable(ggplot_build(p2))
top2 <- grep("strip-t", gt2$layout$name)
for (k in seq_along(top2)) {
  strip <- gt2$grobs[[top2[k]]]
  lab <- strip$grobs[[1]]$children[[2]]$children[[1]]$label
  fill <- SEX_FILL[[if (grepl("Male", lab)) "Male" else "Female"]]
  strip$grobs[[1]]$children[[1]]$gp$fill <- fill
  gt2$grobs[[top2[k]]] <- strip
}
for (dir in c(file.path(root, "results", "figures"),
              file.path(root, "manuscript", "figures", "figures_reviews"))) {
  png(file.path(dir, "Fig3d_pathway_dotplot_compact.png"), width = 4.95, height = 4.8,
      units = "in", res = 600)
  grid::grid.draw(gt2); dev.off()
  pdf(file.path(dir, "Fig3d_pathway_dotplot_compact.pdf"), width = 4.95, height = 4.8,
      useDingbats = FALSE)
  grid::grid.draw(gt2); dev.off()
}
cat("saved Fig3d_pathway_dotplot_compact (4.95 x 4.8 in)\n")
