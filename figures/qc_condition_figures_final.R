# Final-size (printed-size) versions of Extended Data Fig. 1 QC panels p, q, r, s, u.
# Same data, statistics, encodings and colours as qc_condition_figures.R; only size, fonts and
# layout change (6 pt text, 7 pt titles, ANOVA line wrapped). Writes nothing to results/csv.
# Output: manuscript/figures/figures_reviews/final_size/SupFig1{p,q,r,s,u}_*.{pdf,png}
# Run from the repo root:  Rscript --vanilla figures/qc_condition_figures_final.R

suppressPackageStartupMessages({ library(dplyr); library(ggplot2) })
source("figures/figstyle.R")

md <- readRDS("results/figures/cell_metadata.rds") %>%
  mutate(
    age      = factor(age, levels = c("06Mo", "12Mo", "18Mo"),
                      labels = c("6 months", "12 months", "18 months")),
    genotype = factor(genotype, levels = c("E33", "E44"), labels = c("APOE3/3", "APOE4/4")),
    sex      = factor(sex, levels = c("Female", "Male")),
    flagged  = celltype %in% c("hybrid", "negative"))
geno_cols <- c(`APOE3/3` = "#0072B2", `APOE4/4` = "#D55E00")

lib <- md %>%
  group_by(orig.ident, genotype, sex, age) %>%
  summarise(nuclei = n(), median_UMIs = median(nCount_RNA), median_genes = median(nFeature_RNA),
            mean_percent_mt = mean(percent.mt), median_complexity = median(log10GenesPerUMI),
            pct_flagged = 100 * mean(flagged), .groups = "drop")

anova_one <- function(metric) {
  tab <- as.data.frame(anova(lm(reformulate("genotype * sex * age", metric), data = lib)))
  tab$term <- rownames(tab); tab$metric <- metric; tab
}
aov_tab <- bind_rows(lapply(c("nuclei", "median_UMIs", "median_genes", "mean_percent_mt",
                              "pct_flagged"), anova_one)) %>%
  filter(term != "Residuals") %>% select(metric, term, p = `Pr(>F)`)

p_line <- function(metric, wrap = TRUE) {
  main <- aov_tab %>% filter(metric == !!metric, term %in% c("genotype", "sex", "age"))
  int_min <- aov_tab %>% filter(metric == !!metric, grepl(":", term)) %>% pull(p) %>% min()
  sprintf("Three-way ANOVA on libraries (n = 47): genotype p = %.2f,%ssex p = %.2f, age p = %.2f; all interactions p ≥ %.2f",
          main$p[main$term == "genotype"], if (wrap) "\n" else " ", main$p[main$term == "sex"],
          main$p[main$term == "age"], int_min)
}

thm <- theme_pub() +
  theme(panel.border = element_rect(fill = NA, colour = "black", linewidth = LW),
        axis.line = element_blank(),
        plot.subtitle = element_text(size = 6, colour = "grey30", hjust = 0,
                                     lineheight = 1, margin = margin(b = 2)),
        legend.position = "bottom", legend.margin = margin(0, 0, 0, 0),
        legend.box.spacing = unit(1, "mm"), legend.key.size = unit(2.5, "mm"),
        legend.spacing.x = unit(1, "mm"),
        panel.spacing = unit(1, "mm"))

## ---- p: nuclei recovered per library (180 x 65 mm) ------------------------------------
pp <- ggplot(lib, aes(reorder(orig.ident, -nuclei), nuclei, fill = genotype, alpha = sex)) +
  geom_col(width = 0.8) +
  facet_grid(~ age, scales = "free_x", space = "free") +
  scale_fill_manual(values = geno_cols, name = NULL) +
  scale_alpha_manual(values = c(Female = 1, Male = 0.55), name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.04))) +
  thm +
  theme(axis.text.x = element_text(angle = 90, size = 5.5, hjust = 1, vjust = 0.5)) +
  labs(x = NULL, y = "Nuclei recovered", subtitle = p_line("nuclei", wrap = FALSE))
save_pub(pp, "SupFig1p_nuclei_per_library", FULL, 65)

## ---- violins (88 x 50 mm) --------------------------------------------------------------
violin_panel <- function(var, ylab, title, metric) {
  ggplot(md, aes(sex, .data[[var]], fill = genotype)) +
    geom_violin(scale = "width", linewidth = LW, position = position_dodge(width = 0.9)) +
    geom_point(data = lib, aes(sex, .data[[metric]], group = genotype),
               position = position_dodge(width = 0.9),
               shape = 23, size = 0.9, fill = "white", stroke = 0.3) +
    facet_grid(~ age) +
    scale_fill_manual(values = geno_cols, name = NULL) +
    scale_y_log10() +
    thm + labs(x = NULL, y = ylab, title = title, subtitle = p_line(metric))
}
save_pub(violin_panel("nCount_RNA", "UMIs per nucleus",
                      "Sequencing depth; white diamonds = library medians", "median_UMIs"),
         "SupFig1q_UMIs_per_nucleus_by_condition", HALF, 50)
save_pub(violin_panel("nFeature_RNA", "Genes per nucleus",
                      "Genes detected per nucleus; white diamonds = library medians", "median_genes"),
         "SupFig1r_genes_per_nucleus_by_condition", HALF, 50)

## ---- library-level boxplots (88 x 50 mm) ------------------------------------------------
box_panel <- function(var, ylab, title) {
  set.seed(1)
  ggplot(lib, aes(sex, .data[[var]], fill = genotype)) +
    geom_boxplot(position = position_dodge(width = 0.9), outlier.shape = NA,
                 linewidth = LW, width = 0.7) +
    geom_point(position = position_jitterdodge(dodge.width = 0.9, jitter.width = 0.12, seed = 1),
               shape = 21, size = 0.9, stroke = 0.25) +
    facet_grid(~ age) +
    scale_fill_manual(values = geno_cols, name = NULL) +
    thm + labs(x = NULL, y = ylab, title = title, subtitle = p_line(var))
}
save_pub(box_panel("mean_percent_mt", "Mean % mitochondrial UMIs\nper library",
                   "Mitochondrial content (each point = one library)"),
         "SupFig1s_percent_mito_by_condition", HALF, 50)
save_pub(box_panel("pct_flagged", "% nuclei flagged\n(hybrid + negative)",
                   "Nuclei flagged as low quality (each point = one library)"),
         "SupFig1u_fraction_low_quality_by_condition", HALF, 50)
