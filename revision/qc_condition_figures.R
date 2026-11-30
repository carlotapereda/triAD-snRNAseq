# QC consistency across conditions (Reviewer 3, Major point 1)
# Panels p-u of Extended Data Figure 1, built from the exported per-nucleus metadata
# (results/figures/cell_metadata.rds), so no 19 GB object load is needed.
#
# Metrics: nuclei per library, UMIs/nucleus, genes/nucleus, percent mito,
# library complexity (log10 genes per UMI), fraction flagged low quality
# (hybrid + negative module-score labels).
# Statistical unit = library (n = 47): three-way ANOVA (genotype x sex x age)
# on per-library summaries.

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

md <- readRDS("results/figures/cell_metadata.rds")

md <- md %>%
  mutate(
    age      = factor(age, levels = c("06Mo", "12Mo", "18Mo"),
                      labels = c("6 months", "12 months", "18 months")),
    genotype = factor(genotype, levels = c("E33", "E44"),
                      labels = c("APOE3/3", "APOE4/4")),
    sex      = factor(sex, levels = c("Female", "Male")),
    flagged  = celltype %in% c("hybrid", "negative")
  )

geno_cols <- c(`APOE3/3` = "#0072B2", `APOE4/4` = "#D55E00")

out_rev <- "manuscript/figures/figures_reviews"
out_res <- "results/figures"
dir.create("results/csv", showWarnings = FALSE, recursive = TRUE)

save_fig <- function(p, name, w, h) {
  for (d in c(out_rev, out_res))
    ggsave(file.path(d, name), p, width = w, height = h, dpi = 300, bg = "white")
}

## ---- per-library summary table -------------------------------------------
lib <- md %>%
  group_by(orig.ident, genotype, sex, age) %>%
  summarise(
    nuclei            = n(),
    median_UMIs       = median(nCount_RNA),
    median_genes      = median(nFeature_RNA),
    mean_percent_mt   = mean(percent.mt),
    median_complexity = median(log10GenesPerUMI),
    pct_flagged       = 100 * mean(flagged),
    .groups = "drop"
  )

write.csv(lib, "results/csv/QC_per_library_summary.csv", row.names = FALSE)

cond <- lib %>%
  group_by(genotype, sex, age) %>%
  summarise(
    n_libraries        = n(),
    total_nuclei       = sum(nuclei),
    mean_nuclei        = round(mean(nuclei)),
    mean_median_UMIs   = round(mean(median_UMIs)),
    mean_median_genes  = round(mean(median_genes)),
    mean_pct_mt        = signif(mean(mean_percent_mt), 3),
    mean_complexity    = signif(mean(median_complexity), 4),
    mean_pct_flagged   = signif(mean(pct_flagged), 3),
    .groups = "drop"
  )
write.csv(cond, "results/csv/QC_condition_summary.csv", row.names = FALSE)
print(as.data.frame(cond))

## ---- three-way ANOVA per metric (library-level) ---------------------------
metrics <- c("nuclei", "median_UMIs", "median_genes", "mean_percent_mt",
             "median_complexity", "pct_flagged")

anova_one <- function(metric) {
  fit <- lm(reformulate("genotype * sex * age", metric), data = lib)
  tab <- as.data.frame(anova(fit))
  tab$term   <- rownames(tab)
  tab$metric <- metric
  tab
}
aov_tab <- bind_rows(lapply(metrics, anova_one)) %>%
  filter(term != "Residuals") %>%
  select(metric, term, F.value = `F value`, p = `Pr(>F)`)
write.csv(aov_tab, "results/csv/QC_condition_anova.csv", row.names = FALSE)
print(aov_tab, digits = 3)

p_line <- function(metric) {
  main <- aov_tab %>% filter(metric == !!metric, term %in% c("genotype", "sex", "age"))
  int_min <- aov_tab %>% filter(metric == !!metric, grepl(":", term)) %>% pull(p) %>% min()
  sprintf("three-way ANOVA on libraries (n = 47): genotype p = %.2f, sex p = %.2f, age p = %.2f; all interactions p >= %.2f",
          main$p[main$term == "genotype"], main$p[main$term == "sex"],
          main$p[main$term == "age"], int_min)
}

base_thm <- theme_bw(base_size = 11) +
  theme(plot.subtitle = element_text(size = 8.5, color = "grey30"),
        strip.background = element_rect(fill = "grey93"),
        legend.position = "bottom")

## ---- p: nuclei recovered per library -------------------------------------
pp <- ggplot(lib, aes(reorder(orig.ident, -nuclei), nuclei,
                      fill = genotype, alpha = sex)) +
  geom_col() +
  facet_grid(~ age, scales = "free_x", space = "free") +
  scale_fill_manual(values = geno_cols, name = NULL) +
  scale_alpha_manual(values = c(Female = 1, Male = 0.55), name = NULL) +
  base_thm +
  theme(axis.text.x = element_text(angle = 90, size = 5.5, hjust = 1, vjust = 0.5)) +
  labs(x = NULL, y = "nuclei recovered",
       title = "Nuclei recovered per library",
       subtitle = p_line("nuclei"))
save_fig(pp, "SuppFig1p_nuclei_per_library.png", 11, 4.6)

## ---- helper for cell-level violins ---------------------------------------
violin_panel <- function(var, ylab, title, metric, logy = FALSE) {
  medvar <- switch(metric, median_UMIs = "median_UMIs",
                   median_genes = "median_genes",
                   median_complexity = "median_complexity")
  p <- ggplot(md, aes(sex, .data[[var]], fill = genotype)) +
    geom_violin(scale = "width", linewidth = 0.25,
                position = position_dodge(width = 0.9)) +
    geom_point(data = lib, aes(sex, .data[[medvar]], group = genotype),
               position = position_dodge(width = 0.9),
               shape = 23, size = 1.6, fill = "white", stroke = 0.5) +
    facet_grid(~ age) +
    scale_fill_manual(values = geno_cols, name = NULL) +
    base_thm +
    labs(x = NULL, y = ylab, title = title, subtitle = p_line(metric))
  if (logy) p <- p + scale_y_log10()
  p
}

## ---- q: UMIs per nucleus --------------------------------------------------
pq <- violin_panel("nCount_RNA", "UMIs per nucleus",
                   "Sequencing depth (UMIs per nucleus); white diamonds = library medians",
                   "median_UMIs", logy = TRUE)
save_fig(pq, "SuppFig1q_UMIs_per_nucleus_by_condition.png", 9, 4.4)

## ---- r: genes per nucleus -------------------------------------------------
pr <- violin_panel("nFeature_RNA", "genes per nucleus",
                   "Genes detected per nucleus; white diamonds = library medians",
                   "median_genes", logy = TRUE)
save_fig(pr, "SuppFig1r_genes_per_nucleus_by_condition.png", 9, 4.4)

## ---- s: percent mito (library means; distributions collapse at zero) ------
ps <- ggplot(lib, aes(sex, mean_percent_mt, fill = genotype)) +
  geom_boxplot(position = position_dodge(width = 0.9), outlier.shape = NA,
               linewidth = 0.3, width = 0.7) +
  geom_point(position = position_jitterdodge(dodge.width = 0.9, jitter.width = 0.12),
             shape = 21, size = 1.8, stroke = 0.4) +
  facet_grid(~ age) +
  scale_fill_manual(values = geno_cols, name = NULL) +
  base_thm +
  labs(x = NULL, y = "mean % mitochondrial UMIs per library",
       title = "Mitochondrial content (each point = one library)",
       subtitle = p_line("mean_percent_mt"))
save_fig(ps, "SuppFig1s_percent_mito_by_condition.png", 9, 4.4)

## ---- t: library complexity ------------------------------------------------
pt <- violin_panel("log10GenesPerUMI", "log10 genes per UMI",
                   "Library complexity; white diamonds = library medians",
                   "median_complexity")
save_fig(pt, "SuppFig1t_library_complexity_by_condition.png", 9, 4.4)

## ---- u: fraction flagged low quality -------------------------------------
pu <- ggplot(lib, aes(sex, pct_flagged, fill = genotype)) +
  geom_boxplot(position = position_dodge(width = 0.9), outlier.shape = NA,
               linewidth = 0.3, width = 0.7) +
  geom_point(position = position_jitterdodge(dodge.width = 0.9, jitter.width = 0.12),
             shape = 21, size = 1.8, stroke = 0.4) +
  facet_grid(~ age) +
  scale_fill_manual(values = geno_cols, name = NULL) +
  base_thm +
  labs(x = NULL, y = "% nuclei flagged (hybrid + negative)",
       title = "Fraction of nuclei flagged as low quality (each point = one library)",
       subtitle = p_line("pct_flagged"))
save_fig(pu, "SuppFig1u_fraction_low_quality_by_condition.png", 9, 4.4)

cat("\nOverall numbers for the response letter:\n")
cat(sprintf("total nuclei: %d across %d libraries\n", nrow(md), nrow(lib)))
cat(sprintf("nuclei per library: median %d (range %d-%d)\n",
            median(lib$nuclei), min(lib$nuclei), max(lib$nuclei)))
cat(sprintf("median UMIs per nucleus, per-library range: %d-%d (overall median %d)\n",
            min(lib$median_UMIs), max(lib$median_UMIs), median(md$nCount_RNA)))
cat(sprintf("median genes per nucleus, per-library range: %d-%d (overall median %d)\n",
            min(lib$median_genes), max(lib$median_genes), median(md$nFeature_RNA)))
cat(sprintf("mean %%mito per library: %.3f-%.3f\n",
            min(lib$mean_percent_mt), max(lib$mean_percent_mt)))
cat(sprintf("%%flagged per library: %.2f-%.2f (overall %.2f%%)\n",
            min(lib$pct_flagged), max(lib$pct_flagged), 100 * mean(md$flagged)))
