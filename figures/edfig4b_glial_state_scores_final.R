# Final-size (180 x 72 mm) version of Extended Data Fig. 4b (DAM / DAA / DAO module scores).
# Same data, library-level three-way ANOVA, shared y axis, encodings and colours as
# edfig4b_glial_state_scores.R; only size, fonts and layout change (subtitle wrapped onto three
# lines at 6 pt). Writes nothing to results/csv.
# Output: manuscript/figures/figures_reviews/final_size/SupFig4b_DAM_DAA_DAO_disease_state_scores.{pdf,png}
# Run from the repo root:  Rscript --vanilla figures/edfig4b_glial_state_scores_final.R

suppressPackageStartupMessages({ library(dplyr); library(ggplot2); library(patchwork) })
source("figures/figstyle.R")

md <- readRDS("results/figures/glial_state_metadata.rds") %>%
  mutate(age      = factor(age, levels = c("06Mo", "12Mo", "18Mo"),
                           labels = c("6 months", "12 months", "18 months")),
         genotype = factor(genotype, levels = c("E33", "E44"), labels = c("APOE3/3", "APOE4/4")),
         sex      = factor(sex, levels = c("Female", "Male")))
geno_cols <- c(`APOE3/3` = "#0072B2", `APOE4/4` = "#D55E00")
y_lim <- c(-0.5, 1)

states <- list(
  list(ct = "mic", score = "DAM1", label = "Microglia",        sig = "DAM"),
  list(ct = "ast", score = "DAA1", label = "Astrocytes",       sig = "DAA"),
  list(ct = "oli", score = "DAO1", label = "Oligodendrocytes", sig = "DAO"))

panels <- list()
for (s in states) {
  cells <- md %>% filter(celltype == s$ct)
  lib <- cells %>% group_by(orig.ident, genotype, sex, age) %>%
    summarise(score = mean(.data[[s$score]]), .groups = "drop")
  tab <- as.data.frame(summary(aov(score ~ genotype * sex * age, data = lib))[[1]])
  tab$term <- trimws(rownames(tab))
  tab <- tab %>% filter(term != "Residuals") %>% transmute(term, p = `Pr(>F)`)
  main <- tab %>% filter(term %in% c("genotype", "sex", "age"))
  int_min <- tab %>% filter(grepl(":", term)) %>% pull(p) %>% min()
  sub <- sprintf(
    "%s nuclei, %d libraries. Three-way ANOVA on\nlibrary means: genotype p = %.2f, sex p = %.2f,\nage p = %.2f, all interactions p ≥ %.2f",
    format(nrow(cells), big.mark = ","), nrow(lib),
    main$p[main$term == "genotype"], main$p[main$term == "sex"],
    main$p[main$term == "age"], int_min)

  panels[[s$sig]] <- ggplot(cells, aes(sex, .data[[s$score]], fill = genotype)) +
    geom_boxplot(outlier.shape = NA, linewidth = LW,
                 position = position_dodge(width = 0.8), width = 0.7) +
    facet_grid(~ age) +
    coord_cartesian(ylim = y_lim) +
    scale_fill_manual(values = geno_cols, name = NULL) +
    theme_pub() +
    theme(panel.border = element_rect(fill = NA, colour = "black", linewidth = LW),
          axis.line = element_blank(), panel.spacing = unit(1, "mm"),
          plot.subtitle = element_text(size = 6, colour = "grey30", hjust = 0, lineheight = 1,
                                       margin = margin(b = 2)),
          plot.margin = margin(2, 4, 2, 2)) +
    labs(x = NULL, y = paste(s$sig, "module score"),
         title = sprintf("%s: %s score", s$label, s$sig), subtitle = sub)
}

p <- panels$DAM + panels$DAA + panels$DAO +
  plot_layout(ncol = 3, guides = "collect") &
  theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0),
        legend.box.spacing = unit(1, "mm"))
save_pub(p, "SupFig4b_DAM_DAA_DAO_disease_state_scores", FULL, 72)
