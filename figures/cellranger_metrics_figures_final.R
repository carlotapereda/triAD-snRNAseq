# Final-size (180 x 85 mm) version of the Cell Ranger library-metric panel
# (SuppFig1q_cellranger_metrics_by_condition). Same data, ANOVA, encodings and colours as
# cellranger_metrics_figures.R; only size, fonts and layout change (strip text wrapped onto
# three lines, legend moved into the empty eighth facet slot). Writes nothing to results/csv.
# Run from the repo root:  Rscript --vanilla figures/cellranger_metrics_figures_final.R

suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2) })
source("figures/figstyle.R")

cr <- read.csv("results/csv/cellranger_metrics_per_library.csv", check.names = FALSE)
qc <- read.csv("results/csv/QC_per_library_summary.csv")
lib <- cr %>%
  inner_join(qc %>% select(orig.ident, nuclei_retained = nuclei), by = "orig.ident") %>%
  mutate(age      = factor(age, levels = c("06Mo", "12Mo", "18Mo"),
                           labels = c("6 months", "12 months", "18 months")),
         genotype = factor(genotype, levels = c("E33", "E44"), labels = c("APOE3/3", "APOE4/4")),
         sex      = factor(sex, levels = c("Female", "Male")),
         reads_M  = Number_of_Reads / 1e6)
stopifnot(nrow(lib) == 47)
geno_cols <- c(`APOE3/3` = "#0072B2", `APOE4/4` = "#D55E00")

metrics <- c(
  reads_M                                      = "Total read pairs (millions)",
  Mean_Reads_per_Cell                          = "Mean reads per nucleus",
  Sequencing_Saturation                        = "Sequencing saturation (%)",
  Reads_Mapped_Confidently_to_Genome           = "Reads mapped confidently\nto genome (%)",
  Reads_Mapped_Confidently_to_Intronic_Regions = "Reads mapped to intronic regions (%)",
  Fraction_Reads_in_Cells                      = "Fraction of reads in nuclei (%)",
  Q30_Bases_in_RNA_Read                        = "Q30 bases in RNA read (%)")
show <- names(metrics)

aov_tab <- bind_rows(lapply(show, function(metric) {
  tab <- as.data.frame(anova(lm(reformulate("genotype * sex * age", metric), data = lib)))
  tab$term <- rownames(tab)
  tab %>% filter(term != "Residuals") %>% transmute(metric = metric, term, p = `Pr(>F)`)
}))
fp <- function(p) if (p < 0.01) sprintf("%.3f", p) else sprintf("%.2f", p)
p_line <- function(metric) {
  a <- aov_tab %>% filter(metric == !!metric)
  sprintf("genotype p = %s, sex p = %s,\nage p = %s; interactions p ≥ %s",
          fp(a$p[a$term == "genotype"]), fp(a$p[a$term == "sex"]), fp(a$p[a$term == "age"]),
          fp(min(a$p[grepl(":", a$term)])))
}

long <- lib %>% select(orig.ident, genotype, sex, age, all_of(show)) %>%
  pivot_longer(all_of(show), names_to = "metric", values_to = "value") %>%
  mutate(metric = factor(metric, levels = show,
                         labels = sapply(show, function(m) paste0(metrics[[m]], "\n", p_line(m)))))

pw <- ggplot(long, aes(sex, value, fill = genotype)) +
  geom_boxplot(position = position_dodge(width = 0.9), outlier.shape = NA,
               linewidth = LW, width = 0.7) +
  geom_point(aes(shape = age),
             position = position_jitterdodge(dodge.width = 0.9, jitter.width = 0.15, seed = 1),
             size = 0.8, stroke = 0.25) +
  facet_wrap(~ metric, scales = "free_y", ncol = 4) +
  scale_fill_manual(values = geno_cols, name = NULL) +
  scale_shape_manual(values = c(`6 months` = 21, `12 months` = 24, `18 months` = 22), name = NULL) +
  guides(fill = guide_legend(order = 1),
         shape = guide_legend(order = 2, override.aes = list(fill = "grey60", size = 1.5))) +
  theme_pub() +
  theme(panel.border = element_rect(fill = NA, colour = "black", linewidth = LW),
        axis.line = element_blank(),
        strip.text = element_text(size = 6, lineheight = 1, margin = margin(1, 1, 1, 1)),
        panel.spacing = unit(1.5, "mm"),
        legend.position = "inside", legend.position.inside = c(0.99, 0.2),
        legend.justification = c(1, 0.5), legend.box = "horizontal",
        legend.spacing.x = unit(3, "mm"), legend.key.size = unit(2.8, "mm")) +
  labs(x = NULL, y = NULL,
       title = "Cell Ranger library metrics across conditions (each point = one library, n = 47)")
save_pub(pw, "SuppFig1q_cellranger_metrics_by_condition", FULL, 85)
