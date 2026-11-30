# Figure 3a: stacked up/down DEG counts per cell type, stratified by sex and age.
# The submitted panel was drawn in Prism; this regenerates it in R from sDEG.csv
# so the figure is reproducible from deposited code.
# Run: Rscript figures/fig3a_DEG_counts.R

library(ggplot2)
library(dplyr)

sdeg <- read.csv("data/original_DEGs/sDEG.csv")

celltype_label <- c(
  "Excitatory.Neurons"        = "Ex.Neu",
  "Inhibitory.Neurons"        = "In.Neu",
  "Astrocytes"                = "Ast",
  "Microglia"                 = "Mic",
  "Oligodendrocytes"          = "Oli",
  "Oligodendrocyte.Precursor" = "OPC"
)

age_label <- c(
  "06Mo" = "6 mos - APOE4/4 vs APOE3/3 DEGs",
  "12Mo" = "12 mos - APOE4/4 vs APOE3/3 DEGs",
  "18Mo" = "18 mos - APOE4/4 vs APOE3/3 DEGs"
)

counts <- sdeg %>%
  filter(celltype %in% names(celltype_label)) %>%
  mutate(direction = ifelse(dir == "pos", "upregulated", "downregulated")) %>%
  count(age, sex, celltype, direction, name = "gene_counts") %>%
  tidyr::complete(age, sex, celltype, direction, fill = list(gene_counts = 0))

# bar label: "Male Oli", "Female Oli", ... ordered cell type first, male above female
counts <- counts %>%
  mutate(
    ct  = factor(celltype_label[celltype], levels = celltype_label),
    bar = paste(sex, ct)
  )

# a blank spacer level after each Male/Female pair reproduces the gap between cell types
bar_levels <- unlist(lapply(seq_along(celltype_label), function(i) {
  x <- celltype_label[i]
  c(paste(c("Male", "Female"), x), paste0("__spacer", i))
}))
bar_levels <- head(bar_levels, -1)  # no trailing gap
# ggplot draws the first factor level at the bottom, so reverse for top-down order
counts$bar <- factor(counts$bar, levels = rev(bar_levels))
bar_labels <- ifelse(grepl("^__spacer", rev(bar_levels)), "", rev(bar_levels))

counts$age <- factor(counts$age, levels = names(age_label), labels = age_label)
counts$direction <- factor(counts$direction, levels = c("upregulated", "downregulated"))

p <- ggplot(counts, aes(x = gene_counts, y = bar, fill = direction)) +
  geom_col(width = 0.75, color = "black", linewidth = 0.25,
           position = position_stack(reverse = TRUE)) +
  facet_wrap(~age, nrow = 1, scales = "free_x") +
  scale_fill_manual(values = c(upregulated = "#ED2224", downregulated = "#2BA9E0")) +
  scale_y_discrete(drop = FALSE, labels = bar_labels) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.03))) +
  labs(x = "gene counts", y = NULL, fill = NULL) +
  theme_classic(base_size = 9) +
  theme(
    strip.background = element_blank(),
    strip.text       = element_text(size = 9),
    legend.position  = c(0.99, 0.03),
    legend.justification = c(1, 0),
    legend.text      = element_text(size = 7),
    legend.key.size  = unit(3, "mm"),
    panel.spacing    = unit(6, "mm")
  )

dir.create("results/figures", showWarnings = FALSE, recursive = TRUE)
ggsave("results/figures/Fig3a_DEG_counts.pdf", p, width = 10, height = 3.2)
ggsave("results/figures/Fig3a_DEG_counts.png", p, width = 10, height = 3.2, dpi = 300)

# write the underlying numbers so the panel can be checked against the Prism original
out <- counts %>%
  select(age, sex, celltype, direction, gene_counts) %>%
  arrange(age, celltype, sex, direction)
write.csv(out, "results/csv/Fig3a_DEG_counts.csv", row.names = FALSE)

print(out, n = 100)
