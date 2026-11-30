## Concordance between the cell-level MAST analysis and the pseudobulk limma-voom
## analysis, and effect-size support for the oligodendrocyte sex bias.
##
## The point of this script is that agreement should be judged on effect sizes and
## direction, not only on which genes cross a significance threshold.
##
## Run after pseudobulk_interaction_DE.R:
##   Rscript --vanilla revision/pseudobulk_mast_concordance.R

suppressMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

root    <- "."  # repository root (run from the repository root)
out_csv <- file.path(root, "results", "pseudobulk")
out_fig <- file.path(root, "results", "figures")

CELLTYPES <- c("Astrocytes", "Excitatory.Neurons", "Inhibitory.Neurons", "Microglia",
               "Oligodendrocyte.Precursor", "Oligodendrocytes")

pb <- read.csv(file.path(out_csv, "pseudobulk_limma_all_contrasts.csv"),
               stringsAsFactors = FALSE) %>%
  dplyr::filter(grepl("^APOE4_effect", contrast)) %>%
  dplyr::mutate(sex = sub("^APOE4_effect_([^_]+)_.*$", "\\1", contrast),
                age = sub("^APOE4_effect_[^_]+_", "", contrast)) %>%
  dplyr::select(cell_type, sex, age, gene,
                logFC_pb = logFC, p_pb = P.Value, fdr_pb = adj.P.Val)

mast <- read.csv(file.path(out_csv, "singleDEGs_nocutoff.csv"), stringsAsFactors = FALSE) %>%
  dplyr::filter(cell_type %in% CELLTYPES) %>%
  dplyr::select(cell_type, sex, age, gene,
                logFC_mast = avg_log2FC, p_mast = p_val, fdr_mast = p_val_adj)

j <- dplyr::inner_join(mast, pb, by = c("cell_type", "sex", "age", "gene"))

## -------------------------------------------------- concordance per stratum ----

conc <- j %>%
  dplyr::group_by(cell_type, sex, age) %>%
  dplyr::summarise(
    n_shared          = dplyr::n(),
    pearson           = cor(logFC_mast, logFC_pb),
    spearman          = cor(logFC_mast, logFC_pb, method = "spearman"),
    sign_agree_pct    = 100 * mean(sign(logFC_mast) == sign(logFC_pb)),
    n_mast_sig        = sum(fdr_mast < 0.05),
    ## Of the MAST DEGs, how many at least point the same way in pseudobulk, and how
    ## many also reach nominal significance there? This is the replication rate.
    mast_sig_same_dir_pct = 100 * mean(sign(logFC_mast[fdr_mast < 0.05]) ==
                                       sign(logFC_pb[fdr_mast < 0.05])),
    mast_sig_nominal_pb_pct = 100 * mean(p_pb[fdr_mast < 0.05] < 0.05 &
                                         sign(logFC_mast[fdr_mast < 0.05]) ==
                                         sign(logFC_pb[fdr_mast < 0.05])),
    .groups = "drop") %>%
  dplyr::arrange(cell_type, sex, age)

write.csv(conc, file.path(out_csv, "MAST_vs_pseudobulk_concordance.csv"), row.names = FALSE)

cat("\n=== MAST vs pseudobulk logFC concordance, all shared genes ===\n")
print(as.data.frame(conc %>%
  dplyr::mutate(across(where(is.numeric), ~ round(.x, 2)))), row.names = FALSE)

## ------------------------------------------- oligodendrocyte effect sizes ----

## Reviewer asks for effect-size based comparison rather than DEG counts. For each
## sex and age, summarize the magnitude of the APOE4 effect in oligodendrocytes and
## test whether male effect magnitudes exceed female ones gene by gene.
oli <- pb %>% dplyr::filter(cell_type == "Oligodendrocytes")

oli_wide <- oli %>%
  dplyr::select(gene, age, sex, logFC_pb) %>%
  tidyr::pivot_wider(names_from = sex, values_from = logFC_pb) %>%
  dplyr::filter(!is.na(Female), !is.na(Male))

oli_mag <- oli_wide %>%
  dplyr::group_by(age) %>%
  dplyr::summarise(
    n_genes             = dplyr::n(),
    median_abs_female   = median(abs(Female)),
    median_abs_male     = median(abs(Male)),
    ratio_male_female   = median(abs(Male)) / median(abs(Female)),
    pct_male_larger     = 100 * mean(abs(Male) > abs(Female)),
    wilcox_p            = wilcox.test(abs(Male), abs(Female), paired = TRUE)$p.value,
    .groups = "drop")

write.csv(oli_mag, file.path(out_csv, "oligo_effectsize_male_vs_female.csv"),
          row.names = FALSE)

cat("\n=== Oligodendrocyte APOE4 effect magnitude, male vs female (pseudobulk) ===\n")
print(as.data.frame(oli_mag %>%
  dplyr::mutate(across(c(median_abs_female, median_abs_male, ratio_male_female,
                         pct_male_larger), ~ round(.x, 3)),
                wilcox_p = signif(wilcox_p, 3))), row.names = FALSE)

## Same magnitude comparison for every cell type, so the oligodendrocyte result can
## be placed in context rather than reported alone.
all_mag <- pb %>%
  dplyr::select(cell_type, gene, age, sex, logFC_pb) %>%
  tidyr::pivot_wider(names_from = sex, values_from = logFC_pb) %>%
  dplyr::filter(!is.na(Female), !is.na(Male)) %>%
  dplyr::group_by(cell_type, age) %>%
  dplyr::summarise(
    n_genes           = dplyr::n(),
    median_abs_female = median(abs(Female)),
    median_abs_male   = median(abs(Male)),
    ratio_male_female = median(abs(Male)) / median(abs(Female)),
    pct_male_larger   = 100 * mean(abs(Male) > abs(Female)),
    wilcox_p          = wilcox.test(abs(Male), abs(Female), paired = TRUE)$p.value,
    .groups = "drop")
write.csv(all_mag, file.path(out_csv, "effectsize_male_vs_female_all_celltypes.csv"),
          row.names = FALSE)

cat("\n=== Effect magnitude male vs female, all cell types (pseudobulk) ===\n")
print(as.data.frame(all_mag %>%
  dplyr::mutate(across(c(median_abs_female, median_abs_male, ratio_male_female,
                         pct_male_larger), ~ round(.x, 3)),
                wilcox_p = signif(wilcox_p, 3))), row.names = FALSE)

## ------------------------------------------- top interaction genes to name ----

int <- read.csv(file.path(out_csv, "pseudobulk_limma_all_contrasts.csv"),
                stringsAsFactors = FALSE) %>%
  dplyr::filter(contrast == "genotype_x_sex_12Mo",
                cell_type %in% c("Oligodendrocytes", "Astrocytes",
                                 "Oligodendrocyte.Precursor")) %>%
  dplyr::filter(adj.P.Val < 0.05) %>%
  dplyr::arrange(cell_type, adj.P.Val)

write.csv(int, file.path(out_csv, "significant_genotype_x_sex_12Mo_genes.csv"),
          row.names = FALSE)

cat("\n=== Significant genotype x sex genes at 12 months (FDR < 0.05 within cell type) ===\n")
for (ct in unique(int$cell_type)) {
  sub <- dplyr::filter(int, cell_type == ct)
  cat("\n", ct, " (", nrow(sub), " genes). Top 15:\n", sep = "")
  print(as.data.frame(sub %>%
    dplyr::slice_head(n = 15) %>%
    dplyr::mutate(logFC = round(logFC, 3), adj.P.Val = signif(adj.P.Val, 3)) %>%
    dplyr::select(gene, logFC, P.Value, adj.P.Val)), row.names = FALSE)
}

## ------------------------------------------------------------------ figure ----

## Scatter of MAST vs pseudobulk logFC, one panel per cell type and age, split by sex.
lab <- conc %>%
  dplyr::mutate(label = sprintf("r = %.2f", pearson))

p <- ggplot(j, aes(logFC_mast, logFC_pb)) +
  geom_hline(yintercept = 0, colour = "grey75", linewidth = 0.25) +
  geom_vline(xintercept = 0, colour = "grey75", linewidth = 0.25) +
  geom_point(size = 0.3, alpha = 0.25, colour = "grey35") +
  geom_point(data = dplyr::filter(j, fdr_mast < 0.05, fdr_pb < 0.05),
             size = 0.5, alpha = 0.8, colour = "#D55E00") +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE,
              colour = "#0072B2", linewidth = 0.45) +
  geom_text(data = lab, aes(x = -Inf, y = Inf, label = label),
            hjust = -0.15, vjust = 1.3, size = 2.3, inherit.aes = FALSE) +
  facet_grid(cell_type ~ sex + age, scales = "free") +
  labs(title = "Cell-level MAST vs pseudobulk log2 fold change, APOE4/4 vs APOE3/3",
       subtitle = "Orange points are significant by both methods; blue line is the linear fit",
       x = "log2FC, MAST (cell-level)", y = "log2FC, pseudobulk (limma-voom)") +
  theme_bw(base_size = 7) +
  theme(strip.text.y = element_text(angle = 0), panel.grid.minor = element_blank())

ggsave(file.path(out_fig, "SuppFig3_MAST_vs_pseudobulk_logFC.png"), p,
       width = 9.5, height = 8, dpi = 300)
ggsave(file.path(out_fig, "SuppFig3_MAST_vs_pseudobulk_logFC.pdf"), p,
       width = 9.5, height = 8)

cat("\nDone.\n")
