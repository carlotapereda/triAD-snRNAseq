## Pseudobulk differential expression with formal genotype x sex and genotype x age
## interaction terms, per cell type.
##
## Answers three reviewer points:
##   (1) replicate the cell-level MAST analysis with a pseudobulk approach that treats
##       the library, not the nucleus, as the unit of replication;
##   (2) test formally whether APOE4 effects differ by sex or by age, rather than
##       inferring interaction from DEG counts in stratified comparisons;
##   (3) support the oligodendrocyte male-biased claim with effect sizes and an
##       interaction test rather than DEG counts alone.
##
## Input : results/pseudobulk/pseudo_seu.rds  (AggregateExpression over
##         genotype x sex x age x library x cell type; raw RNA counts)
## Method: edgeR TMM normalization + limma-voom with a group-means design
##         (12 genotype-sex-age groups), then explicit contrasts.
##
## Run: Rscript --vanilla revision/pseudobulk_interaction_DE.R

suppressMessages({
  library(Seurat)
  library(edgeR)
  library(limma)
  library(dplyr)
  library(ggplot2)
})

root    <- "."  # repository root (run from the repository root)
out_csv <- file.path(root, "results", "pseudobulk")
out_fig <- file.path(root, "results", "figures")
dir.create(out_csv, showWarnings = FALSE, recursive = TRUE)

## Choroid.Plexus is dropped: it has 1 to 3 libraries in several groups and is not a
## cell type the manuscript makes claims about. "remove" is the discarded label.
CELLTYPES <- c("Astrocytes", "Excitatory.Neurons", "Inhibitory.Neurons", "Microglia",
               "Oligodendrocyte.Precursor", "Oligodendrocytes")
AGES      <- c("06Mo", "12Mo", "18Mo")
SEXES     <- c("Female", "Male")

ps <- readRDS(file.path(out_csv, "pseudo_seu.rds"))
md <- ps@meta.data
counts_all <- LayerData(ps, assay = "RNA", layer = "counts")
rm(ps); invisible(gc())

md$group <- factor(paste(md$genotype, md$sex, md$age, sep = "_"))
GROUPS <- levels(md$group)

## ------------------------------------------------------------ contrasts ----
## Group-means design: every coefficient is a group mean, so each biological question
## becomes an explicit linear combination. g() builds the column name.
g <- function(geno, sex, age) paste(geno, sex, age, sep = "_")

## APOE4 effect within one sex and age (the stratified comparison in the manuscript).
strat_contrasts <- setNames(
  unlist(lapply(SEXES, function(s) lapply(AGES, function(a)
    sprintf("%s - %s", g("E44", s, a), g("E33", s, a))))),
  unlist(lapply(SEXES, function(s) lapply(AGES, function(a)
    sprintf("APOE4_effect_%s_%s", s, a)))))

## genotype x sex: does the APOE4 effect differ between males and females?
## Averaged over age, and within each age.
gxs_contrasts <- c(
  setNames(
    sprintf("((%s) - (%s))/3 - ((%s) - (%s))/3",
            paste(g("E44", "Male", AGES), collapse = " + "),
            paste(g("E33", "Male", AGES), collapse = " + "),
            paste(g("E44", "Female", AGES), collapse = " + "),
            paste(g("E33", "Female", AGES), collapse = " + ")),
    "genotype_x_sex_overall"),
  setNames(
    sapply(AGES, function(a) sprintf("(%s - %s) - (%s - %s)",
                                     g("E44", "Male", a),   g("E33", "Male", a),
                                     g("E44", "Female", a), g("E33", "Female", a))),
    paste0("genotype_x_sex_", AGES)))

## genotype x age: does the APOE4 effect change with age? 18 vs 06 months, averaged
## over sex, and within each sex.
gxa_contrasts <- c(
  setNames(
    sprintf("((%s + %s) - (%s + %s))/2 - ((%s + %s) - (%s + %s))/2",
            g("E44", "Male", "18Mo"), g("E44", "Female", "18Mo"),
            g("E33", "Male", "18Mo"), g("E33", "Female", "18Mo"),
            g("E44", "Male", "06Mo"), g("E44", "Female", "06Mo"),
            g("E33", "Male", "06Mo"), g("E33", "Female", "06Mo")),
    "genotype_x_age_18vs06_overall"),
  setNames(
    sapply(SEXES, function(s) sprintf("(%s - %s) - (%s - %s)",
                                      g("E44", s, "18Mo"), g("E33", s, "18Mo"),
                                      g("E44", s, "06Mo"), g("E33", s, "06Mo"))),
    paste0("genotype_x_age_18vs06_", SEXES)))

ALL_CONTRASTS <- c(strat_contrasts, gxs_contrasts, gxa_contrasts)

## ----------------------------------------------------------- fit models ----

res_list  <- list()
fit_stash <- list()

for (ct in CELLTYPES) {
  keep_s <- rownames(md)[md$cell_type_identity == ct]
  m      <- counts_all[, keep_s, drop = FALSE]
  smd    <- md[keep_s, ]
  smd$group <- droplevels(factor(as.character(smd$group), levels = GROUPS))

  if (!all(GROUPS %in% levels(smd$group))) {
    message("Skipping ", ct, ": missing groups")
    next
  }

  design <- model.matrix(~ 0 + group, data = smd)
  colnames(design) <- sub("^group", "", colnames(design))

  dge <- DGEList(counts = as.matrix(m), group = smd$group)
  keep_g <- filterByExpr(dge, design = design)
  dge <- dge[keep_g, , keep.lib.sizes = FALSE]
  dge <- calcNormFactors(dge, method = "TMM")

  ## voom with sample-quality weights: library sizes vary a lot across pseudobulk
  ## profiles because cell-type abundance differs between libraries.
  v   <- voomWithQualityWeights(dge, design, plot = FALSE)
  fit <- lmFit(v, design)

  cm  <- makeContrasts(contrasts = ALL_CONTRASTS, levels = design)
  colnames(cm) <- names(ALL_CONTRASTS)
  fit2 <- eBayes(contrasts.fit(fit, cm), robust = TRUE)

  fit_stash[[ct]] <- list(fit = fit2, n_genes = nrow(dge), n_samples = ncol(dge))

  for (cn in colnames(cm)) {
    tt <- topTable(fit2, coef = cn, number = Inf, sort.by = "none")
    tt$gene      <- rownames(tt)
    tt$cell_type <- ct
    tt$contrast  <- cn
    res_list[[paste(ct, cn)]] <- tt[, c("cell_type", "contrast", "gene", "logFC",
                                        "AveExpr", "t", "P.Value", "adj.P.Val")]
  }
  message("Fitted ", ct, ": ", nrow(dge), " genes, ", ncol(dge), " libraries")
}

res <- dplyr::bind_rows(res_list)
write.csv(res, file.path(out_csv, "pseudobulk_limma_all_contrasts.csv"), row.names = FALSE)

## ------------------------------------------------------------- summaries ----

## Per-cell-type FDR (each contrast within a cell type is its own family), which is
## how the stratified manuscript comparisons were corrected.
summ <- res %>%
  dplyr::group_by(cell_type, contrast) %>%
  dplyr::summarise(
    n_tested      = dplyr::n(),
    n_FDR05       = sum(adj.P.Val < 0.05),
    n_FDR05_up    = sum(adj.P.Val < 0.05 & logFC > 0),
    n_FDR05_down  = sum(adj.P.Val < 0.05 & logFC < 0),
    n_nominal_p05 = sum(P.Value < 0.05),
    min_FDR       = min(adj.P.Val),
    .groups = "drop")

## Global FDR across every gene, contrast and cell type: the strict view.
res$adj.P.Val_global <- p.adjust(res$P.Value, method = "BH")
summ_global <- res %>%
  dplyr::group_by(cell_type, contrast) %>%
  dplyr::summarise(n_global_FDR05 = sum(adj.P.Val_global < 0.05), .groups = "drop")
summ <- dplyr::left_join(summ, summ_global, by = c("cell_type", "contrast"))

write.csv(summ, file.path(out_csv, "pseudobulk_limma_summary.csv"), row.names = FALSE)

cat("\n=== APOE4 vs APOE3 within each sex and age (pseudobulk, per-cell-type FDR) ===\n")
print(as.data.frame(summ %>%
  dplyr::filter(grepl("^APOE4_effect", contrast)) %>%
  dplyr::select(cell_type, contrast, n_tested, n_FDR05, n_FDR05_up, n_FDR05_down)),
  row.names = FALSE)

cat("\n=== Formal interaction tests ===\n")
print(as.data.frame(summ %>%
  dplyr::filter(grepl("^genotype_x", contrast)) %>%
  dplyr::mutate(min_FDR = signif(min_FDR, 3)) %>%
  dplyr::select(cell_type, contrast, n_tested, n_FDR05, n_global_FDR05,
                n_nominal_p05, min_FDR)), row.names = FALSE)

## Top interaction genes worth naming in the response.
top_int <- res %>%
  dplyr::filter(grepl("^genotype_x_sex", contrast)) %>%
  dplyr::group_by(cell_type, contrast) %>%
  dplyr::slice_min(P.Value, n = 10, with_ties = FALSE) %>%
  dplyr::ungroup() %>%
  dplyr::arrange(cell_type, contrast, P.Value)
write.csv(top_int, file.path(out_csv, "pseudobulk_top_genotype_x_sex_genes.csv"),
          row.names = FALSE)

## ------------------------------------- pseudobulk vs MAST DEG count table ----

mast <- read.csv(file.path(out_csv, "singleDEGs_nocutoff.csv"), stringsAsFactors = FALSE)
mast_counts <- mast %>%
  dplyr::filter(cell_type %in% CELLTYPES, age %in% AGES, sex %in% SEXES,
                p_val_adj < 0.05) %>%
  dplyr::count(cell_type, sex, age, name = "n_DEG_MAST")

pb_counts <- summ %>%
  dplyr::filter(grepl("^APOE4_effect", contrast)) %>%
  dplyr::mutate(sex = sub("^APOE4_effect_([^_]+)_.*$", "\\1", contrast),
                age = sub("^APOE4_effect_[^_]+_", "", contrast)) %>%
  dplyr::select(cell_type, sex, age, n_DEG_pseudobulk = n_FDR05)

deg_compare <- dplyr::full_join(mast_counts, pb_counts,
                                by = c("cell_type", "sex", "age")) %>%
  tidyr::replace_na(list(n_DEG_MAST = 0, n_DEG_pseudobulk = 0)) %>%
  dplyr::arrange(cell_type, sex, age)
write.csv(deg_compare, file.path(out_csv, "DEG_counts_MAST_vs_pseudobulk.csv"),
          row.names = FALSE)

cat("\n=== DEG counts, cell-level MAST vs pseudobulk (FDR < 0.05) ===\n")
print(as.data.frame(deg_compare), row.names = FALSE)

## ---------------------------------------------------------------- figures ----

## Panel A: DEG counts side by side, showing the inflation the reviewer expects.
dc_long <- deg_compare %>%
  tidyr::pivot_longer(c(n_DEG_MAST, n_DEG_pseudobulk),
                      names_to = "method", values_to = "n_DEG") %>%
  dplyr::mutate(method = ifelse(method == "n_DEG_MAST",
                                "MAST (cell-level)", "Pseudobulk (limma-voom)"))

p_counts <- ggplot(dc_long, aes(age, n_DEG, fill = method)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.7) +
  geom_text(aes(label = n_DEG), position = position_dodge(width = 0.75),
            vjust = -0.25, size = 2.1) +
  facet_grid(sex ~ cell_type, scales = "free_y") +
  scale_fill_manual(values = c("MAST (cell-level)" = "#E69F00",
                               "Pseudobulk (limma-voom)" = "#0072B2"), name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.18))) +
  labs(title = "APOE4/4 vs APOE3/3 DEG counts by differential expression method",
       subtitle = "FDR < 0.05 within each cell type, sex and age stratum",
       x = "Age", y = "Number of DEGs") +
  theme_bw(base_size = 8) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank(),
        strip.text.x = element_text(size = 6.5))

ggsave(file.path(out_fig, "SuppFig3_DEG_counts_MAST_vs_pseudobulk.png"), p_counts,
       width = 9, height = 4.6, dpi = 300)
ggsave(file.path(out_fig, "SuppFig3_DEG_counts_MAST_vs_pseudobulk.pdf"), p_counts,
       width = 9, height = 4.6)

## Panel B: interaction test results, smallest FDR per cell type and contrast.
int_plot <- summ %>%
  dplyr::filter(grepl("^genotype_x", contrast)) %>%
  dplyr::mutate(neglog = -log10(pmax(min_FDR, 1e-12)),
                contrast = factor(contrast, levels = rev(unique(contrast))))

p_int <- ggplot(int_plot, aes(neglog, contrast, fill = n_FDR05 > 0)) +
  geom_col(width = 0.7) +
  geom_vline(xintercept = -log10(0.05), linetype = "dashed", colour = "red",
             linewidth = 0.4) +
  geom_text(aes(label = ifelse(n_FDR05 > 0, paste0(n_FDR05, " genes"), "")),
            hjust = -0.15, size = 2.2) +
  facet_wrap(~ cell_type, ncol = 3) +
  scale_fill_manual(values = c("FALSE" = "grey70", "TRUE" = "#0072B2"),
                    guide = "none") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.25))) +
  labs(title = "Formal genotype x sex and genotype x age interaction tests (pseudobulk)",
       subtitle = "Bar height is the smallest FDR in that test; dashed line is FDR = 0.05",
       x = expression(-log[10]~"(minimum FDR)"), y = NULL) +
  theme_bw(base_size = 8) +
  theme(panel.grid.minor = element_blank())

ggsave(file.path(out_fig, "SuppFig3_genotype_interaction_tests.png"), p_int,
       width = 9, height = 5, dpi = 300)
ggsave(file.path(out_fig, "SuppFig3_genotype_interaction_tests.pdf"), p_int,
       width = 9, height = 5)

## Panel C: oligodendrocyte effect sizes, male vs female, from the pseudobulk fit.
oli <- res %>%
  dplyr::filter(cell_type == "Oligodendrocytes", grepl("^APOE4_effect", contrast)) %>%
  dplyr::mutate(sex = sub("^APOE4_effect_([^_]+)_.*$", "\\1", contrast),
                age = sub("^APOE4_effect_[^_]+_", "", contrast))

p_oli <- ggplot(oli, aes(sex, logFC, fill = sex)) +
  geom_violin(scale = "width", linewidth = 0.25, alpha = 0.75) +
  geom_boxplot(width = 0.14, outlier.size = 0.15, linewidth = 0.25, fill = "white") +
  geom_hline(yintercept = 0, colour = "grey50", linewidth = 0.3) +
  facet_wrap(~ age) +
  scale_fill_manual(values = c(Female = "#C77CFF", Male = "#00BFC4"), guide = "none") +
  labs(title = "Oligodendrocyte APOE4/4 vs APOE3/3 effect sizes by sex (pseudobulk)",
       subtitle = "All genes passing expression filtering, not thresholded on significance",
       x = NULL, y = "log2 fold change (E44 vs E33)") +
  theme_bw(base_size = 8) +
  theme(panel.grid.minor = element_blank())

ggsave(file.path(out_fig, "SuppFig4_oligo_effectsize_by_sex.png"), p_oli,
       width = 6, height = 3.2, dpi = 300)
ggsave(file.path(out_fig, "SuppFig4_oligo_effectsize_by_sex.pdf"), p_oli,
       width = 6, height = 3.2)

## Magnitude of the APOE4 effect per stratum, for the "effect size not DEG count" point.
eff_summary <- res %>%
  dplyr::filter(grepl("^APOE4_effect", contrast)) %>%
  dplyr::mutate(sex = sub("^APOE4_effect_([^_]+)_.*$", "\\1", contrast),
                age = sub("^APOE4_effect_[^_]+_", "", contrast)) %>%
  dplyr::group_by(cell_type, sex, age) %>%
  dplyr::summarise(median_abs_logFC = median(abs(logFC)),
                   mean_abs_logFC   = mean(abs(logFC)),
                   q90_abs_logFC    = quantile(abs(logFC), 0.9),
                   .groups = "drop")
write.csv(eff_summary, file.path(out_csv, "pseudobulk_effectsize_summary.csv"),
          row.names = FALSE)

cat("\n=== Effect size magnitude per stratum (pseudobulk) ===\n")
print(as.data.frame(eff_summary %>%
  dplyr::mutate(across(where(is.numeric), ~ round(.x, 3)))), row.names = FALSE)

saveRDS(fit_stash, file.path(out_csv, "pseudobulk_limma_fits.rds"))
cat("\nDone. Tables and figures written to results/.\n")
