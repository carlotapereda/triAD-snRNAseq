## Female vs Male APOE4/4 vs APOE3/3 logFC correlation, per cell type and age.
## Answers the reviewer point on whether the reported sex differences reflect broadly
## divergent APOE4-associated transcriptional effects or arise from thresholding.
##
## Two tiers, both threshold-free:
##   MAST       (cell-level, original manuscript design) from singleDEGs_nocutoff.csv
##   pseudobulk (per-library DESeq2)                     from pseudobulk_DESeq2_allgenes.csv
##
## Run: Rscript --vanilla revision/logfc_sex_correlation.R

suppressMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

root    <- "."  # repository root (run from the repository root)
out_csv <- file.path(root, "results", "pseudobulk")
out_fig <- file.path(root, "results", "figures")
dir.create(out_csv, showWarnings = FALSE, recursive = TRUE)

CELLTYPES <- c("Astrocytes", "Excitatory.Neurons", "Inhibitory.Neurons", "Microglia",
               "Oligodendrocyte.Precursor", "Oligodendrocytes")
AGES      <- c("06Mo", "12Mo", "18Mo")

## ---------------------------------------------------------------- load ----

read_tier <- function(path, tier) {
  df <- read.csv(path, stringsAsFactors = FALSE)
  if (!"cell_type" %in% names(df) && "celltype" %in% names(df)) {
    df <- dplyr::rename(df, cell_type = celltype)
  }
  df %>%
    dplyr::select(gene, cell_type, age, sex, avg_log2FC, p_val, p_val_adj) %>%
    dplyr::filter(cell_type %in% CELLTYPES, age %in% AGES,
                  sex %in% c("Female", "Male"), !is.na(avg_log2FC)) %>%
    dplyr::mutate(tier = tier)
}

mast <- read_tier(file.path(out_csv, "singleDEGs_nocutoff.csv"), "MAST (cell-level)")
pb   <- read_tier(file.path(out_csv, "pseudobulk_DESeq2_allgenes.csv"), "Pseudobulk (DESeq2)")

## Third tier: the limma-voom pseudobulk fit from pseudobulk_interaction_DE.R, which is
## the model reported in the response. Two independent pseudobulk implementations
## agreeing is stronger than either alone.
lv_path <- file.path(out_csv, "pseudobulk_limma_all_contrasts.csv")
if (file.exists(lv_path)) {
  lv <- read.csv(lv_path, stringsAsFactors = FALSE) %>%
    dplyr::filter(grepl("^APOE4_effect", contrast)) %>%
    dplyr::mutate(sex = sub("^APOE4_effect_([^_]+)_.*$", "\\1", contrast),
                  age = sub("^APOE4_effect_[^_]+_", "", contrast),
                  tier = "Pseudobulk (limma-voom)") %>%
    dplyr::select(gene, cell_type, age, sex, avg_log2FC = logFC,
                  p_val = P.Value, p_val_adj = adj.P.Val, tier) %>%
    dplyr::filter(cell_type %in% CELLTYPES, age %in% AGES)
} else {
  lv <- NULL
  message("pseudobulk_limma_all_contrasts.csv not found; run pseudobulk_interaction_DE.R first")
}

## Pair Female and Male logFC for each gene within cell type and age.
pair_sexes <- function(df) {
  df %>%
    dplyr::select(tier, cell_type, age, gene, sex, avg_log2FC, p_val_adj) %>%
    tidyr::pivot_wider(names_from = sex,
                       values_from = c(avg_log2FC, p_val_adj)) %>%
    dplyr::filter(!is.na(avg_log2FC_Female), !is.na(avg_log2FC_Male))
}

paired <- dplyr::bind_rows(pair_sexes(mast), pair_sexes(pb))
if (!is.null(lv)) paired <- dplyr::bind_rows(paired, pair_sexes(lv))

## ------------------------------------------------------- correlations ----

## gene_set = "all"  : every gene tested in both sexes (threshold-free)
## gene_set = "sig"  : genes significant (FDR < 0.05) in at least one sex
cor_block <- function(d, gene_set) {
  if (gene_set == "sig") {
    d <- dplyr::filter(d,
                       (!is.na(p_val_adj_Female) & p_val_adj_Female < 0.05) |
                       (!is.na(p_val_adj_Male)   & p_val_adj_Male   < 0.05))
  }
  if (nrow(d) < 10) {
    return(data.frame(gene_set = gene_set, n_genes = nrow(d),
                      pearson = NA_real_, pearson_lo = NA_real_, pearson_hi = NA_real_,
                      pearson_p = NA_real_, spearman = NA_real_, spearman_p = NA_real_,
                      concordant_sign_pct = NA_real_))
  }
  pe <- suppressWarnings(cor.test(d$avg_log2FC_Female, d$avg_log2FC_Male, method = "pearson"))
  sp <- suppressWarnings(cor.test(d$avg_log2FC_Female, d$avg_log2FC_Male, method = "spearman",
                                  exact = FALSE))
  data.frame(
    gene_set   = gene_set,
    n_genes    = nrow(d),
    pearson    = unname(pe$estimate),
    pearson_lo = pe$conf.int[1],
    pearson_hi = pe$conf.int[2],
    pearson_p  = pe$p.value,
    spearman   = unname(sp$estimate),
    spearman_p = sp$p.value,
    concordant_sign_pct = 100 * mean(sign(d$avg_log2FC_Female) == sign(d$avg_log2FC_Male))
  )
}

cor_tbl <- paired %>%
  dplyr::group_by(tier, cell_type, age) %>%
  dplyr::group_modify(~ dplyr::bind_rows(cor_block(.x, "all"), cor_block(.x, "sig"))) %>%
  dplyr::ungroup() %>%
  dplyr::arrange(tier, cell_type, age, gene_set)

write.csv(cor_tbl, file.path(out_csv, "logfc_sex_correlation.csv"), row.names = FALSE)

cat("\n=== Female vs Male logFC correlation, all genes ===\n")
print(as.data.frame(cor_tbl %>%
  dplyr::filter(gene_set == "all") %>%
  dplyr::mutate(across(where(is.numeric), ~ round(.x, 3))) %>%
  dplyr::select(tier, cell_type, age, n_genes, pearson, pearson_lo, pearson_hi,
                spearman, concordant_sign_pct)), row.names = FALSE)

cat("\n=== Same, restricted to genes significant in at least one sex ===\n")
print(as.data.frame(cor_tbl %>%
  dplyr::filter(gene_set == "sig") %>%
  dplyr::mutate(across(where(is.numeric), ~ round(.x, 3))) %>%
  dplyr::select(tier, cell_type, age, n_genes, pearson, spearman,
                concordant_sign_pct)), row.names = FALSE)

## ------------------------------------------------------------ figures ----

lab_r <- cor_tbl %>%
  dplyr::filter(gene_set == "all") %>%
  dplyr::mutate(label = sprintf("r = %.2f\nn = %s", pearson, format(n_genes, big.mark = ",")))

## Colour points by where significance falls, which is the thresholding question.
paired <- paired %>%
  dplyr::mutate(
    sig_class = dplyr::case_when(
      !is.na(p_val_adj_Female) & p_val_adj_Female < 0.05 &
        !is.na(p_val_adj_Male) & p_val_adj_Male < 0.05 ~ "Both sexes",
      !is.na(p_val_adj_Female) & p_val_adj_Female < 0.05 ~ "Female only",
      !is.na(p_val_adj_Male)   & p_val_adj_Male   < 0.05 ~ "Male only",
      TRUE ~ "Neither"),
    sig_class = factor(sig_class, levels = c("Neither", "Female only", "Male only", "Both sexes")))

sig_cols <- c("Neither" = "grey80", "Female only" = "#C77CFF",
              "Male only" = "#00BFC4", "Both sexes" = "#F8766D")

make_grid <- function(tier_name, file_stem) {
  d <- dplyr::filter(paired, tier == tier_name) %>% dplyr::arrange(sig_class)
  l <- dplyr::filter(lab_r, tier == tier_name)
  if (nrow(d) == 0) return(invisible(NULL))
  rng <- range(c(d$avg_log2FC_Female, d$avg_log2FC_Male), finite = TRUE)
  p <- ggplot(d, aes(avg_log2FC_Female, avg_log2FC_Male)) +
    geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.3) +
    geom_vline(xintercept = 0, colour = "grey70", linewidth = 0.3) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed",
                colour = "grey50", linewidth = 0.3) +
    geom_point(aes(colour = sig_class), size = 0.45, alpha = 0.6) +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE,
                colour = "black", linewidth = 0.5) +
    geom_text(data = l, aes(x = rng[1], y = rng[2], label = label),
              hjust = 0, vjust = 1, size = 2.6, inherit.aes = FALSE) +
    scale_colour_manual(values = sig_cols, name = "FDR < 0.05 in") +
    facet_grid(cell_type ~ age) +
    labs(title = paste0("Female vs male APOE4/4 vs APOE3/3 log2FC, ", tier_name),
         subtitle = "All genes tested in both sexes; dashed line is y = x",
         x = "log2FC female (E44 vs E33)", y = "log2FC male (E44 vs E33)") +
    theme_bw(base_size = 8) +
    theme(strip.text.y = element_text(angle = 0),
          legend.position = "bottom",
          panel.grid.minor = element_blank()) +
    guides(colour = guide_legend(override.aes = list(size = 2, alpha = 1)))
  ggsave(file.path(out_fig, paste0(file_stem, ".png")), p,
         width = 7.2, height = 9.5, dpi = 300)
  ggsave(file.path(out_fig, paste0(file_stem, ".pdf")), p, width = 7.2, height = 9.5)
}

make_grid("MAST (cell-level)",       "SuppFig3_logFC_sex_correlation_MAST")
make_grid("Pseudobulk (DESeq2)",     "SuppFig3_logFC_sex_correlation_DESeq2")
make_grid("Pseudobulk (limma-voom)", "SuppFig3_logFC_sex_correlation_pseudobulk")

## Focus panel: oligodendrocytes and inhibitory neurons, MAST and limma-voom pseudobulk.
focus <- paired %>%
  dplyr::filter(cell_type %in% c("Oligodendrocytes", "Inhibitory.Neurons"),
                tier %in% c("MAST (cell-level)", "Pseudobulk (limma-voom)")) %>%
  dplyr::arrange(sig_class)
lab_f <- dplyr::filter(lab_r, cell_type %in% c("Oligodendrocytes", "Inhibitory.Neurons"),
                       tier %in% c("MAST (cell-level)", "Pseudobulk (limma-voom)"))

pf <- ggplot(focus, aes(avg_log2FC_Female, avg_log2FC_Male)) +
  geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.3) +
  geom_vline(xintercept = 0, colour = "grey70", linewidth = 0.3) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed",
              colour = "grey50", linewidth = 0.3) +
  geom_point(aes(colour = sig_class), size = 0.5, alpha = 0.6) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE,
              colour = "black", linewidth = 0.5) +
  geom_text(data = lab_f, aes(x = -Inf, y = Inf, label = label),
            hjust = -0.1, vjust = 1.2, size = 2.6, inherit.aes = FALSE) +
  scale_colour_manual(values = sig_cols, name = "FDR < 0.05 in") +
  facet_grid(tier + cell_type ~ age, scales = "free") +
  labs(title = "Female vs male APOE4/4 vs APOE3/3 log2FC in oligodendrocytes and inhibitory neurons",
       x = "log2FC female (E44 vs E33)", y = "log2FC male (E44 vs E33)") +
  theme_bw(base_size = 8) +
  theme(strip.text.y = element_text(angle = 0),
        legend.position = "bottom",
        panel.grid.minor = element_blank()) +
  guides(colour = guide_legend(override.aes = list(size = 2, alpha = 1)))

ggsave(file.path(out_fig, "SuppFig4_logFC_sex_correlation_oli_inh.png"), pf,
       width = 7.2, height = 7.5, dpi = 300)
ggsave(file.path(out_fig, "SuppFig4_logFC_sex_correlation_oli_inh.pdf"), pf,
       width = 7.2, height = 7.5)

## One figure per cell type, so each can be shown on its own rather than only as a
## panel in a six-row grid. Same layout as the oligodendrocyte and inhibitory neuron
## figure: the cell-level and pseudobulk tiers stacked over the three ages.
short_name <- c("Astrocytes"                = "astrocytes",
                "Excitatory.Neurons"        = "excitatory_neurons",
                "Inhibitory.Neurons"        = "inhibitory_neurons",
                "Microglia"                 = "microglia",
                "Oligodendrocyte.Precursor" = "OPC",
                "Oligodendrocytes"          = "oligodendrocytes")

pretty_name <- c("Astrocytes"                = "astrocytes",
                 "Excitatory.Neurons"        = "excitatory neurons",
                 "Inhibitory.Neurons"        = "inhibitory neurons",
                 "Microglia"                 = "microglia",
                 "Oligodendrocyte.Precursor" = "oligodendrocyte precursor cells",
                 "Oligodendrocytes"          = "oligodendrocytes")

TIERS_SHOWN <- c("MAST (cell-level)", "Pseudobulk (limma-voom)")

for (ct in CELLTYPES) {
  d <- paired %>%
    dplyr::filter(cell_type == ct, tier %in% TIERS_SHOWN) %>%
    dplyr::arrange(sig_class)
  if (nrow(d) == 0) next
  l <- dplyr::filter(lab_r, cell_type == ct, tier %in% TIERS_SHOWN)

  p_ct <- ggplot(d, aes(avg_log2FC_Female, avg_log2FC_Male)) +
    geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.3) +
    geom_vline(xintercept = 0, colour = "grey70", linewidth = 0.3) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed",
                colour = "grey50", linewidth = 0.3) +
    geom_point(aes(colour = sig_class), size = 0.5, alpha = 0.6) +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE,
                colour = "black", linewidth = 0.5) +
    geom_text(data = l, aes(x = -Inf, y = Inf, label = label),
              hjust = -0.1, vjust = 1.2, size = 2.6, inherit.aes = FALSE) +
    scale_colour_manual(values = sig_cols, name = "FDR < 0.05 in") +
    facet_grid(tier ~ age, scales = "free") +
    labs(title = paste0("Female vs male APOE4/4 vs APOE3/3 log2FC in ", pretty_name[[ct]]),
         subtitle = "All genes tested in both sexes, no significance filter; dashed line is y = x",
         x = "log2FC female (E44 vs E33)", y = "log2FC male (E44 vs E33)") +
    theme_bw(base_size = 8) +
    theme(strip.text.y = element_text(angle = 0),
          legend.position = "bottom",
          panel.grid.minor = element_blank()) +
    guides(colour = guide_legend(override.aes = list(size = 2, alpha = 1)))

  stem <- paste0("SuppFig3_logFC_sex_correlation_", short_name[[ct]])
  ggsave(file.path(out_fig, paste0(stem, ".png")), p_ct,
         width = 7.2, height = 4.8, dpi = 300)
  ggsave(file.path(out_fig, paste0(stem, ".pdf")), p_ct, width = 7.2, height = 4.8)
}

cat("\nWrote logfc_sex_correlation.csv, the grid figures, and one figure per cell type.\n")
