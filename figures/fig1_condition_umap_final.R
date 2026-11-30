# Final-size (84 x 52 mm) version of the Fig. 1 UMAP coloured by sex-genotype-age condition.
# Same data, cell order, colours and labels as fig1_condition_umap.R; only size and fonts change
# (6 pt text, 7 pt title) and the point layer is rasterized (ggrastr, 600 dpi).
# Run from the repo root:  Rscript --vanilla figures/fig1_condition_umap_final.R

suppressPackageStartupMessages({ library(ggplot2); library(ggrastr) })
source("figures/figstyle.R")

emb <- readRDS("results/figures/umap_embeddings.rds")
meta <- readRDS("results/figures/cell_metadata.rds")
stopifnot(all(emb$barcode %in% rownames(meta)))
meta <- meta[emb$barcode, ]

cond_levels <- sort(unique(paste(rep(c("Female", "Male"), each = 6),
                                 rep(rep(c("E33", "E44"), each = 3), 2),
                                 rep(c("06Mo", "12Mo", "18Mo"), 4), sep = "-")))
df <- data.frame(UMAP_1 = emb$UMAP_1, UMAP_2 = emb$UMAP_2,
                 cond = factor(paste(meta$sex, meta$genotype, meta$age, sep = "-"),
                               levels = cond_levels))
set.seed(1)
df <- df[sample(nrow(df)), ]

cols <- c("Female-E33-06Mo" = "#F4A736", "Female-E33-12Mo" = "#E8601C",
          "Female-E33-18Mo" = "#DC050C", "Female-E44-06Mo" = "#D1BBD7",
          "Female-E44-12Mo" = "#AE76A3", "Female-E44-18Mo" = "#882E72",
          "Male-E33-06Mo"   = "#F7F056", "Male-E33-12Mo"   = "#CAE0AB",
          "Male-E33-18Mo"   = "#4EB265", "Male-E44-06Mo"   = "#7BAFDE",
          "Male-E44-12Mo"   = "#5289C7", "Male-E44-18Mo"   = "#1965B0")

p <- ggplot(df, aes(UMAP_1, UMAP_2, color = cond)) +
  rasterise(geom_point(size = 0.02, shape = 16), dpi = 600, dev = "ragg") +
  scale_color_manual(values = cols) +
  guides(color = guide_legend(override.aes = list(size = 1.8))) +
  labs(title = "sex.genotype.age", color = NULL) +
  theme_pub() +
  theme(plot.title = element_text(size = 7, face = "bold", hjust = 0.5),
        legend.key.height = unit(3, "mm"), legend.key.width = unit(2.5, "mm"),
        legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1, "mm"))
save_pub(p, "Fig1_condition_umap", 84, 52)
