# Purpose: export the UMAP embedding from Emouse.rds so figures can be regenerated
#          without reloading the 19 GB object (Fig 1 condition UMAP redo, SupFig1 panels).
# Inputs:  data/processed/Emouse.rds
# Output:  results/figures/umap_embeddings.rds (data.frame: barcode, UMAP_1, UMAP_2)

mem.maxVSize(vsize = 60000)
suppressPackageStartupMessages(library(Seurat))

obj <- readRDS("data/processed/Emouse.rds")
DefaultAssay(obj) <- "RNA"
if ("SCT" %in% Assays(obj)) obj[["SCT"]] <- NULL
gc()

emb <- Embeddings(obj, "umap")
df <- data.frame(barcode = rownames(emb), UMAP_1 = emb[, 1], UMAP_2 = emb[, 2])
saveRDS(df, "results/figures/umap_embeddings.rds")
cat("saved", nrow(df), "cells\n")
