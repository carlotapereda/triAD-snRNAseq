# Purpose: fetch the humanized APOE transgene ("hapoE-transgene") expression missed by
#          export_marker_expression.R and merge it into results/figures/marker_expression.rds.
# Inputs:  data/processed/Emouse.rds, results/figures/marker_expression.rds
# Output:  results/figures/marker_expression.rds (updated with hapoE.transgene column)

mem.maxVSize(vsize = 60000)
suppressPackageStartupMessages(library(Seurat))

obj <- readRDS("data/processed/Emouse.rds")
try(slot(obj[["SCT"]], "scale.data") <- new("matrix"), silent = TRUE)
gc()
DefaultAssay(obj) <- "SCT"
stopifnot("hapoE-transgene" %in% rownames(obj))
h <- FetchData(obj, vars = "hapoE-transgene")
rm(obj); gc()

df <- readRDS("results/figures/marker_expression.rds")
stopifnot(identical(df$barcode, rownames(h)))
df$hapoE.transgene <- h[[1]]
saveRDS(df, "results/figures/marker_expression.rds")
cat("added hapoE-transgene;", sum(df$hapoE.transgene > 0), "cells positive\n")
