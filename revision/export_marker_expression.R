# Purpose: export per-nucleus expression of the SupFig 1 marker genes (plus hAPOE/Apoe) so the
#          marker FeaturePlot panels can be regenerated at high resolution without further
#          19 GB loads.
# Inputs:  data/processed/Emouse.rds
# Output:  results/figures/marker_expression.rds (data.frame: barcode + one column per gene,
#          SCT data slot values)

mem.maxVSize(vsize = 60000)
suppressPackageStartupMessages(library(Seurat))

obj <- readRDS("data/processed/Emouse.rds")
# keep SCT (FeaturePlots were made from it) but drop the dense scale.data to fit in RAM
try(slot(obj[["SCT"]], "scale.data") <- new("matrix"), silent = TRUE)
gc()
DefaultAssay(obj) <- "SCT"

genes <- c("Camk2a", "Gad2", "Slc1a2", "Csf1r", "Man1a", "Dgkh", "Vcan", "Trhde",
           "Grik1", "Mbp", "Tshz2", "Col9a3", "Slc38a2", "Apoe", "hAPOE", "APOE")
present <- intersect(genes, rownames(obj))
cat("present:", paste(present, collapse = ", "), "\n")
cat("missing:", paste(setdiff(genes, present), collapse = ", "), "\n")

df <- FetchData(obj, vars = present)
df <- cbind(barcode = rownames(df), df)
saveRDS(df, "results/figures/marker_expression.rds")
cat("saved", nrow(df), "cells x", ncol(df) - 1, "genes\n")
