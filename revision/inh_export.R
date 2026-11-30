#!/usr/bin/env Rscript
# Inspect the inhibitory-neuron subclustered object and export per-cell subtype + sample
# labels for compositional analysis. Prints metadata columns so we can pick the subtype column.
mem.maxVSize(vsize = 60000)
msg <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
suppressPackageStartupMessages(library(Seurat))

msg("loading Inhib_Emouse.RData ...")
e <- new.env()
load("data/Inhibitory neurons/Inhib_Emouse.RData", envir = e)
objs <- ls(e)
cat("objects in RData:", paste(objs, collapse = ", "), "\n")
# find the Seurat object
so <- NULL
for (o in objs) if (inherits(e[[o]], "Seurat")) { so <- e[[o]]; cat("Seurat object:", o, "\n"); break }
stopifnot(!is.null(so))
md <- so@meta.data
cat("cells:", nrow(md), "| cols:", ncol(md), "\n")
cat("\n=== columns ===\n"); print(colnames(md))
cand <- grep("cluster|type|ident|sub|seurat|leiden|res|inhb|inh", colnames(md), ignore.case = TRUE, value = TRUE)
cat("\n=== candidate subtype columns ===\n")
for (cc in cand) {
  u <- unique(md[[cc]])
  if (length(u) <= 30) { cat("\n---", cc, "---\n"); print(sort(table(md[[cc]]), decreasing = TRUE)) }
}
cat("\n=== sample/covariate columns present ===\n")
for (cc in c("orig.ident","genotype","sex","age")) cat(cc, ":", cc %in% colnames(md), "\n")

# export slim metadata (drop list cols)
md2 <- md[, !sapply(md, is.list)]
saveRDS(md2, "results/abundance/inh_metadata.rds")
write.csv(md2, "results/abundance/inh_metadata.csv", row.names = TRUE)
msg("saved inh_metadata.rds/.csv")
msg("DONE")
