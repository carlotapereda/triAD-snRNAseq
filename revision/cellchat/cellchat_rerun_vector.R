#!/usr/bin/env Rscript
# Re-run one of the revision/cellchat figure scripts unchanged, with the CellChat shim
# (cellchat_shim.R) and the png() device redirected (2026-11-17).
#   mode "png": real PNGs, used to confirm the shim reproduces the 2025 panels pixel for pixel
#   mode "pdf": the same calls open a Quartz PDF of the same size in inches, so Fig. 6a/b and
#               Extended Data Fig. 6 come out as vector art with embedded fonts
# usage: Rscript --vanilla revision/cellchat/cellchat_rerun_vector.R <script.R> <png|pdf> <workdir>
#   workdir holds symlinks to the CC_DBv2_*.rds objects and netDiffinteraction_adapted.R; the
#   script writes its panel*/ folders and logs there (the lab folder is never touched).
args <- commandArgs(trailingOnly = TRUE)
script <- normalizePath(args[1]); MODE <- match.arg(args[2], c("png", "pdf")); workdir <- args[3]
repo <- normalizePath(".")
source(file.path(repo, "revision/cellchat/cellchat_shim.R"))
png <- function(filename, width = 480, height = 480, units = "px", res = NA, ...) {
  r <- if (is.na(res)) 72 else res
  w_in <- if (units == "in") width else width / r
  h_in <- if (units == "in") height else height / r
  if (MODE == "pdf") {
    grDevices::quartz(type = "pdf", file = sub("\\.png$", ".pdf", filename), width = w_in, height = h_in)
  } else {
    grDevices::png(filename, width = width, height = height, units = units, res = res, ...)
  }
}
# the scripts' own sink() logging: under source() heatmap_pathways.R never left
# `while (sink.number() > 0) sink()`, so logging is disabled and everything goes to this stdout
sink <- function(...) invisible(NULL)
sink.number <- function(...) 0L
# ComplexHeatmap 2.26 orders the clustered rows differently from the 2.22 used in 2025 (same values,
# different dendrogram leaf order). Fig. 6b must keep the submitted order, so the two clustered
# heatmaps get their 2025 row order pinned (read off the 2025 PNGs, verified pixel for pixel in png mode).
ROW_ORDER <- list(
  "log2FC (12/06)" = c("NCAM","PTPR","GABA-B","GABA-A","UNC5","APP","Glutamate","NRXN","SEMA3","FLRT",
                       "NEGR","CADM","NRG","FGF","TULP","CNTN","EPHA","NGL","PTPRM","PTN","LAMININ",
                       "ADGRL","SLIT","ADGRB","GAP","MAG","SEMA6","CDH"),
  "log2FC (18/12)" = c("ADGRB","NCAM","NRG","NGL","MAG","SLIT","CNTN","ADGRL","CADM","FLRT","NEGR",
                       "TULP","GAP","SEMA3","UNC5","Glutamate","FGF","NRXN","EPHA","APP","GABA-A",
                       "GABA-B","LAMININ","PTPR","PTPRM","PTN","CDH"))
Heatmap <- function(matrix, name = NULL, ..., cluster_rows = TRUE) {
  ord <- if (!is.null(name)) ROW_ORDER[[name]] else NULL
  if (!is.null(ord) && isTRUE(cluster_rows)) {
    stopifnot(setequal(ord, rownames(matrix)))
    cat("[rerun] pinning 2025 row order for", name, "\n")
    return(ComplexHeatmap::Heatmap(matrix[ord, , drop = FALSE], name = name, ..., cluster_rows = FALSE))
  }
  ComplexHeatmap::Heatmap(matrix, name = name, ..., cluster_rows = cluster_rows)
}
setwd(workdir)
cat("[rerun] ", basename(script), " mode=", MODE, " in ", getwd(), "\n", sep = "")
source(script, echo = FALSE)
