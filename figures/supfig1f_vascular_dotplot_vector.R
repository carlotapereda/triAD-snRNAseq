#!/usr/bin/env Rscript
# Extended Data Fig. 1f (file SupFig1g_endothelial_and_mural_markers): re-export the endothelial and
# mural marker dot plot as a VECTOR PDF (2026-11-17). The deck/PDF v5 carried only the 300 dpi PNG
# made by subtype_and_oligo_validation.R section 4, so every label was pixels; Nature Communications
# requires editable text. Same DotPlot call, same 9 x 4 in canvas; the Quartz PDF device embeds the
# fonts. Also saves the DotPlot data so the panel can be redrawn without the 19 GB load.
# Run from repo root, headless, alone (one Emouse load at a time): Rscript figures/supfig1f_vascular_dotplot_vector.R
mem.maxVSize(vsize = 60000)
options(future.globals.maxSize = 1e11)
msg <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
suppressPackageStartupMessages({ library(Seurat); library(ggplot2) })
OUT <- "results/figures"; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

msg("reading Emouse.rds ...")
obj <- readRDS("data/processed/Emouse.rds")
DefaultAssay(obj) <- "RNA"
if ("SCT" %in% Assays(obj)) { obj[["SCT"]] <- NULL; msg("dropped SCT assay") }
gc()
Idents(obj) <- "celltype"
if (max(GetAssayData(obj, "RNA", "data")[1:50, 1:50]) == 0 ||
    identical(GetAssayData(obj, "RNA", "data"), GetAssayData(obj, "RNA", "counts"))) {
  msg("normalizing RNA ..."); obj <- NormalizeData(obj, verbose = FALSE)
}
gs <- rownames(obj); have <- function(g) g[g %in% gs]
p <- DotPlot(obj, features = have(c("Cldn5","Flt1","Pecam1","Pdgfrb","Rgs5","Kcnj8","Acta2","Vtn","Notch3")),
             idents = c("end","per")) + RotatedAxis() +
     labs(x = NULL, y = NULL, title = "Endothelial & mural markers (verify 'per')")
saveRDS(p$data, file.path(OUT, "vascular_dotplot_data.rds"))
qpdf <- function(filename, width, height, ...)
  grDevices::quartz(type = "pdf", file = filename, width = width, height = height)
ggsave(file.path(OUT, "SupFig1g_endothelial_and_mural_markers.pdf"), p, width = 9, height = 4, device = qpdf)
ggsave(file.path(OUT, "SupFig1g_endothelial_and_mural_markers_rerender.png"), p, width = 9, height = 4, dpi = 300)
msg("done")
