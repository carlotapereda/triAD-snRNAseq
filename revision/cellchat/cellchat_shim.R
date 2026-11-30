# Minimal stand-in for the CellChat functions used by the revision/cellchat/*.R figure scripts (2026-11-17).
# CellChat 2.2.0 (R 4.4.2) is no longer installed on this machine; the saved CC_DBv2_*.rds objects
# are read as plain S4 objects and only the slots the figure scripts touch are declared (@net, @LR).
# Provides: updateCellChat (identity), mergeCellChat (list of @net, which is all the adapted
# netVisual_diffInteraction uses), subsetCommunication (same logic as CellChat's
# subsetCommunication_internal with slot.name = "net", thresh = 0.05), scPalette (vertex colours are
# overridden to grey in the adapted function, so a stub), and a `library` wrapper that skips
# CellChat/colorRamp2 and expands tidyverse. Validated by re-running the original scripts in PNG
# mode and comparing with the PNGs they produced in 2025 (see cellchat_rerun_vector.R).
suppressPackageStartupMessages({ library(methods); library(igraph); library(reshape2) })

setClass("CellChat", representation(net = "list", LR = "list", idents = "ANY", meta = "ANY",
                                    DB = "ANY", data.signaling = "ANY", options = "ANY",
                                    netP = "ANY", images = "ANY", var.features = "ANY",
                                    data = "ANY", data.raw = "ANY", data.project = "ANY",
                                    dr = "ANY", regulon = "ANY", DB.use = "ANY"))

updateCellChat <- function(object, ...) object

mergeCellChat <- function(object.list, add.names = NULL, ...) {
  nets <- lapply(object.list, function(o) attr(o, "net"))
  if (!is.null(add.names)) names(nets) <- add.names
  new("CellChat", net = nets, LR = list())
}

subsetCommunication <- function(object, slot.name = "net", thresh = 0.05, ...) {
  net <- attr(object, "net"); prob <- net$prob; pval <- net$pval
  prob[pval > thresh] <- 0
  df <- reshape2::melt(prob, value.name = "prob")
  colnames(df)[1:3] <- c("source", "target", "interaction_name")
  df$pval <- reshape2::melt(pval, value.name = "pval")$pval
  df <- df[df$prob > 0, , drop = FALSE]
  pairLR <- attr(object, "LR")$LRsig
  cols <- intersect(c("interaction_name_2", "pathway_name", "ligand", "receptor", "annotation", "evidence"),
                    colnames(pairLR))
  idx <- match(as.character(df$interaction_name), rownames(pairLR))
  df <- cbind(df, pairLR[idx, cols, drop = FALSE])
  rownames(df) <- NULL
  df$source <- factor(df$source, levels = dimnames(prob)[[1]])
  df$target <- factor(df$target, levels = dimnames(prob)[[2]])
  df
}

scPalette <- function(n) rep("grey", n)

library <- function(package, ..., character.only = FALSE) {
  pkg <- if (character.only) package else as.character(substitute(package))
  if (pkg %in% c("CellChat", "colorRamp2")) return(invisible(NULL))
  if (pkg == "tidyverse") {
    for (p in c("dplyr", "tidyr", "tibble", "purrr", "stringr", "ggplot2"))
      if (requireNamespace(p, quietly = TRUE)) suppressPackageStartupMessages(base::library(p, character.only = TRUE))
    return(invisible(NULL))
  }
  suppressPackageStartupMessages(base::library(pkg, character.only = TRUE, ...))
}
