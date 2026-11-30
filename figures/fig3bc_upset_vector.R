# VECTOR VARIANT (2026-11-17) of fig3bc_upset.R for the Nature Communications "all text must be
# editable" rule. fig3bc_upset.R rendered the UpSet body to a 600 dpi PNG and pasted it into the
# PDF, so every label in Fig. 3b/c was pixels. Here the UpSet grobs are captured with grid.grab()
# and drawn straight into a Quartz PDF (fonts embedded), on the same 9 x 5.95 in canvas with the
# same title, so the panel places identically in the deck. Set construction, colours and the
# goldenrod highlight rule are unchanged (copied from fig3bc_upset.R).
# Outputs: manuscript/figures/figures_reviews/final_size/Fig3{b,c}_upset_*.{pdf,png}
# Run: Rscript --vanilla figures/fig3bc_upset_vector.R
suppressPackageStartupMessages({
  library(UpSetR)
  library(cowplot)
  library(ggplot2)
  library(grid)
})

LAB_RED <- "#B22222"; LAB_BLUE <- "#27278F"; HILITE <- "#DAA520"

DEGall <- read.csv("data/original_DEGs/sDEG.csv")
CCA18 <- subset(DEGall, DEGall$age == "18Mo")

make_lists <- function(CCA) {
  list(down.Opc    = CCA$gene[CCA$celltype == "Oligodendrocyte.Precursor" & CCA$dir == "neg"],
       down.Oli    = CCA$gene[CCA$celltype == "Oligodendrocytes" & CCA$dir == "neg"],
       down.In.Neu = CCA$gene[CCA$celltype == "Inhibitory.Neurons" & CCA$dir == "neg"],
       down.Ex.Neu = CCA$gene[CCA$celltype == "Excitatory.Neurons" & CCA$dir == "neg"],
       down.Ast    = CCA$gene[CCA$celltype == "Astrocytes" & CCA$dir == "neg"],
       down.Mic    = CCA$gene[CCA$celltype == "Microglia" & CCA$dir == "neg"],
       up.Opc      = CCA$gene[CCA$celltype == "Oligodendrocyte.Precursor" & CCA$dir == "pos"],
       up.Oli      = CCA$gene[CCA$celltype == "Oligodendrocytes" & CCA$dir == "pos"],
       up.In.Neu   = CCA$gene[CCA$celltype == "Inhibitory.Neurons" & CCA$dir == "pos"],
       up.Ex.Neu   = CCA$gene[CCA$celltype == "Excitatory.Neurons" & CCA$dir == "pos"],
       up.Ast      = CCA$gene[CCA$celltype == "Astrocytes" & CCA$dir == "pos"],
       up.Mic      = CCA$gene[CCA$celltype == "Microglia" & CCA$dir == "pos"])
}

# displayed intersections mixing up.* and down.* sets (goldenrod highlight); replicates
# UpSetR's own selection (plyr::count aggregation, order by freq, top nintersects)
mixed_patterns <- function(de.list1, nintersects = 30) {
  df <- fromList(de.list1)
  ct <- plyr::count(df)
  ct <- ct[order(ct$freq, decreasing = TRUE), ]
  top <- head(ct, nintersects)
  pats <- apply(top[names(de.list1)], 1, function(row) names(de.list1)[row == 1])
  pats <- pats[sapply(pats, length) >= 2]
  unique(pats[sapply(pats, function(p) any(grepl("^up", p)) && any(grepl("^down", p)))])
}

# color the set-name labels: bottom-to-top = down.Opc..down.Mic (blue), up.Opc..up.Mic (red)
lab_cols <- c(rep(LAB_BLUE, 6), rep(LAB_RED, 6))
orig_mmp <- UpSetR:::Make_matrix_plot
src <- deparse(orig_mmp)
src <- sub('colour = "gray0"', 'colour = get("lab_cols", envir = globalenv())', src, fixed = TRUE)
patched_mmp <- eval(parse(text = paste(src, collapse = "\n")))
environment(patched_mmp) <- environment(orig_mmp)
assignInNamespace("Make_matrix_plot", patched_mmp, ns = "UpSetR")

# hide the query marker triangles UpSetR draws above highlighted bars (shape 17); the
# submitted figure has plain black bars
orig_mb <- UpSetR:::Make_main_bar
src_mb <- deparse(orig_mb)
src_mb <- gsub("shape = 17", "shape = 17, alpha = 0", paste(src_mb, collapse = "\n"))
patched_mb <- eval(parse(text = src_mb))
environment(patched_mb) <- environment(orig_mb)
assignInNamespace("Make_main_bar", patched_mb, ns = "UpSetR")

draw_upset <- function(de.list1, out_base, title_expr) {
  queries <- lapply(mixed_patterns(de.list1), function(p)
    list(query = intersects, params = as.list(p), color = HILITE, active = FALSE))
  p <- upset(fromList(de.list1), order.by = "freq", sets = names(de.list1), keep.order = TRUE,
             set_size.show = TRUE, set_size.scale_max = 180,
             mainbar.y.label = "Gene Intersections", nsets = 12, sets.x.label = "Set Size",
             text.scale = c(1.75, 1.75, 1.75, 1.75, 1.75, 1.5),
             mb.ratio = c(0.50, 0.50), nintersects = 30, queries = queries)
  # draw on an off-screen device of the body's size and capture the grobs (vector), then place
  pdf(NULL, width = 9, height = 5.5); print(p); g <- grid.grab(wrap.grobs = TRUE); dev.off()
  final <- ggdraw(xlim = c(0, 1), ylim = c(0, 1)) +
    theme(plot.background = element_rect(fill = "white", color = NA)) +
    draw_grob(g, x = 0, y = 0, width = 1, height = 0.93) +
    draw_label(title_expr, x = 0.5, y = 0.965, fontface = "bold", size = 15)
  out <- "manuscript/figures/figures_reviews/final_size"
  qpdf <- function(filename, width, height, ...)
    grDevices::quartz(type = "pdf", file = filename, width = width, height = height)
  ggsave(file.path(out, paste0(out_base, ".pdf")), final, width = 9, height = 5.95, device = qpdf)
  ggsave(file.path(out, paste0(out_base, ".png")), final, width = 9, height = 5.95, dpi = 600, bg = "white")
  cat("saved", out_base, "with", length(queries), "highlighted intersections\n")
}

draw_upset(make_lists(subset(CCA18, CCA18$sex == "Male")), "Fig3b_upset_male_18mo",
           expression(bold("Male ") * bolditalic("APOE4/4") * bold(" vs ") *
                      bolditalic("APOE3/3") * bold(" DEGs at 18 months")))
draw_upset(make_lists(subset(CCA18, CCA18$sex == "Female")), "Fig3c_upset_female_18mo",
           expression(bold("Female ") * bolditalic("APOE4/4") * bold(" vs ") *
                      bolditalic("APOE3/3") * bold(" DEGs at 18 months")))
