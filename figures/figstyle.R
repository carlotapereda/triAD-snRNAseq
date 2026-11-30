# Shared figure style for final-size panels (Nature Communications / Nature figure specs, checked
# 2026-09-23): panels are drawn at their printed size in mm, Arial, 5-7 pt text (6 pt labels and
# ticks, 7 pt titles), lines >= 0.5 pt, saved as vector PDF plus 600 dpi PNG.
# Full page width is 180 mm, single column 88 mm.
suppressPackageStartupMessages(library(ggplot2))
FIG_OUT <- "manuscript/figures/figures_reviews/final_size"
FULL <- 180; HALF <- 88; THIRD <- 58
LW <- 0.5 / 2.845276          # 0.5 pt expressed in ggplot linewidth units (mm-ish)

theme_pub <- function(base_size = 6) {
  theme_classic(base_size = base_size, base_family = "Arial") %+replace%
    theme(
      text = element_text(size = base_size, colour = "black"),
      axis.text = element_text(size = base_size, colour = "black"),
      axis.title = element_text(size = base_size),
      plot.title = element_text(size = base_size + 1, hjust = 0, margin = margin(b = 2)),
      strip.text = element_text(size = base_size, margin = margin(1.5, 1.5, 1.5, 1.5)),
      strip.background = element_rect(fill = "grey92", colour = NA),
      legend.text = element_text(size = base_size), legend.title = element_text(size = base_size),
      legend.key.size = unit(2.5, "mm"),
      axis.line = element_line(linewidth = LW), axis.ticks = element_line(linewidth = LW),
      axis.ticks.length = unit(0.6, "mm"),
      plot.margin = margin(2, 2, 2, 2)
    )
}

save_pub <- function(p, name, w_mm, h_mm) {
  dir.create(FIG_OUT, showWarnings = FALSE, recursive = TRUE)
  # cairo_pdf needs XQuartz, which this Mac lacks; the Quartz PDF device embeds Arial natively
  qpdf <- function(filename, width, height, ...)
    grDevices::quartz(type = "pdf", file = filename, width = width, height = height, family = "Arial")
  ggsave(file.path(FIG_OUT, paste0(name, ".pdf")), p, width = w_mm, height = h_mm, units = "mm",
         device = qpdf)
  png_dev <- if (requireNamespace("ragg", quietly = TRUE)) ragg::agg_png else "png"
  ggsave(file.path(FIG_OUT, paste0(name, ".png")), p, width = w_mm, height = h_mm, units = "mm",
         dpi = 600, bg = "white", device = png_dev)
  message(sprintf("saved %s  %d x %d mm", name, round(w_mm), round(h_mm)))
}
