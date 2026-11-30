# Final-size (58 x 26 mm) version of the Fig. 1a "Sample Collection" schematic.
# Same drawing as fig1a_schematic.R (drawing code copied verbatim apart from sizes): the drawing
# keeps its 7:3.1 aspect inside a viewport above a text band, text is 6 pt Arial, stroke widths
# are scaled to the printed size with a 0.5 pt floor (hippocampus ink and its tiny granule
# circles are scaled without the floor so the traced shapes are preserved), arrowheads 1.3 mm.
# Output: manuscript/figures/figures_reviews/final_size/Fig1a_sample_collection.{pdf,png}
# Run from the repo root:  Rscript --vanilla figures/fig1a_schematic_final.R

suppressPackageStartupMessages(library(grid))
source("figures/figstyle.R")   # FIG_OUT, THIRD
W_MM <- THIRD; H_MM <- 26
FS <- 6                                           # pt
DRAW_H <- 0.93                                    # fraction of height used by the drawing
DRAW_W_MM <- H_MM * DRAW_H * 7 / 3.1              # keep the original 7 x 3.1 aspect
S <- DRAW_W_MM / (7 * 25.4)                       # linear scale vs the original 7 in drawing
LWD_MIN <- 0.5 / 0.75                             # 0.5 pt in lwd units (1 lwd = 1/96 in)
lw  <- function(x) max(x * S, LWD_MIN)
lwh <- function(x) x * S

TUBE_FILL <- "#D9ECEC"; TUBE_LINE <- "black"
CELL_COLS <- c("#E8639B", "#29ABE2", "#39B54A", "#F7931E", "#8E7CC3", "#20B2AA")

draw_tube <- function(cx, w, ytop, ybot, taper = 0.35) {
  hw <- w / 2
  ytaper <- ybot + (ytop - ybot) * taper
  grid.xspline(x = c(cx - hw, cx - hw, cx, cx + hw, cx + hw),
               y = c(ytop, ytaper, ybot, ytaper, ytop),
               shape = c(0, 0.6, 0.6, 0.6, 0), open = FALSE,
               gp = gpar(fill = TUBE_FILL, col = TUBE_LINE, lwd = lw(2.4)))
  th <- 0.028  # mouth ellipse half-height
  ang <- seq(0, 2 * pi, length.out = 60)
  grid.polygon(x = cx + hw * cos(ang), y = ytop + th * sin(ang),
               gp = gpar(fill = "#EAF5F5", col = TUBE_LINE, lwd = lw(2.4)))
}

cells_xy <- function(cx, w, ytop, ybot, n, seed) {
  set.seed(seed)
  hw <- w / 2 * 0.62
  data.frame(x = cx + runif(n, -hw, hw),
             y = runif(n, ybot + (ytop - ybot) * 0.28, ytop - 0.10))
}

render_drawing <- function() {

  # ---- hippocampus: autotraced from the submitted Fig 1a drawing (marching squares over
  #      each color layer; see fig1a_trace_hippocampus.py). Every ink contour is filled with
  #      the even-odd rule, reproducing the original stroke for stroke. ----
  hx0 <- 0.015; hy0 <- 0.30
  tr <- read.csv("results/figures/fig1a_hippocampus_trace.csv")
  xr <- range(tr$x); yr <- range(tr$y)
  kx <- 1.55 / diff(xr)                     # drawing width 1.55 in
  TRX <- function(x) hx0 + (x - xr[1]) * kx / 7
  TRY <- function(y) hy0 + (y - yr[1]) * kx * (960 / 1200) / 3.1
  cols <- c(black = "black", blue = "#6B7FC7", red = "#E8636F",
            green = "#7CC576", cyan = "#5BC6D4")
  for (el in c("black", "blue", "red", "green", "cyan")) {
    d <- tr[tr$element == el, ]
    if (el == "cyan") d <- d[d$part == 0, ]  # keep only the connector box, not band halo
    if (!nrow(d)) next
    d <- d[order(d$part, d$order), ]
    grid.path(TRX(d$x), TRY(d$y), id = as.integer(factor(d$part)), rule = "evenodd",
              gp = gpar(fill = cols[[el]], col = cols[[el]],
                        lwd = lwh(if (el == "black") 1.7 else 1.2), linejoin = "round"))
  }
  # granule cell circles inside the CA3 loop (absolute positions measured from the
  # original drawing, in the same normalized space as the trace CSV)
  for (cc in list(c(0.4275, 0.600), c(0.450, 0.6135), c(0.4725, 0.604),
                  c(0.4967, 0.6115), c(0.520, 0.601))) {
    grid.circle(TRX(cc[1]), TRY(cc[2]),
                r = 0.0044, gp = gpar(col = "#E8636F", fill = "white", lwd = lwh(1.1)))
  }
  grid.text("Hippocampus", x = hx0 + 0.11, y = hy0 - 0.10, gp = gpar(fontsize = FS, fontfamily = "Arial"))

  # ---- curved arrow to tube 1 ----
  grid.curve(x1 = 0.105, y1 = 0.80, x2 = 0.345, y2 = 0.86,
             curvature = -0.55, ncp = 10, square = FALSE,
             arrow = arrow(type = "closed", length = unit(1.3, "mm")),
             gp = gpar(col = "black", lwd = lw(3), fill = "black"))

  # ---- tube 1: dissociated cells ----
  t1x <- 0.36; t1w <- 0.135
  draw_tube(t1x, t1w, 0.80, 0.10)
  pts <- cells_xy(t1x, t1w, 0.80, 0.10, 22, seed = 7)
  set.seed(11)
  cols <- sample(CELL_COLS, 22, replace = TRUE)
  for (i in seq_len(22)) {
    grid.circle(pts$x[i], pts$y[i], r = 0.0155, gp = gpar(fill = cols[i], col = NA))
    grid.circle(pts$x[i] + 0.004, pts$y[i] + 0.003, r = 0.006,
                gp = gpar(fill = grDevices::adjustcolor(cols[i], 0.6,
                                                        red.f = 0.6, green.f = 0.6,
                                                        blue.f = 0.6), col = NA))
  }

  # ---- 10x Chromium arrow ----
  grid.text("10x", x = 0.54, y = 0.665, gp = gpar(fontsize = FS, fontfamily = "Arial"))
  grid.text("Chromium", x = 0.54, y = 0.555, gp = gpar(fontsize = FS, fontfamily = "Arial"))
  grid.segments(0.465, 0.45, 0.605, 0.45,
                arrow = arrow(type = "closed", length = unit(1.3, "mm")),
                gp = gpar(col = "black", lwd = lw(3), fill = "black"))

  # ---- tube 2: single nuclei in droplets ----
  t2x <- 0.72; t2w <- 0.135
  draw_tube(t2x, t2w, 0.80, 0.10)
  pts2 <- cells_xy(t2x, t2w, 0.80, 0.10, 14, seed = 21)
  set.seed(31)
  cols2 <- sample(CELL_COLS, 14, replace = TRUE)
  for (i in seq_len(14)) {
    grid.circle(pts2$x[i], pts2$y[i], r = 0.0125, gp = gpar(fill = "white", col = "#2B6CB0", lwd = lw(1.6)))
    grid.circle(pts2$x[i], pts2$y[i], r = 0.005, gp = gpar(fill = cols2[i], col = NA))
  }

  # ---- magnifying glass with zoomed nucleus ----
  mx <- 0.845; my <- 0.38; mr <- 0.115
  grid.segments(mx + mr * 0.72, my - mr * 1.55, mx + mr * 0.33, my - mr * 0.75,
                gp = gpar(col = "black", lwd = lw(9), lineend = "round"))
  grid.circle(mx, my, r = mr, gp = gpar(fill = grDevices::adjustcolor("grey70", 0.35),
                                        col = "black", lwd = lw(6)))
  grid.circle(mx, my, r = 0.062, gp = gpar(fill = "white", col = "#2B6CB0", lwd = lw(2.2)))
  set.seed(5)
  th <- seq(0, 6 * pi, length.out = 80)
  grid.xspline(mx + 0.035 * cos(th) * seq(1, 0.15, length.out = 80) +
                 runif(80, -0.004, 0.004),
               my + 0.045 * sin(th) * seq(1, 0.15, length.out = 80) +
                 runif(80, -0.004, 0.004),
               shape = 0.7, open = TRUE, gp = gpar(col = "#39B54A", lwd = lw(1.6)))
  grid.circle(mx, my, r = 0.009, gp = gpar(fill = "grey40", col = NA))

  }


render <- function() {
  grid.newpage()
  grid.rect(gp = gpar(fill = "white", col = NA))
  pushViewport(viewport(x = 0.5, y = 1, just = c("centre", "top"),
                        width = unit(DRAW_W_MM, "mm"), height = unit(H_MM * DRAW_H, "mm")))
  render_drawing()
  popViewport()
  grid.text("(n = 47 samples)", x = 0.5, y = 0.075, gp = gpar(fontsize = FS, fontfamily = "Arial"))
}

dir.create(FIG_OUT, showWarnings = FALSE, recursive = TRUE)
quartz(type = "pdf", file = file.path(FIG_OUT, "Fig1a_sample_collection.pdf"),
       width = W_MM / 25.4, height = H_MM / 25.4, family = "Arial")
render(); invisible(dev.off())
ragg::agg_png(file.path(FIG_OUT, "Fig1a_sample_collection.png"), width = W_MM, height = H_MM,
              units = "mm", res = 600, background = "white")
render(); invisible(dev.off())
cat(sprintf("saved Fig1a_sample_collection  %d x %d mm (drawing scale %.3f)\n", W_MM, H_MM, S))
