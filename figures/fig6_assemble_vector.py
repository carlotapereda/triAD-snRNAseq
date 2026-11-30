#!/usr/bin/env python3
"""Fig. 6 as vector art (2026-11-17): a port of fig6_assemble_final.R that places the CellChat panels
as PDF pages instead of PNGs, so every label in the circle plots and heatmaps stays editable text
(Nature Communications' "all text must be editable").

Inputs are the PDFs written by cellchat_rerun_vector.R in pdf mode:
  <work>/panelA_diff_plots/netDiff_<grp>_<a>_vs_<b>.pdf   (4 x 4 in, 8 of the 12 used)
  <work>/panelB_heatmap_pathway_plots/heatmap_log2FC_{12_vs_06,18_vs_12}.pdf   (7 x 9 in)
Layout, sizes, colours and text are those of fig6_assemble_final.R (12 in wide canvas; panel letters
16.9 pt so they print at 10 pt when the canvas is placed 180 mm wide). Trimming and the heatmap
annotation (strip the internal title, draw the two black emphasis rectangles) follow the pixel
geometry of fig6_assemble_final.R / fig6_annotate_heatmaps.py, measured on a 300 dpi render of each
PDF and converted back to points.

usage (repo root): python3 figures/fig6_assemble_vector.py <work_pdf_dir>
writes manuscript/figures/figures_reviews/final_size/Fig6_CCC_regenerated.{pdf,png} (png = 450 dpi render)
"""
import io, subprocess, sys, tempfile
from pathlib import Path
import numpy as np
from PIL import Image
from pypdf import PdfReader, PdfWriter, Transformation
from pypdf.generic import RectangleObject
from reportlab.pdfgen import canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont

WORK = Path(sys.argv[1]); PA = WORK / "panelA_diff_plots"; PB = WORK / "panelB_heatmap_pathway_plots"
OUT = Path("manuscript/figures/figures_reviews/final_size"); OUT.mkdir(parents=True, exist_ok=True)
F = "/System/Library/Fonts/Supplemental/"
pdfmetrics.registerFont(TTFont("Arial", F + "Arial.ttf"))
pdfmetrics.registerFont(TTFont("ArialB", F + "Arial Bold.ttf"))
pdfmetrics.registerFont(TTFont("ArialBI", F + "Arial Bold Italic.ttf"))
DPI = 300

def render(pdf, dpi=DPI):
    with tempfile.TemporaryDirectory() as d:
        subprocess.run(["pdftoppm", "-r", str(dpi), "-png", "-singlefile", str(pdf), f"{d}/p"], check=True)
        return np.asarray(Image.open(f"{d}/p.png").convert("RGB"))

def nonwhite_bbox(a):                      # (x0, y0, x1, y1) in px, inclusive-exclusive, like magick -trim
    m = (a < 255).any(axis=2); ys, xs = np.where(m)
    return xs.min(), ys.min(), xs.max() + 1, ys.max() + 1

class Panel:
    """a PDF page cropped to a pixel box measured on its render (border px added), in points"""
    def __init__(self, pdf, box_px, dpi=DPI, border=10):
        self.page = PdfReader(str(pdf)).pages[0]
        ph = float(self.page.mediabox.height)
        x0, y0, x1, y1 = box_px
        s = 72 / dpi
        self.x0, self.x1 = (x0 - border) * s, (x1 + border) * s           # pt from page left
        self.top, self.bot = (y0 - border) * s, (y1 + border) * s         # pt from page top
        self.w, self.h = self.x1 - self.x0, self.bot - self.top
        self.aspect = self.w / self.h
        self.ph = ph
    def place(self, writer_page, x, y_bottom, w, h):
        """draw the crop into the box (x, y_bottom, w, h) in pt, aspect preserved and centred
        (cowplot::draw_image behaviour); returns (scale, x_off, y_off) to map crop-pt -> page-pt"""
        sc = min(w / self.w, h / self.h)
        dx = x + (w - self.w * sc) / 2 - self.x0 * sc
        dy = y_bottom + (h - self.h * sc) / 2 - (self.ph - self.bot) * sc
        pg = self.page
        # clip to the crop so nothing outside the trimmed box (e.g. the stripped heatmap title) shows
        pg.cropbox = RectangleObject([self.x0, self.ph - self.bot, self.x1, self.ph - self.top])
        pg.mediabox = pg.cropbox
        writer_page.merge_transformed_page(pg, Transformation().scale(sc, sc).translate(dx, dy))
        return sc, dx, dy

# ---------------- panel a: circle plots (8 of 12 pdfs) ----------------
groups = [("ME3", "M%sE33"), ("ME4", "M%sE44"), ("FE3", "F%sE33"), ("FE4", "F%sE44")]
contrasts = [("06", "12"), ("12", "18")]
BLANK = (900, 180, 1060, 265)            # fig6_assemble_final.R: whites out the truncated-title dash
def a_panel(code, tmpl, ages):
    pdf = PA / f"netDiff_{code}_{tmpl % ages[0]}_vs_{tmpl % ages[1]}.pdf"
    a = render(pdf).copy(); a[BLANK[1]:BLANK[3], BLANK[0]:BLANK[2]] = 255
    p = Panel(pdf, nonwhite_bbox(a)); p.blank = BLANK; return p
a_imgs = [[a_panel(g[0], g[1], c) for g in groups] for c in contrasts]

# ---------------- panel b: heatmaps with the submitted emphasis boxes ----------------
def b_panel(fname, n_rows, gaba_rows):
    pdf = PB / fname; a = render(pdf); h, w, _ = a.shape
    px = a.astype(int)
    colored = (px.max(axis=2) - px.min(axis=2) > 25) & (px.max(axis=2) > 120)
    rows = [(y, np.where(colored[y])[0]) for y in range(h // 3)]
    bar = [(y, xs.min(), xs.max()) for y, xs in rows if len(xs) > w * 0.5]
    bar_top, bar_bottom = bar[0][0], bar[-1][0]
    x0, x1 = min(b[1] for b in bar), max(b[2] for b in bar)
    a2 = a.copy(); a2[: bar_top - 8, :] = 255                     # remove the internal title
    ys = [y for y in range(bar_bottom + 3, h) if colored[y, x0:x1:4].sum() > 3]
    grid_top, grid_bottom = min(ys), max(ys)
    gw, gh = x1 - x0, grid_bottom - grid_top
    lw = max(3, w // 350)
    p = Panel(pdf, nonwhite_bbox(a2))
    s = 72 / DPI
    p.title_cut = (bar_top - 8) * s                                 # pt from page top: white above
    r0, r1 = gaba_rows
    p.rects = [((x0 + gw * 18 / 24) * s, grid_top * s, x1 * s, grid_bottom * s),
               (x0 * s, (grid_top + gh * (r0 - 1) / n_rows) * s, x1 * s, (grid_top + gh * r1 / n_rows) * s)]
    p.lw = lw * s
    return p
b_imgs = [b_panel("heatmap_log2FC_12_vs_06.pdf", 28, (3, 4)), b_panel("heatmap_log2FC_18_vs_12.pdf", 27, (21, 22))]

# ---------------- layout (inches), verbatim from fig6_assemble_final.R ----------------
W = 12.0; gut = 0.55; gap = 0.06
cellw = (W - gut - 0.1 - 3 * gap) / 4
a_asp = min(p.aspect for row in a_imgs for p in row)
cellh = cellw / a_asp
bw = (W - 0.7 - 0.4) / 2
bh = bw / min(p.aspect for p in b_imgs)
top = 0.15; hdr_sex = 0.32; hdr_gen = 0.34; sec_gap = 0.3; title_h = 0.34
H = top + hdr_sex + hdr_gen + 2 * cellh + gap + sec_gap + title_h + 0.08 + bh + 0.15
IN = 72.0; PW, PH = W * IN, H * IN
print(f"canvas {W:.3f} x {H:.3f} in  (cellw {cellw:.3f} cellh {cellh:.3f} bw {bw:.3f} bh {bh:.3f})")

writer = PdfWriter(); page = writer.add_blank_page(PW, PH)
overlay = io.BytesIO(); c = canvas.Canvas(overlay, pagesize=(PW, PH), initialFontName='Arial')
def Y(y_in_from_top): return PH - y_in_from_top * IN
def label(text, xc, yc, size, font="Arial", color=(0, 0, 0), angle=0):
    """cowplot::draw_label(..., hjust = 0.5, vjust = 0.5): centred on (xc, yc) in inches"""
    c.saveState(); c.setFillColorRGB(*color); c.setFont(font, size)
    c.translate(xc * IN, Y(yc)); c.rotate(angle)
    tw = pdfmetrics.stringWidth(text, font, size)
    asc = pdfmetrics.getAscent(font, size); desc = pdfmetrics.getDescent(font, size)   # desc < 0
    c.drawString(-tw / 2, -(asc + desc) / 2, text); c.restoreState()
def rect(x, y_top, w, h, fill=None, stroke=None, lw=0.9):
    c.saveState()
    if fill: c.setFillColorRGB(*fill)
    if stroke: c.setStrokeColorRGB(*stroke); c.setLineWidth(lw)
    c.rect(x * IN, Y(y_top + h), w * IN, h * IN, stroke=1 if stroke else 0, fill=1 if fill else 0)
    c.restoreState()
def hexc(s): return tuple(int(s[i:i + 2], 16) / 255 for i in (1, 3, 5))
SEX_FILL = {"Male": hexc("#C3DBAD"), "Female": hexc("#DBC1DC")}
CHIP_FILL = {"E33": hexc("#188E40"), "E44": hexc("#F48C10")}
def boxed_label(text, xc, yc, wid, hei, size=11, angle=0, font="Arial"):
    rect(xc - wid / 2, yc - hei / 2, wid, hei, fill=(1, 1, 1), stroke=(0, 0, 0), lw=1.2 * 0.75)
    label(text, xc, yc, size, font=font, angle=angle)

# white base (ggdraw plot.background)
rect(0, 0, W, H, fill=(1, 1, 1))
# ---- panel a chrome ----
label("a", 0.12, 0.32, 16.9, font="ArialB")
x0 = gut
rect(x0, top, 2 * cellw + gap, hdr_sex, fill=SEX_FILL["Male"])
rect(x0 + 2 * (cellw + gap), top, 2 * cellw + gap, hdr_sex, fill=SEX_FILL["Female"])
label("Male", x0 + cellw + gap / 2, top + hdr_sex / 2, 14, font="ArialB")
label("Female", x0 + 3 * cellw + 2.5 * gap, top + hdr_sex / 2, 14, font="ArialB")
genos = ["APOE3/3", "APOE4/4", "APOE3/3", "APOE4/4"]; chip_w, chip_h = 1.3, 0.26
for j in range(4):
    gcol = CHIP_FILL[["E33", "E44", "E33", "E44"][j]]
    xc = x0 + j * (cellw + gap) + cellw / 2; yc = top + hdr_sex + hdr_gen / 2
    rect(xc - chip_w / 2, yc - chip_h / 2, chip_w, chip_h, fill=gcol)
    label(genos[j], xc, yc, 11, font="ArialBI", color=(1, 1, 1))
row_labs = ["12 vs 6 months", "18 vs 12 months"]
grid_top = top + hdr_sex + hdr_gen
for i in range(2):
    ytop = grid_top + i * (cellh + gap)
    boxed_label(row_labs[i], gut - 0.28, ytop + cellh / 2, 0.34, 1.55, size=10.5, angle=90)
# ---- panel b chrome ----
b_top = grid_top + 2 * cellh + gap + sec_gap
label("b", 0.12, b_top + 0.1, 16.9, font="ArialB")
b_titles = ["12 months vs 6 months", "18 months vs 12 months"]; bx0 = 0.55
for j in range(2):
    xc = bx0 + j * (bw + 0.4) + bw / 2
    boxed_label(b_titles[j], xc, b_top + title_h / 2, bw * 0.9, title_h, size=12, font="ArialB")
c.save(); page.merge_page(PdfReader(overlay).pages[0])

# ---- the panels themselves (vector), plus their per-panel white-outs / emphasis boxes on top ----
post = io.BytesIO(); c = canvas.Canvas(post, pagesize=(PW, PH), initialFontName='Arial')
for i in range(2):
    ytop = grid_top + i * (cellh + gap)
    for j in range(4):
        p = a_imgs[i][j]
        sc, dx, dy = p.place(page, (x0 + j * (cellw + gap)) * IN, Y(ytop + cellh), cellw * IN, cellh * IN)
        bx0_, by0, bx1, by1 = [v * 72 / DPI for v in p.blank]           # pt from page top-left
        if bx1 > p.x0 and bx0_ < p.x1 and by1 > p.top and by0 < p.bot:   # only if inside the crop
            c.setFillColorRGB(1, 1, 1)
            c.rect(bx0_ * sc + dx, (p.ph - by1) * sc + dy, (bx1 - bx0_) * sc, (by1 - by0) * sc, stroke=0, fill=1)
for j in range(2):
    p = b_imgs[j]
    sc, dx, dy = p.place(page, (bx0 + j * (bw + 0.4)) * IN, Y(b_top + title_h + 0.08 + bh), bw * IN, bh * IN)
    c.setStrokeColorRGB(0, 0, 0); c.setLineWidth(p.lw * sc)
    for (rx0, ry0, rx1, ry1) in p.rects:                                  # pt from page top-left
        c.rect(rx0 * sc + dx, (p.ph - ry1) * sc + dy, (rx1 - rx0) * sc, (ry1 - ry0) * sc, stroke=1, fill=0)
c.save(); page.merge_page(PdfReader(post).pages[0])
page.compress_content_streams()
pdf_out = OUT / "Fig6_CCC_regenerated.pdf"
with open(pdf_out, "wb") as f: writer.write(f)
subprocess.run(["pdftoppm", "-r", "450", "-png", "-singlefile", str(pdf_out), str(OUT / "Fig6_CCC_regenerated")], check=True)
print("wrote", pdf_out, "and", OUT / "Fig6_CCC_regenerated.png", Image.open(OUT / "Fig6_CCC_regenerated.png").size)
