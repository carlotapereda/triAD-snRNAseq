#!/usr/bin/env python3
"""TriAD_Figures_PostReviews_v5 -> v6 (2026-11-17): the last bitmap panels become vector art.

A per-page audit of the v5 PDF (pdftotext / pdfimages) found six panels whose every label was pixels,
which fails Nature Communications' "all text must be editable": Fig. 3a-c, Fig. 6a-b, Extended Data
Fig. 1f, Extended Data Fig. 4f-g and Extended Data Fig. 6. Everything else already had live text.

Vector sources (all under final_size/, see REPLACEMENT_MAP.md):
  Fig3a_DEG_counts.pdf                      ggsave PDF written by fig3a_DEG_counts.R in the same run as the PNG
  Fig3{b,c}_upset_*.pdf (+ new PNGs)        fig3bc_upset_vector.R (UpSet grobs captured as vector)
  Fig6_CCC_regenerated.pdf (+ new PNG)      fig6_assemble_vector.py over the CellChat PDFs (cellchat_rerun_vector.R)
  SupFig1g_endothelial_and_mural_markers.pdf  supfig1f_vascular_dotplot_vector.R (same DotPlot, Quartz PDF)
  SupFig4{f,g}_*.pdf                        ggsave PDFs written with the PNGs by logfc_sex_correlation.R /
                                            pseudobulk_interaction_DE.R
  SupFig6_panelC_combined_heatmap.pdf       heatmap_LR.R re-run in pdf mode (cellchat_rerun_vector.R)

pptx: v5 copied part for part; only the media files of panels whose PNG was re-rendered (Fig. 3b, 3c,
      Fig. 6) are replaced, located by slide + shape id, after checking that no other slide uses them.
pdf:  18 pages are taken from v5 unchanged. The five affected pages (3, 6, 9, 21, 23) are rebuilt from
      a blank page so the old bitmaps are not left hidden in the file: every picture on the slide is
      merged from its vector PDF (the PANELS entry, or final_size/<name>.pdf found by the PNG's md5 as
      figures_compose_pdf_v3.py did) into the shape's box, and all titles / panel letters are redrawn
      (Arial Bold, 14 pt titles / 10 pt letters, same placement rule as figures_compose_pdf_v3.py).
      The one styled text box (Fig. 3a's title, Arial 10 pt with italic APOE runs) is redrawn run by run.

usage (repo root): python3 figures/deck/figures_build_v6_vector_panels.py   (needs swift for the font step)
"""
import hashlib, io, zipfile
from pathlib import Path
from pptx import Presentation
from pptx.oxml.ns import qn
from pypdf import PdfReader, PdfWriter, Transformation
import pypdf.filters as _pf
for _k in ("ZLIB_MAX_OUTPUT_LENGTH", "MAX_DECLARED_STREAM_LENGTH", "FLATE_MAX_BUFFER_SIZE",
           "MAX_ARRAY_BASED_STREAM_OUTPUT_LENGTH"):
    setattr(_pf, _k, 2_000_000_000)
from reportlab.pdfgen import canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from PIL import Image

FIG = Path("manuscript/figures/figures_reviews"); FS = FIG / "final_size"
V5X, V5P = FIG / "TriAD_Figures_PostReviews_v5.pptx", FIG / "TriAD_Figures_PostReviews_v5.pdf"
V6X, V6P = FIG / "TriAD_Figures_PostReviews_v6.pptx", FIG / "TriAD_Figures_PostReviews_v6.pdf"
assert not V6X.exists() and not V6P.exists(), "v6 already exists; not overwriting"
md5 = lambda b: hashlib.md5(b).hexdigest()

# (slide, picture shape id, vector pdf, replacement png or None)
PANELS = [
    (3, 4,  FS / "Fig3a_DEG_counts.pdf", None),
    (3, 10, FS / "Fig3b_upset_male_18mo.pdf", FS / "Fig3b_upset_male_18mo.png"),
    (3, 14, FS / "Fig3c_upset_female_18mo.pdf", FS / "Fig3c_upset_female_18mo.png"),
    (6, 12, FS / "Fig6_CCC_regenerated.pdf", FS / "Fig6_CCC_regenerated.png"),
    (9, 10, FS / "SupFig1g_endothelial_and_mural_markers.pdf", None),
    (21, 6, FS / "SupFig4f_logFC_sex_correlation_oli_inh.pdf", None),
    (21, 8, FS / "SupFig4g_oligo_effectsize_by_sex.pdf", None),
    (23, 6, FS / "SupFig6_panelC_combined_heatmap.pdf", None),
]
for _, _, pdf, png in PANELS:
    assert pdf.exists(), pdf
    if png: assert png.exists(), png

prs = Presentation(V5X)
slides = list(prs.slides)
def pic(k, sid):
    sh = {s.shape_id: s for s in slides[k - 1].shapes}[sid]
    assert sh.shape_type == 13, (k, sid)
    return sh

# ------------------------------------------------------------------ pptx
swaps = {}                                             # media part name -> new bytes
with zipfile.ZipFile(V5X) as zin:
    names = zin.namelist()
    for k, sid, pdf, png in PANELS:
        sh = pic(k, sid)
        rId = sh._element.blip_rId
        target = slides[k - 1].part.rels[rId].target_part.partname   # /ppt/media/imageN.png
        media = str(target).lstrip("/")
        blob = zin.read(media)
        assert md5(blob) == md5(sh.image.blob)
        users = [n for n in names if n.endswith(".rels") and Path(media).name in zin.read(n).decode()]
        pw, ph = Image.open(io.BytesIO(blob)).size
        vp = PdfReader(str(pdf)).pages[0]
        vw, vh = float(vp.mediabox.width), float(vp.mediabox.height)
        print(f"slide {k:2d} shape {sid:2d} {media:26s} {pw}x{ph}px  aspect png {pw/ph:.4f} pdf {vw/vh:.4f}  -> {pdf.name}")
        assert abs(pw / ph - vw / vh) < 0.01, "vector PDF aspect differs from the deck image"
        if png:
            assert users == [f"ppt/slides/_rels/{Path(str(slides[k-1].part.partname)).name}.rels"], users
            new = png.read_bytes()
            nw, nh = Image.open(io.BytesIO(new)).size
            # the deck stretches the image into its fixed box, so a few px of trim difference are fine
            assert abs(nw / pw - 1) < 0.002 and abs(nh / ph - 1) < 0.002, f"replacement PNG {nw}x{nh} vs deck image {pw}x{ph}"
            assert md5(new) != md5(blob), f"{png} is identical to what the deck already holds"
            swaps[media] = new
    with zipfile.ZipFile(V6X, "w") as zout:
        for info in zin.infolist():
            data = swaps.get(info.filename) or zin.read(info.filename)
            zout.writestr(info, data, compress_type=info.compress_type)
print("wrote", V6X, "with", len(swaps), "media swaps")

# ------------------------------------------------------------------ pdf
FONTS = "/System/Library/Fonts/Supplemental/"
pdfmetrics.registerFont(TTFont("ArialB", FONTS + "Arial Bold.ttf"))
pdfmetrics.registerFont(TTFont("Arial", FONTS + "Arial.ttf"))
pdfmetrics.registerFont(TTFont("ArialI", FONTS + "Arial Italic.ttf"))
pdfmetrics.registerFont(TTFont("ArialBI", FONTS + "Arial Bold Italic.ttf"))
PT = 72 / 914400; PW, PH = 612, 792
def is_label(sh):
    if not sh.has_text_frame: return False
    t = sh.text_frame.text.strip()
    return (len(t) == 1 and t.isalpha() and t.islower()) or t.startswith(("Figure", "Extended Data Figure"))
def rect(sh, box=None):
    x, y, w, h = [v * PT for v in (box or (sh.left, sh.top, sh.width, sh.height))]
    return x, PH - y - h, w, h
def labels_abs(shapes, tf=lambda x, y, w, h: (x, y, w, h)):
    for sh in shapes:
        if sh.shape_type == 6:
            xf = sh._element.grpSpPr.find(qn("a:xfrm"))
            off, ext = xf.find(qn("a:off")), xf.find(qn("a:ext"))
            cho, che = xf.find(qn("a:chOff")), xf.find(qn("a:chExt"))
            sx = int(ext.get("cx")) / int(che.get("cx")); sy = int(ext.get("cy")) / int(che.get("cy"))
            ox, oy, cx0, cy0 = int(off.get("x")), int(off.get("y")), int(cho.get("x")), int(cho.get("y"))
            inner = (lambda ox, oy, cx0, cy0, sx, sy, tf: lambda x, y, w, h:
                     tf(ox + (x - cx0) * sx, oy + (y - cy0) * sy, w * sx, h * sy))(ox, oy, cx0, cy0, sx, sy, tf)
            yield from labels_abs(sh.shapes, inner)
        elif is_label(sh):
            yield sh, tf(sh.left, sh.top, sh.width, sh.height)
def overlaps(a, b):
    ax, ay, aw, ah = a; bx, by, bw, bh = b
    return ax < bx + bw and bx < ax + aw and ay < by + bh and by < ay + ah

explicit = {(k, sid): pdf for k, sid, pdf, _ in PANELS}
rebuild = sorted({k for k, *_ in PANELS})
new_panels = {md5(p.read_bytes()): p.with_suffix(".pdf") for p in FS.glob("*.png") if p.with_suffix(".pdf").exists()}
src = PdfReader(V5P); writer = PdfWriter()
assert len(src.pages) == len(slides) == 23
for k, s in enumerate(slides, 1):
    if k not in rebuild:
        writer.add_page(src.pages[k - 1]); continue
    page = writer.add_blank_page(PW, PH)
    # 1. every picture on the slide, from its vector PDF, into the shape's box
    used = []
    for sh in s.shapes:
        if sh.shape_type != 13: continue
        pdf = explicit.get((k, sh.shape_id)) or new_panels.get(md5(sh.image.blob))
        assert pdf is not None, f"slide {k} shape {sh.shape_id}: no vector PDF for this picture"
        p = PdfReader(str(pdf)).pages[0]
        pw, ph = float(p.mediabox.width), float(p.mediabox.height)
        x, y, w, h = rect(sh)
        page.merge_transformed_page(p, Transformation().scale(w / pw, h / ph).translate(x, y))
        used.append(pdf.name)
    # 2. titles and panel letters (all of them: the page started blank)
    buf = io.BytesIO(); c = canvas.Canvas(buf, pagesize=(PW, PH), initialFontName='Arial'); drawn = []
    for sh, box in labels_abs(s.shapes):
        t = sh.text_frame.text.strip(); size = 10 if len(t) == 1 else 14
        x = box[0] * PT + 7.2; y = PH - (box[1] * PT + 3.6 + size * 0.85)
        c.setFont("ArialB", size); c.drawString(x, y, t); drawn.append(t)
    # 3. other text boxes (Fig. 3a's styled title), run by run with the run's own italic/bold
    for sh in s.shapes:
        if sh.shape_type == 13 or is_label(sh) or not sh.has_text_frame or not sh.text_frame.text.strip(): continue
        x0 = sh.left * PT + 7.2; ytop = sh.top * PT + 3.6
        for para in sh.text_frame.paragraphs:
            x = x0; size = max([r.font.size.pt for r in para.runs if r.font.size] or [10])
            y = PH - (ytop + size * 0.85)
            for r in para.runs:
                f = {(False, False): "Arial", (True, False): "ArialI", (False, True): "ArialB", (True, True): "ArialBI"}[
                    (bool(r.font.italic), bool(r.font.bold))]
                c.setFont(f, r.font.size.pt if r.font.size else size); c.drawString(x, y, r.text)
                x += pdfmetrics.stringWidth(r.text, f, r.font.size.pt if r.font.size else size)
            ytop += size * 1.2
        drawn.append(sh.text_frame.text.strip()[:30] + "...")
    c.showPage(); c.save(); page.merge_page(PdfReader(buf).pages[0])
    print(f"page {k:2d}: rebuilt from blank with {used}; text {drawn}")
for pg in writer.pages: pg.compress_content_streams()
writer.compress_identical_objects(remove_identicals=True, remove_orphans=True)
tmp = V6P.with_name(V6P.stem + "_unembedded.pdf")
with open(tmp, "wb") as f: writer.write(f)
# last step: re-record the whole document through macOS Quartz so the base-14 Helvetica referenced by
# the v2-export pages and R's pdf() panels is embedded (TrueType subsets). Checked 2026-11-17: all 23
# pages render identically (hairline anti-aliasing only), same 371 images at the same pixel sizes.
import subprocess
subprocess.run(["swift", "figures/deck/pdf_embed_fonts_quartz.swift", str(tmp), str(V6P)], check=True)
tmp.unlink()
print("wrote", V6P, len(writer.pages), "pages (fonts embedded via Quartz)")
