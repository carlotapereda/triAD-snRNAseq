#!/usr/bin/env python3
"""Compose TriAD_Figures_PostReviews_v3.pdf directly from the v3 deck layout (2026-09-23).

PowerPoint/Keynote export could not be scripted reliably here, so the PDF is assembled without an
Office app, and keeps every new panel as vector art:
  base page   = the v2 deck exported to PDF (lab-made embedded art is taken from there)
  white-out   = every v2 picture that v3 removed, plus all titles and panel letters
  panels      = final_size/<name>.pdf placed at the exact position and size used in the v3 deck
                (identified by matching the embedded PNG to final_size/<name>.png)
  text        = titles and panel letters redrawn uniformly (Arial Bold 14 pt / 8 pt), incl. letters in groups
Slides added in v3 (continued pages) start from a blank page.

  python3 figures/deck/figures_compose_pdf_v3.py <v2_export.pdf>
"""
import hashlib, io, sys
from pathlib import Path
from pptx import Presentation
from pptx.oxml.ns import qn
from pypdf import PdfReader, PdfWriter, Transformation
import pypdf.filters as _pf
# the v2 export and the scatter-heavy panels have >75 MB content streams; these are our own files
for _k in ("ZLIB_MAX_OUTPUT_LENGTH", "MAX_DECLARED_STREAM_LENGTH", "FLATE_MAX_BUFFER_SIZE",
           "MAX_ARRAY_BASED_STREAM_OUTPUT_LENGTH"):
    setattr(_pf, _k, 2_000_000_000)
from reportlab.pdfgen import canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.utils import ImageReader

FIG = Path("manuscript/figures/figures_reviews")
V2, V3 = FIG / "TriAD_Figures_PostReviews_v2.pptx", FIG / "TriAD_Figures_PostReviews_v4.pptx"
OUT = FIG / "TriAD_Figures_PostReviews_v4.pdf"
V2PDF = Path(sys.argv[1])
FS = FIG / "final_size"
pdfmetrics.registerFont(TTFont("ArialB", "/System/Library/Fonts/Supplemental/Arial Bold.ttf"))
PT = 72 / 914400                  # EMU -> pt
PW, PH = 612, 792

md5 = lambda b: hashlib.md5(b).hexdigest()
new_panels = {md5(p.read_bytes()): p.with_suffix(".pdf") for p in FS.glob("*.png")}

def is_label(sh):
    if not sh.has_text_frame: return False
    t = sh.text_frame.text.strip()
    # panel letters are single lowercase letters; '6', '*', 'E' etc. are labels inside the art
    return (len(t) == 1 and t.isalpha() and t.islower()) or t.startswith(("Figure", "Extended Data Figure"))

def rect(sh, box=None):           # (x, y_bottom, w, h) in PDF points; box = absolute EMU box
    x, y, w, h = [v * PT for v in (box or (sh.left, sh.top, sh.width, sh.height))]
    return x, PH - y - h, w, h

def labels_abs(shapes, tf=lambda x, y, w, h: (x, y, w, h)):
    """yield (shape, absolute EMU box) for titles and panel letters, including inside groups
    (group children live in the group's child coordinate space: off/ext vs chOff/chExt)."""
    for sh in shapes:
        if sh.shape_type == 6:                       # group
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

v2 = Presentation(V2); v3 = Presentation(V3)
v2_by_id = {s.slide_id: (i, s) for i, s in enumerate(v2.slides)}   # slide ids survive a save; part names do not
base_pdf = PdfReader(V2PDF)
assert len(base_pdf.pages) == len(v2.slides), "v2 export does not match the v2 deck"
writer = PdfWriter()

for k, s3 in enumerate(v3.slides, 1):
    src = v2_by_id.get(s3.slide_id)
    ids3 = {sh.shape_id for sh in s3.shapes}
    # 1. base page
    rebuilt = src is not None and all(
        is_label(sh) or (sh.shape_type == 13 and md5(sh.image.blob) not in
                         {md5(q.image.blob) for q in s3.shapes if q.shape_type == 13})
        for sh in src[1].shapes)
    # a uniform vertical move of the lab art (Fig. 4) shows up as the same top offset on every
    # surviving non-label shape; the base page is then translated by that amount
    dy = 0
    if src is not None and not rebuilt:
        v4 = {sh.shape_id: sh for sh in s3.shapes}
        offs = {v4[sh.shape_id].top - sh.top for sh in src[1].shapes
                if sh.shape_id in v4 and not is_label(sh) and v4[sh.shape_id].shape_type == sh.shape_type
                and v4[sh.shape_id].width == sh.width}
        if len(offs) == 1: dy = offs.pop()
    if src is not None and not rebuilt:
        if dy:
            page = writer.add_blank_page(PW, PH)
            page.merge_transformed_page(base_pdf.pages[src[0]], Transformation().translate(0, -dy * PT))
        else:
            page = writer.add_page(base_pdf.pages[src[0]])
        keep3 = {md5(sh.image.blob) for sh in s3.shapes if sh.shape_type == 13}
        # compare by image content: python-pptx reuses freed shape ids for the new pictures
        gone = [(sh, None) for sh in src[1].shapes
                if sh.shape_type == 13 and md5(sh.image.blob) not in keep3] + list(labels_abs(src[1].shapes))
    else:                         # new or fully rebuilt page: nothing from v2 survives, start blank
        page = writer.add_blank_page(PW, PH); gone = []
    # 2. white-out layer
    buf = io.BytesIO(); c = canvas.Canvas(buf, pagesize=(PW, PH)); c.setFillColorRGB(1, 1, 1)
    for sh, box in gone:
        if dy: box = (box or (sh.left, sh.top, sh.width, sh.height)); box = (box[0], box[1] + dy, box[2], box[3])
        x, y, w, h = rect(sh, box)
        if is_label(sh):          # clear only the old text, not the whole (often oversized) box
            t = sh.text_frame.text.strip()
            runs = sh.text_frame.paragraphs[0].runs
            # this letter's v2 size; inherited (unset) sizes on these slides render at up to ~24 pt
            old = runs[0].font.size.pt if runs and runs[0].font.size else 24
            w = 7.2 + pdfmetrics.stringWidth(t, "ArialB", old) + 2
            h = 3.6 + old * 1.12 + (old * 0.3 if any(ch in "gjpqy" for ch in t) else 0)   # + descender
            y = PH - box[1] * PT - h
        c.rect(x, y, w, h, stroke=0, fill=1)
    c.save(); page.merge_page(PdfReader(buf).pages[0])
    # 3. panels (vector where available)
    for sh in s3.shapes:
        if sh.shape_type != 13: continue
        h5 = md5(sh.image.blob)
        if h5 in new_panels:
            p = PdfReader(new_panels[h5]).pages[0]
            pw, ph = float(p.mediabox.width), float(p.mediabox.height)
            x, y, w, h = rect(sh)
            page.merge_transformed_page(p, Transformation().scale(w / pw, h / ph).translate(x, y))
        elif src is None or h5 not in {md5(q.image.blob) for q in src[1].shapes if q.shape_type == 13}:
            # a picture v3 added that is not a final_size panel (an unchanged old panel re-placed)
            buf = io.BytesIO(); c = canvas.Canvas(buf, pagesize=(PW, PH))
            x, y, w, h = rect(sh)
            c.drawImage(ImageReader(io.BytesIO(sh.image.blob)), x, y, w, h, mask='auto')
            c.save(); page.merge_page(PdfReader(buf).pages[0])
    # 4. titles and panel letters
    buf = io.BytesIO(); c = canvas.Canvas(buf, pagesize=(PW, PH))
    for sh, box in labels_abs(s3.shapes):
        t = sh.text_frame.text.strip()
        size = 10 if len(t) == 1 else 14                    # panel letters 10 pt bold, one style
        x = box[0] * PT + 7.2          # default text-box insets 0.1 in / 0.05 in
        y = PH - (box[1] * PT + 3.6 + size * 0.85)
        c.setFont("ArialB", size); c.drawString(x, y, t)
    c.save(); page.merge_page(PdfReader(buf).pages[0])
    print(f"page {k:2d} {('rebuilt from v2 slide ' if rebuilt else 'v2 slide ') + str(src[0] + 1) if src else 'new'}")

for pg in writer.pages:
    pg.compress_content_streams()        # merge_page leaves the combined streams uncompressed
writer.compress_identical_objects(remove_identicals=True, remove_orphans=True)
with open(OUT, "wb") as f: writer.write(f)
print("wrote", OUT, len(writer.pages), "pages")
