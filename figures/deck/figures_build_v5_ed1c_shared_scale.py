#!/usr/bin/env python3
"""TriAD_Figures_PostReviews_v4 -> v5 (2026-11-17): Extended Data Fig. 1c on a shared colour scale.

Only the mouse Apoe panel changes (supfig1c_apoe_shared_scale_final.R; the hAPOE PNG is
byte-identical on the shared scale, so it needs no swap).

pptx: the embedded PNG of the old Apoe panel (found by md5) is replaced inside the zip; every other
      part is copied through byte for byte, so slide part names, shape ids and layout stay as in v4.
pdf:  every page is taken from v4 except the one holding ED Fig. 1c, which is recomposed exactly as
      figures_compose_pdf_v3.py composed it for v4 (blank base, final_size vector panels at the deck
      positions, titles and panel letters in Arial Bold). As a check the same page is first rebuilt
      from the v4 deck with the OLD Apoe panel and must match v4 visually.

usage (repo root): python3 figures/deck/figures_build_v5_ed1c_shared_scale.py <old_1c_dir> <check_dir>
  old_1c_dir: copies of the pre-change final_size/SupFig1c_Apoe.{png,pdf}
"""
import hashlib, io, sys, zipfile, subprocess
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
from reportlab.lib.utils import ImageReader
import numpy as np
from PIL import Image

FIG = Path("manuscript/figures/figures_reviews"); FS = FIG / "final_size"
V4X, V4P = FIG / "TriAD_Figures_PostReviews_v4.pptx", FIG / "TriAD_Figures_PostReviews_v4.pdf"
V5X, V5P = FIG / "TriAD_Figures_PostReviews_v5.pptx", FIG / "TriAD_Figures_PostReviews_v5.pdf"
OLD = Path(sys.argv[1]); CHECK = Path(sys.argv[2]); CHECK.mkdir(parents=True, exist_ok=True)
assert not V5X.exists() and not V5P.exists(), "v5 already exists; not overwriting"
md5 = lambda b: hashlib.md5(b).hexdigest()

old_png, new_png = (OLD / "SupFig1c_Apoe.png").read_bytes(), (FS / "SupFig1c_Apoe.png").read_bytes()
assert md5(old_png) != md5(new_png)
assert Image.open(io.BytesIO(old_png)).size == Image.open(io.BytesIO(new_png)).size

# ------------------------------------------------------------------ pptx
with zipfile.ZipFile(V4X) as zin:
    hits = [i.filename for i in zin.infolist() if i.filename.startswith("ppt/media/")
            and md5(zin.read(i.filename)) == md5(old_png)]
    assert len(hits) == 1, hits
    users = [n for n in zin.namelist() if n.endswith(".rels") and Path(hits[0]).name in zin.read(n).decode()]
    print("replacing", hits[0], "used by", users)
    with zipfile.ZipFile(V5X, "w") as zout:
        for info in zin.infolist():
            data = new_png if info.filename == hits[0] else zin.read(info.filename)
            zout.writestr(info, data, compress_type=info.compress_type)
print("wrote", V5X)

# ------------------------------------------------------------------ pdf (logic from figures_compose_pdf_v3.py)
pdfmetrics.registerFont(TTFont("ArialB", "/System/Library/Fonts/Supplemental/Arial Bold.ttf"))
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

def compose_page(slide, panels):
    """blank page + vector panels + titles/letters, as v4 did for fully rebuilt slides"""
    w_ = PdfWriter(); page = w_.add_blank_page(PW, PH)
    for sh in slide.shapes:
        if sh.shape_type != 13: continue
        h5 = md5(sh.image.blob)
        assert h5 in panels, f"picture on this slide has no final_size vector panel: {sh.name}"
        p = PdfReader(panels[h5]).pages[0]
        pw, ph = float(p.mediabox.width), float(p.mediabox.height)
        x, y, w, h = rect(sh)
        page.merge_transformed_page(p, Transformation().scale(w / pw, h / ph).translate(x, y))
    buf = io.BytesIO(); c = canvas.Canvas(buf, pagesize=(PW, PH))
    for sh, box in labels_abs(slide.shapes):
        t = sh.text_frame.text.strip(); size = 10 if len(t) == 1 else 14
        c.setFont("ArialB", size); c.drawString(box[0] * PT + 7.2, PH - (box[1] * PT + 3.6 + size * 0.85), t)
    c.save(); page.merge_page(PdfReader(buf).pages[0])
    page.compress_content_streams()
    out = io.BytesIO(); w_.write(out); out.seek(0)
    return PdfReader(out).pages[0]

panels_now = {md5(p.read_bytes()): p.with_suffix(".pdf") for p in FS.glob("*.png")}
panels_old = dict(panels_now); panels_old[md5(old_png)] = OLD / "SupFig1c_Apoe.pdf"

v4 = Presentation(V4X); v5 = Presentation(V5X)
k = [i for i, s in enumerate(v5.slides) if any(sh.shape_type == 13 and md5(sh.image.blob) == md5(new_png)
                                              for sh in s.shapes)]
assert len(k) == 1, k; k = k[0]
assert v4.slides[k].slide_id == v5.slides[k].slide_id
print(f"ED Fig. 1c is on slide/page {k + 1}")
base = PdfReader(V4P)
assert len(base.pages) == len(v5.slides) == len(v4.slides), (len(base.pages), len(v5.slides))

# check: the old slide recomposed with the old panel must reproduce v4's page
chk = PdfWriter(); chk.add_page(compose_page(v4.slides[k], panels_old)); chk.write(CHECK / "page_old_rebuilt.pdf")
subprocess.run(["pdftoppm", "-f", str(k + 1), "-l", str(k + 1), "-r", "100", "-png", "-singlefile", str(V4P),
                str(CHECK / "v4_page")], check=True)
subprocess.run(["pdftoppm", "-r", "100", "-png", "-singlefile", str(CHECK / "page_old_rebuilt.pdf"),
                str(CHECK / "old_rebuilt")], check=True)
a = np.asarray(Image.open(CHECK / "v4_page.png").convert("L"), dtype=float)
b = np.asarray(Image.open(CHECK / "old_rebuilt.png").convert("L"), dtype=float)
assert a.shape == b.shape, (a.shape, b.shape)
diff = np.abs(a - b); print(f"v4 page vs old-panel rebuild: mean |diff| {diff.mean():.4f}, pixels >32 off: {(diff > 32).mean():.5%}")
assert (diff > 32).mean() < 0.001, "rebuild does not reproduce v4; stop"

writer = PdfWriter()
for i, pg in enumerate(base.pages):
    writer.add_page(compose_page(v5.slides[k], panels_now) if i == k else pg)
writer.compress_identical_objects(remove_identicals=True, remove_orphans=True)
with open(V5P, "wb") as f: writer.write(f)
print("wrote", V5P, len(writer.pages), "pages")
subprocess.run(["pdftoppm", "-f", str(k + 1), "-l", str(k + 1), "-r", "150", "-png", "-singlefile", str(V5P),
                str(CHECK / "v5_page")], check=True)
