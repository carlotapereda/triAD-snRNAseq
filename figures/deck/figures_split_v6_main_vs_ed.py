#!/usr/bin/env python3
"""Split TriAD_Figures_PostReviews_v6.pdf into main figures (pages 1-6) and Extended Data figures
(pages 7-23), 2026-11-17. Pages are copied as they are (fonts stay embedded); the split point is taken
from the page titles, not hard-coded.
usage (repo root): python3 figures/deck/figures_split_v6_main_vs_ed.py
"""
import subprocess
from pathlib import Path
from pypdf import PdfReader, PdfWriter
import pypdf.filters as _pf
for _k in ("ZLIB_MAX_OUTPUT_LENGTH", "MAX_DECLARED_STREAM_LENGTH", "FLATE_MAX_BUFFER_SIZE",
           "MAX_ARRAY_BASED_STREAM_OUTPUT_LENGTH"):
    setattr(_pf, _k, 2_000_000_000)
FIG = Path("manuscript/figures/figures_reviews")
SRC = FIG / "TriAD_Figures_PostReviews_v6.pdf"
MAIN, ED = FIG / "TriAD_MainFigures_v6.pdf", FIG / "TriAD_ExtendedDataFigures_v6.pdf"
r = PdfReader(SRC)
titles = [subprocess.run(["pdftotext", "-f", str(i), "-l", str(i), str(SRC), "-"], capture_output=True,
                         text=True).stdout.strip().split("\n")[0] for i in range(1, len(r.pages) + 1)]
is_ed = [t.startswith("Extended Data") for t in titles]
assert is_ed == sorted(is_ed), "Extended Data pages must all follow the main figures"
n_main = is_ed.index(True)
for out, pages in ((MAIN, range(0, n_main)), (ED, range(n_main, len(r.pages)))):
    w = PdfWriter()
    for i in pages: w.add_page(r.pages[i])
    w.compress_identical_objects(remove_identicals=True, remove_orphans=True)
    with open(out, "wb") as f: w.write(f)
    print(f"wrote {out.name}: {len(w.pages)} pages ({titles[pages[0]]} ... {titles[pages[-1]]})")
