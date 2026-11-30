#!/usr/bin/env python3
"""Build TriAD_Figures_PostReviews_v3.pptx from v2 with the final-size panels (2026-09-23).

Every new panel is placed at 100% of its printed size (panels in
manuscript/figures/figures_reviews/final_size/, see REPLACEMENT_MAP.md), so text stays 6-7 pt.
Lab-made embedded art is left where it was. Extended Data figures keep their numbers; extra pages
are titled "(continued)" (CPS decision 2026-09-23). ED Fig. 1 becomes 5 pages, ED Fig. 3 4 pages.

  python3 figures/deck/figures_build_deck_v3.py      (needs python-pptx)
"""
import copy
from pathlib import Path
from pptx import Presentation
from pptx.util import Mm

FIGDIR = Path("manuscript/figures/figures_reviews")
SRC, OUT = FIGDIR / "TriAD_Figures_PostReviews_v2.pptx", FIGDIR / "TriAD_Figures_PostReviews_v4.pptx"
FS, OLD = FIGDIR / "final_size", FIGDIR / "individual_figures"
X0 = 18.0                      # left edge of the 180 mm content column on a 215.9 mm slide
prs = Presentation(SRC)
S = list(prs.slides)           # original slide order, 1-based below via S[n-1]


def mm(e): return e / 36000


def remove_ids(slide, ids):
    for sh in list(slide.shapes):
        if sh.shape_id in ids:
            sh._element.getparent().remove(sh._element)


def letters(slide):
    return [sh for sh in slide.shapes if sh.has_text_frame and len(sh.text_frame.text.strip()) == 1
            and sh.text_frame.text.strip().islower()]


OLD_SIZE = {"SupFig1g_endothelial_and_mural_markers": 142.7}   # unchanged panel: keep its v2 width (mm)


def pic(slide, name, x, y, scale=1.0, folder=FS, width_mm=None):
    """place <name>.png at (x, y) mm at its printed size (final_size PNGs are 600 dpi)."""
    from PIL import Image
    p = folder / f"{name}.png"
    w_px, h_px = Image.open(p).size
    if width_mm is not None:
        w = width_mm; h = w * h_px / w_px
    elif folder == FS:
        w, h = w_px / 600 * 25.4 * scale, h_px / 600 * 25.4 * scale
    else:
        w = OLD_SIZE[name]; h = w * h_px / w_px
    slide.shapes.add_picture(str(p), Mm(x), Mm(y), Mm(w), Mm(h))
    return w, h


def letter(slide, template, text, x, y):
    el = copy.deepcopy(template._element)
    used = [int(i) for i in slide.shapes._spTree.xpath(".//p:cNvPr/@id")]
    el.xpath("./p:nvSpPr/p:cNvPr")[0].set("id", str(max(used + [1]) + 1))
    slide.shapes._spTree.append(el)
    sh = slide.shapes[-1]
    sh.left, sh.top = Mm(x), Mm(y)
    runs = sh.text_frame.paragraphs[0].runs
    runs[0].text = text
    for r in runs[1:]: r.text = ""


def set_title(slide, text):
    for sh in slide.shapes:
        if sh.has_text_frame and sh.text_frame.text.strip().startswith(("Extended Data Figure", "Figure")):
            runs = sh.text_frame.paragraphs[0].runs
            runs[0].text = text
            for r in runs[1:]: r.text = ""
            return


def reset(slide, title):
    """strip every picture and panel letter, keep the title; return a letter template."""
    tmpl = copy.deepcopy(letters(slide)[0]) if letters(slide) else None
    for sh in list(slide.shapes):
        if sh.shape_type == 13 or (sh.has_text_frame and len(sh.text_frame.text.strip()) == 1
                                   and sh.text_frame.text.strip().islower()):
            sh._element.getparent().remove(sh._element)
    set_title(slide, title)
    return tmpl


class Tmpl:                    # wrapper so a detached deep-copied letter can be cloned again
    def __init__(self, el): self._element = el


def new_slide_after(ref_slide, after_slide):
    """blank slide with ref_slide's layout and title box, moved to just after after_slide."""
    s = prs.slides.add_slide(ref_slide.slide_layout)
    for ph in list(s.placeholders): ph._element.getparent().remove(ph._element)
    for sh in ref_slide.shapes:
        if sh.has_text_frame and sh.text_frame.text.strip().startswith("Extended Data Figure"):
            s.shapes._spTree.append(copy.deepcopy(sh._element))
    lst = prs.slides._sldIdLst
    ids = list(lst)
    new = ids[-1]; lst.remove(new)
    pos = [prs.slides.get(int(i.get("id"))) for i in lst].index(after_slide)
    lst.insert(pos + 1, new)
    return s


def place_rows(slide, tmpl, rows, y=18.0, gap=3.0):
    """rows: list of lists of (letter or None, name[, folder]); items in a row sit side by side."""
    for row in rows:
        x, hmax = X0, 0
        for item in row:
            lt, name = item[0], item[1]
            folder = item[2] if len(item) > 2 else FS
            w, h = pic(slide, name, x, y, folder=folder)
            if lt: letter(slide, tmpl, lt, x - 7, y - 1.5)
            x += w + 2; hmax = max(hmax, h)
        y += hmax + gap
    assert y < 272, f"page overflow ({y:.0f} mm)"
    return y


# ---------------------------------------------------------------- Figure 1 (slide 1): swap in place
s = S[0]
remove_ids(s, {4, 8})                       # old condition UMAP, old sample-collection graphic
pic(s, "Fig1_condition_umap", 105.9, 216.7)
pic(s, "Fig1a_sample_collection", 130.9, 24.8, scale=51.6 / 58.0)   # fits its box; text 5.3 pt

# ---------------------------------------------------------------- Figure 2 (slide 2)
s = S[1]
remove_ids(s, {3, 5})                       # old 2a, 2c; panel b (group 84) stays at y 69.7-117.2
pic(s, "Fig2a_scCODA_forest_fine", X0, 13)          # 180 x 55, ends above panel b (y 69.7)
pic(s, "Fig2c_scCODA_forest_cluster", X0, 120)      # 180 x 137, fills the page to y 257
for sh in letters(s):
    if sh.text_frame.text.strip() == "a": sh.left, sh.top = Mm(11), Mm(11)
    if sh.text_frame.text.strip() == "c": sh.left, sh.top = Mm(11), Mm(118)

# ---------------------------------------------------------------- Figure 3 (slide 3): d+e
s = S[2]
tm = Tmpl(copy.deepcopy(letters(s)[0]._element))
remove_ids(s, {20})
pic(s, "Fig3de_final", X0, 146)
letter(s, tm, "d", 11, 144.5)
letter(s, tm, "e", X0 + 136 + 1, 144.5)     # over the correlation heatmap, not the dot plot

# ---------------------------------------------------------------- Figure 4 (slide 4): content sat under the title
s = S[3]
for sh in s.shapes:
    if not (sh.has_text_frame and sh.text_frame.text.strip().startswith("Figure")):
        sh.top = sh.top + Mm(18)                  # lowest shape ends at 240.8 -> 258.8 mm

# ---------------------------------------------------------------- Extended Data Figure 1 (slides 7-10 + 1 new)
ed1 = [S[6], S[7], S[8], S[9]]
t = Tmpl(reset(ed1[0], "Extended Data Figure 1")._element)
for sl in ed1[1:]: reset(sl, "Extended Data Figure 1 (continued)")
ed1.append(new_slide_after(S[9], S[9]))
set_title(ed1[4], "Extended Data Figure 1 (continued)")
place_rows(ed1[0], t, [[("a", "SupFig1a_markers_combined")],
                        [("b", "SupFig1b_hippocampus_cell_type"), (None, "SupFig1b_sex")],
                        [(None, "SupFig1b_age"), (None, "SupFig1b_genotype")]])
place_rows(ed1[1], t, [[("c", "SupFig1c_hAPOE"), (None, "SupFig1c_Apoe")],
                        [("d", "SupFig1d_canonical_marker_dotplot")],
                        [("e", "SupFig1f_microglia_subclusters")]])
place_rows(ed1[2], t, [[("f", "SupFig1g_endothelial_and_mural_markers", OLD)],
                        [("g", "SupFig1i_sample_mixing_iLISI_observed_vs_null"),
                         ("h", "SupFig1k_sample_mixing_iLISI_per_cell_type")],
                        [("i", "SupFig1l_UMAP_colored_by_sample")]])
place_rows(ed1[3], t, [[("j", "SupFig1n_clustering_resolution_stability")],
                        [("k", "SupFig1o_PCA_elbow_15PCs")],
                        [("l", "SupFig1p_nuclei_per_library")],
                        [("m", "SupFig1q_UMIs_per_nucleus_by_condition"),
                         ("n", "SupFig1r_genes_per_nucleus_by_condition")]])
place_rows(ed1[4], t, [[("o", "SupFig1s_percent_mito_by_condition"),
                         ("p", "SupFig1u_fraction_low_quality_by_condition")],
                        [("q", "SuppFig1q_cellranger_metrics_by_condition")]])

# ---------------------------------------------------------------- Extended Data Figure 2 (slides 12-13; slide 11 stays)
t = Tmpl(reset(S[11], "Extended Data Figure 2 (continued)")._element)
reset(S[12], "Extended Data Figure 2 (continued)")
place_rows(S[11], t, [[("d", "SupFig2c_scCODA_forest_major")], [("e", "SupFig2d_scCODA_forest_inh")],
                      [("f", "SuppFig2_scCODA_vs_GLM_concordance")]])
place_rows(S[12], t, [[("g", "SupFig2f_method_comparison")], [("h", "SupFig2g_reference_sensitivity_major")],
                      [("i", "SupFig2h_convergence_stability")]])

# ---------------------------------------------------------------- Extended Data Figure 3 (slides 14-16 + 1 new); pages carry letters
ed3 = [S[13], S[14], S[15]]
reset(ed3[0], "Extended Data Figure 3")
for sl in ed3[1:]: reset(sl, "Extended Data Figure 3 (continued)")
ed3.append(new_slide_after(S[15], S[15]))
set_title(ed3[3], "Extended Data Figure 3 (continued)")
for k, sl in enumerate(ed3, 1):
    pic(sl, f"SupFig3_final_page{k}", X0, 16)

# ---------------------------------------------------------------- Extended Data Figure 4 (slides 17-19)
s = S[16]
remove_ids(s, {10})
pic(s, "SupFig4b_DAM_DAA_DAO_disease_state_scores", X0, 160)
t = Tmpl(reset(S[17], "Extended Data Figure 4 (continued)")._element)
place_rows(S[17], t, [[("c", "SupFig4c_high_confidence_oligodendrocyte_violin")],
                      [("d", "SupFig4d_Fig4c_genes_across_cell_types")],
                      [("e", "SupFig4e_oligodendrocyte_genes_vs_neuronal_ambient")]])
set_title(S[18], "Extended Data Figure 4 (continued)")

# ---------------------------------------------------------------- Figure 6 (slide 6): 180 mm wide, 8 pt letters
s = S[5]
for sh in list(s.shapes):
    if sh.shape_type == 13: sh._element.getparent().remove(sh._element)
pic(s, "Fig6_CCC_regenerated", X0, 14, width_mm=180)   # 12 in canvas; letters drawn to print at 8 pt

# ---------------------------------------------------------------- every panel letter: 10 pt bold, one style
from pptx.util import Pt
from pptx.enum.shapes import MSO_SHAPE_TYPE
def all_letters(shapes):
    for sh in shapes:
        if sh.shape_type == MSO_SHAPE_TYPE.GROUP: yield from all_letters(sh.shapes)
        elif sh.has_text_frame and len(sh.text_frame.text.strip()) == 1 and sh.text_frame.text.strip().islower():
            yield sh
for sl in prs.slides:
    for sh in all_letters(sl.shapes):
        for r in sh.text_frame.paragraphs[0].runs:
            r.font.size, r.font.bold, r.font.name = Pt(10), True, "Arial"

prs.save(OUT)
print("wrote", OUT, "slides:", len(prs.slides))
