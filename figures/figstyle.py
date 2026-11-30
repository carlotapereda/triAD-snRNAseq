# Shared figure style for final-size panels (Nature Communications / Nature figure specs, checked
# 2026-09-23): panels are drawn at their printed size in mm, Arial, 5-7 pt text (we use 6 pt for
# labels and ticks, 7 pt for panel titles), lines >= 0.5 pt, saved as vector PDF plus 600 dpi PNG.
# Full page width is 180 mm, single column 88 mm.
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path

MM = 1 / 25.4
OUT = Path("manuscript/figures/figures_reviews/final_size")
FULL, HALF, THIRD = 180, 88, 58

def use():
    plt.rcParams.update({
        "font.family": "Arial", "font.size": 6,
        "axes.titlesize": 7, "axes.labelsize": 6, "xtick.labelsize": 6, "ytick.labelsize": 6,
        "legend.fontsize": 6, "legend.title_fontsize": 6, "figure.titlesize": 7,
        "axes.linewidth": 0.5, "xtick.major.width": 0.5, "ytick.major.width": 0.5,
        "xtick.major.size": 2, "ytick.major.size": 2, "xtick.major.pad": 1.5, "ytick.major.pad": 1.5,
        "axes.titlepad": 3, "axes.labelpad": 2, "lines.linewidth": 0.75,
        "axes.spines.top": False, "axes.spines.right": False,
        "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
        "savefig.dpi": 600,
    })

def figure(w_mm, h_mm, **kw):
    use()
    return plt.subplots(figsize=(w_mm * MM, h_mm * MM), **kw)

def save(fig, name):
    """save at exactly the requested size (no bbox cropping, so the printed size is known)."""
    OUT.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(OUT / f"{name}.{ext}", dpi=600)
    w, h = fig.get_size_inches() / MM
    print(f"saved {name}  {w:.0f} x {h:.0f} mm")
    plt.close(fig)
