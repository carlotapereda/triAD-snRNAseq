#!/usr/bin/env python3
# Final-size (180 x 62 mm) version of the scCODA vs beta-GLM concordance panel (Extended Data Fig. 2;
# file SuppFig2_scCODA_vs_GLM_concordance / SupFig2e). Same data, encodings and colors as
# abundance_concordance.py; only size, fonts and layout change. The suptitle is dropped; its text
# goes to the legend:
#   "Red rings = credible in all scCODA replicates; labels also mark GLM nominal p < 0.05; the two
#    effects are on different scales, so no identity line is drawn."
# Labels that would run off the right edge of an axis are placed to the left of their point.
#
#   conda run -n sccoda-env python figures/abundance_concordance_final.py
import sys
import numpy as np
from scipy.stats import spearmanr
sys.path.insert(0, "figures")
import figstyle as fs
import matplotlib.pyplot as plt

# reuse the loader and constants of the original script without re-running its plotting code
src = open("abundance_concordance.py").read().split("panels = [")[0]
ns = {}; exec(src, ns)
load, LEVELS, COLORS = ns["load"], ns["LEVELS"], ns["COLORS"]

panels = [(t, r, ti) for t, r, ti in LEVELS if load(t, r) is not None]
W, H = fs.FULL, 62
fig, axes = fs.figure(W, H, ncols=len(panels))
fig.subplots_adjust(left=10 / W, right=1 - 2 / W, top=1 - 7.5 / H, bottom=8 / H, wspace=0.28)

for ax, (tag, ref, title) in zip(axes, panels):
    d, ref = load(tag, ref)
    rho, p = spearmanr(d["sccoda"], d["coef"])
    ax.axhline(0, color="grey", lw=.5, ls="--"); ax.axvline(0, color="grey", lw=.5, ls="--")
    for label, sub in d.groupby("term_label"):
        ax.scatter(sub["sccoda"], sub["coef"], s=9, color=COLORS[label], label=label,
                   edgecolor="k", linewidth=.2, alpha=.85, zorder=3)
    rob = d[d["robust"]]
    ax.scatter(rob["sccoda"], rob["coef"], s=40, facecolors="none", edgecolors="firebrick",
               linewidth=0.8, zorder=4)
    ax.margins(x=0.06, y=0.08)
    fig.canvas.draw()
    x0, x1 = ax.get_xlim()
    for r in d.itertuples():
        if r.robust or r.p_val < 0.05:
            right = (r.sccoda - x0) / (x1 - x0) > 0.72
            ax.annotate(f"{r.cell_type} · {r.short}", (r.sccoda, r.coef), fontsize=6,
                        xytext=(-4 if right else 4, 3), textcoords="offset points",
                        ha="right" if right else "left", color="0.2")
    ptxt = "p < 0.001" if p < 0.001 else f"p = {p:.3f}"
    ax.set_title(f"{title}\nSpearman rho = {rho:.2f} ({ptxt}, n = {len(d)})", fontsize=7,
                 linespacing=1.15)
    ax.set_xlabel(f"scCODA effect, 94% HDI midpoint (ref {ref})")
    ax.set_ylabel("beta-GLM coefficient (logit)")

axes[0].legend(fontsize=6, frameon=False, loc="upper left", handletextpad=0.1,
               borderaxespad=0.2, labelspacing=0.25, markerscale=1.2)
fs.save(fig, "SuppFig2_scCODA_vs_GLM_concordance")
