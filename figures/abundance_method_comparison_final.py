#!/usr/bin/env python3
# Final-size (180 x 75 mm) version of the method-comparison panel (Extended Data Fig. 2, file
# SupFig2f_method_comparison). Same data, encoding and colors as abundance_method_comparison.py
# (whose data-assembly code is reused verbatim, not re-implemented); only size, fonts and layout
# change. Moved out of the panel, for the legend:
#   suptitle: "Does the change of method explain the change in findings? Filled square = the analysis
#     supports an effect. Most originally reported effects do not survive the multiple-testing
#     correction specified in the original script, before any compositional model is applied."
#   column labels were shortened; full definitions:
#     ANOVA raw p   = three-way ANOVA as published, raw p < 0.05
#     ANOVA BH      = same ANOVA, BH-corrected within cell type
#     scCODA        = credible in all 3 replicate fits
#     crumblr BH    = crumblr, BH corrected
#     Beta reg. BH  = beta regression, BH corrected
#   "ref" = scCODA reference cell type (CA1.Pyramids), fixed at zero, not testable.
#
#   conda run -n sccoda-env python figures/abundance_method_comparison_final.py
import sys
import numpy as np
sys.path.insert(0, "figures")
import figstyle as fs
import matplotlib.pyplot as plt

src = open("abundance_method_comparison.py").read().split("fig, axes = plt.subplots")[0]
ns = {}; exec(src, ns)
a, sc, crg, mg = ns["a"], ns["sc"], ns["crg"], ns["mg"]
CTS, REF, FACTORS, FACTOR_LABEL = ns["CTS"], ns["REF"], ns["FACTORS"], ns["FACTOR_LABEL"]
METHODS = ["ANOVA\nraw p", "ANOVA\nBH", "scCODA\n3/3 reps", "crumblr\nBH", "Beta\nreg. BH"]

W, H = 180, 75
fig, axes = fs.figure(W, H, ncols=3, sharey=True)
fig.subplots_adjust(left=28 / W, right=1 - 1.5 / W, top=1 - 5 / H, bottom=7.5 / H, wspace=0.03)
for ax, fac in zip(axes, FACTORS):
    M = np.zeros((len(CTS), 5))
    for i, ct in enumerate(CTS):
        av = a[(a["fine"] == ct) & (a["term"] == fac)]
        M[i, 0] = 1 if len(av) and (av["p"] < .05).any() else 0
        M[i, 1] = 1 if len(av) and (av["q_within"] < .05).any() else 0
        sv = sc[(sc["Cell Type"] == ct) & (sc["factor"] == fac)]
        M[i, 2] = 1 if len(sv) and sv["robust"].any() else 0
        if ct == REF:
            M[i, 2] = np.nan
        cv = crg[(crg["cell_type"] == ct) & (crg["factor"] == fac)]
        M[i, 3] = 1 if len(cv) and (cv["p_adj"] < .05).any() else 0
        mv = mg[(mg["celltype"] == ct) & (mg["factor"] == fac)]
        M[i, 4] = 1 if len(mv) and (mv["p_adj"] < .05).any() else 0
    for i in range(len(CTS)):
        for j in range(5):
            if np.isnan(M[i, j]):
                ax.text(j, i, "ref", ha="center", va="center", fontsize=6, color="0.55",
                        style="italic")
            else:
                filled = M[i, j] == 1
                ax.scatter(j, i, s=42, marker="s", color="#b2182b" if filled else "white",
                           edgecolor="#b2182b" if filled else "0.75", linewidth=0.6, zorder=3)
    ax.set_xticks(range(5)); ax.set_xticklabels(METHODS, fontsize=6, linespacing=1.0)
    ax.set_xlim(-.5, 4.5); ax.set_ylim(-.6, len(CTS) - .4)
    ax.set_title(FACTOR_LABEL[fac], fontsize=7, pad=2)
    ax.grid(axis="y", color="0.92", lw=.5, zorder=0)
    ax.tick_params(axis="y", length=0)
    for sp in ("top", "right", "left"):
        ax.spines[sp].set_visible(False)
axes[0].set_yticks(range(len(CTS))); axes[0].set_yticklabels(CTS)
fs.save(fig, "SupFig2f_method_comparison")
