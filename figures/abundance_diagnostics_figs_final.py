#!/usr/bin/env python3
# Final-size versions of the two scCODA diagnostic panels of Extended Data Fig. 2, built from the
# same replicate files and with the same computations, encodings and colors as
# abundance_diagnostics_figs.py; only size, fonts and layout change.
#   SupFig2g_reference_sensitivity_major  180 x 88 mm
#   SupFig2h_convergence_stability        180 x 76 mm
# Moved out of the panels, for the legend:
#   2g suptitle: "Reference cell type sensitivity, major level (scCODA, 100,000 draws). Each column
#     is a different reference cell type, whose own effect is fixed at zero; black outline = credible
#     in every replicate. No biological effect is credible under any reference, including
#     oligodendrocyte precursors, whose previously reported effects are not supported."
#   2h suptitle: "Sampling stability of the compositional model (major level, same reference and
#     covariates). Posterior inclusion probability is the quantity thresholded for credibility, so it
#     must be reproducible between identical fits."
#   2h in-axes note "points below the line are more reproducible at 100,000 draws" is kept (short).
# The boxplot jitter is now seeded (the original was unseeded, so point x-positions differ slightly
# between runs; y-values are identical).
#
#   conda run -n sccoda-env python figures/abundance_diagnostics_figs_final.py
import glob, sys
import numpy as np, pandas as pd
from pathlib import Path
sys.path.insert(0, "figures")
import figstyle as fs
import matplotlib.pyplot as plt

REP = Path("results/abundance/sccoda/replicates")
COV_LABEL = {"C(genotype, Treatment('E33'))[T.E44]": "APOE4/4",
             "C(sex, Treatment('Male'))[T.Female]":  "sex",
             "C(age, Treatment('06Mo'))[T.12Mo]":    "12 vs 6 Mo",
             "C(age, Treatment('06Mo'))[T.18Mo]":    "18 vs 6 Mo"}


def load(pattern):
    fs_ = glob.glob(str(REP / pattern))
    if not fs_:
        return None
    d = pd.concat([pd.read_csv(f) for f in fs_]); d.columns = [c.strip() for c in d.columns]
    return d


# ---------------------------------------------------------------- reference sensitivity
d = load("major_ref-*_draws100000_rep*.csv")
d = d[~d.Covariate.str.startswith(("med_", "mean_"))]
g = (d.groupby(["reference", "Covariate", "Cell Type"])
       .agg(incl=("Inclusion probability", "mean"),
            n_cred=("credible", "sum"), n_rep=("credible", "size")).reset_index())
g["is_ref"] = g["Cell Type"] == g["reference"]
refs = sorted(g["reference"].unique()); cts = sorted(g["Cell Type"].unique())
covs = [c for c in COV_LABEL if c in set(g["Covariate"])]

W, H = fs.FULL, 88
fig, axes = fs.figure(W, H, ncols=len(covs), sharey=True)
L, R = 28.5 / W, 1 - 13 / W
fig.subplots_adjust(left=L, right=R, top=1 - 4.5 / H, bottom=19 / H, wspace=0.08)
for ax, cov in zip(axes, covs):
    sub = g[g["Covariate"] == cov]
    M = np.full((len(cts), len(refs)), np.nan)
    for i, ct in enumerate(cts):
        for j, r in enumerate(refs):
            row = sub[(sub["Cell Type"] == ct) & (sub["reference"] == r)]
            if len(row) and not row.iloc[0]["is_ref"]:
                M[i, j] = row.iloc[0]["incl"]
    im = ax.imshow(M, cmap="RdPu", vmin=0, vmax=1, aspect="auto")
    for i in range(len(cts)):
        for j in range(len(refs)):
            if np.isnan(M[i, j]):
                ax.text(j, i, "ref", ha="center", va="center", fontsize=5.5, color="0.55",
                        style="italic")
            else:
                row = sub[(sub["Cell Type"] == cts[i]) & (sub["reference"] == refs[j])].iloc[0]
                if row["n_cred"] == row["n_rep"]:
                    ax.add_patch(plt.Rectangle((j - .5, i - .5), 1, 1, fill=False,
                                               edgecolor="black", lw=1))
                ax.text(j, i, f"{M[i, j]:.2f}", ha="center", va="center", fontsize=5.5,
                        color="white" if M[i, j] > .6 else "0.25")
    ax.set_xticks(range(len(refs)))
    ax.set_xticklabels([r.replace(".", "\n") for r in refs], rotation=90, linespacing=1.0)
    ax.set_title(COV_LABEL[cov], fontsize=7, pad=2)
    ax.tick_params(length=1.5)
    for sp in ax.spines.values(): sp.set_visible(True)
axes[0].set_yticks(range(len(cts))); axes[0].set_yticklabels(cts)
top, bot = 1 - 4.5 / H, 19 / H
cax = fig.add_axes([R + 2.5 / W, bot, 2.2 / W, top - bot])
cb = fig.colorbar(im, cax=cax); cb.set_label("Mean inclusion probability", labelpad=2)
cb.outline.set_linewidth(0.5); cax.tick_params(width=0.5, length=1.5)
fs.save(fig, "SupFig2g_reference_sensitivity_major")

# ---------------------------------------------------------------- sampling stability
lo = load("major_ref-Excitatory.Neurons_draws8000_rep*.csv")
hi = load("major_ref-Excitatory.Neurons_draws100000_rep*.csv")
N = min(lo["replicate"].nunique(), hi["replicate"].nunique())
assert N >= 3


def spread(d, n):
    keep = sorted(d["replicate"].unique())[:n]
    p = (d[d["replicate"].isin(keep)]
         .pivot_table(index=["Covariate", "Cell Type"], columns="replicate",
                      values="Inclusion probability"))
    return (p.max(axis=1) - p.min(axis=1)).rename("range")


r_lo, r_hi = spread(lo, N), spread(hi, N)
common = r_lo.index.intersection(r_hi.index)
r_lo, r_hi = r_lo.loc[common], r_hi.loc[common]

W, H = fs.FULL, 76
fig, axs = fs.figure(W, H, ncols=2)
fig.subplots_adjust(left=12 / W, right=1 - 2 / W, top=1 - 8 / H, bottom=9 / H, wspace=0.22)
axs[0].scatter(r_lo, r_hi, s=10, color="#4477aa", edgecolor="k", linewidth=.2, alpha=.85)
m = max(r_lo.max(), r_hi.max()) * 1.08
axs[0].plot([0, m], [0, m], color="0.6", lw=.6, ls="--")
axs[0].set_xlabel(f"Range across {N} identical fits, 8,000 draws")
axs[0].set_ylabel(f"Range across {N} identical fits, 100,000 draws")
n_better = int((r_hi < r_lo).sum())
axs[0].set_title(f"{n_better} of {len(r_hi)} terms are more reproducible with longer chains\n"
                 f"median range {r_lo.median():.3f} to {r_hi.median():.3f}", fontsize=7,
                 linespacing=1.15)
axs[0].text(.03, .97, "points below the line are\nmore reproducible at 100,000 draws",
            transform=axs[0].transAxes, ha="left", va="top", fontsize=6, color="0.35")

axs[1].boxplot([r_lo.values, r_hi.values], tick_labels=["8,000", "100,000"], widths=.55,
               medianprops=dict(color="firebrick", lw=1.0),
               boxprops=dict(lw=.5), whiskerprops=dict(lw=.5), capprops=dict(lw=.5),
               flierprops=dict(markersize=2))
rng = np.random.default_rng(1)
for i, r in enumerate([r_lo, r_hi], start=1):
    axs[1].scatter(rng.normal(i, .045, len(r)), r, s=5, color="0.35", alpha=.6, lw=0, zorder=3)
axs[1].set_ylabel("Range of inclusion probability\nacross identical fits", linespacing=1.1)
axs[1].set_xlabel("Draws per fit")
axs[1].set_title("Distribution of replicate disagreement", fontsize=7)
fs.save(fig, "SupFig2h_convergence_stability")
