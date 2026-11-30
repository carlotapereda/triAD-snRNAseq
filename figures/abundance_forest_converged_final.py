#!/usr/bin/env python3
# Final-size (180 mm wide) versions of the Extended Data Fig. 2 scCODA forests (major level and
# inhibitory subtypes), built from the CONVERGED 100,000-draw replicate fits exactly as in
# abundance_forest_converged.py (which produced the current SupFig2c/SupFig2d PNGs). Same data,
# encoding and colors; only size, fonts and layout change. The two-line suptitle is dropped; its text
# goes to the figure legend:
#   "scCODA, 100,000 draws, 3 replicates. Red = credible (FDR < 0.05) in every replicate;
#    P = mean inclusion probability; whiskers = union of replicate 94% HDIs; reference = <ref>."
#
#   conda run -n sccoda-env python figures/abundance_forest_converged_final.py
import glob, sys
import numpy as np, pandas as pd
from pathlib import Path
sys.path.insert(0, "figures")
import figstyle as fs
import matplotlib.pyplot as plt

REP = Path("results/abundance/sccoda/replicates")
COV = {"C(genotype, Treatment('E33'))[T.E44]": "APOE4/4 vs 3/3",
       "C(sex, Treatment('Male'))[T.Female]":  "Female vs Male",
       "C(age, Treatment('06Mo'))[T.12Mo]":    "12 vs 6 Mo",
       "C(age, Treatment('06Mo'))[T.18Mo]":    "18 vs 6 Mo"}


def load_level(tag, ref):
    fs_ = sorted(glob.glob(str(REP / f"{tag}_ref-{ref}_draws100000_rep*.csv")))
    d = pd.concat([pd.read_csv(f) for f in fs_]); d.columns = [c.strip() for c in d.columns]
    d["mid"] = (d["HDI 3%"] + d["HDI 97%"]) / 2
    g = (d.groupby(["Covariate", "Cell Type"])
           .agg(mid=("mid", "mean"), lo=("HDI 3%", "min"), hi=("HDI 97%", "max"),
                incl=("Inclusion probability", "mean"),
                n_credible=("credible", "sum"), n_rep=("credible", "size")).reset_index())
    g["robust"] = g["n_credible"] == g["n_rep"]
    return g


def forest(tag, ref, name, h_mm, label_mm):
    g = load_level(tag, ref)
    covs = [c for c in COV if c in set(g["Covariate"])]
    cts = sorted(g["Cell Type"].unique(), reverse=True)
    y = np.arange(len(cts))
    sub = g[g["Covariate"].isin(covs)].dropna(subset=["lo", "hi"])
    lo, hi = sub["lo"].min(), sub["hi"].max()
    pad = 0.08 * (hi - lo); xlim = (lo - pad, hi + pad)

    fig, axes = fs.figure(fs.FULL, h_mm, ncols=len(covs), sharey=True, sharex=True)
    W, H = fs.FULL, h_mm
    top_mm, bot_mm = 4.5, 7.0
    fig.subplots_adjust(left=label_mm / W, right=1 - 1.5 / W, top=1 - top_mm / H,
                        bottom=bot_mm / H, wspace=0.08)
    for ax, cov in zip(axes, covs):
        d = g[g["Covariate"] == cov].set_index("Cell Type").reindex(cts)
        ax.axvline(0, color="grey", lw=.5, ls="--", zorder=1)
        for yi, ct in zip(y, cts):
            r = d.loc[ct]
            if ct == ref or pd.isna(r["mid"]):
                continue
            rob = bool(r["robust"])
            col = "firebrick" if rob else "0.60"
            ax.plot([r["lo"], r["hi"]], [yi, yi], color=col, lw=1.3 if rob else 0.6,
                    alpha=.9 if rob else .5, zorder=2)
            ax.scatter(r["mid"], yi, s=12 if rob else 5, color=col, edgecolor="k",
                       linewidth=.25, zorder=3)
            if rob:
                ax.text(r["hi"] + 0.02 * (xlim[1] - xlim[0]), yi, f"P={r['incl']:.2f}",
                        va="center", fontsize=6, color="firebrick")
        ax.set_title(COV[cov], fontsize=7, pad=2)
        ax.set_xlabel("Effect on log-concentration")
        ax.set_xlim(*xlim); ax.set_ylim(-0.6, len(cts) - 0.4)
        ax.tick_params(axis="y", length=0)
    labels = [f"{c} (reference)" if c == ref else c for c in cts]
    axes[0].set_yticks(y); axes[0].set_yticklabels(labels)
    for t, c in zip(axes[0].get_yticklabels(), cts):
        if c == ref: t.set_color("0.45"); t.set_style("italic")
    for ax in axes[1:]: ax.spines["left"].set_visible(False)
    fs.save(fig, name)
    print(f"  {tag}: reference {ref}, {int(g['n_rep'].max())} replicates")


forest("major", "Excitatory.Neurons", "SupFig2c_scCODA_forest_major", 60, 31)
forest("inh", "In3", "SupFig2d_scCODA_forest_inh", 80, 17)
