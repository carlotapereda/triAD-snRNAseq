#!/usr/bin/env python3
# Final-size (180 mm wide) versions of Fig. 2a and 2c, replacing fig2_main_forests.py output in the
# deck. Same data and encoding; changes are layout only: drawn at printed size with 6-7 pt text,
# compact rows, x-range fitted to the intervals, and the panel title dropped (the legend carries it).
# Addresses YL's review (2026-09-19): text too small, too much white space in Fig. 2a,c.
#
#   conda run -n sccoda-env python figures/fig2_forests_final.py
import glob, io, sys
import numpy as np, pandas as pd
from pathlib import Path
sys.path.insert(0, "figures")
import figstyle as fs
import matplotlib.pyplot as plt

REP = Path("results/abundance/sccoda/replicates")
COV = {"C(genotype, Treatment('E33'))[T.E44]": "APOE4/4 vs APOE3/3",
       "C(sex, Treatment('Male'))[T.Female]":  "Female vs male",
       "C(age, Treatment('06Mo'))[T.12Mo]":    "12 vs 6 months",
       "C(age, Treatment('06Mo'))[T.18Mo]":    "18 vs 6 months"}
FINE = {"Astrocytes": "Astrocytes", "CA1.Pyramids": "CA1 pyramidal", "CA3.Pyramids": "CA3 pyramidal",
        "Choroid.Plexus": "Choroid plexus", "Dentate.Gyrus": "Dentate gyrus",
        "Interneurons": "Interneurons", "Microglia": "Microglia",
        "Oligodendrocyte.Precursor": "OPC", "Oligodendrocytes": "Oligodendrocytes",
        "Subiculum": "Subiculum"}
SHORT = {"Ex.Neurons(DG)": "DG", "Ex.Neurons(CA1)": "CA1", "Ex.Neurons(CA3)": "CA3",
         "Subiculum.Neurons": "Subiculum", "In.Neurons": "Interneurons",
         "Oligodendrocytes": "Oligodendrocytes", "Oligodendrocyte.Precursors": "OPC",
         "Astrocytes": "Astrocytes", "Microglia": "Microglia", "Choroid.Plexus": "Choroid plexus",
         "Unresolved": "Unresolved",
         "Ex.Neurons(DG)-Oligodendrocytes.mixed": "DG / Oligo mixed",
         "Ex.Neurons(CA1)-Oligodendrocytes.mixed": "CA1 / Oligo mixed",
         "Astrocytes-Oligodendrocytes.mixed": "Astro / Oligo mixed"}
ORDER = ["DG", "CA1", "CA3", "Subiculum", "Interneurons", "Astrocytes", "Oligodendrocytes", "OPC",
         "Microglia", "Choroid plexus", "DG / Oligo mixed", "CA1 / Oligo mixed",
         "Astro / Oligo mixed", "Unresolved"]
FINE_ORDER = ["Dentate gyrus", "CA1 pyramidal", "CA3 pyramidal", "Subiculum", "Interneurons",
              "Astrocytes", "Oligodendrocytes", "OPC", "Microglia", "Choroid plexus"]
RED, GREY = "#b2182b", "0.55"


def cluster_identities():
    raw = open("data/original_DEGs/cell_type_ident.csv", "rb").read().decode().replace("\r", "\n")
    d = pd.read_csv(io.StringIO(raw)); d.columns = ["cluster", "ident"]
    return {f"C{int(r.cluster)}": SHORT.get(r.ident, r.ident) for r in d.itertuples()}


def load(tag, ref):
    fs_ = sorted(glob.glob(str(REP / f"{tag}_ref-{ref}_draws100000_rep*.csv")))
    d = pd.concat([pd.read_csv(f) for f in fs_]); d.columns = [c.strip() for c in d.columns]
    d["mid"] = (d["HDI 3%"] + d["HDI 97%"]) / 2
    g = (d.groupby(["Covariate", "Cell Type"])
           .agg(mid=("mid", "mean"), lo=("HDI 3%", "min"), hi=("HDI 97%", "max"),
                l2=("log2-fold change", "mean"), n_cred=("credible", "sum"),
                n_rep=("credible", "size")).reset_index())
    g["robust"] = g["n_cred"] == g["n_rep"]
    return g


def forest(tag, ref, name, labels, order, row_mm, label_mm):
    g = load(tag, ref)
    covs = [c for c in COV if c in set(g["Covariate"])]
    cts = sorted(g["Cell Type"].unique(), key=lambda c: (order.index(labels[c]) if labels[c] in order
                                                        else len(order), int(c[1:]) if tag == "cluster" else 0))
    cts = cts[::-1]
    y = np.arange(len(cts))
    sub = g[g["Covariate"].isin(covs) & (g["Cell Type"] != ref)].dropna(subset=["lo", "hi"])
    lo, hi = sub["lo"].min(), sub["hi"].max(); pad = 0.06 * (hi - lo)
    xlim = (lo - pad, hi + pad + 0.10 * (hi - lo))          # room for the effect-size label

    top_mm, bot_mm = 6.0, 8.5
    h_mm = top_mm + bot_mm + row_mm * len(cts)
    fig, axes = fs.figure(fs.FULL, h_mm, ncols=len(covs), sharey=True, sharex=True)
    # Fig. 2 has room on the page (CPS 2026-09-23): 7 pt labels throughout, the top of the 5-7 pt range
    plt.rcParams.update({"font.size": 7, "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.labelsize": 7})
    W, H = fs.FULL, h_mm
    fig.subplots_adjust(left=label_mm / W, right=1 - 1.5 / W, top=1 - top_mm / H, bottom=bot_mm / H,
                        wspace=0.08)
    for ax, cov in zip(axes, covs):
        d = g[g["Covariate"] == cov].set_index("Cell Type").reindex(cts)
        ax.axvline(0, color="0.8", lw=0.5, zorder=1)
        for yi, ct in zip(y, cts):
            r = d.loc[ct]
            if ct == ref or pd.isna(r["mid"]): continue
            rob = bool(r["robust"])
            col = RED if rob else GREY
            ax.plot([r["lo"], r["hi"]], [yi, yi], color=col, lw=1.3 if rob else 0.6,
                    alpha=1 if rob else 0.6, solid_capstyle="round", zorder=2)
            ax.scatter(r["mid"], yi, s=9 if rob else 3, color=col, lw=0, zorder=3)
            if rob:
                ax.text(r["hi"] + 0.02 * (xlim[1] - xlim[0]), yi, f"{r['l2']:+.2f}", va="center",
                        fontsize=7, color=RED, fontweight="bold")
        ax.set_title(COV[cov], fontsize=7, pad=2)
        ax.set_xlim(*xlim); ax.set_ylim(-0.7, len(cts) - 0.3)
        ax.tick_params(axis="y", length=0)
        ax.set_xlabel("Effect on log-concentration", fontsize=7)
        ax.tick_params(labelsize=7)
    ylab = []
    for c in cts:
        base = f"{c[1:]}  {labels[c]}" if tag == "cluster" else labels[c]
        ylab.append(f"{base} (reference)" if c == ref else base)
    axes[0].set_yticks(y); axes[0].set_yticklabels(ylab, fontsize=7)
    for t, c in zip(axes[0].get_yticklabels(), cts):
        if c == ref: t.set_color("0.5"); t.set_style("italic")
    for ax in axes[1:]: ax.spines["left"].set_visible(False)
    fs.save(fig, name)


fine_labels = {k: v for k, v in FINE.items()}
forest("fine", "CA1.Pyramids", "Fig2a_scCODA_forest_fine", fine_labels, FINE_ORDER,
       row_mm=4.0, label_mm=34)          # 180 x 54.5 mm
forest("cluster", "C11", "Fig2c_scCODA_forest_cluster", cluster_identities(), ORDER,
       row_mm=3.5, label_mm=33)          # 180 x 140.5 mm
