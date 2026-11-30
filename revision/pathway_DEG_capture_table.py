#!/usr/bin/env python3
# Purpose: compute, for each DEG test (cell type x sex x age x direction), the fraction of
#          significant DEGs captured by at least one significantly enriched g:Profiler term.
#          Answers reviewer question on how well the pathway analyses represent the DEG data.
#          Covers all three pathway analyses in the manuscript:
#            - Fig 5c inhibitory neuron pathway heatmap (by age and sex)
#            - Extended Data Fig 4a oligodendrocyte pathway heatmap (by age and sex)
#            - Fig 3d 18-month pathway networks (all major cell types, by sex)
# Inputs:  data/original_DEGs/sDEG.csv (significant DEGs, double-filtered p_adj<0.05 & |lfc|>=0.1)
#          data/original_pathways/InNeu_pathway/*.csv, data/original_pathways/Oli/*.csv
#          (g:Profiler exports; per-term gene memberships in the "intersections" column,
#          all terms g:SCS-adjusted p < 0.05)
#          data/original_pathways/pathway_cytoscape/{Female,Male}/*.gem.txt
#          (EnrichmentMap inputs for Fig 3d; per-term gene memberships in the "Genes" column;
#          queries verified to be the 18-month per-cell-type DEG lists: every term gene is in
#          the matching 18Mo sDEG set)
# Output:  manuscript/figures/figures_reviews/SuppTable_pathway_DEG_capture.csv
# Notes:   - Tests with no exported enrichment file (heatmaps: InNeu F12_up, M18_up; Oli F06_up,
#            F18_up; networks: e.g. OPC, female Oli up) yielded no enriched terms and are not
#            included as rows.
#          - Network gem files are the term sets displayed in Fig 3d (EnrichmentMap protocol may
#            consolidate/filter terms relative to the full g:Profiler export), so network capture
#            fractions are lower bounds relative to the full enrichment results.

import csv
import glob
import os
from collections import defaultdict

ROOT = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
OUT = os.path.join(ROOT, "manuscript", "figures", "figures_reviews",
                   "SuppTable_pathway_DEG_capture.csv")

degs = defaultdict(set)
with open(os.path.join(ROOT, "data", "original_DEGs", "sDEG.csv")) as f:
    for row in csv.DictReader(f):
        d = "up" if row["direction"] == "upregulated" else "down"
        degs[(row["celltype"], row["sex"], row["age"], d)].add(row["gene"].upper())


def make_row(analysis, ct_label, sex, age, direction, deg_set, captured, n_terms, label):
    in_terms = captured & deg_set
    assert captured == in_terms, f"{label}: term genes not all in sDEG list"
    return {
        "analysis": analysis,
        "cell_type": ct_label,
        "sex": sex,
        "age_months": int(age[:2]),
        "direction": "downregulated" if direction == "down" else "upregulated",
        "n_DEGs": len(deg_set),
        "n_enriched_terms": n_terms,
        "n_DEGs_in_any_enriched_term": len(in_terms),
        "fraction_captured": round(len(in_terms) / len(deg_set), 3),
    }


rows = []

# Heatmap analyses (Fig 5c inhibitory neurons, ED Fig 4a oligodendrocytes): full g:Profiler exports
for folder, ct_key, ct_label, analysis in [
    ("InNeu_pathway", "Inhibitory.Neurons", "Inhibitory neurons", "heatmap (Fig 5c)"),
    ("Oli", "Oligodendrocytes", "Oligodendrocytes", "heatmap (ED Fig 4a)"),
]:
    for fp in sorted(glob.glob(os.path.join(ROOT, "data", "original_pathways", folder, "*.csv"))):
        base = os.path.basename(fp).replace(".csv", "")  # e.g. F18_down
        sex = "Female" if base[0] == "F" else "Male"
        age = base[1:3] + "Mo"
        direction = base.split("_")[1]
        captured = set()
        n_terms = 0
        with open(fp) as f:
            for row in csv.DictReader(f):
                n_terms += 1
                for g in row["intersections"].split(","):
                    captured.add(g.strip().upper())
        rows.append(make_row(analysis, ct_label, sex, age, direction,
                             degs[(ct_key, sex, age, direction)], captured, n_terms, base))

# Fig 3d 18-month networks: EnrichmentMap gem inputs, queries = 18Mo per-cell-type DEG lists
GEM_NAMES = {
    "In.Neu": ("Inhibitory.Neurons", "Inhibitory neurons"),
    "Mic": ("Microglia", "Microglia"),
    "NAst": ("Astrocytes", "Astrocytes"),
    "mfAst": ("Astrocytes", "Astrocytes"),
    "Oli": ("Oligodendrocytes", "Oligodendrocytes"),
    "lOli": ("Oligodendrocytes", "Oligodendrocytes"),
    "mEx.Neu": ("Excitatory.Neurons", "Excitatory neurons"),
}
for sex in ("Female", "Male"):
    pattern = os.path.join(ROOT, "data", "original_pathways", "pathway_cytoscape", sex, "*.gem.txt")
    for fp in sorted(glob.glob(pattern)):
        base = os.path.basename(fp).replace(".gem.txt", "")  # e.g. In.Neu_down
        ct_raw, direction = base.rsplit("_", 1)
        ct_key, ct_label = GEM_NAMES[ct_raw]
        captured = set()
        n_terms = 0
        with open(fp) as f:
            for row in csv.DictReader(f, delimiter="\t"):
                n_terms += 1
                for g in row["Genes"].split(","):
                    captured.add(g.strip().upper())
        rows.append(make_row("network (Fig 3d, 18 months)", ct_label, sex, "18Mo", direction,
                             degs[(ct_key, sex, "18Mo", direction)], captured, n_terms,
                             f"{sex}/{base}"))

with open(OUT, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    w.writeheader()
    w.writerows(rows)

print(f"wrote {OUT} ({len(rows)} rows)")
for analysis in sorted({r["analysis"] for r in rows}):
    num = sum(r["n_DEGs_in_any_enriched_term"] for r in rows if r["analysis"] == analysis)
    den = sum(r["n_DEGs"] for r in rows if r["analysis"] == analysis)
    print(f"{analysis}: {num}/{den} = {100 * num / den:.0f}%")
