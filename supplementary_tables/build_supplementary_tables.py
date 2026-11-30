#!/usr/bin/env python3
"""Build the supplementary data tables workbook (TriAD_Supplementary_Tables_DE_lists.xlsx).

Purpose: collect the result tables cited in the manuscript into one workbook with a README sheet
         (Tables S1 to S17), plus Table S1 as a plain CSV.
Inputs (relative to the repository root, all written by the scripts named in README.md):
  data/original_DEGs/sDEG.csv                              MAST DEGs (script 3)               -> S1
  results/csv/Fig3d_pathway_term_clusters.csv              revision/fig3d_pathway_dotplot.R   -> S2
  results/csv/SuppTable_pathway_DEG_capture.csv            revision/pathway_DEG_capture_table.py -> S3
  results/pseudobulk/pseudobulk_limma_summary.csv          revision/pseudobulk_interaction_DE.R -> S4
  results/pseudobulk/significant_genotype_x_sex_12Mo_genes.csv  revision/pseudobulk_mast_concordance.R -> S5
  data/original_pathways/{InNeu_pathway,Oli}/*.csv         g:Profiler exports                 -> S6, S7
  data/original_pathways/pathway_cytoscape/*/*.gem.txt     g:Profiler / EnrichmentMap exports -> S8
  results/abundance/sccoda/replicates/*_draws100000_rep*.csv  revision/abundance_sccoda_replicate.py -> S9
  results/pseudobulk/logfc_sex_correlation.csv             revision/logfc_sex_correlation.R   -> S10
  results/pseudobulk/effectsize_male_vs_female_all_celltypes.csv  revision/pseudobulk_mast_concordance.R -> S11
  results/csv/QC_{per_library_summary,condition_summary,condition_anova}.csv  revision/qc_condition_figures.R -> S12-S14
  results/csv/cellranger_metrics_{per_library,condition_summary,anova}.csv   revision/cellranger_metrics_figures.R -> S15-S17
Output:  <out>.xlsx and <out>_TableS1_DEGs.csv
Usage:   python supplementary_tables/build_supplementary_tables.py <repo root> <out.xlsx> [--pathways DIR]
         DIR holds the g:Profiler exports (default data/original_pathways).
"""
import csv, glob, os, re, sys
from collections import defaultdict
from openpyxl import Workbook
from openpyxl.styles import Font
from openpyxl.utils import get_column_letter

root, out = sys.argv[1], sys.argv[2]
pathdir = sys.argv[sys.argv.index("--pathways") + 1] if "--pathways" in sys.argv else f"{root}/data/original_pathways"

def num(x):
    try:
        return float(x)
    except Exception:
        return x

def read_csv_rows(path, delimiter=","):
    with open(path, newline="") as f:
        return list(csv.reader(f, delimiter=delimiter))

wb = Workbook(); ws = wb.active; ws.title = "README"

def add_sheet(title, header, rows):
    s = wb.create_sheet(title); s.append(header)
    for c in s[1]:
        c.font = Font(bold=True)
    for r in rows:
        s.append(r)
    s.freeze_panes = "A2"
    for i, h in enumerate(header, 1):
        s.column_dimensions[get_column_letter(i)].width = max(12, min(60, len(str(h)) + 4))
    print(f"{title}: {len(rows)} rows")

# ---- S1: MAST DEGs -------------------------------------------------------------------------
with open(f"{root}/data/original_DEGs/sDEG.csv", newline="") as f:
    rows = list(csv.DictReader(f))
fix = {"downregualted": "downregulated"}
age = {"06Mo": 6, "12Mo": 12, "18Mo": 18}
ct = {"Oligodendrocyte.Precursor": "OPC", "Excitatory.Neurons": "Excitatory neurons", "Inhibitory.Neurons": "Inhibitory neurons"}
s1 = [[r["gene"], ct.get(r["celltype"], r["celltype"]), r["sex"], age[r["age"]], fix.get(r["direction"], r["direction"]),
       num(r["avg_log2FC"]), num(r["p_val"]), num(r["p_val_adj"]), num(r["pct.1"]), num(r["pct.2"])] for r in rows]
s1.sort(key=lambda x: (x[1], x[3], x[2], x[4], -abs(x[5])))
S1_HDR = ["gene", "cell_type", "sex", "age_months", "direction_in_APOE4", "avg_log2FC", "p_val", "p_val_adj", "pct_APOE4", "pct_APOE3"]
add_sheet("Table S1 DEGs", S1_HDR, s1)

# ---- S2-S5: straight copies ------------------------------------------------------------------
for title, path in [("Table S2 Fig3d pathway groups", "results/csv/Fig3d_pathway_term_clusters.csv"),
                    ("Table S3 pathway DEG capture", "results/csv/SuppTable_pathway_DEG_capture.csv"),
                    ("Table S4 pseudobulk summary", "results/pseudobulk/pseudobulk_limma_summary.csv"),
                    ("Table S5 GxS 12Mo genes", "results/pseudobulk/significant_genotype_x_sex_12Mo_genes.csv")]:
    rd = read_csv_rows(f"{root}/{path}")
    add_sheet(title, [h if h else "row" for h in rd[0]], [[num(x) for x in r] for r in rd[1:]])

# ---- S6-S8: g:Profiler exports ---------------------------------------------------------------
gp_hdr = ["cell_type", "sex", "age_months", "DEG_direction", "source", "term_name", "term_id", "adjusted_p_value",
          "term_size", "query_size", "intersection_size", "effective_domain_size", "intersecting_genes"]

def gprof(dirname, ctname):
    rows = []
    for f in sorted(glob.glob(f"{pathdir}/{dirname}/*.csv")):
        m = re.match(r"([FM])(\d\d)_(up|down)\.csv", os.path.basename(f))
        sex = "Female" if m[1] == "F" else "Male"; a = int(m[2]); d = m[3] + "regulated"
        with open(f, newline="") as fh:
            for r in csv.DictReader(fh):
                rows.append([ctname, sex, a, d, r["source"], r["term_name"], r["term_id"], num(r["adjusted_p_value"]),
                             num(r["term_size"]), num(r["query_size"]), num(r["intersection_size"]),
                             num(r["effective_domain_size"]), r["intersections"]])
    rows.sort(key=lambda x: (x[1], x[2], x[3], x[7]))
    return rows

add_sheet("Table S6 Fig5c InNeu gProfiler", gp_hdr, gprof("InNeu_pathway", "Inhibitory neurons"))
add_sheet("Table S7 EDFig4a Oli gProfiler", gp_hdr, gprof("Oli", "Oligodendrocytes"))

ctmap = {"lOli": "Oligodendrocytes", "Oli": "Oligodendrocytes", "mfAst": "Astrocytes", "NAst": "Astrocytes",
         "mEx.Neu": "Excitatory neurons", "Mic": "Microglia", "In.Neu": "Inhibitory neurons"}
rows = []
for f in sorted(glob.glob(f"{pathdir}/pathway_cytoscape/*/*.gem.txt")):
    sex = os.path.basename(os.path.dirname(f)); m = re.match(r"(.+)_(up|down)\.gem\.txt", os.path.basename(f))
    with open(f, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            rows.append([ctmap[m[1]], sex, 18, m[2] + "regulated", r["GO.ID"], r["Description"], num(r["FDR"]), r["Genes"]])
rows.sort(key=lambda x: (x[1], x[0], x[3], x[6]))
add_sheet("Table S8 Fig3d 18Mo gProfiler",
          ["cell_type", "sex", "age_months", "DEG_direction", "term_id", "term_name", "adjusted_p_value", "intersecting_genes"], rows)

# ---- S9: scCODA converged replicate fits -----------------------------------------------------
COV = {"C(genotype, Treatment('E33'))[T.E44]": "APOE4/4 vs APOE3/3", "C(sex, Treatment('Male'))[T.Female]": "Female vs Male",
       "C(age, Treatment('06Mo'))[T.12Mo]": "12 vs 6 months", "C(age, Treatment('06Mo'))[T.18Mo]": "18 vs 6 months"}
levels = [("fine", "CA1.Pyramids", "Fig. 2a"), ("cluster", "C11", "Fig. 2c"),
          ("major", "Excitatory.Neurons", "ED Fig. 2d"), ("inh", "In3", "ED Fig. 2e")]
rows = []
for tag, ref, fig in levels:
    agg = defaultdict(list)
    for f in sorted(glob.glob(f"{root}/results/abundance/sccoda/replicates/{tag}_ref-{ref}_draws100000_rep*.csv")):
        with open(f, newline="") as fh:
            for r in csv.DictReader(fh):
                r = {k.strip(): v for k, v in r.items()}
                agg[(r["Covariate"], r["Cell Type"])].append(r)
    for (cov, c), rs in agg.items():
        if cov not in COV:
            continue
        n = len(rs)
        incl = sum(float(r["Inclusion probability"]) for r in rs) / n
        l2 = sum(float(r["log2-fold change"]) for r in rs) / n
        lo = min(float(r["HDI 3%"]) for r in rs); hi = max(float(r["HDI 97%"]) for r in rs)
        ncred = sum(r["credible"] == "True" for r in rs)
        rows.append([tag, fig, ref, COV[cov], c, n, round(incl, 4), round(l2, 4), lo, hi, ncred, ncred == n and c != ref])
rows.sort(key=lambda x: ([l[0] for l in levels].index(x[0]), x[3], x[4]))
add_sheet("Table S9 scCODA Fig2", ["level", "figure_panel", "reference_cell_type", "covariate", "cell_type", "n_replicate_fits",
                                   "mean_inclusion_probability", "mean_log2FC", "HDI3pct_min", "HDI97pct_max",
                                   "n_fits_credible_FDR05", "credible_in_all_fits"], rows)

# ---- S10-S17: straight copies ----------------------------------------------------------------
for title, path in [("Table S10 Fig3e sex logFC corr", "results/pseudobulk/logfc_sex_correlation.csv"),
                    ("Table S11 EDFig4g effect size", "results/pseudobulk/effectsize_male_vs_female_all_celltypes.csv"),
                    ("Table S12 QC per library", "results/csv/QC_per_library_summary.csv"),
                    ("Table S13 QC per condition", "results/csv/QC_condition_summary.csv"),
                    ("Table S14 QC ANOVA", "results/csv/QC_condition_anova.csv"),
                    ("Table S15 CellRanger library", "results/csv/cellranger_metrics_per_library.csv"),
                    ("Table S16 CellRanger per cond", "results/csv/cellranger_metrics_condition_summary.csv"),
                    ("Table S17 CellRanger ANOVA", "results/csv/cellranger_metrics_anova.csv")]:
    rd = read_csv_rows(f"{root}/{path}")
    add_sheet(title, [h if h else "row" for h in rd[0]], [[num(x) for x in r] for r in rd[1:]])

# ---- README sheet ----------------------------------------------------------------------------
readme = [
 ["Tri-AD snRNA-seq: supplementary data tables (prepared 2026-11-30)"],
 [],
 ["Sheet", "Contents", "Source file in analysis repository"],
 ["Table S1 DEGs", "All APOE4/4 vs APOE3/3 differentially expressed genes per cell type, sex and age (MAST, adjusted p < 0.05, |log2FC| > 0.1). These are the DEGs counted in Fig. 3a and used for Figs. 3b-d, 4, 5 and Extended Data Fig. 3-4.", "data/original_DEGs/sDEG.csv"],
 ["Table S2 Fig3d pathway groups", "Full term-to-group assignment behind the Fig. 3d pathway dot plot (g:Profiler terms at 18 months consolidated by overlap coefficient >= 0.5).", "results/csv/Fig3d_pathway_term_clusters.csv"],
 ["Table S3 pathway DEG capture", "Fraction of DEGs that fall in at least one enriched pathway term, for each pathway analysis in the paper.", "results/csv/SuppTable_pathway_DEG_capture.csv"],
 ["Table S4 pseudobulk summary", "Per-library pseudobulk (limma-voom) DE summary for every stratified APOE4 contrast and the genotype x sex interaction contrasts.", "results/pseudobulk/pseudobulk_limma_summary.csv"],
 ["Table S5 GxS 12Mo genes", "Genes with a significant genotype x sex interaction at 12 months (pseudobulk limma-voom, FDR < 0.05).", "results/pseudobulk/significant_genotype_x_sex_12Mo_genes.csv"],
 ["Table S6 Fig5c InNeu gProfiler", "Full g:Profiler enrichment results for inhibitory-neuron DEGs by sex, age and direction (basis of the Fig. 5c heatmap).", "data/original_pathways/InNeu_pathway/*.csv"],
 ["Table S7 EDFig4a Oli gProfiler", "Full g:Profiler enrichment results for oligodendrocyte DEGs by sex, age and direction (basis of Extended Data Fig. 4a).", "data/original_pathways/Oli/*.csv"],
 ["Table S8 Fig3d 18Mo gProfiler", "g:Profiler enrichment results at 18 months per cell type, sex and direction (the term sets consolidated into the Fig. 3d dot plot and Table S2).", "data/original_pathways/pathway_cytoscape/*/*.gem.txt"],
 ["Table S9 scCODA Fig2", "scCODA compositional results behind Fig. 2a, 2c and Extended Data Fig. 2d-e: mean inclusion probability and log2FC over the converged 100,000-draw replicate fits, union of 94% HDIs, and whether the effect is credible (FDR < 0.05) in every fit. log2FC is relative to the stated reference cell type and is not comparable across levels.", "results/abundance/sccoda/replicates/*_draws100000_rep*.csv"],
 ["Table S10 Fig3e sex logFC corr", "Female-vs-male APOE4 logFC correlations per cell type, age, tier (MAST, DESeq2 pseudobulk, limma pseudobulk) and gene set (Fig. 3e, Extended Data Fig. 3).", "results/pseudobulk/logfc_sex_correlation.csv"],
 ["Table S11 EDFig4g effect size", "Male vs female APOE4 effect-size comparison (median |logFC|, ratio, Wilcoxon p) per cell type and age (Extended Data Fig. 4g).", "results/pseudobulk/effectsize_male_vs_female_all_celltypes.csv"],
 ["Table S12 QC per library", "Per-library nucleus QC after filtering: nuclei, median UMIs, median genes, mean percent mitochondrial, median complexity, percent flagged low quality (47 libraries; Extended Data Fig. 1l-p).", "results/csv/QC_per_library_summary.csv"],
 ["Table S13 QC per condition", "The same QC metrics averaged per genotype x sex x age condition (12 conditions).", "results/csv/QC_condition_summary.csv"],
 ["Table S14 QC ANOVA", "Three-way ANOVA (genotype, sex, age and interactions) on the per-library QC metrics; no term is significant.", "results/csv/QC_condition_anova.csv"],
 ["Table S15 CellRanger library", "Cell Ranger 7.0.0 web-summary metrics for all 47 libraries (reads, mapping rates, intronic fraction, saturation, cells called; reference adppg-mm10-apoe-chr-mapt-chr-2021-A, introns included).", "results/csv/cellranger_metrics_per_library.csv"],
 ["Table S16 CellRanger per cond", "Cell Ranger metrics averaged per condition (Extended Data Fig. 1q).", "results/csv/cellranger_metrics_condition_summary.csv"],
 ["Table S17 CellRanger ANOVA", "Three-way ANOVA on the per-library Cell Ranger metrics.", "results/csv/cellranger_metrics_anova.csv"],
 [],
 ["Column notes for Table S1: avg_log2FC is APOE4/4 relative to APOE3/3 within the given sex, age and cell type; pct.1 / pct.2 are the fraction of APOE4/4 / APOE3/3 nuclei expressing the gene; p_val_adj is Bonferroni-adjusted."],
]
for r in readme:
    ws.append(r)
ws["A1"].font = Font(bold=True, size=13)
for c in ws[3]:
    c.font = Font(bold=True)
ws.column_dimensions["A"].width = 30; ws.column_dimensions["B"].width = 100; ws.column_dimensions["C"].width = 55

wb.save(out)
with open(out.replace(".xlsx", "_TableS1_DEGs.csv"), "w", newline="") as f:
    w = csv.writer(f); w.writerow(S1_HDR); w.writerows(s1)
print("wrote", out)
