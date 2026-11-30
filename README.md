# Tri-AD: snRNA-seq of the aging APOE knock-in mouse hippocampus

Analysis code for Li et al., "Tri-AD" (Nature Communications, in revision). Single-nucleus
RNA-seq of hippocampus from humanized APOE3/3 and APOE4/4 knock-in mice, male and female, at
6, 12, and 18 months (12 conditions, 47 libraries, 555,008 nuclei x 27,153 genes).

This repository holds every script behind the current version of the manuscript: the original
processing pipeline (scripts 1 to 6), the analyses added during peer review (`revision/`), the
scripts that draw each main and Extended Data figure panel at its printed size (`figures/`), and
the script that assembles the supplementary data tables (`supplementary_tables/`).

Per-library Cell Ranger count matrices (`barcodes.tsv.gz`, `features.tsv.gz`, `matrix.mtx.gz` for
each of the 47 libraries) and the animal metadata sheet are deposited on figshare under CC BY 4.0:
https://figshare.com/s/11102c08fd54962a4347 (private reviewer link; a public DOI will replace it on
publication). Processed data can be explored and downloaded at https://ucsftriad.org.
Archived on Zenodo: concept DOI [10.5281/zenodo.22103492](https://doi.org/10.5281/zenodo.22103492)
(resolves to the latest version). Version DOIs: v1.0.0 [10.5281/zenodo.22103493](https://doi.org/10.5281/zenodo.22103493);
v1.1.0 (this release) [10.5281/zenodo.24698212](https://doi.org/10.5281/zenodo.24698212).

## Software versions

### Original pipeline (scripts 1 to 6, run January 2023)

- Cell Ranger 7.0.0 (`cellranger count`, run separately per library, `--include-introns true`)
  against a custom reference built with `cellranger mkref` from the 10x Genomics mm10 2020-A
  components (GRCm38, GENCODE vM23 / Ensembl 98) with the human APOE sequence appended as an
  additional contig (`adppg-mm10-apoe-chr-mapt-chr-2021-A`). Alignment is not repeated by these
  scripts; they start from the per-library count matrices.
- Seurat v4.0.2 (version recorded inside the deposited Seurat object), sctransform v2
  (`SCTransform(vst.flavor = "v2")`).
- The full command log recorded in the deposited object (function calls, parameters, seeds,
  timestamps) is provided in `object_provenance.txt`. Key parameters: PCA computed with the
  default `npcs = 50`; UMAP, neighbor graph, and clustering used `dims = 1:15`; Louvain
  clustering at `resolution = 0.5`, giving 36 clusters.
- CellChat (CellChatDB v2) for the cell-cell communication analysis of Fig. 6 and Extended Data
  Fig. 6 (`revision/cellchat/`).

### Revision analyses (added during peer review)

- R 4.5.2 with Seurat 5.5.0, limma 3.66.0, edgeR 4.8.2, crumblr 1.2.0, variancePartition 1.40.2,
  ComplexHeatmap 2.26.1, igraph 2.3.2. Exact versions of every R package are pinned in `renv.lock`;
  recreate the environment with `renv::restore()` (install renv first). The full `sessionInfo()`
  output is in `sessionInfo.txt`.
- MAST 1.36.0 (Bioconductor, R 4.5.3) in its own conda environment: `envs/mast-env.yml`.
- Python abundance models in two conda environments: `envs/sccoda-env.yml` (scCODA 0.1.9; also
  used for the Python figure scripts) and `envs/pymc-env.yml` (PyMC 5.26).
- Figure assembly (`figures/deck/`) needs python-pptx, pypdf, reportlab, Pillow and numpy; the font
  embedding step needs the Swift toolchain that ships with Xcode on macOS.

```bash
conda env create -f envs/sccoda-env.yml
conda env create -f envs/pymc-env.yml
conda env create -f envs/mast-env.yml
```

Note: the merged object is large. Loading it requires roughly 20 GB of RAM; on machines with
24 GB, raise the R vector memory limit at runtime with `mem.maxVSize(vsize = 60000)`.

## Data layout

All scripts are run from the repository root and expect:

```
data/processed/Emouse.rds         the annotated Seurat object (scripts 1 and 2)
data/Emouse.RData                 the same object as .RData (CellChat object construction)
data/original_DEGs/sDEG.csv       MAST DEGs (script 3 / requested_code.R); cell_type_ident.csv
data/original_pathways/           g:Profiler exports (InNeu_pathway/, Oli/, pathway_cytoscape/)
data/cellranger/                  the 47 Cell Ranger web_summary.html files
results/                          every output; created by the scripts (csv/, figures/,
                                  abundance/, pseudobulk/)
```

`results/pseudobulk/singleDEGs_nocutoff.csv` is the all-gene MAST output of script 3 (no p-value
or logFC cut-off), used by the pseudobulk comparison scripts.

## Workflow and scripts

Each script carries a header comment stating its purpose, inputs, and outputs.

### Original pipeline

| # | Script | Purpose | Inputs | Outputs |
|---|--------|---------|--------|---------|
| 1 | `01_create_obj_and_QC.R` | Read per-library counts, merge, QC-filter, SCTransform (v2), PCA, UMAP, Louvain clustering (res 0.5, 36 clusters) | 47 Cell Ranger count matrix directories (`Read10X`) | Merged, filtered, clustered Seurat object (`Emouse.rds`); QC violin plots |
| 2 | `02_cell_type_annotation.R` | Score marker modules (`AddModuleScore`) and assign per-nucleus cell type labels; flag hybrid/negative nuclei; assign cluster identities from majority label | `Emouse.rds` | Metadata columns `cell_type_gen`, `Seurat_Clusters` |
| 3 | `03_DEG_analysis.R` | APOE4/4 vs APOE3/3 differential expression per cell type, stratified by sex and age (`FindMarkers`, MAST) | Annotated object | All-gene DEG table (`DEG.list.all`) |
| 4 | `04_cell_type_abundance.R` | Per-library cell type proportions (hybrid/negative removed); three-way Type III ANOVA (genotype x sex x age) | Annotated object | Proportion tables; `2025oct_celltype_3anova_results.csv` |
| 5 | `05_cluster_sample_abundance.R` | Same design at the level of the 36 clusters | Annotated object | Proportion tables; `cluster_3anova_results.csv` |
| 6 | `06_APOE_expression_level_comparison.R` | hApoE transgene expression summaries (SCT residuals) per genotype-sex-age group; pairwise tests (Extended Data Fig. 5) | Annotated object | `APOEexpr_pairwise_pval.csv` |
| — | `requested_code.R` | Regenerate DEG tables (`DEG.csv`, `sDEG.csv`, `Inh_all_gene_SCT_DEGs.csv`), UpSet plots, and the pathway heatmaps of Fig. 4, Fig. 5 and Extended Data Fig. 4a | Annotated object; g:Profiler CSVs | DEG tables and figure panels |

Scripts 4 and 5 are the three-way ANOVA as originally submitted; in the revised manuscript they
appear only as the "ANOVA" columns of the method comparison (Extended Data Fig. 2g). The
compositional models that replace them are in `revision/`.

#### QC filters (script 1)

Nuclei were retained with more than 250 detected genes, at least 500 counts, and
log10GenesPerUMI above 0.85; genes expressed in fewer than 10 nuclei were removed. These
thresholds were verified against the QC metric minima of the deposited object (555,008 nuclei).

### Cell-cell communication (`revision/cellchat/`)

| Script | Purpose | Inputs | Outputs |
|--------|---------|--------|---------|
| `createCCObjs.R` | Build one CellChat object (CellChatDB v2, mouse) per sex x age x genotype | `data/Emouse.RData` | `CC_DBv2_<Sex>_<Age>_<Genotype>.rds` (12 objects) |
| `netDiffInteraction_generateGraphs.R`, `netDiffinteraction_adapted.R` | Differential interaction circle plots between ages within each sex x genotype (Fig. 6a) | CellChat objects | `panelA_diff_plots/` |
| `heatmap_pathways.R` | Pathway-level log2 fold-change heatmaps between ages (Fig. 6b) | CellChat objects | `panelB_heatmap_pathway_plots/` |
| `heatmap_LR.R` | GABA-A/B ligand-receptor log2 fold-change heatmap for inhibitory neurons (Extended Data Fig. 6) | CellChat objects | `panelC_heatmap_LR_plots/` |
| `cellchat_shim.R`, `cellchat_rerun_vector.R` | Re-run the three plotting scripts above unchanged with a minimal stand-in for the CellChat plotting functions, writing vector PDFs instead of PNGs (the clustered heatmap row order of the 2025 run is pinned) | CellChat objects, the scripts above | The same panels as PDF; consumed by `figures/fig6_assemble_vector.py` |

### Revision analyses (`revision/`)

Run in this order; later rows read the outputs of earlier ones.

| Script | Purpose | Inputs | Outputs / where used |
|--------|---------|--------|----------------------|
| `object_provenance.R` | Extract the command log and versions recorded in the object | `Emouse.rds` | `object_provenance.txt` |
| `export_metadata.R`, `export_umap_embeddings.R`, `export_marker_expression.R`, `export_hapoe_expression.R` | Export per-nucleus metadata, UMAP coordinates and marker / hAPOE expression so downstream steps avoid reloading the 19 GB object | `Emouse.rds` | `results/figures/{cell_metadata,umap_embeddings,marker_expression}.rds` |
| `inh_export.R` | Export per-nucleus inhibitory-neuron subtype labels from the subclustered object | `Inhib_Emouse.RData` | `inh_metadata.rds` |
| `QC_validation.Rmd` | Sample mixing (iLISI/cLISI), QC distributions, annotation marker panels | `Emouse.rds` | Extended Data Fig. 1g, h inputs |
| `resolution_sweep.R`, `stability_fig_from_labels.R` | Reclustering at resolutions 0.3 to 1.0; ARI and nestedness | `Emouse.rds` | Extended Data Fig. 1j |
| `umap_and_elbow.R` | Labeled UMAP, vascular highlight, PCA elbow | `Emouse.rds` | Extended Data Fig. 1i, k inputs |
| `qc_condition_figures.R` | Per-library QC metrics across the twelve conditions; three-way ANOVA (library = unit) | `cell_metadata.rds` | `results/csv/QC_*.csv` (Tables S12 to S14); Extended Data Fig. 1l to p |
| `cellranger_metrics_figures.R` | Per-library Cell Ranger sequencing and mapping metrics across conditions; three-way ANOVA | 47 `web_summary.html`; `QC_per_library_summary.csv` | `results/csv/cellranger_metrics_*.csv` (Tables S15 to S17); Extended Data Fig. 1q |
| `subtype_and_oligo_validation.R` | Oligodendrocyte identity, DAM/DAA/DAO disease-state scores, microglia and vascular subsets | `Emouse.rds` | `glial_state_metadata.rds`, `microglia_subcluster.rds`; Extended Data Fig. 4b to e inputs |
| `microglia_pvm_relabel.R` | Label the perivascular-macrophage subset within the myeloid compartment | `microglia_subcluster.rds` | Extended Data Fig. 1e labels |
| `final_size_heavy_exports.R` | Export the small tables needed to redraw the object-heavy panels at printed size (dot plots, sample UMAP, elbow, oligodendrocyte violins) | `Emouse.rds` | `results/figures/final_size_inputs/` |
| `abundance_build_tables.R`, `inh_build_tables.R` | Per-library count tables at the four annotation levels | `cell_metadata.rds`, `inh_metadata.rds` | `counts_*.csv`, `sample_covariates*.csv`, `percell_labels*.csv` |
| `abundance_sccoda_replicate.py` | scCODA Dirichlet-multinomial model with genotype, sex, age and two standardized library-quality covariates (median UMIs, mean percent mitochondrial); 100,000 draws / 20,000 burn-in; three independent replicate fits per level and reference | Count tables | `results/abundance/sccoda/replicates/*.csv` (Fig. 2a, c; Extended Data Fig. 2d, e, h, i; Table S9) |
| `abundance_crumblr.R` | crumblr: centered log-ratio transform with precision weights, weighted linear models (variancePartition / limma) | Count tables | `results/abundance/crumblr/*.csv` (Extended Data Fig. 2g) |
| `abundance_glm.py`, `inh_glm.py` | Beta regression with the full factorial design | Count tables | Model summaries (Extended Data Fig. 2f, g) |
| `pseudobulk_interaction_DE.R` | Pseudobulk differential expression (edgeR filterByExpr, TMM, limma-voom with quality weights): APOE4/4 vs APOE3/3 within each sex and age, plus genotype x sex and genotype x age interaction contrasts | `Emouse.rds` counts; `singleDEGs_nocutoff.csv` | `results/pseudobulk/pseudobulk_limma_{all_contrasts,summary}.csv`, `DEG_counts_MAST_vs_pseudobulk.csv` (Extended Data Fig. 3e, g, 4g; Table S4) |
| `pseudobulk_mast_concordance.R` | Gene-level concordance of MAST and pseudobulk estimates; significant interaction genes; male vs female effect sizes | Pseudobulk and MAST tables | `MAST_vs_pseudobulk_concordance.csv`, `significant_genotype_x_sex_12Mo_genes.csv`, `effectsize_male_vs_female_all_celltypes.csv` (Extended Data Fig. 3f; Tables S5, S11) |
| `logfc_sex_correlation.R` | Female vs male APOE4/4 vs APOE3/3 log2FC correlations per cell type and age, threshold-free, at the MAST and pseudobulk tiers | Pseudobulk and MAST tables | `logfc_sex_correlation.csv` (Fig. 3e; Extended Data Fig. 3h to o, 4f; Table S10) |
| `fig3d_pathway_dotplot.R` | Consolidate the 18-month g:Profiler terms into non-redundant pathway groups (overlap coefficient >= 0.5) | `data/original_pathways/pathway_cytoscape/` | `Fig3d_pathway_term_clusters.csv` (Fig. 3d; Table S2) |
| `pathway_DEG_capture_table.py` | Fraction of DEGs captured by at least one enriched term, for each pathway analysis | `sDEG.csv`; g:Profiler exports | `SuppTable_pathway_DEG_capture.csv` (Table S3) |

### Figure panels (`figures/`)

Every panel is drawn at its printed size (Nature Communications specifications: Arial, 6 pt labels,
7 pt titles, 180 mm maximum width) with vector PDF and 600 dpi PNG output. `figstyle.R` and
`figstyle.py` hold the shared theme. R scripts run with `Rscript --vanilla figures/<script>` from the
repository root; Python scripts with `conda run -n sccoda-env python figures/<script>`.

| Panel | Script | Reads |
|-------|--------|-------|
| Fig. 1a (sample collection schematic) | `fig1a_trace_hippocampus.py`, `fig1a_schematic_final.R` | Traced hippocampus outline of the submitted drawing |
| Fig. 1b (UMAP by condition) | `fig1_condition_umap_final.R` | `cell_metadata.rds`, `umap_embeddings.rds` |
| Fig. 2a, 2c (scCODA forests, hippocampal cell types and clusters) | `fig2_forests_final.py` | scCODA replicate fits |
| Fig. 3a (DEG counts) | `fig3a_DEG_counts.R` | `sDEG.csv` |
| Fig. 3b, 3c (18-month UpSet plots) | `fig3bc_upset_vector.R` | `sDEG.csv` |
| Fig. 3d, 3e (pathway dot plot; female vs male log2FC) | `fig3de_final.R` | `Fig3d_pathway_term_clusters.csv`, `logfc_sex_correlation.csv` |
| Fig. 6a, 6b (cell-cell communication) | `fig6_assemble_vector.py` | CellChat PDFs from `revision/cellchat/` |
| Extended Data Fig. 1a to c (marker, subpopulation and APOE UMAPs) | `supfig1_panels_final.R`, `supfig1c_apoe_shared_scale_final.R` | `umap_embeddings.rds`, `marker_expression.rds`, `cell_metadata.rds` |
| Extended Data Fig. 1d, g to k (marker dot plot, iLISI, UMAP by sample, clustering stability, PCA variance); 4c to e | `final_size_heavy_panels.R` | `results/figures/final_size_inputs/` |
| Extended Data Fig. 1e (myeloid subclusters) | `microglia_pvm_relabel_final.R` | `microglia_subcluster.rds` |
| Extended Data Fig. 1f (endothelial and mural markers) | `supfig1f_vascular_dotplot_vector.R` | `Emouse.rds` |
| Extended Data Fig. 1l to p (nuclei and QC metrics by condition) | `qc_condition_figures_final.R` | `cell_metadata.rds` |
| Extended Data Fig. 1q (Cell Ranger metrics) | `cellranger_metrics_figures_final.R` | `results/csv/cellranger_metrics_per_library.csv` |
| Extended Data Fig. 2d, e (scCODA forests, major and inhibitory levels) | `abundance_forest_converged_final.py` | scCODA replicate fits |
| Extended Data Fig. 2f (scCODA vs beta regression) | `abundance_concordance_final.py` | scCODA and GLM outputs |
| Extended Data Fig. 2g (method comparison) | `abundance_method_comparison_final.py` | ANOVA, scCODA, crumblr and GLM outputs |
| Extended Data Fig. 2h, i (reference sensitivity; sampling stability) | `abundance_diagnostics_figs_final.py` | scCODA replicate fits |
| Extended Data Fig. 3a to o (UpSets at 6 and 12 months; pseudobulk validation) | `supfig3_final.R` | `sDEG.csv`, `results/pseudobulk/*.csv` |
| Extended Data Fig. 4b (DAM / DAA / DAO scores) | `edfig4b_glial_state_scores_final.R` | `glial_state_metadata.rds` |
| Extended Data Fig. 4f, 4g | written by `revision/logfc_sex_correlation.R` and `revision/pseudobulk_interaction_DE.R` | |
| Extended Data Fig. 6 | `revision/cellchat/heatmap_LR.R` via `cellchat_rerun_vector.R` | |

Fig. 2b, Fig. 4, Fig. 5, Extended Data Fig. 2a to c, 4a and 5 are drawn from the outputs of the
original pipeline (`requested_code.R`, scripts 4 to 6) and laid out by hand.

`figures/deck/` assembles the figure deck and the journal PDFs from the panels: `figures_build_deck_v3.py`
places the printed-size panels, `figures_compose_pdf_v3.py` writes one vector page per figure,
`figures_build_v5_ed1c_shared_scale.py` and `figures_build_v6_vector_panels.py` apply the later panel
updates, `pdf_embed_fonts_quartz.swift` embeds fonts, and `figures_split_v6_main_vs_ed.py` splits the
deck into the main-figure and Extended Data PDFs.

### Supplementary data tables (`supplementary_tables/`)

`build_supplementary_tables.py <repo root> <out.xlsx>` collects Tables S1 to S17 (DEGs, pathway
groups and enrichment results, pseudobulk summaries, scCODA fits, QC and Cell Ranger metrics)
from the result files named in its header into one workbook with a README sheet, and writes Table S1
as CSV.

## Notes on reproducibility

- Random seeds are the Seurat defaults and are recorded, with all other parameters, in
  `object_provenance.txt`. UMAP coordinates may differ cosmetically across platforms; cluster
  memberships do not.
- scCODA's Hamiltonian Monte Carlo sampler is not seeded, so single fits at the default 8,000
  draws are not reproducible between runs (Extended Data Fig. 2i). All reported scCODA results are
  the mean over three independent 100,000-draw fits, and an effect is called credible only when it
  passes FDR < 0.05 in every fit.
- The marker module named "Endothelial" in script 2 scores Csf1r, a myeloid marker; this module
  therefore captures myeloid rather than endothelial identity. The code is deposited as run;
  see the response to reviewers for the validation analyses that address this.
- `requested_code.R` contains four corrections relative to the version used originally
  (documented in its header): the sDEG filtering step, a column name, a cell type label, and a
  heatmap NA filter. The corrected NA filter reproduces the published Supp Fig 4 term set
  exactly.

## Version history

- v1.0.0 (2026-08-25): original pipeline and first revision analyses.
- v1.1.0 (2026-11-30): all analyses and figure scripts behind manuscript v14 and figure deck v6:
  pseudobulk limma-voom replication and interaction tests, crumblr, converged scCODA replicate
  fits and diagnostics, sex log2FC correlations, CellChat scripts, printed-size figure panels,
  deck assembly and the supplementary data tables builder. Superseded single-fit scCODA scripts
  removed.

## Citation

[Full citation once available.]
