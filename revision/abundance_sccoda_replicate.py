#!/usr/bin/env python3
# Run-to-run stability check for scCODA at the major level.
#
# Why: refitting the July model with the SAME reference (Oligodendrocyte.Precursor), the same data
# and the same settings did not reproduce the July inclusion probabilities. Two credibility calls
# flipped and one inclusion probability moved by 0.58. Either the HMC chain is not actually seeded
# (scCODA's sample_hmc takes no seed argument, so tf.random.set_seed may not control the TFP sampler)
# or the results are genuinely unstable at n = 47.
#
# This script refits the identical model in independent processes so the spread across replicates
# measures pure sampler noise, with the reference, data and settings all held fixed. If the spread is
# large, then binary "credible / not credible" calls near the threshold are not trustworthy and the
# response letter must lean on effect sizes and intervals instead.
#
# Usage (one process per replicate, so each gets a fresh RNG state):
#   for i in 1 2 3; do
#     conda run -n sccoda-env python \
#        revision/abundance_sccoda_replicate.py Excitatory.Neurons $i
#   done
import sys, os
import numpy as np, pandas as pd, anndata as ad
from pathlib import Path
from sccoda.util import cell_composition_data as coda_data
from sccoda.util import comp_ana

REF = sys.argv[1] if len(sys.argv) > 1 else "Excitatory.Neurons"
REP = sys.argv[2] if len(sys.argv) > 2 else "1"
# draws/burn-in are tunable because the default 8000/2000 does not converge: across three identical
# fits the median inclusion probability moved by 0.30 and the maximum by 0.89
DRAWS = int(sys.argv[3]) if len(sys.argv) > 3 else 8000
BURN = int(sys.argv[4]) if len(sys.argv) > 4 else 2000
LEVEL = sys.argv[5] if len(sys.argv) > 5 else "major"
LEVELS = {"major": "cell_type_identity", "fine": "hippocampus_cell_type", "cluster": "cluster_id",
          "inh": "subtype"}
# the inhibitory subtypes live in their own tables (built by inh_build_tables.R), with covariates
# computed within the inhibitory compartment rather than over all nuclei
INPUTS = {"inh": ("percell_labels_inh.csv", "sample_covariates_inh.csv")}

BASE = Path("results/abundance")
OUT = BASE / "sccoda" / "replicates"; OUT.mkdir(parents=True, exist_ok=True)
SAMPLE_KEY = "orig.ident"
CELLTYPE_COL = LEVELS[LEVEL]
PC_FILE, COV_FILE = INPUTS.get(LEVEL, ("percell_labels.csv", "sample_covariates.csv"))

pc = pd.read_csv(BASE / PC_FILE)
cov = pd.read_csv(BASE / COV_FILE).set_index(SAMPLE_KEY)
for c in ["age", "sex", "genotype"]:
    cov[c] = cov[c].astype(str)
for c in ["med_nCount", "mean_percent_mt"]:
    cov[c + "_z"] = (cov[c] - cov[c].mean()) / cov[c].std(ddof=0)

FORMULA = ("C(genotype, Treatment('E33')) + C(sex, Treatment('Male')) + "
           "C(age, Treatment('06Mo')) + med_nCount_z + mean_percent_mt_z")

obs = pc[[SAMPLE_KEY, CELLTYPE_COL]].dropna()
obs = obs[~obs[CELLTYPE_COL].isin(["remove", "negative", "hybrid"])].reset_index(drop=True)
adata = ad.AnnData(X=np.zeros((obs.shape[0], 1), dtype="float32"), obs=obs)
data = coda_data.from_scanpy(adata, cell_type_identifier=CELLTYPE_COL,
                             sample_identifier=SAMPLE_KEY, covariate_df=cov)

model = comp_ana.CompositionalAnalysis(data, formula=FORMULA, reference_cell_type=REF)
res = model.sample_hmc(num_results=DRAWS, num_burnin=BURN,
                       num_leapfrog_steps=30, step_size=0.01, verbose=False)
e = res.effect_df.reset_index()
e.columns = [c.strip() for c in e.columns]
e["reference"], e["replicate"], e["draws"], e["level"] = REF, REP, DRAWS, LEVEL
e["credible"] = e["Final Parameter"] != 0
e.to_csv(OUT / f"{LEVEL}_ref-{REF}_draws{DRAWS}_rep{REP}.csv", index=False)
n = e[e["credible"] & (e["Cell Type"] != REF)].shape[0]
print(f"[rep {REP}] level={LEVEL} reference={REF}  credible(non-reference)={n}")
