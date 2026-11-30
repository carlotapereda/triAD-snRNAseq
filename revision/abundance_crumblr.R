#!/usr/bin/env Rscript
# crumblr: the compositional FREQUENTIST abundance test (Reviewer 3 point 4 names it explicitly as
# the "normalize the abundance data" alternative to joint modeling).
#
# What it adds that neither existing analysis provides:
#   1. Compositional AND frequentist. scCODA is compositional but Bayesian; the beta regression is
#      frequentist but fits each cell type in isolation, which is the flaw the reviewers criticized.
#   2. No reference cell type. The CLR baseline is the geometric mean over all cell types, so every
#      cell type is testable in every fit, including the ones that are structurally untestable in the
#      scCODA fits because they were chosen as the reference (CA1.Pyramids, Excitatory.Neurons, In3,
#      C11). This is an independent check on the reference-sensitivity question.
#   3. Interactions, tested compositionally. scCODA as run is main effects only. This is the only
#      model here that can test the published OPC age x genotype claim and the Discussion's
#      genotype x sex claim inside a compositional framework.
#   4. Deterministic: identical output on every run, unlike the HMC-based fits.
#
# crumblr() applies the CLR transform and returns per-observation precision weights from a delta
# method variance, so cell types measured from few nuclei are downweighted rather than treated as
# equally precise. Those weights are passed to limma, which is why this is not simply "lm on CLR".
#
# Usage:  Rscript revision/abundance_crumblr.R
suppressPackageStartupMessages({
  library(crumblr); library(variancePartition); library(limma)
})

OUT <- "results/abundance/crumblr"; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

cov_main <- read.csv("results/abundance/sample_covariates.csv")
cov_inh  <- read.csv("results/abundance/sample_covariates_inh.csv")

LEVELS <- list(
  list(tag = "major",   counts = "counts_major.csv",   cov = cov_main),
  list(tag = "fine",    counts = "counts_fine.csv",    cov = cov_main),
  list(tag = "cluster", counts = "counts_cluster.csv", cov = cov_main),
  list(tag = "inh",     counts = "counts_inh.csv",     cov = cov_inh)
)

# main effects, matching the scCODA formula, plus the full set of two-way interactions that scCODA
# cannot test. Nuisance covariates are the same corrected pair used everywhere else.
F_MAIN <- ~ genotype + sex + age + nCount_z + mt_z
F_INT  <- ~ genotype * sex + genotype * age + sex * age + nCount_z + mt_z

run_level <- function(tag, counts_file, cov) {
  cat("\n===============", tag, "===============\n")
  cnt <- read.csv(file.path("results/abundance", counts_file), check.names = FALSE)
  rownames(cnt) <- cnt$orig.ident; cnt$orig.ident <- NULL
  cov <- cov[match(rownames(cnt), cov$orig.ident), ]
  rownames(cov) <- cov$orig.ident      # dream matches on names, not just order
  stopifnot(!any(is.na(cov$orig.ident)),
            identical(rownames(cov), rownames(cnt)))

  cov$genotype <- factor(cov$genotype, levels = c("E33", "E44"))
  cov$sex      <- factor(cov$sex,      levels = c("Male", "Female"))
  cov$age      <- factor(cov$age,      levels = c("06Mo", "12Mo", "18Mo"))
  cov$nCount_z <- as.numeric(scale(cov$med_nCount))
  cov$mt_z     <- as.numeric(scale(cov$mean_percent_mt))   # mean, not the degenerate median

  # crumblr takes counts with SAMPLES in rows and cell types in columns, and returns an EList with
  # cell types in rows and samples in columns, which is the orientation dream expects
  cobj <- crumblr(as.matrix(cnt))
  stopifnot(ncol(cobj$E) == nrow(cov))

  for (nm in c("main", "interaction")) {
    form <- if (nm == "main") F_MAIN else F_INT
    fit <- dream(cobj, form, cov, useWeights = TRUE, quiet = TRUE)
    fit <- eBayes(fit)
    coefs <- setdiff(colnames(coef(fit)), "(Intercept)")
    res <- do.call(rbind, lapply(coefs, function(cf) {
      tt <- topTable(fit, coef = cf, number = Inf, sort.by = "none")
      data.frame(level = tag, model = nm, term = cf, cell_type = rownames(tt),
                 logFC = tt$logFC, t = tt$t, p_val = tt$P.Value, row.names = NULL)
    }))
    # one FDR correction across every cell type x term in this model, matching how the beta
    # regression was corrected
    res$p_adj <- p.adjust(res$p_val, method = "BH")
    res$sig <- res$p_adj < 0.05
    write.csv(res, file.path(OUT, sprintf("crumblr_%s_%s.csv", tag, nm)), row.names = FALSE)

    hits <- res[res$sig, ]
    cat(sprintf("-- %s model: %d of %d tests significant after BH\n", nm, nrow(hits), nrow(res)))
    if (nrow(hits)) print(hits[order(hits$p_adj), c("term","cell_type","logFC","p_val","p_adj")],
                          row.names = FALSE)
    nom <- res[res$p_val < 0.05, ]
    if (nrow(nom)) {
      cat(sprintf("   nominal p < 0.05 (%d):\n", nrow(nom)))
      print(head(nom[order(nom$p_val), c("term","cell_type","logFC","p_val","p_adj")], 10),
            row.names = FALSE)
    }
  }
}

for (L in LEVELS) run_level(L$tag, L$counts, L$cov)
cat("\nDONE\n")
