# S05a -- Donor-level differential expression, PD vs NPH, per qualifying subclass
# Supplementary Methods S5 (Fig. 2A, 3D-E; Supplementary Table 3; Supplementary Figs 5-7).
# In : data/pseudobulk/ (R/S05_pseudobulk.R): pseudobulk_subclass.csv.gz (first column gene, then one
#       column per donor-subclass unit named <subclass>|<donor>) and pseudobulk_sample_table.csv
# Out: output/S05a/<subclass>_de.csv.gz, output/S05a/de_summary.csv
# Run: Rscript --vanilla R/S05a_de_edger_ashr.R
# Packages: edgeR, ashr, data.table

source("R/00_setup.R")
suppressPackageStartupMessages({ library(edgeR); library(ashr); library(data.table) })
set.seed(SEED)

samples <- pseudobulk_sample_table()
pb <- read_csv(path("pseudobulk", "pseudobulk_subclass.csv.gz"))
genes <- pb[[1L]]
pb[[1L]] <- NULL
counts <- as.matrix(pb); rownames(counts) <- genes
counts <- counts[!grepl("^MT-", rownames(counts)), ]        # 13 mitochondrial genes removed before normalisation

fit_one <- function(tier) {
  s <- samples[samples$key == tier & samples$included, ]
  y <- calcNormFactors(DGEList(counts = counts[, s$col], group = s$group), method = "TMM")
  keep <- filterByExpr(y, group = s$group, min.count = 5, min.prop = 0.4, min.total.count = 15)
  design <- model.matrix(~ group, data = s)                 # NPH is the reference level
  y <- estimateDisp(y[keep, ], design, robust = TRUE)
  fit <- glmQLFit(y, design, robust = TRUE)
  tt <- topTags(glmQLFTest(fit, coef = "groupPD"), n = Inf)$table

  de <- data.table(gene = rownames(tt), logFC = tt$logFC, logCPM = tt$logCPM, F = tt$F,
                   PValue = tt$PValue, FDR = tt$FDR)
  de[, significant := FDR < FDR_CUTOFF]
  de[, direction := fifelse(!significant, "", fifelse(logFC > 0, "up_PD", "down_PD"))]

  ## ashr shrinkage of the log2 fold changes (posterior mean); P values and FDR stay unshrunk
  se <- ifelse(is.finite(de$F) & de$F > 0, abs(de$logFC) / sqrt(de$F), NA_real_)   # QL standard error
  ok <- is.finite(se) & se > 0
  de[, logFC_shrunk := NA_real_]
  de[ok, logFC_shrunk := ashr::ash(betahat = logFC, sebetahat = se[ok], method = "shrink")$result$PosteriorMean]

  fwrite(de, file = out_path("S05a", paste0(tier, "_de.csv.gz")))
  data.table(tier_key = tier, subclass = s$subclass[[1]],
             n_pd = sum(s$group == "PD"), n_nph = sum(s$group == "NPH"),
             nuclei = sum(s$n_nuclei), median_nuclei_per_donor = median(s$n_nuclei),
             n_tested = nrow(de), n_up = sum(de$direction == "up_PD"), n_down = sum(de$direction == "down_PD"),
             median_logFC_shrunk = median(de[significant == TRUE]$logFC_shrunk))
}

summary <- rbindlist(lapply(TIERS$key, function(k) { log_step("edgeR + ashr: ", k); fit_one(k) }))
summary <- merge(as.data.table(TIERS[, c("tier_order", "subclass")]), summary, by = "subclass")
setorder(summary, tier_order)
fwrite(summary, out_path("S05a", "de_summary.csv"))
print(summary[, .(subclass, n_pd, n_nph, nuclei, n_tested, n_down, n_up)])
stopifnot(sum(summary$n_tested) == 164061L, sum(summary$n_up + summary$n_down) == 2561L)   # Supplementary Table 3
