# S05b -- Leave-one-donor-out stability of the differential expression (Fig. 2A)
# Supplementary Methods S5 (Fig. 2A).
# In : output/S05a/<key>_de.csv.gz (S05a), data/pseudobulk/ (R/S05_pseudobulk.R)
# Out: output/S05b/<key>/drop_<donor>.csv.gz, output/S05b/loo_summary.csv
# Run: Rscript --vanilla R/S05b_de_leave_one_donor_out.R        (~25 min; resumes if interrupted)
# Packages: edgeR, data.table

source("R/00_setup.R")
suppressPackageStartupMessages({ library(edgeR); library(data.table) })
set.seed(SEED)

samples <- pseudobulk_sample_table()
pb <- read_csv(path("pseudobulk", "pseudobulk_subclass.csv.gz"))
genes <- pb[[1L]]; pb[[1L]] <- NULL
counts_all <- as.matrix(pb); rownames(counts_all) <- genes
counts_all <- counts_all[!grepl("^MT-", rownames(counts_all)), ]

## quasi-likelihood fit of one donor subset; returns the log2 fold changes of the fixed gene set
fit_logfc <- function(cnt, s) {
  s$group <- factor(s$group, levels = c("NPH", "PD"))
  design <- model.matrix(~ group, s)
  y <- calcNormFactors(DGEList(counts = cnt), method = "TMM")
  y <- estimateDisp(y, design, robust = TRUE)
  topTags(glmQLFTest(glmQLFit(y, design, robust = TRUE), coef = "groupPD"), n = Inf, sort.by = "none")$table$logFC
}

loo_one <- function(tier) {
  full <- read_csv(file.path(OUT, "S05a", paste0(tier, "_de.csv.gz")))
  s <- samples[samples$key == tier & samples$included, ]
  cnt <- counts_all[full$gene, s$col]
  deg <- which(full$significant)

  if (length(deg) == 0L)                                   # no differentially expressed genes: no correlation is defined
    return(data.table(tier_key = tier, n_rounds = nrow(s), rho_min = NA_real_, rho_median = NA_real_, rho_max = NA_real_))
  lfc <- vapply(seq_len(nrow(s)), function(j) {
    f <- out_path("S05b", tier, paste0("drop_", s$donor_label[j], ".csv.gz"))
    if (file.exists(f)) return(read_csv(f)$logFC)              # resume after an interruption
    log_step("LOO ", tier, ": leave out ", s$donor_label[j], " (", j, "/", nrow(s), ")")
    v <- fit_logfc(cnt[, -j, drop = FALSE], s[-j, , drop = FALSE])
    fwrite(data.table(gene = full$gene, logFC = v), f)
    v
  }, numeric(nrow(full)))
  rho <- apply(lfc, 2, function(v) cor(full$logFC[deg], v[deg], method = "spearman"))

  data.table(tier_key = tier, n_rounds = nrow(s), rho_min = min(rho), rho_median = median(rho), rho_max = max(rho))
}

loo <- rbindlist(lapply(TIERS$key, loo_one))
loo <- merge(TIERS[, c("tier_order", "subclass", "key")], loo, by.x = "key", by.y = "tier_key")
setorder(loo, tier_order)
fwrite(loo, out_path("S05b", "loo_summary.csv"))
print(loo)
stopifnot(sum(loo$n_rounds) == 160L)
