# S08b -- Programme usage of the SST nuclei per donor: PD vs NPH tests on donor means and on their centred log-ratio transform
# Supplementary Methods S8 (Supplementary Fig. 11B).
# In : <program_usages_k3.csv.gz>, <cells_meta_sst.csv.gz> (python/S08a_cnmf.py, steps prep and k3),
#       data/pseudobulk/pseudobulk_sample_table.csv (R/S05_pseudobulk.R)
# Out: <out dir>/program_usage_donor_means.csv, program_usage_donor_test.csv, program_usage_donor_clr.csv, program_usage_clr_test.csv,
#       program_usage_clr_pseudocount_test.csv, program_usage_clr_vs_raw_comparison.csv
# Run: Rscript --vanilla R/S08b_usage_tests.R output/S08a/data/program_usages_k3.csv.gz output/S08a/data/cells_meta_sst.csv.gz output/S08b
# Packages: data.table

suppressPackageStartupMessages(library(data.table))

## ---- arguments and constants ----
.args <- commandArgs(trailingOnly = TRUE)
if (length(.args) != 3L)
  stop("Usage: Rscript --vanilla R/S08b_usage_tests.R <program_usages_k3.csv.gz> <cells_meta_sst.csv.gz> <output_dir>",
       call. = FALSE)
USAGES_K3  <- .args[1L]     # usage of the programmes in every SST nucleus
CELLS_META <- .args[2L]     # donor and group of the SST nuclei
OUTPUT_DIR <- .args[3L]
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

SEED        <- 20261206L
SAMPLES_CSV <- "data/pseudobulk/pseudobulk_sample_table.csv"   # nuclei per donor and subclass
PSEUDO      <- 1e-4     # pseudocount of the alternative centred log-ratio transform

set.seed(SEED)
setDTthreads(2)

## ---- per-nucleus usage of the K programmes ----
usage_dt <- data.table::fread(USAGES_K3)
prog <- setdiff(names(usage_dt), "cell_id")

cells <- data.table::fread(CELLS_META, colClasses = "character")
setorder(cells, cell_id)
stopifnot(setequal(cells$cell_id, usage_dt$cell_id))
usage_dt <- usage_dt[cells[, .(cell_id, donor_label, group)], on = "cell_id"]

u_mat <- as.matrix(usage_dt[, ..prog]); storage.mode(u_mat) <- "double"
u_frac <- u_mat / rowSums(u_mat)

## ---- donors with at least 20 SST nuclei ----
nuc_dt <- usage_dt[, .(n_nuclei = .N), by = .(donor_label, group)]
samples <- data.table::fread(SAMPLES_CSV, colClasses = list(character = c("subclass", "included")))
samples <- samples[subclass == "SST"]
stopifnot(setequal(nuc_dt$donor_label, samples$donor_label))
inc <- samples[, .(donor_label, included = tolower(trimws(included)) == "true")]
nuc_dt <- merge(nuc_dt, inc, by = "donor_label", sort = FALSE)

## ---- mean usage fraction per donor (arithmetic mean over the donor's nuclei) ----
mean_dt <- nuc_dt[, .(donor_label, group, n_nuclei, included)]
for (p in prog) {
  agg <- aggregate(u_frac[, p], by = list(donor_label = usage_dt$donor_label), FUN = mean)
  names(agg) <- c("donor_label", p)
  mean_dt <- merge(mean_dt, agg, by = "donor_label", sort = FALSE)
}
setorder(mean_dt, donor_label)
data.table::fwrite(mean_dt, file.path(OUTPUT_DIR, "program_usage_donor_means.csv"))

## ---- PD vs NPH per programme: two-sided Mann-Whitney U test, BH within the K programmes ----
run_mwu_bh <- function(d, val_cols, med_pref, method_string) {
  rows <- list()
  n_pd <- sum(d$group == "PD"); n_ct <- sum(d$group == "NPH")
  for (p in val_cols) {
    vpd <- d[[p]][d$group == "PD"]
    vct <- d[[p]][d$group == "NPH"]
    pval <- if (n_pd >= 2 && n_ct >= 2) {
      suppressWarnings(stats::wilcox.test(vpd, vct, alternative = "two.sided")$p.value)
    } else NA_real_
    rows[[length(rows) + 1L]] <- data.table(
      program = p,
      n_PD_donors = as.integer(n_pd), n_NPH_donors = as.integer(n_ct),
      median_PD  = if (n_pd > 0) stats::median(vpd) else NA_real_,
      median_NPH = if (n_ct > 0) stats::median(vct) else NA_real_,
      p_value = pval)
  }
  mw <- data.table::rbindlist(rows)
  setnames(mw, c("median_PD", "median_NPH"), paste0(med_pref, c("_PD", "_NPH")))
  mw[, family := paste0("SST programmes, K = ", length(val_cols))]
  mw[, padj := stats::p.adjust(p_value, method = "BH")]
  mw[, significant := !is.na(padj) & padj < 0.05]
  mw[, method := method_string]
  setcolorder(mw, c("program", "n_PD_donors", "n_NPH_donors",
                    paste0(med_pref, c("_PD", "_NPH")),
                    "p_value", "family", "method", "padj", "significant"))
  setorder(mw, program)
  mw
}

mean_inc <- mean_dt[included == TRUE]
raw_test <- run_mwu_bh(mean_inc, prog, "median_usage",
                       "two-sided Mann-Whitney U test on donor-mean usage (donors with at least 20 SST nuclei)")
data.table::fwrite(raw_test, file.path(OUTPUT_DIR, "program_usage_donor_test.csv"))

## ---- donor-mean CLR: log(M) - rowMeans(log(M)), and with a pseudocount ----
M <- as.matrix(mean_inc[, ..prog]); storage.mode(M) <- "double"
L0 <- log(M);  clr_main   <- L0 - rowMeans(L0)
Lp <- log(M + PSEUDO); clr_pseudo <- Lp - rowMeans(Lp)

clr_dt <- mean_inc[, .(donor_label, group, n_nuclei)]
cm <- as.data.table(clr_main);   setnames(cm, prog, paste0("clr_", prog))
cp <- as.data.table(clr_pseudo); setnames(cp, prog, paste0("clr1e4_", prog))
clr_dt <- cbind(clr_dt, cm, cp)
setorder(clr_dt, donor_label)
data.table::fwrite(clr_dt, file.path(OUTPUT_DIR, "program_usage_donor_clr.csv"))

clr_test <- run_mwu_bh(clr_dt, paste0("clr_", prog), "median_clr",
                       "two-sided Mann-Whitney U test on donor-mean CLR (donors with at least 20 SST nuclei)")
clr_test[, program := sub("^clr_", "", program)]
data.table::fwrite(clr_test, file.path(OUTPUT_DIR, "program_usage_clr_test.csv"))

clr_pseudo_test <- run_mwu_bh(clr_dt, paste0("clr1e4_", prog), "median_clr1e4",
                              "two-sided Mann-Whitney U test on donor-mean CLR with a 1e-4 pseudocount (donors with at least 20 SST nuclei)")
clr_pseudo_test[, program := sub("^clr1e4_", "", program)]
data.table::fwrite(clr_pseudo_test, file.path(OUTPUT_DIR, "program_usage_clr_pseudocount_test.csv"))

## ---- raw usage and CLR tests side by side ----
cmp <- merge(raw_test[, .(program, raw_p_value = p_value, raw_padj = padj,
                          raw_median_PD = median_usage_PD, raw_median_NPH = median_usage_NPH,
                          raw_significant = significant)],
             clr_test[, .(program, clr_p_value = p_value, clr_padj = padj,
                          clr_median_PD = median_clr_PD, clr_median_NPH = median_clr_NPH,
                          clr_significant = significant)],
             by = "program")
cmp <- merge(cmp, clr_pseudo_test[, .(program, clr1e4_padj = padj, clr1e4_significant = significant)],
             by = "program")
cmp[, raw_median_diff := raw_median_PD - raw_median_NPH]
cmp[, clr_median_diff := clr_median_PD - clr_median_NPH]
cmp[, direction_agree := sign(raw_median_diff) == sign(clr_median_diff)]
cmp[, significance_agree := raw_significant == clr_significant]
med_raw <- as.list(mean_inc[, lapply(.SD, stats::median), .SDcols = prog])
cmp[, median_raw_usage_all_donors := as.numeric(med_raw[program])]
setorder(cmp, program)
setcolorder(cmp, c("program", "raw_p_value", "raw_padj", "raw_median_PD", "raw_median_NPH",
                   "raw_median_diff", "raw_significant",
                   "clr_p_value", "clr_padj", "clr_median_PD", "clr_median_NPH",
                   "clr_median_diff", "clr_significant", "clr1e4_padj", "clr1e4_significant",
                   "median_raw_usage_all_donors", "direction_agree", "significance_agree"))
data.table::fwrite(cmp, file.path(OUTPUT_DIR, "program_usage_clr_vs_raw_comparison.csv"))
