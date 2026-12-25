# S06d -- Summary of the exact permutation of the mixed-model deviation contrast
# Supplementary Methods S6 (Fig. 3B; Supplementary Table 4C).
# In : output/S06d/perm_dev9_full__<gene set>.csv, output/S06d/lmm_display20.csv (S06d)
# Out: <out csv> one row per gene set x subclass (observed deviation, permutation P value, number of assignments, smallest distance to a permuted
#       deviation, two adjusted P values); <log txt> counts of significant cells
# Run: Rscript --vanilla R/S06d_permutation_summary.R <perm dir> <model csv> <out csv> <log txt>
# Packages: data.table

source("R/00_setup.R")
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L)
  stop("Usage: Rscript --vanilla R/S06d_permutation_summary.R <perm dir> <model csv> <out csv> <log txt>", call. = FALSE)
pdir <- args[1]; model <- fread(args[2]); out_csv <- args[3]; out_log <- args[4]

## ---- observed deviation against the permutation distribution of every gene set ----
files <- sort(list.files(pdir, pattern = "^perm_dev9_full__.*\\.csv$", full.names = TRUE), method = "radix")
if (length(files) == 0L) stop("no perm_dev9_full__*.csv file in ", pdir, call. = FALSE)
key_of <- function(x) gsub("[^A-Za-z0-9_]+", "_", x)                   # the file name has '_' where the id has '.'
pids <- unique(model$pathway_id)
stopifnot(!anyDuplicated(key_of(pids)))
report <- sprintf("perm files: %d", length(files))
rows <- rbindlist(lapply(files, function(f) {
  d <- fread(f)
  cols <- setdiff(names(d), "assign")
  pid <- pids[match(sub("\\.csv$", "", sub("^perm_dev9_full__", "", basename(f))), key_of(pids))]
  m <- model[pathway_id == pid]
  DEV <- as.matrix(d[, ..cols]); storage.mode(DEV) <- "double"
  report <<- c(report, sprintf("%-70s assignments %d  NaN %d", pid, nrow(DEV), sum(is.na(DEV))))
  rbindlist(lapply(cols, function(k) {
    obs <- m[subclass == k]$dev9
    col <- DEV[, k]
    ext <- !is.na(col) & abs(col) >= abs(obs) - 1e-12
    data.table(pathway_id = pid, subclass = k, dev9_obs = obs, p_exact_perm_lmm = (sum(ext) + 1) / (nrow(DEV) + 1),
               n_extreme = sum(ext), n_assignments = nrow(DEV),
               min_gap_obs_in_perm = if (any(!is.na(col))) min(abs(col - obs), na.rm = TRUE) else NA_real_)
  }))
}))
rows[, padj_perm_within_pathway := p.adjust(p_exact_perm_lmm, "BH"), by = pathway_id]
rows[, q_perm_across_200 := p.adjust(p_exact_perm_lmm, "BH")]
dir.create(dirname(out_csv), showWarnings = FALSE, recursive = TRUE)
fwrite(rows, out_csv)

## ---- counts of significant cells ----
counts_of <- function(p) c(sum(p < FDR_CUTOFF), sum(p < FDR_CUTOFF & rows$dev9_obs < 0), sum(p < FDR_CUTOFF & rows$dev9_obs > 0))
a <- counts_of(rows$padj_perm_within_pathway); b <- counts_of(rows$q_perm_across_200)
report <- c(report,
            sprintf("rows: %d | max min_gap (observed assignment reproduced inside the permutation): %.2e", nrow(rows), max(rows$min_gap_obs_in_perm, na.rm = TRUE)),
            sprintf("smallest attainable P: %.3e (=1/12377)", 1 / 12377),
            sprintf("counts: within-pathway <0.05: %d (below %d / above %d) | across 200 <0.05: %d (below %d / above %d)", a[1], a[2], a[3], b[1], b[2], b[3]))
writeLines(report, out_log)
print(rows[padj_perm_within_pathway < FDR_CUTOFF][order(dev9_obs), .(pathway_id, subclass, dev9_obs, p_exact_perm_lmm, padj_perm_within_pathway, q_perm_across_200)])
cat(sprintf("cells with adjusted P < 0.05: within gene set %d (below the mean %d, above %d) | across all 200: %d\n", a[1], a[2], a[3], b[1]))
