# S06f -- Per-donor deviation scores and exact Mann-Whitney U tests, full fit and donor-omission refits
# Supplementary Methods S6 (Supplementary Fig. 9B).
# In : output/S06a/gsva_scores_per_donor_display20.csv (S06a)
# Out: <out csv> one row per refit x gene set x subclass: leave_out, P value, difference between the group means of the deviation score (PD minus NPH),
#       adjusted P within the gene set and across the 200 cells, numbers of PD and NPH donors; <out txt> summary of the full fit and of the leave-one-donor-out refits
# Run: Rscript --vanilla R/S06f_deviation_mwu.R <scores csv> <out csv> <out txt>
# Packages: data.table

source("R/00_setup.R")
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L)
  stop("Usage: Rscript --vanilla R/S06f_deviation_mwu.R <scores csv> <out csv> <out txt>", call. = FALSE)
sc <- fread(args[1])[tested == 1L]
out_csv <- args[2]; out_txt <- args[3]
K10 <- TIERS$subclass

## ---- donors, the omitted sets, and the deviation score of every donor (donors x 10 subclasses per gene set) ----
donors <- sort(unique(sc$donor_label), method = "radix")
is_nph <- startsWith(donors, "NPH")
OMITS <- c(list(character(0)), as.list(donors), split(combn(donors, 2), col(combn(donors, 2))))
pids <- sort(unique(sc$gene_set), method = "radix")
DEV <- lapply(pids, function(p) {                      # the deviation score of every donor for every gene set
  w <- matrix(NA_real_, nrow = length(donors), ncol = length(K10), dimnames = list(donors, K10))
  x <- sc[gene_set == p & tier %in% K10]
  w[cbind(match(x$donor_label, donors), match(x$tier, K10))] <- x$score
  n_other <- rowSums(!is.na(w)) - 1                    # the other nine subclasses of the donor that have a score
  w - (rowSums(w, na.rm = TRUE) - w) / n_other
})
names(DEV) <- pids

## ---- exact two-sided Mann-Whitney U: P = 2 x the smaller one-sided tail of the null distribution of U ----
mwu_p <- function(x, y) {
  u <- sum(rank(c(x, y))[seq_along(x)]) - length(x) * (length(x) + 1) / 2
  min(1, 2 * min(pwilcox(u, length(x), length(y)), pwilcox(u - 1, length(x), length(y), lower.tail = FALSE)))
}

## ---- every refit x gene set x subclass ----
one_refit <- function(om) {
  keep <- !(donors %in% om)
  res <- rbindlist(lapply(pids, function(p) {
    dv <- DEV[[p]]
    pq <- t(vapply(seq_along(K10), function(j) {
      x <- dv[keep & !is_nph, j]; y <- dv[keep & is_nph, j]
      x <- x[!is.na(x)]; y <- y[!is.na(y)]
      if (length(x) < 2L || length(y) < 2L) c(p = NA_real_, d = NA_real_) else c(p = mwu_p(x, y), d = mean(x) - mean(y))
    }, numeric(2)))
    data.table(pathway_id = p, subclass = K10, p_mwu = pq[, 1], diff_mwu = pq[, 2])
  }))
  res[, q10_mwu := p.adjust(ifelse(is.na(p_mwu), 1, p_mwu), "BH"), by = pathway_id]
  res[, `:=`(q200_mwu = p.adjust(ifelse(is.na(p_mwu), 1, p_mwu), "BH"), n_pd = sum(keep & !is_nph), n_nph = sum(keep & is_nph))]
  res
}
res <- rbindlist(lapply(OMITS, function(om) one_refit(om)[, leave_out := paste(om, collapse = "|")]))
stopifnot(nrow(res) == length(OMITS) * 200L, uniqueN(res$leave_out) == length(OMITS))
setcolorder(res, c("leave_out", "pathway_id", "subclass", "p_mwu", "diff_mwu", "q10_mwu", "q200_mwu", "n_pd", "n_nph"))
dir.create(dirname(out_csv), showWarnings = FALSE, recursive = TRUE)
dir.create(dirname(out_txt), showWarnings = FALSE, recursive = TRUE)
fwrite(res, out_csv)

## ---- summary: the full fit and the leave-one-donor-out refits ----
full <- res[leave_out == ""]
loo <- res[leave_out != "" & !grepl("\\|", leave_out)]
n_loo <- uniqueN(loo$leave_out)
txt <- c(sprintf("per-donor deviation score, exact Mann-Whitney U: %d refits (full fit, %d leave-one-donor-out, %d leave-two-donor-out) x 200 cells",
                 length(OMITS), n_loo, length(OMITS) - 1L - n_loo),
         sprintf("full fit: adjusted P < 0.05 within gene set in %d cells (lower in PD %d, higher in PD %d); across 200 cells in %d (smallest q %.4f)",
                 sum(full$q10_mwu < FDR_CUTOFF), sum(full$q10_mwu < FDR_CUTOFF & full$diff_mwu < 0), sum(full$q10_mwu < FDR_CUTOFF & full$diff_mwu > 0),
                 sum(full$q200_mwu < FDR_CUTOFF), min(full$q200_mwu, na.rm = TRUE)))
for (i in which(full$q10_mwu < FDR_CUTOFF)[order(full$q10_mwu[full$q10_mwu < FDR_CUTOFF])]) {
  s <- loo[pathway_id == full$pathway_id[i] & subclass == full$subclass[i]]
  txt <- c(txt, sprintf("   %-22s %-60s q10 %.4f q200 %.4f | leave one donor out: %d/%d refits within gene set, %d/%d across 200",
                        full$subclass[i], substr(full$pathway_id[i], 1, 60), full$q10_mwu[i], full$q200_mwu[i],
                        sum(s$q10_mwu < FDR_CUTOFF), n_loo, sum(s$q200_mwu < FDR_CUTOFF), n_loo))
}
writeLines(txt, out_txt)
cat(txt, sep = "\n")
