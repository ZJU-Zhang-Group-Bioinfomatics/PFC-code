# S08c -- Programme usage of the SST nuclei within the subclusters: PD vs NPH tests on the centred log-ratio transform of donor-subcluster means
# Supplementary Methods S8 (Fig. 3I).
# In : output/S08a/data/program_usages_k3.csv.gz (python/S08a_cnmf.py, step k3),
#       output/S07a/labels/ (python/S07a_sst_subclusters.py), data/pseudobulk/sst_subcluster_sample_table.csv (R/S07b)
# Out: output/S08c/subcluster_usage_donor_means.csv, output/S08c/subcluster_usage_donor_clr.csv,
#       output/S08c/subcluster_programme_usage_clr_mwu.csv
# Run: Rscript --vanilla R/S08c_subcluster_usage_tests.R [<program_usages_k3.csv.gz> <S07a labels dir>]      (defaults: the paths above)
# Packages: data.table

source("R/00_setup.R")
suppressPackageStartupMessages(library(data.table))

## ---- arguments: the usage table and the labels of the SST nuclei (defaults: the repository paths) ----
.args <- commandArgs(trailingOnly = TRUE)
if (length(.args) > 2L)
  stop("Usage: Rscript --vanilla R/S08c_subcluster_usage_tests.R [<program_usages_k3.csv.gz> <S07a labels dir>]", call. = FALSE)
USAGES_K3  <- if (length(.args) >= 1L) .args[1L] else file.path(OUT, "S08a", "data", "program_usages_k3.csv.gz")
LABELS_DIR <- if (length(.args) >= 2L) .args[2L] else file.path(OUT, "S07a", "labels")
PSEUDO     <- 1e-4     # pseudocount of the centred log-ratio transform

## ---- per-nucleus usage of the K = 3 programmes, normalized to fractions per nucleus ----
usage <- read_csv(USAGES_K3)
prog <- setdiff(names(usage), "cell_id")
labels <- read_csv(file.path(LABELS_DIR, "sst_subcluster_labels.csv"))
partition <- readLines(file.path(LABELS_DIR, "primary_partition.txt"), warn = FALSE)[1]
stopifnot(partition %in% names(labels), setequal(labels$cell_id, usage$cell_id))
labels <- labels[, .(cell_id, subcluster = get(partition), donor_label, group)]
usage <- usage[labels, on = "cell_id", nomatch = 0L]
u <- as.matrix(usage[, ..prog]); storage.mode(u) <- "double"
u_frac <- u / rowSums(u)
colnames(u_frac) <- paste0("mean_", prog)
usage <- cbind(usage[, .(cell_id, subcluster, donor_label, group)], as.data.table(u_frac))

## ---- donor-subcluster units with at least 20 nuclei; tested: at least 3 PD and at least 3 NPH donors ----
units <- read_csv(path("pseudobulk", "sst_subcluster_sample_table.csv"))
stopifnot(all(units$col == paste(units$subcluster, units$donor_label, sep = "|")))
support <- units[, .(n_pd = sum(group == "PD"), n_nph = sum(group == "NPH")), by = subcluster]
tested <- support[n_pd >= 3L & n_nph >= 3L]$subcluster
tested <- tested[order(match(tested, SST_SUBCLUSTERS$subcluster))]
units <- merge(units[subcluster %in% tested, .(subcluster, donor_label, group, n_nuclei)],
               usage[, .(n_nuclei_usage = .N), by = .(subcluster, donor_label)], by = c("subcluster", "donor_label"))
stopifnot(all(units$n_nuclei == units$n_nuclei_usage))
units[, n_nuclei_usage := NULL]

## ---- mean usage fraction per donor and subcluster ----
means <- usage[subcluster %in% tested, lapply(.SD, mean), by = .(subcluster, donor_label),
               .SDcols = paste0("mean_", prog)]
means <- merge(units[, .(subcluster, donor_label, group, n_nuclei)], means, by = c("subcluster", "donor_label"), sort = FALSE)
means[, subcluster_display := SST_SUBCLUSTERS$name[match(subcluster, SST_SUBCLUSTERS$subcluster)]]
setorder(means, subcluster, donor_label)
setcolorder(means, c("subcluster", "subcluster_display", "donor_label", "group", "n_nuclei"))
fwrite(means, out_path("S08c", "subcluster_usage_donor_means.csv"))

## ---- centred log-ratio transform of the donor-subcluster means ----
M <- as.matrix(means[, paste0("mean_", prog), with = FALSE]); storage.mode(M) <- "double"
L <- log(M + PSEUDO)
clr <- L - rowMeans(L)
clr_dt <- cbind(means[, .(subcluster, subcluster_display, donor_label, group, n_nuclei)], as.data.table(clr))
setnames(clr_dt, paste0("mean_", prog), paste0("clr_", prog))
fwrite(clr_dt, out_path("S08c", "subcluster_usage_donor_clr.csv"))

## ---- PD vs NPH per programme and subcluster ----
mwu <- rbindlist(lapply(tested, function(sc) rbindlist(lapply(prog, function(p) {
  s <- clr_dt[subcluster == sc]
  x <- s[[paste0("clr_", p)]][s$group == "PD"]; y <- s[[paste0("clr_", p)]][s$group == "NPH"]
  w <- wilcox.test(x, y, exact = TRUE)                             # the CLR values are continuous, so the exact P is defined
  data.table(subcluster = sc, subcluster_display = s$subcluster_display[[1]], programme = p,
             n_pd = length(x), n_nph = length(y),
             median_clr_pd = median(x), median_clr_nph = median(y), median_diff_pd_minus_nph = median(x) - median(y),
             W_statistic = unname(w$statistic), p_exact_mwu_two_sided = w$p.value)
}))))
mwu[, q_BH_9_cells := p.adjust(p_exact_mwu_two_sided, method = "BH")]
fwrite(mwu, out_path("S08c", "subcluster_programme_usage_clr_mwu.csv"))

cat(nrow(mwu), "tests | subclusters:", paste(sprintf("%s %d|%d", tested, support$n_pd[match(tested, support$subcluster)],
    support$n_nph[match(tested, support$subcluster)]), collapse = ", "), "| BH < 0.05:", sum(mwu$q_BH_9_cells < FDR_CUTOFF),
    "| minimum adjusted P:", signif(min(mwu$q_BH_9_cells), 4), "\n")
print(mwu[, .(subcluster_display, programme, n_pd, n_nph, median_diff_pd_minus_nph, p_exact_mwu_two_sided, q_BH_9_cells)])
