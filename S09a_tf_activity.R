# S09a -- Transcription-factor activity in SST interneurons per donor (CollecTRI, decoupleR ULM) and its association with diagnosis (limma)
# Supplementary Methods S9 (Fig. 4A).
# In : data/pseudobulk/pseudobulk_sample_table.csv, data/pseudobulk/pseudobulk_subclass.csv.gz (R/S05_pseudobulk.R),
#       data/networks/collectri.csv
# Out: <out dir>/ulm_limma_sst_results.csv (one row per arm), ulm_sst_significant_and_trend.csv, ulm_activity_sst_donor_tf_limb.csv (long scores),
#       ulm_activity_wide_sst.csv (wide scores), sst_pseudobulk_logcounts.csv.gz
# Run: Rscript --vanilla R/S09a_tf_activity.R [<out dir>]        (default output/S09a)
# Packages: decoupleR, limma, data.table

suppressMessages({
  library(decoupleR)
  library(limma)
  library(data.table)
})

## ---- arguments and constants ----
.args <- commandArgs(trailingOnly = TRUE)
if (length(.args) > 1L)
  stop("Usage: Rscript --vanilla R/S09a_tf_activity.R [output_dir]", call. = FALSE)
OUTPUT_DIR <- if (length(.args) == 1L) .args[1L] else "output/S09a"

SEED          <- 20261206L
COL_BRIDGE_CSV <- "data/pseudobulk/pseudobulk_sample_table.csv"   # sample table of the pseudobulk columns
PSEUDOBULK_MAT <- "data/pseudobulk/pseudobulk_subclass.csv.gz"     # pseudobulk counts
# CollecTRI network (transcription factor, target, mode of regulation +1 / -1)
COLLECTRI_NET  <- "data/networks/collectri.csv"

set.seed(SEED)
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

## ---- CollecTRI network: activating and inhibitory targets are scored separately ----
net <- data.table::fread(COLLECTRI_NET)
net_pos <- net[mor == 1, .(source, target, mor)]
net_neg <- net[mor == -1, .(source, target, mor)]

## ---- SST pseudobulk of the donors with at least 20 nuclei: log1p(CPM) ----
bridge <- data.table::fread(COL_BRIDGE_CSV)
sst <- bridge[key == "SST" & tolower(trimws(as.character(included))) == "true"]
sst <- sst[order(col, method = "radix")]

mat_w <- data.table::fread(PSEUDOBULK_MAT)
genes <- mat_w[[1L]]
mat_w[[1L]] <- NULL
cnt <- as.matrix(mat_w[, sst$col, with = FALSE])
storage.mode(cnt) <- "double"
rownames(cnt) <- genes
rm(mat_w); invisible(gc())

lib_sizes <- colSums(cnt)
logcpm <- log1p(t(t(cnt) / lib_sizes * 1e6))
colnames(logcpm) <- sst$donor_label
data.table::fwrite(cbind.data.frame(gene = genes, as.data.frame(logcpm, check.names = FALSE)),
                   file.path(OUTPUT_DIR, "sst_pseudobulk_logcounts.csv.gz"))

## ---- ULM activity per transcription factor and arm ----
net_pos_m <- net_pos[target %in% genes, .(source, target, mor)]
net_neg_m <- net_neg[target %in% genes, .(source, target, mor)]

score_arm <- function(netw, arm) {
  a <- decoupleR::decouple(mat = logcpm, network = as.data.frame(netw),
                           .source = "source", .target = "target",
                           statistics = "ulm", consensus_score = FALSE, minsize = 5)
  a$limb <- arm
  as.data.table(a)[statistic == "ulm", .(TF = source, limb, donor = condition, score, p_value)]
}
acts <- rbind(score_arm(net_pos_m, "pos"), score_arm(net_neg_m, "neg"))

## ---- wide table: rows = transcription factor x arm, columns = donor ----
score_w <- data.table::dcast(acts, TF + limb ~ donor, value.var = "score")
data.table::setorderv(score_w, c("TF", "limb"))
donors <- sst$donor_label
am <- as.matrix(score_w[, ..donors])
rownames(am) <- paste(score_w$TF, score_w$limb, sep = "__")

## ---- limma: PD vs NPH ----
grp <- factor(sst$group, levels = c("NPH", "PD"))
design <- model.matrix(~grp)
colnames(design)[2] <- "groupPD"
eb <- limma::eBayes(limma::lmFit(am, design))
tt <- limma::topTable(eb, coef = "groupPD", number = Inf, sort.by = "none")

sz_pos <- net_pos_m[, .N, by = source]; data.table::setnames(sz_pos, c("TF", "n_targets"))
sz_neg <- net_neg_m[, .N, by = source]; data.table::setnames(sz_neg, c("TF", "n_targets"))
res <- data.table(
  TF = score_w$TF,
  limb = score_w$limb,
  n_targets_in_matrix = ifelse(score_w$limb == "pos",
                               sz_pos$n_targets[match(score_w$TF, sz_pos$TF)],
                               sz_neg$n_targets[match(score_w$TF, sz_neg$TF)]),
  logFC_PD_minus_NPH = tt$logFC,
  t = tt$t,
  P.Value = tt$P.Value,
  padj_BH = tt$adj.P.Val
)
res[, direction := data.table::fifelse(logFC_PD_minus_NPH > 0, "up_in_PD", "down_in_PD")]
res[, significance := data.table::fcase(padj_BH < 0.05, "significant",
                                        P.Value < 0.05 & padj_BH >= 0.05, "trend",
                                        default = "ns")]
res <- res[order(padj_BH, P.Value)]

data.table::fwrite(res, file.path(OUTPUT_DIR, "ulm_limma_sst_results.csv"))
data.table::fwrite(res[significance %in% c("significant", "trend")],
                   file.path(OUTPUT_DIR, "ulm_sst_significant_and_trend.csv"))
data.table::fwrite(acts, file.path(OUTPUT_DIR, "ulm_activity_sst_donor_tf_limb.csv"))
data.table::fwrite(score_w, file.path(OUTPUT_DIR, "ulm_activity_wide_sst.csv"))
cat(sprintf("arms tested: %d | BH-adjusted P < 0.05: %d | nominal P < 0.05: %d\n", nrow(res),
            sum(res$padj_BH < 0.05), sum(res$P.Value < 0.05)))
