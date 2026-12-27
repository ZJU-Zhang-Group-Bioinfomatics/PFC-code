# S06f -- Technical covariates of the donor-subclass pseudobulk samples
# Supplementary Methods S6 (Supplementary Fig. 9A).
# In : data/pseudobulk/ (S05), output/S06a/gsva_scores_per_donor_display20.csv (S06a)
# Out: <out dir>/sample_covariates.csv   one row per donor-subclass unit
# Run: Rscript --vanilla R/S06f_build_covariates.R data/pseudobulk/pseudobulk_subclass.csv.gz data/pseudobulk/pseudobulk_sample_table.csv output/S06a/gsva_scores_per_donor_display20.csv output/S06f
# Packages: data.table

source("R/00_setup.R")
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L)
  stop("Usage: Rscript --vanilla R/S06f_build_covariates.R <pseudobulk csv.gz> <sample table csv> <scores csv> <out dir>", call. = FALSE)
pb_f <- args[1]; br_f <- args[2]; sc_f <- args[3]; out_d <- args[4]

## ---- the donor-subclass units that enter the models ----
br <- fread(br_f)
br <- br[tolower(trimws(as.character(included))) == "true"]
sc <- fread(sc_f)[tested == 1L]
br <- br[unique(sc[, .(subclass = tier, donor_label)]), on = c("subclass", "donor_label"), nomatch = 0L]
stopifnot(nrow(br) == uniqueN(sc[, paste(tier, donor_label)]))

## ---- pseudobulk sums: all genes, mitochondrial genes, ribosomal-protein genes ----
pb <- fread(pb_f)
stopifnot("gene" %in% names(pb), all(br$col %in% names(pb)), !anyDuplicated(pb$gene))
sub <- as.matrix(pb[, br$col, with = FALSE]); storage.mode(sub) <- "double"
sym <- toupper(pb$gene)
is_mt <- startsWith(pb$gene, "MT-")
is_ribo <- grepl("^RP[SL][0-9]+[A-Z]?[0-9]*$", sym) | sym %in% c("RPLP0", "RPLP1", "RPLP2", "RPSA")
out <- br[, .(col, subclass, donor_label, group, n_nuclei)]
out[, `:=`(pb_total = colSums(sub), pb_mt = colSums(sub[is_mt, , drop = FALSE]), pb_ribo = colSums(sub[is_ribo, , drop = FALSE]))]
out[, col := NULL]

## ---- covariates ----
out[, `:=`(pct_mt_pb = 100 * pb_mt / pb_total, pct_ribo_pb = 100 * pb_ribo / pb_total, log_umi_per_nucleus = log10(pb_total / n_nuclei))]
setnames(out, "subclass", "tier")
stopifnot(all(out$group == ifelse(startsWith(out$donor_label, "PD"), "PD", "NPH")))
setcolorder(out, c("tier", "donor_label", "group", "n_nuclei", "pb_total", "pb_mt", "pb_ribo", "pct_mt_pb", "pct_ribo_pb", "log_umi_per_nucleus"))
setorder(out, tier, donor_label)
covs <- c("pb_total", "pb_mt", "pb_ribo", "pct_mt_pb", "pct_ribo_pb", "log_umi_per_nucleus")
out[, (covs) := lapply(.SD, signif, 6), .SDcols = covs]
dir.create(out_d, showWarnings = FALSE, recursive = TRUE)
fwrite(out, file.path(out_d, "sample_covariates.csv"))
cat(sprintf("samples: %d | mitochondrial fraction (%% of counts), mean PD %.2f, NPH %.2f | samples without mitochondrial counts: %d\n",
            nrow(out), mean(out[group == "PD"]$pct_mt_pb), mean(out[group == "NPH"]$pct_mt_pb), sum(out$pb_mt == 0)))
print(out[, lapply(.SD, function(x) round(mean(x), 3)), by = group, .SDcols = c("pct_mt_pb", "pct_ribo_pb", "log_umi_per_nucleus")])
