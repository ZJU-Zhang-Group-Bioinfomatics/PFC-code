# S06f -- Stability of the deviation test under the covariate model and under donor omission
# Supplementary Methods S6 (Supplementary Fig. 9A-C).
# In : <perm dir>/perm_long__<model>__<none|loo|lto>.csv (R/S06f_lmm_fast.R), <mwu csv> (R/S06f_deviation_mwu.R),
#       <effect dir>/lmm88_<model>.csv (R/S06f_lmm_mito_fraction.R)
# Out: <out dir>/cells_all.csv (every model x refit x gene set x subclass cell), survival_summary.csv (full-fit values and their stability over the refits),
#       full_model_200_by_model.csv (the 200 cells of the full fit per model, with the effect tests over 880), report_numbers.txt (plain-text summary)
# Run: Rscript --vanilla R/S06f_lto_summary.R <perm dir> <mwu csv> <effect dir> <out dir>
# Packages: data.table

source("R/00_setup.R")
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L)
  stop("Usage: Rscript --vanilla R/S06f_lto_summary.R <perm dir> <mwu csv> <effect dir> <out dir>", call. = FALSE)
pdir <- args[1]; mwu_csv <- args[2]; edir <- args[3]; rdir <- args[4]
dir.create(rdir, showWarnings = FALSE, recursive = TRUE)
MODELS <- c("base", "mt_samp")
MODEL_LAB <- c(base = "unadjusted", mt_samp = "adjusted for the mitochondrial fraction of the sample")
grp <- function(d) ifelse(startsWith(d, "NPH"), "NPH", "PD")

## ---- permutation refits of the deviation test ----
read_refits <- function(model, leave) {
  f <- file.path(pdir, sprintf("perm_long__%s__%s.csv", model, leave))
  if (!file.exists(f)) return(NULL)
  d <- fread(f)
  d[, leave_out := as.character(leave_out)]; d[is.na(leave_out), leave_out := ""]
  d[, `:=`(model = model, leave_kind = ifelse(leave_out == "", "full", ifelse(grepl("|", leave_out, fixed = TRUE), "lto", "loo")))]
  d
}
allc <- rbindlist(lapply(MODELS, function(m) rbindlist(lapply(c("none", "loo", "lto"), read_refits, model = m), fill = TRUE)), fill = TRUE)
allc[, refit := ifelse(leave_kind == "full", "full", paste0(toupper(leave_kind), ":", leave_out))]
omitted <- strsplit(allc$leave_out, "|", fixed = TRUE)
g1 <- vapply(omitted, function(p) if (length(p) && nzchar(p[1])) grp(p[1]) else "", "")
g2 <- vapply(omitted, function(p) if (length(p) > 1L) grp(p[2]) else "", "")
allc[, composition := ifelse(leave_kind == "lto", ifelse(paste0(g1, g2) == "NPHNPH", "NPH-NPH", ifelse(paste0(g1, g2) == "NPHPD", "NPH-PD", "PD-PD")), "")]
if (any(allc$leave_kind == "lto")) {
  comp <- table(allc[leave_kind == "lto"][!duplicated(leave_out)]$composition)
  stopifnot(setequal(names(comp), c("NPH-PD", "PD-PD", "NPH-NPH")), all(as.integer(comp) == c(`NPH-PD` = 66L, `PD-PD` = 55L, `NPH-NPH` = 15L)[names(comp)]))
}
mwu <- fread(mwu_csv)[, .(pathway_id, subclass, leave_out = as.character(leave_out), mwu_q10 = q10_mwu, mwu_q200 = q200_mwu)]
mwu[is.na(leave_out), leave_out := ""]
allc[mwu, on = .(pathway_id, subclass, leave_out), `:=`(mwu_q10 = i.mwu_q10, mwu_q200 = i.mwu_q200)]
stopifnot(!anyNA(allc[model == "base" & leave_kind != "lto"]$mwu_q10))
fwrite(allc, file.path(rdir, "cells_all.csv"))
cat("cells_all rows:", nrow(allc), "| refits per model:", paste(names(tapply(allc$refit, allc$model, function(x) length(unique(x)))),
    tapply(allc$refit, allc$model, function(x) length(unique(x))), sep = " = ", collapse = ", "), "\n")

## ---- survival summary per model x cell ----
summarise <- function(d) {
  full <- d[leave_kind == "full"][1L]
  out <- list(full_effect = full$effect, full_dev = full$dev, full_p = full$p_perm, full_q10 = full$padj_within_pathway, full_q200 = full$q_across_200)
  for (tag in c("loo", "lto")) {
    k <- d[leave_kind == tag]
    if (!nrow(k)) next
    out[[paste0(tag, "_n")]] <- uniqueN(k$refit)
    out[[paste0(tag, "_effect_min")]] <- min(k$effect)
    out[[paste0(tag, "_effect_max")]] <- max(k$effect)
    out[[paste0(tag, "_sign_flips")]] <- sum(sign(k$effect) != sign(full$effect))
    out[[paste0(tag, "_n_q10")]] <- sum(k$padj_within_pathway < FDR_CUTOFF)
    out[[paste0(tag, "_n_q200")]] <- sum(k$q_across_200 < FDR_CUTOFF)
    out[[paste0(tag, "_n_mwu_q10")]] <- sum(k$mwu_q10 < FDR_CUTOFF)
    out[[paste0(tag, "_n_mwu_q200")]] <- sum(k$mwu_q200 < FDR_CUTOFF)
    for (cs in c("NPH-NPH", "NPH-PD", "PD-PD")) {
      kc <- k[composition == cs]
      if (!nrow(kc)) next
      cu <- gsub("-", "_", cs, fixed = TRUE)
      out[[paste0(tag, "_n_", cu)]] <- uniqueN(kc$refit)
      out[[paste0(tag, "_n_q10_", cu)]] <- sum(kc$padj_within_pathway < FDR_CUTOFF)
      out[[paste0(tag, "_n_q200_", cu)]] <- sum(kc$q_across_200 < FDR_CUTOFF)
      out[[paste0(tag, "_effect_median_", cu)]] <- median(kc$effect)
    }
  }
  as.data.table(out)
}
keys <- unique(allc[, .(model, pathway_id, subclass)])
setorder(keys, model, pathway_id, subclass)
ss <- rbindlist(lapply(seq_len(nrow(keys)), function(i) cbind(keys[i], summarise(allc[keys[i], on = c("model", "pathway_id", "subclass")]))), fill = TRUE)
stopifnot(nrow(ss) == 200L * uniqueN(allc$model), !anyNA(ss$full_effect))
fwrite(ss, file.path(rdir, "survival_summary.csv"))

## ---- full-fit 200-cell table per model, with the effect tests over the 880 contrasts ----
fm <- allc[leave_kind == "full"]
t4 <- rbindlist(lapply(MODELS, function(m) {
  f <- file.path(edir, sprintf("lmm88_%s.csv", m))
  if (file.exists(f)) fread(f)[, .(model = m, pathway_id, subclass, effect_se_model, deviation_df_KR, p_value, padj_BH_880, effect_p_KR, padj_KR_BH_880)]
}), fill = TRUE)
if (nrow(t4)) {
  cols <- names(fm)                                    # the merge keeps the order of the columns and appends the effect tests
  fm <- merge(fm, t4, by = c("model", "pathway_id", "subclass"), all.x = TRUE, sort = FALSE)
  setcolorder(fm, c(cols, setdiff(names(fm), cols)))
  stopifnot(!anyNA(fm$padj_BH_880))
}
fwrite(fm, file.path(rdir, "full_model_200_by_model.csv"))

## ---- text report ----
L <- character(0); add <- function(...) L <<- c(L, sprintf(...))
for (m in MODELS) {
  d <- fm[model == m]
  if (!nrow(d)) next
  add("=== %s: %s ===", m, MODEL_LAB[[m]])
  add("200 cells of the full fit: within-gene-set adjusted P < 0.05: %d (below the mean %d, above %d) | across 200: %d (below %d, above %d) | of these 200 cells, effects with BH-adjusted P < 0.05 over 880: %d",
      sum(d$padj_within_pathway < FDR_CUTOFF), sum(d$padj_within_pathway < FDR_CUTOFF & d$dev < 0), sum(d$padj_within_pathway < FDR_CUTOFF & d$dev > 0),
      sum(d$q_across_200 < FDR_CUTOFF), sum(d$q_across_200 < FDR_CUTOFF & d$dev < 0), sum(d$q_across_200 < FDR_CUTOFF & d$dev > 0), sum(d$padj_BH_880 < FDR_CUTOFF))
  x <- ss[model == m]
  for (i in which(d$padj_within_pathway < FDR_CUTOFF)[order(d$dev[d$padj_within_pathway < FDR_CUTOFF])]) {
    r <- d[i]; s <- x[pathway_id == r$pathway_id & subclass == r$subclass]
    line <- sprintf("   %-22s %-60s effect %+.3f deviation %+.3f | within gene set %.4f, across 200 %.3f",
                    r$subclass, substr(r$pathway_id, 1, 60), r$effect, r$dev, r$padj_within_pathway, r$q_across_200)
    if ("loo_n" %in% names(s) && !is.na(s$loo_n))
      line <- paste0(line, sprintf(" | leave one donor out: %d/%d refits within gene set, %d/%d across 200; Mann-Whitney %d/%d",
                                   s$loo_n_q10, s$loo_n, s$loo_n_q200, s$loo_n, s$loo_n_mwu_q10, s$loo_n))
    if ("lto_n" %in% names(s) && !is.na(s$lto_n))
      line <- paste0(line, sprintf(" | leave two donors out: %d/%d within gene set (NPH-NPH %d/%d, NPH-PD %d/%d, PD-PD %d/%d), %d/%d across 200",
                                   s$lto_n_q10, s$lto_n, s$lto_n_q10_NPH_NPH, s$lto_n_NPH_NPH, s$lto_n_q10_NPH_PD, s$lto_n_NPH_PD,
                                   s$lto_n_q10_PD_PD, s$lto_n_PD_PD, s$lto_n_q200, s$lto_n))
    L <- c(L, line)
  }
}
L <- c(L, "")
x <- ss[model == "base"]
mw <- allc[model == "base" & leave_kind == "full"]
add("Mann-Whitney test on per-donor deviation scores, full fit: within gene set %d of 200 cells, across 200 %d (smallest q %.4f)",
    sum(mw$mwu_q10 < FDR_CUTOFF), sum(mw$mwu_q200 < FDR_CUTOFF), min(mw$mwu_q200, na.rm = TRUE))
for (i in which(mw$mwu_q10 < FDR_CUTOFF)) {
  r <- mw[i]; s <- x[pathway_id == r$pathway_id & subclass == r$subclass]
  add("   %-22s %-60s q10 %.4f q200 %.4f | leave one donor out: %d/%d refits within gene set, %d/%d across 200",
      r$subclass, substr(r$pathway_id, 1, 60), r$mwu_q10, r$mwu_q200, s$loo_n_mwu_q10, s$loo_n, s$loo_n_mwu_q200, s$loo_n)
}
writeLines(L, file.path(rdir, "report_numbers.txt"))
cat(L, sep = "\n")
