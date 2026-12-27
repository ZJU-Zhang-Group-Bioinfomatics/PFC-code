# PATCHED 2026-12-27: each PD - NPH contrast is now tested with its own Kenward-Roger degrees of freedom
# (before, the degrees of freedom of the deviation contrast were used). Outputs change in df, P, BH-adjusted P and CI.
# S06c -- Linear mixed models of donor-level pathway scores across subclasses
# Supplementary Methods S6 (Fig. 3B; Supplementary Table 4B).
# In : output/S06a/gsva_scores/<key>.rds (S06a), data/genesets/pathway_pool88.csv,
#       data/pseudobulk/pseudobulk_sample_table.csv (R/S05_pseudobulk.R)
# Out: output/S06c/lmm_pathway_effects.csv
# Run: Rscript --vanilla R/S06c_lmm_kenward_roger.R        (~10 min)
# Packages: data.table, lme4, lmerTest

source("R/00_setup.R")
suppressPackageStartupMessages({ library(data.table); library(lme4); library(lmerTest) })

pool <- read_csv(path("genesets", "pathway_pool88.csv"))
keys <- scored_subclasses()
dat <- rbindlist(lapply(keys, function(k) {
  m <- readRDS(file.path(OUT, "S06a", "gsva_scores", paste0(k, ".rds")))
  m <- m[intersect(pool$pathway_id, rownames(m)), , drop = FALSE]
  data.table(pathway_id = rep(rownames(m), times = ncol(m)), subclass_key = k,
             donor_label = rep(colnames(m), each = nrow(m)), score = as.numeric(m))
}))
dat <- dat[!is.na(score) & donor_label %in% DONORS]
dat[, group := factor(GROUP_OF[donor_label], levels = c("NPH", "PD"))]
dat[, subclass_key := factor(subclass_key, levels = keys)]
stopifnot(setequal(unique(dat$pathway_id), pool$pathway_id))
support <- pseudobulk_sample_table()[included == TRUE, .(n_pd = sum(group == "PD"), n_nph = sum(group == "NPH")), by = key]

## 1-df contrast of a fitted model: Kenward-Roger degrees of freedom; Satterthwaite when KR cannot be computed
kr_test <- function(m, L) {
  r <- tryCatch(as.data.frame(contest1D(m, L, ddf = "Kenward-Roger")), error = function(e) NULL)
  used_kr <- !is.null(r)
  if (is.null(r)) r <- tryCatch(as.data.frame(contest1D(m, L)), error = function(e) NULL)
  if (is.null(r)) return(list(est = NA_real_, se = NA_real_, df = NA_real_, t = NA_real_, p = NA_real_, used_kr = FALSE))
  list(est = r$Estimate[1L], se = r$`Std. Error`[1L], df = r$df[1L], t = r$`t value`[1L], p = r$`Pr(>|t|)`[1L], used_kr = used_kr)
}

fit_one <- function(pid) {
  dp <- dat[pathway_id == pid]
  dp[, subclass_key := droplevels(subclass_key)]
  subs <- levels(dp$subclass_key); ns <- length(subs)
  dp[, cell := interaction(subclass_key, group, drop = TRUE, sep = "_")]
  lev <- levels(dp$cell)
  col_of <- function(s, g) match(paste(subs[s], g, sep = "_"), lev)
  E <- matrix(0, ns, length(lev))                                 # row s: PD minus NPH in subclass s
  for (s in seq_len(ns)) { E[s, col_of(s, "PD")] <- 1; E[s, col_of(s, "NPH")] <- -1 }
  ## row s: effect of subclass s minus the mean effect of the other subclasses in the model
  ## (reference only; the effect test uses the contrast of the effect itself, E_show)
  D_fit <- diag(1 + 1 / (ns - 1), ns) %*% E - matrix(1 / (ns - 1), ns, ns) %*% E
  ## row s: effect of subclass s minus the mean effect of the other qualifying subclasses
  show <- which(subs %in% TIERS$key); n9 <- length(show)
  D9 <- (diag(1 + 1 / (n9 - 1), n9) - matrix(1 / (n9 - 1), n9, n9)) %*% E[show, , drop = FALSE]

  m <- lmer(score ~ 0 + cell + (1 | donor_label), data = dp, REML = TRUE)
  b <- fixef(m); V <- as.matrix(vcov(m))
  E_show <- E[show, , drop = FALSE]
  effects <- as.numeric(E_show %*% b)
  eff_se <- sqrt(diag(E_show %*% V %*% t(E_show)))
  f <- lapply(show, function(s) kr_test(m, E_show[s, ]))           # Kenward-Roger test of the PD minus NPH effect itself
  v <- lapply(seq_len(n9), function(s) kr_test(m, D9[s, ]))

  data.table(pathway_id = pid, subclass_key = subs[show], n_in_fit = ns,
             effect_PD_minus_NPH = effects, se = vapply(f, function(x) x$se, numeric(1)),
             df_KR = vapply(f, function(x) x$df, numeric(1)),
             used_KenwardRoger = vapply(f, function(x) x$used_kr, logical(1)) & vapply(v, function(x) x$used_kr, logical(1)),
             deviation = vapply(v, function(x) x$est, numeric(1)), deviation_se = vapply(v, function(x) x$se, numeric(1)),
             deviation_df_KR = vapply(v, function(x) x$df, numeric(1)), deviation_t = vapply(v, function(x) x$t, numeric(1)),
             deviation_p = vapply(v, function(x) x$p, numeric(1)))
}

lmm <- rbindlist(lapply(pool$pathway_id, function(p) { log_step("lmer + Kenward-Roger: ", p); fit_one(p) }))
lmm <- merge(as.data.table(pool), lmm, by = "pathway_id", sort = FALSE)
lmm <- merge(lmm, support, by.x = "subclass_key", by.y = "key", all.x = TRUE, sort = FALSE)
lmm[, statistic_t := effect_PD_minus_NPH / se]
lmm[, p_value := 2 * pt(-abs(statistic_t), df_KR)]
lmm[, ci95_low := effect_PD_minus_NPH - qt(0.975, df_KR) * se]
lmm[, ci95_high := effect_PD_minus_NPH + qt(0.975, df_KR) * se]
lmm[, padj_BH_880 := p.adjust(p_value, method = "BH")]
lmm[, padj_deviation_within_pathway := p.adjust(deviation_p, method = "BH"), by = pathway_id]
lmm <- lmm[order(match(pathway_id, pool$pathway_id), match(subclass_key, TIERS$key))]
setcolorder(lmm, c("pathway_id", "database", "pathway_label", "subclass_key", "n_pd", "n_nph", "n_in_fit",
                   "effect_PD_minus_NPH", "se", "ci95_low", "ci95_high", "df_KR", "statistic_t", "p_value", "padj_BH_880",
                   "deviation", "deviation_se", "deviation_df_KR", "deviation_t", "deviation_p",
                   "padj_deviation_within_pathway", "used_KenwardRoger"))
fwrite(lmm, out_path("S06c", "lmm_pathway_effects.csv"))

cat("subclasses in the model:", unique(lmm$n_in_fit), "| Kenward-Roger used in", sum(lmm$used_KenwardRoger), "of", nrow(lmm),
    "contrasts |", sum(lmm$padj_BH_880 < FDR_CUTOFF), "pass BH over 880\n")
print(lmm[subclass_key == "SST" & grepl("MITOCHONDRIAL_TRANSLATION$|COMPLEX_IV_ASSEMBLY$|PROTON_TRANSMEMBRANE_TRANSPORT$|OXIDATIVE_PHOSPHORYLATION$", pathway_id),
          .(pathway_id, effect_PD_minus_NPH, effect_df = df_KR, p_value, padj_BH_880, deviation, padj_deviation_within_pathway)])
