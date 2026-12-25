# S06d -- Mixed model of the donor-level pathway scores: subclass effects and deviation contrasts
# Supplementary Methods S6 (Fig. 3B; Supplementary Table 4B, 4C).
# In : output/S06a/gsva_scores_per_donor_display20.csv (S06a)
# Out: <out dir>/lmm_display20.csv   one row per gene set x qualifying subclass
# Run: Rscript --vanilla R/S06d_deviation_model.R <scores csv> <out dir>
# Packages: data.table, lme4, lmerTest

suppressPackageStartupMessages({ library(data.table); library(lme4); library(lmerTest) })
a <- commandArgs(trailingOnly = TRUE)
if (length(a) != 2L) stop("usage: Rscript --vanilla R/S06d_deviation_model.R <scores csv> <out dir>", call. = FALSE)
SCORES <- a[1]; OUT_DIR <- a[2]; dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
K10 <- c("Oligos-MOL", "Astrocytes", "SST", "L2/3-CUX2", "L3-5-RORB", "OPCs", "PV", "Microglia-homeostatic", "ID2", "VIP")
s <- fread(SCORES)
s <- s[tested == 1]
s[, tier := factor(tier, levels = c(K10, "L5/6-TLE4"))]
s[, grp := factor(ifelse(group == "PD", "PD", "NPH"), levels = c("NPH", "PD"))]
s[, cell := interaction(tier, grp, drop = TRUE, sep = "_")]

fit_one <- function(pid) {
  d <- s[gene_set == pid]
  d[, tier := droplevels(tier)]
  keys <- levels(d$tier); lev <- levels(d$cell); p <- length(lev); nk <- length(keys)
  unit <- function(k, g) as.numeric(lev == paste(k, g, sep = "_"))
  E <- t(vapply(keys, function(k) unit(k, "PD") - unit(k, "NPH"), numeric(p)))
  show <- which(keys %in% K10); ns <- length(show)
  # D9: qualifying subclass k minus mean of the other nine qualifying subclasses
  D9 <- (diag(1 + 1 / (ns - 1), ns) - matrix(1 / (ns - 1), ns, ns)) %*% E[show, , drop = FALSE]
  # D10: reference = all other subclasses of the fit (scaling nk/(nk-1))
  D10 <- diag(1 + 1 / (nk - 1), ns) %*% E[seq_len(ns), , drop = FALSE] - matrix(1 / (nk - 1), ns, nk) %*% E
  m <- lmer(score ~ 0 + cell + (1 | donor_label), data = d, REML = TRUE)
  b <- fixef(m)
  test <- function(L) rbindlist(lapply(seq_len(nrow(L)), function(j) {
    r <- as.data.frame(contest1D(m, L[j, ], ddf = "Kenward-Roger"))
    data.frame(est = r$Estimate, se = r$`Std. Error`, df = r$df, t = r$`t value`, p = r$`Pr(>|t|)`)
  }))
  e <- test(E[show, , drop = FALSE]); kr9 <- test(D9); kr10 <- test(D10)
  V <- as.matrix(vcov(m))
  data.table(pathway_id = pid, subclass = keys[show], n_subclasses_in_fit = nk, n_obs = nrow(d), n_donors = uniqueN(d$donor_label),
             effect = as.numeric(E[show, , drop = FALSE] %*% b), effect_se_model = sqrt(diag(E[show, , drop = FALSE] %*% V %*% t(E[show, , drop = FALSE]))),
             effect_se_KR = e$se, effect_df_KR = e$df, effect_t_KR = e$t, effect_p_KR = e$p,
             dev9 = as.numeric(D9 %*% b), dev9_se = kr9$se, dev9_df_KR = kr9$df, dev9_t = kr9$t, dev9_p_KR = kr9$p,
             dev10 = as.numeric(D10 %*% b), dev10_se = kr10$se, dev10_df_KR = kr10$df, dev10_t = kr10$t, dev10_p_KR = kr10$p,
             theta = getME(m, "theta"), sigma = sigma(m), singular = isSingular(m))
}
pids <- sort(unique(s$gene_set))
tr <- s[, .(subclasses = uniqueN(tier), donors = uniqueN(donor_label), obs = .N), by = gene_set]
cat(sprintf("%d gene sets | per fit: %d subclasses, %d donors, %d observations\n", nrow(tr), tr$subclasses[1], tr$donors[1], tr$obs[1]))
res <- rbindlist(lapply(pids, fit_one))
fwrite(res, file.path(OUT_DIR, "lmm_display20.csv"))
