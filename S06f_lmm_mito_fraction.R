# PATCHED 2026-12-27: each PD - NPH contrast is now tested with its own Kenward-Roger degrees of freedom
# (before, the degrees of freedom of the deviation contrast were used). Outputs change in df, P, BH-adjusted P and CI.
# S06f -- Effect tests of the mixed model over the 88-pathway pool with a technical covariate
# Supplementary Methods S6 (Supplementary Fig. 9A).
# In : output/S06a/gsva_scores/<key>.rds (S06a), data/genesets/pathway_pool88.csv,
#       data/pseudobulk/pseudobulk_sample_table.csv (R/S05_pseudobulk.R), <covariates csv>
#       (R/S06f_build_covariates.R)
# Out: <out dir>/lmm88_<model>.csv   880 rows
# Run: Rscript --vanilla R/S06f_lmm_mito_fraction.R <model> <covariates csv> <out dir> <workers>
#       <model> = base (no covariate) | mt_samp (mitochondrial fraction of the sample)
# Packages: data.table, lme4, lmerTest, parallel

source("R/00_setup.R")
suppressPackageStartupMessages({ library(data.table); library(parallel); library(lme4); library(lmerTest) })
data.table::setDTthreads(1L)
a <- commandArgs(trailingOnly = TRUE)
if (length(a) != 4L || !a[1] %in% c("base", "mt_samp"))
  stop("usage: Rscript --vanilla R/S06f_lmm_mito_fraction.R <base|mt_samp> <covariates csv> <out dir> <workers>", call. = FALSE)
MODEL <- a[1]; COV <- a[2]; OUT_DIR <- a[3]; NW <- as.integer(a[4])
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
COVS <- switch(MODEL, base = character(0), mt_samp = "pct_mt_pb")
K11 <- c("Oligos-MOL", "Astrocytes", "SST", "L2/3-CUX2", "L3-5-RORB", "L5/6-TLE4", "OPCs", "PV", "Microglia-homeostatic", "ID2", "VIP")
K10 <- setdiff(K11, "L5/6-TLE4")

## the 88 pathway-pool gene sets
ids88 <- sort(unique(fread(path("genesets", "pathway_pool88.csv"))$pathway_id))
stopifnot(length(ids88) == 88L)

## donor labels
br <- fread(path("pseudobulk", "pseudobulk_sample_table.csv"))
br <- br[tolower(trimws(as.character(included))) == "true"]
dmap <- unique(br[, .(donor_label = as.character(donor_label),
                      grp = ifelse(donor_label %in% paste0("NPH", 1:6), "NPH", "PD"))])
stopifnot(!anyDuplicated(dmap$donor_label), nrow(dmap) == 17L)
cv <- fread(COV)
cv[, tier := as.character(tier)]
for (cc in COVS) cv[, (cc) := (get(cc) - mean(get(cc))) / sd(get(cc))]   # centred and scaled over all samples of the table

## long table of the donor-level scores of the 88 gene sets (score matrices are named by the subclass keys of the sample table)
KEY11 <- c("Oligos_MOL", "Astrocytes", "SST", "L2_3_CUX2", "L3_5_RORB", "L5_6_TLE4", "OPCs", "PV",
           "Microglia_homeostatic", "ID2", "VIP")            # the keys of K11
ll <- list()
for (i in seq_along(K11)) {
  m <- readRDS(file.path(OUT, "S06a", "gsva_scores", paste0(KEY11[i], ".rds")))
  m <- m[intersect(ids88, rownames(m)), , drop = FALSE]
  ll[[i]] <- data.table(pathway_id = rep(rownames(m), times = ncol(m)), tier = K11[i],
                        donor_label = rep(colnames(m), each = nrow(m)), score = as.numeric(m))
}
dat <- rbindlist(ll)
dat <- merge(dat, dmap, by = "donor_label")
if (length(COVS)) dat <- merge(dat, cv[, c("donor_label", "tier", COVS), with = FALSE], by = c("donor_label", "tier"))
stopifnot(!anyNA(dat$score), !anyNA(dat$grp))
if (length(COVS)) stopifnot(!anyNA(dat[, COVS, with = FALSE]))
dat[, tier := factor(tier, levels = K11)]
dat[, grp := factor(grp, levels = c("NPH", "PD"))]
pids <- ids88[ids88 %in% dat$pathway_id]
n_s <- uniqueN(paste(dat$donor_label, dat$tier))                            # donor x subclass samples of the fit
stopifnot(length(pids) == 88L, nrow(dat) == 88L * n_s, n_s == nrow(cv))
cat(sprintf("[%s] gene sets %d | rows %d | samples %d | covariates: %s\n", MODEL, length(pids), nrow(dat), n_s, paste(COVS, collapse = "+")))

fit_one <- function(pid, dat, COVS, K10) {
  suppressPackageStartupMessages({ library(data.table); library(lme4); library(lmerTest) })
  d <- dat[pathway_id == pid]
  d[, tier := droplevels(tier)]
  d[, cell := interaction(tier, grp, drop = TRUE, sep = "_")]
  f <- as.formula(paste("score ~ 0 + cell", if (length(COVS)) paste("+", paste(COVS, collapse = " + ")) else "", "+ (1 | donor_label)"))
  m <- lmer(f, data = d, REML = TRUE)
  lev <- levels(d$cell); p <- length(lev)
  keys <- levels(d$tier); Sp <- length(keys)
  unit <- function(k, g) as.numeric(lev == paste(k, g, sep = "_"))
  E <- t(vapply(keys, function(k) unit(k, "PD") - unit(k, "NPH"), numeric(p)))             # all subclasses
  E <- cbind(E, matrix(0, Sp, length(COVS)))                                                # zero weights for the covariate coefficients
  D <- (diag(1 + 1 / (Sp - 1), Sp) - matrix(1 / (Sp - 1), Sp, Sp)) %*% E                    # deviation vs the other Sp-1 subclasses
  V <- as.matrix(vcov(m)); b <- fixef(m)
  se_model <- sqrt(diag(E %*% V %*% t(E)))
  dev_df <- vapply(seq_len(Sp), function(j) as.data.frame(contest1D(m, D[j, ], ddf = "Kenward-Roger"))$df, numeric(1))
  show <- which(keys %in% K10); ns <- length(show)
  E9 <- E[show, , drop = FALSE]
  D9 <- (diag(1 + 1 / (ns - 1), ns) - matrix(1 / (ns - 1), ns, ns)) %*% E9                  # deviation vs the other nine qualifying subclasses
  eff <- rbindlist(lapply(seq_len(ns), function(j) {
    r <- as.data.frame(contest1D(m, E9[j, ], ddf = "Kenward-Roger"))
    data.frame(effect = r$Estimate, effect_se_KR = r$`Std. Error`, effect_df_KR = r$df, effect_t_KR = r$`t value`, effect_p_KR = r$`Pr(>|t|)`,
               effect_se_model = se_model[show][j], deviation_df_KR = dev_df[show][j], dev10 = as.numeric(D[show, , drop = FALSE][j, ] %*% b),
               dev9 = as.numeric(D9[j, ] %*% b))
  }))
  res <- cbind(data.table(pathway_id = pid, subclass = keys[show], n_obs = nrow(d), n_donors = uniqueN(d$donor_label),
                          theta = getME(m, "theta"), sigma = sigma(m), singular = isSingular(m)), eff)
  if (length(COVS)) res <- cbind(res, as.data.table(as.list(fixef(m)[COVS])))
  res
}

cl <- makeCluster(NW)
invisible(clusterEvalQ(cl, { data.table::setDTthreads(1L); suppressPackageStartupMessages({ library(data.table); library(lme4); library(lmerTest) }) }))
invisible(clusterExport(cl, c("dat", "COVS", "K10", "fit_one"), envir = environment()))
t0 <- Sys.time()
res <- parLapply(cl, pids, function(pid, dat, COVS, K10) {
  tryCatch(fit_one(pid, dat, COVS, K10), error = function(e) stop(sprintf("[%s] %s", pid, conditionMessage(e)), call. = FALSE))
}, dat = dat, COVS = COVS, K10 = K10)
stopCluster(cl)
out <- rbindlist(res, fill = TRUE)
stopifnot(nrow(out) == 880L)
out[, p_value := effect_p_KR]                                  # Kenward-Roger test of the effect itself (its own df)
out[, `:=`(padj_BH_880 = stats::p.adjust(p_value, "BH"), padj_KR_BH_880 = stats::p.adjust(effect_p_KR, "BH"))]
fwrite(out, file.path(OUT_DIR, sprintf("lmm88_%s.csv", MODEL)))
cat(sprintf("[%s] 88 gene sets x 10 subclasses in %.0f s | donors %d | singular fits %d | effects with BH-adjusted P < 0.05: %d of 880\n",
            MODEL, as.numeric(difftime(Sys.time(), t0, units = "secs")), out$n_donors[1], sum(out$singular), sum(out$padj_BH_880 < 0.05)))
