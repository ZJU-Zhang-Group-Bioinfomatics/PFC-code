# S06e -- Neuron-restricted deviation contrast of the mixed model, with Kenward-Roger test
# Supplementary Methods S6 (Fig. 3C).
# In : output/S06a/gsva_scores_per_donor_display20.csv (S06a)
# Out: <out csv>   one row per gene set x neuronal subclass
# Run: Rscript --vanilla R/S06e_deviation_neuron_restricted.R <scores csv> <out csv>
# Packages: data.table, lme4, lmerTest

suppressPackageStartupMessages({ library(data.table); library(lme4); library(lmerTest) })
a <- commandArgs(trailingOnly = TRUE)
if (length(a) != 2L) stop("usage: Rscript --vanilla R/S06e_deviation_neuron_restricted.R <scores csv> <out csv>", call. = FALSE)
SCORES <- a[1]; OUT_CSV <- a[2]; dir.create(dirname(OUT_CSV), showWarnings = FALSE, recursive = TRUE)
K10 <- c("Oligos-MOL", "Astrocytes", "SST", "L2/3-CUX2", "L3-5-RORB", "OPCs", "PV", "Microglia-homeostatic", "ID2", "VIP")
NEU6 <- c("SST", "L2/3-CUX2", "L3-5-RORB", "PV", "ID2", "VIP")
s0 <- fread(SCORES); s0 <- s0[tested == 1]
s0[, tier := factor(tier, levels = c(K10, "L5/6-TLE4"))]
pids <- sort(unique(s0$gene_set))
fit_dev <- function(d, ref_set) {
  d <- copy(d); d[, tier := droplevels(tier)]
  d[, grp := factor(ifelse(group == "PD", "PD", "NPH"), levels = c("NPH", "PD"))]
  d[, cell := interaction(tier, grp, drop = TRUE, sep = "_")]
  lev <- levels(d$cell); p <- length(lev)
  unit <- function(k, g) as.numeric(lev == paste(k, g, sep = "_"))
  show <- ref_set; ns <- length(show)
  E <- t(vapply(show, function(k) unit(k, "PD") - unit(k, "NPH"), numeric(p)))
  D <- (diag(1 + 1 / (ns - 1), ns) - matrix(1 / (ns - 1), ns, ns)) %*% E
  m <- lmer(score ~ 0 + cell + (1 | donor_label), data = d, REML = TRUE)
  b <- fixef(m)
  r <- rbindlist(lapply(seq_len(ns), function(j) { x <- as.data.frame(contest1D(m, D[j, ], ddf = "Kenward-Roger"))
    data.frame(se = x$`Std. Error`, df = x$df, t = x$`t value`, p = x$`Pr(>|t|)`) }))
  data.table(subclass = show, n_donors_subclass = uniqueN(d[tier %in% show]$donor_label), effect = as.numeric(E %*% b), dev = as.numeric(D %*% b),
             dev_se = r$se, dev_df_KR = r$df, dev_t = r$t, dev_p_KR = r$p, singular = isSingular(m))
}
res <- rbindlist(lapply(pids, function(pid) fit_dev(s0[gene_set == pid], NEU6)[, pathway_id := pid]))
setcolorder(res, c("pathway_id", "subclass"))
fwrite(res, OUT_CSV)
cat(sprintf("%d gene sets x %d neuronal subclasses | singular fits: %d | deviation with Kenward-Roger P < 0.05: %d of %d\n",
            length(pids), length(NEU6), sum(res$singular), sum(res$dev_p_KR < 0.05), nrow(res)))
