# S06d -- Exact permutation of the donor diagnosis labels for the deviation contrast, model refitted
# Supplementary Methods S6 (Fig. 3B; Supplementary Table 4C).
# In : output/S06a/gsva_scores_per_donor_display20.csv (S06a)
# Out: <out dir>/perm_dev9_full__<gene set>.csv   rows = assignments, one column per qualifying subclass
# Run: Rscript --vanilla R/S06d_deviation_permutation.R <scores csv> <out dir> <n workers>
# Packages: data.table, lme4, parallel

suppressPackageStartupMessages({ library(data.table); library(parallel) })
K10 <- c("Oligos-MOL", "Astrocytes", "SST", "L2/3-CUX2", "L3-5-RORB", "OPCs", "PV", "Microglia-homeostatic", "ID2", "VIP")

## ---- worker function (one gene set): refit the mixed model for every assignment; deviation from the other nine ----
perm_one <- function(pid) {
  suppressPackageStartupMessages({ library(data.table); library(lme4) })
  s <- fread(SCORES); s <- s[tested == 1 & gene_set == pid]
  s[, tier := factor(tier, levels = c(K10, "L5/6-TLE4"))]
  d <- s[, .(score, donor_label, tier)]
  donors <- sort(unique(d$donor_label)); nd <- length(donors)
  n_nph <- length(unique(s[group != "PD"]$donor_label))
  asg <- combn(nd, n_nph)
  nasg <- ncol(asg)
  out <- matrix(NA_real_, nasg, length(K10), dimnames = list(NULL, K10))
  did <- match(d$donor_label, donors)
  nsing <- 0L
  for (j in seq_len(nasg)) {
    d[, grp := ifelse(did %in% asg[, j], "NPH", "PD")]
    d[, cell := interaction(tier, grp, drop = TRUE, sep = "_")]
    lev <- levels(d$cell); p <- length(lev)
    unit <- function(k, g) as.numeric(lev == paste(k, g, sep = "_"))
    show <- K10[K10 %in% levels(droplevels(d$tier))]; ns <- length(show)
    E <- t(vapply(show, function(k) unit(k, "PD") - unit(k, "NPH"), numeric(p)))
    D9 <- (diag(1 + 1 / (ns - 1), ns) - matrix(1 / (ns - 1), ns, ns)) %*% E
    m <- lmer(score ~ 0 + cell + (1 | donor_label), data = d, REML = TRUE)
    nsing <- nsing + isSingular(m)
    out[j, ] <- as.numeric(D9 %*% fixef(m))
    if (j %% 1000L == 0L) { cat(sprintf("[%s] %d / %d\n", pid, j, nasg)); flush.console() }
  }
  list(pid = pid, n_nph = n_nph, donors = donors, n_singular = nsing, dev = out)
}

## ---- driver: runs when the file is executed as a script, not when a cluster worker sources it ----
if (!exists("WORKER_MODE") || !isTRUE(WORKER_MODE)) {
  a <- commandArgs(trailingOnly = TRUE)
  if (length(a) != 3L) stop("usage: Rscript --vanilla R/S06d_deviation_permutation.R <scores csv> <out dir> <n workers>", call. = FALSE)
  SCORES <- a[1]; OUT_DIR <- a[2]; NW <- as.integer(a[3])
  SELF <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[[1]]), winslash = "/")
  dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
  pids <- sort(unique(fread(SCORES, select = "gene_set")$gene_set))
  cl <- makeCluster(NW)
  invisible(clusterExport(cl, c("SCORES", "K10", "SELF"), envir = environment()))
  invisible(clusterEvalQ(cl, { WORKER_MODE <- TRUE; data.table::setDTthreads(1L); source(SELF) }))
  t0 <- Sys.time()
  res <- parLapply(cl, pids, perm_one)
  stopCluster(cl)
  for (r in res) {
    fn <- file.path(OUT_DIR, sprintf("perm_dev9_full__%s.csv", gsub("[^A-Za-z0-9_]+", "_", r$pid)))
    fwrite(data.table(assign = seq_len(nrow(r$dev)), as.data.table(r$dev)), fn)
    cat(sprintf("%-60s assignments %5d  n_nph %d  donors %d  singular fits %d\n", r$pid, nrow(r$dev), r$n_nph, length(r$donors), r$n_singular))
  }
  cat(sprintf("all %d gene sets done in %s\n", length(pids), format(Sys.time() - t0, digits = 2)))
}
