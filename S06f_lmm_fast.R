# S06f -- Exact REML for the mixed model of Fig. 3B with fast refits: covariate models and donor omissions
# Supplementary Methods S6 (Fig. 3B; Supplementary Fig. 9A-C).
# In : output/S06a/gsva_scores_per_donor_display20.csv (S06a), output/S06f/sample_covariates.csv
#       (R/S06f_build_covariates.R; not read for the model base)
# Out: <out dir>/perm_long__<model>__<none|loo|lto>.csv   one row per refit x gene set x subclass (effect, dev9, permutation P, numbers of extreme
#       and of assignments, n_degenerate, lam, sigma2, singular fits, adjusted P within the gene set and across the 200 cells)
# Run: Rscript --vanilla R/S06f_lmm_fast.R <scores csv> <covariates csv> <base|mt_samp> <none|loo|lto> <out dir> <workers>
#       none: all donors; loo: each donor left out in turn; lto: every pair of donors left out
# Packages: data.table, parallel

source("R/00_setup.R")
suppressPackageStartupMessages({ library(data.table); library(parallel) })
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 6L || !args[3] %in% c("base", "mt_samp") || !args[4] %in% c("none", "loo", "lto"))
  stop("Usage: Rscript --vanilla R/S06f_lmm_fast.R <scores csv> <covariates csv> <base|mt_samp> <none|loo|lto> <out dir> <workers>", call. = FALSE)
scores_csv <- args[1]; cov_csv <- args[2]; MODEL <- args[3]; LEAVE <- args[4]; out_dir <- args[5]; NW <- as.integer(args[6])
COVS <- switch(MODEL, base = character(0), mt_samp = "pct_mt_pb")     # mitochondrial counts as a fraction of the sample's counts
K11 <- c("Oligos-MOL", "Astrocytes", "SST", "L2/3-CUX2", "L3-5-RORB", "L5/6-TLE4", "OPCs", "PV",
         "Microglia-homeostatic", "ID2", "VIP")
K10 <- setdiff(K11, "L5/6-TLE4")                                     # the ten qualifying subclasses
EPS <- 1e-12
THETA_LO <- -20; THETA_HI <- 8; N_GRID <- 15L
CHUNK <- 400L                                                        # assignments per cluster job

out_file <- file.path(out_dir, sprintf("perm_long__%s__%s.csv", MODEL, LEAVE))
if (file.exists(out_file)) { cat("exists, skipped:", out_file, "\n"); quit(save = "no") }
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

## ---- observations: the tested units; covariates centred and scaled over all samples of the covariate table ----
s <- fread(scores_csv)[tested == 1L]
stopifnot(all(s$tier %in% K11), !anyDuplicated(s[, .(gene_set, donor_label, tier)]))
if (length(COVS)) {
  cv <- fread(cov_csv)
  stopifnot(!anyDuplicated(cv[, .(donor_label, tier)]))
  for (v in COVS) {
    z <- (cv[[v]] - mean(cv[[v]])) / sd(cv[[v]])
    s[[v]] <- z[match(paste(s$donor_label, s$tier), paste(cv$donor_label, cv$tier))]
    stopifnot(!anyNA(s[[v]]))
  }
}
pids <- sort(unique(s$gene_set), method = "radix")
donors <- sort(unique(s$donor_label), method = "radix")

## ---- one table per set of gene sets that share their samples: rows = samples, columns = gene sets ----
build_group <- function(g) {
  g <- sort(g, method = "radix")
  d <- s[gene_set %in% g]
  setorder(d, gene_set, donor_label, tier)
  n <- nrow(d) / length(g)
  stopifnot(n == round(n), !anyDuplicated(d[seq_len(n), .(donor_label, tier)]))
  g_donors <- sort(unique(d$donor_label), method = "radix")
  ti <- match(d$tier, K11) - 1L
  di <- match(d$donor_label, g_donors) - 1L
  tiers <- K11[sort(unique(ti)) + 1L]                                # subclasses present, in the order of K11
  list(pids = g, donors = g_donors, ti = ti[seq_len(n)], di = di[seq_len(n)], tiers = tiers,
       show = which(tiers %in% K10) - 1L,                            # the qualifying subclasses: positions in tiers
       Y = matrix(d$score, nrow = n),                                # samples x gene sets
       C = if (length(COVS)) as.matrix(d[seq_len(n), ..COVS]) else matrix(0, n, 0L))
}
signature <- s[, .(sig = paste(sort(paste(donor_label, tier, sep = "\r")), collapse = "\n")), by = gene_set]
GROUPS <- lapply(split(signature$gene_set, signature$sig), build_group)
stopifnot(all(vapply(GROUPS, function(G) identical(G$tiers[G$show + 1L], K10), logical(1))))

## ---- worker: the observed fit and the fits of a block of label assignments, for the gene sets of one group ----
run_chunk <- function(job) {
  G <- GROUPS[[job$group]]
  keep <- !(G$donors %in% job$leave)
  g_donors <- G$donors[keep]; D <- length(g_donors)
  rows <- which(keep[G$di + 1L])
  ti <- G$ti[rows]; di <- match(G$donors[G$di + 1L][rows], g_donors) - 1L
  nt <- length(G$tiers); nc <- ncol(G$C); Gs <- length(G$pids)
  Y <- G$Y[rows, , drop = FALSE]; C <- G$C[rows, , drop = FALSE]; N <- length(rows)
  nd <- as.numeric(table(factor(di, levels = seq_len(D) - 1L)))                      # samples per donor
  n_td <- matrix(as.numeric(table(factor(ti, levels = seq_len(nt) - 1L), factor(di, levels = seq_len(D) - 1L))), nt, D)
  Tm <- matrix(0, N, nt); Tm[cbind(seq_len(N), ti + 1L)] <- 1
  Zm <- matrix(0, N, D); Zm[cbind(seq_len(N), di + 1L)] <- 1
  Ty <- lapply(seq_len(Gs), function(j) crossprod(Tm, Y[, j] * Zm))                  # subclass sums of the scores, per donor
  S_td <- lapply(seq_len(nc), function(v) crossprod(Tm, C[, v] * Zm))                # subclass sums of a covariate, per donor
  CtC <- crossprod(C); CZt <- crossprod(C, Zm); Zty <- crossprod(Zm, Y); Cty <- crossprod(C, Y)
  yty <- colSums(Y * Y)
  sums_by <- function(m, idx, lab) vapply(m, function(x) as.numeric(x[idx, , drop = FALSE] %*% lab), numeric(length(idx)))   # table rows x tables

  fit_all <- function(mask) {                                    # mask: the donors that carry the NPH label
    pd <- as.numeric(!mask); np <- as.numeric(mask)
    n_pd <- as.vector(n_td %*% pd); n_np <- as.vector(n_td %*% np)                  # samples per subclass and label
    kp <- which(n_pd > 0); kn <- which(n_np > 0); n1 <- length(kp); n2 <- length(kn)   # non-empty cells only (lme4 drops aliased columns)
    pos <- cbind(match(G$show, kp - 1L), n1 + match(G$show, kn - 1L))               # their columns; NA where a cell is empty
    Bp <- if (nc) sums_by(S_td, kp, pd) else matrix(0, n1, 0); Bn <- if (nc) sums_by(S_td, kn, np) else matrix(0, n2, 0)
    XtX <- rbind(cbind(diag(n_pd[kp], n1), matrix(0, n1, n2), Bp), cbind(matrix(0, n2, n1), diag(n_np[kn], n2), Bn),
                 cbind(t(Bp), t(Bn), CtC))
    XtZ <- rbind(n_td[kp, , drop = FALSE] * rep(pd, each = n1), n_td[kn, , drop = FALSE] * rep(np, each = n2), CZt)
    Xty <- rbind(sums_by(Ty, kp, pd), sums_by(Ty, kn, np), Cty)                     # design columns x gene sets
    cmat <- matrix(seq_len(D), n1 + n2 + nc, D, byrow = TRUE)
    Np <- N - (n1 + n2 + nc)
    chol_at <- function(theta) {
      lam <- exp(theta); w <- lam / (1 + lam * nd); Pw <- XtZ * w[cmat]
      list(R = chol(XtX - tcrossprod(Pw, XtZ)), Pw = Pw, lam = lam, w = w)
    }
    rss_of <- function(Cm, Bm, w) yty - colSums(Zty * Zty * w) - colSums(Cm * Bm)     # y'W^-1y - c'beta, per column
    rss_one <- function(j, cv, beta, w) yty[j] - sum(Zty[, j]^2 * w) - sum(cv * beta)
    th <- seq(THETA_LO, THETA_HI, length.out = N_GRID)
    grid <- vapply(th, function(theta) {                                           # -2 l_R of every gene set on the grid
      h <- chol_at(theta); Cm <- Xty - h$Pw %*% Zty
      Np * log(rss_of(Cm, backsolve(h$R, backsolve(h$R, Cm, transpose = TRUE)), h$w) / Np) +
        sum(log1p(h$lam * nd)) + 2 * sum(log(diag(h$R)))
    }, numeric(Gs))
    crit <- function(t, j) {                                                       # -2 l_R of gene set j
      h <- chol_at(t); cv <- Xty[, j] - as.vector(h$Pw %*% Zty[, j])
      Np * log(rss_one(j, cv, backsolve(h$R, backsolve(h$R, cv, transpose = TRUE)), h$w) / Np) +
        sum(log1p(h$lam * nd)) + 2 * sum(log(diag(h$R)))
    }
    theta <- rep(NA_real_, Gs); singular <- rep(FALSE, Gs)
    for (j in seq_len(Gs)) {                                      # Brent refinement around the best grid point
      k <- which.min(grid[j, ])
      if (k == 1L) { theta[j] <- THETA_LO; singular[j] <- TRUE; next }           # the optimum is the lower bound of the grid
      theta[j] <- optimize(function(t) crit(t, j), c(th[max(k - 1L, 1L)], th[min(k + 1L, N_GRID)]), tol = 1e-8)$minimum
    }
    effect <- dev <- matrix(NA_real_, Gs, length(G$show)); lam <- sigma2 <- rep(NA_real_, Gs)
    for (j in seq_len(Gs)) {
      h <- chol_at(theta[j]); cv <- Xty[, j] - as.vector(h$Pw %*% Zty[, j])
      beta <- backsolve(h$R, backsolve(h$R, cv, transpose = TRUE))
      lam[j] <- h$lam; sigma2[j] <- rss_one(j, cv, beta, h$w) / Np
      if (!anyNA(pos)) effect[j, ] <- beta[pos[, 1]] - beta[pos[, 2]]              # PD minus NPH per qualifying subclass
      e <- effect[j, ]; dev[j, ] <- e - (sum(e) - e) / (length(e) - 1)             # minus the mean of the other nine
    }
    list(effect = effect, dev = dev, lam = lam, sigma2 = sigma2, singular = singular, degenerate = anyNA(pos))
  }
  obs <- fit_all(startsWith(g_donors, "NPH"))
  asg <- combn(D, sum(startsWith(g_donors, "NPH")))[, job$a0:job$a1, drop = FALSE]
  devs <- array(NA_real_, c(ncol(asg), length(G$show), Gs)); n_sing <- integer(Gs); n_deg <- integer(Gs)
  for (a in seq_len(ncol(asg))) {
    f <- fit_all(seq_len(D) %in% asg[, a])
    n_sing <- n_sing + f$singular; n_deg <- n_deg + f$degenerate
    if (!f$degenerate) devs[a, , ] <- t(f$dev)
  }
  list(li = job$li, group = job$group, a0 = job$a0, a1 = job$a1, devs = devs, n_sing = n_sing, n_deg = n_deg, obs = obs)
}

## ---- cluster jobs: every leave-out set x block of assignments ----
leaves <- switch(LEAVE, none = list(character(0)), loo = as.list(donors), lto = split(combn(donors, 2), col(combn(donors, 2))))
n_assign <- vapply(leaves, function(l) { lk <- setdiff(donors, l); choose(length(lk), sum(startsWith(lk, "NPH"))) }, numeric(1))
jobs <- rbindlist(lapply(seq_along(GROUPS), function(g)
  rbindlist(lapply(seq_along(leaves), function(li) data.table(li = li, group = g, a0 = seq(1L, n_assign[li], by = CHUNK))))))
jobs[, a1 := pmin(a0 + CHUNK - 1L, n_assign[li])]
job_list <- lapply(seq_len(nrow(jobs)), function(i) list(li = jobs$li[i], group = jobs$group[i], a0 = jobs$a0[i], a1 = jobs$a1[i],
                                                         leave = leaves[[jobs$li[i]]]))
t0 <- Sys.time()
cl <- makeCluster(NW)
invisible(clusterExport(cl, c("GROUPS", "run_chunk", "THETA_LO", "THETA_HI", "N_GRID"), envir = environment()))
res <- parLapplyLB(cl, job_list, function(job) tryCatch(run_chunk(job), error = function(e)
  stop(sprintf("leave-out set '%s', assignments %d-%d: %s", paste(job$leave, collapse = "|"), job$a0, job$a1, conditionMessage(e)), call. = FALSE)))
stopCluster(cl)
cat(sprintf("[%s/%s] %d refits x %d gene sets (%d assignments in %d cluster jobs) in %.0f s\n", MODEL, LEAVE, length(leaves), length(pids),
            sum(n_assign) * length(GROUPS), length(job_list), as.numeric(difftime(Sys.time(), t0, units = "secs"))))

## ---- long table: one row per refit x gene set x qualifying subclass ----
rows <- rbindlist(lapply(seq_along(leaves), function(li) rbindlist(lapply(seq_along(GROUPS), function(g) {
  G <- GROUPS[[g]]
  parts <- Filter(function(r) r$li == li && r$group == g, res)
  obs <- parts[[1]]$obs
  devs <- array(NA_real_, c(n_assign[li], length(G$show), length(G$pids)))
  for (r in parts) devs[r$a0:r$a1, , ] <- r$devs
  rbindlist(lapply(seq_along(G$pids), function(j) {
    dp <- t(devs[, , j]); ok <- !is.na(dp)                                          # subclass x assignment
    extreme <- sweep(abs(dp), 1, abs(obs$dev[j, ]), "-") >= -EPS & ok               # at least as extreme as the observed deviation
    data.table(refit = li, leave_out = paste(leaves[[li]], collapse = "|"), pathway_id = G$pids[j], subclass = K10,
               effect = obs$effect[j, ], dev = obs$dev[j, ], p_perm = (1 + rowSums(extreme)) / (rowSums(ok) + 1),
               n_extreme = rowSums(extreme), n_assignments = rowSums(ok),
               n_degenerate = sum(vapply(parts, function(r) r$n_deg[j], numeric(1))),
               min_gap = vapply(seq_along(G$show), function(i) if (any(ok[i, ])) min(abs(abs(dp[i, ok[i, ]]) - abs(obs$dev[j, i]))) else NA_real_, numeric(1)),
               lam = obs$lam[j], sigma2 = obs$sigma2[j], obs_singular = obs$singular[j], n_singular = sum(vapply(parts, function(r) r$n_sing[j], numeric(1))))
  }))
}))))
setorder(rows, refit, pathway_id)                                 # refits in turn, gene sets from a to z
rows[, refit := NULL]
stopifnot(nrow(rows) == length(leaves) * 20L * 10L, !anyNA(rows$p_perm))
rows[, padj_within_pathway := p.adjust(p_perm, "BH"), by = .(leave_out, pathway_id)]
rows[, q_across_200 := p.adjust(p_perm, "BH"), by = leave_out]
fwrite(rows, out_file)
cat(sprintf("refits: %d | degenerate assignments total: %d | singular fits (observed models): %d\n", uniqueN(rows$leave_out),
            sum(rows[!duplicated(paste(leave_out, pathway_id))]$n_degenerate), rows[!duplicated(leave_out), sum(obs_singular)]))
