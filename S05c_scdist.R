# S05c -- Transcriptional separation between PD and NPH donors per qualifying subclass (scDist)
# Supplementary Methods S5 (Fig. 2B; Supplementary Fig. 4).
# In : output/S03/annotated_matrix.h5ad (S03), data/pseudobulk/pseudobulk_sample_table.csv (R/S05_pseudobulk.R)
# Out: output/S05c/<model>/<key>_results.csv, output/S05c/<model>/<key>_pcs.csv,
#       output/S05c/<model>/scdist_summary.csv
# Run: Rscript --vanilla R/S05c_scdist.R output/S03/annotated_matrix.h5ad [--key <subclass key>] [--threads <n>] [--model fixed]
# Packages: data.table, Matrix, rhdf5, scDist

## ---- optional arguments: --key <subclass key> (default: all ten), --threads <n> (default: 8), --model fixed ----
args <- commandArgs(trailingOnly = TRUE)
get_arg_val <- function(key, default = "") {
  i <- match(key, args)
  if (!is.na(i) && length(args) >= i + 1L) args[i + 1L] else default
}
H5_ARG      <- args[1]
KEY_ARG     <- get_arg_val("--key", "")
THREADS_ARG <- suppressWarnings(as.integer(get_arg_val("--threads", "8")))
if (is.na(THREADS_ARG) || THREADS_ARG < 1L) THREADS_ARG <- 8L
FIXED_ONLY  <- "--model" %in% args && get_arg_val("--model") == "fixed"
if (is.na(H5_ARG) || !file.exists(H5_ARG)) stop("Usage: Rscript --vanilla R/S05c_scdist.R output/S03/annotated_matrix.h5ad [--key <subclass key>] [--threads <n>] [--model fixed]", call. = FALSE)

## ---- fixed number of threads (set before the packages are loaded) ----
for (v in c("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS", "TORCH_NUM_THREADS",
            "RCPP_PARALLEL_NUM_THREADS")) {
  do.call(Sys.setenv, stats::setNames(list(as.character(THREADS_ARG)), v))
}

source("R/00_setup.R")
suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
  library(rhdf5)
  library(scDist)
})

log_line <- function(...) cat(paste0(...), "\n", sep = "")

N_HVG    <- 2000L
D_PCS    <- 20L
CHUNK    <- 4e6
OUT_DIR  <- file.path(OUT, "S05c", if (FIXED_ONLY) "fixed_effects" else "donor_random_effects")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

H5 <- normalizePath(H5_ARG, mustWork = TRUE)
samples <- as.data.frame(pseudobulk_sample_table())

## ---- one subclass ----
scdist_one_key <- function(CELLTYPE_KEY) {
  SUBCLASS <- TIERS$subclass[TIERS$key == CELLTYPE_KEY]
  log_line("==== scDist | ", SUBCLASS, " (", CELLTYPE_KEY, ") | threads=", THREADS_ARG, " | seed=", SEED, " ====")

  samp_sub <- samples[samples$key == CELLTYPE_KEY, , drop = FALSE]
  donors_inc <- samp_sub[samp_sub$included, , drop = FALSE]

  n_pd_exp    <- sum(donors_inc$group == "PD")
  n_ct_exp    <- sum(donors_inc$group == "NPH")
  n_cells_exp <- as.integer(sum(donors_inc$n_nuclei))
  log_line("donors: PD=", n_pd_exp, " NPH=", n_ct_exp, " | nuclei=", n_cells_exp)
  if (n_pd_exp < MIN_PD || n_ct_exp < MIN_NPH) {
    log_line("  skipped: fewer than ", MIN_PD, " PD or ", MIN_NPH, " NPH donors")
    return(invisible(NULL))
  }

  ## ---- nuclei of the matrix: subclass, group and donor of every cell ----
  h5attrs <- rhdf5::h5readAttributes(H5, "obs")
  obs_bc  <- as.character(h5read(H5, file.path("obs", h5attrs$`_index`)))
  vattrs <- h5readAttributes(H5, "var")
  vnames <- as.character(h5read(H5, file.path("var", vattrs$`_index`)))
  N_GENE <- length(vnames)

  read_cat <- function(col) {
    cats <- as.character(h5read(H5, file.path("obs", col, "categories")))
    cod  <- as.integer(h5read(H5, file.path("obs", col, "codes")))
    cats[cod + 1L]
  }
  sub_final <- read_cat("subclass")
  grp       <- read_cat("group")            # PD / NPH
  donor     <- as.character(read_cat("donor_label"))

  is_mito <- startsWith(vnames, "MT-")

  ## ---- select the nuclei of the included donors and read their counts (CSR, in chunks) ----
  unit_key  <- paste(sub_final, donor, sep = "|")
  want_keys <- paste(SUBCLASS, donors_inc$donor_label, sep = "|")
  cellmask  <- unit_key %in% want_keys
  rows0     <- sort(which(cellmask)) - 1L   # 0-based ascending CSR row indices
  nrows     <- length(rows0)

  ptr <- as.numeric(h5read(H5, "X/indptr"))
  read_rows_raw <- function(r0) {
    lens <- ptr[r0 + 2L] - ptr[r0 + 1L]
    total <- sum(lens)
    data_all <- numeric(total)
    idx_all  <- integer(total)
    pos <- 1L; n <- length(r0); s <- 1L
    while (s <= n) {
      e <- s
      while (e < n && r0[e + 1L] == r0[e] + 1L) e <- e + 1L
      r <- s
      while (r <= e) {
        r2 <- r
        while (r2 < e && ptr[r0[r2] + 2L] - ptr[r0[r] + 1L] < CHUNK) r2 <- r2 + 1L
        lo <- as.integer(ptr[r0[r] + 1L] + 1L)
        hi <- as.integer(ptr[r0[r2] + 2L])
        kk <- hi - lo + 1L
        data_all[pos:(pos + kk - 1L)] <- h5read(H5, "X/data",    index = list(lo:hi))
        idx_all[pos:(pos + kk - 1L)]  <- h5read(H5, "X/indices", index = list(lo:hi))
        pos <- pos + kk
        r <- r2 + 1L
      }
      s <- e + 1L
    }
    list(lens = lens, x = data_all, j = idx_all)
  }

  raw <- read_rows_raw(rows0)
  lens  <- raw$lens
  ends  <- cumsum(lens)
  cs   <- cumsum(raw$x)
  rs   <- cs[ends]
  rs[-1L] <- rs[-1L] - cs[ends[-nrows]]
  v <- log1p(raw$x * rep(1e4 / rs, times = lens))

  j_all <- raw$j
  rm(raw, cs, ends, rs); invisible(gc(verbose = FALSE))
  ord <- order(j_all, method = "radix")
  j_sorted <- j_all[ord]; rm(j_all); invisible(gc(verbose = FALSE))
  v_sorted <- v[ord]; rm(v)
  row_sorted <- rep.int(seq_len(nrows) - 1L, times = lens)[ord]
  rm(ord, lens); invisible(gc(verbose = FALSE))

  g_brk   <- c(0L, which(diff(j_sorted) != 0L), length(j_sorted))
  g_start <- head(g_brk, -1L) + 1L
  g_len   <- diff(g_brk)
  g_id    <- j_sorted[g_start] + 1L   # 1-based gene indices with >= 1 non-zero entry

  csv   <- cumsum(v_sorted)
  g_sum <- csv[g_brk[-1L]]; g_sum[-1L] <- g_sum[-1L] - csv[g_brk[-length(g_brk)]]
  csv2  <- cumsum(v_sorted * v_sorted)
  g_sos <- csv2[g_brk[-1L]]; g_sos[-1L] <- g_sos[-1L] - csv2[g_brk[-length(g_brk)]]
  mu_full  <- double(N_GENE)
  var_full <- double(N_GENE)
  mu_full[g_id]  <- g_sum / nrows
  var_full[g_id] <- g_sos / nrows - mu_full[g_id]^2
  rm(j_sorted, g_brk, g_start, csv, g_sum, csv2, g_sos); invisible(gc(verbose = FALSE))

  ## ---- the 2,000 most variable genes (mitochondrial genes excluded) ----
  cand <- which(!is_mito)
  o    <- order(-var_full[cand], vnames[cand], method = "radix")
  hvg_idx   <- sort(cand[o[seq_len(N_HVG)]])
  rm(cand, o, mu_full, var_full); invisible(gc(verbose = FALSE))

  g_start2 <- c(0L, head(cumsum(g_len), -1L)) + 1L
  build_X_in <- function(sel_idx, drop_all_zero = TRUE) {
    if (drop_all_zero) sel_idx <- sel_idx[!is.na(match(sel_idx, g_id))]
    Y <- matrix(0, nrow = nrows, ncol = length(sel_idx))
    pos_sel <- match(sel_idx, g_id)
    for (jj in seq_along(sel_idx)) {
      st  <- g_start2[pos_sel[jj]]
      ln  <- g_len[pos_sel[jj]]
      rng <- st:(st + ln - 1L)
      Y[row_sorted[rng] + 1L, jj] <- v_sorted[rng]
    }
    colnames(Y) <- vnames[sel_idx]
    X_in <- t(Y)
    rm(Y); invisible(gc(verbose = FALSE))
    X_in
  }

  grp_sub   <- grp[cellmask]
  donor_sub <- donor[cellmask]
  cell_ids <- sprintf("%s_c%06d", SUBCLASS, seq_len(nrows))
  meta <- data.frame(
    group   = factor(grp_sub, levels = c("NPH", "PD")),
    sample  = factor(donor_sub),
    cluster = SUBCLASS,
    row.names = cell_ids,
    stringsAsFactors = FALSE
  )

  X_in <- build_X_in(hvg_idx, drop_all_zero = FALSE)
  ng <- nrow(X_in)
  log_line("  fitting (genes=", ng, ", nuclei=", nrows, ")")
  t_sc0 <- proc.time()
  set.seed(SEED)
  fit <- if (FIXED_ONLY) {
    scDist::scDist(X_in, meta, fixed.effects = "group", clusters = "cluster", d = D_PCS)
  } else {
    scDist::scDist(X_in, meta, fixed.effects = "group", random.effects = "sample", clusters = "cluster", d = D_PCS)
  }
  r  <- fit$results
  vv <- fit$vals[[SUBCLASS]]

  dist_val <- as.numeric(r[["Dist."]])
  ci_lo    <- as.numeric(r[["95% CI (low)"]])
  ci_hi    <- as.numeric(r[["95% CI (upper)"]])
  p_val    <- as.numeric(r[["p.val"]])

  out_df <- data.frame(
    subclass    = SUBCLASS,
    key         = CELLTYPE_KEY,
    tier_order  = match(CELLTYPE_KEY, TIERS$key),
    model       = if (FIXED_ONLY) "~ group" else "~ group + (1 | sample)",
    distance    = dist_val,
    ci_low      = ci_lo,
    ci_high     = ci_hi,
    p_val       = p_val,
    W           = as.numeric(vv$W),
    df_min      = as.numeric(min(vv$dfs)),
    df_median   = as.numeric(stats::median(vv$dfs)),
    p_max       = as.numeric(vv$p.max),
    n_pd        = as.integer(n_pd_exp),
    n_ct        = as.integer(n_ct_exp),
    n_cells     = as.integer(nrows),
    n_genes     = as.integer(ng),
    runtime_min = unname((proc.time() - t_sc0)["elapsed"] / 60),
    seed        = as.integer(SEED),
    stringsAsFactors = FALSE
  )
  pc_df <- data.frame(
    subclass = SUBCLASS,
    key      = CELLTYPE_KEY,
    pc       = seq_along(vv$beta),
    beta     = as.numeric(vv$beta),
    beta_sd  = as.numeric(vv$beta_sd),
    t        = as.numeric(vv$beta / vv$beta_sd),
    df       = as.numeric(vv$dfs),
    stringsAsFactors = FALSE
  )
  log_line("  done: D=", sprintf("%.4f", dist_val), " CI=[", sprintf("%.4f", ci_lo), ", ",
           sprintf("%.4f", ci_hi), "] p=", sprintf("%.3g", p_val))

  rownames(out_df) <- NULL
  data.table::fwrite(out_df, file.path(OUT_DIR, paste0(CELLTYPE_KEY, "_results.csv")))
  rownames(pc_df) <- NULL
  data.table::fwrite(pc_df, file.path(OUT_DIR, paste0(CELLTYPE_KEY, "_pcs.csv")))
  invisible(NULL)
}

run_keys <- if (nzchar(KEY_ARG)) KEY_ARG else TIERS$key
invisible(lapply(run_keys, scdist_one_key))

## ---- all fitted subclasses: Benjamini-Hochberg across the ten qualifying subclasses ----
files <- list.files(OUT_DIR, pattern = "_results\\.csv$", full.names = TRUE)
summary <- rbindlist(lapply(files, fread))
summary[, fdr := stats::p.adjust(p_val, method = "BH")]
setorder(summary, tier_order)
data.table::fwrite(summary, file.path(OUT_DIR, "scdist_summary.csv"))
print(summary[, .(subclass, n_pd, n_ct, n_cells, distance, ci_low, ci_high, p_val, fdr)])
