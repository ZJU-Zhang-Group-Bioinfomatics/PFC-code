# S02a -- Per-sample quality-control metrics of the raw 10x libraries
# Supplementary Methods S2 (Supplementary Fig. 1).
# In : <raw_10x_dir>, not part of this repository: Cell Ranger output with one sub-folder per library,
#       named by donor label and holding filtered_feature_bc_matrix/ or filtered_feature_bc_matrix.h5
#       (and, if present, raw_feature_bc_matrix.h5)
# Out: <out dir>/qc_per_cell.csv.gz (one row per barcode), <out dir>/qc_summary.csv (one row per library)
# Run: Rscript --vanilla R/S02a_qc_metrics.R <raw_10x_dir> [<out dir>]      (default out dir: output/S02a)
# Packages: Seurat, Matrix; diptest (optional, for the dip test)

suppressPackageStartupMessages({library(Seurat); library(Matrix)})
set.seed(1)

## ---- arguments ----
.args <- commandArgs(trailingOnly = TRUE)
if (length(.args) < 1L || length(.args) > 2L)
  stop("Usage: Rscript --vanilla R/S02a_qc_metrics.R <raw_10x_dir> [<out dir>]", call. = FALSE)
IN  <- .args[1L]
OUT <- if (length(.args) >= 2L) .args[2L] else "output/S02a"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

## one sub-folder of the input folder per library, named by donor label
SAMPLES <- sort(basename(list.dirs(IN, recursive = FALSE)), method = "radix")
GROUP   <- setNames(ifelse(startsWith(SAMPLES, "PD"), "PD", "Control"), SAMPLES)

read_mat <- function(s) {
  d <- file.path(IN, s)
  if (dir.exists(file.path(d, "filtered_feature_bc_matrix"))) {
    m <- Read10X(file.path(d, "filtered_feature_bc_matrix"))
  } else if (file.exists(file.path(d, "filtered_feature_bc_matrix.h5"))) {
    m <- Read10X_h5(file.path(d, "filtered_feature_bc_matrix.h5"))
  } else return(NULL)
  if (is.list(m)) m <- m$`Gene Expression`
  m
}

# gene classification
mt_p  <- "^MT-"
ribo_p <- "^RP[SL]\\d|^RPLP\\d|^MRP[SL]\\d"
hb_p <- "^HB[ABDEGQM][A-Z0-9]*$|^HBM$|^ALAS2$|^AHSP$"

per_cell_list <- list(); summary_rows <- list()

for (s in SAMPLES) {
  m <- read_mat(s)
  if (is.null(m)) { cat("  !! no matrix\n"); next }
  gn <- rownames(m)
  is_mt <- grepl(mt_p, gn); is_ribo <- grepl(ribo_p, gn); is_hb <- grepl(hb_p, gn)
  nC <- Matrix::colSums(m); nF <- Matrix::colSums(m > 0)
  pct <- function(sel) if (sum(sel) == 0) rep(0, ncol(m)) else 100 * Matrix::colSums(m[sel, , drop=FALSE]) / pmax(nC, 1)
  df <- data.frame(sample = s, group = GROUP[[s]], barcode = colnames(m),
                   nCount = as.numeric(nC), nFeature = as.numeric(nF),
                   pct_mt = as.numeric(pct(is_mt)), pct_ribo = as.numeric(pct(is_ribo)), pct_hb = as.numeric(pct(is_hb)),
                   stringsAsFactors = FALSE)
  per_cell_list[[s]] <- df

  # ---- bimodality diagnostics: find the valley on the log10(nFeature) density ----
  lf <- log10(df$nFeature[df$nFeature > 0])
  dens <- density(lf, n = 512)
  y <- dens$y; x <- dens$x
  peak_i <- which.max(y)
  loc_max <- which(diff(sign(diff(y))) == -1) + 1
  loc_max <- loc_max[y[loc_max] > 0.15 * max(y)]
  loc_min <- which(diff(sign(diff(y))) == 1) + 1
  valley <- NA; valley_x <- NA
  if (length(loc_max) >= 2) {
    two <- loc_max[order(y[loc_max], decreasing = TRUE)[1:2]]
    seg <- loc_min[loc_min > min(two) & loc_min < max(two)]
    if (length(seg)) { valley <- y[seg][which.min(y[seg])]; valley_x <- x[seg][which.min(y[seg])] }
  }
  frac_below_valley <- if (!is.na(valley_x)) mean(lf < valley_x) else NA

  # simple bimodality: DIP test (if available)
  dip_p <- NA
  if (requireNamespace("diptest", quietly = TRUE)) dip_p <- diptest::dip.test(lf)$p.value

  summary_rows[[s]] <- data.frame(
    sample = s, group = GROUP[[s]], n_cells = ncol(m), n_genes = nrow(m),
    median_nCount = median(df$nCount), median_nFeature = median(df$nFeature),
    pct_mt_median = median(df$pct_mt), pct_ribo_median = median(df$pct_ribo),
    frac_nFeature_lt500 = mean(df$nFeature < 500), frac_nFeature_lt800 = mean(df$nFeature < 800),
    frac_mt_gt5 = mean(df$pct_mt > 5), frac_mt_gt1 = mean(df$pct_mt > 1),
    has_raw_h5 = file.exists(file.path(IN, s, "raw_feature_bc_matrix.h5")),
    n_local_peaks = length(loc_max), valley_log10nFeature = valley_x,
    frac_below_valley = frac_below_valley, dip_pvalue = dip_p
  )
}

pc <- do.call(rbind, per_cell_list)
sm <- do.call(rbind, summary_rows)
utils::write.csv(pc, gzfile(file.path(OUT, "qc_per_cell.csv.gz")), row.names = FALSE)
utils::write.csv(sm, file.path(OUT, "qc_summary.csv"), row.names = FALSE)
cat("libraries:", length(summary_rows), "| nuclei (barcodes):", nrow(pc), "\n")
