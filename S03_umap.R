# S03 -- UMAP of the annotated nuclei: the embedding carried forward (and, with --sweep, a parameter sweep)
# Supplementary Methods S3 (Fig. 1B, 1C; Supplementary Fig. 2).
# In : <afterqc.rds>, not part of this repository: Seurat object after quality control and annotation
#       with a reduction "harmony" of at least 30 dimensions
# Out: <out dir>/afterqc_umap.rds (object with the reduction umap_sweep); with --sweep also
#       <out dir>/sweep/emb_<combination>.rds (coordinates of every combination)
# Run: Rscript --vanilla R/S03_umap.R <afterqc.rds> <out dir> [--sweep [<workers>]]      (workers: default 4, at most 4)
# Packages: Seurat, uwot, parallel

suppressPackageStartupMessages({ library(Seurat); library(parallel) })

## ---- arguments ----
.args <- commandArgs(trailingOnly = TRUE)
if (length(.args) < 2L)
  stop("Usage: Rscript --vanilla R/S03_umap.R <afterqc.rds> <out dir> [--sweep [<workers>]]", call. = FALSE)
RDS_FILE  <- .args[1L]
OUTPUT_DIR <- .args[2L]
rest <- .args[-(1:2)]
SWEEP <- length(rest) >= 1L && rest[1L] == "--sweep"
WORKERS <- if (SWEEP && length(rest) >= 2L) suppressWarnings(as.integer(rest[2L])) else 4L
if (is.na(WORKERS)) WORKERS <- 4L
SWEEP_DIR <- file.path(OUTPUT_DIR, "sweep")                    # UMAP coordinates of the parameter combinations
dir.create(SWEEP_DIR, showWarnings = FALSE, recursive = TRUE)

HARMONY_DIMS_USED <- 30L          # Harmony dimensions kept as input of the sweep
WORKERS_CAP       <- 4L           # parameter combinations fitted in parallel (each UMAP single-threaded)
SEED_UWOT         <- 42L          # seed of every UMAP

## parameter combination carried forward
FINAL_DIMS     <- 20L
FINAL_NN       <- 30L
FINAL_MIN_DIST <- 0.4

## ---- parameter grid of the sweep ----
mk <- function(dims, md, nn, spread = 1, repulsion = 1) {
  list(dims = seq_len(dims), md = md, nn = nn, spread = spread,
       repulsion = repulsion,
       tag = sprintf("d1-%d-md%.1f-nn%02d-sp%.1f-rp%d", dims, md, nn,
                     spread, repulsion))
}

COMBOS <- local({
  out <- list()
  # 40 combinations: dims (20/30) x min_dist (0.1-0.5) x n_neighbors (15/30/50/80), default spread and repulsion
  for (d in c(20, 30)) {
    for (md in c(0.1, 0.2, 0.3, 0.4, 0.5)) {
      for (nn in c(15, 30, 50, 80)) {
        out[[length(out) + 1]] <- mk(d, md, nn)
      }
    }
  }
  # 12 combinations: spread (0.5/1/2) x repulsion (1/4) at two anchor combinations of the grid above
  anchors <- list(c(30, 0.3, 30), c(20, 0.3, 30))
  for (a in anchors) {
    for (sp in c(0.5, 1, 2)) {
      for (rp in c(1, 4)) {
        out[[length(out) + 1]] <- mk(a[1], a[2], a[3], spread = sp,
                                     repulsion = rp)
      }
    }
  }
  tags <- sapply(out, `[[`, "tag")     # the two anchor combinations are part of the grid above
  out[!duplicated(tags)]
})

## ---- one UMAP ----
run_umap <- function(X, nn, md, spread = 1, repulsion = 1) {
  set.seed(SEED_UWOT)
  uwot::umap(
    X = X, n_neighbors = nn, n_components = 2, metric = "cosine",
    init = "spectral", min_dist = md, spread = spread,
    learning_rate = 1, set_op_mix_ratio = 1, local_connectivity = 1,
    repulsion_strength = repulsion, negative_sample_rate = 5,
    n_threads = 1, n_sgd_threads = 1, seed = SEED_UWOT, verbose = FALSE)
}

obj <- readRDS(RDS_FILE)
stopifnot("harmony" %in% Reductions(obj), !anyDuplicated(colnames(obj)))
Xh <- Embeddings(obj, "harmony")
stopifnot(ncol(Xh) >= HARMONY_DIMS_USED, identical(rownames(Xh), colnames(obj)))

## ---- optional sweep: one UMAP per combination (an interrupted sweep is resumed) ----
if (SWEEP) {
  Xh <- Xh[, seq_len(HARMONY_DIMS_USED), drop = FALSE]
  n_cells <- nrow(Xh)
  emb_done <- function(p) {
    if (!file.exists(p) || file.info(p)$size <= 0) return(FALSE)
    e <- tryCatch(readRDS(p), error = function(err0) NULL)
    !is.null(e) && is.matrix(e) && nrow(e) == n_cells && ncol(e) == 2L
  }
  paths <- file.path(SWEEP_DIR, paste0("emb_", sapply(COMBOS, `[[`, "tag"), ".rds"))
  todo <- COMBOS[!vapply(paths, emb_done, logical(1))]
  if (length(todo)) {
    cl <- makeCluster(max(1L, min(WORKERS, WORKERS_CAP)))
    clusterEvalQ(cl, suppressPackageStartupMessages(library(uwot)))
    clusterExport(cl, c("run_umap", "Xh", "SWEEP_DIR"), envir = environment())
    parLapplyLB(cl, todo, function(cb) {
      emb <- run_umap(Xh[, cb$dims, drop = FALSE], cb$nn, cb$md, cb$spread, cb$repulsion)
      rownames(emb) <- rownames(Xh)
      saveRDS(emb, file.path(SWEEP_DIR, paste0("emb_", cb$tag, ".rds")))
    })
    stopCluster(cl)
  }
}

## ---- the combination carried forward, stored in the object ----
emb <- run_umap(Xh[, seq_len(FINAL_DIMS), drop = FALSE], FINAL_NN, FINAL_MIN_DIST)
rownames(emb) <- colnames(obj)
colnames(emb) <- c("UMAP_1", "UMAP_2")
obj[["umap_sweep"]] <- CreateDimReducObject(embeddings = emb, key = "UMAPSweep_", assay = DefaultAssay(obj))
saveRDS(obj, file.path(OUTPUT_DIR, "afterqc_umap.rds"))
cat(sprintf("UMAP of %d nuclei from Harmony dimensions 1-%d (%d neighbours, minimum distance %.1f) stored as reduction umap_sweep\n",
            ncol(obj), FINAL_DIMS, FINAL_NN, FINAL_MIN_DIST))
