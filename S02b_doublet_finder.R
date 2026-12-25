# S02b -- Doublet detection per donor with DoubletFinder on the CellBender-corrected counts
# Supplementary Methods S2 (Supplementary Fig. 1).
# In : <cellbender_counts_dir>, not part of this repository: one folder per donor holding the 10x-format
#       matrix (barcodes.tsv.gz, features.tsv.gz, matrix.mtx.gz) of the CellBender-corrected counts of the
#       nuclei that passed the expression thresholds (400-6,000 detected genes, more than 500 UMIs, less
#       than 5% mitochondrial UMIs) and meta.csv, which gives the cell key of every barcode (column cell)
# Out: <out dir>/<donor>_doublets.csv (cell, pANN, classification), <out dir>/doublet_summary.csv
# Run: Rscript --vanilla R/S02b_doublet_finder.R --all <cellbender_counts_dir> <out dir>
# Packages: Seurat, DoubletFinder, fields, KernSmooth

## ---- fixed number of BLAS threads (set before the packages are loaded) ----
for (v in c("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "VECLIB_MAXIMUM_THREADS", "RCPP_PARALLEL_NUM_THREADS")) {
  do.call(Sys.setenv, stats::setNames(list("4"), v))
}
suppressPackageStartupMessages({library(Seurat); library(Matrix); library(DoubletFinder); library(fields); library(KernSmooth)})

## ---- DoubletFinder functions: paramSweep_v3() and doubletFinder_v3() with counts read through the
## ---- Seurat 5 layer interface; find.pK, summarizeSweep and modelHomotypic come from the DoubletFinder package
.cts <- function(seu) GetAssayData(seu, assay = "RNA", layer = "counts")
.prep_wdoublets <- function(data_wdoublets, npcs) {
  o <- CreateSeuratObject(counts = data_wdoublets)
  o <- NormalizeData(o, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
  o <- FindVariableFeatures(o, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
  o <- ScaleData(o, features = VariableFeatures(o), verbose = FALSE)
  o <- RunPCA(o, features = VariableFeatures(o), npcs = npcs, verbose = FALSE)
  o
}

parallel_paramSweep_v3 <- function(n, n.real.cells, real.cells, pK, pN, data, orig.commands, PCs, sct) {
  sweep.res.list <- list(); list.ind <- 0
  n_doublets <- round(n.real.cells/(1 - pN[n]) - n.real.cells)
  real.cells1 <- sample(real.cells, n_doublets, replace = TRUE)
  real.cells2 <- sample(real.cells, n_doublets, replace = TRUE)
  doublets <- (data[, real.cells1] + data[, real.cells2])/2
  colnames(doublets) <- paste("X", 1:n_doublets, sep = "")
  data_wdoublets <- cbind(data, doublets)
  seu_wdoublets <- .prep_wdoublets(data_wdoublets, length(PCs))
  nCells <- ncol(seu_wdoublets)
  pca.coord <- Embeddings(seu_wdoublets, "pca")[, PCs]
  rm(seu_wdoublets); gc()
  dist.mat <- fields::rdist(pca.coord)[, 1:n.real.cells]
  for (i in 1:n.real.cells) dist.mat[, i] <- order(dist.mat[, i])
  ind <- round(nCells * max(pK)) + 5
  dist.mat <- dist.mat[1:ind, ]
  for (k in seq_along(pK)) {
    pk.temp <- round(nCells * pK[k])
    pANN <- as.data.frame(matrix(0L, nrow = n.real.cells, ncol = 1))
    colnames(pANN) <- "pANN"; rownames(pANN) <- real.cells; list.ind <- list.ind + 1
    for (i in 1:n.real.cells) {
      neighbors <- dist.mat[2:(pk.temp + 1), i]
      pANN$pANN[i] <- length(which(neighbors > n.real.cells))/pk.temp
    }
    sweep.res.list[[list.ind]] <- pANN
  }
  sweep.res.list
}

paramSweep_v3 <- function(seu, PCs = 1:10, sct = FALSE, num.cores = 1) {
  pK <- c(0.0005, 0.001, 0.005, seq(0.01, 0.3, by = 0.01)); pN <- seq(0.05, 0.3, by = 0.05)
  min.cells <- round(nrow(seu@meta.data)/(1 - 0.05) - nrow(seu@meta.data))
  pK.test <- round(pK * min.cells); pK <- pK[which(pK.test >= 1)]
  orig.commands <- seu@commands
  data <- .cts(seu)
  if (ncol(data) > 10000) {
    real.cells <- colnames(data)[sample(1:ncol(data), 10000, replace = FALSE)]
    data <- data[, real.cells]; n.real.cells <- ncol(data)
  } else { real.cells <- colnames(data); n.real.cells <- ncol(data) }
  FUN <- if (num.cores > 1) function(...) parallel::mclapply(..., mc.cores = num.cores) else lapply
  output2 <- FUN(as.list(1:length(pN)), parallel_paramSweep_v3, n.real.cells, real.cells, pK, pN, data, orig.commands, PCs, sct)
  sweep.res.list <- list(); list.ind <- 0
  for (i in seq_along(output2)) for (j in seq_along(output2[[i]])) { list.ind <- list.ind + 1; sweep.res.list[[list.ind]] <- output2[[i]][[j]] }
  name.vec <- NULL
  for (j in seq_along(pN)) name.vec <- c(name.vec, paste("pN", pN[j], "pK", pK, sep = "_"))
  names(sweep.res.list) <- name.vec
  sweep.res.list
}

doubletFinder_v3 <- function(seu, PCs, pN = 0.25, pK, nExp, reuse.pANN = FALSE, sct = FALSE, annotations = NULL) {
  if (reuse.pANN != FALSE) {
    pANN.old <- seu@meta.data[, reuse.pANN]
    classifications <- rep("Singlet", length(pANN.old))
    classifications[order(pANN.old, decreasing = TRUE)[1:nExp]] <- "Doublet"
    seu@meta.data[, paste("DF.classifications", pN, pK, nExp, sep = "_")] <- classifications
    return(seu)
  }
  real.cells <- colnames(seu)
  data <- .cts(seu)
  n_real.cells <- length(real.cells)
  n_doublets <- round(n_real.cells/(1 - pN) - n_real.cells)
  real.cells1 <- sample(real.cells, n_doublets, replace = TRUE)
  real.cells2 <- sample(real.cells, n_doublets, replace = TRUE)
  doublets <- (data[, real.cells1] + data[, real.cells2])/2
  colnames(doublets) <- paste("X", 1:n_doublets, sep = "")
  data_wdoublets <- cbind(data, doublets)
  seu_wdoublets <- .prep_wdoublets(data_wdoublets, length(PCs))
  pca.coord <- Embeddings(seu_wdoublets, "pca")[, PCs]
  nCells <- ncol(seu_wdoublets)
  rm(seu_wdoublets); gc()
  dist.mat <- fields::rdist(pca.coord)
  pANN <- as.data.frame(matrix(0L, nrow = n_real.cells, ncol = 1))
  rownames(pANN) <- real.cells; colnames(pANN) <- "pANN"
  k <- round(nCells * pK)
  for (i in 1:n_real.cells) {
    neighbors <- order(dist.mat[, i]); neighbors <- neighbors[2:(k + 1)]
    pANN$pANN[i] <- length(which(neighbors > n_real.cells))/k
  }
  classifications <- rep("Singlet", n_real.cells)
  classifications[order(pANN$pANN[1:n_real.cells], decreasing = TRUE)[1:nExp]] <- "Doublet"
  seu@meta.data[, paste("pANN", pN, pK, nExp, sep = "_")] <- pANN[rownames(seu@meta.data), 1]
  seu@meta.data[, paste("DF.classifications", pN, pK, nExp, sep = "_")] <- classifications
  seu
}

## ---- DoubletFinder of one donor ----
run_one <- function(donor, in_dir, out_csv) {
  t0 <- Sys.time()
  grDevices::pdf(file = NULL)   # plot calls inside the packages go to a null device: no Rplots.pdf is left behind
  on.exit(while (grDevices::dev.cur() > 1L) grDevices::dev.off(), add = TRUE)
  set.seed(42)   # seed of the artificial doublets and of the sub-sampling of the parameter sweep

  m <- Read10X(in_dir)
  if (is.list(m)) m <- m[[1]]
  stopifnot(!anyDuplicated(colnames(m)))
  meta <- utils::read.csv(file.path(in_dir, "meta.csv"), stringsAsFactors = FALSE)
  stopifnot(nrow(meta) == ncol(m), identical(as.character(meta$barcode), colnames(m)))

  obj <- CreateSeuratObject(counts = m, project = donor)
  obj <- NormalizeData(obj, verbose = FALSE) |>
    FindVariableFeatures(nfeatures = 2000, verbose = FALSE) |>
    ScaleData(features = VariableFeatures(obj), verbose = FALSE) |>
    RunPCA(npcs = 15, verbose = FALSE) |>
    FindNeighbors(dims = 1:15, verbose = FALSE) |>
    FindClusters(resolution = 0.5, verbose = FALSE)

  ## pK: the value that maximises the BCmetric (0.09 when the optimum is undefined)
  sw <- paramSweep_v3(obj, PCs = 1:15, sct = FALSE, num.cores = 1)
  bcm <- find.pK(summarizeSweep(sw))
  pk <- suppressWarnings(as.numeric(as.character(bcm$pK[which.max(bcm$BCmetric)])))
  if (is.na(pk) || length(pk) == 0) pk <- 0.09
  ## expected doublet rate 5%, lowered by the homotypic doublet rate
  hom <- suppressWarnings(tryCatch(modelHomotypic(obj$seurat_clusters), error = function(e) NA_real_))
  if (is.na(hom) || !is.finite(hom)) hom <- 0
  nExp <- round(0.05 * ncol(obj))
  nExp.adj <- max(1L, round(nExp * (1 - hom)))

  obj <- doubletFinder_v3(obj, PCs = 1:15, pN = 0.25, pK = pk, nExp = nExp.adj, sct = FALSE)
  pcol <- tail(grep("^pANN_", colnames(obj@meta.data), value = TRUE), 1)
  dcol <- tail(grep("^DF.classifications", colnames(obj@meta.data), value = TRUE), 1)
  out <- data.frame(cell = meta$cell[match(colnames(obj), meta$barcode)], pANN = obj@meta.data[[pcol]],
                    DF_class = obj@meta.data[[dcol]], donor = donor, pK = pk, homotypic = hom,
                    nExp_expected = nExp, nExp_used = nExp.adj,
                    n_doublet = sum(obj@meta.data[[dcol]] == "Doublet"), stringsAsFactors = FALSE)
  dir.create(dirname(out_csv), showWarnings = FALSE, recursive = TRUE)
  invisible(utils::write.csv(out, out_csv, row.names = FALSE))
  message(sprintf("%s: %d nuclei, %d doublets (%.2f%%), %.1f min", donor, ncol(obj), out$n_doublet[1],
                  100 * out$n_doublet[1] / ncol(obj), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  invisible(out)
}

## ---- one donor, or every donor followed by the summary table ----
.args <- commandArgs(trailingOnly = TRUE)
if (length(.args) == 3L && .args[1L] == "--all") {
  INPUT_DIR  <- .args[2L]
  OUTPUT_DIR <- .args[3L]
  dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)
  donors <- sort(basename(list.dirs(INPUT_DIR, recursive = FALSE)), method = "radix")
  if (length(donors) == 0L) stop("No donor folder under ", INPUT_DIR, call. = FALSE)
  for (d in donors) run_one(d, file.path(INPUT_DIR, d), file.path(OUTPUT_DIR, paste0(d, "_doublets.csv")))
  per <- do.call(rbind, lapply(donors, function(d) {
    x <- utils::read.csv(file.path(OUTPUT_DIR, paste0(d, "_doublets.csv")), stringsAsFactors = FALSE)
    n_dbl <- sum(x$DF_class == "Doublet")
    data.frame(donor = d, pK = x$pK[1], homotypic = x$homotypic[1], nExp_expected = x$nExp_expected[1],
               nExp_used = x$nExp_used[1], n = nrow(x), n_dbl = n_dbl,
               rate_pct = round(100 * n_dbl / nrow(x), 2), mean_pANN = mean(x$pANN, na.rm = TRUE))
  }))
  invisible(utils::write.csv(per, file.path(OUTPUT_DIR, "doublet_summary.csv"), row.names = FALSE))
} else if (length(.args) == 3L) {
  run_one(.args[1L], .args[2L], .args[3L])
} else {
  stop("Usage: Rscript --vanilla R/S02b_doublet_finder.R --all <cellbender_counts_dir> <out dir>  |  <donor label> <input folder> <output csv>",
       call. = FALSE)
}
