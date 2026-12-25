# S07a -- Harmony integration of the SST nuclei across donors (worker called by python/S07a_sst_subclusters.py)
# Supplementary Methods S7 (Fig. 3F, 3G; Supplementary Fig. 11A, 11B).
# In : principal components, one row per nucleus (columns cell_id, donor_label, PC1..PC50)
# Out: Harmony coordinates, one row per nucleus (columns cell_id, HARM1..HARM50)
# Run: called by python/S07a_sst_subclusters.py;  Rscript --vanilla R/S07a_sst_harmony.R <pcs_for_harmony.csv.gz> <harmony_embedding.csv.gz>
# Packages: harmony, data.table

suppressPackageStartupMessages({ library(harmony); library(data.table) })

## ---- arguments ----
.args <- commandArgs(trailingOnly = TRUE)
if (length(.args) != 2L)
  stop("Usage: Rscript --vanilla R/S07a_sst_harmony.R <pcs_for_harmony.csv.gz> <harmony_embedding.csv.gz>", call. = FALSE)
PCS_HARMONY <- .args[1L]
HARMONY_OUT <- .args[2L]

SEED        <- 20261206L
N_SST_NUCLEI <- 3949L
N_PCS        <- 50L
N_SST_DONORS <- 17L
dir.create(dirname(HARMONY_OUT), recursive = TRUE, showWarnings = FALSE)

pcs <- data.table::fread(PCS_HARMONY)
stopifnot(nrow(pcs) == N_SST_NUCLEI)
pc_cols <- grep("^PC[0-9]+$", names(pcs), value = TRUE)
stopifnot(length(pc_cols) == N_PCS)
mat <- as.matrix(pcs[, ..pc_cols])
rownames(mat) <- pcs$cell_id
meta <- data.frame(donor_label = factor(pcs$donor_label))
stopifnot(nlevels(meta$donor_label) == N_SST_DONORS)

set.seed(SEED)
h <- harmony::RunHarmony(mat, meta_data = meta, vars_use = "donor_label", ncores = 1)
stopifnot(ncol(h) == N_PCS)

out <- data.frame(cell_id = pcs$cell_id, h, check.names = FALSE)
names(out) <- c("cell_id", paste0("HARM", seq_len(N_PCS)))
data.table::fwrite(out, HARMONY_OUT)
