# S06e -- Exact permutation of the donor diagnosis labels for the neuron-restricted deviation contrast
# Supplementary Methods S6 (Fig. 3C).
# In : output/S06d/perm_dev9_full__<gene set>.csv, output/S06d/lmm_display20.csv (S06d),
#       output/S06e/neuron_restricted_KR.csv (S06e)
# Out: <out csv> one row per gene set x neuronal subclass; <out txt> counts of significant cells
# Run: Rscript --vanilla R/S06e_deviation_neuron_restricted_permutation.R <perm dir> <model csv> <neuron-restricted KR csv> <out csv> <out txt>
# Packages: data.table

source("R/00_setup.R")
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 5L)
  stop("Usage: Rscript --vanilla R/S06e_deviation_neuron_restricted_permutation.R <perm dir> <model csv> <neuron-restricted KR csv> <out csv> <out txt>", call. = FALSE)
pdir <- args[1]; model <- fread(args[2]); kr <- fread(args[3]); out_csv <- args[4]; out_txt <- args[5]
NEU <- c("SST", "L2/3-CUX2", "L3-5-RORB", "PV", "ID2", "VIP")
devN <- function(E, cols) {                      # deviation of each neuronal subclass from the mean of the other five
  En <- E[, match(NEU, cols), drop = FALSE]
  En - (rowSums(En) - En) / (length(NEU) - 1)
}

## ---- files of the permutation and the identifiers of the gene sets ----
files <- sort(list.files(pdir, pattern = "^perm_dev9_full__.*\\.csv$", full.names = TRUE), method = "radix")
if (length(files) == 0L) stop("no perm_dev9_full__*.csv file in ", pdir, call. = FALSE)
key_of <- function(x) gsub("[^A-Za-z0-9_]+", "_", x)
pids <- unique(model$pathway_id)
stopifnot(!anyDuplicated(key_of(pids)))
rows <- rbindlist(lapply(files, function(f) {
  d <- fread(f); d[, assign := NULL]
  cols <- names(d)
  pid <- pids[match(sub("\\.csv$", "", sub("^perm_dev9_full__", "", basename(f))), key_of(pids))]
  D <- as.matrix(d); storage.mode(D) <- "double"
  Ep <- 0.9 * (D - rowMeans(D))                                        # permuted effects up to an additive constant
  o9 <- model[pathway_id == pid]$dev9[match(cols, model[pathway_id == pid]$subclass)]
  Eo <- 0.9 * (o9 - mean(o9))                                          # observed effects (centred)
  P6 <- devN(Ep, cols); o6 <- devN(matrix(Eo, nrow = 1), cols)[1, ]
  k6 <- kr[pathway_id == pid]
  k6 <- k6[match(NEU, k6$subclass)]
  stopifnot(all(abs(o6 - k6$dev) < 1e-9))
  extreme <- sweep(abs(P6), 2, abs(o6), "-") >= -1e-12                # assignment x neuronal subclass
  data.table(pathway_id = pid, subclass = NEU, dev = o6,
             p_exact_perm = (colSums(extreme, na.rm = TRUE) + 1) / (nrow(P6) + 1),
             n_assignments = nrow(P6), perm_sd = apply(P6, 2, sd),
             se_KR = k6$dev_se, df_KR = k6$dev_df_KR, t_KR = k6$dev_t, p_KR = k6$dev_p_KR)
}))
rows[, padj_within_pathway := p.adjust(p_exact_perm, "BH"), by = pathway_id]
rows[, q_across_120_cells := p.adjust(p_exact_perm, "BH")]
rows[, padj_KR_within_pathway := p.adjust(p_KR, "BH"), by = pathway_id]
rows[, q_KR_across_120_cells := p.adjust(p_KR, "BH")]
dir.create(dirname(out_csv), showWarnings = FALSE, recursive = TRUE)
fwrite(rows, out_csv)

## ---- counts of significant cells ----
report <- c(sprintf("rows: %d | observed neuronal deviations equal the mixed-model contrasts in all 120 cells: True", nrow(rows)),
            sprintf("exact permutation: within-pathway padj<0.05: %d (below the mean %d, above %d) | across 120 q<0.05: %d (min q %.3f)",
                    sum(rows$padj_within_pathway < FDR_CUTOFF), sum(rows$padj_within_pathway < FDR_CUTOFF & rows$dev < 0),
                    sum(rows$padj_within_pathway < FDR_CUTOFF & rows$dev > 0), sum(rows$q_across_120_cells < FDR_CUTOFF), min(rows$q_across_120_cells)),
            sprintf("Kenward-Roger Wald: within-pathway padj<0.05: %d | across 120 q<0.05: %d",
                    sum(rows$padj_KR_within_pathway < FDR_CUTOFF), sum(rows$q_KR_across_120_cells < FDR_CUTOFF)))
writeLines(report, out_txt)
cat(report[2], "\n")
print(rows[padj_within_pathway < FDR_CUTOFF][order(dev), .(pathway_id, subclass, dev, p_exact_perm, padj_within_pathway, q_across_120_cells)])
