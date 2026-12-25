# S09b -- Overlap of the regulon arms of SST interneurons with the 20 displayed pathway gene sets
# Supplementary Methods S9 (Fig. 4A; Supplementary Fig. 11D).
# In : output/S09a/ulm_limma_sst_results.csv (S09a), data/networks/collectri.csv, data/genesets/msigdb_multi.gmt,
#       data/genesets/pathway_display20.csv (rows in display order)
# Out: <out dir>/regulon_arm_pathway_overlap.csv (one row per arm x gene set), regulon_arm_top_pathway.csv
# Run: Rscript --vanilla R/S09b_regulon_gene_set_overlap.R output/S09a/ulm_limma_sst_results.csv output/S09b
# Packages: data.table

source("R/00_setup.R")
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L)
  stop("Usage: Rscript --vanilla R/S09b_regulon_gene_set_overlap.R output/S09a/ulm_limma_sst_results.csv <out dir>", call. = FALSE)
results <- args[1]; out_dir <- args[2]
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
N_DISPLAY_SETS <- 20L

## ---- arms with a nominal diagnosis effect ----
d <- read_csv(results)
tr <- d[significance == "trend"]
stopifnot(!anyDuplicated(tr[, .(TF, limb)]), all(tr$limb %in% c("pos", "neg")))
n_pos <- sum(tr$limb == "pos"); n_neg <- sum(tr$limb == "neg")

## ---- the 20 displayed gene sets, in display order; the universe is every annotated gene ----
meta <- read_csv(path("genesets", "pathway_display20.csv"))
stopifnot(nrow(meta) == N_DISPLAY_SETS, uniqueN(meta$pathway_id) == N_DISPLAY_SETS)
ids20 <- meta$pathway_id
sets <- read_gmt(path("genesets", "msigdb_multi.gmt"))
stopifnot(all(ids20 %in% names(sets)))
univ <- unique(unlist(sets, use.names = FALSE))
pset <- lapply(sets[ids20], intersect, univ)
K <- lengths(pset)

## ---- CollecTRI regulons: one target set per transcription factor and limb ----
net <- read_csv(path("networks", "collectri.csv"))
stopifnot(all(net$mor %in% c(-1, 1)))
reg_limb <- list()
for (tf in unique(net[source %in% tr$TF]$source)) {
  sub <- net[source == tf]
  reg_limb[[paste0(tf, "|pos")]] <- intersect(sub[mor == 1]$target, univ)
  reg_limb[[paste0(tf, "|neg")]] <- intersect(sub[mor == -1]$target, univ)
}
arms <- unique(tr[, .(TF, limb)])
arms[, arm_id := paste(TF, limb, sep = "|")]
n_arm <- lengths(reg_limb[arms$arm_id])
stopifnot(all(n_arm >= 1L))

## ---- one-sided Fisher exact test for every arm x gene set, BH over the whole family ----
a_d <- rbindlist(lapply(seq_len(nrow(arms)), function(i) {
  aid <- arms$arm_id[i]
  k <- vapply(pset[ids20], function(g) length(intersect(reg_limb[[aid]], g)), integer(1))
  data.table(TF = arms$TF[i], limb = arms$limb[i], arm_id = aid, pathway_id = ids20, pathway_label = meta$pathway_label,
             row_rank = seq_along(ids20), n_regulon_in_universe = n_arm[i], n_pathway = K, k_overlap = k,
             p_fisher_one_sided = phyper(k - 1L, K, length(univ) - K, n_arm[i], lower.tail = FALSE))
}))
stopifnot(nrow(a_d) == nrow(arms) * N_DISPLAY_SETS, uniqueN(a_d$arm_id) == nrow(arms), uniqueN(a_d$pathway_id) == N_DISPLAY_SETS)
a_d[, padj_BH := p.adjust(p_fisher_one_sided, "BH")]
stopifnot(all(a_d[, .(all(row_rank == seq_len(N_DISPLAY_SETS))), by = arm_id]$V1),
          all(a_d$k_overlap <= pmin(a_d$n_regulon_in_universe, a_d$n_pathway)), all(a_d$p_fisher_one_sided >= 0), all(a_d$padj_BH >= 0 & a_d$padj_BH <= 1))

## ---- the gene set with the smallest adjusted P for every arm with a significant overlap ----
a_ds <- a_d[order(padj_BH, p_fisher_one_sided, pathway_id, method = "radix")]
top_d <- a_ds[padj_BH < FDR_CUTOFF][!duplicated(arm_id), .(TF, limb, arm_id, pathway_id, pathway_label, k_overlap, p_fisher_one_sided, padj_BH)]
setorder(top_d, padj_BH, TF, limb)
setnames(top_d, c("pathway_id", "pathway_label", "k_overlap", "p_fisher_one_sided", "padj_BH"),
         c("top_pathway_id", "top_pathway_label", "top_k_overlap", "top_p", "top_padj_BH"))
setorder(a_d, TF, limb, row_rank)
fwrite(a_d, file.path(out_dir, "regulon_arm_pathway_overlap.csv"))
fwrite(top_d, file.path(out_dir, "regulon_arm_top_pathway.csv"))

sig <- a_d$padj_BH < FDR_CUTOFF
cat(sprintf("%d arms tested in S09a; %d with a nominal diagnosis effect (%d activated-target, %d repressed-target) from %d transcription factors\n",
            nrow(d), nrow(arms), n_pos, n_neg, uniqueN(tr$TF)))
cat(sprintf("universe: %d annotated genes; %d tests; %d significant overlaps (BH < 0.05), %d in activated-target arms\n",
            length(univ), nrow(a_d), sum(sig), sum(sig & a_d$limb == "pos")))
