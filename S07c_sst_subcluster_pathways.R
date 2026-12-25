# S07c -- Pathway scores of the SST subclusters and PD vs NPH tests
# Supplementary Methods S7 (Fig. 3H; Supplementary Table 4D).
# In : data/pseudobulk/sst_subcluster_pseudobulk.csv.gz, data/pseudobulk/sst_subcluster_sample_table.csv (S07b),
#       data/genesets/, output/S06c/lmm_pathway_effects.csv (S06c)
# Out: output/S07c/pathway_scores_long.csv.gz, output/S07c/pathway_scores_mwu.csv
# Run: Rscript --vanilla R/S07c_sst_subcluster_pathways.R      (~1 min)
# Packages: GSVA, BiocParallel, data.table

source("R/00_setup.R")
suppressPackageStartupMessages({ library(GSVA); library(BiocParallel); library(data.table) })
set.seed(SEED)

## the nine gene sets: most negative SST deviation among the 20 display gene sets
display <- read_csv(path("genesets", "pathway_display20.csv"))
lmm <- read_csv(file.path(OUT, "S06c", "lmm_pathway_effects.csv"))
nine <- lmm[subclass_key == "SST" & pathway_id %in% display$pathway_id][order(deviation)][1:9]$pathway_id

st <- read_csv(path("pseudobulk", "sst_subcluster_sample_table.csv"))
pb <- read_csv(path("pseudobulk", "sst_subcluster_pseudobulk.csv.gz"))
m <- as.matrix(pb[, -1]); rownames(m) <- pb$gene
stopifnot(identical(st$col, colnames(m)))
m <- m[!grepl("^MT-", rownames(m)), ]
gene_sets <- lapply(read_gmt(path("genesets", "msigdb_multi.gmt")), intersect, rownames(m))
gene_sets <- gene_sets[lengths(gene_sets) >= 15L & lengths(gene_sets) <= 500L]
scores <- gsva(gsvaParam(log2_cpm(m), gene_sets, kcdf = "Gaussian", minSize = 15L, maxSize = 500L),
               verbose = FALSE, BPPARAM = SerialParam())

long <- rbindlist(lapply(seq_along(nine), function(i)
  data.table(pathway_id = nine[i], pathway_order = i, subcluster = st$subcluster, donor_label = st$donor_label,
             group = st$group, n_nuclei = st$n_nuclei, score = as.numeric(scores[nine[i], st$col]))))
fwrite(long, out_path("S07c", "pathway_scores_long.csv.gz"))

## PD vs NPH per gene set and supported subcluster
support <- st[, .(n_pd = sum(group == "PD"), n_nph = sum(group == "NPH")), by = subcluster]
tested <- support[subcluster != "SST" & n_pd >= 3L & n_nph >= 3L]$subcluster
mwu <- rbindlist(lapply(nine, function(p) rbindlist(lapply(tested, function(sc) {
  s <- st[subcluster == sc]
  x <- scores[p, s$col[s$group == "PD"]]; y <- scores[p, s$col[s$group == "NPH"]]
  w <- wilcox.test(x, y, exact = TRUE)                             # scores are continuous, so the exact P is defined
  data.table(pathway_id = p, cluster_id = sc,
             subcluster_display = SST_SUBCLUSTERS$name[match(sc, SST_SUBCLUSTERS$subcluster)],
             n_pd = length(x), n_nph = length(y), median_score_pd = median(x), median_score_nph = median(y),
             median_diff_pd_minus_nph = median(x) - median(y), W_statistic = unname(w$statistic),
             p_exact_mwu_two_sided = w$p.value)
}))))
mwu[, q_BH_single_family_27 := p.adjust(p_exact_mwu_two_sided, method = "BH")]
mwu <- mwu[order(match(pathway_id, nine), match(cluster_id, tested))]
fwrite(mwu, out_path("S07c", "pathway_scores_mwu.csv"))

cat(nrow(mwu), "tests; lower in PD:", sum(mwu$median_diff_pd_minus_nph < 0), "; nominal P < 0.05:", sum(mwu$p_exact_mwu_two_sided < 0.05),
    "; BH < 0.05:", sum(mwu$q_BH_single_family_27 < FDR_CUTOFF), "; minimum adjusted P:", signif(min(mwu$q_BH_single_family_27), 4), "\n")
print(nine)
