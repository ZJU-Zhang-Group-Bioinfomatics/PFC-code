# S05d -- Per-donor expression of the candidate genes shown in the box-plot panels: TMM-normalised log2 CPM within each qualifying subclass
# Supplementary Methods S5 (Fig. 2E; Supplementary Figs 5-7).
# In : data/genes/boxplot_gene_picks.csv, data/pseudobulk/ (R/S05_pseudobulk.R)
# Out: output/S05d/donor_log2cpm_picked_genes.csv
# Run: Rscript --vanilla R/S05d_donor_log2cpm.R
# Packages: edgeR, data.table

source("R/00_setup.R")
suppressPackageStartupMessages({ library(edgeR); library(data.table) })

picks <- read_csv(path("genes", "boxplot_gene_picks.csv"))
samples <- pseudobulk_sample_table()

one <- function(tier) {
  s <- samples[samples$key == tier & samples$included, ]
  pb <- read_csv(path("pseudobulk", "pseudobulk_subclass.csv.gz"), select = c("gene", s$col))
  m <- as.matrix(pb[, -1]); rownames(m) <- pb$gene
  lcpm <- cpm(calcNormFactors(DGEList(counts = m), method = "TMM"), normalized.lib.sizes = TRUE, log = TRUE)
  g <- picks[subclass == s$subclass[[1]], ]
  rbindlist(lapply(seq_len(nrow(g)), function(i)
    data.table(subclass = g$subclass[i], gene = g$gene[i], donor_label = s$donor_label, group = s$group,
               n_nuclei = s$n_nuclei, log2_cpm = as.numeric(lcpm[g$gene[i], ]))))
}

res <- rbindlist(lapply(TIERS$key, one))
fwrite(res, out_path("S05d", "donor_log2cpm_picked_genes.csv"))
cat(nrow(res), "donor x gene rows for", length(unique(picks$gene)), "genes in", length(unique(picks$subclass)), "subclasses\n")
