# S06b -- Pre-ranked gene set enrichment analysis (fgsea) per qualifying subclass
# Supplementary Methods S6 (Fig. 3A; Supplementary Fig. 8A; Supplementary Table 4A).
# In : output/S05a/<key>_de.csv.gz (S05a), data/genesets/msigdb_multi.gmt
# Out: output/S06b/fgsea.csv   (one row per gene set x subclass, leading edge included)
# Run: Rscript --vanilla R/S06b_fgsea.R      (~30 min)
# Packages: fgsea, BiocParallel, data.table

source("R/00_setup.R")
suppressPackageStartupMessages({ library(fgsea); library(BiocParallel); library(data.table) })
set.seed(SEED)

pathways <- gmtPathways(path("genesets", "msigdb_multi.gmt"))

run_one <- function(tier) {
  de <- read_csv(file.path(OUT, "S05a", paste0(tier, "_de.csv.gz")))
  stopifnot(!anyDuplicated(de$gene))
  de <- de[is.finite(logFC) & is.finite(F)]
  stats <- setNames(sign(de$logFC) * sqrt(de$F), de$gene)                # signed ranking statistic
  stats <- sort(stats, decreasing = TRUE)

  set.seed(SEED)
  simple <- fgseaSimple(pathways, stats, nperm = 1000L, minSize = 15L, maxSize = 500L, BPPARAM = SerialParam())
  set.seed(SEED)
  multi <- fgseaMultilevel(pathways, stats, minSize = 15L, maxSize = 500L, BPPARAM = SerialParam())

  m <- merge(as.data.table(multi)[, .(pathway_id = pathway, NES = NES, pval = pval, padj = padj, size, leadingEdge)],
             as.data.table(simple)[, .(pathway_id = pathway, NES_simple = NES, pval_simple = pval, padj_simple = padj)],
             by = "pathway_id")
  m[, subclass := TIERS$subclass[TIERS$key == tier]]
  m[, leadingEdge := vapply(leadingEdge, paste, "", collapse = ";")]
  setcolorder(m, c("subclass", "pathway_id", "size", "NES", "pval", "padj", "NES_simple", "pval_simple", "padj_simple", "leadingEdge"))
  setorder(m, padj, pval, pathway_id, na.last = TRUE)
  m
}

res <- rbindlist(lapply(TIERS$key, function(k) { log_step("fgsea: ", k); run_one(k) }))
fwrite(res, out_path("S06b", "fgsea.csv"))

## the 88-gene-set panel: significant, not significant or not tested in each subclass (Supplementary Fig. 8A)
pool <- read_csv(path("genesets", "pathway_pool88.csv"))$pathway_id
in_pool <- res[pathway_id %in% pool]
status <- fifelse(is.na(in_pool$padj), "not_tested", fifelse(in_pool$padj < FDR_CUTOFF, "significant", "not_significant"))
print(table(status))                                        # 477 significant / 376 not significant / 27 not tested
print(in_pool[subclass == "SST" & grepl("MITOCHONDRIAL_TRANSLATION$|COMPLEX_IV_ASSEMBLY$|PROTON_TRANSMEMBRANE_TRANSPORT$", pathway_id),
               .(pathway_id, NES, padj, size)])
