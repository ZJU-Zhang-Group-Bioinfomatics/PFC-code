# S06a -- Donor-level pathway scores (GSVA) and per-subclass limma contrasts
# Supplementary Methods S6 (Fig. 3B; Supplementary Fig. 8B; Supplementary Table 4A).
# In : data/pseudobulk/ (R/S05_pseudobulk.R), data/genesets/msigdb_multi.gmt, data/genesets/pathway_display20.csv,
#       data/clinical/donor_covariates.csv
# Out: output/S06a/gsva_scores/<key>.rds (gene sets x donors), output/S06a/gsva_limma.csv, output/S06a/gsva_scores_per_donor_display20.csv,
#       output/S06a/sst_display20_scores.csv
# Run: Rscript --vanilla R/S06a_gsva_limma.R
# Packages: GSVA, BiocParallel, limma, data.table

source("R/00_setup.R")
suppressPackageStartupMessages({ library(GSVA); library(BiocParallel); library(limma); library(data.table) })
set.seed(SEED)

gene_sets <- read_gmt(path("genesets", "msigdb_multi.gmt"))

samples <- pseudobulk_sample_table()
cov <- donor_covariates()

gsva_one <- function(tier) {
  s <- samples[samples$key == tier & samples$included, ]
  pb <- read_csv(path("pseudobulk", "pseudobulk_subclass.csv.gz"), select = c("gene", s$col))
  m <- as.matrix(pb[, -1]); rownames(m) <- pb$gene; colnames(m) <- s$donor_label
  m <- m[!grepl("^MT-", rownames(m)), ]
  expr <- log2_cpm(m)                                             # log2(CPM + 0.5)

  gs <- lapply(gene_sets, intersect, rownames(expr))
  gs <- gs[lengths(gs) >= 15L & lengths(gs) <= 500L]
  scores <- gsva(gsvaParam(expr, gs, kcdf = "Gaussian", minSize = 15L, maxSize = 500L),
                 verbose = FALSE, BPPARAM = SerialParam())
  saveRDS(scores, out_path("S06a", "gsva_scores", paste0(tier, ".rds")))

  cd <- data.frame(Group = factor(s$group, levels = c("NPH", "PD")),
                   age = cov$age[match(s$donor_label, cov$donor_label)],
                   sex = factor(cov$sex[match(s$donor_label, cov$donor_label)], levels = c("F", "M")),
                   row.names = s$donor_label)
  models <- list(diagnosis = ~Group, diagnosis_age_sex = ~Group + age + sex)
  rbindlist(lapply(names(models), function(m) {
    tt <- topTable(eBayes(lmFit(scores, model.matrix(models[[m]], cd))), coef = "GroupPD", number = Inf, sort.by = "none")
    data.table(subclass = s$subclass[[1]], pathway_id = rownames(tt), model = m,
               logFC = tt$logFC, t = tt$t, PValue = tt$P.Value, FDR = tt$adj.P.Val)
  }))
}

keys <- scored_subclasses(samples)
limma_tab <- rbindlist(lapply(keys, function(k) { log_step("GSVA + limma: ", k); gsva_one(k) }))
fwrite(limma_tab, out_path("S06a", "gsva_limma.csv"))

## the three focal gene sets in SST interneurons (Fig. 3B)
focal <- limma_tab[model == "diagnosis" & subclass == "SST" &
                   grepl("MITOCHONDRIAL_TRANSLATION|COMPLEX_IV_ASSEMBLY|PROTON_TRANSMEMBRANE_TRANSPORT", pathway_id)]
print(focal[, .(pathway_id, logFC, FDR)])

## long table of the donor-level scores of the 20 display gene sets (input of the deviation tests, S06d-f)
display <- read_csv(path("genesets", "pathway_display20.csv"))$pathway_id
long <- rbindlist(lapply(keys, function(k) {
  m <- readRDS(file.path(OUT, "S06a", "gsva_scores", paste0(k, ".rds")))
  m <- m[intersect(display, rownames(m)), , drop = FALSE]
  s <- samples[key == k & included]
  data.table(gene_set = rep(rownames(m), times = ncol(m)), tier = s$subclass[[1]],
             donor_label = rep(s$donor_label, each = nrow(m)),
             group = rep(as.character(s$group), each = nrow(m)),
             age = rep(cov$age[match(s$donor_label, cov$donor_label)], each = nrow(m)),
             sex = rep(cov$sex[match(s$donor_label, cov$donor_label)], each = nrow(m)),
             score = as.numeric(m), tested = 1L)
}))
fwrite(long, out_path("S06a", "gsva_scores_per_donor_display20.csv"))

## the donor-level scores of the 20 display gene sets in SST interneurons (gene sets x donors; input of python/S11c_pathway_clinical.py)
m <- readRDS(file.path(OUT, "S06a", "gsva_scores", "SST.rds"))
write.csv(m[intersect(display, rownames(m)), , drop = FALSE], out_path("S06a", "sst_display20_scores.csv"))
