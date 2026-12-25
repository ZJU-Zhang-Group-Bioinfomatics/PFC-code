# S08d -- Gene-set enrichment of the programme gene rankings
# Supplementary Methods S8 (Supplementary Fig. 10B, 11C).
# In : <program_genescores_k3.csv.gz> (python/S08a_cnmf.py, step k3; columns gene, program_1..program_3),
#       data/genesets/msigdb_multi.gmt, data/genesets/seaad_mtg_supertype_signatures_top50.gmt
# Out: <out dir>/programme_GO_enrichment.csv, programme_GO_enrichment_display.csv, programme_3_top_zscore_genes.csv, seaad_<programme>_fgsea.csv
# Run: Rscript --vanilla R/S08d_programme_enrichment.R output/S08a/data/program_genescores_k3.csv.gz output/S08d
# Packages: fgsea, BiocParallel, data.table

suppressPackageStartupMessages({
  library(fgsea)
  library(data.table)
  library(BiocParallel)
})

## ---- arguments and constants ----
.args <- commandArgs(trailingOnly = TRUE)
if (length(.args) != 2L)
  stop("Usage: Rscript --vanilla R/S08d_programme_enrichment.R <program_genescores_k3.csv.gz> <output_dir>", call. = FALSE)
GENESCORES_K3 <- .args[1L]     # gene scores of the three programmes
OUTPUT_DIR    <- .args[2L]
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

SEED         <- 20261206L
MSIGDB_GMT   <- "data/genesets/msigdb_multi.gmt"
SEAAD_GMT    <- "data/genesets/seaad_mtg_supertype_signatures_top50.gmt"
MIN_SIZE_MAIN <- 15L
MAX_SIZE_MAIN <- 500L
NPERM         <- 1000L

PROGS <- c("program_1", "program_2", "program_3")
PROG_NAMES <- c(program_1 = "P1: protein synthesis and translation",
                program_2 = "P2: synapse assembly and neurite development",
                program_3 = "P3: oxidative stress response")
N_PERM_SIMPLE <- 10000L
TOP_PER_SIDE  <- 7L            # sets shown per programme and direction
DISPLAY_FAMS  <- c("GO_BP", "REACTOME", "KEGG_MEDICUS", "HALLMARK")
TOP_Z_GENES   <- 30L           # genes shown in the supplementary figure
ANCHOR_GENES_P3 <- c("BACH1", "OXR1-AS1", "STAT1")   # highlighted there

## ================= Part 1: MSigDB gene sets =================

## ---- gene scores (gene x programme) ----
gs <- data.table::fread(GENESCORES_K3, encoding = "UTF-8", colClasses = list(character = "gene"))
stopifnot(all(c("gene", PROGS) %in% names(gs)))

## ---- genes with the highest programme-3 score (z over all scored genes) ----
z3 <- (gs$program_3 - mean(gs$program_3)) / stats::sd(gs$program_3)
top3 <- data.table::data.table(gene = gs$gene, program_3 = gs$program_3, z = z3)
data.table::setorder(top3, -z)
top3 <- top3[seq_len(min(TOP_Z_GENES, nrow(top3)))]
top3[, highlighted := gene %in% ANCHOR_GENES_P3]
data.table::fwrite(top3, file.path(OUTPUT_DIR, "programme_3_top_zscore_genes.csv"))

## ---- gene sets ----
lines <- readLines(MSIGDB_GMT, warn = FALSE)
gmt <- lapply(strsplit(lines, "\t", fixed = TRUE), function(f) {
  f[-c(1, 2)][nzchar(f[-c(1, 2)])]
})
names(gmt) <- vapply(strsplit(lines, "\t", fixed = TRUE), `[`, "", 1)

fam_of <- function(id) sub("\\..*$", "", id)
pretty_lab <- function(id) {
  fam  <- fam_of(id)
  core <- sub("^[A-Z_]+\\.", "", id)
  core <- sub("^(GOBP|GOCC|GOMF|REACTOME|KEGG_MEDICUS|HALLMARK)_", "", core)
  fam_show <- switch(fam, GO_BP = "GO BP", GO_CC = "GO CC", GO_MF = "GO MF",
                     REACTOME = "REACTOME", KEGG_MEDICUS = "KEGG",
                     HALLMARK = "HALLMARK", fam)
  paste0(tools::toTitleCase(tolower(gsub("_", " ", core))), " (", fam_show, ")")
}

## ---- fgsea per programme: genes ranked by their programme score ----
res_all <- list()
for (p in PROGS) {
  stats <- gs[[p]]
  names(stats) <- gs$gene
  stats <- sort(stats, decreasing = TRUE)
  set.seed(SEED)
  fm <- fgsea::fgseaMultilevel(pathways = gmt, stats = stats,
                               minSize = MIN_SIZE_MAIN, maxSize = MAX_SIZE_MAIN,
                               nPermSimple = N_PERM_SIMPLE)
  fm <- as.data.frame(fm)
  fm$le_n <- lengths(fm$leadingEdge)
  fm$leadingEdge <- vapply(fm$leadingEdge, function(g) paste(g, collapse = ';'), "")
  fm$pathway_id <- fm$pathway
  fm$family     <- fam_of(fm$pathway)
  fm$label      <- vapply(fm$pathway_id, pretty_lab, "")
  fm$padj_within  <- stats::p.adjust(fm$pval, method = "BH")   # within one programme
  fm$program      <- p
  res_all[[p]] <- fm
}
res <- do.call(rbind, res_all)
res$padj_global <- stats::p.adjust(res$pval, method = "BH")    # across the three programmes
res$program_name <- unname(PROG_NAMES[res$program])

## ---- displayed sets: per programme the seven sets with the lowest within-programme FDR at each end ----
disp <- res[res$family %in% DISPLAY_FAMS & !is.na(res$padj_within), ]
pos <- disp[disp$NES > 0, ]
neg <- disp[disp$NES < 0, ]
pos <- pos[order(pos$program, pos$padj_within, -pos$NES), ]
neg <- neg[order(neg$program, neg$padj_within, neg$NES), ]
pos$rank_in_program <- ave(seq_len(nrow(pos)), pos$program, FUN = seq_along)
neg$rank_in_program <- ave(seq_len(nrow(neg)), neg$program, FUN = seq_along)
disp <- rbind(pos[pos$rank_in_program <= TOP_PER_SIDE, ], neg[neg$rank_in_program <= TOP_PER_SIDE, ])
disp <- disp[order(disp$program, -disp$NES), ]      # within each programme: positive block, then negative block

keep_cols <- c("program", "program_name", "pathway_id", "label", "family",
               "size", "ES", "NES", "pval", "padj_within", "padj_global",
               "le_n", "leadingEdge")
data.table::fwrite(res[, intersect(keep_cols, names(res))],
                   file.path(OUTPUT_DIR, "programme_GO_enrichment.csv"))
data.table::fwrite(disp[, intersect(c(keep_cols, "rank_in_program"), names(disp))],
                   file.path(OUTPUT_DIR, "programme_GO_enrichment_display.csv"))

## ================= Part 2: SEA-AD supertype signatures =================

## genes ranked by their programme score (raw weight); of duplicate symbols the one with the largest |score| is kept
rank_from_weights <- function(genes, w) {
  keep <- is.finite(w)
  d <- data.table(gene = as.character(genes[keep]), stat = w[keep])
  d <- d[order(-abs(stat), gene)]
  d <- d[!duplicated(gene)]
  d <- d[order(-stat, gene)]
  stats <- d$stat
  names(stats) <- d$gene
  stats
}

## permutation and multilevel fgsea of the same ranking, combined in one table
fgsea_pair <- function(gsets, stats, min_size, max_size, seed = SEED) {
  set.seed(seed)
  fs <- fgsea::fgseaSimple(pathways = gsets, stats = stats, nperm = NPERM,
                           minSize = min_size, maxSize = max_size, BPPARAM = BiocParallel::SerialParam())
  set.seed(seed)
  fm <- tryCatch(
    fgsea::fgseaMultilevel(pathways = gsets, stats = stats,
                           minSize = min_size, maxSize = max_size, BPPARAM = BiocParallel::SerialParam()),
    error = function(e) NULL)
  if (is.null(fm)) {
    fm <- data.table(pathway = fs$pathway, pval = NA_real_, padj = NA_real_, NES = NA_real_,
                     size = fs$size, leadingEdge = fs$leadingEdge)
  }
  fs <- fs[, .(pathway, pval_simple = pval, padj_simple = padj, NES_simple = NES,
               size_simple = size, le_simple = leadingEdge)]
  fm <- fm[, .(pathway, pval_multi = pval, padj_multi = padj, NES_multi = NES,
               size_multi = size, le_multi = leadingEdge)]
  mg <- merge(fs, fm, by = "pathway", all = TRUE)
  n_bad <- sum(!is.na(mg$size_simple) & !is.na(mg$size_multi) & mg$size_simple != mg$size_multi)
  if (n_bad != 0L) stop("simple/multilevel size mismatch on ", n_bad, " rows")
  mg[, le := lapply(seq_len(.N), function(i) {
    if (!is.na(padj_multi[i])) le_multi[[i]] else le_simple[[i]]
  })]
  mg[, size := fifelse(!is.na(size_multi), size_multi, size_simple)]
  out <- mg[, .(
    pathway,
    pval_simple, padj_simple, NES_simple,
    pval_multi, padj_multi, NES_multi,
    size = as.integer(size),
    leadingEdge = vapply(le, function(x) {
      if (is.null(x)) "" else paste(x, collapse = ";")
    }, character(1))
  )]
  if (nrow(out) == 0L) {
    out <- data.table(
      pathway = character(0),
      pval_simple = numeric(0), padj_simple = numeric(0), NES_simple = numeric(0),
      pval_multi = numeric(0), padj_multi = numeric(0), NES_multi = numeric(0),
      size = integer(0), leadingEdge = character(0)
    )
  }
  data.table::setorder(out, padj_multi, padj_simple, pathway)
  out
}

## ---- enrichment per programme ----
gsets <- fgsea::gmtPathways(SEAAD_GMT)
gs <- data.table::fread(GENESCORES_K3, encoding = "UTF-8")
progs <- setdiff(names(gs), "gene")

for (pn in progs) {
  rk <- rank_from_weights(gs$gene, gs[[pn]])
  out <- fgsea_pair(gsets, rk, MIN_SIZE_MAIN, MAX_SIZE_MAIN)
  data.table::fwrite(out, file.path(OUTPUT_DIR, sprintf("seaad_%s_fgsea.csv", pn)), na = "")
}
