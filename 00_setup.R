# 00_setup.R -- shared paths, constants and helpers for every R script of this repository.
# Sourced as the first line of each script:  source("R/00_setup.R")
# Run scripts from the repository root:     Rscript --vanilla R/<script>.R

## ---- repository root: two directories above this file -----------------------------------------
PKG_ROOT <- getOption("PFC.pkg_root")
if (is.null(PKG_ROOT)) {
  arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  ofile <- if (length(arg)) sub("^--file=", "", arg[[1]]) else {
    frames <- vapply(sys.frames(), function(fr) if (is.null(fr$ofile)) "" else fr$ofile, "")
    frames <- frames[nzchar(frames)]
    if (length(frames)) frames[[length(frames)]] else ""
  }
  PKG_ROOT <- if (nzchar(ofile)) dirname(dirname(normalizePath(ofile, winslash = "/"))) else normalizePath(getwd())
  if (!dir.exists(file.path(PKG_ROOT, "data"))) PKG_ROOT <- normalizePath(getwd())
}
DATA <- file.path(PKG_ROOT, "data")      # inputs
OUT  <- file.path(PKG_ROOT, "output")    # everything the scripts write
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

## ---- study design (Supplementary Methods S4 and S5) --------------------------------------------
SEED       <- 20261206L   # every stochastic step
MIN_NUCLEI <- 20L         # a donor-subclass unit below this contributes no pseudobulk profile
MIN_PD     <- 9L          # a subclass is tested when at least this many PD donors ...
MIN_NPH    <- 4L          # ... and this many NPH donors pass the 20-nucleus threshold
FDR_CUTOFF <- 0.05

DONORS     <- c(paste0("PD", 1:11), paste0("NPH", 1:6))
GROUP_OF   <- setNames(rep(c("PD", "NPH"), c(11, 6)), DONORS)

## the ten qualifying subclasses, in display order (Fig. 1E, Supplementary Table 2)
TIERS <- data.frame(
  key      = c("Oligos_MOL", "Astrocytes", "SST", "L2_3_CUX2", "L3_5_RORB",
               "OPCs", "PV", "Microglia_homeostatic", "ID2", "VIP"),
  subclass = c("Oligos-MOL", "Astrocytes", "SST", "L2/3-CUX2", "L3-5-RORB",
               "OPCs", "PV", "Microglia-homeostatic", "ID2", "VIP"),
  tier_order = seq_len(10),
  stringsAsFactors = FALSE
)

CLASS_ORDER    <- c("Glutamatergic", "GABAergic", "Astrocytes", "OPCs", "Oligos", "Immune", "Vascular")
SUBCLASS_ORDER <- c("L2/3-CUX2", "L3-5-RORB", "L5/6-THEMIS", "L5/6-TLE4", "PV", "SST", "VIP", "ID2",
                    "LAMP5-NDNF", "LAMP5-NOS1", "CCK-RELN", "Astrocytes", "Astro-SERPINI2", "Oligos-MOL",
                    "Oligos-ENPP6", "OPCs", "Microglia-homeostatic", "Microglia-C1q-SPP1",
                    "Microglia-IL1B", "BAMs", "T/NK cells", "Pericytes", "Fibroblasts", "Endothelial")
SUBCLASS_KEY <- setNames(gsub("[^A-Za-z0-9]+", "_", SUBCLASS_ORDER), SUBCLASS_ORDER)   # label -> key of the sample table

## the seven SST subclusters (Supplementary Methods S7) and their marker-based names
SST_SUBCLUSTERS <- data.frame(
  subcluster = paste0("c", 1:7),
  name       = c("LINGO2+", "TRHDE+", "ADGRB3+", "ELMO1+", "BRINP3+", "IL1RAPL2+", "CSMD3+"),
  stringsAsFactors = FALSE
)

## ---- small helpers ------------------------------------------------------------------------------
path <- function(...) file.path(DATA, ...)
out_path <- function(...) {                                     # output file path; creates its directory
  f <- file.path(OUT, ...)
  dir.create(dirname(f), showWarnings = FALSE, recursive = TRUE)
  f
}
read_csv <- function(...) data.table::fread(..., encoding = "UTF-8")
read_gmt <- function(file) {                                      # named list of gene sets
  l <- strsplit(readLines(file, warn = FALSE), "\t")
  setNames(lapply(l, function(x) unique(x[-(1:2)][nzchar(x[-(1:2)])])), vapply(l, `[`, "", 1L))
}
log2_cpm <- function(m) log2(sweep(m, 2, colSums(m) / 1e6, "/") + 0.5)   # donor-level log2(CPM + 0.5)
log_step <- function(...) cat(format(Sys.time(), "[%H:%M:%S] "), ..., "\n", sep = "")

## ---- shared input tables -----------------------------------------------------------------------
donor_covariates <- function() {
  d <- read_csv(path("clinical", "donor_covariates.csv"))
  d$group <- factor(d$group, levels = c("NPH", "PD"))
  d
}
pseudobulk_sample_table <- function() {
  ## one row per donor-subclass unit; included = the unit has >= MIN_NUCLEI nuclei
  d <- read_csv(path("pseudobulk", "pseudobulk_sample_table.csv"))
  d$group <- factor(d$group, levels = c("NPH", "PD"))
  d$included <- tolower(trimws(as.character(d$included))) == "true"
  d
}
supported_subclasses <- function(min_pd, min_nph, d = pseudobulk_sample_table()) {
  ## subclasses with at least min_pd PD and min_nph NPH donors that have >= MIN_NUCLEI nuclei; display order
  n <- aggregate(donor_label ~ key + group, data = d[d$included, ], FUN = function(x) length(unique(x)))
  ok <- tapply(seq_len(nrow(n)), n$key, function(i) {
    g <- setNames(n$donor_label[i], n$group[i])
    n_pd <- if ("PD" %in% names(g)) g[["PD"]] else 0L
    n_ct <- if ("NPH" %in% names(g)) g[["NPH"]] else 0L
    isTRUE(n_pd >= min_pd && n_ct >= min_nph)
  })
  keys <- names(ok)[ok]
  keys[order(match(keys, SUBCLASS_KEY))]
}
qualifying_tiers <- function(d = pseudobulk_sample_table()) {
  ## subclasses analysed on their own (differential expression, enrichment, limma): >= MIN_PD PD and >= MIN_NPH NPH donors
  supported_subclasses(MIN_PD, MIN_NPH, d)
}
scored_subclasses <- function(d = pseudobulk_sample_table()) {
  ## subclasses with a GSVA score matrix (the weaker NPH requirement admits L5/6-TLE4 neurons as well)
  supported_subclasses(MIN_PD, 3L, d)
}
