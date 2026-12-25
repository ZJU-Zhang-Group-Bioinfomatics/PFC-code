# S05 -- Donor-level pseudobulk profiles from the annotated count matrix
# Supplementary Methods S5 (input of S04-S07 and S10).
# In : output/S03/annotated_matrix.h5ad (S03)
# Out: data/pseudobulk/pseudobulk_subclass.csv.gz (first column gene, then one column <subclass>|<donor>),
#       data/pseudobulk/pseudobulk_sample_table.csv, data/counts/nuclei_per_donor_subclass.tsv
# Run: Rscript --vanilla R/S05_pseudobulk.R output/S03/annotated_matrix.h5ad
# Packages: data.table, Matrix, rhdf5

source("R/00_setup.R"); source("R/h5ad.R")
suppressPackageStartupMessages({ library(data.table); library(Matrix) })
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: Rscript --vanilla R/S05_pseudobulk.R output/S03/annotated_matrix.h5ad", call. = FALSE)

NEURONAL <- c("L2/3-CUX2", "L3-5-RORB", "L5/6-THEMIS", "L5/6-TLE4", "PV", "SST", "VIP", "ID2", "LAMP5-NDNF", "LAMP5-NOS1", "CCK-RELN")

## ---- nuclei of the matrix; the cohort and the donor order (PD1..PD11, NPH1..NPH6) come from the donor table ----
m <- read_matrix(args[1])
donor <- m$obs("donor_label"); subclass <- m$obs("subclass"); cls <- m$obs("class")
donors <- donor_covariates()$donor_label
group_of <- setNames(ifelse(startsWith(donors, "PD"), "PD", "NPH"), donors)
stopifnot(!anyNA(donor), all(donor %in% donors), !anyNA(subclass), all(subclass %in% SUBCLASS_ORDER))
log_step("nuclei ", m$shape[1], " | genes ", m$shape[2], " | donors ", length(unique(donor)), " | subclasses ", length(unique(subclass)))

## ---- nuclei per donor and subclass ----
counts <- as.data.table(table(donor = donor, subclass = subclass, class = cls))
setnames(counts, "N", "n_nuclei")
counts <- counts[n_nuclei > 0L]
counts[, group := group_of[donor]]
counts[, d := match(donor, donors)]
setorder(counts, d, subclass)                       # donors in the order of the donor table, then subclass from a to z
counts[, d := NULL]
setcolorder(counts, c("donor", "group", "subclass", "class", "n_nuclei"))
for (d in c("counts", "pseudobulk")) dir.create(path(d), showWarnings = FALSE)
fwrite(counts, path("counts", "nuclei_per_donor_subclass.tsv"), sep = "\t")

## ---- donor-subclass units with at least MIN_NUCLEI nuclei ----
n_of <- setNames(counts$n_nuclei, paste(counts$donor, counts$subclass, sep = "\r"))
units <- rbindlist(lapply(SUBCLASS_ORDER, function(s) data.table(subclass = s, donor_label = donors)))
units[, n_nuclei := n_of[paste(donor_label, subclass, sep = "\r")]]
units <- units[!is.na(n_nuclei) & n_nuclei >= MIN_NUCLEI]
units[, col := paste(subclass, donor_label, sep = "|")]
unit_of <- setNames(seq_len(nrow(units)), paste(units$donor_label, units$subclass, sep = "\r"))
unit <- unname(unit_of[paste(donor, subclass, sep = "\r")])

## ---- column sums of the count matrix per unit (read in blocks of nuclei) ----
sums <- matrix(0, nrow = m$shape[2], ncol = nrow(units))
a <- 1L
for (b in count_blocks(m)) {
  x <- read_counts(m, a:b)
  keep <- !is.na(unit[a:b][x$nucleus])
  A <- sparseMatrix(i = x$gene[keep], j = unit[a:b][x$nucleus[keep]], x = x$value[keep], dims = dim(sums))
  sums <- sums + as.matrix(A)
  a <- b + 1L
}
if (all(sums == round(sums))) sums <- round(sums)
pb <- as.data.table(sums)
setnames(pb, units$col)
pb[, gene := m$gene]
setcolorder(pb, c("gene", units$col))
fwrite(pb, path("pseudobulk", "pseudobulk_subclass.csv.gz"), compress = "gzip")

## ---- sample table: every donor x subclass; included = at least MIN_NUCLEI nuclei ----
st <- rbindlist(lapply(seq_along(SUBCLASS_ORDER), function(i) {
  s <- SUBCLASS_ORDER[i]
  data.table(col = paste(s, donors, sep = "|"), subclass = s, skey = unname(SUBCLASS_KEY[[s]]), is_neuronal = s %in% NEURONAL,
             celltype_order = i, donor_label = donors, group = group_of[donors],
             n_nuclei = as.integer(ifelse(is.na(n_of[paste(donors, s, sep = "\r")]), 0L, n_of[paste(donors, s, sep = "\r")])))
}))
setnames(st, "skey", "key")
st[, included := n_nuclei >= MIN_NUCLEI]
fwrite(st, path("pseudobulk", "pseudobulk_sample_table.csv"))
log_step("pseudobulk profiles (>= ", MIN_NUCLEI, " nuclei): ", nrow(units), " donor-subclass units | nuclei covered: ", sum(units$n_nuclei))
