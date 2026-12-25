# S07b -- Donor-level pseudobulk profiles of the SST subclusters
# Supplementary Methods S7 (input of S07c and of the SST subcluster model of S04).
# In : counts of the SST nuclei (python/S08a_cnmf.py, step prep), output/S07a/labels/ (python/S07a_sst_subclusters.py),
#       data/clinical/donor_covariates.csv
# Out: data/pseudobulk/sst_subcluster_pseudobulk.csv.gz (first column gene, then one column <subcluster>|<donor>),
#       data/pseudobulk/sst_subcluster_sample_table.csv, data/counts/sst_subcluster_counts_per_donor.csv
# Run: Rscript --vanilla R/S07b_sst_subcluster_pseudobulk.R output/S08a/data/cnmf_counts_sst.h5ad output/S07a/labels
# Packages: data.table, Matrix, rhdf5

source("R/00_setup.R"); source("R/h5ad.R")
suppressPackageStartupMessages({ library(data.table); library(Matrix) })
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L)
  stop("Usage: Rscript --vanilla R/S07b_sst_subcluster_pseudobulk.R output/S08a/data/cnmf_counts_sst.h5ad output/S07a/labels", call. = FALSE)

## ---- SST nuclei: counts, donor, subcluster of the primary partition ----
m <- read_matrix(args[1])
meta <- fread(file.path(dirname(args[1]), "cells_meta_sst.csv.gz"))
labels <- fread(file.path(args[2], "sst_subcluster_labels.csv"))
partition <- trimws(readLines(file.path(args[2], "primary_partition.txt"), warn = FALSE)[1])
labels <- labels[match(m$cell, labels$cell_id)]
stopifnot(!anyNA(labels$cell_id), identical(as.character(labels$donor_label), as.character(meta$donor_label)),
          identical(as.character(labels$group), as.character(meta$group)), partition %in% names(labels))
subcluster <- as.character(labels[[partition]])
donor <- as.character(labels$donor_label)
donors <- donor_covariates()$donor_label
stopifnot(all(donor %in% donors))
subclusters <- unique(subcluster)[order(as.integer(substring(unique(subcluster), 2)))]   # c1, c2, ...
log_step("SST nuclei ", m$shape[1], " | donors ", length(unique(donor)), " | primary partition ", partition,
         " with ", length(subclusters), " subclusters")

## ---- nuclei per subcluster and donor (subcluster-major order) ----
census <- as.data.table(table(donor = factor(donor, levels = donors), subcluster = factor(subcluster, levels = subclusters)))
setnames(census, "N", "n_nuclei")
census <- census[n_nuclei > 0L]
census[, group := GROUP_OF[as.character(donor)]]
setcolorder(census, c("donor", "group", "subcluster", "n_nuclei"))
for (d in c("counts", "pseudobulk")) dir.create(path(d), showWarnings = FALSE)
fwrite(census, path("counts", "sst_subcluster_counts_per_donor.csv"))

## ---- profiles with at least MIN_NUCLEI nuclei: the subcluster x donor units, then the whole-SST profile of every donor ----
st <- census[n_nuclei >= MIN_NUCLEI, .(subcluster = as.character(subcluster), donor_label = as.character(donor), group, n_nuclei)]
n_sst <- as.integer(table(factor(donor, levels = donors)))
st <- rbind(st, data.table(subcluster = "SST", donor_label = donors[n_sst >= MIN_NUCLEI], group = GROUP_OF[donors[n_sst >= MIN_NUCLEI]],
                           n_nuclei = n_sst[n_sst >= MIN_NUCLEI]))
st[, col := paste(subcluster, donor_label, sep = "|")]
st[, gate_ge20 := TRUE]
setcolorder(st, c("col", "subcluster", "donor_label", "group", "n_nuclei", "gate_ge20"))

## ---- column sums of the count matrix per profile ----
unit  <- match(paste(donor, subcluster, sep = "\r"), paste(st$donor_label, st$subcluster, sep = "\r"))   # the subcluster x donor profile
whole <- match(donor, st$donor_label[st$subcluster == "SST"])                                          # the whole-SST profile of the donor
whole <- ifelse(is.na(whole), NA, which(st$subcluster == "SST")[whole])
sums <- matrix(0, nrow = m$shape[2], ncol = nrow(st))
a <- 1L
for (b in count_blocks(m)) {
  x <- read_counts(m, a:b)
  u <- unit[a:b][x$nucleus]; w <- whole[a:b][x$nucleus]
  A <- sparseMatrix(i = c(x$gene[!is.na(u)], x$gene[!is.na(w)]), j = c(u[!is.na(u)], w[!is.na(w)]),
                    x = c(x$value[!is.na(u)], x$value[!is.na(w)]), dims = dim(sums))
  sums <- sums + as.matrix(A)
  a <- b + 1L
}
if (all(sums == round(sums))) sums <- round(sums)
pb <- as.data.table(sums)
setnames(pb, st$col)
pb[, gene := m$gene]
setcolorder(pb, c("gene", st$col))
fwrite(pb, path("pseudobulk", "sst_subcluster_pseudobulk.csv.gz"), compress = "gzip")
fwrite(st, path("pseudobulk", "sst_subcluster_sample_table.csv"))
log_step("profiles with >= ", MIN_NUCLEI, " nuclei: ", sum(st$subcluster != "SST"), " donor-subcluster units and ",
         sum(st$subcluster == "SST"), " whole-SST donor profiles")
print(dcast(census[, .(ge20 = sum(n_nuclei >= MIN_NUCLEI)), by = subcluster], . ~ subcluster, value.var = "ge20"))
