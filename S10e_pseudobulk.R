# S10e -- Donor-level pseudobulk expression (log1p counts per million) of the qualifying subclasses
# Supplementary Methods S10 (Fig. 4B-D).
# In : data/pseudobulk/ (S05), data/clinical/donor_covariates.csv
# Out: <out dir>/pseudobulk_log1p_cpm.csv.gz (genes x combinations), <out dir>/pseudobulk_coldata.csv
# Run: Rscript --vanilla R/S10e_pseudobulk.R data/pseudobulk/pseudobulk_subclass.csv.gz data/pseudobulk/pseudobulk_sample_table.csv data/clinical/donor_covariates.csv output/S10e
# Packages: data.table

source("R/00_setup.R")
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L)
  stop("Usage: Rscript --vanilla R/S10e_pseudobulk.R <pseudobulk counts csv.gz> <pseudobulk sample table csv> <donor covariates csv> <out dir>", call. = FALSE)
counts_p <- args[1]; sample_p <- args[2]; donor_p <- args[3]; outd <- args[4]
dir.create(outd, showWarnings = FALSE, recursive = TRUE)

## ---- donors: table order; group PD / NPH ----
dmap <- fread(donor_p)
stopifnot(!anyDuplicated(dmap$donor_label), all(dmap$group %in% c("PD", "NPH")))
donors <- dmap$donor_label
grp_of <- setNames(dmap$group, donors)

## ---- donor-subclass combinations with >= MIN_NUCLEI nuclei, and the qualifying subclasses ----
st <- fread(sample_p)
st <- st[!is.na(n_nuclei) & n_nuclei >= MIN_NUCLEI]
stopifnot(!anyDuplicated(st$col), all(st$donor_label %in% donors), all(st$col == paste(st$subclass, st$donor_label, sep = "|")))
ct <- table(subclass = st$subclass, donor_label = factor(st$donor_label, levels = donors))
ge20 <- ct > 0                                            # the donor has >= MIN_NUCLEI nuclei in the subclass
n_pd <- rowSums(ge20[, grp_of == "PD", drop = FALSE]); n_nph <- rowSums(ge20[, grp_of == "NPH", drop = FALSE])
qual <- sort(rownames(ct)[n_pd >= MIN_PD & n_nph >= MIN_NPH], method = "radix")
combos <- rbindlist(lapply(qual, function(s) data.table(subclass = s, donor_label = donors[ge20[s, ]])))
comb_names <- paste(combos$subclass, combos$donor_label, sep = "|")
n_nuc <- st[combos, on = .(subclass, donor_label)]$n_nuclei
cat(sprintf("ten qualifying subclasses (>= %d PD and >= %d NPH donors with >= %d nuclei): %s; combinations with >= %d nuclei = %d; nuclei in them = %d\n",
            MIN_PD, MIN_NPH, MIN_NUCLEI, paste(sprintf("%s %d/%d", qual, n_pd[qual], n_nph[qual]), collapse = "; "), MIN_NUCLEI, nrow(combos), sum(n_nuc)))

## ---- pseudobulk counts of the combinations ----
cnt <- fread(counts_p)
stopifnot(names(cnt)[1] == "gene", !anyDuplicated(cnt$gene), all(comb_names %in% names(cnt)))
pb <- t(as.matrix(cnt[, comb_names, with = FALSE])); storage.mode(pb) <- "double"   # combinations x genes
cat(sprintf("count matrix read: %d genes x %d combinations; total counts = %d\n", ncol(pb), nrow(pb), round(sum(pb))))
stopifnot(all(pb >= 0), all(pb == round(pb)))             # non-negative integers

## ---- counts per million -> log1p ----
libsize <- rowSums(pb)
stopifnot(all(libsize > 0))
log1p_cpm <- log1p(pb / libsize * 1e6)
coldata <- data.table(col = comb_names, subclass = combos$subclass, donor_label = combos$donor_label,
                      group = ifelse(grp_of[combos$donor_label] == "PD", "PD", "Control"), n_nuclei = n_nuc, libsize_counts = libsize)

## ---- write; the written matrix must round-trip exactly ----
out_csv <- file.path(outd, "pseudobulk_log1p_cpm.csv.gz")
log_df <- as.data.table(matrix(sprintf("%.17g", t(log1p_cpm)), nrow = ncol(pb)))   # genes x combinations, 17 significant digits
setnames(log_df, comb_names)
log_df[, gene := cnt$gene]
setcolorder(log_df, c("gene", comb_names))
fwrite(log_df, out_csv, compress = "gzip")
fwrite(coldata, file.path(outd, "pseudobulk_coldata.csv"))
rb <- fread(out_csv)
stopifnot(identical(rb$gene, cnt$gene), identical(as.matrix(rb[, ..comb_names]), t(log1p_cpm)))
cat(sprintf("written: pseudobulk_log1p_cpm.csv.gz (%d genes x %d combinations, round-trip exact) and pseudobulk_coldata.csv (%d rows)\n",
            ncol(pb), nrow(pb), nrow(coldata)))
