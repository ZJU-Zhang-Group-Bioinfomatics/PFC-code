# S10a -- SingleCellExperiment for the MultiNicheNet analysis
# Supplementary Methods S10 (Fig. 4B-D).
# In : output/S03/annotated_matrix.h5ad (S03), data/clinical/donor_covariates.csv
# Out: <out dir>/single_cell_experiment.rds, sce_coldata.csv, subclass_donor_support.csv, celltype_names.csv, expressed_gene_thresholds.csv,
#       genes_all_zero.txt, genes_never_expressed.txt
# Run: Rscript --vanilla R/S10a_build_single_cell_experiment.R output/S03/annotated_matrix.h5ad output/S10a
# Packages: rhdf5, Matrix, SingleCellExperiment, data.table

suppressMessages({ library(rhdf5); library(Matrix); library(SingleCellExperiment); library(data.table) })
set.seed(20261206)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L)
  stop("usage: Rscript --vanilla R/S10a_build_single_cell_experiment.R <annotated_matrix.h5ad> <out dir>", call. = FALSE)
H5 <- args[1L]; out_dir <- args[2L]
donor_file <- file.path("data", "clinical", "donor_covariates.csv")
stopifnot(file.exists(H5), file.exists(donor_file))
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

MIN_CELLS_COMBO <- 20L     # a donor-subclass combination below this size contributes no sample
MIN_PD    <- 9L            # a subclass qualifies when at least this many PD donors ...
MIN_NPH   <- 4L            # ... and this many NPH donors have >= MIN_CELLS_COMBO nuclei
FRAC_CUTOFF    <- 0.05     # a gene is expressed in a sample when >= 5% of its nuclei carry a count
MIN_SAMPLE_PROP <- 0.5     # ... in at least this proportion of the samples of the smaller group
CH <- 12000000             # nonzero entries per streamed block
QUALIFYING <- c("Astrocytes", "ID2", "L2/3-CUX2", "L3-5-RORB", "Microglia-homeostatic",
                "OPCs", "Oligos-MOL", "PV", "SST", "VIP")   # the ten qualifying subclasses (Fig. 1E)

say <- function(...) cat(format(Sys.time(), "[%H:%M:%S]"), ..., "\n", sep = "")

## ---------- 1) metadata of the count matrix (no counts read yet) ----------
say("reading obs / var / indptr")
indptr <- h5read(H5, "X/indptr")
n_cells <- length(indptr) - 1L
nnz_total <- indptr[n_cells + 1L]
read_cat <- function(col) as.character(h5read(H5, file.path("obs", col, "categories")))[h5read(H5, file.path("obs", col, "codes")) + 1L]
donor_label <- read_cat("donor_label")
grp <- ifelse(read_cat("group") == "PD", "PD", "Control")       # the contrast of MultiNicheNet is PD against the control group
sub <- read_cat("subclass")
bc <- as.character(h5read(H5, file.path("obs", h5readAttributes(H5, "obs")$`_index`)))
var_genes <- as.character(h5read(H5, file.path("var", h5readAttributes(H5, "var")$`_index`)))
h5closeAll()
ngenes <- length(var_genes)
stopifnot(length(bc) == n_cells, length(sub) == n_cells, length(grp) == n_cells,
          !anyNA(donor_label), !anyDuplicated(var_genes))

## ---------- 2) donors ----------
dmap <- fread(donor_file, select = c("donor_label", "group"))
stopifnot(!anyDuplicated(dmap$donor_label), all(dmap$group %in% c("PD", "NPH")))
donors <- dmap$donor_label
grp_of <- setNames(dmap$group, dmap$donor_label)                          # PD / NPH per donor
in_cohort <- donor_label %in% donors        # nuclei of donors outside the donor table are left out
grp_expect <- unname(ifelse(grp_of[donor_label[in_cohort]] == "PD", "PD", "Control"))
stopifnot(all(grp[in_cohort] == grp_expect))   # the group of the matrix equals the donor table; NPH donors are the Control group
say(sprintf("%d nuclei x %d genes; %d nuclei of the %d donors of the cohort (%d PD, %d NPH)", n_cells, ngenes,
            sum(in_cohort), length(donors), sum(grp_of == "PD"), sum(grp_of == "NPH")))

## ---------- 3) cell type labels and the qualifying subclasses (from the nuclei counts) ----------
celltype_valid <- make.names(sub)
stopifnot(length(unique(celltype_valid)) == length(unique(sub)))   # make.names is one-to-one on the subclass names
subs_all <- sort(unique(sub))
name_map <- data.table(celltype_raw = subs_all, celltype_mnn = make.names(subs_all))
fwrite(name_map, file.path(out_dir, "celltype_names.csv"))
raw_of <- setNames(name_map$celltype_raw, name_map$celltype_mnn)

ct_n <- table(subclass = factor(sub, levels = subs_all), donor = factor(donor_label, levels = donors))
ge20 <- matrix(as.logical(ct_n >= MIN_CELLS_COMBO), nrow = nrow(ct_n), dimnames = dimnames(ct_n))
n_pd <- rowSums(ge20[, grp_of == "PD", drop = FALSE])
n_nph <- rowSums(ge20[, grp_of == "NPH", drop = FALSE])
qual_tab <- data.table(celltype_raw = subs_all,
                       nuclei_total = as.integer(rowSums(ct_n)),
                       nuclei_in_ge20_combos = as.integer(rowSums(ct_n * ge20)),
                       n_ge20_pd = as.integer(n_pd), n_ge20_nph = as.integer(n_nph))
qual_tab[, n_ge20_combos := n_ge20_pd + n_ge20_nph]
qual_tab[, qualifying := (n_ge20_pd >= MIN_PD & n_ge20_nph >= MIN_NPH)]
qual_tab[, celltype_mnn := make.names(celltype_raw)]
qual_raw <- qual_tab[qualifying == TRUE]$celltype_raw
stopifnot(setequal(qual_raw, QUALIFYING))
fwrite(qual_tab, file.path(out_dir, "subclass_donor_support.csv"))
say("qualifying subclasses, donors with >= 20 nuclei (PD/NPH): ",
    paste(sprintf("%s %d/%d", qual_tab[qualifying == TRUE]$celltype_raw, qual_tab[qualifying == TRUE]$n_ge20_pd,
                  qual_tab[qualifying == TRUE]$n_ge20_nph), collapse = "; "))

## ---------- 4) kept nuclei and donor-subclass combinations ----------
sample_id_all <- paste(celltype_valid, donor_label, sep = ".")
keep_cell <- (sub %in% qual_raw) & in_cohort & ge20[cbind(match(sub, subs_all), match(donor_label, donors))]
n_keep_cells <- sum(keep_cell)
keep_idx <- which(keep_cell)
cdn <- table(sample_id_all[keep_cell])
cd_key <- data.table(sample_id = names(cdn), n_nuclei = as.integer(cdn))
ct_of <- tapply(celltype_valid[keep_cell], sample_id_all[keep_cell], function(x) x[1])
grp_of_s <- tapply(grp[keep_cell], sample_id_all[keep_cell], function(x) x[1])
don_of <- tapply(donor_label[keep_cell], sample_id_all[keep_cell], function(x) x[1])
cd_key[, celltype := unname(ct_of[sample_id])]
cd_key[, group := unname(grp_of_s[sample_id])]
cd_key[, donor := unname(don_of[sample_id])]
cd_key[, donor_ord := match(donor, donors)]
setorder(cd_key, celltype, donor_ord)
cd_key[, donor_ord := NULL]
setcolorder(cd_key, c("sample_id", "celltype", "group", "donor", "n_nuclei"))
stopifnot(!anyDuplicated(cd_key$sample_id), all(cd_key$n_nuclei >= MIN_CELLS_COMBO),
          sum(cd_key$n_nuclei) == n_keep_cells,
          identical(sort(unique(cd_key$celltype)), sort(make.names(qual_raw))),
          all(cd_key$sample_id == paste(cd_key$celltype, cd_key$donor, sep = ".")))
fwrite(cd_key, file.path(out_dir, "sce_coldata.csv"))
say(sprintf("kept %d of %d nuclei (%.2f%%) in %d donor-subclass combinations with >= %d nuclei",
            n_keep_cells, n_cells, 100 * n_keep_cells / n_cells, nrow(cd_key), MIN_CELLS_COMBO))

## ---------- 5) streamed pass 1: gene totals of the cohort and per-combination sums ----------
## PB: sum of raw counts per (combination, gene); NZ: nuclei with a non-zero count per (combination, gene);
## CNT: stored entries per (combination, gene)
combo_col_all <- integer(n_cells)
combo_col_all[keep_cell] <- match(sample_id_all[keep_cell], cd_key$sample_id)
ncb <- nrow(cd_key)
PB   <- matrix(0, nrow = ncb, ncol = ngenes)
NZ   <- matrix(0, nrow = ncb, ncol = ngenes)
CNT  <- matrix(0, nrow = ncb, ncol = ngenes)
gtot <- numeric(ngenes)                       # gene totals over all nuclei of the cohort
n_explicit_zero <- 0L; n_non_integer <- 0L
cumnnz <- indptr[2:(n_cells + 1L)]
blk_end <- unique(c(findInterval(seq(CH, nnz_total, by = CH), cumnnz), n_cells))
blk_end <- blk_end[blk_end >= 1L]
say("pass 1: ", length(blk_end), " streamed blocks (", CH, " nonzeros each)")
a <- 1L; nb_done <- 0L
for (b in blk_end) {
  s0 <- indptr[a] + 1L; e0 <- indptr[b + 1L]
  dat <- as.numeric(h5read(H5, "X/data", index = list(s0:e0)))
  idx <- h5read(H5, "X/indices", index = list(s0:e0))
  cell_of <- rep(a:b, diff(indptr[a:(b + 1L)]))
  stopifnot(length(dat) == e0 - s0 + 1L, length(idx) == length(dat), length(cell_of) == length(dat),
            min(idx) >= 0L, max(idx) < ngenes)
  n_explicit_zero <- n_explicit_zero + sum(dat == 0)
  n_non_integer <- n_non_integer + sum(dat != round(dat))
  Am <- sparseMatrix(i = idx + 1L, j = cell_of - a + 1L, x = dat, dims = c(ngenes, b - a + 1L))
  gtot <- gtot + Matrix::rowSums(Am[, in_cohort[a:b], drop = FALSE])
  cg <- combo_col_all[a:b]; cg[cg == 0L] <- ncb + 1L
  G <- sparseMatrix(i = seq_len(b - a + 1L), j = cg, x = 1, dims = c(b - a + 1L, ncb + 1L))
  X1 <- Am; X1@x <- rep(1, length(Am@x))
  Xnz <- Am; Xnz@x <- as.numeric(Am@x > 0)
  PB  <- PB  + (as.matrix(t(Am %*% G)))[seq_len(ncb), , drop = FALSE]
  CNT <- CNT + (as.matrix(t(X1 %*% G)))[seq_len(ncb), , drop = FALSE]
  NZ  <- NZ  + (as.matrix(t(Xnz %*% G)))[seq_len(ncb), , drop = FALSE]
  rm(Am, X1, Xnz, G, dat, idx, cell_of, cg)
  a <- b + 1L; nb_done <- nb_done + 1L
  if (nb_done %% 4 == 0 || nb_done == length(blk_end))
    say(sprintf("pass 1: %d/%d blocks done (nuclei up to %d)", nb_done, length(blk_end), min(a - 1L, n_cells)))
}
h5closeAll()
stopifnot(a == n_cells + 1L, n_explicit_zero == 0L, n_non_integer == 0L)   # X holds raw integer counts
dimnames(PB) <- list(cd_key$sample_id, var_genes)
cnt_kept_cells <- as.integer(sum(as.numeric(diff(indptr)[keep_cell])))
cnt_per_combo <- tapply(diff(indptr)[keep_cell], sample_id_all[keep_cell], sum)
stopifnot(sum(as.numeric(rowSums(CNT))) == as.numeric(cnt_kept_cells),
          all(as.numeric(rowSums(CNT)) == as.numeric(cnt_per_combo[cd_key$sample_id])))
say(sprintf("pass 1 done: X total counts = %.0f; stored entries = %d; stored entries in the kept nuclei = %d",
            sum(gtot), nnz_total, cnt_kept_cells))

## ---------- 6) all-zero genes (over all nuclei of the cohort) ----------
zero_genes <- var_genes[gtot == 0]
writeLines(zero_genes, file.path(out_dir, "genes_all_zero.txt"))

## ---------- 7) expressed-gene filter ----------
## A gene is expressed in a donor-subclass combination when >= 5% of its nuclei carry a non-zero count;
## within a cell type a gene passes when it is expressed in >= 0.5 * min(n_PD, n_Control) combinations
## (at least two). The kept genes are the union of the passing genes over the ten cell types.
frac <- NZ / cd_key$n_nuclei            # (combination, gene): fraction of nuclei with non-zero count
expr_mat <- frac >= FRAC_CUTOFF         # logical (combination, gene)
colnames(expr_mat) <- var_genes
rownames(expr_mat) <- cd_key$sample_id
union_expr <- rep(FALSE, ngenes)
thr_tab <- data.table(celltype = character(), thr_samples = numeric(), min_samples = numeric(),
                      n_pd = integer(), n_control = integer(), n_genes_expressed = integer())
for (ct in sort(unique(cd_key$celltype))) {
  n_pd_ct <- cd_key[celltype == ct & group == "PD", .N]
  n_ct_ct <- cd_key[celltype == ct & group == "Control", .N]
  thr <- MIN_SAMPLE_PROP * min(n_pd_ct, n_ct_ct)
  idx <- which(cd_key$celltype == ct)
  ## expr_mat is (combination x gene): the column sums give, per gene, the number of combinations of
  ## the cell type in which the gene is expressed
  n_expr_per_gene <- Matrix::colSums(expr_mat[idx, , drop = FALSE])
  stopifnot(length(n_expr_per_gene) == ngenes)
  hit <- n_expr_per_gene >= thr
  union_expr <- union_expr | hit
  min_samples <- max(thr, 2)
  thr_tab <- rbind(thr_tab, data.table(celltype = ct, thr_samples = thr, min_samples = min_samples,
                                       n_pd = n_pd_ct, n_control = n_ct_ct,
                                       n_genes_expressed = as.integer(sum(hit))))
}
fwrite(thr_tab, file.path(out_dir, "expressed_gene_thresholds.csv"))
drop_notexpr <- var_genes[gtot > 0 & !union_expr]
writeLines(drop_notexpr, file.path(out_dir, "genes_never_expressed.txt"))
keep_g <- (gtot > 0) & union_expr
genes_keep <- var_genes[keep_g]
stopifnot(!any(drop_notexpr %in% genes_keep), length(genes_keep) >= max(thr_tab$n_genes_expressed))
say(sprintf("genes: all-zero = %d; never expressed = %d; kept = %d of %d", length(zero_genes),
            length(drop_notexpr), length(genes_keep), ngenes))
say("expressed genes per cell type: ",
    paste(sprintf("%s %d (threshold %.1f)", thr_tab$celltype, thr_tab$n_genes_expressed, thr_tab$thr_samples), collapse = "; "))
rm(frac, expr_mat, NZ)

## ---------- 8) streamed pass 2: build the kept genes x kept nuclei matrix (CSC) ----------
kept_nnz <- as.integer(sum(as.numeric(CNT[, keep_g, drop = FALSE])))
cell_new <- integer(n_cells); cell_new[keep_idx] <- seq_len(n_keep_cells)
gmap <- integer(ngenes); gmap[keep_g] <- seq_len(sum(keep_g)) - 1L   # 0-based CSC row index
i_vec <- integer(kept_nnz); x_vec <- numeric(kept_nnz)
p_cnt <- integer(n_keep_cells)
say("pass 2: filling the count matrix (kept genes x kept nuclei); entries = ", kept_nnz)
a <- 1L; nb_done <- 0L; pos <- 0L; sorted_ok <- TRUE
for (b in blk_end) {
  s0 <- indptr[a] + 1L; e0 <- indptr[b + 1L]
  dat <- as.numeric(h5read(H5, "X/data", index = list(s0:e0)))
  idx <- h5read(H5, "X/indices", index = list(s0:e0))
  cell_of <- rep(a:b, diff(indptr[a:(b + 1L)]))
  same_cell <- which(cell_of[-1L] == cell_of[-length(cell_of)])
  if (length(same_cell) && !all(diff(idx)[same_cell] > 0L)) sorted_ok <- FALSE
  sel <- keep_g[idx + 1L] & keep_cell[cell_of]
  gi <- gmap[idx[sel] + 1L]; xv <- dat[sel]; ce <- cell_new[cell_of[sel]]
  offs <- seq_len(length(gi))
  i_vec[pos + offs] <- gi
  x_vec[pos + offs] <- xv
  p_cnt <- p_cnt + tabulate(ce, nbins = n_keep_cells)
  pos <- pos + length(gi)
  rm(dat, idx, cell_of, sel, gi, xv, ce, offs)
  a <- b + 1L; nb_done <- nb_done + 1L
  if (nb_done %% 6 == 0 || nb_done == length(blk_end)) say(sprintf("pass 2: %d/%d blocks done", nb_done, length(blk_end)))
}
h5closeAll()
stopifnot(pos == kept_nnz, sorted_ok)   # gene indices strictly increasing within every nucleus
p_vec <- c(0L, cumsum(p_cnt))
rm(p_cnt, gmap, cell_new, combo_col_all)
S <- new("dgCMatrix", i = i_vec, p = as.integer(p_vec), x = x_vec,
         Dim = c(length(genes_keep), n_keep_cells), Dimnames = list(genes_keep, bc[keep_idx]))
invisible(validObject(S))
rm(i_vec, x_vec, pos)
stopifnot(S@Dim[[2]] == n_keep_cells, S@Dim[[1]] == length(genes_keep), length(S@x) == kept_nnz,
          identical(rownames(S), genes_keep))
cs <- Matrix::colSums(S)
cnt_by_combo_cs <- tapply(as.numeric(cs), sample_id_all[keep_idx], sum)
stopifnot(all(abs(as.numeric(cnt_by_combo_cs[cd_key$sample_id]) - rowSums(PB[, keep_g, drop = FALSE])) < 1e-6))
cnt_cell_p <- diff(S@p)
cnt_by_combo_p <- tapply(cnt_cell_p, sample_id_all[keep_idx], sum)
stopifnot(all(as.numeric(cnt_by_combo_p[cd_key$sample_id]) == as.numeric(rowSums(CNT[, keep_g, drop = FALSE]))))
rm(cs, cnt_cell_p, cnt_by_combo_cs, cnt_by_combo_p, CNT)

## ---------- 9) SingleCellExperiment ----------
cd <- DataFrame(sample_id = sample_id_all[keep_idx], celltype = celltype_valid[keep_idx],
                group = grp[keep_idx], donor = donor_label[keep_idx])
sce <- SingleCellExperiment(assays = list(counts = S), colData = cd)
rm(S, cd)
if (is.null(colnames(sce))) colnames(sce) <- bc[keep_idx]
cdv <- colData(sce)
stopifnot(identical(colnames(cdv), c("sample_id", "celltype", "group", "donor")),
          !anyNA(cdv$sample_id), !anyNA(cdv$celltype), !anyNA(cdv$group), !anyNA(cdv$donor),
          all(cdv$sample_id == paste(cdv$celltype, cdv$donor, sep = ".")),
          identical(colnames(sce), bc[keep_idx]),
          identical(sort(unique(as.character(cdv$celltype))), sort(make.names(qual_raw))),
          identical(rownames(sce), genes_keep))
x2 <- counts(sce)
stopifnot(all(diff(x2@p) > 0L), all(x2@x > 0), all(x2@x == round(x2@x)))   # positive integer counts; every nucleus has counts
rm(x2)
saveRDS(sce, file.path(out_dir, "single_cell_experiment.rds"))
say(sprintf("SingleCellExperiment saved: %d genes x %d nuclei; %d sample_ids (cell type x donor) in %d cell types",
            nrow(sce), ncol(sce), length(unique(cdv$sample_id)), length(unique(cdv$celltype))))
say("output: ", file.path(out_dir, "single_cell_experiment.rds"))
