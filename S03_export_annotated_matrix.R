# S03 -- Export the annotated nuclei as the standard count matrix read by the single-nucleus steps
# Supplementary Methods S3.
# In : the annotated count matrix (built in S02-S03), data/clinical/donor_covariates.csv
# Out: <out.h5ad>   AnnData with X (CSR, nuclei x genes), obs (cell, donor_label, group, subclass, class), var (gene)
# Run: Rscript --vanilla R/S03_export_annotated_matrix.R <annotated.h5ad> <out.h5ad> [--subclass-column <name>] [--class-column <name>] [--donor-map <csv>]
#       --subclass-column, --class-column: obs columns with the labels (default subclass, class); --donor-map: two-column csv
#       (donor identifier, donor_label) that translates the donor identifiers of the matrix into PD1..PD11 and NPH1..NPH6 (not public)
# Packages: data.table, rhdf5

source("R/00_setup.R"); source("R/h5ad.R")
suppressPackageStartupMessages(library(data.table))

## ---- arguments ----
args <- commandArgs(trailingOnly = TRUE)
options <- c("--subclass-column" = "subclass", "--class-column" = "class", "--donor-map" = NA_character_)
positional <- rep(TRUE, length(args))
for (key in names(options)) {
  i <- which(args == key)
  if (length(i)) {
    if (length(i) > 1L || i[1] == length(args)) stop("Usage: Rscript --vanilla R/S03_export_annotated_matrix.R <annotated.h5ad> <out.h5ad> [--subclass-column <name>] [--class-column <name>] [--donor-map <csv>]", call. = FALSE)
    options[[key]] <- args[i + 1L]; positional[i:(i + 1L)] <- FALSE
  }
}
args <- args[positional]
if (length(args) != 2L || !file.exists(args[1]))
  stop("Usage: Rscript --vanilla R/S03_export_annotated_matrix.R <annotated.h5ad> <out.h5ad> [--subclass-column <name>] [--class-column <name>] [--donor-map <csv>]", call. = FALSE)
src <- args[1]; out <- args[2]
has_column <- function(m, col) file.path("obs", col) %in% m$nodes$path

## ---- annotation of every nucleus ----
m <- read_matrix(src)
for (col in c("donor", options[["--subclass-column"]], options[["--class-column"]]))
  if (!has_column(m, col)) stop("the matrix has no obs column '", col, "'", call. = FALSE)
donor_value <- m$obs("donor")
subclass <- m$obs(options[["--subclass-column"]])
cls <- m$obs(options[["--class-column"]])
barcode <- if (has_column(m, "barcode")) m$obs("barcode") else NULL
src_group <- if (has_column(m, "Group")) m$obs("Group") else NULL
genes <- m$gene
if (!is.na(options[["--donor-map"]])) {
  dm <- fread(options[["--donor-map"]])
  donor_label <- unname(setNames(as.character(dm[[2]]), as.character(dm[[1]]))[donor_value])
} else donor_label <- donor_value
cohort <- donor_covariates()
keep <- !is.na(donor_label) & donor_label %in% cohort$donor_label
missing <- setdiff(cohort$donor_label, unique(donor_label[keep]))
if (length(missing)) stop("donors of the cohort without nuclei in the matrix: ", paste(missing, collapse = ", "), call. = FALSE)
if (!all(keep)) message("nuclei of donors outside the cohort, left out: ", sum(!keep), " (", length(unique(donor_label[!keep])), " donors)")
donor_label <- donor_label[keep]; subclass <- subclass[keep]; cls <- cls[keep]
n_keep <- sum(keep)
group <- as.character(cohort$group[match(donor_label, cohort$donor_label)])
if (!is.null(src_group))                                 # the diagnosis group stored in the matrix must agree with the donor table
  stopifnot(all(ifelse(group == "PD", "PD", "Control") == src_group[keep]))
cells <- if (!is.null(barcode)) paste0(donor_label, "_", barcode[keep]) else sprintf("%s_%06d", donor_label, seq_len(n_keep) - 1L)
stopifnot(!anyDuplicated(cells), !anyDuplicated(genes))
message("nuclei ", n_keep, " (of ", m$shape[1], ") | genes ", m$shape[2], " | donors ", length(unique(donor_label)),
        " | subclasses ", length(unique(subclass)), " | classes ", length(unique(cls)))

## ---- counts of the kept nuclei (CSR rows copied in blocks) and annotation ----
new_ptr <- c(0, cumsum(diff(m$indptr)[keep]))
nnz <- tail(new_ptr, 1)
rows <- which(keep)
dir.create(dirname(out), showWarnings = FALSE, recursive = TRUE)
if (file.exists(out)) unlink(out)
invisible(h5createFile(out))
invisible(h5createGroup(out, "X"))
h5_set_string(out, "X", "encoding-type", "csr_matrix")
h5_set_string(out, "X", "encoding-version", "0.1.0")
invisible(h5writeAttribute(as.integer(c(n_keep, m$shape[2])), out, "shape", h5loc = "X"))
chunks <- min(nnz, 5e5)                                  # small chunks: the later steps read scattered single rows
float_type <- if (h5_precision(src, "X/data") == 32) "H5T_IEEE_F32LE" else "H5T_IEEE_F64LE"
invisible(h5createDataset(out, "X/data", dims = nnz, H5type = float_type, chunk = chunks, level = 4, shuffle = FALSE))
invisible(h5createDataset(out, "X/indices", dims = nnz, H5type = "H5T_STD_I32LE", chunk = chunks, level = 4, shuffle = FALSE))
invisible(h5createDataset(out, "X/indptr", dims = length(new_ptr), H5type = "H5T_STD_I64LE", level = 0, shuffle = FALSE))
h5write(new_ptr, out, "X/indptr")
for (a in seq(1L, n_keep, by = 5000L)) {
  b <- min(a + 4999L, n_keep)
  r <- rows[b]                                           # the kept nuclei a..b are the source rows rows[a]..r
  lo <- m$indptr[rows[a]] + 1L; hi <- m$indptr[r + 1L]
  sel <- rep(keep[rows[a]:r], diff(m$indptr[rows[a]:(r + 1L)]))
  o <- new_ptr[a] + 1L; o2 <- new_ptr[b + 1L]
  stopifnot(sum(sel) == o2 - o + 1L)
  h5write(as.numeric(h5read(src, "X/data", index = list(lo:hi)))[sel], out, "X/data", index = list(o:o2))
  h5write(as.integer(h5read(src, "X/indices", index = list(lo:hi)))[sel], out, "X/indices", index = list(o:o2))
}
invisible(h5createGroup(out, "obs"))
h5_set_string(out, "obs", "_index", "cell")
h5_set_string(out, "obs", "encoding-type", "dataframe")
h5_set_string(out, "obs", "encoding-version", "0.2.0")
invisible(h5writeAttribute(c("donor_label", "group", "subclass", "class"), out, "column-order", h5loc = "obs", variableLengthString = TRUE))
h5_write_strings(out, "obs/cell", cells)
h5_write_categorical(out, "obs/donor_label", donor_label)
h5_write_categorical(out, "obs/group", group)
h5_write_categorical(out, "obs/subclass", subclass)
h5_write_categorical(out, "obs/class", cls)
invisible(h5createGroup(out, "var"))
h5_set_string(out, "var", "_index", "gene")
h5_set_string(out, "var", "encoding-type", "dataframe")
h5_set_string(out, "var", "encoding-version", "0.2.0")
h5_write_empty_column_order(out, "var")
h5_write_strings(out, "var/gene", genes)
h5_set_string(out, "/", "encoding-type", "anndata")
h5_set_string(out, "/", "encoding-version", "0.1.0")
h5_tidy(out)
message("written: ", out, " | stored entries: ", nnz)
