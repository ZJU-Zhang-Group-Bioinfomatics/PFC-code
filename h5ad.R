# h5ad.R -- AnnData files (h5ad) read and written with rhdf5: the count matrix (CSR) and its annotation.
# Sourced by R/S03_export_annotated_matrix.R, R/S05_pseudobulk.R and R/S07b_sst_subcluster_pseudobulk.R.
# Package: rhdf5

suppressPackageStartupMessages(library(rhdf5))

h5_nodes <- function(file) {                        # every node of the file: path, storage class, dimensions
  l <- h5ls(file, recursive = TRUE)
  data.frame(path = sub("^/+", "", paste0(l$group, "/", l$name)), class = l$dclass, dim = l$dim, stringsAsFactors = FALSE)
}
h5_text <- function(file, name) as.character(h5read(file, name))
h5_column <- function(file, nodes, group, name) {   # a column of the obs or var table: strings, or a categorical (categories + codes)
  if (file.path(group, name, "categories") %in% nodes$path) {
    codes <- h5read(file, file.path(group, name, "codes"))
    out <- rep(NA_character_, length(codes))
    out[codes >= 0] <- h5_text(file, file.path(group, name, "categories"))[codes[codes >= 0] + 1L]
    return(out)
  }
  h5_text(file, file.path(group, name))
}
h5_index_name <- function(file, group) as.character(h5readAttributes(file, group)[["_index"]])

read_matrix <- function(file) {                     # cell ids, genes, the obs columns and the row pointers of a count matrix
  nodes <- h5_nodes(file)
  stopifnot(file.path("X", "data") %in% nodes$path, as.character(h5readAttributes(file, "X")[["encoding-type"]]) == "csr_matrix")
  shape <- as.numeric(h5readAttributes(file, "X")[["shape"]])
  indptr <- as.numeric(h5read(file, "X/indptr"))
  stopifnot(length(indptr) == shape[1] + 1L, indptr[1] == 0,
            indptr[length(indptr)] == as.numeric(nodes$dim[match("X/data", nodes$path)]))
  list(file = file, cell = h5_column(file, nodes, "obs", h5_index_name(file, "obs")), gene = h5_column(file, nodes, "var", h5_index_name(file, "var")),
       nodes = nodes, shape = shape, indptr = indptr,
       obs = function(col) h5_column(file, nodes, "obs", col))
}

count_blocks <- function(m, max_entries = 25e6) {     # the nuclei that close a block of at most max_entries stored entries
  ends <- m$indptr[-1L]
  steps <- if (tail(ends, 1) > max_entries) seq(max_entries, tail(ends, 1), by = max_entries) else numeric(0)
  c(pmin(findInterval(steps, ends) + 1L, length(ends)), length(ends))
}
read_counts <- function(m, rows) {                  # counts of the contiguous nuclei rows (1-based): gene, nucleus, value
  stopifnot(all(diff(rows) == 1L))
  lo <- m$indptr[rows[1]] + 1L; hi <- m$indptr[tail(rows, 1) + 1L]
  list(gene = h5read(m$file, "X/indices", index = list(lo:hi)) + 1L,
       nucleus = rep(seq_along(rows), diff(m$indptr[c(rows, tail(rows, 1) + 1L)])),
       value = as.numeric(h5read(m$file, "X/data", index = list(lo:hi))))
}

## ---- writing (AnnData 0.1.0 file, dataframe 0.2.0, csr_matrix 0.1.0) ----------------------------
h5_set_string <- function(file, object, name, value, scalar = TRUE)   # a string attribute of a group or dataset
  invisible(rhdf5::h5writeAttribute(value, file, name, h5loc = object, variableLengthString = TRUE, encoding = "UTF-8", asScalar = scalar))
h5_write_string_array <- function(file, name, values) {   # a dataset of variable-length UTF-8 strings
  invisible(h5createDataset(file, name, dims = length(values), storage.mode = "character", encoding = "UTF-8"))
  h5write(as.character(values), file, name)
}
h5_write_strings <- function(file, name, values) {         # a string column of a dataframe (AnnData encoding "string")
  h5_write_string_array(file, name, values)
  h5_set_string(file, name, "encoding-type", "string")
  h5_set_string(file, name, "encoding-version", "0.2.0")
}
h5_write_categorical <- function(file, name, values) {
  values <- as.character(values)
  levels <- sort(unique(values), method = "radix")   # code-point order, as in AnnData
  invisible(h5createGroup(file, name))
  h5_set_string(file, name, "encoding-type", "categorical")
  h5_set_string(file, name, "encoding-version", "0.2.0")
  invisible(rhdf5::h5writeAttribute(FALSE, file, "ordered", h5loc = name, asScalar = TRUE))
  h5_write_string_array(file, file.path(name, "categories"), levels)
  h5write(as.integer(match(values, levels) - 1L), file, file.path(name, "codes"))
}
h5_write_empty_column_order <- function(file, object) {   # the table has no columns besides its index
  fid <- H5Fopen(normalizePath(file, winslash = "/")); oid <- H5Oopen(fid, object)
  on.exit({ H5Oclose(oid); H5Fclose(fid) }, add = TRUE)
  invisible(h5createAttribute(oid, "column-order", dims = 0, storage.mode = "character", encoding = "UTF-8"))
}
h5_precision <- function(file, name) {              # bits of the floating-point values of a dataset
  fid <- H5Fopen(normalizePath(file, winslash = "/"), flags = "H5F_ACC_RDONLY"); did <- H5Dopen(fid, name)
  bits <- H5Tget_precision(H5Dget_type(did)); H5Dclose(did); H5Fclose(fid)
  bits
}
h5_tidy <- function(file) {                         # rhdf5 marks the datasets it writes; the mark is not part of the AnnData layout
  for (p in h5_nodes(file)$path)
    if ("rhdf5-NA.OK" %in% names(h5readAttributes(file, p))) h5deleteAttribute(file, p, "rhdf5-NA.OK")
  invisible(NULL)
}
