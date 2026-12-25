# S10b -- Prioritize ligand-receptor pairs with MultiNicheNet
# Supplementary Methods S10 (Fig. 4B-D).
# In : output/S10a/single_cell_experiment.rds (S10a); <priors_dir> with the MultiNicheNet prior networks lr_network_human_21122021.rds and
#       ligand_target_matrix_nsga2r_final.rds (not part of this repository)
# Out: <out dir>/multinichenet_output.rds, <out dir>/prioritization_<table>.csv
# Run: Rscript --vanilla R/S10b_run_multinichenet.R output/S10a/single_cell_experiment.rds <priors_dir> output/S10b   (several hours)
# Packages: multinichenetr, SingleCellExperiment, data.table

suppressMessages({ library(multinichenetr); library(data.table); library(SingleCellExperiment) })
set.seed(20261206)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L)
  stop("usage: Rscript --vanilla R/S10b_run_multinichenet.R <single_cell_experiment.rds> <priors_dir> <out dir>", call. = FALSE)
sce <- readRDS(args[1L]); priors_dir <- args[2L]; out_dir <- args[3L]
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
stopifnot(identical(colnames(colData(sce)), c("sample_id", "celltype", "group", "donor")))

say <- function(...) cat(format(Sys.time(), "[%H:%M:%S]"), ..., "\n", sep = "")
say("SingleCellExperiment: ", nrow(sce), " genes x ", ncol(sce), " nuclei; donors = ", length(unique(sce$donor)),
    "; cell types = ", length(unique(sce$celltype)), "; groups = ",
    paste(names(table(sce$group)), table(sce$group), sep = ":", collapse = " "))

## senders and receivers: the cell types of the experiment (the ten qualifying subclasses)
senders_oi <- sort(unique(as.character(sce$celltype)), method = "radix")
receivers_oi <- senders_oi
stopifnot(length(senders_oi) == 10L, "SST" %in% senders_oi)
say("senders = receivers = ", paste(senders_oi, collapse = ", "))

## prior knowledge: ligand-receptor network and ligand-target matrix
lr <- as.data.table(readRDS(file.path(priors_dir, "lr_network_human_21122021.rds")))
lr <- lr[, .(ligand = from, receptor = to, database)]
ltm <- readRDS(file.path(priors_dir, "ligand_target_matrix_nsga2r_final.rds"))
say("priors: ligand-receptor network with ", nrow(lr), " pairs; ligand-target matrix ", paste(dim(ltm), collapse = " x "))

contrasts_oi <- c("'PD-Control'")
contrast_tbl <- data.table(contrast = "PD-Control", group = "PD")
invisible(gc(verbose = FALSE, full = TRUE))
t0 <- Sys.time()
out <- multi_nichenet_analysis(
  sce = sce,
  celltype_id = "celltype",
  sample_id = "donor",
  group_id = "group",
  batches = NA,
  covariates = NA,
  lr_network = lr,
  ligand_target_matrix = ltm,
  contrasts_oi = contrasts_oi,
  contrast_tbl = contrast_tbl,
  senders_oi = senders_oi, receivers_oi = receivers_oi,
  fraction_cutoff = 0.05, min_sample_prop = 0.5, scenario = "regular",
  ligand_activity_down = FALSE,
  assay_oi_pb = "counts", fun_oi_pb = "sum", de_method_oi = "edgeR",
  min_cells = 20, logFC_threshold = 0.5, p_val_threshold = 0.05,
  p_val_adj = FALSE, empirical_pval = TRUE, top_n_target = 250,
  verbose = TRUE, n.cores = 1, return_lr_prod_matrix = FALSE,
  findMarkers = FALSE, top_n_LR = 2500
)
mins <- round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)
say("multi_nichenet_analysis finished in ", mins, " min")

## cell types present in the group prioritization table
group_tbl <- as.data.table(out$prioritization_tables$group_prioritization_tbl)
stopifnot(setequal(unique(group_tbl$receiver), receivers_oi), setequal(unique(group_tbl$sender), senders_oi))
say("group prioritization table: ", nrow(group_tbl), " rows; ", length(unique(group_tbl$receiver)), " receivers; ",
    length(unique(group_tbl$sender)), " senders")

## the full result object and its prioritization tables
saveRDS(out, file.path(out_dir, "multinichenet_output.rds"))
pt <- out$prioritization_tables
for (nm in names(pt)) fwrite(as.data.table(pt[[nm]]), file.path(out_dir, paste0("prioritization_", nm, ".csv")))
say("output: ", file.path(out_dir, "multinichenet_output.rds"), " and ", length(pt), " prioritization tables")
