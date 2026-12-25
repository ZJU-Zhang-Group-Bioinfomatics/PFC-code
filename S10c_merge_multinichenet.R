# S10c -- Export the MultiNicheNet prioritization tables
# Supplementary Methods S10 (Fig. 4B-D).
# In : output/S10b/multinichenet_output.rds (S10b)
# Out: <out dir>/mnn_prioritization_group_prioritization_tbl.csv, mnn_prioritization_sample_prioritization_tbl.csv, mnn_prioritization_group_prioritization_table_source.csv,
#       mnn_prioritization_ligand_activities_target_de_tbl.csv, grouping_tbl.csv
# Run: Rscript --vanilla R/S10c_merge_multinichenet.R output/S10b/multinichenet_output.rds output/S10c
# Packages: data.table

suppressMessages({ library(data.table) })
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L)
  stop("usage: Rscript --vanilla R/S10c_merge_multinichenet.R <multinichenet_output.rds> <out dir>", call. = FALSE)
out <- readRDS(args[1L]); out_dir <- args[2L]
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
say <- function(...) cat(..., "\n", sep = "")

## ---------- coverage: the ten qualifying subclasses as receivers and as senders ----------
pt <- out$prioritization_tables
group_tbl <- as.data.table(pt$group_prioritization_tbl)
receivers <- sort(unique(group_tbl$receiver)); senders <- sort(unique(group_tbl$sender))
stopifnot(length(receivers) == 10L, setequal(receivers, senders))
say("group prioritization table: ", nrow(group_tbl), " rows; receivers = ", length(receivers), " (", paste(receivers, collapse = ","),
    "); senders = ", length(senders))

## ---------- prioritization tables ----------
part_tbls <- c("group_prioritization_tbl", "sample_prioritization_tbl", "group_prioritization_table_source")
for (nm in part_tbls) {
  x <- as.data.table(pt[[nm]])
  fwrite(x, file.path(out_dir, paste0("mnn_prioritization_", nm, ".csv")))
  say("written: mnn_prioritization_", nm, ".csv (", nrow(x), " rows x ", ncol(x), " columns)")
}
lat <- as.data.table(pt$ligand_activities_target_de_tbl)
stopifnot(setequal(unique(lat$receiver), receivers))
fwrite(lat, file.path(out_dir, "mnn_prioritization_ligand_activities_target_de_tbl.csv"))
say("written: mnn_prioritization_ligand_activities_target_de_tbl.csv (", nrow(lat), " rows x ", ncol(lat), " columns)")

## ---------- sample grouping table ----------
gt <- as.data.table(out$grouping_tbl)
fwrite(gt, file.path(out_dir, "grouping_tbl.csv"))
say("written: grouping_tbl.csv (", nrow(gt), " samples)")
