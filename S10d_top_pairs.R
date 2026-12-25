# S10d -- The 20 highest-prioritized ligand-receptor pairs per direction
# Supplementary Methods S10 (Fig. 4B-D).
# In : <in dir>/mnn_prioritization_group_prioritization_tbl.csv, mnn_prioritization_group_prioritization_table_source.csv (S10c)
# Out: <out dir>/top20_receive.csv, top20_send.csv (the pairs of R/S10f_products_tests.R), top40_ranklist_receive.txt, top40_ranklist_send.txt
# Run: Rscript --vanilla R/S10d_top_pairs.R output/S10c output/S10d
# Packages: data.table

source("R/00_setup.R")
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: Rscript --vanilla R/S10d_top_pairs.R <in dir> <out dir>", call. = FALSE)
in_dir <- args[1]; out_dir <- args[2]
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

QUAL_MNN <- c("Astrocytes", "ID2", "L2.3.CUX2", "L3.5.RORB", "Microglia.homeostatic",
              "OPCs", "Oligos.MOL", "PV", "SST", "VIP")   # the ten qualifying subclasses (MultiNicheNet labels)
N_TOP <- 20L; N_LIST <- 40L
JOIN_COLS <- c("p_val_ligand", "p_adj_ligand", "lfc_ligand", "p_val_receptor", "p_adj_receptor", "lfc_receptor")

g <- fread(file.path(in_dir, "mnn_prioritization_group_prioritization_tbl.csv"))
src <- fread(file.path(in_dir, "mnn_prioritization_group_prioritization_table_source.csv"))
cat(sprintf("[input] merged group table: %d rows; receivers=%d; senders=%d; rows with receiver==sender==SST (self loop): %d\n",
            nrow(g), uniqueN(g$receiver), uniqueN(g$sender), sum(g$sender == "SST" & g$receiver == "SST")))
stopifnot(!anyDuplicated(g$id), setequal(unique(g$receiver), QUAL_MNN), setequal(unique(g$sender), QUAL_MNN),
          all(g$group == "PD"), all(g$top_group == "PD"))

## ---- source-table join (first row per id); the DE columns must be constant within id ----
stopifnot(all(src$id %in% g$id), all(g$id %in% src$id))
const <- src[, lapply(.SD, function(x) uniqueN(x) <= 1L), by = id, .SDcols = JOIN_COLS]
stopifnot(all(const[, ..JOIN_COLS]))
src_first <- src[!duplicated(id)]

## ---- the rank list as a fixed-width text table: columns right-aligned, one space apart; numbers with six
## ---- decimals, trailing zeros cut off equally over the column ----
fixed_table <- function(d) {
  cols <- lapply(d, function(x) {
    if (!is.double(x)) return(as.character(x))
    s <- sprintf("%.6f", x)
    if (any(abs(x) > 0 & abs(x) < 1e-6) || (max(nchar(s)) > 12L && any(abs(x) > 1e6))) return(sprintf("%.6e", x))   # values too small or too long
    num <- grepl("^[+-]?[0-9]+\\.[0-9]+$", s)
    while (any(num) && all(endsWith(s[num], "0"))) s[num] <- substr(s[num], 1L, nchar(s[num]) - 1L)
    sub("\\.$", ".0", s)
  })
  w <- pmax(nchar(names(d)), vapply(cols, function(s) max(nchar(s)), integer(1)))
  pad <- function(v) format(v, width = w, justify = "right")
  cells <- rbind(pad(names(d)), do.call(rbind, lapply(seq_len(nrow(d)), function(i) pad(vapply(cols, `[`, character(1), i)))))
  apply(cells, 1L, paste, collapse = " ")
}

## ---- sort the candidate edges, write the first N_TOP and the ranking down to N_LIST ----
select_top <- function(cand, label) {
  cand <- copy(cand)
  setorder(cand, -prioritization_score, id)
  stopifnot(nrow(cand) >= N_LIST)
  rank_list <- cand[seq_len(N_LIST), c(list(rank = seq_len(N_LIST)), .SD), .SDcols = c("id", "ligand", "receptor", "sender", "receiver", "prioritization_score", "fraction_expressing_ligand_receptor")]
  txt <- file.path(out_dir, sprintf("top%d_ranklist_%s.txt", N_LIST, label))
  top <- cand[seq_len(N_TOP)]
  partners <- table(top[[if (label == "receive") "sender" else "receiver"]]); partners <- partners[order(names(partners))]
  writeLines(c(sprintf("rank list (down to rank %d) for the %s candidate set: sorted by prioritization_score desc, id asc (stable)", N_LIST, label),
               sprintf("candidate set size = %d edges", nrow(cand)),
               fixed_table(rank_list),
               sprintf("ties at the cut (rank 20 score = %.17g; rank 21 score = %.17g; number of candidate edges with score > rank-20 score = %d; with score == rank-20 score = %d)",
                       cand$prioritization_score[N_TOP], cand$prioritization_score[N_TOP + 1L],
                       sum(cand$prioritization_score > cand$prioritization_score[N_TOP]), sum(cand$prioritization_score == cand$prioritization_score[N_TOP]))), txt)
  top[, display_rank := seq_len(N_TOP)]
  top[src_first[, c("id", JOIN_COLS), with = FALSE], on = "id", (JOIN_COLS) := mget(paste0("i.", JOIN_COLS))]
  scaled_cols <- c(grep("^scaled_", names(g), value = TRUE), "max_scaled_activity")
  top <- top[, c("display_rank", "id", "ligand", "receptor", "lr_interaction", "sender", "receiver", "prioritization_score", scaled_cols,
                 "fraction_expressing_ligand_receptor", JOIN_COLS, "top_group"), with = FALSE]
  fwrite(top, file.path(out_dir, sprintf("top20_%s.csv", label)))
  cat(sprintf("[%s] candidate edges = %d; top %d written to %s; ranks 1-%d listed in %s\n",
              label, nrow(cand), N_TOP, basename(file.path(out_dir, sprintf("top20_%s.csv", label))), N_LIST, basename(txt)))
  cat(sprintf("[%s] rank 1 = %s (score %.6f); rank %d = %s (score %.6f); rank %d = %s (score %.6g); partners in the top %d: %s\n",
              label, top$id[1], top$prioritization_score[1], N_TOP, top$id[N_TOP], top$prioritization_score[N_TOP], N_TOP + 1L,
              cand$id[N_TOP + 1L], cand$prioritization_score[N_TOP + 1L], N_TOP, paste(names(partners), partners, sep = "=", collapse = ", ")))
  top
}

recv_cand <- g[receiver == "SST" & sender != "SST"]
send_cand <- g[sender == "SST" & receiver != "SST"]
stopifnot(nrow(recv_cand) + nrow(send_cand) == sum(xor(g$receiver == "SST", g$sender == "SST")))
top_r <- select_top(recv_cand, "receive")
top_s <- select_top(send_cand, "send")
stopifnot(length(intersect(top_r$id, top_s$id)) == 0L, !anyDuplicated(top_r$id), !anyDuplicated(top_s$id),
          all(top_r$sender %in% QUAL_MNN), all(top_s$receiver %in% QUAL_MNN))
cat("receive and send sets are disjoint; 20 unique pairs each; all partners are qualifying subclasses\n")
