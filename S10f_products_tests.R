# S10f -- Donor-level ligand x receptor expression products and group tests for the 40 prioritized pairs
# Supplementary Methods S10 (Fig. 4B-D).
# In : output/S10e (S10e), output/S10d (S10d), data/clinical/donor_covariates.csv
# Out: <out dir>/receive_donor.csv (SST interneurons as receiver), send_donor.csv (SST interneurons as sender)
# Run: Rscript --vanilla R/S10f_products_tests.R output/S10e output/S10d data/clinical/donor_covariates.csv output/S10f
# Packages: data.table

suppressMessages({ library(data.table) })
set.seed(20261206)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L)
  stop("usage: Rscript --vanilla R/S10f_products_tests.R <pseudobulk dir> <pairs dir> <donor_covariates.csv> <out dir>", call. = FALSE)
pb_dir <- args[1L]; top_dir <- args[2L]; donor_file <- args[3L]; out_dir <- args[4L]
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
stop_unless <- function(cond, msg) { if (!isTRUE(cond)) stop(msg, call. = FALSE) }

## ---------- 0) donors ----------
dmap <- fread(donor_file, select = c("donor_label", "group"))
stop_unless(!anyDuplicated(dmap$donor_label) && all(dmap$group %in% c("PD", "NPH")), "donor table: donor_label must be unique and group must be PD or NPH")
d2g <- setNames(dmap$group, dmap$donor_label)
donors <- dmap$donor_label

## ---------- 1) pseudobulk (log1p counts per million) ----------
cd <- fread(file.path(pb_dir, "pseudobulk_coldata.csv"))
stop_unless(!anyDuplicated(cd$col) && all(cd$n_nuclei >= 20L) && all(cd$donor_label %in% donors),
            "pseudobulk column data: unique combinations, all with >= 20 nuclei, all donors known")
## the matrix is read as text and converted to double, so that every value is parsed exactly
csv <- fread(file.path(pb_dir, "pseudobulk_log1p_cpm.csv.gz"), colClasses = "character")
stop_unless(identical(names(csv)[-1L], cd$col), "pseudobulk matrix columns differ from the column data")
genes <- csv$gene
pb <- as.matrix(csv[, -1L]); storage.mode(pb) <- "double"
rm(csv); invisible(gc())
dimnames(pb) <- list(genes, cd$col)
stop_unless(!anyDuplicated(genes) && !anyNA(pb) && all(pb >= 0), "pseudobulk matrix: unique genes, no NA, all values >= 0")
cat(sprintf("pseudobulk matrix: %d genes x %d donor-subclass combinations\n", nrow(pb), ncol(pb)))
nuc_map <- setNames(as.integer(cd$n_nuclei), cd$col)
has_profile <- function(raw_sub, d) paste0(raw_sub, "|", d) %in% colnames(pb)

## ---------- 2) the 20 pairs per direction ----------
mnn2raw <- function(s) { x <- gsub("\\.", "-", s); x[x == "L2-3-CUX2"] <- "L2/3-CUX2"; x[x == "L3-5-RORB"] <- "L3-5-RORB"; x }
top_r <- fread(file.path(top_dir, "top20_receive.csv"))
top_s <- fread(file.path(top_dir, "top20_send.csv"))
stop_unless(nrow(top_r) == 20L && nrow(top_s) == 20L && !anyDuplicated(top_r$id) && !anyDuplicated(top_s$id) &&
            length(intersect(top_r$id, top_s$id)) == 0L, "20 unique pairs per set, and the two sets are disjoint")
stop_unless(all(top_r$receiver == "SST") && all(top_r$sender != "SST") && all(top_s$sender == "SST") && all(top_s$receiver != "SST"),
            "receive and send orientation, no self loop")
stop_unless(all(top_r$ligand %in% genes) && all(top_r$receptor %in% genes) && all(top_s$ligand %in% genes) && all(top_s$receptor %in% genes),
            "all ligand and receptor genes are in the pseudobulk")
stop_unless(all(c(top_r$sender, top_s$receiver) %in% c("Astrocytes", "ID2", "L2.3.CUX2", "L3.5.RORB", "Microglia.homeostatic", "OPCs", "Oligos.MOL", "PV", "VIP")),
            "the partners are the nine other qualifying subclasses")

## ---------- 3) per-donor products and Mann-Whitney U tests ----------
COLS <- c("block", "view", "exposure", "display_rank", "pair_id", "lr_interaction", "ligand", "receptor", "sender", "receiver",
          "donor", "donor_group", "pb_ligand", "pb_receptor", "donor_pb_prod", "sender_n_nuclei", "receiver_n_nuclei",
          "rank_prioritization_score", "p_adj_ligand", "n", "n_pd", "n_nph", "mean_PD", "mean_NPH", "diff_mean_PD_minus_NPH",
          "mwu_statistic_W", "mwu_p", "p_adj_BH_within_block20", "ties_present", "missing_cells", "note")
fmt <- function(x) vapply(x, function(v) if (is.na(v)) NA_character_ else sprintf("%.17g", v), "")
blank_row <- function() {
  r <- as.data.frame(matrix(NA_character_, nrow = 1L, ncol = length(COLS)), stringsAsFactors = FALSE)
  colnames(r) <- COLS
  r[c("display_rank", "sender_n_nuclei", "receiver_n_nuclei", "n", "n_pd", "n_nph")] <- NA_integer_
  r
}
build_view <- function(top, view, exposure) {
  long_rows <- list(); summ_rows <- list()
  k <- 0L; miss_total <- 0L
  for (i in seq_len(nrow(top))) {
    s_raw <- mnn2raw(top$sender[i]); r_raw <- mnn2raw(top$receiver[i])
    vpd <- c(); vnph <- c(); miss <- c(); ties_any <- FALSE
    for (d in donors) {
      col_l <- paste0(s_raw, "|", d); col_r <- paste0(r_raw, "|", d)
      if (!(col_l %in% colnames(pb))) miss <- c(miss, col_l)
      if (!(col_r %in% colnames(pb))) miss <- c(miss, col_r)
      if (!(col_l %in% colnames(pb)) || !(col_r %in% colnames(pb))) next   # no value (not zero-filled)
      v_l <- pb[top$ligand[i], col_l]; v_r <- pb[top$receptor[i], col_r]
      stop_unless(is.finite(v_l) && is.finite(v_r) && v_l >= 0 && v_r >= 0, paste(view, top$id[i], "finite non-negative values"))
      prod_v <- as.numeric(v_l) * as.numeric(v_r)
      stop_unless(prod_v >= 0, "product >= 0")
      k <- k + 1L
      r <- blank_row()
      r$block <- "donor_long"; r$view <- view; r$exposure <- exposure
      r$display_rank <- as.integer(i); r$pair_id <- top$id[i]
      r$lr_interaction <- top$lr_interaction[i]; r$ligand <- top$ligand[i]; r$receptor <- top$receptor[i]
      r$sender <- s_raw; r$receiver <- r_raw
      r$donor <- d; r$donor_group <- d2g[[d]]
      r$pb_ligand <- fmt(v_l); r$pb_receptor <- fmt(v_r); r$donor_pb_prod <- fmt(prod_v)
      r$sender_n_nuclei <- nuc_map[[col_l]]; r$receiver_n_nuclei <- nuc_map[[col_r]]
      r$rank_prioritization_score <- fmt(top$prioritization_score[i]); r$p_adj_ligand <- fmt(top$p_adj_ligand[i])
      long_rows[[k]] <- r
      if (d2g[[d]] == "PD") vpd <- c(vpd, prod_v) else vnph <- c(vnph, prod_v)
    }
    n_pd <- length(vpd); n_nph <- length(vnph); n <- n_pd + n_nph
    stop_unless(n == length(donors) - length(miss), "n == number of donors minus missing")
    ties_any <- anyDuplicated(c(vpd, vnph)) > 0L
    wt <- suppressWarnings(wilcox.test(vpd, vnph, alternative = "two.sided"))
    p <- as.numeric(wt$p.value); W <- as.numeric(unname(wt$statistic))
    stop_unless(is.finite(p) && p >= 0 && p <= 1, "p in [0,1]")
    miss_str <- paste(sort(unique(miss)), collapse = ";")
    note <- if (!length(miss)) sprintf("all %d donors contribute (%d PD / %d NPH); values = per-donor pseudobulk product (log1pCPM ligand x log1pCPM receptor)", n, n_pd, n_nph)
             else paste0("missing (donor lacks a >=20-nucleus profile in sender or receiver subclass) ", miss_str,
                         " -> n=", n, " (", n_pd, " PD / ", n_nph, " NPH); missing donors skipped, not zero-filled")
    s <- blank_row()
    s$block <- "lr_mwu_summary"; s$view <- view; s$exposure <- exposure
    s$display_rank <- as.integer(i); s$pair_id <- top$id[i]
    s$lr_interaction <- top$lr_interaction[i]; s$ligand <- top$ligand[i]; s$receptor <- top$receptor[i]
    s$sender <- s_raw; s$receiver <- r_raw
    s$rank_prioritization_score <- fmt(top$prioritization_score[i]); s$p_adj_ligand <- fmt(top$p_adj_ligand[i])
    s$n <- as.integer(n); s$n_pd <- as.integer(n_pd); s$n_nph <- as.integer(n_nph)
    s$mean_PD <- fmt(mean(vpd)); s$mean_NPH <- fmt(mean(vnph)); s$diff_mean_PD_minus_NPH <- fmt(mean(vpd) - mean(vnph))
    s$mwu_statistic_W <- fmt(W); s$mwu_p <- fmt(p); s$ties_present <- if (ties_any) "TRUE" else "FALSE"
    s$missing_cells <- miss_str; s$note <- note
    summ_rows[[i]] <- s
    miss_total <- miss_total + length(miss)
  }
  summ <- do.call(rbind, summ_rows)
  summ$p_adj_BH_within_block20 <- fmt(p.adjust(as.numeric(summ$mwu_p), method = "BH"))
  list(long = do.call(rbind, long_rows), summ = summ, miss_total = miss_total)
}
rec <- build_view(top_r, "receive", "SST_as_receiver")
snd <- build_view(top_s, "send", "SST_as_sender")

## ---------- 4) the missing donors are exactly those without a profile in both subclasses ----------
check_missing <- function(top, view) {
  for (i in seq_len(nrow(top))) {
    s_raw <- mnn2raw(top$sender[i]); r_raw <- mnn2raw(top$receiver[i])
    expected <- donors[!(has_profile(s_raw, donors) & has_profile(r_raw, donors))]
    got_row <- if (view == "receive") rec$summ$missing_cells[i] else snd$summ$missing_cells[i]
    # missing_cells lists "<subclass>|<donor>" entries; the donor is the text after the last "|" (subclass names may contain ".", "/" or "-")
    got <- if (nzchar(got_row)) unique(sub("^.*\\|", "", strsplit(got_row, ";", fixed = TRUE)[[1]])) else character(0)
    stop_unless(setequal(got, expected) && length(got) == length(expected), paste(view, top$id[i], "missing set == donors lacking a profile"))
    n_exp <- sum(has_profile(s_raw, donors) & has_profile(r_raw, donors))
    n_got <- if (view == "receive") rec$summ$n[i] else snd$summ$n[i]
    stop_unless(n_got == n_exp, paste(view, top$id[i], "n == donors with both profiles"))
  }
}
check_missing(top_r, "receive"); check_missing(top_s, "send")
long_all <- rbind(rec$long, snd$long)
stop_unless(!anyNA(long_all[, c("pb_ligand", "pb_receptor", "donor_pb_prod", "donor", "donor_group")]), "no NA in donor-level values")
stop_unless(all(as.numeric(long_all$donor_pb_prod) >= 0), "all products >= 0")
stop_unless(nrow(rec$long) == 20L * length(donors) - rec$miss_total && nrow(snd$long) == 20L * length(donors) - snd$miss_total, "long rows = 20 x donors - missing")
summ_all <- rbind(rec$summ, snd$summ)
stop_unless(!anyNA(as.numeric(summ_all$mwu_p)) && !anyNA(as.numeric(summ_all$p_adj_BH_within_block20)), "no NA in p / BH values")
stop_unless(all(as.numeric(rec$summ$p_adj_BH_within_block20) >= as.numeric(rec$summ$mwu_p) - 1e-15) &&
            all(as.numeric(snd$summ$p_adj_BH_within_block20) >= as.numeric(snd$summ$mwu_p) - 1e-15), "BH adjusted P >= P")

## ---------- 5) scope rows and output ----------
mk_scope <- function(view, n_long, miss_total, n_ties) {
  s <- blank_row()
  s$block <- "scope_summary"; s$view <- view; s$pair_id <- "(scope_summary)"
  s$n <- as.integer(n_long); s$ties_present <- as.character(n_ties); s$missing_cells <- as.character(miss_total)
  s$note <- paste0(
    "row set = the 20 highest-prioritized pairs of the ",
    if (view == "receive") "receive set (receiver == SST, sender in the other nine qualifying subclasses)" else "send set (sender == SST, receiver in the other nine qualifying subclasses)",
    " of the MultiNicheNet group table, by prioritization_score desc + id asc; values = donor-level pseudobulk log1pCPM (raw counts summed per subclass x donor over all genes, CPM, log1p; ",
    "only (subclass, donor) combinations with >= 20 nuclei), multiplied per donor (ligand in the sender x receptor in the receiver); ",
    "MWU engine = stats::wilcox.test(v_PD, v_NPH, alternative='two.sided') default settings (exact if no ties, else normal approximation with continuity correction); ",
    "BH = stats::p.adjust(method='BH') within each set of 20 pairs (receive / send separately; these adjusted P values do not cover the ",
    "prioritisation selection step); missing cells = donors lacking a >=20-nucleus pseudobulk profile in the sender or receiver subclass ",
    "(skipped, not zero-filled); candidate interactions may explain observed changes, no causal claim")
  s
}
df_r <- rbind(rec$long, rec$summ, mk_scope("receive", nrow(rec$long), rec$miss_total, sum(rec$summ$ties_present == "TRUE")))
df_s <- rbind(snd$long, snd$summ, mk_scope("send", nrow(snd$long), snd$miss_total, sum(snd$summ$ties_present == "TRUE")))
write.csv(df_r, file.path(out_dir, "receive_donor.csv"), row.names = FALSE, quote = TRUE, na = "")
write.csv(df_s, file.path(out_dir, "send_donor.csv"), row.names = FALSE, quote = TRUE, na = "")
report <- function(view, x) {
  sm <- x$summ
  cat(sprintf("[%s] long rows=%d (missing cells=%d); pairs with missing=%d; pairs with ties=%d; mean_PD > mean_NPH=%d/20; mwu_p<0.05=%d/20; BH<0.05=%d/20\n",
              view, nrow(x$long), x$miss_total, sum(sm$missing_cells != ""), sum(sm$ties_present == "TRUE"),
              sum(as.numeric(sm$diff_mean_PD_minus_NPH) > 0), sum(as.numeric(sm$mwu_p) < 0.05), sum(as.numeric(sm$p_adj_BH_within_block20) < 0.05)))
  for (i in seq_len(nrow(sm)))
    cat(sprintf("  %2d %-42s %-24s -> %-20s n=%2d (PD %2d / NPH %2d)  mean PD %7.3f  NPH %7.3f  P %.4g  BH %.4g\n",
                sm$display_rank[i], sm$pair_id[i], sm$sender[i], sm$receiver[i], sm$n[i], sm$n_pd[i], sm$n_nph[i],
                as.numeric(sm$mean_PD[i]), as.numeric(sm$mean_NPH[i]), as.numeric(sm$mwu_p[i]), as.numeric(sm$p_adj_BH_within_block20[i])))
}
report("receive", rec)
report("send", snd)
