# Figure S8. Pathway enrichment (fgsea) and pathway-score differences (GSVA) across all cell types.
#
# Inputs : data/FigS8/  (result tables of the analysis steps in analysis/)
# Outputs: output/FigS8/  (PNG and PDF of each panel, plus the plotted values as CSV)
# Run    : from the package root,  Rscript --vanilla FigS8.R

set.seed(20261206)

# work from the package root whatever the calling directory
invisible(local({
  f <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  setwd(if (length(f)) dirname(normalizePath(sub("^--file=", "", f[1]), winslash = "/")) else getwd())
}))

## Panel A: fgsea normalised enrichment scores across cell types; panel B: GSVA log2 fold changes (PD vs NPH)
local({
  set.seed(20261206)

  suppressWarnings(silent_ok <- TRUE)
  PD_A <- "data/FigS8/FigS8A_fgsea_plotdata.csv"
  PD_B <- "data/FigS8/FigS8B_GSVA_plotdata.csv"
  CELLTYPECOL <- "data/FigS8/celltype_colours.csv"
  OUTDIR <- "output/FigS8"
  dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)

  STEM <- "FigS8_pathway_enrichment"
  DPI <- 300

  # measurement device: agg (systemfonts resolves Arial -> arial.ttf; metrics match render)
  tmp_meas_png <- tempfile(fileext = ".png")
  ragg::agg_png(tmp_meas_png, width = 8, height = 4, units = "in", res = 72,
                background = "white")

  SC <- 1.30
  TEXT_MULT <- 1.25            # font enlargement factor
  NCOLS <- 10
  NES_NORM <- 3.0
  LOGFC_NORM <- 0.8
  ROW_PITCH <- 6.4 * SC        # 8.32 mm
  PITCH <- (63.6 / 11.0) * SC  # 7.516364 mm
  GRID_W <- PITCH * NCOLS
  GAP_MM <- 3.0 * SC
  RIGHT_MM <- 1.5 * SC
  LEG_W_MM <- 48.0 * SC
  LABEL_X0 <- 2.5 * SC
  LABEL_RIGHT_PAD <- 1.8 * SC
  BOT_MM <- 16.8
  MIN_TOP_MM <- 26.8 * SC
  TOP_PAD_CELLTYPE <- 5.5 * SC
  TOP_BASE <- 4.9 * SC
  FDR <- 0.05
  LINE_GAP_MM <- 3.9
  MAX_LINES <- 3
  MINUS <- "\u2212"
  GEQ <- "\u2265"

  # font sizes (pt): initial -> x1.25
  FS_ROW  <- 7.3  * SC * TEXT_MULT   # 11.8625
  FS_CELLTYPE <- 7.4  * SC * TEXT_MULT   # 12.025
  FS_CBT  <- 7.4  * SC * TEXT_MULT   # 12.025  legend block titles
  FS_VAL  <- 7.0  * SC * TEXT_MULT   # 11.375  PD higher/lower + db keys
  FS_NOTE <- 7.2  * SC * TEXT_MULT
  FS_MUT  <- 6.5  * SC * TEXT_MULT   # 10.5625 muted notes / donor row
  FS_DBT  <- 6.9  * SC * TEXT_MULT   # 11.2125 db bar title
  FS_BAND <- 14.0 * TEXT_MULT        # 17.5    A/B band letters

  # stroke widths (pt), kept at family values
  LW_DOT <- 0.3 * SC; LW_NS <- 0.55 * SC; LW_DASH <- 1.0 * SC; LW_CB <- 0.55 * SC
  REF_LW <- 0.16 * SC

  COL_INK <- "#1A1A1A"; COL_MUTED <- "#555D66"
  COL_NS_EDGE <- "#8D96A0"; COL_NA_DASH <- "#8D96A0"
  COL_PD <- "#BC3C29"; COL_NPH <- "#0072B5"
  REF_FILL <- "#CFD5D8"; REF_EDGE <- "#8A929A"
  DB_INK <- c(HALLMARK = "#6A3D9A", KEGG_MEDICUS = "#0E7A52",
              REACTOME = "#99580A", GO_BP = "#2D52A8")
  DB_DISP <- c(HALLMARK = "HALLMARK", KEGG_MEDICUS = "KEGG",
               REACTOME = "REACTOME", GO_BP = "GO BP")
  TILE_Y0 <- 0.9 * SC; TILE_H <- 2.7 * SC; TICK_H <- 0.85 * SC
  TILE_TICK <- 0.45 * SC
  CB_W <- 3.4 * SC; CB_H <- 21.0 * SC
  REF_CX <- 2.8 * SC; REF_LX <- 6.8 * SC
  NS_KEY_DIAM <- 0.82 * SC
  MARGIN <- 6.0; PGAP <- 4.0; BAND <- 7.0

  nejm_stops_vals <- c(0, 0.25, 0.45, 0.5, 0.55, 0.75, 1)
  nejm_stops_hex <- c("#0072B5", "#67A7CB", "#CFE1EE", "#FFFFFF", "#EFD3CE", "#D8837A", "#BC3C29")
  nejm_rgb <- t(col2rgb(nejm_stops_hex, alpha = FALSE))
  nejm_color <- function(t) {
    t <- pmin(pmax(t, 0), 1)
    n <- length(t)
    out <- vapply(1:3, function(k) approx(nejm_stops_vals, nejm_rgb[, k], xout = t)$y,
                  numeric(n))
    if (n == 1) out <- matrix(out, nrow = 1)
    grDevices::rgb(out[, 1], out[, 2], out[, 3], maxColorValue = 255)
  }

  a <- read.csv(PD_A, fileEncoding = "UTF-8-BOM", check.names = FALSE, stringsAsFactors = FALSE)
  b <- read.csv(PD_B, fileEncoding = "UTF-8-BOM", check.names = FALSE, stringsAsFactors = FALSE)
  rows <- unique(a[, c("row_rank", "pathway_label", "database")])
  rows <- rows[order(rows$row_rank), ]
  N <- nrow(rows); stopifnot(N == 88)
  celltypes <- unique(a[, c("celltype_key", "celltype_label", "celltype_order", "col_index", "n_pd", "n_control")])
  celltypes <- celltypes[order(celltypes$col_index), ]
  tpal_all <- read.csv(CELLTYPECOL, stringsAsFactors = FALSE)
  celltypes$hex <- tpal_all$hex[match(celltypes$celltype_key, tpal_all$celltype)]

  w_mm <- function(s, fs, bold = FALSE) {
    g <- grid::textGrob(s, gp = grid::gpar(fontsize = fs, fontfamily = "Arial",
                                           fontface = if (bold) 2L else 1L))
    grid::convertWidth(grid::grobWidth(g), "mm", valueOnly = TRUE)
  }

  wrap_label <- function(label, fs, max_mm) {
    words <- strsplit(label, " ", fixed = TRUE)[[1]]
    lines <- character(0); cur <- ""
    for (w in words) {
      cand <- if (nzchar(cur)) paste(cur, w) else w
      if (w_mm(cand, fs) <= max_mm || !nzchar(cur)) cur <- cand
      else { lines <- c(lines, cur); cur <- w }
    }
    if (nzchar(cur)) lines <- c(lines, cur)
    stopifnot(length(lines) <= MAX_LINES)
    lines
  }

  # Arial text is left-aligned to the first label column; the enlarged
  FS_ROW_OLD <- 7.3 * SC
  pd_lines_old <- lapply(seq_len(N), function(i) {
    base <- (i - 1) * NCOLS + 1
    l <- c(a$row_label_line1[base], a$row_label_line2[base])
    l[nzchar(l)]
  })
  max_w_old <- max(unlist(lapply(pd_lines_old, function(l)
    vapply(l, w_mm, numeric(1), FS_ROW_OLD))))
  LEFT <- LABEL_X0 + max_w_old + LABEL_RIGHT_PAD
  W_PANEL <- LEFT + GRID_W + GAP_MM + LEG_W_MM + RIGHT_MM

  # render-scale wrap: budget = max_w_old -> rendered line widths stay <= max_w_old,
  #  neighbouring row labels, so long labels shrink to the largest fitting size)
  wrap_fs_for_label <- function(label, budget) {
    fs <- FS_ROW
    while (fs > 8.0) {
      lns <- wrap_label(label, fs, budget)
      if (length(lns) <= 2) return(list(fs = fs, lines = lns))
      fs <- fs - 0.05
    }
    list(fs = fs, lines = wrap_label(label, fs, budget))
  }
  wrapped_fit <- lapply(rows$pathway_label, wrap_fs_for_label, budget = max_w_old)
  wrapped <- lapply(wrapped_fit, `[[`, "lines")
  row_fs <- vapply(wrapped_fit, `[[`, numeric(1), "fs")

  # legend adaptive shrink guard: no legend text may exceed block width
  shrink_notes <- list()
  fs_fit <- function(s, fs, start_mm, block_mm, bold = FALSE) {
    w <- w_mm(s, fs, bold)
    if (start_mm + w <= block_mm - 0.9) return(fs)
    fs * (block_mm - 0.9 - start_mm) / w
  }
  NT2_NOTE <- "(no fgsea NES in MT-free tier run)"
  fs_nt2 <- fs_fit(NT2_NOTE, FS_MUT, REF_LX, LEG_W_MM)
  if (fs_nt2 < FS_MUT) shrink_notes[["nt2_note"]] <- fs_nt2
  # donor counts: enlarge but never let adjacent counts collide (budget PITCH - 1.6 mm)
  donor_w <- max(vapply(sprintf("%d|%d", celltypes$n_pd, celltypes$n_control), w_mm,
                        numeric(1), FS_MUT))
  FS_DONOR <- if (donor_w > PITCH - 1.6) FS_MUT * (PITCH - 1.6) / donor_w else FS_MUT
  if (FS_DONOR < FS_MUT) shrink_notes[["donor_counts"]] <- FS_DONOR
  db_title <- "Row label color (database):"
  db_title_w <- w_mm(db_title, FS_DBT, bold = TRUE)
  DB_XK <- db_title_w + 2.0 * SC   # shifted right of the enlarged title

  celltype_ext <- max(vapply(celltypes$celltype_label, function(l)
    (w_mm(l, FS_CELLTYPE) + FS_CELLTYPE * 0.352778 * 1.25) / sqrt(2.0), numeric(1)))
  TOP <- max(MIN_TOP_MM, TOP_BASE + celltype_ext + TOP_PAD_CELLTYPE)
  GRID_H <- N * ROW_PITCH
  H_PANEL <- BOT_MM + GRID_H + TOP
  W_PAGE <- MARGIN + W_PANEL + PGAP + W_PANEL + MARGIN
  H_PAGE <- MARGIN + BAND + H_PANEL + MARGIN
  R_MAX <- GRID_W / NCOLS / 2.0

  # legend stacks (row heights = family values, cloned)
  nlp_ref <- c(gsea = 44.415794, gsva = 2.462350)
  ref_gsea <- list(c(1e-2, "1e-2"), c(1e-10, "1e-10"), c(1e-30, "1e-30"))
  ref_gsva <- list(c(0.05, "0.05"), c(0.01, "0.01"))  # 0.001 dropped by family rule (caption)
  legend_stack <- function(mode) {
    rows_l <- list(
      list(kind = "text", tag = "cb_title", h = 4.6 * SC),
      list(kind = "text", tag = "pd_higher", h = 3.6 * SC),
      list(kind = "cb", h = CB_H),
      list(kind = "text", tag = "pd_lower", h = 4.0 * SC),
      list(kind = "text", tag = "leg_note", h = 4.2 * SC),
      list(kind = "text", tag = "leg_title", h = 4.2 * SC))
    refs <- if (mode == "gsea") ref_gsea else ref_gsva
    for (r in refs) {
      pv <- as.numeric(r[1]); lab <- r[2]
      rr <- R_MAX * sqrt((-log10(pv)) / nlp_ref[[mode]])
      rows_l <- c(rows_l, list(list(kind = "refkey", lab = lab, r = rr,
                                    h = max(4.6 * SC, 2 * rr + 1.6 * SC))))
    }
    rows_l <- c(rows_l, list(list(kind = "ns", h = 4.4 * SC)))
    if (mode == "gsea") {
      rows_l <- c(rows_l,
                  list(list(kind = "nt", h = 4.4 * SC)),
                  list(list(kind = "nt2", h = 2.8 * SC)))
    }
    rows_l
  }
  STACKS <- list(gsea = legend_stack("gsea"), gsva = legend_stack("gsva"))
  for (m in names(STACKS)) cat(sprintf("[legend] %s block_h=%.3f mm\n", m,
                                       sum(vapply(STACKS[[m]], `[[`, numeric(1), "h"))))

  # ---- drawing helpers ----
  mm_vport <- function(x0, y0, w, h) {  # x0,y0 = bottom-left in current (mm) coords
    grid::viewport(x = grid::unit(x0, "mm"), y = grid::unit(y0, "mm"),
                   width = grid::unit(w, "mm"), height = grid::unit(h, "mm"),
                   just = c("left", "bottom"))
  }
  draw_text <- function(s, x, y, fs, col = COL_INK, bold = FALSE,
                        hjust = 0, vjust = 0.5, rot = 0) {
    grid::grid.text(s, x = grid::unit(x, "mm"), y = grid::unit(y, "mm"),
                    hjust = hjust, vjust = vjust, rot = rot,
                    gp = grid::gpar(fontsize = fs, col = col, fontfamily = "Arial",
                                    fontface = if (bold) 2L else 1L, lineheight = 0.95))
  }
  draw_rect <- function(x, y, w, h, fill = NA, col = NA, lwd = 1) {
    grid::grid.rect(x = grid::unit(x, "mm"), y = grid::unit(y, "mm"),
                    width = grid::unit(w, "mm"), height = grid::unit(h, "mm"),
                    hjust = 0, vjust = 0,
                    gp = grid::gpar(fill = fill, col = col, lwd = lwd, lineend = "butt"))
  }
  draw_circle <- function(x, y, d, fill = NA, col = NA, lwd = 1) {
    grid::grid.circle(x = grid::unit(x, "mm"), y = grid::unit(y, "mm"),
                      r = grid::unit(d / 2, "mm"),
                      gp = grid::gpar(fill = fill, col = col, lwd = lwd))
  }
  draw_line <- function(x0, y0, x1, y1, col, lwd, round_cap = FALSE) {
    grid::grid.lines(x = grid::unit(c(x0, x1), "mm"), y = grid::unit(c(y0, y1), "mm"),
                     gp = grid::gpar(col = col, lwd = lwd,
                                     lineend = if (round_cap) "round" else "butt"))
  }

  value_lim <- function(mode) if (mode == "gsea") c(-NES_NORM, NES_NORM) else c(-LOGFC_NORM, LOGFC_NORM)

  draw_panel <- function(mode, pd) {
    lim <- value_lim(mode)
    cell_of <- function(i, j) {  # i = row_rank, j = col_index
      k <- which(pd$row_rank == i & pd$col_index == j)
      if (length(k) != 1) stop("cell not unique", i, j)
      pd[k, ]
    }
    # --- dot grid ---
    grid::pushViewport(mm_vport(LEFT, BOT_MM, GRID_W, GRID_H))
    for (i in seq_len(N)) {
      y <- (N - 1) - (i - 1) + 0.5 * 0  # row centers at 0..N-1 in axis units
      yc_mm <- ((N - 1) - (i - 1)) * ROW_PITCH + ROW_PITCH / 2
      for (j in seq_len(NCOLS)) {
        cx_mm <- (j - 0.5) * PITCH
        c <- cell_of(i, j)
        if (c$status == "nt") {
          draw_line(cx_mm - 0.16 * SC, yc_mm, cx_mm + 0.16 * SC, yc_mm,
                    COL_NA_DASH, LW_DASH, round_cap = TRUE)
        } else {
          dmm <- c$dot_diameter_mm
          if (c$status == "ns") {
            draw_circle(cx_mm, yc_mm, dmm, col = COL_NS_EDGE, lwd = LW_NS)
          } else {
            t <- (c$value - lim[1]) / (lim[2] - lim[1])
            draw_circle(cx_mm, yc_mm, dmm, fill = nejm_color(t),
                        col = COL_INK, lwd = LW_DOT)
          }
        }
      }
    }
    grid::popViewport()
    # --- row labels ---
    row_line_off <- LINE_GAP_MM  # mm between line centers
    grid::pushViewport(mm_vport(0, BOT_MM, W_PANEL, GRID_H))
    for (i in seq_len(N)) {
      yc_mm <- ((N - 1) - (i - 1)) * ROW_PITCH + ROW_PITCH / 2
      lns <- wrapped[[i]]
      k <- length(lns)
      ink_col <- DB_INK[[rows$database[i]]]
      for (li in seq_len(k)) {
        dy <- ((k - 1) / 2 - (li - 1)) * row_line_off
        draw_text(lns[li], LEFT - LABEL_RIGHT_PAD, yc_mm + dy, row_fs[i],
                  col = ink_col, hjust = 1, vjust = 0.5)
      }
    }
    grid::popViewport()
    grid::pushViewport(mm_vport(LEFT, BOT_MM + GRID_H, W_PANEL - LEFT - 0.8 * SC, TOP))
    for (j in seq_len(NCOLS)) {
      x_mm <- (j - 0.5) * PITCH
      draw_rect((j - 1) * PITCH, TILE_Y0, PITCH, TILE_H, fill = celltypes$hex[j])
      draw_line(x_mm, TILE_Y0 - TILE_TICK, x_mm, TILE_Y0, "#555D66", 0.60 * SC)
      draw_text(celltypes$celltype_label[j], x_mm - 0.55 * SC,
                TILE_Y0 + TILE_H + TICK_H + 0.45 * SC,
                FS_CELLTYPE, col = COL_INK, rot = 45, hjust = 0, vjust = 0)
    }
    grid::popViewport()
    # --- donor row ---
    grid::pushViewport(mm_vport(0, 0, LEFT + GRID_W, BOT_MM))
    draw_text("donors PD|NPH:", 0, 13.8, FS_MUT, col = COL_MUTED, bold = TRUE,
              hjust = 0, vjust = 0.5)
    for (j in seq_len(NCOLS)) {
      draw_text(sprintf("%d|%d", celltypes$n_pd[j], celltypes$n_control[j]),
                LEFT + (j - 0.5) * PITCH, 13.8, FS_DONOR, col = COL_MUTED,
                hjust = 0.5, vjust = 0.5)
    }
    grid::popViewport()
    # --- legend block ---
    stack <- STACKS[[mode]]
    block_h <- sum(vapply(stack, `[[`, numeric(1), "h"))
    leg_x0 <- LEFT + GRID_W + GAP_MM
    block_y0 <- BOT_MM + (GRID_H - block_h) / 2
    grid::pushViewport(mm_vport(leg_x0, block_y0, LEG_W_MM, block_h))
    y_from_top <- 0
    for (row in stack) {
      h <- row$h
      yc <- block_h - y_from_top - h / 2
      if (row$kind == "text") {
        if (row$tag == "cb_title") {
          draw_text(if (mode == "gsea") "NES (fgsea)" else "logFC (GSVA G1)",
                    0.5 * SC, yc, FS_CBT, bold = TRUE)
        } else if (row$tag == "pd_higher") {
          draw_text("PD higher", 0.5 * SC, yc, FS_VAL, col = COL_PD, bold = TRUE)
        } else if (row$tag == "pd_lower") {
          draw_text("PD lower", 0.5 * SC, yc, FS_VAL, col = COL_NPH, bold = TRUE)
        } else if (row$tag == "leg_note") {
          draw_text("dot area prop. to", 0.5 * SC, yc, FS_NOTE)
        } else if (row$tag == "leg_title") {
          draw_text(sprintf("%slog10(BH padj):", MINUS), 0.5 * SC, yc, FS_CBT, bold = TRUE)
        }
      } else if (row$kind == "cb") {
        lim <- value_lim(mode)
        ts <- seq(0, 1, length.out = 256)
        cols <- nejm_color(ts)  # t=0 -> vmin (blue, bottom)
        m <- matrix(rev(cols), ncol = 1)  # raster rows map top->bottom: red top, blue bottom
        grid::grid.raster(m, x = grid::unit(0.5 * SC, "mm"), y = grid::unit(yc - CB_H / 2, "mm"),
                          width = grid::unit(CB_W, "mm"), height = grid::unit(CB_H, "mm"),
                          hjust = 0, vjust = 0, interpolate = TRUE)
        draw_rect(0.5 * SC, yc - CB_H / 2, CB_W, CB_H, col = "#666666", lwd = LW_CB)
      } else if (row$kind == "refkey") {
        draw_circle(REF_CX, yc, 2 * row$r, fill = REF_FILL, col = REF_EDGE, lwd = REF_LW)
        draw_text(row$lab, REF_LX, yc, FS_NOTE)
      } else if (row$kind == "ns") {
        draw_circle(REF_CX, yc, NS_KEY_DIAM, col = COL_NS_EDGE, lwd = LW_NS)
        draw_text(sprintf("n.s. (full-BH %s %g)", GEQ, FDR), REF_LX, yc, FS_MUT,
                  col = COL_MUTED)
      } else if (row$kind == "nt") {
        draw_line(1.9 * SC, yc, 3.7 * SC, yc, COL_NA_DASH, LW_DASH, round_cap = TRUE)
        draw_text("not tested", REF_LX, yc, FS_MUT, col = COL_MUTED)
      } else if (row$kind == "nt2") {
        draw_text(NT2_NOTE, REF_LX, yc, if (!is.null(shrink_notes$nt2_note)) shrink_notes$nt2_note else FS_MUT,
                  col = COL_MUTED)
      }
      y_from_top <- y_from_top + h
    }
    grid::popViewport()
    # --- database key bar ---
    grid::pushViewport(mm_vport(2.4 * SC, 2.2 * SC, 122.0 * SC, 5.4 * SC))
    draw_text(db_title, 0, 2.7 * SC, FS_DBT, bold = TRUE)
    xk <- DB_XK
    dbs <- c("HALLMARK", "KEGG_MEDICUS", "REACTOME", "GO_BP")
    for (db in dbs) {
      draw_rect(xk, 2.7 * SC - 1.1 * SC, 2.2 * SC, 2.2 * SC, fill = DB_INK[[db]])
      draw_text(DB_DISP[[db]], xk + 3.3 * SC, 2.7 * SC, FS_VAL,
                col = DB_INK[[db]], bold = TRUE)
      xk <- xk + 3.3 * SC + w_mm(DB_DISP[[db]], FS_VAL, bold = TRUE) + 4.0 * SC
    }
    grid::popViewport()
    invisible(NULL)
  }

  draw_page <- function() {
    grid::pushViewport(grid::viewport(width = grid::unit(W_PAGE, "mm"),
                                      height = grid::unit(H_PAGE, "mm")))
    grid::grid.rect(gp = grid::gpar(fill = "white", col = NA))
    xoff <- c(MARGIN, MARGIN + W_PANEL + PGAP)
    labels <- c("A", "B")
    modes <- c("gsea", "gsva")
    pds <- list(a, b)
    for (p in 1:2) {
      # label band (band top strip, text near its bottom-left)
      grid::pushViewport(mm_vport(xoff[p], H_PAGE - MARGIN - BAND, W_PANEL, BAND))
      draw_text(labels[p], 1.2, 1.6, FS_BAND, col = "black", hjust = 0, vjust = 0)
      grid::popViewport()
      grid::pushViewport(mm_vport(xoff[p], H_PAGE - MARGIN - BAND - H_PANEL,
                                  W_PANEL, H_PANEL))
      draw_panel(modes[p], pds[[p]])
      grid::popViewport()
    }
    grid::popViewport()
  }

  png_path <- file.path(OUTDIR, paste0(STEM, ".png"))
  pdf_path <- file.path(OUTDIR, paste0(STEM, ".pdf"))
  for (p in c(png_path, pdf_path)) if (file.exists(p)) unlink(p)

  ragg::agg_png(png_path, width = W_PAGE / 25.4, height = H_PAGE / 25.4,
                units = "in", res = DPI, background = "white")
  draw_page()
  dev.off()

  grDevices::cairo_pdf(pdf_path, width = W_PAGE / 25.4, height = H_PAGE / 25.4)
  draw_page()
  dev.off()

  write.csv(as.data.frame(a), file.path("output", "FigS8", "FigS8A_fgsea_values.csv"),
            row.names = FALSE, na = "")
  write.csv(as.data.frame(b), file.path("output", "FigS8", "FigS8B_GSVA_values.csv"),
            row.names = FALSE, na = "")
})
