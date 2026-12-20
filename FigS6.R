# Figure S6. Volcano plots of pseudobulk differential expression in all cell types.
#
# Inputs : data/FigS6/  (result tables of the analysis steps in analysis/)
# Outputs: output/FigS6/  (PNG and PDF of each panel, plus the plotted values as CSV)
# Run    : from the package root,  Rscript --vanilla FigS6.R

set.seed(20261206)

# work from the package root whatever the calling directory
invisible(local({
  f <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  setwd(if (length(f)) dirname(normalizePath(sub("^--file=", "", f[1]), winslash = "/")) else getwd())
}))

## Volcano plots for the ten cell types with the labelled leading genes
local({
  set.seed(20261206)

  suppressPackageStartupMessages({
    library(grid)
    library(data.table)
    library(ragg)
  })

  options(stringsAsFactors = FALSE)

  DATA <- "data/FigS6"
  PLOTDATA <- file.path(DATA, "plotdata")
  dir.create("output/FigS6", recursive = TRUE, showWarnings = FALSE)
  OUT_PNG <- file.path("output", "FigS6", "FigS6_volcanoes.png")
  OUT_PDF <- file.path("output", "FigS6", "FigS6_volcanoes.pdf")

  COMP_LAYOUT <- file.path(DATA, "FigS6_layout.Rds")

  COL_PD <- "#BC3C29"     # sig_up points + pd-linked label text
  COL_NPH <- "#0072B5"    # sig_down points
  COL_NS <- "#CFD5D8"     # nonsignificant points
  COL_INK <- "#1A1A1A"    # lead labels / title / axis text
  COL_LEADER <- "#454A4F" # spines, ticks, threshold line
  COL_LINE_LBL <- "#687076"
  COL_THRESH_LBL <- "#4E555B"
  COL_BG <- "#FFFFFF"
  HALO <- "#FFFFFF"
  Y_THRESH <- -log10(0.05)
  FONT <- "Arial"

  ## scaled x0.8 into the composite (radius = sqrt(s/pi) pt)
  PT2MM <- 25.4 / 72
  S_CELL <- 0.8
  R_NS <- sqrt(2.8 / pi) * PT2MM * S_CELL   # 0.266 mm
  R_DEG <- sqrt(7.0 / pi) * PT2MM * S_CELL  # 0.421 mm

  DASH_ON <- 3.2 * PT2MM * S_CELL          # 0.903 mm
  DASH_OFF <- 2.0 * PT2MM * S_CELL         # 0.564 mm

  ## line widths (pt, composite scale) -> grid lwd (1 unit = 1/96 inch)
  lw_g <- function(pt) pt * PT2MM * 96 / 25.4
  LW_AXES <- lw_g(0.75 * S_CELL)   # 0.8
  LW_TICK <- LW_AXES
  LW_THRESH <- lw_g(0.75 * S_CELL)
  LW_LEADER <- lw_g(0.45 * S_CELL) # 0.48
  LW_SW_EDGE <- lw_g(0.5 * S_CELL)

  TICK_LEN <- 3.0 * PT2MM * S_CELL     # 0.847 mm outward tick
  TICK_PAD <- 2.8 * PT2MM * S_CELL     # 0.79 mm tick-label pad
  XLAB_PAD <- 2.8 * PT2MM * S_CELL     # xlabel labelpad
  YLAB_PAD <- 3.2 * PT2MM * S_CELL     # ylabel labelpad

  ## ------------------- font sizes (enlarged for print) -------
  FS_TITLE <- 10.0   # 9.2 -> 10.0  (+8.7%)
  FS_TICK <- 8.0     # 7.2 -> 8.0   (+11%, inside 7-9 pt window)
  FS_AXIS <- 10.0    # 9.2 -> 10.0  (+8.7%)
  FS_GENE <- 8.4
  FS_THRESH <- 7.2   # 6.4 -> 7.2   (+12.5%, crosses the 7 pt print floor)
  HALO_R <- 1.05 * PT2MM * S_CELL  # white stroke half-width 0.296 mm

  ## ------------------------------------------------------------- read inputs
  meta <- fread(file.path(DATA, "FigS6_cell_types.csv"))
  labs <- fread(file.path(DATA, "FigS6_gene_labels.csv"))

  lay <- readRDS(COMP_LAYOUT)

  W <- as.numeric(lay$canvas_mm$width)    # 234.72
  H <- as.numeric(lay$canvas_mm$height)   # 275.788

  CELLS <- meta$cell
  pd <- setNames(vector("list", length(CELLS)), CELLS)
  for (cl in CELLS) {
    dt <- fread(file.path(PLOTDATA, sprintf("volcano_%s_plotdata.csv", cl)))
    dt <- dt[dt$row_type == "all_tested", ]
    pd[[cl]] <- dt
  }

  ## label text metrics helper (device-resolved)
  mm_of_w <- function(g) as.numeric(convertWidth(grobWidth(g), "mm"))
  mm_of_h <- function(g) as.numeric(convertHeight(grobHeight(g), "mm"))
  tick_h_mm <- function() {
    mm_of_h(textGrob("0", gp = gpar(fontsize = FS_TICK, fontfamily = FONT)))
  }
  str_w_mm <- function(s, fs, face = 1) {
    mm_of_w(textGrob(s, gp = gpar(fontsize = fs, fontfamily = FONT, fontface = face)))
  }

  fmt_tick <- function(v) {
    out <- as.character(v)
    neg <- !is.na(v) & abs(v) >= 1e-12 & v < 0
    zero <- !is.na(v) & abs(v) < 1e-12
    out[zero] <- "0"
    out[neg] <- paste0("\u2212", as.character(abs(v[neg])))
    out
  }

  contrast_on_white <- function(hexc) {
    h <- gsub("#", "", hexc)
    r <- strtoi(substr(h, 1, 2), 16L) / 255
    g <- strtoi(substr(h, 3, 4), 16L) / 255
    b <- strtoi(substr(h, 5, 6), 16L) / 255
    lum <- 0.2126 * r + 0.7152 * g + 0.0722 * b
    1.05 / (lum + 0.05)
  }

  draw_page <- function() {
    grid.newpage()
    pushViewport(viewport(x = unit(0, "mm"), y = unit(0, "mm"),
                          width = unit(W, "mm"), height = unit(H, "mm"),
                          just = c("left", "bottom")))
    grid.rect(x = unit(0, "mm"), y = unit(0, "mm"), width = unit(W, "mm"),
              height = unit(H, "mm"), just = c("left", "bottom"),
              gp = gpar(col = NA, fill = COL_BG))

    h_tick <- tick_h_mm()
    assign(".thr_moved", character(0), envir = globalenv())
    for (i in seq_len(nrow(meta))) draw_cell(meta[i, ], h_tick)
    popViewport()
  }

  LADDER_RUNGS <- list(
    list(side = "right", dyf = 0.018, va = "bottom"),
    list(side = "left", dyf = 0.018, va = "bottom"),
    list(side = "right", dyf = -0.022, va = "top"),
    list(side = "left", dyf = -0.022, va = "top"),
    list(side = "right", dyf = 0.032, va = "bottom"),
    list(side = "left", dyf = 0.032, va = "bottom"),
    list(side = "right", dyf = -0.038, va = "top"),
    list(side = "left", dyf = -0.038, va = "top"),
    list(side = "right", dyf = 0.055, va = "bottom"),
    list(side = "left", dyf = 0.055, va = "bottom"),
    list(side = "right", dyf = -0.062, va = "top"),
    list(side = "left", dyf = -0.062, va = "top"),
    list(side = "right", dyf = 0.10, va = "bottom"),
    list(side = "left", dyf = 0.10, va = "bottom"),
    list(side = "right", dyf = -0.115, va = "top"),
    list(side = "left", dyf = -0.115, va = "top"))
  BLOCK_INFLATE <- 0.35 * S_CELL  # 0.28 mm composite

  solve_threshold <- function(cm, dt, lb, fx, fy, spanx, spany) {
    g <- textGrob("padj = 0.05", gp = gpar(fontsize = FS_THRESH, fontface = 3,
                                           fontfamily = FONT))
    w_t <- mm_of_w(g); h_t <- mm_of_h(g)
    pts <- dt[, .(px = fx(logFC), py = fy(neglog10_fdr),
                  hh = ifelse(point_class == "ns",
                              R_NS + 1.5 * PT2MM * S_CELL,
                              R_DEG + 1.5 * PT2MM * S_CELL))]
    lab_bb <- data.table(x0 = lb$cx_mm - lb$bw_mm / 2 - BLOCK_INFLATE,
                         x1 = lb$cx_mm + lb$bw_mm / 2 + BLOCK_INFLATE,
                         y0 = lb$cy_mm - lb$bh_mm / 2 - BLOCK_INFLATE,
                         y1 = lb$cy_mm + lb$bh_mm / 2 + BLOCK_INFLATE)
    hits_of <- function(x_mm, y_mm, ha, va) {
      bx0 <- if (ha == "right") x_mm - w_t else x_mm
      bx1 <- bx0 + w_t
      by0 <- if (va == "top") y_mm - h_t else y_mm
      by1 <- by0 + h_t
      n_pt <- pts[, sum(bx1 > px - hh & bx0 < px + hh &
                          by1 > py - hh & by0 < py + hh)]
      n_lb <- lab_bb[, sum(bx1 > x0 & bx0 < x1 & by1 > y0 & by0 < y1)]
      n_pt + n_lb
    }
    cands <- list(list(x = cm$thr_x, y = cm$thr_y,
                       ha = cm$thr_ha, va = cm$thr_va))
    for (rg in LADDER_RUNGS) {
      cands <- c(cands, list(list(
        x = if (rg$side == "right") cm$x_hi - 0.015 * spanx else cm$x_lo + 0.015 * spanx,
        y = Y_THRESH + rg$dyf * spany, ha = rg$side, va = rg$va)))
    }
    best <- NULL
    for (cd in cands) {
      h <- hits_of(fx(cd$x), fy(cd$y), cd$ha, cd$va)
      if (is.null(best) || h < best$hits) {
        best <- list(hits = h, x_mm = fx(cd$x), y_mm = fy(cd$y),
                     ha = cd$ha, va = cd$va, moved = FALSE)
      }
      if (h == 0) break
    }
    best$moved <- !(identical(best$ha, cm$thr_ha) &&
                      identical(best$va, cm$thr_va) &&
                      abs(best$x_mm - fx(cm$thr_x)) < 1e-6 &&
                      abs(best$y_mm - fy(cm$thr_y)) < 1e-6)
    best
  }

  draw_cell <- function(cm, h_tick) {
    cl <- cm$cell
    ox <- cm$origin_x; oy <- cm$origin_y; s <- cm$scale
    x_lo <- cm$x_lo; x_hi <- cm$x_hi; y_lo <- cm$y_lo; y_hi <- cm$y_hi
    ax_w <- s * 80.0; ax_h <- s * 64.0
    ax_x0 <- ox + s * 12.5      # axes left edge (mm)
    ax_y0 <- oy + s * 13.0      # axes bottom edge (mm)
    ax_xc <- ax_x0 + ax_w / 2
    ax_yc <- ax_y0 + ax_h / 2
    spanx <- x_hi - x_lo; spany <- y_hi - y_lo
    fx <- function(x) ax_x0 + (x - x_lo) / spanx * ax_w
    fy <- function(y) ax_y0 + (y - y_lo) / spany * ax_h

    dt <- pd[[cl]]
    lb <- labs[labs$cell == cl, ]

    ## ---- scatter: ns (z1.5) -> threshold line (z2) -> dn/up (z3)
    ns <- dt[dt$point_class == "ns", ]
    dn <- dt[dt$point_class == "sig_down", ]
    up <- dt[dt$point_class == "sig_up", ]
    if (nrow(ns)) grid.circle(x = unit(fx(ns$logFC), "mm"),
                              y = unit(fy(ns$neglog10_fdr), "mm"),
                              r = unit(R_NS, "mm"),
                              gp = gpar(col = NA, fill = COL_NS))
    ## dashed padj = 0.05 line across the axes
    if (ax_w > DASH_ON) {
      xs <- seq(ax_x0, ax_x0 + ax_w, by = DASH_ON + DASH_OFF)
      seg_x0 <- xs[xs < ax_x0 + ax_w]
      seg_x1 <- pmin(seg_x0 + DASH_ON, ax_x0 + ax_w)
      grid.segments(x0 = unit(seg_x0, "mm"), y0 = unit(fy(Y_THRESH), "mm"),
                    x1 = unit(seg_x1, "mm"), y1 = unit(fy(Y_THRESH), "mm"),
                    gp = gpar(col = COL_LEADER, lwd = LW_THRESH, alpha = 0.85))
    }
    if (nrow(dn)) grid.circle(x = unit(fx(dn$logFC), "mm"),
                              y = unit(fy(dn$neglog10_fdr), "mm"),
                              r = unit(R_DEG, "mm"),
                              gp = gpar(col = NA, fill = COL_NPH))
    if (nrow(up)) grid.circle(x = unit(fx(up$logFC), "mm"),
                              y = unit(fy(up$neglog10_fdr), "mm"),
                              r = unit(R_DEG, "mm"),
                              gp = gpar(col = NA, fill = COL_PD))

    thr_sol <- solve_threshold(cm, dt, lb, fx, fy, spanx, spany)
    if (thr_sol$moved) {
      assign(".thr_moved", c(get(".thr_moved", envir = globalenv()), cl),
             envir = globalenv())
    }
    just_x <- if (thr_sol$ha == "right") "right" else "left"
    just_y <- if (thr_sol$va == "bottom") "bottom" else "top"
    grid.text("padj = 0.05", x = unit(thr_sol$x_mm, "mm"),
              y = unit(thr_sol$y_mm, "mm"), just = c(just_x, just_y),
              gp = gpar(fontsize = FS_THRESH, fontface = 3,
                        col = COL_THRESH_LBL, fontfamily = FONT))

    ## ---- spines (left + bottom only), ticks outward
    grid.segments(x0 = unit(ax_x0, "mm"), y0 = unit(ax_y0, "mm"),
                  x1 = unit(ax_x0, "mm"), y1 = unit(ax_y0 + ax_h, "mm"),
                  gp = gpar(col = COL_LEADER, lwd = LW_AXES))
    grid.segments(x0 = unit(ax_x0, "mm"), y0 = unit(ax_y0, "mm"),
                  x1 = unit(ax_x0 + ax_w, "mm"), y1 = unit(ax_y0, "mm"),
                  gp = gpar(col = COL_LEADER, lwd = LW_AXES))

    xt <- as.numeric(strsplit(cm$xt, " ", fixed = TRUE)[[1]])
    yt <- as.numeric(strsplit(cm$yt, " ", fixed = TRUE)[[1]])
    if (length(xt)) {
      grid.segments(x0 = unit(fx(xt), "mm"), y0 = unit(ax_y0, "mm"),
                    x1 = unit(fx(xt), "mm"), y1 = unit(ax_y0 - TICK_LEN, "mm"),
                    gp = gpar(col = COL_LEADER, lwd = LW_TICK))
      grid.text(fmt_tick(xt), x = unit(fx(xt), "mm"),
                y = unit(ax_y0 - TICK_LEN - TICK_PAD, "mm"),
                just = c("center", "top"),
                gp = gpar(fontsize = FS_TICK, col = COL_INK, fontfamily = FONT))
    }
    if (length(yt)) {
      grid.segments(x0 = unit(ax_x0, "mm"), y0 = unit(fy(yt), "mm"),
                    x1 = unit(ax_x0 - TICK_LEN, "mm"), y1 = unit(fy(yt), "mm"),
                    gp = gpar(col = COL_LEADER, lwd = LW_TICK))
      grid.text(fmt_tick(yt), x = unit(ax_x0 - TICK_LEN - TICK_PAD, "mm"),
                y = unit(fy(yt), "mm"), just = c("right", "center"),
                gp = gpar(fontsize = FS_TICK, col = COL_INK, fontfamily = FONT))
    }

    xlab <- expression(log[2] * "FC (PD vs NPH)")
    ylab <- expression(-log[10] * "(padj)")
    g_xlab <- textGrob(xlab, gp = gpar(fontsize = FS_AXIS, col = COL_INK,
                                       fontfamily = FONT))
    g_ylab <- textGrob(ylab, gp = gpar(fontsize = FS_AXIS, col = COL_INK,
                                       fontfamily = FONT))
    h_xlab <- mm_of_h(g_xlab); h_ylab <- mm_of_h(g_ylab)
    xlab_top <- ax_y0 - TICK_LEN - TICK_PAD - h_tick - XLAB_PAD
    grid.draw(textGrob(xlab, x = unit(ax_xc, "mm"),
                       y = unit(xlab_top - h_xlab / 2, "mm"), just = "center",
                       gp = gpar(fontsize = FS_AXIS, col = COL_INK,
                                 fontfamily = FONT)))
    yw_max <- max(vapply(fmt_tick(yt), str_w_mm,
                         numeric(1), fs = FS_TICK, USE.NAMES = FALSE))
    ylab_right <- ax_x0 - TICK_LEN - TICK_PAD - yw_max - YLAB_PAD
    grid.draw(textGrob(ylab, x = unit(ylab_right - h_ylab / 2, "mm"),
                       y = unit(ax_yc, "mm"), just = "center", rot = 90,
                       gp = gpar(fontsize = FS_AXIS, col = COL_INK,
                                 fontfamily = FONT)))

    sub_hex <- cm$swatch_hex
    sw_edge <- if (contrast_on_white(sub_hex) < 3.0) COL_LEADER else NA
    fy_hdr <- 1.0 + (5.59 - 3.10) / 64.0   # axes-fraction header rule
    y_sw_c <- oy + s * (13.0 + fy_hdr * 64.0)          # 79.49 local mm
    grid.rect(x = unit(ax_x0, "mm"), y = unit(y_sw_c - s * 1.5, "mm"),
              width = unit(s * 1.5, "mm"), height = unit(s * 3.0, "mm"),
              just = c("left", "bottom"),
              gp = gpar(col = sw_edge, fill = sub_hex,
                        lwd = if (is.na(sw_edge)) 0 else LW_SW_EDGE))
    grid.text(cm$celltype, x = unit(ax_x0 + s * 2.5, "mm"), y = unit(y_sw_c, "mm"),
              just = c("left", "center"),
              gp = gpar(fontsize = FS_TITLE, fontface = 2, col = COL_INK,
                        fontfamily = FONT))

    if (nrow(lb)) {
      grid.segments(x0 = unit(lb$lead_x0, "mm"), y0 = unit(lb$lead_y0, "mm"),
                    x1 = unit(lb$lead_x1, "mm"), y1 = unit(lb$lead_y1, "mm"),
                    gp = gpar(col = COL_LINE_LBL, lwd = LW_LEADER, alpha = 0.85))
      offs <- rbind(c(0, 0),
                    c(HALO_R, 0), c(-HALO_R, 0), c(0, HALO_R), c(0, -HALO_R),
                    c(HALO_R * 0.71, HALO_R * 0.71),
                    c(-HALO_R * 0.71, HALO_R * 0.71),
                    c(HALO_R * 0.71, -HALO_R * 0.71),
                    c(-HALO_R * 0.71, -HALO_R * 0.71))
      for (k in seq_len(nrow(offs))) {
        grid.text(lb$text, x = unit(lb$cx_mm + offs[k, 1], "mm"),
                  y = unit(lb$cy_mm + offs[k, 2], "mm"), just = "center",
                  gp = gpar(fontsize = FS_GENE, fontface = 4, col = HALO,
                            fontfamily = FONT))
      }
      cols <- ifelse(lb$lab_class == "pd_linked", COL_PD, COL_INK)
      grid.text(lb$text, x = unit(lb$cx_mm, "mm"), y = unit(lb$cy_mm, "mm"),
                just = "center",
                gp = gpar(fontsize = FS_GENE, fontface = 4, col = cols,
                          fontfamily = FONT))
    }
    invisible(NULL)
  }

  ## ------------------------------------------------------------- render pair
  res <- 300
  agg_png(OUT_PNG, width = W / 25.4, height = H / 25.4, units = "in",
          res = res, background = COL_BG)
  draw_page()
  dev.off()

  cairo_pdf(OUT_PDF, width = W / 25.4, height = H / 25.4, onefile = TRUE,
            family = FONT)
  draw_page()
  dev.off()

  cnt <- do.call(rbind, lapply(CELLS, function(cl) {
    d <- pd[[cl]]
    data.frame(cell = cl, n_tested = nrow(d),
               n_ns = sum(d$point_class == "ns"),
               n_sig_up = sum(d$point_class == "sig_up"),
               n_sig_down = sum(d$point_class == "sig_down"),
               n_labels = sum(labs$cell == cl), stringsAsFactors = FALSE)
  }))
  write.csv(cnt, file.path("output", "FigS6", "FigS6_volcano_DE_summary.csv"),
            row.names = FALSE, na = "")
  write.csv(as.data.frame(labs)[, c("cell", "text", "lab_class",
                                    "cx_mm", "cy_mm")],
            file.path("output", "FigS6", "FigS6_volcano_labelled_genes.csv"),
            row.names = FALSE, na = "")
})
