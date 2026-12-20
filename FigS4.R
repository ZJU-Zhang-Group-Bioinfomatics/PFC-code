# Figure S4. scDist results per cell type (PD vs NPH).
#
# Inputs : data/FigS4/  (result tables of the analysis steps in analysis/)
# Outputs: output/FigS4/  (PNG and PDF of each panel, plus the plotted values as CSV)
# Run    : from the package root,  Rscript --vanilla FigS4.R

set.seed(20261206)

# work from the package root whatever the calling directory
invisible(local({
  f <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  setwd(if (length(f)) dirname(normalizePath(sub("^--file=", "", f[1]), winslash = "/")) else getwd())
}))

## scDist per cell type: ranks, distances and donor random effects
local({
  set.seed(20261206)
  suppressWarnings(suppressPackageStartupMessages({
    library(grid)
  }))

  DATA <- "data/FigS4"
  OUT  <- "output/FigS4"
  dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

  S <- 1.25                       # board-wide linear enlargement

  COL_PD     <- "#BC3C29"   # NEJM red bars
  COL_QUAL   <- "#0072B5"   # NEJM blue points
  COL_LEADER <- "#454A4F"   # furniture grey
  COL_GRID   <- "#D8DBDD"
  COL_INK    <- "#1A1A1A"
  COL_THRESH <- "#4E555B"

  scope <- read.csv(file.path(DATA, "FigS4_scDist_results.csv"),
                    stringsAsFactors = FALSE)
  pl_a  <- read.csv(file.path(DATA, "FigS4_rankbar_plotdata.csv"),
                    stringsAsFactors = FALSE)
  pl_b  <- read.csv(file.path(DATA, "FigS4_scatter_plotdata.csv"),
                    stringsAsFactors = FALSE)
  meta_b <- readRDS(file.path(DATA, "FigS4_scatter_layout.Rds"))

  scope <- scope[scope$scope == "pd_linked", ]
  RHO_TXT <- sprintf("Spearman rho = %.2f, P = %.2f",
                     meta_b$spearman_rho, meta_b$spearman_p)

  names_row <- paste0(pl_a$subclass, " *")

  TXT_ASC  <- 0.728
  TXT_DESC <- 0.210
  TXT_CTR  <- (TXT_ASC - TXT_DESC) / 2   # va=center: baseline = Y + 0.259 em
  EM <- function(pt) pt / 72             # em in inches
  # baseline = y + vertical-alignment offset; grid y = H_page - baseline (bottom-up).
  base_bl <- function(y_td, em_in, mode) {
    switch(mode, top = y_td + TXT_ASC * em_in,
           baseline = y_td,
           center = y_td + TXT_CTR * em_in,
           bottom = y_td + TXT_DESC * em_in)
  }
  hjust_of <- function(ha) switch(ha, left = 0, center = 0.5, right = 1)

  # ---- panel A constants (inches; text x1.25) ----------
  M_LA <- 0.10 * S; GAP_A <- 0.32 * S; PLOT_W_A <- 6.9 * S; M_RA <- 0.16 * S
  M_BA <- 0.12 * S
  M_TA <- 0.14 * S; HEADER_H <- 0.62 * S; ROW_PITCH <- 0.60 * S
  AXIS_PAD <- 0.12 * S; TICK_LEN_A <- 0.10 * S; TICK_GAP_A <- 0.10 * S
  TICK_LAB_H <- 0.34 * S; XLAB_GAP <- 0.12 * S; XLAB_LH <- 0.42 * S
  BAR_FRAC <- 0.68; CAP_FRAC <- 0.11; BASE_FRAC <- 0.358
  NAME_PT <- 24 * S; HEAD_PT <- 22 * S; XLAB_PT <- 26 * S; NOTE_PT <- 18 * S
  CI_LW <- 4.0 * S; CAP_LW <- 2.4 * S; GRID_LW <- 1.2 * S; AXIS_LW <- 1.6 * S

  NOTE_TXT <- "bars: PD vs NPH distance; whiskers: 95% CI; * qualifying (10)"
  XLAB_A   <- "scDist distance (main model, ~ group)"

  x_lo_a <- max(0, floor(min(min(pl_a$ci_low), min(pl_a$distance))))
  x_hi_a <- ceiling(max(max(pl_a$ci_high), max(pl_a$distance)))
  xticks_a <- seq(x_lo_a, x_hi_a)
  H_A <- M_TA + HEADER_H + nrow(pl_a) * ROW_PITCH + AXIS_PAD + TICK_LEN_A +
    TICK_GAP_A + TICK_LAB_H + XLAB_GAP + 2 * XLAB_LH + M_BA

  # ---- panel B constants ------------------------------------------------------
  W_IN_B <- 8.6 * S; H_IN_B <- 7.2 * S
  AX <- c(left = 0.155, bottom = 0.145, width = 0.815, height = 0.72)
  F_XLAB <- 26 * S; F_TICK <- 22 * S; F_LABEL <- 20 * S; F_RHO <- 24 * S
  F_NOTE <- 18 * S; F_THRESH <- 17 * S
  MARK_D_PT <- 16 * S; MARK_EDGE <- 1.0 * S
  LEG_D_PT <- 16 * 0.72 * S          # legend handle marker diameter
  THR_LW <- 1.35 * S
  TICK_LW <- 1.2 * S; SPINE_LW <- 1.2 * S
  TICK_SIZE_PT <- 5.0 * S            # outward tick length
  TICK_PAD_PT <- 6.0 * S             # tick-to-label pad
  LABELPAD <- 12 * S                 # axis-title pad

  XLAB_B  <- "scDist distance (donor-RE model)"
  NOTE_L1 <- "one point per qualifying tier (n = 10)"
  NOTE_L2 <- "~ group + (1 | sample)"
  LEG_L1  <- "Qualifying tier (10)"
  LEG_L2  <- "donor support \u2265 20 nuclei (not a P-value rule)"

  lin_lim <- function(v, frac = 0.12) {
    lo <- min(v); hi <- max(v); pad <- frac * (hi - lo)
    c(lo - pad, hi + pad)
  }
  int_ticks <- function(lim) as.numeric(max(ceiling(lim[1]), 0):floor(lim[2]))

  xv <- pl_b$distance; yv <- pl_b$neg_log10_p
  xlim <- lin_lim(xv); ylim <- lin_lim(yv)
  xt <- int_ticks(xlim); yt <- int_ticks(ylim)
  y05 <- -log10(0.05)
  AXW <- AX["width"] * W_IN_B; AXH <- AX["height"] * H_IN_B
  AXX0 <- AX["left"] * W_IN_B                    # from panel left (in)
  AXY0 <- AX["bottom"] * H_IN_B                  # from panel bottom (in)
  AX_TOP_TD <- H_IN_B - (AXY0 + AXH)             # top-down from panel top (in)

  # ---- board assembly ---------------------------------------------------------
  M_BD <- 18 * S / 72; GAP_BD <- 26 * S / 72; TOP_BD <- 30 * S / 72
  TAG_PT <- 17 * S
  TAG_BASE <- 22 * S / 72            # tag baseline below page top (composer 22pt)

  measure_in <- function(s, size, italic = FALSE) {
    as.numeric(textshaping::text_width(s, family = "Arial", size = size,
                                       italic = italic)) / 72
  }

  render_pass <- function(device, dims = NULL) {
    if (identical(device, "png")) {
      w_name <- max(vapply(names_row, measure_in, numeric(1), size = NAME_PT))
      note_w <- measure_in(NOTE_TXT, NOTE_PT, italic = TRUE)
      x_plot0 <- M_LA + w_name + GAP_A
      W_A <- max(M_LA + w_name + GAP_A + PLOT_W_A + M_RA,
                 (x_plot0 + PLOT_W_A / 2 + note_w / 2) / 0.97 + 0.01)
      W_BD <- M_BD + W_A + GAP_BD + W_IN_B + M_BD
      H_BD <- TOP_BD + H_A + M_BD
      W_px <- round(W_BD * 300); H_px <- round(H_BD * 300)
      ragg::agg_png(file.path(OUT, "FigS4_scDist.png"),
                    width = W_px, height = H_px, units = "px", res = 300,
                    background = "white")
      dims <- c(W_BD = W_BD, H_BD = H_BD, W_A = W_A, H_A = H_A,
                x_plot0 = x_plot0, w_name = w_name, note_w = note_w,
                W_px = W_px, H_px = H_px)
    } else {
      cairo_pdf(file.path(OUT, "FigS4_scDist.pdf"),
                width = dims[["W_BD"]], height = dims[["H_BD"]], onefile = TRUE)
    }

    W_BD <- dims[["W_BD"]]; H_BD <- dims[["H_BD"]]; W_A <- dims[["W_A"]]
    x_plot0 <- dims[["x_plot0"]]

    pushViewport(viewport(width = unit(W_BD, "in"), height = unit(H_BD, "in")))

    # helpers: coordinates are BOARD top-down inches (grid y flipped internally)
    mtext <- function(s, x_td, y_td, size, ha, va, col = "#000000",
                      face = 1) {
      bl <- base_bl(y_td, EM(size), va)
      grid.text(s, x = unit(x_td, "in"), y = unit(H_BD - bl, "in"),
                hjust = hjust_of(ha), vjust = 0,
                gp = gpar(fontfamily = "Arial", fontsize = size, col = col,
                          fontface = face))
    }
    mline <- function(x0, x1, y_td, col, lw, lty = "solid", alpha = NULL) {
      gp <- gpar(col = col, lwd = lw, lty = lty,
                 alpha = if (is.null(alpha)) 1 else alpha)
      grid.lines(x = unit(c(x0, x1), "in"),
                 y = unit(H_BD - c(y_td, y_td), "in"), gp = gp)
    }
    mlinev <- function(x, y0_td, y1_td, col, lw) {
      grid.lines(x = unit(c(x, x), "in"),
                 y = unit(H_BD - c(y0_td, y1_td), "in"),
                 gp = gpar(col = col, lwd = lw))
    }
    mrect <- function(x0, y_top_td, w, h, col) {
      grid.rect(x = unit(x0, "in"), y = unit(H_BD - y_top_td, "in"),
                width = unit(w, "in"), height = unit(h, "in"),
                hjust = 0, vjust = 1, gp = gpar(fill = col, col = NA))
    }
    mcirc <- function(x, y_td, d_pt, fill, edge, edge_lw) {
      grid.circle(x = unit(x, "in"), y = unit(H_BD - y_td, "in"),
                  r = unit(d_pt / 2, "pt"),
                  gp = gpar(fill = fill, col = edge, lwd = edge_lw))
    }

    # ================= panel tags (Arial bold, text x1.25) ==========
    xA <- M_BD
    xB <- M_BD + W_A + GAP_BD
    mtext("A", xA, TAG_BASE, TAG_PT, "left", "baseline")
    mtext("B", xB, TAG_BASE, TAG_PT, "left", "baseline")

    # ================= panel A ===============================================
    # panel A occupies board top-down [TOP_BD, TOP_BD + H_A]; local coords:
    pax <- function(x_panel) M_BD + x_panel
    pay <- function(y_panel_td) TOP_BD + y_panel_td
    xplot0_b <- pax(x_plot0)
    y_grid_top <- pay(M_TA + HEADER_H)
    y_axis_td <- pay(M_TA + HEADER_H + nrow(pl_a) * ROW_PITCH + AXIS_PAD)
    xp_a <- function(v) pax(x_plot0 + (v - x_lo_a) /
                              (x_hi_a - x_lo_a) * PLOT_W_A)
    y_row_c <- function(i) pay(M_TA + HEADER_H + (i - 0.5) * ROW_PITCH)

    for (t in xticks_a) mline(xp_a(t), xp_a(t), y_grid_top, COL_GRID, GRID_LW)
    mline(xplot0_b, pax(x_plot0 + PLOT_W_A), y_axis_td, COL_LEADER, AXIS_LW)
    for (t in xticks_a) {
      mline(xp_a(t), xp_a(t), y_axis_td + TICK_LEN_A, COL_LEADER, AXIS_LW)
      mtext(format(t), xp_a(t), y_axis_td + TICK_LEN_A + TICK_GAP_A, HEAD_PT,
            "center", "top")
    }
    mtext(XLAB_A, pax(x_plot0 + PLOT_W_A / 2),
          y_axis_td + TICK_LEN_A + TICK_GAP_A + TICK_LAB_H + XLAB_GAP,
          XLAB_PT, "center", "top")
    mtext(NOTE_TXT, pax(x_plot0 + PLOT_W_A / 2),
          M_TA + HEADER_H / 2 + BASE_FRAC * EM(NOTE_PT), NOTE_PT, "center",
          "baseline", col = COL_LEADER, face = 3)

    for (i in seq_len(nrow(pl_a))) {
      d <- pl_a$distance[i]; lo <- pl_a$ci_low[i]; hi <- pl_a$ci_high[i]
      yc <- y_row_c(i)
      y0 <- pay(M_TA + HEADER_H + (i - 1) * ROW_PITCH +
                  (1 - BAR_FRAC) * ROW_PITCH / 2)
      hbar <- BAR_FRAC * ROW_PITCH
      if (d > 0) mrect(xplot0_b, y0, xp_a(d) - xplot0_b, hbar, COL_PD)
      mline(xp_a(lo), xp_a(hi), yc, COL_LEADER, CI_LW)
      cap <- CAP_FRAC * ROW_PITCH
      mlinev(xp_a(lo), yc - cap, yc + cap, COL_LEADER, CAP_LW)
      mlinev(xp_a(hi), yc - cap, yc + cap, COL_LEADER, CAP_LW)
      if (d == 0 && hi == 0) {
        mtext("distance = 0, CI [0, 0]", pax(x_plot0 + 0.14 * S), yc, NOTE_PT,
              "left", "center", col = COL_LEADER, face = 3)
      }
      mtext(names_row[i], pax((0.10 + 0.02) * S),
            y_row_c(i) + BASE_FRAC * EM(NAME_PT), NAME_PT, "left", "baseline")
    }

    # ================= panel B ===============================================
    # both panels hang from the same TOP margin -> panel B top-down
    # local y maps as TOP_BD + y (panel B is TOP-aligned, shorter than A).
    XB0 <- M_BD + W_A + GAP_BD
    pxb <- function(x_panel) XB0 + x_panel
    pyb <- function(y_panel_td) TOP_BD + y_panel_td
    axx0 <- pxb(AXX0); axx1 <- pxb(AXX0 + AXW)
    axbot <- pyb(H_IN_B - AXY0)              # top-down y of bottom spine
    axtop <- pyb(AX_TOP_TD)
    fx <- function(v) axx0 + (v - xlim[1]) / diff(xlim) * AXW
    fy <- function(v) axbot - (v - ylim[1]) / diff(ylim) * AXH

    mline(axx0, axx0, axtop, COL_LEADER, SPINE_LW)       # left spine
    mline(axx0, axx1, axbot, COL_LEADER, SPINE_LW)       # bottom spine
    for (t in xt) {
      xx <- fx(t)
      mline(xx, xx, axbot + TICK_SIZE_PT / 72, COL_LEADER, TICK_LW)
      mtext(format(t), xx, axbot + (TICK_SIZE_PT + TICK_PAD_PT) / 72,
            F_TICK, "center", "top")
    }
    for (t in yt) {
      yy <- fy(t)
      mline(axx0 - TICK_SIZE_PT / 72, axx0, yy, COL_LEADER, TICK_LW)
      mtext(format(t), axx0 - (TICK_SIZE_PT + TICK_PAD_PT) / 72, yy,
            F_TICK, "right", "center")
    }
    xl_top <- axbot + (TICK_SIZE_PT + TICK_PAD_PT + 0.938 * F_TICK +
                         LABELPAD) / 72
    mtext(XLAB_B, (axx0 + axx1) / 2, xl_top, F_XLAB, "center", "top")
    yw_in <- 0.938 * EM(F_XLAB)
    ylab_right <- axx0 - (TICK_SIZE_PT + TICK_PAD_PT + LABELPAD) / 72 -
      0.938 * EM(F_TICK)
    grid.text(expression(-log[10](p)),
              x = unit(ylab_right - yw_in / 2, "in"),
              y = unit(H_BD - (axtop + axbot) / 2, "in"),
              hjust = 0.5, vjust = 0.5, rot = 90,
              gp = gpar(fontfamily = "Arial", fontsize = F_XLAB))
    # P = 0.05 dashed threshold + label (y05 + 0.016 * yrange, in data)
    mline(axx0, axx1, fy(y05), COL_LEADER, THR_LW,
          lty = c(10, 2.5) / THR_LW, alpha = 0.88)
    mtext("P = 0.05", fx(xlim[1] + 0.015 * diff(xlim)),
          fy(y05 + 0.016 * diff(ylim)), F_THRESH, "left", "bottom",
          col = COL_THRESH)
    for (i in seq_len(nrow(pl_b))) {
      mcirc(fx(xv[i]), fy(yv[i]), MARK_D_PT, COL_QUAL, "white", MARK_EDGE)
    }
    ring_x <- MARK_D_PT / 72 / AXW * diff(xlim)   # 16pt(->20pt) ring, x units
    ring_y <- MARK_D_PT / 72 / AXH * diff(ylim)
    for (i in seq_len(nrow(pl_b))) {
      dx <- pl_b$label_x_data[i] - xv[i]
      dy <- pl_b$label_y_data[i] - yv[i]
      ha <- if (abs(dx) > 0.5 * ring_x) (if (dx > 0) "left" else "right") else "center"
      va <- if (abs(dy) > 0.5 * ring_y) (if (dy > 0) "bottom" else "top") else "center"
      if (pl_b$subclass[i] != "VIP") {
        # the VIP label is moved off the ring to avoid overlap; the other nine
        # must sit exactly on the 16pt ring (one axis on-ring, other on-center)
        on_ring <- (abs(abs(dx) - ring_x) < 0.02 * ring_x &&
                      abs(dy) < 0.02 * ring_y) ||
          (abs(abs(dy) - ring_y) < 0.02 * ring_y && abs(dx) < 0.02 * ring_x)
      }
      mtext(pl_b$subclass[i], fx(pl_b$label_x_data[i]),
            fy(pl_b$label_y_data[i]), F_LABEL, ha, va, col = COL_INK)
    }
    # Spearman block at corner (0.03, 0.97) + note two lines below (1.5pt gap)
    rho_top <- axtop + 0.03 * AXH
    mtext(RHO_TXT, axx0 + 0.03 * AXW, rho_top, F_RHO, "left", "top")
    note_top <- rho_top + 0.938 * EM(F_RHO) + 1.5 * S / 72
    mtext(NOTE_L1, axx0 + 0.03 * AXW, note_top, F_NOTE, "left", "top",
          col = COL_LEADER)
    mtext(NOTE_L2, axx0 + 0.03 * AXW, note_top + 1.25 * EM(F_NOTE), F_NOTE,
          "left", "top", col = COL_LEADER)
    # legend at the lower-right corner (axes fraction 0.995, 1.004)
    w_sw <- if (identical(device, "png")) {
      measure_in(LEG_L2, F_LABEL)
    } else legend_w_sw
    pad_pt <- 0.4 * F_LABEL; htp_pt <- 0.35 * F_LABEL
    text_h_pt <- (TXT_ASC + 1.25 + TXT_DESC) * F_LABEL
    box_w <- (2 * pad_pt + LEG_D_PT + htp_pt) / 72 + w_sw
    box_h <- (2 * pad_pt + text_h_pt) / 72
    box_right <- axx0 + 0.995 * AXW
    box_bottom <- axtop - 0.004 * AXH   # pinned just above the axes top edge
    box_left <- box_right - box_w
    box_top <- box_bottom - box_h
    grid.rect(x = unit(box_left, "in"), y = unit(H_BD - box_bottom, "in"),
              width = unit(box_w, "in"), height = unit(box_h, "in"),
              hjust = 0, vjust = 0,
              gp = gpar(fill = "white", col = COL_GRID, lwd = 1.0 * S))
    mcirc(box_left + (pad_pt + LEG_D_PT / 2) / 72,
          box_top + pad_pt / 72 + text_h_pt / 144, LEG_D_PT, COL_QUAL,
          "white", MARK_EDGE)
    tx <- box_left + (pad_pt + LEG_D_PT + htp_pt) / 72
    l1_bl <- box_top + pad_pt / 72 + TXT_ASC * EM(F_LABEL)
    mtext(LEG_L1, tx, l1_bl, F_LABEL, "left", "baseline")
    mtext(LEG_L2, tx, l1_bl + 1.25 * EM(F_LABEL), F_LABEL, "left", "baseline")

    popViewport()
    if (identical(device, "png")) {
      invisible(dev.off())
      legend_w_sw <<- w_sw
    } else {
      invisible(dev.off())
    }
    invisible(dims)
  }

  pass_dims <- NULL; legend_w_sw <- NA_real_
  pass_dims <- render_pass("png")
  render_pass("pdf", dims = pass_dims)

  tab <- data.frame(
    celltype_order = pl_a$celltype_order,
    key = pl_a$key,
    subclass = pl_a$subclass,
    distance = pl_a$distance,
    ci_low = pl_a$ci_low,
    ci_high = pl_a$ci_high,
    p_val = pl_b$p_val,
    neg_log10_p = pl_b$neg_log10_p,
    label_x_data = pl_b$label_x_data,
    label_y_data = pl_b$label_y_data,
    bar_color_hex = pl_a$bar_color_hex,
    point_color_hex = pl_b$point_color_hex,
    spearman_rho = meta_b$spearman_rho,
    spearman_p = meta_b$spearman_p)
  write.csv(tab, file.path("output", "FigS4", "FigS4_scDist_qualifying_celltypes.csv"),
            row.names = FALSE)
})
