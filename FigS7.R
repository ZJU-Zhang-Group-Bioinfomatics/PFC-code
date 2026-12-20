# Figure S7. Donor-level expression of the PD-linked genes across cell types.
#
# Inputs : data/FigS7/  (result tables of the analysis steps in analysis/)
# Outputs: output/FigS7/  (PNG and PDF of each panel, plus the plotted values as CSV)
# Run    : from the package root,  Rscript --vanilla FigS7.R

set.seed(20261206)

# work from the package root whatever the calling directory
invisible(local({
  f <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  setwd(if (length(f)) dirname(normalizePath(sub("^--file=", "", f[1]), winslash = "/")) else getwd())
}))

## Boxplots of the PD-linked genes (log2 CPM, TMM-normalised) in PD and NPH donors
local({
  set.seed(20261206)
  suppressPackageStartupMessages({
    library(grid)
    library(ragg)
  })

  OUT_DIR <- "output/FigS7"
  dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
  SRC <- "data/FigS7/FigS7_boxplot_plotdata.csv"

  FS_PT <- 25.4 / 72        # 1 pt in mm
  PT2LWD <- 96 / 72         # grid lwd unit = 1/96 inch

  FONT <- "Arial"
  MINUS <- "\u2212"

  # ---- mm layout (top-down coordinates; flipped at draw time) ----
  W <- 235.0
  H <- 263.5
  M_L <- 6.0; LBL_W <- 17.0; PW <- 24.0; PH <- 26.0
  GAPX <- 2.0; GAPY <- 6.5; M_T <- 7.0
  N_S <- 8
  AX_X0 <- 5.0              # axes left edge inside the panel slot (mm)
  AX_W <- 18.1              # axes width (mm)
  AX_TOP <- 6.0; AX_BOT <- 19.6
  TITLE_Y <- 3.2
  NLABEL_Y <- 23.6

  XLIM <- c(-0.62, 1.62)
  F_NPH <- (0.0 - XLIM[1]) / (XLIM[2] - XLIM[1])
  F_PD <- (1.0 - XLIM[1]) / (XLIM[2] - XLIM[1])
  BOX_HALF <- 0.30
  CAP_HALF <- 0.17

  # ---- style ----
  EDGE <- c(NPH = "#2C7FB8", PD = "#BC3C29")
  FILL <- c(NPH = "#C6DAEB", PD = "#F3D2CD")
  INK <- "#111111"; FRAME <- "#D9DDE1"; TICKC <- "#666B70"
  BAND <- "#F6F8F9"; ROWLAB <- "#555555"; TITYLAB <- "#777777"

  SIZE_TITLE <- 7.5
  SIZE_TICK <- 6.0
  SIZE_N <- 6.0
  SIZE_ROW <- 8.0
  SIZE_U <- 6.0

  LW_BOX <- 0.8; LW_MED <- 1.0; LW_WHISK <- 0.7; LW_MEAN <- 1.8
  LW_FRAME <- 0.45; LW_STAR <- 0.6; LW_TICK <- 0.45
  TICK_LEN_PT <- 1.4
  TICK_GAP_MM <- 0.75           # label right edge = axes left - gap
  DOT_D_PT <- 2.36
  DOT_ALPHA <- 0.72
  STAR_PAD_PT <- 2.1            # box pad 0.28 x 7.5 pt

  pd <- read.csv(SRC, colClasses = "character", check.names = FALSE)
  panels <- pd[pd$row_type == "panel", ]
  box_stat <- pd[pd$row_type == "box_stat", ]
  donors <- pd[pd$row_type == "donor_value", ]

  bs_lookup <- function(pnl, g) {
    hit <- box_stat[box_stat$panel == pnl & box_stat$group == g, ]
    if (nrow(hit) == 0L) return(NULL)
    hit
  }
  donors_split <- split(donors, donors$panel)

  rows_key <- sort(unique(as.integer(panels$board_row)))
  subs <- vapply(rows_key, function(r) {
    panels$subclass[match(as.character(r), panels$board_row)]
  }, character(1))

  is_true <- function(x) toupper(x) %in% c("TRUE", "1", "1.0")
  num_or_na <- function(x) ifelse(nzchar(x), suppressWarnings(as.numeric(x)), NA_real_)

  # raw padded bounds = donors + q1/q3/ci95 of both groups with
  # pad = max(0.12*range, 0.05); ylim SNAPS to the rounded outer ticks so the
  # three labels sit exactly on the frame edges; the mid tick value comes from
  panel_ylim <- function(pnl) {
    d <- donors_split[[pnl]]
    ys <- num_or_na(d$y_log2_cpm_tmm)
    ys <- ys[!is.na(ys)]
    for (g in c("NPH", "PD")) {
      b <- bs_lookup(pnl, g)
      if (!is.null(b)) ys <- c(ys, as.numeric(b$q1), as.numeric(b$q3),
                               as.numeric(b$ci95_lo), as.numeric(b$ci95_hi))
    }
    ymin <- min(ys); ymax <- max(ys)
    pad <- max((ymax - ymin) * 0.12, 0.05)
    list(raw = c(ymin - pad, ymax + pad),
         snap = c(round(ymin - pad, 1), round(ymax + pad, 1)))
  }

  # decimal ("4"); otherwise one decimal; "-0.0" renders as "0.0"
  fmt_ticks <- function(v) {
    v <- ifelse(v == 0, 0, v)
    if (all(v == floor(v))) {
      out <- sprintf("%d", round(v))
    } else {
      out <- sprintf("%.1f", v)
    }
    out <- sub("-", MINUS, out, fixed = TRUE)
    out
  }

  # grid text metrics inside a viewport carrying the text gp
  text_wh <- function(t, fs, face = 1L) {
    pushViewport(viewport(gp = gpar(fontfamily = FONT, fontsize = fs, fontface = face)))
    w <- convertWidth(stringWidth(t), "mm", valueOnly = TRUE)
    h <- convertHeight(stringHeight(t), "mm", valueOnly = TRUE)
    popViewport()
    c(w, h)
  }

  # ---------------- drawing --------------------------------------------
  yt <- function(y) H - y   # top-down mm -> grid bottom-up mm

  slot_px <- function(c) M_L + LBL_W + (c - 1L) * (PW + GAPX)

  draw <- function() {
    grid.newpage()
    # page background (edge-anchored)
    grid.rect(x = unit(0, "mm"), y = unit(0, "mm"), width = unit(W, "mm"),
              height = unit(H, "mm"), just = c("left", "bottom"),
              gp = gpar(fill = "white", col = NA))

    # alternating row bands (board rows 1,3,5,7 -> index ri odd)
    for (ri in seq_along(rows_key)) {
      if ((ri - 1L) %% 2L == 1L) {
        ry <- M_T + (ri - 1L) * (PH + GAPY)
        grid.rect(x = unit(M_L + LBL_W - 1.0, "mm"), y = unit(yt(ry + PH + 1.5), "mm"),
                  width = unit(N_S * PW + (N_S - 1L) * GAPX + 2.0, "mm"),
                  height = unit(PH + 3.0, "mm"), just = c("left", "bottom"),
                  gp = gpar(fill = BAND, col = NA))
      }
    }

    # top-left unit label
    grid.text("log2 CPM", x = unit(M_L + LBL_W - 1.5, "mm"), y = unit(yt(4.0), "mm"),
              just = c("right", "centre"),
              gp = gpar(fontfamily = FONT, fontsize = SIZE_U, col = TITYLAB))

    for (ri in seq_along(rows_key)) {
      sub <- subs[ri]
      ry <- M_T + (ri - 1L) * (PH + GAPY)
      prow <- panels[panels$board_row == as.character(rows_key[ri]), ]
      prow <- prow[order(as.integer(prow$board_col)), ]

      # row label (two lines for Microglia)
      lab <- if (sub == "Microglia-homeostatic") "Microglia\nhomeostatic" else sub
      grid.text(lab, x = unit(M_L + LBL_W - 1.5, "mm"), y = unit(yt(ry + PH / 2), "mm"),
                just = c("right", "centre"),
                gp = gpar(fontfamily = FONT, fontsize = SIZE_ROW, col = ROWLAB,
                          fontface = 2))

      for (k in seq_len(nrow(prow))) {
        pnl <- prow$panel[k]
        c_idx <- as.integer(prow$board_col[k])
        px <- slot_px(c_idx)
        ax_l <- px + AX_X0
        ax_t <- ry + AX_TOP
        ax_b <- ry + AX_BOT
        ax_h <- AX_BOT - AX_TOP

        gene <- prow$gene[k]
        star <- is_true(prow$star_fdr05[k])
        ispdlab <- is_true(prow$is_pd_library[k])

        # title (italic; bold-italic for PD-library genes; star box if FDR<0.05)
        ttl <- if (star) paste0(gene, " *") else gene
        tface <- if (ispdlab) 4L else 3L
        ttl_wh <- text_wh(ttl, SIZE_TITLE, tface)
        tw <- ttl_wh[1]; th <- ttl_wh[2]
        pad_mm <- STAR_PAD_PT * FS_PT
        if (star) {
          grid.rect(x = unit(px + PW / 2, "mm"), y = unit(yt(ry + TITLE_Y), "mm"),
                    width = unit(tw + 2 * pad_mm, "mm"),
                    height = unit(th + 2 * pad_mm, "mm"),
                    gp = gpar(fill = NA, col = INK, lwd = LW_STAR * PT2LWD))
        }
        grid.text(ttl, x = unit(px + PW / 2, "mm"), y = unit(yt(ry + TITLE_Y), "mm"),
                  just = c("centre", "centre"),
                  gp = gpar(fontfamily = FONT, fontsize = SIZE_TITLE, col = INK,
                            fontface = tface))

        # light frame around the panel axes
        grid.rect(x = unit(ax_l, "mm"), y = unit(yt(ax_b), "mm"),
                  width = unit(AX_W, "mm"), height = unit(ax_h, "mm"),
                  just = c("left", "bottom"),
                  gp = gpar(fill = NA, col = FRAME, lwd = LW_FRAME * PT2LWD))

        ylim <- panel_ylim(pnl)
        ymin <- ylim$snap[1]; ymax <- ylim$snap[2]
        y_of <- function(v) ax_t + (ymax - v) / (ymax - ymin) * ax_h
        x_of <- function(v) ax_l + (v - XLIM[1]) / (XLIM[2] - XLIM[1]) * AX_W

        # y ticks: outer values = snapped ylim (labels on the frame edges),
        # mid value = round of the RAW mid; single formatter decision for the set
        tvals <- c(ymin, round((ylim$raw[1] + ylim$raw[2]) / 2, 1), ymax)
        tlabels <- fmt_ticks(tvals)
        for (i in seq_along(tvals)) {
          ty <- y_of(tvals[i])
          grid.segments(x0 = unit(ax_l, "mm"), x1 = unit(ax_l - TICK_LEN_PT * FS_PT, "mm"),
                        y0 = unit(yt(ty), "mm"), y1 = unit(yt(ty), "mm"),
                        gp = gpar(col = TICKC, lwd = LW_TICK * PT2LWD))
          grid.text(tlabels[i], x = unit(ax_l - TICK_GAP_MM, "mm"),
                    y = unit(yt(ty), "mm"), just = c("right", "centre"),
                    gp = gpar(fontfamily = FONT, fontsize = SIZE_TICK, col = TICKC))
        }

        d <- donors_split[[pnl]]
        # inside the viewport, mm units anchor to the viewport origin, so all
        # drawing below uses viewport-relative coordinates
        pushViewport(viewport(x = unit(ax_l, "mm"), y = unit(yt(ax_b), "mm"),
                              width = unit(AX_W, "mm"), height = unit(ax_h, "mm"),
                              just = c("left", "bottom"), clip = "on"))
        xv <- function(v) x_of(v) - ax_l              # mm from viewport left
        yv <- function(v) ax_h - (y_of(v) - ax_t)     # mm from viewport bottom
        for (g in c("NPH", "PD")) {
          b <- bs_lookup(pnl, g)
          if (is.null(b)) next
          q1 <- as.numeric(b$q1); q3 <- as.numeric(b$q3)
          md <- as.numeric(b$median); mn <- as.numeric(b$mean)
          lo <- as.numeric(b$ci95_lo); hi <- as.numeric(b$ci95_hi)
          xc <- as.numeric(b$box_x_center)

          # box patch (edge-anchored: bottom edge at q1)
          grid.rect(x = unit(xv(xc - BOX_HALF), "mm"), y = unit(yv(q1), "mm"),
                    width = unit(xv(xc + BOX_HALF) - xv(xc - BOX_HALF), "mm"),
                    height = unit(yv(q3) - yv(q1), "mm"), just = c("left", "bottom"),
                    gp = gpar(fill = FILL[[g]], col = EDGE[[g]],
                              lwd = LW_BOX * PT2LWD, linejoin = "mitre"))
          # median line
          grid.segments(x0 = unit(xv(xc - BOX_HALF), "mm"),
                        x1 = unit(xv(xc + BOX_HALF), "mm"),
                        y0 = unit(yv(md), "mm"), y1 = unit(yv(md), "mm"),
                        gp = gpar(col = EDGE[[g]], lwd = LW_MED * PT2LWD))
          # ci95 whisker + caps
          grid.segments(x0 = unit(xv(xc), "mm"), x1 = unit(xv(xc), "mm"),
                        y0 = unit(yv(lo), "mm"), y1 = unit(yv(hi), "mm"),
                        gp = gpar(col = EDGE[[g]], lwd = LW_WHISK * PT2LWD))
          for (ycap in c(lo, hi)) {
            grid.segments(x0 = unit(xv(xc - CAP_HALF), "mm"),
                          x1 = unit(xv(xc + CAP_HALF), "mm"),
                          y0 = unit(yv(ycap), "mm"), y1 = unit(yv(ycap), "mm"),
                          gp = gpar(col = EDGE[[g]], lwd = LW_WHISK * PT2LWD))
          }
          # mean bar
          grid.segments(x0 = unit(xv(xc - BOX_HALF), "mm"),
                        x1 = unit(xv(xc + BOX_HALF), "mm"),
                        y0 = unit(yv(mn), "mm"), y1 = unit(yv(mn), "mm"),
                        gp = gpar(col = EDGE[[g]], lwd = LW_MEAN * PT2LWD))
          dg <- d[!is.na(num_or_na(d$y_log2_cpm_tmm)) & d$group == g, ]
          if (nrow(dg)) {
            jx <- ifelse(nzchar(dg$x_jitter), suppressWarnings(as.numeric(dg$x_jitter)), 0)
            gx <- xc + jx
            gy <- as.numeric(dg$y_log2_cpm_tmm)
            grid.circle(x = unit(xv(gx), "mm"), y = unit(yv(gy), "mm"),
                        r = unit(DOT_D_PT / 2 * FS_PT, "mm"),
                        gp = gpar(fill = EDGE[[g]], col = NA, alpha = DOT_ALPHA))
          }
        }
        popViewport()

        # n labels under the boxes
        nx1 <- ax_l + F_NPH * AX_W
        nx2 <- ax_l + F_PD * AX_W
        grid.text(paste0("n=", prow$n_nph[k]), x = unit(nx1, "mm"),
                  y = unit(yt(ry + NLABEL_Y), "mm"), just = c("centre", "centre"),
                  gp = gpar(fontfamily = FONT, fontsize = SIZE_N, col = EDGE[["NPH"]]))
        grid.text(paste0("n=", prow$n_pd[k]), x = unit(nx2, "mm"),
                  y = unit(yt(ry + NLABEL_Y), "mm"), just = c("centre", "centre"),
                  gp = gpar(fontfamily = FONT, fontsize = SIZE_N, col = EDGE[["PD"]]))
      }
    }
  }

  # ---------------- devices (PNG 300 dpi + cairo PDF, same mm size) -----
  png_path <- file.path(OUT_DIR, "FigS7_PD_linked_gene_boxplots.png")
  pdf_path <- file.path(OUT_DIR, "FigS7_PD_linked_gene_boxplots.pdf")

  agg_png(png_path, width = W / 25.4, height = H / 25.4, units = "in",
          res = 300, background = "white")
  draw()
  dev.off()

  cairo_pdf(pdf_path, width = W / 25.4, height = H / 25.4, family = FONT)
  draw()
  dev.off()

  write.csv(box_stat, file.path("output", "FigS7", "FigS7_boxplot_statistics.csv"),
            row.names = FALSE, na = "")
})
