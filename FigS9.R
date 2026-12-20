# Figure S9. Selection of the number of cNMF programmes (K) in SST neurons, gene-ontology enrichment of the
# programmes and the genes with the highest programme-3 score.
#
# Inputs : data/FigS9/  (result tables of the analysis steps in analysis/)
# Outputs: output/FigS9/  (PNG and PDF of each panel, plus the plotted values as CSV)
# Run    : from the package root,  Rscript --vanilla FigS9.R

set.seed(20261206)

# work from the package root whatever the calling directory
invisible(local({
  f <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  setwd(if (length(f)) dirname(normalizePath(sub("^--file=", "", f[1]), winslash = "/")) else getwd())
}))

## K-selection diagnostics of the cNMF decomposition, GO enrichment of the programmes and the genes with the
## highest programme-3 score
local({
  set.seed(20261206)

  DATA <- "data/FigS9"
  dir.create("output/FigS9", recursive = TRUE, showWarnings = FALSE)

  suppressPackageStartupMessages({
    library(grid)
    library(ragg)
  })

  L <- readRDS(file.path(DATA, "FigS9_layout.Rds"))
  kd <- read.csv(file.path(DATA, "FigS9_K_selection_plotdata.csv"), stringsAsFactors = FALSE)
  dd <- read.csv(file.path(DATA, "FigS9_GO_dotpanels_plotdata.csv"), stringsAsFactors = FALSE)
  bz <- read.csv(file.path(DATA, L$barpanel$csv), stringsAsFactors = FALSE)
  bz <- bz[order(-bz$z), ]

  W <- L$canvas_pt$w
  H <- L$canvas_pt$h
  FAM <- L$font_family
  FS <- L$fonts_final_pt
  COL <- L$colors
  yU <- function(y) H - y
  lw <- function(pt) pt / 0.75     # R lwd unit = 1/96 inch = 0.75 pt

  txt_at <- function(x, ybase, label, fs, col, face = "plain",
                     hjust = 0.5, rot = 0) {
    # baseline-anchored horizontal text; for rot=90 pass x,y as CENTER
    hj <- if (is.numeric(hjust)) {
      if (hjust < 0.25) "left" else if (hjust > 0.75) "right" else "center"
    } else hjust
    grid.text(label,
              x = unit(x, "pt"), y = unit(yU(ybase) + 0.35 * fs, "pt"),
              just = c(hj, "center"), rot = rot,
              gp = gpar(fontsize = fs, col = col, fontfamily = FAM,
                        fontface = face, lineheight = 1))
  }

  txt_center <- function(x, ycenter, label, fs, col, face = "plain", rot = 0) {
    grid.text(label, x = unit(x, "pt"), y = unit(yU(ycenter), "pt"),
              just = "center", rot = rot,
              gp = gpar(fontsize = fs, col = col, fontfamily = FAM,
                        fontface = face, lineheight = 1))
  }

  txt_right <- function(x, ycenter, label, fs, col, face = "plain") {
    # right-anchored text, vertically centred on ycenter
    grid.text(label, x = unit(x, "pt"), y = unit(yU(ycenter), "pt"),
              just = c("right", "center"),
              gp = gpar(fontsize = fs, col = col, fontfamily = FAM,
                        fontface = face, lineheight = 1))
  }

  rect_td <- function(x0, y_bottom, w, h, fill) {
    # rectangle from its left edge and its lower edge (both in top-down pt)
    grid.rect(x = unit(x0, "pt"), y = unit(yU(y_bottom), "pt"),
              width = unit(w, "pt"), height = unit(h, "pt"),
              just = c("left", "bottom"),
              gp = gpar(col = NA, fill = fill))
  }

  seg <- function(x0, y0, x1, y1, col, lwd_pt, lty = "solid") {
    grid.lines(x = unit(c(x0, x1), "pt"), y = unit(c(yU(y0), yU(y1)), "pt"),
               gp = gpar(col = col, lwd = lw(lwd_pt), lty = lty,
                         lineend = "butt"))
  }

  circ <- function(x, y, r_pt, fill, stroke = NULL, lwd_pt = 1) {
    gp <- if (is.null(stroke)) {
      gpar(col = fill, fill = fill, lwd = lw(lwd_pt))
    } else {
      gpar(col = stroke, fill = fill, lwd = lw(lwd_pt))
    }
    grid.circle(x = unit(x, "pt"), y = unit(yU(y), "pt"), r = unit(r_pt, "pt"),
                gp = gp)
  }

  draw_board <- function() {
    # white background (omit col -> no border; never pass NULL to gpar:
    # grid treats NULL as "default" => col black / fill white)
    grid.rect(gp = gpar(fill = "white", col = NA))

    # ================= top band: two K-selection panels =================
    K <- L$kpanel
    kdata_x <- function(side, k) {
      if (identical(side, "L")) K$x_grid_left_L + (k - 2.5) * K$x_per_k_L
      else K$x_grid_left_R + (k - 2.5) * K$x_per_k_R
    }
    kdata_y <- function(side, v) {
      if (identical(side, "L")) K$y_grid_top_L + (1.00 - v) * K$y_per_unit_L
      else K$y_grid_top_R + (8.8 - v) * K$y_per_unit_R
    }

    for (side in c("L", "R")) {
      P <- K[[side]]
      fr <- P$frame  # x0, y0(top), x1, y1(bottom) in pt y-down
      # gridlines
      for (gx in P$grid_x) seg(gx, fr[2], gx, fr[4], COL$grid, K$frame_lw)
      for (gy in P$grid_y) seg(fr[1], gy, fr[3], gy, COL$grid, K$frame_lw)
      # x tick marks (short, downward from bottom frame)
      for (gx in P$grid_x) seg(gx, fr[4], gx, fr[4] + K$xtick_len,
                               "#000000", K$frame_lw)
      grid.rect(x = unit(fr[1], "pt"), y = unit(yU(fr[2]), "pt"),
                width = unit(fr[3] - fr[1], "pt"),
                height = unit(fr[4] - fr[2], "pt"),
                just = c("left", "top"),
                gp = gpar(col = "#000000", fill = NA, lwd = lw(K$frame_lw)))
      # vlines: near-tie dotted (L only) + selected dashed (both)
      if (identical(side, "L")) {
        seg(P$vline_near_x, fr[2], P$vline_near_x, fr[4],
            COL$k_vline_near, K$vline_near_lw, lty = "12")
      }
      seg(P$vline_sel_x, fr[2], P$vline_sel_x, fr[4],
          COL$k_vline_sel, K$vline_sel_lw, lty = "44")
      # curve + dots
      xs <- kdata_x(side, kd$k)
      if (identical(side, "L")) ys <- kdata_y(side, kd$silhouette)
      else ys <- kdata_y(side, kd$prediction_error / 1e6)
      grid.lines(x = unit(xs, "pt"), y = unit(yU(ys), "pt"),
                 gp = gpar(col = if (identical(side, "L")) COL$k_blue else COL$k_red,
                           lwd = lw(K$curve_lw_pt), lineend = "round",
                           linejoin = "round"))
      dotcol <- if (identical(side, "L")) COL$k_blue else COL$k_red
      for (i in seq_len(nrow(kd))) circ(xs[i], ys[i], K$dot_r_pt, dotcol)
      # titles / axis labels
      txt_at(P$title_xy[1], P$title_xy[2], P$title, FS$kpanel_title,
             "#000000", face = "bold")
      txt_at(P$xlabel_xy[1], P$xlabel_xy[2], P$xlabel, FS$kpanel_axislab,
             "#000000")
      txt_center(P$ylabel_center_xy[1], P$ylabel_center_xy[2], P$ylabel,
                 FS$kpanel_axislab, "#000000", rot = 90)
      # y tick labels (right-aligned)
      for (i in seq_along(P$ytick_labels)) {
        txt_at(P$ytick_right_edge, P$ytick_base_y[i], P$ytick_labels[i],
               FS$kpanel_tick, "#000000", hjust = 1)
      }
      # x tick labels (centered)
      for (i in seq_along(P$xtick_labels)) {
        txt_at(P$grid_x[i], P$xtick_base_y, P$xtick_labels[i],
               FS$kpanel_tick, "#000000", hjust = 0.5)
      }
    }
    # left-panel annotations
    KL <- K$L
    txt_at(KL$ann_sel_xy[1], KL$ann_sel_xy[2], KL$ann_sel,
           FS$kpanel_ann_sel, "#000000", face = "bold", hjust = 0)
    txt_at(KL$ann_near_xy[1], KL$ann_near_xy[2], KL$ann_near,
           FS$kpanel_ann_near, COL$ann_grey, hjust = 0)
    # right-panel 1e6 offset note
    txt_at(K$R$offset_xy[1], K$R$offset_xy[2], K$R$offset_text,
           FS$kpanel_offset, "#000000", hjust = 1)

    # ================= dot panels (P1/P2/P3) =================
    D <- L$dotpanel
    xticks <- D$xtick_labels
    for (pk in c("P1", "P2", "P3")) {
      P <- D[[pk]]
      sub <- dd[dd$panel == pk, ]
      sub <- sub[order(sub$row), ]
      # spines (left + bottom), #454A4F
      seg(P$spine_x, P$spine_y0, P$spine_x, P$spine_y1, COL$spine, D$spine_lw)
      seg(P$axis_x0, P$axis_y, P$axis_x1, P$axis_y, COL$spine, D$spine_lw)
      # x tick marks + labels
      for (i in seq_along(xticks)) {
        tx <- P$anchor + (i - 1) * 16.59
        seg(tx, P$axis_y, tx, P$axis_y + D$xtick_len, COL$spine, 0.5)
        txt_at(tx, D$xtick_base_y[[pk]], xticks[i], FS$dot_tick, COL$ink,
               hjust = 0.5)
      }
      # x axis title
      txt_at(P$genelab_xy[1], P$genelab_xy[2], "Gene ratio", FS$genelab,
             COL$ink)
      # row labels (right-aligned, exact per-line baselines)
      for (i in seq_len(nrow(sub))) {
        lns <- strsplit(sub$label_lines[i], " | ", fixed = TRUE)[[1]]
        bs <- as.numeric(strsplit(sub$line_baselines_pt[i], ";",
                                  fixed = TRUE)[[1]])
        for (j in seq_along(lns)) {
          txt_at(P$label_right_edge, bs[j], lns[j], FS$row_label, COL$ink,
                 hjust = 1)
        }
      }
      # dots
      for (i in seq_len(nrow(sub))) {
        if (sub$filled[i] == 1) {
          circ(sub$dot_x_pt[i], sub$dot_cy_pt[i], sub$r_pt[i], sub$fill_hex[i])
        } else {
          circ(sub$dot_x_pt[i], sub$dot_cy_pt[i], sub$r_pt[i], "#FFFFFF",
               stroke = COL$hollow_stroke, lwd_pt = 0.8)
        }
      }
      # colorbar: 60 segments top(yellow, frac=1) -> bottom(dark, frac=0)
      CB <- L$colorbars[[pk]]
      ytop <- CB$y_top; ybot <- CB$y_bot
      seg_h <- (ybot - ytop) / 60
      for (j in seq_len(60)) {
        yy0 <- ytop + (j - 1) * seg_h
        grid.rect(x = unit(CB$x0, "pt"), y = unit(yU(yy0), "pt"),
                  width = unit(CB$x1 - CB$x0, "pt"), height = unit(seg_h, "pt"),
                  just = c("left", "top"),
                  gp = gpar(col = NA, fill = CB$colors_top_down[j]))
      }
      grid.rect(x = unit(CB$x0, "pt"), y = unit(yU(ytop), "pt"),
                width = unit(CB$x1 - CB$x0, "pt"),
                height = unit(ybot - ytop, "pt"),
                just = c("left", "top"),
                gp = gpar(col = COL$spine, fill = NA,
                          lwd = lw(D$bar_outline_lw)))
      # colorbar ticks + labels (top/mid/bottom)
      for (j in seq_along(P$cb_tick_ys)) {
        ty <- P$cb_tick_ys[j]
        seg(P$cb_x1, ty, P$cb_x1 + D$cbtick_len, ty, COL$spine, 0.5)
        txt_at(P$cb_labels_x, P$cb_label_base_ys[j], P$cb_labels[j],
               FS$cb_label, COL$ink, hjust = 0)
      }
      # panel title
      txt_at(P$title_xy[1], P$title_xy[2], P$title, FS$dot_title, COL$ink,
             face = "bold", hjust = 0)
    }

    # ================= legend: dot size (right of the P2 panel) =================
    LG <- L$legend
    txt_at(LG$header_xy[1], LG$header_xy[2], LG$header, FS$legend,
           COL$grey_head, hjust = 0)
    for (i in seq_len(nrow(LG$circles))) {
      r <- LG$k_r * sqrt(LG$circles$n[i])
      circ(LG$circles$cx[i], LG$circles_cy, r, COL$legend_fill,
           stroke = COL$legend_stroke, lwd_pt = 0.4)
      txt_at(LG$circles$cx[i], LG$labels_y, as.character(LG$circles$n[i]),
             FS$legend, COL$ink, hjust = 0.5)
    }

    # ================= bar panel: genes with the highest programme-3 score =================
    B <- L$barpanel
    cy <- B$first_cy + (seq_len(nrow(bz)) - 1) * B$pitch          # bar centres, top down
    x_of_z <- function(z) B$zero_x + z * B$pt_per_unit
    for (i in seq_len(nrow(bz))) {
      hl <- isTRUE(bz$highlighted[i])
      rect_td(B$zero_x, cy[i] + B$bar_h / 2, x_of_z(bz$z[i]) - B$zero_x, B$bar_h,
              if (hl) B$col_highlight else B$col_bar)
      seg(B$zero_x - B$ytick_len, cy[i], B$zero_x, cy[i], "#000000", B$axis_lw)
      txt_right(B$label_x, cy[i] - B$label_dy, bz$gene[i], FS$bar_label,
                if (hl) B$col_highlight else B$col_label,
                face = if (hl) "bold" else "plain")
    }
    # axes: zero line from the top of the panel down to the x axis
    seg(B$zero_x, B$top, B$zero_x, B$axis_y, "#000000", B$axis_lw)
    seg(B$zero_x, B$axis_y, B$x_end, B$axis_y, "#000000", B$axis_lw)
    for (t in B$xticks) {
      x <- x_of_z(t)
      seg(x, B$axis_y, x, B$axis_y + B$xtick_len, "#000000", B$axis_lw)
      txt_at(x, B$xtick_base_y, format(t), FS$bar_tick, "#000000", hjust = 0.5)
    }
    txt_at(B$title_xy[1], B$title_xy[2], B$title, FS$bar_title, "#000000",
           face = "bold", hjust = 0)
    txt_at(B$xlab_xy[1], B$xlab_xy[2], B$xlab, FS$bar_xlab, "#000000", hjust = 0.5)
  }

  pdf_path <- file.path("output", "FigS9", "FigS9_cNMF_K_selection.pdf")
  png_path <- file.path("output", "FigS9", "FigS9_cNMF_K_selection.png")

  cairo_pdf(pdf_path, width = W / 72, height = H / 72, onefile = TRUE)
  pushViewport(viewport(width = unit(W, "pt"), height = unit(H, "pt"),
                        xscale = c(0, W), yscale = c(0, H)))
  draw_board()
  popViewport()
  dev.off()

  agg_png(png_path, width = round(W * 300 / 72), height = round(H * 300 / 72),
          res = 300, background = "white")
  pushViewport(viewport(width = unit(W, "pt"), height = unit(H, "pt")))
  draw_board()
  popViewport()
  dev.off()

  write.csv(kd, file.path("output", "FigS9", "FigS9_K_selection_values.csv"),
            row.names = FALSE, na = "")
  write.csv(dd, file.path("output", "FigS9", "FigS9_GO_enrichment_values.csv"),
            row.names = FALSE, na = "")
  write.csv(bz, file.path("output", "FigS9", "FigS9_P3_top_zscore_gene_values.csv"),
            row.names = FALSE, na = "")
})
