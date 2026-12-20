# Figure S5. Differential expression of the PD-linked risk genes across cell types.
#
# Inputs : data/FigS5/  (result tables of the analysis steps in analysis/)
# Outputs: output/FigS5/  (PNG and PDF of each panel, plus the plotted values as CSV)
# Run    : from the package root,  Rscript --vanilla FigS5.R

set.seed(20261206)

# work from the package root whatever the calling directory
invisible(local({
  f <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  setwd(if (length(f)) dirname(normalizePath(sub("^--file=", "", f[1]), winslash = "/")) else getwd())
}))

## Log2 fold change and significance of the PD-linked risk genes across cell types
local({
  set.seed(20261206)
  suppressPackageStartupMessages({
    library(grid)
    library(ragg)
    library(png)
  })

  DATA <- "data/FigS5"
  PLOTDATA <- file.path(DATA, "FigS5_heatmap_plotdata.csv")
  LAYOUTJ <- file.path(DATA, "FigS5_heatmap_layout.Rds")
  CALIB <- file.path(DATA, "FigS5_text_calibration.Rds")
  OUTDIR <- "output/FigS5"
  dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)
  STEM <- "FigS5_risk_gene_heatmap"

  DPI <- 300
  MM <- 25.4

  ## ---------------------------------------------------------------- inputs --
  pd <- read.csv(PLOTDATA, stringsAsFactors = FALSE)
  ly <- readRDS(LAYOUTJ)
  cb <- readRDS(CALIB)

  row_order <- as.character(ly$row_order)
  col_order <- as.character(ly$col_order)   # 205 gene columns
  vmax <- as.numeric(ly$vmax)
  canvas_mm <- c(as.numeric(ly$canvas_mm$width),
                 as.numeric(ly$canvas_mm$height))
  W <- 1715.421; H <- 157.311

  pd$star <- pd$star == "True"

  lum <- function(hex) {
    rgb <- col2rgb(hex) / 255
    0.299 * rgb[1, ] + 0.587 * rgb[2, ] + 0.114 * rgb[3, ]
  }

  celltype_meta <- pd[!duplicated(pd$subclass), c("subclass", "n_donors_pd",
                                              "n_donors_nph")]
  celltype_meta <- celltype_meta[match(row_order, celltype_meta$subclass), ]
  count_txt <- sprintf("%d|%d", celltype_meta$n_donors_pd, celltype_meta$n_donors_nph)

  GX0 <- 107.36; GY0 <- 3.048; CELL <- 7.62
  NR <- 10; NC <- 205
  row_cy <- GY0 + CELL * ((seq_len(NR) - 1) + 0.5)
  col_cx <- GX0 + CELL * ((seq_len(NC) - 1) + 0.5)
  SEP_XC <- 610.277; SEP_LW_PT <- 1.8; SEP_Y0 <- 2.286; SEP_Y1 <- 131.149
  CELLTYPE_RIGHT <- 84.55; COUNT_RIGHT <- 101.76
  GENE_CY <- 106.09
  LEG_X <- 15.692; LEG_CY <- (95.878 + 104.546) / 2 + 0.68   # 100.892 (raster-tuned)
  CBT_CX <- 1694.104 + 1.02                                   # 1695.124 (raster-tuned)
  CBT_CY <- c(19.954, 27.574)                                 # ink centres l1/l2
  CB_X0 <- 1692.726; CB_X1 <- 1700.347; CB_Y0 <- 36.985; CB_Y1 <- 88.954
  TICK_TDY <- c(36.985, 62.969, 88.954)
  TICK_X0 <- 1691.657; TICK_RIGHT <- 1690.60
  MINUS <- "\u2212"                                            # U+2212 exempt
  TICK_TXT <- c(paste0("+", format(vmax, nsmall = 1)), "0",
                paste0(MINUS, format(vmax, nsmall = 1)))
  LEG_TXT <- "* padj < 0.05 (BH);"
  CBT_L1 <- "log2FC"; CBT_L2 <- "PD vs NPH"
  COL_LEADER <- "#454A4F"
  COL_PD <- "#BC3C29"; COL_NPH <- "#0072B5"

  # Draw each class string through the exact same grid.text call used in the
  # final render, measure its ink bbox, and derive the anchor offset so the
  probe_px_per_mm <- DPI / MM

  probe_draw <- function(w_mm, h_mm, expr) {
    f <- file.path(tempdir(), "probe.png")
    agg_png(f, width = w_mm / MM, height = h_mm / MM, units = "in",
            res = DPI, background = "white")
    pushViewport(viewport(x = 0, y = 0, width = unit(w_mm, "mm"),
                          height = unit(h_mm, "mm"), just = c("left", "bottom")))
    eval(expr)
    popViewport()
    invisible(dev.off())
    readPNG(f)
  }

  ink_bbox <- function(arr, thr = 0.97) {
    # arr: h x w x 3 (0..1, readPNG native); ink bbox in mm from top-left
    mask <- (arr[, , 1] < thr | arr[, , 2] < thr | arr[, , 3] < thr)
    ys <- which(rowSums(mask) > 0)
    xs <- which(colSums(mask) > 0)
    if (length(ys) == 0) stop("probe: no ink")
    c(x0 = min(xs) / probe_px_per_mm, x1 = (max(xs) + 1) / probe_px_per_mm,
      y0 = min(ys) / probe_px_per_mm, y1 = (max(ys) + 1) / probe_px_per_mm)
  }

  probe_text <- function(txt, ax, ay, just, rot = 0, size = 22,
                         italic = FALSE, bold = FALSE) {
    e <- bquote(grid.text(.(txt), unit(.(ax), "mm"),
                          unit(.(70) - .(ay), "mm"), just = .(just),
                          rot = .(rot), gp = gpar(fontsize = .(size),
                          fontfamily = "Arial",
                          fontface = if (.(bold)) "bold"
                          else if (.(italic)) "italic" else "plain")))
    arr <- probe_draw(120, 70, e)
    ink_bbox(arr)
  }

  # Convention: cal entry (dx, dy) is ADDED to the ink target to obtain the
  cal <- list()
  PAX <- 90
  PAY <- 35
  CAX <- 60
  icy <- function(ik) (ik[["y0"]] + ik[["y1"]]) / 2
  icx <- function(ik) (ik[["x0"]] + ik[["x1"]]) / 2

  for (i in seq_len(NR)) {
    ik <- probe_text(row_order[i], PAX, PAY, c("right", "centre"), size = 22)
    cal[[paste0("celltype", i)]] <- c(dx = PAX - ik[["x1"]],
                                  dy = PAY - icy(ik))
  }
  # counts (20pt, right/centre)
  for (i in seq_len(NR)) {
    ik <- probe_text(count_txt[i], PAX, PAY, c("right", "centre"), size = 20)
    cal[[paste0("cnt", i)]] <- c(dx = PAX - ik[["x1"]], dy = PAY - icy(ik))
  }
  ik <- probe_text("CCDC18-AS1", CAX, PAY, c("centre", "centre"), rot = 90,
                   size = 22, italic = TRUE)
  ik2 <- probe_text("SST", CAX, PAY, c("centre", "centre"), rot = 90,
                    size = 22, italic = TRUE)
  cal$gene <- c(dx = CAX - (icx(ik) + icx(ik2)) / 2,
                dy = PAY - (icy(ik) + icy(ik2)) / 2)
  # legend (18pt, left/centre)
  ik <- probe_text(LEG_TXT, 30, PAY, c("left", "centre"), size = 18)
  cal$legend <- c(dx = 30 - ik[["x0"]], dy = PAY - icy(ik))
  # colorbar title lines (18pt bold, centre/centre)
  for (k in 1:2) {
    ik <- probe_text(if (k == 1) CBT_L1 else CBT_L2, CAX, PAY,
                     c("centre", "centre"), size = 18, bold = TRUE)
    cal[[paste0("cbt", k)]] <- c(dx = CAX - icx(ik), dy = PAY - icy(ik))
  }
  # colorbar tick labels (22pt, right/centre)
  for (k in 1:3) {
    ik <- probe_text(TICK_TXT[k], PAX, PAY, c("right", "centre"), size = 22)
    cal[[paste0("tick", k)]] <- c(dx = PAX - ik[["x1"]], dy = PAY - icy(ik))
  }
  # star ink-centre offset (26pt bold '*')
  ik <- probe_text("*", CAX, PAY, c("centre", "centre"), size = 26, bold = TRUE)
  cal$star <- c(dx = CAX - icx(ik), dy = PAY - icy(ik))

  ## ------------------------------------------------------------- rendering --
  draw_board <- function() {
    grid.newpage()
    pushViewport(viewport(x = 0, y = 0, width = unit(W, "mm"),
                          height = unit(H, "mm"), just = c("left", "bottom")))
    ytd <- function(y) H - y   # top-down -> grid bottom-up

    grid.rect(x = 0, y = 0, width = unit(W, "mm"), height = unit(H, "mm"),
              just = c("left", "bottom"),
              gp = gpar(fill = "#FFFFFF", col = NA))

    hex <- pd$cell_color_hex
    x0 <- GX0 + pd$col_index * CELL
    y1 <- GY0 + pd$row_index * CELL          # top edge in top-down mm
    grid.rect(x = unit(x0, "mm"), y = unit(ytd(y1 + CELL), "mm"),
              width = unit(rep(CELL, nrow(pd)), "mm"),
              height = unit(rep(CELL, nrow(pd)), "mm"),
              just = c("left", "bottom"),
              gp = gpar(fill = hex, col = NA))

    grid.lines(x = unit(rep(SEP_XC, 2), "mm"),
               y = ytd(c(SEP_Y0, SEP_Y1)),
               gp = gpar(col = "#FFFFFF", lwd = SEP_LW_PT,
                         lineend = "butt"))

    st <- pd[pd$star == TRUE, ]
    sx <- GX0 + st$col_index * CELL + CELL / 2 + cal$star[["dx"]]
    sy <- GY0 + st$row_index * CELL + CELL / 2 + cal$star[["dy"]]
    scol <- ifelse(lum(st$cell_color_hex) < 0.5, "#FFFFFF", "#000000")
    grid.text("*", unit(sx, "mm"), unit(ytd(sy), "mm"),
              just = c("centre", "centre"), rot = 0,
              gp = gpar(fontsize = 26, fontfamily = "Arial",
                        fontface = "bold", col = scol))

    for (i in seq_len(NR)) {
      grid.text(row_order[i],
                unit(CELLTYPE_RIGHT + cal[[paste0("celltype", i)]][["dx"]], "mm"),
                unit(ytd(row_cy[i] + cal[[paste0("celltype", i)]][["dy"]]), "mm"),
                just = c("right", "centre"),
                gp = gpar(fontsize = 22, fontfamily = "Arial", col = "#000000"))
      grid.text(count_txt[i],
                unit(COUNT_RIGHT + cal[[paste0("cnt", i)]][["dx"]], "mm"),
                unit(ytd(row_cy[i] + cal[[paste0("cnt", i)]][["dy"]]), "mm"),
                just = c("right", "centre"),
                gp = gpar(fontsize = 20, fontfamily = "Arial",
                          col = COL_LEADER))
    }

    # gene labels (rotated 90, italic, ink-centred on column at y = GENE_CY)
    gdx <- cal$gene[["dx"]]; gdy <- cal$gene[["dy"]]
    grid.text(col_order, unit(col_cx + gdx, "mm"),
              unit(rep(ytd(GENE_CY + gdy), NC), "mm"),
              just = c("centre", "centre"), rot = 90,
              gp = gpar(fontsize = 22, fontfamily = "Arial", fontface = "italic",
                        col = "#000000"))

    grid.text(LEG_TXT,
              unit(LEG_X + cal$legend[["dx"]], "mm"),
              unit(ytd(LEG_CY + cal$legend[["dy"]]), "mm"),
              just = c("left", "centre"),
              gp = gpar(fontsize = 18, fontfamily = "Arial", col = "#000000"))

    # colorbar: white plate, 256-step gradient (blue bottom -> red top),
    # 0.6pt frame, ticks + right-aligned labels, horizontal 2-line bold title
    ngrad <- 256
    grad_cols <- colorRamp(c(COL_NPH, "#FFFFFF", COL_PD))(
      seq(0, 1, length.out = ngrad))
    # bands are laid out top-down: +vmax (PD red) on top, NPH blue at bottom
    grad_hex <- rev(rgb(grad_cols[, 1], grad_cols[, 2], grad_cols[, 3],
                        max = 255))
    band_h <- (CB_Y1 - CB_Y0) / ngrad
    ys_band <- CB_Y0 + (seq_len(ngrad) - 1) * band_h
    grid.rect(x = unit(CB_X0, "mm"), y = unit(ytd(ys_band + band_h), "mm"),
              width = unit(CB_X1 - CB_X0, "mm"), height = unit(band_h, "mm"),
              just = c("left", "bottom"),
              gp = gpar(fill = grad_hex, col = NA))
    grid.rect(x = unit(CB_X0, "mm"), y = unit(ytd(CB_Y1), "mm"),
              width = unit(CB_X1 - CB_X0, "mm"),
              height = unit(CB_Y1 - CB_Y0, "mm"),
              just = c("left", "bottom"),
              gp = gpar(fill = NA, col = "#000000", lwd = 0.6))
    grid.polyline(x = unit(rep(c(TICK_X0, CB_X0), 3), "mm"),
                  y = unit(rep(ytd(TICK_TDY), each = 2), "mm"),
                  id.lengths = rep(2, 3),
                  gp = gpar(col = "#000000", lwd = 0.6, lineend = "butt"))
    for (k in 1:3) {
      grid.text(TICK_TXT[k],
                unit(TICK_RIGHT + cal[[paste0("tick", k)]][["dx"]], "mm"),
                unit(ytd(TICK_TDY[k] + cal[[paste0("tick", k)]][["dy"]]), "mm"),
                just = c("right", "centre"),
                gp = gpar(fontsize = 22, fontfamily = "Arial", col = "#000000"))
    }
    for (k in 1:2) {
      grid.text(if (k == 1) CBT_L1 else CBT_L2,
                unit(CBT_CX + cal[[paste0("cbt", k)]][["dx"]], "mm"),
                unit(ytd(CBT_CY[k] + cal[[paste0("cbt", k)]][["dy"]]), "mm"),
                just = c("centre", "centre"),
                gp = gpar(fontsize = 18, fontfamily = "Arial", fontface = "bold",
                          col = "#000000"))
    }
    popViewport()
  }

  ## ---------------------------------------------------------------- save ----
  png_path <- file.path(OUTDIR, paste0(STEM, ".png"))
  pdf_path <- file.path(OUTDIR, paste0(STEM, ".pdf"))

  agg_png(png_path, width = W / MM, height = H / MM, units = "in",
          res = DPI, background = "white")
  draw_board()
  invisible(dev.off())

  cairo_pdf(pdf_path, width = W / MM, height = H / MM, onefile = TRUE)
  draw_board()
  invisible(dev.off())

  tab <- pd[, c("subclass", "celltype_order", "gene", "gene_group", "row_index",
                "col_index", "star", "n_donors_pd", "n_donors_nph",
                "cell_color_hex", "cell_kind")]
  tab$star_drawn <- pd$star
  tab$donor_count_label <- count_txt[match(tab$subclass, row_order)]
  write.csv(tab, file.path("output", "FigS5", "FigS5_heatmap_values.csv"),
            row.names = FALSE)
})
