# Figure 4. cNMF expression programmes of SST neurons and their enrichment for reference signatures.
#
# Inputs : data/Fig4/  (result tables of the analysis steps in analysis/)
# Outputs: output/Fig4/  (PNG and PDF of each panel, plus the plotted values as CSV)
# Run    : from the package root,  Rscript --vanilla Fig4.R

set.seed(20261206)

# work from the package root whatever the calling directory
invisible(local({
  f <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  setwd(if (length(f)) dirname(normalizePath(sub("^--file=", "", f[1]), winslash = "/")) else getwd())
}))

## Panel A: UMAP of the SST subclusters coloured by subcluster
local({
  set.seed(20261206)

  CSV <- "data/Fig4/Fig4A_UMAP_plotdata.csv"
  CO_CSV <- "data/Fig4/Fig4A_cluster_labels.csv"
  OUTD <- "output/Fig4"
  dir.create(OUTD, recursive = TRUE, showWarnings = FALSE)

  df <- read.csv(CSV, stringsAsFactors = FALSE)

  x  <- df$x; y <- df$y
  cl <- df$cluster
  gr <- df$group_std
  cell_lab <- df$celltype_label_short

  xr <- range(x); yr <- range(y)

  COL_PD  <- "#BC3C29"; COL_NPH <- "#0072B5"; INK <- "#1A1A1A"; LEAD <- "#8D96A0"; CHIP_EDG <- "#666666"
  COL_CLASS <- c(c1="#59579C", c2="#DB5D66", c3="#187560", c4="#592D58", c5="#928111", c6="#2E8CA4", c7="#5B5000")
  OKAB <- c(c1="#E69F00", c2="#56B4E9", c3="#009E73", c4="#D55E00", c5="#CC79A7", c6="#0072B2", c7="#8C8C8C")
  AL_A <- c("Sst Chodl_1"="#28F91A", "Sst_1"="#A9FCFE", "Sst_4"="#232B10", "Sst_5"="#D6ED72",
            "Sst_7"="#7E6863", "Sst_3"="#FCE4D0", "Sst_19"="#FC50F1", "Sst_9"="#A79B74",
            "Sst_10"="#17DAA5", "Sst_13"="#5C6050", "Sst_12"="#4D3838", "Sst Chodl_2"="#69FE9D",
            "Sst_11"="#35F6E2", "Sst_20"="#A2715B", "Sst_22"="#00D25C", "Sst_23"="#655561",
            "Sst_25"="#8DD500", "Sst_2"="#2E2118")
  SUP_ORDER <- c("Sst Chodl_1","Sst_1","Sst_4","Sst_5","Sst_7","Sst_3","Sst_19","Sst_9","Sst_10",
                 "Sst_13","Sst_12","Sst Chodl_2","Sst_11","Sst_20","Sst_22","Sst_23","Sst_25","Sst_2")

  CLS <- c("c1","c2","c3","c4","c5","c6","c7")  # descending size (largest drawn first)

  co <- read.csv(CO_CSV, stringsAsFactors = FALSE, check.names = FALSE)
  co_map <- setNames(co$callout_text, co$cluster)

  med <- lapply(CLS, function(cc) c(median(x[cl == cc]), median(y[cl == cc])))
  names(med) <- CLS

  # ---- text sizes (pt) and styles ----
  PT_TITLE <- 9.0; PT_AXIS <- 6.1; PT_ANNO <- 6.44; PT_LEG <- 6.77
  BASE_PS <- 12
  cexof <- function(pt) pt / BASE_PS

  # ---- geometry tables (px500) ----
  TITLES <- list(list(x = 426, y = 92.7, lab = "Diagnosis group"),
                 list(x = 1514, y = 91.8, lab = "Subclusters (r=0.2)"),
                 list(x = 528.5, y = 1139, lab = "Subcluster annotation"),
                 list(x = 1569, y = 1146.5, lab = "Mapping (T1 Allen)"))
  XLAB <- list(c(414.5, 2010), c(1404.5, 2017), c(414.5, 2010), c(1404.5, 2017))
  YLAB <- list(c(26.5, 508), c(1172, 506), c(26.5, 1553.5), c(1005, 1545))  # rotated centers

  P2_LAB <- list(c1=c(1479, 400.5), c6=c(1741, 229.5), c3=c(1463.5, 566.5), c4=c(1225, 555.5),
                 c7=c(1726.5, 644.5), c2=c(1458.5, 702.5), c5=c(1690, 734.5))  # centers
  P3_LAB <- list(  # left x + baseline (top to bottom of panel)
    "IL1RAPL2+ Sst" = c(409, 1307), "LINGO2+ Sst" = c(380, 1442), "ELMO1+ Sst" = c(83, 1604),
    "ADGRB3+ Sst" = c(340, 1631), "CSMD3+ Sst" = c(604, 1711), "TRHDE+ Sst" = c(177, 1800),
    "BRINP3+ Sst" = c(534, 1867))
  P4_TXT_POS <- list(c("c1", 1066, 1289), c("c4", 926, 1437), c("c6", 1781, 1236),
                     c("c3", 1710, 1602), c("c7", 1781, 1694), c("c2", 1781, 1799),
                     c("c5", 1690, 1913))
  P4_LINE <- list(c(1249, 1292, 1423, 1455), c(1098, 1439, 1164, 1546), c(1650, 1255, 1768, 1246),
                  c(1402, 1620, 1697, 1594), c(1717, 1654, 1766, 1655), c(1407, 1759, 1765, 1777),
                  c(1564, 1790, 1692, 1868))

  LEG_CY0 <- 575.5; LEG_DY <- 53.7; LEG_CX <- 2222.5; LEG_TX <- 2282; LEG_R <- 23.3
  P1LEG_DOTS <- list(list(x = 43.5, y = 759, col = COL_PD, lab = "PD", by = 774),
                     list(x = 43.5, y = 838.5, col = COL_NPH, lab = "NPH", by = 854))

  # exact filled circles as polygons (symbols()/points() have border/min-size artifacts)
  NV <- 20
  TH <- seq(0, 2 * pi, length.out = NV + 1)[-(NV + 1)]
  dot_circles <- function(cx, cy, r, cols) {
    n <- length(cx)
    gx <- matrix(rep(cx, each = NV) + r * rep(cos(TH), n), nrow = NV)
    gy <- matrix(rep(cy, each = NV) + r * rep(sin(TH), n), nrow = NV)
    polygon(as.vector(rbind(gx, NA)), as.vector(rbind(gy, NA)),
            col = cols, border = NA, xpd = NA)
  }

  draw_panel <- function(p, map, cols, r = p$r) {
    bx0 <- p$bx[1] + r; bx1 <- p$bx[2] - r; by0 <- p$by[1] + r; by1 <- p$by[2] - r
    par(fig = c(bx0 / W, bx1 / W, 1 - by1 / H, 1 - by0 / H), new = TRUE)
    par(usr = c(0, bx1 - bx0, by1 - by0, 0))
    dot_circles(map$fx(x[ord]) - bx0, map$fy(y[ord]) - by0, r, cols)
  }

  render <- function() {
    par(family = "Arial", ps = BASE_PS)
    par(fig = c(0, 1, 0, 1), mar = rep(0, 4))
    plot.new()                    # establishes the base plot (clears device once)
    par(usr = c(0, W, H, 0))

    p4 <- PAN$p4; bx0 <- p4$bx[1] + p4$r; by0 <- p4$by[1] + p4$r
    par(fig = c((p4$bx[1] + p4$r) / W, (p4$bx[2] - p4$r) / W,
                1 - (p4$by[2] - p4$r) / H, 1 - (p4$by[1] + p4$r) / H), new = TRUE)
    par(usr = c(0, p4$bx[2] - p4$bx[1] - 2 * p4$r, p4$by[2] - p4$by[1] - 2 * p4$r, 0))
    for (ln in P4_LINE) {
      segments(ln[1] - bx0, ln[2] - by0, ln[3] - bx0, ln[4] - by0,
               col = LEAD, lwd = 0.45, xpd = NA)
    }

    # panels
    draw_panel(PAN$p1, M1, ifelse(gr == "PD", COL_PD, COL_NPH))
    draw_panel(PAN$p2, M2, COL_CLASS[cl])
    draw_panel(PAN$p3, M3, OKAB[cl])
    draw_panel(PAN$p4, M4, AL_A[cell_lab])

    # full-canvas overlay (no erasure)
    par(fig = c(0, 1, 0, 1), new = TRUE)
    par(usr = c(0, W, H, 0))

    # titles (bold, centered at cx, baseline given in top-down px)
    for (t in TITLES) text(t$x, t$y, t$lab, adj = c(0.5, 0), cex = cexof(PT_TITLE),
                           font = 2, col = INK, xpd = NA)
    # axis labels
    for (i in seq_along(XLAB)) text(XLAB[[i]][1], XLAB[[i]][2], "UMAP-1", adj = c(0.5, 0),
                                    cex = cexof(PT_AXIS), col = INK, xpd = NA)
    for (yl in YLAB) text(yl[1], yl[2], "UMAP-2", adj = c(0.5, 0.5), srt = 90,
                          cex = cexof(PT_AXIS), col = INK, xpd = NA)

    # panel-1 in-figure legend
    for (d in P1LEG_DOTS) {
      dot_circles(d$x, d$y, 24.75, d$col)
      text(128, d$by, d$lab, adj = c(0, 0), cex = cexof(PT_ANNO), col = INK, xpd = NA)
    }

    # panel-2 cluster labels (bold, centered)
    for (cc in CLS) {
      p <- P2_LAB[[cc]]
      text(p[1], p[2], cc, adj = c(0.5, 0.5), cex = cexof(PT_ANNO), font = 2, col = INK, xpd = NA)
    }
    # panel-3 naming labels (bold, left+baseline)
    for (nm in names(P3_LAB)) {
      p <- P3_LAB[[nm]]
      text(p[1], p[2], nm, adj = c(0, 0), cex = cexof(PT_ANNO), font = 2, col = INK, xpd = NA)
    }
    for (t in P4_TXT_POS) {
      text(as.numeric(t[2]), as.numeric(t[3]), co_map[[t[1]]], adj = c(0, 0),
           cex = cexof(PT_ANNO), font = 2, col = INK, xpd = NA)
    }

    # right mapping legend: 18 chips + labels, SUP_ORDER
    for (i in seq_along(SUP_ORDER)) {
      cy <- LEG_CY0 + LEG_DY * (i - 1)
      symbols(LEG_CX, cy, circles = LEG_R, bg = AL_A[[SUP_ORDER[i]]], fg = CHIP_EDG,
              lwd = 0.4, inches = FALSE, add = TRUE, xpd = NA)
      text(LEG_TX, cy + 18, SUP_ORDER[i], adj = c(0, 0), cex = cexof(PT_LEG), col = INK, xpd = NA)
    }
  }

  W <- 2590; H <- 2109
  WIN <- W / 500; HIN <- H / 500   # inches

  PAN <- list(
    p1 = list(bx = c(106, 728),  by = c(145, 872),   r = 4.96),
    p2 = list(bx = c(1165, 1786), by = c(145, 872),  r = 4.96),
    p3 = list(bx = c(106, 665),  by = c(1190, 1919), r = 5.81),
    p4 = list(bx = c(1096, 1715), by = c(1198, 1925), r = 4.96)
  )

  # affine data->px500 for a panel
  mkmap <- function(p) {
    sx <- (p$bx[2] - p$bx[1] - 2 * p$r) / (xr[2] - xr[1])
    sy <- (p$by[2] - p$by[1] - 2 * p$r) / (yr[2] - yr[1])
    list(fx = function(v) p$bx[1] + p$r + (v - xr[1]) * sx,
         fy = function(v) p$by[1] + p$r + (v - yr[1]) * sy)
  }
  M1 <- mkmap(PAN$p1); M2 <- mkmap(PAN$p2); M3 <- mkmap(PAN$p3); M4 <- mkmap(PAN$p4)

  # draw order: largest cluster first (small on top)
  ord <- order(match(cl, CLS))

  # ---------------- render PNG (300 dpi) + PDF pair ---------------------------
  png(file.path(OUTD, "Fig4A_UMAP.png"), units = "in",
      width = WIN, height = HIN, res = 300, type = "cairo", bg = "white")
  render()
  dev.off()

  cairo_pdf(file.path(OUTD, "Fig4A_UMAP.pdf"), width = WIN, height = HIN,
            bg = "white", family = "Arial")
  render()
  dev.off()

  # final plotted callout values -> result table
  write.csv(co[, c("cluster", "majority_celltype", "share_pct", "callout_text")],
            "output/Fig4/Fig4A_UMAP_cluster_labels.csv", row.names = FALSE,
            na = "", quote = TRUE)
})

## Panel A: marker genes of the SST subclusters (dot plot)
local({
  set.seed(20261206)

  suppressPackageStartupMessages({
    library(grid)
    library(ragg)
  })

  MM2IN <- 1 / 25.4
  MMPT <- 25.4 / 72          # mm per point

  PD <- "data/Fig4/Fig4A_dotplot_plotdata.csv"
  pd <- read.csv(PD, stringsAsFactors = FALSE)

  GENES <- c("LINGO2", "CDH12", "SGCZ",
             "TRHDE", "ASTN2", "NPAS3",
             "ADGRB3", "CNTN4", "ADAMTS9-AS2",
             "ELMO1", "PCDH9", "RNF220",
             "BRINP3", "SLIT2", "THSD7B",
             "IL1RAPL2", "LARGE1", "LRRC4C",
             "CSMD3", "GABRG3", "KCND2")
  COL_LAB <- c("LINGO2+ Sst", "TRHDE+ Sst", "ADGRB3+ Sst", "ELMO1+ Sst",
               "BRINP3+ Sst", "IL1RAPL2+ Sst", "CSMD3+ Sst")

  frac <- pd$frac_expressing
  z <- pd$row_z
  zmax <- max(abs(z))

  W <- 82.608
  H <- 133.169
  PX0 <- 24.008; PX1 <- 80.608          # panel spine box
  PY0 <- 3.0;    PY1 <- 101.7
  PITCH_X <- 8.0857
  PITCH_Y <- 4.7
  COL_X <- PX0 + PITCH_X * ((0:6) + 0.5)
  ROW_Y <- PY0 + PITCH_Y * ((0:20) + 0.5)

  GRID_LIGHT <- "#E4E4E4"
  SEP_HEAVY  <- "#1A1A1A"
  KSEP <- c(3, 6, 9, 12, 15, 18)

  S0 <- 11.0; S1 <- 70.68
  dot_dia_mm <- function(f) 2 * sqrt((S0 + S1 * f) / pi) * MMPT
  dia <- dot_dia_mm(frac)

  ramp <- colorRamp(c("#0072B5", "#FFFFFF", "#BC3C29"), interpolate = "linear",
                    space = "rgb")
  zn <- (z + zmax) / (2 * zmax)
  dot_fill <- rgb(ramp(pmin(pmax(zn, 0), 1)) / 255, maxColorValue = 1)

  # colorbar
  CBX0 <- 49.666; CBX1 <- 77.666
  CBY0 <- 121.71; CBY1 <- 124.91          # y from top
  CBW <- CBX1 - CBX0
  cb_tick_x <- function(t) CBX0 + (t + zmax) / (2 * zmax) * CBW
  TICK_X <- cb_tick_x(-2:2)               # -> 51.317 57.491 63.666 69.84 76.015

  # legend size key (f = 0.1/0.5/1.0 through the same dot law)
  KEY_F <- c(0.1, 0.5, 1.0)
  KEY_X <- c(13.666, 21.666, 29.666)
  KEY_Y <- 126.8
  KEY_DIA <- dot_dia_mm(KEY_F)            # -> 1.692 2.710 3.598

  # ---------------- text plan (9pt main / 8pt legend, Arial) ----------------
  MINUS <- "\u2212"
  CB_TICK_LAB <- c(paste0(MINUS, "2"), paste0(MINUS, "1"), "0", "1", "2")

  # mm-from-top -> mm-from-bottom (grid native frame)
  YB <- function(yt) H - yt

  draw <- function() {
    grid.newpage()

    # white page
    grid.rect(width = unit(W, "mm"), height = unit(H, "mm"),
              gp = gpar(fill = "white", col = NA))

    # white panel interior
    grid.rect(x = unit((PX0 + PX1) / 2, "mm"), y = unit(YB((PY0 + PY1) / 2), "mm"),
              width = unit(PX1 - PX0, "mm"), height = unit(PY1 - PY0, "mm"),
              gp = gpar(fill = "white", col = NA))

    # light vertical gridlines (between columns), lw 0.4pt
    for (j in 1:6) {
      xv <- PX0 + PITCH_X * j
      grid.lines(x = unit(xv, "mm"), y = unit(c(YB(PY0), YB(PY1)), "mm"),
                 gp = gpar(col = GRID_LIGHT, lwd = 0.4))
    }
    # light horizontal gridlines inside blocks (skip block edges), lw 0.4pt
    for (k in 1:20) {
      if (k %in% KSEP) next
      yv <- PY0 + PITCH_Y * k
      grid.lines(x = unit(c(PX0, PX1), "mm"), y = unit(YB(yv), "mm"),
                 gp = gpar(col = GRID_LIGHT, lwd = 0.4))
    }
    # heavy block separators + spine box, lw 0.8pt #1A1A1A
    for (k in KSEP) {
      yv <- PY0 + PITCH_Y * k
      grid.lines(x = unit(c(PX0, PX1), "mm"), y = unit(YB(yv), "mm"),
                 gp = gpar(col = SEP_HEAVY, lwd = 0.8))
    }
    grid.rect(x = unit((PX0 + PX1) / 2, "mm"), y = unit(YB((PY0 + PY1) / 2), "mm"),
              width = unit(PX1 - PX0, "mm"), height = unit(PY1 - PY0, "mm"),
              gp = gpar(col = SEP_HEAVY, lwd = 0.8, fill = NA))

    for (i in 0:20) {
      for (j in 0:6) {
        idx <- i * 7 + j + 1
        grid.circle(x = unit(COL_X[j + 1], "mm"), y = unit(YB(ROW_Y[i + 1]), "mm"),
                    r = unit(dia[idx] / 2, "mm"),
                    gp = gpar(col = NA, fill = dot_fill[idx]))
      }
    }

    # ---- legend strip ----
    # colorbar gradient raster + border (both given as centers)
    grad_n <- 551
    grad_cols <- rgb(ramp(seq(0, 1, length.out = grad_n)) / 255, maxColorValue = 1)
    grid.raster(matrix(grad_cols, nrow = 2, ncol = grad_n, byrow = TRUE),
                x = unit((CBX0 + CBX1) / 2, "mm"), y = unit(YB((CBY0 + CBY1) / 2), "mm"),
                width = unit(CBW, "mm"), height = unit(CBY1 - CBY0, "mm"),
                interpolate = TRUE, default.units = "mm")
    grid.rect(x = unit((CBX0 + CBX1) / 2, "mm"), y = unit(YB((CBY0 + CBY1) / 2), "mm"),
              width = unit(CBW, "mm"), height = unit(CBY1 - CBY0, "mm"),
              gp = gpar(col = SEP_HEAVY, lwd = 0.6, fill = NA))
    # cb ticks (extend 0.7 mm below the bar) + labels 8pt centered
    for (k in seq_len(5)) {
      grid.lines(x = unit(TICK_X[k], "mm"),
                 y = unit(c(YB(CBY1), YB(CBY1) - 0.7), "mm"),
                 gp = gpar(col = SEP_HEAVY, lwd = 0.6))
      grid.text(CB_TICK_LAB[k], x = unit(TICK_X[k], "mm"),
                y = unit(YB(126.45), "mm"), just = "center",
                gp = gpar(fontsize = 8, fontfamily = "Arial", col = "#1A1A1A"))
    }
    grid.text("Average expression (z-score)", x = unit((CBX0 + CBX1) / 2, "mm"),
              y = unit(YB(129.72), "mm"), just = "center",
              gp = gpar(fontsize = 8, fontfamily = "Arial", col = "#1A1A1A"))
    # size key circles (white fill, #4D4D4D border) + labels
    for (k in seq_len(3)) {
      grid.circle(x = unit(KEY_X[k], "mm"), y = unit(YB(KEY_Y), "mm"),
                  r = unit(KEY_DIA[k] / 2, "mm"),
                  gp = gpar(col = "#4D4D4D", lwd = 0.8, fill = "white"))
      grid.text(c("10%", "50%", "100%")[k], x = unit(KEY_X[k], "mm"),
                y = unit(YB(129.9), "mm"), just = "center",
                gp = gpar(fontsize = 9, fontfamily = "Arial", col = "#1A1A1A"))
    }
    grid.text("Percent expressed (%)", x = unit(21.666, "mm"),
              y = unit(YB(121.78), "mm"), just = "center",
              gp = gpar(fontsize = 8, fontfamily = "Arial", col = "#1A1A1A"))

    # ---- tick labels ----
    # row gene labels: right-aligned, right edge at panel left - 2.2pt
    for (i in 0:20) {
      grid.text(GENES[i + 1], x = unit(PX0 - 2.2 * MMPT, "mm"),
                y = unit(YB(ROW_Y[i + 1]), "mm"), just = "right",
                gp = gpar(fontsize = 9, fontfamily = "Arial", col = "#1A1A1A"))
    }
    # column labels: 45 deg CCW, anchor = right-center at (col x, bottom + 2.2pt)
    for (j in 0:6) {
      grid.text(COL_LAB[j + 1], x = unit(COL_X[j + 1], "mm"),
                y = unit(YB(PY1 + 2.2 * MMPT), "mm"),
                just = c("right", "center"), rot = 45,
                gp = gpar(fontsize = 9, fontfamily = "Arial", col = "#1A1A1A"))
    }
  }

  # ---------------- outputs ----------------
  OUT <- "output/Fig4"
  dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
  STEM <- "Fig4A_marker_dotplot"

  agg_png(file.path(OUT, paste0(STEM, ".png")), width = W, height = H,
          units = "mm", res = 300, background = "white")
  draw()
  invisible(dev.off())

  cairo_pdf(file.path(OUT, paste0(STEM, ".pdf")), width = W * MM2IN,
            height = H * MM2IN, family = "Arial")
  draw()
  invisible(dev.off())
})

## Panel B: subcluster composition of the 17 donors
local({
  set.seed(20261206)
  #        <page_w_mm> <page_h_mm> <out_png_px_w> <out_png_px_h> <out_png> <out_pdf> <res_dpi>

  LWD_K <- 1 / 0.72

  render_variant <- function(drawings_csv, texts_csv, page_w_mm, page_h_mm,
                             png_px_w, png_px_h, out_png, out_pdf, res_dpi) {
    dv <- read.csv(drawings_csv, colClasses = "character")
    tx <- read.csv(texts_csv, colClasses = "character")
    num <- function(v) suppressWarnings(as.numeric(v))

    draw_board <- function(fam = "Arial") {
      H <- page_h_mm
      grid::grid.newpage()
      grid::grid.rect(x = grid::unit(0, "npc"), y = grid::unit(0, "npc"),
                      width = grid::unit(1, "npc"), height = grid::unit(1, "npc"),
                      gp = grid::gpar(col = NA, fill = "white"))
      for (i in seq_len(nrow(dv))) {
        kind <- dv$kind[i]
        x0 <- num(dv$x0[i]); y0 <- num(dv$y0[i])
        x1 <- num(dv$x1[i]); y1 <- num(dv$y1[i])
        fill <- dv$fill[i]; stroke <- dv$stroke[i]
        wpt <- num(dv$w_pt[i]); if (length(wpt) != 1 || is.na(wpt)) wpt <- 0
        if (kind == "rect") {
          fillc <- if (nzchar(fill)) fill else NA
          edgec <- if (nzchar(stroke)) stroke else NA
          lw <- if (is.na(edgec)) 0 else wpt * LWD_K
          grid::grid.rect(x = grid::unit(x0, "mm"), y = grid::unit(H - y1, "mm"),
                          width = grid::unit(x1 - x0, "mm"),
                          height = grid::unit(y1 - y0, "mm"),
                          just = c(0, 0),
                          gp = grid::gpar(fill = fillc, col = edgec, lwd = lw,
                                          lineend = "butt", linejoin = "mitre"))
        } else if (kind == "line") {
          grid::grid.lines(x = grid::unit(c(x0, x1), "mm"),
                           y = grid::unit(c(H - y0, H - y1), "mm"),
                           gp = grid::gpar(col = stroke, lwd = wpt * LWD_K,
                                           lineend = "butt"))
        }
      }
      for (i in seq_len(nrow(tx))) {
        s <- tx$text[i]
        x0 <- num(tx$x0[i]); y0 <- num(tx$y0[i])
        x1 <- num(tx$x1[i]); y1 <- num(tx$y1[i])
        cx <- (x0 + x1) / 2; cy <- (y0 + y1) / 2
        rotv <- 0
        if (grepl("0\\.0,\\s*-1\\.0", tx$rot[i])) rotv <- 90
        bold <- trimws(tx$bold[i]) == "1"
        grid::grid.text(s, x = grid::unit(cx, "mm"), y = grid::unit(H - cy, "mm"),
                        just = c(0.5, 0.5), rot = rotv,
                        gp = grid::gpar(fontsize = num(tx$size_pt[i]),
                                        col = tx$color[i],
                                        fontfamily = fam,
                                        fontface = if (bold) 2L else 1L))
      }
    }

    png(out_png, width = png_px_w, height = png_px_h, units = "px",
        res = res_dpi, bg = "white", type = "cairo")
    draw_board()
    dev.off()

    fam <- "Arial"
    ok <- tryCatch({
      grDevices::cairo_pdf(out_pdf, width = page_w_mm / 25.4,
                           height = page_h_mm / 25.4, onefile = FALSE,
                           family = fam, title = "Fig4B_composition_coverage")
      draw_board(fam)
      dev.off()
      TRUE
    }, error = function(e) {
      try(dev.off(), silent = TRUE)
      FALSE
    })
    if (!ok) {
      fam <- "Helvetica"
      pdf(out_pdf, width = page_w_mm / 25.4, height = page_h_mm / 25.4,
          onefile = FALSE, family = fam, title = "Fig4B_composition_coverage",
          useDingbats = FALSE)
      draw_board(fam)
      dev.off()
    }
  }

    DATA <- "data/Fig4"
    OUTD <- "output/Fig4"
    dir.create(OUTD, recursive = TRUE, showWarnings = FALSE)

    render_variant(file.path(DATA, "Fig4B_board_drawings.csv"),
                   file.path(DATA, "Fig4B_board_text.csv"),
                   163.9067, 107.3283, 3227L, 2113L,
                   file.path(OUTD, "Fig4B_composition_coverage.png"),
                   file.path(OUTD, "Fig4B_composition_coverage.pdf"),
                   500)

})

## Panel C: pathway scores of the SST subclusters (dot plot)
local({
  set.seed(20261206)

  suppressPackageStartupMessages({
    library(grid)
    library(ragg)
  })

  MM2IN <- 1 / 25.4

  DATA <- "data/Fig4"
  OUTD <- "output/Fig4"
  dir.create(OUTD, recursive = TRUE, showWarnings = FALSE)
  LANE_PD    <- file.path(DATA, "Fig4C_dotplot_plotdata.csv")
  LANE_LAYOUT <- file.path(DATA, "Fig4C_dotplot_layout.Rds")
  MEAS_DOTS  <- file.path(DATA, "Fig4C_reference_drawings.csv")
  MEAS_CB    <- file.path(DATA, "Fig4C_colourbar_image.Rds")

  pd <- read.csv(LANE_PD, stringsAsFactors = FALSE)
  tested <- subset(pd, status == "tested_ns")

  FIG_ROW_RIDX <- c(0, 1, 2, 3, 4, 5, 6, 7, 8)

  lj <- readRDS(LANE_LAYOUT)
  RAMP_STOPS <- as.character(lj$color_scale$stops_hex)
  CB_LBLS    <- as.character(lj$elements$labels[lj$elements$id == "colorbar"][[1]])
  KEY_Q      <- as.numeric(lj$dot_size$ref_circles_q)

  md <- read.csv(MEAS_DOTS, stringsAsFactors = FALSE)
  dots_m <- md[md$idx %in% as.character(0:26), ]
  dots_m <- dots_m[order(as.integer(dots_m$idx)), ]
  keys_m <- md[md$fill == "#cfd5d8", ]            # 4 size-key circles
  keys_m <- keys_m[order(as.numeric(keys_m$cy)), ]
  ticks_m <- md[md$type == "s" & md$idx %in% as.character(27:29), ]
  ticks_m <- ticks_m[order(as.numeric(ticks_m$cy)), ]
  cbj <- readRDS(MEAS_CB)
  CB <- as.numeric(cbj$rect_mm_top[[1]])          # x0, y0(top), x1, y1(top)

  DIA_M <- matrix(NA_real_, 9, 3)
  FILL_M <- matrix(NA_character_, 9, 3)
  LANE_LBL_M <- matrix(NA_character_, 9, 3)
  for (r in 0:8) {
    row_ridx <- FIG_ROW_RIDX[r + 1]
    for (c in 0:2) {
      k <- which(tested$row_index == row_ridx & tested$col_index == c)
      DIA_M[r + 1, c + 1] <- tested$dot_diameter_mm[k]
      FILL_M[r + 1, c + 1] <- tolower(tested$fill[k])
      LANE_LBL_M[r + 1, c + 1] <- tested$pathway_label[k]
      j <- r * 3 + c + 1
    }
  }

  W <- 109.9552
  H <- 73.6134

  COL_X  <- c(67.120, 73.320, 79.520)             # dot column centers (pitch 6.2)
  ROW_Y  <- 19.2857 + 6.4 * (0:8)                 # dot row centers (pitch 6.4)
  DOT_LWD <- 0.3                                   # dot stroke pt, #1a1a1a

  # row label lines: (string, color, bbox y-center); all right-aligned at x=63.984
  ROWLBL_X <- 63.984
  ROW_LBL <- list(
    c("Mitochondrial Translation", "#99580a", 19.2459),
    c("Complex IV Assembly", "#99580a", 25.6805),
    c("Proton Transmembrane Transport", "#2d52a8", 32.1152),
    c("Oxidative Phosphorylation", "#6a3d9a", 38.5470),
    c("MYC Targets V1", "#6a3d9a", 44.9789),
    c("HSP90 Chaperone Cycle for Steroid Hormone ", "#99580a", 49.8246),
    c("Receptors Shr in the Presence of Ligand", "#99580a", 52.9996),
    c("Regulation of MITF M Dependent Genes Involved ", "#99580a", 56.2593),
    c("in Lysosome Biogenesis and Autophagy", "#99580a", 59.4343),
    c("Variant Mutation Caused Aberrant ABETA ", "#0e7a52", 62.6911),
    c("to Anterograde Axonal Transport", "#0e7a52", 65.8661),
    c("Complex III Assembly", "#99580a", 70.7119))

  COL_LBL <- list(
    c("LINGO2+ Sst",  72.1178,  8.3225),
    c("TRHDE+ Sst",   78.9549,  8.5460),
    c("ADGRB3+ Sst",  85.5819,  7.8767))

  CB_TICK_X0 <- 92.396; CB_TICK_X1 <- 93.096       # 0.7 mm ticks right of bar
  TICK_Y <- as.numeric(ticks_m$cy)                  # top +vmax / mid 0 / bottom -vmax
  TICK_LBL_XY <- list(c(93.4964, 24.7746), c(93.4964, 31.6485), c(93.4974, 38.7752))

  KEY_X <- 91.746
  KEY_FILL <- "#cfd5d8"; KEY_STROKE <- "#8a929a"; KEY_LWD <- 0.16
  KEY_Y <- as.numeric(keys_m$cy)
  KEY_DIA <- as.numeric(keys_m$w_mm)
  KEY_LBL <- list(
    c("0.10", 95.2478, 52.1928),
    c("0.20", 95.2478, 58.4200),
    c("0.40", 95.2478, 63.6757),
    c("0.70", 95.2478, 68.3345))
  KEY_Q_LBL <- formatC(KEY_Q, format = "f", digits = 2)

  INK <- "#1a1a1a"
  MINUS <- "\u2212"
  DELTA <- "\u0394"

  ramp_cols <- colorRamp(RAMP_STOPS, interpolate = "linear", space = "rgb")

  # mm-from-top -> mm-from-bottom (grid native frame)
  YB <- function(yt) H - yt

  draw <- function() {
    grid.newpage()
    grid.rect(width = unit(W, "mm"), height = unit(H, "mm"),
              gp = gpar(fill = "white", col = NA))

    for (r in 1:9) for (c in 1:3) {
      grid.circle(x = unit(COL_X[c], "mm"), y = unit(YB(ROW_Y[r]), "mm"),
                  r = unit(DIA_M[r, c] / 2, "mm"),
                  gp = gpar(col = INK, lwd = DOT_LWD, fill = FILL_M[r, c]))
    }

    # ---- colorbar: gradient raster (top=red/+vmax, bottom=blue/-vmax) ----
    grad_n <- 701
    grad_cols <- rgb(ramp_cols(seq(0, 1, length.out = grad_n)) / 255, maxColorValue = 1)
    # vertical gradient: one matrix ROW per gradient step; grid.raster draws
    # matrix row 1 at the TOP, and grad_cols[1] is the ramp 0 end (blue, -vmax),
    grid.raster(matrix(rev(grad_cols), nrow = grad_n, ncol = 2),
                x = unit((CB[1] + CB[3]) / 2, "mm"),
                y = unit(YB((CB[2] + CB[4]) / 2), "mm"),
                width = unit(CB[3] - CB[1], "mm"),
                height = unit(CB[4] - CB[2], "mm"),
                interpolate = TRUE, default.units = "mm")
    # tick lines (0.55 pt) right of the bar
    for (k in seq_len(3)) {
      grid.lines(x = unit(c(CB_TICK_X0, CB_TICK_X1), "mm"),
                 y = unit(rep(YB(TICK_Y[k]), 2), "mm"),
                 gp = gpar(col = INK, lwd = 0.55))
    }

    for (k in seq_len(4)) {
      grid.circle(x = unit(KEY_X, "mm"), y = unit(YB(KEY_Y[k]), "mm"),
                  r = unit(KEY_DIA[k] / 2, "mm"),
                  gp = gpar(col = KEY_STROKE, lwd = KEY_LWD, fill = KEY_FILL))
    }

    # ---- texts ----
    txt <- function(s, x, y, just, size, face = "plain", col = INK, rot = 0) {
      x <- as.numeric(x); y <- as.numeric(y); size <- as.numeric(size)
      grid.text(s, x = unit(x, "mm"), y = unit(YB(y), "mm"), just = just, rot = rot,
                gp = gpar(fontsize = size, fontfamily = "Arial",
                          fontface = face, col = col))
    }
    txt(paste0(DELTA, "GSVA (PD vs NPH)"), 88.4089, 19.1400, c("left", "center"), 6, "bold")
    txt("PD higher", 88.9465, 22.2028, c("left", "center"), 6, "bold", "#bc3c29")
    txt("PD lower",  88.9456, 41.4021, c("left", "center"), 6, "bold", "#0072b5")
    txt(CB_LBLS[3], TICK_LBL_XY[[1]][1], TICK_LBL_XY[[1]][2], c("left", "center"), 6)
    txt(CB_LBLS[2], TICK_LBL_XY[[2]][1], TICK_LBL_XY[[2]][2], c("left", "center"), 7)
    txt(CB_LBLS[1], TICK_LBL_XY[[3]][1], TICK_LBL_XY[[3]][2], c("left", "center"), 6)
    txt(paste0(MINUS, "log10(padj):"), 88.9465, 46.8196, c("left", "center"), 6, "bold")
    for (k in seq_len(4)) {
      txt(KEY_Q_LBL[k], KEY_LBL[[k]][2], KEY_LBL[[k]][3], c("left", "center"), 6)
    }
    for (i in seq_along(ROW_LBL)) {
      it <- ROW_LBL[[i]]
      txt(it[1], ROWLBL_X, as.numeric(it[3]), c("right", "center"), 8, "plain", it[2])
    }
    for (i in seq_along(COL_LBL)) {
      it <- COL_LBL[[i]]
      txt(it[1], as.numeric(it[2]), as.numeric(it[3]), c("centre", "centre"), 8, rot = 45)
    }
  }

  # ---------------- outputs ----------------
  STEM <- "Fig4C_dotplot"

  agg_png(file.path(OUTD, paste0(STEM, ".png")), width = W, height = H,
          units = "mm", res = 300, background = "white")
  draw()
  invisible(dev.off())

  cairo_pdf(file.path(OUTD, paste0(STEM, ".pdf")), width = W * MM2IN,
            height = H * MM2IN, family = "Arial")
  draw()
  invisible(dev.off())

  # ---------------- result table ----------------
  tab <- do.call(rbind, lapply(0:8, function(r) {
    row_ridx <- FIG_ROW_RIDX[r + 1]
    do.call(rbind, lapply(0:2, function(c) {
      k <- which(tested$row_index == row_ridx & tested$col_index == c)
      data.frame(fig_display_row = r + 1,
                 fig_row_label = ROW_LBL[[r + 1]][1],
                 col = c + 1,
                 subcluster = tested$subcluster[k],
                 pathway_id = tested$pathway_id[k],
                 row_pathway_label = tested$pathway_label[k],
                 row_row_index = row_ridx,
                 dot_diameter_mm = tested$dot_diameter_mm[k],
                 fill = tested$fill[k],
                 median_diff_value = tested$value[k],
                 p_mwu = tested$p_mwu[k],
                 q_BH = tested$q_BH[k],
                 stringsAsFactors = FALSE)
    }))
  }))
  write.csv(tab, file.path("output", "Fig4", "Fig4C_dotplot_values.csv"),
            row.names = FALSE)
})

## Panel D: programme usage and centred log-ratio tests across SST subclusters
local({
  set.seed(20261206)

  suppressWarnings(suppressPackageStartupMessages({
    library(grid)
  }))

  CSVF <- "data/Fig4/Fig4D_plotdata.csv"
  OUTD <- "output/Fig4"
  STEM <- "Fig4D_usage_CLR"
  dir.create(OUTD, recursive = TRUE, showWarnings = FALSE)

  d <- read.csv(CSVF, stringsAsFactors = FALSE, check.names = FALSE)

  um <- d[d$part == "umap", ]
  um$value <- as.numeric(um$value)   # 'value' column is mixed (uclr rows carry strings)
  um$x_pg3 <- as.numeric(um$x_pg3)
  um$y_pg3 <- as.numeric(um$y_pg3)

  uc <- d[d$part == "usage_cell", ]
  cd <- d[d$part == "clr_dot", ]
  ut <- d[d$part == "uclr_test", ]

  cellsv <- c("c1","c2","c3")
  progsv <- c("program_1","program_2","program_3")
  uc3 <- uc[match(paste(rep(progsv, each = 3), cellsv, sep = "."),
                  paste(uc$panel, uc$subcluster, sep = ".")), ]
  cd3 <- cd[match(paste(rep(progsv, each = 3), cellsv, sep = "."),
                  paste(cd$panel, cd$subcluster, sep = ".")), ]

  heat_hex <- tolower(uc3$color_hex)

  cd3$value <- as.numeric(cd3$value)
  dot_col <- ifelse(cd3$value > 0, "#67001f", "#053061")
  ## dot diameter rule (display geometry, r=1.75*(0.55+1.05*min(|d|/1.75,1)) x 1.15 display scale)
  dot_d <- 2 * 1.75 * 1.15 * (0.55 + 1.05 * pmin(abs(cd3$value) / 1.75, 1))

  uclr_txt <- as.character(ut$color_hex)

  caps <- sapply(c("p1","p2","p3"), function(p) max(um$value[um$panel == p]))
  cap_lab <- sprintf("%.2f", caps)

  gx <- um$x_pg3[um$panel == "group"]; gy <- um$y_pg3[um$panel == "group"]
  xmin <- min(gx); xmax <- max(gx); ymin <- min(gy); ymax <- max(gy)
  sx <- xmax - xmin; sy <- ymax - ymin

  CW <- 192.9864; CH <- 117.4450

  HX <- c(40.372, 49.372, 58.372, 67.372)          # heat cell x edges
  HY <- c(8.335, 18.135, 27.935, 37.735)           # heat cell y edges (top->down)
  DCX <- c(84.9355, 93.936, 102.936)               # dot column centers
  DCY <- c(13.2355, 23.0345, 32.8345)              # dot row centers (= heat row centers)

  UMY <- c(75.902, 109.024)                        # umap panel y edges
  UMX <- rbind(c(24.098, 48.381), c(62.221, 86.503),
               c(100.344, 124.626), c(138.466, 162.749))
  PANELS <- c("group","p1","p2","p3")

  CB <- rbind(c(69.954, 83.954, 112.757, 114.557),   # bottom colorbar boxes x0,x1,y0,y1
              c(109.727, 123.727, 112.757, 114.556),
              c(152.038, 166.038, 112.757, 114.556))
  LEG <- c(155.75, 179.749, 10.867, 12.666)          # relative-usage legend bar

  P2MM <- 25.4 / 72
  DESC <- function(pt) pt * 0.2119 * P2MM            # Arial descent in mm

  ## ---------------- devices ----------------
  png_path <- file.path(OUTD, paste0(STEM, ".png"))
  pdf_path <- file.path(OUTD, paste0(STEM, ".pdf"))
  if (file.exists(png_path)) unlink(png_path)
  if (file.exists(pdf_path)) unlink(pdf_path)

  draw <- function() {
    YB <- function(v) CH - v   # top-origin mm -> grid y-up

    txt_mm <- function(x, ybase, s, pt, bold = FALSE, col = "#1a1a1a",
                       jx = "left", rot = 0) {
      dd <- DESC(pt)
      if (rot == 0) {
        grid.text(s, x = unit(x, "mm"), y = unit(YB(ybase) - dd, "mm"),
                  just = c(jx, "bottom"), rot = rot,
                  gp = gpar(fontsize = pt, col = col, fontfamily = "Arial",
                            fontface = if (bold) "bold" else "plain"))
      } else {
        # baseline-start anchor for rotated text (rot CCW about anchor)
        ax <- x + dd * sin(rot * pi / 180)
        ay <- YB(ybase) - dd * cos(rot * pi / 180)
        grid.text(s, x = unit(ax, "mm"), y = unit(ay, "mm"),
                  just = c("left", "bottom"), rot = rot,
                  gp = gpar(fontsize = pt, col = col, fontfamily = "Arial",
                            fontface = if (bold) "bold" else "plain"))
      }
    }

    rect_mm <- function(x0, y0top, x1, y1top, fill, col = NA, lwd = 1) {
      grid.rect(x = unit((x0 + x1) / 2, "mm"), y = unit(YB((y0top + y1top) / 2), "mm"),
                width = unit(x1 - x0, "mm"), height = unit(y1top - y0top, "mm"),
                gp = gpar(fill = fill, col = col, lwd = lwd))
    }

    circ <- function(cx, cytop, r, fill, col = fill, lwd = 0.3) {
      grid.circle(x = unit(cx, "mm"), y = unit(YB(cytop), "mm"), r = unit(r, "mm"),
                  gp = gpar(fill = fill, col = col, lwd = lwd))
    }

    ramp_cols <- function(endhex, n = 400) {
      e <- col2rgb(endhex) / 255
      t <- seq(0, 1, length.out = n)
      rgb(1 - (1 - e[1]) * t, 1 - (1 - e[2]) * t, 1 - (1 - e[3]) * t)
    }
    ramp_cols6 <- function(n = 400) {
      anchors <- c("#FFFFFF","#E4F0F7","#B8D8EC","#78B5DA","#3692C7","#0072B5")
      pos <- c(0, 0.2, 0.4, 0.6, 0.8, 1)
      t <- seq(0, 1, length.out = n)
      out <- character(n)
      am <- col2rgb(anchors) / 255
      for (i in seq_len(n)) {
        tt <- t[i]
        k <- max(which(pos <= tt)); k <- min(k, 5)
        f <- (tt - pos[k]) / (pos[k + 1] - pos[k])
        out[i] <- rgb(am[1, k] + (am[1, k + 1] - am[1, k]) * f,
                      am[2, k] + (am[2, k + 1] - am[2, k]) * f,
                      am[3, k] + (am[3, k + 1] - am[3, k]) * f)
      }
      out
    }
    hbar <- function(x0, y0top, x1, y1top, cols, border = "#4d4d4d") {
      inset <- 0.02
      gx0 <- x0 + inset; gx1 <- x1 - inset
      gy0 <- y0top + inset; gy1 <- y1top - inset
      m <- matrix(cols, nrow = 1)
      grid.raster(m, x = unit((gx0 + gx1) / 2, "mm"), y = unit(YB((gy0 + gy1) / 2), "mm"),
                  width = unit(gx1 - gx0, "mm"), height = unit(gy1 - gy0, "mm"))
      grid.rect(x = unit((x0 + x1) / 2, "mm"), y = unit(YB((y0top + y1top) / 2), "mm"),
                width = unit(x1 - x0, "mm"), height = unit(y1top - y0top, "mm"),
                gp = gpar(fill = NA, col = border, lwd = 0.55))
    }

    grid.newpage()
    grid.rect(x = unit(0, "npc"), y = unit(0, "npc"), width = unit(1, "npc"),
              height = unit(1, "npc"), gp = gpar(fill = "#ffffff", col = NA))

    ## ---- top-left heat (3 programs x c1-c3), seamless ----
    for (i in 1:3) for (j in 1:3) {
      k <- (i - 1) * 3 + j
      rect_mm(HX[j], HY[i], HX[j + 1], HY[i + 1], heat_hex[k])
    }

    ## ---- CLR effect dots ----
    for (i in 1:3) for (j in 1:3) {
      k <- (i - 1) * 3 + j
      circ(DCX[j], DCY[i], dot_d[k] / 2, dot_col[k])
    }

    ## ---- top band titles ----
    txt_mm(18.357, 5.364, "Mean programme usage (raw)", 10, TRUE, "#1a1a1a")
    txt_mm(76.060, 5.364, "CLR effect, PD \u2212 NPH", 10, TRUE, "#1a1a1a")
    txt_mm(118.599, 7.923, "Subcluster tests", 9, TRUE, "#1a1a1a")

    ## ---- heat row labels (2-line, centered at 19.807) ----
    rl <- list(c("P1 protein synthesis", "and translation", 10.714, 14.524),
               c("P2 synapse assembly", "and neurite development", 22.433, 26.243),
               c("P3 oxidative stress", "response", 34.152, 37.962))
    for (r in rl) {
      txt_mm(19.807, as.numeric(r[3]), r[1], 9, TRUE, "#000000", jx = "center")
      txt_mm(19.807, as.numeric(r[4]), r[2], 9, TRUE, "#000000", jx = "center")
    }

    ## ---- slanted column heads (45 degrees) ----
    txt_mm(33.007, 54.010, "LINGO2+ Sst", 9, TRUE, "#1a1a1a", rot = 45)
    txt_mm(41.942, 53.508, "TRHDE+ Sst", 9, TRUE, "#1a1a1a", rot = 45)
    txt_mm(48.884, 55.003, "ADGRB3+ Sst", 9, TRUE, "#1a1a1a", rot = 45)
    txt_mm(72.677, 51.932, "LINGO2+ Sst", 9, TRUE, "#1a1a1a", rot = 45)
    txt_mm(81.613, 51.429, "TRHDE+ Sst", 9, TRUE, "#1a1a1a", rot = 45)
    txt_mm(88.555, 52.924, "ADGRB3+ Sst", 9, TRUE, "#1a1a1a", rot = 45)

    txt_mm(116.214, 14.451, uclr_txt[1], 9, FALSE, "#1a1a1a")
    txt_mm(116.214, 24.253, uclr_txt[2], 9, FALSE, "#1a1a1a")
    txt_mm(116.214, 34.054, uclr_txt[3], 9, FALSE, "#1a1a1a")

    ## ---- top-right legend block ----
    txt_mm(159.079, 8.734, "Relative usage", 9, TRUE, "#1a1a1a")
    hbar(LEG[1], LEG[3], LEG[2], LEG[4], ramp_cols6())
    txt_mm(154.785, 12.616, "0", 8, FALSE, "#454a4f", jx = "right")
    txt_mm(180.950, 12.390, "row max", 8, FALSE, "#454a4f")
    circ(162.703, 18.503, 1.15, "#67001f")
    txt_mm(165.106, 19.234, "PD higher", 8, TRUE, "#67001f")
    circ(162.703, 23.744, 1.15, "#053061")
    txt_mm(165.103, 24.475, "NPH higher", 8, TRUE, "#053061")
    txt_mm(171.004, 31.973, "|median CLR diff|", 8, FALSE, "#454a4f", jx = "center")
    szr <- c(2.310, 2.817, 4.136) / 2
    szx <- c(163.648, 171.1835, 178.719)
    for (i in 1:3) circ(szx[i], 36.543, szr[i], "#ffffff", "#1a1a1a", 0.6)
    txt_mm(163.648, 41.210, "0.04", 6.8, FALSE, "#1a1a1a", jx = "center")
    txt_mm(171.1835, 41.210, "0.25", 6.8, FALSE, "#1a1a1a", jx = "center")
    txt_mm(178.719, 41.210, "0.80", 6.8, FALSE, "#1a1a1a", jx = "center")
    txt_mm(171.003, 46.889, "donor usage and CLR:", 8, FALSE, "#454a4f", jx = "center")
    txt_mm(171.004, 50.275, "all padj > 0.05", 8, FALSE, "#454a4f", jx = "center")

    PT_R <- 0.22395  # s = 1.612 pt^2 -> r in mm
    for (i in seq_len(4)) {
      pn <- PANELS[i]
      x0 <- UMX[i, 1]; x1 <- UMX[i, 2]; y0 <- UMY[1]; y1 <- UMY[2]
      px <- um$x_pg3[um$panel == pn]
      py <- um$y_pg3[um$panel == pn]
      hex <- um$color_hex[um$panel == pn]
      xm <- x0 + (px - xmin) / sx * (x1 - x0)
      ym <- y1 - (py - ymin) / sy * (y1 - y0)   # top-origin mm
      pushViewport(viewport(width = unit(CW, "mm"), height = unit(CH, "mm"),
                            clip = TRUE))
      grid.clip(x = unit((x0 + x1) / 2, "mm"), y = unit(YB((y0 + y1) / 2), "mm"),
                width = unit(x1 - x0, "mm"), height = unit(y1 - y0, "mm"))
      grid.circle(x = unit(xm, "mm"), y = unit(YB(ym), "mm"), r = unit(PT_R, "mm"),
                  gp = gpar(fill = hex, col = hex, lwd = 0.05))
      popViewport()
    }

    ## ---- bottom panel titles (mixed-ink spans, left anchored) ----
    txt_mm(31.467, 70.119, "Group", 9, TRUE, "#1a1a1a", jx = "center")
    txt_mm(58.805, 68.214, "P1 ", 9, TRUE, "#1a1a1a")
    txt_mm(63.571, 68.214, "protein synthesis ", 9, TRUE, "#000000")
    txt_mm(58.805, 72.024, "and translation (", 9, TRUE, "#000000")
    txt_mm(83.478, 72.024, "usage)", 9, TRUE, "#1a1a1a")
    txt_mm(99.439, 66.309, "P2 ", 9, TRUE, "#1a1a1a")
    txt_mm(104.205, 66.309, "synapse assembly ", 9, TRUE, "#000000")
    txt_mm(99.436, 70.119, "and neurite ", 9, TRUE, "#000000")
    txt_mm(99.436, 73.929, "development (", 9, TRUE, "#000000")
    txt_mm(120.946, 73.929, "usage)", 9, TRUE, "#1a1a1a")
    txt_mm(141.492, 68.214, "P3 ", 9, TRUE, "#1a1a1a")
    txt_mm(146.257, 68.214, "oxidative stress ", 9, TRUE, "#000000")
    txt_mm(141.492, 72.024, "response  (", 9, TRUE, "#000000")
    txt_mm(158.427, 72.024, "usage)", 9, TRUE, "#1a1a1a")

    ## ---- group legend chips ----
    circ(21.946, 113.359, 1.15, "#bc3c29")
    txt_mm(24.146, 114.392, "PD", 8.2, FALSE, "#1a1a1a")
    circ(33.346, 113.359, 1.15, "#0072b5")
    txt_mm(35.546, 114.392, "NPH", 8.2, FALSE, "#1a1a1a")

    ## ---- bottom usage colorbars ----
    ends <- c("#0072B5", "#20854E", "#BC3C29")
    for (i in 1:3) hbar(CB[i, 1], CB[i, 3], CB[i, 2], CB[i, 4], ramp_cols(ends[i]))
    txt_mm(52.454, 114.393, "P1 usage", 8.2, FALSE, "#1a1a1a")
    txt_mm(92.227, 114.393, "P2 usage", 8.2, FALSE, "#1a1a1a")
    txt_mm(134.538, 114.393, "P3 usage", 8.2, FALSE, "#1a1a1a")
    txt_mm(67.420, 114.506, "0", 6.8, FALSE, "#454a4f")
    txt_mm(107.193, 114.506, "0", 6.8, FALSE, "#454a4f")
    txt_mm(149.504, 114.506, "0", 6.8, FALSE, "#454a4f")
    txt_mm(85.155, 114.520, cap_lab[1], 6.8, FALSE, "#454a4f")
    txt_mm(124.928, 114.506, cap_lab[2], 6.8, FALSE, "#454a4f")
    txt_mm(167.239, 114.506, cap_lab[3], 6.8, FALSE, "#454a4f")
  }

  ragg::agg_png(png_path, width = CW, height = CH, units = "mm", res = 300,
                       background = "white")
  draw(); dev.off()

  cairo_pdf(pdf_path, width = CW / 25.4, height = CH / 25.4, onefile = TRUE)
  draw(); dev.off()

  ## ---------------- result table ----------------
  tab <- data.frame(
    part = c(rep("usage_cell", 9), rep("clr_dot", 9), rep("uclr_test", 3)),
    program = c(rep(progsv, times = 3), rep(progsv, times = 3), rep("", times = 3)),
    subcluster = c(rep(cellsv, times = 3), rep(cellsv, times = 3),
                   rep("", times = 3)),
    usage_value_raw = c(as.numeric(uc3$value), rep(NA_real_, 12)),
    heat_fill_hex = c(heat_hex, rep(NA_character_, 12)),
    clr_dot_value = c(rep(NA_real_, 9), cd3$value, rep(NA_real_, 3)),
    dot_diameter_mm = c(rep(NA_real_, 9), round(dot_d, 4), rep(NA_real_, 3)),
    dot_sign_color = c(rep(NA_character_, 9), dot_col, rep(NA_character_, 3)),
    uclr_display_text = c(rep(NA_character_, 18), uclr_txt),
    stringsAsFactors = FALSE
  )
  write.csv(tab, file.path("output", "Fig4", "Fig4D_CLR_values.csv"),
            row.names = FALSE)
})

## Panel E: enrichment of SEA-AD reference signatures across SST subclusters
local({
  set.seed(20261206)

  suppressWarnings(suppressMessages({
    library(grid)
    library(ragg)
  }))

  LAYOUT <- "data/Fig4/Fig4E_layout.Rds"
  OUTDIR <- "output/Fig4"
  dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)

  COL_INK <- "#1A1A1A"; COL_SPINE_BAR <- "#666666"
  ANCH_P1 <- c("Sst_10", "Sst_12", "Sst_13", "Sst_19")
  ANCH_P2 <- c("Sst_11", "Sst_20", "Sst_22", "Sst_23", "Sst_25")
  CHIP_P1 <- "#1B9E77"; CHIP_P2 <- "#E18727"
  PCOL <- c(program_1 = "#1B9E77", program_2 = "#E18727", program_3 = "#7876B1")
  MINUS <- "\u2212"

  lj <- readRDS(LAYOUT)
  ## the elements table is stored as a data frame with one column per key;
  ## convert it back to the list of per-element row lists used below.
  if (is.data.frame(lj$elements)) {
    el_df <- lj$elements
    lj$elements <- lapply(seq_len(nrow(el_df)), function(i) as.list(el_df[i, ]))
  }
  id2 <- vapply(lj$elements, function(e) e$id, "")
  lab <- sub("^cell_(.*)_(program_[0-9])$", "\\1", id2)
  prog <- sub("^cell_(.*)_(program_[0-9])$", "\\2", id2)
  face <- vapply(lj$elements, function(e) e$face, "")
  star <- vapply(lj$elements, function(e) e$star, "")
  status <- vapply(lj$elements, function(e) e$status, "")
  labels <- unique(lab)                       # 18, supertype order, Chodl last

  get_face <- function(pl, lb) face[which(lab == lb & prog == pl)]
  get_star <- function(pl, lb) star[which(lab == lb & prog == pl)]
  get_stat <- function(pl, lb) status[which(lab == lb & prog == pl)]

  pal_dkltA <- function(n = 256) {
    dn <- col2rgb("#143CB8")[, 1]; ln <- col2rgb("#DCE8F4")[, 1]
    dp <- col2rgb("#C24901")[, 1]; lp <- col2rgb("#FBE4CB")[, 1]
    g <- 1.5; K <- 14
    blend <- function(h1, h2, f) round(f * h1 + (1 - f) * h2)
    pos <- c(0, sapply(1:K, function(k) 0.5 * k / (K + 1)), 0.5,
             sapply(1:K, function(k) 0.5 + 0.5 * k / (K + 1)), 1)
    cols <- list(dn)
    for (k in 1:K) { t <- 0.5 * k / (K + 1)
      cols[[length(cols) + 1]] <- blend(dn, ln, ((0.5 - t) / 0.5)^g) }
    cols[[length(cols) + 1]] <- c(255, 255, 255)
    for (k in 1:K) { t <- 0.5 + 0.5 * k / (K + 1)
      cols[[length(cols) + 1]] <- blend(dp, lp, ((t - 0.5) / 0.5)^g) }
    cols[[length(cols) + 1]] <- dp
    M <- do.call(rbind, cols)
    tt <- seq(0, 1, length.out = n)
    out <- t(vapply(tt, function(x) {
      i <- if (x <= pos[2]) 1 else if (x >= pos[length(pos)]) length(pos) - 1
           else max(which(pos <= x))
      f <- (x - pos[i]) / (pos[i + 1] - pos[i])
      round(M[i, ] * (1 - f) + M[i + 1, ] * f)
    }, numeric(3)))
    rgb(out, maxColorValue = 255)
  }
  LUT <- pal_dkltA()

  star_col <- function(hex) {
    cc <- col2rgb(hex)[, 1]
    lum <- (0.2126 * cc[1] + 0.7152 * cc[2] + 0.0722 * cc[3]) / 255
    if (lum < 0.55) "#FFFFFF" else COL_INK
  }

  # ---- mm board helpers (Board clone; board y grows downward) ----------------
  HW <- c(0, 0)
  btext <- function(x, y, s, pt, col = COL_INK, bold = FALSE,
                    hjust = 0, vjust = 1, rot = 0, lh = 1.2) {
    grid.text(s, x = unit(x, "mm"), y = unit(HW[2] - y, "mm"), rot = rot,
              hjust = hjust, vjust = vjust,
              gp = gpar(fontsize = pt, col = col, lineheight = lh,
                        fontface = if (bold) "bold" else "plain",
                        fontfamily = "Arial"))
  }
  brect <- function(x, y, w, h, fc, ec = NULL, lwd = NULL) {
    grid.rect(x = unit(x, "mm"), y = unit(HW[2] - y - h, "mm"),
              width = unit(w, "mm"), height = unit(h, "mm"),
              just = c("left", "bottom"),
              gp = gpar(fill = fc, col = ec, lwd = lwd))
  }
  vbar <- function(x, y, w, h) {  # vertical NES ramp, +3 top .. -3 bottom
    grid.raster(matrix(rev(LUT), ncol = 1), interpolate = FALSE,
                x = unit(x, "mm"), y = unit(HW[2] - y - h, "mm"),
                width = unit(w, "mm"), height = unit(h, "mm"),
                hjust = 0, vjust = 0)
  }

  open_board <- function(W, H) { HW <<- c(W, H); grid.newpage()
    pushViewport(viewport(width = unit(W, "mm"), height = unit(H, "mm"))) }

  save_pair <- function(stem, W, H, draw_fun) {
    png_file <- file.path(OUTDIR, paste0(stem, ".png"))
    pdf_file <- file.path(OUTDIR, paste0(stem, ".pdf"))
    agg_png(png_file, width = W / 25.4, height = H / 25.4, units = "in",
            res = 300, background = "white")
    draw_fun(); dev.off()
    cairo_pdf(pdf_file, width = W / 25.4, height = H / 25.4, onefile = TRUE)
    draw_fun(); dev.off()
  }

  # ===========================================================================
  # TALL (primary): 18 supertype rows x 3 program columns, 86.0 x 129.0 mm
  # pole words "PD higher"/"PD lower")
  # ===========================================================================

  # ===========================================================================
  # ===========================================================================
  draw_wide <- function() {
    W <- 3281 / (500 / 25.4); H <- 751 / (500 / 25.4)  # 166.675 x 38.151 mm
    open_board(W, H)
    GX0 <- 614 / 19.685; GY0 <- 116 / 19.685   # 31.19, 5.89
    CW <- 6.0; CH <- (384 - 116) / 2 / 19.685  # 6.806
    for (j in seq_along(labels)) {            # column labels, 45 deg
      lb <- labels[j]; cx <- GX0 + (j - 1) * CW + CW / 2
      if (lb %in% ANCH_P1) btext(cx, 27.4, lb, 7.0, col = CHIP_P1, bold = TRUE,
                                 rot = 45, hjust = 1, vjust = 1)
      else if (lb %in% ANCH_P2) btext(cx, 27.4, lb, 7.0, col = CHIP_P2,
                                      bold = TRUE, rot = 45, hjust = 1, vjust = 1)
      else btext(cx, 27.4, lb, 7.0, rot = 45, hjust = 1, vjust = 1)
    }
    # program row labels: bold, coloured; two lines drawn separately at the
    prog_lines <- list(c("P1 protein synthesis", "and translation"),
                       c("P2 synapse assembly", "and neurite development"),
                       c("P3 oxidative stress", "response"))
    prog_cx <- c(18.29, 16.15, 19.06)
    prog_l1_y <- c(150, 279, 402) / 19.685
    prog_l2_y <- c(204, 337, 469) / 19.685
    for (i in 1:3) { pp <- paste0("program_", i)
      btext(prog_cx[i], prog_l1_y[i], prog_lines[[i]][1], 7.0, col = PCOL[[pp]],
            bold = TRUE, hjust = 0.5, vjust = 0.5)
      btext(prog_cx[i], prog_l2_y[i], prog_lines[[i]][2], 7.0, col = PCOL[[pp]],
            bold = TRUE, hjust = 0.5, vjust = 0.5)
    }
    for (i in 1:3) { pp <- paste0("program_", i)
      for (j in seq_along(labels)) {
        lb <- labels[j]; x0 <- GX0 + (j - 1) * CW; y0 <- 116 / 19.685 + (i - 1) * CH
        f <- get_face(pp, lb)
        brect(x0 + 0.15, y0 + 0.15, CW - 0.3, CH - 0.3, f,
              ec = "#FFFFFF", lwd = 0.4)
        if (get_stat(pp, lb) == "sig")
          btext(x0 + CW / 2, y0 + CH / 2, get_star(pp, lb), 6.5,
                col = star_col(f), hjust = 0.5, vjust = 0.5)
      } }
    # right legend: vertical bar + NES (gsea) + pole words + padj block
    vbar(141.10, 6.40, 1.17, 18.85)
    brect(140.92, 6.25, 1.50, 19.11, NA, ec = COL_SPINE_BAR, lwd = 0.55)
    btext(141.02, 2.26 - 0.95, "NES (gsea)", 6.0, bold = TRUE)  # top ~1.31 mm
    btext(141.07, 4.70, "PD higher", 6.0, col = "#C24901", bold = TRUE,
          hjust = 0, vjust = 0.5)
    btext(142.99, 6.58, "+3", 6.0, hjust = 0, vjust = 0.5)
    btext(142.99, 15.42, "0", 6.0, hjust = 0, vjust = 0.5)
    btext(142.99, 24.30, paste0(MINUS, "3"), 6.0, hjust = 0, vjust = 0.5)
    btext(140.56, 26.90, "PD lower", 6.0, col = "#143CB8", bold = TRUE,
          hjust = 0, vjust = 0.5)
    padj_lines <- c("padj:", "* < 0.05", "** < 0.01", "*** < 0.001",
                    "no star = n.s.")
    padj_cy <- c(187, 236.5, 290.5, 344.5, 400.5) / 19.685
    for (k in seq_along(padj_lines))
      btext(152.40, padj_cy[k], padj_lines[k], 6.5, hjust = 0, vjust = 0.5)
  }

  save_pair("Fig4E_reference_signature_NES", 3281 / (500 / 25.4),
            751 / (500 / 25.4), draw_wide)

  # ---------------- result table ----------------
  nes <- vapply(lj$elements, function(e) if (!is.null(e$NES)) as.numeric(e$NES) else NA_real_, 0)
  qq  <- vapply(lj$elements, function(e) if (!is.null(e$q)) as.numeric(e$q) else NA_real_, 0)
  tab <- data.frame(element_id = id2,
                    supertype = lab,
                    program = prog,
                    NES = nes,
                    q = qq,
                    status = status,
                    star = star,
                    face_hex = face,
                    star_color = ifelse(status == "sig",
                                        ifelse(vapply(face, function(f) {
                                          cc <- col2rgb(f)[, 1]
                                          (0.2126 * cc[1] + 0.7152 * cc[2] + 0.0722 * cc[3]) / 255
                                        }, 0) < 0.55, "#FFFFFF", COL_INK), NA_character_),
                    stringsAsFactors = FALSE)
  write.csv(tab, file.path("output", "Fig4", "Fig4E_NES_values.csv"),
            row.names = FALSE)
})
