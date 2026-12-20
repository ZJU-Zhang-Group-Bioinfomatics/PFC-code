# Figure S3. Cell-type annotation: nuclei per subclass and cell-type composition within each class.
#
# Inputs : data/FigS3/  (result tables of the analysis steps in analysis/)
# Outputs: output/FigS3/  (PNG and PDF of each panel, plus the plotted values as CSV)
# Run    : from the package root,  Rscript --vanilla FigS3.R

set.seed(20261206)

# work from the package root whatever the calling directory
invisible(local({
  f <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  setwd(if (length(f)) dirname(normalizePath(sub("^--file=", "", f[1]), winslash = "/")) else getwd())
}))

## Panel A: nuclei per subclass in PD and NPH
local({
  set.seed(20261206)

  OUTD <- "output/FigS3"
  dir.create(OUTD, showWarnings = FALSE, recursive = TRUE)
  STEM <- "FigS3A_nuclei_per_subclass"
  CSV <- "data/FigS3/FigS3A_nuclei_barplot_plotdata.csv"
  PD <- read.csv(CSV, encoding = "utf-8")
  PD <- PD[order(PD$celltype_num), ]
  NR <- nrow(PD)

  # panel geometry in pt; the canvas carries a margin at the top left for the panel letter
  OX <- 40.0; OY <- 17.5
  W <- 740 + OX; H <- 937 + OY
  ZERO_X <- 449.99
  U_PER <- 0.0044607
  ROW_C0 <- 95.09
  ROW_U <- 30.24
  CHIP_X0 <- 24.48; CHIP_W <- 10.80
  NAME_X <- 44.64
  SEP_X0 <- 24.48; SEP_X1 <- 712.80
  ROWS_TOP <- ROW_C0 - ROW_U/2
  ROWS_END <- ROWS_TOP + NR * ROW_U
  AX_Y <- 854.34; AX_X0 <- 186.80; AX_X1 <- 714.00
  TICK_TOP <- 858.75
  TICK_LBL <- 884.88
  AXTTL_C <- 917.94
  TITLE_X <- 8.60; TITLE_CY <- 19.20
  LEG_PD_CHIP <- c(17.20, 54.68, 28.72, 66.20); LEG_PD_T <- 33.04
  LEG_NPH_CHIP <- c(143.50, 54.68, 155.02, 66.20); LEG_NPH_T <- 159.34
  LEG_CY <- 59.32
  HDR_CY <- 54.10
  PD_HEX <- "#BC3C29"; NPH_HEX <- "#0072B5"; RULE <- "#C9CFD4"; INK <- "#1A1A1A"; GREY <- "#8C8C8C"
  CLS_PAL <- c(Glutamatergic = "#83A95D", GABAergic = "#4179A1", Astrocytes = "#765F98",
               Oligos = "#F0D284", OPCs = "#AC607B", Immune = "#CA8B48", Vascular = "#71818D")

  FS_NAME <- 20.15
  FS_TITLE <- 26.00
  FS_LEGTXT <- 19.50
  FS_COLHDR <- 22.10
  FS_AXTTL <- 24.70
  FS_LETTER_A <- 23.70

  fmt_int <- function(v) formatC(as.integer(round(v)), format = "d", big.mark = ",")

  draw_panel <- function() {
    op <- par(no.readonly = TRUE); on.exit(par(op), add = TRUE)
    par(mar = c(0, 0, 0, 0), ps = 100, xpd = NA)
    plot.new()
    # user coordinates: top-down panel pt, the panel sitting (OX, OY) below the top-left canvas corner
    par(usr = c(-OX, W - OX, H, -OY))

    tx <- function(x, y, labels, fs, col = INK, adj = c(0.5, 0.5), font = 1, srt = 0, ...)
      text(x, y, labels, cex = fs/100, col = col, adj = adj, font = font, srt = srt, ...)
    rr <- function(x0, y0, x1, y1, col, border = NA, lwd = 1)
      rect(x0, y0, x1, y1, col = col, border = border, lwd = lwd)
    rseg <- function(x0, y0, x1, y1, col, lwd = 1, dash = FALSE) {
      if (dash) { for (yy in y0) for (i in seq_along(x0)) {
        xx <- seq(x0[i], x1[i] - 4, by = 7)
        if (length(xx)) segments(xx, yy, xx + 4, yy, col = col, lwd = lwd, lend = 1)
      } } else segments(x0, y0, x1, y1, col = col, lwd = lwd, lend = 1)
    }

    # panel letter (given in canvas coordinates: 12.5 pt from the left, baseline 34.4 pt from the top)
    tx(12.5 - OX, 34.4 - OY, "A", FS_LETTER_A, adj = c(0, 1), font = 1)
    tx(TITLE_X, TITLE_CY, "Nuclei per subclass (PD vs NPH)", FS_TITLE, adj = c(0, 0.5), font = 2)
    rr(LEG_PD_CHIP[1], LEG_PD_CHIP[2], LEG_PD_CHIP[3], LEG_PD_CHIP[4], PD_HEX)
    tx(LEG_PD_T, LEG_CY, "PD (n = 11)", FS_LEGTXT, adj = c(0, 0.5))
    rr(LEG_NPH_CHIP[1], LEG_NPH_CHIP[2], LEG_NPH_CHIP[3], LEG_NPH_CHIP[4], NPH_HEX)
    tx(LEG_NPH_T, LEG_CY, "NPH (n = 6)", FS_LEGTXT, adj = c(0, 0.5))
    tx(338.40, HDR_CY, "NPH nuclei", FS_COLHDR, col = NPH_HEX, font = 2)
    tx(561.60, HDR_CY, "PD nuclei", FS_COLHDR, col = PD_HEX, font = 2)
    sy <- ROWS_TOP + seq_len(NR - 1L) * ROW_U
    rseg(rep(SEP_X0, NR - 1L), sy, rep(SEP_X1, NR - 1L), sy, RULE, lwd = 0.575, dash = TRUE)
    cy <- ROW_C0 + (seq_len(NR) - 1) * ROW_U
    for (i in seq_len(NR)) {
      r <- PD[i, ]
      isq <- r$qualified == 1
      rr(CHIP_X0, cy[i] - 3.85, CHIP_X0 + CHIP_W, cy[i] + 3.85, CLS_PAL[[r$class]],
         border = "#FFFFFF", lwd = 0.4)
      tx(NAME_X, cy[i], r$celltype, FS_NAME, col = if (isq) INK else GREY,
         adj = c(0, 0.5), font = if (isq) 2 else 1)
      nn <- r$n_pd; np <- r$n_nph
      if (nn > 0) {
        xa <- ZERO_X - nn * U_PER
        rr(xa, cy[i] - 10.08, ZERO_X, cy[i] + 10.08, NPH_HEX)
        tx(xa - 4.32, cy[i], fmt_int(nn), 13.5, adj = c(1, 0.5))
      }
      if (np > 0) {
        xb <- ZERO_X + np * U_PER
        rr(ZERO_X, cy[i] - 10.08, xb, cy[i] + 10.08, PD_HEX)
        tx(xb + 4.32, cy[i], fmt_int(np), 13.5, adj = c(0, 0.5))
      }
      if (nn == 0 && np == 0) tx(ZERO_X + 4.32, cy[i], "0", 13.5, adj = c(0, 0.5))
    }
    rseg(rep(ZERO_X, 1), ROWS_TOP, rep(ZERO_X, 1), ROWS_END, RULE, lwd = 0.647)
    rseg(AX_X0, AX_Y, AX_X1, AX_Y, INK, lwd = 0.72)
    tk <- c(0, 10000, 20000, 30000, 40000, 50000)
    txs <- ZERO_X + tk * U_PER
    lab <- c("0", "10K", "20K", "30K", "40K", "50K")
    rseg(txs, rep(AX_Y, 6), txs, rep(TICK_TOP, 6), INK, lwd = 0.72)
    tx(txs, rep(TICK_LBL, 6), lab, 15, adj = c(0.5, 0.5))
    tx((AX_X0 + AX_X1)/2, AXTTL_C, "Number of nuclei", FS_AXTTL, adj = c(0.5, 0.5), font = 2)
  }

  pdf_out <- file.path(OUTD, paste0(STEM, ".pdf"))
  if (file.exists(pdf_out)) unlink(pdf_out)
  cairo_pdf(pdf_out, width = W/72, height = H/72, family = "Arial")
  draw_panel()
  dev.off()

  png_out <- file.path(OUTD, paste0(STEM, ".png"))
  if (file.exists(png_out)) unlink(png_out)
  png(png_out, width = W/72, height = H/72, units = "in", res = 300, type = "cairo",
      family = "Arial")
  draw_panel()
  dev.off()

  write.csv(PD, file.path(OUTD, paste0(STEM, "_values.csv")), row.names = FALSE)
})

## Panel B: cell-type proportions within each class and class total nuclei per donor
local({
  set.seed(20261206)

  OUTD <- "output/FigS3"
  dir.create(OUTD, showWarnings = FALSE, recursive = TRUE)
  STEM <- "FigS3B_within_class_composition"

  CSV <- "data/FigS3/FigS3B_within_class_plotdata.csv"
  PD <- read.csv(CSV, encoding = "utf-8-sig")
  names(PD)[1] <- "part"
  bars <- PD[PD$part == "bar", ]
  heat <- PD[PD$part == "heat", ]

  TWO <- c("Microglia-C1q-APOE", "Microglia-SPP1")
  mgrows <- bars[bars$celltype %in% TWO, ]
  keep <- bars[!(bars$celltype %in% TWO), ]
  ## zero-count rows are absent from the CSV: the merged rows exist only for donors
  ## with nuclei (zero = not drawn)
  mgd <- aggregate(cbind(n, share) ~ donor + donor_show + grp + dx, data = mgrows, FUN = sum)
  mgd$celltype <- "Microglia-C1q-SPP1"
  mgd$part <- "bar"
  mgd$class <- "Immune"
  mgd$below10 <- 0
  mgd$ge20 <- NA_real_
  mgd$rendered_plain_uniform <- TRUE
  ctchk <- tapply(mgrows$class_total, mgrows$donor, function(v) {
    as.numeric(v[1])
  })
  mgd$class_total <- as.numeric(ctchk[as.character(mgd$donor)])
  b20 <- tapply(as.numeric(mgrows$below20), mgrows$donor, function(v) as.integer(any(v != 0)))
  mgd$below20 <- as.numeric(b20[as.character(mgd$donor)])
  if ("donor_deid" %in% names(bars)) {
    ddm <- mgrows[!duplicated(mgrows$donor), ]
    mgd$donor_deid <- ddm$donor_deid[match(mgd$donor, ddm$donor)]
  }
  bars_m <- rbind(keep, mgd[, names(bars)])
  bars <- bars_m

  dm <- heat[order(heat$dx), ]
  dm <- dm[!duplicated(dm$donor), ]
  n_pd <- sum(dm$grp == "PD")
  n_nph <- sum(dm$grp == "NPH")

  W <- 515.00; H <- 752.8
  BLK_X0 <- 72.81; BLK_X1 <- 364.09
  BLK_Y0 <- 44.46; BLK_H <- 46.52; BLK_PITCH <- 72.82
  CELL_W <- 15.58; CELL_DX <- 16.94; CELL_X0 <- 75.18
  DIV_X <- 260.79
  PCT_X1 <- 70.07
  HEAT_X0 <- 72.81; HEAT_DX <- 17.135; HEAT_Y0 <- 538.56; HEAT_DY <- 19.865
  BAND_Y0 <- 680.42; BAND_Y1 <- 696.60
  BAND_PD_X1 <- 261.29
  DON_CX0 <- 78.52
  CBAR_X0 <- 395.44; CBAR_X1 <- 403.03; CBAR_Y0 <- 614.37; CBAR_Y1 <- 702.36
  CB_LBL_X <- 405.29
  LEG_TTL_X <- 391.01; LEG_HDR_X <- 395.44; LEG_ITEM_X <- 408.09
  LEG_CHIP_X0 <- 395.44; LEG_CHIP_W <- 9.11

  BLK_ORDER <- c("Glutamatergic", "GABAergic", "Astrocytes", "OPCs", "Oligos",
                 "Immune", "Vascular")
  BLK_NSUB <- c(Glutamatergic = 4, GABAergic = 7, Astrocytes = 2, OPCs = 1,
                Oligos = 2, Immune = 5, Vascular = 3)
  HDR <- setNames(paste0(names(BLK_NSUB), " (", BLK_NSUB, " subclasses)"), names(BLK_NSUB))
  SUB_COL <- c("L2/3-CUX2" = "#83A95D", "L3-5-RORB" = "#77793E", "L5/6-THEMIS" = "#AED09F",
               "L5/6-TLE4" = "#267E26", "SST" = "#4179A1", "PV" = "#9FB8DB", "VIP" = "#1A1C93",
               "ID2" = "#8D95B0", "LAMP5-NDNF" = "#1149B0", "LAMP5-NOS1" = "#5EBAB9",
               "CCK-RELN" = "#4D0E81", "Astrocytes" = "#765F98", "Astro-SERPINI2" = "#AE95C6",
               "OPCs" = "#AC607B", "Oligos-MOL" = "#F0D284", "Oligos-ENPP6" = "#526E17",
               "Microglia-homeostatic" = "#CA8B48", "Microglia-C1q-SPP1" = "#C97B4A",
               "BAMs" = "#DEC121", "Microglia-IL1B" = "#844E15",
               "T/NK cells" = "#52100A", "Endothelial" = "#87A0B3", "Pericytes" = "#2E5256",
               "Fibroblasts" = "#71818D")
  LEG <- list(
    list(hdr = "Glutamatergic", hdr_cy = 57.10,
         items = list(c("L2/3-CUX2", 68.70), c("L3-5-RORB", 83.87),
                      c("L5/6-THEMIS", 99.04), c("L5/6-TLE4", 114.21))),
    list(hdr = "GABAergic", hdr_cy = 138.01,
         items = list(c("SST", 149.61), c("PV", 164.78), c("VIP", 179.95), c("ID2", 195.12),
                      c("LAMP5-NDNF", 210.29), c("LAMP5-NOS1", 225.45), c("CCK-RELN", 240.62))),
    list(hdr = "Astrocytes", hdr_cy = 264.43,
         items = list(c("Astrocytes", 276.04), c("Astro-SERPINI2", 291.20))),
    list(hdr = "OPCs", hdr_cy = 315.00, items = list(c("OPCs", 326.61))),
    list(hdr = "Oligos", hdr_cy = 350.40,
         items = list(c("Oligos-MOL", 362.00), c("Oligos-ENPP6", 377.17))),
    list(hdr = "Immune", hdr_cy = 400.97,
         items = list(c("Microglia-homeostatic", 412.57), c("Microglia-C1q-SPP1", 427.74),
                      c("BAMs", 442.91), c("Microglia-IL1B", 458.08),
                      c("T/NK cells", 473.24))),
    list(hdr = "Vascular", hdr_cy = 512.22,
         items = list(c("Endothelial", 523.82), c("Pericytes", 539.00), c("Fibroblasts", 554.16))))
  HH <- read.csv("data/FigS3/FigS3B_heatmap_colours.csv", colClasses = "character",
                 encoding = "utf-8")
  HEAT_HEX_M <- as.matrix(HH[, -1])
  CB_LUT <- matrix(c(
    615.0, 33, 109, 95, 616.0, 34, 111, 97,
    617.0, 34, 113, 98, 618.0, 35, 114, 100,
    619.0, 36, 116, 101, 620.0, 36, 118, 103,
    621.0, 37, 119, 105, 622.0, 38, 121, 106,
    623.0, 39, 123, 108, 624.0, 39, 124, 109,
    625.0, 42, 126, 111, 626.0, 44, 128, 113,
    627.0, 47, 130, 115, 628.0, 50, 131, 117,
    629.0, 53, 133, 119, 630.0, 55, 135, 120,
    631.0, 58, 137, 122, 632.0, 61, 138, 124,
    633.0, 63, 140, 126, 634.0, 66, 142, 128,
    635.0, 70, 144, 130, 636.0, 73, 145, 132,
    637.0, 76, 147, 134, 638.0, 79, 149, 135,
    639.0, 82, 151, 137, 640.0, 84, 152, 138,
    641.0, 87, 153, 140, 642.0, 90, 155, 142,
    643.0, 94, 157, 144, 644.0, 98, 160, 147,
    645.0, 101, 161, 149, 646.0, 104, 163, 150,
    647.0, 106, 164, 151, 648.0, 109, 165, 153,
    649.0, 111, 167, 155, 650.0, 114, 169, 157,
    651.0, 117, 170, 159, 652.0, 120, 172, 161,
    653.0, 123, 174, 163, 654.0, 126, 175, 164,
    655.0, 128, 177, 166, 656.0, 131, 179, 168,
    657.0, 134, 180, 170, 658.0, 136, 182, 171,
    659.0, 139, 184, 173, 660.0, 141, 185, 175,
    661.0, 144, 187, 177, 662.0, 147, 189, 179,
    663.0, 149, 190, 180, 664.0, 152, 192, 182,
    665.0, 155, 193, 184, 666.0, 157, 195, 186,
    667.0, 160, 197, 187, 668.0, 163, 198, 189,
    669.0, 165, 200, 191, 670.0, 168, 201, 193,
    671.0, 171, 203, 194, 672.0, 174, 204, 196,
    673.0, 176, 206, 198, 674.0, 179, 207, 200,
    675.0, 181, 208, 201, 676.0, 183, 209, 202,
    677.0, 185, 210, 204, 678.0, 188, 211, 205,
    679.0, 191, 212, 207, 680.0, 193, 213, 209,
    681.0, 197, 215, 211, 682.0, 200, 216, 213,
    683.0, 201, 217, 214, 684.0, 203, 218, 215,
    685.0, 205, 219, 217, 686.0, 208, 220, 218,
    687.0, 210, 222, 220, 688.0, 212, 223, 222,
    689.0, 215, 224, 223, 690.0, 217, 225, 225,
    691.0, 219, 227, 226, 692.0, 221, 228, 228,
    693.0, 223, 229, 229, 694.0, 224, 230, 229,
    695.0, 225, 230, 230, 696.0, 226, 231, 231,
    697.0, 227, 232, 231, 698.0, 228, 233, 232,
    699.0, 229, 233, 233, 700.0, 230, 234, 233,
    701.0, 230, 235, 234
  ), nrow = 87, ncol = 4, byrow = TRUE)
  DON <- c(paste0("PD", seq_len(n_pd)), paste0("NPH", seq_len(n_nph)))

  FS_PCT_MAIN <- 6.00
  FS_PCT_VASC <- 5.62
  FS_HDR <- 11.70
  FS_HEATROW <- 9.10
  FS_BAND <- 6.88
  FS_DON <- 5.62
  FS_CBTICK <- 7.00
  FS_CBHDRV <- 10.40
  FS_LEGTTL <- 13.00
  FS_LEGHDR <- 11.70
  FS_LEGITEM <- 10.40
  FS_YLAB <- 10.40
  FS_LETTER <- 19.00
  DON_END_DX <- 4.22
  DON_END_Y <- 703.61

  draw_panel <- function() {
    op <- par(no.readonly = TRUE); on.exit(par(op), add = TRUE)
    par(mar = c(0, 0, 0, 0), ps = 100, xpd = NA)
    plot.new()
    par(usr = c(0, W, H, 0))
    tx <- function(x, y, labels, fs, col = "#1A1A1A", adj = c(0.5, 0.5), font = 1, srt = 0) {
      text(x, y, labels, cex = fs / 100, col = col, adj = adj, font = font, srt = srt)
    }
    rr <- function(x0, y0, x1, y1, col, border = NA, lwd = 1)
      rect(x0, y0, x1, y1, col = col, border = border, lwd = lwd, lend = 1)
    rseg <- function(x0, y0, x1, y1, col, lwd = 1)
      segments(x0, y0, x1, y1, col = col, lwd = lwd, lend = 1)

    # panel letter: 7.3 pt from the left, baseline 16.0 pt below the top
    tx(7.3, 16.0, "B", FS_LETTER, adj = c(0, 1), font = 1)

    for (i in seq_along(BLK_ORDER)) {
      cls <- BLK_ORDER[i]
      ytop <- BLK_Y0 + (i - 1) * BLK_PITCH
      ybot <- ytop + BLK_H
      rr(BLK_X0, ytop, BLK_X1, ybot, "#FFFFFF")
      seg <- bars[bars$class == cls, ]
      seg <- seg[order(match(seg$dx, unique(seg$dx)), -as.numeric(seg$share)), ]
      prev_j <- -1L
      cum <- 0
      for (k in seq_len(nrow(seg))) {
        j <- as.integer(seg$dx[k]) - 1L
        if (j != prev_j) {
          cum <- 0
          prev_j <- j
        }
        sh <- as.numeric(seg$share[k])
        y1 <- ybot - cum * BLK_H
        y0 <- ybot - (cum + sh) * BLK_H
        rr(CELL_X0 + j * CELL_DX, y0, CELL_X0 + j * CELL_DX + CELL_W, y1,
           SUB_COL[[seg$celltype[k]]], border = "#FFFFFF", lwd = 0.077)
        cum <- cum + sh
      }
      hdr_txt <- HDR[[cls]]
      rseg(BLK_X0, ytop, BLK_X0, ybot, "#000000", lwd = 0.31)
      rseg(BLK_X0, ybot, BLK_X1, ybot, "#000000", lwd = 0.31)
      rseg(DIV_X, ytop, DIV_X, ybot, "#333333", lwd = 0.464)
      pct <- c(100, 75, 50, 25, 0)
      fs_pct <- if (i == length(BLK_ORDER)) FS_PCT_VASC else FS_PCT_MAIN
      for (p in pct) {
        cy <- ytop + (100 - p) * 0.4652 - 0.17
        tx(PCT_X1, cy, paste0(p, "%"), fs_pct, adj = c(1, 0.5))
      }
      tx(BLK_X0, ytop - 8.36, hdr_txt, FS_HDR, adj = c(0, 0.5), font = 2)
    }
    tx(46.52, 200.25, "Cell proportion within class (%)", FS_YLAB, srt = 90)

    NR_H <- nrow(HEAT_HEX_M); NC_H <- ncol(HEAT_HEX_M)
    for (r in 0:(NR_H - 1L)) for (j in 0:(NC_H - 1L)) {
      x0 <- HEAT_X0 + j * HEAT_DX
      y0 <- HEAT_Y0 + r * HEAT_DY
      rr(x0, y0, x0 + HEAT_DX, y0 + HEAT_DY, HEAT_HEX_M[r + 1, j + 1],
         border = "#FFFFFF", lwd = 0.077)
    }
    rlab <- c("Glutamatergic", "GABAergic", "Astrocytes", "OPCs", "Oligos", "Immune", "Vascular")
    for (r in seq_along(rlab) - 1L) tx(69.9, HEAT_Y0 + (r + 0.5) * HEAT_DY, rlab[r + 1],
                                            FS_HEATROW, adj = c(1, 0.5))
    tx(7.00, 602.96, "Class total nuclei (log10 (n+1))", FS_YLAB, srt = 90)
    rr(BLK_X0, BAND_Y0, BAND_PD_X1, BAND_Y1, "#BC3C29")
    rr(BAND_PD_X1, BAND_Y0, BLK_X1, BAND_Y1, "#0072B5")
    tx(167.06, 687.69, "PD (n = 11)", FS_BAND, col = "#FFFFFF", font = 2)
    tx(312.70, 687.69, "NPH (n = 6)", FS_BAND, col = "#FFFFFF", font = 2)
    for (j in seq_along(DON) - 1L) {
      tx(DON_CX0 + j * HEAT_DX + DON_END_DX, DON_END_Y, DON[j + 1], FS_DON,
              adj = c(1, 0.2), srt = 60)
    }

    lut_at <- function(ypt) {
      k <- as.integer(round(ypt)) - 614L
      k <- min(max(k, 1L), nrow(CB_LUT))
      as.numeric(CB_LUT[k, 2:4])
    }
    nn <- 88
    seg_h <- (CBAR_Y1 - CBAR_Y0) / nn
    rr(CBAR_X0, CBAR_Y0, CBAR_X1, CBAR_Y1, "#FFFFFF")
    for (g in seq_len(nn)) {
      yc <- CBAR_Y0 + (g - 0.5) * seg_h
      col <- lut_at(yc)
      yy0 <- CBAR_Y0 + (g - 1) * seg_h
      yy1 <- CBAR_Y0 + g * seg_h
      rr(CBAR_X0, yy0, CBAR_X1, yy1,
         rgb(col[1], col[2], col[3], maxColorValue = 255), border = NA)
    }
    rseg(CBAR_X0, CBAR_Y0, CBAR_X0, CBAR_Y1, "#000000", lwd = 0.31)
    rseg(CBAR_X1, CBAR_Y0, CBAR_X1, CBAR_Y1, "#000000", lwd = 0.31)
    rseg(CBAR_X0, CBAR_Y0, CBAR_X1, CBAR_Y0, "#000000", lwd = 0.31)
    rseg(CBAR_X0, CBAR_Y1, CBAR_X1, CBAR_Y1, "#000000", lwd = 0.31)
    cbt <- list(c(1, 701.0), c(10, 679.0), c(100, 657.07), c(1000, 635.1), c(10000, 613.14))
    for (e in cbt) {
      rseg(CBAR_X1, e[2], CBAR_X1 + 1.4, e[2], "#000000", lwd = 0.31)
      lab <- formatC(as.integer(e[1]), format = "d", big.mark = ",")
      tx(CB_LBL_X, e[2], lab, FS_CBTICK, adj = c(0, 0.5))
    }
    tx(392.92, 585.72, "Nuclei", FS_CBHDRV, adj = c(0, 0.5), font = 2)
    tx(392.92, 593.15, "(donor x class)", FS_CBHDRV, adj = c(0, 0.5), font = 2)

    tx(LEG_TTL_X, 40.21, "subclass", FS_LEGTTL, adj = c(0, 0.5), font = 2)
    for (g in LEG) {
      tx(LEG_HDR_X, g$hdr_cy, g$hdr, FS_LEGHDR, adj = c(0, 0.5), font = 2)
      for (it in g$items) {
        cy <- as.numeric(it[2])
        rr(LEG_CHIP_X0, cy + 1.55 - 4.555, LEG_CHIP_X0 + LEG_CHIP_W, cy + 1.55 + 4.555,
           SUB_COL[[it[1]]])
        tx(LEG_ITEM_X, cy, it[1], FS_LEGITEM, adj = c(0, 0.5))
      }
    }
  }

  pdf_out <- file.path(OUTD, paste0(STEM, ".pdf"))
  if (file.exists(pdf_out)) unlink(pdf_out)
  cairo_pdf(pdf_out, width = W / 72, height = H / 72, family = "Arial")
  draw_panel()
  dev.off()

  png_out <- file.path(OUTD, paste0(STEM, ".png"))
  if (file.exists(png_out)) unlink(png_out)
  png(png_out, width = W / 72, height = H / 72, units = "in", res = 300, type = "cairo",
      family = "Arial")
  draw_panel()
  dev.off()

  # plotted values: class total nuclei per donor (heat rows) and the drawn proportions (bar rows)
  out <- rbind(PD[PD$part == "heat", ], bars)
  write.csv(out, file.path(OUTD, paste0(STEM, "_values.csv")), row.names = FALSE,
            fileEncoding = "utf-8", na = "")
})
